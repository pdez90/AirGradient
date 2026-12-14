# 48_power_outages.R
# County power outages and United States homes: do monitors drop out during outages, and how warm are homes when
# power (and the monitor) comes back?
#
# A monitor needs mains power and Wi-Fi, so a home is never observed during its own outage. What can be tested:
#   A. Do gaps in a monitor's record start more often when its county has many customers without power? If so, the
#      gaps can be used as a marker of probable outages at the home.
#   B. For gaps that coincide with a county outage: how much warmer (or cooler) and dustier is the home when the
#      monitor returns than just before it stopped, compared with gaps of similar length with no outage nearby?
#
# Outage data: EAGLE-I (Oak Ridge National Laboratory), customers without power in each county every 15 minutes,
# 2014-2025, in UTC (doi 10.6084/m9.figshare.24237376). Rows with zero customers out are not stored, so a county-hour
# with no row is treated as "no outage" where the county appears in that year's file at all; EAGLE-I itself cannot
# tell zero outages from a gap in collection. Customers per county are EAGLE-I's modelled 2022 counts (MCC.csv).
# Each year's file (1.1-1.4 GB) is downloaded in turn, reduced to county-hours for the counties with homes, and deleted.
# The provider only sees that the national files were downloaded.
#
# First run: leave YEARS at 2024 to check the download and the file layout; then set YEARS <- 2019:2025.
# Inputs : census/ag_indoor_tract.csv (14; county = first 5 digits of the tract code), data/parquet/hourly_*.parquet,
#          smoke_heat/home_day.csv.gz (32; outdoor temperature)
# Outputs: data/derived/outages/county_hour_<year>.csv.gz   (county-hours with customers out; public data)
#          data/derived/outages/gaps.csv.gz                 (per monitor gap; stays on this computer)
#          data/derived/outages/{coverage.csv, gap_rates.csv, gap_rates_within_home.csv, after_outage.csv, after_outage_by_season.csv, after_outage_tests.csv}
# Needs DBI and duckdb.

suppressPackageStartupMessages({ library(DBI); library(duckdb) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "outages"); dir.create(odir, showWarnings = FALSE)
op <- options(width = 220)
YEARS <- 2019:2025     # 2024 alone for a quick test
MIN_N <- 5
URL <- c("2019" = "42547885", "2020" = "42547894", "2021" = "42547891", "2022" = "42547897", "2023" = "44574907", "2024" = "53581661", "2025" = "62164877", MCC = "42547708")
URL[] <- paste0("https://ndownloader.figshare.com/files/", URL)      # from api.figshare.com/v2/articles/24237376 (version 4, Feb 2026)

con <- dbConnect(duckdb())
q <- function(sql, ...) { a <- list(...); for (k in names(a)) sql <- gsub(paste0("{", k, "}"), a[[k]], sql, fixed = TRUE); invisible(dbExecute(con, sql)) }
g <- function(sql) dbGetQuery(con, sql)
fetch <- function(url, dest) { code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "7200", "-w", shQuote("%{http_code}"), "-o", shQuote(dest), shQuote(url)), stdout = TRUE, stderr = TRUE))
  if (!identical(tail(code, 1), "200")) { unlink(dest); stop("download failed (HTTP ", tail(code, 1), "): ", url, "\nIf the address has changed, the current file list is at https://doi.org/10.6084/m9.figshare.24237376") } }

# ---- 1. homes and counties ---------------------------------------------------------------------------------------
tr <- read.csv(file.path(rdir, "census", "ag_indoor_tract.csv"), stringsAsFactors = FALSE, colClasses = "character")
homes <- data.frame(location_id = as.integer(tr$location_id), fips = substr(tr$GEOID, 1, 5)); homes <- homes[nchar(homes$fips) == 5 & !is.na(homes$location_id), ]
dbWriteTable(con, "homes", homes)
cat(nrow(homes), "United States homes in", length(unique(homes$fips)), "counties\n")

mf <- file.path(odir, "MCC.csv"); if (!file.exists(mf)) fetch(URL[["MCC"]], mf)
mcc <- read.csv(mf, stringsAsFactors = FALSE, colClasses = "character"); names(mcc) <- tolower(names(mcc))
fc <- grep("fips", names(mcc), value = TRUE)[1]; cc <- grep("customer", names(mcc), value = TRUE)[1]
if (is.na(fc) || is.na(cc)) stop("MCC.csv does not have the expected columns (County_FIPS, Customers); it has: ", paste(names(mcc), collapse = ", "))
mcc <- data.frame(fips = sprintf("%05d", as.integer(mcc[[fc]])), customers = as.numeric(mcc[[cc]])); mcc <- mcc[is.finite(mcc$customers) & mcc$customers > 0, ]
dbWriteTable(con, "mcc", mcc)

# ---- 2. county-hours with customers out --------------------------------------------------------------------------
for (y in YEARS) {
  cf <- file.path(odir, sprintf("county_hour_%d.csv.gz", y)); if (file.exists(cf)) next
  raw <- file.path(odir, sprintf("eaglei_outages_%d.csv", y))
  cat("downloading", y, "(over 1 GB) ...\n"); fetch(URL[[as.character(y)]], raw)
  hd <- tolower(strsplit(gsub('"', "", readLines(raw, 1)), ",")[[1]]); cat("  columns:", paste(hd, collapse = ", "), "\n")
  col <- intersect(c("customers_out", "sum"), hd)[1]
  if (is.na(col) || !all(c("fips_code", "run_start_time") %in% hd)) stop("unexpected columns in the ", y, " file (see above); it is kept at ", raw)
  q("/*cty*/ COPY (
       SELECT fips, date_trunc('hour', ts) AS h, max(co) AS customers_out, count(*) AS n_records
       FROM (SELECT lpad(CAST(TRY_CAST(fips_code AS INTEGER) AS VARCHAR), 5, '0') AS fips, TRY_CAST({COL} AS DOUBLE) AS co,
                    coalesce(try_strptime(run_start_time, '%Y-%m-%d %H:%M:%S'), try_strptime(run_start_time, '%m/%d/%y %H:%M'),
                             try_strptime(run_start_time, '%m/%d/%Y %H:%M'), try_strptime(run_start_time, '%Y-%m-%dT%H:%M:%S')) AS ts
             FROM read_csv('{FILE}', all_varchar = true, header = true))
       WHERE co > 0 AND ts IS NOT NULL AND fips IN (SELECT fips FROM homes)
       GROUP BY 1, 2 ORDER BY 1, 2) TO '{OUT}' (FORMAT CSV, HEADER, COMPRESSION GZIP)", COL = col, FILE = raw, OUT = cf)
  n <- g(sprintf("SELECT count(*) n, count(DISTINCT fips) c, min(h) a, max(h) b FROM read_csv('%s')", cf))
  cat(sprintf("  %d: %d county-hours with customers out, in %d of our counties, %s to %s\n", y, n$n, n$c, n$a, n$b))
  if (n$n == 0) stop("no rows were kept for ", y, ": the time or county format is not what the script expects. The file is kept at ", raw)
  unlink(raw)
}
have <- YEARS[file.exists(file.path(odir, sprintf("county_hour_%d.csv.gz", YEARS)))]
q("/*ch*/ CREATE OR REPLACE TABLE ch AS SELECT lpad(CAST(fips AS VARCHAR), 5, '0') AS fips, CAST(h AS TIMESTAMP) AS h, customers_out
     FROM read_csv([{FILES}], types = {'fips': 'VARCHAR'})", FILES = paste0("'", file.path(odir, sprintf("county_hour_%d.csv.gz", have)), "'", collapse = ", "))
q("/*cy*/ CREATE OR REPLACE TABLE cy AS SELECT DISTINCT fips, year(h) AS yr FROM ch")           # county-years that appear in EAGLE-I

# ---- 3. the monitors' hourly record ------------------------------------------------------------------------------
pf <- file.path(root, "data", "parquet", sprintf("hourly_%d.parquet", sort(unique(c(have, min(have) - 1, max(have) + 1))))); pf <- pf[file.exists(pf)]
q("/*obs*/ CREATE OR REPLACE TABLE obs AS
     SELECT location_id, utc_time AS t, avg(CASE WHEN temp_raw BETWEEN 5 AND 45 THEN temp_raw END) AS temp,
            avg(CASE WHEN pm25_raw BETWEEN 0 AND 1000 THEN pm25_raw END) AS pm
     FROM read_parquet([{FILES}]) WHERE location_id IN (SELECT location_id FROM homes) GROUP BY 1, 2", FILES = paste0("'", pf, "'", collapse = ", "))
q("/*seq*/ CREATE OR REPLACE TABLE seq AS
     SELECT o.*, lead(t) OVER w AS nxt,
            avg(temp) OVER (w ROWS BETWEEN 2 PRECEDING AND CURRENT ROW) AS temp_before, avg(pm) OVER (w ROWS BETWEEN 2 PRECEDING AND CURRENT ROW) AS pm_before,
            avg(temp) OVER (w ROWS BETWEEN 1 FOLLOWING AND 3 FOLLOWING) AS temp_after,  avg(pm) OVER (w ROWS BETWEEN 1 FOLLOWING AND 3 FOLLOWING) AS pm_after
     FROM obs o WINDOW w AS (PARTITION BY location_id ORDER BY t)")
# every observed hour is "at risk" of being the last one before a gap; the county's outage share is taken in the hour that follows
q("/*risk*/ CREATE OR REPLACE TABLE risk AS
     SELECT s.location_id, s.t, s.nxt, date_diff('hour', s.t, s.nxt) - 1 AS gap_h, hm.fips, m.customers,
            least(coalesce(c.customers_out, 0) / m.customers, 1) AS share, s.temp_before, s.temp_after, s.pm_before, s.pm_after
     FROM seq s JOIN homes hm USING (location_id) JOIN mcc m USING (fips)
          JOIN cy ON cy.fips = hm.fips AND cy.yr = year(s.t + INTERVAL 1 HOUR)
          LEFT JOIN ch c ON c.fips = hm.fips AND c.h = s.t + INTERVAL 1 HOUR
     WHERE s.nxt IS NOT NULL")
BAND <- "CASE WHEN share = 0 THEN '1 none' WHEN share < 0.01 THEN '2 under 1%' WHEN share < 0.05 THEN '3 1 to 5%' WHEN share < 0.20 THEN '4 5 to 20%' ELSE '5 20% or more' END"
cov <- g("/*cov*/ SELECT count(DISTINCT location_id) AS homes, count(DISTINCT fips) AS counties, count(*) AS monitor_hours, min(t) AS first_hour, max(t) AS last_hour,
            round(100.0 * avg(CASE WHEN share > 0 THEN 1 ELSE 0 END), 2) AS pct_hours_any_customers_out, round(100.0 * avg(CASE WHEN share >= 0.05 THEN 1 ELSE 0 END), 3) AS pct_hours_5pct_out,
            sum(CASE WHEN gap_h >= 1 THEN 1 ELSE 0 END) AS gaps, sum(CASE WHEN gap_h >= 2 THEN 1 ELSE 0 END) AS gaps_2h_or_more FROM risk")
cat("\nCoverage:\n"); print(cov, row.names = FALSE); write.csv(cov, file.path(odir, "coverage.csv"), row.names = FALSE)

# ---- 4. A. do gaps start during county outages? ------------------------------------------------------------------
ra <- g(sprintf("/*rate*/ SELECT %s AS county_customers_out, count(*) AS monitor_hours, count(DISTINCT location_id) AS homes,
            sum(CASE WHEN gap_h >= 1 THEN 1 ELSE 0 END) AS gaps_start, sum(CASE WHEN gap_h >= 2 THEN 1 ELSE 0 END) AS gaps_2h, sum(CASE WHEN gap_h >= 6 THEN 1 ELSE 0 END) AS gaps_6h
          FROM risk GROUP BY 1 ORDER BY 1", BAND))
for (v in c("gaps_start", "gaps_2h", "gaps_6h")) { r <- 1000 * ra[[v]] / ra$monitor_hours; ra[[paste0(v, "_per_1000h")]] <- signif(r, 3); ra[[paste0(v, "_rate_ratio")]] <- signif(r / r[1], 3) }
ra[ra$homes < MIN_N, -1] <- NA
cat("\nA. Gaps in the monitor record by the share of county customers without power in the next hour (rate ratio is against 'none'):\n"); print(ra, row.names = FALSE)
write.csv(ra, file.path(odir, "gap_rates.csv"), row.names = FALSE)
# the same within homes: each home's own gap rate in hours with 5% or more out against its hours with none
wh <- g("/*within*/ SELECT location_id, sum(CASE WHEN share >= 0.05 THEN 1 ELSE 0 END) AS h_out, sum(CASE WHEN share >= 0.05 AND gap_h >= 2 THEN 1 ELSE 0 END) AS g_out,
            sum(CASE WHEN share = 0 THEN 1 ELSE 0 END) AS h_none, sum(CASE WHEN share = 0 AND gap_h >= 2 THEN 1 ELSE 0 END) AS g_none FROM risk GROUP BY 1 HAVING h_out >= 1 AND h_none >= 1000")
if (nrow(wh) >= MIN_N) { rr <- (sum(wh$g_out) / sum(wh$h_out)) / (sum(wh$g_none) / sum(wh$h_none))
  set.seed(1); bs <- replicate(2000, { i <- sample(nrow(wh), replace = TRUE); (sum(wh$g_out[i]) / sum(wh$h_out[i])) / (sum(wh$g_none[i]) / sum(wh$h_none[i])) })
  w2 <- data.frame(homes = nrow(wh), hours_5pct_or_more_out = sum(wh$h_out), gaps_2h_in_those_hours = sum(wh$g_out), gaps_2h_per_1000h_outage = signif(1000 * sum(wh$g_out) / sum(wh$h_out), 3),
                   gaps_2h_per_1000h_none = signif(1000 * sum(wh$g_none) / sum(wh$h_none), 3), rate_ratio = signif(rr, 3), lo95 = signif(quantile(bs, 0.025, na.rm = TRUE), 3), hi95 = signif(quantile(bs, 0.975, na.rm = TRUE), 3))
  cat("\n   Within the same homes (homes with at least one hour at 5% or more out; interval from resampling homes):\n"); print(w2, row.names = FALSE)
  write.csv(w2, file.path(odir, "gap_rates_within_home.csv"), row.names = FALSE) }

# ---- 5. B. conditions when the monitor returns -------------------------------------------------------------------
hd <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "date", "out_temp")]
hd <- hd[hd$location_id %in% homes$location_id & is.finite(hd$out_temp), ]; hd$date <- as.Date(hd$date); dbWriteTable(con, "hd", hd)
q("/*gaps*/ CREATE OR REPLACE TABLE gaps AS
     SELECT r.location_id, r.t AS last_before, r.nxt AS first_after, r.gap_h,
            least((SELECT max(c.customers_out) FROM ch c WHERE c.fips = r.fips AND c.h > r.t AND c.h <= r.nxt) / r.customers, 1) AS max_share,
            r.temp_before, r.temp_after, r.temp_after - r.temp_before AS d_temp, r.pm_before, r.pm_after, r.pm_after - r.pm_before AS d_pm, d.out_temp
     FROM risk r LEFT JOIN hd d ON d.location_id = r.location_id AND d.date = CAST(r.t AS DATE)
     WHERE r.gap_h BETWEEN 2 AND 72")
q("/*gapout*/ COPY gaps TO '{OUT}' (FORMAT CSV, HEADER, COMPRESSION GZIP)", OUT = file.path(odir, "gaps.csv.gz"))
gp <- g("SELECT * FROM gaps"); gp$max_share[is.na(gp$max_share)] <- 0
gp$kind <- ifelse(gp$max_share >= 0.05, "county outage (5% or more out)", ifelse(gp$max_share < 0.005, "no outage (under 0.5% out)", NA))
gp$weather <- ifelse(is.na(gp$out_temp), "outdoor temperature unknown", ifelse(gp$out_temp >= 24, "1 hot (24 C or more)", ifelse(gp$out_temp >= 10, "2 mild (10 to 24 C)", "3 cold (under 10 C)")))
gp$length <- ifelse(gp$gap_h <= 5, "1: 2 to 5 h", ifelse(gp$gap_h <= 23, "2: 6 to 23 h", "3: 24 to 72 h"))
mo <- as.integer(format(as.POSIXct(gp$last_before, tz = "UTC"), "%m")); gp$season <- ifelse(mo %in% 5:9, "warm season (May-Sep)", "cool season (Oct-Apr)")
gp <- gp[!is.na(gp$kind), ]
cat("\n", nrow(gp), "gaps of 2 to 72 hours;", sum(grepl("^county", gp$kind)), "of them during a county outage\n")
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA
summ <- function(by) do.call(rbind, lapply(split(gp, gp[by], drop = TRUE), function(z) data.frame(z[1, by, drop = FALSE], gaps = nrow(z), homes = length(unique(z$location_id)), median_gap_h = md(z$gap_h),
  indoor_c_before = md(z$temp_before), change_in_indoor_c = md(z$d_temp), pct_warmer_by_2c = if (sum(is.finite(z$d_temp)) >= MIN_N) round(100 * mean(z$d_temp >= 2, na.rm = TRUE)) else NA,
  pct_cooler_by_2c = if (sum(is.finite(z$d_temp)) >= MIN_N) round(100 * mean(z$d_temp <= -2, na.rm = TRUE)) else NA, change_in_pm25_raw = md(z$d_pm), row.names = NULL)))
t1 <- summ(c("weather", "kind")); t2 <- summ(c("weather", "length", "kind")); t0 <- summ(c("season", "kind"))
cat("\nB. Indoor conditions when the monitor returns, against the 3 hours before it stopped (medians), by season (all gaps):\n"); print(t0, row.names = FALSE)
write.csv(t0, file.path(odir, "after_outage_by_season.csv"), row.names = FALSE)
cat("\n   By outdoor temperature on the day the gap began (known only for homes with a nearby outdoor monitor):\n"); print(t1, row.names = FALSE)
cat("\n   The same by length of gap:\n"); print(t2[t2$weather != "outdoor temperature unknown", ], row.names = FALSE)
grp <- c(split(gp, gp$season), split(gp, gp$weather))
tt <- do.call(rbind, lapply(names(grp), function(nm) { z <- grp[[nm]]; a <- z$d_temp[grepl("^county", z$kind)]; b <- z$d_temp[grepl("^no", z$kind)]; a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (length(a) < MIN_N || length(b) < MIN_N) return(NULL)
  data.frame(group = nm, outage_gaps = length(a), other_gaps = length(b), median_change_outage = signif(median(a), 3), median_change_other = signif(median(b), 3),
             difference = signif(median(a) - median(b), 3), p_wilcoxon = signif(suppressWarnings(wilcox.test(a, b))$p.value, 2)) }))
if (!is.null(tt)) { cat("\n   Change in indoor temperature, outage gaps against other gaps:\n"); print(tt, row.names = FALSE); write.csv(tt, file.path(odir, "after_outage_tests.csv"), row.names = FALSE) }
write.csv(rbind(cbind(length = "all", t1), t2[, c("length", setdiff(names(t2), "length"))]), file.path(odir, "after_outage.csv"), row.names = FALSE)
dbDisconnect(con, shutdown = TRUE)
cat("\nFiles in", odir, "\n"); options(op)
