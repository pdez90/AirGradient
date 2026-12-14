# 53_purpleair_outages.R
# Power outages and indoor temperature, with PurpleAir indoor sensors (several thousand across the United States,
# 2019 to August 2025): the same analysis as script 48, with enough sensors to look at outages in hot weather.
#
# A sensor needs mains power and Wi-Fi, so it is silent during its own outage. As in script 48:
#   A. Do gaps in a sensor's record start more often when its county has many customers without power?
#   B. For gaps of 2 to 72 hours that coincide with a county outage: how much warmer or cooler is the room when the
#      sensor returns than just before it stopped, compared with gaps of similar length and time of day with no
#      outage nearby, in hot, mild and cold weather?
#
# Data
#   PurpleAir hourly files already on this computer (~/Downloads/PurpleAir_EPA): <year>_<month>_purpleair_conus_
#     indoor_temperature.txt and ..._outdoor_temperature.txt. "Indoor" is the owner's own label.
#     PurpleAir's temperature sensor sits inside the case and reads warm; only CHANGES in indoor temperature are used.
#     After a power cut the case starts cold, so the first hour back can read low: results are also given for hours 2-4.
#     Outdoor temperature for a county-day is the mean of its outdoor PurpleAir sensors minus 4.4 C (8 F), the usual
#     correction for that self-heating; it is only used to sort days into hot, mild and cold.
#   EAGLE-I county outages every 15 minutes (as script 48), this time for every county, 2019-2025.
#   County boundaries: Census Bureau cartographic boundary file (cb_2023_us_county_500k).
#
# First run: leave TEST at TRUE (two months of sensors, one year of outages) to check it works; then set it to FALSE.
# The full run reads about 35 GB of text and downloads about 9 GB; allow a few hours. Finished months are kept.
# Outputs: data/derived/outages/purpleair/  (monthly parquet files, sensor-to-county table, county-hour outages)
#          data/derived/outages/pa_{coverage, gap_rates, gap_rates_within_sensor, after_outage, after_outage_adjusted}.csv
# Needs DBI, duckdb and sf.

suppressPackageStartupMessages({ library(DBI); library(duckdb); library(sf) })
root <- path.expand("~/Downloads/AirGradient"); padir <- path.expand("~/Downloads/PurpleAir_EPA")
odir <- file.path(root, "data", "derived", "outages"); wdir <- file.path(odir, "purpleair"); for (p in c(odir, wdir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 220); MIN_N <- 10
TEST <- FALSE          # TRUE = two months of sensors and one year of outages, for a quick check
YEARS <- if (TEST) 2024 else 2019:2025
MONTHS <- if (TEST) c("2024_07", "2024_08") else as.vector(outer(2019:2025, sprintf("%02d", 1:12), paste, sep = "_"))
URL <- c("2019" = "42547885", "2020" = "42547894", "2021" = "42547891", "2022" = "42547897", "2023" = "44574907", "2024" = "53581661", "2025" = "62164877", MCC = "42547708")
URL[] <- paste0("https://ndownloader.figshare.com/files/", URL)
COUNTY <- "https://www2.census.gov/geo/tiger/GENZ2023/shp/cb_2023_us_county_500k.zip"

con <- dbConnect(duckdb(), dbdir = file.path(wdir, if (TEST) "work_test.duckdb" else "work.duckdb"))     # on disk, so large tables do not need to fit in memory
q <- function(sql, ...) { a <- list(...); for (k in names(a)) sql <- gsub(paste0("{", k, "}"), a[[k]], sql, fixed = TRUE); invisible(dbExecute(con, sql)) }
g <- function(sql) dbGetQuery(con, sql)
fetch <- function(url, dest) { code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "7200", "-w", shQuote("%{http_code}"), "-o", shQuote(dest), shQuote(url)), stdout = TRUE, stderr = TRUE))
  if (!identical(tail(code, 1), "200")) { unlink(dest); stop("download failed (HTTP ", tail(code, 1), "): ", url) } }
PARSE <- "SELECT CAST(\"STATION(-)\" AS BIGINT) AS station, strptime(substr(\"Timestamp(UTC)\", 1, 19), '%Y-%m-%dT%H:%M:%S') AS ts, TRY_CAST(\"temperature_hourly(C)\" AS DOUBLE) AS temp,
          TRY_CAST(\"LONGITUDE(deg)\" AS DOUBLE) AS lon, TRY_CAST(\"LATITUDE(deg)\" AS DOUBLE) AS lat FROM read_csv('{FILE}', delim = '\\t', header = true, all_varchar = true, ignore_errors = true, quote = '')"

# ---- 1. PurpleAir monthly files -> compact parquet ---------------------------------------------------------------
for (m in MONTHS) {
  fi <- file.path(padir, paste0(m, "_purpleair_conus_indoor_temperature.txt")); pi <- file.path(wdir, paste0("indoor_", m, ".parquet"))
  fo <- file.path(padir, paste0(m, "_purpleair_conus_outdoor_temperature.txt")); po <- file.path(wdir, paste0("outdoor_", m, ".parquet"))
  if (file.exists(fi) && !file.exists(pi)) { cat("reading", basename(fi), "\n")
    q(paste0("/*pa_in*/ COPY (SELECT station, date_trunc('hour', ts) AS t, avg(temp) AS temp, any_value(lon) AS lon, any_value(lat) AS lat FROM (", PARSE, ")
       WHERE temp BETWEEN 0 AND 60 AND ts IS NOT NULL AND station IS NOT NULL GROUP BY 1, 2) TO '{OUT}' (FORMAT parquet)"), FILE = fi, OUT = paste0(pi, ".tmp")); file.rename(paste0(pi, ".tmp"), pi) }
  if (file.exists(fo) && !file.exists(po)) { cat("reading", basename(fo), "\n")
    q(paste0("/*pa_out*/ COPY (SELECT station, CAST(ts AS DATE) AS d, avg(temp) AS temp, any_value(lon) AS lon, any_value(lat) AS lat, count(*) AS n FROM (", PARSE, ")
       WHERE temp BETWEEN -40 AND 60 AND ts IS NOT NULL AND station IS NOT NULL GROUP BY 1, 2 HAVING count(*) >= 18) TO '{OUT}' (FORMAT parquet)"), FILE = fo, OUT = paste0(po, ".tmp")); file.rename(paste0(po, ".tmp"), po) }
}
pin <- file.path(wdir, paste0("indoor_", MONTHS, ".parquet")); pin <- pin[file.exists(pin)]; pout <- file.path(wdir, paste0("outdoor_", MONTHS, ".parquet")); pout <- pout[file.exists(pout)]
if (!length(pin)) stop("no PurpleAir indoor temperature files were found in ", padir)
lst <- function(x) paste0("'", x, "'", collapse = ", ")

# ---- 2. sensors -> counties ----------------------------------------------------------------------------------------
cz <- file.path(wdir, "cb_2023_us_county_500k.zip"); if (!file.exists(cz)) { cat("downloading county boundaries ...\n"); fetch(COUNTY, cz) }
cd <- file.path(wdir, "county_shp"); if (!dir.exists(cd)) unzip(cz, exdir = cd)
cty <- st_transform(st_read(cd, quiet = TRUE)[, "GEOID"], 4326)
to_county <- function(files) { s <- g(sprintf("/*st*/ SELECT station, median(lon) AS lon, median(lat) AS lat, count(*) AS n FROM read_parquet([%s]) GROUP BY 1", lst(files))); s <- s[is.finite(s$lon) & is.finite(s$lat), ]
  p <- st_as_sf(s, coords = c("lon", "lat"), crs = 4326); old <- suppressMessages(sf_use_s2(FALSE)); j <- suppressMessages(suppressWarnings(st_join(p, cty, join = st_within, left = TRUE))); suppressMessages(sf_use_s2(old))
  j <- j[!duplicated(j$station), ]; data.frame(location_id = j$station, fips = j$GEOID, lon = s$lon[match(j$station, s$station)], stringsAsFactors = FALSE)[!is.na(j$GEOID), ] }
homes <- to_county(pin); dbWriteTable(con, "homes", homes, overwrite = TRUE)
cat(nrow(homes), "indoor sensors in", length(unique(homes$fips)), "counties\n")
if (length(pout)) { ost <- to_county(pout); dbWriteTable(con, "ost", ost, overwrite = TRUE)
  q("/*hd*/ CREATE OR REPLACE TABLE hd AS SELECT s.fips, o.d AS date, avg(o.temp) - 4.4 AS out_temp, count(*) AS sensors FROM read_parquet([{FILES}]) o JOIN ost s ON s.location_id = o.station GROUP BY 1, 2", FILES = lst(pout))
} else q("CREATE OR REPLACE TABLE hd (fips VARCHAR, date DATE, out_temp DOUBLE, sensors BIGINT)")

# ---- 3. county outages, every county ---------------------------------------------------------------------------------
mf <- file.path(odir, "MCC.csv"); if (!file.exists(mf)) fetch(URL[["MCC"]], mf)
mcc <- read.csv(mf, stringsAsFactors = FALSE, colClasses = "character"); names(mcc) <- tolower(names(mcc)); fc <- grep("fips", names(mcc), value = TRUE)[1]; cc <- grep("customer", names(mcc), value = TRUE)[1]
mcc <- suppressWarnings(data.frame(fips = sprintf("%05d", as.integer(mcc[[fc]])), customers = as.numeric(mcc[[cc]]))); mcc <- mcc[is.finite(mcc$customers) & mcc$customers > 0 & !grepl("NA", mcc$fips), ]
dbWriteTable(con, "mcc", mcc, overwrite = TRUE)
for (y in YEARS) { cf <- file.path(wdir, sprintf("county_hour_all_%d.parquet", y)); if (file.exists(cf)) next
  raw <- file.path(wdir, sprintf("eaglei_outages_%d.csv", y)); cat("downloading outages for", y, "(over 1 GB) ...\n"); fetch(URL[[as.character(y)]], raw)
  hdr <- tolower(strsplit(gsub('"', "", readLines(raw, 1)), ",")[[1]]); col <- intersect(c("customers_out", "sum"), hdr)[1]; if (is.na(col)) stop("unexpected columns in the ", y, " outage file: ", paste(hdr, collapse = ", "))
  q("/*cty*/ COPY (SELECT fips, date_trunc('hour', ts) AS h, max(co) AS customers_out
       FROM (SELECT lpad(CAST(TRY_CAST(fips_code AS INTEGER) AS VARCHAR), 5, '0') AS fips, TRY_CAST({COL} AS DOUBLE) AS co,
                    coalesce(try_strptime(run_start_time, '%Y-%m-%d %H:%M:%S'), try_strptime(run_start_time, '%m/%d/%y %H:%M'), try_strptime(run_start_time, '%m/%d/%Y %H:%M'), try_strptime(run_start_time, '%Y-%m-%dT%H:%M:%S')) AS ts
             FROM read_csv('{FILE}', all_varchar = true, header = true))
       WHERE co > 0 AND ts IS NOT NULL AND fips IS NOT NULL GROUP BY 1, 2) TO '{OUT}' (FORMAT parquet)", COL = col, FILE = raw, OUT = cf); unlink(raw) }
q("/*ch*/ CREATE OR REPLACE TABLE ch AS SELECT fips, h, customers_out FROM read_parquet([{FILES}])", FILES = lst(file.path(wdir, sprintf("county_hour_all_%d.parquet", YEARS))))
q("/*cy*/ CREATE OR REPLACE TABLE cy AS SELECT DISTINCT fips, year(h) AS yr FROM ch")

# ---- 4. the sensors' hourly record, gaps, and the county outage share ---------------------------------------------
q("/*seq*/ CREATE OR REPLACE TABLE seq AS
     SELECT station AS location_id, t, temp, lead(t) OVER w AS nxt,
            avg(temp) OVER (w ROWS BETWEEN 2 PRECEDING AND CURRENT ROW) AS temp_before, avg(temp) OVER (w ROWS BETWEEN 1 FOLLOWING AND 3 FOLLOWING) AS temp_after,
            avg(temp) OVER (w ROWS BETWEEN 2 FOLLOWING AND 4 FOLLOWING) AS temp_after_late
     FROM read_parquet([{FILES}]) WHERE station IN (SELECT location_id FROM homes) WINDOW w AS (PARTITION BY station ORDER BY t)", FILES = lst(pin))
q("/*risk*/ CREATE OR REPLACE TABLE risk AS
     SELECT s.location_id, s.t, s.nxt, date_diff('hour', s.t, s.nxt) - 1 AS gap_h, hm.fips, hm.lon, m.customers,
            least(coalesce(c.customers_out, 0) / m.customers, 1) AS share, s.temp_before, s.temp_after, s.temp_after_late
     FROM seq s JOIN homes hm USING (location_id) JOIN mcc m USING (fips)
          JOIN cy ON cy.fips = hm.fips AND cy.yr = year(s.t + INTERVAL 1 HOUR)
          LEFT JOIN ch c ON c.fips = hm.fips AND c.h = s.t + INTERVAL 1 HOUR
     WHERE s.nxt IS NOT NULL")
BAND <- "CASE WHEN share = 0 THEN '1 none' WHEN share < 0.01 THEN '2 under 1%' WHEN share < 0.05 THEN '3 1 to 5%' WHEN share < 0.20 THEN '4 5 to 20%' ELSE '5 20% or more' END"
cov <- g("/*cov*/ SELECT count(DISTINCT location_id) AS sensors, count(DISTINCT fips) AS counties, count(*) AS sensor_hours, min(t) AS first_hour, max(t) AS last_hour,
            round(100.0 * avg(CASE WHEN share >= 0.05 THEN 1 ELSE 0 END), 3) AS pct_hours_5pct_out, sum(CASE WHEN gap_h >= 2 THEN 1 ELSE 0 END) AS gaps_2h_or_more FROM risk")
cat("\nCoverage:\n"); print(cov, row.names = FALSE); write.csv(cov, file.path(odir, "pa_coverage.csv"), row.names = FALSE)

ra <- g(sprintf("/*rate*/ SELECT %s AS county_customers_out, count(*) AS sensor_hours, count(DISTINCT location_id) AS sensors,
            sum(CASE WHEN gap_h >= 2 THEN 1 ELSE 0 END) AS gaps_2h, sum(CASE WHEN gap_h >= 6 THEN 1 ELSE 0 END) AS gaps_6h, sum(CASE WHEN gap_h >= 24 THEN 1 ELSE 0 END) AS gaps_24h FROM risk GROUP BY 1 ORDER BY 1", BAND))
for (v in c("gaps_2h", "gaps_6h", "gaps_24h")) { r <- 1000 * ra[[v]] / ra$sensor_hours; ra[[paste0(v, "_per_1000h")]] <- signif(r, 3); ra[[paste0(v, "_rate_ratio")]] <- signif(r / r[1], 3) }
cat("\nA. Gaps in the sensor record by the share of county customers without power in the next hour (rate ratio is against 'none'):\n"); print(ra, row.names = FALSE)
write.csv(ra, file.path(odir, "pa_gap_rates.csv"), row.names = FALSE)
wh <- g("/*within*/ SELECT location_id, sum(CASE WHEN share >= 0.05 THEN 1 ELSE 0 END) AS h_out, sum(CASE WHEN share >= 0.05 AND gap_h >= 2 THEN 1 ELSE 0 END) AS g_out,
            sum(CASE WHEN share = 0 THEN 1 ELSE 0 END) AS h_none, sum(CASE WHEN share = 0 AND gap_h >= 2 THEN 1 ELSE 0 END) AS g_none FROM risk GROUP BY 1 HAVING h_out >= 1 AND h_none >= 500")
if (nrow(wh) >= MIN_N && sum(wh$g_none) > 0) { rr <- function(i) (sum(wh$g_out[i]) / sum(wh$h_out[i])) / (sum(wh$g_none[i]) / sum(wh$h_none[i])); set.seed(1); bs <- replicate(1000, rr(sample(nrow(wh), replace = TRUE)))
  w2 <- data.frame(sensors = nrow(wh), hours_5pct_or_more_out = sum(wh$h_out), gaps_2h_in_those_hours = sum(wh$g_out), rate_ratio = signif(rr(seq_len(nrow(wh))), 3), lo95 = signif(quantile(bs, 0.025, na.rm = TRUE), 3), hi95 = signif(quantile(bs, 0.975, na.rm = TRUE), 3))
  cat("\n   Within the same sensors (interval from resampling sensors):\n"); print(w2, row.names = FALSE); write.csv(w2, file.path(odir, "pa_gap_rates_within_sensor.csv"), row.names = FALSE) }

# ---- 5. B. the room when the sensor returns ----------------------------------------------------------------------------
q("/*gaps*/ CREATE OR REPLACE TABLE gaps AS
     SELECT r.location_id, r.t AS last_before, r.nxt AS first_after, r.gap_h, hour(r.t + to_hours(CAST(round(r.lon / 15) AS INTEGER))) AS start_hour_approx,
            least((SELECT max(c.customers_out) FROM ch c WHERE c.fips = r.fips AND c.h > r.t AND c.h <= r.nxt) / r.customers, 1) AS max_share,
            r.temp_before, r.temp_after, r.temp_after - r.temp_before AS d_temp, r.temp_after_late - r.temp_before AS d_temp_late, d.out_temp
     FROM risk r LEFT JOIN hd d ON d.fips = r.fips AND d.date = CAST(r.t AS DATE)
     WHERE r.gap_h BETWEEN 2 AND 72")
gp <- g("SELECT * FROM gaps"); gp$max_share[is.na(gp$max_share)] <- 0; gp <- gp[is.finite(gp$d_temp) & abs(gp$d_temp) < 25, ]
gp$kind <- ifelse(gp$max_share >= 0.05, "county outage (5% or more out)", ifelse(gp$max_share < 0.005, "no outage (under 0.5% out)", NA)); gp <- gp[!is.na(gp$kind), ]
gp$weather <- ifelse(is.na(gp$out_temp), "outdoor temperature unknown", ifelse(gp$out_temp >= 24, "1 hot (24 C or more)", ifelse(gp$out_temp >= 10, "2 mild (10 to 24 C)", "3 cold (under 10 C)")))
gp$length <- ifelse(gp$gap_h <= 5, "1: 2 to 5 h", ifelse(gp$gap_h <= 23, "2: 6 to 23 h", "3: 24 to 72 h"))
cat("\n", nrow(gp), "gaps of 2 to 72 hours;", sum(grepl("^county", gp$kind)), "of them during a county outage;", sum(grepl("^county", gp$kind) & grepl("hot", gp$weather)), "of those on hot days\n")
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA; pc <- function(k) if (length(k) >= MIN_N) round(100 * mean(k)) else NA
summ <- function(by) do.call(rbind, lapply(split(gp, gp[by], drop = TRUE), function(z) data.frame(z[1, by, drop = FALSE], gaps = nrow(z), sensors = length(unique(z$location_id)), median_gap_h = md(z$gap_h),
  change_in_indoor_c_median = md(z$d_temp), change_in_indoor_c_mean = if (nrow(z) >= MIN_N) signif(mean(z$d_temp), 3) else NA, pct_warmer_by_2c = pc(z$d_temp >= 2), pct_warmer_by_4c = pc(z$d_temp >= 4), pct_cooler_by_2c = pc(z$d_temp <= -2), row.names = NULL)))
t1 <- summ(c("weather", "kind")); t2 <- summ(c("weather", "length", "kind"))
cat("\nB. Change in indoor temperature from the 3 hours before the gap to the 3 hours after it:\n"); print(t1, row.names = FALSE)
cat("\n   By length of gap:\n"); print(t2[t2$weather != "outdoor temperature unknown", ], row.names = FALSE)
write.csv(rbind(cbind(length = "all", t1), t2[, c("length", setdiff(names(t2), "length"))]), file.path(odir, "pa_after_outage.csv"), row.names = FALSE)
# the same, allowing for gap length and time of day (indoor temperature has a daily cycle); standard errors allow for repeated gaps at a sensor
adj <- do.call(rbind, lapply(c("d_temp", "d_temp_late"), function(yv) do.call(rbind, lapply(split(gp, gp$weather), function(z) { z$out <- as.numeric(grepl("^county", z$kind)); z$y <- z[[yv]]; z <- z[is.finite(z$y) & abs(z$y) < 25, ]
  if (sum(z$out) < MIN_N || sum(1 - z$out) < MIN_N) return(NULL)
  z$lg <- log(z$gap_h); z$hr <- factor(z$start_hour_approx %/% 4); f <- lm(y ~ out + lg + hr, z); X <- model.matrix(f); u <- residuals(f); S <- rowsum(X * u, z$location_id)
  V <- solve(crossprod(X)) %*% crossprod(S) %*% solve(crossprod(X)) * nrow(S) / (nrow(S) - 1); b <- coef(f)[["out"]]; se <- sqrt(V["out", "out"])
  data.frame(hours_after_return = if (yv == "d_temp") "first 3 hours" else "hours 2 to 4 (skips the sensor's warm-up hour)", weather = z$weather[1], outage_gaps = sum(z$out), other_gaps = sum(1 - z$out), sensors = length(unique(z$location_id)),
             extra_change_in_indoor_c_after_outage = signif(b, 3), lo95 = signif(b - 1.96 * se, 3), hi95 = signif(b + 1.96 * se, 3), p = signif(2 * pnorm(-abs(b / se)), 2)) }))))
# long outages only: gaps of 6 hours or more
adj6 <- do.call(rbind, lapply(split(gp[gp$gap_h >= 6, ], gp$weather[gp$gap_h >= 6]), function(z) { z$out <- as.numeric(grepl("^county", z$kind)); z$y <- z$d_temp_late; z <- z[is.finite(z$y) & abs(z$y) < 25, ]
  if (sum(z$out) < MIN_N || sum(1 - z$out) < MIN_N) return(NULL)
  z$lg <- log(z$gap_h); z$hr <- factor(z$start_hour_approx %/% 4); f <- lm(y ~ out + lg + hr, z); X <- model.matrix(f); u <- residuals(f); S <- rowsum(X * u, z$location_id)
  V <- solve(crossprod(X)) %*% crossprod(S) %*% solve(crossprod(X)) * nrow(S) / (nrow(S) - 1); b <- coef(f)[["out"]]; se <- sqrt(V["out", "out"])
  data.frame(hours_after_return = "hours 2 to 4, gaps of 6 h or more only", weather = z$weather[1], outage_gaps = sum(z$out), other_gaps = sum(1 - z$out), sensors = length(unique(z$location_id)),
             extra_change_in_indoor_c_after_outage = signif(b, 3), lo95 = signif(b - 1.96 * se, 3), hi95 = signif(b + 1.96 * se, 3), p = signif(2 * pnorm(-abs(b / se)), 2)) }))
adj <- rbind(adj, adj6)
if (!is.null(adj)) { cat("\n   Extra change after outage gaps, adjusted for gap length and time of day:\n"); print(adj, row.names = FALSE); write.csv(adj, file.path(odir, "pa_after_outage_adjusted.csv"), row.names = FALSE) }
dbDisconnect(con, shutdown = TRUE)
cat("\nFiles in", odir, "\n"); options(op)
