# =============================================================================
# How good is the AirGradient NOx index at flagging NOx spikes?
# Outdoor AirGradient monitors next to EPA NO2 monitors
#
# The Sensirion SGP41 NOx index is not a concentration: it is 1 at the
# sensor's recent baseline and rises (up to 500) when NOx increases faster
# than its ~12 h learning window adapts. So it is tested here as an EVENT
# detector, against NO2 (and NO, where measured) EXCURSIONS at the EPA monitor:
#   excursion = hourly value minus the median of the previous 24 hours.
#
# Per pair and pooled:
#   - Spearman correlation of the index with NO2 level and with NO2 excursion
#     (lags -2..+2 h)
#   - detection: share of NO2 excursions >= 5/10/20 ppb with index >= 2/3/5/10
#     (hit rate), share of quiet hours (excursion < 2 ppb) with index >= the
#     same thresholds (false alarms), precision, and AUC
#   - by distance (<= 500 m, <= 1 km, <= 2 km) and local hour of day
# Index >= 3 is the threshold used for the gas-cooking signature in script 16.
#
# Downloads (AQS, credentials in R/aqs_credentials.txt): hourly NO2 (42602),
# NO (42601) and NOx (42603) at every AQS NO2 site within max_m of an outdoor
# AirGradient with NOx-index data. Cached in ref/aqs_nox_cache/<site>_<year>.csv;
# ~6 s per request. If credentials or the API are unavailable, the script uses
# whatever is cached plus ref/aqs_hourly.csv.gz (script 03).
#
# Caveats: hourly averages blunt short spikes; outdoor NO2 changes are smaller
# and slower than indoor gas-stove peaks (often 50-300 ppb within minutes), so
# outdoor detection is a conservative test for the indoor use; monitors up to
# 2 km apart see different air.
# Outputs: data/derived/nox/*.csv, figures/fig15_nox_index_vs_no2.png
# Needs DBI + duckdb, jsonlite.
# =============================================================================

library(DBI)
root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
ndir   <- file.path(rdir, "nox"); dir.create(ndir, showWarnings = FALSE)
cache  <- file.path(rdir, "ref", "aqs_nox_cache"); dir.create(cache, recursive = TRUE, showWarnings = FALSE)
figdir <- file.path(root, "figures")
pq     <- file.path(root, "data", "parquet", "*.parquet")
max_m  <- 2000
first_year <- 2022

con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# ---- AQS NO2 monitors near outdoor AirGradients that report a NOx index ------------------------------
td <- tempfile(); dir.create(td); unzip(file.path(rdir, "aqs_monitors.zip"), exdir = td)
mf <- list.files(td, "\\.csv$", full.names = TRUE)[1]
q("CREATE TABLE mon AS
   SELECT DISTINCT printf('%%02d-%%03d-%%04d', CAST(\"State Code\" AS INTEGER), CAST(\"County Code\" AS INTEGER),
                   CAST(\"Site Number\" AS INTEGER)) AS site_id,
          CAST(\"Latitude\" AS DOUBLE) AS lat, CAST(\"Longitude\" AS DOUBLE) AS lon
   FROM read_csv('%s', all_varchar = true)
   WHERE \"Parameter Code\" = '42602' AND regexp_matches(\"State Code\", '^[0-9]+$')
     AND \"Last Sample Date\" >= '%d-01-01'", mf, first_year)
q("CREATE TABLE ag AS
   SELECT s.location_id, s.location_name, s.lat, s.lon, s.model, s.first_utc, s.last_utc
   FROM read_csv('%s', nullstr = 'NA') s
   WHERE s.location_type = 'Outdoor' AND s.lat IS NOT NULL AND s.model_class <> 'indoor'
     AND CAST(s.last_utc AS TIMESTAMP) >= TIMESTAMP '%d-01-01'", file.path(rdir, "ag_sites.csv"), first_year)
q("CREATE TABLE pairs AS
   WITH d AS (
     SELECT a.location_id, m.site_id,
       2 * 6371000 * asin(sqrt(pow(sin(radians(m.lat - a.lat) / 2), 2) +
         cos(radians(a.lat)) * cos(radians(m.lat)) * pow(sin(radians(m.lon - a.lon) / 2), 2))) AS m
     FROM ag a JOIN mon m ON abs(m.lat - a.lat) < 0.05 AND abs(m.lon - a.lon) < 0.07)
   SELECT location_id, arg_min(site_id, m) AS site_id, min(m) AS dist_m FROM d WHERE m <= %d GROUP BY location_id", max_m)
q("CREATE TABLE agh AS
   SELECT p.location_id, h.utc_time, avg(CASE WHEN h.nox_index BETWEEN 1 AND 500 THEN h.nox_index END) AS nox
   FROM read_parquet('%s') h JOIN pairs p USING (location_id)
   WHERE h.utc_time >= TIMESTAMP '%d-01-01'
   GROUP BY p.location_id, h.utc_time HAVING count(h.nox_index) > 0", pq, first_year)
yrs <- g("SELECT p.site_id, min(year(a.utc_time)) AS y0, max(year(a.utc_time)) AS y1
          FROM agh a JOIN pairs p USING (location_id) GROUP BY p.site_id")
cat(sprintf("Outdoor AirGradients with NOx-index data within %d m of an AQS NO2 site: %d (AQS sites: %d)\n",
            max_m, length(unique(g("SELECT DISTINCT location_id FROM agh")$location_id)), nrow(yrs)))

# ---- download NO2 / NO / NOx (cached) ------------------------------------------------------------------
credf <- file.path(root, "R", "aqs_credentials.txt")
if (file.exists(credf) && nrow(yrs)) {
  cred <- read.table(credf, sep = "=", col.names = c("k", "v"), stringsAsFactors = FALSE, strip.white = TRUE)
  em <- cred$v[cred$k == "email"]; ky <- cred$v[cred$k == "key"]
  jobs <- do.call(rbind, lapply(seq_len(nrow(yrs)), function(i) data.frame(site = yrs$site_id[i], year = yrs$y0[i]:yrs$y1[i])))
  todo <- jobs[!file.exists(file.path(cache, sprintf("%s_%d.csv", jobs$site, jobs$year))), ]
  cat("AQS requests to make:", nrow(todo), "of", nrow(jobs), "(about", ceiling(nrow(todo) * 7 / 60), "min)\n")
  for (i in seq_len(nrow(todo))) {
    s <- todo$site[i]; y <- todo$year[i]; p <- strsplit(s, "-")[[1]]
    edate <- if (y == as.integer(format(Sys.Date(), "%Y"))) format(Sys.Date(), "%Y%m%d") else sprintf("%d1231", y)
    url <- sprintf("https://aqs.epa.gov/data/api/sampleData/bySite?email=%s&key=%s&param=42602,42601,42603&bdate=%d0101&edate=%s&state=%s&county=%s&site=%s",
                   em, ky, y, edate, p[1], p[2], p[3])
    txt <- tryCatch(system2("curl", c("-sS", "--max-time", "300", shQuote(url)), stdout = TRUE, stderr = TRUE), error = function(e) "")
    res <- tryCatch(jsonlite::fromJSON(paste(txt, collapse = "\n")), error = function(e) NULL)
    st <- if (is.null(res)) "no response" else res$Header$status[1]
    n <- 0
    if (!is.null(res) && is.data.frame(res$Data) && nrow(res$Data)) {
      d <- res$Data[res$Data$sample_duration == "1 HOUR",
                    c("parameter_code", "poc", "date_gmt", "time_gmt", "sample_measurement")]
      n <- nrow(d); write.csv(d, file.path(cache, sprintf("%s_%d.csv", s, y)), row.names = FALSE)
    } else if (identical(st, "No data matched your selection")) {
      write.csv(data.frame(), file.path(cache, sprintf("%s_%d.csv", s, y)), row.names = FALSE)
    }
    cat(sprintf("  [%3d/%d] %s %d  %-28s %6d rows\n", i, nrow(todo), s, y, substr(st, 1, 28), n))
    Sys.sleep(6)
  }
} else cat("No AQS credentials found - using cached data only\n")

# combine cache (+ NO2 already downloaded by script 03)
fs <- list.files(cache, "\\.csv$", full.names = TRUE); fs <- fs[file.size(fs) > 10]
ref <- do.call(rbind, lapply(fs, function(f) {
  d <- read.csv(f, colClasses = "character"); if (!nrow(d)) return(NULL)
  data.frame(site_id = sub("_[0-9]{4}\\.csv$", "", basename(f)), param = d$parameter_code, poc = d$poc,
             utc_time = paste(d$date_gmt, d$time_gmt), value = as.numeric(d$sample_measurement))
}))
f03 <- file.path(rdir, "ref", "aqs_hourly.csv.gz")
if (file.exists(f03)) {
  o <- read.csv(f03, colClasses = "character"); o <- o[o$parameter_code == "42602", ]
  o <- data.frame(site_id = o$site_id, param = o$parameter_code, poc = o$poc,
                  utc_time = substr(o$utc_time, 1, 16), value = as.numeric(o$value))
  ref <- rbind(ref, o)
}
if (is.null(ref) || !nrow(ref)) stop("No AQS NO2 data available")
ref <- ref[!is.na(ref$value), ]
ref$utc_time <- paste0(substr(ref$utc_time, 1, 16), ":00")
ref <- ref[!duplicated(ref[, c("site_id", "param", "poc", "utc_time")]), ]
duckdb::duckdb_register(con, "ref_raw", ref)

# one POC per site and parameter (most hours); NO2 and NO side by side; excursions vs prior-24 h median
q("CREATE TABLE refh AS
   WITH best AS (SELECT site_id, param, arg_max(poc, n) AS poc FROM
                  (SELECT site_id, param, poc, count(*) AS n FROM ref_raw GROUP BY ALL) GROUP BY site_id, param),
   r AS (SELECT r.site_id, CAST(r.utc_time AS TIMESTAMP) AS utc_time,
           max(CASE WHEN r.param = '42602' THEN CAST(r.value AS DOUBLE) END) AS no2,
           max(CASE WHEN r.param = '42601' THEN CAST(r.value AS DOUBLE) END) AS no_ppb
         FROM ref_raw r JOIN best b USING (site_id, param, poc) GROUP BY r.site_id, r.utc_time)
   SELECT *,
     no2 - median(no2) OVER (PARTITION BY site_id ORDER BY utc_time
                             RANGE BETWEEN INTERVAL 24 HOUR PRECEDING AND INTERVAL 1 HOUR PRECEDING) AS no2_exc,
     no_ppb - median(no_ppb) OVER (PARTITION BY site_id ORDER BY utc_time
                             RANGE BETWEEN INTERVAL 24 HOUR PRECEDING AND INTERVAL 1 HOUR PRECEDING) AS no_exc
   FROM r")
q("CREATE TABLE ph AS
   SELECT a.location_id, p.site_id, p.dist_m, a.utc_time, a.nox,
     lag(a.nox, 1) OVER w AS nox_m1, lead(a.nox, 1) OVER w AS nox_p1,
     r.no2, r.no2_exc, r.no_ppb, r.no_exc
   FROM agh a JOIN pairs p USING (location_id)
   JOIN refh r ON r.site_id = p.site_id AND r.utc_time = a.utc_time
   WINDOW w AS (PARTITION BY a.location_id ORDER BY a.utc_time)")
q("ALTER TABLE ph ADD COLUMN lh INTEGER")
q("UPDATE ph SET lh = hour(utc_time + to_hours(CAST(round((SELECT lon FROM ag WHERE ag.location_id = ph.location_id) / 15) AS INTEGER)))")
x <- g("SELECT * FROM ph WHERE no2 IS NOT NULL AND no2_exc IS NOT NULL AND nox IS NOT NULL")
dbDisconnect(con, shutdown = TRUE)
unlink(td, recursive = TRUE)
x$tier <- cut(x$dist_m, c(-1, 500, 1000, 2000), c("<= 500 m", "500 m - 1 km", "1 - 2 km"))

# ---- metrics ----------------------------------------------------------------------------------------------------
auc <- function(score, pos, neg) {             # P(score of a positive hour > a negative hour), ties half
  s1 <- score[pos & !is.na(score)]; s0 <- score[neg & !is.na(score)]
  if (length(s1) < 10 || length(s0) < 10) return(NA)
  r <- rank(c(s1, s0)); n1 <- as.numeric(length(s1)); n0 <- as.numeric(length(s0)); (sum(r[seq_along(s1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
sp <- function(a, b) { ok <- !is.na(a) & !is.na(b); if (sum(ok) < 50) NA else suppressWarnings(cor(a[ok], b[ok], method = "spearman")) }
detect <- function(d, E = 10, T = 3) {
  d <- d[!is.na(d$nox) & !is.na(d$no2_exc), ]
  pos <- d$no2_exc >= E; neg <- d$no2_exc < 2; flag <- d$nox >= T
  c(hours = nrow(d), no2_events = sum(pos), hit = mean(flag[pos]), false_alarm = mean(flag[neg]),
    precision = if (sum(flag) > 0) mean(d$no2_exc[flag] >= E) else NA,
    base_rate = mean(pos), auc = auc(d$nox, pos, neg))
}
per <- do.call(rbind, lapply(split(x, x$location_id), function(d) {
  m <- detect(d)
  data.frame(location_id = d$location_id[1], site_id = d$site_id[1], dist_m = round(d$dist_m[1]), tier = d$tier[1],
             hours = nrow(d), rho_level = sp(d$nox, d$no2), rho_exc = sp(d$nox, d$no2_exc), rho_no_exc = sp(d$nox, d$no_exc),
             no2_events = m["no2_events"], hit = m["hit"], false_alarm = m["false_alarm"], precision = m["precision"],
             auc = m["auc"], pct_hours_index_ge3 = 100 * mean(d$nox >= 3), row.names = NULL)
}))
per <- per[per$hours >= 500, ]
num <- sapply(per, is.numeric); per[num] <- lapply(per[num], function(v) round(v, 3))
write.csv(per, file.path(ndir, "nox_index_by_sensor.csv"), row.names = FALSE)
x <- x[x$location_id %in% per$location_id, ]

grid <- expand.grid(E = c(5, 10, 20), T = c(2, 3, 5, 10))
pooled <- cbind(grid, t(mapply(function(E, T) detect(x, E, T), grid$E, grid$T)))
pooled[, -(1:2)] <- round(pooled[, -(1:2)], 3)
write.csv(pooled, file.path(ndir, "nox_index_detection_pooled.csv"), row.names = FALSE)
lags <- data.frame(lag_h = c(-1, 0, 1), rho = c(sp(x$nox_m1, x$no2_exc), sp(x$nox, x$no2_exc), sp(x$nox_p1, x$no2_exc)))
tiers <- do.call(rbind, lapply(split(x, x$tier, drop = TRUE), function(d) {
  m <- detect(d); data.frame(tier = d$tier[1], sensors = length(unique(d$location_id)), hours = nrow(d),
                             rho_exc = round(sp(d$nox, d$no2_exc), 3), hit = round(m["hit"], 3),
                             false_alarm = round(m["false_alarm"], 3), auc = round(m["auc"], 3), row.names = NULL) }))
diurnal <- aggregate(cbind(nox = x$nox, no2_exc = x$no2_exc, no2 = x$no2), list(local_hour = x$lh), mean, na.rm = TRUE)
write.csv(diurnal, file.path(ndir, "nox_index_diurnal.csv"), row.names = FALSE)

# ---- figure ---------------------------------------------------------------------------------------------------------
col_ag <- "#2a78d6"; col_ref <- "#eb6834"; col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"
png(file.path(figdir, "fig15_nox_index_vs_no2.png"), width = 2200, height = 950, res = 170)
par(bg = col_bg, fg = col_axis, col.axis = col_muted, col.lab = col_ink2, family = "sans", las = 1, tcl = -0.25,
    mgp = c(2.4, 0.5, 0), mfrow = c(1, 2), mar = c(4.6, 4.6, 3, 4.6))
# (a) hit rate vs false-alarm rate for each index threshold, by NO2 excursion size
plot(NA, xlim = c(0, max(pooled$false_alarm, 0.05, na.rm = TRUE) * 1.1), ylim = c(0, 1),
     xlab = "False alarms: share of quiet hours flagged", ylab = "Hit rate: share of NO2 rises flagged")
abline(0, 1, col = col_grid, lty = 2)
cols <- c(`5` = col_muted, `10` = col_ag, `20` = col_ref)
for (E in c(5, 10, 20)) {
  p <- pooled[pooled$E == E, ]; p <- p[order(p$T), ]
  lines(p$false_alarm, p$hit, col = cols[as.character(E)], lwd = 2, type = "b", pch = 19)
  text(p$false_alarm, p$hit, paste0(">=", p$T), pos = 4, cex = 0.65, col = col_ink2)
}
legend("topleft", paste("NO2 rise >=", c(5, 10, 20), "ppb"), col = cols, lwd = 2, pch = 19, bty = "n", cex = 0.8,
       text.col = col_ink2, title = "Labels = index threshold", title.col = col_ink2)
mtext(sprintf("%d sensors, %s paired hours", nrow(per), format(nrow(x), big.mark = ",")), side = 3, line = 1, cex = 0.8, col = col_ink)
# (b) diurnal profile
yr <- range(diurnal$nox, na.rm = TRUE); yr[2] <- yr[2] + 0.3 * diff(yr)
plot(diurnal$local_hour, diurnal$nox, type = "l", lwd = 2, col = col_ag, xlab = "Local hour (standard time)", ylim = yr,
     ylab = "Mean NOx index", xaxt = "n")
axis(1, at = seq(0, 23, 3))
par(new = TRUE)
yr2 <- range(diurnal$no2_exc, na.rm = TRUE); yr2[2] <- yr2[2] + 0.3 * diff(yr2)
plot(diurnal$local_hour, diurnal$no2_exc, type = "l", lwd = 2, col = col_ref, axes = FALSE, xlab = "", ylab = "", ylim = yr2)
axis(4, col.axis = col_ref); mtext("Mean NO2 rise vs previous 24 h (ppb)", side = 4, line = 2.6, col = col_ref, las = 0)
legend("topleft", c("AirGradient NOx index", "EPA NO2 rise"), col = c(col_ag, col_ref), lwd = 2, bty = "n", cex = 0.8, text.col = col_ink2)
invisible(dev.off())

# ---- console ----------------------------------------------------------------------------------------------------------
cat(sprintf("\nPairs evaluated (>= 500 hours): %d sensors at %d AQS sites | %s paired hours | NO from AQS at %d sites\n",
            nrow(per), length(unique(per$site_id)), format(nrow(x), big.mark = ","), length(unique(x$site_id[!is.na(x$no_ppb)]))))
cat("\nPer sensor, median [range]:\n")
for (v in c("rho_level", "rho_exc", "rho_no_exc", "hit", "false_alarm", "precision", "auc", "pct_hours_index_ge3"))
  cat(sprintf("  %-20s %6.3f  [%s to %s]\n", v, median(per[[v]], na.rm = TRUE), min(per[[v]], na.rm = TRUE), max(per[[v]], na.rm = TRUE)))
cat("\nPooled detection (E = NO2 rise in ppb; T = index threshold; hit/false alarm/precision as shares):\n")
print(pooled, row.names = FALSE)
cat("\nSpearman, index vs NO2 rise, by index lag (h; +1 = index one hour later):\n"); print(lags, row.names = FALSE)
cat("\nBy distance:\n"); print(tiers, row.names = FALSE)
cat("\nPeak local hour: NOx index", diurnal$local_hour[which.max(diurnal$nox)], "| NO2 rise", diurnal$local_hour[which.max(diurnal$no2_exc)], "\n")
cat("\nFiles in", ndir, "| figure fig15 in", figdir, "\n")
