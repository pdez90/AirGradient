# =============================================================================
# AirGradient PM2.5 vs government reference monitors OUTSIDE the US (OpenAQ)
# Europe (EEA stations), Canada (NAPS), Thailand (PCD), rest of world
#
# 1. Reference monitors: OpenAQ v3 /locations with monitor=true and PM2.5
#    (parameters_id=2), queried in 1-degree tiles around outdoor AirGradients
#    outside the US; pairs = AirGradient within max_m of a monitor.
# 2. Reference daily means: /v3/sensors/{id}/days (local calendar days; kept
#    when >= 75% of hours present). AirGradient daily means over exactly the
#    same UTC window, >= 18 hours, raw and with the EPA correction (as in 06/07).
# 3. Evaluation on 24-h pairs as in 07: R2, slope, intercept, RMSE, NRMSE,
#    bias; EPA base-testing targets; per sensor, per region, pooled; and a
#    region-specific fit ref = a*raw + b*RH + c (leave-one-sensor-out).
#
# API: https://api.openaq.org/v3, key in R/openaq_key.txt (header X-API-Key).
# Limits 60 requests/min, 2,000/h: the script waits ~1.1 s between calls and
# backs off on HTTP 429. Every reply is cached under data/derived/openaq/cache,
# so an interrupted run resumes where it stopped.
# Outputs: data/derived/openaq/{ref_locations, pairs, daily_pairs, eval_by_sensor,
#          eval_by_region}.csv; figures/fig17_global_eval.png
# Needs DBI + duckdb, jsonlite.
# =============================================================================

library(DBI)
if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite", repos = "https://cloud.r-project.org")
root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
odir   <- file.path(rdir, "openaq"); cache <- file.path(odir, "cache")
dir.create(file.path(cache, "tiles"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cache, "days_v2"), recursive = TRUE, showWarnings = FALSE)
figdir <- file.path(root, "figures")
pq     <- file.path(root, "data", "parquet", "*.parquet")
max_m  <- 2000
key    <- trimws(readLines(file.path(root, "R", "openaq_key.txt"), warn = FALSE)[1])
api    <- "https://api.openaq.org/v3"

# ---- API helper: cached GET with rate limiting -------------------------------------------------------
oa_get <- function(url, cache_file) {
  if (file.exists(cache_file) && file.size(cache_file) > 2)
    return(jsonlite::fromJSON(cache_file, simplifyVector = FALSE))
  for (attempt in 1:5) {
    Sys.sleep(1.1)
    code <- suppressWarnings(system2("curl", c("-sS", "--max-time", "120", "-H", shQuote(paste("X-API-Key:", key)),
                                               "-w", shQuote("%{http_code}"), "-o", shQuote(cache_file), shQuote(url)),
                                     stdout = TRUE, stderr = TRUE))
    code <- tail(code, 1)
    if (identical(code, "200")) return(jsonlite::fromJSON(cache_file, simplifyVector = FALSE))
    unlink(cache_file)
    wait <- if (identical(code, "429")) 65 else if (identical(code, "408")) 30 else 10
    message(sprintf("  HTTP %s - waiting %d s (attempt %d): %s", code, wait, attempt, sub("api_key=[^&]*", "", url)))
    Sys.sleep(wait)
  }
  NULL
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- AirGradient outdoor sensors outside the US -----------------------------------------------------------
s  <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)
s  <- merge(s, sa[, c("location_id", "region", "country")])
ag <- s[s$location_type == "Outdoor" & s$model_class != "indoor" & s$country != "USA" & !is.na(s$lat), ]
ag$t0 <- as.POSIXct(ag$first_utc, tz = "UTC"); ag$t1 <- as.POSIXct(ag$last_utc, tz = "UTC")
tiles <- unique(data.frame(la = floor(ag$lat), lo = floor(ag$lon)))
cat(sprintf("Outdoor AirGradients outside the US: %d | 1-degree tiles to search: %d\n", nrow(ag), nrow(tiles)))

# ---- 1. reference PM2.5 monitors per tile ---------------------------------------------------------------------
locs <- list()
for (i in seq_len(nrow(tiles))) {
  bb <- sprintf("%.2f,%.2f,%.2f,%.2f", tiles$lo[i] - 0.03, tiles$la[i] - 0.03, tiles$lo[i] + 1.03, tiles$la[i] + 1.03)
  page <- 1
  repeat {
    f <- file.path(cache, "tiles", sprintf("tile_%d_%d_p%d.json", tiles$la[i], tiles$lo[i], page))
    r <- oa_get(sprintf("%s/locations?bbox=%s&monitor=true&parameters_id=2&limit=1000&page=%d", api, bb, page), f)
    if (is.null(r)) break
    for (x in r$results) {
      pm <- Filter(function(z) identical(z$parameter$name, "pm25"), x$sensors)
      if (!length(pm) || isTRUE(x$isMobile)) next
      locs[[length(locs) + 1]] <- data.frame(
        ref_location_id = x$id, ref_name = x$name %||% NA, country_code = x$country$code %||% NA,
        provider = x$provider$name %||% NA, owner = x$owner$name %||% NA,
        is_monitor = isTRUE(x$isMonitor), lat = x$coordinates$latitude, lon = x$coordinates$longitude,
        pm25_sensor_id = pm[[1]]$id, units = pm[[1]]$parameter$units %||% NA,
        first_utc = x$datetimeFirst$utc %||% NA, last_utc = x$datetimeLast$utc %||% NA)
    }
    if (length(r$results) < 1000) break
    page <- page + 1
  }
  if (i %% 50 == 0) cat(sprintf("  tiles %d/%d, monitors so far %d\n", i, nrow(tiles), length(locs)))
}
loc <- unique(do.call(rbind, locs))
loc <- loc[loc$is_monitor & grepl("g/m", loc$units), ]
write.csv(loc, file.path(odir, "ref_locations.csv"), row.names = FALSE)
cat("Reference PM2.5 monitors found:", nrow(loc), "\n")

# ---- pairs within max_m ---------------------------------------------------------------------------------------
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180
  2 * 6371000 * asin(sqrt(sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2)) }
pairs <- do.call(rbind, lapply(seq_len(nrow(ag)), function(i) {
  k <- which(abs(loc$lat - ag$lat[i]) < 0.03 & abs(loc$lon - ag$lon[i]) < 0.05)
  if (!length(k)) return(NULL)
  d <- hav(ag$lat[i], ag$lon[i], loc$lat[k], loc$lon[k]); j <- k[which.min(d)]
  if (min(d) > max_m) return(NULL)
  data.frame(location_id = ag$location_id[i], region = ag$region[i], country = ag$country[i], model = ag$model[i],
             ref_location_id = loc$ref_location_id[j], pm25_sensor_id = loc$pm25_sensor_id[j],
             provider = loc$provider[j], dist_m = round(min(d)),
             t0 = max(ag$t0[i], as.POSIXct(loc$first_utc[j], format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), na.rm = TRUE),
             t1 = min(ag$t1[i], as.POSIXct(loc$last_utc[j], format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), na.rm = TRUE))
}))
pairs <- pairs[pairs$t1 > pairs$t0 + 30 * 86400, ]
write.csv(pairs, file.path(odir, "pairs.csv"), row.names = FALSE)
cat(sprintf("AirGradient-reference pairs within %d m: %d sensors, %d reference monitors\n", max_m, nrow(pairs),
            length(unique(pairs$pm25_sensor_id))))
print(table(pairs$region))

# ---- 2. reference daily means -------------------------------------------------------------------------------------------
sens <- data.frame(pm25_sensor_id = unique(pairs$pm25_sensor_id))
sens$t0 <- tapply(as.numeric(pairs$t0), pairs$pm25_sensor_id, min)[as.character(sens$pm25_sensor_id)]
sens$t1 <- tapply(as.numeric(pairs$t1), pairs$pm25_sensor_id, max)[as.character(sens$pm25_sensor_id)]
iso <- function(t) format(as.POSIXct(t, origin = "1970-01-01", tz = "UTC"), "%Y-%m-%d")   # /days filters on date_from / date_to
days <- list()
for (i in seq_len(nrow(sens))) {
  id <- sens$pm25_sensor_id[i]; page <- 1
  repeat {
    f <- file.path(cache, "days_v2", sprintf("sensor_%d_p%d.json", id, page))
    r <- oa_get(sprintf("%s/sensors/%d/days?date_from=%s&date_to=%s&limit=1000&page=%d", api, id,
                        iso(sens$t0[i] - 86400), iso(sens$t1[i] + 86400), page), f)
    if (is.null(r) || !length(r$results)) break
    days[[length(days) + 1]] <- do.call(rbind, lapply(r$results, function(x) data.frame(
      pm25_sensor_id = id, from_utc = x$period$datetimeFrom$utc, to_utc = x$period$datetimeTo$utc,
      local_date = substr(x$period$datetimeFrom$local, 1, 10), ref_pm25 = x$value %||% NA,
      pct_complete = x$coverage$percentComplete %||% NA)))
    if (length(r$results) < 1000) break
    page <- page + 1
  }
  if (i %% 25 == 0) cat(sprintf("  reference sensors %d/%d\n", i, nrow(sens)))
}
refd <- do.call(rbind, days)
refd <- refd[!is.na(refd$ref_pm25) & refd$ref_pm25 >= 0 & refd$ref_pm25 < 1000 & (is.na(refd$pct_complete) | refd$pct_complete >= 75), ]
refd <- refd[!duplicated(refd[, c("pm25_sensor_id", "from_utc")]), ]
cat("Reference sensor-days (>= 75% complete):", nrow(refd), "\n")

# ---- AirGradient means over the same UTC windows -----------------------------------------------------------------------
con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
duckdb::duckdb_register(con, "pairs_r", pairs[, c("location_id", "pm25_sensor_id")])
refd$from_utc <- sub("Z$", "", sub("T", " ", refd$from_utc)); refd$to_utc <- sub("Z$", "", sub("T", " ", refd$to_utc))
duckdb::duckdb_register(con, "refd_r", refd)
q("CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
q("CREATE TABLE agh AS
   SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(rh_raw) AS rh,
          avg(pm1) AS pm1, avg(pm10) AS pm10
   FROM read_parquet('%s') WHERE location_id IN (SELECT location_id FROM pairs_r)
   GROUP BY location_id, utc_time", pq)
q("DELETE FROM agh WHERE pm IS NULL OR pm < 0 OR pm > 1000 OR (pm > 5 AND pm1 = pm AND pm10 = pm)")
dp <- dbGetQuery(con, "
  SELECT p.location_id, p.pm25_sensor_id, r.local_date, r.ref_pm25,
         count(*) AS hours, avg(a.pm) AS ag_raw, avg(epa(a.pm, a.rh)) AS ag_epa, avg(a.rh) AS rh
  FROM pairs_r p JOIN refd_r r USING (pm25_sensor_id)
  JOIN agh a ON a.location_id = p.location_id
   AND a.utc_time >= CAST(r.from_utc AS TIMESTAMP) AND a.utc_time < CAST(r.to_utc AS TIMESTAMP)
  GROUP BY ALL HAVING count(*) >= 18")
dbDisconnect(con, shutdown = TRUE)
dp <- merge(dp, pairs[, c("location_id", "region", "country", "model", "provider", "dist_m")])
write.csv(dp, file.path(odir, "daily_pairs.csv"), row.names = FALSE)

# ---- 3. evaluation -------------------------------------------------------------------------------------------------------
met <- function(y, x) {                        # y = sensor, x = reference (EPA convention: sensor ~ reference)
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 30) return(c(n = length(x), r2 = NA, slope = NA, intercept = NA, rmse = NA, nrmse = NA, bias = NA))
  f <- lm(y ~ x); rm <- sqrt(mean((y - x)^2))
  c(n = length(x), r2 = summary(f)$r.squared, slope = coef(f)[[2]], intercept = coef(f)[[1]],
    rmse = rm, nrmse = 100 * rm / mean(x), bias = mean(y - x))
}
meets <- function(m) m["r2"] >= 0.70 & abs(m["slope"] - 1) <= 0.35 & abs(m["intercept"]) <= 5 & (m["rmse"] <= 7 | m["nrmse"] <= 30)

# ---- quality control of the pairs --------------------------------------------------------------------------------------
# drop (and list) pairs that cannot be a valid comparison:
#   - "self" matches: an OpenAQ "monitor" that is the AirGradient itself (provider N/A, R2 > 0.99, RMSE < 1)
#   - reference or pairing failures: raw R2 < 0.10 over >= 30 days
pre <- do.call(rbind, lapply(split(dp, dp$location_id), function(d) {
  m <- met(d$ag_raw, d$ref_pm25)
  data.frame(location_id = d$location_id[1], region = d$region[1], country = d$country[1], provider = d$provider[1],
             dist_m = d$dist_m[1], n = m[["n"]], r2 = m[["r2"]], rmse = m[["rmse"]], ref_mean = mean(d$ref_pm25)) }))
pre$reason <- ifelse(pre$provider %in% c("N/A", NA) | (!is.na(pre$r2) & pre$r2 > 0.99 & pre$rmse < 1), "self match / unknown provider",
              ifelse(!is.na(pre$r2) & pre$r2 < 0.10, "reference or pairing failure (R2 < 0.10)", NA))
excl <- pre[!is.na(pre$reason), ]
write.csv(excl, file.path(odir, "excluded_pairs.csv"), row.names = FALSE)
dp <- dp[!dp$location_id %in% excl$location_id, ]

# region-specific correction, leave-one-sensor-out: ref = a*raw + b*rh + c
dp$ag_regfit <- NA
for (rg in unique(dp$region)) for (id in unique(dp$location_id[dp$region == rg])) {
  tr <- dp[dp$region == rg & dp$location_id != id & !is.na(dp$rh), ]
  te <- which(dp$region == rg & dp$location_id == id & !is.na(dp$rh))
  if (nrow(tr) >= 100 && length(te)) dp$ag_regfit[te] <- predict(lm(ref_pm25 ~ ag_raw + rh, tr), dp[te, ])
}
fits <- do.call(rbind, lapply(split(dp[!is.na(dp$rh), ], dp$region[!is.na(dp$rh)]), function(d) {
  if (nrow(d) < 100) return(NULL); cf <- coef(lm(ref_pm25 ~ ag_raw + rh, d))
  data.frame(region = d$region[1], n_days = nrow(d), a_raw = round(cf[2], 3), b_rh = round(cf[3], 3), c = round(cf[1], 2)) }))

per <- do.call(rbind, lapply(split(dp, dp$location_id), function(d) {
  o <- data.frame(location_id = d$location_id[1], region = d$region[1], country = d$country[1], model = d$model[1],
                  provider = d$provider[1], dist_m = d$dist_m[1], ref_mean = mean(d$ref_pm25))
  for (v in c("ag_raw", "ag_epa", "ag_regfit")) { m <- met(d[[v]], d$ref_pm25)
    for (k in names(m)) o[[paste(v, k, sep = "_")]] <- unname(m[k]); o[[paste0(v, "_meets")]] <- unname(meets(m)) }
  o }))
per <- per[per$ag_raw_n >= 30, ]
num <- sapply(per, is.numeric); per[num] <- lapply(per[num], function(v) round(v, 3))
write.csv(per, file.path(odir, "eval_by_sensor.csv"), row.names = FALSE)

reg <- do.call(rbind, lapply(split(dp[dp$location_id %in% per$location_id, ], dp$region[dp$location_id %in% per$location_id]), function(d) {
  p <- per[per$region == d$region[1], ]
  o <- data.frame(region = d$region[1], sensors = nrow(p), ref_monitors = length(unique(d$pm25_sensor_id)),
                  days = nrow(d), ref_mean = round(mean(d$ref_pm25), 1))
  for (v in c("ag_raw", "ag_epa", "ag_regfit")) {
    m <- met(d[[v]], d$ref_pm25)
    o[[paste0(v, "_r2")]] <- round(m["r2"], 2); o[[paste0(v, "_slope")]] <- round(m["slope"], 2)
    o[[paste0(v, "_int")]] <- round(m["intercept"], 2); o[[paste0(v, "_rmse")]] <- round(m["rmse"], 2)
    o[[paste0(v, "_bias")]] <- round(m["bias"], 2)
    o[[paste0(v, "_median_sensor_r2")]] <- round(median(p[[paste0(v, "_r2")]], na.rm = TRUE), 2)
    o[[paste0(v, "_sensors_meeting")]] <- sum(p[[paste0(v, "_meets")]], na.rm = TRUE)
  }
  o }))
write.csv(reg, file.path(odir, "eval_by_region.csv"), row.names = FALSE)
if (!is.null(fits)) write.csv(fits, file.path(odir, "regional_fits.csv"), row.names = FALSE)

# ---- figure: per-sensor R2 and slope by region, raw vs EPA-corrected ----------------------------------------------------------
col_raw <- "#898781"; col_epa <- "#2a78d6"; col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_grid <- "#e1e0d9"; col_bg <- "#fcfcfb"
rg <- reg$region[order(-reg$sensors)]
png(file.path(figdir, "fig17_global_eval.png"), width = 2200, height = 1000, res = 180)
par(mfrow = c(1, 2), bg = col_bg, fg = "#c3c2b7", col.axis = "#898781", col.lab = col_ink2, las = 1, mar = c(7, 4.6, 3, 1))
for (m in c("r2", "slope")) {
  yl <- if (m == "r2") c(0, 1) else c(0, 3)
  plot(NA, xlim = c(0.5, length(rg) + 0.5), ylim = yl, xaxt = "n", xlab = "", ylab = if (m == "r2") "R2 (24-h means)" else "Slope (sensor vs reference)")
  if (m == "r2") abline(h = 0.7, col = col_grid, lty = 2) else rect(-1, 0.65, 99, 1.35, col = adjustcolor(col_grid, 0.4), border = NA)
  for (k in seq_along(rg)) for (j in 1:2) {
    v <- per[[paste0(c("ag_raw", "ag_epa")[j], "_", m)]][per$region == rg[k]]
    q <- quantile(v, c(.25, .5, .75), na.rm = TRUE); x <- k + (j - 1.5) * 0.25
    segments(x, q[1], x, q[3], col = c(col_raw, col_epa)[j], lwd = 6, lend = 1); points(x, q[2], pch = 21, bg = col_bg, col = col_ink)
  }
  axis(1, at = seq_along(rg), labels = sprintf("%s\n(n=%d)", rg, reg$sensors[match(rg, reg$region)]), cex.axis = 0.7, padj = 0.5, col = NA)
  legend("topright", c("Raw", "EPA-corrected"), col = c(col_raw, col_epa), lwd = 6, bty = "n", cex = 0.8, text.col = col_ink2)
}
mtext("Outdoor AirGradient vs government PM2.5 monitors outside the US (OpenAQ), per sensor median and IQR; dashed/shaded = EPA targets",
      side = 1, outer = TRUE, line = -1.2, cex = 0.75, col = col_ink2)
invisible(dev.off())

# ---- console -----------------------------------------------------------------------------------------------------------------------
cat("\nExcluded pairs:\n"); print(excl[, c("region", "country", "provider", "dist_m", "n", "r2", "rmse", "ref_mean", "reason")], row.names = FALSE)
cat(sprintf("\nEvaluated (>= 30 days): %d sensors, %d sensor-days\n\n", nrow(per), sum(per$ag_raw_n)))
print(reg[, c("region", "sensors", "ref_monitors", "days", "ref_mean", "ag_raw_r2", "ag_raw_slope", "ag_raw_rmse", "ag_raw_bias",
              "ag_epa_r2", "ag_epa_slope", "ag_epa_int", "ag_epa_rmse", "ag_epa_bias", "ag_epa_sensors_meeting",
              "ag_regfit_rmse", "ag_regfit_sensors_meeting")], row.names = FALSE)
if (!is.null(fits)) { cat("\nRegion-specific correction ref = a*raw + b*RH + c:\n"); print(fits, row.names = FALSE) }
cat("\nProviders:\n"); print(sort(table(per$provider), decreasing = TRUE))
cat("\nFiles in", odir, "| figure fig17 in", figdir, "\n")
