# =============================================================================
# NOx index vs reference NO2 OUTSIDE the US (OpenAQ): Europe, Canada,
# Thailand / Southeast Asia, rest of world - the global version of script 17
#
# Same test as 17: the SGP41 NOx index is treated as an EVENT detector against
# hourly NO2 EXCURSIONS at a government monitor (value minus the median of the
# previous 24 h), for outdoor AirGradients within max_m of the monitor.
#
# 1. Monitors: OpenAQ v3 /locations?bbox=&monitor=true (no parameter filter, so
#    NO2-only stations are found), 1-degree tiles around outdoor AirGradients
#    outside the US that report a NOx index. Sensors whose parameter is "no2".
# 2. Hourly NO2: /v3/sensors/{id}/hours?datetime_from=&datetime_to= over the
#    overlap with the AirGradient, limited to the last months_back months.
#    Units: ug/m3 -> ppb divided by 1.88 (25 C, 1 atm); ppm x 1000; ppb as is.
#    OpenAQ hours are labelled by their START (datetimeFrom), as AQS in 17.
# 3. Metrics as 17 (hit rate / false alarms / precision / AUC / Spearman / lags /
#    distance tiers / diurnal), per sensor, pooled, and BY REGION; the US result
#    from 17 (nox/nox_index_by_sensor.csv) is printed alongside when present.
#
# API key in R/openaq_key.txt (header X-API-Key). 60 requests/min, 2,000/h: the
# script waits 1.1 s between calls and backs off on 429/408. Replies are cached
# in data/derived/openaq/cache/{tiles_all, hours}, so an interrupted run resumes.
# A year of hours is ~9 requests per monitor; expect 20-60 min the first time.
# Outputs: data/derived/nox_global/*.csv, figures/fig20_nox_index_global.png
# Needs DBI + duckdb, jsonlite.
# =============================================================================

library(DBI)
if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite", repos = "https://cloud.r-project.org")
root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
ndir   <- file.path(rdir, "nox_global"); dir.create(ndir, showWarnings = FALSE)
cache  <- file.path(rdir, "openaq", "cache")
dir.create(file.path(cache, "tiles_all"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cache, "hours"), recursive = TRUE, showWarnings = FALSE)
figdir <- file.path(root, "figures")
pq     <- file.path(root, "data", "parquet", "*.parquet")
max_m  <- 2000
months_back <- 12          # hourly NO2 requested for at most the last 12 months of overlap
min_hours   <- 500         # AirGradient NOx-index hours needed in that window
key    <- trimws(readLines(file.path(root, "R", "openaq_key.txt"), warn = FALSE)[1])
api    <- "https://api.openaq.org/v3"
regions <- c("Europe", "Canada", "Southeast Asia", "Other Asia", "Oceania", "Other")

# ---- API helper (as script 19) --------------------------------------------------------------------------
oa_get <- function(url, cache_file, attempts = 5) {
  if (file.exists(cache_file) && file.size(cache_file) > 2)
    return(jsonlite::fromJSON(cache_file, simplifyVector = FALSE))
  for (attempt in seq_len(attempts)) {
    Sys.sleep(1.1)
    code <- suppressWarnings(system2("curl", c("-sS", "--max-time", "120", "-H", shQuote(paste("X-API-Key:", key)),
                                               "-w", shQuote("%{http_code}"), "-o", shQuote(cache_file), shQuote(url)),
                                     stdout = TRUE, stderr = TRUE))
    code <- tail(code, 1)
    if (identical(code, "200")) return(jsonlite::fromJSON(cache_file, simplifyVector = FALSE))
    unlink(cache_file)
    if (identical(code, "404")) return(NULL)
    wait <- if (identical(code, "429")) 65 else if (identical(code, "408")) 30 else 10
    message(sprintf("  HTTP %s - waiting %d s (attempt %d)", code, wait, attempt))
    Sys.sleep(wait)
  }
  NULL
}
`%||%` <- function(a, b) if (is.null(a)) b else a

con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# ---- outdoor AirGradients outside the US with NOx-index data ----------------------------------------------
q("CREATE TABLE ag AS
   SELECT s.location_id, s.lat, s.lon, a.country,
     CASE WHEN a.country = 'Canada' THEN 'Canada'
          WHEN a.region = 'Europe' THEN 'Europe'
          WHEN a.region = 'Thailand' OR (a.region = 'Asia (other)' AND s.lon BETWEEN 92 AND 128 AND s.lat < 25) THEN 'Southeast Asia'
          WHEN a.region = 'Asia (other)' THEN 'Other Asia'
          WHEN a.region = 'Oceania' THEN 'Oceania' ELSE 'Other' END AS rgroup
   FROM read_csv('%s', nullstr = 'NA') s JOIN read_csv('%s', nullstr = 'NA') a USING (location_id)
   WHERE s.location_type = 'Outdoor' AND s.model_class <> 'indoor' AND s.lat IS NOT NULL
     AND a.country <> 'USA'", file.path(rdir, "ag_sites.csv"), file.path(rdir, "sites", "site_attributes.csv"))
q("CREATE TABLE agh AS
   SELECT h.location_id, h.utc_time, avg(CASE WHEN h.nox_index BETWEEN 1 AND 500 THEN h.nox_index END) AS nox
   FROM read_parquet('%s') h
   WHERE h.utc_time >= TIMESTAMP '2022-01-01' AND h.location_id IN (SELECT location_id FROM ag)
   GROUP BY h.location_id, h.utc_time HAVING count(h.nox_index) > 0", pq)
win <- g("SELECT location_id, max(utc_time) AS t1 FROM agh GROUP BY location_id")
win$t1 <- as.POSIXct(win$t1, tz = "UTC")
win$t0 <- win$t1 - months_back * 30.44 * 86400
duckdb::duckdb_register(con, "win_r", win)
q("CREATE TABLE agh2 AS SELECT a.* FROM agh a JOIN win_r w USING (location_id) WHERE a.utc_time >= w.t0")
q("DROP TABLE agh"); q("ALTER TABLE agh2 RENAME TO agh")
ok <- g("SELECT a.*, count(*) AS hours, min(h.utc_time) AS t0, max(h.utc_time) AS t1
         FROM ag a JOIN agh h USING (location_id) GROUP BY ALL HAVING count(*) >= %d", min_hours)
ok$t0 <- as.POSIXct(ok$t0, tz = "UTC"); ok$t1 <- as.POSIXct(ok$t1, tz = "UTC")
cat(sprintf("Outdoor AirGradients outside the US with >= %d NOx-index hours (last %d months): %d\n",
            min_hours, months_back, nrow(ok)))
print(table(factor(ok$rgroup, regions)))

# ---- 1. NO2 monitors per tile ------------------------------------------------------------------------------------
tiles <- unique(data.frame(la = floor(ok$lat), lo = floor(ok$lon)))
cat("1-degree tiles to search:", nrow(tiles), "\n")
locs <- list()
for (i in seq_len(nrow(tiles))) {
  bb <- sprintf("%.2f,%.2f,%.2f,%.2f", tiles$lo[i] - 0.03, tiles$la[i] - 0.03, tiles$lo[i] + 1.03, tiles$la[i] + 1.03)
  page <- 1
  repeat {
    f <- file.path(cache, "tiles_all", sprintf("tile_%d_%d_p%d.json", tiles$la[i], tiles$lo[i], page))
    r <- oa_get(sprintf("%s/locations?bbox=%s&monitor=true&limit=1000&page=%d", api, bb, page), f)
    if (is.null(r)) break
    for (x in r$results) {
      s2 <- Filter(function(z) identical(z$parameter$name, "no2"), x$sensors)
      if (!length(s2) || isTRUE(x$isMobile) || !isTRUE(x$isMonitor)) next
      locs[[length(locs) + 1]] <- data.frame(
        ref_location_id = x$id, ref_name = x$name %||% NA, provider = x$provider$name %||% NA,
        lat = x$coordinates$latitude, lon = x$coordinates$longitude,
        no2_sensor_id = s2[[1]]$id, units = s2[[1]]$parameter$units %||% NA,
        first_utc = x$datetimeFirst$utc %||% NA, last_utc = x$datetimeLast$utc %||% NA)
    }
    if (length(r$results) < 1000) break
    page <- page + 1
  }
  if (i %% 50 == 0) cat(sprintf("  tiles %d/%d, NO2 monitors so far %d\n", i, nrow(tiles), length(locs)))
}
if (!length(locs)) stop("No NO2 monitors found (check the OpenAQ key / connection)")
loc <- unique(do.call(rbind, locs))
write.csv(loc, file.path(ndir, "no2_monitors.csv"), row.names = FALSE)
cat("NO2 reference monitors found:", nrow(loc), "| units:", paste(names(table(loc$units)), table(loc$units), collapse = ", "), "\n")

# ---- pairs within max_m (nearest monitor) ----------------------------------------------------------------------------
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180
  2 * 6371000 * asin(sqrt(sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2)) }
pt <- function(z) as.POSIXct(z, format = "%Y-%m-%dT%H:%M:%S", tz = "UTC")
pairs <- do.call(rbind, lapply(seq_len(nrow(ok)), function(i) {
  k <- which(abs(loc$lat - ok$lat[i]) < 0.03 & abs(loc$lon - ok$lon[i]) < 0.05)
  if (!length(k)) return(NULL)
  d <- hav(ok$lat[i], ok$lon[i], loc$lat[k], loc$lon[k]); j <- k[which.min(d)]
  if (min(d) > max_m) return(NULL)
  data.frame(location_id = ok$location_id[i], rgroup = ok$rgroup[i], country = ok$country[i],
             no2_sensor_id = loc$no2_sensor_id[j], units = loc$units[j], provider = loc$provider[j], dist_m = round(min(d)),
             t0 = max(ok$t0[i], pt(loc$first_utc[j]), na.rm = TRUE), t1 = min(ok$t1[i], pt(loc$last_utc[j]), na.rm = TRUE))
}))
if (is.null(pairs)) stop("No AirGradient within ", max_m, " m of an NO2 monitor")
pairs <- pairs[pairs$t1 > pairs$t0 + 30 * 86400, ]
write.csv(pairs[, setdiff(names(pairs), c("t0", "t1"))], file.path(ndir, "pairs.csv"), row.names = FALSE)
cat(sprintf("Pairs within %d m: %d AirGradients, %d NO2 monitors\n", max_m, nrow(pairs), length(unique(pairs$no2_sensor_id))))
print(table(factor(pairs$rgroup, regions)))

# ---- 2. hourly NO2 ---------------------------------------------------------------------------------------------------------
sens <- do.call(rbind, lapply(split(pairs, pairs$no2_sensor_id), function(d)
  data.frame(id = d$no2_sensor_id[1], units = d$units[1], t0 = min(d$t0), t1 = max(d$t1))))
isoh <- function(t) format(t, "%Y-%m-%dT%H:00:00Z", tz = "UTC")
cat(sprintf("Fetching hourly NO2 for %d monitors (about %d 30-day requests if nothing is cached)\n", nrow(sens),
            sum(ceiling(as.numeric(difftime(sens$t1, sens$t0, units = "days")) / 30))))
# one window of hourly NO2; if OpenAQ keeps failing (HTTP 500/408) the window is split into
# 10-day and then 1-day pieces, so one bad hour of server data cannot lose a whole month
fetch_window <- function(id, units, c0, c1, span = 30) {
  f <- file.path(cache, "hours", sprintf(if (span == 30) "s%d_%s.json" else "s%d_%s_%dd.json", id,
                                         format(c0, "%Y%m%d%H", tz = "UTC"), span))
  r <- oa_get(sprintf("%s/sensors/%d/hours?datetime_from=%s&datetime_to=%s&limit=1000&page=1", api, id,
                      isoh(c0), isoh(c1)), f, attempts = 3)
  if (is.null(r)) {
    if (span == 1) { message(sprintf("  gave up on sensor %d, %s", id, isoh(c0))); return(NULL) }
    sub <- if (span == 30) 10 else 1
    message(sprintf("  sensor %d, %s: retrying as %d-day pieces", id, isoh(c0), sub))
    st <- seq(c0, c1 - 1, by = sub * 86400)
    parts <- lapply(as.list(st), function(s0) fetch_window(id, units, s0, min(s0 + sub * 86400, c1), sub))
    if (all(vapply(parts, is.null, TRUE))) return(NULL)
    return(do.call(rbind, parts))
  }
  if (!length(r$results)) return(data.frame())
  data.frame(no2_sensor_id = id,
             utc_time = vapply(r$results, function(x) x$period$datetimeFrom$utc %||% NA_character_, ""),
             value = vapply(r$results, function(x) as.numeric(x$value %||% NA), 0),
             units = vapply(r$results, function(x) x$parameter$units %||% units, ""))
}
hrs <- list(); n_fail <- 0
# OpenAQ times out (HTTP 408) on long /hours windows, so request 30-day chunks
# (720 hours = one page each); a chunk that still fails is skipped and retried next run
for (i in seq_len(nrow(sens))) {
  cs <- seq(sens$t0[i], sens$t1[i], by = 30 * 86400)
  for (c0 in as.list(cs)) {
    c1 <- min(c0 + 30 * 86400, sens$t1[i] + 3600)
    got <- fetch_window(sens$id[i], sens$units[i], c0, c1)
    if (is.null(got)) n_fail <- n_fail + 1 else if (nrow(got)) hrs[[length(hrs) + 1]] <- got
  }
  if (i %% 10 == 0) cat(sprintf("  monitors %d/%d (chunks failed so far: %d)\n", i, nrow(sens), n_fail))
}
if (n_fail) cat(sprintf("NOTE: %d monthly chunks failed - rerun the script later to fill them in (the rest is cached)\n", n_fail))
ref <- do.call(rbind, hrs)
if (is.null(ref) || !nrow(ref)) stop("No hourly NO2 returned")
fac <- ifelse(grepl("g/m", ref$units), 1 / 1.88, ifelse(grepl("ppm", ref$units), 1000, 1))
ref$no2 <- ref$value * fac
ref$utc_time <- format(pt(ref$utc_time), "%Y-%m-%d %H:%M:%S")
ref <- ref[!is.na(ref$no2) & !is.na(ref$utc_time) & ref$no2 > -5 & ref$no2 < 500, c("no2_sensor_id", "utc_time", "no2")]
ref <- ref[!duplicated(ref[, 1:2]), ]
cat("Reference NO2 hours:", format(nrow(ref), big.mark = ","), "\n")
duckdb::duckdb_register(con, "ref_r", ref)
duckdb::duckdb_register(con, "pairs_r", pairs[, c("location_id", "rgroup", "country", "no2_sensor_id", "dist_m")])

q("CREATE TABLE refh AS
   WITH r AS (SELECT no2_sensor_id, CAST(utc_time AS TIMESTAMP) AS utc_time, CAST(no2 AS DOUBLE) AS no2 FROM ref_r)
   SELECT *, no2 - median(no2) OVER (PARTITION BY no2_sensor_id ORDER BY utc_time
                 RANGE BETWEEN INTERVAL 24 HOUR PRECEDING AND INTERVAL 1 HOUR PRECEDING) AS no2_exc
   FROM r")
q("CREATE TABLE ph AS
   SELECT a.location_id, p.rgroup, p.country, p.no2_sensor_id, p.dist_m, a.utc_time, a.nox,
     lag(a.nox, 1) OVER w AS nox_m1, lead(a.nox, 1) OVER w AS nox_p1, r.no2, r.no2_exc,
     hour(a.utc_time + to_hours(CAST(round(ag.lon / 15) AS INTEGER))) AS lh
   FROM agh a JOIN pairs_r p USING (location_id) JOIN ag USING (location_id)
   JOIN refh r ON r.no2_sensor_id = p.no2_sensor_id AND r.utc_time = a.utc_time
   WINDOW w AS (PARTITION BY a.location_id ORDER BY a.utc_time)")
x <- g("SELECT * FROM ph WHERE no2 IS NOT NULL AND no2_exc IS NOT NULL AND nox IS NOT NULL")
dbDisconnect(con, shutdown = TRUE)
x$tier <- cut(x$dist_m, c(-1, 500, 1000, 2000), c("<= 500 m", "500 m - 1 km", "1 - 2 km"))

# ---- 3. metrics (as script 17) -------------------------------------------------------------------------------------------------
auc <- function(score, pos, neg) {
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
  data.frame(location_id = d$location_id[1], region = d$rgroup[1], country = d$country[1],
             no2_sensor_id = d$no2_sensor_id[1], dist_m = round(d$dist_m[1]), tier = d$tier[1], hours = nrow(d),
             no2_median = median(d$no2), rho_level = sp(d$nox, d$no2), rho_exc = sp(d$nox, d$no2_exc),
             no2_events = m["no2_events"], hit = m["hit"], false_alarm = m["false_alarm"], precision = m["precision"],
             auc = m["auc"], pct_hours_index_ge3 = 100 * mean(d$nox >= 3), row.names = NULL)
}))
per <- per[per$hours >= min_hours, ]
if (!nrow(per)) stop("No pair has >= ", min_hours, " matched hours")
num <- sapply(per, is.numeric); per[num] <- lapply(per[num], function(v) round(v, 3))
write.csv(per, file.path(ndir, "nox_index_by_sensor.csv"), row.names = FALSE)
x <- x[x$location_id %in% per$location_id, ]

grid <- expand.grid(E = c(5, 10, 20), T = c(2, 3, 5, 10))
pooled <- cbind(grid, t(mapply(function(E, T) detect(x, E, T), grid$E, grid$T)))
pooled[, -(1:2)] <- round(pooled[, -(1:2)], 3)
write.csv(pooled, file.path(ndir, "nox_index_detection_pooled.csv"), row.names = FALSE)
byreg <- do.call(rbind, lapply(split(x, factor(x$rgroup, regions), drop = TRUE), function(d) {
  m <- detect(d); p <- per[per$region == d$rgroup[1], ]
  data.frame(region = d$rgroup[1], sensors = length(unique(d$location_id)), hours = nrow(d),
             no2_median_ppb = round(median(d$no2), 1), rho_level = round(sp(d$nox, d$no2), 3),
             rho_exc = round(sp(d$nox, d$no2_exc), 3), hit = round(m["hit"], 3), false_alarm = round(m["false_alarm"], 3),
             precision = round(m["precision"], 3), auc = round(m["auc"], 3),
             auc_sensor_median = round(median(p$auc, na.rm = TRUE), 3),
             pct_sensors_auc_gt_0.6 = round(100 * mean(p$auc > 0.6, na.rm = TRUE)), row.names = NULL) }))
write.csv(byreg, file.path(ndir, "nox_index_by_region.csv"), row.names = FALSE)
lags <- data.frame(lag_h = c(-1, 0, 1), rho = round(c(sp(x$nox_m1, x$no2_exc), sp(x$nox, x$no2_exc), sp(x$nox_p1, x$no2_exc)), 3))
tiers <- do.call(rbind, lapply(split(x, x$tier, drop = TRUE), function(d) {
  m <- detect(d); data.frame(tier = d$tier[1], sensors = length(unique(d$location_id)), hours = nrow(d),
                             rho_exc = round(sp(d$nox, d$no2_exc), 3), hit = round(m["hit"], 3),
                             false_alarm = round(m["false_alarm"], 3), auc = round(m["auc"], 3), row.names = NULL) }))
diurnal <- aggregate(cbind(nox = x$nox, no2_exc = x$no2_exc, no2 = x$no2), list(region = x$rgroup, local_hour = x$lh), mean, na.rm = TRUE)
write.csv(diurnal, file.path(ndir, "nox_index_diurnal.csv"), row.names = FALSE)

# ---- figure 20 -------------------------------------------------------------------------------------------------------------
col_ag <- "#2a78d6"; col_ref <- "#eb6834"; col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"
rcol <- c(Europe = col_ag, Canada = "#7a3f9d", `Southeast Asia` = col_ref, `Other Asia` = "#3aa17e",
          Oceania = "#c9a227", Other = col_muted, `USA (17)` = col_ink)
png(file.path(figdir, "fig20_nox_index_global.png"), width = 2200, height = 950, res = 170)
par(bg = col_bg, fg = col_axis, col.axis = col_muted, col.lab = col_ink2, family = "sans", las = 1, tcl = -0.25,
    mgp = c(2.4, 0.5, 0), mfrow = c(1, 2), mar = c(4.6, 4.6, 3, 1))
# (a) hit rate vs false alarms for NO2 rises >= 10 ppb, index thresholds 2/3/5/10, by region
rr <- intersect(regions, unique(x$rgroup))
curves <- lapply(rr, function(r) { d <- x[x$rgroup == r, ]
  data.frame(T = c(2, 3, 5, 10), t(sapply(c(2, 3, 5, 10), function(T) detect(d, 10, T)[c("hit", "false_alarm")]))) })
names(curves) <- rr
us <- file.path(rdir, "nox", "nox_index_by_sensor.csv")
xm <- max(0.05, unlist(lapply(curves, function(c) c$false_alarm)), na.rm = TRUE) * 1.1
plot(NA, xlim = c(0, min(1, xm)), ylim = c(0, 1), xlab = "False alarms: share of quiet hours flagged",
     ylab = "Hit rate: share of NO2 rises >= 10 ppb flagged")
abline(0, 1, col = col_grid, lty = 2)
for (r in rr) { cc <- curves[[r]]; lines(cc$false_alarm, cc$hit, type = "b", pch = 19, lwd = 2, col = rcol[r])
  text(cc$false_alarm, cc$hit, paste0(">=", cc$T), pos = 4, cex = 0.6, col = col_ink2) }
legend("topleft", sprintf("%s (%d)", rr, sapply(rr, function(r) sum(per$region == r))), col = rcol[rr], lwd = 2, pch = 19,
       bty = "n", cex = 0.75, text.col = col_ink2, title = "Region (sensors); labels = index threshold", title.col = col_ink2)
mtext(sprintf("%d sensors, %s paired hours", nrow(per), format(nrow(x), big.mark = ",")), side = 3, line = 1, cex = 0.8, col = col_ink)
# (b) per-sensor AUC by region (+ USA from script 17)
au <- split(per$auc, factor(per$region, rr))
if (file.exists(us)) { u <- read.csv(us); au[["USA (17)"]] <- u$auc }
au <- au[sapply(au, function(v) sum(!is.na(v))) > 0]
plot(NA, xlim = c(0.5, length(au) + 0.5), ylim = c(0, 1), xaxt = "n", xlab = "", ylab = "AUC per sensor (NO2 rise >= 10 ppb)")
abline(h = 0.5, col = col_grid, lty = 2)
for (k in seq_along(au)) { v <- au[[k]][!is.na(au[[k]])]
  points(jitter(rep(k, length(v)), 0.6), v, pch = 21, bg = adjustcolor(rcol[names(au)[k]], 0.5), col = rcol[names(au)[k]])
  segments(k - 0.3, median(v), k + 0.3, median(v), lwd = 3, col = col_ink) }
axis(1, at = seq_along(au), labels = sprintf("%s\n(%d)", names(au), sapply(au, function(v) sum(!is.na(v)))), cex.axis = 0.75,
     padj = 0.5, col = NA)
mtext("0.5 = no better than chance", side = 3, line = 1, cex = 0.8, col = col_ink)
invisible(dev.off())

# ---- console ------------------------------------------------------------------------------------------------------------------
op <- options(width = 200)
cat(sprintf("\nPairs evaluated (>= %d hours): %d sensors at %d NO2 monitors | %s paired hours\n",
            min_hours, nrow(per), length(unique(per$no2_sensor_id)), format(nrow(x), big.mark = ",")))
cat("\nBy region (pooled hours; detection at NO2 rise >= 10 ppb, index >= 3):\n"); print(byreg, row.names = FALSE)
if (file.exists(us)) { u <- read.csv(us)
  cat(sprintf("  for comparison, USA (script 17): %d sensors, median per-sensor AUC %.3f, hit %.3f, false alarm %.3f\n",
              nrow(u), median(u$auc, na.rm = TRUE), median(u$hit, na.rm = TRUE), median(u$false_alarm, na.rm = TRUE))) }
cat("\nPer sensor, median [range]:\n")
for (v in c("rho_level", "rho_exc", "hit", "false_alarm", "precision", "auc", "pct_hours_index_ge3"))
  cat(sprintf("  %-20s %6.3f  [%s to %s]\n", v, median(per[[v]], na.rm = TRUE), min(per[[v]], na.rm = TRUE), max(per[[v]], na.rm = TRUE)))
cat("\nPooled detection, all regions (E = NO2 rise ppb; T = index threshold):\n"); print(pooled, row.names = FALSE)
cat("\nSpearman, index vs NO2 rise, by index lag (h; +1 = index one hour later):\n"); print(lags, row.names = FALSE)
cat("\nBy distance:\n"); print(tiers, row.names = FALSE)
pk <- do.call(rbind, lapply(split(diurnal, diurnal$region), function(d)
  data.frame(region = d$region[1], peak_hour_index = d$local_hour[which.max(d$nox)], peak_hour_no2_rise = d$local_hour[which.max(d$no2_exc)])))
cat("\nPeak local hour by region:\n"); print(pk, row.names = FALSE)
options(op)
cat("\nFiles in", ndir, "| figure fig20 in", figdir, "\n")
