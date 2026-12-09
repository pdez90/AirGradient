# =============================================================================
# PurpleAir indoor/outdoor pairs in the same years as the AirGradient homes (SI Section S15)
#
# The comparison with published PurpleAir studies (script 27, SI S13) mixes study
# periods (2020 for Liang and O'Dell, 2022-2026 here). This script builds PurpleAir
# indoor/outdoor pairs for January 2022 to August 2025 in the contiguous United States,
# applies the same EPA correction, smoke-day definition and metrics as for AirGradient,
# and computes the same metrics for AirGradient homes over the same months and area.
#
# PurpleAir pairs : an indoor PurpleAir with an outdoor PurpleAir within 100 m, matched
#                   month by month (sensors that move are re-paired).
# Correction      : EPA extended correction (Barkjohn et al. 2021, 2022) on the mean of
#                   the CF=1 A and B channels with the sensor's own humidity. Hours where
#                   A and B differ by more than 5 ug/m3 and more than 70% are dropped.
#                   Indoor PA-I units have one channel, used alone. The uncorrected CF=1
#                   values are kept too.
# Days            : local standard time from longitude; daily mean needs >= 18 hours,
#                   night (00-05 h) mean >= 4 hours, as for AirGradient (script 24).
# Smoke           : NOAA HMS plume over the indoor sensor (daily files cached by script 12),
#                   confirmed by the outdoor PM2.5 anomaly against the same home's median
#                   on plume-free days in that calendar month (>= 10 days) or the whole
#                   record (>= 30 days), classes as in script 21:
#                   0 no plume, 1 plume but rise < 5, 2 +5-15, 3 +15-35, 4 +35 or more.
# AirGradient     : indoor homes in the lower 48 states over the same months, with an
#                   outdoor AirGradient within 100 m or the 25 km median (home_day.csv.gz
#                   from script 24, smoke classes from script 21).
#
# Inputs : PurpleAir hourly archive (PA_DIR, files YYYY_MM_purpleair_conus_{indoor,outdoor}_*.txt)
#          data/derived/hms/zip (script 12), sensitivity/home_day.csv.gz (24),
#          smoke_global/indoor_site_day.csv.gz (21), ag_sites.csv, sites/site_attributes.csv
# Outputs: data/derived/purpleair_same_period/ hourly_v2/*.parquet (cache),
#          pa_home_day_v2.parquet, pa_hms.parquet (cache), metrics.csv, by_class.csv
# Run    : Rscript 29_purpleair_same_period.R    (about 15-30 minutes the first time;
#          reruns reuse the monthly and HMS caches). Set PA_DIR if the PurpleAir archive
#          is not in ~/Downloads/PurpleAir_EPA.
# =============================================================================

suppressPackageStartupMessages({ library(DBI); library(duckdb); library(sf) })
invisible(suppressMessages(sf_use_s2(FALSE)))
root   <- path.expand("~/Downloads/AirGradient")
pa_dir <- path.expand(Sys.getenv("PA_DIR", "~/Downloads/PurpleAir_EPA"))
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "purpleair_same_period"); hdir <- file.path(odir, "hourly_v2")
dir.create(hdir, recursive = TRUE, showWarnings = FALSE)
start_d <- as.Date("2022-01-01"); end_d <- as.Date("2025-08-31"); max_m <- 100
op <- options(width = 220)

con <- dbConnect(duckdb())
q <- function(s) invisible(dbExecute(con, s)); g <- function(s) dbGetQuery(con, s)
q("CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
q("CREATE MACRO ab(a, b) AS CASE
   WHEN a IS NULL THEN b WHEN b IS NULL THEN a
   WHEN abs(a - b) > 5 AND abs(a - b) / greatest((a + b) / 2, 0.01) > 0.7 THEN NULL
   ELSE (a + b) / 2 END")
NAMES <- "['ts','lon','lat','elev','st','cnt','v','note']"
src <- function(ym, io, var) { f <- file.path(pa_dir, sprintf("%s_purpleair_conus_%s_%s.txt", ym, io, var)); if (file.exists(f)) f else NA }
# timestamps are read as text and parsed directly (all are UTC, written as ...-0000), so no time-zone extension is needed
rcsv <- function(f) sprintf("read_csv('%s', delim='\\t', header=true, names=%s, types={'ts': 'VARCHAR'}, ignore_errors=true)", f, NAMES)
rd <- function(f) sprintf("(SELECT st, date_trunc('hour', strptime(left(ts, 19), '%%Y-%%m-%%dT%%H:%%M:%%S')) AS h, avg(v) AS v
  FROM %s WHERE v IS NOT NULL GROUP BY 1, 2)", rcsv(f))

# ---- 1. hourly pairs, month by month (cached) ----------------------------------------------------
for (m in format(seq(start_d, as.Date("2025-08-01"), by = "month"), "%Y_%m")) {
  out <- file.path(hdir, paste0(m, ".parquet")); if (file.exists(out)) next
  need <- list(); for (io in c("indoor", "outdoor")) for (v in c("humidity", "pm25_cf_1_a", "pm25_cf_1_b")) need[[paste(io, v)]] <- src(m, io, v)
  if (any(is.na(unlist(need[c("indoor humidity", "indoor pm25_cf_1_a", "outdoor humidity", "outdoor pm25_cf_1_a")])))) {
    cat(m, "missing files, skipped\n"); next }
  for (io in c("indoor", "outdoor"))      # stations and their coordinates this month
    q(sprintf("CREATE OR REPLACE TEMP TABLE st_%s AS SELECT st, median(lon) lon, median(lat) lat
               FROM %s WHERE lon IS NOT NULL GROUP BY st", io, rcsv(need[[paste(io, "humidity")]])))
  q(sprintf("CREATE OR REPLACE TEMP TABLE pr AS
    WITH c AS (SELECT i.st AS ist, o.st AS ost, i.lon, i.lat,
                 6371000 * 2 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) +
                   cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
               FROM st_indoor i JOIN st_outdoor o
                 ON o.lat BETWEEN i.lat - 0.0015 AND i.lat + 0.0015 AND o.lon BETWEEN i.lon - 0.002 AND i.lon + 0.002)
    SELECT ist, arg_min(ost, m) AS ost, any_value(lon) AS lon, any_value(lat) AS lat, min(m) AS m
    FROM c WHERE m <= %d GROUP BY ist", max_m))
  npair <- g("SELECT count(*) n FROM pr")$n
  if (npair == 0) { cat(m, "no pairs\n"); next }
  for (io in c("indoor", "outdoor")) {
    key <- if (io == "indoor") "ist" else "ost"; b <- need[[paste(io, "pm25_cf_1_b")]]
    bj <- if (is.na(b)) "" else sprintf("LEFT JOIN (SELECT * FROM %s WHERE st IN (SELECT %s FROM pr)) b USING (st, h)", rd(b), key)
    q(sprintf("CREATE OR REPLACE TEMP TABLE h_%s AS
      SELECT a.st, a.h, ab(a.v, %s) AS raw, epa(ab(a.v, %s), r.v) AS pm
      FROM (SELECT * FROM %s WHERE st IN (SELECT %s FROM pr)) a %s
      JOIN (SELECT * FROM %s WHERE st IN (SELECT %s FROM pr)) r USING (st, h)",
      io, if (is.na(b)) "NULL" else "b.v", if (is.na(b)) "NULL" else "b.v",
      rd(need[[paste(io, "pm25_cf_1_a")]]), key, bj, rd(need[[paste(io, "humidity")]]), key))
  }
  q(sprintf("COPY (SELECT p.ist AS in_st, p.ost AS out_st, p.lon, p.lat, p.m AS dist_m, i.h, i.pm AS in_pm, o.pm AS out_pm,
                   i.raw AS in_raw, o.raw AS out_raw
            FROM pr p JOIN h_indoor i ON i.st = p.ist LEFT JOIN h_outdoor o ON o.st = p.ost AND o.h = i.h
            WHERE i.pm IS NOT NULL) TO '%s.tmp' (FORMAT parquet)", out))
  file.rename(paste0(out, ".tmp"), out)                     # only complete months land in the cache
  n <- g(sprintf("SELECT count(*) n, count(DISTINCT in_st) homes FROM read_parquet('%s')", out))
  cat(sprintf("%s: %d pairs, %d homes with data, %s indoor hours\n", m, npair, n$homes, format(n$n, big.mark = ",")))
}

# ---- 2. home-days (local standard time) ---------------------------------------------------------
hd_file <- file.path(odir, "pa_home_day_v2.parquet")
if (!file.exists(hd_file)) q(sprintf("COPY (
  WITH x AS (SELECT in_st, lon, lat, h + to_hours(CAST(round(lon / 15) AS INTEGER)) AS lt, in_pm, out_pm, in_raw, out_raw
             FROM read_parquet('%s/*.parquet'))
  SELECT in_st AS location_id, median(lon) AS lon, median(lat) AS lat, CAST(lt AS DATE) AS date,
    CASE WHEN count(in_pm) >= 18 THEN avg(in_pm) END AS in_pm,
    CASE WHEN count(out_pm) >= 18 THEN avg(out_pm) END AS out_pm,
    CASE WHEN count(in_pm) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(in_pm) FILTER (WHERE hour(lt) <= 5) END AS in_night,
    CASE WHEN count(out_pm) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(out_pm) FILTER (WHERE hour(lt) <= 5) END AS out_night,
    CASE WHEN count(in_raw) >= 18 THEN avg(in_raw) END AS in_raw,
    CASE WHEN count(out_raw) >= 18 THEN avg(out_raw) END AS out_raw,
    CASE WHEN count(in_raw) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(in_raw) FILTER (WHERE hour(lt) <= 5) END AS in_raw_night,
    CASE WHEN count(out_raw) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(out_raw) FILTER (WHERE hour(lt) <= 5) END AS out_raw_night
  FROM x GROUP BY in_st, CAST(lt AS DATE)
  HAVING CAST(lt AS DATE) BETWEEN DATE '%s' AND DATE '%s') TO '%s' (FORMAT parquet)", hdir, start_d, end_d, hd_file))
pa <- g(sprintf("SELECT * FROM read_parquet('%s') WHERE in_pm IS NOT NULL", hd_file)); pa$date <- as.Date(pa$date)
cat(sprintf("\nPurpleAir home-days: %s in %s homes\n", format(nrow(pa), big.mark = ","), format(length(unique(pa$location_id)), big.mark = ",")))

# ---- 3. HMS plumes over the PurpleAir homes (cached, resumes) ----------------------------------
hms_cache <- file.path(odir, "pa_hms.parquet"); zdir <- file.path(rdir, "hms", "zip")
done <- if (file.exists(hms_cache)) g(sprintf("SELECT location_id, CAST(date AS DATE) AS date, hms FROM read_parquet('%s')", hms_cache)) else
  data.frame(location_id = numeric(0), date = as.Date(character(0)), hms = integer(0))
done$date <- as.Date(done$date)
xy <- aggregate(cbind(lon, lat) ~ location_id, pa, median)
pts <- st_as_sf(xy, coords = c("lon", "lat"), crs = 4326)
todo <- setdiff(sort(unique(pa$date)), unique(done$date)); todo <- as.Date(todo, origin = "1970-01-01")
cat("HMS:", length(unique(done$date)), "days cached,", length(todo), "to do\n")
res <- list(done)
save_cache <- function(x) { dbWriteTable(con, "hms_tmp", x, overwrite = TRUE)
  q(sprintf("COPY hms_tmp TO '%s.tmp' (FORMAT parquet)", hms_cache)); file.rename(paste0(hms_cache, ".tmp"), hms_cache) }
for (k in seq_along(todo)) {
  d <- todo[k]; zf <- file.path(zdir, sprintf("hms_smoke%s.zip", format(d, "%Y%m%d")))
  if (!file.exists(zf)) next                                  # no HMS file: smoke status unknown
  ids <- unique(pa$location_id[pa$date == d])
  td <- file.path(tempdir(), format(d, "%Y%m%d")); dir.create(td, showWarnings = FALSE)
  ok <- tryCatch({ unzip(zf, exdir = td); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
  shp <- if (ok) list.files(td, pattern = "\\.shp$", full.names = TRUE, recursive = TRUE)[1] else NA
  poly <- if (!is.na(shp)) tryCatch(st_read(shp, quiet = TRUE), error = function(e) NULL) else NULL
  unlink(td, recursive = TRUE)
  h <- integer(length(ids))
  if (!is.null(poly) && nrow(poly)) {
    if (is.na(st_crs(poly))) st_crs(poly) <- 4326
    poly <- st_make_valid(st_transform(poly, 4326))
    hits <- suppressMessages(st_intersects(pts[match(ids, xy$location_id), ], poly))
    h <- as.integer(lengths(hits) > 0)
  }
  res[[length(res) + 1]] <- data.frame(location_id = ids, date = d, hms = h)
  if (k %% 50 == 0 || k == length(todo)) { save_cache(do.call(rbind, res)); cat(sprintf("  HMS %d/%d days\n", k, length(todo))) }
}
hms <- do.call(rbind, res)
pa <- merge(pa, hms, by = c("location_id", "date"))
cat("Home-days with an HMS file:", format(nrow(pa), big.mark = ","), "\n")

classify <- function(df) {      # smoke classes as in script 21, from the paired outdoor value
  df$mon <- as.integer(format(df$date, "%m"))
  cl <- df[df$hms == 0 & !is.na(df$out_pm), ]
  bm <- aggregate(out_pm ~ location_id + mon, cl, function(v) if (length(v) >= 10) median(v) else NA)
  names(bm)[3] <- "base_m"
  ba <- aggregate(out_pm ~ location_id, cl, function(v) if (length(v) >= 30) median(v) else NA); names(ba)[2] <- "base_a"
  df <- merge(merge(df, bm, all.x = TRUE), ba, all.x = TRUE)
  base <- ifelse(is.na(df$base_m), df$base_a, df$base_m); df$anom <- df$out_pm - base
  df$k <- ifelse(df$hms == 0, "0", ifelse(is.na(df$anom), NA,
          ifelse(df$anom < 5, "1", ifelse(df$anom < 15, "2", ifelse(df$anom < 35, "3", "4")))))
  df$mon <- NULL; df
}
pa <- classify(pa)

# ---- 4. AirGradient homes in the same months and area -------------------------------------------
hd <- read.csv(file.path(rdir, "sensitivity", "home_day.csv.gz"), stringsAsFactors = FALSE)
hd$date <- as.Date(hd$date); hd <- hd[hd$date >= start_d & hd$date <= end_d, ]
hd$paired <- toupper(as.character(hd$paired)) == "TRUE"
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)
ll <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lon", "lat")]
lower48 <- sa$location_id[!is.na(sa$us_state) & sa$us_state != "" & !sa$us_state %in% c("AK", "HI", "PR")]
hd <- merge(hd[hd$location_id %in% lower48, ], ll, by = "location_id")
sm <- read.csv(file.path(rdir, "smoke_global", "indoor_site_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "date", "class")]
sm$date <- as.Date(sm$date); sm$k <- substr(sm$class, 1, 1); sm$k[!sm$k %in% c("0", "1", "2", "3", "4")] <- NA
ag <- merge(hd, sm[, c("location_id", "date", "k")], all.x = TRUE)
ag <- data.frame(location_id = ag$location_id, lon = ag$lon, lat = ag$lat, date = ag$date, paired = ag$paired,
                 in_pm = ag$in_atmr, out_pm = ag$out_atmr, in_night = ag$in_atmr_night, out_night = ag$out_atmr_night,
                 in_raw = ag$in_raw, out_raw = ag$out_raw, in_raw_night = NA_real_, out_raw_night = NA_real_, k = ag$k)
cat(sprintf("AirGradient home-days, lower 48, same months: %s in %d homes (%d with an outdoor monitor within 100 m)\n\n",
            format(nrow(ag), big.mark = ","), length(unique(ag$location_id)), length(unique(ag$location_id[ag$paired]))))

# ---- 5. the same metrics for both ---------------------------------------------------------------
q3 <- function(v) { v <- v[!is.na(v)]; if (!length(v)) "" else sprintf("%.2f (%.2f-%.2f)", median(v), quantile(v, .25), quantile(v, .75)) }
gm <- function(v) { v <- v[!is.na(v) & v > 0]; if (length(v) >= 5) exp(mean(log(v))) else NA }
metrics <- function(d, net, sample) {
  out <- NULL
  add <- function(metric, value, n, note = "") out <<- rbind(out, data.frame(network = net, sample = sample, metric = metric,
                                                                              value = value, homes = n, note = note))
  add("home-days", format(nrow(d), big.mark = ","), length(unique(d$location_id)))
  # Liang: GM of per-home median night I/O on days with outdoor < 35 / > 55.4
  x <- d[!is.na(d$out_night) & d$out_night >= 1, ]; x$r <- x$in_night / x$out_night
  for (lab in c("< 35", "> 55.4")) {
    sel <- if (lab == "< 35") x$out_pm < 35 else x$out_pm > 55.4
    z <- x[!is.na(sel) & sel & !is.na(x$r) & is.finite(x$r), ]
    ph <- if (nrow(z)) aggregate(r ~ location_id, z, function(v) if (length(v) >= 3) median(v) else NA)$r else numeric(0)
    ph <- ph[!is.na(ph)]
    add(sprintf("GM night I/O, outdoor %s ug/m3 (Liang 2021: %s)", lab, if (lab == "< 35") "0.42" else "0.19"),
        if (length(ph) >= 5) sprintf("%.2f (IQR %.2f-%.2f)", gm(ph), quantile(ph, .25), quantile(ph, .75)) else "", length(ph))
  }
  # night infiltration slope
  z <- d[!is.na(d$in_night) & !is.na(d$out_night), ]
  fs <- vapply(split(z, z$location_id), function(y) {
    if (nrow(y) < 30 || sd(y$out_night) < 2) return(NA_real_)
    s <- unname(coef(lm(in_night ~ out_night, y))[2]); if (s > 1) NA_real_ else s }, numeric(1))
  add("night infiltration slope Finf (slopes > 1 removed)", q3(fs), sum(!is.na(fs)))
  # O'Dell: HMS smoke-impacted (1-4) vs smoke-free (0)
  z <- d[!is.na(d$k), ]
  per <- do.call(rbind, lapply(split(z, z$location_id), function(y) {
    s <- y$k %in% c("1", "2", "3", "4"); cl <- y$k == "0"
    if (sum(s) < 5 || sum(cl) < 10) return(NULL)
    ys <- y[s & !is.na(y$out_pm), ]; sl <- NA
    if (nrow(ys) >= 10 && sd(ys$out_pm) > 0) { f <- summary(lm(in_pm ~ out_pm, ys))$coefficients
      if (nrow(f) == 2 && f[2, 4] < 0.05) sl <- 10 * f[2, 1] }
    mi_s <- median(y$in_pm[s], na.rm = TRUE); mi_c <- median(y$in_pm[cl], na.rm = TRUE)
    data.frame(diff = mi_s - mi_c, pct = if (!is.na(mi_c) && mi_c > 0) 100 * (mi_s / mi_c - 1) else NA, slope10 = sl,
               io = if (nrow(ys) >= 3) median(ys$in_pm / pmax(ys$out_pm, 0.1), na.rm = TRUE) else NA)
  }))
  if (!is.null(per)) {
    add("indoor PM2.5, smoke-impacted minus smoke-free days (ug/m3) (O'Dell: +4.2)", q3(per$diff), nrow(per))
    add("same, percent (O'Dell: +82%)", sprintf("%+.0f%%", median(per$pct, na.rm = TRUE)), nrow(per))
    add("indoor rise per 10 ug/m3 outdoor on smoke days (O'Dell: 2.1)", q3(per$slope10), sum(!is.na(per$slope10)))
    add("share of homes with I/O < 1 on smoke days", sprintf("%.0f%%", 100 * mean(per$io < 1, na.rm = TRUE)), sum(!is.na(per$io)))
  }
  # paired I/O, clear vs surface smoke (as in script 21)
  z <- d[!is.na(d$out_pm) & !is.na(d$k), ]
  io <- do.call(rbind, lapply(split(z, z$location_id), function(y) {
    cl <- y[y$k == "0", ]; s <- y[y$k %in% c("2", "3", "4"), ]
    if (nrow(s) < 5 || nrow(cl) < 30) return(NULL)
    data.frame(a = median(cl$in_pm / pmax(cl$out_pm, 0.1), na.rm = TRUE), b = median(s$in_pm / pmax(s$out_pm, 0.1), na.rm = TRUE)) }))
  if (!is.null(io)) add("I/O ratio, clear days -> surface-smoke days", sprintf("%.2f -> %.2f", median(io$a), median(io$b)), nrow(io),
                        sprintf("lower on smoke days in %d homes", sum(io$b < io$a)))
  out
}
by_class <- function(d, net) {
  z <- d[!is.na(d$k), ]; z$mon <- as.integer(format(z$date, "%m"))
  z0 <- z[z$k == "0", ]
  base <- merge(aggregate(cbind(bi = in_pm) ~ location_id + mon, z0, median),
                aggregate(cbind(bo = out_pm) ~ location_id + mon, z0, median), all = TRUE)
  z <- merge(z, base); z$in_anom <- z$in_pm - z$bi; z$out_anom <- z$out_pm - z$bo
  zs <- z[z$k %in% c("2", "3", "4"), ]
  s <- merge(aggregate(in_anom ~ k + location_id, zs, median), aggregate(out_anom ~ k + location_id, zs, median), all = TRUE)
  r <- do.call(rbind, lapply(split(s, s$k), function(y) data.frame(network = net, k = y$k[1], sensors = nrow(y),
          out_rise = round(median(y$out_anom, na.rm = TRUE), 2), in_rise = round(median(y$in_anom, na.rm = TRUE), 2))))
  r$in_per_out <- round(r$in_rise / r$out_rise, 2); r
}
west <- function(d) d[d$lon < -102.05, ]
uncorrected <- function(d) { d$in_pm <- d$in_raw; d$out_pm <- d$out_raw; d$in_night <- d$in_raw_night; d$out_night <- d$out_raw_night; d }
sets <- list(list("PurpleAir", "outdoor PurpleAir within 100 m", pa),
             list("AirGradient", "outdoor AirGradient within 100 m", ag[ag$paired, ]),
             list("AirGradient", "any outdoor reference (100 m or 25 km median)", ag))
res <- NULL
for (s in sets) for (v in c("EPA-corrected", "uncorrected")) {
  dv <- if (v == "uncorrected") uncorrected(s[[3]]) else s[[3]]
  r <- rbind(metrics(dv, s[[1]], "Lower 48, Jan 2022-Aug 2025"), metrics(west(dv), s[[1]], "West (longitude < -102)"))
  res <- rbind(res, cbind(r, pairing = s[[2]], pm = v))
}
write.csv(res, file.path(odir, "metrics.csv"), row.names = FALSE)
bc <- rbind(by_class(pa, "PurpleAir"), by_class(ag[ag$paired, ], "AirGradient, 100 m"), by_class(ag, "AirGradient, any outdoor ref"))
bc$k <- c("2" = "+5 to 15", "3" = "+15 to 35", "4" = "+35 or more")[bc$k]
write.csv(bc, file.path(odir, "by_class.csv"), row.names = FALSE)
print(res[res$sample == "Lower 48, Jan 2022-Aug 2025", c("network", "pairing", "pm", "metric", "value", "homes")], row.names = FALSE)
cat("\nIndoor vs outdoor rise on surface-smoke days, by smoke class (medians per home, then across homes):\n")
print(bc, row.names = FALSE)
dbDisconnect(con, shutdown = TRUE); options(op)
cat("\nFiles in", odir, "\n")
