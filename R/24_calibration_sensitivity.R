# =============================================================================
# Calibration and evaluation sensitivity (reviewer points 1-3, 7)
#
# A. Which PM2.5 input does the correction use?
#    The export has one PM2.5 field ("raw"), which AirGradient says is Plantower
#    ATM. The EPA PurpleAir correction (Barkjohn 2021/2022) was derived for CF=1.
#    For the PMS5003, ATM = CF=1 below ~30 ug/m3 and ATM ~ 2/3 CF=1 above ~100.
#    We approximate CF=1 from ATM:  cf1 = atm (atm < 30); 1.5*atm (atm >= 66.7);
#    linear in between (continuous). AirGradient's own "corrected" field is
#    compared with EPA(ATM) and EPA(CF1-approx) to show which input it uses.
#    Relative humidity: the main analysis (scripts 06-22) uses raw RH, as AirGradient's
#    own EPA correction does. AirGradient's compensated RH (rh_corr) is run for comparison.
# B. Reference evaluation, versions of the correction (EPA on ATM with compensated RH;
#    EPA on ATM with raw RH = main analysis; EPA on CF1-approx with raw RH;
#    AirGradient network/regional fit), U.S. (AQS) and
#    outside the U.S. (OpenAQ), with
#      - all pairs (the excluded pairs retained) vs main exclusions,
#      - fits evaluated leaving one SENSOR out and leaving one REFERENCE SITE out,
#      - bias by reference concentration bin,
#      - provider metadata for the excluded pairs (from the OpenAQ tile cache).
# C. Indoor results under four PM versions: raw ATM (no correction), EPA(ATM),
#    EPA(ATM, raw RH), EPA(CF1-approx), EPA(ATM, raw RH) with exact-zero hours set missing; and
#    I/O thresholds (outdoor >= 3, 5, 10 ug/m3):
#      - paired homes (outdoor <= 100 m): I/O on clear vs surface-smoke days,
#        indoor rise / outdoor rise (smoke classes from script 21)
#      - heating season: indoor PM and I/O on cold vs warm days by region
#      - share of exact-zero hours by placement and year
# D. Night-time infiltration slopes (Finf) per home: OLS (as script 22), robust
#    (MASS::rlm, Huber), OLS without the top 2% outdoor nights, and the share of
#    homes with slopes outside [0, 1]; region medians with and without them.
# E. Writes data/derived/sensitivity/home_day.csv.gz (indoor home-days with all
#    PM versions, outdoor temperature) for script 25.
#
# Inputs : data/parquet, ag_sites.csv, sites/site_attributes.csv, ref/paired_ag_aqs_hourly.csv.gz,
#          openaq/{pairs, daily_pairs, excluded_pairs}.csv (+ cache/tiles), smoke_global/indoor_site_day.csv.gz
# Outputs: data/derived/sensitivity/*.csv (+ home_day.csv.gz)
# Needs DBI + duckdb, jsonlite, MASS (ships with R).
# =============================================================================

library(DBI)
root  <- path.expand("~/Downloads/AirGradient")
rdir  <- file.path(root, "data", "derived")
sdir  <- file.path(rdir, "sensitivity"); dir.create(sdir, showWarnings = FALSE)
pq    <- file.path(root, "data", "parquet", "*.parquet")
regions <- c("North America", "Europe", "Southeast Asia", "Other Asia", "Oceania", "Other")
op <- options(width = 200)

# ---- correction functions (R versions of the SQL macro in scripts 13-22) ----------------------------
epa <- function(pa, rh) {
  o <- rep(NA_real_, length(pa)); ok <- !is.na(pa) & !is.na(rh)
  p <- pa[ok]; h <- rh[ok]; r <- numeric(length(p))
  a <- p < 30; r[a] <- 0.524 * p[a] - 0.0862 * h[a] + 5.75
  b <- p >= 30 & p < 50; w <- p[b] / 20 - 1.5; r[b] <- (0.786 * w + 0.524 * (1 - w)) * p[b] - 0.0862 * h[b] + 5.75
  c3 <- p >= 50 & p < 210; r[c3] <- 0.786 * p[c3] - 0.0862 * h[c3] + 5.75
  d <- p >= 210 & p < 260; w <- p[d] / 50 - 4.2
  r[d] <- (0.69 * w + 0.786 * (1 - w)) * p[d] - 0.0862 * h[d] * (1 - w) + 2.966 * w + 5.75 * (1 - w) + 8.84e-4 * p[d]^2 * w
  e <- p >= 260; r[e] <- 2.966 + 0.69 * p[e] + 8.84e-4 * p[e]^2
  o[ok] <- r; o
}
cf1 <- function(atm) ifelse(atm < 30, atm, ifelse(atm >= 200 / 3, 1.5 * atm, 30 + (atm - 30) * 70 / (200 / 3 - 30)))
stats24 <- function(y, x) {           # y = reference, x = sensor
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 10) return(c(n = length(x), r2 = NA, slope = NA, intercept = NA, rmse = NA, nrmse = NA, bias = NA))
  f <- lm.fit(cbind(1, y), x)$coefficients
  c(n = length(x), r2 = cor(x, y)^2, slope = f[[2]], intercept = f[[1]], rmse = sqrt(mean((x - y)^2)),
    nrmse = 100 * sqrt(mean((x - y)^2)) / mean(y), bias = mean(x - y))
}
meets <- function(s) !is.na(s["r2"]) && s["r2"] >= 0.7 && abs(s["slope"] - 1) <= 0.35 && abs(s["intercept"]) <= 5 &&
  (s["rmse"] <= 7 || s["nrmse"] <= 30)
fitc <- function(d) { f <- lm(ref ~ raw + rh, d); coef(f) }
cv_pred <- function(d, group) {        # leave-one-group-out regional fit
  p <- rep(NA_real_, nrow(d))
  for (g in unique(d[[group]])) { tr <- d[[group]] != g; if (sum(tr) < 50) next
    cf <- fitc(d[tr, ]); te <- !tr; p[te] <- cf[1] + cf[2] * d$raw[te] + cf[3] * d$rh[te] }
  p
}
version_table <- function(dd, by) {   # dd: daily with ref, epa_atm, epa_cf1, fit_sensor, fit_site, location_id
  vs <- c(epa_atm = "EPA on ATM, compensated RH", epa_atmr = "EPA on ATM, raw RH", epa_cf1 = "EPA on CF=1 approx., raw RH",
          fit_sensor = "Regional fit, leave sensor out",
          fit_site = "Regional fit, leave reference site out", raw = "Raw ATM")
  do.call(rbind, lapply(split(dd, dd[[by]]), function(d) do.call(rbind, lapply(names(vs), function(v) {
    s <- stats24(d$ref, d[[v]])
    m <- sapply(split(d, d$location_id), function(z) { q <- stats24(z$ref, z[[v]]); if (q["n"] >= 30) meets(q) else NA })
    data.frame(group = d[[by]][1], version = vs[v], sensors = sum(!is.na(m)), t(round(s, 3)), meeting_targets = sum(m, na.rm = TRUE),
               row.names = NULL)
  }))))
}
bins_table <- function(dd, by) {
  dd$bin <- cut(dd$ref, c(-Inf, 5, 10, 20, 35, 60, Inf), c("<5", "5-10", "10-20", "20-35", "35-60", ">=60"), right = FALSE)
  a <- aggregate(cbind(n = 1, ref = dd$ref, b_atm = dd$epa_atm - dd$ref, b_atmr = dd$epa_atmr - dd$ref, b_cf1 = dd$epa_cf1 - dd$ref, raw_ratio = dd$raw / dd$ref),
                 list(group = dd[[by]], bin = dd$bin), function(v) if (length(v) && all(v == 1)) sum(v) else round(median(v, na.rm = TRUE), 2))
  a[order(a$group, a$bin), ]
}

# =============================================================================
# A + B (U.S.): AQS-paired hourly data
# =============================================================================
ag_sites <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
pf <- file.path(rdir, "ref", "paired_ag_aqs_hourly.csv.gz")
us_daily <- NULL
if (file.exists(pf)) {
  h <- read.csv(pf, stringsAsFactors = FALSE)
  h <- h[!is.na(h$pm25_raw) & h$pm25_raw >= 0 & h$pm25_raw <= 1000 & !is.na(h$ref_pm25) & !is.na(h$rh_raw) &
         !(h$pm25_raw > 5 & h$pm1 == h$pm25_raw & h$pm10 == h$pm25_raw), ]
  h <- h[order(h$location_id, h$utc_time), ]
  # hardware flags as in script 06: stuck (same value >= 5 ug/m3 for >= 6 h) and gross (> 10 x ref + 50)
  rl <- rle(paste(h$location_id, h$pm25_raw)); runlen <- rep(rl$lengths, rl$lengths)
  h <- h[!(h$pm25_raw >= 5 & runlen >= 6) & !(h$pm25_raw > 10 * h$ref_pm25 + 50), ]
  h$rh_m <- ifelse(is.na(h$rh_corr), h$rh_raw, h$rh_corr)
  h$epa_atm <- epa(h$pm25_raw, h$rh_m); h$epa_atmr <- epa(h$pm25_raw, h$rh_raw); h$epa_cf1 <- epa(cf1(h$pm25_raw), h$rh_raw)
  # A: which input does AirGradient's own corrected field use?
  if ("pm25_corr" %in% names(h)) {
    k <- !is.na(h$pm25_corr) & abs(h$pm25_corr - h$pm25_raw) > 0.05
    if (sum(k) > 100) {
      kk <- h[k, ]; kk$lev <- cut(kk$pm25_raw, c(-Inf, 30, 60, 100, Inf), c("<30", "30-60", "60-100", ">=100"), right = FALSE)
      ain <- aggregate(cbind(hours = 1, corr_over_epa_atm_rawRH = kk$pm25_corr / kk$epa_atmr, corr_over_epa_atm_corrRH = kk$pm25_corr / kk$epa_atm,
                             corr_over_epa_cf1_rawRH = kk$pm25_corr / kk$epa_cf1),
                       list(raw_level = kk$lev), function(v) if (all(v == 1)) sum(v) else round(median(v, na.rm = TRUE), 3))
      write.csv(ain, file.path(sdir, "airgradient_corrected_input.csv"), row.names = FALSE)
      cat("A. AirGradient's own 'corrected' PM2.5 vs EPA applied to ATM and to CF=1-approx (hours where corrected != raw):\n")
      print(ain, row.names = FALSE)
      cat("   ratio 1.00 = AirGradient applies the EPA equation to this input (ATM field with raw RH if the first column is 1.00).\n\n")
    }
  }
  lon <- ag_sites$lon[match(h$location_id, ag_sites$location_id)]
  h$lt <- as.POSIXct(h$utc_time, tz = "UTC") + 3600 * round(lon / 15)
  h$day <- as.Date(h$lt)
  key <- paste(h$location_id, h$day)
  agg <- function(v) tapply(v, key, mean)
  cnt <- tapply(h$ref_pm25, key, length)
  us_daily <- data.frame(key = names(cnt), n = as.integer(cnt), ref = agg(h$ref_pm25), raw = agg(h$pm25_raw), rh = agg(h$rh_m),
                         epa_atm = agg(h$epa_atm), epa_atmr = agg(h$epa_atmr), epa_cf1 = agg(h$epa_cf1), stringsAsFactors = FALSE)
  us_daily$location_id <- as.integer(sub(" .*", "", us_daily$key))
  us_daily$site_id <- h$site_id[match(us_daily$location_id, h$location_id)]
  us_daily <- us_daily[us_daily$n >= 18, ]
  smf <- file.path(rdir, "ref", "sensor_month_metrics.csv")     # drop failed sensor-months (script 06), as in script 07
  if (file.exists(smf)) {
    smm <- read.csv(smf, stringsAsFactors = FALSE)
    bad <- paste(smm$location_id, smm$month)[smm$status == "failed"]
    us_daily <- us_daily[!paste(us_daily$location_id, substr(sub("^[0-9]+ ", "", us_daily$key), 1, 7)) %in% bad, ]
  }
  keep <- names(which(table(us_daily$location_id) >= 30))
  us_daily <- us_daily[us_daily$location_id %in% keep, ]
  us_daily$fit_sensor <- cv_pred(us_daily, "location_id"); us_daily$fit_site <- cv_pred(us_daily, "site_id")
  us_daily$region <- "United States"
}

# =============================================================================
# B (outside U.S.): OpenAQ pairs, AirGradient daily means rebuilt from hourly data
# =============================================================================
pairs <- read.csv(file.path(rdir, "openaq", "pairs.csv"), stringsAsFactors = FALSE)
dp    <- read.csv(file.path(rdir, "openaq", "daily_pairs.csv"), stringsAsFactors = FALSE)
exf   <- file.path(rdir, "openaq", "excluded_pairs.csv")
excl  <- if (file.exists(exf)) read.csv(exf, stringsAsFactors = FALSE) else data.frame(location_id = integer(0))

con <- dbConnect(duckdb::duckdb())
dbExecute(con, "SET threads TO 1")   # deterministic: parallel summation order otherwise changes the last rounded digit between runs
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
q("CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
q("CREATE MACRO cf1(a) AS CASE WHEN a IS NULL THEN NULL WHEN a < 30 THEN a WHEN a >= 200.0/3 THEN 1.5*a
                               ELSE 30 + (a - 30) * 70 / (200.0/3 - 30) END")
q("CREATE TABLE sites AS
   SELECT s.location_id, s.location_type, s.lat, s.lon, a.country,
     CASE WHEN a.country IN ('USA', 'Canada', 'Mexico') THEN 'North America'
          WHEN a.region = 'Europe' THEN 'Europe'
          WHEN a.region = 'Thailand' OR (a.region = 'Asia (other)' AND s.lon BETWEEN 92 AND 128 AND s.lat < 25) THEN 'Southeast Asia'
          WHEN a.region = 'Asia (other)' THEN 'Other Asia'
          WHEN a.region = 'Oceania' THEN 'Oceania' ELSE 'Other' END AS rgroup
   FROM read_csv('%s', nullstr = 'NA') s JOIN read_csv('%s', nullstr = 'NA') a USING (location_id)
   WHERE s.lat IS NOT NULL
     AND ((s.location_type = 'Indoor'  AND s.model_class <> 'outdoor') OR
          (s.location_type = 'Outdoor' AND s.model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"),
  file.path(rdir, "sites", "site_attributes.csv"))

# hourly with all PM versions (indoor + outdoor, 2022+) -------------------------------------------------
q("CREATE TABLE hourly AS
   WITH h AS (
     SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(coalesce(rh_corr, rh_raw)) AS rh, avg(rh_raw) AS rhr,
            avg(pm1) AS pm1, avg(pm10) AS pm10,
            avg(coalesce(temp_corr, temp_raw)) AS temp
     FROM read_parquet('%s')
     WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites)
     GROUP BY location_id, utc_time),
   h2 AS (
     SELECT h.location_id, s.location_type, h.utc_time,
       h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
       CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm,
       rh, rhr, CASE WHEN temp BETWEEN -40 AND 60 THEN temp END AS temp
     FROM h JOIN sites s USING (location_id))
   SELECT location_id, location_type, utc_time, CAST(lt AS DATE) AS date, hour(lt) AS hr, year(lt) AS yr,
     pm AS v_raw, epa(pm, rh) AS v_atm, epa(pm, rhr) AS v_atmr, epa(cf1(pm), rhr) AS v_cf1,
     CASE WHEN pm > 0 THEN epa(pm, rhr) END AS v_nz, temp
   FROM h2", pq)
zeros <- g("SELECT location_type, yr, count(v_raw) AS hours, round(100 * avg(CAST(v_raw = 0 AS INTEGER)), 1) AS pct_zero,
              round(median(v_atm) FILTER (WHERE v_raw = 0), 2) AS epa_value_at_zero
            FROM hourly WHERE v_raw IS NOT NULL GROUP BY ALL ORDER BY location_type, yr")
write.csv(zeros, file.path(sdir, "zero_hours.csv"), row.names = FALSE)

q("CREATE TABLE daily AS
   SELECT location_id, location_type, date,
     CASE WHEN count(temp) >= 18 THEN avg(temp) END AS temp,
     CASE WHEN count(v_raw) >= 18 THEN avg(v_raw) END AS raw,
     CASE WHEN count(v_atm) >= 18 THEN avg(v_atm) END AS atm,
     CASE WHEN count(v_atmr) >= 18 THEN avg(v_atmr) END AS atmr,
     CASE WHEN count(v_cf1) >= 18 THEN avg(v_cf1) END AS cf1,
     CASE WHEN count(v_nz)  >= 12 THEN avg(v_nz)  END AS nz,
     CASE WHEN count(v_atm) FILTER (WHERE hr <= 5) >= 4 THEN avg(v_atm) FILTER (WHERE hr <= 5) END AS atm_night,
     CASE WHEN count(v_atmr) FILTER (WHERE hr <= 5) >= 4 THEN avg(v_atmr) FILTER (WHERE hr <= 5) END AS atmr_night,
     CASE WHEN count(v_cf1) FILTER (WHERE hr <= 5) >= 4 THEN avg(v_cf1) FILTER (WHERE hr <= 5) END AS cf1_night
   FROM hourly GROUP BY ALL")
q("CREATE OR REPLACE TABLE oaq_h AS
   SELECT p.location_id, CAST(p.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS DATE) AS date,
     avg(p.pm25_raw) AS pm, avg(coalesce(p.rh_corr, p.rh_raw)) AS rh, avg(p.rh_raw) AS rhr, avg(p.pm1) AS pm1, avg(p.pm10) AS pm10
   FROM read_parquet('%s') p JOIN sites s USING (location_id)
   WHERE p.location_id IN (%s) GROUP BY p.location_id, p.utc_time, s.lon",
  pq, paste(unique(c(pairs$location_id, -1)), collapse = ","))
oa <- g("SELECT location_id, date, count(*) AS n, avg(pm) AS raw, avg(rh) AS rh, avg(epa(pm, rh)) AS epa_atm, avg(epa(pm, rhr)) AS epa_atmr, avg(epa(cf1(pm), rhr)) AS epa_cf1
         FROM oaq_h WHERE pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) AND rh IS NOT NULL
         GROUP BY ALL HAVING count(*) >= 18")
oa$date <- as.character(oa$date)
dp$date <- as.character(dp$local_date)
od <- merge(dp[, c("location_id", "pm25_sensor_id", "date", "ref_pm25", "region", "country", "provider", "dist_m")], oa)
names(od)[names(od) == "ref_pm25"] <- "ref"
od <- od[!is.na(od$ref), ]
od$excluded <- od$location_id %in% excl$location_id
rg <- c("Europe" = "Europe", "Canada" = "Canada", "Thailand" = "Thailand", "Asia (other)" = "Other Asia")
od$group <- ifelse(od$region %in% names(rg), rg[od$region], "Other")
keep <- names(which(table(od$location_id) >= 30)); od <- od[od$location_id %in% keep, ]
cvg <- function(d) { d$fit_sensor <- cv_pred(d, "location_id"); d$fit_site <- cv_pred(d, "pm25_sensor_id"); d }
od_main <- do.call(rbind, lapply(split(od[!od$excluded, ], od$group[!od$excluded]), cvg))
od_all  <- do.call(rbind, lapply(split(od, od$group), cvg))

ev <- rbind(
  if (!is.null(us_daily)) cbind(pairs = "main", version_table(transform(us_daily, group = region), "group")),
  cbind(pairs = sprintf("main (%d excluded pairs dropped)", nrow(excl)), version_table(od_main, "group")),
  cbind(pairs = "all pairs retained", version_table(od_all, "group")))
write.csv(ev, file.path(sdir, "evaluation_versions.csv"), row.names = FALSE)
bt <- rbind(if (!is.null(us_daily)) bins_table(transform(us_daily, group = region), "group"), bins_table(od_main, "group"))
write.csv(bt, file.path(sdir, "bias_by_concentration.csv"), row.names = FALSE)
cat("B. Pooled 24-h agreement by correction version (bias = sensor - reference, ug/m3):\n")
print(ev[ev$version != "Raw ATM", c("pairs", "group", "version", "sensors", "n", "r2", "slope", "intercept", "rmse", "bias", "meeting_targets")], row.names = FALSE)
cat("\n   Median daily bias by reference concentration (b_atm = EPA on ATM, b_cf1 = EPA on CF=1 approx.):\n")
print(bt, row.names = FALSE)

# excluded pairs: provider metadata from the tile cache ------------------------------------------------
tdir <- file.path(rdir, "openaq", "cache", "tiles")
if (nrow(excl) && dir.exists(tdir)) {
  ids <- pairs$ref_location_id[match(excl$location_id, pairs$location_id)]
  # Metadata cache: the tile cache can hold several records per location with different names, and which one is found
  # first depends on file order, so resolved metadata are frozen in a cache file and reused. Delete the file or set
  # OPENAQ_META_REFRESH=1 to rebuild it from the tiles.
  mcache <- file.path(rdir, "openaq", "excluded_pairs_metadata_cache.csv")
  meta <- list()
  if (file.exists(mcache) && Sys.getenv("OPENAQ_META_REFRESH") != "1") {
    mc <- read.csv(mcache, stringsAsFactors = FALSE)
    for (i in seq_len(nrow(mc))) meta[[as.character(mc$ref_location_id[i])]] <- mc[i, ]
  }
  for (f in if (all(as.character(ids) %in% names(meta))) character(0) else sort(list.files(tdir, full.names = TRUE), method = "radix")) {
    r <- tryCatch(jsonlite::fromJSON(f, simplifyVector = FALSE), error = function(e) NULL)
    for (x in r$results) if (x$id %in% ids && is.null(meta[[as.character(x$id)]])) {
      `%||%` <- function(a, b) if (is.null(a)) b else a
      meta[[as.character(x$id)]] <- data.frame(ref_location_id = x$id, ref_name = x$name %||% NA, provider = x$provider$name %||% NA,
        owner = x$owner$name %||% NA, is_monitor = isTRUE(x$isMonitor),
        instruments = paste(vapply(x$instruments %||% list(), function(i) i$name %||% "", ""), collapse = "; "),
        parameters = paste(vapply(x$sensors %||% list(), function(s) s$parameter$name %||% "", ""), collapse = ","))
    }
  }
  if (length(meta)) {
    mtab <- do.call(rbind, meta); mtab <- mtab[order(mtab$ref_location_id), ]
    if (!file.exists(mcache) || Sys.getenv("OPENAQ_META_REFRESH") == "1" || nrow(mtab) > nrow(read.csv(mcache)))
      write.csv(mtab, mcache, row.names = FALSE)
    em <- merge(cbind(excl[, c("location_id", "country", "provider", "dist_m", "r2", "reason")], ref_location_id = ids),
                do.call(rbind, meta), by = "ref_location_id", all.x = TRUE, suffixes = c("", "_openaq"))
    write.csv(em, file.path(sdir, "excluded_pairs_metadata.csv"), row.names = FALSE)
    cat("\n   Excluded pairs with OpenAQ metadata:\n"); print(em[, c("country", "dist_m", "r2", "ref_name", "provider_openaq", "owner", "instruments", "parameters")], row.names = FALSE)
    shared <- pairs[pairs$ref_location_id %in% ids, c("location_id", "ref_location_id", "dist_m")]
    cat("   AirGradients paired to the same reference locations:\n"); print(shared, row.names = FALSE)
  }
}

# =============================================================================
# C. Indoor results under PM versions
# =============================================================================
q("CREATE TABLE dist AS
   SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) +
       cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor'
    AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5 / greatest(cos(radians(i.lat)), 0.3)")
q("DELETE FROM dist WHERE m > 25000")
q("CREATE TABLE oref AS
   WITH od AS (SELECT d.in_id, d.m, v.* FROM dist d JOIN daily v ON v.location_id = d.out_id)
   SELECT in_id AS location_id, date, min(m) <= 100 AS paired,
     coalesce(arg_min(temp, m) FILTER (WHERE m <= 100 AND temp IS NOT NULL), median(temp)) AS out_temp,
     coalesce(arg_min(raw, m) FILTER (WHERE m <= 100 AND raw IS NOT NULL), median(raw)) AS out_raw,
     coalesce(arg_min(atm, m) FILTER (WHERE m <= 100 AND atm IS NOT NULL), median(atm)) AS out_atm,
     coalesce(arg_min(atmr, m) FILTER (WHERE m <= 100 AND atmr IS NOT NULL), median(atmr)) AS out_atmr,
     coalesce(arg_min(cf1, m) FILTER (WHERE m <= 100 AND cf1 IS NOT NULL), median(cf1)) AS out_cf1,
     coalesce(arg_min(atm_night, m) FILTER (WHERE m <= 100 AND atm_night IS NOT NULL), median(atm_night)) AS out_atm_night,
     coalesce(arg_min(atmr_night, m) FILTER (WHERE m <= 100 AND atmr_night IS NOT NULL), median(atmr_night)) AS out_atmr_night,
     coalesce(arg_min(cf1_night, m) FILTER (WHERE m <= 100 AND cf1_night IS NOT NULL), median(cf1_night)) AS out_cf1_night
   FROM od GROUP BY in_id, date")
hd <- g("SELECT d.location_id, s.rgroup, d.date, o.paired, round(o.out_temp, 2) AS out_temp, round(d.temp, 2) AS in_temp,
           round(d.raw, 3) AS in_raw, round(d.atm, 3) AS in_atm, round(d.atmr, 3) AS in_atmr, round(d.cf1, 3) AS in_cf1, round(d.nz, 3) AS in_nz,
           round(d.atm_night, 3) AS in_atm_night, round(d.atmr_night, 3) AS in_atmr_night, round(d.cf1_night, 3) AS in_cf1_night,
           round(o.out_raw, 3) AS out_raw, round(o.out_atm, 3) AS out_atm, round(o.out_atmr, 3) AS out_atmr, round(o.out_cf1, 3) AS out_cf1,
           round(o.out_atm_night, 3) AS out_atm_night, round(o.out_atmr_night, 3) AS out_atmr_night, round(o.out_cf1_night, 3) AS out_cf1_night
         FROM daily d JOIN sites s USING (location_id) LEFT JOIN oref o USING (location_id, date)
         WHERE d.location_type = 'Indoor'")
dbDisconnect(con, shutdown = TRUE)
hd$date <- as.Date(hd$date); hd$paired <- as.logical(hd$paired); hd$paired[is.na(hd$paired)] <- FALSE
gz <- gzfile(file.path(sdir, "home_day.csv.gz"), "w"); write.csv(hd, gz, row.names = FALSE); close(gz)

sf <- file.path(rdir, "smoke_global", "indoor_site_day.csv.gz")
sm <- read.csv(sf, stringsAsFactors = FALSE)[, c("location_id", "date", "class")]
sm$date <- as.Date(sm$date); sm$k <- substr(sm$class, 1, 1)
x <- merge(hd, sm[, c("location_id", "date", "k")], all.x = TRUE)
x$smoke <- ifelse(x$k %in% c("2", "3", "4"), TRUE, ifelse(x$k == "0", FALSE, NA))
vers <- c(raw = "Raw ATM (no correction)", atm = "EPA on ATM, compensated RH", atmr = "EPA on ATM, raw RH",
          cf1 = "EPA on CF=1 approx., raw RH", nz = "EPA on ATM, raw RH, zero hours removed")
outv <- c(raw = "out_raw", atm = "out_atm", atmr = "out_atmr", cf1 = "out_cf1", nz = "out_atmr")

# C1 paired homes: I/O clear vs smoke, rise per outdoor rise -----------------------------------------
pz <- x[x$paired & !is.na(x$smoke), ]
c1 <- do.call(rbind, lapply(names(vers), function(v) do.call(rbind, lapply(c(3, 5, 10), function(th) {
  iv <- pz[[paste0("in_", v)]]; ov <- pz[[outv[v]]]
  ok <- !is.na(iv) & !is.na(ov) & ov >= th
  d <- data.frame(id = pz$location_id[ok], rg = pz$rgroup[ok], s = pz$smoke[ok], io = iv[ok] / ov[ok], i = iv[ok], o = ov[ok],
                  m = format(pz$date[ok], "%m"))
  per <- do.call(rbind, lapply(split(d, d$id), function(z) {
    if (sum(z$s) < 5 || sum(!z$s) < 30) return(NULL)
    ci <- median(z$i[!z$s]); co <- median(z$o[!z$s])
    data.frame(rg = z$rg[1], io_clear = median(z$io[!z$s]), io_smoke = median(z$io[z$s]),
               rise = (median(z$i[z$s]) - ci) / (median(z$o[z$s]) - co))
  }))
  if (is.null(per)) return(NULL)
  do.call(rbind, lapply(split(per, per$rg), function(z) data.frame(version = vers[v], io_min_outdoor = th, region = z$rg[1], homes = nrow(z),
    io_clear = round(median(z$io_clear), 2), io_smoke = round(median(z$io_smoke), 2),
    pct_lower_on_smoke = round(100 * mean(z$io_smoke < z$io_clear)), indoor_rise_per_outdoor_rise = round(median(z$rise, na.rm = TRUE), 2),
    row.names = NULL)))
}))))
write.csv(c1, file.path(sdir, "smoke_paired_versions.csv"), row.names = FALSE)

# C2 heating season --------------------------------------------------------------------------------------
x$season <- ifelse(x$out_temp < 10, "cold", ifelse(x$out_temp >= 20, "warm", NA))
c2 <- do.call(rbind, lapply(names(vers), function(v) {
  iv <- x[[paste0("in_", v)]]; ov <- x[[outv[v]]]
  d <- data.frame(id = x$location_id, rg = x$rgroup, s = x$season, i = iv, o = ov)[!is.na(x$season) & !is.na(iv), ]
  per <- aggregate(cbind(i = d$i, io = ifelse(!is.na(d$o) & d$o >= 3, d$i / d$o, NA)) ~ id + rg + s, d, median, na.action = na.pass)
  nn <- aggregate(i ~ id + s, d, length); per <- merge(per, setNames(nn, c("id", "s", "days"))); per <- per[per$days >= 14, ]
  w <- reshape(per[, c("id", "rg", "s", "i", "io")], idvar = c("id", "rg"), timevar = "s", direction = "wide")
  do.call(rbind, lapply(split(w, w$rg), function(z) data.frame(version = vers[v], region = z$rg[1],
    homes_cold = sum(!is.na(z$i.cold)), indoor_cold = round(median(z$i.cold, na.rm = TRUE), 2),
    homes_warm = sum(!is.na(z$i.warm)), indoor_warm = round(median(z$i.warm, na.rm = TRUE), 2),
    cold_minus_warm_within_home = round(median(z$i.cold - z$i.warm, na.rm = TRUE), 2),
    io_cold = round(median(z$io.cold, na.rm = TRUE), 2), io_warm = round(median(z$io.warm, na.rm = TRUE), 2), row.names = NULL)))
}))
c2 <- c2[order(match(c2$region, regions), c2$version), ]
write.csv(c2, file.path(sdir, "heating_versions.csv"), row.names = FALSE)

# =============================================================================
# D. Finf robustness (night-time slopes)
# =============================================================================
fin <- do.call(rbind, lapply(split(x, x$location_id), function(z) {
  out <- NULL
  for (v in c("atm", "atmr", "cf1")) for (s in c("all", "cold", "warm")) {
    zz <- if (s == "all") z else z[!is.na(z$season) & z$season == s, ]
    i <- zz[[paste0("in_", v, "_night")]]; o <- zz[[paste0("out_", v, "_night")]]; ok <- !is.na(i) & !is.na(o)
    if (sum(ok) < 30 || sd(o[ok]) < 2) next
    i <- i[ok]; o <- o[ok]
    ols <- coef(lm(i ~ o))[2]
    rob <- tryCatch(coef(MASS::rlm(i ~ o, maxit = 50))[2], error = function(e) NA)
    t98 <- o <= quantile(o, 0.98); trim <- if (sum(t98) >= 30) coef(lm(i[t98] ~ o[t98]))[2] else NA
    out <- rbind(out, data.frame(location_id = z$location_id[1], rgroup = z$rgroup[1], version = v, nights = s, n = length(i),
                                 ols = ols, robust = rob, trim98 = trim))
  }
  out
}))
rownames(fin) <- NULL
write.csv(fin, file.path(sdir, "finf_by_home.csv"), row.names = FALSE)
fs <- do.call(rbind, lapply(split(fin, list(fin$rgroup, fin$version, fin$nights), drop = TRUE), function(z) {
  inb <- z$ols >= 0 & z$ols <= 1
  data.frame(region = z$rgroup[1], version = z$version[1], nights = z$nights[1], homes = nrow(z),
             ols = round(median(z$ols), 3), robust = round(median(z$robust, na.rm = TRUE), 3), trim98 = round(median(z$trim98, na.rm = TRUE), 3),
             ols_in_0_1 = round(median(z$ols[inb]), 3), pct_above_1 = round(100 * mean(z$ols > 1), 1), pct_below_0 = round(100 * mean(z$ols < 0), 1),
             max_ols = round(max(z$ols), 2))
}))
fs <- fs[order(match(fs$region, regions), fs$version, fs$nights), ]
write.csv(fs, file.path(sdir, "finf_robustness.csv"), row.names = FALSE)

# ---- console -----------------------------------------------------------------------------------------
cat("\nC0. Exact-zero hours (raw PM2.5 = 0) by placement and year; EPA-corrected value assigned to those hours:\n"); print(zeros, row.names = FALSE)
cat("\nC1. Paired homes (outdoor <= 100 m): I/O on clear vs surface-smoke days under each PM version and minimum outdoor level for I/O:\n")
print(c1[c1$region %in% c("North America", "Europe", "Southeast Asia"), ], row.names = FALSE)
cat("\nC2. Heating season, indoor PM2.5 (median of per-home medians) and I/O on cold (< 10 C) vs warm (>= 20 C) days:\n")
print(c2[c2$region %in% c("North America", "Europe", "Oceania", "Other Asia"), ], row.names = FALSE)
cat("\nD. Night-time infiltration slopes: OLS (as in scripts 15/22), robust (Huber), OLS without the top 2% outdoor nights,\n   median of OLS within [0, 1], and % of homes outside [0, 1]:\n")
print(fs[fs$version == "atm", ], row.names = FALSE)
cat("\n   Same with EPA on ATM with raw RH (atmr) and on CF=1 approx. (cf1), all nights:\n"); print(fs[fs$version != "atm" & fs$nights == "all", ], row.names = FALSE)
options(op)
cat("\nFiles in", sdir, "(home_day.csv.gz is input to script 25)\n")
