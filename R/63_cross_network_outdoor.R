# 63_cross_network_outdoor.R
# Does the outdoor reference explain the low particle infiltration (and the low implied penetration) measured in
# AirGradient homes? Each AirGradient indoor home (United States) is paired with several outdoor references and its
# infiltration is recomputed on the same days with each:
#   AG own   : the outdoor AirGradient used so far (own sensor within 100 m, else the median of the 5 nearest within 25 km)
#   PA near  : the nearest outdoor PurpleAir within 5 km
#   PA 1 km  : the nearest outdoor PurpleAir if within 1 km
#   PA median: the hourly median of all outdoor PurpleAir within 5 km
#   EPA      : the nearest EPA monitor within 15 km (script 03), where its hourly data were downloaded
# A noisy or distant reference pulls an infiltration slope towards zero; a reference that is closer or averages more
# sensors should give a higher slope if that is what keeps infiltration low.
# PurpleAir outdoor data come from the hourly archive (PA_DIR) for January 2022 to August 2025, corrected with the same EPA
# formula on the mean of channels A and B (as script 29). Only stations within 5 km of an AirGradient home are kept.
#
# Inputs : PurpleAir archive, data/parquet/*.parquet, ag_sites.csv, co2/co2_network_offset_by_month.csv,
#          ref/aqs_hourly.csv.gz, ag_ref_nearest.csv, airexchange/pm_aer_by_home.csv (61), ventilation/home_metrics.csv (15)
# Outputs: data/derived/crossnet/pa_out_<month>.parquet (cache; stays on this computer)
#          data/derived/airexchange/crossnet_{coverage,infiltration,agreement,penetration,bend}.csv (aggregates)
# Needs DBI and duckdb. The first run reads 44 months of the PurpleAir archive (about 30-60 minutes); reruns use the cache.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient")
pa_dir <- path.expand(Sys.getenv("PA_DIR", "~/Downloads/PurpleAir_EPA"))
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); cdir <- file.path(rdir, "crossnet")
pq <- file.path(root, "data", "parquet", "*.parquet"); for (p in c(odir, cdir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 230)
NEAR_M <- 5000; CLOSE_M <- 1000; MAX_REF_M <- 15000; CAP <- 1000; MIN_DAYS <- 30; MIN_HOMES <- 20
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- hourly data, North America (as script 15, keeping raw readings too) -------------------------------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE net AS SELECT \"month\" AS ym, \"offset\" AS co2_off, noaa FROM read_csv('%s')", file.path(rdir, "co2", "co2_network_offset_by_month.csv"))
q("CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(rh_raw) AS rh, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(co2_raw) AS co2, avg(coalesce(temp_corr, temp_raw)) AS temp
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time),
   h2 AS (SELECT h.location_id, s.location_type, h.utc_time, h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
            CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm, rh,
            CASE WHEN co2 BETWEEN 300 AND 10000 THEN co2 END AS co2, CASE WHEN temp BETWEEN -40 AND 60 THEN temp END AS temp FROM h JOIN sites s USING (location_id))
   SELECT location_id, location_type, utc_time, CAST(lt AS DATE) AS date, hour(lt) AS hr, pm AS pm_raw, epa(pm, rh) AS pm_epa,
     CASE WHEN pm IS NOT NULL AND rh IS NOT NULL THEN 0.524*pm - 0.0862*rh + 5.75 END AS pm_lin,
     co2 + n.co2_off - n.noaa AS co2x, temp
   FROM h2 LEFT JOIN net n ON n.ym = concat(year(lt), '-', lpad(CAST(month(lt) AS VARCHAR), 2, '0'))", pq)
say("hourly table: ", g("SELECT count(*) AS n FROM hourly")$n, " rows")
# outdoor reference for each indoor home: own outdoor sensor(s) within 100 m, else the 5 nearest within 25 km (hourly median)
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_epa) AS out_epa, median(h.pm_raw) AS out_raw, median(h.pm_lin) AS out_lin, count(*) AS n_ref, min(r.m) <= 100 AS paired
   FROM refs r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
q("CREATE TABLE ih AS SELECT i.location_id, i.utc_time, i.date, i.hr, i.pm_epa AS in_epa, i.pm_raw AS in_raw, i.pm_lin AS in_lin, i.co2x, i.temp, o.out_epa, o.out_raw, o.out_lin, o.paired
   FROM hourly i JOIN oh o USING (location_id, utc_time) WHERE i.location_type = 'Indoor'")
say("indoor hours with an outdoor reference: ", g("SELECT count(*) AS n FROM ih")$n)

# ---- PurpleAir outdoor stations near AirGradient homes, month by month (cached) ------------------------------------------
q("CREATE MACRO ab(a, b) AS CASE WHEN a IS NULL THEN b WHEN b IS NULL THEN a
   WHEN abs(a - b) > 5 AND abs(a - b) / greatest((a + b) / 2, 0.01) > 0.7 THEN NULL ELSE (a + b) / 2 END")
NAMES <- "['ts','lon','lat','elev','st','cnt','v','note']"
rcsv <- function(f) sprintf("read_csv('%s', delim='\\t', header=true, names=%s, types={'ts': 'VARCHAR'}, ignore_errors=true)", f, NAMES)
rd <- function(f, keep) sprintf("(SELECT st, date_trunc('hour', strptime(left(ts, 19), '%%Y-%%m-%%dT%%H:%%M:%%S')) AS h, avg(v) AS v FROM %s WHERE v IS NOT NULL AND st IN (SELECT st FROM %s) GROUP BY 1, 2)", rcsv(f), keep)
q("CREATE TABLE agi AS SELECT location_id, lat, lon FROM sites WHERE location_type = 'Indoor'")
for (m in format(seq(as.Date("2022-01-01"), as.Date("2025-08-01"), by = "month"), "%Y_%m")) {
  out <- file.path(cdir, paste0("pa_out_", m, ".parquet")); if (file.exists(out)) next
  f <- function(v) file.path(pa_dir, sprintf("%s_purpleair_conus_outdoor_%s.txt", m, v)); if (!file.exists(f("humidity")) || !file.exists(f("pm25_cf_1_a"))) { cat(m, "missing files, skipped\n"); next }
  q("CREATE OR REPLACE TEMP TABLE pst AS SELECT st, median(lon) AS lon, median(lat) AS lat FROM %s WHERE lon IS NOT NULL GROUP BY st", rcsv(f("humidity")))
  q("CREATE OR REPLACE TEMP TABLE keep AS SELECT DISTINCT p.st, p.lon, p.lat FROM pst p JOIN agi a ON p.lat BETWEEN a.lat - 0.05 AND a.lat + 0.05 AND p.lon BETWEEN a.lon - 0.07 AND a.lon + 0.07")
  bq <- if (file.exists(f("pm25_cf_1_b"))) sprintf("LEFT JOIN %s b USING (st, h)", rd(f("pm25_cf_1_b"), "keep")) else ""
  q("COPY (SELECT a.st, k.lon, k.lat, a.h, ab(a.v, %s) AS raw, epa(ab(a.v, %s), r.v) AS pm FROM %s a %s JOIN %s r USING (st, h) JOIN keep k USING (st)) TO '%s.tmp' (FORMAT parquet)",
    if (nzchar(bq)) "b.v" else "NULL", if (nzchar(bq)) "b.v" else "NULL", rd(f("pm25_cf_1_a"), "keep"), bq, rd(f("humidity"), "keep"), out)
  file.rename(paste0(out, ".tmp"), out); say(m, ": ", g("SELECT count(DISTINCT st) AS n FROM read_parquet('%s')", out)$n, " PurpleAir outdoor stations near AirGradient homes")
}
fs <- list.files(cdir, "^pa_out_.*\\.parquet$", full.names = TRUE); if (!length(fs)) stop("no PurpleAir months were read")
q("CREATE TABLE pah AS SELECT st, h AS utc_time, median(lon) OVER (PARTITION BY st) AS lon, median(lat) OVER (PARTITION BY st) AS lat, pm FROM read_parquet('%s/pa_out_*.parquet') WHERE raw BETWEEN 0 AND %d AND pm IS NOT NULL", cdir, CAP)
q("CREATE TABLE pst AS SELECT st, any_value(lon) AS lon, any_value(lat) AS lat FROM pah GROUP BY st")
q("CREATE TABLE pdist AS SELECT a.location_id, p.st, 2 * 6371000 * asin(sqrt(pow(sin(radians(p.lat - a.lat) / 2), 2) + cos(radians(a.lat)) * cos(radians(p.lat)) * pow(sin(radians(p.lon - a.lon) / 2), 2))) AS m
   FROM agi a JOIN pst p ON p.lat BETWEEN a.lat - 0.05 AND a.lat + 0.05 AND p.lon BETWEEN a.lon - 0.07 AND a.lon + 0.07")
q("DELETE FROM pdist WHERE m > %d", NEAR_M)
q("CREATE TABLE pnear AS SELECT location_id, arg_min(st, m) AS st, min(m) AS m FROM pdist GROUP BY location_id")
say(g("SELECT count(*) AS n FROM pnear")$n, " AirGradient indoor homes with an outdoor PurpleAir within ", NEAR_M / 1000, " km")

# ---- daily indoor and outdoor means with each reference (local standard time of the home) ---------------------------------
q("CREATE TABLE ref_h AS
   SELECT i.location_id, i.utc_time, i.date, i.in_epa, i.out_epa AS ag_own, pn.pm AS pa_near, CASE WHEN n.m <= %d THEN pn.pm END AS pa_1km, pm5.pa_med
   FROM ih i LEFT JOIN pnear n USING (location_id)
   LEFT JOIN pah pn ON pn.st = n.st AND pn.utc_time = i.utc_time
   LEFT JOIN (SELECT d.location_id, p.utc_time, median(p.pm) AS pa_med FROM pdist d JOIN pah p USING (st) GROUP BY d.location_id, p.utc_time) pm5 ON pm5.location_id = i.location_id AND pm5.utc_time = i.utc_time
   WHERE i.in_epa IS NOT NULL", CLOSE_M)
dd <- g("SELECT location_id, date, avg(in_epa) AS cin, avg(ag_own) AS ag_own, CASE WHEN count(pa_near) >= 18 THEN avg(pa_near) END AS pa_near, CASE WHEN count(pa_1km) >= 18 THEN avg(pa_1km) END AS pa_1km,
         CASE WHEN count(pa_med) >= 18 THEN avg(pa_med) END AS pa_med FROM ref_h GROUP BY location_id, date HAVING count(in_epa) >= 18 AND count(ag_own) >= 18")
dd$date <- as.Date(dd$date); say(nrow(dd), " home-days with indoor and own outdoor data")
rn <- read.csv(file.path(rdir, "ag_ref_nearest.csv"), stringsAsFactors = FALSE); rn <- rn[rn$location_type == "Indoor" & is.finite(rn$nearest_cont_m) & rn$nearest_cont_m <= MAX_REF_M, c("location_id", "nearest_cont_site")]
if (nrow(rn) && file.exists(file.path(rdir, "ref", "aqs_hourly.csv.gz"))) { dbWriteTable(con, "rn", rn, overwrite = TRUE)
  aq <- g("SELECT r.location_id, CAST(a.utc_time + to_hours(CAST(round(a.longitude / 15) AS INTEGER)) AS DATE) AS date, avg(a.value) AS epa_mon FROM read_csv('%s', nullstr = 'NA') a JOIN rn r ON r.nearest_cont_site = a.site_id
           WHERE a.value IS NOT NULL GROUP BY 1, 2 HAVING count(*) >= 18", file.path(rdir, "ref", "aqs_hourly.csv.gz")); aq$date <- as.Date(aq$date); dd <- merge(dd, aq, by = c("location_id", "date"), all.x = TRUE) } else dd$epa_mon <- NA
mo <- as.integer(format(dd$date, "%m")); dd$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold (Nov-Mar)", ifelse(mo %in% 5:9, "warm (May-Sep)", NA)); dd <- dd[!is.na(dd$season), ]
REFS <- c(ag_own = "AG own outdoor reference", pa_near = "nearest PurpleAir within 5 km", pa_1km = "nearest PurpleAir within 1 km", pa_med = "median of PurpleAir within 5 km", epa_mon = "EPA monitor within 15 km")
paired <- g("SELECT DISTINCT location_id, paired FROM ih WHERE paired"); dd$own_within_100m <- dd$location_id %in% paired$location_id
md <- function(v) if (sum(is.finite(v)) >= 5) round(median(v, na.rm = TRUE), 3) else NA

# ---- 1. coverage ---------------------------------------------------------------------------------------------------------
t1 <- data.frame(reference = REFS, homes = sapply(names(REFS), function(r) length(unique(dd$location_id[is.finite(dd[[r]])]))), home_days = sapply(names(REFS), function(r) sum(is.finite(dd[[r]]))))
cat("\n1. AirGradient indoor homes and days with each outdoor reference:\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "crossnet_coverage.csv"), row.names = FALSE)

# ---- 2. infiltration with each reference on the same days ---------------------------------------------------------------
slope <- function(y, x) { k <- is.finite(y) & is.finite(x); if (sum(k) < MIN_DAYS || var(x[k]) == 0) return(NA); cov(y[k], x[k]) / var(x[k]) }
t2 <- do.call(rbind, lapply(c("cold (Nov-Mar)", "warm (May-Sep)"), function(s) do.call(rbind, lapply(setdiff(names(REFS), "ag_own"), function(r) {
  z <- dd[dd$season == s & is.finite(dd$ag_own) & is.finite(dd[[r]]), ]; if (!nrow(z)) return(NULL)
  v <- do.call(rbind, lapply(split(z, z$location_id), function(w) data.frame(own = slope(w$cin, w$ag_own), alt = slope(w$cin, w[[r]]), r_out = if (nrow(w) >= MIN_DAYS) cor(w$ag_own, w[[r]]) else NA, own100 = w$own_within_100m[1])))
  v <- v[is.finite(v$own) & is.finite(v$alt), ]; if (nrow(v) < 10) return(NULL)
  data.frame(season = s, compared_with = REFS[[r]], homes = nrow(v), infiltration_with_AG_own = md(v$own), infiltration_with_this_reference = md(v$alt), median_ratio_this_over_own = md(v$alt / v$own),
             pct_homes_higher_with_this = round(100 * mean(v$alt > v$own)), median_correlation_of_the_two_outdoor_series = md(v$r_out), homes_with_own_AG_within_100m = sum(v$own100)) }))))
cat("\n2. Infiltration (daily slope of indoor on outdoor PM2.5, per home, same days) with the own AirGradient reference and with each alternative:\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "crossnet_infiltration.csv"), row.names = FALSE)

# ---- 3. implied penetration with each reference (cold season) -------------------------------------------------------------
pf <- file.path(odir, "pm_aer_by_home.csv")
if (file.exists(pf)) { pm <- read.csv(pf, stringsAsFactors = FALSE)
  t3 <- do.call(rbind, lapply(names(REFS), function(r) { z <- dd[dd$season == "cold (Nov-Mar)" & is.finite(dd[[r]]), ]; if (!nrow(z)) return(NULL)
    v <- do.call(rbind, lapply(split(z, z$location_id), function(w) data.frame(location_id = w$location_id[1], finf = slope(w$cin, w[[r]])))); v <- merge(v, pm[, c("location_id", "D_ar", "aer")], by = "location_id")
    v <- v[is.finite(v$finf) & is.finite(v$D_ar) & is.finite(v$aer), ]; if (nrow(v) < 10) return(NULL)
    data.frame(reference = REFS[[r]], homes = nrow(v), infiltration = md(v$finf), implied_penetration_P = md(v$finf * v$D_ar / v$aer), spearman_entry_rate_with_co2_aer = round(cor(v$finf * v$D_ar, v$aer, method = "spearman"), 2)) }))
  cat("\n3. Implied penetration (infiltration x particle loss rate / CO2 air exchange), cold season, by outdoor reference:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "crossnet_penetration.csv"), row.names = FALSE) }

# ---- 4. the bend on polluted days with PurpleAir as the outdoor reference -------------------------------------------------
fe <- function(df, y, X) { ok <- complete.cases(df[[y]], X); df <- df[ok, , drop = FALSE]; X <- X[ok, , drop = FALSE]
  keep <- df$location_id %in% names(which(table(df$location_id) >= 20)); df <- df[keep, , drop = FALSE]; X <- X[keep, , drop = FALSE]; if (length(unique(df$location_id)) < MIN_HOMES) return(NULL)
  dm <- function(v) v - ave(v, df$location_id); Xd <- apply(X, 2, dm); Y <- dm(df[[y]]); if (any(apply(Xd, 2, sd) == 0)) return(NULL)
  XtXi <- tryCatch(solve(crossprod(Xd)), error = function(e) NULL); if (is.null(XtXi)) return(NULL); b <- as.vector(XtXi %*% crossprod(Xd, Y)); u <- as.vector(Y - Xd %*% b)
  S <- rowsum(Xd * u, df$location_id); G <- nrow(S); V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi; list(b = b, se = sqrt(diag(V)), homes = G, n = nrow(df)) }
ci <- function(e, s) sprintf("%.3f (%.3f to %.3f)", e, e - 1.96 * s, e + 1.96 * s)
t4 <- do.call(rbind, lapply(c("cold (Nov-Mar)", "warm (May-Sep)"), function(s) do.call(rbind, lapply(names(REFS), function(r) {
  z <- dd[dd$season == s & is.finite(dd[[r]]) & is.finite(dd$pa_med), ]; x <- z[[r]]; f <- fe(z, "cin", cbind(out = x, above = pmax(x - 15, 0))); if (is.null(f) || sum(x > 15) < 100) return(NULL)
  data.frame(season = s, outdoor_reference = REFS[[r]], homes = f$homes, days = f$n, days_above_15 = sum(x > 15), slope_below_15 = ci(f$b[1], f$se[1]), change_above_15 = ci(f$b[2], f$se[2]), pct_change = round(100 * f$b[2] / f$b[1])) }))))
cat("\n4. Bent line at 15 ug/m3 for AirGradient indoor sensors with each outdoor reference (days with a PurpleAir median available):\n"); print(t4, row.names = FALSE); write.csv(t4, file.path(odir, "crossnet_bend.csv"), row.names = FALSE)
say("done. Files in ", odir); options(op)
