# =============================================================================
# Pair AirGradient outdoor sensors with hourly AQS reference data
#
# Inputs : ../parquet/*.parquet         AirGradient hourly (all years)
#          ref/aqs_hourly.csv.gz        from 03_download_aqs_hourly.R
#          ag_ref_nearest.csv           from 02_reference_proximity.R
# Outputs: ref/paired_ag_aqs_hourly.csv.gz   one row per sensor-hour
#          ref/pair_summary.csv              per-sensor stats (raw PM2.5 vs ref)
#          ref/ref_pm_series_used.csv        which AQS series fed each site
#
# Reference PM2.5: ONE value per site-hour (never averaged or stacked).
#   Series = site + parameter + POC (EPA sometimes renumbers the method code
#   of the same instrument, e.g. T640X 238 -> 638). Ranked per site:
#     1. 88101 (FRM/FEM) before 88502
#     2. nephelometers (88502 surrogate) excluded entirely
#     3. "(Corrected)" duplicate streams (T640 methods 736/738, 2023) last
#     4. then the series with the most valid hours
#   Each hour takes the highest-ranked series that has a value there. This
#   keeps sites continuous across instrument changes (e.g. BAM -> T640X), and
#   the chosen series is recorded per hour in ref_method / ref_poc: STRATIFY
#   by it in drift analyses, or an instrument swap can look like sensor drift.
# Reference NO2 (42602): series with the most valid hours per site.
#
# Times: AQS date_gmt/time_gmt and AirGradient utc_time are both hour-begin
# UTC; pair_summary reports correlation at lags -1/0/+1 h as a check.
# =============================================================================

for (p in c("DBI", "duckdb"))
  if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, repos = "https://cloud.r-project.org")
library(DBI)

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)
max_dist_m <- 1000          # must be <= the radius used in script 03

con <- dbConnect(duckdb::duckdb())
dbExecute(con, "SET threads = 4")
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))

# ---- reference data ------------------------------------------------------------
q("CREATE TABLE aqs AS
   SELECT site_id, parameter_code, poc::VARCHAR AS poc, method_code::VARCHAR AS method_code,
          method, CAST(utc_time AS TIMESTAMP) AS utc_time, TRY_CAST(value AS DOUBLE) AS value
   FROM read_csv('%s', all_varchar = true)
   WHERE TRY_CAST(value AS DOUBLE) IS NOT NULL",
  file.path(rdir, "ref", "aqs_hourly.csv.gz"))

q("CREATE TABLE pm_rank AS
   SELECT site_id, parameter_code, poc,
          string_agg(DISTINCT method_code, '/') AS method_codes,
          mode(method) AS method, count(*) AS n_hours,
          row_number() OVER (PARTITION BY site_id ORDER BY
             (parameter_code = '88101') DESC,
             bool_or(method ILIKE '%%corrected%%') ASC,
             count(*) DESC) AS rk
   FROM aqs
   WHERE parameter_code IN ('88101', '88502')
     AND method NOT ILIKE '%%nephelometry%%'
   GROUP BY site_id, parameter_code, poc")

q("CREATE TABLE ref_pm AS
   SELECT DISTINCT ON (a.site_id, a.utc_time)
          a.site_id, a.utc_time, a.value AS ref_pm25,
          a.parameter_code AS ref_param, a.poc AS ref_poc,
          a.method_code AS ref_method_code, a.method AS ref_method
   FROM aqs a JOIN pm_rank r USING (site_id, parameter_code, poc)
   WHERE a.method NOT ILIKE '%%nephelometry%%'
   ORDER BY a.site_id, a.utc_time, r.rk")

q("CREATE TABLE ref_no2 AS
   WITH s AS (SELECT site_id, poc, count(*) n,
                     row_number() OVER (PARTITION BY site_id ORDER BY count(*) DESC) rk
              FROM aqs WHERE parameter_code = '42602' GROUP BY site_id, poc)
   SELECT DISTINCT ON (a.site_id, a.utc_time) a.site_id, a.utc_time, a.value AS ref_no2_ppb
   FROM aqs a JOIN s USING (site_id, poc)
   WHERE a.parameter_code = '42602'
   ORDER BY a.site_id, a.utc_time, s.rk")

# ---- which sensors ----------------------------------------------------------------
q("CREATE TABLE pairs AS
   SELECT location_id, location_name, nearest_cont_site AS site_id,
          nearest_cont_m AS dist_m
   FROM read_csv('%s', all_varchar = false)
   WHERE location_type = 'Outdoor' AND nearest_cont_m <= %d",
  file.path(rdir, "ag_ref_nearest.csv"), max_dist_m)

# ---- AirGradient hourly for those sensors (deduplicated, as in script 01) ------------
q("CREATE TABLE ag AS
   WITH raw AS (
     SELECT DISTINCT ON (location_id, utc_time, pm25_raw, pm1, pm10, pm03_count,
                         co2_raw, temp_raw, rh_raw, tvoc_index, nox_index, n_agg) *
     FROM read_parquet('%s')
     WHERE location_id IN (SELECT location_id FROM pairs))
   SELECT location_id, utc_time, n_agg, pm25_raw, pm25_corr, pm1, pm10, pm03_count,
          temp_raw, temp_corr, rh_raw, rh_corr, co2_raw, tvoc_index,
          CASE WHEN nox_index BETWEEN 1 AND 500 THEN nox_index END AS nox_index,
          count(*) OVER (PARTITION BY location_id, utc_time) > 1 AS dup_conflict
   FROM raw",
  file.path(root, "data", "parquet", "*.parquet"))

# ---- pair ----------------------------------------------------------------------------
q("CREATE TABLE paired AS
   SELECT p.location_id, p.location_name, p.site_id, p.dist_m, g.*  EXCLUDE (location_id),
          r.ref_pm25, r.ref_param, r.ref_poc, r.ref_method_code, r.ref_method,
          n.ref_no2_ppb
   FROM pairs p
   JOIN ag g USING (location_id)
   JOIN ref_pm r ON r.site_id = p.site_id AND r.utc_time = g.utc_time
   LEFT JOIN ref_no2 n ON n.site_id = p.site_id AND n.utc_time = g.utc_time
   ORDER BY p.location_id, g.utc_time")

q("COPY paired TO '%s' (HEADER, DELIMITER ',', COMPRESSION gzip)",
  file.path(rdir, "ref", "paired_ag_aqs_hourly.csv.gz"))
q("COPY (SELECT * FROM pm_rank ORDER BY site_id, rk) TO '%s' (HEADER, DELIMITER ',')",
  file.path(rdir, "ref", "ref_pm_series_used.csv"))

# ---- per-sensor summary (raw PM2.5, no correction; lags as alignment check) -----------
summ <- dbGetQuery(con, "
  WITH x AS (
    SELECT *,
      lag(ref_pm25)  OVER w AS ref_prev, lead(ref_pm25) OVER w AS ref_next,
      lag(utc_time)  OVER w AS t_prev,   lead(utc_time) OVER w AS t_next
    FROM paired
    WHERE NOT dup_conflict AND pm25_raw IS NOT NULL
    WINDOW w AS (PARTITION BY location_id ORDER BY utc_time))
  SELECT location_id, any_value(location_name) AS name, any_value(site_id) AS site_id,
         round(any_value(dist_m)) AS dist_m,
         count(*) AS n_hours,
         strftime(min(utc_time), '%Y-%m-%d') AS first, strftime(max(utc_time), '%Y-%m-%d') AS last,
         count(DISTINCT ref_param || ref_poc) AS n_ref_series,
         round(avg(ref_pm25), 1) AS ref_mean, round(avg(pm25_raw), 1) AS ag_mean,
         round(regr_slope(pm25_raw, ref_pm25), 2) AS slope,
         round(regr_intercept(pm25_raw, ref_pm25), 1) AS intercept,
         round(regr_r2(pm25_raw, ref_pm25), 2) AS r2,
         round(sqrt(avg(power(pm25_raw - ref_pm25, 2))), 1) AS rmse,
         round(corr(pm25_raw, CASE WHEN t_prev = utc_time - INTERVAL 1 HOUR THEN ref_prev END), 3) AS r_lag_m1,
         round(corr(pm25_raw, ref_pm25), 3) AS r_lag0,
         round(corr(pm25_raw, CASE WHEN t_next = utc_time + INTERVAL 1 HOUR THEN ref_next END), 3) AS r_lag_p1,
         count(ref_no2_ppb) AS n_no2,
         round(corr(nox_index, ref_no2_ppb), 2) AS r_nox_no2
  FROM x GROUP BY location_id ORDER BY n_hours DESC")
write.csv(summ, file.path(rdir, "ref", "pair_summary.csv"), row.names = FALSE)

cat("Sensors within", max_dist_m, "m:", dbGetQuery(con, "SELECT count(*) FROM pairs")[[1]],
    "| with paired hours:", nrow(summ),
    "| paired sensor-hours:", dbGetQuery(con, "SELECT count(*) FROM paired")[[1]], "\n")
miss <- dbGetQuery(con, "SELECT location_id, location_name, site_id FROM pairs
                         WHERE location_id NOT IN (SELECT location_id FROM paired)")
if (nrow(miss)) { cat("\nSensors with no paired hours:\n"); print(miss, row.names = FALSE) }
cat("\nPer-sensor raw PM2.5 vs reference (uncorrected):\n")
print(summ[, c("location_id", "name", "dist_m", "n_hours", "first", "last", "n_ref_series",
               "ref_mean", "ag_mean", "slope", "r2", "rmse", "r_lag_m1", "r_lag0", "r_lag_p1",
               "r_nox_no2")], row.names = FALSE)
dbDisconnect(con, shutdown = TRUE)
