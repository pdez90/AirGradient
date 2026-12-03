# =============================================================================
# AirGradient CO2 (and PM2.5) vs nearby BEACO2N nodes
#
# Input : ../parquet/*.parquet, ag_beaco2n_nearest.csv (04), beaco2n/beaco2n_hourly.csv.gz (09)
# Output: beaco2n/co2_outdoor_by_sensor.csv   outdoor AirGradient vs node, per sensor
#         beaco2n/co2_outdoor_by_month.csv    monthly offset per sensor (drift / ABC check)
#         beaco2n/co2_indoor_by_sensor.csv    indoor AirGradient vs outdoor node
#         beaco2n/paired_hourly.csv.gz        all paired hours
#
# Questions:
#  1. Outdoor offset: is AirGradient outdoor CO2 low by ~20 ppm, as the network-wide
#     daily minima (~406 ppm vs ~425 ppm background) suggest? Compared on
#     (a) all hours, (b) afternoon hours 12-17 local (well-mixed boundary layer,
#     least affected by local sources and node-sensor distance), (c) daily minima.
#  2. Does the offset change month to month (baseline correction resetting / drift)?
#  3. Indoor: share of hours an indoor sensor reads BELOW outdoor CO2. Indoor air
#     should not sit below outdoor air for long, so a large share points to an
#     indoor baseline set too low.
# BEACO2N CO2 used only at QC level 1a or 2 (drift-corrected / inspected).
# Needs DBI + duckdb (installed by script 05).
# =============================================================================

library(DBI)
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)
max_dist_m <- 2000

con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))

q("CREATE TABLE pairs AS
   SELECT location_id, location_name, location_type, lat, lon,
          beaco2n_id AS node_id, beaco2n_name AS node_name, beaco2n_m AS dist_m
   FROM read_csv('%s') WHERE beaco2n_m <= %d",
  file.path(rdir, "ag_beaco2n_nearest.csv"), max_dist_m)

q("CREATE TABLE node AS
   SELECT node_id::INTEGER AS node_id, CAST(utc_time AS TIMESTAMP) AS utc_time,
          TRY_CAST(co2_ppm AS DOUBLE) AS node_co2, co2_qc::VARCHAR AS co2_qc,
          TRY_CAST(pm25 AS DOUBLE) AS node_pm25
   FROM read_csv('%s', all_varchar = true)",
  file.path(rdir, "beaco2n", "beaco2n_hourly.csv.gz"))

q("CREATE TABLE ag AS
   SELECT DISTINCT ON (location_id, utc_time, co2_raw, pm25_raw) location_id, utc_time,
          co2_raw, pm25_raw, rh_raw
   FROM read_parquet('%s')
   WHERE location_id IN (SELECT location_id FROM pairs)",
  file.path(root, "data", "parquet", "*.parquet"))

q("CREATE TABLE paired AS
   SELECT p.location_id, p.location_name, p.location_type, p.node_id, p.node_name, p.dist_m,
          a.utc_time,
          a.utc_time + to_hours(CAST(round(p.lon / 15) AS INTEGER)) AS local_time,
          a.co2_raw AS ag_co2, n.node_co2, n.co2_qc,
          a.pm25_raw AS ag_pm25, n.node_pm25,
          count(*) OVER (PARTITION BY a.location_id, a.utc_time) > 1 AS dup_conflict
   FROM pairs p
   JOIN ag a USING (location_id)
   JOIN node n ON n.node_id = p.node_id AND n.utc_time = a.utc_time")

q("COPY paired TO '%s' (HEADER, DELIMITER ',', COMPRESSION gzip)",
  file.path(rdir, "beaco2n", "paired_hourly.csv.gz"))

# valid CO2 hours
q("CREATE VIEW co2 AS
   SELECT *, hour(local_time) AS lh, CAST(local_time AS DATE) AS lday, ag_co2 - node_co2 AS diff
   FROM paired
   WHERE NOT dup_conflict AND ag_co2 BETWEEN 300 AND 5000
     AND node_co2 BETWEEN 300 AND 1000 AND co2_qc IN ('1a', '2')")

out_s <- dbGetQuery(con, "
  WITH dmin AS (
    SELECT location_id, lday, min(ag_co2) AS ag_min, min(node_co2) AS node_min, count(*) AS h
    FROM co2 WHERE location_type = 'Outdoor' GROUP BY ALL HAVING count(*) >= 18)
  SELECT c.location_id, any_value(c.location_name) AS name, any_value(c.node_name) AS node,
         round(any_value(c.dist_m)) AS dist_m, count(*) AS hours,
         strftime(min(c.utc_time), '%Y-%m-%d') AS first, strftime(max(c.utc_time), '%Y-%m-%d') AS last,
         round(median(c.node_co2), 1) AS node_median,
         round(median(c.ag_co2), 1) AS ag_median,
         round(median(c.diff), 1) AS diff_all_hours,
         round(median(c.diff) FILTER (WHERE c.lh BETWEEN 12 AND 17), 1) AS diff_afternoon,
         round(corr(c.ag_co2, c.node_co2), 2) AS r_hourly,
         (SELECT round(median(ag_min - node_min), 1) FROM dmin WHERE dmin.location_id = c.location_id) AS diff_daily_min,
         (SELECT count(*) FROM dmin WHERE dmin.location_id = c.location_id) AS days
  FROM co2 c WHERE c.location_type = 'Outdoor'
  GROUP BY c.location_id ORDER BY hours DESC")
write.csv(out_s, file.path(rdir, "beaco2n", "co2_outdoor_by_sensor.csv"), row.names = FALSE)

out_m <- dbGetQuery(con, "
  SELECT location_id, any_value(location_name) AS name, strftime(date_trunc('month', utc_time), '%Y-%m') AS month,
         count(*) AS hours, round(median(diff) FILTER (WHERE lh BETWEEN 12 AND 17), 1) AS diff_afternoon,
         round(median(node_co2) FILTER (WHERE lh BETWEEN 12 AND 17), 1) AS node_afternoon
  FROM co2 WHERE location_type = 'Outdoor' GROUP BY location_id, month
  HAVING count(*) >= 200 ORDER BY location_id, month")
write.csv(out_m, file.path(rdir, "beaco2n", "co2_outdoor_by_month.csv"), row.names = FALSE)

in_s <- dbGetQuery(con, "
  SELECT location_id, any_value(location_name) AS name, any_value(node_name) AS node,
         round(any_value(dist_m)) AS dist_m, count(*) AS hours,
         round(median(node_co2), 1) AS outdoor_median, round(median(ag_co2), 1) AS indoor_median,
         round(quantile_cont(ag_co2, 0.05), 1) AS indoor_p05,
         round(100 * avg((ag_co2 < node_co2 - 10)::INT), 1) AS pct_hours_below_outdoor
  FROM co2 WHERE location_type = 'Indoor'
  GROUP BY location_id ORDER BY hours DESC")
write.csv(in_s, file.path(rdir, "beaco2n", "co2_indoor_by_sensor.csv"), row.names = FALSE)

pm <- dbGetQuery(con, "
  SELECT count(*) AS hours, round(corr(ag_pm25, node_pm25), 2) AS r,
         round(median(ag_pm25 / nullif(node_pm25, 0)) FILTER (WHERE node_pm25 >= 3), 2) AS median_ratio
  FROM paired WHERE location_type = 'Outdoor' AND NOT dup_conflict
    AND ag_pm25 IS NOT NULL AND node_pm25 IS NOT NULL")

# ---- console summary ----------------------------------------------------------------------------
cat("Paired hours (all):", dbGetQuery(con, "SELECT count(*) FROM paired")[[1]],
    "| valid CO2 hours:", dbGetQuery(con, "SELECT count(*) FROM co2")[[1]], "\n\n")
cat("OUTDOOR AirGradient minus BEACO2N CO2 (ppm), per sensor:\n")
print(out_s[, c("location_id", "name", "node", "dist_m", "hours", "days", "node_median", "ag_median",
                "diff_all_hours", "diff_afternoon", "diff_daily_min", "r_hourly")], row.names = FALSE)
if (nrow(out_s)) cat(sprintf("\nMedian across outdoor sensors: afternoon %.1f ppm | daily minimum %.1f ppm\n",
                     median(out_s$diff_afternoon, na.rm = TRUE), median(out_s$diff_daily_min, na.rm = TRUE)))
cat("\nINDOOR AirGradient vs outdoor BEACO2N, per sensor:\n")
print(in_s[, c("location_id", "name", "node", "dist_m", "hours", "outdoor_median", "indoor_median",
               "indoor_p05", "pct_hours_below_outdoor")], row.names = FALSE)
cat("\nOutdoor PM2.5, AirGradient raw vs BEACO2N (both Plantower): hours", pm$hours,
    "| r", pm$r, "| median ratio (node >= 3)", pm$median_ratio, "\n")
dbDisconnect(con, shutdown = TRUE)
