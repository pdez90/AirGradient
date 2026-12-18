# 120_purpleair_generation_floor.R
# Do PurpleAir sensors that often read under 1 ug/m3 belong to the newer Plantower design ("PMS-U")?
# Outdoor sensors only: the partner outdoor sensors of the PurpleAir indoor/outdoor pairs (script 29/62, hourly_v2), labelled by
# Plantower generation from EPA RSIG 0.3 and 0.5 um particle counts (PMS_VERSIONS; 23 quarterly three-hour snapshots, January 2020
# to July 2025, outdoor sensors only). A sensor is "PMS-U" when either channel had a 0.5/0.3 um count ratio above 0.4 at any
# snapshot (Searle et al. 2023), "original" when it was classified and never did, "unclassified" when it had no usable snapshot.
# The label covers the sensor's whole record (about 2% of classified sensors changed generation between snapshots).
#   Neighbour reference: for each hour, the median raw (CF=1, mean of channels) PM2.5 of the ORIGINAL outdoor sensors in the same
#   0.5 x 0.5 degree cell, required to have 5 or more such sensors that hour (the sensor itself is included when it is original).
#   Comparison hours: neighbour median 3 to 10 ug/m3. Sensors with 200 or more comparison hours are kept.
#   Per sensor: share of comparison hours with its own raw reading under 1 ug/m3; "often under 1" = 20% of comparison hours or more;
#   median of its reading divided by the neighbour median.
# Indoor check: indoor sensors that also reported as outdoor sensors at a snapshot keep that label; share of home-days with daily
# mean indoor raw under 1 ug/m3 (as script 119).
# Inputs : purpleair_same_period/hourly_v2/*.parquet, PMS_VERSIONS (rsig_versions_by_sensor.csv)
# Outputs: data/derived/airexchange/pa_generation_floor.csv (aggregates only, no monitor identifiers)
suppressPackageStartupMessages(library(DBI)); options(width = 220)
root <- path.expand("~/Downloads/AirGradient"); odir <- file.path(root, "data", "derived", "airexchange"); dir.create(odir, showWarnings = FALSE, recursive = TRUE)
hv <- file.path(root, "data", "derived", "purpleair_same_period", "hourly_v2", "*.parquet")
vf <- path.expand(Sys.getenv("PMS_VERSIONS", "~/Downloads/PurpleAir_EPA/pms_version/rsig/rsig_versions_by_sensor.csv")); stopifnot(file.exists(vf))
CELL <- 0.5; MIN_NB <- 5; LO <- 3; HI <- 10; MIN_H <- 200; OFTEN <- 0.20; FLOOR <- 1
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(s) invisible(dbExecute(con, s)); g <- function(s) dbGetQuery(con, s)
q(sprintf("CREATE TABLE vs AS SELECT CAST(sensor_index AS BIGINT) AS st, any_U FROM read_csv('%s')", vf))
q(sprintf("CREATE TABLE o AS SELECT out_st AS st, h, avg(out_raw) AS raw, median(lon) AS lon, median(lat) AS lat FROM read_parquet('%s') WHERE out_st IS NOT NULL AND out_raw BETWEEN 0 AND 1000 GROUP BY 1, 2", hv))
q("CREATE TABLE s AS SELECT o.st, median(o.lon) AS lon, median(o.lat) AS lat, year(min(o.h)) AS fy, any_value(CASE WHEN v.st IS NULL THEN 'unclassified' WHEN v.any_U = 1 THEN 'PMS-U' ELSE 'original' END) AS gen
   FROM o LEFT JOIN vs v USING (st) GROUP BY 1")
cat("Outdoor partner sensors by generation (all hours):\n"); print(g("SELECT gen, count(*) AS sensors FROM s GROUP BY 1 ORDER BY 1"), row.names = FALSE)
q(sprintf("CREATE TABLE oc AS SELECT o.st, o.h, o.raw, floor(s.lon / %f) AS cx, floor(s.lat / %f) AS cy, s.gen, s.fy FROM o JOIN s USING (st)", CELL, CELL))
q(sprintf("CREATE TABLE cell AS SELECT cx, cy, h, median(raw) AS nb FROM oc WHERE gen = 'original' GROUP BY 1, 2, 3 HAVING count(*) >= %d", MIN_NB))
q(sprintf("CREATE TABLE ps AS SELECT oc.st, oc.gen, oc.fy, count(*) AS nh, avg(CAST(oc.raw < %f AS INTEGER)) AS p1, median(oc.raw / c.nb) AS rel
   FROM oc JOIN cell c USING (cx, cy, h) WHERE c.nb BETWEEN %f AND %f GROUP BY 1, 2, 3 HAVING count(*) >= %d", FLOOR, LO, HI, MIN_H))
cat(sprintf("\nRules: neighbour = median raw PM2.5 of >= %d original outdoor sensors in the same %.1f-degree cell and hour; comparison hours = neighbour %g-%g ug/m3;\n       sensors with >= %d comparison hours; 'often under 1' = own raw < %g ug/m3 in >= %.0f%% of comparison hours.\n", MIN_NB, CELL, LO, HI, MIN_H, FLOOR, 100 * OFTEN))
by_gen <- function(w, lab) { r <- g(sprintf("SELECT gen, count(*) AS sensors, sum(nh) AS comparison_hours, round(100 * median(p1), 1) AS median_pct_hours_under_1, round(100 * avg(p1), 1) AS mean_pct_hours_under_1,
   sum(CAST(p1 >= %f AS INTEGER)) AS sensors_often_under_1, round(100 * avg(CAST(p1 >= %f AS INTEGER)), 1) AS pct_sensors_often_under_1, round(median(rel), 2) AS median_ratio_to_neighbours
   FROM ps WHERE %s GROUP BY 1 ORDER BY 1", OFTEN, OFTEN, w)); cbind(subset = lab, r) }
mix <- function(w, lab) { r <- g(sprintf("SELECT CASE WHEN p1 >= %f THEN 'often under 1' ELSE 'rarely under 1' END AS floor_group, count(*) AS sensors, sum(CAST(gen = 'PMS-U' AS INTEGER)) AS pms_u_sensors,
   round(100 * avg(CAST(gen = 'PMS-U' AS INTEGER)), 1) AS pct_pms_u FROM ps WHERE gen <> 'unclassified' AND %s GROUP BY 1 ORDER BY 1", OFTEN, w)); cbind(subset = lab, r) }
t1 <- rbind(by_gen("TRUE", "all sensors"), by_gen("fy BETWEEN 2021 AND 2022", "first seen 2021-2022"))
t2 <- rbind(mix("TRUE", "all classified sensors"), mix("fy BETWEEN 2021 AND 2022", "classified, first seen 2021-2022"))
cat("\n1. Near-zero readings by generation, on comparison hours:\n"); print(t1, row.names = FALSE)
cat("\n2. Generation mix of sensors that often or rarely read under 1 (classified sensors only):\n"); print(t2, row.names = FALSE)
# indoor sensors labelled from an outdoor period
q(sprintf("CREATE TABLE ind AS SELECT in_st AS st, CAST(h + to_hours(CAST(round(lon / 15) AS INTEGER)) AS DATE) AS d, avg(in_raw) AS r FROM read_parquet('%s') WHERE in_raw BETWEEN 0 AND 1000 GROUP BY 1, 2 HAVING count(*) >= 18", hv))
t3 <- g(sprintf("SELECT CASE WHEN v.any_U = 1 THEN 'PMS-U' ELSE 'original' END AS gen, count(DISTINCT i.st) AS indoor_sensors, count(*) AS home_days, round(100 * avg(CAST(i.r < %f AS INTEGER)), 1) AS pct_days_under_1
   FROM ind i JOIN vs v USING (st) GROUP BY 1 ORDER BY 1", FLOOR))
cat("\n3. Indoor sensors labelled from a period when they reported as outdoor sensors (home-days with 18+ hours; all indoor days, not only those in script 119's sample):\n"); print(t3, row.names = FALSE)
out <- rbind(data.frame(table = "by generation", t1[, c("subset", "gen", "sensors", "comparison_hours", "median_pct_hours_under_1", "pct_sensors_often_under_1", "median_ratio_to_neighbours")], floor_group = NA, pct_pms_u = NA),
             data.frame(table = "mix by floor group", subset = t2$subset, gen = NA, sensors = t2$sensors, comparison_hours = NA, median_pct_hours_under_1 = NA, pct_sensors_often_under_1 = NA, median_ratio_to_neighbours = NA, floor_group = t2$floor_group, pct_pms_u = t2$pct_pms_u))
write.csv(out, file.path(odir, "pa_generation_floor.csv"), row.names = FALSE); write.csv(t3, file.path(odir, "pa_generation_floor_indoor.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n")
