# =============================================================================
# AirGradient hourly data: setup, cleaning, coordinates, indoor/outdoor pairs
# Priyanka deSouza / CU Denver, drafted Oct 2026
#
# Reads the Parquet copies of Nick's yearly exports (../parquet/*.parquet,
# ~57.4M rows) through DuckDB into a local database file (airgradient.duckdb); nothing big
# is loaded into R's memory until you collect() a subset.
#
# Known issues handled here (see QC notes):
#   1. Year files overlap by one day -> exact duplicate rows dropped.
#   2. May 2025 - Feb 2026: ~380 sites have two *different* rows for the same
#      hour (AirGradient: raw vs 5-minute-bucket aggregation after a move to TimescaleDB
#      continuous aggregates) -> kept, flagged with dup_conflict = TRUE.
#   3. 121 virtual "average" locations (no Sensor ID) -> dropped.
#   4. "PM2.5 corrected" is not a uniform correction -> use pm25_raw and apply
#      your own correction downstream.
#   5. Local Date/Time is UTC+7 for every site -> use utc_time + site tz.
#   6. Coordinates: 103 missing, 2 out of range -> set to NA.
#   7. Indoor pm25_raw is exactly 0 in ~25% (2024) and ~45% (2025-26) of hours
#      (AirGradient, Oct 2026: Plantower's 2022-23 factory calibration change made some module
#      batches read too low below ~5-10 ug/m3; batches cannot be identified per device)
#      -> hourly I/O ratios are unstable; use ratios of means over events,
#      regression slopes (infiltration factor), or 0.3um counts.
#
# Tested: the SQL below was run against the 2024 and 2025 files (DuckDB 1.5).
# Building the full table takes a few minutes the first time.
# =============================================================================

# install.packages(c("DBI", "duckdb", "dplyr", "dbplyr", "lutz"))
library(DBI)
library(duckdb)
library(dplyr)

# ---- paths ------------------------------------------------------------------
root   <- "~/Downloads/AirGradient"            # change if you move the folder
pq_glob <- file.path(path.expand(root), "data", "parquet", "*.parquet")
coords_csv <- file.path(path.expand(root), "data", "raw", "location-coordinates.csv")

# Persistent database file: the cleaned table is built once (~10-20 min),
# then every later session just reconnects.
db_file <- file.path(path.expand(root), "data", "derived", "airgradient.duckdb")
con <- dbConnect(duckdb(), dbdir = db_file)
dbExecute(con, "SET threads = 4")
dbExecute(con, "SET memory_limit = '6GB'")       # adjust to your machine

# ---- raw hourly view ----------------------------------------------------------
dbExecute(con, sprintf("
  CREATE OR REPLACE VIEW hourly_raw AS
  SELECT * FROM read_parquet('%s')", pq_glob))

# ---- coordinates ------------------------------------------------------------
dbExecute(con, sprintf("
  CREATE OR REPLACE TABLE coords AS
  SELECT id AS location_id,
         CASE WHEN abs(latitude)  <= 90  AND abs(longitude) <= 180 THEN latitude  END AS lat,
         CASE WHEN abs(latitude)  <= 90  AND abs(longitude) <= 180 THEN longitude END AS lon
  FROM read_csv('%s', delim = ';', header = true)", coords_csv))

# ---- clean hourly table (built once) ----------------------------------------
# Drop exact duplicates (same site, hour and values); flag hours where the
# same site has two rows with *different* values.
if (!"hourly" %in% dbListTables(con)) dbExecute(con, "
  CREATE TABLE hourly AS
  WITH dedup AS (
    SELECT DISTINCT ON (location_id, utc_time, pm25_raw, pm1, pm10, pm03_count,
                        co2_raw, temp_raw, rh_raw, tvoc_index, nox_index, n_agg) *
    FROM hourly_raw
    WHERE sensor_id IS NOT NULL
  )
  SELECT d.location_id, d.location_name, d.location_type, d.sensor_id,
         d.utc_time, d.n_agg,
         d.pm25_raw, d.pm25_corr, d.pm1, d.pm10, d.pm03_count,
         d.co2_raw, d.temp_raw, d.temp_corr, d.rh_raw, d.rh_corr, d.heat_index,
         d.tvoc_ppb, d.tvoc_index, d.nox_index,
         count(*) OVER (PARTITION BY d.location_id, d.utc_time) > 1 AS dup_conflict,
         c.lat, c.lon
  FROM dedup d
  LEFT JOIN coords c USING (location_id)
  ORDER BY d.location_id, d.utc_time")

# Re-run the coordinates join if you get an updated coordinates file:
# dbExecute(con, "UPDATE hourly SET lat = c.lat, lon = c.lon FROM coords c WHERE hourly.location_id = c.location_id")

# ---- site table (small; safe to collect) -------------------------------------
sites <- tbl(con, sql("
  SELECT location_id, any_value(location_name) AS location_name,
         any_value(location_type) AS location_type, any_value(sensor_id) AS sensor_id,
         min(utc_time) AS first_utc, max(utc_time) AS last_utc,
         count(*) AS n_hours, any_value(lat) AS lat, any_value(lon) AS lon
  FROM hourly GROUP BY location_id")) |>
  collect() |>
  mutate(record_years = as.numeric(difftime(last_utc, first_utc, units = "days")) / 365.25,
         completeness = n_hours / (as.numeric(difftime(last_utc, first_utc, units = "hours")) + 1))

# Local time zone per site (for local-day averages, diurnal profiles)
sites$tz <- NA_character_
ok <- !is.na(sites$lat)
sites$tz[ok] <- lutz::tz_lookup_coords(sites$lat[ok], sites$lon[ok], method = "fast")

duckdb_register(con, "sites", sites, overwrite = TRUE)

# ---- indoor/outdoor pairs ------------------------------------------------------
# Every indoor site with an outdoor site within max_m metres (haversine).
max_m <- 100   # ~same building/property; try 2000 for neighbourhood pairing
pairs <- tbl(con, sql(sprintf("
  WITH s AS (SELECT * FROM sites WHERE lat IS NOT NULL)
  SELECT i.location_id AS indoor_id, o.location_id AS outdoor_id,
         i.location_name AS indoor_name, o.location_name AS outdoor_name,
         2 * 6371000 * asin(sqrt(
           pow(sin(radians(o.lat - i.lat) / 2), 2) +
           cos(radians(i.lat)) * cos(radians(o.lat)) *
           pow(sin(radians(o.lon - i.lon) / 2), 2))) AS dist_m,
         i.tz
  FROM s i JOIN s o
    ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor'
   AND abs(i.lat - o.lat) < 0.05 AND abs(i.lon - o.lon) < 0.05
  QUALIFY dist_m <= %d
      AND row_number() OVER (PARTITION BY i.location_id ORDER BY dist_m) = 1",
  max_m))) |> collect()

duckdb_register(con, "pairs", pairs, overwrite = TRUE)

# ---- paired hourly indoor/outdoor table (lazy) ------------------------------------
io <- tbl(con, sql("
  SELECT p.indoor_id, p.outdoor_id, p.dist_m, p.tz, i.utc_time,
         i.pm25_raw AS pm25_in,  o.pm25_raw AS pm25_out,
         i.pm1      AS pm1_in,   o.pm1      AS pm1_out,
         i.rh_raw   AS rh_in,    o.rh_corr  AS rh_out,
         i.co2_raw  AS co2_in,   o.co2_raw  AS co2_out,
         i.tvoc_index AS tvoc_in, i.temp_raw AS temp_in, o.temp_corr AS temp_out,
         i.dup_conflict OR o.dup_conflict AS dup_conflict
  FROM pairs p
  JOIN hourly i ON i.location_id = p.indoor_id
  JOIN hourly o ON o.location_id = p.outdoor_id AND o.utc_time = i.utc_time"))

# ---- quick look -------------------------------------------------------------
cat("Sites:", nrow(sites), " | with coords:", sum(ok),
    " | indoor sites with outdoor pair <=", max_m, "m:", nrow(pairs), "\n")
sites |> count(location_type, yrs = cut(record_years, c(0, 1, 2, 3, Inf), right = FALSE))

# Example: collect paired hours for 2025 only, then compute I/O ratios in R
# io_2025 <- io |> filter(utc_time >= "2025-01-01", utc_time < "2026-01-01", !dup_conflict) |> collect()

# Save small tables for reuse
# readr::write_csv(sites, file.path(path.expand(root), "data", "derived", "sites.csv"))
# readr::write_csv(pairs, file.path(path.expand(root), "data", "derived", "io_pairs_100m.csv"))
