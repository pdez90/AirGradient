# 66_outdoor_agreement_by_distance.R
# Supplementary check: how well do outdoor PM2.5 sensors agree with each other, by distance and network? This sets the
# expected disagreement between a home's true outdoor air and the outdoor reference assigned to it.
# Pairs of outdoor monitors and daily means (local standard time, 18 or more hours, EPA-corrected for low-cost sensors):
#   AirGradient - AirGradient, AirGradient - PurpleAir, PurpleAir - PurpleAir, AirGradient - EPA monitor, PurpleAir - EPA monitor
# in distance bands under 100 m, 100-500 m, 500 m-1 km, 1-2 km, 2-5 km, 5-10 km (up to 300 random pairs per band and type).
# For each pair: daily correlation, median ratio and median absolute difference over shared days (30 or more).
# PurpleAir stations are those within 5 km of an AirGradient home (script 63 cache), January 2022 to August 2025.
# Inputs : data/parquet/*.parquet, ag_sites.csv, co2/co2_network_offset_by_month.csv, crossnet/pa_out_*.parquet (63),
#          ref/aqs_hourly.csv.gz (03)
# Outputs: data/derived/airexchange/outdoor_agreement_by_distance.csv (aggregates)
# Needs DBI and duckdb.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); cdir <- file.path(rdir, "crossnet")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230)
MAX_PAIRS <- 300; MIN_DAYS <- 30; CAP <- 1000
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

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

# ---- daily outdoor means for each network ---------------------------------------------------------------------------------
q("CREATE TABLE od AS
   SELECT 'AG' AS net, CAST(h.location_id AS VARCHAR) AS id, s.lat, s.lon, h.date, avg(h.pm_epa) AS pm FROM hourly h JOIN sites s USING (location_id)
   WHERE h.location_type = 'Outdoor' AND h.pm_raw <= %d GROUP BY 1, 2, 3, 4, 5 HAVING count(h.pm_epa) >= 18", CAP)
if (length(list.files(cdir, "^pa_out_.*\\.parquet$"))) q("INSERT INTO od
   WITH p AS (SELECT st, median(lon) OVER (PARTITION BY st) AS lon, median(lat) OVER (PARTITION BY st) AS lat, h, pm FROM read_parquet('%s/pa_out_*.parquet') WHERE raw BETWEEN 0 AND %d AND pm IS NOT NULL)
   SELECT 'PA', CAST(st AS VARCHAR), lat, lon, CAST(h + to_hours(CAST(round(lon / 15) AS INTEGER)) AS DATE), avg(pm) FROM p GROUP BY 2, 3, 4, 5 HAVING count(pm) >= 18", cdir, CAP)
if (file.exists(file.path(rdir, "ref", "aqs_hourly.csv.gz"))) q("INSERT INTO od
   SELECT 'EPA', site_id, latitude, longitude, CAST(utc_time + to_hours(CAST(round(longitude / 15) AS INTEGER)) AS DATE), avg(value) FROM read_csv('%s', nullstr = 'NA')
   WHERE value IS NOT NULL GROUP BY 2, 3, 4, 5 HAVING count(*) >= 18", file.path(rdir, "ref", "aqs_hourly.csv.gz"))
q("CREATE TABLE stn AS SELECT net, id, any_value(lat) AS lat, any_value(lon) AS lon, count(*) AS days FROM od GROUP BY net, id HAVING count(*) >= %d", MIN_DAYS)
say(paste(apply(g("SELECT net, count(*) AS n FROM stn GROUP BY net ORDER BY net"), 1, paste, collapse = ": "), collapse = ", "), " outdoor monitors with 30 or more days")

# ---- pairs by distance band, sampled ------------------------------------------------------------------------------------
q("SELECT setseed(0.42)")
q("CREATE TABLE pairs AS WITH c AS (
     SELECT a.net AS net_a, a.id AS id_a, b.net AS net_b, b.id AS id_b,
       2 * 6371000 * asin(sqrt(pow(sin(radians(b.lat - a.lat) / 2), 2) + cos(radians(a.lat)) * cos(radians(b.lat)) * pow(sin(radians(b.lon - a.lon) / 2), 2))) AS m
     FROM stn a JOIN stn b ON b.lat BETWEEN a.lat - 0.1 AND a.lat + 0.1 AND b.lon BETWEEN a.lon - 0.13 AND a.lon + 0.13
     WHERE (a.net < b.net OR (a.net = b.net AND a.id < b.id)) AND NOT (a.net = 'EPA' AND b.net = 'EPA')),
   d AS (SELECT *, concat(net_a, ' - ', net_b) AS type, CASE WHEN m < 100 THEN '1 under 100 m' WHEN m < 500 THEN '2 100-500 m' WHEN m < 1000 THEN '3 500 m-1 km'
          WHEN m < 2000 THEN '4 1-2 km' WHEN m < 5000 THEN '5 2-5 km' WHEN m < 10000 THEN '6 5-10 km' END AS band FROM c)
   SELECT * FROM (SELECT *, row_number() OVER (PARTITION BY type, band ORDER BY random()) AS rk FROM d WHERE band IS NOT NULL) WHERE rk <= %d", MAX_PAIRS)
pm <- g("SELECT p.type, p.band, p.m, corr(a.pm, b.pm) AS r, count(*) AS days, median(b.pm / nullif(a.pm, 0)) AS ratio, median(abs(a.pm - b.pm)) AS mad, median((a.pm + b.pm) / 2) AS level
         FROM pairs p JOIN od a ON a.net = p.net_a AND a.id = p.id_a JOIN od b ON b.net = p.net_b AND b.id = p.id_b AND b.date = a.date GROUP BY p.type, p.band, p.m, p.id_a, p.id_b HAVING count(*) >= %d", MIN_DAYS)
say(nrow(pm), " pairs with 30 or more shared days")
md <- function(v) if (sum(is.finite(v)) >= 5) round(median(v, na.rm = TRUE), 2) else NA
tab <- do.call(rbind, lapply(split(pm, list(pm$type, pm$band), drop = TRUE), function(z) data.frame(pair_type = z$type[1], distance = sub("^[0-9] ", "", z$band[1]), band_order = z$band[1], pairs = nrow(z),
  median_shared_days = md(z$days), median_daily_correlation = md(z$r), pct_pairs_correlation_above_0.9 = round(100 * mean(z$r > 0.9, na.rm = TRUE)), median_ratio_b_over_a = md(z$ratio),
  median_abs_difference_ug_m3 = md(z$mad), median_level_ug_m3 = md(z$level))))
tab <- tab[order(tab$pair_type, tab$band_order), setdiff(names(tab), "band_order")]
cat("\nOutdoor monitor agreement by distance (daily means; 'b over a' follows the order in the pair type, e.g. PA over AG):\n"); print(tab, row.names = FALSE)
write.csv(tab, file.path(odir, "outdoor_agreement_by_distance.csv"), row.names = FALSE)
say("done"); options(op)
