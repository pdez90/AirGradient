# =============================================================================
# Indoor vs outdoor PM2.5 and CO2 during smoke - by REGION (North America,
# Europe, Southeast Asia, other), extending script 13 beyond HMS coverage
#
# Smoke source per site-day:
#   North America (USA, Canada, Mexico): NOAA HMS plume class (script 12)
#   Elsewhere: FIRMS fire-influence class (script 20; VIIRS fire radiative power
#   within 300 km: 0 none, 1 light, 2 medium, 3 heavy), for sites inside the
#   FIRMS regions and dates downloaded. Other sites/dates are left out.
# Ground confirmation as in script 13 (outdoor PM2.5 >= 5 ug/m3 above the site's
# non-smoke median for the calendar month; where a month has < 10 smoke-free days -
# e.g. the Southeast Asian burning season - the site's all-year smoke-free median).
# Extra class here:
#   5 "PM +15, no plume/fire": no HMS plume / no fire within 300 km but outdoor
#     PM2.5 >= 15 above normal - pollution episodes or long-range smoke (e.g.
#     Canadian smoke over Europe, which local FIRMS fires cannot see).
# Summaries are per sensor first, then medians across sensors, by region.
# Outputs: data/derived/smoke_global/{indoor_site_day.csv.gz, summary_by_region_class.csv,
#          paired_infiltration_by_region.csv, seasonal_se_asia.csv}; figures/fig18_smoke_by_region.png
# Needs DBI + duckdb.
# =============================================================================

library(DBI)
root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
odir   <- file.path(rdir, "smoke_global"); dir.create(odir, showWarnings = FALSE)
figdir <- file.path(root, "figures"); dir.create(figdir, showWarnings = FALSE)
pq     <- file.path(root, "data", "parquet", "*.parquet")

pair_m    <- 100
region_m  <- 25000
anom_min  <- 5
min_hours <- 18
min_base  <- 10
# FIRMS regions as in script 20 (sites >= 3 degrees inside a box are covered)
boxes <- data.frame(w = c(-12, 92, 60, 100, 46, 110), s = c(34, -12, 5, 25, 37, -48),
                    e = c(35, 128, 92, 147, 92, 180), n = c(63, 25, 37, 47, 56, -8))

con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# ---- sites: all regions, hardware consistent with registration; region groups -------------------------
q("CREATE TABLE sites AS
   SELECT s.location_id, s.location_type, s.model_class, s.has_co2, s.lat, s.lon, a.country,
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
inside <- paste(sprintf("(lon BETWEEN %g AND %g AND lat BETWEEN %g AND %g)", boxes$w + 3, boxes$e - 3, boxes$s + 3, boxes$n - 3), collapse = " OR ")
cov <- read.csv(file.path(rdir, "firms", "coverage.csv"))
q("CREATE TABLE covered AS SELECT location_id FROM sites WHERE rgroup <> 'North America' AND (%s)", inside)

# ---- hourly: duplicates averaged, local time from longitude (standard time) -----------------------
q("CREATE TABLE hourly AS
   WITH h AS (
     SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(rh_raw) AS rh,
            avg(pm1) AS pm1, avg(pm10) AS pm10, avg(co2_raw) AS co2, avg(tvoc_index) AS tvoc
     FROM read_parquet('%s')
     WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites)
     GROUP BY location_id, utc_time)
   SELECT h.location_id, h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
     CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm,
     rh,
     CASE WHEN co2 BETWEEN 300 AND 10000 THEN co2 END AS co2,
     CASE WHEN tvoc BETWEEN 1 AND 500 THEN tvoc END AS tvoc
   FROM h JOIN sites s USING (location_id)", pq)

# EPA extended correction (same piecewise form as 06_drift.R)
q("CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
q("ALTER TABLE hourly ADD COLUMN pm_epa DOUBLE")
q("UPDATE hourly SET pm_epa = epa(pm, rh)")

# ---- daily -----------------------------------------------------------------------------------------------
q("CREATE TABLE daily AS
   SELECT location_id, CAST(lt AS DATE) AS date,
     count(pm) AS pm_h, avg(pm) AS pm_raw, avg(pm_epa) AS pm_epa, stddev_samp(pm) AS pm_sd,
     count(co2) AS co2_h, avg(co2) AS co2,
     avg(co2)   FILTER (WHERE hour(lt) BETWEEN 0 AND 5) AS co2_night,
     count(co2) FILTER (WHERE hour(lt) BETWEEN 0 AND 5) AS co2_night_h,
     avg(tvoc) AS tvoc, count(tvoc) AS tvoc_h
   FROM hourly GROUP BY location_id, CAST(lt AS DATE)")
q("CREATE TABLE dv AS SELECT * FROM daily
   WHERE pm_h >= %d AND pm_epa IS NOT NULL AND NOT (pm_sd = 0 AND pm_raw >= 5)", min_hours)

# ---- outdoor reference for each indoor sensor-day ----------------------------------------------------------
q("CREATE TABLE dist AS
   SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) +
       cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o
     ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor'
    AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("DELETE FROM dist WHERE m > %d", region_m)
q("CREATE TABLE ref AS
   WITH od AS (SELECT d.in_id, d.m, v.date, v.pm_epa FROM dist d JOIN dv v ON v.location_id = d.out_id)
   SELECT in_id AS location_id, date,
     median(pm_epa) AS out_regional, count(*) AS n_out_regional,
     arg_min(pm_epa, m) FILTER (WHERE m <= %d) AS out_paired,
     min(m) FILTER (WHERE m <= %d) AS paired_m
   FROM od GROUP BY in_id, date", pair_m, pair_m)

# smoke class: HMS in North America, FIRMS fire class elsewhere (missing = no fire within 300 km)
q("CREATE TABLE fire AS SELECT location_id, CAST(date AS DATE) AS date, CAST(fire_class AS INTEGER) AS fire_class
   FROM read_csv('%s')", file.path(rdir, "firms", "fire_site_day.csv.gz"))
q("CREATE TABLE hms AS
   SELECT location_id, CAST(date AS DATE) AS date, CAST(hms AS INTEGER) AS hms, 'HMS' AS src
   FROM read_csv('%s') WHERE location_id IN (SELECT location_id FROM sites WHERE rgroup = 'North America')
   UNION ALL
   SELECT d.location_id, d.date, coalesce(f.fire_class, 0) AS hms, 'FIRMS' AS src
   FROM (SELECT DISTINCT location_id, date FROM dv WHERE location_id IN (SELECT location_id FROM covered)
           AND date BETWEEN DATE '%s' AND DATE '%s') d
   LEFT JOIN fire f USING (location_id, date)", file.path(rdir, "hms", "hms_site_day.csv.gz"), min(cov$first), max(cov$last))
q("CREATE TABLE net AS SELECT \"month\" AS ym, \"offset\" AS co2_off FROM read_csv('%s')",
  file.path(rdir, "co2", "co2_network_offset_by_month.csv"))

q("CREATE TABLE ind AS
   SELECT v.*, h.hms, r.out_paired, r.paired_m, r.out_regional, r.n_out_regional,
     coalesce(r.out_paired, r.out_regional) AS out_ref, month(v.date) AS cal_month
   FROM dv v JOIN sites s USING (location_id) JOIN hms h USING (location_id, date)
   LEFT JOIN ref r USING (location_id, date)
   WHERE s.location_type = 'Indoor'")

# ---- baselines (non-smoke days, same sensor, same calendar month) and classes ------------------------------
# same-month baseline where the month has >= min_base plume/fire-free days; otherwise (persistent seasonal
# smoke, e.g. the Southeast Asian burning season) the site's all-year plume/fire-free median (>= 30 days)
q("CREATE TABLE base_m AS
   SELECT location_id, cal_month, count(out_ref) AS n_base,
     median(out_ref) AS out_base, median(pm_epa) AS in_base,
     median(co2)       FILTER (WHERE co2_h >= %d)    AS co2_base,
     median(co2_night) FILTER (WHERE co2_night_h >= 4) AS co2n_base,
     median(tvoc)      FILTER (WHERE tvoc_h >= %d)   AS tvoc_base
   FROM ind WHERE hms = 0 GROUP BY location_id, cal_month", min_hours, min_hours)
q("CREATE TABLE base_y AS
   SELECT location_id, count(out_ref) AS n_y,
     median(out_ref) AS out_base, median(pm_epa) AS in_base,
     median(co2)       FILTER (WHERE co2_h >= %d)    AS co2_base,
     median(co2_night) FILTER (WHERE co2_night_h >= 4) AS co2n_base,
     median(tvoc)      FILTER (WHERE tvoc_h >= %d)   AS tvoc_base
   FROM ind WHERE hms = 0 GROUP BY location_id", min_hours, min_hours)
q("CREATE TABLE base AS
   SELECT k.location_id, k.cal_month,
     CASE WHEN m.n_base >= %d THEN m.n_base WHEN y.n_y >= 30 THEN %d END AS n_base,
     CASE WHEN m.n_base >= %d THEN 'month' WHEN y.n_y >= 30 THEN 'all-year' END AS base_type,
     CASE WHEN m.n_base >= %d THEN m.out_base  ELSE y.out_base  END AS out_base,
     CASE WHEN m.n_base >= %d THEN m.in_base   ELSE y.in_base   END AS in_base,
     CASE WHEN m.n_base >= %d THEN m.co2_base  ELSE y.co2_base  END AS co2_base,
     CASE WHEN m.n_base >= %d THEN m.co2n_base ELSE y.co2n_base END AS co2n_base,
     CASE WHEN m.n_base >= %d THEN m.tvoc_base ELSE y.tvoc_base END AS tvoc_base
   FROM (SELECT DISTINCT location_id, cal_month FROM ind) k
   LEFT JOIN base_m m USING (location_id, cal_month) LEFT JOIN base_y y USING (location_id)",
  min_base, min_base, min_base, min_base, min_base, min_base, min_base, min_base)

q("CREATE TABLE sd AS
   SELECT i.location_id, s.rgroup, i.date, i.hms, b.base_type,
     round(i.pm_epa, 2) AS in_pm, round(i.out_ref, 2) AS out_ref, round(i.out_paired, 2) AS out_paired,
     round(i.paired_m) AS paired_m, i.n_out_regional,
     round(CASE WHEN b.n_base >= %d THEN i.out_ref - b.out_base END, 2) AS out_anom,
     round(i.pm_epa - b.in_base, 2) AS in_anom,
     round(CASE WHEN i.co2_h >= %d THEN i.co2 + n.co2_off END, 1) AS co2_corr,
     round(CASE WHEN i.co2_h >= %d THEN i.co2 - b.co2_base END, 1) AS co2_anom,
     round(CASE WHEN i.co2_night_h >= 4 THEN i.co2_night - b.co2n_base END, 1) AS co2n_anom,
     round(CASE WHEN i.tvoc_h >= %d THEN i.tvoc - b.tvoc_base END, 1) AS tvoc_anom,
     CASE WHEN i.hms = 0 AND b.n_base >= %d AND i.out_ref - b.out_base >= 15 THEN '5 PM +15, no plume/fire'
          WHEN i.hms = 0 THEN '0 no smoke'
          WHEN b.n_base >= %d AND i.out_ref IS NOT NULL THEN
            CASE WHEN i.out_ref - b.out_base < %f THEN '1 plume/fire, no surface rise'
                 WHEN i.out_ref - b.out_base < 15 THEN '2 surface +5-15'
                 WHEN i.out_ref - b.out_base < 35 THEN '3 surface +15-35'
                 ELSE '4 surface +35' END
          ELSE '6 plume/fire, no outdoor ref' END AS class
   FROM ind i JOIN sites s USING (location_id) LEFT JOIN base b USING (location_id, cal_month)
   LEFT JOIN net n ON n.ym = concat(year(i.date), '-', lpad(CAST(month(i.date) AS VARCHAR), 2, '0'))",
  min_base, min_hours, min_hours, min_hours, min_base, min_base, anom_min)
q("ALTER TABLE sd ADD COLUMN surface_smoke BOOLEAN")
q("UPDATE sd SET surface_smoke = class IN ('2 surface +5-15', '3 surface +15-35', '4 surface +35')")
q("COPY (SELECT * FROM sd ORDER BY location_id, date) TO '%s' (HEADER, DELIMITER ',', COMPRESSION gzip)",
  file.path(odir, "indoor_site_day.csv.gz"))

# ---- summaries by region x class (per-sensor medians, then across sensors) ------------------------------------------
cls <- g("
  WITH s AS (
    SELECT rgroup, class, location_id, count(*) AS n,
      median(out_ref) AS o, median(in_pm) AS i, median(out_anom) AS oa, median(in_anom) AS ia,
      median(co2_anom) AS ca, median(co2n_anom) AS cna
    FROM sd GROUP BY rgroup, class, location_id HAVING count(*) >= 3)
  SELECT rgroup AS region, class, count(*) AS sensors, sum(n) AS sensor_days,
    round(median(o), 1) AS outdoor_pm, round(median(i), 1) AS indoor_pm,
    round(median(oa), 1) AS outdoor_anom, round(median(ia), 1) AS indoor_anom,
    round(quantile_cont(ia, 0.25), 1) AS indoor_anom_q25, round(quantile_cont(ia, 0.75), 1) AS indoor_anom_q75,
    round(median(ia / nullif(oa, 0)), 2) AS indoor_per_outdoor_rise,
    count(ca) AS sensors_co2, round(median(ca), 1) AS co2_anom, round(median(cna), 1) AS co2_night_anom,
    round(100 * avg(CAST(ca > 0 AS INTEGER)), 0) AS pct_sensors_co2_up
  FROM s GROUP BY rgroup, class ORDER BY rgroup, class")
write.csv(cls, file.path(odir, "summary_by_region_class.csv"), row.names = FALSE)

inf <- g("
  WITH p AS (
    SELECT rgroup, location_id,
      count(*) FILTER (WHERE surface_smoke) AS smoke_days,
      count(*) FILTER (WHERE class = '0 no smoke') AS clear_days,
      median(in_pm / out_paired) FILTER (WHERE class = '0 no smoke' AND out_paired >= 3) AS io_clear,
      median(in_pm / out_paired) FILTER (WHERE surface_smoke AND out_paired >= 3) AS io_smoke,
      median(in_anom / out_anom) FILTER (WHERE surface_smoke) AS smoke_infiltration
    FROM sd WHERE out_paired IS NOT NULL GROUP BY rgroup, location_id)
  SELECT rgroup AS region, count(*) AS homes, round(median(io_clear), 2) AS io_clear, round(median(io_smoke), 2) AS io_smoke,
    round(median(smoke_infiltration), 2) AS smoke_infiltration,
    sum(CAST(io_smoke < io_clear AS INTEGER)) AS homes_io_lower_on_smoke
  FROM p WHERE smoke_days >= 5 AND clear_days >= 30 AND io_clear IS NOT NULL AND io_smoke IS NOT NULL
  GROUP BY rgroup ORDER BY homes DESC")
write.csv(inf, file.path(odir, "paired_infiltration_by_region.csv"), row.names = FALSE)

# Southeast Asia burning season: indoor and outdoor PM2.5 and I/O by calendar month (per-sensor medians)
sea <- g("
  WITH m AS (SELECT location_id, month(date) AS month, median(in_pm) AS i, median(out_ref) AS o,
               median(in_pm / out_ref) FILTER (WHERE out_ref >= 3) AS io, avg(CAST(surface_smoke AS INTEGER)) AS smoke_share
             FROM sd WHERE rgroup = 'Southeast Asia' AND out_ref IS NOT NULL GROUP BY location_id, month(date) HAVING count(*) >= 10)
  SELECT month, count(*) AS sensors, round(median(o), 1) AS outdoor_pm, round(median(i), 1) AS indoor_pm,
    round(median(io), 2) AS io_ratio, round(100 * avg(smoke_share), 0) AS pct_days_surface_smoke
  FROM m GROUP BY month ORDER BY month")
write.csv(sea, file.path(odir, "seasonal_se_asia.csv"), row.names = FALSE)
n_reg <- g("SELECT rgroup AS region, count(DISTINCT location_id) AS indoor_sensors, count(*) AS sensor_days,
              round(100 * avg(CAST(base_type = 'all-year' AS INTEGER)), 1) AS pct_days_all_year_baseline,
              count(DISTINCT location_id) FILTER (WHERE out_paired IS NOT NULL) AS paired,
              count(DISTINCT location_id) FILTER (WHERE n_out_regional IS NOT NULL) AS with_outdoor_ref
            FROM sd GROUP BY rgroup ORDER BY indoor_sensors DESC")
dbDisconnect(con, shutdown = TRUE)

# ---- figure: indoor PM2.5 and CO2 rise by smoke class, one colour per region ---------------------------------------------
col_bg <- "#fcfcfb"; col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_grid <- "#e1e0d9"
rcol <- c("North America" = "#2a78d6", "Europe" = "#eb6834", "Southeast Asia" = "#3aa17e", "Other Asia" = "#7a3f9d", "Oceania" = "#c9a227", "Other" = "#898781")
kc <- c("1 plume/fire, no surface rise", "2 surface +5-15", "3 surface +15-35", "4 surface +35", "5 PM +15, no plume/fire")
kl <- c("Plume/fire,\nno rise", "+5-15", "+15-35", "+35", "PM +15,\nno fire")
rg <- intersect(names(rcol), unique(cls$region))
png(file.path(figdir, "fig18_smoke_by_region.png"), width = 2400, height = 1000, res = 190)
par(mfrow = c(1, 2), bg = col_bg, fg = "#c3c2b7", col.axis = "#898781", col.lab = col_ink2, las = 1, mar = c(4.8, 4.6, 3, 1))
for (v in c("indoor_anom", "co2_anom")) {
  vals <- cls[cls$class %in% kc & cls$sensors >= 5, ]
  yl <- range(c(0, vals[[v]]), na.rm = TRUE)
  plot(NA, xlim = c(0.5, length(kc) + 0.5), ylim = yl, xaxt = "n", xlab = "",
       ylab = if (v == "co2_anom") "Indoor CO2 vs non-smoke days (ppm)" else "Indoor PM2.5 vs non-smoke days (ug/m3)")
  abline(h = 0, col = col_grid)
  for (j in seq_along(rg)) {
    d <- vals[vals$region == rg[j], ]; x <- match(d$class, kc) + (j - (length(rg) + 1) / 2) * 0.13
    points(x, d[[v]], pch = 19, col = rcol[rg[j]], cex = 0.6 + sqrt(d$sensors) / 10)
  }
  axis(1, at = seq_along(kc), labels = kl, cex.axis = 0.75, padj = 0.5, col = NA)
  legend("topleft", rg, col = rcol[rg], pch = 19, bty = "n", cex = 0.75, text.col = col_ink2)
}
mtext("Median across sensors by smoke class; point size = sensors (classes with >= 5 sensors)", side = 3, outer = TRUE, line = -1.4, cex = 0.8, col = col_ink)
invisible(dev.off())

# ---- console -------------------------------------------------------------------------------------------------------------------
cat("Indoor sensors analysed by region (smoke source: HMS in North America, FIRMS elsewhere):\n"); print(n_reg, row.names = FALSE)
cat("\nBy region and class (medians across sensors; anomalies vs the sensor's non-smoke median, same month):\n")
print(cls[, c("region", "class", "sensors", "sensor_days", "outdoor_pm", "indoor_pm", "outdoor_anom", "indoor_anom",
              "indoor_per_outdoor_rise", "sensors_co2", "co2_anom", "co2_night_anom", "pct_sensors_co2_up")], row.names = FALSE)
cat("\nPaired homes (outdoor <= 100 m, >= 5 smoke and >= 30 non-smoke days):\n"); print(inf, row.names = FALSE)
cat("\nSoutheast Asia by month (burning season ~Feb-Apr):\n"); print(sea, row.names = FALSE)
cat("\nFiles in", odir, "| figure fig18 in", figdir, "\n")
