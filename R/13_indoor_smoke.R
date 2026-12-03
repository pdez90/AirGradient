# =============================================================================
# Indoor vs outdoor PM2.5, CO2 and TVOC during wildfire smoke - all indoor
# AirGradient sensors in North America, 2022 onwards
#
# Smoke days (Childs et al. 2022 logic, HMS + ground confirmation):
#   HMS plume over the site (script 12), and outdoor PM2.5 that day at least
#   anom_min ug/m3 above that site's own non-smoke median for the same calendar
#   month (non-smoke = HMS 0 days). Outdoor PM2.5 comes from
#     - the nearest outdoor AirGradient within pair_m (same building/garden), else
#     - the median of outdoor AirGradients within region_m.
#   Day classes:
#     0 no smoke (HMS)      HMS 0
#     1 smoke aloft only    HMS >= 1, outdoor anomaly < anom_min
#     2-4 surface smoke     HMS >= 1, outdoor anomaly 5-15, 15-35, >= 35 ug/m3
#     6 HMS, no outdoor ref HMS >= 1, no outdoor sensor / baseline (cannot confirm)
#
# Outcomes (indoor, daily, local time):
#   PM2.5 with the EPA extended correction (Barkjohn 2021/2022, applied hourly with
#     the sensor's own RH; developed outdoors, so indoor values are approximate)
#   anomalies = day minus the same sensor's non-smoke median for that calendar
#     month (controls for season and for each home's own baseline)
#   CO2: daily mean, night-time (00-05) mean, as anomalies; level corrected with the
#     network offset from script 11. More CO2 = less ventilation (windows shut).
#   TVOC index (SGP41; relative index, 100 = sensor's 24 h average, so only
#     short-lived rises show)
#   Paired sensors only (outdoor within pair_m): daily I/O ratio, smoke
#     infiltration (indoor anomaly / outdoor anomaly), and regression slope of
#     indoor on outdoor PM2.5 on smoke vs non-smoke days.
#
# Inputs : data/parquet/*.parquet, data/derived/ag_sites.csv (script 00),
#          data/derived/hms/hms_site_day.csv.gz (12), co2/co2_network_offset_by_month.csv (11)
# Outputs: data/derived/smoke/indoor_site_day.csv.gz      one row per indoor sensor-day
#          data/derived/smoke/summary_by_class.csv        across-sensor medians per day class
#          data/derived/smoke/paired_infiltration.csv     per paired sensor
#          data/derived/smoke/event_hourly.csv            hourly medians, peak smoke event
#          figures/fig5_indoor_smoke_response.png, fig6_smoke_event_hourly.png,
#          figures/fig7_io_ratio_paired.png
# Needs DBI + duckdb. No coordinates are written out.
# =============================================================================

library(DBI)
root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
odir   <- file.path(rdir, "smoke"); dir.create(odir, showWarnings = FALSE)
figdir <- file.path(root, "figures"); dir.create(figdir, showWarnings = FALSE)
pq     <- file.path(root, "data", "parquet", "*.parquet")

pair_m    <- 100     # outdoor sensor this close = same home
region_m  <- 25000   # otherwise median of outdoor sensors this close
anom_min  <- 5       # ug/m3 above non-smoke median = surface smoke
min_hours <- 18      # hours for a valid day
min_base  <- 10      # non-smoke days needed for a sensor-month baseline

con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# ---- sites: North America, hardware consistent with registration ---------------------------------
q("CREATE TABLE sites AS
   SELECT location_id, location_type, model_class, has_co2, lat, lon
   FROM read_csv('%s', nullstr = 'NA')
   WHERE lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50
     AND ((location_type = 'Indoor'  AND model_class <> 'outdoor') OR
          (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))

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

q("CREATE TABLE hms AS SELECT location_id, CAST(date AS DATE) AS date, CAST(hms AS INTEGER) AS hms
   FROM read_csv('%s')", file.path(rdir, "hms", "hms_site_day.csv.gz"))
q("CREATE TABLE net AS SELECT \"month\" AS ym, \"offset\" AS co2_off FROM read_csv('%s')",
  file.path(rdir, "co2", "co2_network_offset_by_month.csv"))

q("CREATE TABLE ind AS
   SELECT v.*, h.hms, r.out_paired, r.paired_m, r.out_regional, r.n_out_regional,
     coalesce(r.out_paired, r.out_regional) AS out_ref, month(v.date) AS cal_month
   FROM dv v JOIN sites s USING (location_id) JOIN hms h USING (location_id, date)
   LEFT JOIN ref r USING (location_id, date)
   WHERE s.location_type = 'Indoor'")

# ---- baselines (non-smoke days, same sensor, same calendar month) and classes ------------------------------
q("CREATE TABLE base AS
   SELECT location_id, cal_month, count(out_ref) AS n_base,
     median(out_ref) AS out_base, median(pm_epa) AS in_base,
     median(co2)       FILTER (WHERE co2_h >= %d)    AS co2_base,
     median(co2_night) FILTER (WHERE co2_night_h >= 4) AS co2n_base,
     median(tvoc)      FILTER (WHERE tvoc_h >= %d)   AS tvoc_base
   FROM ind WHERE hms = 0 GROUP BY location_id, cal_month", min_hours, min_hours)

q("CREATE TABLE sd AS
   SELECT i.location_id, i.date, i.hms,
     round(i.pm_epa, 2) AS in_pm, round(i.out_ref, 2) AS out_ref, round(i.out_paired, 2) AS out_paired,
     round(i.paired_m) AS paired_m, i.n_out_regional,
     round(CASE WHEN b.n_base >= %d THEN i.out_ref - b.out_base END, 2) AS out_anom,
     round(i.pm_epa - b.in_base, 2) AS in_anom,
     round(CASE WHEN i.co2_h >= %d THEN i.co2 + n.co2_off END, 1) AS co2_corr,
     round(CASE WHEN i.co2_h >= %d THEN i.co2 - b.co2_base END, 1) AS co2_anom,
     round(CASE WHEN i.co2_night_h >= 4 THEN i.co2_night - b.co2n_base END, 1) AS co2n_anom,
     round(CASE WHEN i.tvoc_h >= %d THEN i.tvoc - b.tvoc_base END, 1) AS tvoc_anom,
     CASE WHEN i.hms = 0 THEN '0 no smoke (HMS)'
          WHEN b.n_base >= %d AND i.out_ref IS NOT NULL THEN
            CASE WHEN i.out_ref - b.out_base < %f THEN '1 smoke aloft only'
                 WHEN i.out_ref - b.out_base < 15 THEN '2 surface +5-15'
                 WHEN i.out_ref - b.out_base < 35 THEN '3 surface +15-35'
                 ELSE '4 surface +35' END
          ELSE '6 HMS, no outdoor ref' END AS class
   FROM ind i LEFT JOIN base b USING (location_id, cal_month)
   LEFT JOIN net n ON n.ym = concat(year(i.date), '-', lpad(CAST(month(i.date) AS VARCHAR), 2, '0'))",
  min_base, min_hours, min_hours, min_hours, min_base, anom_min)
q("ALTER TABLE sd ADD COLUMN surface_smoke BOOLEAN")
q("UPDATE sd SET surface_smoke = class IN ('2 surface +5-15', '3 surface +15-35', '4 surface +35')")
q("COPY (SELECT * FROM sd ORDER BY location_id, date) TO '%s' (HEADER, DELIMITER ',', COMPRESSION gzip)",
  file.path(odir, "indoor_site_day.csv.gz"))

# ---- summary by class: per-sensor medians first, then across sensors -------------------------------------
cls <- g("
  WITH s AS (
    SELECT class, location_id, count(*) AS n,
      median(out_ref) AS o, median(in_pm) AS i, median(out_anom) AS oa, median(in_anom) AS ia,
      median(co2_anom) AS ca, median(co2n_anom) AS cna, median(tvoc_anom) AS ta
    FROM sd GROUP BY class, location_id HAVING count(*) >= 3)
  SELECT class, count(*) AS sensors, sum(n) AS sensor_days,
    round(median(o), 1) AS outdoor_pm, round(median(i), 1) AS indoor_pm,
    round(median(oa), 1) AS outdoor_anom, round(median(ia), 1) AS indoor_anom,
    round(quantile_cont(ia, 0.25), 1) AS indoor_anom_q25, round(quantile_cont(ia, 0.75), 1) AS indoor_anom_q75,
    count(ca) AS sensors_co2, round(median(ca), 1) AS co2_anom,
    round(quantile_cont(ca, 0.25), 1) AS co2_anom_q25, round(quantile_cont(ca, 0.75), 1) AS co2_anom_q75,
    round(100 * avg(CAST(ca > 0 AS INTEGER)), 0) AS pct_sensors_co2_up,
    round(median(cna), 1) AS co2_night_anom, round(median(ta), 1) AS tvoc_anom
  FROM s GROUP BY class ORDER BY class")
write.csv(cls, file.path(odir, "summary_by_class.csv"), row.names = FALSE)

# all smoke days pooled (any surface class), per sensor, for the sign tests
co2s <- g("SELECT location_id, count(*) AS n, median(co2_anom) AS co2_anom, median(co2n_anom) AS co2n_anom,
             median(in_anom) AS in_anom
           FROM sd WHERE surface_smoke AND co2_anom IS NOT NULL GROUP BY location_id HAVING count(*) >= 3")

# ---- paired sensors: infiltration -----------------------------------------------------------------------
inf <- g("
  SELECT location_id, round(min(paired_m)) AS dist_m,
    count(*) FILTER (WHERE surface_smoke) AS smoke_days,
    count(*) FILTER (WHERE class = '0 no smoke (HMS)') AS clear_days,
    round(median(in_pm / out_paired) FILTER (WHERE class = '0 no smoke (HMS)' AND out_paired >= 3), 2) AS io_clear,
    round(median(in_pm / out_paired) FILTER (WHERE surface_smoke AND out_paired >= 3), 2) AS io_smoke,
    round(median(in_anom / out_anom) FILTER (WHERE surface_smoke), 2) AS smoke_infiltration,
    round(regr_slope(in_pm, out_paired) FILTER (WHERE class = '0 no smoke (HMS)'), 2) AS slope_clear,
    round(regr_slope(in_pm, out_paired) FILTER (WHERE surface_smoke), 2) AS slope_smoke,
    round(regr_intercept(in_pm, out_paired) FILTER (WHERE class = '0 no smoke (HMS)'), 2) AS intercept_clear
  FROM sd WHERE out_paired IS NOT NULL
  GROUP BY location_id ORDER BY smoke_days DESC")
write.csv(inf, file.path(odir, "paired_infiltration.csv"), row.names = FALSE)
infk <- inf[inf$smoke_days >= 5 & inf$clear_days >= 30 & !is.na(inf$io_clear) & !is.na(inf$io_smoke), ]

# ---- peak event: day with most paired homes >= 15 ug/m3 above normal; those homes, +/- 5 days, hourly ------
peak <- g("SELECT date, count(*) AS n FROM sd WHERE out_anom >= 15 AND hms >= 1 AND out_paired IS NOT NULL
           GROUP BY date ORDER BY n DESC, date LIMIT 1")
ev <- data.frame()
if (nrow(peak)) {
  d0 <- peak$date - 5; d1 <- peak$date + 5
  q("CREATE TABLE pairs AS SELECT in_id, arg_min(out_id, m) AS out_id FROM dist WHERE m <= %d GROUP BY in_id", pair_m)
  ev <- g("
    WITH ids AS (SELECT DISTINCT location_id FROM sd WHERE out_anom >= 15 AND hms >= 1 AND out_paired IS NOT NULL
                   AND date = DATE '%s'),
    hh AS (
      SELECT date_trunc('hour', i.lt) AS lt, i.location_id, i.pm_epa AS ind, o.pm_epa AS outd, i.co2 AS co2
      FROM pairs p JOIN ids ON ids.location_id = p.in_id
      JOIN hourly i ON i.location_id = p.in_id
      JOIN hourly o ON o.location_id = p.out_id AND o.lt = i.lt
      WHERE CAST(i.lt AS DATE) BETWEEN DATE '%s' AND DATE '%s')
    SELECT lt, count(*) AS sensors, round(median(outd), 1) AS outdoor_pm, round(median(ind), 1) AS indoor_pm,
      round(quantile_cont(ind, 0.25), 1) AS indoor_q25, round(quantile_cont(ind, 0.75), 1) AS indoor_q75,
      round(median(co2), 0) AS indoor_co2_raw
    FROM hh GROUP BY lt ORDER BY lt", peak$date, d0, d1)
  write.csv(ev, file.path(odir, "event_hourly.csv"), row.names = FALSE)
}
n_ind <- g("SELECT count(DISTINCT location_id) AS n, count(*) AS days,
              count(DISTINCT location_id) FILTER (WHERE out_paired IS NOT NULL) AS paired,
              count(DISTINCT location_id) FILTER (WHERE n_out_regional IS NOT NULL) AS regional FROM sd")
dbDisconnect(con, shutdown = TRUE)

# ---- figures -----------------------------------------------------------------------------------------------
col_ag   <- "#2a78d6"; col_ref <- "#eb6834"; col_fail <- "#d03b3b"
col_ink  <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"
setup_par <- function(...) par(bg = col_bg, fg = col_axis, col.axis = col_muted,
                               col.lab = col_ink2, col.main = col_ink, family = "sans",
                               las = 1, tcl = -0.25, mgp = c(2.4, 0.5, 0), ...)
lab_cls <- c("0 no smoke (HMS)" = "No smoke", "1 smoke aloft only" = "Aloft only",
             "2 surface +5-15" = "+5-15", "3 surface +15-35" = "+15-35", "4 surface +35" = "+35",
             "6 HMS, no outdoor ref" = "HMS, no\noutdoor ref")
k <- cls[cls$class %in% names(lab_cls), ]

# fig 5: indoor PM2.5 and CO2 anomaly by day class (across-sensor median, IQR)
png(file.path(figdir, "fig5_indoor_smoke_response.png"), width = 2200, height = 950, res = 170)
setup_par(mfrow = c(1, 2), mar = c(4.6, 4.4, 3.2, 1), oma = c(0, 0, 0.6, 0))
for (v in c("indoor_anom", "co2_anom")) {
  lo <- k[[paste0(v, "_q25")]]; hi <- k[[paste0(v, "_q75")]]; md <- k[[v]]
  x <- seq_len(nrow(k))
  plot(x, md, type = "n", xlim = c(0.5, nrow(k) + 0.5), ylim = range(c(0, lo, hi), na.rm = TRUE),
       xaxt = "n", xlab = "", ylab = if (v == "co2_anom") "ppm vs non-smoke median" else "ug/m3 vs non-smoke median",
       main = if (v == "co2_anom") "Indoor CO2" else "Indoor PM2.5 (EPA-corrected)", font.main = 1, cex.main = 1)
  abline(h = 0, col = col_grid)
  segments(x, lo, x, hi, col = col_ag, lwd = 6, lend = 1)
  points(x, md, pch = 21, bg = col_bg, col = col_ink, cex = 1.3)
  axis(1, at = x, labels = lab_cls[k$class], cex.axis = 0.75, padj = 0.5, col = NA)
  mtext("Outdoor PM2.5 above normal on surface-smoke days (ug/m3)", side = 1, line = 3.4, cex = 0.7, col = col_muted)
}
mtext("Indoor sensors, change on smoke days vs the same sensor's non-smoke days in the same month (median and IQR across sensors)",
      outer = TRUE, line = -0.6, cex = 0.8, col = col_ink2)
invisible(dev.off())

# fig 6: hourly medians across paired homes during the peak event
if (nrow(ev)) {
  ev$lt <- as.POSIXct(ev$lt, tz = "UTC")
  png(file.path(figdir, "fig6_smoke_event_hourly.png"), width = 2200, height = 1100, res = 170)
  setup_par(mfrow = c(2, 1), mar = c(1.5, 4.4, 2.4, 1), oma = c(2.4, 0, 1.2, 0))
  plot(ev$lt, ev$outdoor_pm, type = "n", ylim = c(0, max(ev$outdoor_pm, ev$indoor_q75, na.rm = TRUE)),
       xlab = "", ylab = "PM2.5 (ug/m3)", main = "", xaxt = "n")
  polygon(c(ev$lt, rev(ev$lt)), c(ev$indoor_q25, rev(ev$indoor_q75)), col = adjustcolor(col_ag, 0.2), border = NA)
  lines(ev$lt, ev$outdoor_pm, col = col_ref, lwd = 1.8); lines(ev$lt, ev$indoor_pm, col = col_ag, lwd = 1.8)
  axis.POSIXct(1, ev$lt, format = "%b %d", col = NA)
  legend("topleft", c("Outdoor (paired)", "Indoor (median, IQR)"), col = c(col_ref, col_ag), lwd = 2, bty = "n", cex = 0.8, text.col = col_ink2)
  mtext(sprintf("Smoke event peaking %s: %d homes with indoor and outdoor sensors (median per hour, local standard time)",
                format(peak$date, "%d %b %Y"), max(ev$sensors)), side = 3, line = 0.8, cex = 0.85, col = col_ink)
  plot(ev$lt, ev$indoor_co2_raw, type = "l", col = col_ink2, lwd = 1.5, xlab = "", ylab = "Indoor CO2, raw (ppm)", xaxt = "n")
  axis.POSIXct(1, ev$lt, format = "%b %d", col = NA)
  invisible(dev.off())
}

# fig 7: per paired home, I/O ratio non-smoke vs smoke days
if (nrow(infk)) {
  png(file.path(figdir, "fig7_io_ratio_paired.png"), width = 1400, height = 1300, res = 170)
  setup_par(mar = c(4.4, 4.4, 3, 1))
  lim <- c(0, min(1.6, max(c(infk$io_clear, infk$io_smoke), na.rm = TRUE)))
  plot(pmin(infk$io_clear, lim[2]), pmin(infk$io_smoke, lim[2]), xlim = lim, ylim = lim, pch = 21,
       bg = adjustcolor(col_ag, 0.5), col = col_ag, xlab = "Indoor/outdoor PM2.5, non-smoke days",
       ylab = "Indoor/outdoor PM2.5, surface-smoke days")
  abline(0, 1, col = col_grid, lty = 2)
  mtext(sprintf("%d homes with a co-located outdoor sensor (<= %d m); median of daily ratios", nrow(infk), pair_m),
        side = 3, line = 1, cex = 0.8, col = col_ink)
  invisible(dev.off())
}

# ---- console summary --------------------------------------------------------------------------------------
cat(sprintf("Indoor sensors: %d (%d sensor-days) | with outdoor sensor <= %d m: %d | outdoor sensors <= %d km: %d\n\n",
            n_ind$n, n_ind$days, pair_m, n_ind$paired, region_m / 1000, n_ind$regional))
cat("Day classes (per-sensor medians, then median across sensors; anomalies vs the sensor's non-smoke median, same month):\n")
print(cls[, c("class", "sensors", "sensor_days", "outdoor_pm", "indoor_pm", "outdoor_anom", "indoor_anom",
              "sensors_co2", "co2_anom", "co2_night_anom", "pct_sensors_co2_up", "tvoc_anom")], row.names = FALSE)

sg <- function(x) { x <- x[!is.na(x) & x != 0]; if (length(x) < 5) return(NA); binom.test(sum(x > 0), length(x))$p.value }
cat(sprintf("\nSensors with >= 3 surface-smoke days and CO2: %d. CO2 higher than normal on smoke days at %d (%.0f%%), median %+.1f ppm (night %+.1f ppm); sign test p = %.2g\n",
            nrow(co2s), sum(co2s$co2_anom > 0), 100 * mean(co2s$co2_anom > 0), median(co2s$co2_anom),
            median(co2s$co2n_anom, na.rm = TRUE), sg(co2s$co2_anom)))
cat(sprintf("Indoor PM2.5 higher than normal on smoke days at %d of %d (%.0f%%), median %+.1f ug/m3\n",
            sum(co2s$in_anom > 0, na.rm = TRUE), nrow(co2s), 100 * mean(co2s$in_anom > 0, na.rm = TRUE),
            median(co2s$in_anom, na.rm = TRUE)))

if (nrow(infk)) {
  qq <- function(x) sprintf("%.2f [%.2f-%.2f]", median(x, na.rm = TRUE), quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
  cat(sprintf("\nPaired homes (outdoor <= %d m, >= 5 smoke and >= 30 non-smoke days): %d\n", pair_m, nrow(infk)))
  cat("  median [IQR] across homes        non-smoke         smoke\n")
  cat(sprintf("  I/O ratio (daily)             %s   %s\n", qq(infk$io_clear), qq(infk$io_smoke)))
  cat(sprintf("  slope indoor ~ outdoor        %s   %s\n", qq(infk$slope_clear), qq(infk$slope_smoke)))
  cat(sprintf("  smoke infiltration (indoor rise / outdoor rise): %s\n", qq(infk$smoke_infiltration)))
  cat(sprintf("  I/O lower on smoke days in %d of %d homes\n", sum(infk$io_smoke < infk$io_clear), nrow(infk)))
}
if (nrow(ev)) cat(sprintf("\nPeak event %s: max hourly median outdoor %.0f ug/m3, indoor %.0f ug/m3 (%d pairs)\n",
                          format(peak$date), max(ev$outdoor_pm, na.rm = TRUE), max(ev$indoor_pm, na.rm = TRUE), max(ev$sensors)))
cat("\nFiles in", odir, "| figures fig5-fig7 in", figdir, "\n")
