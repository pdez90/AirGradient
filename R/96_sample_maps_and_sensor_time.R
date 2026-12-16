# 96_sample_maps_and_sensor_time.R
# Material for the Methods section: how many monitors each network contributes, where they are, and how the sensors behaved over time.
#   1. Sample accounting: AirGradient monitors registered in North America and Europe, homes with paired indoor and outdoor daily data,
#      homes with their own outdoor monitor, outdoor monitors serving as references; PurpleAir indoor/outdoor pairs (2018 to August 2025);
#      outdoor AirGradient sensors next to US regulatory monitors.
#   2. Maps. Home locations must not be disclosed, so no monitor is drawn as a point: each map shades 1 x 1 degree cells by the number
#      of monitors in the cell. Regulatory monitors are public and are drawn as points.
#   3. Sensor evaluation over time, by month: for outdoor AirGradient sensors next to regulatory monitors, the share of hours reading
#      under 1 ug/m3 and the sensor-to-monitor ratio when the monitor reads 3-10 ug/m3; for indoor sensors, the share of night hours
#      (00-05 h) reading under 1 ug/m3 by region. Each is split by count scale (script 92): less affected sensors (70 or more counts
#      per ug/m3 at raw 10-30) and more affected sensors.
# Inputs : data/parquet, ag_sites.csv, smoke_heat/home_day.csv.gz, ref/paired_ag_aqs_hourly.csv.gz, ref/aqs_hourly.csv.gz,
#          purpleair_same_period/hourly_v2/*.parquet and pa_home_day_2018on.parquet (29, 62; optional)
# Outputs: data/derived/sites/methods_{sample_accounting,map_cells,sensor_time_outdoor,sensor_time_indoor}.csv (aggregates)
#          figures/fig_methods_maps.png, figures/fig_methods_sensor_time.png
# Needs DBI and duckdb; the maps package for coastlines (the maps are drawn without them if it is missing).

suppressPackageStartupMessages(library(DBI))
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "sites"); fdir <- file.path(root, "figures")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); SPLIT <- 70; MIN_SENSORS <- 3; MIN_HOURS <- 200
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
for (p in c(odir, fdir)) dir.create(p, showWarnings = FALSE, recursive = TRUE)

# ---- monitors, hourly readings and outdoor references (as script 89) ---------------------------------------------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon, CASE WHEN lon < -50 THEN 'North America' ELSE 'Europe' END AS region FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time)
   SELECT h.location_id, s.location_type, s.region, h.utc_time, h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
     CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm_raw, CASE WHEN cnt >= 0 AND pm BETWEEN 0 AND 1000 THEN cnt END AS cnt
   FROM h JOIN sites s USING (location_id)", pq)
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE scale AS SELECT location_id, median(cnt / pm_raw) AS sc FROM hourly WHERE pm_raw BETWEEN 10 AND 30 AND cnt > 0 GROUP BY location_id HAVING count(*) >= 30")
say("hourly readings loaded")

# ---- 1. sample accounting -----------------------------------------------------------------------------------------------------------
hd <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "in_pm", "out_ref")]
hd <- hd[hd$rgroup %in% c("North America", "Europe") & is.finite(hd$in_pm) & is.finite(hd$out_ref), ]
dbWriteTable(con, "homes", data.frame(location_id = unique(hd$location_id)), overwrite = TRUE)
reg <- g("SELECT region, sum(CASE WHEN location_type = 'Indoor' THEN 1 ELSE 0 END) AS indoor, sum(CASE WHEN location_type = 'Outdoor' THEN 1 ELSE 0 END) AS outdoor FROM sites GROUP BY region")
rf <- g("SELECT s.region, count(DISTINCT r.in_id) AS homes_with_reference, count(DISTINCT CASE WHEN r.m <= 100 THEN r.in_id END) AS homes_own_monitor, count(DISTINCT r.out_id) AS outdoor_monitors_used
         FROM refs r JOIN sites s ON s.location_id = r.in_id WHERE r.in_id IN (SELECT location_id FROM homes) GROUP BY s.region")
sc <- g("SELECT s.region, s.location_type, count(*) AS sensors, sum(CASE WHEN c.sc >= %d THEN 1 ELSE 0 END) AS less_affected FROM scale c JOIN sites s USING (location_id) GROUP BY 1, 2", SPLIT)
t1 <- do.call(rbind, lapply(c("North America", "Europe"), function(r) { z <- hd[hd$rgroup == r, ]; k <- rf[rf$region == r, ]; s2 <- function(tp, col) { v <- sc[sc$region == r & sc$location_type == tp, col]; if (length(v)) v else 0 }
  data.frame(network = "AirGradient", region = r, indoor_monitors_registered = reg$indoor[reg$region == r], outdoor_monitors_registered = reg$outdoor[reg$region == r], homes_with_paired_daily_data = length(unique(z$location_id)),
    home_days = nrow(z), first_day = min(z$date), last_day = max(z$date), homes_with_own_outdoor_monitor = if (nrow(k)) k$homes_own_monitor else NA, outdoor_monitors_used_as_reference = if (nrow(k)) k$outdoor_monitors_used else NA,
    indoor_sensors_with_count_scale = s2("Indoor", "sensors"), of_which_less_affected = s2("Indoor", "less_affected"), outdoor_sensors_with_count_scale = s2("Outdoor", "sensors"), outdoor_less_affected = s2("Outdoor", "less_affected")) }))
cat("\n1a. AirGradient sample:\n"); print(t1, row.names = FALSE)
pah <- file.path(rdir, "purpleair_same_period", "hourly_v2", "*.parquet"); pad <- file.path(rdir, "purpleair_same_period", "pa_home_day_2018on.parquet"); t1p <- NULL; pac <- NULL
if (length(Sys.glob(pah))) {
  q("CREATE TABLE pa AS SELECT in_st, median(lon) AS lon, median(lat) AS lat, count(DISTINCT out_st) AS n_out, count(*) AS hours, min(dist_m) AS m, CAST(min(h) AS DATE) AS d0, CAST(max(h) AS DATE) AS d1 FROM read_parquet('%s') GROUP BY in_st", pah)
  t1p <- g("SELECT 'PurpleAir' AS network, 'United States' AS region, count(*) AS indoor_monitors_paired, (SELECT count(DISTINCT out_st) FROM read_parquet('%s')) AS outdoor_monitors_paired, sum(hours) AS paired_hours,
            round(median(m)) AS median_distance_m, round(max(m)) AS max_distance_m, min(d0) AS first_day, max(d1) AS last_day FROM pa", pah)
  if (file.exists(pad)) { k <- g("SELECT count(DISTINCT location_id) AS homes_with_daily_data, count(*) AS home_days FROM read_parquet('%s')", pad); t1p <- cbind(t1p, k) }
  cat("\n1b. PurpleAir indoor/outdoor pairs (indoor monitor with an outdoor monitor within 100 m, matched month by month):\n"); print(t1p, row.names = FALSE)
  py <- g("SELECT year(h) AS year, count(DISTINCT in_st) AS homes, count(DISTINCT out_st) AS outdoor_monitors FROM read_parquet('%s') GROUP BY 1 ORDER BY 1", pah); cat("   By year:\n"); print(py, row.names = FALSE)
  pac <- g("SELECT floor(lon) AS x, floor(lat) AS y, count(*) AS n FROM pa GROUP BY 1, 2")
} else cat("\n1b. PurpleAir pair files not found; skipped.\n")
pf <- file.path(rdir, "ref", "paired_ag_aqs_hourly.csv.gz")
q("CREATE TABLE pr AS SELECT CAST(location_id AS BIGINT) AS location_id, site_id, TRY_CAST(dist_m AS DOUBLE) AS dist_m, CAST(utc_time AS TIMESTAMP) AS utc_time, TRY_CAST(pm25_raw AS DOUBLE) AS pm, TRY_CAST(pm03_count AS DOUBLE) AS cnt, TRY_CAST(ref_pm25 AS DOUBLE) AS ref FROM read_csv('%s', nullstr = 'NA', all_varchar = true, header = true, delim = ',', quote = '\"')
   WHERE TRY_CAST(pm25_raw AS DOUBLE) BETWEEN 0 AND 1000 AND TRY_CAST(ref_pm25 AS DOUBLE) IS NOT NULL AND CAST(location_id AS BIGINT) NOT IN (SELECT CAST(location_id AS BIGINT) FROM read_csv('%s', nullstr = 'NA') WHERE location_type = 'Outdoor' AND model_class = 'indoor')", pf, file.path(rdir, "ag_sites.csv"))   # sensors registered outdoor with indoor hardware fail the site rule and are left out
t1r <- g("SELECT count(DISTINCT location_id) AS outdoor_sensors, count(DISTINCT site_id) AS regulatory_monitors, count(*) AS paired_hours, round(median(dist_m)) AS median_distance_m, round(max(dist_m)) AS max_distance_m,
          CAST(min(utc_time) AS DATE) AS first_day, CAST(max(utc_time) AS DATE) AS last_day FROM pr")
cat("\n1c. Outdoor AirGradient sensors next to US regulatory monitors:\n"); print(t1r, row.names = FALSE)
acc <- list(t1, t1p, t1r); nm <- unique(unlist(lapply(acc, names))); acc <- do.call(rbind, lapply(acc[!sapply(acc, is.null)], function(z) { z[setdiff(nm, names(z))] <- NA; z[] <- lapply(z, as.character); z[nm] }))
write.csv(acc, file.path(odir, "methods_sample_accounting.csv"), row.names = FALSE)

# ---- 2. maps (1 x 1 degree cells; no monitor is drawn as a point) --------------------------------------------------------------------
cells <- function(sql) g(sql)
ch <- cells("SELECT s.region, floor(s.lon) AS x, floor(s.lat) AS y, count(*) AS n FROM sites s WHERE s.location_id IN (SELECT location_id FROM homes) GROUP BY 1, 2, 3")
co <- cells("SELECT s.region, floor(s.lon) AS x, floor(s.lat) AS y, count(*) AS n FROM sites s WHERE s.location_id IN (SELECT out_id FROM refs WHERE in_id IN (SELECT location_id FROM homes)) GROUP BY 1, 2, 3")
af <- file.path(rdir, "ref", "aqs_hourly.csv.gz")
aq <- if (file.exists(af)) g("SELECT site_id, any_value(CAST(longitude AS DOUBLE)) AS lon, any_value(CAST(latitude AS DOUBLE)) AS lat FROM read_csv('%s', nullstr = 'NA', all_varchar = true) WHERE site_id IN (SELECT DISTINCT site_id FROM pr) GROUP BY site_id", af) else NULL
mc <- rbind(cbind(layer = "AirGradient homes", ch), cbind(layer = "AirGradient outdoor monitors used as references", co), if (!is.null(pac)) cbind(layer = "PurpleAir homes", region = "North America", pac))
write.csv(mc, file.path(odir, "methods_map_cells.csv"), row.names = FALSE)
BR <- c(0, 1, 4, 9, 24, Inf); LB <- c("1", "2-4", "5-9", "10-24", "25 or more"); SEQ <- c("#b6d5f8", "#6aabf1", "#257de0", "#1757ac", "#0e3d7e"); INK <- "#191919"; INK2 <- "#666666"; ACC <- "#f47230"
has_maps <- requireNamespace("maps", quietly = TRUE); if (!has_maps) cat("\n   The maps package is not installed, so the maps have no coastlines: install.packages('maps') and run again.\n")
panel <- function(z, xlim, ylim, title, pts = NULL) {
  plot(NA, xlim = xlim, ylim = ylim, asp = 1 / cos(mean(ylim) * pi / 180), xlab = "", ylab = "", axes = FALSE, xaxs = "i", yaxs = "i")
  if (has_maps) maps::map("world", add = TRUE, fill = TRUE, col = "#f4f4f4", border = "#c2c2c2", lwd = 0.5, xlim = xlim, ylim = ylim)
  if (!is.null(z) && nrow(z)) rect(z$x, z$y, z$x + 1, z$y + 1, col = SEQ[cut(z$n, BR, labels = FALSE)], border = "white", lwd = 0.3)
  if (!is.null(pts) && nrow(pts)) points(pts$lon, pts$lat, pch = 21, bg = ACC, col = "white", cex = 1.1, lwd = 0.8)
  box(col = "#c2c2c2"); mtext(title, side = 3, line = 0.4, adj = 0, cex = 0.8, col = INK, font = 2)
  mtext(sprintf("%s monitors in %d cells", format(sum(z$n), big.mark = ","), nrow(z)), side = 1, line = 0.3, adj = 0, cex = 0.65, col = INK2) }
NAX <- c(-128, -62); NAY <- c(23, 56); EUX <- c(-11, 32); EUY <- c(35, 66)
png(file.path(fdir, "fig_methods_maps.png"), width = 3000, height = 1900, res = 300); par(mfrow = c(2, 3), mar = c(1.6, 0.4, 1.8, 0.4), oma = c(2.2, 0, 0, 0), family = "sans")
panel(ch[ch$region == "North America", ], NAX, NAY, "a  AirGradient homes, North America")
panel(co[co$region == "North America", ], NAX, NAY, "b  AirGradient outdoor monitors, North America", aq)
if (!is.null(pac)) panel(pac, NAX, NAY, "c  PurpleAir homes, United States") else plot.new()
panel(ch[ch$region == "Europe", ], EUX, EUY, "d  AirGradient homes, Europe")
panel(co[co$region == "Europe", ], EUX, EUY, "e  AirGradient outdoor monitors, Europe")
plot.new(); legend("left", title = "Monitors per 1 x 1 degree cell", legend = LB, fill = SEQ, border = "white", bty = "n", cex = 0.9, text.col = INK, title.col = INK, title.adj = 0)
legend("bottomleft", legend = "Regulatory monitor paired with an\noutdoor AirGradient sensor (panel b)", pch = 21, pt.bg = ACC, col = "white", pt.cex = 1.3, bty = "n", cex = 0.85, text.col = INK)
mtext("Home locations are not shown: each cell gives the number of monitors within it.", side = 1, outer = TRUE, line = 0.8, adj = 0.02, cex = 0.65, col = INK2); invisible(dev.off())
say("maps written")

# ---- 3. sensor evaluation over time -------------------------------------------------------------------------------------------------
GL <- c("less affected sensors", "more affected sensors"); GC <- c("#257de0", "#f47230")
q("CREATE TABLE prs AS SELECT location_id, median(cnt / pm) AS sc FROM pr WHERE pm BETWEEN 10 AND 30 AND cnt > 0 GROUP BY location_id HAVING count(*) >= 30")
to <- g("SELECT strftime(date_trunc('month', p.utc_time), '%%Y-%%m') AS month, CASE WHEN s.sc >= %d THEN '%s' ELSE '%s' END AS sensor_group, count(DISTINCT p.location_id) AS sensors, count(*) AS hours,
           round(100 * avg(CASE WHEN p.pm < 1 THEN 1 ELSE 0 END), 1) AS pct_under_1, round(100 * avg(CASE WHEN p.pm = 0 THEN 1 ELSE 0 END), 1) AS pct_exactly_0, round(median(p.pm / p.ref), 3) AS median_sensor_over_monitor
         FROM pr p JOIN prs s USING (location_id) WHERE p.ref BETWEEN 3 AND 10 GROUP BY 1, 2 ORDER BY 1, 2", SPLIT, GL[1], GL[2])
cat("\n3a. Outdoor AirGradient sensors next to regulatory monitors, hours with the monitor at 3-10 ug/m3, by month (sensors classed:", g("SELECT count(*) AS n FROM prs")$n, "):\n"); print(to, row.names = FALSE)
write.csv(to, file.path(odir, "methods_sensor_time_outdoor.csv"), row.names = FALSE)
ti <- g("SELECT strftime(date_trunc('month', h.lt), '%%Y-%%m') AS month, h.region, CASE WHEN c.sc >= %d THEN '%s' ELSE '%s' END AS sensor_group, count(DISTINCT h.location_id) AS homes, count(*) AS night_hours,
           round(100 * avg(CASE WHEN h.pm_raw < 1 THEN 1 ELSE 0 END), 1) AS pct_under_1, round(100 * avg(CASE WHEN h.pm_raw = 0 THEN 1 ELSE 0 END), 1) AS pct_exactly_0
         FROM hourly h JOIN scale c USING (location_id) WHERE h.location_type = 'Indoor' AND h.pm_raw IS NOT NULL AND hour(h.lt) < 6 GROUP BY 1, 2, 3 ORDER BY 2, 1, 3", SPLIT, GL[1], GL[2])
cat("\n3b. Indoor AirGradient sensors, night hours (00-05 h), by month, region and sensor group:\n"); print(ti, row.names = FALSE)
write.csv(ti, file.path(odir, "methods_sensor_time_indoor.csv"), row.names = FALSE)
tline <- function(z, ycol, nmin_col, nmin, hmin_col, title, ylab, ylim, href = NULL) {
  z <- z[z[[nmin_col]] >= nmin & z[[hmin_col]] >= MIN_HOURS, ]; z$t <- as.Date(paste0(z$month, "-15")); xl <- range(as.Date(paste0(c(to$month, ti$month), "-15")))
  plot(NA, xlim = c(xl[1], xl[2] + 0.02 * as.numeric(diff(xl))), ylim = ylim, xlab = "", ylab = "", axes = FALSE)
  yt <- pretty(ylim, 4); abline(h = yt, col = "#e7e7e7", lwd = 0.7); if (!is.null(href)) abline(h = href, col = "#c2c2c2", lwd = 1.2)
  axis(2, at = yt, las = 1, col = NA, col.axis = INK2, cex.axis = 0.8, tick = FALSE, line = -0.6); yr <- seq(as.Date("2022-01-01"), as.Date("2027-01-01"), by = "year"); axis(1, at = yr, labels = format(yr, "%Y"), col = "#c2c2c2", col.axis = INK2, cex.axis = 0.8)
  for (k in 1:2) { v <- z[z$sensor_group == GL[k], ]; v <- v[order(v$t), ]; if (nrow(v)) { lines(v$t, v[[ycol]], col = GC[k], lwd = 2); points(v$t[nrow(v)], v[[ycol]][nrow(v)], pch = 21, bg = GC[k], col = "white", cex = 1.1) } }
  mtext(title, side = 3, line = 0.9, adj = 0, cex = 0.8, col = INK, font = 2); mtext(ylab, side = 3, line = 0.05, adj = 0, cex = 0.65, col = INK2) }
png(file.path(fdir, "fig_methods_sensor_time.png"), width = 2700, height = 2000, res = 300); par(mfrow = c(2, 2), mar = c(2.4, 2.6, 2.6, 0.8), oma = c(2.6, 0, 0, 0), family = "sans")
tline(to, "pct_under_1", "sensors", MIN_SENSORS, "hours", "a  Outdoor sensors beside regulatory monitors", "% of hours reading under 1 ug/m3 when the monitor reads 3-10 ug/m3", c(0, 100))
tline(to, "median_sensor_over_monitor", "sensors", MIN_SENSORS, "hours", "b  Outdoor sensors beside regulatory monitors", "Median raw sensor reading divided by the monitor (monitor at 3-10 ug/m3)", c(0, 2), href = 1)
tline(ti[ti$region == "North America", ], "pct_under_1", "homes", 10, "night_hours", "c  Indoor sensors, North America", "% of night hours (00-05 h) reading under 1 ug/m3", c(0, 100))
tline(ti[ti$region == "Europe", ], "pct_under_1", "homes", 10, "night_hours", "d  Indoor sensors, Europe", "% of night hours (00-05 h) reading under 1 ug/m3", c(0, 100))
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new(); legend("bottom", legend = GL, col = GC, lwd = 2, horiz = TRUE, bty = "n", cex = 0.85, text.col = INK)
invisible(dev.off()); say("time series written")
cat("\nFigures in", fdir, "; tables in", odir, "\n"); options(op)
