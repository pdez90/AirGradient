# =============================================================================
# Heating season by world region: winter ventilation (CO2), PM2.5 infiltration
# and indoor/outdoor PM2.5 in cold vs warm weather
#
# Generalises script 15 (North America only) to every region in script 21:
# North America, Europe, Southeast Asia, Other Asia, Oceania, Other.
# Census links are dropped (US only - see 15). Same definitions as 15:
#   Season per home-day : outdoor daily mean temperature from the outdoor
#                         AirGradient <= 100 m, else the median of outdoor
#                         AirGradients <= 25 km: cold < 10 C, warm >= 20 C.
#                         Homes with no outdoor AirGradient nearby fall back to
#                         the calendar for CO2 metrics only (|lat| >= 35: Dec-Feb
#                         cold / Jun-Aug warm in the north, the reverse in the
#                         south); flagged in season_by. Tropical homes rarely
#                         have cold days, so their winter metrics are mostly NA.
#   Cold-day CO2        : night (00-05) median, % hours > 1000 ppm, indoor temp
#                         (network-offset corrected, script 11; ABC => lower bounds)
#   Air change rate     : CO2 decays on cold days, baseline fitted per decay (as 15)
#   Finf                : slope of night indoor on outdoor PM2.5, all / cold / warm
#                         nights (needs an outdoor AirGradient within 25 km)
# New here (heating season):
#   Indoor PM2.5 cold vs warm days (per-home median of daily means), the
#   indoor/outdoor ratio, indoor-generated PM2.5 (indoor - Finf x outdoor), and
#   indoor source hours (% hours indoor > 35 ug/m3 on days outdoor < 12) - wood
#   stoves, candles and cooking with windows shut show up as cold-season rises.
#   Outdoor heating signature: per outdoor sensor, median evening (18-23 h) minus
#   afternoon (12-16 h) PM2.5 on cold vs warm days. Residential wood burning
#   raises evening PM in winter (e.g. Europe); traffic alone does not depend much
#   on temperature. Local time is standard time from longitude.
#
# Inputs : data/parquet, ag_sites.csv, sites/site_attributes.csv (18),
#          co2/co2_network_offset_by_month.csv (11)
# Outputs: data/derived/ventilation_global/home_metrics.csv  one row per indoor home
#          .../outdoor_heating_signature.csv                 one row per outdoor sensor
#          .../by_region.csv, by_country.csv (>= 10 homes), models.csv
#          figures/fig19_heating_by_region.png
# Needs DBI + duckdb. No coordinates are written out.
# =============================================================================

library(DBI)
root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
vdir   <- file.path(rdir, "ventilation_global"); dir.create(vdir, showWarnings = FALSE)
figdir <- file.path(root, "figures"); dir.create(figdir, showWarnings = FALSE)
pq     <- file.path(root, "data", "parquet", "*.parquet")

pair_m <- 100; region_m <- 25000
cold_c <- 10; warm_c <- 20
min_cold_days <- 14; min_warm_days <- 14; min_nights <- 30
co2_high <- 1000
regions <- c("North America", "Europe", "Southeast Asia", "Other Asia", "Oceania", "Other")

con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# ---- sites (all regions, region groups as script 21) ------------------------------------------------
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
q("CREATE TABLE net AS SELECT \"month\" AS ym, \"offset\" AS co2_off, noaa FROM read_csv('%s')",
  file.path(rdir, "co2", "co2_network_offset_by_month.csv"))
q("CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
q("CREATE TABLE hourly AS
   WITH h AS (
     SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(rh_raw) AS rh,
            avg(pm1) AS pm1, avg(pm10) AS pm10, avg(co2_raw) AS co2,
            avg(coalesce(temp_corr, temp_raw)) AS temp
     FROM read_parquet('%s')
     WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites)
     GROUP BY location_id, utc_time),
   h2 AS (
     SELECT h.location_id, s.location_type,
       h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
       CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm,
       rh, CASE WHEN co2 BETWEEN 300 AND 10000 THEN co2 END AS co2,
       CASE WHEN temp BETWEEN -40 AND 60 THEN temp END AS temp
     FROM h JOIN sites s USING (location_id))
   SELECT location_id, location_type, lt, CAST(lt AS DATE) AS date, hour(lt) AS hr,
     epa(pm, rh) AS pm_epa, co2 + n.co2_off AS co2c, n.noaa, temp
   FROM h2 LEFT JOIN net n ON n.ym = concat(year(lt), '-', lpad(CAST(month(lt) AS VARCHAR), 2, '0'))", pq)

q("CREATE TABLE daily AS
   SELECT location_id, location_type, date,
     CASE WHEN count(temp) >= 18 THEN avg(temp) END AS temp,
     CASE WHEN count(pm_epa) >= 18 THEN avg(pm_epa) END AS pm,
     CASE WHEN count(pm_epa) FILTER (WHERE hr <= 5) >= 4 THEN avg(pm_epa) FILTER (WHERE hr <= 5) END AS pm_night,
     CASE WHEN count(pm_epa) FILTER (WHERE hr BETWEEN 18 AND 23) >= 4 THEN median(pm_epa) FILTER (WHERE hr BETWEEN 18 AND 23) END AS pm_eve,
     CASE WHEN count(pm_epa) FILTER (WHERE hr BETWEEN 12 AND 16) >= 3 THEN median(pm_epa) FILTER (WHERE hr BETWEEN 12 AND 16) END AS pm_aft,
     CASE WHEN count(co2c) >= 18 THEN avg(co2c) END AS co2,
     CASE WHEN count(co2c) FILTER (WHERE hr <= 5) >= 4 THEN avg(co2c) FILTER (WHERE hr <= 5) END AS co2_night
   FROM hourly GROUP BY location_id, location_type, date")

# outdoor reference for each indoor home-day (paired <= pair_m, else regional median <= 25 km)
q("CREATE TABLE dist AS
   SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) +
       cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o
     ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor'
    AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5 / greatest(cos(radians(i.lat)), 0.3)")
q("DELETE FROM dist WHERE m > %d", region_m)
q("CREATE TABLE oref AS
   WITH od AS (SELECT d.in_id, d.m, v.* FROM dist d JOIN daily v ON v.location_id = d.out_id)
   SELECT in_id AS location_id, date,
     coalesce(arg_min(temp, m) FILTER (WHERE m <= %d AND temp IS NOT NULL), median(temp)) AS out_temp,
     coalesce(arg_min(pm, m) FILTER (WHERE m <= %d AND pm IS NOT NULL), median(pm)) AS out_pm,
     coalesce(arg_min(pm_night, m) FILTER (WHERE m <= %d AND pm_night IS NOT NULL), median(pm_night)) AS out_pm_night,
     min(m) <= %d AS paired
   FROM od GROUP BY in_id, date", pair_m, pair_m, pair_m, pair_m)
q("CREATE TABLE ind0 AS
   SELECT d.*, s.rgroup, o.out_temp, o.out_pm, o.out_pm_night, coalesce(o.paired, false) AS paired,
     CASE WHEN o.out_temp < %f THEN 'cold' WHEN o.out_temp >= %f THEN 'warm'
          WHEN o.out_temp IS NOT NULL THEN 'mild' END AS season_t,
     CASE WHEN s.lat >=  35 AND month(d.date) IN (12, 1, 2) THEN 'cold'
          WHEN s.lat >=  35 AND month(d.date) IN (6, 7, 8)  THEN 'warm'
          WHEN s.lat <= -35 AND month(d.date) IN (6, 7, 8)  THEN 'cold'
          WHEN s.lat <= -35 AND month(d.date) IN (12, 1, 2) THEN 'warm' END AS season_cal
   FROM daily d JOIN sites s USING (location_id) LEFT JOIN oref o USING (location_id, date)
   WHERE d.location_type = 'Indoor'", cold_c, warm_c)
# homes with ANY outdoor temperature use it throughout; the rest use the calendar (CO2 metrics only)
q("CREATE TABLE ind AS
   WITH ht AS (SELECT location_id, count(out_temp) > 0 AS has_t FROM ind0 GROUP BY location_id)
   SELECT i.*, CASE WHEN ht.has_t THEN i.season_t ELSE i.season_cal END AS season
   FROM ind0 i JOIN ht USING (location_id)")

# ---- per-home metrics ------------------------------------------------------------------------------
co2m <- g("
  WITH hh AS (
    SELECT h.location_id, h.co2c, h.temp FROM hourly h
    JOIN ind i ON i.location_id = h.location_id AND i.date = h.date
    WHERE i.season = 'cold' AND i.co2 IS NOT NULL AND h.co2c IS NOT NULL)
  SELECT location_id,
    round(100 * avg(CAST(co2c > 1000 AS INTEGER)), 1) AS cold_pct_h_over1000,
    round(quantile_cont(co2c, 0.95)) AS cold_co2_p95,
    round(median(temp), 1) AS cold_indoor_temp
  FROM hh GROUP BY location_id")
dm <- g("
  SELECT location_id, any_value(rgroup) AS rgroup,
    CASE WHEN bool_or(out_temp IS NOT NULL) THEN 'outdoor temperature' ELSE 'calendar' END AS season_by,
    count(*) FILTER (WHERE season = 'cold' AND co2 IS NOT NULL) AS cold_days,
    count(*) FILTER (WHERE season = 'warm' AND pm IS NOT NULL) AS warm_days,
    round(median(co2_night) FILTER (WHERE season = 'cold')) AS cold_co2_night,
    round(median(co2_night) FILTER (WHERE season = 'warm')) AS warm_co2_night,
    count(*) FILTER (WHERE pm_night IS NOT NULL AND out_pm_night IS NOT NULL) AS pm_nights,
    bool_or(paired) AS paired_outdoor,
    round(regr_slope(pm_night, out_pm_night), 3) AS finf,
    round(stddev_samp(out_pm_night) FILTER (WHERE pm_night IS NOT NULL), 2) AS out_night_sd,
    count(*) FILTER (WHERE season_t = 'cold' AND pm_night IS NOT NULL AND out_pm_night IS NOT NULL) AS cold_nights,
    round(regr_slope(pm_night, out_pm_night) FILTER (WHERE season_t = 'cold'), 3) AS finf_cold,
    count(*) FILTER (WHERE season_t = 'warm' AND pm_night IS NOT NULL AND out_pm_night IS NOT NULL) AS warm_nights,
    round(regr_slope(pm_night, out_pm_night) FILTER (WHERE season_t = 'warm'), 3) AS finf_warm,
    count(*) FILTER (WHERE season = 'cold' AND pm IS NOT NULL) AS cold_pm_days,
    round(median(pm) FILTER (WHERE season = 'cold'), 2) AS cold_in_pm,
    round(median(pm) FILTER (WHERE season = 'warm'), 2) AS warm_in_pm,
    round(median(out_pm) FILTER (WHERE season_t = 'cold' AND pm IS NOT NULL), 2) AS cold_out_pm,
    round(median(out_pm) FILTER (WHERE season_t = 'warm' AND pm IS NOT NULL), 2) AS warm_out_pm,
    round(median(pm / out_pm) FILTER (WHERE season_t = 'cold' AND out_pm >= 3), 2) AS cold_io,
    round(median(pm / out_pm) FILTER (WHERE season_t = 'warm' AND out_pm >= 3), 2) AS warm_io,
    round(avg(pm) FILTER (WHERE season_t = 'cold' AND out_pm IS NOT NULL), 2) AS cold_in_mean,
    round(avg(out_pm) FILTER (WHERE season_t = 'cold' AND pm IS NOT NULL), 2) AS cold_out_mean,
    round(avg(pm) FILTER (WHERE season_t = 'warm' AND out_pm IS NOT NULL), 2) AS warm_in_mean,
    round(avg(out_pm) FILTER (WHERE season_t = 'warm' AND pm IS NOT NULL), 2) AS warm_out_mean
  FROM ind GROUP BY location_id")
src <- g("
  SELECT h.location_id,
    round(100 * avg(CAST(h.pm_epa > 35 AS INTEGER)) FILTER (WHERE i.season_t = 'cold'), 2) AS cold_pct_h_source,
    round(100 * avg(CAST(h.pm_epa > 35 AS INTEGER)) FILTER (WHERE i.season_t = 'warm'), 2) AS warm_pct_h_source,
    count(*) FILTER (WHERE i.season_t = 'cold') AS cold_src_hours,
    count(*) FILTER (WHERE i.season_t = 'warm') AS warm_src_hours
  FROM hourly h JOIN ind i ON i.location_id = h.location_id AND i.date = h.date
  WHERE i.out_pm < 12 AND h.pm_epa IS NOT NULL GROUP BY h.location_id")
# outdoor sensors: evening minus afternoon PM2.5 by season (own temperature)
osig <- g("
  SELECT d.location_id, s.rgroup, s.country,
    count(*) FILTER (WHERE d.temp < %f AND d.pm_eve IS NOT NULL AND d.pm_aft IS NOT NULL) AS cold_days,
    count(*) FILTER (WHERE d.temp >= %f AND d.pm_eve IS NOT NULL AND d.pm_aft IS NOT NULL) AS warm_days,
    round(median(d.pm) FILTER (WHERE d.temp < %f), 2) AS cold_pm,
    round(median(d.pm) FILTER (WHERE d.temp >= %f), 2) AS warm_pm,
    round(median(d.pm_eve - d.pm_aft) FILTER (WHERE d.temp < %f), 2) AS cold_eve_excess,
    round(median(d.pm_eve - d.pm_aft) FILTER (WHERE d.temp >= %f), 2) AS warm_eve_excess
  FROM daily d JOIN sites s USING (location_id)
  WHERE d.location_type = 'Outdoor' GROUP BY d.location_id, s.rgroup, s.country",
  cold_c, warm_c, cold_c, warm_c, cold_c, warm_c)
ch <- g("
  SELECT h.location_id, epoch(h.lt) AS t, h.co2c, h.noaa
  FROM hourly h JOIN ind i ON i.location_id = h.location_id AND i.date = h.date
  WHERE i.season = 'cold' AND h.co2c IS NOT NULL ORDER BY h.location_id, h.lt")
dbDisconnect(con, shutdown = TRUE)

# ---- CO2 decays -> air change rate (baseline fitted per decay) --------------------------------------------
# A decay = >= min_drops consecutive hourly falls in CO2 on a cold day, starting >= 200 ppm above the
# NOAA background. Each decay is fitted with its OWN baseline (nls):
#     C(t) = Cb + (C0 - Cb) exp(-a t)
# a = air changes per hour; Cb = level the room is heading to (outdoor CO2 plus any steady indoor source,
# on the sensor's own, ABC-affected, scale) - so neither the ABC offset nor a constant source biases a.
# Cb is constrained between 300 ppm and 25 ppm above the decay's lowest reading (sensor noise); fits are kept if R2 >= 0.95
# and neither a nor Cb sits on a bound. For comparison: aer_drop = slope of ln(hourly drop) (the earlier
# baseline-free method) and aer_bg = fit with the NOAA background assumed as baseline.
min_drops <- 4; min_decays <- 3
fit_decays <- function(ch) {
  n <- nrow(ch); if (n < 10) return(NULL)
  step <- c(FALSE, ch$location_id[-1] == ch$location_id[-n] & diff(ch$t) == 3600 & diff(ch$co2c) < 0)
  r <- rle(step); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  keep <- which(r$values & r$lengths >= min_drops)
  do.call(rbind, lapply(keep, function(k) {
    i <- (starts[k] - 1):ends[k]                            # include the peak hour before the first drop
    e0 <- ch$co2c[i[1]] - ch$noaa[i[1]]
    if (is.na(e0) || e0 < 200) return(NULL)
    x <- (ch$t[i] - ch$t[i[1]]) / 3600; y <- ch$co2c[i]; dc <- -diff(y)
    a_drop <- -lm.fit(cbind(1, x[-1]), log(dc))$coefficients[2]
    e <- y - ch$noaa[i]; j <- e >= 50
    a_bg <- if (sum(j) >= 4) -lm.fit(cbind(1, x[j]), log(e[j]))$coefficients[2] else NA
    a0 <- min(max(a_drop, 0.1), 3); cbmax <- min(y) + 25   # sensor noise lets the last hours sit at or just below the baseline
    cb0 <- y[length(y)] - dc[length(dc)] * exp(-a0) / (1 - exp(-a0))   # geometric-series start value
    cb0 <- min(max(cb0, 300.5), cbmax - 0.5)
    f <- tryCatch(nls(y ~ cb + (c0 - cb) * exp(-a * x), start = list(a = a0, cb = cb0, c0 = y[1]), algorithm = "port",
                      lower = c(a = 0.02, cb = 300, c0 = 300), upper = c(a = 5, cb = cbmax, c0 = 20000)), error = function(err) NULL)
    if (is.null(f)) { a <- cb <- r2 <- NA; onb <- TRUE } else {
      p <- coef(f); a <- p[["a"]]; cb <- p[["cb"]]; r2 <- 1 - sum(resid(f)^2) / sum((y - mean(y))^2)
      onb <- a < 0.021 || a > 4.99 || cb < 300.5 || cb > cbmax - 0.5 }
    data.frame(location_id = ch$location_id[i[1]], start = as.POSIXct(ch$t[i[1]], origin = "1970-01-01", tz = "UTC"),
               hours = length(i) - 1, start_excess = round(e0), drop_ppm = round(y[1] - y[length(y)]),
               aer = a, baseline = cb, baseline_excess = cb - ch$noaa[i[1]], r2 = r2, on_bound = onb, aer_drop = a_drop, aer_bg = a_bg)
  }))
}
dec_all <- fit_decays(ch)
if (!is.null(dec_all) && nrow(dec_all)) {
  dec <- dec_all[!dec_all$on_bound & !is.na(dec_all$r2) & dec_all$r2 >= 0.95, ]
  num <- sapply(dec, is.numeric); dec[num] <- lapply(dec[num], function(v) round(v, 3))
  aer <- do.call(rbind, lapply(split(dec, dec$location_id), function(d)
    data.frame(location_id = d$location_id[1], n_decays = nrow(d), aer = round(median(d$aer), 3),
               aer_p75 = round(quantile(d$aer, 0.75, names = FALSE), 3), aer_drop = round(median(d$aer_drop), 3),
               aer_bg = round(median(d$aer_bg, na.rm = TRUE), 3), baseline_excess = round(median(d$baseline_excess)))))
  aer <- aer[aer$n_decays >= min_decays, ]
  cat(sprintf("CO2 decays (>= %d hourly drops): %d found, %d fitted with their own baseline (R2 >= 0.95, not on a bound), %d homes with >= %d\n\n",
              min_drops, nrow(dec_all), nrow(dec), nrow(aer), min_decays))
} else {
  dec <- NULL
  aer <- data.frame(location_id = numeric(0), n_decays = numeric(0), aer = numeric(0), aer_p75 = numeric(0),
                    aer_drop = numeric(0), aer_bg = numeric(0), baseline_excess = numeric(0))
}

# ---- home table ----------------------------------------------------------------------------------------------
hm <- Reduce(function(a, b) merge(a, b, all.x = TRUE), list(dm, co2m, src, aer))
hm$finf[hm$pm_nights < min_nights | is.na(hm$out_night_sd) | hm$out_night_sd < 2] <- NA
hm$finf_cold[hm$cold_nights < min_nights] <- NA
hm$finf_warm[hm$warm_nights < min_nights] <- NA
# plausibility screen: an infiltration slope above finf_max (more indoor than outdoor PM per unit
# outdoor) is not physical and usually reflects indoor sources tracking outdoor PM or a poor outdoor match
finf_max <- 1; finf_min <- -Inf          # set finf_min <- 0 to also drop negative slopes
n_screen <- c(all = sum(hm$finf > finf_max | hm$finf < finf_min, na.rm = TRUE),
              cold = sum(hm$finf_cold > finf_max | hm$finf_cold < finf_min, na.rm = TRUE),
              warm = sum(hm$finf_warm > finf_max | hm$finf_warm < finf_min, na.rm = TRUE))
bad <- !is.na(hm$finf) & (hm$finf > finf_max | hm$finf < finf_min)
for (v in c("finf")) hm[[v]][bad] <- NA
hm$finf_cold[!is.na(hm$finf_cold) & (hm$finf_cold > finf_max | hm$finf_cold < finf_min)] <- NA
hm$finf_warm[!is.na(hm$finf_warm) & (hm$finf_warm > finf_max | hm$finf_warm < finf_min)] <- NA
cat(sprintf("Finf screen (%g to %g): removed %d all-night, %d cold-night, %d warm-night slopes; negative slopes kept: %d\n\n",
            finf_min, finf_max, n_screen["all"], n_screen["cold"], n_screen["warm"], sum(hm$finf < 0, na.rm = TRUE)))
winter <- hm$cold_days >= min_cold_days
for (v in c("cold_co2_night", "cold_pct_h_over1000", "cold_co2_p95", "cold_indoor_temp")) hm[[v]][!winter] <- NA
for (v in c("cold_in_pm", "cold_io")) hm[[v]][hm$cold_pm_days < min_cold_days] <- NA
for (v in c("warm_in_pm", "warm_io")) hm[[v]][hm$warm_days < min_warm_days] <- NA
hm$cold_pct_h_source[hm$cold_src_hours < 24 * min_cold_days] <- NA
hm$warm_pct_h_source[hm$warm_src_hours < 24 * min_warm_days] <- NA
f0 <- pmax(hm$finf, 0)
hm$cold_in_generated <- round(hm$cold_in_mean - f0 * hm$cold_out_mean, 2)
hm$warm_in_generated <- round(hm$warm_in_mean - f0 * hm$warm_out_mean, 2)
hm$cold_in_generated[hm$cold_pm_days < min_cold_days] <- NA
hm$warm_in_generated[hm$warm_days < min_warm_days] <- NA
hm$cold_minus_warm_in_pm <- round(hm$cold_in_pm - hm$warm_in_pm, 2)
hm$rgroup <- factor(hm$rgroup, regions)
write.csv(hm, file.path(vdir, "home_metrics.csv"), row.names = FALSE)

osig$cold_eve_excess[osig$cold_days < min_cold_days] <- NA
osig$warm_eve_excess[osig$warm_days < min_warm_days] <- NA
osig$heating_signal <- round(osig$cold_eve_excess - osig$warm_eve_excess, 2)
write.csv(osig, file.path(vdir, "outdoor_heating_signature.csv"), row.names = FALSE)

# ---- summaries by region and by country ------------------------------------------------------------------------
mets <- c("cold_co2_night", "warm_co2_night", "cold_pct_h_over1000", "cold_indoor_temp", "aer", "aer_p75", "aer_drop", "baseline_excess",
          "finf", "finf_cold", "finf_warm", "cold_in_pm", "warm_in_pm", "cold_minus_warm_in_pm", "cold_io", "warm_io",
          "cold_in_generated", "warm_in_generated", "cold_pct_h_source", "warm_pct_h_source")
summ <- function(d, by, lev) {
  o <- data.frame(by = by, level = lev, homes = nrow(d),
                  pct_season_calendar = round(100 * mean(d$season_by == "calendar")))
  for (m in mets) {
    o[[m]] <- round(median(d[[m]], na.rm = TRUE), if (grepl("finf|aer|_io", m)) 2 else 1)
    o[[paste0("n_", m)]] <- sum(!is.na(d[[m]]))
  }
  o$pct_over1000 <- round(100 * mean(d$cold_co2_night > co2_high, na.rm = TRUE))
  o
}
byr <- do.call(rbind, lapply(split(hm, hm$rgroup, drop = TRUE), function(d) summ(d, "region", as.character(d$rgroup[1]))))
byr <- rbind(byr, summ(hm, "all", "All homes"))
write.csv(byr, file.path(vdir, "by_region.csv"), row.names = FALSE)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)
hm$country <- sa$country[match(hm$location_id, sa$location_id)]
big <- names(which(table(hm$country) >= 10))
byc <- do.call(rbind, lapply(big, function(k) summ(hm[hm$country %in% k, ], "country", k)))
if (!is.null(byc)) { byc <- byc[order(-byc$homes), ]; write.csv(byc, file.path(vdir, "by_country.csv"), row.names = FALSE) }
osr <- do.call(rbind, lapply(split(osig, osig$rgroup), function(d) data.frame(
  region = d$rgroup[1], sensors = nrow(d), n_both = sum(!is.na(d$heating_signal)),
  cold_pm = round(median(d$cold_pm, na.rm = TRUE), 1), warm_pm = round(median(d$warm_pm, na.rm = TRUE), 1),
  cold_eve_excess = round(median(d$cold_eve_excess, na.rm = TRUE), 2),
  warm_eve_excess = round(median(d$warm_eve_excess, na.rm = TRUE), 2),
  heating_signal = round(median(d$heating_signal, na.rm = TRUE), 2),
  pct_signal_gt2 = round(100 * mean(d$heating_signal > 2, na.rm = TRUE)))))
osr <- osr[order(match(osr$region, regions)), ]
write.csv(osr, file.path(vdir, "outdoor_heating_by_region.csv"), row.names = FALSE)

# ---- regressions: region differences (vs North America), adjusted for indoor temperature where relevant -------------
fit <- function(y, lab, logy = FALSE) {
  d <- hm[!is.na(hm[[y]]) & !is.na(hm$rgroup), ]
  d$rgroup <- droplevels(d$rgroup)
  keep <- names(which(table(d$rgroup) >= 10)); d <- d[d$rgroup %in% keep, ]; d$rgroup <- droplevels(d$rgroup)
  if (nlevels(d$rgroup) < 2 || !"North America" %in% levels(d$rgroup)) return(NULL)
  d$rgroup <- relevel(d$rgroup, "North America")
  d$yv <- if (logy) log(d[[y]]) else d[[y]]
  m <- lm(yv ~ rgroup, d); cf <- summary(m)$coefficients
  data.frame(outcome = lab, term = sub("rgroup", "", rownames(cf)), estimate = round(cf[, 1], 3), se = round(cf[, 2], 3),
             p = signif(cf[, 4], 2), n = nrow(d), row.names = NULL)
}
mods <- rbind(fit("cold_co2_night", "log cold night CO2", TRUE), fit("aer", "air change rate (/h)"),
              fit("finf_cold", "Finf cold nights"), fit("finf_warm", "Finf warm nights"),
              fit("cold_minus_warm_in_pm", "indoor PM cold - warm (ug/m3)"))
if (!is.null(mods)) write.csv(mods, file.path(vdir, "models.csv"), row.names = FALSE)

# ---- figure 19 ---------------------------------------------------------------------------------------------------------
col_ag <- "#2a78d6"; col_ref <- "#eb6834"; col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"
rs <- regions[regions %in% unique(c(as.character(hm$rgroup), osig$rgroup))]
iqr_panel <- function(vals, grp, main, cols = col_ag, labs = NULL, ref = NULL) {
  # vals: list of vectors (one per series); grp: list of matching region vectors
  ns <- length(vals); x0 <- seq_along(rs); off <- if (ns == 1) 0 else seq(-0.18, 0.18, length.out = ns)
  st <- lapply(seq_len(ns), function(k) t(sapply(rs, function(r) { z <- vals[[k]][grp[[k]] %in% r]; z <- z[!is.na(z)]
    if (length(z) >= 5) c(quantile(z, c(.25, .5, .75), names = FALSE), length(z)) else c(NA, NA, NA, length(z)) })))
  yl <- range(unlist(lapply(st, function(s) s[, 1:3])), ref, na.rm = TRUE)
  if (!all(is.finite(yl))) yl <- c(0, 1)
  plot(NA, xlim = c(0.5, length(rs) + 0.5), ylim = yl, xaxt = "n", xlab = "", ylab = "", main = main,
       font.main = 1, cex.main = 0.95)
  if (!is.null(ref)) abline(h = ref, col = col_grid, lty = 2)
  for (k in seq_len(ns)) {
    segments(x0 + off[k], st[[k]][, 1], x0 + off[k], st[[k]][, 3], col = adjustcolor(cols[k], 0.7), lwd = 6, lend = 1)
    points(x0 + off[k], st[[k]][, 2], pch = 21, bg = col_bg, col = cols[k], cex = 1.2)
  }
  nn <- if (ns == 1) st[[1]][, 4] else sprintf("%d/%d", st[[1]][, 4], st[[2]][, 4])
  axis(1, at = x0, labels = sprintf("%s\n(%s)", sub(" ", "\n", rs), nn), cex.axis = 0.8, padj = 0.6, col = NA, mgp = c(2, 1.4, 0))
  if (!is.null(labs)) legend("topright", labs, col = cols, pch = 21, pt.bg = col_bg, lwd = 4, bty = "n", cex = 0.75, text.col = col_ink2)
}
png(file.path(figdir, "fig19_heating_by_region.png"), width = 2600, height = 1600, res = 170)
par(bg = col_bg, fg = col_axis, col.axis = col_muted, col.lab = col_ink2, family = "sans", las = 1, tcl = -0.25,
    mfrow = c(2, 3), mar = c(5.2, 3.6, 3, 1), oma = c(0, 0, 1.5, 0))
hg <- as.character(hm$rgroup)
iqr_panel(list(hm$cold_co2_night), list(hg), "(a) Night CO2 on cold days (ppm)", ref = co2_high)
iqr_panel(list(hm$aer), list(hg), "(b) Air changes per hour, winter decays", ref = 0.35)
iqr_panel(list(hm$finf_cold, hm$finf_warm), list(hg, hg), "(c) Infiltration Finf, cold vs warm nights",
          cols = c(col_ag, col_ref), labs = c("cold", "warm"))
iqr_panel(list(hm$cold_in_pm, hm$warm_in_pm), list(hg, hg), "(d) Indoor PM2.5, cold vs warm days (ug/m3)",
          cols = c(col_ag, col_ref), labs = c("cold", "warm"))
iqr_panel(list(hm$cold_in_generated, hm$warm_in_generated), list(hg, hg), "(e) Indoor-generated PM2.5 (ug/m3)",
          cols = c(col_ag, col_ref), labs = c("cold", "warm"), ref = 0)
iqr_panel(list(osig$cold_eve_excess, osig$warm_eve_excess), list(osig$rgroup, osig$rgroup),
          "(f) Outdoor: evening minus afternoon PM2.5", cols = c(col_ag, col_ref), labs = c("cold", "warm"), ref = 0)
mtext(sprintf("Median and IQR across homes/sensors by region (cold < %g C, warm >= %g C outdoor daily mean); n in brackets",
              cold_c, warm_c), side = 3, outer = TRUE, cex = 0.8, col = col_ink)
invisible(dev.off())

# ---- console ------------------------------------------------------------------------------------------------------------
cat(sprintf("Indoor homes: %d | season from outdoor temperature: %d, calendar fallback: %d\n",
            nrow(hm), sum(hm$season_by != "calendar"), sum(hm$season_by == "calendar")))
cat(sprintf("Homes with >= %d cold days of CO2: %d\n\n", min_cold_days, sum(winter, na.rm = TRUE)))
op <- options(width = 200)
cat("By region - medians across homes (n_ columns = homes with that metric):\n")
print(byr[, c("level", "homes", "pct_season_calendar", "cold_co2_night", "n_cold_co2_night", "pct_over1000",
              "cold_indoor_temp", "aer", "n_aer", "aer_drop", "baseline_excess", "finf_cold", "n_finf_cold", "finf_warm", "n_finf_warm")], row.names = FALSE)
cat("\nHeating-season PM2.5 by region (indoor medians; I/O on days outdoor >= 3; generated = indoor - Finf x outdoor):\n")
print(byr[, c("level", "cold_in_pm", "n_cold_in_pm", "warm_in_pm", "n_warm_in_pm", "cold_minus_warm_in_pm",
              "cold_io", "warm_io", "cold_in_generated", "warm_in_generated", "cold_pct_h_source", "warm_pct_h_source")],
      row.names = FALSE)
cat("\nOutdoor heating signature (median evening 18-23 h minus afternoon 12-16 h PM2.5, per sensor):\n")
print(osr, row.names = FALSE)
if (!is.null(byc)) {
  cat("\nCountries with >= 10 homes:\n")
  print(byc[, c("level", "homes", "cold_co2_night", "n_cold_co2_night", "aer", "finf_cold", "finf_warm",
                "cold_in_pm", "warm_in_pm", "cold_in_generated")], row.names = FALSE)
}
pw <- hm[!is.na(hm$finf_cold) & !is.na(hm$finf_warm), ]
if (nrow(pw)) {
  cat("\nFinf higher on warm than cold nights (windows open in summer), by region:\n")
  print(do.call(rbind, lapply(split(pw, pw$rgroup, drop = TRUE), function(d)
    data.frame(region = d$rgroup[1], homes = nrow(d), pct_warm_higher = round(100 * mean(d$finf_warm > d$finf_cold))))),
    row.names = FALSE)
}
if (!is.null(mods)) { cat("\nRegion differences vs North America (lm across homes):\n"); print(mods[mods$term != "(Intercept)", ], row.names = FALSE) }
options(op)
cat("\nCO2 levels are lower bounds (S8 ABC). Files in", vdir, "| figure fig19 in", figdir, "\n")
