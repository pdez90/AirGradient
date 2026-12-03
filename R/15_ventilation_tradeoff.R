# =============================================================================
# Indoor CO2 in cold weather (ventilation), PM2.5 infiltration, and the
# ventilation-vs-pollution trade-off, linked to census-tract housing data
#
# Idea: in cold weather windows are mostly shut, so indoor CO2 reflects what the
# building and its HVAC provide (mechanical ventilation + leakage). Homes that
# keep CO2 low in winter are well ventilated; homes where outdoor PM2.5 gets in
# easily are exposed during smoke. The four combinations:
#   (groups are median splits across homes - see the ABC note)
#   low CO2  + low infiltration  -> ventilated and filtered/tight (the target)
#   low CO2  + high infiltration -> leaky / window-ventilated: exposed to smoke
#   high CO2 + low infiltration  -> tight, under-ventilated
#   high CO2 + high infiltration -> leaky but under-ventilated (worst of both)
#
# Per indoor home (North America, 2022+):
#   Outdoor temperature : daily mean of the outdoor AirGradient <= 100 m, else the
#                         median of outdoor AirGradients <= 25 km (sun can bias
#                         outdoor sensor temperatures upward by day; daily means)
#   Cold day            : outdoor daily mean < cold_c (10 C, heating season, windows
#                         mostly shut); warm day >= 20 C
#   CO2 (cold days)     : corrected with the network offset (script 11).
#                         night (00-05) median, daily mean median, % hours > 1000
#                         and > 1400 ppm, 95th percentile, indoor temperature
#   Air change rate     : from CO2 decays on cold days - runs of >= 4 hours of
#                         falling CO2 starting >= 200 ppm above outdoor, each fitted
#                         with its own baseline, C(t) = Cb + (C0 - Cb) exp(-a t)
#                         (see the decay block); >= 3 decays per home. The earlier
#                         baseline-free slope (aer_drop) is kept for comparison.
#                         0.35 /h = old ASHRAE 62.2 whole-house minimum.
#   ABC NOTE            : the S8 resets its 8-day minimum to 400 ppm. In homes that
#                         never air out to outdoor levels that pulls readings DOWN,
#                         so winter CO2 levels and "% hours > 1000" are understated
#                         most in the tightest homes. Treat levels as lower bounds.
#   Infiltration (Finf) : slope of night-time (00-05) indoor PM2.5 on outdoor
#                         PM2.5 across nights (EPA-corrected; night avoids cooking),
#                         all nights and cold vs warm nights separately
#   Indoor sources      : mean daily indoor PM2.5 minus Finf x outdoor, and % of
#                         hours indoor > 35 ug/m3 on days outdoor < 12 ug/m3
#   Smoke exposure      : surface-smoke days per year (script 13)
#   Tract housing       : script 14 (US only; neighbourhood, not the home itself)
#
# Inputs : data/parquet, ag_sites.csv, co2/co2_network_offset_by_month.csv (11),
#          smoke/indoor_site_day.csv.gz (13), census/ag_indoor_tract.csv (14, optional)
# Outputs: data/derived/ventilation/home_metrics.csv     one row per indoor home
#          data/derived/ventilation/co2_decays.csv       every accepted decay
#          data/derived/ventilation/by_tract_group.csv   summaries by housing group
#          data/derived/ventilation/models.csv           regression coefficients
#          figures/fig8_cold_co2_aer.png, fig9_tradeoff.png, fig10_by_year_built.png
# Needs DBI + duckdb. No coordinates are written out.
# =============================================================================

library(DBI)
root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
vdir   <- file.path(rdir, "ventilation"); dir.create(vdir, showWarnings = FALSE)
figdir <- file.path(root, "figures"); dir.create(figdir, showWarnings = FALSE)
pq     <- file.path(root, "data", "parquet", "*.parquet")

pair_m <- 100; region_m <- 25000
cold_c <- 10; warm_c <- 20
min_cold_days <- 14      # cold days with CO2 needed for a home's winter metrics
min_nights    <- 30      # nights needed for an infiltration slope
co2_high      <- 1000    # ppm, night-time median above this = under-ventilated

con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# ---- sites and hourly data (as script 13, plus temperature) ---------------------------------------
q("CREATE TABLE sites AS
   SELECT location_id, location_type, model_class, lat, lon
   FROM read_csv('%s', nullstr = 'NA')
   WHERE lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50
     AND ((location_type = 'Indoor'  AND model_class <> 'outdoor') OR
          (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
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

# ---- daily and night means ---------------------------------------------------------------------------
q("CREATE TABLE daily AS
   SELECT location_id, location_type, date,
     CASE WHEN count(temp) >= 18 THEN avg(temp) END AS temp,
     CASE WHEN count(pm_epa) >= 18 THEN avg(pm_epa) END AS pm,
     CASE WHEN count(pm_epa) FILTER (WHERE hr <= 5) >= 4 THEN avg(pm_epa) FILTER (WHERE hr <= 5) END AS pm_night,
     CASE WHEN count(co2c) >= 18 THEN avg(co2c) END AS co2,
     CASE WHEN count(co2c) FILTER (WHERE hr <= 5) >= 4 THEN avg(co2c) FILTER (WHERE hr <= 5) END AS co2_night
   FROM hourly GROUP BY location_id, location_type, date")

# outdoor reference for each indoor home-day: paired (<= pair_m) else regional median
q("CREATE TABLE dist AS
   SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) +
       cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o
     ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor'
    AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("DELETE FROM dist WHERE m > %d", region_m)
q("CREATE TABLE oref AS
   WITH od AS (SELECT d.in_id, d.m, v.* FROM dist d JOIN daily v ON v.location_id = d.out_id)
   SELECT in_id AS location_id, date,
     coalesce(arg_min(temp, m) FILTER (WHERE m <= %d AND temp IS NOT NULL), median(temp)) AS out_temp,
     coalesce(arg_min(pm, m) FILTER (WHERE m <= %d AND pm IS NOT NULL), median(pm)) AS out_pm,
     coalesce(arg_min(pm_night, m) FILTER (WHERE m <= %d AND pm_night IS NOT NULL), median(pm_night)) AS out_pm_night,
     min(m) <= %d AS paired
   FROM od GROUP BY in_id, date", pair_m, pair_m, pair_m, pair_m)
q("CREATE TABLE ind AS
   SELECT d.*, o.out_temp, o.out_pm, o.out_pm_night, coalesce(o.paired, false) AS paired,
     CASE WHEN o.out_temp < %f THEN 'cold' WHEN o.out_temp >= %f THEN 'warm'
          WHEN o.out_temp IS NOT NULL THEN 'mild' END AS season
   FROM daily d LEFT JOIN oref o USING (location_id, date)
   WHERE d.location_type = 'Indoor'", cold_c, warm_c)

# ---- per-home metrics ----------------------------------------------------------------------------------
co2m <- g("
  WITH hh AS (
    SELECT h.location_id, h.hr, h.co2c, h.temp FROM hourly h
    JOIN ind i ON i.location_id = h.location_id AND i.date = h.date
    WHERE i.season = 'cold' AND i.co2 IS NOT NULL AND h.co2c IS NOT NULL)
  SELECT location_id,
    round(100 * avg(CAST(co2c > 1000 AS INTEGER)), 1) AS cold_pct_h_over1000,
    round(100 * avg(CAST(co2c > 1400 AS INTEGER)), 1) AS cold_pct_h_over1400,
    round(quantile_cont(co2c, 0.95)) AS cold_co2_p95,
    round(median(temp), 1) AS cold_indoor_temp
  FROM hh GROUP BY location_id")
dm <- g("
  SELECT location_id,
    count(*) FILTER (WHERE season = 'cold' AND co2 IS NOT NULL) AS cold_days,
    round(median(co2_night) FILTER (WHERE season = 'cold')) AS cold_co2_night,
    round(median(co2) FILTER (WHERE season = 'cold')) AS cold_co2_day,
    round(median(co2_night) FILTER (WHERE season = 'mild')) AS mild_co2_night,
    round(median(co2_night) FILTER (WHERE season = 'warm')) AS warm_co2_night,
    count(*) FILTER (WHERE pm_night IS NOT NULL AND out_pm_night IS NOT NULL) AS pm_nights,
    bool_or(paired) AS paired_outdoor,
    round(regr_slope(pm_night, out_pm_night), 3) AS finf,
    round(regr_intercept(pm_night, out_pm_night), 2) AS finf_intercept,
    round(regr_r2(pm_night, out_pm_night), 2) AS finf_r2,
    round(stddev_samp(out_pm_night) FILTER (WHERE pm_night IS NOT NULL), 2) AS out_night_sd,
    count(*) FILTER (WHERE season = 'cold' AND pm_night IS NOT NULL AND out_pm_night IS NOT NULL) AS cold_nights,
    round(regr_slope(pm_night, out_pm_night) FILTER (WHERE season = 'cold'), 3) AS finf_cold,
    count(*) FILTER (WHERE season = 'warm' AND pm_night IS NOT NULL AND out_pm_night IS NOT NULL) AS warm_nights,
    round(regr_slope(pm_night, out_pm_night) FILTER (WHERE season = 'warm'), 3) AS finf_warm,
    round(avg(pm), 2) AS indoor_pm_mean,
    round(avg(out_pm) FILTER (WHERE pm IS NOT NULL), 2) AS outdoor_pm_mean
  FROM ind GROUP BY location_id")
src <- g("
  SELECT h.location_id,
    round(100 * avg(CAST(h.pm_epa > 35 AS INTEGER)), 2) AS pct_h_indoor_episode
  FROM hourly h JOIN ind i ON i.location_id = h.location_id AND i.date = h.date
  WHERE i.out_pm < 12 AND h.pm_epa IS NOT NULL GROUP BY h.location_id")

# cold-day hourly CO2 for decay fits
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
if (!is.null(dec)) write.csv(dec, file.path(vdir, "co2_decays.csv"), row.names = FALSE)   # start in local standard time

# ---- assemble home table ------------------------------------------------------------------------------
hm <- Reduce(function(a, b) merge(a, b, all.x = TRUE), list(dm, co2m, src, aer))
for (v in c("finf", "finf_intercept", "finf_r2"))
  hm[[v]][hm$pm_nights < min_nights | is.na(hm$out_night_sd) | hm$out_night_sd < 2] <- NA
hm$finf_cold[hm$cold_nights < min_nights] <- NA
hm$finf_warm[hm$warm_nights < min_nights] <- NA
# plausibility screen: an infiltration slope above finf_max (more indoor than outdoor PM per unit
# outdoor) is not physical and usually reflects indoor sources tracking outdoor PM or a poor outdoor match
finf_max <- 1; finf_min <- -Inf          # set finf_min <- 0 to also drop negative slopes
n_screen <- c(all = sum(hm$finf > finf_max | hm$finf < finf_min, na.rm = TRUE),
              cold = sum(hm$finf_cold > finf_max | hm$finf_cold < finf_min, na.rm = TRUE),
              warm = sum(hm$finf_warm > finf_max | hm$finf_warm < finf_min, na.rm = TRUE))
bad <- !is.na(hm$finf) & (hm$finf > finf_max | hm$finf < finf_min)
for (v in c("finf", "finf_intercept", "finf_r2")) hm[[v]][bad] <- NA
hm$finf_cold[!is.na(hm$finf_cold) & (hm$finf_cold > finf_max | hm$finf_cold < finf_min)] <- NA
hm$finf_warm[!is.na(hm$finf_warm) & (hm$finf_warm > finf_max | hm$finf_warm < finf_min)] <- NA
cat(sprintf("Finf screen (%g to %g): removed %d all-night, %d cold-night, %d warm-night slopes; negative slopes kept: %d\n\n",
            finf_min, finf_max, n_screen["all"], n_screen["cold"], n_screen["warm"], sum(hm$finf < 0, na.rm = TRUE)))
winter <- hm$cold_days >= min_cold_days
for (v in c("cold_co2_night", "cold_co2_day", "cold_pct_h_over1000", "cold_pct_h_over1400", "cold_co2_p95", "cold_indoor_temp"))
  hm[[v]][!winter] <- NA
hm$indoor_generated_pm <- round(hm$indoor_pm_mean - pmax(hm$finf, 0) * hm$outdoor_pm_mean, 2)

# smoke days per year (script 13)
sf13 <- file.path(rdir, "smoke", "indoor_site_day.csv.gz")
if (file.exists(sf13)) {
  sm <- read.csv(sf13, stringsAsFactors = FALSE)
  sm$surface_smoke <- as.logical(sm$surface_smoke)
  sy <- aggregate(cbind(days = 1, smoke = surface_smoke) ~ location_id, sm, sum)
  sy$smoke_days_per_year <- round(365 * sy$smoke / sy$days, 1)
  hm <- merge(hm, sy[, c("location_id", "smoke_days_per_year")], all.x = TRUE)
}
# census tract housing (script 14)
cf <- file.path(rdir, "census", "ag_indoor_tract.csv")
has_census <- file.exists(cf)
if (has_census) {
  ct <- read.csv(cf, stringsAsFactors = FALSE)
  ct <- ct[, setdiff(names(ct), c("GEOID", "acs_year"))]
  hm <- merge(hm, ct, all.x = TRUE)
} else cat("NOTE: census/ag_indoor_tract.csv not found - run 14_census_tracts.R for the housing links\n\n")

# trade-off groups
# median splits: with ABC understating CO2 most in tight homes, a fixed 1000 ppm cut catches
# very few homes, so groups are relative (more/less ventilated than the typical AirGradient home)
fmed <- median(hm$finf, na.rm = TRUE)
cmed <- median(hm$cold_co2_night, na.rm = TRUE)
hm$under_ventilated <- hm$cold_co2_night > cmed
hm$leaky <- hm$finf > fmed
hm$group <- ifelse(is.na(hm$under_ventilated) | is.na(hm$leaky), NA,
            ifelse(!hm$under_ventilated & !hm$leaky, "A better ventilated, keeps PM out",
            ifelse(!hm$under_ventilated &  hm$leaky, "B better ventilated, lets PM in",
            ifelse( hm$under_ventilated & !hm$leaky, "C less ventilated, keeps PM out",
                                                     "D less ventilated, lets PM in"))))
write.csv(hm, file.path(vdir, "home_metrics.csv"), row.names = FALSE)

# ---- summaries by housing group -------------------------------------------------------------------------------
mets <- c("cold_co2_night", "cold_pct_h_over1000", "aer", "aer_p75", "finf", "finf_cold", "finf_warm",
          "indoor_generated_pm", "pct_h_indoor_episode", "smoke_days_per_year")
mets <- intersect(mets, names(hm))
summ <- function(by) {
  x <- hm[!is.na(hm[[by]]), ]
  if (!nrow(x)) return(NULL)
  if (is.factor(x[[by]])) x[[by]] <- factor(x[[by]], levels = intersect(levels(x[[by]]), unique(as.character(x[[by]]))))
  do.call(rbind, lapply(split(x, x[[by]], drop = TRUE), function(d) {
    o <- data.frame(by = by, level = as.character(d[[by]][1]), homes = nrow(d))
    for (m in mets) {
      # smoke days: most homes have none in a given year, so the median is 0 - use the mean
      f <- if (m == "smoke_days_per_year") mean else median
      o[[m]] <- round(f(d[[m]], na.rm = TRUE), if (m %in% c("finf", "finf_cold", "finf_warm", "aer", "aer_p75")) 2 else 1)
      o[[paste0("n_", m)]] <- sum(!is.na(d[[m]]))
    }
    o$pct_over1000 <- round(100 * mean(d$cold_co2_night > co2_high, na.rm = TRUE))
    if ("smoke_days_per_year" %in% names(d))
      o$pct_smoke5 <- round(100 * mean(d$smoke_days_per_year >= 5, na.rm = TRUE))   # % homes with >= 5 smoke days/yr
    o
  }))
}
if (has_census) {
  hm$detached_group <- cut(hm$share_single_detached, c(-Inf, 0.5, 0.8, Inf), c("< 50% detached", "50-80%", "> 80% detached"))
  hm$gas_group      <- cut(hm$share_heat_gas, c(-Inf, 0.25, 0.6, Inf), c("< 25% gas heat", "25-60%", "> 60% gas heat"))
  hm$income_group   <- cut(hm$median_income, c(-Inf, 75000, 125000, Inf), c("< $75k", "$75-125k", "> $125k"))
  hm$year_built_group <- factor(hm$year_built_group, c("before 1960", "1960-1979", "1980-1999", "2000 or later"))
  has_urb <- "urbanicity" %in% names(hm) && any(!is.na(hm$urbanicity))
  if (has_urb) hm$urbanicity <- factor(hm$urbanicity, c("urban core", "suburban", "rural"))
  bys <- c("year_built_group", "detached_group", "gas_group", "income_group", if (has_urb) "urbanicity", "region", "group")
} else bys <- "group"
bt <- do.call(rbind, lapply(bys, summ))
write.csv(bt, file.path(vdir, "by_tract_group.csv"), row.names = FALSE)

# ---- regressions (homes with tract data) ---------------------------------------------------------------------
mods <- NULL
if (has_census) {
  fit <- function(y, lab) {
    d <- hm[!is.na(hm[[y]]) & !is.na(hm$year_built_group) & !is.na(hm$share_single_detached) &
            !is.na(hm$share_heat_gas) & !is.na(hm$median_income) & !is.na(hm$region), ]
    use_urb <- FALSE
    if (has_urb) {
      d <- d[!is.na(d$urbanicity), ]; d$urbanicity <- droplevels(d$urbanicity)
      use_urb <- nlevels(d$urbanicity) >= 2
      if ("suburban" %in% levels(d$urbanicity)) d$urbanicity <- relevel(d$urbanicity, "suburban")
    }
    d$yv <- if (y == "cold_co2_night") log(d[[y]]) else d[[y]]
    if (nrow(d) < 30) return(NULL)
    f <- yv ~ year_built_group + I(share_single_detached * 10) + I(share_heat_gas * 10) + I(median_income / 1e4) + region
    if (use_urb) f <- update(f, . ~ . + urbanicity)
    m <- lm(f, d)
    cf <- summary(m)$coefficients
    data.frame(outcome = lab, term = rownames(cf), estimate = round(cf[, 1], 3), se = round(cf[, 2], 3),
               p = signif(cf[, 4], 2), n = nrow(d), row.names = NULL)
  }
  mods <- rbind(fit("cold_co2_night", "log cold night CO2"), fit("aer", "air change rate (/h)"),
                fit("finf", "infiltration Finf"))
  if (!is.null(mods)) write.csv(mods, file.path(vdir, "models.csv"), row.names = FALSE)
}

# ---- figures ---------------------------------------------------------------------------------------------------
col_ag <- "#2a78d6"; col_ref <- "#eb6834"; col_fail <- "#d03b3b"
col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"
setup_par <- function(...) par(bg = col_bg, fg = col_axis, col.axis = col_muted,
                               col.lab = col_ink2, col.main = col_ink, family = "sans",
                               las = 1, tcl = -0.25, mgp = c(2.4, 0.5, 0), ...)

# fig 8: winter night CO2 and air change rate across homes
png(file.path(figdir, "fig8_cold_co2_aer.png"), width = 2200, height = 950, res = 170)
setup_par(mfrow = c(1, 2), mar = c(4.4, 4.4, 3, 1))
x <- hm$cold_co2_night[!is.na(hm$cold_co2_night)]
hist(pmin(x, 2500), breaks = seq(300, 2500, 50), col = adjustcolor(col_ag, 0.6), border = col_bg,
     main = "", xlab = "Median night-time CO2 on cold days (ppm)", ylab = "Homes")
abline(v = c(co2_high, 1400), col = c(col_ref, col_fail), lty = 2, lwd = 1.5)
mtext(sprintf("%d homes with >= %d cold days; %.0f%% above %d ppm", length(x), min_cold_days,
              100 * mean(x > co2_high), co2_high), side = 3, line = 1, cex = 0.8, col = col_ink)
y <- hm$aer[!is.na(hm$aer)]
if (length(y)) {
  hist(pmin(y, 3), breaks = seq(0, 3, 0.05), col = adjustcolor(col_ag, 0.6), border = col_bg, main = "",
       xlab = "Air changes per hour from winter CO2 decays (baseline fitted per decay)", ylab = "Homes")
  abline(v = 0.35, col = col_ref, lty = 2, lwd = 1.5)
  mtext(sprintf("%d homes with >= 3 decays; %.0f%% below 0.35 /h", length(y), 100 * mean(y < 0.35)),
        side = 3, line = 1, cex = 0.8, col = col_ink)
}
invisible(dev.off())

# fig 9: trade-off scatter
d9 <- hm[!is.na(hm$cold_co2_night) & !is.na(hm$finf), ]
if (nrow(d9)) {
  png(file.path(figdir, "fig9_tradeoff.png"), width = 1800, height = 1500, res = 170)
  setup_par(mar = c(4.6, 4.6, 3.4, 1))
  pal <- c("before 1960" = "#7a3f9d", "1960-1979" = col_ref, "1980-1999" = "#3aa17e", "2000 or later" = col_ag)
  cc <- if (has_census) pal[as.character(d9$year_built_group)] else rep(col_ag, nrow(d9))
  cc[is.na(cc)] <- col_muted
  cx <- if ("smoke_days_per_year" %in% names(d9)) 0.6 + pmin(d9$smoke_days_per_year, 40) / 25 else 1
  plot(pmin(pmax(d9$finf, -0.05), 1), pmin(d9$cold_co2_night, 2500), log = "y", pch = 21,
       bg = adjustcolor(cc, 0.55), col = adjustcolor(cc, 0.9), cex = cx,
       xlab = "Infiltration: night indoor PM2.5 per unit outdoor (Finf)",
       ylab = "Median night-time CO2 on cold days (ppm, log scale)")
  abline(h = cmed, v = fmed, col = col_grid, lty = 2)
  u <- par("usr")
  text(u[1], 10^u[4], "C  less ventilated,\n   keeps PM out", adj = c(-0.05, 1.2), cex = 0.7, col = col_ink2)
  text(u[2], 10^u[4], "D  less ventilated,\n   lets PM in", adj = c(1.05, 1.2), cex = 0.7, col = col_ink2)
  text(u[1], 10^u[3], "A  better ventilated,\n   keeps PM out", adj = c(-0.05, -0.4), cex = 0.7, col = col_ink2)
  text(u[2], 10^u[3], "B  better ventilated,\n   lets PM in", adj = c(1.05, -0.4), cex = 0.7, col = col_ink2)
  if (has_census) legend("right", c(names(pal), "no tract data"), pt.bg = adjustcolor(c(pal, col_muted), 0.55),
                         col = c(pal, col_muted), pch = 21, bty = "n", cex = 0.75, text.col = col_ink2,
                         title = "Tract median year built", title.col = col_ink2)
  mtext(sprintf("%d homes; lines at the medians (CO2 %.0f ppm, Finf %.2f); point size = smoke days per year",
                nrow(d9), cmed, fmed), side = 3, line = 1.2, cex = 0.8, col = col_ink)
  invisible(dev.off())
}

# fig 10: metrics by tract median year built
if (has_census) {
  yb <- levels(hm$year_built_group)
  png(file.path(figdir, "fig10_by_year_built.png"), width = 2200, height = 800, res = 170)
  setup_par(mfrow = c(1, 3), mar = c(4.6, 4.4, 3, 1))
  for (v in c("cold_co2_night", "aer", "finf")) {
    st <- t(sapply(yb, function(l) { z <- hm[[v]][hm$year_built_group %in% l]; z <- z[!is.na(z)]
      c(if (length(z)) quantile(z, c(0.25, 0.5, 0.75)) else rep(NA, 3), length(z)) }))
    x <- seq_along(yb)
    plot(x, st[, 2], type = "n", xlim = c(0.5, length(yb) + 0.5), ylim = range(st[, 1:3], na.rm = TRUE),
         xaxt = "n", xlab = "", ylab = "", main = c(cold_co2_night = "Cold-day night CO2 (ppm)",
         aer = "Air changes per hour", finf = "Infiltration (Finf)")[v], font.main = 1, cex.main = 1)
    segments(x, st[, 1], x, st[, 3], col = col_ag, lwd = 6, lend = 1)
    points(x, st[, 2], pch = 21, bg = col_bg, col = col_ink, cex = 1.3)
    axis(1, at = x, labels = sprintf("%s\n(n=%d)", yb, st[, 4]), cex.axis = 0.75, padj = 0.5, col = NA)
  }
  mtext("By census-tract median year built (median and IQR across homes)", side = 1, outer = TRUE,
        line = -1, cex = 0.7, col = col_muted)
  invisible(dev.off())
}

# ---- console summary --------------------------------------------------------------------------------------------
qq <- function(x) sprintf("%.2f [%.2f-%.2f], n=%d", median(x, na.rm = TRUE), quantile(x, 0.25, na.rm = TRUE),
                          quantile(x, 0.75, na.rm = TRUE), sum(!is.na(x)))
qi <- function(x) sprintf("%.0f [%.0f-%.0f], n=%d", median(x, na.rm = TRUE), quantile(x, 0.25, na.rm = TRUE),
                          quantile(x, 0.75, na.rm = TRUE), sum(!is.na(x)))
cat(sprintf("Indoor homes: %d | with >= %d cold days (outdoor daily mean < %g C) and CO2: %d\n\n",
            nrow(hm), min_cold_days, cold_c, sum(winter, na.rm = TRUE)))
cat("Median [IQR] across homes\n")
cat("  night CO2, cold days (ppm)     ", qi(hm$cold_co2_night), "\n")
cat("  night CO2, mild days (ppm)     ", qi(hm$mild_co2_night), "\n")
cat("  night CO2, warm days (ppm)     ", qi(hm$warm_co2_night), "\n")
cat("  % hours > 1000 ppm, cold days  ", qi(hm$cold_pct_h_over1000), "\n")
cat("  indoor temperature, cold days  ", qi(hm$cold_indoor_temp), "\n")
cat("  air changes per hour (own-baseline fits)", qq(hm$aer), "\n")
cat("  ... 75th pct of decays per home", qq(hm$aer_p75), "\n")
cat("  ... assuming NOAA background   ", qq(hm$aer_bg), "\n")
cat("  ... baseline-free (old method) ", qq(hm$aer_drop), "\n")
cat("  fitted baseline minus NOAA (ppm)", qi(hm$baseline_excess), "\n")
cat("  infiltration Finf, all nights  ", qq(hm$finf), "\n")
cat("  Finf cold nights / warm nights ", qq(hm$finf_cold), "/", qq(hm$finf_warm), "\n")
cat("  indoor-generated PM2.5 (ug/m3) ", qq(hm$indoor_generated_pm), "\n")
cat(sprintf("\nHomes with cold-day night CO2 > %d ppm: %d of %d (%.0f%%); > 1400 ppm: %d\n",
            co2_high, sum(hm$cold_co2_night > co2_high, na.rm = TRUE), sum(!is.na(hm$cold_co2_night)),
            100 * mean(hm$cold_co2_night > co2_high, na.rm = TRUE), sum(hm$cold_co2_night > 1400, na.rm = TRUE)))
cat(sprintf("Homes with air change rate < 0.35 /h: %d of %d\n", sum(hm$aer < 0.35, na.rm = TRUE), sum(!is.na(hm$aer))))
cw <- hm[!is.na(hm$finf_cold) & !is.na(hm$finf_warm), ]
if (nrow(cw)) cat(sprintf("Finf higher on warm than cold nights in %d of %d homes (windows open in summer)\n",
                          sum(cw$finf_warm > cw$finf_cold), nrow(cw)))
ok <- !is.na(hm$aer) & !is.na(hm$cold_co2_night)
if (sum(ok) > 10) cat(sprintf("Spearman correlation, air change rate vs cold night CO2: %.2f (n=%d)\n",
                              cor(hm$aer[ok], hm$cold_co2_night[ok], method = "spearman"), sum(ok)))

cat("\nTrade-off groups (median splits: cold night CO2", round(cmed), "ppm; Finf", round(fmed, 2), "):\n")
print(bt[bt$by == "group", c("level", "homes", intersect(c("cold_co2_night", "aer", "finf", "indoor_generated_pm",
                                                           "smoke_days_per_year", "pct_smoke5"), names(bt)))], row.names = FALSE)
if (has_census) {
  cat("\nBy census-tract housing (medians across homes; smoke_days_per_year = mean, pct_smoke5 = % homes with >= 5 a year):\n")
  show <- c("by", "level", "homes", "cold_co2_night", "pct_over1000", "finf", "finf_cold", "finf_warm",
            "indoor_generated_pm", intersect(c("smoke_days_per_year", "pct_smoke5"), names(bt)))
  print(bt[bt$by != "group", show], row.names = FALSE)
  if (!is.null(mods)) {
    cat("\nRegressions across homes (year built vs before 1960; detached/gas per +10 points of tract share; income per +$10k;",
        "region vs Midwest; urbanicity vs suburban):\n")
    print(mods[mods$term != "(Intercept)", ], row.names = FALSE)
  }
  cat("\nTract characteristics describe the neighbourhood's housing, not each home.\n")
}
cat("\nFiles in", vdir, "| figures fig8-fig10 in", figdir, "\n")
