# 95_air_conditioning.R
# Does air conditioning explain why infiltration rises more with temperature in Europe than in the United States? Homes with
# mechanical cooling keep windows closed on warm days; most US homes have it and most European homes do not.
# Three measures of cooling:
#   a. indoor temperature tracking (both regions, from the sensors): the slope of daily mean indoor temperature on daily mean
#      outdoor temperature across days at 20 C or more (TRACK_DAYS or more days). A cooled home holds its temperature (slope near
#      0); an uncooled home follows the weather. Classes: held (below 0.2), partly (0.2-0.4), follows outdoor (0.4 or more).
#   b. the script 16 proxy (United States): "AC likely" or "no AC (hot indoors)".
#   c. RECS 2020 share of households with air conditioning, and with central air conditioning, in the home's state (script 18).
# Tests:
#   1. the cooling measures by area;
#   2. one infiltration slope per home and temperature range (as script 89) by tracking class: are US and European homes alike once
#      they are compared within the same class?
#   3. Europe minus United States difference in the within-home change, unadjusted, adjusted for tracking, and within each class;
#   4. United States only: change by the script 16 proxy and by state air-conditioning prevalence.
# Estimators: EPA-corrected (all homes), raw and PM0.3 counts (common sample of script 89).
# Inputs : as script 89, plus behaviour/home_behaviour.csv (16, optional), sites/recs_ac_by_state.csv (18, optional), sites/site_attributes.csv
# Outputs: data/derived/airexchange/air_conditioning_{measures,by_class,europe_us,us_prevalence}.csv
# Needs DBI and duckdb.

suppressPackageStartupMessages(library(DBI))
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); FLOOR <- 1; MIN_DAYS <- 10; MIN_HOMES <- 10; P <- 0.84; K <- 0.21
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- daily raw and count readings, indoor and outdoor reference (as script 82, all hours of the local day) --------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time)
   SELECT h.location_id, s.location_type, h.utc_time, CAST(h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS DATE) AS date,
     CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm_raw, CASE WHEN cnt >= 0 AND pm BETWEEN 0 AND 1000 THEN cnt END AS cnt
   FROM h JOIN sites s USING (location_id)", pq)
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_raw) AS out_raw, median(h.cnt) AS out_n FROM refs r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
dr <- g("SELECT i.location_id, CAST(i.date AS VARCHAR) AS date, avg(i.pm_raw) AS in_raw, avg(o.out_raw) AS out_raw, avg(i.cnt) / 100 AS in_n, avg(o.out_n) / 100 AS out_n
         FROM hourly i JOIN oh o USING (location_id, utc_time)
         WHERE i.location_type = 'Indoor' AND i.pm_raw IS NOT NULL AND o.out_raw IS NOT NULL AND i.cnt IS NOT NULL AND o.out_n IS NOT NULL
         GROUP BY i.location_id, i.date HAVING count(*) >= 18")
say(format(nrow(dr), big.mark = ","), " home-days with raw and count readings")

# ---- merge with the daily EPA-corrected data, temperature and the model inputs (as script 81) -----------------------------------
x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "in_max", "in_pm", "out_ref")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref) & is.finite(x$in_mean), ]; x$date <- as.character(x$date)
x$mo <- as.integer(substr(x$date, 6, 7)); x$sea <- ifelse(x$mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(x$mo %in% 5:9, "warm", NA)); x <- x[!is.na(x$sea), ]
na <- read.csv(file.path(rdir, "airexchange", "home_predicted.csv"), stringsAsFactors = FALSE); eu <- read.csv(file.path(rdir, "airexchange", "europe_home_predicted.csv"), stringsAsFactors = FALSE)
k <- c("location_id", "season", "adt", "stack_share", "aer_pred"); pr <- rbind(na[, k], eu[, k]); pr$sea <- ifelse(grepl("^cold", pr$season), "cold", "warm")
x <- merge(x, pr[, c("location_id", "sea", "adt", "stack_share", "aer_pred")], by = c("location_id", "sea"))
aer <- x$aer_pred * sqrt(x$stack_share * abs(x$in_mean - x$out_temp) / x$adt + 1 - x$stack_share); x$finf_pred <- P * aer / (aer + K)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% "Canada", "Canada", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA))); x <- x[!is.na(x$area), ]
x$band <- cut(x$out_temp, c(-Inf, 0, 5, 10, 15, 20, 25, Inf), c("below 0", "0-5", "5-10", "10-15", "15-20", "20-25", "25 or more"), right = FALSE); x$mid <- c(-3, 2.5, 7.5, 12.5, 17.5, 22.5, 28)[as.integer(x$band)]
x$broad <- cut(x$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE)
all81 <- x                                                                     # as script 81: all homes, EPA-corrected
x <- merge(x, dr, by = c("location_id", "date"))
cnt <- table(x$location_id, x$broad); keep <- rownames(cnt)[apply(cnt >= MIN_DAYS, 1, all)]; cs <- x[x$location_id %in% keep, ]
cs$cens <- cs$in_raw < FLOOR; cs$fshare <- ave(as.numeric(cs$cens), cs$location_id)
ts <- do.call(rbind, lapply(split(cs, cs$area), function(z) data.frame(area = z$area[1], homes = length(unique(z$location_id)), days = nrow(z), pct_days_indoor_raw_under_1 = round(100 * mean(z$cens)),
  pct_homes_under_floor_on_fewer_than_25pct_of_days = round(100 * mean(tapply(z$fshare, z$location_id, `[`, 1) < 0.25)))))
cat("\nCommon sample: homes with", MIN_DAYS, "or more days below 10 C, at 10-20 C and at 20 C or more, with EPA-corrected, raw and count readings on the same days:\n"); print(ts, row.names = FALSE)
cat("   (homes in script 81's data for the same areas:", paste(names(table(unique(all81[, c("location_id", "area")])$area)), table(unique(all81[, c("location_id", "area")])$area), collapse = ", "), ")\n")

rngs <- levels(cs$broad); AR <- c("Europe", "United States"); MIN_N <- 5; TRACK_DAYS <- 15; TC <- c("held (below 0.2)", "partly (0.2-0.4)", "follows outdoor (0.4 or more)")
wsl <- function(y, x, n = MIN_DAYS) { k <- is.finite(x) & is.finite(y); x <- x[k]; y <- y[k]; if (length(x) < n) return(NA); v <- sum((x - mean(x))^2); if (!is.finite(v) || v <= 0) NA else sum((x - mean(x)) * (y - mean(y))) / v }
slopes <- function(src, ycol, xcol) { o <- do.call(rbind, lapply(split(src, list(src$location_id, src$broad), drop = TRUE), function(d) data.frame(location_id = d$location_id[1], area = d$area[1], range = as.character(d$broad[1]), b = wsl(d[[ycol]], d[[xcol]]))))
  o[is.finite(o$b) & o$b >= -0.2 & o$b <= 1.5 & o$area %in% AR, ] }
ci <- function(v) { v <- v[is.finite(v)]; if (length(v) < MIN_HOMES) return(NA); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
wide <- function(z) { w <- merge(z[z$range == rngs[1], c("location_id", "area", "b")], z[z$range == rngs[3], c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); w$dm <- w$b_w - w$b_c; w }
md <- function(v, d = 3) { v <- v[is.finite(v)]; if (length(v) >= MIN_N) round(median(v), d) else NA }
cf <- function(f, w, term) { k <- tryCatch(summary(lm(f, w))$coefficients, error = function(e) NULL); if (is.null(k) || !term %in% rownames(k)) return(c(NA, NA)); c(sprintf("%+.3f (%.3f to %.3f)", k[term, 1], k[term, 1] - 1.96 * k[term, 2], k[term, 1] + 1.96 * k[term, 2]), signif(k[term, 4], 2)) }

# ---- 1. cooling measures ------------------------------------------------------------------------------------------------------------
w20 <- all81[all81$out_temp >= 20 & all81$area %in% AR, ]
hc <- do.call(rbind, lapply(split(w20, w20$location_id), function(d) data.frame(location_id = d$location_id[1], area = d$area[1], warm_days = nrow(d), track = wsl(d$in_mean, d$out_temp, TRACK_DAYS),
  gap = if (nrow(d) >= TRACK_DAYS) median(d$in_mean - d$out_temp) else NA, in_max_p95 = if (sum(is.finite(d$in_max)) >= TRACK_DAYS) unname(quantile(d$in_max, 0.95, na.rm = TRUE)) else NA, out_warm = mean(d$out_temp))))
hc <- hc[is.finite(hc$track), ]; hc$tclass <- cut(hc$track, c(-Inf, 0.2, 0.4, Inf), TC, right = FALSE)
st <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "us_state")]; hc <- merge(hc, st, by = "location_id", all.x = TRUE)
bf <- file.path(rdir, "behaviour", "home_behaviour.csv"); hc$ac16 <- NA
if (file.exists(bf)) { hb <- read.csv(bf, stringsAsFactors = FALSE)[, c("location_id", "ac")]; hc$ac16 <- hb$ac[match(hc$location_id, hb$location_id)] }
rf <- file.path(rdir, "sites", "recs_ac_by_state.csv"); hc$pct_ac <- NA; hc$pct_central <- NA
if (file.exists(rf)) { rc <- read.csv(rf, stringsAsFactors = FALSE); k <- match(hc$us_state, rc$state); hc$pct_ac <- rc$pct_ac[k]; hc$pct_central <- rc$pct_central[k] }
t1 <- do.call(rbind, lapply(split(hc, hc$area), function(z) data.frame(area = z$area[1], homes = nrow(z), median_days_at_20_or_more = median(z$warm_days), mean_outdoor_temp_on_those_days = round(mean(z$out_warm), 1), median_tracking_slope = md(z$track, 2),
  pct_held = round(100 * mean(z$tclass == TC[1])), pct_partly = round(100 * mean(z$tclass == TC[2])), pct_follows_outdoor = round(100 * mean(z$tclass == TC[3])), median_indoor_minus_outdoor = md(z$gap, 1), median_p95_of_daily_indoor_max = md(z$in_max_p95, 1),
  homes_with_script16_proxy = sum(!is.na(z$ac16)), pct_AC_likely_script16 = if (sum(!is.na(z$ac16)) >= MIN_N) round(100 * mean(z$ac16[!is.na(z$ac16)] == "AC likely")) else NA, median_state_pct_with_AC = md(z$pct_ac, 1), median_state_pct_central_AC = md(z$pct_central, 1))))
cat("\n1. Cooling measures by area (homes with", TRACK_DAYS, "or more days at 20 C or more):\n"); print(t1, row.names = FALSE)
if (any(!is.na(hc$ac16))) { cat("\n   Tracking slope by the script 16 proxy (United States), a check that the two measures agree:\n")
  print(do.call(rbind, lapply(split(hc[!is.na(hc$ac16), ], hc$ac16[!is.na(hc$ac16)]), function(z) data.frame(script16 = z$ac16[1], homes = nrow(z), median_tracking_slope = md(z$track, 2), pct_held = round(100 * mean(z$tclass == TC[1])), pct_follows_outdoor = round(100 * mean(z$tclass == TC[3]))))), row.names = FALSE) }
write.csv(t1, file.path(odir, "air_conditioning_measures.csv"), row.names = FALSE)

# ---- 2. infiltration slopes by tracking class ---------------------------------------------------------------------------------------
ph <- rbind(cbind(estimator = "EPA-corrected, all homes", slopes(all81, "in_pm", "out_ref")), cbind(estimator = "raw, common sample", slopes(cs, "in_raw", "out_raw")), cbind(estimator = "PM0.3 counts, common sample", slopes(cs, "in_n", "out_n")))
ph <- merge(ph, hc[, c("location_id", "track", "tclass", "ac16", "pct_ac", "pct_central", "us_state")], by = "location_id"); eo <- unique(ph$estimator); say(format(nrow(ph), big.mark = ","), " home-range slopes in homes with a tracking slope")
tab <- function(z, lab) { w <- wide(z); data.frame(area = z$area[1], estimator = z$estimator[1], group = lab, homes_below_10 = sum(z$range == rngs[1]), median_below_10 = md(z$b[z$range == rngs[1]]), median_10_20 = md(z$b[z$range == rngs[2]]),
  median_20_or_more = md(z$b[z$range == rngs[3]]), homes_both = nrow(w), change_below_10_to_20_or_more = ci(w$dm), pct_homes_rising = if (nrow(w) >= MIN_N) round(100 * mean(w$dm > 0)) else NA) }
t2 <- do.call(rbind, c(lapply(split(ph, list(ph$area, ph$estimator), drop = TRUE), tab, lab = "all"), lapply(split(ph, list(ph$area, ph$estimator, ph$tclass), drop = TRUE), function(z) tab(z, as.character(z$tclass[1])))))
t2 <- t2[order(match(t2$estimator, eo), match(t2$group, c("all", TC)), t2$area), ]
cat("\n2. One infiltration slope per home and temperature range, by how closely indoor temperature follows outdoor temperature on warm days:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "air_conditioning_by_class.csv"), row.names = FALSE)

# ---- 3. Europe minus United States, with and without the cooling measure ------------------------------------------------------------
t3 <- do.call(rbind, lapply(eo, function(e) { z <- ph[ph$estimator == e, ]; w <- merge(wide(z), hc[, c("location_id", "track", "tclass")], by = "location_id"); w$eu <- as.numeric(w$area == "Europe"); if (min(table(factor(w$area, AR))) < MIN_HOMES) return(NULL)
  within <- sapply(TC, function(k) { v <- w[w$tclass == k, ]; if (min(table(factor(v$area, AR))) < MIN_HOMES) NA else cf(dm ~ eu, v, "eu")[1] }); ix <- cf(dm ~ eu * track, w, "eu:track")
  r2a <- summary(lm(dm ~ eu, w))$r.squared; r2b <- summary(lm(dm ~ eu + track, w))$r.squared; r2c <- summary(lm(dm ~ track, w))$r.squared
  data.frame(estimator = e, homes_europe = sum(w$eu), homes_us = sum(!w$eu), europe_minus_us = cf(dm ~ eu, w, "eu")[1], europe_minus_us_adjusted_for_tracking = cf(dm ~ eu + track, w, "eu")[1], change_per_unit_tracking_slope = cf(dm ~ eu + track, w, "track")[1],
    p_tracking = cf(dm ~ eu + track, w, "track")[2], tracking_alone_r2 = round(r2c, 3), region_alone_r2 = round(r2a, 3), both_r2 = round(r2b, 3), europe_minus_us_held = within[1], europe_minus_us_partly = within[2], europe_minus_us_follows_outdoor = within[3],
    region_by_tracking_interaction = ix[1], p_interaction = ix[2]) }))
cat("\n3. Europe minus United States, difference in the within-home change with temperature (below 10 C to 20 C or more):\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "air_conditioning_europe_us.csv"), row.names = FALSE)
t3b <- do.call(rbind, lapply(eo, function(e) { z <- ph[ph$estimator == e & ph$range == rngs[3], ]; z$eu <- as.numeric(z$area == "Europe"); if (min(table(factor(z$area, AR))) < MIN_HOMES) return(NULL)
  data.frame(estimator = e, homes = nrow(z), europe_minus_us_slope_at_20_or_more = cf(b ~ eu, z, "eu")[1], adjusted_for_tracking = cf(b ~ eu + track, z, "eu")[1], slope_per_unit_tracking = cf(b ~ eu + track, z, "track")[1], p_tracking = cf(b ~ eu + track, z, "track")[2]) }))
cat("\n   The same for the level of the infiltration slope at 20 C or more:\n"); print(t3b, row.names = FALSE)

# ---- 4. United States: script 16 proxy and state prevalence -------------------------------------------------------------------------
us <- ph[ph$area == "United States", ]
if (any(!is.na(us$ac16))) { t4 <- do.call(rbind, lapply(split(us[!is.na(us$ac16), ], list(us$estimator[!is.na(us$ac16)], us$ac16[!is.na(us$ac16)]), drop = TRUE), function(z) tab(z, z$ac16[1]))); t4 <- t4[order(match(t4$estimator, eo), t4$group), ]
  cat("\n4a. United States, by the script 16 proxy:\n"); print(t4, row.names = FALSE) } else t4 <- NULL
if (any(is.finite(us$pct_ac))) { us$pg <- cut(us$pct_ac, c(-Inf, 80, 90, 95, Inf), c("state AC share below 80%", "80-90%", "90-95%", "95% or more"), right = FALSE); u2 <- us[!is.na(us$pg), ]
  t5 <- do.call(rbind, lapply(split(u2, list(u2$estimator, u2$pg), drop = TRUE), function(z) tab(z, as.character(z$pg[1])))); t5 <- t5[order(match(t5$estimator, eo), match(t5$group, levels(us$pg))), ]
  cat("\n4b. United States, by the share of households with air conditioning in the home's state (RECS 2020):\n"); print(t5, row.names = FALSE)
  t6 <- do.call(rbind, lapply(eo, function(e) { w <- merge(wide(us[us$estimator == e, ]), unique(us[, c("location_id", "pct_ac", "pct_central", "us_state", "track")]), by = "location_id"); w <- w[is.finite(w$pct_ac), ]; if (nrow(w) < 2 * MIN_HOMES) return(NULL)
    sm <- aggregate(cbind(dm, pct_ac, pct_central, n = 1) ~ us_state, w, function(v) if (length(v)) mean(v) else NA); cnt <- table(w$us_state); sm <- sm[cnt[sm$us_state] >= 5, ]
    sp <- function(a, b) if (length(a) >= 6) sprintf("%.2f (p=%.2g)", cor(a, b, method = "spearman"), suppressWarnings(cor.test(a, b, method = "spearman"))$p.value) else NA
    data.frame(estimator = e, homes = nrow(w), change_per_10_points_state_AC_share = cf(dm ~ I(pct_ac / 10), w, "I(pct_ac/10)")[1], p = cf(dm ~ I(pct_ac / 10), w, "I(pct_ac/10)")[2],
      change_per_10_points_central_AC_share = cf(dm ~ I(pct_central / 10), w, "I(pct_central/10)")[1], p_central = cf(dm ~ I(pct_central / 10), w, "I(pct_central/10)")[2],
      states_with_5_or_more_homes = nrow(sm), spearman_state_change_vs_AC_share = sp(sm$dm, sm$pct_ac), spearman_state_change_vs_central_share = sp(sm$dm, sm$pct_central),
      spearman_home_tracking_vs_state_AC_share = sp(w$track, w$pct_ac)) }))
  cat("\n4c. United States, within-home change against state air-conditioning prevalence:\n"); print(t6, row.names = FALSE)
  write.csv(merge(merge(if (is.null(t4)) t5[0, ] else t4, t5, all = TRUE), t6, all = TRUE), file.path(odir, "air_conditioning_us_prevalence.csv"), row.names = FALSE) }
cat("\nFiles in", odir, "\n"); options(op)
