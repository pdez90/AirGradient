# 104_published_estimators_simulation.R
# Review question: is the bias from the sensor floor specific to this paper's estimator, or would the estimators used in published
# studies of crowdsourced sensors show it too? And do outputs based on particle counts avoid it?
# This extends the measurement-error simulation of script 98 to the estimator families used in the literature, at DAILY resolution:
#   RCS slope             - "random component superposition": regression of indoor on outdoor, slope = infiltration factor
#                           (Ott et al. 2000; used by Bi et al. 2021 and, in modified form, by Lunderberg et al. 2023)
#   RCS, no negative intercept - the same, refitted through the origin when the intercept (indoor sources) comes out negative
#   ratio of means        - mean indoor / mean outdoor (the indoor/outdoor ratio; an upper bound when indoor sources exist)
#   median daily ratio    - median of the daily indoor/outdoor ratios
#   EPA-corrected RCS     - RCS slope after the US-wide EPA correction (this paper's primary estimator)
#   count-based RCS       - RCS slope on the particle-count output scaled to mass (an analogue of count-based calibrations
#                           such as ALT-CF3, Wallace 2022, which Lunderberg et al. 2023 applied; it does not assign zero)
#   count-based ratio     - ratio of means on the same count-based output
# It is NOT a reproduction of any published pipeline: published studies work at 10-minute resolution and remove indoor emission
# peaks first, and the count-based output here is the monitor's count of particles of 0.3 um or more, not the six size bins.
# Simulation, as script 98: real homes and days; EPA-corrected outdoor value = true outdoor concentration; true indoor =
# F x outdoor + S with the SAME F on every day; the measured sensor response (mass and count, less and more affected sensors,
# beside US regulatory monitors) is applied indoors and outdoors; each estimator is applied per home and period.
#   2. Does each estimator recover the known factor, in winter (Dec-Feb) and summer (Jun-Aug)?
#   3. Apparent summer-minus-winter change and apparent change from below 10 C to 20 C or more, when the true change is zero.
#   4. Dependence on outdoor concentration: recovered / true factor in homes grouped by their median outdoor PM2.5.
#   5. Summary: range of the apparent change by estimator and region; mass-based against count-based outputs.
# Inputs : ref/paired_ag_aqs_hourly.csv.gz, data/parquet/*.parquet, ag_sites.csv, smoke_heat/home_day.csv.gz, sites/site_attributes.csv
# Outputs: data/derived/airexchange/estimator_simulation_{response,recovered,change,by_outdoor_level,summary}.csv
# Needs DBI and duckdb. About 15 minutes.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); MIN_DAYS <- 10; MIN_HOMES <- 10; FLOOR <- 1; set.seed(104)
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- 1. sensor response from the sensors beside regulatory monitors -------------------------------------------------------------------
q("CREATE TABLE pr AS SELECT CAST(location_id AS BIGINT) AS location_id, CAST(CAST(utc_time AS TIMESTAMP) AS DATE) AS date, TRY_CAST(pm25_raw AS DOUBLE) AS pm, TRY_CAST(pm03_count AS DOUBLE) AS cnt, TRY_CAST(ref_pm25 AS DOUBLE) AS ref
   FROM read_csv('%s', nullstr = 'NA', all_varchar = true, header = true, delim = ',', quote = '\"')
   WHERE TRY_CAST(pm25_raw AS DOUBLE) BETWEEN 0 AND 1000 AND TRY_CAST(ref_pm25 AS DOUBLE) BETWEEN -5 AND 500 AND NOT coalesce(TRY_CAST(dup_conflict AS BOOLEAN), false) AND CAST(location_id AS BIGINT) NOT IN (SELECT CAST(location_id AS BIGINT) FROM read_csv('%s', nullstr = 'NA') WHERE location_type = 'Outdoor' AND model_class = 'indoor')", file.path(rdir, "ref", "paired_ag_aqs_hourly.csv.gz"), file.path(rdir, "ag_sites.csv"))   # sensors registered outdoor with indoor hardware fail the site rule and are left out
sc <- g("SELECT location_id, median(cnt / pm) AS scale, count(*) AS n FROM pr WHERE pm BETWEEN 10 AND 30 AND cnt IS NOT NULL GROUP BY location_id HAVING count(*) >= 30")
cd <- g("SELECT location_id, date, avg(pm) AS raw, avg(cnt) / 100 AS cnt, greatest(avg(ref), 0) AS ref FROM pr GROUP BY location_id, date HAVING count(*) >= 18 AND count(cnt) >= 18")
cd <- merge(cd, sc, by = "location_id"); cd$group <- ifelse(cd$scale >= 70, "less affected", "more affected")
say(format(nrow(cd), big.mark = ","), " sensor-days beside a regulatory monitor: ", paste(names(table(cd$group)), table(cd$group), collapse = ", "), " (sensors: ", paste(names(table(unique(cd[, c("location_id", "group")])$group)), table(unique(cd[, c("location_id", "group")])$group), collapse = ", "), ")")
brk <- c(0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 7.5, 10, 12.5, 15, 20, 30, 50, Inf)
# response of one output (v = "raw" mass or "cnt" particle count) to the regulatory concentration: median curve and resampled days
mk <- function(z, v) { z$val <- z[[v]]; z$bin <- cut(z$ref, brk, right = FALSE); sp <- split(z, z$bin, drop = TRUE)
  tab <- do.call(rbind, lapply(sp, function(b) data.frame(group = b$group[1], output = v, regulatory_daily_ugm3 = b$bin[1], days = nrow(b), mid = median(b$ref), sensor_median = median(b$val), sensor_p25 = quantile(b$val, 0.25), sensor_p75 = quantile(b$val, 0.75),
    pct_days_mass_under_1 = round(100 * mean(b$raw < 1)))))
  tab <- tab[tab$days >= 15, ]; curve <- approxfun(c(0, tab$mid), c(0, cummax(tab$sensor_median)), rule = 2)                       # median response, forced non-decreasing
  top <- tail(tab, 1); slope_top <- top$sensor_median / top$mid; med <- function(c) ifelse(c > top$mid, slope_top * c, curve(c))
  pool <- lapply(sp[as.character(tab$regulatory_daily_ugm3)], function(b) b[, c("ref", "val")]); mids <- tab$mid
  draw <- function(c) { k <- findInterval(c, brk); lab <- levels(z$bin)[pmin(pmax(k, 1), length(levels(z$bin)))]; out <- numeric(length(c))
    for (l in unique(lab)) { i <- which(lab == l); p <- pool[[l]]; if (is.null(p)) p <- pool[[which.min(abs(mids - median(c[i])))]]; j <- sample.int(nrow(p), length(i), replace = TRUE); out[i] <- p$val[j] * pmin(pmax(c[i] / pmax(p$ref[j], 0.25), 0.5), 2) }
    ifelse(c > top$mid, slope_top * c * (1 + rnorm(length(c), 0, 0.1)), pmax(out, 0)) }
  list(tab = tab, med = med, draw = draw, top = slope_top) }
resp <- lapply(split(cd, cd$group), function(z) list(raw = mk(z, "raw"), cnt = mk(z, "cnt")))
t1 <- do.call(rbind, lapply(resp, function(r) rbind(r$raw$tab, r$cnt$tab)[, c("group", "output", "regulatory_daily_ugm3", "days", "sensor_median", "sensor_p25", "sensor_p75", "pct_days_mass_under_1")])); t1[5:7] <- round(t1[5:7], 2)
cat("\n1. Daily mean sensor output by daily mean regulatory concentration. raw = mass output (ug/m3), cnt = particles of 0.3 um or more per 0.1 L / 100:\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "estimator_simulation_response.csv"), row.names = FALSE)
if (length(resp) < 2) stop("Both sensor groups are needed beside regulatory monitors; only found: ", paste(names(resp), collapse = ", "))

# ---- daily raw, count and humidity readings, indoor and outdoor reference (as script 89) ----------------------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt, avg(rh_raw) AS rh
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time)
   SELECT h.location_id, s.location_type, h.utc_time, CAST(h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS DATE) AS date,
     CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm_raw, CASE WHEN cnt >= 0 AND pm BETWEEN 0 AND 1000 THEN cnt END AS cnt,
     CASE WHEN rh BETWEEN 0 AND 100 THEN rh END AS rh
   FROM h JOIN sites s USING (location_id)", pq)
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_raw) AS out_raw, median(h.cnt) AS out_n, median(h.rh) AS out_rh FROM refs r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
dr <- g("SELECT i.location_id, CAST(i.date AS VARCHAR) AS date, avg(i.pm_raw) AS in_raw, avg(o.out_raw) AS out_raw, avg(i.cnt) / 100 AS in_n, avg(o.out_n) / 100 AS out_n,
           avg(i.rh) AS in_rh, avg(o.out_rh) AS out_rh
         FROM hourly i JOIN oh o USING (location_id, utc_time)
         WHERE i.location_type = 'Indoor' AND i.pm_raw IS NOT NULL AND o.out_raw IS NOT NULL AND i.cnt IS NOT NULL AND o.out_n IS NOT NULL
         GROUP BY i.location_id, i.date HAVING count(*) >= 18")
ll <- g("SELECT location_id, lat, lon FROM sites WHERE location_type = 'Indoor'")
say(format(nrow(dr), big.mark = ","), " home-days with raw, count and humidity readings")

x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "class", "in_pm", "out_ref")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref), ]; x$date <- as.character(x$date)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA)); x <- x[!is.na(x$area), ]
x <- merge(merge(x, dr, by = c("location_id", "date")), ll, by = "location_id")
x <- x[is.finite(x$in_rh) & is.finite(x$out_rh), ]; x$truth <- pmax(x$out_ref, 0); x$mo <- as.integer(substr(x$date, 6, 7))
x$season <- ifelse(x$mo %in% c(12, 1, 2), "winter", ifelse(x$mo %in% 6:8, "summer", NA)); x$broad <- as.character(cut(x$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE))
say(format(nrow(x), big.mark = ","), " home-days in ", length(unique(x$location_id)), " homes (", paste(names(table(unique(x[, c("location_id", "area")])$area)), table(unique(x[, c("location_id", "area")])$area), collapse = ", "), ")")
cat("\n   Median 'true' outdoor PM2.5 (EPA-corrected) by region and season:\n"); print(aggregate(truth ~ area + season, x, function(v) round(median(v), 1)), row.names = FALSE)

# ---- 2. estimators ------------------------------------------------------------------------------------------------------------------------
epa <- function(p, rh) { w1 <- p / 20 - 1.5; w2 <- p / 50 - 4.2
  ifelse(p < 30, 0.524 * p - 0.0862 * rh + 5.75, ifelse(p < 50, (0.786 * w1 + 0.524 * (1 - w1)) * p - 0.0862 * rh + 5.75, ifelse(p < 210, 0.786 * p - 0.0862 * rh + 5.75,
    ifelse(p < 260, (0.69 * w2 + 0.786 * (1 - w2)) * p - 0.0862 * rh * (1 - w2) + 2.966 * w2 + 5.75 * (1 - w2) + 8.84e-4 * p^2 * w2, 2.966 + 0.69 * p + 8.84e-4 * p^2)))) }
ok <- function(b) is.finite(b) & b >= -0.2 & b <= 1.5
sl <- function(y, x) { if (length(x) < MIN_DAYS) return(NA); v <- sum((x - mean(x))^2); if (v <= 0) NA else sum((x - mean(x)) * (y - mean(y))) / v }
sl0 <- function(y, x) { b <- sl(y, x); if (is.na(b)) return(NA); if (mean(y) - b * mean(x) < 0) sum(x * y) / sum(x^2) else b }            # through the origin when the intercept is negative
rom <- function(y, x) if (length(x) < MIN_DAYS || mean(x) <= 0) NA else mean(y) / mean(x)
mdr <- function(y, x) { k <- x > 0; if (sum(k) < MIN_DAYS) NA else median(y[k] / x[k]) }
est <- list("RCS slope" = function(d) sl(d$yi, d$xo), "RCS, no negative intercept" = function(d) sl0(d$yi, d$xo), "ratio of means" = function(d) rom(d$yi, d$xo), "median daily ratio" = function(d) mdr(d$yi, d$xo),
            "EPA-corrected RCS" = function(d) sl(epa(d$yi, d$in_rh), epa(d$xo, d$out_rh)), "count-based RCS" = function(d) sl(d$ni, d$no), "count-based ratio" = function(d) rom(d$ni, d$no))
MASS_EST <- names(est)[1:5]
scen <- expand.grid(F_true = c(0.15, 0.25, 0.4, 0.6), S = c(0, 2), indoor = c("less affected", "more affected"), outdoor = c("less affected", "more affected"), version = c("median response", "resampled response"), stringsAsFactors = FALSE)
scen <- scen[!(scen$indoor == "less affected" & scen$outdoor == "more affected"), ]
tert <- tapply(x$truth, x$location_id, median)
simulate <- function(z, period) { z <- z[!is.na(z[[period]]), ]; key <- interaction(z$location_id, z[[period]], drop = TRUE)
  do.call(rbind, lapply(seq_len(nrow(scen)), function(i) { s <- scen[i, ]; f <- if (s$version == "median response") "med" else "draw"; ti <- s$F_true * z$truth + s$S
    z$yi <- resp[[s$indoor]]$raw[[f]](ti); z$xo <- resp[[s$outdoor]]$raw[[f]](z$truth)
    z$ni <- resp[[s$indoor]]$cnt[[f]](ti) / resp[[s$indoor]]$cnt$top; z$no <- resp[[s$outdoor]]$cnt[[f]](z$truth) / resp[[s$outdoor]]$cnt$top                 # counts scaled to mass with each group's own factor
    r <- do.call(rbind, lapply(split(z, key), function(d) data.frame(location_id = d$location_id[1], area = d$area[1], period = d[[period]][1], estimator = names(est), b = sapply(est, function(e) e(d)),
                                                                     pct_indoor_under_1 = 100 * mean(d$yi < FLOOR), row.names = NULL)))
    cbind(s, r, row.names = NULL) })) }
ci <- function(v) { if (length(v) < MIN_HOMES || sd(v) == 0) return(NA_character_); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
keep_both <- function(z, period, lev) { z <- z[z[[period]] %in% lev, ]; cnt <- table(z$location_id, z[[period]]); z[z$location_id %in% rownames(cnt)[apply(cnt >= MIN_DAYS, 1, all)], ] }
change <- function(rec, lo, hi, label) { w <- merge(rec[rec$period == lo, ], rec[rec$period == hi, ], by = c("location_id", "area", "estimator", "F_true", "S", "indoor", "outdoor", "version"), suffixes = c("_lo", "_hi")); w$d <- w$b_hi - w$b_lo
  t <- do.call(rbind, lapply(split(w, list(w$area, w$estimator, w$F_true, w$S, w$indoor, w$outdoor, w$version), drop = TRUE), function(q) data.frame(contrast = label, version = q$version[1], indoor_sensor = q$indoor[1], outdoor_sensor = q$outdoor[1], S = q$S[1],
    area = q$area[1], estimator = q$estimator[1], F_true = q$F_true[1], homes = nrow(q), apparent_change = ci(q$d), mean_change = round(mean(q$d), 3)))); rownames(t) <- NULL; t }

xs <- keep_both(x, "season", c("winter", "summer")); say("season comparison: ", length(unique(xs$location_id)), " homes with ", MIN_DAYS, " or more days in winter and in summer")
rs <- simulate(xs, "season"); rs <- rs[ok(rs$b), ]; say(format(nrow(rs), big.mark = ","), " simulated home-season estimates")
xt <- keep_both(x, "broad", c("below 10", "20 or more")); rt <- simulate(xt, "broad"); rt <- rt[ok(rt$b), ]; say(format(nrow(rt), big.mark = ","), " simulated home-range estimates")

t2 <- aggregate(b ~ area + period + estimator + version + outdoor + indoor + S + F_true, rs, function(v) round(median(v), 3))
t2w <- reshape(t2, idvar = c("area", "period", "version", "outdoor", "indoor", "S", "F_true"), timevar = "estimator", direction = "wide"); names(t2w) <- sub("^b\\.", "", names(t2w))
fl <- aggregate(pct_indoor_under_1 ~ area + period + version + outdoor + indoor + S + F_true, rs[rs$estimator == "RCS slope", ], function(v) round(median(v))); t2w <- merge(t2w, fl)
t2w <- t2w[order(t2w$version, t2w$indoor, t2w$outdoor, t2w$S, t2w$area, t2w$period, t2w$F_true), ]
cat("\n2. Infiltration factor recovered by each estimator (median across homes) when the true factor is the same on every day. S = indoor-source term (ug/m3).\n   Ratios include indoor sources by design, so they exceed F when S = 2; the question for them is whether they CHANGE with season:\n"); print(t2w, row.names = FALSE)
write.csv(t2w, file.path(odir, "estimator_simulation_recovered.csv"), row.names = FALSE)

t3 <- rbind(change(rs, "winter", "summer", "summer minus winter"), change(rt, "below 10", "20 or more", "20 C or more minus below 10 C")); t3 <- t3[order(t3$contrast, t3$version, t3$indoor_sensor, t3$outdoor_sensor, t3$S, t3$area, t3$estimator, t3$F_true), ]
cat("\n3. APPARENT change when the true change is zero:\n"); print(t3[, 1:10], row.names = FALSE); write.csv(t3, file.path(odir, "estimator_simulation_change.csv"), row.names = FALSE)

rs$outdoor_level <- cut(tert[as.character(rs$location_id)], c(-Inf, 5, 8, Inf), c("median outdoor PM2.5 under 5", "5 to 8", "8 or more")); rs$ratio <- rs$b / rs$F_true
t4 <- aggregate(ratio ~ outdoor_level + estimator + indoor + area, rs[rs$S == 0 & rs$version == "resampled response" & rs$indoor == rs$outdoor, ], function(v) if (length(v) < MIN_HOMES) NA else round(median(v), 2))
t4w <- reshape(t4, idvar = c("area", "indoor", "outdoor_level"), timevar = "estimator", direction = "wide"); names(t4w) <- sub("^ratio\\.", "", names(t4w)); t4w <- t4w[order(t4w$area, t4w$indoor, t4w$outdoor_level), ]
cat("\n4. Recovered / true factor by the home's median outdoor PM2.5 (no indoor sources, same sensor group indoors and outdoors, resampled response, all true factors and both seasons pooled).\n   1 = recovered exactly:\n"); print(t4w, row.names = FALSE)
write.csv(t4w, file.path(odir, "estimator_simulation_by_outdoor_level.csv"), row.names = FALSE)

t3$output <- ifelse(t3$estimator %in% MASS_EST, "mass output", "count-based output")
t5 <- aggregate(mean_change ~ contrast + area + estimator + indoor_sensor + S, t3, function(v) sprintf("%+.3f to %+.3f", min(v), max(v))); names(t5)[6] <- "apparent_change_range"
t5m <- aggregate(abs(mean_change) ~ contrast + area + output + indoor_sensor + S, t3, function(v) round(c(median = median(v), max = max(v)), 3)); t5m <- do.call(data.frame, t5m); names(t5m)[6:7] <- c("median_abs_apparent_change", "largest_abs_apparent_change")
cat("\n5a. Range of the apparent change across scenarios (true factor, outdoor sensor, response version), by estimator and indoor-source term S.\n    With S = 2 the ratio estimators change with season because indoor sources weigh more when outdoor air is cleaner; that is not a sensor effect:\n"); print(t5[order(t5$contrast, t5$area, t5$indoor_sensor, t5$S, t5$estimator), ], row.names = FALSE)
cat("\n5b. Mass-based against count-based outputs: size of the apparent change (absolute value) across scenarios and estimators:\n"); print(t5m[order(t5m$contrast, t5m$area, t5m$indoor_sensor, t5m$S, t5m$output), ], row.names = FALSE)
write.csv(merge(t5, t5m[t5m$output == "mass output", c("contrast", "area", "indoor_sensor", "S", "median_abs_apparent_change")], all.x = TRUE), file.path(odir, "estimator_simulation_summary.csv"), row.names = FALSE)
cat("\nCaveats: daily resolution, so published pipelines that remove indoor emission peaks at 10-minute resolution are not reproduced; the count-based output is the\ncount of particles of 0.3 um or more scaled to mass, not a published calibration; the response was measured on outdoor sensors beside US regulatory monitors;\nthe EPA-corrected outdoor value is used as the true outdoor concentration.\n")
cat("\nFiles in", odir, "\n"); options(op)
