# 98_sensor_floor_simulation.R
# Review question: how much does the sensor floor bias infiltration estimates, and could the floor ALONE produce an apparent rise
# in infiltration with temperature? This is a measurement-error simulation built on the sensors beside US regulatory monitors.
#   1. Response of the sensors: daily mean raw sensor reading against the daily mean regulatory concentration, separately for
#      less affected and more affected sensors (classed by count scale as in script 92). Two versions of the response are used:
#      the median reading at each concentration (no noise), and a random draw from the days observed at that concentration.
#   2. Simulation on the real homes and days of the temperature analysis. The EPA-corrected outdoor value of each home-day is
#      taken as the true outdoor concentration. True indoor = F x outdoor + S, with the SAME infiltration factor F (0.1, 0.3,
#      0.5, 0.7) on every day and in every temperature range, and an indoor-source term S of 0 or 2 ug/m3. The sensor response
#      is then applied to the indoor and outdoor values, and infiltration is re-estimated per home and temperature range with
#      the paper's estimators (raw, EPA-corrected, outdoor raw 10 or more, censored regression).
#      Output: the infiltration recovered in each range, and the APPARENT change from below 10 C to 20 C or more, which is zero
#      by construction. An apparent change close to the observed one (Europe about +0.3) would mean the floor could explain it.
#   Caveats printed with the results: the response comes from outdoor sensors in the United States and may differ indoors;
#   regulatory hourly monitors are themselves noisy at low concentrations; the EPA-corrected outdoor value is not the truth.
# Inputs : ref/paired_ag_aqs_hourly.csv.gz, data/parquet/*.parquet, ag_sites.csv, smoke_heat/home_day.csv.gz, sites/site_attributes.csv
# Outputs: data/derived/airexchange/floor_simulation_{response,recovered,change}.csv
# Needs DBI, duckdb and survival. About 10 minutes.

suppressPackageStartupMessages({ library(DBI); library(survival) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); MIN_DAYS <- 10; MIN_HOMES <- 10; FLOOR <- 1; set.seed(98)
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- 1. sensor response from the sensors beside regulatory monitors -------------------------------------------------------------------
q("CREATE TABLE pr AS SELECT CAST(location_id AS BIGINT) AS location_id, CAST(CAST(utc_time AS TIMESTAMP) AS DATE) AS date, TRY_CAST(pm25_raw AS DOUBLE) AS pm, TRY_CAST(pm03_count AS DOUBLE) AS cnt, TRY_CAST(ref_pm25 AS DOUBLE) AS ref
   FROM read_csv('%s', nullstr = 'NA', all_varchar = true, header = true, delim = ',', quote = '\"')
   WHERE TRY_CAST(pm25_raw AS DOUBLE) BETWEEN 0 AND 1000 AND TRY_CAST(ref_pm25 AS DOUBLE) BETWEEN -5 AND 500 AND NOT coalesce(TRY_CAST(dup_conflict AS BOOLEAN), false) AND CAST(location_id AS BIGINT) NOT IN (SELECT CAST(location_id AS BIGINT) FROM read_csv('%s', nullstr = 'NA') WHERE location_type = 'Outdoor' AND model_class = 'indoor')", file.path(rdir, "ref", "paired_ag_aqs_hourly.csv.gz"), file.path(rdir, "ag_sites.csv"))   # sensors registered outdoor with indoor hardware fail the site rule and are left out
sc <- g("SELECT location_id, median(cnt / pm) AS scale, count(*) AS n FROM pr WHERE pm BETWEEN 10 AND 30 AND cnt IS NOT NULL GROUP BY location_id HAVING count(*) >= 30")
cd <- g("SELECT location_id, date, avg(pm) AS raw, greatest(avg(ref), 0) AS ref, avg(CASE WHEN pm < 1 THEN 1.0 ELSE 0 END) AS hours_under_1 FROM pr GROUP BY location_id, date HAVING count(*) >= 18")
cd <- merge(cd, sc, by = "location_id"); cd$group <- ifelse(cd$scale >= 70, "less affected", "more affected")
say(format(nrow(cd), big.mark = ","), " sensor-days beside a regulatory monitor: ", paste(names(table(cd$group)), table(cd$group), collapse = ", "), " (sensors: ", paste(names(table(unique(cd[, c("location_id", "group")])$group)), table(unique(cd[, c("location_id", "group")])$group), collapse = ", "), ")")
brk <- c(0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 7.5, 10, 12.5, 15, 20, 30, 50, Inf)
resp <- lapply(split(cd, cd$group), function(z) { z$bin <- cut(z$ref, brk, right = FALSE); sp <- split(z, z$bin, drop = TRUE)
  tab <- do.call(rbind, lapply(sp, function(b) data.frame(group = b$group[1], regulatory_daily_ugm3 = b$bin[1], days = nrow(b), mid = median(b$ref), sensor_median = median(b$raw), sensor_p25 = quantile(b$raw, 0.25), sensor_p75 = quantile(b$raw, 0.75),
    pct_days_sensor_mean_under_1 = round(100 * mean(b$raw < 1)), pct_hours_under_1 = round(100 * mean(b$hours_under_1)))))
  tab <- tab[tab$days >= 15, ]; curve <- approxfun(c(0, tab$mid), c(0, cummax(tab$sensor_median)), rule = 2)                       # median response, forced non-decreasing
  top <- tail(tab, 1); slope_top <- top$sensor_median / top$mid; med <- function(c) ifelse(c > top$mid, slope_top * c, curve(c))
  pool <- lapply(sp[as.character(tab$regulatory_daily_ugm3)], function(b) b[, c("ref", "raw")]); mids <- tab$mid
  draw <- function(c) { k <- findInterval(c, brk); lab <- levels(z$bin)[pmin(k, length(levels(z$bin)))]; out <- numeric(length(c))
    for (l in unique(lab)) { i <- which(lab == l); p <- pool[[l]]; if (is.null(p)) p <- pool[[which.min(abs(mids - median(c[i])))]]; j <- sample.int(nrow(p), length(i), replace = TRUE); out[i] <- p$raw[j] * pmin(pmax(c[i] / pmax(p$ref[j], 0.25), 0.5), 2) }
    ifelse(c > top$mid, pmax(out, 0) * 0 + slope_top * c * (1 + rnorm(length(c), 0, 0.1)), pmax(out, 0)) }
  list(tab = tab, med = med, draw = draw) })
t1 <- do.call(rbind, lapply(resp, function(r) r$tab[, c("group", "regulatory_daily_ugm3", "days", "sensor_median", "sensor_p25", "sensor_p75", "pct_days_sensor_mean_under_1", "pct_hours_under_1")])); t1[4:6] <- round(t1[4:6], 2)
cat("\n1. Daily mean raw sensor reading by daily mean regulatory concentration (the response used in the simulation):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "floor_simulation_response.csv"), row.names = FALSE)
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
x$broad <- cut(x$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE); x <- x[x$broad != "10-20" & is.finite(x$in_rh) & is.finite(x$out_rh), ]
cnt <- table(x$location_id, droplevels(x$broad)); keep <- rownames(cnt)[apply(cnt >= MIN_DAYS, 1, all)]; x <- x[x$location_id %in% keep, ]; x$truth <- pmax(x$out_ref, 0)
say(format(nrow(x), big.mark = ","), " home-days in ", length(keep), " homes with ", MIN_DAYS, " or more days in both ranges (", paste(names(table(unique(x[, c("location_id", "area")])$area)), table(unique(x[, c("location_id", "area")])$area), collapse = ", "), ")")
cat("\n   Median 'true' outdoor PM2.5 (EPA-corrected) by region and range:\n"); print(aggregate(truth ~ area + broad, x, function(v) round(median(v), 1)), row.names = FALSE)

# ---- 2. simulation with a constant infiltration factor ------------------------------------------------------------------------------------
epa <- function(p, rh) { w1 <- p / 20 - 1.5; w2 <- p / 50 - 4.2
  ifelse(p < 30, 0.524 * p - 0.0862 * rh + 5.75, ifelse(p < 50, (0.786 * w1 + 0.524 * (1 - w1)) * p - 0.0862 * rh + 5.75, ifelse(p < 210, 0.786 * p - 0.0862 * rh + 5.75,
    ifelse(p < 260, (0.69 * w2 + 0.786 * (1 - w2)) * p - 0.0862 * rh * (1 - w2) + 2.966 * w2 + 5.75 * (1 - w2) + 8.84e-4 * p^2 * w2, 2.966 + 0.69 * p + 8.84e-4 * p^2)))) }
ok <- function(b) is.finite(b) & b >= -0.2 & b <= 1.5
sl <- function(y, x) { if (length(x) < MIN_DAYS) return(NA); v <- sum((x - mean(x))^2); if (v <= 0) NA else sum((x - mean(x)) * (y - mean(y))) / v }
tob <- function(y, x) { cens <- y < FLOOR; if (length(x) < MIN_DAYS || sum(!cens) < 5) return(NA); if (!any(cens)) return(sl(y, x))
  f <- tryCatch(suppressWarnings(survreg(Surv(pmax(y, FLOOR), !cens, type = "left") ~ x, dist = "gaussian")), error = function(e) NULL); if (is.null(f)) NA else unname(coef(f)[2]) }
est <- list("raw" = function(d) sl(d$yi, d$xo), "EPA-corrected" = function(d) sl(epa(d$yi, d$in_rh), epa(d$xo, d$out_rh)),
            "raw, outdoor raw 10 or more" = function(d) { d <- d[d$xo >= 10, ]; sl(d$yi, d$xo) }, "censored (Tobit)" = function(d) tob(d$yi, d$xo))
scen <- expand.grid(F_true = c(0.1, 0.3, 0.5, 0.7), S = c(0, 2), indoor = c("less affected", "more affected"), outdoor = c("less affected", "more affected"), version = c("median response", "resampled response"), stringsAsFactors = FALSE)
scen <- scen[!(scen$indoor == "less affected" & scen$outdoor == "more affected"), ]
key <- interaction(x$location_id, droplevels(x$broad), drop = TRUE)
rec <- do.call(rbind, lapply(seq_len(nrow(scen)), function(i) { s <- scen[i, ]; f <- if (s$version == "median response") "med" else "draw"
  x$yi <- resp[[s$indoor]][[f]](s$F_true * x$truth + s$S); x$xo <- resp[[s$outdoor]][[f]](x$truth)
  r <- do.call(rbind, lapply(split(x, key), function(d) data.frame(location_id = d$location_id[1], area = d$area[1], range = as.character(d$broad[1]), estimator = names(est), b = sapply(est, function(e) e(d)),
                                                                   pct_indoor_under_1 = 100 * mean(d$yi < FLOOR), row.names = NULL)))
  cbind(s, r, row.names = NULL) }))
rec <- rec[ok(rec$b), ]; say(format(nrow(rec), big.mark = ","), " simulated home-range slopes")
t2 <- aggregate(cbind(recovered = b, pct_indoor_under_1) ~ area + range + estimator + version + outdoor + indoor + S + F_true, rec, function(v) round(median(v), 3))
t2w <- reshape(t2[, setdiff(names(t2), "pct_indoor_under_1")], idvar = c("area", "range", "version", "outdoor", "indoor", "S", "F_true"), timevar = "estimator", direction = "wide"); names(t2w) <- sub("^recovered\\.", "", names(t2w))
fl <- aggregate(pct_indoor_under_1 ~ area + range + version + outdoor + indoor + S + F_true, rec[rec$estimator == "raw", ], function(v) round(median(v))); t2w <- merge(t2w, fl)
t2w <- t2w[order(t2w$version, t2w$indoor, t2w$outdoor, t2w$S, t2w$area, t2w$range, t2w$F_true), ]
cat("\n2a. Infiltration recovered (median across homes) when the true factor is the same on every day. S = indoor-source term (ug/m3):\n"); print(t2w, row.names = FALSE); write.csv(t2w, file.path(odir, "floor_simulation_recovered.csv"), row.names = FALSE)
ci <- function(v) { if (length(v) < MIN_HOMES) return(NA_character_); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
w <- merge(rec[rec$range == "below 10", ], rec[rec$range == "20 or more", ], by = c("location_id", "area", "estimator", "F_true", "S", "indoor", "outdoor", "version"), suffixes = c("_c", "_w")); w$d <- w$b_w - w$b_c
t3 <- do.call(rbind, lapply(split(w, list(w$area, w$estimator, w$F_true, w$S, w$indoor, w$outdoor, w$version), drop = TRUE), function(z) data.frame(version = z$version[1], indoor_sensor = z$indoor[1], outdoor_sensor = z$outdoor[1], S = z$S[1],
  area = z$area[1], estimator = z$estimator[1], F_true = z$F_true[1], homes = nrow(z), apparent_change_below_10_to_20_or_more = ci(z$d), mean_change = round(mean(z$d), 3))))
t3 <- t3[order(t3$version, t3$indoor_sensor, t3$outdoor_sensor, t3$S, t3$area, t3$estimator, t3$F_true), ]
cat("\n2b. APPARENT change in infiltration from below 10 C to 20 C or more, when the true change is zero:\n"); print(t3[, 1:9], row.names = FALSE); write.csv(t3, file.path(odir, "floor_simulation_change.csv"), row.names = FALSE)
big <- aggregate(mean_change ~ area + estimator + indoor_sensor, t3, function(v) sprintf("%+.3f to %+.3f", min(v), max(v)))
cat("\n2c. Range of the apparent change across all scenarios (true factor, source term, outdoor sensor, response version). The observed changes were about\n    +0.26 to +0.38 in Europe and +0.07 to +0.14 in the United States:\n"); print(big, row.names = FALSE)
eu <- t3[t3$area == "Europe", ]; us <- t3[t3$area == "United States", ]; kcols <- c("version", "indoor_sensor", "outdoor_sensor", "S", "estimator", "F_true")
dd <- merge(eu[, c(kcols, "mean_change")], us[, c(kcols, "mean_change")], by = kcols, suffixes = c("_europe", "_us")); dd$europe_minus_us <- round(dd$mean_change_europe - dd$mean_change_us, 3)
cat("\n2d. Apparent Europe minus United States difference in the change, same sensor group in both regions (observed: about +0.22 to +0.27):\n")
print(aggregate(europe_minus_us ~ estimator + indoor_sensor, dd, function(v) sprintf("%+.3f to %+.3f", min(v), max(v))), row.names = FALSE)
mix <- merge(eu[eu$indoor_sensor == "less affected", c("version", "outdoor_sensor", "S", "estimator", "F_true", "mean_change")], us[us$indoor_sensor == "more affected", c("version", "outdoor_sensor", "S", "estimator", "F_true", "mean_change")],
             by = c("version", "S", "estimator", "F_true"), suffixes = c("_europe", "_us")); mix$d <- mix$mean_change_europe - mix$mean_change_us
cat("\n    The same difference if European indoor sensors were less affected and US indoor sensors more affected:\n"); print(aggregate(d ~ estimator, mix, function(v) sprintf("%+.3f to %+.3f", min(v), max(v))), row.names = FALSE)
cat("\nCaveats: the response was measured on outdoor sensors beside US regulatory monitors and may differ indoors; hourly regulatory monitors are noisy at low\nconcentrations, which widens the resampled response; the EPA-corrected outdoor value is used as the true outdoor concentration.\n")
cat("\nFiles in", odir, "\n"); options(op)
