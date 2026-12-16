# 83_sensor_floor_diagnostics.R
# Scripts 80 and 82 found that raw indoor PM2.5 is under 1 ug/m3 on most North American nights. Is that the instrument
# or genuinely clean air? Four checks that characterize the sensors without any infiltration model:
#   1. Outdoor AirGradient sensors next to US regulatory monitors (pairs from script 05): how often the sensor reads 0 or
#      under 1 at each reference concentration, and whether that depends on calendar year, install year, model,
#      humidity and temperature. A sensor that reads under 1 when the reference says 3-10 is at its floor, not in clean air.
#   2. Indoor sensors: share of hours at 0 and under 1 by model, install year and calendar year; abrupt month-to-month
#      jumps into persistent zeros in individual sensors, and whether those jumps fall in the same months across the
#      network (which would point to firmware or a server-side change, not the air).
#   3. Particle counts (PM0.3 count) during zero hours: the counting channel keeps changing below the mass floor. A
#      count-based PM2.5 is calibrated on the outdoor-reference pairs (straight line: reference ~ count + humidity, hours
#      with reference up to 30) and its error at low concentrations is compared with the raw mass reading. It is not
#      clipped at zero, so it has no floor.
#   4. Night-time infiltration recomputed (as script 82) from the PM0.3 counts indoors and outdoors: the number
#      infiltration of particles of 0.3 um and larger, which has no floor at 1 ug/m3. A straight-line calibration of
#      counts to mass would not change the slope, so counts are used directly. Level by season, cold-to-warm change,
#      Europe minus North America; next to the raw-mass version of script 82 for the same homes and nights.
#   Each PMS sensor reports one mass value per hour in this export, so duplicate channels cannot be compared here
#   (indoor models have a single PMS sensor in any case).
# Inputs : ref/paired_ag_aqs_hourly.csv.gz (05), data/parquet/*.parquet, ag_sites.csv
# Outputs: data/derived/airexchange/floor_{reference,reference_factors,reference_model,indoor_factors,indoor_steps,counts,count_infiltration}.csv
# Needs DBI and duckdb. Runs in about 10-20 minutes.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); FLOOR <- 1; MIN_NIGHTS <- 20; STEP <- 0.5
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
pct <- function(x) round(100 * mean(x, na.rm = TRUE), 1)
q("CREATE TABLE sites AS SELECT location_id, location_type, model, model_class, lat, lon, year(CAST(first_utc AS TIMESTAMP)) AS install_year,
     CASE WHEN lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50 THEN 'North America' WHEN lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45 THEN 'Europe' ELSE 'other' END AS region
   FROM read_csv('%s', nullstr = 'NA')", file.path(rdir, "ag_sites.csv"))

# ---- 1. outdoor sensors against regulatory monitors ----------------------------------------------------------------------------
q("CREATE TABLE pr AS SELECT p.location_id, p.utc_time, year(p.utc_time) AS yr, p.pm25_raw AS raw, p.pm03_count AS cnt, p.rh_raw AS rh, p.temp_raw AS temp, p.ref_pm25 AS ref,
     s.model, s.install_year
   FROM read_csv('%s', quote = '\"', sample_size = -1) p LEFT JOIN sites s USING (location_id)
   WHERE p.pm25_raw BETWEEN 0 AND 1000 AND p.ref_pm25 BETWEEN 0 AND 500 AND NOT coalesce(TRY_CAST(p.dup_conflict AS BOOLEAN), false) AND CAST(p.location_id AS BIGINT) NOT IN (SELECT CAST(location_id AS BIGINT) FROM read_csv('%s', nullstr = 'NA') WHERE location_type = 'Outdoor' AND model_class = 'indoor')", file.path(rdir, "ref", "paired_ag_aqs_hourly.csv.gz"), file.path(rdir, "ag_sites.csv"))   # sensors registered outdoor with indoor hardware fail the site rule and are left out
pr <- g("SELECT * FROM pr"); say(format(nrow(pr), big.mark = ","), " outdoor sensor-hours next to a regulatory monitor, ", length(unique(pr$location_id)), " sensors")
pr$refbin <- cut(pr$ref, c(-Inf, 1, 2, 3, 5, 7.5, 10, 15, 25, Inf), c("under 1", "1-2", "2-3", "3-5", "5-7.5", "7.5-10", "10-15", "15-25", "25 or more"), right = FALSE)
t1 <- do.call(rbind, lapply(split(pr, pr$refbin, drop = TRUE), function(z) data.frame(reference_ugm3 = z$refbin[1], hours = nrow(z), sensors = length(unique(z$location_id)), pct_raw_exactly_0 = pct(z$raw == 0), pct_raw_under_1 = pct(z$raw < FLOOR),
  raw_median = round(median(z$raw), 2), raw_p25 = round(quantile(z$raw, 0.25), 2), raw_p75 = round(quantile(z$raw, 0.75), 2), pm03_count_median = round(median(z$cnt, na.rm = TRUE)), row.names = NULL)))
cat("\n1. Outdoor AirGradient raw PM2.5 by the co-located regulatory concentration (US):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "floor_reference.csv"), row.names = FALSE)

m <- pr[pr$ref >= 3 & pr$ref < 10, ]
m$rh_band <- cut(m$rh, c(-Inf, 40, 60, 80, Inf), c("RH under 40", "RH 40-60", "RH 60-80", "RH 80 or more"), right = FALSE)
m$t_band <- cut(m$temp, c(-Inf, 10, 20, 30, Inf), c("under 10 C", "10-20 C", "20-30 C", "30 C or more"), right = FALSE)
fac <- list("calendar year" = as.character(m$yr), "install year" = as.character(m$install_year), "model" = ifelse(is.na(m$model), "unknown", m$model), "humidity" = as.character(m$rh_band), "temperature" = as.character(m$t_band))
t1b <- do.call(rbind, lapply(names(fac), function(f) { v <- fac[[f]]; do.call(rbind, lapply(sort(unique(v[!is.na(v)])), function(l) { z <- m[v %in% l, ]; if (nrow(z) < 200) return(NULL)
  data.frame(factor = f, level = l, hours = nrow(z), sensors = length(unique(z$location_id)), pct_raw_under_1 = pct(z$raw < FLOOR), pct_raw_exactly_0 = pct(z$raw == 0), raw_median = round(median(z$raw), 2), ref_median = round(median(z$ref), 2)) })) }))
cat("\n   Reference 3-10 ug/m3 only: share of hours the sensor reads under 1, by factor:\n"); print(t1b, row.names = FALSE); write.csv(t1b, file.path(odir, "floor_reference_factors.csv"), row.names = FALSE)

ps <- aggregate(cbind(under = raw < FLOOR) ~ location_id, data = m, FUN = mean); nh <- table(m$location_id); ps <- ps[ps$location_id %in% names(nh)[nh >= 100], ]
cat("   per sensor (100+ hours at reference 3-10):", nrow(ps), "sensors; median share under 1:", round(100 * median(ps$under)), "%; sensors under 1 on more than half of those hours:", sum(ps$under > 0.5),
    "; on fewer than 5%:", sum(ps$under < 0.05), "\n")
mm <- m[!is.na(m$rh_band) & !is.na(m$t_band) & !is.na(m$install_year), ]
fit <- tryCatch(glm(I(raw < FLOOR) ~ log(ref) + factor(yr) + factor(install_year) + rh_band + t_band, family = binomial, data = mm), error = function(e) NULL)
if (!is.null(fit)) { k <- summary(fit)$coefficients; t1c <- data.frame(term = rownames(k), odds_ratio = round(exp(k[, 1]), 2), row.names = NULL)[-1, ]
  cat("\n   Odds of reading under 1 at reference 3-10 (logistic, all factors together; standard errors not clustered, so only sizes are shown):\n"); print(t1c, row.names = FALSE); write.csv(t1c, file.path(odir, "floor_reference_model.csv"), row.names = FALSE) }
say("part 1 done")

# ---- 2. indoor sensors: who is at the floor, and do sensors jump into it? --------------------------------------------------------
sm <- g("SELECT p.location_id, p.sensor_id, s.region, s.model, s.install_year, date_trunc('month', p.utc_time) AS month, count(*) AS hours,
          avg(CASE WHEN p.pm25_raw = 0 THEN 1.0 ELSE 0.0 END) AS share_0, avg(CASE WHEN p.pm25_raw < %g THEN 1.0 ELSE 0.0 END) AS share_under_1,
          median(p.pm03_count) AS cnt_median, avg(p.rh_raw) AS rh, avg(p.temp_raw) AS temp
        FROM read_parquet('%s') p JOIN sites s USING (location_id)
        WHERE p.location_type = 'Indoor' AND s.location_type = 'Indoor' AND s.region IN ('North America', 'Europe') AND p.utc_time >= TIMESTAMP '2022-01-01' AND p.pm25_raw BETWEEN 0 AND 1000
        GROUP BY ALL HAVING count(*) >= 200", FLOOR, pq)
sm$month <- as.Date(sm$month); sm$yr <- format(sm$month, "%Y"); say(nrow(sm), " indoor sensor-months")
wm <- function(z, v) round(100 * sum(z[[v]] * z$hours) / sum(z$hours), 1)
f2 <- list("calendar year" = sm$yr, "install year" = as.character(sm$install_year), "model" = ifelse(is.na(sm$model), "unknown", sm$model),
           "indoor humidity" = as.character(cut(sm$rh, c(-Inf, 40, 60, Inf), c("RH under 40", "RH 40-60", "RH 60 or more"), right = FALSE)))
t2 <- do.call(rbind, lapply(names(f2), function(f) do.call(rbind, lapply(split(sm, list(sm$region, f2[[f]]), drop = TRUE), function(z) { if (length(unique(z$location_id)) < 10) return(NULL)
  data.frame(region = z$region[1], factor = f, level = f2[[f]][match(rownames(z)[1], rownames(sm))], homes = length(unique(z$location_id)), sensor_months = nrow(z), pct_hours_exactly_0 = wm(z, "share_0"), pct_hours_under_1 = wm(z, "share_under_1")) }))))
t2 <- t2[order(t2$factor, t2$region, t2$level), ]; cat("\n2. Indoor sensors: share of hours at the floor, by factor:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "floor_indoor_factors.csv"), row.names = FALSE)

st <- do.call(rbind, lapply(split(sm, sm$sensor_id), function(z) { z <- z[order(z$month), ]; n <- nrow(z); if (n < 9) return(NULL); s <- z$share_0
  d <- sapply(4:(n - 2), function(i) mean(s[i:(i + 2)]) - mean(s[(i - 3):(i - 1)])); i <- which.max(abs(d))
  data.frame(sensor_id = z$sensor_id[1], location_id = z$location_id[1], region = z$region[1], months = n, step = d[i], step_month = z$month[i + 3], share_0_first3 = mean(s[1:3]), share_0_last3 = mean(s[(n - 2):n])) }))
up <- st[st$step >= STEP, ]; dn <- st[st$step <= -STEP, ]
cat("\n   Sensors with 9+ months:", nrow(st), "; abrupt rise in the share of zero hours (", STEP * 100, "+ points within 3 months):", nrow(up), "; abrupt fall:", nrow(dn), "\n")
if (nrow(up)) { tm <- sort(table(format(up$step_month, "%Y-%m")), decreasing = TRUE); cat("   months with the most abrupt rises:", paste(names(tm)[1:min(8, length(tm))], tm[1:min(8, length(tm))], collapse = "; "), "\n") }
cat("   share of zero hours, first 3 vs last 3 months of each sensor (median): ", round(100 * median(st$share_0_first3)), "% -> ", round(100 * median(st$share_0_last3)), "%\n", sep = "")
write.csv(st, file.path(odir, "floor_indoor_steps.csv"), row.names = FALSE)
sw <- sm[sm$location_id %in% names(which(tapply(sm$sensor_id, sm$location_id, function(v) length(unique(v))) > 1)), ]
if (nrow(sw)) { cat("   homes whose sensor was replaced:", length(unique(sw$location_id)), "; share of zero hours by sensor within those homes:\n")
  print(aggregate(cbind(share_0 = round(100 * share_0)) ~ location_id + sensor_id, data = sw, FUN = median), row.names = FALSE) } else cat("   no home had its sensor replaced\n")
say("part 2 done")

# ---- 3. particle counts below the mass floor; count-based PM2.5 -----------------------------------------------------------------
tc <- g("SELECT s.region, CASE WHEN p.pm25_raw = 0 THEN '0' WHEN p.pm25_raw < 1 THEN 'over 0, under 1' WHEN p.pm25_raw < 3 THEN '1-3' WHEN p.pm25_raw < 10 THEN '3-10' ELSE '10 or more' END AS raw_pm25,
          count(*) AS hours, quantile_cont(p.pm03_count, 0.1) AS cnt_p10, median(p.pm03_count) AS cnt_median, quantile_cont(p.pm03_count, 0.9) AS cnt_p90
        FROM read_parquet('%s') p JOIN sites s USING (location_id)
        WHERE p.location_type = 'Indoor' AND s.location_type = 'Indoor' AND s.region IN ('North America', 'Europe') AND p.utc_time >= TIMESTAMP '2022-01-01' AND p.pm25_raw BETWEEN 0 AND 1000 AND p.pm03_count >= 0
        GROUP BY ALL ORDER BY 1, 2", pq)
cal <- pr[is.finite(pr$cnt) & pr$cnt >= 0 & is.finite(pr$rh) & pr$ref <= 30, ]
cf <- lm(ref ~ cnt + rh, data = cal); b <- coef(cf); cnt_pm <- function(cnt, rh) b[1] + b[2] * cnt + b[3] * rh
cal$cpm <- cnt_pm(cal$cnt, cal$rh); low <- cal[cal$ref < 5, ]
rmse <- function(e) round(sqrt(mean(e^2)), 2)
cat("\n3. PM0.3 counts by raw indoor PM2.5 (counts keep varying below the mass floor):\n"); print(tc, row.names = FALSE)
zc <- t1$pm03_count_median[t1$reference_ugm3 == "2-3"]
cat("   outdoor median count at reference 2-3 ug/m3:", zc, "\n")
cat("   count-based PM2.5 =", sprintf("%.3f + %.5f x count + %.4f x RH", b[1], b[2], b[3]), "; fitted on", nrow(cal), "outdoor hours with reference up to 30; R2 =", round(summary(cf)$r.squared, 2), "(raw mass against reference, same hours:", round(cor(cal$raw, cal$ref)^2, 2), ")\n")
cat("   at reference under 5 ug/m3 (", nrow(low), " hours): RMSE raw mass ", rmse(low$raw - low$ref), ", count-based ", rmse(low$cpm - low$ref), "; share under 1: raw ", pct(low$raw < 1), "%, count-based ", pct(low$cpm < 1), "%, reference ", pct(low$ref < 1), "%\n", sep = "")
write.csv(tc, file.path(odir, "floor_counts.csv"), row.names = FALSE)
say("part 3 done")

# ---- 4. night-time infiltration from count-based PM2.5 (as script 82) ------------------------------------------------------------
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt, avg(rh_raw) AS rh
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites WHERE region <> 'other') GROUP BY location_id, utc_time),
   h2 AS (SELECT h.location_id, s.location_type, s.model_class, h.utc_time, h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
            CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm, cnt, rh FROM h JOIN sites s USING (location_id)
          WHERE (s.location_type = 'Indoor' AND s.model_class <> 'outdoor') OR (s.location_type = 'Outdoor' AND s.model_class <> 'indoor'))
   SELECT location_id, location_type, utc_time, CAST(lt AS DATE) AS date, hour(lt) AS hr, pm AS pm_raw,
     CASE WHEN pm IS NOT NULL AND cnt >= 0 AND rh BETWEEN 0 AND 100 THEN %f + %f * cnt + %f * rh END AS pm_cnt, CASE WHEN pm IS NOT NULL AND cnt >= 0 THEN cnt END AS cnt
   FROM h2", pq, b[1], b[2], b[3])
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND i.region <> 'other' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_raw) AS out_raw, median(h.pm_cnt) AS out_cnt, median(h.cnt) AS out_n FROM refs r JOIN hourly h ON h.location_id = r.out_id WHERE h.location_type = 'Outdoor' GROUP BY r.in_id, h.utc_time")
n <- g("SELECT i.location_id, s.region, i.date, CASE WHEN month(i.date) IN (11, 12, 1, 2, 3) THEN 'cold' WHEN month(i.date) BETWEEN 5 AND 9 THEN 'warm' END AS season,
          avg(i.pm_raw) AS in_raw, avg(o.out_raw) AS out_raw, avg(i.pm_cnt) AS in_cnt, avg(o.out_cnt) AS out_cnt, avg(i.cnt) / 100 AS in_n, avg(o.out_n) / 100 AS out_n
        FROM hourly i JOIN oh o USING (location_id, utc_time) JOIN sites s USING (location_id)
        WHERE i.location_type = 'Indoor' AND i.hr BETWEEN 0 AND 5 AND i.pm_raw IS NOT NULL AND i.pm_cnt IS NOT NULL AND o.out_raw IS NOT NULL AND o.out_cnt IS NOT NULL AND o.out_n IS NOT NULL
        GROUP BY i.location_id, s.region, i.date HAVING count(*) >= 4")
n <- n[!is.na(n$season), ]; say(format(nrow(n), big.mark = ","), " home-nights with count-based PM2.5 in ", length(unique(n$location_id)), " homes")
cat("   nights with indoor under 1: raw ", pct(n$in_raw < 1), "%, count-based ", pct(n$in_cnt < 1), "%\n", sep = "")
sl <- function(z, iv, ov) if (nrow(z) < MIN_NIGHTS || sd(z[[ov]]) < 1) NA else cov(z[[iv]], z[[ov]]) / var(z[[ov]])
per <- function(iv, ov) { r <- do.call(rbind, lapply(split(n, list(n$location_id, n$season), drop = TRUE), function(z) data.frame(location_id = z$location_id[1], region = z$region[1], season = z$season[1], b = sl(z, iv, ov))))
  r <- r[is.finite(r$b) & r$b >= -0.2 & r$b <= 1.5, ]; w <- merge(r[r$season == "cold", ], r[r$season == "warm", c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); w$dm <- w$b_w - w$b_c; list(r = r, w = w) }
ci <- function(v) { tt <- t.test(v); sprintf("%.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
dif <- function(d, v) { k <- summary(lm(as.formula(paste(v, "~ eur")), d))$coefficients["eurTRUE", ]; sprintf("%.3f (%.3f to %.3f), p=%.2g", k[1], k[1] - 1.96 * k[2], k[1] + 1.96 * k[2], k[4]) }
t4 <- do.call(rbind, lapply(list(c("raw readings (as script 82)", "in_raw", "out_raw"), c("PM0.3 counts (per 100), indoor and outdoor", "in_n", "out_n")), function(v) {
  p <- per(v[2], v[3]); p$r$eur <- p$r$region == "Europe"; p$w$eur <- p$w$region == "Europe"
  do.call(rbind, lapply(c("North America", "Europe"), function(rg) { r <- p$r[p$r$region == rg, ]; w <- p$w[p$w$region == rg, ]
    data.frame(readings = v[1], region = rg, homes_cold = sum(r$season == "cold"), cold_median = round(median(r$b[r$season == "cold"]), 3), homes_warm = sum(r$season == "warm"), warm_median = round(median(r$b[r$season == "warm"]), 3),
               homes_both = nrow(w), change = if (nrow(w) >= 10) ci(w$dm) else NA, pct_rising = round(100 * mean(w$dm > 0)),
               europe_minus_na_warm_level = dif(p$r[p$r$season == "warm", ], "b"), europe_minus_na_change = dif(p$w, "dm")) })) }))
cat("\n4. Night-time infiltration from PM0.3 counts (the Europe-minus-North-America columns repeat on both rows of each version):\n"); print(t4, row.names = FALSE); write.csv(t4, file.path(odir, "floor_count_infiltration.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
