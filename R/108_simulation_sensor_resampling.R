# 108_simulation_sensor_resampling.R
# Review question: the measurement-error simulation rests on about 38 outdoor sensors beside US regulatory monitors. Sensor-days
# are not independent, so does the regional result depend on a handful of instruments?
# This repeats the constant-infiltration simulation (scripts 98 and 104) while resampling WHOLE SENSORS, not sensor-days:
#   a. full collocation sample (point estimate);
#   b. NB resamples of sensors with replacement within each group (less affected, more affected), each sensor keeping all of its
#      own days, so instrument-specific response is preserved. The response curves are rebuilt and the simulation rerun each time.
#      The 2.5th and 97.5th percentiles give an interval for the simulated artefact that reflects the number of instruments;
#   c. leave one sensor out: the range of the simulated artefact when each sensor in turn is removed.
# Scenarios: true infiltration factor 0.25 and 0.4 on every day, no indoor source, the same sensor group indoors and outdoors,
# resampled response. Estimators: regression slope on raw mass, on EPA-corrected mass, and on particle counts.
# Contrast: days at 20 C or more minus days below 10 C, same homes. The true change is zero.
# Inputs : as script 104. Outputs: data/derived/airexchange/simulation_sensor_resampling_{summary,regions,leave_one_out}.csv
# Needs DBI and duckdb. About 10 minutes.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); MIN_DAYS <- 10; MIN_HOMES <- 10; FLOOR <- 1; set.seed(108); NB <- 200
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
build <- function(z) lapply(split(z, z$group), function(g) list(raw = mk(g, "raw"), cnt = mk(g, "cnt")))
if (length(unique(cd$group)) < 2) stop("Both sensor groups are needed beside regulatory monitors")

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


# ---- estimators and one simulation pass -------------------------------------------------------------------------------------------------
epa <- function(p, rh) { w1 <- p / 20 - 1.5; w2 <- p / 50 - 4.2
  ifelse(p < 30, 0.524 * p - 0.0862 * rh + 5.75, ifelse(p < 50, (0.786 * w1 + 0.524 * (1 - w1)) * p - 0.0862 * rh + 5.75, ifelse(p < 210, 0.786 * p - 0.0862 * rh + 5.75,
    ifelse(p < 260, (0.69 * w2 + 0.786 * (1 - w2)) * p - 0.0862 * rh * (1 - w2) + 2.966 * w2 + 5.75 * (1 - w2) + 8.84e-4 * p^2 * w2, 2.966 + 0.69 * p + 8.84e-4 * p^2)))) }
RG <- c("below 10", "20 or more"); cnt <- table(x$location_id, x$broad)[, RG]; xt <- x[x$broad %in% RG & x$location_id %in% rownames(cnt)[apply(cnt >= MIN_DAYS, 1, all)], ]
key <- interaction(xt$location_id, xt$broad, drop = TRUE); hk <- sub("\\..*$", "", levels(key)); rk <- sub("^[^.]*\\.", "", levels(key)); ak <- xt$area[match(hk, xt$location_id)]
say("temperature comparison: ", length(unique(xt$location_id)), " homes with ", MIN_DAYS, " or more days below 10 C and at 20 C or more (", paste(names(table(ak[rk == RG[1]])), table(ak[rk == RG[1]]), collapse = ", "), ")")
gslope <- function(y, v) { n <- as.vector(tapply(v, key, length)); mx <- tapply(v, key, mean); my <- tapply(y, key, mean); sxy <- tapply(v * y, key, sum) - n * mx * my; sxx <- tapply(v * v, key, sum) - n * mx^2
  b <- as.vector(sxy / sxx); b[!is.finite(b) | b < -0.2 | b > 1.5] <- NA; b }                                                  # slope per home and range, as the paper's rule
scen <- expand.grid(F_true = c(0.25, 0.4), sensor = c("less affected", "more affected"), stringsAsFactors = FALSE)
EST <- c("regression slope, raw mass", "regression slope, EPA-corrected", "regression slope, particle counts")
one <- function(resp) do.call(rbind, lapply(seq_len(nrow(scen)), function(i) { s <- scen[i, ]; r <- resp[[s$sensor]]; ti <- s$F_true * xt$truth
  yi <- r$raw$draw(ti); xo <- r$raw$draw(xt$truth); ni <- r$cnt$draw(ti) / r$cnt$top; no <- r$cnt$draw(xt$truth) / r$cnt$top
  b <- list(gslope(yi, xo), gslope(epa(yi, xt$in_rh), epa(xo, xt$out_rh)), gslope(ni, no))
  do.call(rbind, lapply(seq_along(EST), function(e) { lo <- b[[e]][rk == RG[1]]; hi <- b[[e]][rk == RG[2]]; d <- hi[match(hk[rk == RG[1]], hk[rk == RG[2]])] - lo; a <- ak[rk == RG[1]]
    data.frame(area = c("Europe", "United States"), estimator = EST[e], F_true = s$F_true, sensor = s$sensor, change = c(mean(d[a == "Europe"], na.rm = TRUE), mean(d[a == "United States"], na.rm = TRUE))) })) }))
idc <- c("area", "estimator", "F_true", "sensor")

# ---- a. full sample -----------------------------------------------------------------------------------------------------------------------
full <- one(build(cd)); names(full)[5] <- "full_sample"; say("full sample done")
sens <- unique(cd[, c("location_id", "group")]); cat("\n   Sensors beside regulatory monitors and their days:\n"); print(aggregate(date ~ group, cd, length), row.names = FALSE); print(table(sens$group))

# ---- b. resample whole sensors within group -------------------------------------------------------------------------------------------------
byid <- split(cd, cd$location_id)
bt <- lapply(seq_len(NB), function(i) { pick <- unlist(lapply(split(sens$location_id, sens$group), function(v) sample(v, length(v), replace = TRUE)))
  z <- do.call(rbind, byid[as.character(pick)]); r <- tryCatch(one(build(z)), error = function(e) NULL); if (i %% 25 == 0) say(i, " of ", NB, " sensor resamples"); if (is.null(r)) NULL else r$change })
bt <- do.call(cbind, bt[!sapply(bt, is.null)]); say(ncol(bt), " of ", NB, " resamples gave a usable response in both groups")
# ---- c. leave one sensor out --------------------------------------------------------------------------------------------------------------
loo <- lapply(sens$location_id, function(id) { r <- tryCatch(one(build(cd[cd$location_id != id, ])), error = function(e) NULL); if (is.null(r)) NULL else r$change }); okl <- !sapply(loo, is.null); lo <- do.call(cbind, loo[okl])
say("leave one sensor out done (", sum(okl), " sensors)")

# ---- tables -----------------------------------------------------------------------------------------------------------------------------------
sm <- cbind(full, resample_p2.5 = apply(bt, 1, quantile, 0.025, na.rm = TRUE), resample_median = apply(bt, 1, median, na.rm = TRUE), resample_p97.5 = apply(bt, 1, quantile, 0.975, na.rm = TRUE),
            pct_resamples_same_sign = round(100 * rowMeans(sign(bt) == sign(full$full_sample), na.rm = TRUE)), leave_one_out_min = apply(lo, 1, min, na.rm = TRUE), leave_one_out_max = apply(lo, 1, max, na.rm = TRUE))
sm[c(5:8, 10:11)] <- round(sm[c(5:8, 10:11)], 3); sm <- sm[order(sm$estimator, sm$sensor, sm$F_true, sm$area), ]
cat("\n1. Simulated change in the infiltration factor from days below 10 C to days at 20 C or more when the true change is zero.\n   Full collocation sample, interval from resampling whole sensors (", ncol(bt), " resamples), and range when one sensor is left out:\n", sep = ""); print(sm, row.names = FALSE)
write.csv(sm, file.path(odir, "simulation_sensor_resampling_summary.csv"), row.names = FALSE)
# Europe minus United States artefact, the quantity behind the "opposite directions" statement
w <- function(v) { d <- cbind(full[idc], v = v); m <- merge(d[d$area == "Europe", ], d[d$area == "United States", ], by = c("estimator", "F_true", "sensor"), suffixes = c("_eu", "_us")); m[order(m$estimator, m$sensor, m$F_true), ] }
base <- w(full$full_sample); dif <- sapply(seq_len(ncol(bt)), function(j) { m <- w(bt[, j]); m$v_eu - m$v_us })
t2 <- data.frame(base[, c("estimator", "sensor", "F_true")], europe_full = round(base$v_eu, 3), us_full = round(base$v_us, 3), europe_minus_us = round(base$v_eu - base$v_us, 3),
                 resample_p2.5 = round(apply(dif, 1, quantile, 0.025, na.rm = TRUE), 3), resample_p97.5 = round(apply(dif, 1, quantile, 0.975, na.rm = TRUE), 3),
                 pct_resamples_europe_below_us = round(100 * rowMeans(dif < 0, na.rm = TRUE)), pct_resamples_europe_negative_and_us_positive = round(100 * sapply(seq_len(nrow(base)), function(i) mean(sapply(seq_len(ncol(bt)), function(j) { m <- w(bt[, j]); m$v_eu[i] < 0 & m$v_us[i] > 0 })))))
cat("\n2. Europe minus United States difference in the simulated artefact, and how often the two regions have opposite signs across sensor resamples:\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "simulation_sensor_resampling_regions.csv"), row.names = FALSE)
lot <- data.frame(sensor_left_out = seq_len(sum(okl)), group = sens$group[okl], t(lo)); names(lot)[-(1:2)] <- paste(full$area, full$estimator, full$F_true, full$sensor, sep = " | ")
write.csv(lot, file.path(odir, "simulation_sensor_resampling_leave_one_out.csv"), row.names = FALSE)
cat("\nCaveats: the collocated sensors are outdoor units in the United States; resampling shows sensitivity to which instruments were collocated, not whether\nindoor or European sensors respond in the same way. Sensor identifiers are not written to the output files.\n")
cat("\nFiles in", odir, "\n"); options(op)
