# 119_purpleair_core_repeat.R
# Review request: repeat the core analysis of the paper in the PurpleAir network, to see whether the US temperature result is
# (a) real temperature-dependent infiltration, (b) a measurement artefact shared by Plantower-based networks, or (c) a
# difference between the networks' sensors, homes and locations.
#   0. Daily outdoor temperature for each paired outdoor PurpleAir sensor, from the archive (outdoor_temperature files).
#      PurpleAir's temperature sensor sits inside the housing and reads warm, so PurpleAir's own correction of -8 F is applied.
#   1. Home-days with 18 or more paired hours: EPA-corrected and raw (CF=1) PM2.5 indoors and outdoors, outdoor temperature.
#      The archive holds no count channels (script 91, part 4), so the stand-ins for sensor generation are the year in which the
#      indoor sensor first appears and how often it reads under 1 ug/m3. In addition, the Plantower generation of each OUTDOOR
#      sensor comes from 0.3 and 0.5 um particle counts pulled separately from EPA RSIG (PMS_VERSIONS; 23 quarterly three-hour
#      snapshots, January 2020 to July 2025, outdoor sensors only): a channel is the PMS5003 variant ("PMS-U") when its 0.5/0.3 um
#      count ratio exceeds 0.4 (Searle et al. 2023). Homes are split by the generation of their outdoor partner, and indoor
#      sensors that also reported as outdoor sensors at a snapshot keep that label (the module travels with the unit).
#   2. One infiltration slope per home and temperature range (below 10, 10-20, 20 C or more), as script 89: EPA-corrected,
#      raw, raw on days with outdoor raw 10 or more, raw in homes rarely under the floor, raw with outdoor levels matched
#      across ranges, censored (Tobit) regression. Change from below 10 C to 20 C or more within homes, for all homes and by
#      sensor cohort, floor group and longitude.
#   3. Within home and calendar month, as script 97: change in the indoor-outdoor slope per 10 C with home-by-year-month fixed
#      effects, and the slope on the warmer half minus the cooler half of each home-month.
#   4. Simulation with constant infiltration, as script 98, with the response of outdoor PurpleAir sensors within REF_KM km of
#      a US regulatory monitor (pooled, and split by how often a sensor reads under 1 at 3-10 ug/m3).
#   5. Simulated health association, as script 106 (no building model for PurpleAir homes): apparent ratio of the estimate on
#      days at 20 C or more to that below 10 C when the effect per unit of indoor exposure is the same on every day.
# Not possible with these data: a particle-count estimate and the count-based calibration of Lunderberg et al. (2023). Both need
# hourly counts from the indoor and outdoor sensors through the record; the RSIG counts are outdoor-only snapshots (12 hours a year).
# Inputs : purpleair_same_period/hourly_v2/*.parquet (29, 62), PurpleAir archive (PA_DIR, *_outdoor_temperature.txt),
#          ref/aqs_hourly.csv.gz (05)
# Outputs: purpleair_same_period/out_temp_day/*.parquet (cache);
#          data/derived/airexchange/pa_core_{sample,temperature_change,within_month,halves,response,simulation_change,health}.csv
#          (aggregates only, no monitor identifiers)
# Needs DBI, duckdb and survival. The first run reads 92 monthly temperature files (about 10-30 minutes); later runs use the cache.

suppressPackageStartupMessages({ library(DBI); library(survival) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); pdir <- file.path(rdir, "purpleair_same_period")
pa_dir <- path.expand(Sys.getenv("PA_DIR", "~/Downloads/PurpleAir_EPA")); tdir <- file.path(pdir, "out_temp_day"); dir.create(tdir, showWarnings = FALSE, recursive = TRUE)
op <- options(width = 230); FLOOR <- 1; CAP <- 1000; MIN_DAYS <- 10; MIN_HOMES <- 10; LOW <- 0.25; REF_KM <- 2; SIM_HOMES <- 800; NBOOT <- 300; NFOLD <- 5; OFFSET_F <- 8; set.seed(119)
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, if (...length()) sprintf(sql, ...) else sql)); g <- function(sql, ...) dbGetQuery(con, if (...length()) sprintf(sql, ...) else sql)
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
hv <- file.path(pdir, "hourly_v2", "*.parquet")
ok <- function(b) is.finite(b) & b >= -0.2 & b <= 1.5
ci <- function(v) { v <- v[is.finite(v)]; if (length(v) < MIN_HOMES) return(NA_character_); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
wsl <- function(y, x, w = rep(1, length(x)), n_min = MIN_DAYS) { k <- is.finite(y) & is.finite(x) & w > 0; y <- y[k]; x <- x[k]; w <- w[k]; if (length(x) < n_min) return(NA_real_)
  mx <- sum(w * x) / sum(w); my <- sum(w * y) / sum(w); v <- sum(w * (x - mx)^2); if (!is.finite(v) || v <= 0) NA_real_ else sum(w * (x - mx) * (y - my)) / v }
tob <- function(y, x) { cens <- y < FLOOR; if (length(x) < MIN_DAYS || sum(!cens) < 5) return(NA_real_); if (!any(cens)) return(wsl(y, x))
  f <- tryCatch(suppressWarnings(survreg(Surv(pmax(y, FLOOR), !cens, type = "left") ~ x, dist = "gaussian")), error = function(e) NULL); if (is.null(f)) NA_real_ else unname(coef(f)[2]) }

# ---- 0. daily outdoor temperature of the paired outdoor sensors (cached by month) ---------------------------------------------------
q("CREATE TABLE osts AS SELECT CAST(out_st AS VARCHAR) AS out_st, median(lon) AS lon FROM read_parquet('%s') WHERE out_st IS NOT NULL GROUP BY 1", hv)
NAMES <- "['ts','lon','lat','elev','st','cnt','v','note']"
rcsv <- function(f) sprintf("read_csv('%s', delim='\\t', header=true, names=%s, types={'ts': 'VARCHAR'}, ignore_errors=true)", f, NAMES)
months <- format(seq(as.Date("2018-01-01"), as.Date("2025-08-01"), by = "month"), "%Y_%m"); miss <- 0
for (m in months) { out <- file.path(tdir, paste0(m, ".parquet")); if (file.exists(out)) next
  f <- file.path(pa_dir, sprintf("%s_purpleair_conus_outdoor_temperature.txt", m)); if (!file.exists(f)) { miss <- miss + 1; next }
  q("COPY (WITH hh AS (SELECT CAST(st AS VARCHAR) AS out_st, date_trunc('hour', strptime(left(ts, 19), '%s')) AS h, avg(v) AS v
                       FROM %s WHERE v BETWEEN -60 AND 160 AND CAST(st AS VARCHAR) IN (SELECT out_st FROM osts) GROUP BY 1, 2)
           SELECT hh.out_st, CAST(hh.h + to_hours(CAST(round(o.lon / 15) AS INTEGER)) AS DATE) AS date, sum(hh.v) AS s, count(*) AS n
           FROM hh JOIN osts o USING (out_st) GROUP BY 1, 2) TO '%s.tmp' (FORMAT parquet)", "%Y-%m-%dT%H:%M:%S", rcsv(f), out)
  file.rename(paste0(out, ".tmp"), out); say("temperature ", m) }
if (!length(Sys.glob(file.path(tdir, "*.parquet")))) stop("No outdoor temperature files were found in ", pa_dir, " (set PA_DIR). Expected names like 2021_07_purpleair_conus_outdoor_temperature.txt")
if (miss) cat("   ", miss, "monthly temperature files were not found and are skipped\n")
tp <- g("SELECT out_st, CAST(date AS VARCHAR) AS date, sum(s) / sum(n) AS t FROM read_parquet('%s') GROUP BY 1, 2 HAVING sum(n) >= 18", file.path(tdir, "*.parquet"))
unit_f <- median(tp$t) > 40; tp$out_temp <- if (unit_f) (tp$t - OFFSET_F - 32) * 5 / 9 else tp$t - OFFSET_F * 5 / 9
say(format(nrow(tp), big.mark = ","), " sensor-days of outdoor temperature; archive unit read as ", if (unit_f) "Fahrenheit" else "Celsius", "; ", OFFSET_F, " F subtracted (PurpleAir housing correction)")

# ---- 1. home-days ------------------------------------------------------------------------------------------------------------------------
d <- g("WITH x AS (SELECT CAST(in_st AS VARCHAR) AS location_id, CAST(out_st AS VARCHAR) AS out_st, lon, lat, CAST(h + to_hours(CAST(round(lon / 15) AS INTEGER)) AS DATE) AS date, in_pm, out_pm, in_raw, out_raw
                   FROM read_parquet('%s') WHERE in_raw BETWEEN 0 AND %d AND out_raw BETWEEN 0 AND %d AND in_pm IS NOT NULL AND out_pm IS NOT NULL)
        SELECT location_id, CAST(date AS VARCHAR) AS date, any_value(out_st) AS out_st, median(lon) AS lon, avg(in_pm) AS in_pm, avg(out_pm) AS out_pm, avg(in_raw) AS in_raw, avg(out_raw) AS out_raw
        FROM x GROUP BY 1, 2 HAVING count(*) >= 18", hv, CAP, CAP)
fi <- g("SELECT CAST(in_st AS VARCHAR) AS location_id, year(min(h)) AS first_year FROM read_parquet('%s') GROUP BY 1", hv)
vf <- path.expand(Sys.getenv("PMS_VERSIONS", file.path(pa_dir, "pms_version", "rsig", "rsig_versions_by_sensor.csv")))
pv <- if (file.exists(vf)) read.csv(vf, colClasses = c(sensor_index = "character")) else NULL; if (is.null(pv)) cat("   No Plantower generation file (", vf, "); the generation splits are skipped\n")
GO <- "outdoor sensor original Plantower at every snapshot"; GU <- "outdoor sensor with a PMS-U channel"; GN <- "outdoor sensor not classified"
IO <- "indoor sensor original Plantower (counts from an outdoor period)"; IU <- "indoor sensor with a PMS-U channel (counts from an outdoor period)"
d <- d[d$in_pm >= -5 & d$in_pm <= CAP & d$out_pm >= -5 & d$out_pm <= CAP, ]
d$out_temp <- tp$out_temp[match(paste(d$out_st, d$date), paste(tp$out_st, tp$date))]; n_all <- nrow(d); d <- d[is.finite(d$out_temp) & d$out_temp > -45 & d$out_temp < 50, ]
d$first_year <- fi$first_year[match(d$location_id, fi$location_id)]; d$cohort <- ifelse(d$first_year <= 2020, "sensor first seen 2018-2020", ifelse(d$first_year <= 2022, "sensor first seen 2021-2022", "sensor first seen 2023 or later"))
vlab <- function(id, o, u, n) if (is.null(pv)) rep(NA_character_, length(id)) else ifelse(id %in% pv$sensor_index[pv$any_U == 0], o, ifelse(id %in% pv$sensor_index[pv$any_U == 1], u, n))
d$ogen <- vlab(d$out_st, GO, GU, GN); d$ogen <- ave(d$ogen, d$location_id, FUN = function(v) names(which.max(table(v)))); d$igen <- vlab(d$location_id, IO, IU, NA_character_)   # home's main outdoor partner
d$mo <- as.integer(substr(d$date, 6, 7)); d$sea <- ifelse(d$mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(d$mo %in% 5:9, "warm", NA)); d$hm <- paste(d$location_id, substr(d$date, 1, 7))
d$broad <- cut(d$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE); rngs <- levels(d$broad)
d$cens <- d$in_raw < FLOOR; d$fshare <- ave(as.numeric(d$cens), d$location_id); d$fgroup <- ifelse(d$fshare < LOW, "under the floor on fewer than 25% of days", "under the floor on 25% of days or more")
d$west <- ifelse(d$lon < -114, "west of 114 W", "east of 114 W"); d$hid <- as.integer(factor(d$location_id))
say(format(nrow(d), big.mark = ","), " home-days with outdoor temperature in ", length(unique(d$location_id)), " homes (", format(n_all, big.mark = ","), " home-days before the temperature requirement)")
hs <- d[!duplicated(d$location_id), ]
t0s <- rbind(data.frame(group = "all homes", homes = nrow(hs)), setNames(as.data.frame(table(hs$cohort)), c("group", "homes")), setNames(as.data.frame(table(hs$fgroup)), c("group", "homes")), setNames(as.data.frame(table(hs$west)), c("group", "homes")))
t0s$home_days <- c(nrow(d), tapply(d$location_id, d$cohort, length), tapply(d$location_id, d$fgroup, length), tapply(d$location_id, d$west, length))
t0s$pct_days_indoor_raw_under_1 <- round(100 * c(mean(d$cens), tapply(d$cens, d$cohort, mean), tapply(d$cens, d$fgroup, mean), tapply(d$cens, d$west, mean)))
if (!is.null(pv)) { gv <- c("ogen", "igen"); for (v in gv) { k <- !is.na(d[[v]]); hk <- !is.na(hs[[v]])
  t0s <- rbind(t0s, data.frame(group = names(table(hs[[v]][hk])), homes = as.vector(table(hs[[v]][hk])), home_days = as.vector(tapply(d$location_id[k], d[[v]][k], length)), pct_days_indoor_raw_under_1 = as.vector(round(100 * tapply(d$cens[k], d[[v]][k], mean))))) } }
cat("\n1. Sample:\n"); print(t0s, row.names = FALSE); write.csv(t0s, file.path(odir, "pa_core_sample.csv"), row.names = FALSE)
cat("\n   Median daily outdoor temperature (C) by month, as a check on the temperature source:\n"); print(round(tapply(d$out_temp, d$mo, median), 1))
cat("\n   Median outdoor PM2.5 (EPA-corrected and raw) and share of days with indoor raw under 1, by temperature range:\n")
print(do.call(rbind, lapply(split(d, d$broad), function(z) data.frame(range = z$broad[1], home_days = nrow(z), out_pm = round(median(z$out_pm), 1), out_raw = round(median(z$out_raw), 1), pct_indoor_raw_under_1 = round(100 * mean(z$cens))))), row.names = FALSE)

# ---- 2. one slope per home and temperature range (as script 89) ------------------------------------------------------------------------
x <- d[!is.na(d$sea), ]                                                         # November-March and May-September, as the AirGradient analysis
cnt <- table(x$location_id, x$broad); keep <- rownames(cnt)[apply(cnt >= MIN_DAYS, 1, all)]; cs <- x[x$location_id %in% keep, ]
say(length(keep), " homes with ", MIN_DAYS, " or more days in each of the three temperature ranges (common sample); ", length(unique(x$location_id)), " homes in all")
br <- c(5, 10, 15, 20, 30, 40); tgt <- prop.table(table(cut(cs$out_raw[cs$out_raw >= 5 & cs$out_raw < 40], br, right = FALSE)))
mat1 <- function(z) { z <- z[z$out_raw >= 5 & z$out_raw < 40, ]; if (nrow(z) < MIN_DAYS) return(NA_real_); zb <- cut(z$out_raw, br, right = FALSE); own <- prop.table(table(zb)); w <- as.numeric(tgt[as.character(zb)] / own[as.character(zb)]); w[!is.finite(w)] <- 0; if (sum(w > 0) < MIN_DAYS) NA_real_ else wsl(z$in_raw, z$out_raw, w) }
est <- list("EPA-corrected, common sample" = function(z) wsl(z$in_pm, z$out_pm), "raw" = function(z) wsl(z$in_raw, z$out_raw),
            "raw, outdoor raw 10 or more" = function(z) { z <- z[z$out_raw >= 10, ]; wsl(z$in_raw, z$out_raw) },
            "raw, homes under the floor on fewer than 25% of days" = function(z) if (z$fshare[1] < LOW) wsl(z$in_raw, z$out_raw) else NA_real_,
            "raw, outdoor levels matched across ranges" = mat1, "censored (Tobit), per home" = function(z) tob(z$in_raw, z$out_raw))
cols <- c("location_id", "broad", "in_pm", "out_pm", "in_raw", "out_raw", "fshare", "cohort", "fgroup", "west", "ogen", "igen")
slopes <- function(src, es) do.call(rbind, lapply(split(src[, cols], list(src$location_id, src$broad), drop = TRUE), function(z) data.frame(estimator = names(es), location_id = z$location_id[1], range = as.character(z$broad[1]),
  b = vapply(es, function(e) e(z), numeric(1)), cohort = z$cohort[1], fgroup = z$fgroup[1], west = z$west[1], ogen = z$ogen[1], igen = z$igen[1], row.names = NULL)))
ph <- rbind(slopes(x, list("EPA-corrected, all homes" = est[[1]])), slopes(cs, est)); ph <- ph[ok(ph$b), ]; say(format(nrow(ph), big.mark = ","), " home-range slopes")
change <- function(z, grp) do.call(rbind, lapply(split(z, z$estimator, drop = TRUE), function(e) { w <- merge(e[e$range == rngs[1], c("location_id", "b")], e[e$range == rngs[3], c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); dm <- w$b_w - w$b_c
  md <- function(r) if (any(e$range == r)) round(median(e$b[e$range == r]), 3) else NA
  data.frame(homes_group = grp, estimator = e$estimator[1], homes_below_10 = sum(e$range == rngs[1]), median_below_10 = md(rngs[1]), median_10_20 = md(rngs[2]), median_20_or_more = md(rngs[3]), homes_both = nrow(w),
             change_below_10_to_20_or_more = ci(dm), pct_homes_rising = if (nrow(w)) round(100 * mean(dm > 0)) else NA) }))
eo <- c("EPA-corrected, all homes", names(est)); ord <- function(t) t[order(match(t$estimator, eo)), ]
t2 <- ord(change(ph, "all homes"))
for (v in c("cohort", "fgroup", "west", "ogen", "igen")) for (l in sort(unique(ph[[v]]))) t2 <- rbind(t2, ord(change(ph[ph[[v]] %in% l & !grepl("fewer than 25%", ph$estimator), ], l)))
t2 <- rbind(t2, ord(change(ph[ph$cohort == "sensor first seen 2018-2020" & grepl("fewer than 25%", ph$fgroup) & !grepl("fewer than 25%", ph$estimator), ], "first seen 2018-2020 and rarely under the floor")))
if (!is.null(pv)) { t2 <- rbind(t2, ord(change(ph[ph$ogen %in% GO & grepl("fewer than 25%", ph$fgroup) & !grepl("fewer than 25%", ph$estimator), ], "outdoor sensor original at every snapshot and rarely under the floor")))
  t2 <- rbind(t2, ord(change(ph[ph$ogen %in% GO & ph$cohort == "sensor first seen 2018-2020" & !grepl("fewer than 25%", ph$estimator), ], "outdoor sensor original at every snapshot and indoor first seen 2018-2020"))) }
cat("\n2. One slope per home and temperature range (median across homes; change within homes, 95% interval). November-March and May-September days.\n   (AirGradient United States, script 89: EPA-corrected +0.08, raw +0.11, homes rarely at the floor +0.11 with an interval including zero; Europe +0.26 to +0.38)\n")
print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "pa_core_temperature_change.csv"), row.names = FALSE)

# ---- 3. within home and calendar month (as script 97) ---------------------------------------------------------------------------------
dmn <- function(v, grp) v - ave(v, grp)
fe1 <- function(z, yv, xv) { tb <- table(z$hm); z <- z[z$hm %in% names(tb)[tb >= 10], ]; if (nrow(z) < 60 || length(unique(z$hm)) < 3) return(NULL); tc <- z$out_temp - mean(z$out_temp)
  M <- cbind(o = dmn(z[[xv]], z$hm), t = dmn(tc, z$hm), ot = dmn(z[[xv]] * tc, z$hm)); y <- dmn(z[[yv]], z$hm); f <- tryCatch(lm.fit(M, y), error = function(e) NULL); if (is.null(f) || any(!is.finite(f$coefficients))) return(NULL)
  list(d10 = 10 * unname(f$coefficients["ot"]), M = M, y = y, id = z$hid) }
meas <- list("EPA-corrected PM2.5" = c("in_pm", "out_pm"), "raw PM2.5" = c("in_raw", "out_raw"))
grp3 <- list("all homes" = function(z) rep(TRUE, nrow(z)), "sensor first seen 2018-2020" = function(z) z$first_year <= 2020, "sensor first seen 2021-2022" = function(z) z$first_year %in% 2021:2022,
             "sensor first seen 2023 or later" = function(z) z$first_year >= 2023, "under the floor on fewer than 25% of days" = function(z) z$fshare < LOW, "under the floor on 25% of days or more" = function(z) z$fshare >= LOW)
if (!is.null(pv)) grp3 <- c(grp3, setNames(list(function(z) z$ogen %in% GO, function(z) z$ogen %in% GU, function(z) z$igen %in% IO), c(GO, GU, IO)))
t3 <- NULL
for (gn in names(grp3)) for (m in names(meas)) for (sub in c("all months", "May-September")) { z <- d[grp3[[gn]](d) & (sub == "all months" | d$mo %in% 5:9), c("location_id", "hid", "hm", "out_temp", meas[[m]])]; if (!nrow(z)) next
  fits <- Filter(Negate(is.null), lapply(split(z, z$location_id), fe1, yv = meas[[m]][1], xv = meas[[m]][2])); if (length(fits) < MIN_HOMES) next
  d10 <- sapply(fits, `[[`, "d10"); lim <- quantile(d10, c(0.025, 0.975)); dw <- pmin(pmax(d10, lim[1]), lim[2])
  M <- do.call(rbind, lapply(fits, `[[`, "M")); y <- unlist(lapply(fits, `[[`, "y")); id <- unlist(lapply(fits, `[[`, "id"))
  XtXi <- solve(crossprod(M)); bb <- drop(XtXi %*% crossprod(M, y)); u <- drop(y - M %*% bb); S <- rowsum(M * u, id); V <- XtXi %*% crossprod(S) %*% XtXi; se <- sqrt(diag(V))
  t3 <- rbind(t3, data.frame(homes_group = gn, measure = m, months = sub, homes = length(fits), days = length(y), per_home_change_in_slope_per_10C = ci(dw), median_per_home = round(median(d10), 3), pct_homes_positive = round(100 * mean(d10 > 0)),
    pooled_change_in_slope_per_10C = sprintf("%+.3f (%.3f to %.3f)", 10 * bb["ot"], 10 * (bb["ot"] - 1.96 * se["ot"]), 10 * (bb["ot"] + 1.96 * se["ot"])))) }
cat("\n3a. Change in the indoor-outdoor slope per 10 C of daily temperature, WITHIN home and calendar month (home-by-year-month fixed effects).\n    (AirGradient, script 97: Europe about +0.06 to +0.10 per 10 C; United States close to zero)\n"); print(t3, row.names = FALSE)
write.csv(t3, file.path(odir, "pa_core_within_month.csv"), row.names = FALSE); say("within-month models done")
half1 <- function(z, yv, xv) { if (nrow(z) < 16) return(NULL); md <- median(z$out_temp); lo <- z[z$out_temp <= md, ]; hi <- z[z$out_temp > md, ]; if (nrow(lo) < 8 || nrow(hi) < 8) return(NULL)
  gap <- mean(hi$out_temp) - mean(lo$out_temp); if (gap < 3) return(NULL); bl <- wsl(lo[[yv]], lo[[xv]], n_min = 8); bh <- wsl(hi[[yv]], hi[[xv]], n_min = 8); if (!ok(bl) || !ok(bh)) return(NULL)
  data.frame(hid = z$hid[1], mo = z$mo[1], fshare = z$fshare[1], gap = gap, diff = bh - bl) }
t3b <- do.call(rbind, lapply(names(meas), function(m) { hvv <- do.call(rbind, lapply(split(d[, c("hid", "mo", "fshare", "out_temp", meas[[m]])], d$hm), half1, yv = meas[[m]][1], xv = meas[[m]][2])); if (is.null(hvv)) return(NULL)
  do.call(rbind, lapply(c("all months", "May-September", "October-April", "all months, homes rarely under the floor"), function(sub) { z <- if (sub == "all months") hvv else if (grepl("rarely", sub)) hvv[hvv$fshare < LOW, ] else hvv[(sub == "May-September") == (hvv$mo %in% 5:9), ]
    ph1 <- tapply(z$diff, z$hid, mean); data.frame(measure = m, months = sub, homes = length(ph1), home_months = nrow(z), mean_temperature_gap_C = round(mean(z$gap), 1), warmer_minus_cooler_half = ci(ph1), pct_homes_positive = round(100 * mean(ph1 > 0))) })) }))
cat("\n3b. With no model: slope on the warmer half of days minus the slope on the cooler half, within each home-month (mean per home, then across homes):\n"); print(t3b, row.names = FALSE)
write.csv(t3b, file.path(odir, "pa_core_halves.csv"), row.names = FALSE); say("halves done")

# ---- 4. simulation with constant infiltration (as script 98) ---------------------------------------------------------------------------
af <- file.path(rdir, "ref", "aqs_hourly.csv.gz"); resp <- list(); obs <- t2[t2$homes_group == "all homes", c("estimator", "change_below_10_to_20_or_more")]
if (file.exists(af)) {
  q("CREATE TABLE aq AS SELECT site_id, CAST(utc_time AS TIMESTAMP) AS h, avg(value) AS ref, any_value(CAST(latitude AS DOUBLE)) AS lat, any_value(CAST(longitude AS DOUBLE)) AS lon
     FROM read_csv('%s', nullstr = 'NA', quote = '\"', sample_size = -1) WHERE parameter_code = 88101 AND value IS NOT NULL GROUP BY 1, 2", af)
  q("CREATE TABLE ost AS SELECT out_st, median(lon) AS lon, median(lat) AS lat FROM read_parquet('%s') WHERE out_raw IS NOT NULL GROUP BY 1", hv)
  q("CREATE TABLE am AS SELECT site_id, any_value(lat) AS lat, any_value(lon) AS lon FROM aq GROUP BY 1")
  q("CREATE TABLE pm AS SELECT out_st, site_id, km FROM (SELECT o.out_st, a.site_id,
       2 * 6371 * asin(sqrt(pow(sin(radians(a.lat - o.lat) / 2), 2) + cos(radians(o.lat)) * cos(radians(a.lat)) * pow(sin(radians(a.lon - o.lon) / 2), 2))) AS km,
       row_number() OVER (PARTITION BY o.out_st ORDER BY abs(a.lat - o.lat) + abs(a.lon - o.lon)) AS rk
     FROM ost o JOIN am a ON abs(a.lat - o.lat) < 0.05 AND abs(a.lon - o.lon) < 0.05) WHERE rk = 1 AND km <= %f", REF_KM)
  r <- g("WITH o AS (SELECT out_st, h, avg(out_raw) AS raw FROM read_parquet('%s') WHERE out_raw BETWEEN 0 AND %d AND out_st IN (SELECT out_st FROM pm) GROUP BY 1, 2)
          SELECT CAST(o.out_st AS VARCHAR) AS out_st, CAST(CAST(o.h AS DATE) AS VARCHAR) AS date, o.raw, a.ref FROM o JOIN pm p USING (out_st) JOIN aq a ON a.site_id = p.site_id AND a.h = o.h WHERE a.ref BETWEEN -5 AND 500", hv, CAP)
  mid <- r[r$ref >= 3 & r$ref < 10, ]; su <- tapply(mid$raw < FLOOR, mid$out_st, mean); sn <- tapply(mid$raw, mid$out_st, length); su <- su[sn >= 200]
  cat("\n4. Outdoor PurpleAir sensors within", REF_KM, "km of a regulatory monitor:", length(unique(r$out_st)), "sensors,", format(nrow(r), big.mark = ","), "paired hours.\n   Share of hours under 1 ug/m3 at a regulatory 3-10 ug/m3, per sensor with 200 or more such hours (sorted):", paste(sort(round(100 * su)), collapse = " "), "\n")
  key <- paste(r$out_st, r$date); cd <- data.frame(out_st = tapply(r$out_st, key, `[`, 1), raw = tapply(r$raw, key, mean), ref = pmax(tapply(r$ref, key, mean), 0), n = tapply(r$raw, key, length), hours_under_1 = tapply(r$raw < FLOOR, key, mean)); cd <- cd[cd$n >= 18, ]
  cd$group <- ifelse(cd$out_st %in% names(su)[su >= 0.2], "often under 1", ifelse(cd$out_st %in% names(su), "rarely under 1", NA))
  brk <- c(0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 7.5, 10, 12.5, 15, 20, 30, 50, Inf)
  build <- function(z, lab) { z$bin <- cut(z$ref, brk, right = FALSE); sp <- split(z, z$bin, drop = TRUE)
    tab <- do.call(rbind, lapply(sp, function(b) data.frame(response = lab, regulatory_daily_ugm3 = b$bin[1], sensors = length(unique(b$out_st)), days = nrow(b), mid = median(b$ref), sensor_median = median(b$raw), sensor_p25 = quantile(b$raw, 0.25), sensor_p75 = quantile(b$raw, 0.75),
      pct_days_sensor_mean_under_1 = round(100 * mean(b$raw < 1)), pct_hours_under_1 = round(100 * mean(b$hours_under_1)))))
    tab <- tab[tab$days >= 15, ]; if (nrow(tab) < 5) return(NULL); curve <- approxfun(c(0, tab$mid), c(0, cummax(tab$sensor_median)), rule = 2)
    top <- tail(tab, 1); slope_top <- top$sensor_median / top$mid; med <- function(c) ifelse(c > top$mid, slope_top * c, curve(c))
    pool <- lapply(sp[as.character(tab$regulatory_daily_ugm3)], function(b) b[, c("ref", "raw")]); mids <- tab$mid
    draw <- function(c) { k <- findInterval(c, brk); lab2 <- levels(z$bin)[pmin(pmax(k, 1), length(levels(z$bin)))]; out <- numeric(length(c))
      for (l in unique(lab2)) { i <- which(lab2 == l); p <- pool[[l]]; if (is.null(p)) p <- pool[[which.min(abs(mids - median(c[i])))]]; j <- sample.int(nrow(p), length(i), replace = TRUE); out[i] <- p$raw[j] * pmin(pmax(c[i] / pmax(p$ref[j], 0.25), 0.5), 2) }
      ifelse(c > top$mid, slope_top * c * (1 + rnorm(length(c), 0, 0.1)), pmax(out, 0)) }
    list(tab = tab, med = med, draw = draw) }
  resp[["all sensors"]] <- build(cd, "all sensors")
  if (all(table(factor(cd$group[!duplicated(cd$out_st)], c("rarely under 1", "often under 1"))) >= 3)) for (gl in c("rarely under 1", "often under 1")) resp[[gl]] <- build(cd[cd$group %in% gl, ], gl)
  if (!is.null(pv)) { cd$vgroup <- vlab(cd$out_st, "original Plantower", "PMS-U", NA_character_); nv <- table(factor(cd$vgroup[!duplicated(cd$out_st)], c("original Plantower", "PMS-U")))
    cat("   Sensors beside regulatory monitors by Plantower generation (counts):", paste(names(nv), nv, collapse = ", "), "\n")
    if (all(nv >= 3)) for (gl in names(nv)) resp[[gl]] <- build(cd[cd$vgroup %in% gl, ], gl) }
  resp <- Filter(Negate(is.null), resp)
}
if (length(resp)) {
  t4 <- do.call(rbind, lapply(resp, function(r1) r1$tab[, c("response", "regulatory_daily_ugm3", "sensors", "days", "sensor_median", "sensor_p25", "sensor_p75", "pct_days_sensor_mean_under_1", "pct_hours_under_1")])); t4[5:7] <- round(t4[5:7], 2)
  cat("\n   Daily mean raw PurpleAir reading by daily mean regulatory concentration (the response used in the simulation):\n"); print(t4, row.names = FALSE); write.csv(t4, file.path(odir, "pa_core_response.csv"), row.names = FALSE)
  xs <- d[d$broad != "10-20", ]; xs$broad <- droplevels(xs$broad); cn <- table(xs$location_id, xs$broad); kp <- rownames(cn)[apply(cn >= MIN_DAYS, 1, all)]; if (length(kp) > SIM_HOMES) kp <- sample(kp, SIM_HOMES); xs <- xs[xs$location_id %in% kp, ]
  rh1 <- function(raw, pm) { v <- (0.524 * raw + 5.75 - pm) / 0.0862; v[raw >= 30] <- NA; v <- pmin(pmax(v, 0), 100); v[!is.finite(v)] <- median(v, na.rm = TRUE); v }
  xs$in_rh <- rh1(xs$in_raw, xs$in_pm); xs$out_rh <- rh1(xs$out_raw, xs$out_pm); xs$truth <- pmax(xs$out_pm, 0)
  say("simulation on ", format(nrow(xs), big.mark = ","), " home-days in ", length(kp), " homes with ", MIN_DAYS, " or more days below 10 C and at 20 C or more")
  cat("   Median assumed true outdoor PM2.5 (EPA-corrected) by range:\n"); print(round(tapply(xs$truth, xs$broad, median), 1))
  epa <- function(p, rh) { w1 <- p / 20 - 1.5; w2 <- p / 50 - 4.2
    ifelse(p < 30, 0.524 * p - 0.0862 * rh + 5.75, ifelse(p < 50, (0.786 * w1 + 0.524 * (1 - w1)) * p - 0.0862 * rh + 5.75, ifelse(p < 210, 0.786 * p - 0.0862 * rh + 5.75,
      ifelse(p < 260, (0.69 * w2 + 0.786 * (1 - w2)) * p - 0.0862 * rh * (1 - w2) + 2.966 * w2 + 5.75 * (1 - w2) + 8.84e-4 * p^2 * w2, 2.966 + 0.69 * p + 8.84e-4 * p^2)))) }
  es <- list("raw" = function(z) wsl(z$yi, z$xo), "EPA-corrected" = function(z) wsl(epa(z$yi, z$in_rh), epa(z$xo, z$out_rh)), "raw, outdoor raw 10 or more" = function(z) { z <- z[z$xo >= 10, ]; wsl(z$yi, z$xo) }, "censored (Tobit)" = function(z) tob(z$yi, z$xo))
  pairs <- data.frame(indoor = "all sensors", outdoor = "all sensors"); if (all(c("rarely under 1", "often under 1") %in% names(resp))) pairs <- rbind(pairs, data.frame(indoor = c("rarely under 1", "often under 1", "often under 1"), outdoor = c("rarely under 1", "rarely under 1", "often under 1")))
  if (all(c("original Plantower", "PMS-U") %in% names(resp))) pairs <- rbind(pairs, data.frame(indoor = c("original Plantower", "PMS-U", "original Plantower", "PMS-U"), outdoor = c("original Plantower", "original Plantower", "PMS-U", "PMS-U")))
  scen <- merge(expand.grid(F_true = c(0.1, 0.3, 0.5, 0.7), S = c(0, 2), version = c("median response", "resampled response"), stringsAsFactors = FALSE), pairs, by = NULL)
  kx <- split(seq_len(nrow(xs)), list(xs$location_id, xs$broad), drop = TRUE); lid <- sapply(kx, function(i) xs$hid[i[1]]); lrg <- sapply(kx, function(i) as.character(xs$broad[i[1]]))
  rec <- do.call(rbind, lapply(seq_len(nrow(scen)), function(i) { s <- scen[i, ]; f <- if (s$version == "median response") "med" else "draw"
    xs$yi <- resp[[s$indoor]][[f]](s$F_true * xs$truth + s$S); xs$xo <- resp[[s$outdoor]][[f]](xs$truth); zz <- xs[, c("yi", "xo", "in_rh", "out_rh")]
    b <- t(vapply(kx, function(ix) { z <- zz[ix, ]; vapply(es, function(e) e(z), numeric(1)) }, numeric(length(es))))
    cbind(s, data.frame(hid = rep(lid, length(es)), range = rep(lrg, length(es)), estimator = rep(names(es), each = length(kx)), b = as.vector(b)), row.names = NULL) }))
  rec <- rec[ok(rec$b), ]; say(format(nrow(rec), big.mark = ","), " simulated home-range slopes")
  w <- merge(rec[rec$range == "below 10", ], rec[rec$range == "20 or more", ], by = c("hid", "estimator", "F_true", "S", "indoor", "outdoor", "version"), suffixes = c("_c", "_w")); w$dd <- w$b_w - w$b_c
  t5 <- do.call(rbind, lapply(split(w, list(w$estimator, w$F_true, w$S, w$indoor, w$outdoor, w$version), drop = TRUE), function(z) data.frame(version = z$version[1], indoor_sensor = z$indoor[1], outdoor_sensor = z$outdoor[1], S = z$S[1], estimator = z$estimator[1], F_true = z$F_true[1],
    homes = nrow(z), recovered_below_10 = round(median(z$b_c), 3), recovered_20_or_more = round(median(z$b_w), 3), apparent_change_below_10_to_20_or_more = ci(z$dd), mean_change = round(mean(z$dd), 3))))
  t5 <- t5[order(t5$version, t5$indoor_sensor, t5$outdoor_sensor, t5$S, t5$estimator, t5$F_true), ]
  cat("\n4b. APPARENT change in infiltration from below 10 C to 20 C or more when the true factor is the same on every day (true change = 0). S = indoor-source term (ug/m3):\n"); print(t5[, 1:10], row.names = FALSE)
  write.csv(t5, file.path(odir, "pa_core_simulation_change.csv"), row.names = FALSE)
  cat("\n4c. Range of the apparent change across scenarios, by estimator and indoor response, next to the observed PurpleAir change (part 2, all homes):\n")
  big <- aggregate(mean_change ~ estimator + indoor_sensor, t5, function(v) sprintf("%+.3f to %+.3f", min(v), max(v))); names(big)[3] <- "simulated_change_range"
  onm <- c("raw" = "raw", "EPA-corrected" = "EPA-corrected, common sample", "raw, outdoor raw 10 or more" = "raw, outdoor raw 10 or more", "censored (Tobit)" = "censored (Tobit), per home")
  big$observed_change <- obs$change_below_10_to_20_or_more[match(onm[big$estimator], obs$estimator)]; print(big, row.names = FALSE)
  cat("   Caveats as script 98: the response comes from outdoor sensors beside regulatory monitors and may differ indoors; the EPA-corrected outdoor value is the assumed true concentration;\n   relative humidity for the EPA-corrected estimator is backed out of the stored corrected values.\n")
} else cat("\n4. No usable response beside regulatory monitors (ref/aqs_hourly.csv.gz missing or too few sensors); simulation skipped.\n")

# ---- 5. simulated health association (as script 106, without a building model) -------------------------------------------------------
health <- function(x, lab) { x <- x[!is.na(x$sea), ]; if (length(unique(x$hid)) < MIN_HOMES) return(NULL); x$broad <- as.character(x$broad); x$one <- "all"; x$fold <- x$hid %% NFOLD; x$out <- pmax(x$out_pm, 0)
  sl <- function(z) if (nrow(z) < MIN_DAYS || var(z$out_pm) <= 0) NA else { b <- cov(z$in_pm, z$out_pm) / var(z$out_pm); if (b < -0.2 || b > 1.5) NA else b }
  cl <- function(v) pmin(pmax(v, 0), 1)
  fit <- function(by) { s <- split(x[, c("hid", "fold", "in_pm", "out_pm", by)], x[c("hid", by)], drop = TRUE); f <- do.call(rbind, lapply(s, function(z) cbind(z[1, c("hid", "fold", by), drop = FALSE], b = sl(z)))); f[is.finite(f$b), ] }
  reg <- function(f, by) do.call(rbind, lapply(0:(NFOLD - 1), function(kk) { o <- f[f$fold != kk, ]; a <- aggregate(o$b, o[, by, drop = FALSE], median); names(a)[ncol(a)] <- "v"; a$fold <- kk; a }))
  lk <- function(tab, by) tab$v[match(paste(x$fold, x[[by]]), paste(tab$fold, tab[[by]]))]
  f_rng <- fit("broad"); f_sea <- fit("sea"); f_all <- fit("one")
  x$F_true <- cl(f_rng$b[match(paste(x$hid, x$broad), paste(f_rng$hid, f_rng$broad))]); x$F_const <- cl(lk(reg(f_all, "one"), "one")); x$F_season <- cl(lk(reg(f_sea, "sea"), "sea")); x$F_temp <- cl(lk(reg(f_rng, "broad"), "broad"))
  x <- x[is.finite(x$F_true) & is.finite(x$F_const) & is.finite(x$F_season) & is.finite(x$F_temp), ]; nr <- tapply(x$broad, x$hid, function(v) length(unique(v))); x <- x[x$hid %in% names(nr)[nr >= 2], ]
  if (length(unique(x$hid)) < MIN_HOMES) return(NULL); x$E_true <- x$F_true * x$out
  EX <- list("0. true exposure (check)" = x$E_true, "1. outdoor PM2.5 alone" = x$out, "3. regional factor by season x outdoor" = x$F_season * x$out, "4. regional factor by temperature range x outdoor" = x$F_temp * x$out, "5. regional constant x outdoor" = x$F_const * x$out)
  cat("\n  ", lab, ":", format(nrow(x), big.mark = ","), "home-days in", length(unique(x$hid)), "homes. Median assumed true factor and outdoor PM2.5 by temperature range:\n"); print(aggregate(cbind(F_true, out) ~ broad, x, function(v) round(median(v), 3)), row.names = FALSE)
  id <- x$hid; hid <- sort(unique(id)); gi <- match(id, hid); nh <- length(hid); mos <- sort(unique(x$mo))[-1]
  C <- cbind(r2 = x$broad == "10-20", r3 = x$broad == "20 or more", sapply(mos, function(mm) x$mo == mm)) * 1
  centre <- function(m) m - rowsum(m, gi)[gi, , drop = FALSE] / as.vector(tabulate(gi, nh))[gi]
  ginv <- function(A) { s <- svd(A); pos <- s$d > max(s$d) * 1e-10; s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos]) }
  solve_safe <- function(A, b) { k <- diag(A) > 1e-10; out <- rep(NA_real_, length(b)); if (any(k)) out[k] <- tryCatch(qr.solve(A[k, k, drop = FALSE], b[k]), error = function(e) ginv(A[k, k, drop = FALSE]) %*% b[k]); out }
  yc <- centre(cbind(x$E_true))[, 1]; cold <- (x$broad == "below 10") * 1; mild <- (x$broad == "10-20") * 1; warm <- (x$broad == "20 or more") * 1
  per <- function(X) { p <- ncol(X); A <- matrix(0, nh, p * p); for (a in seq_len(p)) for (b2 in seq_len(p)) A[, (a - 1) * p + b2] <- rowsum(X[, a] * X[, b2], gi)[, 1]; B <- rowsum(X * yc, gi); list(A = A, B = B, p = p) }
  do.call(rbind, lapply(names(EX), function(nm) { e <- EX[[nm]]; p1 <- per(centre(cbind(e = e, C))); p2 <- per(centre(cbind(e_cold = e * cold, e_mild = e * mild, e_warm = e * warm, C)))
    es1 <- function(w) c(solve_safe(matrix(w %*% p1$A, p1$p), drop(w %*% p1$B))[1], solve_safe(matrix(w %*% p2$A, p2$p), drop(w %*% p2$B))[1:3])
    full <- es1(rep(1, nh)); bt <- t(replicate(NBOOT, es1(tabulate(sample.int(nh, nh, replace = TRUE), nh))))
    qi <- function(v) sprintf("%.2f (%.2f to %.2f)", v[1], quantile(v[-1], 0.025, na.rm = TRUE), quantile(v[-1], 0.975, na.rm = TRUE))
    data.frame(sample = lab, assigned_exposure = nm, homes = nh, home_days = nrow(x), expected_estimate_over_beta_per_ugm3 = qi(c(full[1], bt[, 1])), estimate_below_10 = qi(c(full[2], bt[, 2])), estimate_10_to_20 = qi(c(full[3], bt[, 3])),
               estimate_20_or_more = qi(c(full[4], bt[, 4])), apparent_ratio_warm_to_cold = qi(c(full[4] / full[2], bt[, 4] / bt[, 2]))) })) }
cat("\n5. Simulated health association in PurpleAir homes: expected estimate over beta when the effect per unit of indoor exposure is the same on every day (true ratio = 1).\n   (AirGradient, script 106: Europe 2.75 for outdoor PM2.5 alone and about 1.2 with the seasonal factor; United States 1.68 and 0.94)\n")
hc <- c("hid", "date", "mo", "sea", "broad", "in_pm", "out_pm")
t6 <- rbind(health(d[, hc], "all homes"), health(d[d$fshare < LOW, hc], "homes under the floor on fewer than 25% of days"), health(d[d$first_year <= 2020, hc], "sensor first seen 2018-2020"), if (!is.null(pv)) health(d[d$ogen %in% GO, hc], GO))
print(t6, row.names = FALSE); write.csv(t6, file.path(odir, "pa_core_health.csv"), row.names = FALSE)
cat("\nReading: the 'true' exposure rests on sensor-derived factors by temperature range, so part 5 inherits any sensor artefact found in part 4.\n")
cat("\nFiles in", odir, "\n"); options(op)
