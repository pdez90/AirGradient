# 59_smoke_episodes_hourly.R
# Why does indoor PM2.5 rise less per unit outdoor PM2.5 on the most polluted days (script 58)? Four checks, North America:
#   1. Where the extreme days come from: homes, episodes, years, sensor types, outdoor references; and whether the result
#      survives leaving out each large episode in turn.
#   2. The sensor correction. All PM2.5 here is corrected with the US EPA formula for PurpleAir-type sensors, whose
#      multiplier rises from 0.52 (raw below 30) to 0.79 (raw 50-210). On a smoke day the outdoor sensor sits in the upper
#      range and the indoor sensor in the lower one, which by itself lowers the corrected indoor/outdoor slope by about a
#      third. The bent line is refitted with raw readings and with one straight-line correction for all levels.
#   3. A regulatory outdoor reference: indoor PM2.5 against the nearest EPA monitor (FEM/FRM, script 03) within 15 km.
#   4. Hourly event study around the arrival of smoke. For each home and episode a first-order indoor mass balance
#      (indoor this hour = a x indoor last hour + b x outdoor this hour + c) is fitted on clean hours in the two weeks
#      before. It is then run forward through the episode with the observed outdoor PM2.5 to predict indoor PM2.5 had
#      nothing about the home's operation changed. Observed against predicted, hour by hour from 24 h before to 48 h
#      after arrival, together with indoor CO2 and temperature compared with the same hour of day before the episode.
#      Reading: indoor below prediction from the first hours of high outdoor levels and in proportion to concentration
#      suggests the sensors or correction; a gap that opens over several hours suggests people responding. Lower
#      indoor CO2 excess and unchanged temperature go with closing up only if CO2 rises; a faster loss term (smaller a)
#      with unchanged CO2 goes with air cleaners or filters.
#
# Inputs : data/parquet/*.parquet, ag_sites.csv, co2/co2_network_offset_by_month.csv, smoke_heat/home_day.csv.gz,
#          ref/aqs_hourly.csv.gz and ag_ref_nearest.csv (scripts 03, 05)
# Outputs: data/derived/airexchange/episodes_*.csv (aggregates only)
# Needs DBI and duckdb. Runs in about 10-20 minutes.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); dir.create(odir, showWarnings = FALSE)
pq <- file.path(root, "data", "parquet", "*.parquet")
op <- options(width = 230)
HIGH_DAY <- 35; EXTREME <- 80; ARRIVE <- 35; CLEAN <- 20; PRE_DAYS <- 16; MIN_TRAIN <- 120; MAX_REF_M <- 15000; MIN_HOMES <- 20
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- hourly data, North America (as script 15, keeping raw readings too) -------------------------------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE net AS SELECT \"month\" AS ym, \"offset\" AS co2_off, noaa FROM read_csv('%s')", file.path(rdir, "co2", "co2_network_offset_by_month.csv"))
q("CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(rh_raw) AS rh, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(co2_raw) AS co2, avg(coalesce(temp_corr, temp_raw)) AS temp
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time),
   h2 AS (SELECT h.location_id, s.location_type, h.utc_time, h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
            CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm, rh,
            CASE WHEN co2 BETWEEN 300 AND 10000 THEN co2 END AS co2, CASE WHEN temp BETWEEN -40 AND 60 THEN temp END AS temp FROM h JOIN sites s USING (location_id))
   SELECT location_id, location_type, utc_time, CAST(lt AS DATE) AS date, hour(lt) AS hr, pm AS pm_raw, epa(pm, rh) AS pm_epa,
     CASE WHEN pm IS NOT NULL AND rh IS NOT NULL THEN 0.524*pm - 0.0862*rh + 5.75 END AS pm_lin,
     co2 + n.co2_off - n.noaa AS co2x, temp
   FROM h2 LEFT JOIN net n ON n.ym = concat(year(lt), '-', lpad(CAST(month(lt) AS VARCHAR), 2, '0'))", pq)
say("hourly table: ", g("SELECT count(*) AS n FROM hourly")$n, " rows")
# outdoor reference for each indoor home: own outdoor sensor(s) within 100 m, else the 5 nearest within 25 km (hourly median)
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_epa) AS out_epa, median(h.pm_raw) AS out_raw, median(h.pm_lin) AS out_lin, count(*) AS n_ref, min(r.m) <= 100 AS paired
   FROM refs r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
q("CREATE TABLE ih AS SELECT i.location_id, i.utc_time, i.date, i.hr, i.pm_epa AS in_epa, i.pm_raw AS in_raw, i.pm_lin AS in_lin, i.co2x, i.temp, o.out_epa, o.out_raw, o.out_lin, o.paired
   FROM hourly i JOIN oh o USING (location_id, utc_time) WHERE i.location_type = 'Indoor'")
say("indoor hours with an outdoor reference: ", g("SELECT count(*) AS n FROM ih")$n)
dd <- g("SELECT location_id, date, avg(in_epa) AS in_epa, avg(out_epa) AS out_epa, avg(in_raw) AS in_raw, avg(out_raw) AS out_raw, avg(in_lin) AS in_lin, avg(out_lin) AS out_lin, bool_or(paired) AS paired
         FROM ih WHERE in_epa IS NOT NULL AND out_epa IS NOT NULL GROUP BY location_id, date HAVING count(*) >= 18")
dd$date <- as.Date(dd$date); say(nrow(dd), " home-days with 18 or more paired hours")

# ---- daily set for the bent-line checks -------------------------------------------------------------------------------------
hd <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "date", "out_temp", "class")]; hd$date <- as.Date(hd$date)
dd <- merge(dd, hd, by = c("location_id", "date"), all.x = TRUE); mo <- as.integer(format(dd$date, "%m"))
dd$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold (Nov-Mar)", ifelse(mo %in% 5:9, "warm (May-Sep)", NA)); dd <- dd[!is.na(dd$season), ]
st <- g("SELECT location_id, model_class FROM sites WHERE location_type = 'Indoor'"); dd$model_class <- st$model_class[match(dd$location_id, st$location_id)]
fe <- function(df, y, X) { ok <- complete.cases(df[[y]], X); df <- df[ok, , drop = FALSE]; X <- X[ok, , drop = FALSE]
  keep <- df$location_id %in% names(which(table(df$location_id) >= 20)); df <- df[keep, , drop = FALSE]; X <- X[keep, , drop = FALSE]; if (length(unique(df$location_id)) < MIN_HOMES) return(NULL)
  dm <- function(v) v - ave(v, df$location_id); Xd <- apply(X, 2, dm); Y <- dm(df[[y]]); if (any(apply(Xd, 2, sd) == 0)) return(NULL)
  XtXi <- tryCatch(solve(crossprod(Xd)), error = function(e) NULL); if (is.null(XtXi)) return(NULL); b <- as.vector(XtXi %*% crossprod(Xd, Y)); u <- as.vector(Y - Xd %*% b)
  S <- rowsum(Xd * u, df$location_id); G <- nrow(S); V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi; names(b) <- colnames(X); list(b = b, se = sqrt(diag(V)), homes = G, days = nrow(df)) }
ci <- function(e, s) sprintf("%.3f (%.3f to %.3f)", e, e - 1.96 * s, e + 1.96 * s)
bend <- function(z, yin, xout, label, k = 15) { x <- z[[xout]]; X <- cbind(out = x, above = pmax(x - k, 0), t1 = z$out_temp, t2 = z$out_temp^2); f <- fe(z, yin, X)
  if (is.null(f) || sum(x > k, na.rm = TRUE) < 100) return(NULL)
  data.frame(check = label, season = z$season[1], homes = f$homes, days = f$days, days_above_15 = sum(x > k, na.rm = TRUE), slope_below_15 = ci(f$b[1], f$se[1]), change_above_15 = ci(f$b[2], f$se[2]), pct_change = round(100 * f$b[2] / f$b[1])) }

# ---- 1. where the extreme days come from ---------------------------------------------------------------------------------
x <- dd[dd$out_epa > EXTREME, ]
if (nrow(x)) { ud <- sort(unique(x$date)); ep_id <- cumsum(c(1, diff(ud) > 3)); x$episode <- ep_id[match(x$date, ud)]
  epi <- as.data.frame(table(episode = x$episode), responseName = "home_days", stringsAsFactors = FALSE); epi$episode <- as.integer(epi$episode); epi$first <- tapply(x$date, x$episode, min)[as.character(epi$episode)]; epi$last <- tapply(x$date, x$episode, max)[as.character(epi$episode)]
  epi$homes <- tapply(x$location_id, x$episode, function(v) length(unique(v)))[as.character(epi$episode)]; epi$max_outdoor <- round(tapply(x$out_epa, x$episode, max)[as.character(epi$episode)])
  epi <- epi[order(-epi$home_days), ]; epi$first <- as.Date(epi$first, origin = "1970-01-01"); epi$last <- as.Date(epi$last, origin = "1970-01-01")
  t1 <- data.frame(home_days_above_80 = nrow(x), homes = length(unique(x$location_id)), episodes = max(ep_id), pct_home_days_in_largest_episode = round(100 * max(epi$home_days) / nrow(x)),
                   pct_in_largest_3 = round(100 * sum(head(epi$home_days, 3)) / nrow(x)), pct_with_own_outdoor_sensor = round(100 * mean(x$paired)), median_outdoor = round(median(x$out_epa)), median_indoor = round(median(x$in_epa), 1))
  cat("\n1. Home-days with daily outdoor PM2.5 above", EXTREME, "ug/m3 (EPA-corrected):\n"); print(t1, row.names = FALSE)
  cat("\n   By year:\n"); print(table(format(x$date, "%Y"))); cat("\n   By indoor sensor type:\n"); print(table(x$model_class, useNA = "ifany"))
  cat("\n   Largest episodes (dates are not linked to any home):\n"); print(head(epi[, c("first", "last", "home_days", "homes", "max_outdoor")], 8), row.names = FALSE)
  write.csv(t1, file.path(odir, "episodes_extreme_days.csv"), row.names = FALSE)
  dd$episode <- NA; k <- dd$out_epa > EXTREME; dd$episode[k] <- x$episode[match(paste(dd$location_id, dd$date)[k], paste(x$location_id, x$date))]
  z <- dd[dd$season == "warm (May-Sep)", ]; lo <- do.call(rbind, c(list(bend(z, "in_epa", "out_epa", "all warm-season days")), lapply(head(epi$episode, 6), function(e) {
    r <- bend(z[is.na(z$episode) | z$episode != e, ], "in_epa", "out_epa", sprintf("without episode starting %s (%d home-days)", format(epi$first[epi$episode == e]), epi$home_days[epi$episode == e])); r })))
  cat("\n   Bent line (warm season) leaving out each of the six largest episodes in turn:\n"); print(lo, row.names = FALSE); write.csv(lo, file.path(odir, "episodes_leave_one_out.csv"), row.names = FALSE) }

# ---- 2 and 3. sensor correction and a regulatory outdoor reference -----------------------------------------------------------
rn <- read.csv(file.path(rdir, "ag_ref_nearest.csv"), stringsAsFactors = FALSE); rn <- rn[rn$location_type == "Indoor" & is.finite(rn$nearest_cont_m) & rn$nearest_cont_m <= MAX_REF_M, c("location_id", "nearest_cont_site")]
aq <- NULL
if (nrow(rn) && file.exists(file.path(rdir, "ref", "aqs_hourly.csv.gz"))) { dbWriteTable(con, "rn", rn, overwrite = TRUE)
  aq <- g("SELECT r.location_id, CAST(a.utc_time + to_hours(CAST(round(a.longitude / 15) AS INTEGER)) AS DATE) AS date, avg(a.value) AS aqs
           FROM read_csv('%s', nullstr = 'NA') a JOIN rn r ON r.nearest_cont_site = a.site_id WHERE a.value IS NOT NULL
           GROUP BY r.location_id, CAST(a.utc_time + to_hours(CAST(round(a.longitude / 15) AS INTEGER)) AS DATE) HAVING count(*) >= 18", file.path(rdir, "ref", "aqs_hourly.csv.gz"))
  aq$date <- as.Date(aq$date); dd <- merge(dd, aq, by = c("location_id", "date"), all.x = TRUE) } else dd$aqs <- NA
t2 <- do.call(rbind, lapply(c("cold (Nov-Mar)", "warm (May-Sep)"), function(s) { z <- dd[dd$season == s, ]; z80 <- z[z$out_epa <= EXTREME, ]
  rbind(bend(z, "in_epa", "out_epa", "EPA-corrected indoor and outdoor (as in script 58)"), bend(z80, "in_epa", "out_epa", "EPA-corrected, days up to 80 only"),
        bend(z, "in_raw", "out_raw", "raw readings, no correction"), bend(z, "in_lin", "out_lin", "one straight-line correction (0.524 x raw) at all levels"),
        bend(z[is.finite(z$aqs), ], "in_epa", "aqs", "indoor EPA-corrected, outdoor = EPA monitor within 15 km"), bend(z[is.finite(z$aqs), ], "in_lin", "aqs", "indoor straight-line correction, outdoor = EPA monitor")) }))
cat("\n2-3. Bent line at 15 ug/m3 (outdoor scale of each row) under different corrections and outdoor references, adjusted for outdoor temperature:\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "episodes_corrections.csv"), row.names = FALSE)

# ---- 4. hourly event study ----------------------------------------------------------------------------------------------
dd <- dd[order(dd$location_id, dd$date), ]; hi <- dd[dd$out_epa >= HIGH_DAY & dd$season == "warm (May-Sep)", c("location_id", "date", "out_epa")]
ep <- do.call(rbind, lapply(split(hi, hi$location_id), function(z) { s <- c(TRUE, diff(z$date) > 3); data.frame(location_id = z$location_id[s], start = z$date[s], peak_day = tapply(z$out_epa, cumsum(s), max)) }))
if (is.null(ep) || !nrow(ep)) stop("no smoke episodes found")
ep$ep <- seq_len(nrow(ep)); ep$w0 <- ep$start - PRE_DAYS; ep$w1 <- ep$start + 3; say(nrow(ep), " home-episodes with a day of ", HIGH_DAY, " ug/m3 or more")
dbWriteTable(con, "ep", ep[, c("ep", "location_id", "w0", "w1")], overwrite = TRUE)
hw <- g("SELECT e.ep, h.utc_time, h.hr, h.in_epa, h.out_epa, h.in_raw, h.out_raw, h.co2x, h.temp FROM ih h JOIN ep e ON h.location_id = e.location_id AND h.date BETWEEN e.w0 AND e.w1 ORDER BY e.ep, h.utc_time")
hw$utc_time <- as.POSIXct(hw$utc_time, tz = "UTC"); say(nrow(hw), " hours in the episode windows")
one <- function(w, inv, outv) { tt <- seq(min(w$utc_time), max(w$utc_time), by = 3600); m <- match(tt, w$utc_time)
  cin <- w[[inv]][m]; cout <- w[[outv]][m]; hr <- w$hr[m]; co2 <- w$co2x[m]; tmp <- w$temp[m]; hr[is.na(hr)] <- (as.integer(format(tt[is.na(hr)], "%H")))
  cout_f <- cout; i <- which(!is.na(cout)); if (length(i) < 100) return(NULL); cout_f <- approx(i, cout[i], seq_along(cout), rule = 2)$y
  ar <- which(cout >= ARRIVE & seq_along(cout) > PRE_DAYS * 24 - 48)[1]; if (is.na(ar) || ar < 200) return(NULL)
  pre <- cout[max(1, ar - 12):(ar - 1)]; if (sum(!is.na(pre)) < 6 || median(pre, na.rm = TRUE) >= CLEAN) return(NULL)              # a clear arrival from clean air
  tr <- 2:(ar - 24); tr <- tr[!is.na(cin[tr]) & !is.na(cin[tr - 1]) & !is.na(cout[tr]) & cout[tr] < CLEAN]; if (length(tr) < MIN_TRAIN) return(NULL)
  f <- tryCatch(lm.fit(cbind(cin[tr - 1], cout[tr], 1), cin[tr])$coefficients, error = function(e) NULL); if (is.null(f) || any(!is.finite(f)) || f[1] <= 0 || f[1] >= 0.99 || f[2] <= 0) return(NULL)
  s0 <- ar - 24; if (is.na(cin[s0])) return(NULL); idx <- s0:min(length(tt), ar + 48); pred <- numeric(length(idx)); pred[1] <- cin[s0]
  for (j in 2:length(idx)) pred[j] <- f[1] * pred[j - 1] + f[2] * cout_f[idx[j]] + f[3]
  base <- function(v) { b <- tapply(v[tr], hr[tr], mean, na.rm = TRUE); v[idx] - b[as.character(hr[idx])] }
  ev <- (ar + 6):min(length(tt), ar + 48); ev <- ev[!is.na(cin[ev]) & !is.na(cin[ev - 1]) & !is.na(cout[ev])]
  g2 <- if (length(ev) >= 24) tryCatch(lm.fit(cbind(cin[ev - 1], cout[ev], 1), cin[ev])$coefficients, error = function(e) rep(NA, 3)) else rep(NA, 3)
  list(h = data.frame(rel = idx - ar, out = cout[idx], obs = cin[idx], pred = pred, co2 = base(co2), temp = base(tmp)),
       p = data.frame(a_pre = f[1], b_pre = f[2], a_ev = g2[1], b_ev = g2[2], peak_out = max(cout[ar:min(length(tt), ar + 48)], na.rm = TRUE), train_hours = length(tr))) }
run <- function(inv, outv, label) { res <- lapply(split(hw, hw$ep), function(w) tryCatch(one(w, inv, outv), error = function(e) NULL)); ok <- !vapply(res, is.null, TRUE); res <- res[ok]
  if (length(res) < 10) { cat("\n4.", label, ": only", length(res), "usable episodes\n"); return(NULL) }
  H <- do.call(rbind, Map(function(r, e) cbind(ep = e, r$h), res, names(res))); P <- do.call(rbind, Map(function(r, e) cbind(ep = e, r$p), res, names(res)))
  H$lr <- log(pmax(H$obs, 0.5) / pmax(H$pred, 0.5)); H$grp <- ifelse(P$peak_out[match(H$ep, P$ep)] > EXTREME, "peak over 80", "peak 35-80")
  win <- cut(H$rel, c(-25, -1, 5, 23, 48), labels = c("24 h before arrival", "hours 0-5", "hours 6-23", "hours 24-48"))
  boot <- function(v, e) { m <- tapply(v, e, mean, na.rm = TRUE); m <- m[is.finite(m)]; if (length(m) < 10) return(c(NA, NA, NA, length(m))); set.seed(1); b <- replicate(500, mean(sample(m, replace = TRUE))); c(mean(m), quantile(b, c(0.025, 0.975)), length(m)) }
  tw <- do.call(rbind, lapply(c("peak 35-80", "peak over 80"), function(gp) do.call(rbind, lapply(levels(win), function(wl) { k <- H$grp == gp & win == wl; if (!any(k)) return(NULL)
    b <- boot(H$lr[k], H$ep[k]); bc <- boot(H$co2[k], H$ep[k]); bt <- boot(H$temp[k], H$ep[k])
    data.frame(correction = label, episodes_by_peak = gp, window = wl, episodes = b[4], median_outdoor = round(median(H$out[k], na.rm = TRUE), 1), median_indoor_observed = round(median(H$obs[k], na.rm = TRUE), 1),
               median_indoor_predicted = round(median(H$pred[k], na.rm = TRUE), 1), observed_vs_predicted_pct = sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * (exp(b[1]) - 1), 100 * (exp(b[2]) - 1), 100 * (exp(b[3]) - 1)),
               co2_ppm_vs_same_hour_before = sprintf("%.0f (%.0f to %.0f)", bc[1], bc[2], bc[3]), indoor_temp_c_vs_same_hour_before = sprintf("%.2f (%.2f to %.2f)", bt[1], bt[2], bt[3])) }))))
  th <- aggregate(cbind(out, obs, pred) ~ rel, H[H$grp == "peak over 80", ], median); th$obs_vs_pred <- round(th$obs / pmax(th$pred, 0.5), 2); th[, 2:4] <- round(th[, 2:4], 1)
  P$loss_pre <- -log(P$a_pre); P$loss_ev <- -log(pmax(P$a_ev, 1e-3)); P$finf_pre <- P$b_pre / (1 - P$a_pre); P$finf_ev <- P$b_ev / (1 - P$a_ev); kk <- is.finite(P$a_ev) & P$a_ev > 0 & P$a_ev < 0.99
  tp <- data.frame(correction = label, episodes_with_both_fits = sum(kk), loss_rate_per_h_before = round(median(P$loss_pre[kk]), 3), loss_rate_per_h_during = round(median(P$loss_ev[kk]), 3),
                   pct_episodes_faster_loss_during = round(100 * mean(P$loss_ev[kk] > P$loss_pre[kk])), infiltration_before = round(median(P$finf_pre[kk]), 3), infiltration_during = round(median(P$finf_ev[kk]), 3),
                   pct_episodes_lower_infiltration_during = round(100 * mean(P$finf_ev[kk] < P$finf_pre[kk])))
  list(tw = tw, th = th, tp = tp, n = length(res)) }
r1 <- run("in_epa", "out_epa", "EPA-corrected"); r2 <- run("in_raw", "out_raw", "raw readings")
for (r in list(r1, r2)) if (!is.null(r)) {
  cat("\n4.", r$tw$correction[1], "-", r$n, "home-episodes with a clean training period and a clear arrival. Observed indoor PM2.5 against the mass-balance prediction (mean over episodes of log observed/predicted),\n   with indoor CO2 (above outdoor background) and temperature compared with the same hour of day in the two weeks before:\n"); print(r$tw, row.names = FALSE)
  cat("\n   Hour by hour, episodes peaking above 80 (medians across episodes):\n"); print(r$th[r$th$rel %in% c(-24, -12, -6, -3, -1, 0, 1, 2, 3, 4, 6, 8, 12, 18, 24, 36, 48), ], row.names = FALSE)
  cat("\n   Mass-balance terms fitted before (clean hours) and during (hours 6-48) each episode:\n"); print(r$tp, row.names = FALSE) }
out <- rbind(r1$tw, r2$tw); if (!is.null(out)) write.csv(out, file.path(odir, "episodes_event_windows.csv"), row.names = FALSE)
if (!is.null(r1)) { write.csv(r1$th, file.path(odir, "episodes_event_hourly.csv"), row.names = FALSE); write.csv(rbind(r1$tp, r2$tp), file.path(odir, "episodes_event_parameters.csv"), row.names = FALSE) }
say("done. Files in ", odir); options(op)
