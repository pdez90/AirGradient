# 80_hourly_raw_and_europe_episodes.R
# Two checks from the hourly data, North America and Europe together (same code for both regions):
#   A. The winter-to-summer rise in particle infiltration with RAW sensor readings. Night-time (00-05 h) slopes of
#      indoor on outdoor PM2.5 across nights, per home and season (as script 15), computed three ways: US EPA correction
#      (as in the paper), raw readings, and one straight-line correction at all levels. If the rise and the regional
#      difference are in the raw readings, the correction did not create them.
#   B. Hourly pollution episodes in both regions, found from outdoor PM2.5 alone (no satellite or fire label): a warm-
#      season day of ARRIVE ug/m3 or more arriving from clean air. As in scripts 59 and 60, a first-order mass balance
#      (indoor this hour = a x indoor last hour + b x outdoor this hour + c) is fitted on clean hours in the two weeks
#      before and run forward; observed against predicted indoor PM2.5 by window, with indoor CO2 and temperature.
#      Episodes are then split by whether MAIAC saw smoke aerosol at the home in the first three days (script 55).
#      A lower threshold than script 59 (25, clean below 15) is used so that Europe has enough episodes; the same
#      thresholds apply to North America here.
# Inputs : data/parquet/*.parquet, ag_sites.csv, co2/co2_network_offset_by_month.csv, maiac/home_day_maiac.csv.gz
# Outputs: data/derived/airexchange/raw_seasonal_{by_region,difference}.csv, episodes_both_regions_{windows,parameters,maiac}.csv
# Needs DBI and duckdb. Runs in about 15-30 minutes.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230)
HIGH_DAY <- 25; BIG <- 50; ARRIVE <- 25; CLEAN <- 15; PRE_DAYS <- 16; MIN_TRAIN <- 120; MIN_NIGHTS <- 30
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- hourly data, both regions (as script 59) ---------------------------------------------------------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon,
     CASE WHEN lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50 THEN 'North America' ELSE 'Europe' END AS region
   FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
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
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_epa) AS out_epa, median(h.pm_raw) AS out_raw, median(h.pm_lin) AS out_lin
   FROM refs r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
q("CREATE TABLE ih AS SELECT i.location_id, s.region, i.utc_time, i.date, i.hr, i.pm_epa AS in_epa, i.pm_raw AS in_raw, i.pm_lin AS in_lin, i.co2x, i.temp, o.out_epa, o.out_raw, o.out_lin
   FROM hourly i JOIN oh o USING (location_id, utc_time) JOIN sites s USING (location_id) WHERE i.location_type = 'Indoor'")
say("indoor hours with an outdoor reference: ", g("SELECT count(*) AS n FROM ih")$n)

# ---- A. night-time infiltration by season, three versions of the readings --------------------------------------------------
q("CREATE TABLE night AS SELECT location_id, region, date, CASE WHEN month(date) IN (11, 12, 1, 2, 3) THEN 'cold' WHEN month(date) BETWEEN 5 AND 9 THEN 'warm' END AS season,
     avg(in_epa) AS in_epa, avg(out_epa) AS out_epa, avg(in_raw) AS in_raw, avg(out_raw) AS out_raw, avg(in_lin) AS in_lin, avg(out_lin) AS out_lin
   FROM ih WHERE hr BETWEEN 0 AND 5 AND in_epa IS NOT NULL AND out_epa IS NOT NULL AND in_raw IS NOT NULL AND out_raw IS NOT NULL GROUP BY location_id, region, date HAVING count(*) >= 4")
ns <- g("SELECT location_id, region, season, count(*) AS nights, regr_slope(in_epa, out_epa) AS b_epa, regr_slope(in_raw, out_raw) AS b_raw, regr_slope(in_lin, out_lin) AS b_lin,
           stddev_samp(out_epa) AS sd_epa, stddev_samp(out_raw) AS sd_raw, median(out_raw) AS out_raw_median, median(in_raw) AS in_raw_median, avg(CASE WHEN in_raw < 1 THEN 1.0 ELSE 0.0 END) AS share_in_raw_under_1
         FROM night WHERE season IS NOT NULL GROUP BY location_id, region, season HAVING count(*) >= %d", MIN_NIGHTS)
ns <- ns[ns$sd_epa >= 1 & ns$sd_raw >= 1, ]; ver <- c("EPA correction (paper)" = "b_epa", "raw readings" = "b_raw", "straight-line correction" = "b_lin")
w <- merge(ns[ns$season == "cold", ], ns[ns$season == "warm", ], by = c("location_id", "region"), suffixes = c("_c", "_w"))
okv <- function(v) is.finite(v) & v >= -0.2 & v <= 1.5
tA <- do.call(rbind, lapply(names(ver), function(n) { v <- ver[[n]]; z <- w[okv(w[[paste0(v, "_c")]]) & okv(w[[paste0(v, "_w")]]), ]; z$dm <- z[[paste0(v, "_w")]] - z[[paste0(v, "_c")]]
  do.call(rbind, lapply(split(z, z$region), function(r) { tt <- t.test(r$dm); data.frame(readings = n, region = r$region[1], homes = nrow(r), cold_median = round(median(r[[paste0(v, "_c")]]), 3), warm_median = round(median(r[[paste0(v, "_w")]]), 3),
    change_mean = sprintf("%.3f (%.3f to %.3f)", mean(r$dm), tt$conf.int[1], tt$conf.int[2]), pct_homes_rising = round(100 * mean(r$dm > 0)), row.names = NULL) })) }))
cat("\nA. Night-time infiltration, cold to warm season in the same homes, under three versions of the readings:\n"); print(tA, row.names = FALSE); write.csv(tA, file.path(odir, "raw_seasonal_by_region.csv"), row.names = FALSE)
tA2 <- do.call(rbind, lapply(names(ver), function(n) { v <- ver[[n]]; z <- w[okv(w[[paste0(v, "_c")]]) & okv(w[[paste0(v, "_w")]]), ]; z$dm <- z[[paste0(v, "_w")]] - z[[paste0(v, "_c")]]; z$eur <- z$region == "Europe"
  s <- summary(lm(dm ~ eur, z))$coefficients["eurTRUE", ]; zz <- z[z$share_in_raw_under_1_c < 0.05 & z$share_in_raw_under_1_w < 0.05, ]; s2 <- summary(lm(dm ~ eur, zz))$coefficients["eurTRUE", ]
  data.frame(readings = n, europe_minus_na = sprintf("%.3f (%.3f to %.3f), p=%.2g", s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2], s[4]), homes = nrow(z),
             homes_with_few_raw_indoor_readings_under_1 = sprintf("%.3f (%.3f to %.3f), n=%d", s2[1], s2[1] - 1.96 * s2[2], s2[1] + 1.96 * s2[2], nrow(zz))) }))
cat("\n   Europe minus North America in that change:\n"); print(tA2, row.names = FALSE); write.csv(tA2, file.path(odir, "raw_seasonal_difference.csv"), row.names = FALSE)
cat("   median raw night-time readings (cold / warm): outdoor", paste(tapply(ns$out_raw_median, list(ns$region, ns$season), function(v) round(median(v), 1)), collapse = " | "), "; indoor", paste(tapply(ns$in_raw_median, list(ns$region, ns$season), function(v) round(median(v), 1)), collapse = " | "),
    " (order: Europe cold, North America cold, Europe warm, North America warm)\n")
say("part A done")

# ---- B. hourly episodes in both regions -----------------------------------------------------------------------------------
dd <- g("SELECT location_id, region, date, avg(out_epa) AS out_epa FROM ih WHERE in_epa IS NOT NULL AND out_epa IS NOT NULL AND month(date) BETWEEN 5 AND 9 GROUP BY location_id, region, date HAVING count(*) >= 18")
dd$date <- as.Date(dd$date); dd <- dd[order(dd$location_id, dd$date), ]; hi <- dd[dd$out_epa >= HIGH_DAY, ]
ep <- do.call(rbind, lapply(split(hi, hi$location_id), function(z) { s <- c(TRUE, diff(z$date) > 3); data.frame(location_id = z$location_id[s], region = z$region[s], start = z$date[s]) }))
ep$ep <- seq_len(nrow(ep)); ep$w0 <- ep$start - PRE_DAYS; ep$w1 <- ep$start + 3; say(nrow(ep), " home-episodes with a warm-season day of ", HIGH_DAY, " ug/m3 or more: ", paste(names(table(ep$region)), table(ep$region), collapse = ", "))
mf <- file.path(rdir, "maiac", "home_day_maiac.csv.gz"); ep$maiac <- "no MAIAC file"
if (file.exists(mf)) { m <- read.csv(mf, stringsAsFactors = FALSE)[, c("location_id", "date", "n_5km", "smoke_frac_5km")]; m$date <- as.Date(m$date); m <- m[is.finite(m$n_5km) & m$n_5km > 0 & is.finite(m$smoke_frac_5km), ]
  key <- paste(m$location_id, m$date); sk <- key[m$smoke_frac_5km > 0]
  hit <- function(set) Reduce(`|`, lapply(0:2, function(k) paste(ep$location_id, ep$start + k) %in% set)); ep$maiac <- ifelse(hit(sk), "MAIAC smoke in first 3 days", ifelse(hit(key), "valid retrieval, no smoke", "no valid retrieval")) }
dbWriteTable(con, "ep", ep[, c("ep", "location_id", "w0", "w1")], overwrite = TRUE)
hw <- g("SELECT e.ep, h.utc_time, h.hr, h.in_epa, h.out_epa, h.in_raw, h.out_raw, h.co2x, h.temp FROM ih h JOIN ep e ON h.location_id = e.location_id AND h.date BETWEEN e.w0 AND e.w1 ORDER BY e.ep, h.utc_time")
hw$utc_time <- as.POSIXct(hw$utc_time, tz = "UTC"); say(nrow(hw), " hours in the episode windows")
one <- function(w, inv, outv, arrive, clean) { tt <- seq(min(w$utc_time), max(w$utc_time), by = 3600); m <- match(tt, w$utc_time)
  cin <- w[[inv]][m]; cout <- w[[outv]][m]; hr <- w$hr[m]; co2 <- w$co2x[m]; tmp <- w$temp[m]; hr[is.na(hr)] <- (as.integer(format(tt[is.na(hr)], "%H")))
  i <- which(!is.na(cout)); if (length(i) < 100) return(NULL); cout_f <- approx(i, cout[i], seq_along(cout), rule = 2)$y
  ar <- which(cout >= arrive & seq_along(cout) > PRE_DAYS * 24 - 48)[1]; if (is.na(ar) || ar < 200) return(NULL)
  pre <- cout[max(1, ar - 12):(ar - 1)]; if (sum(!is.na(pre)) < 6 || median(pre, na.rm = TRUE) >= clean) return(NULL)
  tr <- 2:(ar - 24); tr <- tr[!is.na(cin[tr]) & !is.na(cin[tr - 1]) & !is.na(cout[tr]) & cout[tr] < clean]; if (length(tr) < MIN_TRAIN) return(NULL)
  f <- tryCatch(lm.fit(cbind(cin[tr - 1], cout[tr], 1), cin[tr])$coefficients, error = function(e) NULL); if (is.null(f) || any(!is.finite(f)) || f[1] <= 0 || f[1] >= 0.99 || f[2] <= 0) return(NULL)
  s0 <- ar - 24; if (is.na(cin[s0])) return(NULL); idx <- s0:min(length(tt), ar + 48); pred <- numeric(length(idx)); pred[1] <- cin[s0]
  for (j in 2:length(idx)) pred[j] <- f[1] * pred[j - 1] + f[2] * cout_f[idx[j]] + f[3]
  base <- function(v) { b <- tapply(v[tr], hr[tr], mean, na.rm = TRUE); v[idx] - b[as.character(hr[idx])] }
  ev <- (ar + 6):min(length(tt), ar + 48); ev <- ev[!is.na(cin[ev]) & !is.na(cin[ev - 1]) & !is.na(cout[ev])]
  g2 <- if (length(ev) >= 24) tryCatch(lm.fit(cbind(cin[ev - 1], cout[ev], 1), cin[ev])$coefficients, error = function(e) rep(NA, 3)) else rep(NA, 3)
  list(h = data.frame(rel = idx - ar, out = cout[idx], obs = cin[idx], pred = pred, co2 = base(co2), temp = base(tmp)),
       p = data.frame(a_pre = f[1], b_pre = f[2], a_ev = g2[1], b_ev = g2[2], peak_out = max(cout[ar:min(length(tt), ar + 48)], na.rm = TRUE))) }
boot <- function(v, e) { m <- tapply(v, e, mean, na.rm = TRUE); m <- m[is.finite(m)]; if (length(m) < 10) return(c(NA, NA, NA, length(m))); set.seed(1); b <- replicate(500, mean(sample(m, replace = TRUE))); c(mean(m), quantile(b, c(0.025, 0.975)), length(m)) }
pc <- function(b) if (is.na(b[1])) NA else sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * (exp(b[1]) - 1), 100 * (exp(b[2]) - 1), 100 * (exp(b[3]) - 1)); nm <- function(b, f = "%.0f (%.0f to %.0f)") if (is.na(b[1])) NA else sprintf(f, b[1], b[2], b[3])
run <- function(inv, outv, label, arrive, clean, big) { res <- lapply(split(hw, hw$ep), function(w) tryCatch(one(w, inv, outv, arrive, clean), error = function(e) NULL)); res <- res[!vapply(res, is.null, TRUE)]; if (length(res) < 10) return(NULL)
  H <- do.call(rbind, Map(function(r, e) cbind(ep = as.integer(e), r$h), res, names(res))); P <- do.call(rbind, Map(function(r, e) cbind(ep = as.integer(e), r$p), res, names(res))); P <- merge(P, ep[, c("ep", "region", "maiac")], by = "ep")
  H$lr <- log(pmax(H$obs, 0.5) / pmax(H$pred, 0.5)); j <- match(H$ep, P$ep); H$region <- P$region[j]; H$maiac <- P$maiac[j]; H$peak <- ifelse(P$peak_out[j] > big, paste("peak over", BIG), paste0("peak ", HIGH_DAY, "-", BIG))
  H$win <- cut(H$rel, c(-25, -1, 5, 23, 48), labels = c("24 h before arrival", "hours 0-5", "hours 6-23", "hours 24-48"))
  tab <- function(by) do.call(rbind, lapply(split(H, list(H$region, H[[by]], H$win), drop = TRUE), function(z) { b <- boot(z$lr, z$ep); if (b[4] < 10) return(NULL); bc <- boot(z$co2, z$ep); bt <- boot(z$temp, z$ep)
    data.frame(readings = label, region = z$region[1], group = z[[by]][1], window = z$win[1], episodes = b[4], median_outdoor = round(median(z$out, na.rm = TRUE), 1), median_indoor_observed = round(median(z$obs, na.rm = TRUE), 1), median_indoor_predicted = round(median(z$pred, na.rm = TRUE), 1),
               observed_vs_predicted = pc(b), co2_ppm_vs_same_hour_before = nm(bc), indoor_temp_c_vs_same_hour_before = nm(bt, "%.2f (%.2f to %.2f)"), row.names = NULL) }))
  P$loss_pre <- -log(P$a_pre); P$loss_ev <- -log(pmax(P$a_ev, 1e-3)); P$finf_pre <- P$b_pre / (1 - P$a_pre); P$finf_ev <- P$b_ev / (1 - P$a_ev); P <- P[is.finite(P$a_ev) & P$a_ev > 0 & P$a_ev < 0.99, ]
  tp <- do.call(rbind, lapply(split(P, P$region), function(z) data.frame(readings = label, region = z$region[1], episodes_with_both_fits = nrow(z), loss_rate_per_h_before = round(median(z$loss_pre), 3), loss_rate_per_h_during = round(median(z$loss_ev), 3),
    infiltration_before = round(median(z$finf_pre), 3), infiltration_during = round(median(z$finf_ev), 3), pct_episodes_lower_infiltration_during = round(100 * mean(z$finf_ev < z$finf_pre)))))
  list(peak = tab("peak"), maiac = tab("maiac"), tp = tp, n = table(P$region)) }
r1 <- run("in_epa", "out_epa", "EPA-corrected", ARRIVE, CLEAN, BIG); r2 <- run("in_raw", "out_raw", "raw readings", ARRIVE / 0.524, CLEAN / 0.524, BIG / 0.524)   # raw thresholds scaled to about the same air
ord <- function(t) t[order(t$readings, t$region, t$group, t$window), ]
for (r in list(r1, r2)) if (!is.null(r)) { cat("\nB.", r$peak$readings[1], ": observed indoor PM2.5 against the mass-balance prediction, by region and episode peak:\n"); print(ord(r$peak)[, -1], row.names = FALSE)
  cat("\n   Mass-balance terms before (clean hours) and during (hours 6-48):\n"); print(r$tp[, -1], row.names = FALSE) }
if (!is.null(r1)) { cat("\n   EPA-corrected, by whether MAIAC saw smoke at the home in the first three days:\n"); print(ord(r1$maiac)[, -1], row.names = FALSE); write.csv(ord(r1$maiac), file.path(odir, "episodes_both_regions_maiac.csv"), row.names = FALSE)
  write.csv(rbind(ord(r1$peak), if (!is.null(r2)) ord(r2$peak)), file.path(odir, "episodes_both_regions_windows.csv"), row.names = FALSE); write.csv(rbind(r1$tp, if (!is.null(r2)) r2$tp), file.path(odir, "episodes_both_regions_parameters.csv"), row.names = FALSE) }
say("done. Files in ", odir); options(op)
