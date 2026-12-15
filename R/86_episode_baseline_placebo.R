# 86_episode_baseline_placebo.R
# Script 80 found that, in North American AirGradient homes, indoor PM2.5 was already below the mass-balance prediction in
# the day BEFORE a pollution episode arrived (EPA-corrected -16%; raw readings -29%). A gap during the episode that is no
# larger than the gap before it is not evidence of a household response. Two checks, both regions, EPA-corrected and raw:
#   1. Change from each episode's own pre-arrival offset: mean log(observed / predicted) in each window minus the same in
#      the 24 h before arrival, per episode, averaged with a bootstrap over homes.
#   2. Placebo episodes: the same model run in the same homes at times with no episode (warm season, 7-28 days before or
#      after a real episode, at the same hour of day as the real arrival, outdoor PM2.5 below the arrival threshold
#      throughout the 24 h before and 48 h after). Any "response" there comes from the method (for example the fitted
#      model drifting as it runs forward), not from the episode. Real minus placebo is the estimate that remains.
# Episode rules, thresholds and the mass balance are those of script 80 (part B).
# Inputs : data/parquet/*.parquet, ag_sites.csv, co2/co2_network_offset_by_month.csv
# Outputs: data/derived/airexchange/episodes_baseline_placebo.csv
# Needs DBI and duckdb. Runs in about 15-30 minutes.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230)
HIGH_DAY <- 25; BIG <- 50; ARRIVE <- 25; CLEAN <- 15; PRE_DAYS <- 16; MIN_TRAIN <- 120; N_PLACEBO <- 2; NBOOT <- 500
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

# ---- episodes (as script 80) and placebo times ------------------------------------------------------------------------------
dd <- g("SELECT location_id, region, date, avg(out_epa) AS out_epa FROM ih WHERE in_epa IS NOT NULL AND out_epa IS NOT NULL AND month(date) BETWEEN 5 AND 9 GROUP BY location_id, region, date HAVING count(*) >= 18")
dd$date <- as.Date(dd$date); dd <- dd[order(dd$location_id, dd$date), ]; hi <- dd[dd$out_epa >= HIGH_DAY, ]
ep <- do.call(rbind, lapply(split(hi, hi$location_id), function(z) { s <- c(TRUE, diff(z$date) > 3); data.frame(location_id = z$location_id[s], region = z$region[s], start = z$date[s]) }))
ep$ep <- seq_len(nrow(ep)); ep$type <- "episode"; ep$src <- ep$ep
# placebo dates: same home, 7-28 days before or after a real episode, in the warm season, no high day from 3 days before to 3 days after
set.seed(2); hk <- paste(hi$location_id, hi$date); okd <- paste(dd$location_id, dd$date)
pl <- do.call(rbind, lapply(seq_len(nrow(ep)), function(i) { e <- ep[i, ]; cand <- e$start + c(-28:-7, 7:28); cand <- cand[as.integer(format(cand, "%m")) %in% 5:9]
  ok <- vapply(cand, function(d) !any(paste(e$location_id, d + (-3:3)) %in% hk) && all(paste(e$location_id, d + (-1:2)) %in% okd), TRUE); cand <- cand[ok]
  if (!length(cand)) return(NULL); data.frame(location_id = e$location_id, region = e$region, start = cand[sample.int(length(cand), min(N_PLACEBO, length(cand)))], src = e$ep) }))
pl$ep <- nrow(ep) + seq_len(nrow(pl)); pl$type <- "placebo"; ea <- rbind(ep[, c("ep", "location_id", "region", "start", "type", "src")], pl[, c("ep", "location_id", "region", "start", "type", "src")])
ea$w0 <- ea$start - PRE_DAYS; ea$w1 <- ea$start + 3
say(sum(ea$type == "episode"), " episodes and ", sum(ea$type == "placebo"), " placebo windows: ", paste(names(table(ea$region)), table(ea$region), collapse = ", "))
dbWriteTable(con, "ep", ea[, c("ep", "location_id", "w0", "w1")], overwrite = TRUE)
hw <- g("SELECT e.ep, h.utc_time, h.hr, h.in_epa, h.out_epa, h.in_raw, h.out_raw FROM ih h JOIN ep e ON h.location_id = e.location_id AND h.date BETWEEN e.w0 AND e.w1 ORDER BY e.ep, h.utc_time")
hw$utc_time <- as.POSIXct(hw$utc_time, tz = "UTC"); hws <- split(hw, hw$ep); say(nrow(hw), " hours in the windows")

# mass balance as script 80; for a placebo the "arrival" is forced to the real episode's arrival hour of day on the placebo date
one <- function(w, inv, outv, arrive, clean, force_t = NULL) { tt <- seq(min(w$utc_time), max(w$utc_time), by = 3600); m <- match(tt, w$utc_time)
  cin <- w[[inv]][m]; cout <- w[[outv]][m]; hr <- w$hr[m]
  i <- which(!is.na(cout)); if (length(i) < 100) return(NULL); cout_f <- approx(i, cout[i], seq_along(cout), rule = 2)$y
  if (is.null(force_t)) { ar <- which(cout >= arrive & seq_along(cout) > PRE_DAYS * 24 - 48)[1]; if (is.na(ar) || ar < 200) return(NULL) } else {
    ar <- which(tt >= force_t)[1]; if (is.na(ar) || ar < 200) return(NULL); post <- cout[ar:min(length(tt), ar + 48)]; if (any(post >= arrive, na.rm = TRUE)) return(NULL) }
  pre <- cout[max(1, ar - 12):(ar - 1)]; if (sum(!is.na(pre)) < 6 || median(pre, na.rm = TRUE) >= clean) return(NULL)
  tr <- 2:(ar - 24); tr <- tr[!is.na(cin[tr]) & !is.na(cin[tr - 1]) & !is.na(cout[tr]) & cout[tr] < clean]; if (length(tr) < MIN_TRAIN) return(NULL)
  f <- tryCatch(lm.fit(cbind(cin[tr - 1], cout[tr], 1), cin[tr])$coefficients, error = function(e) NULL); if (is.null(f) || any(!is.finite(f)) || f[1] <= 0 || f[1] >= 0.99 || f[2] <= 0) return(NULL)
  s0 <- ar - 24; if (is.na(cin[s0])) return(NULL); idx <- s0:min(length(tt), ar + 48); pred <- numeric(length(idx)); pred[1] <- cin[s0]
  for (j in 2:length(idx)) pred[j] <- f[1] * pred[j - 1] + f[2] * cout_f[idx[j]] + f[3]
  list(h = data.frame(rel = idx - ar, out = cout[idx], obs = cin[idx], pred = pred), t_arrive = tt[ar], peak = max(cout[ar:min(length(tt), ar + 48)], na.rm = TRUE)) }
win <- function(H) cut(H$rel, c(-25, -1, 5, 23, 48), labels = c("before", "h0_5", "h6_23", "h24_48"))
summ1 <- function(r) { H <- r$h; H$lr <- log(pmax(H$obs, 0.5) / pmax(H$pred, 0.5)); H$win <- win(H); m <- tapply(H$lr, H$win, mean, na.rm = TRUE); m }
run <- function(inv, outv, label, arrive, clean, big) {
  E <- lapply(as.character(ea$ep[ea$type == "episode"]), function(k) tryCatch(one(hws[[k]], inv, outv, arrive, clean), error = function(e) NULL)); names(E) <- ea$ep[ea$type == "episode"]; E <- E[!vapply(E, is.null, TRUE)]
  ta <- vapply(E, function(r) as.numeric(r$t_arrive), 0); pk <- vapply(E, `[[`, 0, "peak")
  pz <- ea[ea$type == "placebo" & as.character(ea$src) %in% names(E), ]
  Pl <- lapply(seq_len(nrow(pz)), function(i) { s <- as.character(pz$src[i]); t_real <- as.POSIXct(ta[[s]], origin = "1970-01-01", tz = "UTC")
    ft <- as.POSIXct(paste(pz$start[i], format(t_real, "%H:00:00")), tz = "UTC"); tryCatch(one(hws[[as.character(pz$ep[i])]], inv, outv, arrive, clean, ft), error = function(e) NULL) }); names(Pl) <- pz$ep; Pl <- Pl[!vapply(Pl, is.null, TRUE)]
  row <- function(lst, type) { if (!length(lst)) return(NULL); M <- do.call(rbind, lapply(lst, summ1)); d <- data.frame(ep = as.integer(names(lst)), type = type, M, check.names = FALSE); d }
  R <- rbind(row(E, "episode"), row(Pl, "placebo")); R <- merge(R, ea[, c("ep", "location_id", "region", "src")], by = "ep")
  R$peak <- ifelse(R$type == "episode", pk[as.character(R$ep)], pk[as.character(R$src)]); R$group <- ifelse(R$peak > big, paste("peak over", BIG), paste0("peak ", HIGH_DAY, "-", BIG))
  out <- list(); set.seed(1)
  for (rg in unique(R$region)) for (gp in c("all episodes", paste("peak over", BIG))) { z <- R[R$region == rg & (gp == "all episodes" | R$group == gp), ]
    for (wn in c("h0_5", "h6_23", "h24_48")) { z$d <- z[[wn]] - z$before; zz <- z[is.finite(z$d), ]; e <- zz[zz$type == "episode", ]; p <- zz[zz$type == "placebo", ]; if (nrow(e) < 10 || nrow(p) < 10) next
      he <- tapply(e$d, e$location_id, mean); hp <- tapply(p$d, p$location_id, mean); lv <- tapply(e[[wn]], e$location_id, mean); lb <- tapply(e$before, e$location_id, mean)
      bs <- replicate(NBOOT, { a <- sample(names(he), replace = TRUE); b <- sample(names(hp), replace = TRUE); c(mean(he[a]), mean(hp[b]), mean(he[a]) - mean(hp[b])) })
      pc <- function(v, b) sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * (exp(v) - 1), 100 * (exp(quantile(b, 0.025)) - 1), 100 * (exp(quantile(b, 0.975)) - 1))
      out[[length(out) + 1]] <- data.frame(readings = label, region = rg, episodes = gp, window = sub("h", "hours ", sub("_", "-", wn)), n_episodes = nrow(e), n_placebo = nrow(p),
        before_arrival = sprintf("%.0f%%", 100 * (exp(mean(lb)) - 1)), during = sprintf("%.0f%%", 100 * (exp(mean(lv)) - 1)),
        change_from_own_before = pc(mean(he), bs[1, ]), placebo_change = pc(mean(hp), bs[2, ]), episode_minus_placebo = pc(mean(he) - mean(hp), bs[3, ])) } }
  do.call(rbind, out) }
r1 <- run("in_epa", "out_epa", "EPA-corrected", ARRIVE, CLEAN, BIG); say("EPA-corrected done")
r2 <- run("in_raw", "out_raw", "raw readings", ARRIVE / 0.524, CLEAN / 0.524, BIG / 0.524)
tb <- rbind(r1, r2); cat("\nIndoor PM2.5 relative to the mass-balance prediction: change from each episode's own day before arrival, and the same in placebo windows (percent; 95% intervals from resampling homes):\n")
print(tb, row.names = FALSE); write.csv(tb, file.path(odir, "episodes_baseline_placebo.csv"), row.names = FALSE)
say("done. Files in ", odir); options(op)
