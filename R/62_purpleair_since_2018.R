# 62_purpleair_since_2018.R
# Extends the PurpleAir indoor/outdoor pairs (indoor and outdoor PurpleAir within 100 m, built month by month exactly as in
# script 29) back to January 2018, so the 2018 and 2020 smoke seasons are included, and asks whether homes protect
# themselves better over time.
#   1. Pairs for 2018-2021 added to the same monthly cache as script 29 (purpleair_same_period/hourly_v2); months already
#      there are not rebuilt.
#   2. Home-days for 2018 to August 2025 (pa_home_day_2018on.parquet; stays on this computer).
#   3. By year: homes, smoke days, and the bent line at 15 ug/m3 (summer, all days and days up to 80).
#   4. Each smoke episode's response: indoor PM2.5 against the home's own clean-period mass balance (as scripts 59-60),
#      summarised as the mean log(observed/predicted) in hours 6-48 after arrival minus the same in the 24 hours before.
#      Negative = indoor PM2.5 stayed lower than the home's usual behaviour would give.
#   5. Adaptation within homes: for homes with two or more episodes, is the response stronger in later episodes and after
#      more smoke in the previous year? (home fixed effects; peak level adjusted)
# Network composition changes over time, so year-by-year averages mix different homes; the within-home model does not.
# Sensor ageing can also change readings (see the drift analysis, script 06).
#
# Inputs : PurpleAir archive (PA_DIR, default ~/Downloads/PurpleAir_EPA), purpleair_same_period/hourly_v2 (script 29)
# Outputs: data/derived/airexchange/pa2018_{by_year,episodes_by_year,adaptation}.csv (aggregates); pa2018_episode_responses.csv (per episode, stays here)
# Run    : about 30-60 minutes the first time (reading the 2018-2021 archive); reruns reuse the monthly cache.

suppressPackageStartupMessages({ library(DBI); library(duckdb) })
root   <- path.expand("~/Downloads/AirGradient")
pa_dir <- path.expand(Sys.getenv("PA_DIR", "~/Downloads/PurpleAir_EPA"))
rdir <- file.path(root, "data", "derived"); adir <- file.path(rdir, "airexchange")
odir <- file.path(rdir, "purpleair_same_period"); hdir <- file.path(odir, "hourly_v2")
dir.create(hdir, recursive = TRUE, showWarnings = FALSE)
start_d <- as.Date("2018-01-01"); end_build <- as.Date("2021-12-01"); end_d <- as.Date("2025-08-31"); max_m <- 100
CAP <- 1000; HIGH_DAY <- 35; EXTREME <- 80; ARRIVE <- 35; CLEAN <- 20; PRE_DAYS <- 16; MIN_TRAIN <- 120; MIN_HOMES <- 20
op <- options(width = 220); t0 <- Sys.time(); say <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

con <- dbConnect(duckdb())
q <- function(s) invisible(dbExecute(con, s)); g <- function(s) dbGetQuery(con, s)
q("CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
q("CREATE MACRO ab(a, b) AS CASE
   WHEN a IS NULL THEN b WHEN b IS NULL THEN a
   WHEN abs(a - b) > 5 AND abs(a - b) / greatest((a + b) / 2, 0.01) > 0.7 THEN NULL
   ELSE (a + b) / 2 END")
NAMES <- "['ts','lon','lat','elev','st','cnt','v','note']"
src <- function(ym, io, var) { f <- file.path(pa_dir, sprintf("%s_purpleair_conus_%s_%s.txt", ym, io, var)); if (file.exists(f)) f else NA }
# timestamps are read as text and parsed directly (all are UTC, written as ...-0000), so no time-zone extension is needed
rcsv <- function(f) sprintf("read_csv('%s', delim='\\t', header=true, names=%s, types={'ts': 'VARCHAR'}, ignore_errors=true)", f, NAMES)
rd <- function(f) sprintf("(SELECT st, date_trunc('hour', strptime(left(ts, 19), '%%Y-%%m-%%dT%%H:%%M:%%S')) AS h, avg(v) AS v
  FROM %s WHERE v IS NOT NULL GROUP BY 1, 2)", rcsv(f))

# ---- 1. hourly pairs, month by month (cached) ----------------------------------------------------
for (m in format(seq(start_d, end_build, by = "month"), "%Y_%m")) {
  out <- file.path(hdir, paste0(m, ".parquet")); if (file.exists(out)) next
  need <- list(); for (io in c("indoor", "outdoor")) for (v in c("humidity", "pm25_cf_1_a", "pm25_cf_1_b")) need[[paste(io, v)]] <- src(m, io, v)
  if (any(is.na(unlist(need[c("indoor humidity", "indoor pm25_cf_1_a", "outdoor humidity", "outdoor pm25_cf_1_a")])))) {
    cat(m, "missing files, skipped\n"); next }
  for (io in c("indoor", "outdoor"))      # stations and their coordinates this month
    q(sprintf("CREATE OR REPLACE TEMP TABLE st_%s AS SELECT st, median(lon) lon, median(lat) lat
               FROM %s WHERE lon IS NOT NULL GROUP BY st", io, rcsv(need[[paste(io, "humidity")]])))
  q(sprintf("CREATE OR REPLACE TEMP TABLE pr AS
    WITH c AS (SELECT i.st AS ist, o.st AS ost, i.lon, i.lat,
                 6371000 * 2 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) +
                   cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
               FROM st_indoor i JOIN st_outdoor o
                 ON o.lat BETWEEN i.lat - 0.0015 AND i.lat + 0.0015 AND o.lon BETWEEN i.lon - 0.002 AND i.lon + 0.002)
    SELECT ist, arg_min(ost, m) AS ost, any_value(lon) AS lon, any_value(lat) AS lat, min(m) AS m
    FROM c WHERE m <= %d GROUP BY ist", max_m))
  npair <- g("SELECT count(*) n FROM pr")$n
  if (npair == 0) { cat(m, "no pairs\n"); next }
  for (io in c("indoor", "outdoor")) {
    key <- if (io == "indoor") "ist" else "ost"; b <- need[[paste(io, "pm25_cf_1_b")]]
    bj <- if (is.na(b)) "" else sprintf("LEFT JOIN (SELECT * FROM %s WHERE st IN (SELECT %s FROM pr)) b USING (st, h)", rd(b), key)
    q(sprintf("CREATE OR REPLACE TEMP TABLE h_%s AS
      SELECT a.st, a.h, ab(a.v, %s) AS raw, epa(ab(a.v, %s), r.v) AS pm
      FROM (SELECT * FROM %s WHERE st IN (SELECT %s FROM pr)) a %s
      JOIN (SELECT * FROM %s WHERE st IN (SELECT %s FROM pr)) r USING (st, h)",
      io, if (is.na(b)) "NULL" else "b.v", if (is.na(b)) "NULL" else "b.v",
      rd(need[[paste(io, "pm25_cf_1_a")]]), key, bj, rd(need[[paste(io, "humidity")]]), key))
  }
  q(sprintf("COPY (SELECT p.ist AS in_st, p.ost AS out_st, p.lon, p.lat, p.m AS dist_m, i.h, i.pm AS in_pm, o.pm AS out_pm,
                   i.raw AS in_raw, o.raw AS out_raw
            FROM pr p JOIN h_indoor i ON i.st = p.ist LEFT JOIN h_outdoor o ON o.st = p.ost AND o.h = i.h
            WHERE i.pm IS NOT NULL) TO '%s.tmp' (FORMAT parquet)", out))
  file.rename(paste0(out, ".tmp"), out)                     # only complete months land in the cache
  n <- g(sprintf("SELECT count(*) n, count(DISTINCT in_st) homes FROM read_parquet('%s')", out))
  cat(sprintf("%s: %d pairs, %d homes with data, %s indoor hours\n", m, npair, n$homes, format(n$n, big.mark = ",")))
}

say("monthly pairs ready")

# ---- 2. home-days 2018 to August 2025 -------------------------------------------------------------------------------------
hd_file <- file.path(odir, "pa_home_day_2018on.parquet")
if (!file.exists(hd_file)) q(sprintf("COPY (
  WITH x AS (SELECT in_st, lon, lat, h + to_hours(CAST(round(lon / 15) AS INTEGER)) AS lt, in_pm, out_pm, in_raw, out_raw FROM read_parquet('%s/*.parquet')
             WHERE in_raw <= %d AND (out_raw IS NULL OR out_raw <= %d))
  SELECT in_st AS location_id, CAST(lt AS DATE) AS date,
    CASE WHEN count(in_pm) >= 18 THEN avg(in_pm) END AS in_pm, CASE WHEN count(out_pm) >= 18 THEN avg(out_pm) END AS out_pm,
    CASE WHEN count(in_raw) >= 18 THEN avg(in_raw) END AS in_raw, CASE WHEN count(out_raw) >= 18 THEN avg(out_raw) END AS out_raw
  FROM x GROUP BY in_st, CAST(lt AS DATE) HAVING CAST(lt AS DATE) BETWEEN DATE '%s' AND DATE '%s') TO '%s' (FORMAT parquet)", hdir, CAP, CAP, start_d, end_d, hd_file))
pa <- g(sprintf("SELECT * FROM read_parquet('%s') WHERE in_pm IS NOT NULL AND out_pm IS NOT NULL AND in_pm BETWEEN -5 AND %d AND out_pm BETWEEN -5 AND %d", hd_file, CAP, CAP))
pa$date <- as.Date(pa$date); pa$year <- as.integer(format(pa$date, "%Y")); mo <- as.integer(format(pa$date, "%m")); pa$warm <- mo %in% 5:9
say(format(nrow(pa), big.mark = ","), " home-days in ", length(unique(pa$location_id)), " homes")

fe <- function(df, y, X) { ok <- complete.cases(df[[y]], X); df <- df[ok, , drop = FALSE]; X <- X[ok, , drop = FALSE]
  keep <- df$location_id %in% names(which(table(df$location_id) >= 20)); df <- df[keep, , drop = FALSE]; X <- X[keep, , drop = FALSE]; if (length(unique(df$location_id)) < MIN_HOMES) return(NULL)
  dm <- function(v) v - ave(v, df$location_id); Xd <- apply(X, 2, dm); Y <- dm(df[[y]]); if (any(apply(Xd, 2, sd) == 0)) return(NULL)
  XtXi <- tryCatch(solve(crossprod(Xd)), error = function(e) NULL); if (is.null(XtXi)) return(NULL); b <- as.vector(XtXi %*% crossprod(Xd, Y)); u <- as.vector(Y - Xd %*% b)
  S <- rowsum(Xd * u, df$location_id); G <- nrow(S); V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi; names(b) <- colnames(X); list(b = b, se = sqrt(diag(V)), homes = G, n = nrow(df)) }
ci <- function(e, s) sprintf("%.3f (%.3f to %.3f)", e, e - 1.96 * s, e + 1.96 * s)

# ---- 3. by year ----------------------------------------------------------------------------------------------------------
t3 <- do.call(rbind, lapply(sort(unique(pa$year)), function(y) { z <- pa[pa$year == y & pa$warm, ]; if (!nrow(z)) return(NULL)
  b <- function(zz) { f <- fe(zz, "in_pm", cbind(out = zz$out_pm, above = pmax(zz$out_pm - 15, 0))); if (is.null(f) || sum(zz$out_pm > 15) < 100) return(c(NA, NA)); c(ci(f$b[1], f$se[1]), sprintf("%.0f%%", 100 * f$b[2] / f$b[1])) }
  a <- b(z); a80 <- b(z[z$out_pm <= EXTREME, ])
  data.frame(year = y, homes = length(unique(z$location_id)), home_days = nrow(z), days_above_35 = sum(z$out_pm > 35), days_above_80 = sum(z$out_pm > EXTREME),
             slope_below_15 = a[1], change_above_15_all_days = a[2], change_above_15_days_up_to_80 = a80[2]) }))
cat("\n3. Summer (May-Sep) by year, PurpleAir pairs, EPA-corrected (within homes):\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(adir, "pa2018_by_year.csv"), row.names = FALSE)

# ---- 4. episode responses ------------------------------------------------------------------------------------------------
pa <- pa[order(pa$location_id, pa$date), ]; hi <- pa[pa$out_pm >= HIGH_DAY, c("location_id", "date", "out_pm")]   # all seasons; cold-season episodes serve as a non-smoke comparison in script 67
ep <- do.call(rbind, lapply(split(hi, hi$location_id), function(z) { s <- c(TRUE, diff(z$date) > 3); data.frame(location_id = z$location_id[s], start = z$date[s]) }))
ep$ep <- seq_len(nrow(ep)); ep$w0 <- ep$start - PRE_DAYS - 1; ep$w1 <- ep$start + 4; say(nrow(ep), " home-episodes with a day of ", HIGH_DAY, " ug/m3 or more")
hot <- pa[pa$out_pm >= HIGH_DAY, c("location_id", "date")]; ep$prior_smoke_days <- mapply(function(id, d) sum(hot$location_id == id & hot$date >= d - 365 & hot$date <= d - 4), ep$location_id, ep$start)
dbWriteTable(con, "ep", ep[, c("ep", "location_id", "w0", "w1")], overwrite = TRUE)
hw <- g(sprintf("SELECT e.ep, h.h AS utc_time, avg(h.in_pm) AS in_pm, avg(h.out_pm) AS out_pm FROM read_parquet('%s/*.parquet') h JOIN ep e ON h.in_st = e.location_id AND CAST(h.h AS DATE) BETWEEN e.w0 AND e.w1
                 WHERE h.in_raw <= %d AND (h.out_raw IS NULL OR h.out_raw <= %d) GROUP BY e.ep, h.h ORDER BY e.ep, h.h", hdir, CAP, CAP))
hw$utc_time <- as.POSIXct(hw$utc_time, tz = "UTC"); say(nrow(hw), " hours in the episode windows")
one <- function(w) { tt <- seq(min(w$utc_time), max(w$utc_time), by = 3600); m <- match(tt, w$utc_time); cin <- w$in_pm[m]; cout <- w$out_pm[m]
  i <- which(!is.na(cout)); if (length(i) < 100) return(NULL); cout_f <- approx(i, cout[i], seq_along(cout), rule = 2)$y
  ar <- which(cout >= ARRIVE & seq_along(cout) > PRE_DAYS * 24)[1]; if (is.na(ar) || ar < 200) return(NULL)
  pre <- cout[max(1, ar - 12):(ar - 1)]; if (sum(!is.na(pre)) < 6 || median(pre, na.rm = TRUE) >= CLEAN) return(NULL)
  tr <- 2:(ar - 24); tr <- tr[!is.na(cin[tr]) & !is.na(cin[tr - 1]) & !is.na(cout[tr]) & cout[tr] < CLEAN]; if (length(tr) < MIN_TRAIN) return(NULL)
  f <- tryCatch(lm.fit(cbind(cin[tr - 1], cout[tr], 1), cin[tr])$coefficients, error = function(e) NULL); if (is.null(f) || any(!is.finite(f)) || f[1] <= 0 || f[1] >= 0.99 || f[2] <= 0) return(NULL)
  s0 <- ar - 24; if (is.na(cin[s0])) return(NULL); idx <- s0:min(length(tt), ar + 96); pred <- numeric(length(idx)); pred[1] <- cin[s0]
  for (j in 2:length(idx)) pred[j] <- f[1] * pred[j - 1] + f[2] * cout_f[idx[j]] + f[3]
  rel <- idx - ar; lr <- log(pmax(cin[idx], 0.5) / pmax(pred, 0.5)); before <- mean(lr[rel < 0], na.rm = TRUE); after <- mean(lr[rel >= 6 & rel <= 48], na.rm = TRUE)
  if (sum(!is.na(lr[rel >= 6 & rel <= 48])) < 12 || !is.finite(before)) return(NULL)
  wm <- function(a, b, v = lr) { k <- rel >= a & rel <= b; if (sum(!is.na(v[k])) < 3) NA else mean(v[k], na.rm = TRUE) }; ev <- rel >= 0 & rel <= 48; co <- cout[idx]
  data.frame(response = after - before, peak = max(cout[ar:min(length(tt), ar + 48)], na.rm = TRUE), finf_clean = f[2] / (1 - f[1]),
             lr_pre = before, lr_0_5 = wm(0, 5), lr_6_12 = wm(6, 12), lr_13_24 = wm(13, 24), lr_25_48 = wm(25, 48), lr_49_96 = wm(49, 96), out_49_96 = wm(49, 96, co),
             out_0_48 = mean(co[ev], na.rm = TRUE), obs_0_48 = mean(cin[idx][ev], na.rm = TRUE), pred_0_48 = mean(pred[ev], na.rm = TRUE), base_in = mean(cin[idx][rel < 0], na.rm = TRUE),
             hours_35 = sum(co[ev] >= ARRIVE, na.rm = TRUE)) }
res <- lapply(split(hw, hw$ep), function(w) tryCatch(one(w), error = function(e) NULL)); res <- res[!vapply(res, is.null, TRUE)]
er <- cbind(ep = as.integer(names(res)), do.call(rbind, res)); er <- merge(ep, er, by = "ep"); er$year <- as.integer(format(er$start, "%Y"))
er$season <- ifelse(as.integer(format(er$start, "%m")) %in% 5:9, "warm", ifelse(as.integer(format(er$start, "%m")) %in% c(11, 12, 1, 2, 3), "cold", "other"))
write.csv(er[, setdiff(names(er), c("ep", "w0", "w1"))], file.path(adir, "pa2018_episode_responses.csv"), row.names = FALSE)   # per episode, all seasons; stays on this computer (scripts 65, 67)
say(nrow(er), " episodes with a usable clean period and arrival")
say(sum(er$season == "warm"), " of them in the warm season (May-Sep), used below"); er <- er[er$season == "warm", ]
boot <- function(v) { v <- v[is.finite(v)]; if (length(v) < 10) return(c(NA, NA, NA)); set.seed(1); b <- replicate(500, mean(sample(v, replace = TRUE))); c(mean(v), quantile(b, c(0.025, 0.975))) }
pc <- function(b) sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * (exp(b[1]) - 1), 100 * (exp(b[2]) - 1), 100 * (exp(b[3]) - 1))
t4 <- do.call(rbind, lapply(sort(unique(er$year)), function(y) { z <- er[er$year == y, ]
  data.frame(year = y, episodes = nrow(z), homes = length(unique(z$location_id)), median_peak = round(median(z$peak)), response_all = pc(boot(z$response)),
             response_peak_over_80 = pc(boot(z$response[z$peak > EXTREME])), clean_period_infiltration = round(median(z$finf_clean), 3)) }))
cat("\n4. Response to smoke by year (indoor PM2.5 relative to the home's usual behaviour, hours 6-48 after arrival, relative to the day before):\n"); print(t4, row.names = FALSE)
write.csv(t4, file.path(adir, "pa2018_episodes_by_year.csv"), row.names = FALSE)

# ---- 5. adaptation within homes ------------------------------------------------------------------------------------------
er <- er[order(er$location_id, er$start), ]; er$order <- ave(er$ep, er$location_id, FUN = seq_along); er$later <- as.numeric(er$order > 1)
er$lpeak <- log(er$peak); er$lfinf <- log(pmax(er$finf_clean, 0.01)); er$prior10 <- er$prior_smoke_days / 10; er$yr <- er$year - 2018
multi <- er[er$location_id %in% names(which(table(er$location_id) >= 2)), ]
fit5 <- function(X, label, y = "response") { df <- multi; df$yy <- df[[y]]; df$location_id <- as.character(df$location_id); f <- NULL
  ok <- complete.cases(df$yy, X) & is.finite(df$yy); df <- df[ok, ]; X <- X[ok, , drop = FALSE]; if (length(unique(df$location_id)) < MIN_HOMES) return(NULL)
  dm <- function(v) v - ave(v, df$location_id); Xd <- apply(X, 2, dm); Y <- dm(df$yy); XtXi <- solve(crossprod(Xd)); b <- as.vector(XtXi %*% crossprod(Xd, Y)); u <- as.vector(Y - Xd %*% b)
  S <- rowsum(Xd * u, df$location_id); G <- nrow(S); V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi; se <- sqrt(diag(V))
  data.frame(model = label, term = colnames(X), homes = G, episodes = nrow(df), pct_change_in_indoor_relative_to_usual = sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * (exp(b) - 1), 100 * (exp(b - 1.96 * se) - 1), 100 * (exp(b + 1.96 * se) - 1)), p = signif(2 * pnorm(-abs(b / se)), 2)) }
t5 <- rbind(fit5(cbind(later_episode = multi$later, log_peak = multi$lpeak), "second and later episodes vs first"),
            fit5(cbind(prior_smoke_days_per_10 = multi$prior10, log_peak = multi$lpeak), "smoke days (35 or more) in the previous year, per 10"),
            fit5(cbind(years_since_2018 = multi$yr, log_peak = multi$lpeak), "calendar trend within homes, per year"),
            fit5(cbind(years_since_2018 = multi$yr), "clean-period infiltration (the 2 weeks before each episode): calendar trend within homes, per year", y = "lfinf"),
            fit5(cbind(later_episode = multi$later), "clean-period infiltration: second and later episodes vs first", y = "lfinf"))
cat("\n5. Adaptation within homes (homes with 2 or more episodes). Smoke response rows: negative = indoor stays lower relative to the home's usual behaviour.\n   Clean-period infiltration rows: negative = the home lets in less outdoor PM2.5 on ordinary days (a general change, not specific to smoke):\n"); if (is.null(t5)) cat("   too few homes with two or more usable episodes\n") else { print(t5, row.names = FALSE); write.csv(t5, file.path(adir, "pa2018_adaptation.csv"), row.names = FALSE) }
say("done. Files in ", adir); options(op)
