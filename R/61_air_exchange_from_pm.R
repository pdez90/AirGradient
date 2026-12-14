# 61_air_exchange_from_pm.R
# Can air exchange be estimated from PM2.5 alone? If so, the large PurpleAir archive (no CO2) can be used to study
# residential ventilation. AirGradient homes measure both, so the method is checked here against CO2-decay air exchange.
#
# Two PM2.5-only quantities per home, cold season (Nov-Mar, when the CO2 decays were measured; script 15):
#   D, the total particle loss rate (per hour) = air exchange + deposition (+ filtration), estimated two ways:
#     D_peak: indoor PM2.5 decay after indoor peaks (cooking, candles) on clean-outdoor hours, as CO2 decays are fitted
#     D_ar  : from a first-order mass balance fitted on clean hours, indoor_t = a x indoor_t-1 + b x outdoor_t + c, D = -ln(a)
#   Finf, the infiltration factor = b / (1 - a), and the entry rate P x AER = Finf x D (P = penetration).
# Checks against CO2 air exchange (AER): rank correlations; implied deposition k = D - AER and penetration P = Finf x D / AER;
# and cross-validated prediction of log AER from PM-only quantities, with folds made of 2-degree squares so that nearby
# homes are never both in training and test. The building-physics model (script 52) is the benchmark.
#
# Inputs : data/parquet/*.parquet, ag_sites.csv, co2/co2_network_offset_by_month.csv (as script 59),
#          ventilation/home_metrics.csv (15), airexchange/home_predicted.csv (52)
# Outputs: data/derived/airexchange/pm_aer_{homes_summary,validation,cv}.csv (aggregates); pm_aer_by_home.csv stays on this computer
# Needs DBI and duckdb.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); dir.create(odir, showWarnings = FALSE)
pq <- file.path(root, "data", "parquet", "*.parquet")
op <- options(width = 230)
CLEAN <- 20; MIN_TRAIN <- 200; PEAK_MIN <- 10; MIN_PEAKS <- 5; MIN_FALL <- 3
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
hm <- read.csv(file.path(rdir, "ventilation", "home_metrics.csv"), stringsAsFactors = FALSE)[, c("location_id", "aer", "n_decays", "finf_cold", "median_income", "median_year_built")]
loc <- g("SELECT location_id, lat, lon FROM sites WHERE location_type = 'Indoor'")
dcf <- file.path(rdir, "ventilation", "co2_decays.csv"); dc <- if (file.exists(dcf)) read.csv(dcf, stringsAsFactors = FALSE)[, c("location_id", "start", "aer")] else NULL
if (!is.null(dc)) dc$date <- as.Date(substr(dc$start, 1, 10))
hh <- g("SELECT location_id, utc_time, in_epa AS cin, out_epa AS cout FROM ih WHERE month(date) IN (11, 12, 1, 2, 3) ORDER BY location_id, utc_time")
hh$utc_time <- as.POSIXct(hh$utc_time, tz = "UTC"); say(nrow(hh), " cold-season indoor hours in ", length(unique(hh$location_id)), " homes")

# ---- per home: loss rate and infiltration from PM2.5 ---------------------------------------------------------------------
per_home <- function(z) { dd <- if (is.null(dc)) NULL else dc[dc$location_id == z$location_id[1], ]; tt <- seq(min(z$utc_time), max(z$utc_time), by = 3600); m <- match(tt, z$utc_time); cin <- z$cin[m]; cout <- z$cout[m]; n <- length(tt)
  if (n < 300) return(NULL)
  # first-order mass balance on clean consecutive hours
  i <- 2:n; i <- i[!is.na(cin[i]) & !is.na(cin[i - 1]) & !is.na(cout[i]) & cout[i] < CLEAN]
  ar <- if (length(i) >= MIN_TRAIN) tryCatch(lm.fit(cbind(cin[i - 1], cout[i], 1), cin[i])$coefficients, error = function(e) rep(NA, 3)) else rep(NA, 3)
  ok_ar <- all(is.finite(ar)) && ar[1] > 0 && ar[1] < 0.99 && ar[2] > 0
  # decays after indoor peaks: a local maximum well above the home's clean baseline, then at least MIN_FALL hours of steady fall with clean outdoor air
  base <- quantile(cin[!is.na(cout) & cout < CLEAN], 0.10, na.rm = TRUE); rates <- numeric(0)
  pk <- which(cin >= base + PEAK_MIN & c(FALSE, cin[-1] > cin[-n]) & c(cin[-n] >= cin[-1], FALSE))
  for (p in pk) { k <- p; while (k < n && k - p < 8 && !is.na(cin[k + 1]) && cin[k + 1] < cin[k] && !is.na(cout[k + 1]) && cout[k + 1] < CLEAN) k <- k + 1
    if (k - p < MIN_FALL) next; y <- cin[p:k] - base; if (any(y <= 0.5)) { j <- which(y <= 0.5)[1] - 1; if (j < MIN_FALL + 1) next; y <- y[1:j] }
    x <- seq_along(y) - 1; f <- lm.fit(cbind(1, x), log(y)); r2 <- 1 - sum(f$residuals^2) / sum((log(y) - mean(log(y)))^2); s <- -f$coefficients[2]
    if (is.finite(r2) && r2 >= 0.9 && s > 0.05 && s < 5) rates <- c(rates, s) }
  # the same mass balance on hours close in time to the home's CO2 decays (within 1 and within 15 days)
  near <- function(W) { if (is.null(dd) || !nrow(dd)) return(c(NA, NA, NA)); day <- as.Date(format(tt, "%Y-%m-%d")); dist <- vapply(day, function(d0) min(abs(as.numeric(d0 - dd$date))), 0)
    j <- i[dist[i] <= W]; if (length(j) < 72) return(c(NA, NA, NA)); f <- tryCatch(lm.fit(cbind(cin[j - 1], cout[j], 1), cin[j])$coefficients, error = function(e) rep(NA, 3))
    if (!all(is.finite(f)) || f[1] <= 0 || f[1] >= 0.99 || f[2] <= 0) return(c(NA, NA, NA)); aw <- median(dd$aer[vapply(dd$date, function(d0) any(abs(as.numeric(day[j] - d0)) <= W), TRUE)])
    c(-log(f[1]), f[2] / (1 - f[1]), aw) }
  n1 <- near(1); n15 <- near(15)
  data.frame(location_id = z$location_id[1], hours = n, D_ar_1d = n1[1], finf_ar_1d = n1[2], aer_1d = n1[3], D_ar_15d = n15[1], finf_ar_15d = n15[2], aer_15d = n15[3], train_hours = length(i), D_ar = if (ok_ar) -log(ar[1]) else NA, finf_ar = if (ok_ar) ar[2] / (1 - ar[1]) else NA,
             peaks = length(rates), D_peak = if (length(rates) >= MIN_PEAKS) median(rates) else NA) }
ph <- do.call(rbind, lapply(split(hh, hh$location_id), function(z) tryCatch(per_home(z), error = function(e) NULL)))
ph$entry_ar <- ph$finf_ar * ph$D_ar; ph$entry_peak <- ph$finf_ar * ph$D_peak
x <- merge(ph, hm, by = "location_id", all.x = TRUE); x <- merge(x, loc, by = "location_id", all.x = TRUE)
pr <- file.path(odir, "home_predicted.csv"); if (file.exists(pr)) { p <- read.csv(pr, stringsAsFactors = FALSE); p <- p[grepl("cold", p$season), c("location_id", "aer_pred")]; x <- merge(x, p, by = "location_id", all.x = TRUE) } else x$aer_pred <- NA
write.csv(x[, setdiff(names(x), c("lat", "lon"))], file.path(odir, "pm_aer_by_home.csv"), row.names = FALSE)
md <- function(v) if (sum(is.finite(v)) >= 5) round(median(v, na.rm = TRUE), 3) else NA
t1 <- data.frame(homes = nrow(x), with_D_ar = sum(is.finite(x$D_ar)), with_D_peak = sum(is.finite(x$D_peak)), median_peaks_per_home = md(x$peaks), with_co2_aer = sum(is.finite(x$aer) & (is.finite(x$D_ar) | is.finite(x$D_peak))),
                 D_ar_per_h = md(x$D_ar), D_peak_per_h = md(x$D_peak), finf_ar = md(x$finf_ar), co2_aer_per_h = md(x$aer))
cat("\n1. PM2.5-only quantities, cold season (medians across homes):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "pm_aer_homes_summary.csv"), row.names = FALSE)

# ---- 2. agreement with CO2 air exchange ----------------------------------------------------------------------------------
sp <- function(a, b) { k <- is.finite(a) & is.finite(b); if (sum(k) < 15) return(c(NA, NA, sum(k))); ct <- suppressWarnings(cor.test(a[k], b[k], method = "spearman")); c(round(ct$estimate, 2), signif(ct$p.value, 2), sum(k)) }
cmp <- list("D_peak: loss rate from indoor peak decays" = x$D_peak, "D_ar: loss rate from the mass balance" = x$D_ar, "Finf: infiltration factor (mass balance)" = x$finf_ar,
            "entry rate Finf x D_peak (= P x AER)" = x$entry_peak, "entry rate Finf x D_ar (= P x AER)" = x$entry_ar, "measured infiltration (script 15, nights)" = x$finf_cold,
            "building-physics model air exchange (script 52)" = x$aer_pred)
t2 <- do.call(rbind, lapply(names(cmp), function(nm) { s <- sp(cmp[[nm]], x$aer); data.frame(quantity = nm, homes = s[3], spearman_with_co2_aer = s[1], p = s[2]) }))
k <- is.finite(x$aer); imp <- data.frame(implied_deposition_k_from_D_peak = md(x$D_peak[k] - x$aer[k]), implied_deposition_k_from_D_ar = md(x$D_ar[k] - x$aer[k]),
  pct_homes_D_peak_below_co2_aer = round(100 * mean(x$D_peak[k] < x$aer[k], na.rm = TRUE)), implied_penetration_P_from_D_peak = md(x$entry_peak[k] / x$aer[k]), implied_penetration_P_from_D_ar = md(x$entry_ar[k] / x$aer[k]))
cat("\n2. Each PM2.5-only quantity against CO2-decay air exchange (rank correlation across homes):\n"); print(t2, row.names = FALSE)
cat("\n   Implied deposition (D minus air exchange, per hour) and penetration (Finf x D / air exchange), medians:\n"); print(imp, row.names = FALSE)
write.csv(t2, file.path(odir, "pm_aer_validation.csv"), row.names = FALSE)
tm <- do.call(rbind, lapply(list(c("whole cold season", "D_ar", "finf_ar", "aer"), c("hours within 15 days of the CO2 decays", "D_ar_15d", "finf_ar_15d", "aer_15d"), c("hours within 1 day of the CO2 decays", "D_ar_1d", "finf_ar_1d", "aer_1d")), function(v) {
  D <- x[[v[2]]]; Fi <- x[[v[3]]]; A <- x[[v[4]]]; k <- is.finite(D) & is.finite(Fi) & is.finite(A); s <- sp(Fi[k] * D[k], A[k])
  data.frame(particle_estimates_from = v[1], homes = sum(k), median_loss_rate_D = md(D[k]), median_infiltration = md(Fi[k]), median_co2_aer = md(A[k]), implied_penetration_P = md(Fi[k] * D[k] / A[k]),
             spearman_entry_rate_with_co2_aer = s[1], p = s[2]) }))
cat("\n   Particle estimates matched in time to the CO2 decays (if P rises towards 0.8-1 with closer matching, the low P comes from comparing different conditions):\n"); print(tm, row.names = FALSE)
write.csv(tm, file.path(odir, "pm_aer_time_matched.csv"), row.names = FALSE)

# ---- 3. cross-validated prediction of CO2 air exchange --------------------------------------------------------------------
cv <- function(form, label) { d <- x[is.finite(x$aer) & x$aer > 0, ]; vars <- all.vars(form)[-1]; d <- d[complete.cases(d[, vars, drop = FALSE]) & is.finite(d$lat), ]
  if (nrow(d) < 40) return(NULL); d$fold <- as.integer(factor(paste(floor(d$lat / 2), floor(d$lon / 2)))); fl <- unique(d$fold); set.seed(1); grp <- sample(rep(1:10, length.out = length(fl)))[match(d$fold, fl)]
  pred <- rep(NA, nrow(d)); for (gi in 1:10) { tr <- grp != gi; if (!any(!tr)) next; f <- lm(form, d[tr, ]); pred[!tr] <- predict(f, d[!tr, ]) }
  y <- log(d$aer); r2 <- 1 - sum((y - pred)^2) / sum((y - mean(y))^2)
  data.frame(predictors = label, homes = nrow(d), cv_r2_log_aer = round(r2, 2), cv_spearman = round(cor(pred, y, method = "spearman"), 2),
             median_abs_error_pct = round(100 * median(abs(exp(pred - y) - 1)), 0)) }
x$lD_peak <- log(x$D_peak); x$lD_ar <- log(x$D_ar); x$lF <- log(pmax(x$finf_ar, 0.01)); x$lpred <- log(x$aer_pred); x$yb <- x$median_year_built; x$linc <- log(x$median_income)
t3 <- do.call(rbind, list(cv(log(aer) ~ 1, "none (the average)"), cv(log(aer) ~ lpred, "building-physics model prediction"), cv(log(aer) ~ yb + linc, "tract year built and income"),
  cv(log(aer) ~ lD_peak, "D_peak"), cv(log(aer) ~ lD_ar + lF, "D_ar and Finf"), cv(log(aer) ~ lD_peak + lF, "D_peak and Finf"), cv(log(aer) ~ lD_peak + lD_ar + lF, "D_peak, D_ar and Finf"),
  cv(log(aer) ~ lD_peak + lD_ar + lF + yb + linc, "PM2.5 quantities + year built and income")))
x_all <- x; full <- complete.cases(x[, c("lD_peak", "lD_ar", "lF", "yb", "linc", "lpred")]) & is.finite(x$aer) & is.finite(x$lat)
x <- x_all[full, ]; t3b <- do.call(rbind, list(cv(log(aer) ~ 1, "none (the average)"), cv(log(aer) ~ lpred, "building-physics model prediction"), cv(log(aer) ~ yb + linc, "tract year built and income"),
  cv(log(aer) ~ lD_peak + lD_ar + lF, "D_peak, D_ar and Finf"), cv(log(aer) ~ lD_peak + lD_ar + lF + yb + linc, "PM2.5 quantities + year built and income"))); x <- x_all
if (!is.null(t3b)) t3b$sample <- "same homes for every model"; t3$sample <- "all homes with these predictors"; t3 <- rbind(t3, t3b)
cat("\n3. Predicting CO2-decay air exchange in homes left out (10 folds of 2-degree squares; log scale):\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "pm_aer_cv.csv"), row.names = FALSE)
say("done. Files in ", odir); options(op)
