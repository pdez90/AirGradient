# 60_purpleair_response.R
# Replication in PurpleAir of the AirGradient findings on how indoor PM2.5 follows outdoor PM2.5 as outdoor levels rise
# (scripts 58 and 59). PurpleAir indoor sensors are paired with an outdoor PurpleAir within 100 m (script 29), so there is
# no spatial mismatch between the indoor home and its outdoor reference. PurpleAir has no CO2, so ventilation cannot be
# separated from particle removal here.
#   1. Slope of indoor on outdoor PM2.5 within homes in outdoor bands (<10, 10-15, 15-35, 35-55, 55-80, 80-150, >150 ug/m3),
#      from a piecewise-linear fit, for AirGradient (EPA-corrected) and PurpleAir (EPA-corrected and raw), warm and cold season.
#   2. Bent line at 15 ug/m3: all days, days up to 80 only, EPA-corrected and raw.
#   3. Hourly smoke episodes: observed indoor PM2.5 against a mass balance fitted on clean hours in the two weeks before
#      (as script 59), EPA-corrected and raw.
# Inputs : purpleair_same_period/pa_home_day_v2.parquet and hourly_v2/*.parquet (script 29), smoke_heat/home_day.csv.gz (32)
# Outputs: data/derived/airexchange/purpleair_{bands,bend,event_windows,event_hourly,event_parameters}.csv (aggregates)
# Needs DBI and duckdb.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); pdir <- file.path(rdir, "purpleair_same_period")
op <- options(width = 230)
BREAKS <- c(10, 15, 35, 55, 80, 150); CAP <- 1000;   # raw readings near 5,000 are sensor fault codes, not smoke
 HIGH_DAY <- 35; EXTREME <- 80; ARRIVE <- 35; CLEAN <- 20; PRE_DAYS <- 16; MIN_TRAIN <- 120; MIN_HOMES <- 20
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

pa <- g("SELECT location_id, CAST(date AS DATE) AS date, in_pm, out_pm, in_raw, out_raw FROM read_parquet('%s') WHERE in_pm IS NOT NULL AND out_pm IS NOT NULL", file.path(pdir, "pa_home_day_v2.parquet"))
n0 <- nrow(pa); bad <- with(pa, !(is.finite(in_raw) & is.finite(out_raw)) | in_raw > CAP | out_raw > CAP | in_pm > CAP | out_pm > CAP | in_pm < -5 | out_pm < -5); pa <- pa[!bad, ]
cat(sum(bad), "of", n0, "PurpleAir home-days dropped (a reading above", CAP, "or missing raw values: sensor faults)\n")
pa$date <- as.Date(pa$date); mo <- as.integer(format(pa$date, "%m")); pa$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold (Nov-Mar)", ifelse(mo %in% 5:9, "warm (May-Sep)", NA)); pa <- pa[!is.na(pa$season), ]
ag <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE); ag <- ag[ag$rgroup == "North America" & is.finite(ag$in_pm) & is.finite(ag$out_ref), ]
ag$date <- as.Date(ag$date); mo <- as.integer(format(ag$date, "%m")); ag$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold (Nov-Mar)", ifelse(mo %in% 5:9, "warm (May-Sep)", NA)); ag <- ag[!is.na(ag$season), ]
ag$in_raw <- NA; ag$out_raw <- NA; names(ag)[names(ag) == "out_ref"] <- "out_pm"
say("PurpleAir: ", nrow(pa), " home-days in ", length(unique(pa$location_id)), " homes; ", sum(pa$out_pm > EXTREME), " above ", EXTREME, ". AirGradient: ", nrow(ag), " home-days, ", sum(ag$out_pm > EXTREME), " above ", EXTREME)

fe <- function(df, y, X) { ok <- complete.cases(df[[y]], X); df <- df[ok, , drop = FALSE]; X <- X[ok, , drop = FALSE]
  keep <- df$location_id %in% names(which(table(df$location_id) >= 20)); df <- df[keep, , drop = FALSE]; X <- X[keep, , drop = FALSE]; if (length(unique(df$location_id)) < MIN_HOMES) return(NULL)
  dm <- function(v) v - ave(v, df$location_id); Xd <- apply(X, 2, dm); Y <- dm(df[[y]]); sdv <- apply(Xd, 2, sd); if (any(sdv == 0)) return(NULL)
  XtXi <- tryCatch(solve(crossprod(Xd)), error = function(e) NULL); if (is.null(XtXi)) return(NULL); b <- as.vector(XtXi %*% crossprod(Xd, Y)); u <- as.vector(Y - Xd %*% b)
  S <- rowsum(Xd * u, df$location_id); G <- nrow(S); V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi; names(b) <- colnames(X); list(b = b, V = V, homes = G, days = nrow(df)) }
ci <- function(e, s) sprintf("%.3f (%.3f to %.3f)", e, e - 1.96 * s, e + 1.96 * s)

# ---- 1. slope in each outdoor band -----------------------------------------------------------------------------------------
bands <- function(z, yin, xout, label) { x <- z[[xout]]; X <- cbind(x, sapply(BREAKS, function(k) pmax(x - k, 0))); colnames(X) <- c("b0", paste0("k", BREAKS))
  n_in <- table(cut(x, c(-Inf, BREAKS, Inf))); use <- c(TRUE, as.vector(n_in[-1]) >= 30); X <- X[, use, drop = FALSE]; f <- fe(z, yin, X); if (is.null(f)) return(NULL)
  lab <- c(paste0("under ", BREAKS[1]), paste0(head(BREAKS, -1), "-", BREAKS[-1]), paste0("over ", tail(BREAKS, 1)))
  out <- lapply(seq_along(lab), function(j) { if (!use[j]) return(c(NA, NA)); w <- as.numeric(colnames(f$V) %in% colnames(X)[seq_len(sum(use[1:j]))]); c(sum(w * f$b), sqrt(as.vector(t(w) %*% f$V %*% w))) })
  data.frame(network = label, season = z$season[1], homes = f$homes, days = f$days, outdoor_band = lab, days_in_band = as.vector(n_in),
             slope = vapply(out, function(o) if (is.na(o[1])) NA_character_ else ci(o[1], o[2]), "")) }
tb <- do.call(rbind, lapply(c("warm (May-Sep)", "cold (Nov-Mar)"), function(s) rbind(bands(ag[ag$season == s, ], "in_pm", "out_pm", "AirGradient, EPA-corrected"),
  bands(pa[pa$season == s, ], "in_pm", "out_pm", "PurpleAir, EPA-corrected"), bands(pa[pa$season == s, ], "in_raw", "out_raw", "PurpleAir, raw"))))
cat("\n1. Indoor PM2.5 per unit outdoor PM2.5 within each outdoor band (within homes; band on each row's own scale; empty where under 30 days):\n")
w <- reshape(tb[, c("network", "season", "outdoor_band", "slope")], idvar = c("network", "season"), timevar = "outdoor_band", direction = "wide"); names(w) <- sub("slope\\.", "", names(w)); print(w, row.names = FALSE)
cat("\n   Days in each band:\n"); print(reshape(tb[, c("network", "season", "outdoor_band", "days_in_band")], idvar = c("network", "season"), timevar = "outdoor_band", direction = "wide"), row.names = FALSE)
write.csv(tb, file.path(odir, "purpleair_bands.csv"), row.names = FALSE)

# ---- 2. bent line --------------------------------------------------------------------------------------------------------
bend <- function(z, yin, xout, label, k = 15) { x <- z[[xout]]; f <- fe(z, yin, cbind(out = x, above = pmax(x - k, 0))); if (is.null(f) || sum(x > k, na.rm = TRUE) < 100) return(NULL); se <- sqrt(diag(f$V))
  data.frame(check = label, season = z$season[1], homes = f$homes, days = f$days, days_above_15 = sum(x > k, na.rm = TRUE), slope_below_15 = ci(f$b[1], se[1]), change_above_15 = ci(f$b[2], se[2]), pct_change = round(100 * f$b[2] / f$b[1])) }
t2 <- do.call(rbind, lapply(c("warm (May-Sep)", "cold (Nov-Mar)"), function(s) { z <- pa[pa$season == s, ]; a <- ag[ag$season == s, ]
  rbind(bend(a, "in_pm", "out_pm", "AirGradient, EPA-corrected, all days"), bend(a[a$out_pm <= EXTREME, ], "in_pm", "out_pm", "AirGradient, EPA-corrected, days up to 80"),
        bend(z, "in_pm", "out_pm", "PurpleAir, EPA-corrected, all days"), bend(z[z$out_pm <= EXTREME, ], "in_pm", "out_pm", "PurpleAir, EPA-corrected, days up to 80"),
        bend(z, "in_raw", "out_raw", "PurpleAir, raw, all days"), bend(z[z$out_pm <= EXTREME, ], "in_raw", "out_raw", "PurpleAir, raw, days up to 80 (EPA scale)")) }))
cat("\n2. Bent line at 15 ug/m3 (not adjusted for temperature, which PurpleAir pairs lack here):\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "purpleair_bend.csv"), row.names = FALSE)

# ---- 3. hourly smoke episodes --------------------------------------------------------------------------------------------
pa <- pa[order(pa$location_id, pa$date), ]; hi <- pa[pa$out_pm >= HIGH_DAY & pa$season == "warm (May-Sep)", c("location_id", "date", "out_pm")]
ep <- do.call(rbind, lapply(split(hi, hi$location_id), function(z) { s <- c(TRUE, diff(z$date) > 3); data.frame(location_id = z$location_id[s], start = z$date[s]) }))
ep$ep <- seq_len(nrow(ep)); ep$w0 <- ep$start - PRE_DAYS - 1; ep$w1 <- ep$start + 4; say(nrow(ep), " PurpleAir home-episodes with a day of ", HIGH_DAY, " ug/m3 or more")
dbWriteTable(con, "ep", ep[, c("ep", "location_id", "w0", "w1")], overwrite = TRUE)
hw <- g("SELECT e.ep, h.h AS utc_time, avg(h.in_pm) AS in_pm, avg(h.out_pm) AS out_pm, avg(h.in_raw) AS in_raw, avg(h.out_raw) AS out_raw
         FROM read_parquet('%s') h JOIN ep e ON h.in_st = e.location_id AND CAST(h.h AS DATE) BETWEEN e.w0 AND e.w1 GROUP BY e.ep, h.h ORDER BY e.ep, h.h", file.path(pdir, "hourly_v2", "*.parquet"))
for (v in c("in_pm", "out_pm", "in_raw", "out_raw")) hw[[v]][!is.finite(hw[[v]]) | hw[[v]] > CAP | hw[[v]] < -5] <- NA
hw$utc_time <- as.POSIXct(hw$utc_time, tz = "UTC"); say(nrow(hw), " hours in the episode windows")
one <- function(w, inv, outv) { tt <- seq(min(w$utc_time), max(w$utc_time), by = 3600); m <- match(tt, w$utc_time); cin <- w[[inv]][m]; cout <- w[[outv]][m]
  i <- which(!is.na(cout)); if (length(i) < 100) return(NULL); cout_f <- approx(i, cout[i], seq_along(cout), rule = 2)$y
  ar <- which(cout >= ARRIVE & seq_along(cout) > PRE_DAYS * 24)[1]; if (is.na(ar) || ar < 200) return(NULL)
  pre <- cout[max(1, ar - 12):(ar - 1)]; if (sum(!is.na(pre)) < 6 || median(pre, na.rm = TRUE) >= CLEAN) return(NULL)
  tr <- 2:(ar - 24); tr <- tr[!is.na(cin[tr]) & !is.na(cin[tr - 1]) & !is.na(cout[tr]) & cout[tr] < CLEAN]; if (length(tr) < MIN_TRAIN) return(NULL)
  f <- tryCatch(lm.fit(cbind(cin[tr - 1], cout[tr], 1), cin[tr])$coefficients, error = function(e) NULL); if (is.null(f) || any(!is.finite(f)) || f[1] <= 0 || f[1] >= 0.99 || f[2] <= 0) return(NULL)
  s0 <- ar - 24; if (is.na(cin[s0])) return(NULL); idx <- s0:min(length(tt), ar + 48); pred <- numeric(length(idx)); pred[1] <- cin[s0]
  for (j in 2:length(idx)) pred[j] <- f[1] * pred[j - 1] + f[2] * cout_f[idx[j]] + f[3]
  ev <- (ar + 6):min(length(tt), ar + 48); ev <- ev[!is.na(cin[ev]) & !is.na(cin[ev - 1]) & !is.na(cout[ev])]
  g2 <- if (length(ev) >= 24) tryCatch(lm.fit(cbind(cin[ev - 1], cout[ev], 1), cin[ev])$coefficients, error = function(e) rep(NA, 3)) else rep(NA, 3)
  list(h = data.frame(rel = idx - ar, out = cout[idx], obs = cin[idx], pred = pred), p = data.frame(a_pre = f[1], b_pre = f[2], a_ev = g2[1], b_ev = g2[2], peak_out = max(cout[ar:min(length(tt), ar + 48)], na.rm = TRUE))) }
run <- function(inv, outv, label) { res <- lapply(split(hw, hw$ep), function(w) tryCatch(one(w, inv, outv), error = function(e) NULL)); res <- res[!vapply(res, is.null, TRUE)]
  if (length(res) < 10) { cat("\n3.", label, ": only", length(res), "usable episodes\n"); return(NULL) }
  H <- do.call(rbind, Map(function(r, e) cbind(ep = e, r$h), res, names(res))); P <- do.call(rbind, Map(function(r, e) cbind(ep = e, r$p), res, names(res)))
  floor_v <- if (inv == "in_raw") 1 else 0.5; H$lr <- log(pmax(H$obs, floor_v) / pmax(H$pred, floor_v)); H$grp <- ifelse(P$peak_out[match(H$ep, P$ep)] > EXTREME, "peak over 80", "peak 35-80")
  win <- cut(H$rel, c(-25, -1, 5, 23, 48), labels = c("24 h before arrival", "hours 0-5", "hours 6-23", "hours 24-48"))
  boot <- function(v, e) { m <- tapply(v, e, mean, na.rm = TRUE); m <- m[is.finite(m)]; if (length(m) < 10) return(c(NA, NA, NA, length(m))); set.seed(1); b <- replicate(500, mean(sample(m, replace = TRUE))); c(mean(m), quantile(b, c(0.025, 0.975)), length(m)) }
  tw <- do.call(rbind, lapply(c("peak 35-80", "peak over 80"), function(gp) do.call(rbind, lapply(levels(win), function(wl) { k <- H$grp == gp & win == wl; if (!any(k)) return(NULL); b <- boot(H$lr[k], H$ep[k])
    data.frame(correction = label, episodes_by_peak = gp, window = wl, episodes = b[4], median_outdoor = round(median(H$out[k], na.rm = TRUE), 1), median_indoor_observed = round(median(H$obs[k], na.rm = TRUE), 1),
               median_indoor_predicted = round(median(H$pred[k], na.rm = TRUE), 1), observed_vs_predicted_pct = sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * (exp(b[1]) - 1), 100 * (exp(b[2]) - 1), 100 * (exp(b[3]) - 1))) }))))
  th <- aggregate(cbind(out, obs, pred) ~ rel, H[H$grp == "peak over 80", ], median); th$obs_vs_pred <- round(th$obs / pmax(th$pred, floor_v), 2); th[, 2:4] <- round(th[, 2:4], 1)
  kk <- is.finite(P$a_ev) & P$a_ev > 0 & P$a_ev < 0.99
  tp <- data.frame(correction = label, episodes_with_both_fits = sum(kk), loss_rate_per_h_before = round(median(-log(P$a_pre[kk])), 3), loss_rate_per_h_during = round(median(-log(P$a_ev[kk])), 3),
                   pct_episodes_faster_loss_during = round(100 * mean(P$a_ev[kk] < P$a_pre[kk])), infiltration_before = round(median(P$b_pre[kk] / (1 - P$a_pre[kk])), 3),
                   infiltration_during = round(median(P$b_ev[kk] / (1 - P$a_ev[kk])), 3), pct_episodes_lower_infiltration_during = round(100 * mean(P$b_ev[kk] / (1 - P$a_ev[kk]) < P$b_pre[kk] / (1 - P$a_pre[kk]))))
  list(tw = tw, th = th, tp = tp, n = length(res)) }
r1 <- run("in_pm", "out_pm", "PurpleAir, EPA-corrected"); r2 <- run("in_raw", "out_raw", "PurpleAir, raw")
for (r in list(r1, r2)) if (!is.null(r)) {
  cat("\n3.", r$tw$correction[1], "-", r$n, "home-episodes. Observed indoor PM2.5 against the mass-balance prediction (mean over episodes of log observed/predicted):\n"); print(r$tw, row.names = FALSE)
  cat("\n   Hour by hour, episodes peaking above 80 (medians across episodes):\n"); print(r$th[r$th$rel %in% c(-24, -12, -6, -3, -1, 0, 1, 2, 3, 4, 6, 8, 12, 18, 24, 36, 48), ], row.names = FALSE)
  cat("\n   Mass-balance terms fitted before (clean hours) and during (hours 6-48) each episode:\n"); print(r$tp, row.names = FALSE) }
if (!is.null(r1)) { write.csv(rbind(r1$tw, r2$tw), file.path(odir, "purpleair_event_windows.csv"), row.names = FALSE); write.csv(r1$th, file.path(odir, "purpleair_event_hourly.csv"), row.names = FALSE)
  write.csv(rbind(r1$tp, r2$tp), file.path(odir, "purpleair_event_parameters.csv"), row.names = FALSE) }
say("done. Files in ", odir); options(op)
