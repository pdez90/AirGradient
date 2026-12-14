# 57_air_exchange_checks.R
# Checks on the measured quantities that script 52 compares with the building-physics model:
#   A. Is measured particle infiltration low because the outdoor reference is noisy or distant? (A noisy outdoor series
#      pulls a regression slope towards zero.) Homes with their own outdoor sensor within 100 m against the rest.
#   B. Do people change what they do when outdoor PM2.5 is high (close windows, switch on air cleaners)? If so, indoor
#      PM2.5 rises less per unit outdoor PM2.5 on high days. Within-home "bent line": slope below 15 ug/m3 and the change in
#      slope above it, by region and season, and on smoke-plume days against other high days (North America). A bend that
#      appears with smoke but not with winter pollution points to a response to smoke rather than to the sensors.
#   C. Sensitivity of infiltration to the low end of the PM range, where sensor zero offsets and noise matter most.
#   D. Repeatability of the CO2-decay air exchange: two independent halves of each home's decays, and agreement of the
#      fitted-baseline and simple-drop estimates (script 15).
# The building-model constants (shielding C', terrain alpha and gamma, quadrature of stack and wind) were checked against
# LBL-12221, LBL-19040 and Sherman & Modera; see the notes in script 52.
#
# Inputs : smoke_heat/home_day.csv.gz (32), ventilation/home_metrics.csv and co2_decays.csv (15)
# Outputs: data/derived/airexchange/checks_{reference,bend,low_end,co2_repeatability}.csv   (aggregates)

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); dir.create(odir, showWarnings = FALSE)
op <- options(width = 230)
HINGE <- 15; MIN_N <- 10
hm <- read.csv(file.path(rdir, "ventilation", "home_metrics.csv"), stringsAsFactors = FALSE); hm$paired_outdoor <- toupper(as.character(hm$paired_outdoor)) %in% c("TRUE", "T", "1")
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE); d$date <- as.Date(d$date)
d <- d[is.finite(d$in_pm) & is.finite(d$out_ref) & d$out_ref >= 0 & d$rgroup %in% c("North America", "Europe"), ]
mo <- as.integer(format(d$date, "%m")); cold <- mo %in% c(11, 12, 1, 2, 3); warm <- mo %in% 5:9
d$season <- ifelse(d$north == 1, ifelse(cold, "cold (Nov-Mar)", ifelse(warm, "warm (May-Sep)", NA)), ifelse(warm, "cold (Nov-Mar)", ifelse(cold, "warm (May-Sep)", NA)))
d <- d[!is.na(d$season), ]; d$smoke <- as.integer(substr(d$class, 1, 1)) %in% 1:4
ci <- function(b, se) sprintf("%.3f (%.3f to %.3f)", b, b - 1.96 * se, b + 1.96 * se)
md <- function(v) if (sum(is.finite(v)) >= 5) round(median(v, na.rm = TRUE), 3) else NA

# ---- A. outdoor reference ---------------------------------------------------------------------------------------------
tA <- do.call(rbind, lapply(c(TRUE, FALSE), function(p) { z <- hm[hm$paired_outdoor %in% p, ]
  data.frame(outdoor_reference = if (p) "own outdoor sensor within 100 m" else "other outdoor sensors (up to 25 km)", homes = nrow(z),
             infiltration_all_nights = md(z$finf), infiltration_cold = md(z$finf_cold), infiltration_warm = md(z$finf_warm), intercept_ug_m3 = md(z$finf_intercept), r2 = md(z$finf_r2)) }))
cat("A. Measured infiltration by outdoor reference (if a distant, noisy reference pulled the slope down, homes with their own sensor would show higher values):\n"); print(tA, row.names = FALSE)
write.csv(tA, file.path(odir, "checks_reference.csv"), row.names = FALSE)

# ---- B. bent line within homes ------------------------------------------------------------------------------------------
fe <- function(df, xs) { df <- df[df$location_id %in% names(which(table(df$location_id) >= 20)), ]; if (length(unique(df$location_id)) < MIN_N) return(NULL)
  dm <- function(v) v - ave(v, df$location_id); X <- sapply(xs, function(v) dm(df[[v]])); Y <- dm(df$in_pm); if (any(apply(X, 2, sd) == 0)) return(NULL)
  XtXi <- tryCatch(solve(crossprod(X)), error = function(e) NULL); if (is.null(XtXi)) return(NULL); b <- as.vector(XtXi %*% crossprod(X, Y)); u <- as.vector(Y - X %*% b)
  S <- rowsum(X * u, df$location_id); G <- nrow(S); se <- sqrt(diag(XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi))
  list(b = setNames(b, xs), se = setNames(se, xs), homes = G, days = nrow(df), high_days = sum(df$out_ref > HINGE)) }
d$above <- pmax(d$out_ref - HINGE, 0); d$above_smoke <- d$above * d$smoke; d$above_other <- d$above * !d$smoke
tB <- do.call(rbind, lapply(c("North America", "Europe"), function(r) do.call(rbind, lapply(c("cold (Nov-Mar)", "warm (May-Sep)"), function(s) {
  z <- d[d$rgroup == r & d$season == s, ]; f <- fe(z, c("out_ref", "above")); if (is.null(f)) return(NULL)
  data.frame(region = r, season = s, homes = f$homes, days = f$days, days_above_15 = f$high_days, slope_below_15 = ci(f$b[1], f$se[1]), change_in_slope_above_15 = ci(f$b[2], f$se[2]),
             slope_above_15 = round(f$b[1] + f$b[2], 3), p_change = signif(2 * pnorm(-abs(f$b[2] / f$se[2])), 2)) }))))
cat("\nB. Indoor PM2.5 per unit outdoor PM2.5 below and above", HINGE, "ug/m3, within homes (daily means; a negative change means indoor rises less on high days):\n"); print(tB, row.names = FALSE)
z <- d[d$rgroup == "North America" & d$season == "warm (May-Sep)", ]; f <- fe(z, c("out_ref", "above_smoke", "above_other"))
tB2 <- if (is.null(f)) NULL else data.frame(region = "North America", season = "warm (May-Sep)", homes = f$homes, high_smoke_days = sum(z$out_ref > HINGE & z$smoke), high_other_days = sum(z$out_ref > HINGE & !z$smoke),
  slope_below_15 = ci(f$b[1], f$se[1]), change_above_15_smoke_plume_days = ci(f$b[2], f$se[2]), change_above_15_other_days = ci(f$b[3], f$se[3]),
  p_smoke_vs_other = signif(2 * pnorm(-abs((f$b[2] - f$b[3]) / sqrt(f$se[2]^2 + f$se[3]^2))), 2))
if (!is.null(tB2)) { cat("\n   High days with and without an HMS smoke plume (approximate test of the difference; ignores the covariance of the two changes):\n"); print(tB2, row.names = FALSE) }
# per home: indoor/outdoor ratio on the home's high days against its ordinary days
pr <- do.call(rbind, lapply(split(d[d$season == "warm (May-Sep)", ], d$location_id[d$season == "warm (May-Sep)"]), function(z) { hi <- z$out_ref > HINGE; lo <- z$out_ref >= 3 & z$out_ref <= 10
  if (sum(hi) < 3 || sum(lo) < 10) return(NULL); data.frame(location_id = z$location_id[1], rgroup = z$rgroup[1], ratio_high = median(z$in_pm[hi] / z$out_ref[hi]), ratio_ordinary = median(z$in_pm[lo] / z$out_ref[lo])) }))
tB3 <- if (is.null(pr)) NULL else do.call(rbind, lapply(split(pr, pr$rgroup), function(z) data.frame(region = z$rgroup[1], homes = nrow(z), ratio_ordinary_days_3_to_10 = md(z$ratio_ordinary),
  ratio_high_days_over_15 = md(z$ratio_high), pct_homes_lower_ratio_on_high_days = round(100 * mean(z$ratio_high < z$ratio_ordinary)), pct_homes_ratio_halved = round(100 * mean(z$ratio_high < 0.5 * z$ratio_ordinary)))))
if (!is.null(tB3)) { cat("\n   Per home, warm season: indoor/outdoor ratio on high days against ordinary days (3-10 ug/m3):\n"); print(tB3, row.names = FALSE) }
write.csv(rbind(transform(tB, test = "bend by region and season")[, c("test", names(tB))]), file.path(odir, "checks_bend.csv"), row.names = FALSE)
if (!is.null(tB2)) write.csv(tB2, file.path(odir, "checks_bend_smoke.csv"), row.names = FALSE); if (!is.null(tB3)) write.csv(tB3, file.path(odir, "checks_ratio_high_days.csv"), row.names = FALSE)

# ---- C. low end of the PM range ---------------------------------------------------------------------------------------
slope_home <- function(z, k) { z <- z[k, ]; if (nrow(z) < 20 || var(z$out_ref) == 0) return(NA); cov(z$in_pm, z$out_ref) / var(z$out_ref) }
tC <- do.call(rbind, lapply(c("North America", "Europe"), function(r) do.call(rbind, lapply(c("cold (Nov-Mar)", "warm (May-Sep)"), function(s) { z <- d[d$rgroup == r & d$season == s, ]
  v <- do.call(rbind, lapply(split(z, z$location_id), function(w) data.frame(all = slope_home(w, rep(TRUE, nrow(w))), out_5plus = slope_home(w, w$out_ref >= 5), up_to_35 = slope_home(w, w$out_ref <= 35),
    ratio = if (sum(w$out_ref >= 5) >= 20) median(w$in_pm[w$out_ref >= 5] / w$out_ref[w$out_ref >= 5]) else NA, in_p02 = quantile(w$in_pm, 0.02))))
  data.frame(region = r, season = s, homes = sum(is.finite(v$all)), slope_all_days = md(v$all), slope_outdoor_5_or_more = md(v$out_5plus), slope_outdoor_up_to_35 = md(v$up_to_35),
             median_ratio_outdoor_5_or_more = md(v$ratio), indoor_2nd_percentile_ug_m3 = md(v$in_p02), pct_homes_indoor_p02_below_0.5 = round(100 * mean(v$in_p02 < 0.5, na.rm = TRUE))) }))))
cat("\nC. Infiltration (daily slope, median across homes) with and without the low end of the range. A zero offset moves the ratio, not the slope:\n"); print(tC, row.names = FALSE)
write.csv(tC, file.path(odir, "checks_low_end.csv"), row.names = FALSE)

# ---- D. CO2-decay air exchange: repeatability ------------------------------------------------------------------------
cf <- file.path(rdir, "ventilation", "co2_decays.csv")
if (file.exists(cf)) { dc <- read.csv(cf, stringsAsFactors = FALSE); tcol <- intersect(c("start", "t0", "datetime", "date"), names(dc))[1]
  if (!is.na(tcol)) dc <- dc[order(dc$location_id, dc[[tcol]]), ]; dc$k <- ave(seq_len(nrow(dc)), dc$location_id, FUN = seq_along)
  sp <- do.call(rbind, lapply(split(dc, dc$location_id), function(z) if (nrow(z) < 6) NULL else data.frame(location_id = z$location_id[1], n = nrow(z), odd = median(z$aer[z$k %% 2 == 1]), even = median(z$aer[z$k %% 2 == 0]),
    cv = sd(z$aer) / mean(z$aer), drop = if ("aer_drop" %in% names(z)) median(z$aer_drop) else NA, fit = median(z$aer))))
  if (!is.null(sp) && nrow(sp) >= 10) { r <- cor(sp$odd, sp$even, method = "spearman")
    tD <- data.frame(homes_with_6_or_more_decays = nrow(sp), median_decays = md(sp$n), split_half_spearman = round(r, 2), spearman_brown_reliability = round(2 * r / (1 + r), 2),
                     median_within_home_cv = md(sp$cv), spearman_fitted_vs_simple_drop = round(cor(sp$fit, sp$drop, method = "spearman", use = "complete.obs"), 2), median_fitted = md(sp$fit), median_simple_drop = md(sp$drop))
    cat("\nD. Repeatability of CO2-decay air exchange (odd- against even-numbered decays in each home):\n"); print(tD, row.names = FALSE); write.csv(tD, file.path(odir, "checks_co2_repeatability.csv"), row.names = FALSE)
  } else cat("\nD. Too few homes with 6 or more decays.\n") } else cat("\nD. co2_decays.csv not found (script 15).\n")
cat("\nFiles in", odir, "\n"); options(op)
