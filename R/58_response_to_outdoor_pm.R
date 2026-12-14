# 58_response_to_outdoor_pm.R
# Does the share of outdoor PM2.5 that reaches indoors fall as outdoor PM2.5 rises, and if so, is it because homes are
# ventilated less (windows shut) or because particles are removed (air cleaners, HVAC filters)?
#
# Everything here uses within-home SLOPES (indoor PM2.5 against outdoor PM2.5 with each home's own average removed), not
# indoor/outdoor ratios: with a steady indoor source the ratio falls as outdoor PM rises even when infiltration is constant.
#   A. Continuous curve: natural spline of outdoor PM2.5 within homes; local slope (indoor per unit outdoor) at 5 to 60 ug/m3,
#      with and without adjustment for outdoor temperature, and with yesterday's outdoor PM2.5 included (lagged entry).
#   B. Bent line at 10, 15, 20, 25 and 35 ug/m3 (does the result depend on the threshold?).
#   C. Prolonged episodes (2 or more days in a row above 15) against isolated high days.
#   D. Ventilation on polluted days, two ways: (1) daily CO2 above the home's usual level (less ventilation = more CO2 for the
#      same occupancy), (2) air exchange from CO2 decays (cold days only, script 15), each by outdoor PM2.5 band.
#   Negative control: European winters have many high-PM days from local heating and inversions; the same sensors there.
# Daily means only (cooking peaks are not removed; that needs hourly data). PurpleAir replication would need PurpleAir PM.
#
# Inputs : smoke_heat/home_day.csv.gz (32), ventilation/co2_decays.csv (15)
# Outputs: data/derived/airexchange/response_{curve,thresholds,episodes,co2,decays}.csv   (aggregates)
suppressPackageStartupMessages(library(splines))
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); dir.create(odir, showWarnings = FALSE)
op <- options(width = 230)
KNOTS <- c(5, 10, 15, 25, 40); BOUND <- c(0, 80); AT <- c(5, 10, 15, 20, 30, 45, 60); MIN_HOMES <- 20
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE); d$date <- as.Date(d$date)
d <- d[d$rgroup %in% c("North America", "Europe") & is.finite(d$out_ref) & d$out_ref >= 0, ]
mo <- as.integer(format(d$date, "%m")); cold <- mo %in% c(11, 12, 1, 2, 3); warm <- mo %in% 5:9
d$season <- ifelse(d$north == 1, ifelse(cold, "cold (Nov-Mar)", ifelse(warm, "warm (May-Sep)", NA)), ifelse(warm, "cold (Nov-Mar)", ifelse(cold, "warm (May-Sep)", NA)))
d <- d[!is.na(d$season), ]; d <- d[order(d$location_id, d$date), ]
d$out_lag <- ave(d$out_ref, d$location_id, FUN = function(v) c(NA, head(v, -1))); d$out_lag[c(TRUE, diff(d$date) != 1 | diff(d$location_id) != 0)] <- NA
d$x <- pmin(d$out_ref, BOUND[2]); d$xl <- pmin(d$out_lag, BOUND[2])
hi <- d$out_ref > 15; run <- ave(as.numeric(hi), cumsum(c(TRUE, diff(hi) != 0 | diff(d$date) != 1 | diff(d$location_id) != 0)), FUN = length)
d$prolonged <- hi & run >= 2; d$isolated <- hi & run == 1
d$t1 <- d$out_temp; d$t2 <- d$out_temp^2
CELLS <- list(c("North America", "cold (Nov-Mar)"), c("North America", "warm (May-Sep)"), c("Europe", "cold (Nov-Mar)"), c("Europe", "warm (May-Sep)"))

# within-home least squares with home-clustered covariance
fe <- function(df, y, X, min_per_home = 20) { ok <- complete.cases(df[[y]], X); df <- df[ok, , drop = FALSE]; X <- X[ok, , drop = FALSE]
  keep <- df$location_id %in% names(which(table(df$location_id) >= min_per_home)); df <- df[keep, , drop = FALSE]; X <- X[keep, , drop = FALSE]; if (length(unique(df$location_id)) < MIN_HOMES) return(NULL)
  dm <- function(v) v - ave(v, df$location_id); Xd <- apply(X, 2, dm); Y <- dm(df[[y]]); if (any(apply(Xd, 2, sd) == 0)) return(NULL)
  XtXi <- tryCatch(solve(crossprod(Xd)), error = function(e) NULL); if (is.null(XtXi)) return(NULL); b <- as.vector(XtXi %*% crossprod(Xd, Y)); u <- as.vector(Y - Xd %*% b)
  S <- rowsum(Xd * u, df$location_id); G <- nrow(S); V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi; names(b) <- colnames(X)
  list(b = b, V = V, homes = G, days = nrow(df)) }
ci <- function(est, se) sprintf("%.3f (%.3f to %.3f)", est, est - 1.96 * se, est + 1.96 * se)

# ---- A. continuous curve -------------------------------------------------------------------------------------------------
basis <- function(v) { B <- ns(v, knots = KNOTS, Boundary.knots = BOUND); colnames(B) <- paste0("s", seq_len(ncol(B))); B }
slope_at <- function(f, cols, at) { h <- 0.5; g <- (basis(at + h) - basis(at - h)) / (2 * h); g2 <- matrix(0, length(at), length(f$b)); g2[, match(colnames(g), names(f$b))] <- g
  est <- as.vector(g2 %*% f$b); se <- sqrt(rowSums((g2 %*% f$V) * g2)); list(est = est, se = se) }
tA <- do.call(rbind, lapply(CELLS, function(cc) { z <- d[d$rgroup == cc[1] & d$season == cc[2] & is.finite(d$in_pm), ]; if (!nrow(z)) return(NULL)
  specs <- list("outdoor PM2.5 only" = basis(z$x), "+ outdoor temperature" = cbind(basis(z$x), t1 = z$t1, t2 = z$t2),
                "+ temperature and yesterday's outdoor PM2.5" = cbind(basis(z$x), t1 = z$t1, t2 = z$t2, lag = z$xl))
  do.call(rbind, lapply(names(specs), function(nm) { f <- fe(z, "in_pm", specs[[nm]]); if (is.null(f)) return(NULL); s <- slope_at(f, NULL, AT)
    data.frame(region = cc[1], season = cc[2], model = nm, homes = f$homes, days = f$days, days_above_15 = sum(z$out_ref > 15), t(setNames(ci(s$est, s$se), paste0("slope_at_", AT)))) })) }))
cat("A. Local slope (extra indoor PM2.5 per extra unit of outdoor PM2.5) at each outdoor level, within homes; spline knots at", paste(KNOTS, collapse = ", "), "ug/m3:\n"); print(tA, row.names = FALSE)
write.csv(tA, file.path(odir, "response_curve.csv"), row.names = FALSE)

# ---- B. thresholds --------------------------------------------------------------------------------------------------------
tB <- do.call(rbind, lapply(CELLS, function(cc) { z <- d[d$rgroup == cc[1] & d$season == cc[2] & is.finite(d$in_pm), ]
  do.call(rbind, lapply(c(10, 15, 20, 25, 35), function(k) { X <- cbind(out = z$out_ref, above = pmax(z$out_ref - k, 0), t1 = z$t1, t2 = z$t2); f <- fe(z, "in_pm", X); if (is.null(f) || sum(z$out_ref > k) < 200) return(NULL)
    se <- sqrt(diag(f$V)); data.frame(region = cc[1], season = cc[2], threshold = k, days_above = sum(z$out_ref > k), slope_below = ci(f$b[1], se[1]), change_above = ci(f$b[2], se[2]), slope_above = round(f$b[1] + f$b[2], 3),
                                      pct_change = round(100 * f$b[2] / f$b[1])) })) }))
tB$outdoor_range <- "all days"
tB80 <- do.call(rbind, lapply(CELLS, function(cc) { z <- d[d$rgroup == cc[1] & d$season == cc[2] & is.finite(d$in_pm) & d$out_ref <= 80, ]; k <- 15
  X <- cbind(out = z$out_ref, above = pmax(z$out_ref - k, 0), t1 = z$t1, t2 = z$t2); f <- fe(z, "in_pm", X); if (is.null(f) || sum(z$out_ref > k) < 200) return(NULL); se <- sqrt(diag(f$V))
  data.frame(region = cc[1], season = cc[2], threshold = k, days_above = sum(z$out_ref > k), slope_below = ci(f$b[1], se[1]), change_above = ci(f$b[2], se[2]), slope_above = round(f$b[1] + f$b[2], 3), pct_change = round(100 * f$b[2] / f$b[1]), outdoor_range = "days up to 80 ug/m3 only") }))
tB <- rbind(tB, tB80)
cat("\nB. Bent line at different thresholds (adjusted for outdoor temperature):\n"); print(tB, row.names = FALSE); write.csv(tB, file.path(odir, "response_thresholds.csv"), row.names = FALSE)

# ---- C. prolonged against isolated high days -------------------------------------------------------------------------------
tC <- do.call(rbind, lapply(CELLS, function(cc) { z <- d[d$rgroup == cc[1] & d$season == cc[2] & is.finite(d$in_pm), ]; a <- pmax(z$out_ref - 15, 0)
  X <- cbind(out = z$out_ref, above_prolonged = a * z$prolonged, above_isolated = a * z$isolated, t1 = z$t1, t2 = z$t2); f <- fe(z, "in_pm", X); if (is.null(f)) return(NULL); se <- sqrt(diag(f$V))
  data.frame(region = cc[1], season = cc[2], prolonged_days = sum(z$prolonged), isolated_days = sum(z$isolated), slope_below_15 = ci(f$b[1], se[1]), change_above_15_prolonged = ci(f$b[2], se[2]), change_above_15_isolated = ci(f$b[3], se[3])) }))
cat("\nC. Change in slope above 15 ug/m3 on days within a run of 2 or more high days against isolated high days:\n"); print(tC, row.names = FALSE); write.csv(tC, file.path(odir, "response_episodes.csv"), row.names = FALSE)

# ---- D. ventilation on polluted days ----------------------------------------------------------------------------------------
band <- function(v) cut(v, c(-Inf, 10, 15, 25, 35, Inf), labels = c("up to 10", "10-15", "15-25", "25-35", "over 35"))
d$band <- band(d$out_ref); dummies <- function(b) { m <- sapply(levels(b)[-1], function(l) as.numeric(b == l)); colnames(m) <- paste0("b_", levels(b)[-1]); m }
tD <- do.call(rbind, lapply(CELLS, function(cc) { z <- d[d$rgroup == cc[1] & d$season == cc[2] & is.finite(d$co2_anom), ]; if (!nrow(z)) return(NULL)
  f <- fe(z, "co2_anom", cbind(dummies(z$band), t1 = z$t1, t2 = z$t2)); if (is.null(f)) return(NULL); se <- sqrt(diag(f$V)); k <- grep("^b_", names(f$b))
  data.frame(region = cc[1], season = cc[2], homes = f$homes, outdoor_band = sub("b_", "", names(f$b)[k]), days = as.vector(table(z$band)[-1]), co2_ppm_vs_days_up_to_10 = ci(f$b[k], se[k])) }))
cat("\nD1. Daily indoor CO2 (ppm above the home's usual) by outdoor PM2.5 band, against days up to 10 ug/m3, within homes, adjusted for outdoor temperature.\n    Higher CO2 on polluted days = less outdoor air coming in:\n"); print(tD, row.names = FALSE)
write.csv(tD, file.path(odir, "response_co2.csv"), row.names = FALSE)
cf <- file.path(rdir, "ventilation", "co2_decays.csv")
if (file.exists(cf)) { dc <- read.csv(cf, stringsAsFactors = FALSE); dc$date <- as.Date(substr(dc$start, 1, 10)); dc <- merge(dc, d[, c("location_id", "date", "out_ref", "out_temp", "rgroup")], by = c("location_id", "date"))
  dc$band <- band(dc$out_ref); dc$t1 <- dc$out_temp; dc$t2 <- dc$out_temp^2; dc$laer <- log(dc$aer)
  tE <- do.call(rbind, lapply(c("North America", "Europe"), function(r) { z <- dc[dc$rgroup == r & is.finite(dc$laer) & is.finite(dc$t1), ]; if (nrow(z) < 200) return(NULL)
    z$band2 <- cut(z$out_ref, c(-Inf, 10, 15, Inf), labels = c("up to 10", "10-15", "over 15")); X <- dummies(z$band2); X <- cbind(X, t1 = z$t1, t2 = z$t2)
    f <- fe(z, "laer", X, min_per_home = 6); if (is.null(f)) return(NULL); se <- sqrt(diag(f$V)); k <- grep("^b_", names(f$b))
    data.frame(region = r, homes = f$homes, decays = f$days, outdoor_band = sub("b_", "", names(f$b)[k]), decays_in_band = as.vector(table(z$band2)[-1]),
               pct_change_in_air_exchange = sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * (exp(f$b[k]) - 1), 100 * (exp(f$b[k] - 1.96 * se[k]) - 1), 100 * (exp(f$b[k] + 1.96 * se[k]) - 1))) }))
  if (!is.null(tE)) { cat("\nD2. Air exchange from CO2 decays (cold days) by outdoor PM2.5 that day, against days up to 10 ug/m3, within homes, adjusted for outdoor temperature:\n"); print(tE, row.names = FALSE); write.csv(tE, file.path(odir, "response_decays.csv"), row.names = FALSE) }
} else cat("\nD2. co2_decays.csv not found (script 15).\n")
cat("\nFiles in", odir, "\n"); options(op)
