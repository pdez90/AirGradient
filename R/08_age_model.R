# =============================================================================
# Does AirGradient PM2.5 bias change with sensor age?
#
# Input : ref/paired_flagged.rds (06_drift.R), ag_sites.csv
# Output: ref/age_model_data.csv        sensor-month analysis table
#         ref/age_model_estimates.csv   age effect by model (% change per year)
#         ref/age_per_sensor.csv        each sensor's own trend
#         figures/fig4_age_effects.png  model estimates + per-sensor trends
#
# Unit of analysis: sensor-month, valid hours only, excluding failed months
# (> 25% hardware-flagged hours), months with < 200 valid hours, and months
# with reference mean < 2 ug/m3 (ratios unstable).
#
# Outcome: log(mean raw AirGradient / mean reference)  -> multiplicative bias of
# the raw signal; uses no correction, so the ATM / CF=1 question does not enter.
# Effects are reported as % change in that ratio per year of sensor age.
#
# Why two designs: age = calendar time - install date. With BOTH a sensor fixed
# effect and a calendar-month fixed effect, a linear age effect is not
# identified (the classic age-period-cohort problem). So:
#   A  within-sensor : sensor FE + month-of-year + log(ref mean) + RH + reference
#      series. Compares each sensor with itself as it ages; assumes no
#      network-wide calendar shift (e.g. a firmware change) beyond season.
#   B  within-time   : calendar-month FE + log(ref mean) + RH + reference
#      instrument class. Compares older and newer sensors in the same month;
#      assumes sensor/site differences are unrelated to age.
#   C  = A on sensors that never had a failed month (healthy-sensor drift).
#   D  = A with the share of exact-zero hours as outcome (percentage points/yr).
#   E  = A plus a step at Jan 2025, when AirGradient's processing visibly changed
#      (aggregated-record counts appear; exact-zero readings rise network-wide).
#      A step is not collinear with linear age, so E asks: is the within-sensor
#      decline a gradual ageing trend, or a one-off shift in 2025?
# If A and B agree, the age effect is unlikely to be a calendar or a site artefact.
# Standard errors clustered by sensor. Base R only.
# =============================================================================

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)
figdir <- file.path(root, "figures")

d <- readRDS(file.path(rdir, "ref", "paired_flagged.rds"))
sites <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
d$month <- format(d$utc_time, "%Y-%m")

# ---- sensor-month table ------------------------------------------------------------------
key <- paste(d$location_id, d$month)
sm <- do.call(rbind, lapply(split(seq_len(nrow(d)), key), function(i) {
  x <- d[i, ]; v <- x[x$valid, ]
  data.frame(location_id = x$location_id[1], name = x$location_name[1], month = x$month[1],
             hours = nrow(x), valid_hours = nrow(v), pct_hw = 100 * mean(x$f_hw),
             ref_mean = if (nrow(v)) mean(v$ref_pm25) else NA,
             raw_mean = if (nrow(v)) mean(v$pm25_raw) else NA,
             rh = if (nrow(v)) mean(v$rh_used, na.rm = TRUE) else NA,
             pct_zero = if (nrow(v)) 100 * mean(v$pm25_raw == 0) else NA,
             ref_series = if (nrow(v)) names(which.max(table(paste(v$site_id, v$ref_param, v$ref_poc)))) else NA,
             ref_method = if (nrow(v)) names(which.max(table(v$ref_method_code))) else NA)
}))
sm$failed <- sm$pct_hw > 25
ever_failed <- unique(sm$location_id[sm$failed])
install <- as.POSIXct(sites$first_utc[match(sm$location_id, sites$location_id)], tz = "UTC")
mid <- as.POSIXct(paste0(sm$month, "-15"), tz = "UTC")
sm$age_yr <- pmax(0, as.numeric(difftime(mid, install, units = "days"))) / 365.25
sm$moy <- factor(substr(sm$month, 6, 7))
sm$cal <- factor(sm$month)
sm$ref_class <- ifelse(sm$ref_method %in% c("170", "209", "731", "171"), "BAM",
                ifelse(sm$ref_method %in% c("236", "238", "636", "638", "736", "738"), "T640", "Other"))
sm$logratio <- log(sm$raw_mean / sm$ref_mean)
sm$log_ref <- log(sm$ref_mean)

use <- !sm$failed & sm$valid_hours >= 200 & !is.na(sm$ref_mean) & sm$ref_mean >= 2 &
       is.finite(sm$logratio) & !is.na(sm$rh)
md <- sm[use, ]
# within-sensor models need sensors followed for at least 6 months
span <- tapply(md$age_yr, md$location_id, function(z) diff(range(z)))
md$long <- md$location_id %in% as.numeric(names(span)[span >= 0.5])
write.csv(sm, file.path(rdir, "ref", "age_model_data.csv"), row.names = FALSE)

# ---- clustered (CR1) variance ------------------------------------------------------------------
cl_vcov <- function(fit, cl) {
  q <- fit$qr; k <- fit$rank; piv <- q$pivot[seq_len(k)]
  X <- model.matrix(fit)[, piv, drop = FALSE]; e <- resid(fit)
  bread <- chol2inv(qr.R(q)[seq_len(k), seq_len(k), drop = FALSE])
  u <- rowsum(X * e, cl); G <- nrow(u); n <- nrow(X)
  V <- (G / (G - 1)) * ((n - 1) / (n - k)) * bread %*% crossprod(u) %*% bread
  dimnames(V) <- list(colnames(X), colnames(X)); V
}
age_est <- function(fit, data, label, design, pct = TRUE) {
  V <- cl_vcov(fit, data$location_id); b <- coef(fit)[["age_yr"]]; se <- sqrt(V["age_yr", "age_yr"])
  G <- length(unique(data$location_id)); tq <- qt(0.975, G - 1)
  tr <- if (pct) function(z) 100 * (exp(z) - 1) else function(z) z
  data.frame(model = label, design = design, sensors = G, sensor_months = nrow(data),
             estimate = round(tr(b), 2), lo95 = round(tr(b - tq * se), 2), hi95 = round(tr(b + tq * se), 2),
             p = signif(2 * pt(-abs(b / se), G - 1), 2),
             unit = if (pct) "% change in raw/reference ratio per year" else "percentage points per year")
}

dA <- md[md$long, ]
fA <- lm(logratio ~ age_yr + moy + log_ref + rh + factor(ref_series) + factor(location_id), data = dA)
fB <- lm(logratio ~ age_yr + cal + log_ref + rh + ref_class, data = md)
dC <- dA[!dA$location_id %in% ever_failed, ]
fC <- lm(logratio ~ age_yr + moy + log_ref + rh + factor(ref_series) + factor(location_id), data = dC)
dA$post2025 <- as.numeric(dA$month >= "2025-01")
fE <- lm(logratio ~ age_yr + post2025 + moy + log_ref + rh + factor(ref_series) + factor(location_id), data = dA)
fD <- lm(pct_zero ~ age_yr + moy + log_ref + rh + factor(ref_series) + factor(location_id), data = dA)

est <- rbind(age_est(fA, dA, "A", "Within-sensor (sensor FE + season)"),
             age_est(fB, md, "B", "Within-time (calendar-month FE)"),
             age_est(fC, dC, "C", "Within-sensor, never-failed sensors"),
             age_est(fD, dA, "D", "Within-sensor, share of zero hours", pct = FALSE),
             age_est(fE, dA, "E", "Within-sensor + step at Jan 2025"))
VE <- cl_vcov(fE, dA$location_id)
step <- data.frame(term = "post2025 step (model E)", estimate_pct = round(100 * (exp(coef(fE)[["post2025"]]) - 1), 1),
                   se_log = round(sqrt(VE["post2025", "post2025"]), 3))
write.csv(est, file.path(rdir, "ref", "age_model_estimates.csv"), row.names = FALSE)

# ---- each sensor's own trend (>= 12 months followed) ----------------------------------------------
per <- do.call(rbind, lapply(split(dA, dA$location_id), function(x) {
  if (diff(range(x$age_yr)) < 1 || nrow(x) < 10) return(NULL)
  f <- lm(logratio ~ age_yr + log_ref + rh, data = x)
  s <- summary(f)$coefficients
  b <- s["age_yr", 1]; se <- s["age_yr", 2]; tq <- qt(0.975, f$df.residual)
  data.frame(location_id = x$location_id[1], name = x$name[1], months = nrow(x),
             years_followed = round(diff(range(x$age_yr)), 1),
             failed_ever = x$location_id[1] %in% ever_failed,
             pct_per_yr = round(100 * (exp(b) - 1), 1),
             lo95 = round(100 * (exp(b - tq * se) - 1), 1), hi95 = round(100 * (exp(b + tq * se) - 1), 1))
}))
per <- per[order(per$pct_per_yr), ]
write.csv(per, file.path(rdir, "ref", "age_per_sensor.csv"), row.names = FALSE)

# ---- figure 4: estimates and per-sensor trends ------------------------------------------------------
col_ag <- "#2a78d6"; col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"
e3 <- est[est$model %in% c("A", "B", "C", "E"), ]
rows_all <- rbind(
  data.frame(lab = paste0(e3$model, ". ", e3$design, " (", e3$sensors, " sensors)"),
             est = e3$estimate, lo = e3$lo95, hi = e3$hi95, kind = "model"),
  data.frame(lab = paste0(substr(per$name, 1, 28), ifelse(per$failed_ever, " *", ""),
                          " (", per$years_followed, " yr)"),
             est = per$pct_per_yr, lo = per$lo95, hi = per$hi95, kind = "sensor"))
nr <- nrow(rows_all)
png(file.path(figdir, "fig4_age_effects.png"), width = 2000, height = 260 + 46 * (nr + 2), res = 170)
par(bg = col_bg, fg = col_axis, col.axis = col_muted, family = "sans", las = 1, tcl = -0.25,
    mar = c(4.2, 19, 4.4, 1.5), mgp = c(2.4, 0.5, 0))
nm <- nrow(e3)
ypos <- c(seq_len(nm), nm + 1.5 + seq_len(nr - nm))
xl <- range(c(-60, 60, pmax(pmin(rows_all$lo, 150), -100), pmin(rows_all$hi, 150)), na.rm = TRUE)
plot(NA, xlim = xl, ylim = c(max(ypos) + 0.7, 0.3), yaxt = "n", xaxt = "n", xlab = "", ylab = "", bty = "n")
abline(v = pretty(xl), col = col_grid, lwd = 0.8); abline(v = 0, col = col_axis, lwd = 1.4)
axis(1, at = pretty(xl), labels = paste0(pretty(xl), "%"), lwd = 0)
segments(pmax(rows_all$lo, xl[1]), ypos, pmin(rows_all$hi, xl[2]), ypos,
         col = ifelse(rows_all$kind == "model", col_ag, col_muted), lwd = ifelse(rows_all$kind == "model", 2.5, 1.2))
points(rows_all$est, ypos, pch = ifelse(rows_all$kind == "model", 18, 19),
       cex = ifelse(rows_all$kind == "model", 1.6, 0.8),
       col = ifelse(rows_all$kind == "model", col_ag, col_ink2))
axis(2, at = ypos, labels = rows_all$lab, lwd = 0, cex.axis = 0.66, col.axis = col_ink2)
mtext("Pooled models", side = 2, at = 0.4, line = 0.5, adj = 1, cex = 0.72, col = col_ink, font = 2, las = 1)
mtext("Individual sensors (followed >= 1 year)", side = 2, at = nm + 1.0, line = 0.5, adj = 1,
      cex = 0.72, col = col_ink, font = 2, las = 1)
mtext("Change in raw AirGradient / reference ratio per year of sensor age", side = 3, adj = 0,
      line = 2.4, cex = 1.05, col = col_ink, font = 2, at = xl[1])
mtext("Point = estimate, line = 95% CI; * = sensor had a failed month (failed months excluded); 0 = no change with age",
      side = 3, adj = 0, line = 1.0, cex = 0.68, col = col_ink2, at = xl[1])
mtext("% per year", side = 1, line = 2.4, cex = 0.8, col = col_ink2)
invisible(dev.off())

# ---- console summary -----------------------------------------------------------------------------------
cat("Sensor-months in analysis:", nrow(md), "from", length(unique(md$location_id)), "sensors",
    "| within-sensor set:", nrow(dA), "from", length(unique(dA$location_id)), "sensors\n\n")
print(est, row.names = FALSE)
cat("\nModel E step at Jan 2025:", step$estimate_pct, "% (SE", step$se_log, "on log scale)\n")
cat("\nPer-sensor trends (sensors followed >= 1 year):", nrow(per), "sensors |",
    sum(per$hi95 < 0), "significantly decreasing |", sum(per$lo95 > 0), "significantly increasing\n")
print(per[, c("name", "years_followed", "failed_ever", "pct_per_yr", "lo95", "hi95")], row.names = FALSE)
cat("\nOther covariates in model A (log ratio units):\n")
VA <- cl_vcov(fA, dA$location_id)
for (k in c("log_ref", "rh")) cat(sprintf("  %-8s %+.3f (SE %.3f)\n", k, coef(fA)[[k]], sqrt(VA[k, k])))
cat("\nFigure written to", file.path(figdir, "fig4_age_effects.png"), "\n")
