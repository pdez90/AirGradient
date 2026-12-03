# =============================================================================
# AirGradient vs reference: failure flags, EPA correction, monthly drift
#
# Input : ref/paired_ag_aqs_hourly.csv.gz (script 05), ag_sites.csv (script 02)
# Output: ref/sensor_month_metrics.csv     one row per sensor x calendar month
#         ref/paired_flagged.rds            hourly pairs + flags (for script 07)
#         ref/hourly_flags_summary.csv      flag counts per sensor
#         figures/fig1_watchlist_daily.png  daily AG vs reference, watch list
#         figures/fig2_monthly_r_heatmap.png monthly correlation, all sensors
#         figures/fig3_bias_vs_age.png      corrected bias vs sensor age
# Base R only.
#
# ---- Pre-specified hourly flags (decided before looking at drift results) ---
#   missing : pm25_raw is NA although the monitor reported that hour (a PM
#             channel dropout: other channels still report, so it is a fault)
#   dup     : hour with two conflicting AirGradient rows (May 2025-Feb 2026 issue)
#   high    : pm25_raw > 1000 ug/m3 (beyond the Plantower PMS5003 range)
#   stuck   : same pm25_raw >= 5 ug/m3 for >= 6 consecutive hours (runs of
#             0-1 ug/m3 are normal at clean sites, so they are not flagged)
#   flat    : pm25_raw >= 50 with PM1, PM2.5 and PM10 within 1 ug/m3 of each
#             other (healthy Plantower readings keep PM1 < PM2.5 < PM10)
#   gross   : pm25_raw > 10 x reference + 50 (gross disagreement; this one uses
#             the reference, so report results with and without it)
# A sensor-month is "failed" if > 25% of its hours carry a hardware flag
# (missing / high / stuck / flat / gross); metrics use unflagged hours only.
#
# ---- Correction ---------------------------------------------------------------
# EPA extended US-wide correction for PurpleAir (Barkjohn et al. 2021, extended
# for smoke 2022), applied to pm25_raw with RH. CAUTION: derived for the
# PurpleAir CF=1 channel; whether AirGradient "PM2.5 raw" is CF=1 or ATM is
# still open (asked Nick). Identical below ~30 ug/m3, so most hours unaffected.
# RH: raw sensor RH (rh_raw). Using the compensated rh_corr worsened agreement (script 24).
# =============================================================================

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)
figdir <- file.path(root, "figures")
dir.create(figdir, showWarnings = FALSE)

# Sensors to show in figure 1 (failed or puzzling in the first pass)
watch <- c(75195, 58250, 59516, 58248, 58249, 58113, 171606)

# ---- read ------------------------------------------------------------------------
d <- read.csv(file.path(rdir, "ref", "paired_ag_aqs_hourly.csv.gz"),
              stringsAsFactors = FALSE)
d$utc_time <- as.POSIXct(d$utc_time, tz = "UTC")
d$dup_conflict <- as.logical(d$dup_conflict)
d <- d[order(d$location_id, d$utc_time), ]
sites <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
d$install <- as.POSIXct(sites$first_utc[match(d$location_id, sites$location_id)], tz = "UTC")

# ---- flags -------------------------------------------------------------------------
pm <- d$pm25_raw
d$f_missing <- is.na(pm)
d$f_dup     <- d$dup_conflict %in% TRUE
d$f_high    <- !is.na(pm) & pm > 1000
same <- c(FALSE, pm[-1] == pm[-length(pm)] &
                 d$location_id[-1] == d$location_id[-nrow(d)] &
                 diff(as.numeric(d$utc_time)) == 3600)
same[is.na(same)] <- FALSE
run_id  <- cumsum(!same)
run_len <- ave(run_id, run_id, FUN = length)
d$f_stuck <- !is.na(pm) & pm >= 5 & run_len >= 6
d$f_flat  <- !is.na(pm) & pm >= 50 & !is.na(d$pm1) & !is.na(d$pm10) &
             abs(d$pm1 - pm) < 1 & abs(d$pm10 - pm) < 1
d$f_gross <- !is.na(pm) & !is.na(d$ref_pm25) & pm > 10 * d$ref_pm25 + 50
d$f_hw    <- d$f_missing | d$f_high | d$f_stuck | d$f_flat | d$f_gross
d$valid   <- !(d$f_missing | d$f_dup | d$f_hw) & !is.na(d$ref_pm25)

flag_summary <- aggregate(cbind(hours = 1, missing = f_missing, dup = f_dup, high = f_high,
                                stuck = f_stuck, flat = f_flat, gross = f_gross,
                                any_hw = f_hw, valid = valid) ~
                            location_id + location_name, data = d, FUN = sum)
write.csv(flag_summary[order(-flag_summary$any_hw), ],
          file.path(rdir, "ref", "hourly_flags_summary.csv"), row.names = FALSE)

# ---- EPA extended correction ----------------------------------------------------------
epa_corr <- function(pa, rh) {
  out <- rep(NA_real_, length(pa))
  pa[is.na(rh)] <- NA                      # correction needs RH
  ok <- !is.na(pa)
  a <- ok & pa < 30
  out[a] <- 0.524 * pa[a] - 0.0862 * rh[a] + 5.75
  b <- ok & pa >= 30 & pa < 50
  w <- pa[b] / 20 - 3 / 2
  out[b] <- (0.786 * w + 0.524 * (1 - w)) * pa[b] - 0.0862 * rh[b] + 5.75
  c1 <- ok & pa >= 50 & pa < 210
  out[c1] <- 0.786 * pa[c1] - 0.0862 * rh[c1] + 5.75
  e <- ok & pa >= 210 & pa < 260
  w <- pa[e] / 50 - 21 / 5
  out[e] <- (0.69 * w + 0.786 * (1 - w)) * pa[e] - 0.0862 * rh[e] * (1 - w) +
            2.966 * w + 5.75 * (1 - w) + 8.84e-4 * pa[e]^2 * w
  f <- ok & pa >= 260
  out[f] <- 2.966 + 0.69 * pa[f] + 8.84e-4 * pa[f]^2
  out
}
rh <- d$rh_raw   # raw RH, as AirGradient applies the EPA correction (rh_corr made agreement worse, script 24)
d$pm25_epa <- epa_corr(d$pm25_raw, rh)
d$rh_used  <- rh
# hourly table with flags, reused by 07_evaluation.R
saveRDS(d, file.path(rdir, "ref", "paired_flagged.rds"))

# ---- sensor-month metrics -----------------------------------------------------------------
d$month <- format(d$utc_time, "%Y-%m")
key <- paste(d$location_id, d$month)
metrics <- do.call(rbind, lapply(split(seq_len(nrow(d)), key), function(i) {
  x <- d[i, ]
  v <- x[x$valid & !is.na(x$pm25_epa), ]
  ok <- nrow(v) >= 3
  data.frame(
    location_id = x$location_id[1], name = x$location_name[1], site_id = x$site_id[1],
    month = x$month[1],
    age_months = round(pmax(0, as.numeric(difftime(as.POSIXct(paste0(x$month[1], "-15"), tz = "UTC"),
                                           x$install[1], units = "days"))) / 30.44, 1),
    hours = nrow(x), valid_hours = nrow(v),
    pct_hw_flag = round(100 * mean(x$f_hw), 1),
    pct_zero = round(100 * mean(x$pm25_raw == 0, na.rm = TRUE), 1),
    ref_series = names(sort(table(paste(x$ref_param, x$ref_poc, x$ref_method_code)),
                            decreasing = TRUE))[1],
    ref_mean = if (ok) mean(v$ref_pm25) else NA,
    raw_mean = if (ok) mean(v$pm25_raw) else NA,
    epa_mean = if (ok) mean(v$pm25_epa) else NA,
    r = if (ok) suppressWarnings(cor(v$pm25_epa, v$ref_pm25)) else NA,
    slope = if (ok) unname(coef(lm(pm25_epa ~ ref_pm25, v))[2]) else NA,
    intercept = if (ok) unname(coef(lm(pm25_epa ~ ref_pm25, v))[1]) else NA,
    bias = if (ok) mean(v$pm25_epa - v$ref_pm25) else NA,
    rmse = if (ok) sqrt(mean((v$pm25_epa - v$ref_pm25)^2)) else NA)
}))
metrics$status <- ifelse(metrics$pct_hw_flag > 25, "failed",
                  ifelse(metrics$valid_hours >= 200 & !is.na(metrics$r) & metrics$r < 0.5,
                         "low agreement", "ok"))
metrics <- metrics[order(metrics$location_id, metrics$month), ]
num <- sapply(metrics, is.numeric)
metrics[num] <- lapply(metrics[num], function(z) round(z, 3))
write.csv(metrics, file.path(rdir, "ref", "sensor_month_metrics.csv"), row.names = FALSE)

# ---- plotting helpers (reference palette, light) --------------------------------------------
col_ag   <- "#2a78d6"; col_ref <- "#eb6834"; col_fail <- "#d03b3b"
col_ink  <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"
setup_par <- function(...) par(bg = col_bg, fg = col_axis, col.axis = col_muted,
                               col.lab = col_ink2, col.main = col_ink, family = "sans",
                               las = 1, tcl = -0.25, mgp = c(2.4, 0.5, 0), ...)

# ---- figure 1: daily means, watch list -------------------------------------------------------
d$day <- as.Date(d$utc_time)
w <- d[d$location_id %in% watch & !d$f_dup, ]
png(file.path(figdir, "fig1_watchlist_daily.png"), width = 2000, height = 300 * length(watch) + 160, res = 170)
setup_par(mfrow = c(length(watch), 1), mar = c(1.6, 4.2, 2.0, 1), oma = c(2.2, 0, 3.2, 0))
xr <- range(w$day)
for (id in watch) {
  x <- w[w$location_id == id, ]
  if (!nrow(x)) next
  dd <- aggregate(cbind(ag = pm25_raw, ref = ref_pm25, hw = as.numeric(f_hw)) ~ day, x,
                  FUN = mean, na.action = na.pass)
  dd$ag  <- pmax(dd$ag, 0.3); dd$ref <- pmax(dd$ref, 0.3)
  # break lines across gaps > 3 days instead of drawing straight connectors
  gap <- which(diff(dd$day) > 3)
  if (length(gap)) {
    br <- dd[gap, ]; br$day <- br$day + 1; br$ag <- NA; br$ref <- NA; br$hw <- NA
    dd <- rbind(dd, br); dd <- dd[order(dd$day), ]
  }
  plot(NA, xlim = xr, ylim = c(0.3, 5000), log = "y", xaxt = "n", yaxt = "n",
       xlab = "", ylab = "", bty = "n")
  bad <- dd$day[!is.na(dd$hw) & dd$hw > 0.5]
  if (length(bad)) rect(bad - 0.5, 0.3, bad + 0.5, 5000, col = adjustcolor(col_fail, 0.15), border = NA)
  abline(h = c(1, 10, 100, 1000), col = col_grid, lwd = 0.8)
  axis(2, at = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1000"), lwd = 0, lwd.ticks = 0)
  yrs <- seq(as.Date("2023-01-01"), as.Date("2027-01-01"), by = "6 months")
  axis(1, at = yrs, labels = format(yrs, "%b %Y"), lwd = 0, lwd.ticks = 0)
  lines(dd$day, dd$ref, col = col_ref, lwd = 1.2)
  lines(dd$day, dd$ag,  col = col_ag,  lwd = 1.2)
  s <- flag_summary[flag_summary$location_id == id, ]
  title(main = sprintf("%s  (id %d, %s m from monitor)", x$location_name[1], id,
                       round(x$dist_m[1])), adj = 0, font.main = 1, cex.main = 1.05, line = 0.6)
  mtext(sprintf("hardware-flagged hours: %d of %d", s$any_hw, s$hours),
        side = 3, adj = 1, line = 0.6, cex = 0.72, col = col_ink2)
}
mtext("Daily mean PM2.5 (ug/m3, log scale): AirGradient raw vs reference monitor", side = 3,
      outer = TRUE, adj = 0.01, line = 1.6, cex = 1.05, col = col_ink, font = 2)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("topright", inset = c(0.005, 0.004), horiz = TRUE, bty = "n", cex = 0.85, text.col = col_ink2,
       legend = c("AirGradient (raw)", "Reference monitor", "Day >50% hardware-flagged"),
       col = c(col_ag, col_ref, NA), lwd = c(2, 2, NA),
       fill = c(NA, NA, adjustcolor(col_fail, 0.25)), border = NA, x.intersp = 0.6)
invisible(dev.off())

# ---- figure 2: monthly r heatmap (sensors x calendar month) -----------------------------------
m <- metrics
months <- sort(unique(m$month))
first <- tapply(m$month, m$location_id, min)
ids <- names(sort(first))
lab <- sapply(ids, function(i) substr(m$name[m$location_id == i][1], 1, 26))
ramp <- colorRampPalette(c("#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"))(100)
png(file.path(figdir, "fig2_monthly_r_heatmap.png"), width = 2200, height = 60 + 36 * length(ids) + 260, res = 170)
setup_par(mar = c(4.5, 13, 3.6, 7))
plot(NA, xlim = c(0.5, length(months) + 0.5), ylim = c(length(ids) + 0.5, 0.5),
     xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n", xaxs = "i", yaxs = "i")
for (k in seq_along(ids)) {
  mk <- m[m$location_id == ids[k], ]
  j  <- match(mk$month, months)
  colr <- ifelse(mk$status == "failed", col_fail,
          ifelse(is.na(mk$r) | mk$valid_hours < 100, "#f0efec",
                 ramp[pmax(1, pmin(100, round(pmax(mk$r, 0) * 100)))]))
  rect(j - 0.46, k - 0.42, j + 0.46, k + 0.42, col = colr, border = NA)
  low <- mk$status == "low agreement"
  if (any(low)) points(j[low], rep(k, sum(low)), pch = 4, cex = 0.55, col = "#ffffff", lwd = 1.2)
}
axis(2, at = seq_along(ids), labels = paste0(lab, " (", ids, ")"), lwd = 0, cex.axis = 0.62, col.axis = col_ink2)
jan <- which(substr(months, 6, 7) %in% c("01", "07"))
axis(1, at = jan, labels = months[jan], lwd = 0, cex.axis = 0.7)
title(main = "Monthly hourly correlation (r) of EPA-corrected AirGradient vs reference",
      adj = 0, font.main = 2, cex.main = 1.0, line = 2.2)
mtext("Sensors ordered by first paired month; grey = <100 valid hours; red = failed month (>25% hours flagged); x = r < 0.5",
      side = 3, adj = 0, line = 0.9, cex = 0.68, col = col_ink2)
# colour key
usr <- par("usr"); xk <- usr[2] + 1.2; yk <- seq(length(ids) * 0.15, length(ids) * 0.65, length.out = 101)
par(xpd = TRUE)
for (i in 1:100) rect(xk, yk[102 - i], xk + 1.2, yk[101 - i], col = ramp[i], border = NA)
text(xk + 1.6, yk[c(101, 51, 1)], c("0", "0.5", "1"), adj = 0, cex = 0.65, col = col_muted)
text(xk, yk[1] - 1.2, "r", adj = 0, cex = 0.75, col = col_ink2)
rect(xk, yk[101] + 1, xk + 1.2, yk[101] + 2, col = col_fail, border = NA)
text(xk + 1.6, yk[101] + 1.5, "failed", adj = 0, cex = 0.65, col = col_muted)
par(xpd = FALSE)
invisible(dev.off())

# ---- figure 3: corrected normalized bias vs sensor age -----------------------------------------
ok <- metrics$status != "failed" & metrics$valid_hours >= 200 & !is.na(metrics$bias) & metrics$ref_mean > 1
mm <- metrics[ok, ]
mm$nbias <- 100 * mm$bias / mm$ref_mean
span <- tapply(mm$age_months, mm$location_id, function(z) diff(range(z)))
long <- names(span)[span >= 12]
png(file.path(figdir, "fig3_bias_vs_age.png"), width = 2000, height = 1100, res = 170)
setup_par(mar = c(4.2, 4.6, 3.6, 1))
plot(NA, xlim = c(0, max(mm$age_months, na.rm = TRUE)), ylim = c(-100, 150),
     xlab = "Sensor age (months since first AirGradient report)",
     ylab = "Monthly bias, % of reference mean", bty = "n", yaxt = "n", xaxt = "n")
abline(h = seq(-100, 150, 50), col = col_grid, lwd = 0.8)
abline(h = 0, col = col_axis, lwd = 1.2)
axis(2, at = seq(-100, 150, 50), lwd = 0); axis(1, at = seq(0, 60, 6), lwd = 0)
for (id in long) {
  z <- mm[mm$location_id == id, ]
  lines(z$age_months, z$nbias, col = adjustcolor(col_muted, 0.55), lwd = 0.9)
}
zl <- mm[mm$location_id %in% long, ]
zl$bin <- floor(zl$age_months / 3) * 3 + 1.5
med <- aggregate(nbias ~ bin, zl, median)
nb  <- aggregate(nbias ~ bin, zl, length)
med <- med[nb$nbias >= 5, ]
lines(med$bin, med$nbias, col = col_ag, lwd = 2.5)
points(med$bin, med$nbias, col = col_ag, pch = 19, cex = 0.7)
title(main = "Does EPA-corrected AirGradient bias change as sensors age?", adj = 0,
      font.main = 2, cex.main = 1.0, line = 2.2)
mtext(sprintf("%d sensors with >= 12 months of paired data; grey = each sensor, blue = median per 3-month age bin (>= 5 sensors); failed months excluded",
              length(long)), side = 3, adj = 0, line = 0.9, cex = 0.68, col = col_ink2)
invisible(dev.off())

# ---- console summary ---------------------------------------------------------------------------
cat("Paired hours:", nrow(d), "| valid:", sum(d$valid),
    sprintf("(%.1f%%)", 100 * mean(d$valid)), "\n")
cat("Hardware flags: missing PM", sum(d$f_missing), "| high", sum(d$f_high),
    "| stuck", sum(d$f_stuck), "| flat", sum(d$f_flat), "| gross", sum(d$f_gross),
    "| (duplicate hours excluded:", sum(d$f_dup), ")\n\n")
cat("Sensor-months by status:\n"); print(table(metrics$status))
cat("\nSensors with any failed month:\n")
fm <- metrics[metrics$status == "failed", ]
print(aggregate(month ~ location_id + name, fm, function(z) paste(z, collapse = " ")), row.names = FALSE)
cat("\nFigures written to", figdir, "\n")
