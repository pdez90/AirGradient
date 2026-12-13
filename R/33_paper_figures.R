# 33_paper_figures.R
# Three summary figures for the paper, drawn from results the other scripts have already written:
#   fig21_study_design.png        how the network branches into the samples used in each analysis
#   fig22_heat_infiltration.png   indoor temperature in hot weather and summer vs winter infiltration, by region
#   fig23_smoke_heat_models.png   fixed-effects estimates from script 32 with 95% confidence intervals
#
# Inputs : sites/table_s1_country.csv (18), ref/eval_sensor_24h.csv (07), openaq/eval_by_region.csv (19),
#          co2/co2_correction_validation.csv (11), nox/nox_index_by_sensor.csv (17), nox_global/nox_index_by_region.csv (23),
#          smoke_joint/region_models.csv (25), overheating/{by_region,by_outdoor_bin}.csv (30),
#          ventilation_global/by_region.csv (22), smoke_heat/{by_daytype,models}.csv (32), purpleair_same_period/metrics.csv (29)
# Outputs: figures/fig21_study_design.png, figures/fig22_heat_infiltration.png, figures/fig23_smoke_heat_models.png

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
figdir <- file.path(root, "figures"); dir.create(figdir, showWarnings = FALSE)
rd <- function(f) { p <- file.path(rdir, f); if (!file.exists(p)) stop("missing ", f, " - run the script that makes it first"); read.csv(p, stringsAsFactors = FALSE) }
fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
png <- function(...) grDevices::png(..., type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))   # renders °, µ and ≥ on any system

col_na <- "#2a78d6"; col_eu <- "#eb6834"; col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"; col_box <- "#eef3fa"; col_box2 <- "#fdf0e9"
par_ag <- function(...) par(bg = col_bg, fg = col_axis, col.axis = col_muted, col.lab = col_ink2, family = "sans", las = 1, tcl = -0.25, ...)

# ---- 1. study design --------------------------------------------------------------------------
REGISTERED <- 7443   # registered locations in the AirGradient export (script 01 log); all other counts are read from files
s1 <- rd("sites/table_s1_country.csv")
n_mon <- sum(s1$total); n_in <- sum(s1$Indoor); n_out <- sum(s1$Outdoor)
n_us_pm <- length(unique(rd("ref/eval_sensor_24h.csv")[[1]]))
n_intl_pm <- sum(rd("openaq/eval_by_region.csv")$sensors)
n_co2 <- nrow(rd("co2/co2_correction_validation.csv"))
n_no2 <- nrow(rd("nox/nox_index_by_sensor.csv")) + sum(rd("nox_global/nox_index_by_region.csv")$sensors)
rm_ <- rd("smoke_joint/region_models.csv"); n_smoke <- rm_$homes[rm_$version == "EPA on ATM, raw RH" & grepl("protection", rm_$outcome)][1]
ob <- rd("overheating/by_region.csv"); n_heat <- sum(ob$homes[grepl("^local", ob$heatwave)])
bd <- rd("smoke_heat/by_daytype.csv")
n_sh <- bd$homes[bd$region == "All" & bd$type == "neither"]
sh_na <- bd$homes[bd$region == "North America" & bd$type == "smoke + heat"]; sh_eu <- bd$homes[bd$region == "Europe" & bd$type == "smoke + heat"]
pa <- rd("purpleair_same_period/metrics.csv")
n_pa <- pa$homes[pa$network == "PurpleAir" & pa$metric == "home-days" & pa$pm == "EPA-corrected"][1]

box <- function(x, y, w, h, title, sub = NULL, fill = col_box, bold = FALSE, lty = 1) {
  rect(x - w / 2, y - h / 2, x + w / 2, y + h / 2, col = fill, border = col_axis, lwd = 1.2, lty = lty)
  nl <- if (is.null(sub)) 0 else length(strsplit(sub, "\n")[[1]])
  text(x, y + 0.014 * nl, title, cex = 0.86, col = col_ink, font = if (bold) 2 else 1)
  if (nl) text(x, y - 0.03 * (nl == 1) - 0.012 * (nl > 1) - 0.012 * (nl - 1), sub, cex = 0.72, col = col_ink2)
}
arr <- function(x0, y0, x1, y1) arrows(x0, y0, x1, y1, length = 0.07, col = col_muted, lwd = 1.2)
png(file.path(figdir, "fig21_study_design.png"), width = 2600, height = 1550, res = 220)
par_ag(mar = c(0.2, 0.2, 0.2, 0.2)); plot.new(); plot.window(c(0, 1), c(0, 1))
box(0.5, 0.94, 0.38, 0.08, sprintf("%s registered locations", fmt(REGISTERED)), "AirGradient export, 2019 to 1 October 2026")
box(0.5, 0.79, 0.38, 0.08, sprintf("%s monitors with coordinates", fmt(n_mon)), sprintf("%s countries", nrow(s1)))
arr(0.5, 0.90, 0.5, 0.83)
box(0.27, 0.63, 0.30, 0.08, sprintf("%s outdoor monitors", fmt(n_out)), "measurement evaluation", bold = TRUE)
box(0.73, 0.63, 0.30, 0.08, sprintf("%s indoor monitors", fmt(n_in)), "indoor exposure analyses", fill = col_box2, bold = TRUE)
arr(0.42, 0.75, 0.30, 0.67); arr(0.58, 0.75, 0.70, 0.67)
ys <- c(0.48, 0.355, 0.23, 0.105)
ev <- list(c("PM2.5, United States", sprintf("%s sensors, AQS monitor within 1 km", n_us_pm)),
           c("PM2.5, other countries", sprintf("%s sensors, OpenAQ monitor within 2 km", n_intl_pm)),
           c("CO2", sprintf("%s sensors near BEACO2N nodes", n_co2)),
           c("NOx index", sprintf("%s sensors within 2 km of NO2 monitors", n_no2)))
segments(0.12, 0.63, 0.06, 0.63, col = col_muted, lwd = 1.2); segments(0.06, 0.63, 0.06, ys[4], col = col_muted, lwd = 1.2)
for (k in seq_along(ev)) { box(0.27, ys[k], 0.34, 0.095, ev[[k]][1], ev[[k]][2]); arr(0.06, ys[k], 0.10, ys[k]) }
ix <- list(c("Wildfire smoke", sprintf("%s homes in the regional smoke models", fmt(n_smoke))),
           c("Heatwaves", sprintf("%s homes with heatwave and other warm-season days", fmt(n_heat))),
           c("Smoke and heat together", sprintf("%s homes; smoke + heat days in\n%s North American and %s European homes", fmt(n_sh), sh_na, sh_eu)))
segments(0.88, 0.63, 0.95, 0.63, col = col_muted, lwd = 1.2); segments(0.95, 0.63, 0.95, ys[3], col = col_muted, lwd = 1.2)
for (k in seq_along(ix)) { box(0.73, ys[k], 0.40, 0.095, ix[[k]][1], ix[[k]][2], fill = if (k == 3) "#fbe2d4" else col_box2, bold = k == 3); arr(0.95, ys[k], 0.93, ys[k]) }
box(0.73, ys[4], 0.40, 0.095, "Comparison network (separate)", sprintf("%s PurpleAir indoor/outdoor pairs, 2022-2025", fmt(n_pa)), fill = col_bg, lty = 2)
invisible(dev.off())

# ---- 2. heat and summer infiltration -----------------------------------------------------------
bins <- rd("overheating/by_outdoor_bin.csv"); vg <- rd("ventilation_global/by_region.csv")
vg <- vg[vg$by == "region", ]
png(file.path(figdir, "fig22_heat_infiltration.png"), width = 2700, height = 1000, res = 190)
par_ag(mfrow = c(1, 3), mar = c(4.6, 4.2, 3, 1), oma = c(0, 0, 0.5, 0))
lv <- c("<15", "15-20", "20-24", "24-27", "27-30", ">=30")
plot(NA, xlim = c(1, 6), ylim = c(20, 29), xaxt = "n", xlab = "Outdoor daily mean (°C)", ylab = "Indoor temperature (°C)",
     main = "(a) Indoor daily mean by outdoor temperature", font.main = 1, cex.main = 1)
axis(1, at = 1:6, labels = c("<15", "15–20", "20–24", "24–27", "27–30", "≥30"), col = NA)
abline(h = 26, col = col_grid, lty = 2)
for (r in c("North America", "Europe")) { z <- bins[bins$rgroup == r, ]; z <- z[match(lv, z$bin), ]
  cl <- if (r == "Europe") col_eu else col_na
  lines(1:6, z$in_mean, col = cl, lwd = 2); points(1:6, z$in_mean, pch = 21, bg = col_bg, col = cl, cex = 1.3)
  lines(1:6, z$in_night, col = cl, lwd = 1.2, lty = 3) }
legend("topleft", c("North America", "Europe", "dotted: night (00–05 h)"), col = c(col_na, col_eu, col_muted), lty = c(1, 1, 3),
       lwd = 2, bty = "n", cex = 0.85, text.col = col_ink2)
lo <- ob[grepl("^local", ob$heatwave) & ob$homes >= 10 & ob$rgroup != "Other", ]
lo <- lo[order(-lo$pct_homes_night_over26), ]
bp <- barplot(lo$pct_homes_night_over26, names.arg = sub(" ", "\n", lo$rgroup), col = ifelse(lo$rgroup == "Europe", col_eu, ifelse(lo$rgroup == "North America", col_na, "#b9b8b0")),
              border = NA, ylim = c(0, 100), ylab = "% of homes", cex.names = 0.8, main = "(b) Homes above 26 °C on most heatwave nights", font.main = 1, cex.main = 1)
text(bp, lo$pct_homes_night_over26 + 4, sprintf("%.0f%%\n(n=%d)", lo$pct_homes_night_over26, lo$homes), cex = 0.72, col = col_ink2)
rg <- c("North America", "Europe", "Southeast Asia", "Oceania")
v <- vg[match(rg, vg$level), ]
plot(NA, xlim = c(0.5, length(rg) + 0.5), ylim = c(0, 0.6), xaxt = "n", xlab = "", ylab = "Night-time infiltration slope (Finf)",
     main = "(c) Infiltration on cold and warm nights", font.main = 1, cex.main = 1)
axis(1, at = seq_along(rg), labels = sub(" ", "\n", rg), col = NA, padj = 0.5)
ok_c <- !is.na(v$n_finf_cold) & v$n_finf_cold >= 5; ok_w <- !is.na(v$n_finf_warm) & v$n_finf_warm >= 5
segments(seq_along(rg) - 0.12, ifelse(ok_c, v$finf_cold, NA), seq_along(rg) + 0.12, ifelse(ok_w, v$finf_warm, NA), col = col_grid, lwd = 2)
points(seq_along(rg) - 0.12, ifelse(ok_c, v$finf_cold, NA), pch = 21, bg = col_bg, col = col_na, cex = 1.5)
points(seq_along(rg) + 0.12, ifelse(ok_w, v$finf_warm, NA), pch = 19, col = col_eu, cex = 1.5)
text(seq_along(rg) + 0.12, ifelse(ok_w, v$finf_warm, NA) + 0.04, ifelse(ok_w, sprintf("n=%d", v$n_finf_warm), ""), cex = 0.7, col = col_ink2)
legend("topleft", c("cold nights (< 10 °C)", "warm nights (≥ 20 °C)"), pch = c(21, 19), col = c(col_na, col_eu), pt.bg = col_bg, bty = "n", cex = 0.85, text.col = col_ink2)
invisible(dev.off())

# ---- 3. fixed-effects estimates from script 32 -------------------------------------------------
m <- rd("smoke_heat/models.csv")
m <- m[m$region %in% c("North America", "Europe"), ]
spec <- data.frame(hd = c("heatwave", "hot day", "heatwave", "heatwave"),
                   ac = c("all homes", "all homes", "stays cool (AC likely)", "hot indoors (AC unlikely)"),
                   lab = c("Heatwave days, all homes", "Single hot days, all homes", "Heatwave days, homes that stay cool", "Heatwave days, homes hot indoors"))
panel <- function(model, term, main, xlab, labs = FALSE) {
  rows <- do.call(rbind, lapply(seq_len(nrow(spec)), function(i) do.call(rbind, lapply(c("North America", "Europe"), function(r) {
    if (model != "indoor PM2.5" && spec$hd[i] == "hot day") return(NULL)   # the temperature models do not use the heat definition
    z <- m[m$model == model & m$term == term & m$region == r & m$ac == spec$ac[i] & startsWith(m$heat_definition, spec$hd[i]), ]
    if (!nrow(z)) return(NULL)
    data.frame(i = i, r = r, est = z$estimate, lo = z$estimate - 1.96 * z$se, hi = z$estimate + 1.96 * z$se, homes = z$homes) }))))
  y <- (nrow(spec) - rows$i) * 1 + ifelse(rows$r == "Europe", -0.17, 0.17)
  plot(NA, xlim = range(c(rows$lo, rows$hi, 0)), ylim = c(-0.6, nrow(spec) - 0.4), yaxt = "n", ylab = "", xlab = xlab, main = main, font.main = 1, cex.main = 1)
  abline(v = 0, col = col_grid, lwd = 1.5)
  if (labs) axis(2, at = nrow(spec) - seq_len(nrow(spec)), labels = spec$lab, col = NA, cex.axis = 0.82)
  cl <- ifelse(rows$r == "Europe", col_eu, col_na)
  segments(rows$lo, y, rows$hi, y, col = cl, lwd = 2.2); points(rows$est, y, pch = 19, col = cl, cex = 1.3)
}
png(file.path(figdir, "fig23_smoke_heat_models.png"), width = 2800, height = 1050, res = 190)
par_ag(mfrow = c(1, 3), mar = c(4.6, 1, 3, 1), oma = c(0, 15, 0.5, 0))
panel("indoor PM2.5", "out_pm_x_heat", "(a) Change in share of outdoor PM2.5\nindoors on hot days", "change in slope (µg/m³ per µg/m³)", labs = TRUE)
panel("indoor daily mean temperature", "out_t_x_smoke", "(b) Change in indoor °C per outdoor °C\non smoke days", "change in slope (°C per °C)")
panel("indoor daily mean temperature", "smoke_day", "(c) Indoor temperature on smoke days\nat 25 °C outdoors", "difference (°C)")
legend("bottomright", c("North America", "Europe"), col = c(col_na, col_eu), pch = 19, lwd = 2.2, bty = "n", cex = 0.9, text.col = col_ink2)
invisible(dev.off())

cat("Figures fig21_study_design, fig22_heat_infiltration and fig23_smoke_heat_models written to", figdir, "\n")
cat(sprintf("Study design: %s monitors (%s indoor, %s outdoor); PM2.5 evaluation %s U.S. + %s other; CO2 %s; NOx %s; smoke models %s homes; heatwaves %s homes; smoke + heat %s homes (%s NA, %s Europe); PurpleAir %s pairs\n",
            fmt(n_mon), fmt(n_in), fmt(n_out), n_us_pm, n_intl_pm, n_co2, n_no2, n_smoke, fmt(n_heat), fmt(n_sh), sh_na, sh_eu, fmt(n_pa)))
