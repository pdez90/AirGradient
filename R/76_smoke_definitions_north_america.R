# 76_smoke_definitions_north_america.R
# The European smoke definition (VIIRS fires of 50 MW or more within 300 km) applied to North American homes and
# benchmarked against HMS plumes, with MAIAC and TROPOMI alongside. Extends scripts 35 and 51.
#   1. Classification against HMS (an imperfect reference: plumes aloft need not reach the ground): sensitivity,
#      specificity, predictive values, kappa, and detection by HMS density (light / medium / heavy); fire radii of
#      100, 300 and 500 km; before and after requiring outdoor PM2.5 5 ug/m3 or more above the home's usual level
#      (here: above the home's warm-season median). By census region.
#   2. Do the findings change with the definition? For each definition, in the same North American homes:
#      smoke days and homes; within-home slope of indoor on outdoor PM2.5 on smoke and other days; the change in that
#      slope on heatwave days among smoke days; the indoor CO2 anomaly; and the building model's prediction (script 74).
# Warm season (May-Sep). The hourly episode analysis (scripts 59, 60) does not use these labels.
# Inputs : smoke_heat/home_day.csv.gz, hms/hms_site_day.csv.gz, firms/fire_radii_site_day.csv.gz (20b),
#          maiac/home_day_maiac.csv.gz (55), tropomi/home_day_ai.csv.gz (51), airexchange/home_predicted.csv,
#          census/ag_indoor_tract.csv
# Outputs: data/derived/smoke_heat/na_smoke_definition_{classification,by_density,by_region,findings}.csv

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "smoke_heat")
op <- options(width = 220); MIN_HOMES <- 10; FRP_MIN <- 50; RISE <- 5; P <- 0.84; K <- 0.21
flag_runs <- function(s, dates, min_len = 2) { new <- !s | c(TRUE, diff(as.numeric(dates)) != 1) | !c(FALSE, head(s, -1)); rid <- cumsum(new); s & ave(as.numeric(s), rid, FUN = sum) >= min_len }
rd <- function(f, cols) { x <- read.csv(file.path(rdir, f), stringsAsFactors = FALSE); x <- x[, intersect(cols, names(x))]; x$date <- as.character(x$date); x }

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "in_pm", "out_ref", "co2_anom")]
d <- d[d$rgroup == "North America" & is.finite(d$out_temp) & as.integer(substr(d$date, 6, 7)) %in% 5:9, ]; d$date <- as.character(d$date)
d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) { if (nrow(z) < 60) return(NULL); z$heat <- flag_runs(z$out_temp > unname(quantile(z$out_temp, 0.95)), as.Date(z$date)); z$usual <- median(z$out_ref, na.rm = TRUE); z }))
d$rise <- d$out_ref - d$usual >= RISE
h <- rd("hms/hms_site_day.csv.gz", c("location_id", "date", "hms")); h <- h[h$location_id %in% d$location_id, ]; h <- h[!duplicated(h[, c("location_id", "date")]), ]
d <- merge(d, h, by = c("location_id", "date"), all.x = TRUE)
d <- merge(d, rd("firms/fire_radii_site_day.csv.gz", c("location_id", "date", "frp_100km", "frp_300km", "frp_500km")), by = c("location_id", "date"), all.x = TRUE)
mf <- file.path(rdir, "maiac", "home_day_maiac.csv.gz"); if (file.exists(mf)) { m <- rd("maiac/home_day_maiac.csv.gz", c("location_id", "date", "retrieved", "n_5km", "smoke_frac_5km")); d <- merge(d, m, by = c("location_id", "date"), all.x = TRUE)
  d$maiac <- ifelse(is.finite(d$n_5km) & d$n_5km > 0 & is.finite(d$smoke_frac_5km), d$smoke_frac_5km > 0, NA) } else d$maiac <- NA
tf <- file.path(rdir, "tropomi", "home_day_ai.csv.gz"); if (file.exists(tf)) { a <- rd("tropomi/home_day_ai.csv.gz", c("location_id", "date", "ai")); a <- a[!duplicated(a[, c("location_id", "date")]), ]; d <- merge(d, a, by = c("location_id", "date"), all.x = TRUE); d$tropomi <- ifelse(is.finite(d$ai), d$ai >= 1, NA) } else d$tropomi <- NA
d$HMS <- ifelse(is.na(d$hms), NA, d$hms > 0)
for (r in c(100, 300, 500)) d[[paste0("fire", r)]] <- ifelse(is.na(d[[paste0("frp_", r, "km")]]), NA, d[[paste0("frp_", r, "km")]] >= FRP_MIN)
defs <- c("fire within 300 km (European definition)" = "fire300", "fire within 100 km" = "fire100", "fire within 500 km" = "fire500", "MAIAC smoke within 5 km (cloud-free days)" = "maiac", "TROPOMI aerosol index 1 or more" = "tropomi")
cat(format(nrow(d), big.mark = ","), "warm-season home-days in", length(unique(d$location_id)), "North American homes; HMS plume on", round(100 * mean(d$HMS, na.rm = TRUE)), "% of days\n")

# ---- 1. classification against HMS -------------------------------------------------------------------------------------------
kap <- function(a, b) { po <- mean(a == b); pe <- mean(a) * mean(b) + mean(!a) * mean(!b); (po - pe) / (1 - pe) }
cls <- function(z, v, lab, confirm) { x <- z[[v]]; r <- z$HMS; if (confirm) { x <- x & z$rise; r <- r & z$rise }; k <- !is.na(x) & !is.na(r); if (confirm) k <- k & !is.na(z$rise); x <- x[k]; r <- r[k]; if (sum(k) < 500) return(NULL)
  data.frame(definition = lab, surface_rise_required = ifelse(confirm, "yes", "no"), home_days = sum(k), pct_days_hms = round(100 * mean(r), 1), pct_days_this = round(100 * mean(x), 1), sensitivity = round(100 * mean(x[r])), specificity = round(100 * mean(!x[!r])),
             positive_predictive_value = round(100 * mean(r[x])), negative_predictive_value = round(100 * mean(!r[!x])), kappa = round(kap(x, r), 2)) }
t1 <- do.call(rbind, lapply(c(FALSE, TRUE), function(cf) do.call(rbind, lapply(names(defs), function(n) cls(d, defs[[n]], n, cf)))))
cat("\n1. Each definition against HMS plumes (%, North America):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "na_smoke_definition_classification.csv"), row.names = FALSE)

dens <- c("none", "light", "medium", "heavy")[d$hms + 1]
t2 <- do.call(rbind, lapply(names(defs), function(n) { x <- d[[defs[[n]]]]; data.frame(definition = n, t(sapply(c("none", "light", "medium", "heavy"), function(g) round(100 * mean(x[dens == g], na.rm = TRUE)))),
  pct_of_days_with_rise_15_flagged = round(100 * mean(x[which(d$out_ref - d$usual >= 15)], na.rm = TRUE))) }))
t2 <- rbind(t2, data.frame(definition = "HMS plume", none = 0, light = 100, medium = 100, heavy = 100, pct_of_days_with_rise_15_flagged = round(100 * mean(d$HMS[which(d$out_ref - d$usual >= 15)], na.rm = TRUE))))
cat("\n   % of days flagged, by HMS plume density that day; and % of days with outdoor PM2.5 15 or more above usual that are flagged:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "na_smoke_definition_by_density.csv"), row.names = FALSE)

tr <- read.csv(file.path(rdir, "census", "ag_indoor_tract.csv"), stringsAsFactors = FALSE)[, c("location_id", "region")]; dr <- merge(d, tr, by = "location_id")
t3 <- do.call(rbind, lapply(split(dr, dr$region), function(z) { r <- cls(z, "fire300", "fire within 300 km", FALSE); r2 <- cls(z, "fire300", "fire within 300 km", TRUE); if (is.null(r)) return(NULL)
  data.frame(census_region = z$region[1], home_days = r$home_days, pct_days_hms = r$pct_days_hms, pct_days_fire300 = r$pct_days_this, sensitivity = r$sensitivity, specificity = r$specificity, kappa = r$kappa, kappa_with_surface_rise = if (is.null(r2)) NA else r2$kappa) }))
cat("\n   Fire within 300 km against HMS, by census region:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "na_smoke_definition_by_region.csv"), row.names = FALSE)

# ---- 2. do the findings change with the definition? ---------------------------------------------------------------------------
pr <- read.csv(file.path(rdir, "airexchange", "home_predicted.csv"), stringsAsFactors = FALSE); pr <- pr[grepl("^warm", pr$season), c("location_id", "adt", "stack_share", "aer_pred")]
d <- merge(d, pr, by = "location_id", all.x = TRUE); aer <- d$aer_pred * sqrt(d$stack_share * abs(d$in_mean - d$out_temp) / d$adt + 1 - d$stack_share); d$finf_pred <- P * aer / (aer + K)
slope <- function(z) { z <- z[is.finite(z$in_pm) & is.finite(z$out_ref), ]; z <- z[ave(z$out_ref, z$location_id, FUN = length) >= 3, ]; if (length(unique(z$location_id)) < MIN_HOMES) return(c(NA, NA))
  x <- z$out_ref - ave(z$out_ref, z$location_id); y <- z$in_pm - ave(z$in_pm, z$location_id); b <- sum(x * y) / sum(x^2); e <- y - b * x; c(b, sqrt(sum(tapply(x * e, z$location_id, sum)^2)) / sum(x^2)) }
fmt <- function(s) if (is.na(s[1])) NA else sprintf("%.3f (%.3f to %.3f)", s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2])
dif <- function(a, b) if (is.na(a[1]) || is.na(b[1])) NA else sprintf("%.3f (%.3f to %.3f), p=%.2g", a[1] - b[1], a[1] - b[1] - 1.96 * sqrt(a[2]^2 + b[2]^2), a[1] - b[1] + 1.96 * sqrt(a[2]^2 + b[2]^2), 2 * pnorm(-abs((a[1] - b[1]) / sqrt(a[2]^2 + b[2]^2))))
find <- function(v, lab) { z <- d[!is.na(d[[v]]) & !is.na(d$rise), ]; sm <- z[[v]] & z$rise; cl <- !z[[v]] & !z$rise; s1 <- slope(z[sm, ]); s0 <- slope(z[cl, ]); sh <- slope(z[sm & z$heat, ]); sn <- slope(z[sm & !z$heat, ]); hn <- slope(z[cl & z$heat, ]); cn <- slope(z[cl & !z$heat, ])
  data.frame(definition = lab, smoke_days = sum(sm), homes_with_smoke = length(unique(z$location_id[sm])), smoke_and_heatwave_days = sum(sm & z$heat), outdoor_pm_on_smoke_days = round(median(z$out_ref[sm], na.rm = TRUE), 1),
             slope_other_days = fmt(s0), slope_smoke_days = fmt(s1), smoke_minus_other = dif(s1, s0), heat_effect_on_smoke_days = dif(sh, sn), heat_effect_on_other_days = dif(hn, cn),
             co2_anomaly_smoke_ppm = round(mean(z$co2_anom[sm], na.rm = TRUE)), co2_anomaly_other_ppm = round(mean(z$co2_anom[cl], na.rm = TRUE)), predicted_finf_smoke_days = round(mean(z$finf_pred[sm], na.rm = TRUE), 3)) }
vs <- c("HMS", unname(defs)); labs <- c("HMS plume (paper definition)", names(defs)); t4 <- do.call(rbind, lapply(seq_along(vs), function(i) find(vs[i], labs[i])))
cat("\n2. The same North American homes under each smoke definition (smoke day = flagged and outdoor PM2.5", RISE, "or more above usual; other day = neither). Slopes are within-home indoor on outdoor PM2.5:\n"); print(t4, row.names = FALSE)
write.csv(t4, file.path(odir, "na_smoke_definition_findings.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
