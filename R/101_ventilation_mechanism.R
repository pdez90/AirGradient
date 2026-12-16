# 101_ventilation_mechanism.R
# Question: is the rise of particle infiltration in warm weather accompanied by independent signs of greater air exchange?
# The paper infers natural ventilation from temperature alone. Three checks use the daily data that already exist. None observes
# windows, and indoor CO2 also depends on occupancy, so these are tests of consistency and not proof of a mechanism.
#   1. Indoor CO2 by temperature range. The daily CO2 anomaly (co2_anom in home_day) should fall in warm weather if air exchange
#      rises. Within-home change from days below 10 C to days at 20 C or more, by area and indoor temperature regulation class.
#   2. Coupling of CO2 and infiltration within homes. On days at 20 C or more, each home's days are split at its own median CO2
#      anomaly. If ventilation drives both, the indoor-outdoor PM2.5 slope should be higher on the low-CO2 half. The same split
#      on days below 10 C is the comparison.
#   3. Temperature crossover. On days at 20 C or more, days are classed by outdoor minus indoor daily mean temperature:
#      outdoors cooler by 3 C or more, within 3 C, outdoors warmer by 3 C or more. Under natural cooling, infiltration should be
#      higher when outdoor air is cooler than indoor air and lower when it is hotter.
#   4. Night cooling. On days at 20 C or more, each home's days are split at its median night-time drop in indoor temperature
#      (daily mean minus night mean). A larger drop is a sign of night ventilation, and the slope should be higher on those days.
# All slopes are EPA-corrected indoor on outdoor PM2.5, one per home and condition (10 or more days, kept if -0.2 to 1.5),
# homes weighted equally, 95% CI from t-tests across homes.
# Inputs : smoke_heat/home_day.csv.gz, sites/site_attributes.csv
# Outputs: data/derived/airexchange/ventilation_mechanism_{co2_range,co2_coupling,crossover,night_cooling}.csv
# Base R only. About 2 minutes.

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
op <- options(width = 230); MIN_DAYS <- 10; MIN_HOMES <- 10; TRACK_DAYS <- 15
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
TC <- c("held (below 0.2)", "partly (0.2-0.4)", "follows outdoor (0.4 or more)"); AR <- c("Europe", "United States"); RG <- c("below 10", "10-20", "20 or more")

x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "in_night", "in_pm", "out_ref", "co2_anom")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref) & is.finite(x$in_mean), ]
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; sa <- sa[!duplicated(sa$location_id), ]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA)); x <- x[!is.na(x$area), ]
x$broad <- as.character(cut(x$out_temp, c(-Inf, 10, 20, Inf), RG, right = FALSE))
wsl <- function(y, v, n) { k <- is.finite(v) & is.finite(y); v <- v[k]; y <- y[k]; if (length(v) < n) return(NA); s <- sum((v - mean(v))^2); if (!is.finite(s) || s <= 0) NA else sum((v - mean(v)) * (y - mean(y))) / s }
w20 <- x[x$out_temp >= 20, ]; hc <- do.call(rbind, lapply(split(w20, w20$location_id), function(d) data.frame(location_id = d$location_id[1], track = wsl(d$in_mean, d$out_temp, TRACK_DAYS))))
hc$tclass <- ifelse(is.finite(hc$track), as.character(cut(hc$track, c(-Inf, 0.2, 0.4, Inf), TC, right = FALSE)), NA); x <- merge(x, hc, by = "location_id", all.x = TRUE)
say(format(nrow(x), big.mark = ","), " home-days in ", length(unique(x$location_id)), " homes; ", format(sum(is.finite(x$co2_anom)), big.mark = ","), " with a CO2 anomaly")
ci <- function(v, d = 3) { v <- v[is.finite(v)]; if (length(v) < MIN_HOMES) return(NA); tt <- t.test(v); f <- paste0("%+.", d, "f (%.", d, "f to %.", d, "f)"); sprintf(f, mean(v), tt$conf.int[1], tt$conf.int[2]) }
fs <- function(d) { b <- wsl(d$in_pm, d$out_ref, MIN_DAYS); if (!is.finite(b) || b < -0.2 || b > 1.5) NA else b }
groups <- function(w, f) do.call(rbind, lapply(AR, function(a) do.call(rbind, lapply(c("all classes", TC), function(cc) { d <- w[w$area == a & (cc == "all classes" | (!is.na(w$tclass) & w$tclass == cc)), ]; if (nrow(d) < MIN_HOMES) return(NULL); cbind(area = a, class = cc, homes = nrow(d), f(d)) }))))

# ---- 1. CO2 anomaly by temperature range ---------------------------------------------------------------------------------------
c1 <- x[is.finite(x$co2_anom), ]; m <- aggregate(co2_anom ~ location_id + area + broad, c1, function(v) if (length(v) >= MIN_DAYS) mean(v) else NA); m <- m[is.finite(m$co2_anom), ]
w <- merge(m[m$broad == RG[1], c("location_id", "area", "co2_anom")], m[m$broad == RG[3], c("location_id", "co2_anom")], by = "location_id", suffixes = c("_cold", "_warm")); w$d <- w$co2_anom_warm - w$co2_anom_cold
w <- merge(w, hc, by = "location_id", all.x = TRUE)
t1 <- groups(w, function(d) data.frame(co2_anomaly_below_10_ppm = round(median(d$co2_anom_cold)), co2_anomaly_20_or_more_ppm = round(median(d$co2_anom_warm)), within_home_change_ppm = ci(d$d, 0), pct_homes_falling = round(100 * mean(d$d < 0))))
cat("\n1. Daily indoor CO2 anomaly (ppm) by outdoor temperature range, same homes in both ranges. A fall is consistent with more air exchange or less occupancy:\n"); print(t1, row.names = FALSE)
write.csv(t1, file.path(odir, "ventilation_mechanism_co2_range.csv"), row.names = FALSE)

# ---- 2. coupling of CO2 and infiltration within homes ---------------------------------------------------------------------------
halves <- function(z, var, labs) do.call(rbind, lapply(split(z, z$location_id), function(d) { d <- d[is.finite(d[[var]]), ]; if (nrow(d) < 2 * MIN_DAYS) return(NULL); md <- median(d[[var]]); lo <- d[d[[var]] <= md, ]; hi <- d[d[[var]] > md, ]
  data.frame(location_id = d$location_id[1], area = d$area[1], tclass = d$tclass[1], b_lo = fs(lo), b_hi = fs(hi), v_lo = mean(lo[[var]]), v_hi = mean(hi[[var]]), out_lo = mean(lo$out_ref), out_hi = mean(hi$out_ref), temp_lo = mean(lo$out_temp), temp_hi = mean(hi$out_temp)) }))
t2 <- do.call(rbind, lapply(c(RG[3], RG[1]), function(r) { h <- halves(x[x$broad == r, ], "co2_anom"); h <- h[is.finite(h$b_lo) & is.finite(h$b_hi), ]
  cbind(days = r, groups(h, function(d) data.frame(co2_low_half_ppm = round(mean(d$v_lo)), co2_high_half_ppm = round(mean(d$v_hi)), slope_low_co2_half = round(median(d$b_lo), 3), slope_high_co2_half = round(median(d$b_hi), 3),
    low_minus_high = ci(d$b_lo - d$b_hi), pct_homes_higher_on_low_co2_days = round(100 * mean(d$b_lo > d$b_hi)), outdoor_temp_low_minus_high_C = round(mean(d$temp_lo - d$temp_hi), 1), outdoor_pm_low_minus_high = round(mean(d$out_lo - d$out_hi), 1)))) }))
cat("\n2. Indoor-outdoor PM2.5 slope on each home's lower-CO2 and higher-CO2 halves of days. A higher slope on low-CO2 days is consistent with ventilation driving both:\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "ventilation_mechanism_co2_coupling.csv"), row.names = FALSE)

# ---- 3. temperature crossover -----------------------------------------------------------------------------------------------------
z <- x[x$broad == RG[3], ]; z$gap <- z$out_temp - z$in_mean; CX <- c("outdoors cooler by 3 C or more", "within 3 C", "outdoors warmer by 3 C or more"); z$cx <- as.character(cut(z$gap, c(-Inf, -3, 3, Inf), CX, right = FALSE))
cat("\n3. Days at 20 C or more by outdoor minus indoor daily mean temperature (% of days):\n"); print(round(100 * prop.table(table(z$area, factor(z$cx, CX)), 1)))
s3 <- do.call(rbind, lapply(split(z, list(z$location_id, z$cx), drop = TRUE), function(d) data.frame(location_id = d$location_id[1], area = d$area[1], tclass = d$tclass[1], cx = d$cx[1], b = fs(d), temp = mean(d$out_temp), co2 = mean(d$co2_anom, na.rm = TRUE)))); s3 <- s3[is.finite(s3$b), ]
t3a <- do.call(rbind, lapply(AR, function(a) do.call(rbind, lapply(CX, function(k) { d <- s3[s3$area == a & s3$cx == k, ]; if (nrow(d) < MIN_HOMES) return(NULL)
  data.frame(area = a, condition = k, homes = nrow(d), median_slope = round(median(d$b), 3), mean_outdoor_temp_C = round(mean(d$temp), 1), mean_co2_anomaly_ppm = round(mean(d$co2, na.rm = TRUE))) }))))
cat("\n   Slope by condition (all homes with 10 or more days in the condition):\n"); print(t3a, row.names = FALSE)
pair <- function(k1, k2) { p <- merge(s3[s3$cx == k1, c("location_id", "area", "tclass", "b")], s3[s3$cx == k2, c("location_id", "b")], by = "location_id", suffixes = c("_1", "_2")); p$d <- p$b_1 - p$b_2
  r <- groups(p, function(d) data.frame(difference = ci(d$d), pct_homes_positive = round(100 * mean(d$d > 0)))); if (is.null(r)) NULL else cbind(contrast = paste(k1, "minus", k2), r) }
t3 <- rbind(pair(CX[1], CX[2]), pair(CX[2], CX[3]), pair(CX[1], CX[3]))
cat("\n   Within-home contrasts (homes with both conditions):\n"); print(t3, row.names = FALSE)
if (!is.null(t3)) write.csv(t3, file.path(odir, "ventilation_mechanism_crossover.csv"), row.names = FALSE)

# ---- 4. night cooling ---------------------------------------------------------------------------------------------------------------
z$drop <- z$in_mean - z$in_night; h4 <- halves(z, "drop"); h4 <- h4[is.finite(h4$b_lo) & is.finite(h4$b_hi), ]
t4 <- groups(h4, function(d) data.frame(night_drop_small_half_C = round(mean(d$v_lo), 2), night_drop_large_half_C = round(mean(d$v_hi), 2), slope_small_drop = round(median(d$b_lo), 3), slope_large_drop = round(median(d$b_hi), 3),
  large_minus_small = ci(d$b_hi - d$b_lo), pct_homes_higher_with_large_drop = round(100 * mean(d$b_hi > d$b_lo)), outdoor_temp_large_minus_small_C = round(mean(d$temp_hi - d$temp_lo), 1)))
cat("\n4. Days at 20 C or more split at each home's median night-time drop in indoor temperature (daily mean minus night mean):\n"); print(t4, row.names = FALSE)
write.csv(t4, file.path(odir, "ventilation_mechanism_night_cooling.csv"), row.names = FALSE)
cat("\nCaveats: CO2 depends on occupancy as well as air exchange; daily means hide the hours when windows are opened; the halves differ slightly in\noutdoor temperature and PM2.5 (shown), so these are consistency checks and not estimates of a causal effect.\n")
cat("\nFiles in", odir, "\n"); options(op)
