# 81_event_sensitivity_and_temperature.R
# Two checks asked for in review.
#   1. Script 76 found a lower smoke-day slope under five smoke definitions in North America, and script 78 found that
#      ten dates carry most of the weight. Are the five definitions agreeing only because they share those dates?
#      The smoke-minus-other-day comparison is repeated for each definition without the ten heaviest dates (heaviest
#      for that definition), without days above 80 ug/m3, and with standard errors clustered by home and by regional
#      event (census region x week) instead of by home alone.
#   2. Does the building model's error grow with outdoor temperature? Warm and cold seasons, no smoke label: within-home
#      slope of indoor on outdoor PM2.5 (sensor-derived infiltration) against the model's prediction for the same days,
#      in bands of daily outdoor temperature, United States, Canada and Europe; and the trend per 10 C.
# Inputs : smoke_heat/home_day.csv.gz, hms/hms_site_day.csv.gz, firms/fire_radii_site_day.csv.gz, maiac/home_day_maiac.csv.gz,
#          tropomi/home_day_ai.csv.gz, census/ag_indoor_tract.csv, sites/site_attributes.csv,
#          airexchange/{home_predicted,europe_home_predicted}.csv
# Outputs: data/derived/smoke_heat/na_smoke_definition_event_sensitivity.csv, data/derived/airexchange/model_error_by_temperature{,_trend}.csv

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); op <- options(width = 220); MIN_HOMES <- 10; FRP_MIN <- 50; RISE <- 5; P <- 0.84; K <- 0.21
rd <- function(f, cols) { x <- read.csv(file.path(rdir, f), stringsAsFactors = FALSE); x <- x[, intersect(cols, names(x))]; x$date <- as.character(x$date); x[!duplicated(x[, c("location_id", "date")]), ] }
all <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "in_pm", "out_ref")]
all <- all[all$rgroup %in% c("North America", "Europe") & is.finite(all$out_temp) & is.finite(all$in_pm) & is.finite(all$out_ref), ]; all$date <- as.character(all$date); all$mo <- as.integer(substr(all$date, 6, 7))

# slope of indoor on outdoor PM2.5 within homes; se clustered by home, or by home and a second grouping (two-way)
slope <- function(z, g2 = NULL) { z <- z[ave(z$out_ref, z$location_id, FUN = length) >= 3, ]; if (length(unique(z$location_id)) < MIN_HOMES) return(c(NA, NA, 0, 0))
  x <- z$out_ref - ave(z$out_ref, z$location_id); y <- z$in_pm - ave(z$in_pm, z$location_id); b <- sum(x * y) / sum(x^2); e <- y - b * x; v <- function(gr) sum(tapply(x * e, gr, sum)^2)
  vv <- if (is.null(g2)) v(z$location_id) else max(v(z$location_id) + v(z[[g2]]) - v(paste(z$location_id, z[[g2]])), 0); c(b, sqrt(vv) / sum(x^2), length(unique(z$location_id)), nrow(z)) }
fd <- function(a, b) if (is.na(a[1]) || is.na(b[1])) NA else { d <- a[1] - b[1]; s <- sqrt(a[2]^2 + b[2]^2); sprintf("%.3f (%.3f to %.3f), p=%.2g", d, d - 1.96 * s, d + 1.96 * s, 2 * pnorm(-abs(d / s))) }
fmt <- function(s) if (is.na(s[1])) NA else sprintf("%.3f (%.3f to %.3f)", s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2])

# ---- 1. smoke definitions without the heaviest dates (North America, warm season) ----------------------------------------------
d <- all[all$rgroup == "North America" & all$mo %in% 5:9, ]; d$usual <- ave(d$out_ref, d$location_id, FUN = median); d <- d[ave(d$out_ref, d$location_id, FUN = length) >= 60, ]; d$rise <- d$out_ref - d$usual >= RISE
d <- merge(d, rd("hms/hms_site_day.csv.gz", c("location_id", "date", "hms")), by = c("location_id", "date"), all.x = TRUE)
d <- merge(d, rd("firms/fire_radii_site_day.csv.gz", c("location_id", "date", "frp_300km", "frp_500km")), by = c("location_id", "date"), all.x = TRUE)
d <- merge(d, rd("maiac/home_day_maiac.csv.gz", c("location_id", "date", "n_5km", "smoke_frac_5km")), by = c("location_id", "date"), all.x = TRUE)
d <- merge(d, rd("tropomi/home_day_ai.csv.gz", c("location_id", "date", "ai")), by = c("location_id", "date"), all.x = TRUE)
tr <- read.csv(file.path(rdir, "census", "ag_indoor_tract.csv"), stringsAsFactors = FALSE)[, c("location_id", "region")]; d <- merge(d, tr, by = "location_id", all.x = TRUE); d$region[is.na(d$region)] <- "Canada or unknown"
d$event <- paste(d$region, format(as.Date(d$date), "%Y-%U"))
lab <- list("HMS plume" = ifelse(is.na(d$hms), NA, d$hms > 0), "fire within 300 km" = ifelse(is.na(d$frp_300km), NA, d$frp_300km >= FRP_MIN), "fire within 500 km" = ifelse(is.na(d$frp_500km), NA, d$frp_500km >= FRP_MIN),
            "MAIAC smoke" = ifelse(is.finite(d$n_5km) & d$n_5km > 0 & is.finite(d$smoke_frac_5km), d$smoke_frac_5km > 0, NA), "TROPOMI aerosol index 1 or more" = ifelse(is.finite(d$ai), d$ai >= 1, NA))
t1 <- do.call(rbind, lapply(names(lab), function(n) { f <- lab[[n]]; sm <- d[f %in% TRUE & d$rise, ]; cl <- d[f %in% FALSE & !d$rise, ]; s0 <- slope(cl); s02 <- slope(cl, "event")
  sx <- sm[ave(sm$out_ref, sm$location_id, FUN = length) >= 3, ]; wd <- sort(tapply((sx$out_ref - ave(sx$out_ref, sx$location_id))^2, sx$date, sum), decreasing = TRUE); top <- names(wd)[1:10]
  data.frame(definition = n, smoke_days = nrow(sm), regional_events = length(unique(sm$event)), pct_weight_top_10_dates = round(100 * sum(wd[1:10]) / sum(wd)), slope_other_days = fmt(s0), slope_smoke_days = fmt(slope(sm)),
             smoke_minus_other = fd(slope(sm), s0), clustered_by_home_and_event = fd(slope(sm, "event"), s02), without_top_10_dates = fd(slope(sm[!sm$date %in% top, ]), s0), without_days_above_80 = fd(slope(sm[sm$out_ref <= 80, ]), s0),
             days_35_or_more_only = fd(slope(sm[sm$out_ref >= 35, ]), s0)) }))
cat("\n1. Smoke-day minus other-day slope under each definition, North America, with the heaviest dates removed:\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(rdir, "smoke_heat", "na_smoke_definition_event_sensitivity.csv"), row.names = FALSE)
top_sets <- lapply(names(lab), function(n) { f <- lab[[n]]; sm <- d[f %in% TRUE & d$rise, ]; sx <- sm[ave(sm$out_ref, sm$location_id, FUN = length) >= 3, ]; names(sort(tapply((sx$out_ref - ave(sx$out_ref, sx$location_id))^2, sx$date, sum), decreasing = TRUE))[1:10] })
cat("   dates shared between the HMS top ten and each other definition's top ten:", paste(names(lab)[-1], sapply(top_sets[-1], function(s) length(intersect(s, top_sets[[1]]))), collapse = "; "), "\n")

# ---- 2. model error by outdoor temperature (all days of the cold and warm seasons) ----------------------------------------------
na <- read.csv(file.path(rdir, "airexchange", "home_predicted.csv"), stringsAsFactors = FALSE); eu <- read.csv(file.path(rdir, "airexchange", "europe_home_predicted.csv"), stringsAsFactors = FALSE)
k <- c("location_id", "season", "adt", "stack_share", "aer_pred"); pr <- rbind(na[, k], eu[, k]); pr$sea <- ifelse(grepl("^cold", pr$season), "cold", "warm")
x <- all; x$sea <- ifelse(x$mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(x$mo %in% 5:9, "warm", NA)); x <- merge(x[!is.na(x$sea) & is.finite(x$in_mean), ], pr[, c("location_id", "sea", "adt", "stack_share", "aer_pred")], by = c("location_id", "sea"))
aer <- x$aer_pred * sqrt(x$stack_share * abs(x$in_mean - x$out_temp) / x$adt + 1 - x$stack_share); x$finf_pred <- P * aer / (aer + K)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% "Canada", "Canada", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA))); x <- x[!is.na(x$area), ]
x$band <- cut(x$out_temp, c(-Inf, 0, 5, 10, 15, 20, 25, Inf), c("below 0", "0-5", "5-10", "10-15", "15-20", "20-25", "25 or more"), right = FALSE); x$mid <- c(-3, 2.5, 7.5, 12.5, 17.5, 22.5, 28)[as.integer(x$band)]
t2 <- do.call(rbind, lapply(split(x, list(x$area, x$band), drop = TRUE), function(z) { s <- slope(z); if (is.na(s[1])) return(NULL); pm <- mean(tapply(z$finf_pred, z$location_id, mean))
  data.frame(area = z$area[1], outdoor_temp_c = z$band[1], mid = z$mid[1], homes = s[3], days = s[4], indoor_temp_c = round(median(z$in_mean), 1), predicted_finf = round(pm, 3), sensor_derived_finf = fmt(s), b = s[1], se = s[2], sensor_minus_predicted = round(s[1] - pm, 3)) }))
t2 <- t2[order(t2$area, t2$mid), ]; cat("\n2. Predicted and sensor-derived infiltration by daily outdoor temperature (all days, no smoke label):\n"); print(t2[, !names(t2) %in% c("mid", "b", "se")], row.names = FALSE)
t3 <- do.call(rbind, lapply(split(t2, t2$area), function(z) { if (nrow(z) < 4) return(NULL); f1 <- summary(lm(I(b - predicted_finf) ~ mid, z, weights = 1 / z$se^2))$coefficients; f2 <- summary(lm(b ~ mid, z, weights = 1 / z$se^2))$coefficients; f3 <- summary(lm(predicted_finf ~ mid, z))$coefficients
  data.frame(area = z$area[1], bands = nrow(z), model_error_per_10c = sprintf("%.3f (se %.3f)", 10 * f1[2, 1], 10 * f1[2, 2]), sensor_derived_per_10c = sprintf("%.3f (se %.3f)", 10 * f2[2, 1], 10 * f2[2, 2]), predicted_per_10c = sprintf("%.3f", 10 * f3[2, 1]),
             sensor_derived_below_10c = round(weighted.mean(z$b[z$mid < 10], z$days[z$mid < 10]), 3), sensor_derived_20c_or_more = round(weighted.mean(z$b[z$mid >= 20], z$days[z$mid >= 20]), 3)) }))
cat("\n   Trend across the temperature bands (per 10 C):\n"); print(t3, row.names = FALSE)
write.csv(t2[, !names(t2) %in% c("mid", "b", "se")], file.path(rdir, "airexchange", "model_error_by_temperature.csv"), row.names = FALSE); write.csv(t3, file.path(rdir, "airexchange", "model_error_by_temperature_trend.csv"), row.names = FALSE)
cat("\nFiles in", file.path(rdir, "smoke_heat"), "and", file.path(rdir, "airexchange"), "\n"); options(op)
