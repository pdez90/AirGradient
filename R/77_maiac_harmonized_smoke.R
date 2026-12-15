# 77_maiac_harmonized_smoke.R
# One satellite smoke definition on both continents: MAIAC smoke aerosol within 5 km of the home (script 55), with the
# comparison days restricted to days with a valid (cloud-free) retrieval. Warm season (May-Sep), same homes analysis
# as script 76, repeated identically in North America and Europe.
#   Definitions: paper label (HMS plume in North America / fire within 300 km in Europe, with outdoor PM2.5 raised) |
#     MAIAC smoke | MAIAC smoke with outdoor PM2.5 5 ug/m3 or more above the home's warm-season median |
#     the same and a fire of 50 MW or more within 300 km
#   For each: homes, days, distinct dates (a rough count of independent events), smoke-and-heatwave days; the
#     within-home slope of indoor on outdoor PM2.5 on smoke and other days; the heat effect on smoke days; indoor CO2;
#     the building model's prediction; and Europe minus North America.
#   MAIAC's dust flag is almost never set at these homes, so it cannot screen Saharan dust; a dust product (e.g. CAMS
#     dust) would be needed for that check. Detected days are a subset of smoke days (dense, cloud-free plumes).
# Also two corrections to script 76's table 1: agreement of each definition with HMS among days that already have
#   raised outdoor PM2.5 (so the shared PM criterion cannot create agreement), counting only days where both labels exist.
# Inputs : smoke_heat/home_day.csv.gz, maiac/home_day_maiac.csv.gz, hms/hms_site_day.csv.gz, firms/fire_radii_site_day.csv.gz,
#          firms/fire_site_day.csv.gz, tropomi/home_day_ai.csv.gz, airexchange/{home_predicted,europe_home_predicted}.csv
# Outputs: data/derived/smoke_heat/maiac_harmonized_{findings,region_difference}.csv, na_smoke_definition_given_rise.csv

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "smoke_heat")
op <- options(width = 220); MIN_HOMES <- 10; FRP_MIN <- 50; RISE <- 5; P <- 0.84; K <- 0.21
flag_runs <- function(s, dates, min_len = 2) { new <- !s | c(TRUE, diff(as.numeric(dates)) != 1) | !c(FALSE, head(s, -1)); rid <- cumsum(new); s & ave(as.numeric(s), rid, FUN = sum) >= min_len }
rd <- function(f, cols) { x <- read.csv(file.path(rdir, f), stringsAsFactors = FALSE); x <- x[, intersect(cols, names(x))]; x$date <- as.character(x$date); x[!duplicated(x[, c("location_id", "date")]), ] }

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE, colClasses = c(class = "character"))[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "class", "in_pm", "out_ref", "co2_anom")]
d <- d[d$rgroup %in% c("North America", "Europe") & is.finite(d$out_temp) & as.integer(substr(d$date, 6, 7)) %in% 5:9, ]; d$date <- as.character(d$date); d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) { if (nrow(z) < 60) return(NULL); z$heat <- flag_runs(z$out_temp > unname(quantile(z$out_temp, 0.95)), as.Date(z$date)); z$usual <- median(z$out_ref, na.rm = TRUE); z }))
d$rise <- d$out_ref - d$usual >= RISE; d$cls <- as.integer(substr(d$class, 1, 1))   # kept as a column: the merges below reorder rows
m <- rd("maiac/home_day_maiac.csv.gz", c("location_id", "date", "n_5km", "smoke_frac_5km", "dust_px")); d <- merge(d, m, by = c("location_id", "date"), all.x = TRUE)
d$valid <- is.finite(d$n_5km) & d$n_5km > 0 & is.finite(d$smoke_frac_5km); d$maiac <- ifelse(d$valid, d$smoke_frac_5km > 0, NA)
f <- rbind(rd("firms/fire_radii_site_day.csv.gz", c("location_id", "date", "frp_300km")), rd("firms/fire_site_day.csv.gz", c("location_id", "date", "frp_300km"))); f <- f[!duplicated(f[, c("location_id", "date")]), ]
d <- merge(d, f, by = c("location_id", "date"), all.x = TRUE); d$fire <- ifelse(is.na(d$frp_300km), NA, d$frp_300km >= FRP_MIN)
na <- read.csv(file.path(rdir, "airexchange", "home_predicted.csv"), stringsAsFactors = FALSE); eu <- read.csv(file.path(rdir, "airexchange", "europe_home_predicted.csv"), stringsAsFactors = FALSE)
k <- c("location_id", "season", "adt", "stack_share", "aer_pred"); pr <- rbind(na[, k], eu[, k]); pr <- pr[grepl("^warm", pr$season), ]
d <- merge(d, pr[, c("location_id", "adt", "stack_share", "aer_pred")], by = "location_id", all.x = TRUE); aer <- d$aer_pred * sqrt(d$stack_share * abs(d$in_mean - d$out_temp) / d$adt + 1 - d$stack_share); d$finf_pred <- P * aer / (aer + K)
cat("Warm-season home-days:", paste(names(table(d$rgroup)), format(as.integer(table(d$rgroup)), big.mark = ","), collapse = "; "), "| with a valid MAIAC retrieval (%):", paste(round(100 * tapply(d$valid, d$rgroup, mean)), collapse = " / "),
    "| MAIAC dust flag set on", sum(d$dust_px %in% 1), "home-days\n")

# smoke (sm) and comparison (cl) days for each definition; NA = not used
defs <- list(
  "paper label (plume or fire, PM raised)"          = list(sm = d$cls %in% 2:4, cl = d$cls %in% 0),
  "MAIAC smoke"                                     = list(sm = d$maiac %in% TRUE, cl = d$maiac %in% FALSE),
  "MAIAC smoke + PM raised"                         = list(sm = d$maiac %in% TRUE & d$rise %in% TRUE, cl = d$maiac %in% FALSE & d$rise %in% FALSE),
  "MAIAC smoke + PM raised + fire within 300 km"    = list(sm = d$maiac %in% TRUE & d$rise %in% TRUE & d$fire %in% TRUE, cl = d$maiac %in% FALSE & d$rise %in% FALSE))
slope <- function(z) { z <- z[is.finite(z$in_pm) & is.finite(z$out_ref), ]; z <- z[ave(z$out_ref, z$location_id, FUN = length) >= 3, ]; if (length(unique(z$location_id)) < MIN_HOMES) return(c(NA, NA))
  x <- z$out_ref - ave(z$out_ref, z$location_id); y <- z$in_pm - ave(z$in_pm, z$location_id); b <- sum(x * y) / sum(x^2); e <- y - b * x; c(b, sqrt(sum(tapply(x * e, z$location_id, sum)^2)) / sum(x^2)) }
fmt <- function(s) if (is.na(s[1])) NA else sprintf("%.3f (%.3f to %.3f)", s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2])
dv <- function(a, b) if (is.na(a[1]) || is.na(b[1])) c(NA, NA) else c(a[1] - b[1], sqrt(a[2]^2 + b[2]^2))
fd <- function(s) if (is.na(s[1])) NA else sprintf("%.3f (%.3f to %.3f), p=%.2g", s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2], 2 * pnorm(-abs(s[1] / s[2])))
keep <- list()
t1 <- do.call(rbind, lapply(names(defs), function(n) do.call(rbind, lapply(c("North America", "Europe"), function(rg) { r <- d$rgroup == rg; sm <- defs[[n]]$sm & r; cl <- defs[[n]]$cl & r
  s1 <- slope(d[sm, ]); s0 <- slope(d[cl, ]); sh <- slope(d[sm & d$heat, ]); sn <- slope(d[sm & !d$heat, ]); keep[[paste(n, rg)]] <<- list(smoke = s1, diff = dv(s1, s0), heat = dv(sh, sn))
  data.frame(definition = n, region = rg, smoke_days = sum(sm), homes = length(unique(d$location_id[sm])), distinct_dates = length(unique(d$date[sm])), smoke_and_heatwave_days = sum(sm & d$heat), homes_smoke_and_heatwave = length(unique(d$location_id[sm & d$heat])),
             outdoor_pm_smoke_days = round(median(d$out_ref[sm], na.rm = TRUE), 1), slope_other_days = fmt(s0), slope_smoke_days = fmt(s1), smoke_minus_other = fd(dv(s1, s0)), slope_smoke_and_heatwave = fmt(sh), heat_effect_on_smoke_days = fd(dv(sh, sn)),
             co2_anomaly_smoke_ppm = round(mean(d$co2_anom[sm], na.rm = TRUE)), co2_anomaly_other_ppm = round(mean(d$co2_anom[cl], na.rm = TRUE)), predicted_finf_smoke_days = round(mean(d$finf_pred[sm], na.rm = TRUE), 3)) }))))
cat("\n1. The same analysis under each definition, by region (slopes: within-home indoor on outdoor PM2.5; other days = valid retrieval, no smoke, PM not raised):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "maiac_harmonized_findings.csv"), row.names = FALSE)

t2 <- do.call(rbind, lapply(names(defs), function(n) { e <- keep[[paste(n, "Europe")]]; a <- keep[[paste(n, "North America")]]
  data.frame(definition = n, europe_minus_na_smoke_day_slope = fd(dv(e$smoke, a$smoke)), europe_minus_na_smoke_vs_other = fd(dv(e$diff, a$diff)), europe_minus_na_heat_effect_on_smoke_days = fd(dv(e$heat, a$heat))) }))
cat("\n2. Europe minus North America under each definition:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "maiac_harmonized_region_difference.csv"), row.names = FALSE)

# ---- 3. script 76 table 1 again, among days with outdoor PM2.5 already raised (North America) ---------------------------------
h <- rd("hms/hms_site_day.csv.gz", c("location_id", "date", "hms")); fr <- rd("firms/fire_radii_site_day.csv.gz", c("location_id", "date", "frp_100km", "frp_300km", "frp_500km")); names(fr)[3:5] <- c("f100", "f300", "f500")
x <- merge(merge(d[d$rgroup == "North America", c("location_id", "date", "rise", "maiac")], h, by = c("location_id", "date"), all.x = TRUE), fr, by = c("location_id", "date"), all.x = TRUE)
tf <- file.path(rdir, "tropomi", "home_day_ai.csv.gz"); x$tropomi <- NA; if (file.exists(tf)) { a <- rd("tropomi/home_day_ai.csv.gz", c("location_id", "date", "ai")); x <- merge(x, a, by = c("location_id", "date"), all.x = TRUE); x$tropomi <- ifelse(is.finite(x$ai), x$ai >= 1, NA) }
x$HMS <- ifelse(is.na(x$hms), NA, x$hms > 0); for (r in c(100, 300, 500)) x[[paste0("fire", r)]] <- ifelse(is.na(x[[paste0("f", r)]]), NA, x[[paste0("f", r)]] >= FRP_MIN)
kap <- function(a, b) { po <- mean(a == b); pe <- mean(a) * mean(b) + mean(!a) * mean(!b); (po - pe) / (1 - pe) }
t3 <- do.call(rbind, lapply(c("fire300", "fire100", "fire500", "maiac", "tropomi"), function(v) do.call(rbind, lapply(c(TRUE, FALSE), function(rs) { k <- !is.na(x[[v]]) & !is.na(x$HMS) & x$rise %in% rs; a <- x[[v]][k]; r <- x$HMS[k]
  data.frame(definition = v, days = ifelse(rs, "outdoor PM2.5 raised", "not raised"), home_days = sum(k), pct_hms = round(100 * mean(r), 1), pct_this = round(100 * mean(a), 1), sensitivity = round(100 * mean(a[r])), specificity = round(100 * mean(!a[!r])),
             positive_predictive_value = round(100 * mean(r[a])), kappa = round(kap(a, r), 2)) }))))
cat("\n3. North America: each definition against HMS plumes among days with and without raised outdoor PM2.5 (days where both labels exist):\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "na_smoke_definition_given_rise.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
