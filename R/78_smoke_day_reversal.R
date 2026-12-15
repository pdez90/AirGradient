# 78_smoke_day_reversal.R
# Script 74 found that, across North American homes, less outdoor PM2.5 reaches indoors on smoke days than on ordinary
# days, but that in the 96 homes with ordinary, heatwave-only and smoke-only days the sign reversed (0.29 vs 0.17).
# This script finds out why, without reporting any single home:
#   1. who the 96 homes are compared with the other homes with smoke days (region, smoke days, outdoor levels, years)
#   2. how concentrated the pooled smoke-day slope is: share of its weight carried by the top homes and dates, and the
#      slope with the 1, 5 and 10 heaviest homes (and dates) left out
#   3. a per-home version that no single home can dominate: each home's own smoke-day and ordinary-day slopes
#      (homes with 10 or more smoke days), the median paired difference and the share of homes with a lower slope
#   4. the slope by outdoor PM2.5 on the smoke day, by year and by census region, in both sets of homes
# Warm season (May-Sep), smoke = surface smoke (classes 2-4), ordinary = class 0, not a heatwave.
# Inputs : smoke_heat/home_day.csv.gz, census/ag_indoor_tract.csv
# Outputs: data/derived/airexchange/reversal_{groups,influence,per_home,strata}.csv (aggregates)

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
op <- options(width = 220); MIN_HOMES <- 10
flag_runs <- function(s, dates, min_len = 2) { new <- !s | c(TRUE, diff(as.numeric(dates)) != 1) | !c(FALSE, head(s, -1)); rid <- cumsum(new); s & ave(as.numeric(s), rid, FUN = sum) >= min_len }
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE, colClasses = c(class = "character"))
d <- d[d$rgroup == "North America" & is.finite(d$out_temp), ]; d$date <- as.Date(d$date); d <- d[as.integer(format(d$date, "%m")) %in% 5:9, ]; d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) { if (nrow(z) < 60) return(NULL); z$heat <- flag_runs(z$out_temp > unname(quantile(z$out_temp, 0.95)), z$date); z }))
k <- as.integer(substr(d$class, 1, 1)); d$smoke <- ifelse(k %in% 2:4, TRUE, ifelse(k %in% 0, FALSE, NA)); d <- d[!is.na(d$smoke) & is.finite(d$in_pm) & is.finite(d$out_ref), ]
d$type <- ifelse(d$smoke & !d$heat, "smoke", ifelse(!d$smoke & !d$heat, "ordinary", ifelse(!d$smoke & d$heat, "heat", "both"))); d$year <- format(d$date, "%Y")
n3 <- function(ty) { x <- table(d$location_id[d$type == ty]); names(x)[x >= 3] }
same <- Reduce(intersect, lapply(c("ordinary", "heat", "smoke"), n3)); withsmoke <- n3("smoke"); d$set <- ifelse(d$location_id %in% same, "homes with all three day types", ifelse(d$location_id %in% withsmoke, "other homes with smoke days", NA))
tr <- read.csv(file.path(rdir, "census", "ag_indoor_tract.csv"), stringsAsFactors = FALSE)[, c("location_id", "region")]; d <- merge(d, tr, by = "location_id", all.x = TRUE); d$region[is.na(d$region)] <- "Canada or unknown"

slope <- function(z) { z <- z[ave(z$out_ref, z$location_id, FUN = length) >= 3, ]; if (length(unique(z$location_id)) < MIN_HOMES) return(c(NA, NA, 0, 0))
  x <- z$out_ref - ave(z$out_ref, z$location_id); y <- z$in_pm - ave(z$in_pm, z$location_id); b <- sum(x * y) / sum(x^2); e <- y - b * x; c(b, sqrt(sum(tapply(x * e, z$location_id, sum)^2)) / sum(x^2), length(unique(z$location_id)), nrow(z)) }
fmt <- function(s) if (is.na(s[1])) NA else sprintf("%.3f (%.3f to %.3f)", s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2])
two <- function(z) { a <- slope(z[z$type == "smoke", ]); b <- slope(z[z$type == "ordinary", ]); data.frame(homes_smoke = a[3], smoke_days = a[4], slope_ordinary = fmt(b), slope_smoke = fmt(a), smoke_minus_ordinary = if (is.na(a[1]) || is.na(b[1])) NA else round(a[1] - b[1], 3)) }

# ---- 1. the two sets of homes ----------------------------------------------------------------------------------------------
sm <- d[d$type == "smoke" & !is.na(d$set), ]
t1 <- do.call(rbind, lapply(split(d[!is.na(d$set), ], d$set[!is.na(d$set)]), function(z) { s <- z[z$type == "smoke", ]; ph <- table(s$location_id)
  cbind(data.frame(set = z$set[1], homes = length(unique(z$location_id)), smoke_days_per_home_median = median(ph), outdoor_pm_smoke_days_median = round(median(s$out_ref), 1), outdoor_pm_smoke_days_p95 = round(quantile(s$out_ref, 0.95), 1),
    outdoor_pm_ordinary_median = round(median(z$out_ref[z$type == "ordinary"]), 1), pct_smoke_days_west = round(100 * mean(s$region == "West")), pct_smoke_days_midwest_northeast = round(100 * mean(s$region %in% c("Midwest", "Northeast"))),
    pct_smoke_days_2026 = round(100 * mean(s$year == "2026")), heatwave_only_days_per_home = round(sum(z$type == "heat") / length(unique(z$location_id)), 1)), two(z)) }))
cat("\n1. The homes with all three day types against the other homes with smoke days:\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "reversal_groups.csv"), row.names = FALSE)

# ---- 2. how concentrated is the pooled smoke-day slope? ---------------------------------------------------------------------
infl <- function(z, lab) { z <- z[z$type == "smoke", ]; z <- z[ave(z$out_ref, z$location_id, FUN = length) >= 3, ]; x <- z$out_ref - ave(z$out_ref, z$location_id); wh <- sort(tapply(x^2, z$location_id, sum), decreasing = TRUE); wd <- sort(tapply(x^2, as.character(z$date), sum), decreasing = TRUE)
  drop_h <- function(n) fmt(slope(z[!z$location_id %in% names(wh)[seq_len(n)], ])); drop_d <- function(n) fmt(slope(z[!as.character(z$date) %in% names(wd)[seq_len(n)], ]))
  data.frame(set = lab, homes = length(wh), smoke_days = nrow(z), pct_weight_top_1_home = round(100 * wh[1] / sum(wh)), pct_weight_top_5_homes = round(100 * sum(wh[1:5]) / sum(wh)), pct_weight_top_10_dates = round(100 * sum(wd[1:10]) / sum(wd)),
             slope_all = fmt(slope(z)), without_top_1_home = drop_h(1), without_top_5_homes = drop_h(5), without_top_10_homes = drop_h(10), without_top_10_dates = drop_d(10), without_days_above_80 = fmt(slope(z[z$out_ref <= 80, ])), row.names = NULL) }
t2 <- rbind(infl(d[d$set %in% "homes with all three day types", ], "homes with all three day types"), infl(d[d$set %in% "other homes with smoke days", ], "other homes with smoke days"), infl(d[!is.na(d$set), ], "all homes with smoke days"))
cat("\n2. Weight of single homes and dates in the pooled smoke-day slope (weight = share of the within-home variation in outdoor PM2.5), and the slope without them:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "reversal_influence.csv"), row.names = FALSE)

# ---- 3. per-home slopes ---------------------------------------------------------------------------------------------------
ph <- do.call(rbind, lapply(split(d[!is.na(d$set), ], d$location_id[!is.na(d$set)]), function(z) { s <- z[z$type == "smoke", ]; o <- z[z$type == "ordinary", ]; if (nrow(s) < 10 || nrow(o) < 30 || sd(s$out_ref) < 1 || sd(o$out_ref) < 0.5) return(NULL)
  data.frame(set = z$set[1], bs = cov(s$in_pm, s$out_ref) / var(s$out_ref), bo = cov(o$in_pm, o$out_ref) / var(o$out_ref), ratio_s = sum(s$in_pm) / sum(s$out_ref), ratio_o = sum(o$in_pm) / sum(o$out_ref)) }))
t3 <- do.call(rbind, lapply(c(split(ph, ph$set), list("all homes with smoke days" = ph)), function(z) { dd <- z$bs - z$bo; w <- suppressWarnings(wilcox.test(dd)); dr <- z$ratio_s - z$ratio_o
  data.frame(homes_with_10_or_more_smoke_days = nrow(z), median_slope_ordinary = round(median(z$bo), 3), median_slope_smoke = round(median(z$bs), 3), median_difference = round(median(dd), 3), pct_homes_lower_on_smoke_days = round(100 * mean(dd < 0)), wilcoxon_p = signif(w$p.value, 2),
             median_indoor_outdoor_ratio_ordinary = round(median(z$ratio_o), 2), median_indoor_outdoor_ratio_smoke = round(median(z$ratio_s), 2), pct_homes_lower_ratio_on_smoke_days = round(100 * mean(dr < 0))) }))
t3 <- cbind(set = rownames(t3), t3); cat("\n3. Each home's own slopes (no home can dominate):\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "reversal_per_home.csv"), row.names = FALSE)

# ---- 4. strata ---------------------------------------------------------------------------------------------------------------
sm <- d[d$type == "smoke" & !is.na(d$set), ]; sm$band <- cut(sm$out_ref, c(-Inf, 15, 35, 80, Inf), c("smoke day outdoor under 15", "15-35", "35-80", "above 80"))
st <- function(by, lab) do.call(rbind, lapply(split(sm, list(sm$set, sm[[by]]), drop = TRUE), function(z) { a <- slope(z); if (is.na(a[1])) return(NULL); data.frame(stratum = lab, value = as.character(z[[by]][1]), set = z$set[1], homes = a[3], smoke_days = a[4], slope_smoke_days = fmt(a)) }))
t4 <- rbind(st("band", "outdoor PM2.5 on the smoke day"), st("year", "year"), st("region", "census region")); t4 <- t4[order(t4$stratum, t4$value, t4$set), ]
cat("\n4. Smoke-day slope by outdoor level, year and region (ordinary-day slopes are in table 1):\n"); print(t4, row.names = FALSE); write.csv(t4, file.path(odir, "reversal_strata.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
