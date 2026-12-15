# 74_model_error_by_condition.R
# Does the building model get worse on the days that matter most? Predicted against measured particle infiltration on
# ordinary days, smoke days, heatwave days and days with both, warm season (May-Sep), North America and Europe, and by
# tract income third in the United States.
#   Day types as in script 32: smoke = surface smoke (classes 2-4), no smoke = class 0, other classes left out;
#     heatwave = 2 or more consecutive days above the home's own 95th percentile of outdoor temperature.
#   Predicted: the warm-season prediction of scripts 52 / 70, moved to each day with that day's measured indoor-outdoor
#     temperature difference (air exchange scales with sqrt(q |dT_day| / |dT_season| + 1 - q), q = stack share; wind is
#     the monthly value already in the prediction). Averaged over the days of each type.
#   Measured: the slope of daily indoor on outdoor PM2.5 across days of that type, within homes (home fixed effects,
#     standard errors clustered by home). Also the same slopes in homes that have all of the day types compared.
# Inputs : smoke_heat/home_day.csv.gz, airexchange/{home_predicted,europe_home_predicted}.csv, census/ag_indoor_tract.csv
# Outputs: data/derived/airexchange/model_error_by_condition{,_income,_same_homes}.csv

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
op <- options(width = 220); MIN_HOMES <- 10; P <- 0.84; K <- 0.21
lab <- c("ordinary days", "heatwave only", "smoke only", "smoke and heatwave")
flag_runs <- function(s, dates, min_len = 2) { new <- !s | c(TRUE, diff(as.numeric(dates)) != 1) | !c(FALSE, head(s, -1)); rid <- cumsum(new); s & ave(as.numeric(s), rid, FUN = sum) >= min_len }

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE, colClasses = c(class = "character"))
d <- d[d$rgroup %in% c("North America", "Europe") & is.finite(d$out_temp), ]; d$date <- as.Date(d$date); d <- d[as.integer(format(d$date, "%m")) %in% 5:9, ]
d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) { if (nrow(z) < 60) return(NULL); z$heat <- flag_runs(z$out_temp > unname(quantile(z$out_temp, 0.95)), z$date); z }))
cls <- as.integer(substr(d$class, 1, 1)); d$smoke <- ifelse(cls %in% 2:4, TRUE, ifelse(cls %in% 0, FALSE, NA)); d <- d[!is.na(d$smoke), ]
d$type <- factor(lab[1 + d$heat + 2 * d$smoke], levels = lab)

na <- read.csv(file.path(odir, "home_predicted.csv"), stringsAsFactors = FALSE); eu <- read.csv(file.path(odir, "europe_home_predicted.csv"), stringsAsFactors = FALSE)
k <- c("location_id", "season", "adt", "stack_share", "aer_pred"); pr <- rbind(na[, k], eu[, k]); pr <- pr[grepl("^warm", pr$season), ]
d <- merge(d, pr[, c("location_id", "adt", "stack_share", "aer_pred")], by = "location_id")
d$adt_day <- abs(d$in_mean - d$out_temp); d$aer_day <- d$aer_pred * sqrt(d$stack_share * d$adt_day / d$adt + 1 - d$stack_share); d$finf_pred <- P * d$aer_day / (d$aer_day + K)
d <- d[is.finite(d$in_pm) & is.finite(d$out_ref) & is.finite(d$finf_pred), ]
cat(format(nrow(d), big.mark = ","), "warm-season home-days in", length(unique(d$location_id)), "homes\n")

# within-home slope of indoor on outdoor PM2.5, clustered by home
slope <- function(z) { z <- z[ave(z$out_ref, z$location_id, FUN = length) >= 3, ]; if (length(unique(z$location_id)) < MIN_HOMES) return(NULL)
  x <- z$out_ref - ave(z$out_ref, z$location_id); y <- z$in_pm - ave(z$in_pm, z$location_id); b <- sum(x * y) / sum(x^2); e <- y - b * x
  se <- sqrt(sum(tapply(x * e, z$location_id, sum)^2)) / sum(x^2)
  data.frame(homes = length(unique(z$location_id)), days = nrow(z), outdoor_pm = round(median(z$out_ref), 1), indoor_outdoor_dt_c = round(median(z$adt_day), 1), indoor_temp_c = round(median(z$in_mean), 1),
             predicted_finf = round(mean(tapply(z$finf_pred, z$location_id, mean)), 3), measured_finf = round(b, 3), measured_ci = sprintf("%.3f to %.3f", b - 1.96 * se, b + 1.96 * se),
             predicted_minus_measured = round(mean(tapply(z$finf_pred, z$location_id, mean)) - b, 3), ratio_measured_to_predicted = round(b / mean(tapply(z$finf_pred, z$location_id, mean)), 2), se = se, b = b) }
tab <- function(z, by) { r <- do.call(rbind, lapply(split(z, z[, by], drop = TRUE), function(g) { s <- slope(g); if (is.null(s)) NULL else cbind(g[1, by, drop = FALSE], s, row.names = NULL) }))
  if (is.null(r)) return(NULL); r <- r[do.call(order, r[, by, drop = FALSE]), ]
  grp <- if (length(by) > 1) interaction(r[, setdiff(by, "type"), drop = FALSE], drop = TRUE) else factor(rep(1, nrow(r)))   # change from ordinary days within each group
  r$measured_change_from_ordinary <- NA; r$change_p <- NA
  for (g in levels(grp)) { i <- which(grp == g); o <- i[r$type[i] == lab[1]]; if (length(o) != 1) next
    r$measured_change_from_ordinary[i] <- round(r$b[i] - r$b[o], 3); zz <- (r$b[i] - r$b[o]) / sqrt(r$se[i]^2 + r$se[o]^2); r$change_p[i] <- signif(2 * pnorm(-abs(zz)), 2); r$measured_change_from_ordinary[o] <- NA; r$change_p[o] <- NA }
  r$se <- r$b <- NULL; r }

t1 <- tab(d, c("rgroup", "type"))
cat("\n1. Predicted against measured infiltration by day type, warm season:\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "model_error_by_condition.csv"), row.names = FALSE)

# same homes: those with ordinary, heatwave-only and smoke-only days (3 or more of each)
n3 <- function(ty) { x <- table(d$location_id[d$type == ty]); names(x)[x >= 3] }
keep <- Reduce(intersect, lapply(lab[1:3], n3)); t2 <- tab(d[d$location_id %in% keep, ], c("rgroup", "type"))
cat("\n2. The same, only in homes with 3 or more ordinary, heatwave-only and smoke-only days:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "model_error_by_condition_same_homes.csv"), row.names = FALSE)

# by tract income third (United States)
tr <- read.csv(file.path(rdir, "census", "ag_indoor_tract.csv"), stringsAsFactors = FALSE)[, c("location_id", "median_income")]; tr <- tr[is.finite(tr$median_income), ]
di <- merge(d, tr, by = "location_id"); hi <- unique(di[, c("location_id", "median_income")]); q <- quantile(hi$median_income, c(1, 2) / 3)
di$income_third <- cut(di$median_income, c(-Inf, q, Inf), c("1 lowest", "2 middle", "3 highest"))
t3 <- tab(di, c("income_third", "type"))
cat("\n3. United States, by tract income third (cut points $", paste(round(q), collapse = ", $"), "):\n", sep = ""); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "model_error_by_condition_income.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
