# 72_infiltration_season_region.R
# Checks of the building-model evaluation (scripts 52 and 70) asked for in review, North America and Europe together:
#   1. region x season: is the winter-to-summer rise in measured infiltration larger in Europe? (same homes; unadjusted,
#      and adjusted for each home's change in outdoor temperature and wind)
#   2. fixed indoor temperature (21 C) in place of measured indoor temperature, as in Rosofsky et al. - does the inverse
#      ranking in Europe come from households that keep homes warm and closed?
#   3. European construction year back to 1900
#   4. houses and apartment blocks separately; high-confidence building matches only
#   5. homes under similar outdoor temperatures (winter infiltration and seasonal change within outdoor-temperature bands)
#   6. infiltration from a daily distributed-lag model (indoor on outdoor PM2.5 today, yesterday and two days ago; sum of
#      the three coefficients), and the seasonal comparison repeated with it
# Predictions are rescaled from scripts 52 and 70: air exchange is proportional to the driving term
# s = sqrt(fs^2 |dT| + fw^2 u^2), so with stack share q, s'/s = sqrt(q |dT'|/|dT| + 1 - q) (the small change of fs with
# indoor temperature is ignored), and to normalized leakage, which scales by exp(-0.0107 (year - 1975)).
# Inputs : airexchange/{home_predicted,europe_home_predicted}.csv, smoke_heat/home_day.csv.gz, buildings/home_building.csv
# Outputs: data/derived/airexchange/check_{season_region,fixed_temperature,europe_year,building_type,outdoor_bands,distributed_lag}.csv

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
op <- options(width = 220); MIN_N <- 5; P <- 0.84; K <- 0.21; TFIX <- 21; NBOOT <- 2000; set.seed(72)
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA
spr <- function(x, y) { k <- is.finite(x) & is.finite(y); if (sum(k) < 15) return(NA); sprintf("%.2f (%d, p=%.2g)", cor(x[k], y[k], method = "spearman"), sum(k), suppressWarnings(cor.test(x[k], y[k], method = "spearman"))$p.value) }
ci <- function(x) sprintf("%.3f (%.3f to %.3f)", mean(x), mean(x) - 1.96 * sd(x) / sqrt(length(x)), mean(x) + 1.96 * sd(x) / sqrt(length(x)))
cold_of <- function(s) grepl("^cold", s)

na <- read.csv(file.path(odir, "home_predicted.csv"), stringsAsFactors = FALSE); na$region <- "North America"
eu <- read.csv(file.path(odir, "europe_home_predicted.csv"), stringsAsFactors = FALSE); eu$region <- "Europe"
cols <- c("region", "location_id", "season", "NL", "H", "floor_m2", "shelter", "adt", "wind", "stack_share", "aer_pred", "finf_pred", "aer_obs", "finf_obs")
m <- rbind(na[, cols], eu[, cols]); m$cold <- cold_of(m$season)
b <- read.csv(file.path(rdir, "buildings", "home_building.csv"), stringsAsFactors = FALSE)[, c("location_id", "own_dist_m", "area_m2")]
m <- merge(m, b, by = "location_id", all.x = TRUE)
m$btype <- ifelse(is.na(m$own_dist_m) | !is.finite(m$area_m2), "no building matched", ifelse(m$area_m2 >= 1000, "apartment block (footprint 1,000 m2 or more)", "house or small building"))
m$confident <- !is.na(m$own_dist_m) & m$own_dist_m <= 5 & is.finite(m$area_m2)

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "date", "out_temp", "in_mean", "in_pm", "out_ref")]
d <- d[d$location_id %in% m$location_id, ]; d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m"))
d$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold season (Nov-Mar)", ifelse(mo %in% 5:9, "warm season (May-Sep)", NA)); d <- d[!is.na(d$season), ]
tt <- d[is.finite(d$out_temp) & is.finite(d$in_mean), ]
ad <- aggregate(cbind(adt_fixed = abs(TFIX - tt$out_temp), out_temp = tt$out_temp, in_mean = tt$in_mean) ~ location_id + season, data = transform(tt, adt_fixed = abs(TFIX - out_temp)), FUN = mean)
m <- merge(m, ad, by = c("location_id", "season"), all.x = TRUE)

# within-home change, cold to warm
pairs <- function(z, f = "finf_obs") { c0 <- z[z$cold, ]; w0 <- z[!z$cold, ]; k <- c("location_id", "region", f, "finf_pred", "out_temp", "wind", "btype", "confident")
  x <- merge(c0[, k], w0[, c("location_id", f, "finf_pred", "out_temp", "wind")], by = "location_id", suffixes = c("_c", "_w")); x <- x[is.finite(x[[paste0(f, "_c")]]) & is.finite(x[[paste0(f, "_w")]]), ]
  x$dm <- x[[paste0(f, "_w")]] - x[[paste0(f, "_c")]]; x$dp <- x$finf_pred_w - x$finf_pred_c; x$dtemp <- x$out_temp_w - x$out_temp_c; x$dwind <- x$wind_w - x$wind_c; x }
inter <- function(x, label) { e <- x$dm[x$region == "Europe"]; a <- x$dm[x$region == "North America"]; if (length(e) < MIN_N || length(a) < MIN_N) return(NULL)
  bt <- replicate(NBOOT, mean(sample(e, replace = TRUE)) - mean(sample(a, replace = TRUE))); f0 <- lm(dm ~ region, x); f1 <- lm(dm ~ region + dtemp + out_temp_w + dwind, x)
  g <- function(f) { s <- summary(f)$coefficients["regionNorth America", ]; sprintf("%.3f (%.3f to %.3f), p=%.2g", -s[1], -s[1] - 1.96 * s[2], -s[1] + 1.96 * s[2], s[4]) }
  data.frame(estimate = label, homes_na = length(a), homes_europe = length(e), change_na = ci(a), change_europe = ci(e), europe_minus_na = sprintf("%.3f", mean(e) - mean(a)),
             bootstrap_ci = sprintf("%.3f to %.3f", quantile(bt, 0.025), quantile(bt, 0.975)), welch_p = signif(t.test(e, a)$p.value, 2), regression_unadjusted = g(f0), adjusted_for_outdoor_temp_and_wind = g(f1)) }

# ---- 1. region x season ------------------------------------------------------------------------------------------------
x <- pairs(m); t1 <- inter(x, "night-time slope (script 15)")
cat("\n1. Change in measured infiltration from cold to warm season in the same homes, Europe against North America (mean, 95% CI):\n"); print(t1, row.names = FALSE)
cat("   outdoor temperature rise cold to warm (median C): North America", md(x$dtemp[x$region == "North America"]), "; Europe", md(x$dtemp[x$region == "Europe"]),
    "; warm-season outdoor mean: North America", md(x$out_temp_w[x$region == "North America"]), "; Europe", md(x$out_temp_w[x$region == "Europe"]), "\n")

# ---- 2. fixed indoor temperature ----------------------------------------------------------------------------------------
m$aer_fix <- m$aer_pred * sqrt(m$stack_share * m$adt_fixed / m$adt + 1 - m$stack_share); m$finf_fix <- P * m$aer_fix / (m$aer_fix + K)
t2 <- do.call(rbind, lapply(split(m, list(m$region, m$season), drop = TRUE), function(z) data.frame(region = z$region[1], season = z$season[1], homes = nrow(z),
  indoor_temp_measured = md(z$in_mean), dt_measured = md(z$adt), dt_fixed_21c = md(z$adt_fixed), predicted_aer_measured_t = md(z$aer_pred), predicted_aer_fixed_t = md(z$aer_fix),
  spearman_aer_measured_t = spr(z$aer_pred, z$aer_obs), spearman_aer_fixed_t = spr(z$aer_fix, z$aer_obs), spearman_finf_measured_t = spr(z$finf_pred, z$finf_obs), spearman_finf_fixed_t = spr(z$finf_fix, z$finf_obs),
  measured_dt_vs_measured_aer = spr(z$adt, z$aer_obs), indoor_temp_vs_measured_aer = spr(z$in_mean, z$aer_obs), row.names = NULL)))
cat("\n2. Measured against fixed (", TFIX, "C) indoor temperature in the model; Spearman (homes, p):\n"); print(t2, row.names = FALSE)
xf <- pairs(transform(m, finf_pred = finf_fix))
cat("   predicted cold-to-warm change with fixed indoor temperature: North America", round(mean(xf$dp[xf$region == "North America"]), 3), "; Europe", round(mean(xf$dp[xf$region == "Europe"]), 3), "\n")
write.csv(t2, file.path(odir, "check_fixed_temperature.csv"), row.names = FALSE)

# ---- 3. European construction year back to 1900 ---------------------------------------------------------------------------
e <- m[m$region == "Europe" & m$cold, ]
t3 <- do.call(rbind, lapply(c(1900, 1925, 1950, 1975, 2000), function(y) { a <- e$aer_pred * exp(-0.0107 * (y - 1975))
  data.frame(construction_year = y, predicted_aer_cold = md(a), measured_aer_cold = md(e$aer_obs), ratio_measured_to_predicted = round(median(e$aer_obs, na.rm = TRUE) / median(a), 2), predicted_finf_cold = md(P * a / (a + K)), measured_finf_cold = md(e$finf_obs)) }))
cat("\n3. Europe, assumed construction year (all homes):\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "check_europe_year.csv"), row.names = FALSE)

# ---- 4. building type and match confidence ---------------------------------------------------------------------------------
sub <- function(z, lab) do.call(rbind, lapply(split(z, z$region), function(r) { c0 <- r[r$cold, ]; w0 <- r[!r$cold, ]; xx <- x[x$location_id %in% r$location_id & x$region == r$region[1], ]
  data.frame(region = r$region[1], subset = lab, homes = length(unique(r$location_id)), predicted_aer_cold = md(c0$aer_pred), measured_aer_cold = md(c0$aer_obs), spearman_aer_cold = spr(c0$aer_pred, c0$aer_obs),
             predicted_finf_cold = md(c0$finf_pred), measured_finf_cold = md(c0$finf_obs), predicted_finf_warm = md(w0$finf_pred), measured_finf_warm = md(w0$finf_obs),
             homes_both_seasons = nrow(xx), measured_change = if (nrow(xx) >= MIN_N) round(mean(xx$dm), 3) else NA, pct_rising = if (nrow(xx) >= MIN_N) round(100 * mean(xx$dm > 0)) else NA) }))
t4 <- rbind(sub(m, "all"), do.call(rbind, lapply(unique(m$btype), function(k) sub(m[m$btype == k, ], k))), sub(m[m$confident, ], "building matched within 5 m"))
t4 <- t4[order(t4$region, t4$subset), ]; cat("\n4. By building type and match confidence:\n"); print(t4, row.names = FALSE); write.csv(t4, file.path(odir, "check_building_type.csv"), row.names = FALSE)
t4b <- rbind(inter(x[x$btype == "house or small building", ], "houses and small buildings only"), inter(x[x$confident, ], "buildings matched within 5 m only"))
if (!is.null(t4b)) { cat("   region x season within these subsets:\n"); print(t4b, row.names = FALSE) }

# ---- 5. similar outdoor temperatures -----------------------------------------------------------------------------------
m$band <- cut(m$out_temp, c(-Inf, 0, 5, 10, 15, 20, Inf), c("below 0", "0-5", "5-10", "10-15", "15-20", "20 or more"), right = FALSE)
t5 <- do.call(rbind, lapply(split(m, list(m$region, m$season, m$band), drop = TRUE), function(z) if (sum(is.finite(z$finf_obs)) < MIN_N) NULL else
  data.frame(season = z$season[1], outdoor_mean_c = as.character(z$band[1]), region = z$region[1], homes = sum(is.finite(z$finf_obs)), measured_finf = md(z$finf_obs), predicted_finf = md(z$finf_pred), measured_aer = md(z$aer_obs), row.names = NULL)))
t5 <- t5[order(t5$season, t5$outdoor_mean_c, t5$region), ]
cat("\n5. Measured infiltration in homes with similar season-mean outdoor temperature:\n"); print(t5, row.names = FALSE)
cx <- m[m$cold & is.finite(m$finf_obs), ]; f5 <- lm(finf_obs ~ region + out_temp + wind, cx); s5 <- summary(f5)$coefficients["regionNorth America", ]
cat(sprintf("   cold season, Europe minus North America adjusted for outdoor temperature and wind: %.3f (%.3f to %.3f), p=%.2g\n", -s5[1], -s5[1] - 1.96 * s5[2], -s5[1] + 1.96 * s5[2], s5[4]))
write.csv(t5, file.path(odir, "check_outdoor_bands.csv"), row.names = FALSE)

# ---- 6. distributed-lag infiltration (daily) -------------------------------------------------------------------------------
dl <- d[is.finite(d$in_pm) & is.finite(d$out_ref), ]; dl <- dl[order(dl$location_id, dl$date), ]
lagv <- function(v, dt, k) { j <- match(dt - k, dt); v[j] }
dlr <- do.call(rbind, lapply(split(dl, list(dl$location_id, dl$season), drop = TRUE), function(z) { z$o1 <- lagv(z$out_ref, z$date, 1); z$o2 <- lagv(z$out_ref, z$date, 2)
  z <- z[is.finite(z$o1) & is.finite(z$o2), ]; if (nrow(z) < 30 || sd(z$out_ref) < 1) return(NULL); cf <- coef(lm(in_pm ~ out_ref + o1 + o2, z))
  data.frame(location_id = z$location_id[1], season = z$season[1], finf_dl = sum(cf[2:4]), finf_dl0 = cf[2], days = nrow(z)) }))
dlr$finf_dl[dlr$finf_dl < 0 | dlr$finf_dl > 1.2] <- NA
m <- merge(m, dlr[, c("location_id", "season", "finf_dl")], by = c("location_id", "season"), all.x = TRUE)
t6 <- do.call(rbind, lapply(split(m, list(m$region, m$season), drop = TRUE), function(z) data.frame(region = z$region[1], season = z$season[1], homes_dl = sum(is.finite(z$finf_dl)),
  finf_distributed_lag = md(z$finf_dl), finf_night_slope = md(z$finf_obs), agreement = spr(z$finf_dl, z$finf_obs), predicted_finf = md(z$finf_pred), spearman_predicted_vs_dl = spr(z$finf_pred, z$finf_dl), row.names = NULL)))
cat("\n6. Daily distributed-lag infiltration (lags 0-2) against the night-time slope:\n"); print(t6, row.names = FALSE)
t6b <- inter(pairs(m, "finf_dl"), "daily distributed lag, lags 0-2"); cat("   region x season with the distributed-lag estimate:\n"); print(t6b, row.names = FALSE)
write.csv(t6, file.path(odir, "check_distributed_lag.csv"), row.names = FALSE)
write.csv(rbind(t1, t4b, t6b), file.path(odir, "check_season_region.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
