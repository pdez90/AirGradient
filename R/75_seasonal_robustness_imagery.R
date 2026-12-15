# 75_seasonal_robustness_imagery.R
# Two sets of checks on the winter-to-summer rise in particle infiltration (scripts 70 and 72), asked for in review.
# A. Could sensors or the mix of days explain it? Infiltration is re-estimated per home and season as the slope of daily
#    indoor on outdoor PM2.5, on restricted sets of days and homes:
#      all days | outdoor PM2.5 5-25 ug/m3 only (the same range in every region and season) | outdoor 5 or more |
#      no smoke-labelled days and no day above 35 | homes whose indoor sensor rarely reads near zero
#    Then: leaving out each European country in turn; United States and Canada separately; and the regional difference
#    in winter infiltration at the same CO2-derived air exchange.
#    (Raw, uncorrected readings are not in the daily file; that check needs a pass over the hourly data.)
# B. Do building features read from street photos (script 45) explain the larger European rise? Sequential models on
#    one fixed set of homes: region | + change in outdoor temperature and wind | + height and floor area |
#    + building type from photos | + balcony and external shading. Also: features against summer infiltration and
#    night-time indoor warming in heatwaves (script 30).
#    Photo coding is by a vision model checked against 50 homes coded by another AI, not by a person: exploratory.
# Inputs : smoke_heat/home_day.csv.gz, airexchange/{home_predicted,europe_home_predicted}.csv, sites/site_attributes.csv,
#          street_view_google/model_coding_*_v2.csv, overheating/per_home_hw_fixed.csv
# Outputs: data/derived/airexchange/seasonal_{robustness,by_country,at_same_aer,imagery_models,imagery_features}.csv

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
op <- options(width = 220); MIN_N <- 5; MIN_DAYS <- 30
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA
est <- function(f, term) { s <- summary(f)$coefficients; if (!term %in% rownames(s)) return(NA); sprintf("%.3f (%.3f to %.3f), p=%.2g", s[term, 1], s[term, 1] - 1.96 * s[term, 2], s[term, 1] + 1.96 * s[term, 2], s[term, 4]) }

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE, colClasses = c(class = "character"))
d <- d[d$rgroup %in% c("North America", "Europe") & is.finite(d$in_pm) & is.finite(d$out_ref), ]; d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m"))
d$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(mo %in% 5:9, "warm", NA)); d <- d[!is.na(d$season), ]; d$cls <- as.integer(substr(d$class, 1, 1))
zero <- tapply(d$in_pm < 0.5, d$location_id, mean); d$zero_share <- zero[as.character(d$location_id)]
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]
reg <- unique(d[, c("location_id", "rgroup")]); reg <- merge(reg, sa, by = "location_id", all.x = TRUE)

# per-home, per-season slope of daily indoor on outdoor PM2.5, then the cold-to-warm change
change <- function(z) { s <- do.call(rbind, lapply(split(z, list(z$location_id, z$season), drop = TRUE), function(g) { if (nrow(g) < MIN_DAYS || sd(g$out_ref) < 1) return(NULL)
    b <- cov(g$in_pm, g$out_ref) / var(g$out_ref); if (b < -0.2 || b > 1.5) return(NULL); data.frame(location_id = g$location_id[1], season = g$season[1], b = b) }))
  w <- merge(s[s$season == "cold", c("location_id", "b")], s[s$season == "warm", c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); w$dm <- w$b_w - w$b_c; merge(w, reg, by = "location_id") }
row <- function(w, label) { e <- w[w$rgroup == "Europe", ]; a <- w[w$rgroup == "North America", ]; if (nrow(e) < 10 || nrow(a) < 10) return(data.frame(check = label, homes_na = nrow(a), homes_europe = nrow(e), cold_na = NA, warm_na = NA, cold_europe = NA, warm_europe = NA, change_na = NA, change_europe = NA, pct_rising_na = NA, pct_rising_europe = NA, europe_minus_na = NA))
  data.frame(check = label, homes_na = nrow(a), homes_europe = nrow(e), cold_na = md(a$b_c), warm_na = md(a$b_w), cold_europe = md(e$b_c), warm_europe = md(e$b_w), change_na = round(mean(a$dm), 3), change_europe = round(mean(e$dm), 3),
             pct_rising_na = round(100 * mean(a$dm > 0)), pct_rising_europe = round(100 * mean(e$dm > 0)), europe_minus_na = est(lm(dm ~ I(rgroup == "Europe"), w), 'I(rgroup == "Europe")TRUE')) }

# ---- A1. restricted days and homes ---------------------------------------------------------------------------------------
w_all <- change(d)
t1 <- rbind(row(w_all, "all days"),
            row(change(d[d$out_ref >= 5 & d$out_ref <= 25, ]), "outdoor PM2.5 5-25 only"),
            row(change(d[d$out_ref >= 5, ]), "outdoor PM2.5 5 or more"),
            row(change(d[d$cls %in% 0 & d$out_ref < 35, ]), "no smoke-labelled days, none above 35"),
            row(change(d[d$zero_share < 0.05, ]), "homes with under 5% of days near zero indoors"),
            row(change(d[d$zero_share < 0.05 & d$out_ref >= 5 & d$out_ref <= 25, ]), "both: 5-25 only and few near-zero days"))
cat("\nA1. Cold-to-warm change in infiltration (daily slope) on restricted days and homes:\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "seasonal_robustness.csv"), row.names = FALSE)
cat("   share of homes with 5% or more of days near zero indoors: North America", round(100 * mean(zero[as.character(reg$location_id[reg$rgroup == "North America"])] >= 0.05)), "% ; Europe", round(100 * mean(zero[as.character(reg$location_id[reg$rgroup == "Europe"])] >= 0.05)), "%\n")

# ---- A2. countries ---------------------------------------------------------------------------------------------------------
ec <- sort(table(w_all$country[w_all$rgroup == "Europe"]), decreasing = TRUE); big <- names(ec)[ec >= 5]
t2 <- rbind(do.call(rbind, lapply(big, function(k) { r <- row(w_all[!(w_all$rgroup == "Europe" & w_all$country %in% k), ], paste("Europe without", k)); r$homes_in_country <- as.integer(ec[k]); r$change_in_country <- round(mean(w_all$dm[w_all$country %in% k]), 3); r })),
            { r <- row(w_all[w_all$rgroup == "Europe" | w_all$country %in% c("USA", "United States", "US"), ], "Europe against United States only"); r$homes_in_country <- NA; r$change_in_country <- NA; r },
            { r <- row(w_all[w_all$rgroup == "Europe" | w_all$country %in% "Canada", ], "Europe against Canada only"); r$homes_in_country <- NA; r$change_in_country <- NA; r })
cat("\nA2. Leaving out each European country with 5 or more homes; United States and Canada separately:\n"); print(t2[, c("check", "homes_na", "homes_europe", "change_na", "change_europe", "europe_minus_na", "homes_in_country", "change_in_country")], row.names = FALSE)
cat("   North American country labels:", paste(names(table(w_all$country[w_all$rgroup == "North America"])), collapse = ", "), "\n"); write.csv(t2, file.path(odir, "seasonal_by_country.csv"), row.names = FALSE)

# ---- A3. winter infiltration at the same CO2-derived air exchange -----------------------------------------------------------
na <- read.csv(file.path(odir, "home_predicted.csv"), stringsAsFactors = FALSE); na$region <- "North America"; eu <- read.csv(file.path(odir, "europe_home_predicted.csv"), stringsAsFactors = FALSE); eu$region <- "Europe"
k <- c("region", "location_id", "season", "H", "floor_m2", "wind", "aer_obs", "finf_obs", "finf_pred"); m <- rbind(na[, k], eu[, k]); m$cold <- grepl("^cold", m$season)
cx <- m[m$cold & is.finite(m$finf_obs) & is.finite(m$aer_obs) & m$aer_obs > 0, ]; cx$eur <- cx$region == "Europe"
t3 <- data.frame(model = c("region only", "+ log CO2-derived air exchange", "+ interaction (slope of infiltration on log air exchange differs)"), homes = nrow(cx),
  europe_minus_na = c(est(lm(finf_obs ~ eur, cx), "eurTRUE"), est(lm(finf_obs ~ eur + log(aer_obs), cx), "eurTRUE"), est(lm(finf_obs ~ eur * I(log(aer_obs) - mean(log(aer_obs))), cx), "eurTRUE")),
  per_log_unit_air_exchange = c(NA, est(lm(finf_obs ~ eur + log(aer_obs), cx), "log(aer_obs)"), NA))
cat("\nA3. Winter infiltration (night slope), Europe minus North America, at the same CO2-derived air exchange:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "seasonal_at_same_aer.csv"), row.names = FALSE)

# ---- B. street-photo features ------------------------------------------------------------------------------------------------
gdir <- file.path(rdir, "street_view_google"); cf <- sort(list.files(gdir, "^model_coding_.*_v2\\.csv$", full.names = TRUE), decreasing = TRUE)[1]
im <- read.csv(cf, stringsAsFactors = FALSE)[, c("location_id", "home_seen", "building_type", "storeys", "balcony", "shutters_or_awnings")]
im$type <- ifelse(im$home_seen != "yes" | grepl("unclear", im$building_type), NA, ifelse(grepl("apartments", im$building_type), "apartments", ifelse(grepl("semi|terrace", im$building_type), "semi-detached or terrace", "detached house")))
im$balc <- ifelse(im$balcony %in% c("yes", "no"), im$balcony == "yes", NA); im$shade <- ifelse(grepl("unclear", im$shutters_or_awnings), NA, im$shutters_or_awnings != "none")
tm <- aggregate(out_temp ~ location_id + season, read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "date", "out_temp")] |>
                  transform(season = ifelse(as.integer(substr(date, 6, 7)) %in% c(11, 12, 1, 2, 3), "cold", ifelse(as.integer(substr(date, 6, 7)) %in% 5:9, "warm", NA))), mean)
pw <- merge(m[m$cold, c("location_id", "region", "H", "floor_m2", "wind", "finf_obs")], m[!m$cold, c("location_id", "wind", "finf_obs")], by = "location_id", suffixes = c("_c", "_w"))
pw <- merge(merge(pw, tm[tm$season == "cold", c("location_id", "out_temp")], by = "location_id"), tm[tm$season == "warm", c("location_id", "out_temp")], by = "location_id", suffixes = c("_c", "_w"))
pw$dm <- pw$finf_obs_w - pw$finf_obs_c; pw$dtemp <- pw$out_temp_w - pw$out_temp_c; pw$dwind <- pw$wind_w - pw$wind_c; pw$eur <- pw$region == "Europe"
pw <- merge(pw, im, by = "location_id"); full <- pw[is.finite(pw$dm) & is.finite(pw$dtemp) & is.finite(pw$dwind) & is.finite(pw$H) & is.finite(pw$floor_m2) & !is.na(pw$type) & !is.na(pw$balc) & !is.na(pw$shade), ]
fm <- list("M1 region" = dm ~ eur, "M2 + change in outdoor temperature and wind, summer temperature" = dm ~ eur + dtemp + out_temp_w + dwind, "M3 + building height and floor area" = dm ~ eur + dtemp + out_temp_w + dwind + H + floor_m2,
           "M4 + building type from photos" = dm ~ eur + dtemp + out_temp_w + dwind + H + floor_m2 + type, "M5 + balcony and external shading" = dm ~ eur + dtemp + out_temp_w + dwind + H + floor_m2 + type + balc + shade)
t4 <- do.call(rbind, lapply(names(fm), function(n) { f <- lm(fm[[n]], full); data.frame(model = n, homes_na = sum(!full$eur), homes_europe = sum(full$eur), europe_minus_na = est(f, "eurTRUE"), r2 = round(summary(f)$r.squared, 3)) }))
cat("\nB1. Does the European excess in the seasonal rise shrink as building features are added? (same", nrow(full), "homes in every model)\n"); print(t4, row.names = FALSE)
f5 <- summary(lm(fm[[5]], full))$coefficients; cat("   M5 coefficients for the photo features:\n"); print(round(f5[grep("type|balc|shade", rownames(f5)), , drop = FALSE], 3))
write.csv(t4, file.path(odir, "seasonal_imagery_models.csv"), row.names = FALSE)

hw <- read.csv(file.path(rdir, "overheating", "per_home_hw_fixed.csv"), stringsAsFactors = FALSE)[, c("location_id", "d_night")]
ws <- merge(merge(m[!m$cold, c("location_id", "region", "finf_obs")], im, by = "location_id"), hw, by = "location_id", all.x = TRUE)
feat <- function(v, lab) do.call(rbind, lapply(split(ws[!is.na(ws[[v]]), ], list(ws$region[!is.na(ws[[v]])], ws[[v]][!is.na(ws[[v]])]), drop = TRUE), function(g) data.frame(feature = lab, value = as.character(g[[v]][1]), region = g$region[1],
  homes = nrow(g), summer_infiltration = md(g$finf_obs), homes_with_heatwave = sum(is.finite(g$d_night)), night_indoor_warming_in_heatwaves_c = md(g$d_night), row.names = NULL)))
t5 <- rbind(feat("type", "building type"), feat("balc", "balcony"), feat("shade", "external shutters or awnings")); t5 <- t5[order(t5$feature, t5$region, t5$value), ]
cat("\nB2. Photo features against summer infiltration and night-time indoor warming in heatwaves (medians; descriptive):\n"); print(t5, row.names = FALSE); write.csv(t5, file.path(odir, "seasonal_imagery_features.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
