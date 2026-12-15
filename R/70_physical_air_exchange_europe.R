# 70_physical_air_exchange_europe.R
# The LBNL building-physics model of script 52 applied, unchanged, to European AirGradient homes: a test of whether the
# US-derived chain transfers, not a calibration. Measured air exchange (CO2 decays) and particle infiltration come from
# the global ventilation metrics (same methods as script 15).
#   Inputs that differ from the US version:
#     construction year: not available for most European homes; the model is run at 1950, 1975 (main) and 2000
#     floor area: footprint x storeys for buildings under 1,000 m2 (50-450 m2); for larger buildings (apartment blocks)
#                 an assumed dwelling of DWELLING m2 (main 75; 60 and 90 tested)
#     height: GlobalBuildingAtlas (script 56) where available, else the footprint dataset (script 40), else 5.5 m
#   Same as the US: shelter class from built-up land within 250 m, ERA5 monthly 10 m wind, measured indoor-outdoor
#   temperature difference, P = 0.84, k = 0.21 per hour, LBNL coefficients.
# Outputs compare predicted with measured by season, rank homes, give implied loss rate and penetration, and put the
# European results beside the North American ones from script 52.
# Inputs : ag_sites.csv, buildings/home_building.csv (40), gba/home_gba_height.csv (56), landcover/home_landcover.csv (42),
#          smoke_heat/home_day.csv.gz (32), era5/wind_monthly_<year>.nc (52), ventilation_global/home_metrics.csv,
#          airexchange/{predicted_vs_measured,correlations}.csv (52)
# Outputs: data/derived/airexchange/europe_{inputs,predicted_vs_measured,correlations,sensitivity,implied,side_by_side,season_change}.csv
#          (aggregates); europe_home_predicted.csv and era5/home_month_wind_europe.csv stay on this computer
# Needs ncdf4.

suppressPackageStartupMessages(library(ncdf4))
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); edir <- file.path(rdir, "era5"); odir <- file.path(rdir, "airexchange")
op <- options(width = 220); MIN_N <- 5
CP <- c(0.324, 0.285, 0.240, 0.185, 0.102); AF <- c(1.30, 1.00, 0.85, 0.67, 0.47); BF <- c(0.10, 0.15, 0.20, 0.25, 0.35)
R <- 0.5; X <- 0; G <- 9.8; P <- 0.84; K <- 0.21; YEAR_MAIN <- 1975; YEARS <- c(1950, 1975, 2000); DWELLING <- 75; DWELLINGS <- c(60, 75, 90)
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA
qr <- function(x) if (sum(is.finite(x)) >= MIN_N) sprintf("%.2f to %.2f", quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE)) else NA

# ---- 1. homes and inputs --------------------------------------------------------------------------------------------------
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean")]
d <- d[d$rgroup == "Europe" & is.finite(d$out_temp) & is.finite(d$in_mean), ]; d$date <- as.Date(d$date); d$ym <- format(d$date, "%Y-%m"); mo <- as.integer(format(d$date, "%m"))
d$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold season (Nov-Mar)", ifelse(mo %in% 5:9, "warm season (May-Sep)", NA)); d <- d[!is.na(d$season), ]
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]; s$lat <- as.numeric(s$lat); s$lon <- as.numeric(s$lon)
h <- s[s$location_id %in% d$location_id & is.finite(s$lat) & is.finite(s$lon), ]
b <- read.csv(file.path(rdir, "buildings", "home_building.csv"), stringsAsFactors = FALSE)[, c("location_id", "own_dist_m", "area_m2", "height_m", "attached")]
gf <- file.path(rdir, "gba", "home_gba_height.csv"); gb <- if (file.exists(gf)) read.csv(gf, stringsAsFactors = FALSE)[, c("location_id", "gba_own_dist_m", "gba_height_m", "gba_area_m2")] else NULL
lc <- read.csv(file.path(rdir, "landcover", "home_landcover.csv"))[, c("location_id", "built_250m")]
h <- merge(merge(h, b, by = "location_id", all.x = TRUE), lc, by = "location_id", all.x = TRUE); if (!is.null(gb)) h <- merge(h, gb, by = "location_id", all.x = TRUE) else h$gba_height_m <- h$gba_area_m2 <- h$gba_own_dist_m <- NA
h$area <- ifelse(is.finite(h$area_m2) & !is.na(h$own_dist_m), h$area_m2, ifelse(is.finite(h$gba_area_m2) & !is.na(h$gba_own_dist_m), h$gba_area_m2, NA))
h$height_src <- ifelse(is.finite(h$gba_height_m) & h$gba_height_m >= 2.5, "GlobalBuildingAtlas", ifelse(is.finite(h$height_m) & h$height_m >= 2.5, "footprint dataset", "assumed 5.5 m"))
h$H <- pmin(ifelse(h$height_src == "GlobalBuildingAtlas", h$gba_height_m, ifelse(h$height_src == "footprint dataset", h$height_m, 5.5)), 150.5)
h$storeys <- pmax(1, round((h$H - 0.5) / 2.5)); h$large <- is.finite(h$area) & h$area >= 1000
floor_area <- function(dw) ifelse(is.finite(h$area) & !h$large, pmin(pmax(h$area * h$storeys, 50), 450), dw)
h$shelter <- ifelse(h$large, 5, ifelse(is.na(h$built_250m), 3, ifelse(h$built_250m < 0.25, 2, ifelse(h$built_250m < 0.5, 3, ifelse(h$built_250m < 0.75, 4, 5)))))
cat(nrow(h), "European homes with daily data\n")

# ---- 2. ERA5 wind at each home's cell -------------------------------------------------------------------------------------
years <- sort(unique(substr(d$ym, 1, 4))); have <- years[file.exists(file.path(edir, paste0("wind_monthly_", years, ".nc")))]
if (!length(have)) stop("no ERA5 wind files in ", edir, "; run script 52 first")
wf <- file.path(edir, "home_month_wind_europe.csv")
if (file.exists(wf) && !all(have %in% substr(read.csv(wf)$ym, 1, 4))) unlink(wf)
if (!file.exists(wf)) { w <- do.call(rbind, lapply(have, function(y) { nc <- nc_open(file.path(edir, paste0("wind_monthly_", y, ".nc"))); on.exit(nc_close(nc))
    vn <- names(nc$var)[sapply(nc$var, function(v) length(v$dim) >= 3)][1]; dn <- sapply(nc$var[[vn]]$dim, function(z) z$name)
    il <- grep("lon", dn, ignore.case = TRUE)[1]; ia <- grep("lat", dn, ignore.case = TRUE)[1]; it <- grep("time|date", dn, ignore.case = TRUE)[1]
    lon <- as.vector(ncvar_get(nc, dn[il])); lon <- ifelse(lon > 180, lon - 360, lon); lat <- as.vector(ncvar_get(nc, dn[ia])); nt <- nc$var[[vn]]$dim[[it]]$len
    ix <- sapply(h$lon, function(v) which.min(abs(lon - v))); iy <- sapply(h$lat, function(v) which.min(abs(lat - v))); cell <- paste(ix, iy)
    g <- do.call(rbind, lapply(unique(cell), function(k) { j <- which(cell == k)[1]; st <- rep(1, length(dn)); ct <- rep(1, length(dn)); st[il] <- ix[j]; st[ia] <- iy[j]; ct[it] <- -1
      data.frame(cell = k, ym = sprintf("%s-%02d", y, seq_len(nt)), wind = as.vector(ncvar_get(nc, vn, start = st, count = ct))) }))
    merge(data.frame(location_id = h$location_id, cell = cell), g, by = "cell")[, c("location_id", "ym", "wind")] }))
  write.csv(w, wf, row.names = FALSE) }
w <- read.csv(wf, stringsAsFactors = FALSE); miss <- setdiff(years, have)
if (length(miss)) { cl <- aggregate(wind ~ location_id + m, transform(w, m = substr(ym, 6, 7)), mean)
  w <- rbind(w, do.call(rbind, lapply(miss, function(y) data.frame(location_id = cl$location_id, ym = paste0(y, "-", cl$m), wind = cl$wind)))) }
if (median(w$wind, na.rm = TRUE) < 0.5 || median(w$wind, na.rm = TRUE) > 15) stop("ERA5 wind speeds look wrong (median ", signif(median(w$wind, na.rm = TRUE), 3), " m/s)")

# ---- 3. the model -----------------------------------------------------------------------------------------------------------
d <- merge(d, w, by = c("location_id", "ym")); d$adt <- abs(d$in_mean - d$out_temp)
se <- aggregate(cbind(adt, wind, in_mean) ~ location_id + season, d, mean); se$days <- aggregate(adt ~ location_id + season, d, length)$adt; se <- se[se$days >= 30, ]
v <- read.csv(file.path(rdir, "ventilation_global", "home_metrics.csv"), stringsAsFactors = FALSE)[, c("location_id", "aer", "n_decays", "finf_cold", "finf_warm")]
run <- function(year, dw) { m <- merge(se, h, by = "location_id"); fa <- floor_area(dw)[match(m$location_id, h$location_id)]
  m$NL <- exp(20.7 - 0.0107 * year - 0.0022 * fa)
  m$fs <- ((1 + R / 2) / 3) * (1 - X^2 / (2 - R)^2)^1.5 * sqrt(G * m$H / (m$in_mean + 273.15)); m$fw <- CP[m$shelter] * (1 - R)^(1 / 3) * AF[m$shelter] * (m$H / 10)^BF[m$shelter]
  m$s <- sqrt(m$fs^2 * m$adt + m$fw^2 * m$wind^2); m$stack_share <- m$fs^2 * m$adt / m$s^2
  m$aer_pred <- 3600 * m$NL / (1000 * m$H) * (2.5 / m$H)^0.3 * m$s; m$finf_pred <- P * m$aer_pred / (m$aer_pred + K); m$floor_m2 <- fa
  m <- merge(m, v, by = "location_id", all.x = TRUE); cold <- grepl("^cold", m$season)
  m$finf_obs <- ifelse(cold, m$finf_cold, m$finf_warm); m$finf_obs[!is.na(m$finf_obs) & (m$finf_obs < 0 | m$finf_obs > 1)] <- NA; m$aer_obs <- ifelse(cold, m$aer, NA); m }
m <- run(YEAR_MAIN, DWELLING)
write.csv(m[, c("location_id", "season", "days", "NL", "H", "floor_m2", "shelter", "adt", "wind", "stack_share", "aer_pred", "finf_pred", "aer_obs", "finf_obs")], file.path(odir, "europe_home_predicted.csv"), row.names = FALSE)

hm <- h[h$location_id %in% m$location_id, ]
t0 <- data.frame(input = c("homes with 30 or more days in a season", "height from GlobalBuildingAtlas / footprint dataset / assumed (%)", "height H (m)", "large buildings (apartment blocks, footprint 1,000 m2 or more) (%)",
                           "floor area (m2), main run", "shelter class 2 / 3 / 4 / 5 (%)", "construction year (assumed, main run)"),
  value = c(nrow(hm), paste(round(100 * table(factor(hm$height_src, c("GlobalBuildingAtlas", "footprint dataset", "assumed 5.5 m"))) / nrow(hm)), collapse = " / "), md(hm$H), round(100 * mean(hm$large)),
            md(floor_area(DWELLING)[h$location_id %in% m$location_id]), paste(round(100 * table(factor(hm$shelter, 2:5)) / nrow(hm)), collapse = " / "), YEAR_MAIN))
cat("\n1. Inputs (Europe):\n"); print(t0, row.names = FALSE); write.csv(t0, file.path(odir, "europe_inputs.csv"), row.names = FALSE)

t1 <- do.call(rbind, lapply(split(m, m$season), function(z) data.frame(season = z$season[1], homes = nrow(z), indoor_outdoor_difference_c = md(z$adt), wind_m_s = md(z$wind), pct_of_driving_force_from_stack = round(100 * median(z$stack_share)),
  predicted_aer = md(z$aer_pred), predicted_aer_iqr = qr(z$aer_pred), measured_aer_co2 = md(z$aer_obs), homes_with_measured_aer = sum(is.finite(z$aer_obs)),
  predicted_finf = md(z$finf_pred), measured_finf = md(z$finf_obs), homes_with_measured_finf = sum(is.finite(z$finf_obs)), pct_homes_measured_above_predicted = round(100 * mean(z$finf_obs > z$finf_pred, na.rm = TRUE)), row.names = NULL)))
cat("\n2. Predicted against measured, Europe (construction year", YEAR_MAIN, "; dwelling", DWELLING, "m2 in apartment blocks):\n"); print(t1, row.names = FALSE)
write.csv(t1, file.path(odir, "europe_predicted_vs_measured.csv"), row.names = FALSE)

sp <- function(a, b, lab, season) { k <- is.finite(a) & is.finite(b); if (sum(k) < 15) return(NULL); ct <- suppressWarnings(cor.test(a[k], b[k], method = "spearman"))
  data.frame(season = season, comparison = lab, homes = sum(k), spearman = round(ct$estimate, 2), p = signif(ct$p.value, 2)) }
t2 <- do.call(rbind, lapply(split(m, m$season), function(z) rbind(sp(z$aer_pred, z$aer_obs, "predicted and CO2-decay air exchange", z$season[1]), sp(z$finf_pred, z$finf_obs, "predicted and measured particle infiltration", z$season[1]),
  sp(z$aer_obs, z$finf_obs, "CO2-decay air exchange and measured particle infiltration", z$season[1]), sp(z$H, z$finf_obs, "building height and measured particle infiltration", z$season[1]))))
cat("\n3. Rank correlations (Europe):\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "europe_correlations.csv"), row.names = FALSE)

# ---- 4. sensitivity to the assumed construction year and dwelling size ------------------------------------------------------
t3 <- do.call(rbind, lapply(YEARS, function(y) do.call(rbind, lapply(DWELLINGS, function(dw) { z <- run(y, dw); c0 <- grepl("^cold", z$season)
  data.frame(construction_year = y, dwelling_m2 = dw, predicted_aer_cold = md(z$aer_pred[c0]), measured_aer_cold = md(z$aer_obs[c0]), predicted_finf_cold = md(z$finf_pred[c0]), predicted_finf_warm = md(z$finf_pred[!c0]),
             measured_finf_cold = md(z$finf_obs[c0]), measured_finf_warm = md(z$finf_obs[!c0])) }))))
cat("\n4. Sensitivity of the predictions to the assumed construction year and dwelling size (the ranking of homes does not change with a single assumed year):\n"); print(t3, row.names = FALSE)
write.csv(t3, file.path(odir, "europe_sensitivity.csv"), row.names = FALSE)

# ---- 5. implied loss rate and penetration --------------------------------------------------------------------------------
c0 <- grepl("^cold", m$season) & is.finite(m$aer_obs) & is.finite(m$finf_obs) & m$finf_obs > 0 & m$finf_obs < P
kk <- m$aer_obs[c0] * (P / m$finf_obs[c0] - 1); pp <- m$finf_obs[c0] * (m$aer_obs[c0] + K) / m$aer_obs[c0]
t4 <- data.frame(region = "Europe", season = "cold season (Nov-Mar)", homes = sum(c0), implied_loss_rate_per_h_median = md(kk), implied_loss_rate_iqr = qr(kk), implied_penetration_median = md(pp), implied_penetration_iqr = qr(pp))
cat("\n5. Loss rate (penetration fixed at 0.84) or penetration (loss rate fixed at 0.21 per hour) needed to match the measurements, with CO2-decay air exchange:\n"); print(t4, row.names = FALSE)
write.csv(t4, file.path(odir, "europe_implied.csv"), row.names = FALSE)

# ---- 6. side by side with North America ------------------------------------------------------------------------------------
na <- file.path(odir, "predicted_vs_measured.csv"); nc0 <- file.path(odir, "correlations.csv")
if (file.exists(na)) { a <- read.csv(na, stringsAsFactors = FALSE); a$region <- "North America"; e <- t1; e$region <- "Europe"; cols <- intersect(c("region", "season", "homes", "predicted_aer", "measured_aer_co2", "predicted_finf", "measured_finf", "pct_of_driving_force_from_stack"), intersect(names(a), names(e)))
  sb <- rbind(a[, cols], e[, cols])
  if (file.exists(nc0)) { cc <- read.csv(nc0, stringsAsFactors = FALSE); cc$region <- "North America"; cc <- rbind(cc[, c("region", "season", "comparison", "homes", "spearman")], transform(t2, region = "Europe")[, c("region", "season", "comparison", "homes", "spearman")])
    key <- function(z, lab) { r <- z[z$comparison == lab, ]; setNames(r$spearman, paste(r$region, r$season)) }
    sb$spearman_predicted_vs_co2_aer <- key(cc, "predicted and CO2-decay air exchange")[paste(sb$region, sb$season)]; sb$spearman_predicted_vs_measured_finf <- key(cc, "predicted and measured particle infiltration")[paste(sb$region, sb$season)] }
  cat("\n6. North America (script 52) and Europe side by side:\n"); print(sb, row.names = FALSE); write.csv(sb, file.path(odir, "europe_side_by_side.csv"), row.names = FALSE) }

# ---- 7. buildings or operation? the same homes in the cold and warm season -------------------------------------------------
# The building model can only lower infiltration in summer (smaller temperature difference, similar wind). If measured
# infiltration rises from cold to warm season in the same homes, the change comes from how the home is run (windows, doors),
# not from the envelope.
pair <- function(z, region) { cw <- merge(z[grepl("^cold", z$season), c("location_id", "finf_pred", "finf_obs")], z[grepl("^warm", z$season), c("location_id", "finf_pred", "finf_obs")], by = "location_id", suffixes = c("_c", "_w"))
  cw <- cw[is.finite(cw$finf_obs_c) & is.finite(cw$finf_obs_w), ]; if (nrow(cw) < 15) return(NULL)
  dm <- cw$finf_obs_w - cw$finf_obs_c; dp <- cw$finf_pred_w - cw$finf_pred_c; tt <- t.test(dm)
  data.frame(region = region, homes_with_both_seasons = nrow(cw), measured_cold = md(cw$finf_obs_c), measured_warm = md(cw$finf_obs_w), measured_change_mean = round(mean(dm), 3),
             measured_change_ci = sprintf("%.3f to %.3f", tt$conf.int[1], tt$conf.int[2]), pct_homes_rising = round(100 * mean(dm > 0)), predicted_change_mean = round(mean(dp), 3), pct_homes_predicted_rising = round(100 * mean(dp > 0))) }
nap <- file.path(odir, "home_predicted.csv")
t5 <- rbind(if (file.exists(nap)) pair(read.csv(nap, stringsAsFactors = FALSE), "North America"), pair(m, "Europe"))
if (!is.null(t5)) { cat("\n7. Same homes, cold against warm season: measured change in particle infiltration and the change the building model predicts:\n"); print(t5, row.names = FALSE)
  write.csv(t5, file.path(odir, "europe_season_change.csv"), row.names = FALSE) }
cat("\nFiles in", odir, "\n"); options(op)
