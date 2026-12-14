# 52_physical_air_exchange.R
# Can a physical building model predict air exchange and particle infiltration in real homes?
#
# The Lawrence Berkeley National Laboratory (LBNL, Sherman-Grimsrud) infiltration model, as applied to every home in
# Massachusetts by Rosofsky et al. (2019, J Expo Sci Environ Epidemiol 29:520; equations 1-2 and supplement S2-S5):
#   leakiness   NL  = exp(20.7 - 0.0107 x year built - 0.0022 x floor area m2)           (Chan et al.; eq. S1b)
#   stack       fs  = ((1 + R/2)/3) x (1 - X^2/(2 - R)^2)^1.5 x sqrt(g H / T)             (eq. S2)
#   wind        fw  = C' x (1 - R)^(1/3) x A x (H/10)^B                                   (eq. S3; A, B from table S4)
#   driving     s   = sqrt(fs^2 |Tin - Tout| + fw^2 u^2)                                  (m/s; eq. 2)
#   air exchange AER = 3600 x NL/(1000 H) x (2.5/H)^0.3 x s                               (per hour; eq. 1)
#   infiltration Finf = P x AER / (AER + k), P = 0.84, k = 0.21 per hour                  (eq. S4)
# It describes a closed house: leaks driven by temperature difference and wind, no open windows, no fans.
#
# What is taken from the paper and what is assumed here:
#   from the paper : the equations, NL coefficients, R = 0.5, A and B by shelter class, P and k, H capped at 60 storeys
#   not in the paper or its supplement, so assumed: X = 0 (leaks split evenly between floor and ceiling); the factor
#     3600 (the equation as printed gives a rate per second); C' = 0.324, 0.285, 0.240, 0.185, 0.102 for shelter
#     classes 1-5 (Sherman and Grimsrud 1980, table 1.2, read from a summary of that report: check before publishing)
#   inputs we have instead of a tax assessor's record:
#     year built   median year built of the home's census tract (not the home's own year)
#     height H     building height from the footprint data (script 40); 5.5 m (two storeys) where missing
#     floor area   footprint x storeys for buildings under 1,000 m2 (limited to 50-450 m2); for large buildings and
#                  homes with no footprint, the tract's median number of rooms x 20 m2
#     shelter      class 5 for large buildings; otherwise from built-up land within 250 m (script 42):
#                  under 25% class 2, 25-50% class 3, 50-75% class 4, over 75% class 5
#     Tin, Tout    measured by the monitors (daily means), by season
#     wind u       ERA5 monthly mean 10 m wind speed at the home's 0.25-degree cell
# Because several inputs are stand-ins, the predicted level is uncertain; the comparison of interest is whether homes
# predicted to be leakier are the ones that measure leakier, and where the two part company.
#
# Compared with (script 15): air exchange from CO2 decay in cold weather, and the particle infiltration factor from
# night-time indoor against outdoor PM2.5, in cold and in warm weather.
#
# Wind download: ERA5 monthly means from the Copernicus Climate Data Store through the cdsapi client (Python, as in
# script 49). Accept the dataset's terms once at cds.climate.copernicus.eu (dataset "ERA5 monthly averaged data on
# single levels", Download tab). Whole-world files, so nothing about the homes is sent.
# Inputs : census/ag_indoor_tract.csv (14), ventilation/home_metrics.csv (15), smoke_heat/home_day.csv.gz (32),
#          buildings/home_building.csv (40), landcover/home_landcover.csv (42), ag_sites.csv
# Outputs: data/derived/era5/wind_monthly_<year>.nc and home_month_wind.csv (wind at each home's cell; stays here)
#          data/derived/airexchange/home_predicted.csv (per home; stays on this computer)
#          data/derived/airexchange/{inputs_summary.csv, predicted_vs_measured.csv, correlations.csv, by_group.csv,
#          error_sources.csv, implied_particle_parameters.csv}
# Needs ncdf4.

suppressPackageStartupMessages(library(ncdf4))
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
edir <- file.path(rdir, "era5"); odir <- file.path(rdir, "airexchange"); for (p in c(edir, odir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 220); MIN_N <- 5
PYTHON <- NULL; CDS <- "https://cds.climate.copernicus.eu/api"; WAIT_MIN <- 20      # minutes to wait for one ERA5 year before giving up on it
CP <- c(0.324, 0.285, 0.240, 0.185, 0.102); AF <- c(1.30, 1.00, 0.85, 0.67, 0.47); BF <- c(0.10, 0.15, 0.20, 0.25, 0.35)
R <- 0.5; X <- 0; G <- 9.8; P <- 0.84; K <- 0.21

# ---- 1. homes and inputs -----------------------------------------------------------------------------------------
tr <- read.csv(file.path(rdir, "census", "ag_indoor_tract.csv"), stringsAsFactors = FALSE)[, c("location_id", "region", "median_year_built", "year_built_group", "median_rooms", "urbanicity", "median_income")]
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]; s$lat <- as.numeric(s$lat); s$lon <- as.numeric(s$lon)
b <- read.csv(file.path(rdir, "buildings", "home_building.csv"), stringsAsFactors = FALSE)[, c("location_id", "own_dist_m", "area_m2", "height_m", "attached")]
lc <- read.csv(file.path(rdir, "landcover", "home_landcover.csv"))[, c("location_id", "built_250m")]
h <- Reduce(function(a, z) merge(a, z, by = "location_id", all.x = TRUE), list(tr[!is.na(tr$median_year_built), ], s, b, lc)); h <- h[is.finite(h$lat) & is.finite(h$lon), ]
found <- !is.na(h$own_dist_m) & is.finite(h$area_m2); h$large <- found & h$area_m2 >= 1000
h$H <- ifelse(found & is.finite(h$height_m) & h$height_m >= 2.5, pmin(h$height_m, 150.5), 5.5); h$height_known <- found & is.finite(h$height_m) & h$height_m >= 2.5
h$storeys <- pmax(1, round((h$H - 0.5) / 2.5))
h$floor_m2 <- ifelse(found & !h$large, pmin(pmax(h$area_m2 * h$storeys, 50), 450), ifelse(is.finite(h$median_rooms), pmin(pmax(h$median_rooms * 20, 30), 450), NA))
h$floor_from <- ifelse(found & !h$large, "footprint x storeys", "tract median rooms x 20 m2")
h$year <- pmin(pmax(h$median_year_built, 1900), 2015)
h$NL <- exp(20.7 - 0.0107 * h$year - 0.0022 * h$floor_m2)
h$shelter <- ifelse(h$large, 5, ifelse(is.na(h$built_250m), 3, ifelse(h$built_250m < 0.25, 2, ifelse(h$built_250m < 0.5, 3, ifelse(h$built_250m < 0.75, 4, 5)))))
h <- h[is.finite(h$NL), ]; cat(nrow(h), "United States homes with the inputs for the model\n")

# ---- 2. ERA5 monthly mean wind speed -----------------------------------------------------------------------------
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "date", "out_temp", "in_mean")]
d <- d[d$location_id %in% h$location_id & is.finite(d$out_temp) & is.finite(d$in_mean), ]; d$date <- as.Date(d$date); d$ym <- format(d$date, "%Y-%m"); mo <- as.integer(format(d$date, "%m"))
d$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold season (Nov-Mar)", ifelse(mo %in% 5:9, "warm season (May-Sep)", NA)); d <- d[!is.na(d$season), ]
years <- sort(unique(substr(d$ym, 1, 4))); wf <- file.path(edir, "home_month_wind.csv")
need <- years[!file.exists(file.path(edir, paste0("wind_monthly_", years, ".nc")))]
if (length(need)) {
  try_py <- function(p) { r <- suppressWarnings(tryCatch(system2(p, c("-c", shQuote("import cdsapi; print('CDSAPI_OK')")), stdout = TRUE, stderr = TRUE), error = function(e) conditionMessage(e))); if (any(trimws(r) == "CDSAPI_OK")) "ok" else paste(tail(r, 1), collapse = " ") }
  cand <- if (is.null(PYTHON)) unique(c(Sys.which(c("python", "python3")), "/opt/miniconda3/bin/python", path.expand("~/miniconda3/bin/python"), "/opt/anaconda3/bin/python", "/opt/homebrew/bin/python3", "/usr/local/bin/python3")) else PYTHON
  cand <- cand[nzchar(cand) & file.exists(cand)]; res <- sapply(cand, try_py); if (!any(res == "ok")) stop("No Python with cdsapi was found:\n", paste0("  ", cand, ": ", res, collapse = "\n")); PYTHON <- cand[res == "ok"][1]
  py <- tempfile(fileext = ".py"); writeLines(c("import sys, json, cdsapi", sprintf("c = cdsapi.Client(url='%s')", CDS), "c.retrieve(sys.argv[1], json.loads(sys.argv[2])).download(sys.argv[3])"), py)
  for (y in need) { dest <- file.path(edir, paste0("wind_monthly_", y, ".nc")); cat("downloading ERA5 monthly wind for", y, "...\n")
    last <- seq(as.Date(format(Sys.Date(), "%Y-%m-01")), by = "-1 month", length.out = 3)[3]            # ERA5 monthly means appear about two months late
    mths <- if (as.integer(y) < as.integer(format(last, "%Y"))) 1:12 else seq_len(as.integer(format(last, "%m")))
    req <- sprintf("{\"product_type\": [\"monthly_averaged_reanalysis\"], \"variable\": [\"10m_wind_speed\"], \"year\": [\"%s\"], \"month\": [%s], \"time\": [\"00:00\"], \"data_format\": \"netcdf\", \"download_format\": \"unarchived\"}",
                   y, paste0("\"", sprintf("%02d", mths), "\"", collapse = ", "))
    out <- tryCatch(suppressWarnings(system2(PYTHON, c(shQuote(py), shQuote("reanalysis-era5-single-levels-monthly-means"), shQuote(req), shQuote(dest)), stdout = TRUE, stderr = TRUE, timeout = WAIT_MIN * 60)),
                    error = function(e) conditionMessage(e))
    if ((!file.exists(dest) || file.size(dest) < 10000) && y == max(years) && length(years) > 1) { unlink(dest)     # the Climate Data Store queue can hold a request for hours
      cat("  no file after", WAIT_MIN, "minutes; months of", y, "will use each home's average wind for the same month in the other years\n"); next }
    if (!file.exists(dest) || file.size(dest) < 10000) { unlink(dest); stop("ERA5 download failed for ", y, ":\n  ", paste(tail(out, 6), collapse = "\n  "),
      "\nIf it mentions a licence, accept the terms on the dataset's Download tab at cds.climate.copernicus.eu. If it mentions the key, the Climate Data Store may need its own key in ~/.cdsapirc.") } }
  unlink(wf)
}
have <- years[file.exists(file.path(edir, paste0("wind_monthly_", years, ".nc")))]
if (file.exists(wf) && !all(have %in% substr(read.csv(wf, stringsAsFactors = FALSE)$ym, 1, 4))) unlink(wf)     # a year's file arrived since the table was made
if (!file.exists(wf)) { w <- do.call(rbind, lapply(have, function(y) { nc <- nc_open(file.path(edir, paste0("wind_monthly_", y, ".nc"))); on.exit(nc_close(nc))
    vn <- names(nc$var)[sapply(nc$var, function(v) length(v$dim) >= 3)][1]; dn <- sapply(nc$var[[vn]]$dim, function(z) z$name)
    il <- grep("lon", dn, ignore.case = TRUE)[1]; ia <- grep("lat", dn, ignore.case = TRUE)[1]; it <- grep("time|date", dn, ignore.case = TRUE)[1]
    if (any(is.na(c(il, ia, it)))) stop("unexpected dimensions in the ERA5 file for ", y, ": ", paste(dn, collapse = ", "))
    lon <- as.vector(ncvar_get(nc, dn[il])); lon <- ifelse(lon > 180, lon - 360, lon); lat <- as.vector(ncvar_get(nc, dn[ia])); nt <- nc$var[[vn]]$dim[[it]]$len
    ix <- sapply(h$lon, function(v) which.min(abs(lon - v))); iy <- sapply(h$lat, function(v) which.min(abs(lat - v))); cell <- paste(ix, iy)
    g <- do.call(rbind, lapply(unique(cell), function(k) { j <- which(cell == k)[1]; st <- rep(1, length(dn)); ct <- rep(1, length(dn)); st[il] <- ix[j]; st[ia] <- iy[j]; ct[it] <- -1
      data.frame(cell = k, ym = sprintf("%s-%02d", y, seq_len(nt)), wind = as.vector(ncvar_get(nc, vn, start = st, count = ct))) }))
    merge(data.frame(location_id = h$location_id, cell = cell), g, by = "cell")[, c("location_id", "ym", "wind")] }))
  write.csv(w, wf, row.names = FALSE) }
w <- read.csv(wf, stringsAsFactors = FALSE); w$filled <- FALSE
miss <- setdiff(years, have)
if (length(miss)) { cl <- aggregate(wind ~ location_id + m, transform(w, m = substr(ym, 6, 7)), mean)
  add <- do.call(rbind, lapply(miss, function(y) data.frame(location_id = cl$location_id, ym = paste0(y, "-", cl$m), wind = cl$wind, filled = TRUE)))
  w <- rbind(w, add); cat("Wind for", paste(miss, collapse = ", "), "is each home's average for the same month in", paste(have, collapse = ", "), "\n") }
if (any(!is.finite(w$wind)) || median(w$wind, na.rm = TRUE) < 0.5 || median(w$wind, na.rm = TRUE) > 15) stop("the wind speeds read from ERA5 do not look right (median ", signif(median(w$wind, na.rm = TRUE), 3), " m/s); the file layout may differ from what the script expects")

# ---- 3. the model, by home and season ----------------------------------------------------------------------------
d <- merge(d, w, by = c("location_id", "ym")); d$adt <- abs(d$in_mean - d$out_temp)
se <- aggregate(cbind(adt, wind, in_mean, out_temp) ~ location_id + season, d, mean); se$days <- aggregate(adt ~ location_id + season, d, length)$adt; se <- se[se$days >= 30, ]
m <- merge(se, h, by = "location_id")
m$fs <- ((1 + R / 2) / 3) * (1 - X^2 / (2 - R)^2)^1.5 * sqrt(G * m$H / (m$in_mean + 273.15))
m$fw <- CP[m$shelter] * (1 - R)^(1 / 3) * AF[m$shelter] * (m$H / 10)^BF[m$shelter]
m$s <- sqrt(m$fs^2 * m$adt + m$fw^2 * m$wind^2); m$stack_share <- m$fs^2 * m$adt / m$s^2
m$aer_pred <- 3600 * m$NL / (1000 * m$H) * (2.5 / m$H)^0.3 * m$s; m$finf_pred <- P * m$aer_pred / (m$aer_pred + K)
v <- read.csv(file.path(rdir, "ventilation", "home_metrics.csv"), stringsAsFactors = FALSE)[, c("location_id", "aer", "n_decays", "finf", "finf_cold", "finf_warm")]
m <- merge(m, v, by = "location_id", all.x = TRUE); cold <- grepl("^cold", m$season)
m$finf_obs <- ifelse(cold, m$finf_cold, m$finf_warm); m$finf_obs[!is.na(m$finf_obs) & (m$finf_obs < 0 | m$finf_obs > 1)] <- NA      # outside the possible range: unreliable fits
m$aer_obs <- ifelse(cold, m$aer, NA)
write.csv(m[, c("location_id", "season", "days", "NL", "H", "floor_m2", "shelter", "adt", "wind", "stack_share", "aer_pred", "finf_pred", "aer_obs", "finf_obs")], file.path(odir, "home_predicted.csv"), row.names = FALSE)
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA; qr <- function(x) if (sum(is.finite(x)) >= MIN_N) sprintf("%.2f to %.2f", quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE)) else NA

t0 <- data.frame(input = c("homes", "tract median year built", "building height known (%)", "height H (m)", "floor area (m2)", "floor area from the footprint (%)", "normalized leakage NL", "shelter class 2 / 3 / 4 / 5 (%)"),
  value = c(nrow(h), md(h$year), round(100 * mean(h$height_known)), md(h$H), md(h$floor_m2), round(100 * mean(h$floor_from == "footprint x storeys")), md(h$NL), paste(round(100 * table(factor(h$shelter, 2:5)) / nrow(h)), collapse = " / ")))
cat("\n1. Inputs:\n"); print(t0, row.names = FALSE); write.csv(t0, file.path(odir, "inputs_summary.csv"), row.names = FALSE)

t1 <- do.call(rbind, lapply(split(m, m$season), function(z) data.frame(season = z$season[1], homes = nrow(z), indoor_outdoor_difference_c = md(z$adt), wind_m_s = md(z$wind), pct_of_driving_force_from_stack = round(100 * median(z$stack_share)),
  predicted_aer = md(z$aer_pred), predicted_aer_iqr = qr(z$aer_pred), measured_aer_co2 = md(z$aer_obs), homes_with_measured_aer = sum(is.finite(z$aer_obs)),
  predicted_finf = md(z$finf_pred), measured_finf = md(z$finf_obs), homes_with_measured_finf = sum(is.finite(z$finf_obs)), row.names = NULL)))
cat("\n2. Predicted (closed-house model) against measured, medians across homes. Rosofsky et al. reported median air exchange of 0.74 per hour in winter and 0.36 in summer for Massachusetts:\n"); print(t1, row.names = FALSE)
write.csv(t1, file.path(odir, "predicted_vs_measured.csv"), row.names = FALSE)

# ---- 4. do homes predicted to be leakier measure leakier? ---------------------------------------------------------
pairs <- list(c("aer_pred", "aer_obs", "predicted and CO2-decay air exchange"), c("finf_pred", "finf_obs", "predicted and measured particle infiltration"), c("NL", "aer_obs", "normalized leakage alone and CO2-decay air exchange"),
              c("NL", "finf_obs", "normalized leakage alone and measured particle infiltration"), c("aer_obs", "finf_obs", "CO2-decay air exchange and measured particle infiltration"))
t2 <- do.call(rbind, lapply(split(m, m$season), function(z) do.call(rbind, lapply(pairs, function(p) { k <- is.finite(z[[p[1]]]) & is.finite(z[[p[2]]]); if (sum(k) < 20) return(NULL)
  ct <- suppressWarnings(cor.test(z[[p[1]]][k], z[[p[2]]][k], method = "spearman")); data.frame(season = z$season[1], comparison = p[3], homes = sum(k), spearman = round(unname(ct$estimate), 2), p = signif(ct$p.value, 2)) }))))
cat("\n3. Rank correlations across homes:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "correlations.csv"), row.names = FALSE)

# ---- 5. where does the closed-house model fall short? --------------------------------------------------------------
m$gap <- m$finf_obs - m$finf_pred; m$age <- factor(m$year_built_group, c("before 1960", "1960-1979", "1980-1999", "2000 or later"))
grp <- function(by, lab) do.call(rbind, lapply(split(m, list(m$season, m[[by]]), drop = TRUE), function(z) data.frame(season = z$season[1], grouping = lab, group = as.character(z[[by]][1]), homes = sum(is.finite(z$gap)),
  predicted_aer = md(z$aer_pred), measured_aer_co2 = md(z$aer_obs), predicted_finf = md(z$finf_pred[is.finite(z$gap)]), measured_finf = md(z$finf_obs), measured_minus_predicted_finf = md(z$gap),
  pct_homes_measured_above_predicted = if (sum(is.finite(z$gap)) >= MIN_N) round(100 * mean(z$gap > 0, na.rm = TRUE)) else NA, row.names = NULL)))
m$income3 <- cut(m$median_income, quantile(m$median_income, c(0, 1/3, 2/3, 1), na.rm = TRUE), labels = c("1 lowest third", "2 middle third", "3 highest third"), include.lowest = TRUE)
t3 <- rbind(grp("age", "tract housing age"), grp("region", "census region"), grp("urbanicity", "urbanicity"), grp("income3", "tract median household income")); t3 <- t3[order(t3$grouping, t3$season, t3$group), ]
cat("\n4. Measured minus predicted particle infiltration by group (above zero: more outdoor particles get in than a closed house would allow, for example through open windows;\n   below zero: fewer, for example because of filtration):\n"); print(t3, row.names = FALSE)
write.csv(t3, file.path(odir, "by_group.csv"), row.names = FALSE)

# ---- 6. where does the error come from: the leakage model, or the particle assumptions? -------------------------------
# Three estimates of particle infiltration for the same homes in the cold season (the only season with CO2 air exchange):
#   A  the equation with air exchange PREDICTED by the building model
#   B  the same equation with air exchange MEASURED from CO2 decay
#   C  particle infiltration measured from indoor and outdoor PM2.5
# If B is no closer to C than A is, better estimates of air exchange alone will not fix predictions of indoor exposure.
mm <- m[cold & is.finite(m$aer_obs) & is.finite(m$finf_obs) & is.finite(m$aer_pred), ]
if (nrow(mm) >= 20) { mm$finf_co2 <- P * mm$aer_obs / (mm$aer_obs + K)
  met <- function(pred, lab, fitted = "no") { o <- mm$finf_obs; top <- o >= quantile(o, 0.75)
    data.frame(estimate = lab, fitted_to_these_homes = fitted, homes = nrow(mm), median_predicted = signif(median(pred), 3), median_measured = signif(median(o), 3), mean_bias = signif(mean(pred - o), 3), mean_absolute_error = signif(mean(abs(pred - o)), 3),
               rmse = signif(sqrt(mean((pred - o)^2)), 3), spearman = if (sd(pred) > 0) round(cor(pred, o, method = "spearman"), 2) else NA,
               pct_of_highest_quarter_identified = if (sd(pred) > 0) round(100 * mean(pred[top] >= quantile(pred, 0.75))) else NA) }
  loo <- function(f) sapply(seq_len(nrow(mm)), function(i) predict(lm(f, mm[-i, ]), mm[i, ]))               # each home predicted from a fit to all the others
  t5 <- rbind(met(rep(median(mm$finf_obs), nrow(mm)), "a constant (the median of the measured values)", "yes"),
              met(loo(finf_obs ~ NL), "normalized leakage only, straight-line fit", "yes (leave one out)"),
              met(mm$finf_pred, "A: equation with building-model air exchange"), met(mm$finf_co2, "B: equation with CO2-measured air exchange"),
              met(loo(finf_obs ~ aer_obs), "CO2-measured air exchange, straight-line fit", "yes (leave one out)"))
  cat("\n5. Three routes to particle infiltration in the same", nrow(mm), "homes, cold season (measured infiltration is the reference):\n"); print(t5, row.names = FALSE); write.csv(t5, file.path(odir, "error_sources.csv"), row.names = FALSE)
} else cat("\n5. Fewer than 20 homes have both CO2 air exchange and measured infiltration\n")

# What would the particle assumptions have to be? Each home's measured infiltration and air exchange are consistent with a
# range of penetration (P) and loss rate (k); holding one at the paper's value gives the other. The two cannot be separated.
imp <- function(z, a, lab) { k <- is.finite(z$finf_obs) & z$finf_obs >= 0.02 & is.finite(a) & a > 0; f <- z$finf_obs[k]; a <- a[k]; if (sum(k) < MIN_N) return(NULL); ke <- a * (P / f - 1); pe <- f * (a + K) / a
  data.frame(season = z$season[1], air_exchange_from = lab, homes = sum(k), implied_loss_rate_per_h_median = signif(median(ke), 3), implied_loss_rate_iqr = sprintf("%.2f to %.2f", quantile(ke, 0.25), quantile(ke, 0.75)),
             pct_homes_loss_rate_above_1_per_h = round(100 * mean(ke > 1)), implied_penetration_median = signif(median(pe), 3), implied_penetration_iqr = sprintf("%.2f to %.2f", quantile(pe, 0.25), quantile(pe, 0.75)),
             pct_homes_measured_above_what_P_allows = round(100 * mean(f > P))) }
t6 <- do.call(rbind, lapply(split(m, m$season), function(z) rbind(imp(z, z$aer_obs, "CO2 decay (measured)"), imp(z, z$aer_pred, "building model (predicted)"))))
if (!is.null(t6)) { cat("\n6. Particle loss rate (with penetration fixed at", P, ") or penetration (with loss rate fixed at", K, "per hour) needed to match the measurements. The paper assumes", K, "per hour and", P, ":\n")
  print(t6, row.names = FALSE); write.csv(t6, file.path(odir, "implied_particle_parameters.csv"), row.names = FALSE) }
cat("\nFiles in", odir, "\n"); options(op)
