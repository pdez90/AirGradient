# 42_tree_cover.R
# Tree cover and green space around each home, and whether they predict indoor heat and PM2.5 entry.
#
# Source: ESA WorldCover 2021 v200, a 10 m global land-cover map (CC BY 4.0; doi 10.5281/zenodo.7254221), the same
# product on both continents. It is published as 3 x 3 degree tiles. Like script 40, this script works out on this
# computer which tiles contain homes and downloads those whole tiles, so the provider only learns which 3-degree
# squares (roughly 300 km across) were downloaded, never where a home is. Each tile is deleted once its homes are done.
#
# Per home: share of land within 100, 250 and 500 m that is tree cover (class 10), any vegetation (trees, shrubs,
# grass, crops, wetland: 10, 20, 30, 40, 90), built-up (50) and water (80). A 10 m map sees canopy patches, not
# single street trees, so small gardens are under-counted.
#
# Outcomes per home are computed exactly as in script 41 (warm season only), plus
#   day_night_drop  indoor day maximum minus night mean on the home's hottest 10% of days (C): how much a home
#                   cools off at night when it is hot
#
# Needs the terra package: install.packages("terra")
# First run: set MAX_HOMES to 25 to check the download works, then back to Inf (about 150 tiles, roughly 50 MB each).
# Inputs : ag_sites.csv, smoke_heat/home_day.csv.gz (32), buildings/home_building.csv (40, optional)
# Outputs: data/derived/landcover/home_landcover.csv (per home, stays on this computer; no coordinates in it)
#          data/derived/landcover/{landcover_by_region.csv, tree_thirds.csv, landcover_correlations.csv,
#          landcover_models.csv, landcover_models_adjusted.csv, region_gap_adjusted.csv}   (aggregates only)

if (!requireNamespace("terra", quietly = TRUE)) stop('This script needs the terra package. Run install.packages("terra") in R, then run it again.')
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "landcover")
op <- options(width = 220)
REG <- c("North America", "Europe"); MIN_N <- 5
MAX_HOMES <- Inf       # 25 for a quick test
BASE <- "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map"
RADII <- c(100, 250, 500)
cdir <- file.path(odir, if (is.finite(MAX_HOMES)) "per_tile_test" else "per_tile_all")   # a test run never counts as a finished tile
dir.create(cdir, recursive = TRUE, showWarnings = FALSE)

# ---- homes and their tiles ---------------------------------------------------------------------------------------
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)
d <- d[d$rgroup %in% REG, ]
h <- unique(d[, c("location_id", "rgroup")])
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- merge(h, s, by = "location_id"); h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon); h <- h[is.finite(h$lat) & is.finite(h$lon), ]
if (is.finite(MAX_HOMES)) { set.seed(1); h <- h[sort(sample(nrow(h), min(MAX_HOMES, nrow(h)))), ] }
tile_name <- function(lat, lon) { la <- floor(lat / 3) * 3; lo <- floor(lon / 3) * 3       # tiles are named by their south-west corner
  sprintf("%s%02d%s%03d", ifelse(la < 0, "S", "N"), abs(la), ifelse(lo < 0, "W", "E"), abs(lo)) }
h$tile <- tile_name(h$lat, h$lon)
tiles <- names(sort(table(h$tile), decreasing = TRUE))
cat(nrow(h), "homes in", length(tiles), "tiles\n")

shares <- function(r, lat, lon) {                    # land-cover shares around one home
  padla <- (max(RADII) + 30) / 111320; padlo <- padla / max(cos(lat * pi / 180), 0.2)
  e <- terra::ext(lon - padlo, lon + padlo, lat - padla, lat + padla)
  w <- tryCatch(terra::crop(r, e), error = function(e) NULL); if (is.null(w)) return(NULL)
  v <- terra::values(w)[, 1]; xy <- terra::xyFromCell(w, seq_along(v))
  dist <- sqrt(((xy[, 1] - lon) * 111320 * cos(lat * pi / 180))^2 + ((xy[, 2] - lat) * 111320)^2)
  o <- list()
  for (R in RADII) { k <- dist <= R & !is.na(v) & v > 0; n <- sum(k); if (n == 0) return(NULL); land <- sum(k & v != 80)
    o[[paste0("tree_", R, "m")]] <- if (land > 0) round(sum(k & v == 10) / land, 3) else NA
    o[[paste0("green_", R, "m")]] <- if (land > 0) round(sum(k & v %in% c(10, 20, 30, 40, 90)) / land, 3) else NA
    o[[paste0("built_", R, "m")]] <- if (land > 0) round(sum(k & v == 50) / land, 3) else NA
    o[[paste0("water_", R, "m")]] <- round(sum(k & v == 80) / n, 3) }
  as.data.frame(o) }

fails <- 0; done <- 0
for (t in tiles) {
  cf <- file.path(cdir, paste0(t, ".csv")); if (file.exists(cf)) next                       # finished in an earlier run
  tf <- file.path(odir, paste0("tile_", t, ".tif")); url <- sprintf("%s/ESA_WorldCover_10m_2021_v200_%s_Map.tif", BASE, t)
  code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "3600", "-w", shQuote("%{http_code}"), "-o", shQuote(tf), shQuote(url)), stdout = TRUE, stderr = TRUE))
  if (!identical(tail(code, 1), "200")) { unlink(tf); fails <- fails + 1; message("  tile ", t, ": download failed (HTTP ", tail(code, 1), ")")
    if (done == 0 && fails >= 3) stop("The first three tiles all failed, so the address is probably wrong or blocked. Example address tried:\n  ", url,
                                      "\nCheck the current address at https://esa-worldcover.org/en/data-access and change BASE at the top of this script.")
    next }
  cat(sprintf("  tile %s: %d homes, %.0f MB\n", t, sum(h$tile == t), file.size(tf) / 1e6))
  r <- terra::rast(tf); hh <- h[h$tile == t, ]
  res <- do.call(rbind, lapply(seq_len(nrow(hh)), function(i) { x <- shares(r, hh$lat[i], hh$lon[i]); if (is.null(x)) NULL else cbind(location_id = hh$location_id[i], x) }))
  if (is.null(res)) res <- data.frame(location_id = integer(0))
  write.csv(res, cf, row.names = FALSE); rm(r); unlink(tf); done <- done + 1
}
lc <- do.call(rbind, lapply(list.files(cdir, "\\.csv$", full.names = TRUE), function(f) { x <- read.csv(f); if (nrow(x)) x else NULL }))
if (is.null(lc)) stop("no land cover was extracted")
lc <- merge(h[, c("location_id", "rgroup")], lc, by = "location_id")       # homes within 500 m of a tile edge use that tile only
write.csv(lc, file.path(odir, "home_landcover.csv"), row.names = FALSE)
cat("\nLand cover found for", nrow(lc), "of", nrow(h), "homes\n")

md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA
LCV <- setdiff(names(lc), c("location_id", "rgroup"))
t0 <- do.call(rbind, lapply(REG, function(r) { w <- lc[lc$rgroup == r, ]
  data.frame(region = r, homes = nrow(w), as.list(sapply(LCV, function(v) md(w[[v]]))), pct_homes_no_trees_100m = round(100 * mean(w$tree_100m == 0, na.rm = TRUE)),
             pct_homes_tree_100m_over_25pct = round(100 * mean(w$tree_100m > 0.25, na.rm = TRUE))) }))
cat("\n0. Land cover around homes (median share of land):\n"); print(t0, row.names = FALSE)

# ---- per-home outcomes, as in script 41 ---------------------------------------------------------------------------
d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
slope <- function(y, x, n = 30) { ok <- is.finite(y) & is.finite(x); if (sum(ok) < n || var(x[ok]) == 0) return(NA_real_); cov(y[ok], x[ok]) / var(x[ok]) }
out <- do.call(rbind, lapply(split(d, d$location_id), function(z) {
  if (nrow(z) < 60) return(NULL)
  usual <- median(z$out_ref, na.rm = TRUE)
  el <- is.finite(z$out_ref) & is.finite(z$in_pm) & z$out_ref >= usual + 5 & z$out_ref > 0
  hot <- is.finite(z$out_temp) & z$out_temp > unname(quantile(z$out_temp, 0.90, na.rm = TRUE))
  data.frame(location_id = z$location_id[1], out_temp_warm = mean(z$out_temp, na.rm = TRUE),
             pm_slope = slope(z$in_pm, z$out_ref),
             io_elevated = if (sum(el) >= 5) median(z$in_pm[el] / z$out_ref[el]) else NA_real_,
             t_slope = slope(z$in_mean, z$out_temp), night_slope = slope(z$in_night, z$out_temp),
             hot_night = if (sum(hot) >= 5) mean(z$in_night[hot], na.rm = TRUE) - mean(z$in_night[!hot], na.rm = TRUE) else NA_real_,
             h26_hot = if (sum(hot) >= 5) mean(z$h26[hot], na.rm = TRUE) else NA_real_,
             day_night_drop = if (sum(hot) >= 5) mean(z$in_max[hot] - z$in_night[hot], na.rm = TRUE) else NA_real_)
}))
OUT <- c(pm_slope = "indoor PM2.5 per unit outdoor PM2.5", io_elevated = "indoor/outdoor PM2.5 ratio on elevated days",
         t_slope = "indoor C per outdoor C (daily mean)", night_slope = "indoor night C per outdoor C",
         hot_night = "night temperature, hottest 10% of days minus other days (C)", h26_hot = "hours at 26 C or more on the hottest 10% of days",
         day_night_drop = "indoor day maximum minus night mean on the hottest 10% of days (C)")
m <- merge(out, lc, by = "location_id")
bf <- file.path(rdir, "buildings", "home_building.csv")
if (file.exists(bf)) { b <- read.csv(bf, stringsAsFactors = FALSE); b <- b[!is.na(b$own_dist_m), c("location_id", "height_m", "median_height_100m", "built_share_100m", "area_m2", "attached")]
  m <- merge(m, b, by = "location_id", all.x = TRUE); m$taller_surroundings <- m$median_height_100m - m$height_m
  m$large <- as.numeric(m$area_m2 >= 1000); m$att <- as.numeric(as.logical(m$attached)) } else m$median_height_100m <- m$taller_surroundings <- m$large <- m$att <- m$built_share_100m <- NA
cat("\n", nrow(m), "homes with warm-season outcomes and land cover\n"); print(table(m$rgroup))
PRED <- c(tree_100m = "tree cover within 100 m", tree_250m = "tree cover within 250 m", tree_500m = "tree cover within 500 m", green_250m = "any vegetation within 250 m",
          built_250m = "built-up land within 250 m", median_height_100m = "median height of buildings within 100 m (m)", taller_surroundings = "surrounding buildings taller than own, by (m)")

# ---- 1. thirds of tree cover within 250 m (same cut points in both regions) --------------------------------------
cuts <- unique(quantile(m$tree_250m, c(1, 2) / 3, na.rm = TRUE))
m$tree3 <- cut(m$tree_250m, c(-Inf, cuts, Inf), labels = if (length(cuts) == 2) paste(c("1 least: up to", "2 middle: up to", "3 most: over"), round(100 * c(cuts, cuts[2])), "% trees") else NULL)
t1 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(levels(m$tree3), function(k) { w <- m[m$rgroup == r & !is.na(m$tree3) & m$tree3 == k, ]
  data.frame(region = r, tree_cover_250m = k, homes = nrow(w), median_outdoor_temp_c = md(w$out_temp_warm), as.list(sapply(names(OUT), function(o) md(w[[o]])))) }))))
cat("\n1. Outcomes by tree cover within 250 m (medians):\n"); print(t1, row.names = FALSE)

# ---- 2. rank correlations, by region ------------------------------------------------------------------------------
t2 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(names(PRED), function(x) do.call(rbind, lapply(names(OUT), function(o) {
  w <- m[m$rgroup == r & is.finite(m[[x]]) & is.finite(m[[o]]), ]; if (nrow(w) < 20 || sd(w[[x]]) == 0) return(NULL)
  ct <- suppressWarnings(cor.test(w[[x]], w[[o]], method = "spearman"))
  data.frame(region = r, measure = PRED[[x]], outcome = OUT[[o]], homes = nrow(w), spearman = round(unname(ct$estimate), 2), p = signif(ct$p.value, 2)) }))))))
if (is.null(t2)) cat("\n2. Too few homes for correlations (fewer than 20 per region)\n") else { t2$p_fdr <- signif(p.adjust(t2$p, "BH"), 2)
  cat("\n2. Rank correlations with p below 0.05 after correction for the number of tests (", nrow(t2), "tests):\n"); print(t2[t2$p_fdr < 0.05, ], row.names = FALSE) }

# ---- 3. models per 10 percentage points of cover (or per m), adjusted for the home's mean outdoor temperature -----
t3 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(names(PRED), function(x) do.call(rbind, lapply(names(OUT), function(o) {
  w <- m[m$rgroup == r & is.finite(m[[x]]) & is.finite(m[[o]]) & is.finite(m$out_temp_warm), ]; if (nrow(w) < 20 || sd(w[[x]]) == 0) return(NULL)
  lo <- quantile(w[[o]], c(0.01, 0.99)); w$y <- pmin(pmax(w[[o]], lo[1]), lo[2]); pct <- !grepl("height|taller", x); w$x <- if (pct) w[[x]] * 10 else w[[x]]
  f <- summary(lm(y ~ x + out_temp_warm, w))$coefficients[2, ]
  data.frame(region = r, measure = PRED[[x]], per = if (pct) "10 percentage points" else "1 m", outcome = OUT[[o]], homes = nrow(w),
             estimate = signif(f[1], 3), lo95 = signif(f[1] - 1.96 * f[2], 3), hi95 = signif(f[1] + 1.96 * f[2], 3), p = signif(f[4], 2)) }))))))
if (is.null(t3)) cat("\n3. Too few homes for models\n") else {
  cat("\n3. Models: tree cover within 250 m (all models are in landcover_models.csv):\n"); print(t3[t3$measure == PRED[["tree_250m"]], ], row.names = FALSE)
  cat("\n   Models: surrounding building height and night cooling:\n"); print(t3[grepl("height|taller", t3$measure) & grepl("night|drop", t3$outcome), ], row.names = FALSE) }

# ---- 3b. tree cover again, also adjusted for the building ---------------------------------------------------------
# Leafy areas have far fewer large buildings, so tree cover partly stands for building type. Here each tree-cover model
# is fitted twice on the same homes (those whose own building was found in script 40): adjusted for outdoor temperature
# only, and also for building type (large building of 1,000 m2 or more; attached) and the built share within 100 m.
ADJB <- c("large", "att", "built_share_100m")
t3b <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(c("tree_100m", "tree_250m", "tree_500m"), function(x) do.call(rbind, lapply(names(OUT), function(o) {
  w <- m[m$rgroup == r, ]; w <- w[complete.cases(w[, c(x, o, "out_temp_warm", ADJB)]), ]; if (nrow(w) < 30 || sd(w[[x]]) == 0) return(NULL)
  lo <- quantile(w[[o]], c(0.01, 0.99)); w$y <- pmin(pmax(w[[o]], lo[1]), lo[2]); w$x <- w[[x]] * 10
  f1 <- summary(lm(y ~ x + out_temp_warm, w))$coefficients[2, ]; f2 <- summary(lm(reformulate(c("x", "out_temp_warm", ADJB), "y"), w))$coefficients[2, ]
  ci <- function(f) sprintf("%.3g (%.3g to %.3g)", f[1], f[1] - 1.96 * f[2], f[1] + 1.96 * f[2])
  data.frame(region = r, measure = PRED[[x]], per = "10 percentage points", outcome = OUT[[o]], homes = nrow(w), temperature_only = ci(f1), p = signif(f1[4], 2),
             also_building_type_and_density = ci(f2), p_adjusted = signif(f2[4], 2), estimate_adjusted = signif(f2[1], 3), lo95_adjusted = signif(f2[1] - 1.96 * f2[2], 3), hi95_adjusted = signif(f2[1] + 1.96 * f2[2], 3)) }))))))
if (is.null(t3b)) cat("\n3b. Too few homes with both land cover and a building footprint\n") else {
  cat("\n3b. Tree cover within 250 m, adjusted for temperature only and also for building type and density (same homes):\n")
  print(t3b[t3b$measure == PRED[["tree_250m"]], 1:9][, -c(2, 3)], row.names = FALSE); write.csv(t3b, file.path(odir, "landcover_models_adjusted.csv"), row.names = FALSE) }

# ---- 4. does greenness account for the Europe - North America difference? -----------------------------------------
ADJ <- c("tree_250m", "green_250m", "built_250m")
t4 <- do.call(rbind, lapply(names(OUT), function(o) { w <- m[complete.cases(m[, c(o, ADJ)]), ]; if (length(table(w$rgroup)) < 2 || min(table(w$rgroup)) < 20) return(NULL)
  lo <- quantile(w[[o]], c(0.01, 0.99)); w$y <- pmin(pmax(w[[o]], lo[1]), lo[2]); w$eu <- as.numeric(w$rgroup == "Europe")
  a <- summary(lm(y ~ eu, w))$coefficients[2, ]; f <- summary(lm(reformulate(c("eu", ADJ), "y"), w)); g <- f$coefficients[2, ]
  data.frame(outcome = OUT[[o]], homes_north_america = sum(w$eu == 0), homes_europe = sum(w$eu == 1), europe_minus_na = signif(a[1], 3), se = signif(a[2], 2),
             adjusted_for_land_cover = signif(g[1], 3), se_adjusted = signif(g[2], 2), pct_of_gap_accounted = round(100 * (1 - g[1] / a[1]), 0)) }))
if (is.null(t4)) cat("\n4. Too few homes to compare regions\n") else { cat("\n4. Regional difference before and after adjusting for land cover (", paste(ADJ, collapse = ", "), "):\n"); print(t4, row.names = FALSE) }

write.csv(t0, file.path(odir, "landcover_by_region.csv"), row.names = FALSE)
write.csv(t1, file.path(odir, "tree_thirds.csv"), row.names = FALSE)
if (!is.null(t2)) write.csv(t2, file.path(odir, "landcover_correlations.csv"), row.names = FALSE)
if (!is.null(t3)) write.csv(t3, file.path(odir, "landcover_models.csv"), row.names = FALSE)
if (!is.null(t4)) write.csv(t4, file.path(odir, "region_gap_adjusted.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
