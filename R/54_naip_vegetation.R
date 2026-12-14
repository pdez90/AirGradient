# 54_naip_vegetation.R
# Green cover right next to each United States home, from 60 cm aerial photographs.
#
# The 10 m land-cover map (script 42) sees patches of canopy but not single trees or gardens. The National
# Agriculture Imagery Program (NAIP) photographs the United States from aircraft every two to three years in summer,
# in four bands (red, green, blue, near-infrared) at 0.6 m or finer. Healthy leaves are bright in near-infrared and
# dark in red, so NDVI = (NIR - red) / (NIR + red) separates vegetation from roofs, paving and bare ground.
# For each home, from its most recent NAIP image:
#   veg_15m, veg_30m, veg_50m   share of the area within 15, 30 and 50 m with NDVI of NDVI_CUT or more
#   ndvi_30m                    mean NDVI within 30 m
# This is green cover (trees, shrubs and watered lawns together); it cannot tell a tree from a lawn. Within 15 m of
# a home most green pixels over or beside the roof are tree crowns, so veg_15m is the closest thing to shade.
#
# Source: Microsoft Planetary Computer, collection "naip" (no account). Scene lists are requested for quarter-degree
# squares. Each image is read in place; to keep the provider from seeing where a home is, the script always reads
# the whole 0.02-degree cell (about 2 km) that contains the home and cuts out the home's surroundings on this
# computer. That is about 15 MB per home.
# First run: leave MAX_HOMES at 60; then set it to Inf. Homes already done are kept.
# Inputs : ag_sites.csv, smoke_heat/home_day.csv.gz (32), census/ag_indoor_tract.csv (to pick US homes);
#          optional buildings/home_building.csv (40), landcover/home_landcover.csv (42), smoke_heat/evening_temps.csv.gz (46)
# Outputs: data/derived/naip/home_naip.csv (per home; stays on this computer)
#          data/derived/naip/{naip_summary.csv, naip_checks.csv, naip_models.csv}   (aggregates)
# Needs terra and jsonlite.

suppressPackageStartupMessages({ library(terra); library(jsonlite) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "naip"); sdir <- file.path(odir, "scenes"); for (p in c(odir, sdir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 220)
MAX_HOMES <- Inf       # set to Inf after a successful test run
NDVI_CUT <- 0.10; CELL <- 0.02; SQ <- 0.25; MIN_N <- 5
PC <- "https://planetarycomputer.microsoft.com/api"
Sys.setenv(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS = ".TIF,.tif", GDAL_HTTP_MAX_RETRY = "3", GDAL_HTTP_RETRY_DELAY = "2",
           GDAL_HTTP_TIMEOUT = "120", GDAL_HTTP_CONNECTTIMEOUT = "20", GDAL_HTTP_LOW_SPEED_TIME = "60", GDAL_HTTP_LOW_SPEED_LIMIT = "1000")

us <- read.csv(file.path(rdir, "census", "ag_indoor_tract.csv"), stringsAsFactors = FALSE)$location_id
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- s[s$location_id %in% us, ]; h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon); h <- h[is.finite(h$lat) & is.finite(h$lon), ]; h <- h[order(h$location_id), ]
if (is.finite(MAX_HOMES)) { set.seed(1); h <- h[sort(sample(nrow(h), min(MAX_HOMES, nrow(h)))), ] }
h$sq <- paste0(floor(h$lat / SQ) * SQ, "_", floor(h$lon / SQ) * SQ); cat(nrow(h), "United States homes in", length(unique(h$sq)), "quarter-degree squares\n")
curl <- function(args) suppressWarnings(system2("curl", args, stdout = TRUE, stderr = TRUE))
nz <- function(x, alt = NA) if (is.null(x) || length(x) == 0) alt else x

scenes <- function(sq) { f <- file.path(sdir, paste0(sq, ".csv")); if (file.exists(f)) return(read.csv(f, stringsAsFactors = FALSE))
  la <- as.numeric(sub("_.*", "", sq)); lo <- as.numeric(sub(".*_", "", sq))
  body <- sprintf('{"collections": ["naip"], "bbox": [%g, %g, %g, %g], "datetime": "2018-01-01T00:00:00Z/2026-12-31T00:00:00Z", "limit": 500}', lo, la, lo + SQ, la + SQ)
  bf <- tempfile(fileext = ".json"); writeLines(body, bf); rf <- tempfile(fileext = ".json")
  for (try in 1:5) { code <- curl(c("-sS", "--max-time", "120", "-X", "POST", "-H", shQuote("Content-Type: application/json"), "-d", paste0("@", shQuote(bf)), "-w", shQuote("%{http_code}"), "-o", shQuote(rf), shQuote(paste0(PC, "/stac/v1/search"))))
    if (identical(tail(code, 1), "200")) break; Sys.sleep(10 * try) }
  if (!identical(tail(code, 1), "200")) { unlink(c(bf, rf)); message("  scene search failed (HTTP ", tail(code, 1), ") for square ", sq, "; its homes are left for the next run"); return(NULL) }
  j <- fromJSON(rf, simplifyVector = FALSE); unlink(c(bf, rf))
  out <- do.call(rbind, lapply(j$features, function(ft) { hr <- ft$assets$image$href; if (is.null(hr)) return(NULL)
    data.frame(id = ft$id, date = substr(nz(ft$properties$datetime, ""), 1, 10), gsd = nz(ft$properties$gsd), w = ft$bbox[[1]], s = ft$bbox[[2]], e = ft$bbox[[3]], n = ft$bbox[[4]], href = hr, stringsAsFactors = FALSE) }))
  if (is.null(out)) out <- data.frame(id = character(0)) else out <- out[!duplicated(out$id), ]; write.csv(out, f, row.names = FALSE); out }

tok <- new.env(); tok$t <- NULL; tok$at <- as.POSIXct(0, origin = "1970-01-01")
token <- function() { if (is.null(tok$t) || difftime(Sys.time(), tok$at, units = "mins") > 25) { r <- curl(c("-sS", "--max-time", "60", shQuote(paste0(PC, "/sas/v1/token/naip")))); j <- tryCatch(fromJSON(paste(r, collapse = "")), error = function(e) NULL)
    if (is.null(j$token)) stop("could not get a read token from the Planetary Computer: ", paste(r, collapse = " ")); tok$t <- j$token; tok$at <- Sys.time() }; tok$t }
open_image <- function(href) { code <- "?"                                  # opening can fail when the service is busy or the read token has lapsed
  for (try in 1:4) { r <- tryCatch(terra::rast(paste0("/vsicurl/", href, "?", token(), "&try=", try)), error = function(e) NULL); if (!is.null(r)) { RUN$open_fail <- 0; return(r) }
    code <- tail(curl(c("-s", "-o", "/dev/null", "-r", "0-0", "--max-time", "60", "-w", shQuote("%{http_code}"), shQuote(paste0(href, "?", token())))), 1)
    if (code %in% c("401", "403")) tok$t <- NULL; Sys.sleep(if (code %in% c("409", "429", "500", "502", "503", "504", "000")) 30 * try else 3) }
  RUN$open_fail <- RUN$open_fail + 1
  if (RUN$open_fail >= 25) stop("25 images in a row could not be opened (last HTTP status ", code, "). The image service may be limiting requests: wait an hour and run the script again; finished homes are kept.")
  stop("image could not be opened (HTTP ", code, ")") }
RUN <- new.env(); RUN$open_fail <- 0
one <- function(sc, lat, lon) { r <- open_image(sc$href); if (terra::nlyr(r) < 4) return("image has no near-infrared band")
  cl <- terra::vect(cbind(c(floor(lon / CELL) * CELL - 0.002, (floor(lon / CELL) + 1) * CELL + 0.002)[c(1, 2, 2, 1)], c(floor(lat / CELL) * CELL - 0.002, (floor(lat / CELL) + 1) * CELL + 0.002)[c(1, 1, 2, 2)]), crs = "EPSG:4326")   # grid cell plus a 200 m margin
  e <- terra::intersect(terra::ext(terra::project(cl, terra::crs(r))), terra::ext(r)); if (is.null(e)) return("home outside the image")
  big <- terra::crop(r[[c(1, 4)]], e)                                                        # the whole 2 km cell is fetched: red and near-infrared
  p <- terra::crds(terra::project(terra::vect(cbind(lon, lat), crs = "EPSG:4326"), terra::crs(r)))
  e2 <- terra::ext(p[1] - 55, p[1] + 55, p[2] - 55, p[2] + 55); eb <- terra::ext(big)
  if (p[1] - 55 < terra::xmin(eb) || p[1] + 55 > terra::xmax(eb) || p[2] - 55 < terra::ymin(eb) || p[2] + 55 > terra::ymax(eb)) return("home at the edge of the image")
  w <- terra::crop(big, e2); v <- terra::values(w); cc <- terra::xyFromCell(w, seq_len(nrow(v))); dist <- sqrt((cc[, 1] - p[1])^2 + (cc[, 2] - p[2])^2)
  red <- v[, 1]; nir <- v[, 2]; ok <- is.finite(red) & is.finite(nir) & (red + nir) > 0; if (mean(ok[dist <= 50]) < 0.9) return("no data at the home")
  nd <- (nir - red) / (nir + red); f <- function(R) round(mean(nd[ok & dist <= R] >= NDVI_CUT), 3)
  data.frame(image_date = sc$date, pixel_m = round(terra::res(r)[1], 2), veg_15m = f(15), veg_30m = f(30), veg_50m = f(50), ndvi_30m = round(mean(nd[ok & dist <= 30]), 3),
             veg_30m_ndvi15 = round(mean(nd[ok & dist <= 30] >= 0.15), 3), veg_30m_ndvi25 = round(mean(nd[ok & dist <= 30] >= 0.25), 3)) }   # the same at stricter cut-offs: NAIP brightness is not calibrated

rf <- file.path(odir, "home_naip.csv")
if (file.exists(rf) && !"veg_30m_ndvi25" %in% names(read.csv(rf, nrows = 1))) invisible(file.rename(rf, file.path(odir, paste0("home_naip_old_", format(Sys.time(), "%H%M%S"), ".csv"))))   # results from earlier test versions used another cut-off
if (file.exists(rf)) { x0 <- read.csv(rf, stringsAsFactors = FALSE); nf <- sum(is.na(x0$veg_30m))         # homes without a usable image last time are tried again
  if (nf) { write.csv(x0[!is.na(x0$veg_30m), ], rf, row.names = FALSE); cat(nf, "homes without a usable image in earlier runs will be tried again\n") } }
done <- if (file.exists(rf)) read.csv(rf)$location_id else integer(0)
todo <- h[!h$location_id %in% done, ]; cat(length(done), "homes already done;", nrow(todo), "to do\n"); t0 <- Sys.time(); n_fail <- 0; skipped <- 0
for (i in seq_len(nrow(todo))) { sc <- scenes(todo$sq[i]); if (is.null(sc)) { skipped <- skipped + 1; next }; got <- NULL; why <- character(0)
  if (nrow(sc)) { sc <- sc[sc$w <= todo$lon[i] & sc$e >= todo$lon[i] & sc$s <= todo$lat[i] & sc$n >= todo$lat[i], ]; sc <- sc[order(sc$date, decreasing = TRUE), ]
    for (k in seq_len(min(nrow(sc), 4))) { r <- tryCatch(one(sc[k, ], todo$lat[i], todo$lon[i]), error = function(e) { if (RUN$open_fail >= 25) stop(e); conditionMessage(e) }); if (is.data.frame(r)) { got <- r; break } else why <- c(why, r) } }
  if (is.null(got)) { n_fail <- n_fail + 1; got <- data.frame(image_date = NA, pixel_m = NA, veg_15m = NA, veg_30m = NA, veg_50m = NA, ndvi_30m = NA, veg_30m_ndvi15 = NA, veg_30m_ndvi25 = NA)
    if (n_fail <= 5 || n_fail %% 50 == 0) message("  home ", i, ": no usable image (", if (length(why)) paste(unique(sub("/vsicurl/[^ ]*", "", substr(why, 1, 160))), collapse = "; ") else "none listed", ")")
    if (n_fail >= 5 && i == n_fail) stop("The first five homes all failed; see the messages above.") }
  write.table(cbind(location_id = todo$location_id[i], got), rf, sep = ",", append = file.exists(rf), col.names = !file.exists(rf), row.names = FALSE, qmethod = "double")
  if (i == 1 || i %% 25 == 0 || i == nrow(todo)) { el <- as.numeric(difftime(Sys.time(), t0, units = "secs")); cat(sprintf("  %d of %d homes, %.0f s per home, about %.1f h left\n", i, nrow(todo), el / i, el / i * (nrow(todo) - i) / 3600)) } }
if (skipped > 0) cat(skipped, "homes were skipped because the scene search failed; run the script again to do them\n")

# ---- summary, checks and models --------------------------------------------------------------------------------------
x <- read.csv(rf, stringsAsFactors = FALSE); x <- x[!is.na(x$veg_30m), ]; md <- function(v) if (sum(is.finite(v)) >= MIN_N) signif(median(v, na.rm = TRUE), 4) else NA
t1 <- data.frame(homes_asked = nrow(h), homes_with_image = nrow(x), median_image_year = md(as.integer(substr(x$image_date, 1, 4))), median_pixel_m = md(x$pixel_m), veg_15m = md(x$veg_15m), veg_30m = md(x$veg_30m), veg_50m = md(x$veg_50m),
                 pct_homes_no_green_within_15m = round(100 * mean(x$veg_15m < 0.05)), pct_homes_half_green_within_15m = round(100 * mean(x$veg_15m >= 0.5)))
cat("\n1. Green cover next to homes (share of area with NDVI of", NDVI_CUT, "or more):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "naip_summary.csv"), row.names = FALSE)
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE); d <- d[d$location_id %in% x$location_id, ]; mo <- as.integer(format(as.Date(d$date), "%m")); d <- d[mo %in% 5:9, ]
slope <- function(y, z, n = 30) { ok <- is.finite(y) & is.finite(z); if (sum(ok) < n || var(z[ok]) == 0) return(NA_real_); cov(y[ok], z[ok]) / var(z[ok]) }
out <- do.call(rbind, lapply(split(d, d$location_id), function(z) { if (nrow(z) < 60) return(NULL); hot <- is.finite(z$out_temp) & z$out_temp > unname(quantile(z$out_temp, 0.90, na.rm = TRUE))
  data.frame(location_id = z$location_id[1], out_temp_warm = mean(z$out_temp, na.rm = TRUE), in_mean_warm = mean(z$in_mean, na.rm = TRUE), t_slope = slope(z$in_mean, z$out_temp), night_slope = slope(z$in_night, z$out_temp),
             h26_hot = if (sum(hot) >= 5) mean(z$h26[hot], na.rm = TRUE) else NA_real_, pm_slope = slope(z$in_pm, z$out_ref)) }))
OUT <- c(in_mean_warm = "mean indoor temperature, warm season (C)", t_slope = "indoor C per outdoor C (daily mean)", night_slope = "indoor night C per outdoor C", h26_hot = "hours at 26 C or more on the hottest 10% of days", pm_slope = "indoor PM2.5 per unit outdoor PM2.5")
ef <- file.path(rdir, "smoke_heat", "evening_temps.csv.gz")
if (file.exists(ef) && !is.null(out)) { e <- read.csv(ef); e <- e[e$tout_e - e$tout_m >= 2 & e$location_id %in% x$location_id, ]; if (nrow(e)) { out <- merge(out, aggregate(cbind(dawn_excess = tin_m - tout_m) ~ location_id, e, mean), by = "location_id", all.x = TRUE); OUT <- c(OUT, dawn_excess = "indoor minus outdoor temperature at dawn (C)") } }
m <- if (is.null(out)) x[0, ] else merge(x, out, by = "location_id")
bf <- file.path(rdir, "buildings", "home_building.csv"); lf <- file.path(rdir, "landcover", "home_landcover.csv")
if (file.exists(bf)) { b <- read.csv(bf, stringsAsFactors = FALSE); b <- b[!is.na(b$own_dist_m), ]; b$large <- as.numeric(b$area_m2 >= 1000); b$att <- as.numeric(as.logical(b$attached)); m <- merge(m, b[, c("location_id", "large", "att")], by = "location_id", all.x = TRUE) } else m$large <- m$att <- NA
if (file.exists(lf)) { l <- read.csv(lf)[, c("location_id", "tree_100m", "tree_250m", "built_250m")]; m <- merge(m, l, by = "location_id", all.x = TRUE); xx <- merge(x, l, by = "location_id")
  if (nrow(xx) >= 20) { chk <- data.frame(compared_with = c("tree cover within 100 m (10 m map)", "tree cover within 250 m (10 m map)", "built-up land within 250 m (10 m map)"), homes = nrow(xx),
      spearman_with_veg_15m = round(c(cor(xx$veg_15m, xx$tree_100m, method = "spearman", use = "complete.obs"), cor(xx$veg_15m, xx$tree_250m, method = "spearman", use = "complete.obs"), cor(xx$veg_15m, xx$built_250m, method = "spearman", use = "complete.obs")), 2),
      spearman_with_veg_50m = round(c(cor(xx$veg_50m, xx$tree_100m, method = "spearman", use = "complete.obs"), cor(xx$veg_50m, xx$tree_250m, method = "spearman", use = "complete.obs"), cor(xx$veg_50m, xx$built_250m, method = "spearman", use = "complete.obs")), 2))
    cat("\n2. Check against the 10 m land-cover map (should agree in sign, not perfectly):\n"); print(chk, row.names = FALSE); write.csv(chk, file.path(odir, "naip_checks.csv"), row.names = FALSE)
    cut <- data.frame(measure = c("NDVI 0.10 or more (used)", "NDVI 0.15 or more", "NDVI 0.25 or more", "mean NDVI"), median_within_30m = c(md(xx$veg_30m), md(xx$veg_30m_ndvi15), md(xx$veg_30m_ndvi25), md(xx$ndvi_30m)), median_tree_cover_100m_map = md(xx$tree_100m),
      spearman_with_tree_100m = round(sapply(c("veg_30m", "veg_30m_ndvi15", "veg_30m_ndvi25", "ndvi_30m"), function(v) cor(xx[[v]], xx$tree_100m, method = "spearman", use = "complete.obs")), 2))
    cat("\n2b. Which NDVI cut-off matches the land-cover map best (grass counts as green here but not as tree, so green cover should be somewhat higher):\n"); print(cut, row.names = FALSE); write.csv(cut, file.path(odir, "naip_cutoffs.csv"), row.names = FALSE) } } else m$tree_250m <- NA
cat("\n", nrow(m), "homes with an image and warm-season outcomes\n")
t3 <- do.call(rbind, lapply(c("veg_15m", "veg_30m", "veg_50m"), function(xv) do.call(rbind, lapply(names(OUT), function(o) { z <- m[complete.cases(m[, c(xv, o, "out_temp_warm")]), ]; if (nrow(z) < 30) return(NULL)
  lo <- quantile(z[[o]], c(0.01, 0.99)); z$y <- pmin(pmax(z[[o]], lo[1]), lo[2]); z$x <- z[[xv]] * 10; ci <- function(f) sprintf("%.3g (%.3g to %.3g)", f[1], f[1] - 1.96 * f[2], f[1] + 1.96 * f[2])
  f1 <- summary(lm(y ~ x + out_temp_warm, z))$coefficients[2, ]; z2 <- z[complete.cases(z[, c("large", "att", "tree_250m")]), ]
  f2 <- if (nrow(z2) >= 30) summary(lm(y ~ x + out_temp_warm + large + att + tree_250m, z2))$coefficients[2, ] else rep(NA, 4)
  data.frame(green_cover = sub("veg_", "within ", xv), per = "10 percentage points", outcome = OUT[[o]], homes = nrow(z), outdoor_temperature_only = ci(f1), p = signif(f1[4], 2), homes_adjusted = nrow(z2),
             also_building_type_and_neighbourhood_trees = if (is.na(f2[1])) NA else ci(f2), p_adjusted = signif(f2[4], 2)) }))))
if (is.null(t3)) cat("\n3. Too few homes for models (fewer than 30)\n") else { cat("\n3. Indoor outcomes per 10 points more green cover next to the home:\n"); print(t3[, -2], row.names = FALSE); write.csv(t3, file.path(odir, "naip_models.csv"), row.names = FALSE) }
cat("\nFiles in", odir, "\n"); options(op)
