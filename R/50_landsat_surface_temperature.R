# 50_landsat_surface_temperature.R
# How hot is the ground around each home in summer, and do homes in hotter spots get hotter indoors?
#
# Source: Landsat 8 and 9 Collection 2 Level-2 surface temperature (USGS), read from Microsoft's Planetary Computer,
# which needs no account. The thermal band is measured at 100 m and delivered on a 30 m grid.
# For each home, up to N_SCENES clear summer daytime scenes (June-August, 2022-2025, lowest cloud cover first) give
#   lst_100m_c       surface temperature within 100 m of the home (C)
#   anomaly_100m_c   that minus the median surface temperature 1-2 km away in the same scene: is the home in a
#                    hot or a cool spot of its neighbourhood? (comparable across scenes and climates)
#   anomaly_500m_c   the same for the area within 500 m
# and the median over scenes is kept. Surface temperature is the temperature of roofs, roads and tree tops in the
# late morning (about 10:30 local time), not air temperature.
#
# What the provider can see: scene lists are requested for whole 1-degree squares. Each image is then read in place,
# and only the internal blocks around the home are fetched (blocks are several km across), so the provider could tell
# which block of roughly 8-15 km a request was for, but not the home. Nothing in the request names a home.
#
# First run: leave MAX_HOMES at 25 to check that it works and how long a home takes; then set it to Inf.
# The script can be stopped and restarted; homes already done are kept.
# Inputs : ag_sites.csv, smoke_heat/home_day.csv.gz (32); optional: buildings/home_building.csv (40),
#          landcover/home_landcover.csv (42), smoke_heat/evening_temps.csv.gz (46)
# Outputs: data/derived/landsat/scenes/<cell>.csv        scene lists per 1-degree square (public information)
#          data/derived/landsat/home_scene_lst.csv       per home and scene (stays on this computer)
#          data/derived/landsat/home_lst.csv             per home (stays on this computer; no coordinates)
#          data/derived/landsat/{lst_by_region.csv, lst_checks.csv, lst_models.csv}   (aggregates)
# Needs terra and jsonlite.

suppressPackageStartupMessages({ library(terra); library(jsonlite) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "landsat"); sdir <- file.path(odir, "scenes"); for (p in c(odir, sdir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 220)
MAX_HOMES <- Inf       # set to Inf after a successful test run
N_SCENES  <- 3         # clear scenes wanted per home
RETRY_FAILED <- TRUE  # homes with no usable scene in an earlier run are tried again
MAX_TRIES <- 12        # scenes tried per home before giving up
YEARS <- 2022:2025; MONTHS <- 6:8; MAX_CLOUD <- 20
PC <- "https://planetarycomputer.microsoft.com/api"
REG <- c("North America", "Europe"); MIN_N <- 5
Sys.setenv(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS = ".TIF,.tif", GDAL_HTTP_MAX_RETRY = "3", GDAL_HTTP_RETRY_DELAY = "2",
           GDAL_HTTP_TIMEOUT = "60", GDAL_HTTP_CONNECTTIMEOUT = "20", GDAL_HTTP_LOW_SPEED_TIME = "30", GDAL_HTTP_LOW_SPEED_LIMIT = "1000")     # give up on a stalled read

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE); d <- d[d$rgroup %in% REG, ]
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- merge(unique(d[, c("location_id", "rgroup")]), s, by = "location_id"); h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon); h <- h[is.finite(h$lat) & is.finite(h$lon) & h$lat > 0, ]
h <- h[order(h$location_id), ]
if (is.finite(MAX_HOMES)) { set.seed(1); h <- h[sort(sample(nrow(h), min(MAX_HOMES, nrow(h)))), ] }
h$cell <- paste0(floor(h$lat), "_", floor(h$lon)); cat(nrow(h), "homes in", length(unique(h$cell)), "one-degree squares\n")
curl <- function(args) suppressWarnings(system2("curl", args, stdout = TRUE, stderr = TRUE))

# ---- 1. scene lists per 1-degree square --------------------------------------------------------------------------
nz <- function(x, alt = NA) if (is.null(x) || length(x) == 0) alt else x
scenes <- function(cell) { f <- file.path(sdir, paste0(cell, ".csv")); if (file.exists(f)) return(read.csv(f, stringsAsFactors = FALSE))
  la <- as.numeric(sub("_.*", "", cell)); lo <- as.numeric(sub(".*_", "", cell)); out <- NULL
  for (y in YEARS) { body <- sprintf('{"collections": ["landsat-c2-l2"], "bbox": [%g, %g, %g, %g], "datetime": "%d-%02d-01T00:00:00Z/%d-%02d-01T00:00:00Z", "limit": 500, "query": {"eo:cloud_cover": {"lt": %g}, "platform": {"in": ["landsat-8", "landsat-9"]}}}',
                                     lo, la, lo + 1, la + 1, y, min(MONTHS), y, max(MONTHS) + 1, MAX_CLOUD)
    bf <- tempfile(fileext = ".json"); writeLines(body, bf); rf <- tempfile(fileext = ".json")
    for (try in 1:5) { code <- curl(c("-sS", "--max-time", "120", "-X", "POST", "-H", shQuote("Content-Type: application/json"), "-d", paste0("@", shQuote(bf)), "-w", shQuote("%{http_code}"), "-o", shQuote(rf), shQuote(paste0(PC, "/stac/v1/search"))))
      if (identical(tail(code, 1), "200")) break; Sys.sleep(10 * try) }                       # the service is sometimes busy (HTTP 503): wait and try again
    if (!identical(tail(code, 1), "200")) { unlink(c(bf, rf)); message("  scene search failed (HTTP ", tail(code, 1), ") for square ", cell, "; its homes are left for the next run"); return(NULL) }
    j <- fromJSON(rf, simplifyVector = FALSE); unlink(c(bf, rf))
    out <- rbind(out, do.call(rbind, lapply(j$features, function(ft) { p <- ft$properties; a <- ft$assets; if (is.null(a$lwir11$href) || is.null(a$qa_pixel$href)) return(NULL)
      data.frame(id = ft$id, date = substr(nz(p$datetime, ""), 1, 10), cloud = nz(p[["eo:cloud_cover"]]), sun = nz(p[["view:sun_elevation"]]), path = nz(p[["landsat:wrs_path"]]), row = nz(p[["landsat:wrs_row"]]),
                 w = ft$bbox[[1]], s = ft$bbox[[2]], e = ft$bbox[[3]], n = ft$bbox[[4]], lst = a$lwir11$href, qa = a$qa_pixel$href, stringsAsFactors = FALSE) }))) }
  if (is.null(out)) out <- data.frame(id = character(0)) else out <- out[!duplicated(out$id), ]; write.csv(out, f, row.names = FALSE); out }

# ---- 2. read a window of an image ---------------------------------------------------------------------------------
tok <- new.env(); tok$t <- NULL; tok$at <- as.POSIXct(0, origin = "1970-01-01")
token <- function() { if (is.null(tok$t) || difftime(Sys.time(), tok$at, units = "mins") > 25) {
    r <- curl(c("-sS", "--max-time", "60", shQuote(paste0(PC, "/sas/v1/token/landsat-c2-l2")))); j <- tryCatch(fromJSON(paste(r, collapse = "")), error = function(e) NULL)
    if (is.null(j$token)) stop("could not get a read token from the Planetary Computer: ", paste(r, collapse = " ")); tok$t <- j$token; tok$at <- Sys.time() }
  tok$t }
open_image <- function(href) { code <- "?"                                  # opening can fail when the service is busy or the read token has lapsed
  for (try in 1:4) { r <- tryCatch(terra::rast(paste0("/vsicurl/", href, "?", token(), "&try=", try)), error = function(e) NULL); if (!is.null(r)) { RUN$open_fail <- 0; return(r) }
    code <- tail(curl(c("-s", "-o", "/dev/null", "-r", "0-0", "--max-time", "60", "-w", shQuote("%{http_code}"), shQuote(paste0(href, "?", token())))), 1)
    if (code %in% c("401", "403")) tok$t <- NULL; Sys.sleep(if (code %in% c("409", "429", "500", "502", "503", "504", "000")) 30 * try else 3) }
  RUN$open_fail <- RUN$open_fail + 1
  if (RUN$open_fail >= 25) stop("25 images in a row could not be opened (last HTTP status ", code, "). The image service may be limiting requests: wait an hour and run the script again; finished homes are kept.")
  stop("image could not be opened (HTTP ", code, ")") }
RUN <- new.env(); RUN$open_fail <- 0
window <- function(href, lat, lon, half = 2100) { r <- open_image(href); p <- terra::project(terra::vect(cbind(lon, lat), crs = "EPSG:4326"), terra::crs(r)); xy <- terra::crds(p)
  e <- terra::ext(xy[1] - half, xy[1] + half, xy[2] - half, xy[2] + half); er <- terra::ext(r)
  if (xy[1] - half < terra::xmin(er) || xy[1] + half > terra::xmax(er) || xy[2] - half < terra::ymin(er) || xy[2] + half > terra::ymax(er)) return(NULL)      # too close to the edge of the image
  w <- terra::crop(r, e); v <- terra::values(w)[, 1]; cc <- terra::xyFromCell(w, seq_along(v)); list(v = v, dist = sqrt((cc[, 1] - xy[1])^2 + (cc[, 2] - xy[2])^2)) }
one <- function(sc, lat, lon) { rd <- function() tryCatch(window(sc$lst, lat, lon), error = function(e) structure(list(), msg = conditionMessage(e)))
  a <- rd(); if (RUN$open_fail >= 25) stop(attr(a, "msg")); if (is.null(a)) return("home at the edge of the image"); if (!length(a)) return(attr(a, "msg"))
  b <- tryCatch(window(sc$qa, lat, lon), error = function(e) NULL); if (is.null(b) || length(b$v) != length(a$v)) return("no quality band")
  ok <- !is.na(a$v) & a$v > 0 & !is.na(b$v) & bitwAnd(as.integer(b$v), 62L) == 0L          # not fill, cloud, cloud shadow, cirrus or snow
  k <- a$v * 0.00341802 + 149.0 - 273.15
  near <- a$dist <= 100; mid <- a$dist <= 500; ring <- a$dist >= 1000 & a$dist <= 2000
  if (mean(ok[near]) < 0.5 || mean(ok[mid]) < 0.5 || mean(ok[ring]) < 0.5) return("cloud or no data at the home")
  data.frame(scene = sc$id, date = sc$date, cloud = sc$cloud, lst_100m_c = round(mean(k[near & ok]), 2), lst_500m_c = round(mean(k[mid & ok]), 2), ring_c = round(median(k[ring & ok]), 2)) }

rf <- file.path(odir, "home_scene_lst.csv")
ff <- file.path(odir, "home_fail_reasons.csv")
if (RETRY_FAILED && file.exists(rf)) { x0 <- read.csv(rf, stringsAsFactors = FALSE); nf <- length(unique(x0$location_id[is.na(x0$scene)]))
  if (nf) { write.csv(x0[!is.na(x0$scene), ], rf, row.names = FALSE); cat(nf, "homes without a usable scene in earlier runs will be tried again\n") } }
done <- if (file.exists(rf)) unique(read.csv(rf)$location_id) else integer(0)
todo <- h[!h$location_id %in% done, ]; cat(length(done), "homes already done;", nrow(todo), "to do\n")
t0 <- Sys.time(); n_fail <- 0; skipped <- 0
for (i in seq_len(nrow(todo))) {
  sc <- scenes(todo$cell[i]); got <- NULL; why <- character(0)
  if (is.null(sc)) { skipped <- skipped + 1; next }
  if (nrow(sc)) { sc <- sc[sc$w <= todo$lon[i] & sc$e >= todo$lon[i] & sc$s <= todo$lat[i] & sc$n >= todo$lat[i] & (is.na(sc$sun) | sc$sun > 20), ]; sc <- sc[order(sc$cloud), ]
    for (k in seq_len(min(nrow(sc), MAX_TRIES))) { r <- one(sc[k, ], todo$lat[i], todo$lon[i]); if (is.data.frame(r)) got <- rbind(got, r) else why <- c(why, nz(r, "error")); if (!is.null(got) && nrow(got) >= N_SCENES) break } }
  if (is.null(got)) { n_fail <- n_fail + 1; got <- data.frame(scene = NA, date = NA, cloud = NA, lst_100m_c = NA, lst_500m_c = NA, ring_c = NA)
    rs <- if (length(why)) names(sort(table(substr(gsub("[?].*|\\s+", " ", why), 1, 90)), decreasing = TRUE)) else "no scene listed for this place"
    write.table(data.frame(location_id = todo$location_id[i], scenes_tried = length(why), reason = paste(head(rs, 2), collapse = " | ")), ff, sep = ",", append = file.exists(ff), col.names = !file.exists(ff), row.names = FALSE, qmethod = "double")
    if (n_fail <= 5) message("  home ", i, ": no usable scene (", paste(head(rs, 2), collapse = "; "), ")")
    if (n_fail >= 5 && i == n_fail) stop("The first five homes all failed; see the messages above.") }
  if (i %% 100 == 0 && n_fail > 0.5 * i) message("  more than half of the homes so far have no usable scene; reasons are in ", ff)
  row <- cbind(location_id = todo$location_id[i], got)
  write.table(row, rf, sep = ",", append = file.exists(rf), col.names = !file.exists(rf), row.names = FALSE, qmethod = "double")
  if (i == 1 || i %% 25 == 0 || i == nrow(todo)) { el <- as.numeric(difftime(Sys.time(), t0, units = "secs")); cat(sprintf("  %d of %d homes, %.0f s per home, about %.1f h left\n", i, nrow(todo), el / i, el / i * (nrow(todo) - i) / 3600)) }
}
if (file.exists(ff)) { fr <- read.csv(ff, stringsAsFactors = FALSE); fr <- fr[!duplicated(fr$location_id, fromLast = TRUE), ]; x1 <- read.csv(rf); fr <- fr[fr$location_id %in% x1$location_id[is.na(x1$scene)], ]
  if (nrow(fr)) { cat("\nWhy", nrow(fr), "homes have no usable scene (most common first reason):\n"); print(head(sort(table(sub(" [|].*", "", fr$reason)), decreasing = TRUE), 8)) } }
if (skipped > 0) cat(skipped, "homes were skipped because the scene search failed; run the script again to do them\n")

# ---- 3. per home ---------------------------------------------------------------------------------------------------
x <- read.csv(rf, stringsAsFactors = FALSE); x <- x[!is.na(x$lst_100m_c), ]; x$a100 <- x$lst_100m_c - x$ring_c; x$a500 <- x$lst_500m_c - x$ring_c
hl <- do.call(rbind, lapply(split(x, x$location_id), function(z) data.frame(location_id = z$location_id[1], scenes = nrow(z), lst_100m_c = median(z$lst_100m_c), anomaly_100m_c = round(median(z$a100), 2),
                                                                             anomaly_500m_c = round(median(z$a500), 2), anomaly_range_c = round(diff(range(z$a100)), 2))))
hl <- merge(hl, h[, c("location_id", "rgroup")], by = "location_id"); write.csv(hl, file.path(odir, "home_lst.csv"), row.names = FALSE)
md <- function(v) if (sum(is.finite(v)) >= MIN_N) signif(median(v, na.rm = TRUE), 3) else NA
t1 <- do.call(rbind, lapply(REG, function(r) { z <- hl[hl$rgroup == r, ]; data.frame(region = r, homes_asked = sum(h$rgroup == r), homes_with_lst = nrow(z), median_scenes = md(z$scenes), surface_temp_100m_c = md(z$lst_100m_c),
  anomaly_100m_c = md(z$anomaly_100m_c), anomaly_100m_p10 = if (nrow(z) >= MIN_N) signif(quantile(z$anomaly_100m_c, 0.1), 2) else NA, anomaly_100m_p90 = if (nrow(z) >= MIN_N) signif(quantile(z$anomaly_100m_c, 0.9), 2) else NA,
  median_spread_between_scenes_c = md(z$anomaly_range_c[z$scenes >= 2])) }))
cat("\n1. Summer surface temperature around homes:\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "lst_by_region.csv"), row.names = FALSE)

# ---- 4. checks against land cover and buildings, and models -------------------------------------------------------
mo <- as.integer(format(as.Date(d$date), "%m")); d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
slope <- function(y, x, n = 30) { ok <- is.finite(y) & is.finite(x); if (sum(ok) < n || var(x[ok]) == 0) return(NA_real_); cov(y[ok], x[ok]) / var(x[ok]) }
out <- do.call(rbind, lapply(split(d, d$location_id), function(z) { if (nrow(z) < 60) return(NULL); hot <- is.finite(z$out_temp) & z$out_temp > unname(quantile(z$out_temp, 0.90, na.rm = TRUE))
  data.frame(location_id = z$location_id[1], out_temp_warm = mean(z$out_temp, na.rm = TRUE), in_mean_warm = mean(z$in_mean, na.rm = TRUE), t_slope = slope(z$in_mean, z$out_temp), night_slope = slope(z$in_night, z$out_temp),
             hot_night = if (sum(hot) >= 5) mean(z$in_night[hot], na.rm = TRUE) - mean(z$in_night[!hot], na.rm = TRUE) else NA_real_, h26_hot = if (sum(hot) >= 5) mean(z$h26[hot], na.rm = TRUE) else NA_real_,
             pm_slope = slope(z$in_pm, z$out_ref)) }))
OUT <- c(in_mean_warm = "mean indoor temperature, warm season (C)", t_slope = "indoor C per outdoor C (daily mean)", night_slope = "indoor night C per outdoor C",
         hot_night = "night temperature, hottest 10% of days minus other days (C)", h26_hot = "hours at 26 C or more on the hottest 10% of days", pm_slope = "indoor PM2.5 per unit outdoor PM2.5")
ef <- file.path(rdir, "smoke_heat", "evening_temps.csv.gz")
if (file.exists(ef)) { e <- read.csv(ef); e <- e[e$tout_e - e$tout_m >= 2, ]; dawn <- aggregate(cbind(dawn_excess = tin_m - tout_m) ~ location_id, e, mean); out <- merge(out, dawn, by = "location_id", all.x = TRUE)
  OUT <- c(OUT, dawn_excess = "indoor minus outdoor temperature at dawn (C; includes cool-season nights)") }
m <- merge(hl, out, by = "location_id")
bf <- file.path(rdir, "buildings", "home_building.csv"); lf <- file.path(rdir, "landcover", "home_landcover.csv")
if (file.exists(bf)) { b <- read.csv(bf, stringsAsFactors = FALSE); b <- b[!is.na(b$own_dist_m), ]; b$large <- as.numeric(b$area_m2 >= 1000); b$att <- as.numeric(as.logical(b$attached))
  m <- merge(m, b[, c("location_id", "large", "att", "built_share_100m")], by = "location_id", all.x = TRUE) } else m$large <- m$att <- m$built_share_100m <- NA
if (file.exists(lf)) m <- merge(m, read.csv(lf)[, c("location_id", "tree_100m", "tree_250m", "built_250m")], by = "location_id", all.x = TRUE) else m$tree_100m <- m$tree_250m <- m$built_250m <- NA
cat("\n", nrow(m), "homes with surface temperature and warm-season outcomes\n")
chk <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(c("tree_100m", "tree_250m", "built_250m", "built_share_100m"), function(v) { z <- m[m$rgroup == r & is.finite(m[[v]]), ]; if (nrow(z) < 20) return(NULL)
  data.frame(region = r, measure = v, homes = nrow(z), spearman_with_anomaly_100m = round(cor(z[[v]], z$anomaly_100m_c, method = "spearman"), 2), spearman_with_anomaly_500m = round(cor(z[[v]], z$anomaly_500m_c, method = "spearman"), 2)) }))))
if (!is.null(chk)) { cat("\n2. Check: hot spots should have fewer trees and more built-up land (rank correlations):\n"); print(chk, row.names = FALSE); write.csv(chk, file.path(odir, "lst_checks.csv"), row.names = FALSE) }
ADJ <- c("large", "att", "tree_250m")
t3 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(c("anomaly_100m_c", "anomaly_500m_c"), function(xv) do.call(rbind, lapply(names(OUT), function(o) {
  z <- m[m$rgroup == r, ]; z <- z[complete.cases(z[, c(xv, o, "out_temp_warm")]), ]; if (nrow(z) < 30) return(NULL)
  lo <- quantile(z[[o]], c(0.01, 0.99)); z$y <- pmin(pmax(z[[o]], lo[1]), lo[2]); z$x <- z[[xv]]; ci <- function(f) sprintf("%.3g (%.3g to %.3g)", f[1], f[1] - 1.96 * f[2], f[1] + 1.96 * f[2])
  f1 <- summary(lm(y ~ x + out_temp_warm, z))$coefficients[2, ]; z2 <- z[complete.cases(z[, ADJ]), ]
  f2 <- if (nrow(z2) >= 30) summary(lm(reformulate(c("x", "out_temp_warm", ADJ), "y"), z2))$coefficients[2, ] else rep(NA, 4)
  data.frame(region = r, surface_temperature = sub("_c$", "", sub("anomaly_", "hot-spot anomaly within ", xv)), per = "1 C", outcome = OUT[[o]], homes = nrow(z), outdoor_temperature_only = ci(f1), p = signif(f1[4], 2),
             homes_adjusted = nrow(z2), also_building_type_and_trees = if (is.na(f2[1])) NA else ci(f2), p_adjusted = signif(f2[4], 2)) }))))))
if (is.null(t3)) cat("\n3. Too few homes for models (fewer than 30 per region)\n") else { cat("\n3. Indoor outcomes per 1 C of surface hot-spot anomaly within 100 m:\n")
  print(t3[grepl("100m", t3$surface_temperature), -c(2, 3)], row.names = FALSE); write.csv(t3, file.path(odir, "lst_models.csv"), row.names = FALSE) }
cat("\nFiles in", odir, "\n"); options(op)
