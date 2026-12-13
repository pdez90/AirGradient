# 39_street_images.R
# Street-level photos near each home, downloaded without telling the image provider where the homes are.
#
# Photos come from Mapillary (crowd-sourced street-level imagery; check its terms of use before publishing any photo). The provider is never sent a home's
# coordinates. For each home the script
#   1. asks for the list of all photos in a block of about 3 x 2 km whose position is fixed by a 0.01-degree grid
#      (the home is somewhere in the middle cell of the block, not at its centre);
#   2. on this computer, picks the photos within 60 m of the home, preferring ones whose camera faces the home;
#   3. downloads those photos together with N_DECOY randomly chosen photos from the same block, so that the downloads
#      do not point at one street. Decoy photos are deleted after download.
# What the provider can learn: that someone asked about a 1 km grid cell. What stays on this computer: coordinates,
# which photos were chosen, and the photos themselves. Nothing in data/derived is sent to GitHub.
#
# Before running: create a free Mapillary account, register an application at https://mapillary.com/dashboard/developers,
# and save its client token as the only line of R/mapillary_token.txt (this file is not sent to GitHub).
# First run: leave MAX_HOMES at 25 to check that it works and how many homes have photos; then set it to Inf.
# The script can be stopped and restarted: lists and photos already downloaded are kept.
#
# Inputs : R/mapillary_token.txt, ag_sites.csv, smoke_heat/home_day.csv.gz (32)
# Outputs: data/derived/street_images/blocks/<block>.json   photo lists
#          data/derived/street_images/img/<location_id>/<photo id>.jpg
#          data/derived/street_images/image_index.csv       one row per kept photo (location_id, photo id, distance ...)
#          data/derived/street_images/coverage.csv          homes with photos, by region (safe to share)
# Needs jsonlite.

suppressPackageStartupMessages(library(jsonlite))
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
sdir <- file.path(rdir, "street_images"); bdir <- file.path(sdir, "blocks"); idir <- file.path(sdir, "img")
for (p in c(sdir, bdir, idir)) dir.create(p, showWarnings = FALSE, recursive = TRUE)
tf <- file.path(root, "R", "mapillary_token.txt")
if (!file.exists(tf)) stop("Save your Mapillary client token as the only line of R/mapillary_token.txt first (see the top of this script).")
token <- trimws(readLines(tf, warn = FALSE)[1])

MAX_HOMES <- 25        # set to Inf after a successful test run
MAX_DIST  <- 60        # metres from the home
N_KEEP    <- 4         # photos kept per home
N_DECOY   <- 8         # extra photos downloaded from the same block and then deleted
CELL      <- 0.01      # grid size in degrees (about 1.1 km north-south)

# ---- homes (coordinates are used on this computer only) ------------------------------------------
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup")]
d <- unique(d[d$rgroup %in% c("North America", "Europe"), ])
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- merge(d, s, by = "location_id"); h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon); h <- h[!is.na(h$lat) & !is.na(h$lon), ]
h <- h[order(h$location_id), ]
if (is.finite(MAX_HOMES)) { set.seed(1); h <- h[sort(sample(nrow(h), min(MAX_HOMES, nrow(h)))), ] }
h$cy <- floor(h$lat / CELL); h$cx <- floor(h$lon / CELL); h$block <- paste0(h$cy, "_", h$cx)
cat(sprintf("%d homes in %d grid cells\n", nrow(h), length(unique(h$block))))

curl <- function(args) suppressWarnings(system2("curl", args, stdout = TRUE, stderr = TRUE))
dist_m <- function(lat1, lon1, lat2, lon2) { r <- pi / 180
  2 * 6371000 * asin(sqrt(sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2)) }
bearing <- function(lat1, lon1, lat2, lon2) { r <- pi / 180; dl <- (lon2 - lon1) * r
  (atan2(sin(dl) * cos(lat2 * r), cos(lat1 * r) * sin(lat2 * r) - sin(lat1 * r) * cos(lat2 * r) * cos(dl)) / r) %% 360 }

# ---- 1. list of photos in the 3 x 3 block of cells around each home's cell ------------------------
fields <- "id,computed_geometry,geometry,computed_compass_angle,compass_angle,captured_at,is_pano,thumb_1024_url"
get_block <- function(cy, cx, block) {
  f <- file.path(bdir, paste0(block, ".json"))
  if (file.exists(f) && file.size(f) > 2) return(f)
  for (half in c(1, 0)) {                                   # the 3 x 3 block first; the single cell if the area is too dense
    bbox <- sprintf("%.4f,%.4f,%.4f,%.4f", (cx - half) * CELL, (cy - half) * CELL, (cx + 1 + half) * CELL, (cy + 1 + half) * CELL)
    url <- sprintf("https://graph.mapillary.com/images?fields=%s&bbox=%s&limit=5000", fields, bbox)
    for (attempt in 1:3) {
      code <- curl(c("-sS", "--max-time", "120", "-H", shQuote(paste("Authorization: OAuth", token)), "-w", shQuote("%{http_code}"), "-o", shQuote(f), shQuote(url)))
      if (identical(tail(code, 1), "200")) return(f)
      if (identical(tail(code, 1), "429")) Sys.sleep(60) else break
    }
    msg <- if (file.exists(f)) substr(paste(readLines(f, warn = FALSE), collapse = " "), 1, 200) else ""
    if (identical(tail(code, 1), "401") || grepl("OAuth|access token", msg)) stop("Mapillary rejected the token: ", msg)
    unlink(f)
  }
  message("  no list for one block (HTTP ", tail(code, 1), "): ", msg); NULL
}
parse_block <- function(f) {
  x <- tryCatch(fromJSON(f, simplifyVector = FALSE)$data, error = function(e) NULL)
  if (!length(x)) return(NULL)
  g <- function(e, k) if (is.null(e[[k]])) NA else e[[k]]
  xy <- function(e) { c0 <- if (!is.null(e$computed_geometry)) e$computed_geometry$coordinates else e$geometry$coordinates; if (is.null(c0)) c(NA, NA) else unlist(c0)[1:2] }
  co <- t(sapply(x, xy))
  data.frame(id = sapply(x, function(e) as.character(e$id)), lon = co[, 1], lat = co[, 2],
             angle = sapply(x, function(e) { a <- g(e, "computed_compass_angle"); if (is.na(a)) g(e, "compass_angle") else a }),
             captured_at = sapply(x, function(e) g(e, "captured_at")), is_pano = sapply(x, function(e) isTRUE(e$is_pano)),
             url = sapply(x, function(e) g(e, "thumb_1024_url")), stringsAsFactors = FALSE)
}
get_img <- function(url, dest) { if (file.exists(dest) && file.size(dest) > 2000) return(TRUE)
  code <- curl(c("-sSL", "--max-time", "60", "-w", shQuote("%{http_code}"), "-o", shQuote(dest), shQuote(url)))
  ok <- identical(tail(code, 1), "200") && file.exists(dest) && file.size(dest) > 2000; if (!ok) unlink(dest); ok }

# ---- 2 and 3. choose on this computer, download the chosen photos and decoys ----------------------
index <- NULL; set.seed(as.integer(Sys.time()) %% 100000); h$photos_in_block <- 0; h$photos_near <- 0
for (k in seq_len(nrow(h))) {
  f <- get_block(h$cy[k], h$cx[k], h$block[k]); im <- if (is.null(f)) NULL else parse_block(f)
  n_block <- if (is.null(im)) 0 else nrow(im)
  if (n_block) {
    im <- im[!is.na(im$lat) & !is.na(im$url), ]
    im$dist <- dist_m(h$lat[k], h$lon[k], im$lat, im$lon)
    off <- abs(((bearing(im$lat, im$lon, h$lat[k], h$lon[k]) - im$angle + 180) %% 360) - 180)     # angle between camera direction and the home
    im$facing <- im$is_pano | (!is.na(off) & off <= 60)
    near <- im[im$dist <= MAX_DIST, ]
    near <- near[order(!near$facing, -as.numeric(near$captured_at), near$dist), ]
    keep <- head(near, N_KEEP)
    if (nrow(keep)) {
      dir.create(file.path(idir, h$location_id[k]), showWarnings = FALSE)
      decoy <- im[!(im$id %in% keep$id), ]; decoy <- decoy[sample(nrow(decoy), min(N_DECOY, nrow(decoy))), ]
      keep$real <- TRUE; todo <- keep
      if (nrow(decoy)) { decoy$real <- FALSE; todo <- rbind(keep, decoy) }
      todo <- todo[sample(nrow(todo)), ]                                    # mixed order
      for (j in seq_len(nrow(todo))) {
        dest <- if (todo$real[j]) file.path(idir, h$location_id[k], paste0(todo$id[j], ".jpg")) else tempfile(fileext = ".jpg")
        ok <- get_img(todo$url[j], dest)
        if (todo$real[j] && ok) index <- rbind(index, data.frame(location_id = h$location_id[k], image_id = todo$id[j], dist_m = round(todo$dist[j]), facing_home = todo$facing[j],
          is_pano = todo$is_pano[j], captured = format(as.POSIXct(as.numeric(todo$captured_at[j]) / 1000, origin = "1970-01-01", tz = "UTC"), "%Y-%m-%d")))
        if (!todo$real[j]) unlink(dest)
        Sys.sleep(0.1)
      }
    }
  }
  h$photos_in_block[k] <- n_block; h$photos_near[k] <- if (n_block) sum(im$dist <= MAX_DIST) else 0
  if (k %% 25 == 0) cat(sprintf("  %d of %d homes done\n", k, nrow(h)))
  Sys.sleep(0.2)
}
old <- file.path(sdir, "image_index.csv")
if (file.exists(old) && !is.null(index)) { o <- read.csv(old, stringsAsFactors = FALSE); index <- rbind(o[!(paste(o$location_id, o$image_id) %in% paste(index$location_id, index$image_id)), ], index) }
if (!is.null(index)) write.csv(index, old, row.names = FALSE)

# ---- coverage (aggregates only) -----------------------------------------------------------------
kept <- if (is.null(index)) integer(0) else table(index$location_id)
h$kept <- as.integer(kept[as.character(h$location_id)]); h$kept[is.na(h$kept)] <- 0
cov <- do.call(rbind, lapply(split(h, h$rgroup), function(z) data.frame(region = z$rgroup[1], homes = nrow(z), pct_any_photo_in_block = round(100 * mean(z$photos_in_block > 0)),
  pct_photo_within_60m = round(100 * mean(z$photos_near > 0)), pct_with_downloaded_photo = round(100 * mean(z$kept > 0)), median_photos_within_60m = median(z$photos_near))))
write.csv(cov, file.path(sdir, "coverage.csv"), row.names = FALSE)
cat("\nCoverage:\n"); print(cov, row.names = FALSE)
cat("\nPhotos are in", idir, "\nKeep the photo ids in image_index.csv: attribution is needed if a photo is ever shown.\n")
