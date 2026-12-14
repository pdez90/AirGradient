# 43_google_street_view.R
# Google Street View photo of each home, for hand-coding building features (windows, shutters, AC units, storeys ...).
#
# Unlike script 39 (Mapillary), Google has no area download: each request sends the home's exact coordinates to
# Google. Photos and the per-home index stay on this computer and are never sent to GitHub or shown in the paper.
#   1. a free "metadata" request per home asks whether a Street View panorama exists within RADIUS m, and where;
#   2. for homes with one, N_VIEWS photos are downloaded from that panorama, the first facing the home and the
#      others turned SPREAD degrees either side.
# Google allows 10,000 free photos a month per billing account (metadata requests are free and unlimited), then charges
# $7 per 1,000. MAX_PHOTOS stops the script well below the free amount; a restart skips everything already downloaded.
#
# Before running: in the Google Cloud console create a project, turn on billing, enable the "Street View Static API",
# create an API key (restrict it to that API), and save the key as the only line of R/google_maps_key.txt
# (this file is not sent to GitHub). Do not paste the key into the chat.
# First run: leave MAX_HOMES at 25 to check it works; then set it to Inf.
#
# Inputs : R/google_maps_key.txt, ag_sites.csv, smoke_heat/home_day.csv.gz (32)
# Outputs: data/derived/street_view_google/img/<location_id>_<view>.jpg
#          data/derived/street_view_google/home_panorama.csv   per home: found, distance to panorama, photo date
#                                                               (no coordinates; stays on this computer)
#          data/derived/street_view_google/coverage.csv        homes with a photo, by region (aggregate)
#          data/derived/street_view_google/coding_sheet.csv    blank sheet for hand-coding, one row per home
# Needs jsonlite.

suppressPackageStartupMessages(library(jsonlite))
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
gdir <- file.path(rdir, "street_view_google"); idir <- file.path(gdir, "img"); mdir <- file.path(gdir, "metadata")
for (p in c(gdir, idir, mdir)) dir.create(p, showWarnings = FALSE, recursive = TRUE)
kf <- file.path(root, "R", "google_maps_key.txt")
if (!file.exists(kf)) stop("Save your Google Maps API key as the only line of R/google_maps_key.txt first (see the top of this script).")
key <- trimws(readLines(kf, warn = FALSE)[1])
if (!grepl("^[A-Za-z0-9_-]{30,}$", key)) stop("R/google_maps_key.txt does not look like a Google API key (it should be one line of about 39 letters,\n",
  "digits, - and _ starting with AIza). Copy the key on the Google Cloud Credentials page, then run:  pbpaste > google_maps_key.txt")

MAX_HOMES  <- Inf      # 25 for a quick test
MAX_PHOTOS <- 9000     # photos downloaded per run; keeps a month's use under Google's 10,000 free
RADIUS     <- 50       # metres: how far from the home the panorama may be
N_VIEWS    <- 3        # photos per home: facing the home, then turned left and right
SPREAD     <- 35       # degrees between views
FOV        <- 80       # field of view of each photo (degrees)
SIZE       <- "640x640"   # largest size Google allows
API        <- "https://maps.googleapis.com/maps/api/streetview"

# ---- homes (coordinates are read here and sent only to Google) ---------------------------------------
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup")]
d <- unique(d[d$rgroup %in% c("North America", "Europe"), ])
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- merge(d, s, by = "location_id"); h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon); h <- h[is.finite(h$lat) & is.finite(h$lon), ]
h <- h[order(h$location_id), ]
if (is.finite(MAX_HOMES)) { set.seed(1); h <- h[sort(sample(nrow(h), min(MAX_HOMES, nrow(h)))), ] }
cat(nrow(h), "homes\n")

curl <- function(args) suppressWarnings(system2("curl", args, stdout = TRUE, stderr = TRUE))
dist_m <- function(lat1, lon1, lat2, lon2) { r <- pi / 180
  2 * 6371000 * asin(sqrt(sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2)) }
bearing <- function(lat1, lon1, lat2, lon2) { r <- pi / 180; dl <- (lon2 - lon1) * r
  (atan2(sin(dl) * cos(lat2 * r), cos(lat1 * r) * sin(lat2 * r) - sin(lat1 * r) * cos(lat2 * r) * cos(dl)) / r) %% 360 }
loc <- function(lat, lon) sprintf("%.6f,%.6f", lat, lon)

# ---- 1. metadata (free): is there a panorama near each home? ------------------------------------------
meta <- function(i) {
  f <- file.path(mdir, paste0(h$location_id[i], ".json"))
  if (!file.exists(f)) {
    url <- sprintf("%s/metadata?location=%s&radius=%d&source=outdoor&key=%s", API, loc(h$lat[i], h$lon[i]), RADIUS, key)
    code <- curl(c("-sS", "--max-time", "60", "-w", shQuote("%{http_code}"), "-o", shQuote(f), shQuote(url)))
    if (!identical(tail(code, 1), "200")) { unlink(f); if (identical(tail(code, 1), "000")) stop("Could not reach Google at all (no internet connection, or a bad character in the key):\n  ", paste(head(code, -1), collapse = " "))
      return(list(status = paste("HTTP", tail(code, 1)))) }
  }
  j <- tryCatch(fromJSON(f), error = function(e) list(status = "unreadable"))
  if (!identical(j$status, "OK")) unlink(f)                     # ask again next run (cheap: metadata is free)
  j }
rows <- vector("list", nrow(h)); n_err <- 0
for (i in seq_len(nrow(h))) {
  j <- meta(i)
  if (j$status %in% c("REQUEST_DENIED", "OVER_QUERY_LIMIT") || grepl("^HTTP 4", j$status)) {
    stop("Google refused the request (", j$status, if (!is.null(j$error_message)) paste0(": ", j$error_message), ").\n",
         "Check that billing is on, the Street View Static API is enabled for this project, and the key in R/google_maps_key.txt is right.") }
  ok <- identical(j$status, "OK")
  rows[[i]] <- data.frame(location_id = h$location_id[i], rgroup = h$rgroup[i], status = j$status,
                          pano_lat = if (ok) j$location$lat else NA, pano_lon = if (ok) j$location$lng else NA,
                          pano_id = if (ok) j$pano_id else NA, photo_date = if (ok && !is.null(j$date)) j$date else NA)
  if (i %% 100 == 0) cat("  metadata:", i, "of", nrow(h), "\n")
}
p <- do.call(rbind, rows)
p$dist_m <- round(dist_m(p$pano_lat, p$pano_lon, h$lat, h$lon), 1)
p$heading <- round(bearing(p$pano_lat, p$pano_lon, h$lat, h$lon))
p$found <- p$status == "OK"
cat(sum(p$found), "of", nrow(p), "homes have a panorama within", RADIUS, "m\n")
if (any(!p$found & p$status != "ZERO_RESULTS")) print(table(p$status[!p$found]))

# ---- 2. photos ---------------------------------------------------------------------------------------
offsets <- if (N_VIEWS == 1) 0 else c(0, rep(seq_len(ceiling((N_VIEWS - 1) / 2)), each = 2) * c(-1, 1) * SPREAD)[seq_len(N_VIEWS)]
got <- 0; failed <- 0
for (i in which(p$found)) {
  for (v in seq_along(offsets)) {
    f <- file.path(idir, sprintf("%s_%d.jpg", p$location_id[i], v)); if (file.exists(f)) next
    if (got >= MAX_PHOTOS) break
    url <- sprintf("%s?size=%s&pano=%s&heading=%d&pitch=5&fov=%d&return_error_code=true&key=%s",
                   API, SIZE, p$pano_id[i], round((p$heading[i] + offsets[v]) %% 360), FOV, key)
    code <- curl(c("-sS", "--max-time", "60", "-w", shQuote("%{http_code}"), "-o", shQuote(f), shQuote(url)))
    if (!identical(tail(code, 1), "200")) { unlink(f); failed <- failed + 1; if (failed >= 5 && got == 0) stop("The first photo downloads all failed (HTTP ", tail(code, 1), ")."); next }
    got <- got + 1
  }
  if (got >= MAX_PHOTOS) { cat("Stopped at MAX_PHOTOS =", MAX_PHOTOS, "- run again next month for the rest.\n"); break }
}
cat(got, "photos downloaded in this run;", length(list.files(idir, "\\.jpg$")), "in total\n")

# ---- 3. outputs (no coordinates) ---------------------------------------------------------------------
p$photo_year <- suppressWarnings(as.integer(substr(p$photo_date, 1, 4)))
p$n_photos <- sapply(p$location_id, function(id) length(list.files(idir, paste0("^", id, "_[0-9]+\\.jpg$"))))
keep <- p[, c("location_id", "rgroup", "found", "dist_m", "photo_date", "n_photos")]
write.csv(keep, file.path(gdir, "home_panorama.csv"), row.names = FALSE)
cov <- do.call(rbind, lapply(split(p, p$rgroup), function(z) data.frame(region = z$rgroup[1], homes = nrow(z),
  pct_with_panorama = round(100 * mean(z$found)), median_distance_m = if (any(z$found)) round(median(z$dist_m[z$found])) else NA,
  pct_within_20m = round(100 * mean(z$found & z$dist_m <= 20)), median_photo_year = if (any(z$found)) median(z$photo_year[z$found], na.rm = TRUE) else NA,
  pct_photo_before_2019 = if (any(z$found)) round(100 * mean(z$photo_year[z$found] < 2019, na.rm = TRUE)) else NA)))
cat("\nCoverage by region:\n"); print(cov, row.names = FALSE)
write.csv(cov, file.path(gdir, "coverage.csv"), row.names = FALSE)

cs <- file.path(gdir, "coding_sheet.csv")         # new homes are added at the end; rows already filled in are never changed
CODE <- c("home_visible", "building_type", "storeys", "window_share", "window_type", "window_ac_unit", "condenser_visible",
          "shutters_or_awnings", "balcony", "trees_shading_facade", "visible_damage", "notes")
new <- keep[keep$n_photos > 0, c("location_id", "rgroup", "photo_date")]
for (v in CODE) new[[v]] <- ""
old <- if (file.exists(cs)) read.csv(cs, stringsAsFactors = FALSE, colClasses = "character") else NULL
if (!is.null(old)) new <- new[!as.character(new$location_id) %in% old$location_id, ]
if (nrow(new) > 0) {
  out <- if (is.null(old)) new else rbind(old, as.data.frame(lapply(new, as.character), stringsAsFactors = FALSE))
  write.csv(out, cs, row.names = FALSE, na = "")
  cat("\nCoding sheet:", nrow(new), "homes added,", nrow(out), "in total:", cs, "\n")
}
cat("Files in", gdir, "\n")
