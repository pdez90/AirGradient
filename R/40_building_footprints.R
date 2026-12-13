# 40_building_footprints.R
# Building footprint, height and surroundings for each home, from Microsoft's open Global ML Building Footprints.
#
# The data are published as large tiles (Bing "quadkey" level 9, roughly 50-80 km across). The script works out on
# this computer which tiles contain homes, downloads those whole tiles, keeps only the buildings within 150 m of a
# home, and deletes the tile. No home coordinates are sent anywhere: the provider only sees which 50-80 km tiles
# were downloaded.
#
# For each home:
#   own building   = the footprint that contains the home's coordinates, or else the nearest one within 30 m
#   footprint area (m2), perimeter (m), height (m, where Microsoft gives one)
#   attached       = the building touches or nearly touches (< 1 m) another building
#   envelope/volume = (exposed wall area + roof area) / volume, a measure of how much outside surface the building
#                    has for its size (needs a height; walls shared with a neighbour are not removed)
#   neighbourhood  = number of buildings and share of ground covered by buildings within 100 m
# Coordinates are entered by owners and can be off by a building or two, so the neighbourhood measures are more
# reliable than the "own building" ones. Machine-drawn footprints also often merge a terrace into one shape.
#
# First run: leave MAX_HOMES at 25 to check that it works; then set it to Inf (tens of GB are downloaded in turn
# and deleted again; expect a few hours). The script can be stopped and restarted.
# Inputs : ag_sites.csv, smoke_heat/home_day.csv.gz (32)
# Outputs: data/derived/buildings/dataset-links.csv         Microsoft's list of tiles
#          data/derived/buildings/near_v2/<quadkey>.rds       buildings within 150 m of homes, per tile
#          data/derived/buildings/home_building.csv         one row per home (stays on this computer)
#          data/derived/buildings/coverage_by_region.csv    aggregates (safe to share)
# Needs sf and jsonlite.

suppressPackageStartupMessages({ library(sf); library(jsonlite) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
bdir <- file.path(rdir, "buildings"); ndir <- file.path(bdir, "near_v2")   # v2: an earlier version skipped parts of some tiles
for (p in c(bdir, ndir)) dir.create(p, showWarnings = FALSE, recursive = TRUE)
op <- options(width = 200, timeout = 7200)
LINKS <- "https://bfppub.blob.core.windows.net/%24web/2026-08-13/dataset-links.csv"   # from the project's README (github.com/microsoft/GlobalMLBuildingFootprints)
MAX_HOMES <- Inf       # 25 for a quick test
NEAR_M <- 150; OWN_M <- 30; HOOD_M <- 100

# ---- homes and their level-9 tiles (worked out on this computer) ------------------------------
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup")]
d <- unique(d[d$rgroup %in% c("North America", "Europe"), ])
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- merge(d, s, by = "location_id"); h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon); h <- h[!is.na(h$lat) & !is.na(h$lon), ]
h <- h[order(h$location_id), ]
if (is.finite(MAX_HOMES)) { set.seed(1); h <- h[sort(sample(nrow(h), min(MAX_HOMES, nrow(h)))), ] }
quadkey <- function(lat, lon, z = 9) {
  n <- 2^z; x <- pmin(n - 1, pmax(0, floor((lon + 180) / 360 * n))); sl <- sin(lat * pi / 180)
  y <- pmin(n - 1, pmax(0, floor((0.5 - log((1 + sl) / (1 - sl)) / (4 * pi)) * n)))
  sapply(seq_along(x), function(i) paste(sapply(z:1, function(k) { m <- 2^(k - 1); (bitwAnd(x[i], m) != 0) + 2 * (bitwAnd(y[i], m) != 0) }), collapse = ""))
}
h$qk <- quadkey(h$lat, h$lon)
cat(sprintf("%d homes in %d tiles\n", nrow(h), length(unique(h$qk))))

# ---- Microsoft's list of tiles -----------------------------------------------------------------
lf <- file.path(bdir, "dataset-links.csv")
if (!file.exists(lf) || file.size(lf) < 1000) {
  code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "300", "-w", shQuote("%{http_code}"), "-o", shQuote(lf), shQuote(LINKS)), stdout = TRUE, stderr = TRUE))
  if (!identical(tail(code, 1), "200")) { unlink(lf); stop("could not download the list of tiles (HTTP ", tail(code, 1), ") from ", LINKS, "\nThe address changes with each release: check the README at github.com/microsoft/GlobalMLBuildingFootprints and update LINKS.") }
}
lk <- read.csv(lf, stringsAsFactors = FALSE, colClasses = "character")
cat("Columns in the tile list:", paste(names(lk), collapse = ", "), "\n")
col <- function(p) { k <- grep(p, names(lk), ignore.case = TRUE, value = TRUE); if (!length(k)) stop("no column matching '", p, "' in the tile list. Please paste this message to Claude."); k[1] }
cq <- col("quad"); cu <- col("url"); cl <- col("location|country|region")
lk <- lk[lk[[cq]] %in% unique(h$qk), ]
cat(sprintf("%d files to read for %d tiles (%d tiles have no file)\n", nrow(lk), length(unique(lk[[cq]])), sum(!(unique(h$qk) %in% lk[[cq]]))))

# ---- read each tile, keep buildings within NEAR_M of a home, delete the tile ----------------------
num <- function(x) suppressWarnings(as.numeric(x))
read_tile <- function(file, hh) {            # hh: homes in this tile
  con <- gzfile(file, "r"); on.exit(close(con)); keep <- character(0); pad <- NEAR_M / 111000 * 1.6
  repeat {
    ln <- readLines(con, n = 50000, warn = FALSE); if (!length(ln)) break
    rx <- regexpr("-?[0-9]+(\\.[0-9]+)?\\s*,\\s*-?[0-9]+(\\.[0-9]+)?", sub("^.*\"coordinates\"", "", ln))      # first "lon, lat" of each footprint
    lo <- la <- rep(NA_real_, length(ln)); has <- rx > 0 & grepl("coordinates", ln, fixed = TRUE)                               # lines without coordinates are skipped one by one
    if (any(has)) { xy <- do.call(rbind, strsplit(regmatches(sub("^.*\"coordinates\"", "", ln[has]), regexpr("-?[0-9]+(\\.[0-9]+)?\\s*,\\s*-?[0-9]+(\\.[0-9]+)?", sub("^.*\"coordinates\"", "", ln[has]))), ",")); lo[has] <- num(xy[, 1]); la[has] <- num(xy[, 2]) }
    ok <- rep(FALSE, length(ln))
    for (i in seq_len(nrow(hh))) ok <- ok | (has & abs(la - hh$lat[i]) < pad & abs(lo - hh$lon[i]) < pad / max(cos(hh$lat[i] * pi / 180), 0.2))
    keep <- c(keep, ln[ok])
  }
  if (!length(keep)) return(NULL)
  g <- suppressWarnings(tryCatch(st_read(paste0('{"type":"FeatureCollection","features":[', paste(keep, collapse = ","), "]}"), quiet = TRUE), error = function(e) NULL))
  if (is.null(g) || !nrow(g)) return(NULL)
  hn <- grep("^height$", names(g), ignore.case = TRUE, value = TRUE); cn <- grep("^confidence$", names(g), ignore.case = TRUE, value = TRUE)
  st_sf(height = if (length(hn)) num(g[[hn[1]]]) else NA_real_, confidence = if (length(cn)) num(g[[cn[1]]]) else NA_real_, geometry = st_geometry(g))
}
for (q in unique(h$qk)) {
  out <- file.path(ndir, paste0(q, ".rds")); if (file.exists(out)) next
  rows <- lk[lk[[cq]] == q, ]; parts <- list()
  for (r in seq_len(nrow(rows))) {
    tf <- tempfile(fileext = ".csv.gz")
    code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "3600", "-w", shQuote("%{http_code}"), "-o", shQuote(tf), shQuote(rows[[cu]][r])), stdout = TRUE, stderr = TRUE))
    if (identical(tail(code, 1), "200")) { cat(sprintf("  tile %s (%s): %.0f MB\n", q, rows[[cl]][r], file.size(tf) / 1e6)); parts[[length(parts) + 1]] <- read_tile(tf, h[h$qk == q, ]) }
    else message("  tile ", q, ": download failed (HTTP ", tail(code, 1), ")")
    unlink(tf)
  }
  parts <- parts[!sapply(parts, is.null)]
  saveRDS(if (length(parts)) do.call(rbind, parts) else NULL, out)
}

# ---- features for each home ---------------------------------------------------------------------
feat <- do.call(rbind, lapply(seq_len(nrow(h)), function(k) {
  base <- data.frame(location_id = h$location_id[k], rgroup = h$rgroup[k], has_data = FALSE, own_dist_m = NA, inside = NA, area_m2 = NA, perimeter_m = NA, height_m = NA,
                     attached = NA, envelope_per_volume = NA, n_buildings_100m = NA, built_share_100m = NA, median_area_100m = NA, median_height_100m = NA)
  f <- file.path(ndir, paste0(h$qk[k], ".rds")); b <- if (file.exists(f)) readRDS(f) else NULL
  if (is.null(b) || !nrow(b)) return(base)
  pt <- st_sfc(st_point(c(h$lon[k], h$lat[k])), crs = 4326)
  utm <- 32600 + floor((h$lon[k] + 180) / 6) + 1                      # local metric projection
  b <- suppressWarnings(st_make_valid(st_transform(b, utm))); p <- st_transform(pt, utm)
  dd <- as.numeric(st_distance(p, b)); b <- b[dd <= NEAR_M, ]; dd <- dd[dd <= NEAR_M]
  # some tiles are published under two names (for example Czechia and CzechRepublic): drop footprints that appear twice
  if (nrow(b) > 1) { cc <- round(st_coordinates(suppressWarnings(st_centroid(st_geometry(b)))) / 2); dup <- duplicated(paste(cc[, 1], cc[, 2])); b <- b[!dup, ]; dd <- dd[!dup] }
  if (!nrow(b)) return(base)
  base$has_data <- TRUE
  hood <- b[dd <= HOOD_M, ]; ar <- as.numeric(st_area(hood))
  base$n_buildings_100m <- nrow(hood)
  base$built_share_100m <- round(as.numeric(sum(st_area(suppressWarnings(st_intersection(st_geometry(hood), st_buffer(p, HOOD_M)))))) / (pi * HOOD_M^2), 3)
  base$median_area_100m <- round(median(ar)); hh <- hood$height[!is.na(hood$height) & hood$height > 0]; base$median_height_100m <- if (length(hh)) round(median(hh), 1) else NA
  i <- which.min(dd); if (dd[i] > OWN_M) return(base)
  own <- b[i, ]; A <- as.numeric(st_area(own)); P <- as.numeric(st_length(st_cast(st_geometry(own), "MULTILINESTRING")))
  H <- if (!is.na(own$height) && own$height > 0) own$height else NA
  others <- b[-i, ]
  base$own_dist_m <- round(dd[i], 1); base$inside <- dd[i] == 0; base$area_m2 <- round(A); base$perimeter_m <- round(P); base$height_m <- H
  base$attached <- nrow(others) > 0 && min(as.numeric(st_distance(own, others))) < 1
  base$envelope_per_volume <- if (!is.na(H)) round((P * H + A) / (A * H), 3) else NA
  base
}))
write.csv(feat, file.path(bdir, "home_building.csv"), row.names = FALSE)

cov <- do.call(rbind, lapply(split(feat, feat$rgroup), function(z) data.frame(region = z$rgroup[1], homes = nrow(z), pct_with_buildings_nearby = round(100 * mean(z$has_data)),
  pct_own_building_found = round(100 * mean(!is.na(z$area_m2))), pct_inside_a_footprint = round(100 * mean(z$inside %in% TRUE)), pct_with_height = round(100 * mean(!is.na(z$height_m))),
  median_area_m2 = median(z$area_m2, na.rm = TRUE), median_height_m = median(z$height_m, na.rm = TRUE), pct_attached = round(100 * mean(z$attached, na.rm = TRUE)),
  median_buildings_100m = median(z$n_buildings_100m, na.rm = TRUE), median_built_share_100m = median(z$built_share_100m, na.rm = TRUE))))
write.csv(cov, file.path(bdir, "coverage_by_region.csv"), row.names = FALSE)
cat("\nBuilding data by region:\n"); print(cov, row.names = FALSE)
cat("\nFiles in", bdir, "\n")
options(op)
