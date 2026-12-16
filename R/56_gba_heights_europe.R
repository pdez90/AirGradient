# 56_gba_heights_europe.R
# Building heights for European homes from the GlobalBuildingAtlas (Zhu et al. 2025, Earth System Science Data 17:6647-6668,
# doi:10.5194/essd-17-6647-2025). Script 40 has a height for only about 6 in 10 European homes; this gives one source that
# covers nearly all of them, and a check of the heights already in use.
#
# How the atlas is stored (5 x 5 degree tiles, same tile names everywhere):
#   GBA.LoD1/LoD1/europe/<tile>.json          one JSON object: building key -> {"height": metres, "var": uncertainty}
#   GBA.LoD1/Polygon/europe/<tile>.geojson    outlines the authors derived themselves (property source = "ours2", ...)
#   GBA.ODbLPolygon/.../<tile>*.geojson       outlines from OpenStreetMap and Microsoft (the rest of the buildings)
#   building key = source + id + region pasted together, e.g. "osm229849724SWE" (as in the authors' produce_lod1.py)
# Licences: LoD1 heights and Polygon part CC BY-NC 4.0; ODbL outlines ODbL 1.0. Cite the paper above.
#
# Privacy: whole tiles are downloaded and searched on this computer, so the provider learns nothing about where a home is.
# Each tile's files are deleted once its homes are done.
#
# First run: leave MAX_TILES at 1 (the smallest tile that holds homes); then set it to Inf.
# Inputs : ag_sites.csv, buildings/home_building.csv (40)
# Outputs: data/derived/gba/home_gba_height.csv                (per home; stays on this computer)
#          data/derived/gba/{gba_summary.csv, gba_vs_script40.csv}   (aggregates)
# Needs sf and jsonlite; uses the tr and grep commands that come with macOS.

suppressPackageStartupMessages({ library(sf); library(jsonlite) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "gba"); tdir <- file.path(odir, "tiles"); pdir <- file.path(odir, "per_tile"); for (p in c(odir, tdir, pdir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 230)
MAX_TILES <- 1         # set to Inf after a successful test run
HF <- "https://huggingface.co"; REPO <- "zhu-xlab/GBA.LoD1"; ODBL <- "zhu-xlab/GBA.ODbLPolygon"
OWN_MAX <- 30; HOOD <- 100; PAD <- 150                # own building within 30 m of the point; surroundings within 100 m; search box +-150 m
curl <- function(args) suppressWarnings(system2("curl", args, stdout = TRUE, stderr = TRUE))

b <- read.csv(file.path(rdir, "buildings", "home_building.csv"), stringsAsFactors = FALSE); b <- b[b$rgroup == "Europe", ]
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- merge(b[, c("location_id", "height_m", "median_height_100m", "area_m2")], s, by = "location_id"); h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon); h <- h[is.finite(h$lat) & is.finite(h$lon), ]

# ---- 1. file listings (Hugging Face's public file index; nothing about the homes is sent) ------------------------------
hf_tree <- function(repo, path) { out <- list(); url <- sub("/$", "", sprintf("%s/api/datasets/%s/tree/main/%s", HF, repo, path))
  while (length(url) && nzchar(url)) { bf <- tempfile(); hd <- tempfile(); code <- "000"
    for (try in 1:4) { code <- tail(curl(c("-sSL", "--max-time", "120", "-D", shQuote(hd), "-w", shQuote("%{http_code}"), "-o", shQuote(bf), shQuote(url))), 1); if (identical(code, "200")) break; Sys.sleep(10 * try) }
    if (!identical(code, "200")) stop("could not list ", repo, "/", path, " (HTTP ", code, ")")
    j <- fromJSON(bf); if (length(j)) out[[length(out) + 1]] <- data.frame(type = j$type, path = j$path, size = if (is.null(j$size)) 0 else j$size, stringsAsFactors = FALSE)
    lk <- grep("^link:", readLines(hd, warn = FALSE), ignore.case = TRUE, value = TRUE); url <- if (length(lk) && grepl("rel=\"next\"", lk[1])) sub(".*<([^>]+)>; *rel=\"next\".*", "\\1", lk[1]) else ""; unlink(c(bf, hd)) }
  if (length(out)) do.call(rbind, out) else data.frame(type = character(0), path = character(0), size = numeric(0)) }
lf <- file.path(odir, "file_list.csv")
if (!file.exists(lf)) { cat("listing the atlas files ...\n")
  a1 <- hf_tree(REPO, "LoD1/europe"); a1$part <- "heights"; a2 <- hf_tree(REPO, "Polygon/europe"); a2$part <- "outlines (atlas)"
  # the ODbL repository: walk down at most three folder levels, keeping only Europe if there is a Europe folder
  walk <- function(path, depth) { t <- hf_tree(ODBL, path); f <- t[t$type == "file", ]; d <- t[t$type == "directory", ]
    if (depth < 3 && nrow(d)) { eu <- d[grepl("europe", basename(d$path), ignore.case = TRUE), ]; if (nrow(eu)) d <- eu
      f <- rbind(f, do.call(rbind, lapply(d$path, walk, depth = depth + 1))) }; f }
  a3 <- walk("", 0); a3 <- a3[grepl("json$", a3$path), ]; a3$part <- if (nrow(a3)) "outlines (OpenStreetMap and Microsoft)" else character(0)
  fl <- rbind(a1, a2, a3); fl <- fl[fl$type == "file", ]; fl$repo <- ifelse(fl$part == "outlines (OpenStreetMap and Microsoft)", ODBL, REPO); fl$tile <- substr(basename(fl$path), 1, 17)
  write.csv(fl, lf, row.names = FALSE) }
fl <- read.csv(lf, stringsAsFactors = FALSE)
m <- regmatches(fl$tile, regexec("^([ew])([0-9]{3})_([ns])([0-9]{2})_([ew])([0-9]{3})_([ns])([0-9]{2})$", fl$tile)); ok <- lengths(m) == 9
sg <- function(l, v) ifelse(l %in% c("w", "s"), -1, 1) * as.numeric(v); mm <- do.call(rbind, m[ok])
tl <- unique(data.frame(tile = fl$tile[ok], w = pmin(sg(mm[, 2], mm[, 3]), sg(mm[, 6], mm[, 7])), e = pmax(sg(mm[, 2], mm[, 3]), sg(mm[, 6], mm[, 7])), s = pmin(sg(mm[, 4], mm[, 5]), sg(mm[, 8], mm[, 9])), n = pmax(sg(mm[, 4], mm[, 5]), sg(mm[, 8], mm[, 9]))))
tl <- tl[tl$tile %in% fl$tile[fl$part == "heights"], ]
h$tile <- vapply(seq_len(nrow(h)), function(i) { k <- which(tl$w <= h$lon[i] & tl$e > h$lon[i] & tl$s <= h$lat[i] & tl$n > h$lat[i]); if (length(k)) tl$tile[k[1]] else NA_character_ }, "")
cat(nrow(h), "European homes;", sum(is.na(h$tile)), "are outside every tile in the Europe folder\n"); h <- h[!is.na(h$tile), ]
sz <- aggregate(size ~ tile + part, fl[fl$tile %in% h$tile, ], sum); tt <- as.data.frame(table(tile = h$tile), stringsAsFactors = FALSE)
for (p in unique(fl$part)) tt[[p]] <- round(sz$size[match(paste(tt$tile, p), paste(sz$tile, sz$part))] / 1e6)
tt[is.na(tt)] <- 0; tt$mb <- rowSums(tt[, unique(fl$part), drop = FALSE]); tt <- tt[order(tt$mb), ]
tt$done <- file.exists(file.path(pdir, paste0(tt$tile, ".csv")))
# a tile whose earlier result matched fewer than half of 5 or more homes is processed again (an outline file was misread)
few <- function(r) nrow(r) >= 5 && (mean(!is.na(r$gba_own_dist_m)) < 0.5 || mean(!is.na(r$gba_height_m[!is.na(r$gba_own_dist_m)])) < 0.2)   # few homes matched, or matched but almost none with a height
poor <- vapply(tt$tile[tt$done], function(t) few(read.csv(file.path(pdir, paste0(t, ".csv")))), TRUE)
if (any(poor)) { cat("processing again, because few homes were matched:", paste(tt$tile[tt$done][poor], collapse = ", "), "\n"); tt$done[tt$done][poor] <- FALSE }
cat(nrow(tt), "tiles hold homes;", sum(tt$done), "already done. Downloads in total (GB):\n"); print(round(colSums(tt[, unique(fl$part), drop = FALSE]) / 1024, 1))
if (!any(fl$part == "outlines (OpenStreetMap and Microsoft)")) message("No OpenStreetMap/Microsoft outline files were found; only the atlas's own outlines will be used, so many homes will lack a height.")
todo <- tt[!tt$done, ]; if (is.finite(MAX_TILES)) todo <- head(todo, MAX_TILES)

# ---- 2. helpers -------------------------------------------------------------------------------------------------------
fetch <- function(repo, path, dest, size = NA) { if (file.exists(dest) && file.exists(paste0(dest, ".ok"))) return(TRUE); code <- "000"   # size: expected bytes; a shorter file is a cut-off download
  for (try in 1:4) { code <- tail(curl(c("-sSL", "-C", "-", "--retry", "3", "--max-time", "7200", "-w", shQuote("%{http_code}"), "-o", shQuote(dest), shQuote(sprintf("%s/datasets/%s/resolve/main/%s", HF, repo, path)))), 1)
    full <- is.na(size) || (file.exists(dest) && file.size(dest) >= size)
    if (code %in% c("200", "206", "416") && full) { file.create(paste0(dest, ".ok")); return(TRUE) }
    if (code == "416" && !full) unlink(dest); Sys.sleep(20 * try) }
  message("  download failed for ", basename(path), " (HTTP ", code, "); run again later to resume"); FALSE }
to_fgb <- function(src, fgb) { if (file.exists(fgb)) return(TRUE)                       # an indexed copy, so each home's neighbourhood can be read quickly
  ok <- tryCatch({ sf::gdal_utils("vectortranslate", src, fgb, options = c("-f", "FlatGeobuf", "-nlt", "PROMOTE_TO_MULTI", "-skipfailures", "-mapFieldType", "Integer=String,Integer64=String,Real=String"),
                                  config_options = c(OGR_GEOJSON_MAX_OBJ_SIZE = "0")); file.exists(fgb) }, error = function(e) { message("  could not read ", basename(src), ": ", conditionMessage(e)); FALSE })
  if (!ok) unlink(fgb); ok }
# How an outline file stores its coordinates. Most files declare web-Mercator metres. A file without a coordinate-system entry is read as
# longitude/latitude although it holds metres, and a file may hold latitude before longitude. The first building is compared with the tile's bounds.
layout_of <- function(fgb, bounds) { lay <- st_layers(fgb)$name[1]; g1 <- st_read(fgb, query = sprintf("SELECT * FROM \"%s\" LIMIT 1", lay), quiet = TRUE)
  crs <- st_crs(g1); b <- as.numeric(st_bbox(g1)); x <- mean(b[c(1, 3)]); y <- mean(b[c(2, 4)]); pad <- 1
  inb <- function(lon, lat) is.finite(lon) && is.finite(lat) && lon >= bounds$w - pad && lon <= bounds$e + pad && lat >= bounds$s - pad && lat <= bounds$n + pad
  ll <- tryCatch(as.numeric(st_coordinates(st_transform(st_sfc(st_point(c(x, y)), crs = crs), 4326))[1, 1:2]), error = function(e) c(NA, NA))
  mode <- if (!is.na(crs) && inb(ll[1], ll[2])) "as declared" else if (inb(x, y)) "longitude and latitude, undeclared" else if (inb(y, x)) "latitude before longitude" else {
    mm <- tryCatch(as.numeric(st_coordinates(st_transform(st_sfc(st_point(c(x, y)), crs = 3857), 4326))[1, 1:2]), error = function(e) c(NA, NA))
    if (inb(mm[1], mm[2])) "web-Mercator metres, declared otherwise" else "unknown" }
  list(mode = mode, crs = crs, declared = if (is.na(crs)) "none" else crs$input, first = c(x, y), n = st_layers(fgb)$features[1]) }
LAYOUT <- list()
near <- function(fgb, lat, lon) { lay <- st_layers(fgb)$name[1]; lo <- LAYOUT[[fgb]]
  crs_f <- switch(lo$mode, "web-Mercator metres, declared otherwise" = st_crs(3857), "longitude and latitude, undeclared" = st_crs(4326), "latitude before longitude" = st_crs(4326), lo$crs)
  swap <- lo$mode == "latitude before longitude"; flip <- matrix(c(0, 1, 1, 0), 2, 2)
  lc <- st_crs(sprintf("+proj=laea +lat_0=%f +lon_0=%f +datum=WGS84 +units=m", lat, lon))                    # metres, centred on the home
  bb <- st_geometry(st_transform(st_as_sfc(st_bbox(c(xmin = -PAD, ymin = -PAD, xmax = PAD, ymax = PAD), crs = lc)), crs_f)); if (swap) bb <- bb * flip
  g <- tryCatch(suppressWarnings(st_read(fgb, layer = lay, wkt_filter = st_as_text(bb[[1]]), quiet = TRUE)), error = function(e) NULL); if (is.null(g) || !nrow(g)) return(NULL)
  g <- st_zm(g); if (swap) st_geometry(g) <- st_geometry(g) * flip
  if (lo$mode != "as declared") g <- suppressWarnings(st_set_crs(g, crs_f))                                  # relabel only: the numbers already are in crs_f
  g <- st_transform(g, lc); g <- g[st_is_valid(g) %in% TRUE, ]; if (!nrow(g)) return(NULL)
  pf <- function(v) if (v %in% names(g)) { x <- as.character(g[[v]]); x[is.na(x)] <- ""; x } else rep("", nrow(g))
  data.frame(key = paste0(pf("source"), pf("id"), pf("region")), source = pf("source"), dist = as.numeric(st_distance(st_sfc(st_point(c(0, 0)), crs = lc), g)), area = as.numeric(st_area(g)), stringsAsFactors = FALSE) }
heights_for <- function(jf, keys) { kf <- tempfile(); of <- tempfile(); writeLines(unique(keys), kf)       # pull only the needed keys out of the large file
  # one pass with a lookup table: the time does not grow with the number of keys (a pattern search took hours for thousands of keys on macOS)
  prog <- 'BEGIN { while ((getline l < kf) > 0) k[l] = 1; RS = "}" } { i = index($0, "\\\""); if (!i) next; r = substr($0, i + 1); j = index(r, "\\\""); if (!j) next; if (substr(r, 1, j - 1) in k) { gsub(/[\\r\\n]/, " "); print } }'
  system(sprintf("LC_ALL=C awk -v kf=%s %s %s > %s", shQuote(kf), shQuote(prog), shQuote(jf), shQuote(of)))
  l <- readLines(of, warn = FALSE); unlink(c(kf, of)); if (!length(l)) return(data.frame(key = character(0), height = numeric(0), var = numeric(0)))
  data.frame(key = sub('^[^"]*"([^"]+)".*', "\\1", l), height = suppressWarnings(as.numeric(sub('.*"height": *([^,]+).*', "\\1", l))),
             var = suppressWarnings(as.numeric(ifelse(grepl('"var"', l), sub('.*"var": *([^,]+).*', "\\1", l), NA))), stringsAsFactors = FALSE) }

# ---- 3. tile by tile ---------------------------------------------------------------------------------------------------
for (ti in seq_len(nrow(todo))) { tile <- todo$tile[ti]; hh <- h[h$tile == tile, ]; ff <- fl[fl$tile == tile, ]; t0 <- Sys.time()
  cat(sprintf("tile %d of %d: %s (%d homes, %.1f GB to download) ...\n", ti, nrow(todo), tile, nrow(hh), todo$mb[ti] / 1024))
  outl <- ff[ff$part != "heights", ]; fgbs <- character(0); bad <- FALSE
  for (k in seq_len(nrow(outl))) { src <- file.path(tdir, paste0(tile, ".outline", k, ".geojson")); fgb <- sub("geojson$", "fgb", src)
    if (!file.exists(fgb)) { if (!fetch(outl$repo[k], outl$path[k], src, outl$size[k])) { bad <- TRUE; break }; if (!to_fgb(src, fgb)) { bad <- TRUE; break }; unlink(c(src, paste0(src, ".ok"))) }
    fgbs <- c(fgbs, fgb) }
  jf <- file.path(tdir, paste0(tile, ".json")); hp <- ff[ff$part == "heights", ]
  if (bad || !fetch(REPO, hp$path[1], jf, hp$size[1])) next
  bnd <- tl[tl$tile == tile, ][1, ]; unknown <- FALSE
  for (f in fgbs) { LAYOUT[[f]] <- layout_of(f, bnd); lo <- LAYOUT[[f]]; if (lo$mode == "unknown") unknown <- TRUE
    cat(sprintf("  outline file %s: %s buildings; declared coordinate system %s; coordinates read as: %s (first building at %.4f, %.4f)\n", basename(f), format(lo$n, big.mark = ","), lo$declared, lo$mode, lo$first[1], lo$first[2])) }
  if (unknown) { cat("  the coordinates of an outline file could not be placed inside the tile; the tile is skipped and its files are kept in", tdir, "\n"); next }
  nb <- lapply(seq_len(nrow(hh)), function(i) { r <- do.call(rbind, lapply(fgbs, near, lat = hh$lat[i], lon = hh$lon[i])); if (is.null(r)) NULL else cbind(location_id = hh$location_id[i], r) })
  nb <- do.call(rbind, nb)
  cat(sprintf("  buildings found near %d of %d homes after %.0f min; reading heights for %d buildings ...\n", if (is.null(nb)) 0L else length(unique(nb$location_id)), nrow(hh), as.numeric(difftime(Sys.time(), t0, units = "mins")), if (is.null(nb)) 0L else length(unique(nb$key[nb$dist <= HOOD]))))
  ht <- if (is.null(nb)) NULL else heights_for(jf, nb$key[nb$dist <= HOOD])
  if (!is.null(nb)) { nb$height <- ht$height[match(nb$key, ht$key)]; nb$height[!is.finite(nb$height) | nb$height <= 0] <- NA }
  res <- do.call(rbind, lapply(seq_len(nrow(hh)), function(i) { z <- if (is.null(nb)) NULL else nb[nb$location_id == hh$location_id[i], ]
    o <- data.frame(location_id = hh$location_id[i], gba_n_buildings_100m = 0, gba_pct_with_height_100m = NA, gba_own_dist_m = NA, gba_own_source = NA, gba_height_m = NA, gba_area_m2 = NA,
                    gba_median_height_100m = NA, gba_weighted_height_100m = NA, gba_max_height_100m = NA)
    if (is.null(z) || !nrow(z)) return(o); k <- z$dist <= HOOD; o$gba_n_buildings_100m <- sum(k); o$gba_pct_with_height_100m <- if (any(k)) round(100 * mean(!is.na(z$height[k]))) else NA
    kk <- k & !is.na(z$height); if (any(kk)) { o$gba_median_height_100m <- round(median(z$height[kk]), 1); o$gba_weighted_height_100m <- round(sum(z$height[kk] * z$area[kk]) / sum(z$area[kk]), 1); o$gba_max_height_100m <- round(max(z$height[kk]), 1) }
    j <- which.min(z$dist); if (z$dist[j] <= OWN_MAX) { o$gba_own_dist_m <- round(z$dist[j], 1); o$gba_own_source <- z$source[j]; o$gba_height_m <- round(z$height[j], 1); o$gba_area_m2 <- round(z$area[j]) }
    o }))
  if (few(res)) {
    cat(sprintf("  own building found for %d of %d homes and a height for %d, so nothing was saved for this tile and its files are kept in %s\n", sum(!is.na(res$gba_own_dist_m)), nrow(res), sum(!is.na(res$gba_height_m)), tdir)); next }
  write.csv(res, file.path(pdir, paste0(tile, ".csv")), row.names = FALSE); unlink(c(fgbs, jf, paste0(jf, ".ok")))
  cat(sprintf("  done in %.0f min: own building found for %d of %d homes, with a height for %d; %d%% of buildings within 100 m have a height\n", as.numeric(difftime(Sys.time(), t0, units = "mins")),
              sum(!is.na(res$gba_own_dist_m)), nrow(res), sum(!is.na(res$gba_height_m)), if (is.null(nb)) 0L else round(100 * mean(!is.na(nb$height[nb$dist <= HOOD]))))) }

# ---- 4. summary and check against the heights from script 40 ----------------------------------------------------------
fs <- list.files(pdir, "\\.csv$", full.names = TRUE); if (!length(fs)) stop("no tiles were processed")
a <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE)); write.csv(a, file.path(odir, "home_gba_height.csv"), row.names = FALSE)
x <- merge(h[, c("location_id", "height_m", "median_height_100m", "area_m2")], a, by = "location_id"); md <- function(v) if (sum(is.finite(v)) >= 5) round(median(v, na.rm = TRUE), 1) else NA
t1 <- data.frame(european_homes = nrow(h), homes_in_tiles_done = nrow(x), pct_own_building_found = round(100 * mean(!is.na(x$gba_own_dist_m))), pct_with_own_height = round(100 * mean(!is.na(x$gba_height_m))),
                 pct_with_own_height_script_40 = round(100 * mean(!is.na(x$height_m))), pct_with_surrounding_height = round(100 * mean(!is.na(x$gba_median_height_100m))), pct_with_surrounding_height_script_40 = round(100 * mean(!is.na(x$median_height_100m))),
                 median_own_height_m = md(x$gba_height_m), median_surrounding_height_m = md(x$gba_median_height_100m), median_buildings_within_100m = md(x$gba_n_buildings_100m))
cat("\n1. GlobalBuildingAtlas heights at European homes:\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "gba_summary.csv"), row.names = FALSE)
src <- table(ifelse(is.na(x$gba_own_source), "no building within 30 m", ifelse(grepl("^osm", x$gba_own_source), "OpenStreetMap", ifelse(grepl("^ms", x$gba_own_source), "Microsoft", "atlas's own outlines"))))
cat("\n   Source of the home's own outline:\n"); print(src)
cmp <- function(lab, u, v) { k <- is.finite(u) & is.finite(v); if (sum(k) < 10) return(NULL)
  data.frame(measure = lab, homes_with_both = sum(k), median_script_40 = md(v[k]), median_gba = md(u[k]), median_difference_gba_minus_40 = md(u[k] - v[k]), pct_within_3m = round(100 * mean(abs(u[k] - v[k]) <= 3)), spearman = round(cor(u[k], v[k], method = "spearman"), 2)) }
t2 <- rbind(cmp("own building height (m)", x$gba_height_m, x$height_m), cmp("median height within 100 m (m)", x$gba_median_height_100m, x$median_height_100m), cmp("own footprint area (m2)", x$gba_area_m2, x$area_m2))
if (!is.null(t2)) { cat("\n2. Agreement with the heights and footprints already in use (script 40), homes that have both:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "gba_vs_script40.csv"), row.names = FALSE) } else cat("\n2. Too few homes with both sources so far to compare.\n")
cat("\nFiles in", odir, "\n"); options(op)
