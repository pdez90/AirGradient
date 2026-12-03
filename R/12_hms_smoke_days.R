# =============================================================================
# NOAA HMS smoke days for every AirGradient site in North America
#
# For each site and each day it was reporting, records whether the site sat
# under an HMS smoke plume and the densest plume class:
#   hms = 0 none, 1 light, 2 medium, 3 heavy
# HMS (Hazard Mapping System) analysts draw smoke polygons from GOES/polar
# satellite imagery each day; daily shapefiles since 2005:
#   https://satepsanone.nesdis.noaa.gov/pub/FIRE/web/HMS/Smoke_Polygons/Shapefile/YYYY/MM/hms_smokeYYYYMMDD.zip
# Fields: Satellite, Start, End, Density (Light/Medium/Heavy; numeric 5/16/27
# in some older files). CRS WGS84. HMS shows smoke anywhere in the column, not
# necessarily at the surface: pair it with outdoor PM2.5 (next script) before
# calling a day a surface smoke day, as Childs et al. (2022) do.
#
# Input : ag_sites.csv (all indoor and outdoor sites with coordinates)
# Output: hms/zip/hms_smokeYYYYMMDD.zip   cached daily files (reruns skip)
#         hms/hms_site_day.csv.gz          location_id, location_type, date, hms
#         hms/hms_missing_days.txt         dates with no HMS file
# Needs the sf package (installed on first run). ~1,700 daily files from 2022;
# the first run downloads them (a few hundred MB), later runs reuse the cache.
# =============================================================================

if (!requireNamespace("sf", quietly = TRUE)) install.packages("sf", repos = "https://cloud.r-project.org")
suppressPackageStartupMessages(library(sf))
invisible(suppressMessages(sf_use_s2(FALSE)))                       # planar point-in-polygon; HMS polygons are often not s2-valid

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)
hdir <- file.path(rdir, "hms"); zdir <- file.path(hdir, "zip")
dir.create(zdir, recursive = TRUE, showWarnings = FALSE)
start_date <- as.Date("2022-01-01")    # first indoor sensors in North America appear in 2022

# ---- sites (HMS covers North America only) -----------------------------------------------------
sites <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
sites <- subset(sites, !is.na(lat) & !is.na(lon) & lat >= 10 & lat <= 75 & lon >= -170 & lon <= -50)
sites$d0 <- pmax(as.Date(substr(sites$first_utc, 1, 10)), start_date)
sites$d1 <- as.Date(substr(sites$last_utc, 1, 10))
sites <- sites[sites$d1 >= sites$d0, ]
pts <- st_as_sf(sites, coords = c("lon", "lat"), crs = 4326)
cat("Sites in North America:", nrow(sites), "(indoor", sum(sites$location_type == "Indoor"),
    "| outdoor", sum(sites$location_type == "Outdoor"), ")\n")

days <- seq(min(sites$d0), max(sites$d1), by = "day")
cat("Days:", format(min(days)), "to", format(max(days)), "(", length(days), ")\n\n")

dens_code <- function(x) {
  x <- trimws(tolower(as.character(x)))
  out <- ifelse(x %in% c("light", "5", "5.0"), 1,
         ifelse(x %in% c("medium", "16", "16.0"), 2,
         ifelse(x %in% c("heavy", "27", "27.0"), 3, NA)))
  out[is.na(out)] <- 1                 # smoke present, density unknown -> light
  out
}

res <- vector("list", length(days)); missing_days <- character(0)
for (k in seq_along(days)) {
  d <- days[k]; ymd <- format(d, "%Y%m%d")
  act <- which(sites$d0 <= d & sites$d1 >= d)
  if (!length(act)) next
  zf <- file.path(zdir, paste0("hms_smoke", ymd, ".zip"))
  if (!file.exists(zf) || file.size(zf) < 100) {
    url <- sprintf("https://satepsanone.nesdis.noaa.gov/pub/FIRE/web/HMS/Smoke_Polygons/Shapefile/%s/%s/hms_smoke%s.zip",
                   format(d, "%Y"), format(d, "%m"), ymd)
    code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "120", "-w", shQuote("%{http_code}"),
                                               "-o", shQuote(zf), shQuote(url)), stdout = TRUE))
    if (!identical(tail(code, 1), "200")) { unlink(zf); missing_days <- c(missing_days, ymd); next }
    Sys.sleep(0.3)
  }
  td <- file.path(tempdir(), ymd); dir.create(td, showWarnings = FALSE)
  ok <- tryCatch({ unzip(zf, exdir = td); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
  shp <- if (ok) list.files(td, pattern = "\\.shp$", full.names = TRUE, recursive = TRUE)[1] else NA
  poly <- if (!is.na(shp)) tryCatch(st_read(shp, quiet = TRUE), error = function(e) NULL) else NULL
  unlink(td, recursive = TRUE)
  h <- numeric(length(act))
  if (!is.null(poly) && nrow(poly)) {
    if (is.na(st_crs(poly))) st_crs(poly) <- 4326
    poly <- st_make_valid(st_transform(poly, 4326))
    dcol <- grep("^density$", names(poly), ignore.case = TRUE, value = TRUE)[1]
    dc <- if (is.na(dcol)) rep(1, nrow(poly)) else dens_code(poly[[dcol]])
    hits <- suppressMessages(st_intersects(pts[act, ], poly))   # silence the planar-geometry note
    h <- vapply(hits, function(ix) if (length(ix)) max(dc[ix]) else 0, numeric(1))
  } else if (!ok) missing_days <- c(missing_days, ymd)
  res[[k]] <- data.frame(location_id = sites$location_id[act], location_type = sites$location_type[act],
                         date = d, hms = as.integer(h))
  if (k %% 30 == 0 || k == length(days))
    cat(sprintf("%s  day %4d/%d  active sites %5d  under smoke today %4d\n",
                format(d), k, length(days), length(act), sum(h > 0)))
}

out <- do.call(rbind, res)
gz <- gzfile(file.path(hdir, "hms_site_day.csv.gz"), "w"); write.csv(out, gz, row.names = FALSE); close(gz)
writeLines(missing_days, file.path(hdir, "hms_missing_days.txt"))

# ---- summary ------------------------------------------------------------------------------------------
cat("\nSite-days:", nrow(out), "| days with no HMS file:", length(missing_days), "\n")
cat("\nShare of site-days by HMS density (%):\n")
print(round(100 * prop.table(table(out$location_type, factor(out$hms, 0:3,
      c("none", "light", "medium", "heavy"))), 1), 1))
ind <- out[out$location_type == "Indoor", ]
per <- aggregate(cbind(days = 1, smoke = hms > 0, med_heavy = hms >= 2) ~ location_id, ind, sum)
cat("\nIndoor sensors:", nrow(per), "| with >= 1 smoke day:", sum(per$smoke > 0),
    "| with >= 1 medium/heavy day:", sum(per$med_heavy > 0),
    "| with >= 5 medium/heavy days:", sum(per$med_heavy >= 5), "\n")
top <- aggregate(cbind(indoor_sensors_under_medium_heavy = hms >= 2) ~ date, ind, sum)
top <- head(top[order(-top$indoor_sensors_under_medium_heavy), ], 15)
cat("\nDates with the most indoor sensors under medium/heavy smoke:\n"); print(top, row.names = FALSE)
