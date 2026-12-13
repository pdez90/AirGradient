# 37_wind.R
# Daily wind speed and direction for every home in the smoke + heat analysis, and a first use of it:
# does more outdoor PM2.5 get indoors on windier days?
#
# Wind comes from the NCEP-DOE Reanalysis 2 (daily mean 10 m wind on a global grid of about 1.9 degrees), downloaded as
# whole-globe yearly files from NOAA PSL. Nothing about the homes is sent anywhere: the files are global, and each home
# is matched to its grid cell on this computer. The grid is coarse, so this is regional wind, not wind at the house.
#
#   wind speed (m/s)      = sqrt(u^2 + v^2)
#   wind direction (deg)  = direction the wind blows FROM (0 = north, 90 = east)
#   indoor PM2.5 = home + b1 outdoor PM2.5 + b2 (outdoor PM2.5 - 10) x (wind speed - 3) + b3 wind speed
#   b2 > 0 means a larger share of outdoor PM2.5 gets indoors on windier days (leakier homes, or more open windows).
#
# Needs the R package ncdf4:  install.packages("ncdf4", repos = "https://cloud.r-project.org")
# Inputs : smoke_heat/home_day.csv.gz (32), ag_sites.csv (coordinates, used only on this computer)
# Outputs: data/derived/wind/{uwnd,vwnd}.10m.gauss.<year>.nc (downloads), data/derived/wind/home_day_wind.csv.gz,
#          data/derived/wind/wind_models.csv

if (!requireNamespace("ncdf4", quietly = TRUE)) stop('Please install ncdf4 first:  install.packages("ncdf4", repos = "https://cloud.r-project.org")')
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
wdir <- file.path(rdir, "wind"); dir.create(wdir, showWarnings = FALSE)
op <- options(width = 200, timeout = 1800)
base <- "https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis2/Dailies/gaussian_grid"
years <- 2022:2026

# ---- 1. download the yearly files (about 20 MB each); a year that is not published yet is skipped ----
for (v in c("uwnd", "vwnd")) for (y in years) {
  f <- file.path(wdir, sprintf("%s.10m.gauss.%d.nc", v, y))
  if (file.exists(f) && file.size(f) > 1e6) next
  url <- sprintf("%s/%s.10m.gauss.%d.nc", base, v, y)
  code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "900", "-w", shQuote("%{http_code}"), "-o", shQuote(f), shQuote(url)), stdout = TRUE, stderr = TRUE))
  if (identical(tail(code, 1), "200") && file.exists(f) && file.size(f) > 1e6) cat(sprintf("  %s %d: downloaded (%.0f MB)\n", v, y, file.size(f) / 1e6))
  else { unlink(f); cat(sprintf("  %s %d: not downloaded (%s)\n      %s\n", v, y, paste(code, collapse = " "), url)) }
}
have <- years[file.exists(file.path(wdir, sprintf("uwnd.10m.gauss.%d.nc", years))) & file.exists(file.path(wdir, sprintf("vwnd.10m.gauss.%d.nc", years)))]
if (!length(have)) stop("no wind files could be downloaded - check the internet connection and run again")
cat("Years with wind files:", paste(have, collapse = ", "), "\n")

# ---- 2. homes and their grid cells (on this computer only) ------------------------------------
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)
d <- d[d$rgroup %in% c("North America", "Europe"), ]
d$date <- as.Date(d$date)
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
homes <- s[s$location_id %in% unique(d$location_id) & !is.na(s$lat), ]
homes$lat <- as.numeric(homes$lat); homes$lon <- as.numeric(homes$lon)

read_var <- function(v, y) {
  nc <- ncdf4::nc_open(file.path(wdir, sprintf("%s.10m.gauss.%d.nc", v, y))); on.exit(ncdf4::nc_close(nc))
  vn <- intersect(c(v, names(nc$var)), names(nc$var))[1]                         # data variable (uwnd / vwnd)
  dn <- sapply(nc$var[[vn]]$dim, function(x) x$name)
  if (!all(c("lon", "lat", "time") %in% names(nc$dim))) stop("unexpected dimension names: ", paste(names(nc$dim), collapse = ", "), ". Please paste this message to Claude.")
  lon <- nc$dim$lon$vals; lat <- nc$dim$lat$vals
  tu <- nc$dim$time$units; tv <- nc$dim$time$vals
  origin <- as.Date(sub(".*since\\s+([0-9]{4}-[0-9]{1,2}-[0-9]{1,2}).*", "\\1", tu))
  dates <- origin + if (grepl("^hours", tu)) tv / 24 else if (grepl("^days", tu)) tv else stop("unexpected time units: ", tu)
  a <- ncdf4::ncvar_get(nc, vn)                                                  # scale and offset are applied by ncdf4; the single height level is dropped
  if (!identical(dim(a), c(length(lon), length(lat), length(dates))))
    stop("unexpected layout in ", v, " ", y, ": dimensions ", paste(dn, collapse = " x "), " = ", paste(dim(a), collapse = " x "), ". Please paste this message to Claude.")
  list(a = a, lon = lon, lat = lat, dates = as.Date(floor(as.numeric(dates)), origin = "1970-01-01"))
}
wind <- do.call(rbind, lapply(have, function(y) {
  U <- read_var("uwnd", y); V <- read_var("vwnd", y)
  if (y == have[1]) cat(sprintf("Grid: %d x %d cells, longitude %.1f to %.1f, latitude %.1f to %.1f; %d days in %d\n",
                                length(U$lon), length(U$lat), min(U$lon), max(U$lon), min(U$lat), max(U$lat), length(U$dates), y))
  hl <- if (max(U$lon) > 180) homes$lon %% 360 else homes$lon
  ix <- sapply(hl, function(x) { dd <- abs(U$lon - x); which.min(pmin(dd, 360 - dd)) }); iy <- sapply(homes$lat, function(x) which.min(abs(U$lat - x)))
  cell <- unique(data.frame(ix, iy))
  out <- do.call(rbind, lapply(seq_len(nrow(cell)), function(k) data.frame(ix = cell$ix[k], iy = cell$iy[k], date = U$dates, u = U$a[cell$ix[k], cell$iy[k], ], v = V$a[cell$ix[k], cell$iy[k], ])))
  merge(data.frame(location_id = homes$location_id, ix, iy), out, by = c("ix", "iy"))[, c("location_id", "date", "u", "v")]
}))
wind$wind_speed <- round(sqrt(wind$u^2 + wind$v^2), 2)
wind$wind_from_deg <- round((atan2(-wind$u, -wind$v) * 180 / pi) %% 360, 0)
wind$u <- round(wind$u, 2); wind$v <- round(wind$v, 2)
gz <- gzfile(file.path(wdir, "home_day_wind.csv.gz"), "w"); write.csv(wind, gz, row.names = FALSE); close(gz)
cat(sprintf("Wind for %s home-days in %d homes; median speed %.1f m/s (IQR %.1f-%.1f)\n", format(nrow(wind), big.mark = ","), length(unique(wind$location_id)),
            median(wind$wind_speed, na.rm = TRUE), quantile(wind$wind_speed, .25, na.rm = TRUE), quantile(wind$wind_speed, .75, na.rm = TRUE)))

# ---- 3. does more outdoor PM2.5 get indoors on windier days? -----------------------------------
d <- merge(d, wind[, c("location_id", "date", "wind_speed")], by = c("location_id", "date"))
d$mo <- as.integer(format(d$date, "%m")); d$season <- ifelse(d$mo %in% 5:9, "warm season (May-Sep)", ifelse(d$mo %in% c(11, 12, 1, 2, 3), "cold season (Nov-Mar)", NA))
fe <- function(df, y, xs) {
  df <- df[complete.cases(df[, c(y, xs)]), ]
  keep <- names(which(table(df$location_id) >= 20)); df <- df[df$location_id %in% keep, ]
  if (length(keep) < 20) return(NULL)
  dm <- function(v) v - ave(v, df$location_id)
  X <- sapply(xs, function(v) dm(df[[v]])); Y <- dm(df[[y]])
  XtXi <- solve(crossprod(X)); b <- as.vector(XtXi %*% crossprod(X, Y)); u <- as.vector(Y - X %*% b)
  S <- rowsum(X * u, df$location_id); G <- nrow(S); N <- nrow(X)
  V <- XtXi %*% crossprod(S) %*% XtXi * (G / (G - 1)) * ((N - 1) / (N - ncol(X) - G))
  data.frame(term = xs, estimate = round(b, 4), se = round(sqrt(diag(V)), 4), p = signif(2 * pnorm(-abs(b / sqrt(diag(V)))), 2), homes = G, days = N)
}
d$out_x_wind <- (d$out_ref - 10) * (d$wind_speed - 3)
res <- do.call(rbind, lapply(c("North America", "Europe"), function(r) do.call(rbind, lapply(c("warm season (May-Sep)", "cold season (Nov-Mar)"), function(se) {
  x <- fe(d[d$rgroup == r & !is.na(d$season) & d$season == se, ], "in_pm", c("out_ref", "out_x_wind", "wind_speed"))
  if (is.null(x)) NULL else cbind(region = r, season = se, x) }))))
res$term <- c(out_ref = "share of outdoor PM2.5 indoors at 3 m/s", out_x_wind = "change in that share per 1 m/s more wind", wind_speed = "indoor PM2.5 per 1 m/s (at 10 ug/m3 outdoors)")[res$term]
write.csv(res, file.path(wdir, "wind_models.csv"), row.names = FALSE)
cat("\nIndoor PM2.5 on outdoor PM2.5 and wind speed (each home its own intercept; SEs clustered by home):\n"); print(res, row.names = FALSE)
cat("\nFiles in", wdir, "\n")
options(op)
