# =============================================================================
# How many AirGradient sites are near US regulatory PM2.5 monitors?
#
# Uses EPA's AQS monitor listing (aqs_monitors.zip, updated regularly):
#   https://aqs.epa.gov/aqsweb/airdata/aqs_monitors.zip
# and R/ag_sites.csv (one row per AirGradient location: type, first/last hour,
# hours of data, lat/lon), built from the hourly Parquet files.
#
# Output:
#   R/ag_ref_nearest.csv  - every US AirGradient site with its nearest
#                           active PM2.5 monitor(s) and distance
#   console summary       - counts by distance band, site type, monitor class
#
# Base R only (no packages needed).
# =============================================================================

root <- path.expand("~/Downloads/AirGradient")      # change if you move it
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)

# ---- 1. EPA monitor listing ----------------------------------------------------
zip_path <- file.path(rdir, "aqs_monitors.zip")
if (!file.exists(zip_path)) {
  options(timeout = 600)
  download.file("https://aqs.epa.gov/aqsweb/airdata/aqs_monitors.zip",
                zip_path, mode = "wb")
}
csv_name <- grep("\\.csv$", unzip(zip_path, list = TRUE)$Name, value = TRUE)[1]
mon <- read.csv(unz(zip_path, csv_name), colClasses = "character",
                check.names = FALSE)
names(mon) <- gsub("[^a-z0-9]+", "_", tolower(names(mon)))   # e.g. last_sample_date

# PM2.5 parameters:
#   88101 = PM2.5 FRM/FEM (regulatory; includes continuous FEMs like T640/BAM)
#   88502 = PM2.5 non-FRM/FEM ("acceptable" continuous, AirNow-reported)
mon <- subset(mon, parameter_code %in% c("88101", "88502"))
mon$lat <- as.numeric(mon$latitude)
mon$lon <- as.numeric(mon$longitude)
mon$last_sample <- as.Date(mon$last_sample_date)

# Keep monitors still sampling when AirGradient data exist (2023 onward
# covers >95% of AirGradient site-hours; change if you want earlier overlap)
mon <- subset(mon, !is.na(lat) & !is.na(last_sample) &
                   last_sample >= as.Date("2023-01-01"))

# Continuous (hourly) vs filter-based (24-h) instrument, from the method name.
# Only continuous monitors are useful for hourly comparisons.
# Order matters: TEOM/FDMS method names contain "Gravimetric" but are
# continuous; "Met One E-SEQ-FRM" contains "Met One" but is a filter sampler.
cont_pat <- "TEOM|FDMS|1405|T640|BAM|Beta Attenuation|GRIMM|SHARP|5030|Broadband spectroscopy"
neph_pat <- "Nephelometry|SURROGATE"
filt_pat <- "Sequential|Model 2000|E-SEQ|E-FRM|IMPROVE|PQ200|SASS|Wilbur|Partisol|Low-Volume|Gravimetric"
m <- mon$last_method
mon$method_class <- ifelse(grepl(cont_pat, m, ignore.case = TRUE), "continuous",
                    ifelse(grepl(neph_pat, m, ignore.case = TRUE), "nephelometer (hourly, surrogate)",
                    ifelse(grepl(filt_pat, m, ignore.case = TRUE), "filter (24-h)",
                           "other/unknown")))
# To check: print(sort(table(paste(mon$method_class, "|", mon$last_method)), decreasing = TRUE))

# One row per monitor (site + parameter + POC)
mon$monitor_id <- paste(mon$state_code, mon$county_code, mon$site_number,
                        mon$parameter_code, mon$poc, sep = "-")
mon$site_id <- paste(mon$state_code, mon$county_code, mon$site_number, sep = "-")
mon <- mon[!duplicated(mon$monitor_id), ]

cat("Active PM2.5 monitors (last sample >= 2023):", nrow(mon), "at",
    length(unique(mon$site_id)), "sites\n")
print(table(mon$parameter_code, mon$method_class))

# ---- 2. AirGradient sites in the US ---------------------------------------------
ag <- read.csv(file.path(rdir, "ag_sites.csv"))
ag <- subset(ag, !is.na(lat) & !is.na(lon) & abs(lat) <= 90 & abs(lon) <= 180)
# US incl. Alaska, Hawaii, Puerto Rico (generous boxes; refine with sf if needed)
in_box <- function(la, lo, s, n, w, e) la >= s & la <= n & lo >= w & lo <= e
ag$us <- with(ag,
  in_box(lat, lon, 24.4, 49.5, -125, -66.8) |            # CONUS
  in_box(lat, lon, 51,   71.5, -170, -129)  |            # Alaska
  in_box(lat, lon, 18.8, 22.4, -160.5, -154.7) |         # Hawaii
  in_box(lat, lon, 17.8, 18.6, -67.4, -65.2))            # Puerto Rico
# CONUS box includes slivers of Canada/Mexico; drop sites > 50 km from any
# US monitor below if that matters for you.
ag <- subset(ag, us)
cat("\nAirGradient sites in US boxes:", nrow(ag), "\n")
print(table(ag$location_type))

# ---- 3. Nearest monitors (haversine) ---------------------------------------------
hav_m <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 +
       cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371000 * asin(pmin(1, sqrt(a)))
}

nearest <- function(i, m) {
  d <- hav_m(ag$lat[i], ag$lon[i], m$lat, m$lon)
  j <- which.min(d)
  c(dist_m = d[j], idx = j)
}

mon_cont <- subset(mon, method_class == "continuous")
res <- lapply(seq_len(nrow(ag)), function(i) {
  a <- nearest(i, mon)
  b <- nearest(i, mon_cont)
  data.frame(
    nearest_any_m      = a[["dist_m"]],
    nearest_any_site   = mon$site_id[a[["idx"]]],
    nearest_any_method = mon$last_method[a[["idx"]]],
    nearest_cont_m      = b[["dist_m"]],
    nearest_cont_site   = mon_cont$site_id[b[["idx"]]],
    nearest_cont_param  = mon_cont$parameter_code[b[["idx"]]],
    nearest_cont_method = mon_cont$last_method[b[["idx"]]],
    nearest_cont_last   = as.character(mon_cont$last_sample[b[["idx"]]]))
})
out <- cbind(ag, do.call(rbind, res))
out$record_days <- as.numeric(difftime(as.POSIXct(out$last_utc, tz = "UTC"),
                                       as.POSIXct(out$first_utc, tz = "UTC"),
                                       units = "days"))

write.csv(out, file.path(rdir, "ag_ref_nearest.csv"), row.names = FALSE)

# ---- 4. Summary ---------------------------------------------------------------
bands <- c(0, 100, 500, 1000, 2000, 5000, 10000, Inf)
lab   <- c("<=100 m", "100-500 m", "0.5-1 km", "1-2 km", "2-5 km", "5-10 km", ">10 km")
out$band_cont <- cut(out$nearest_cont_m, bands, lab, right = TRUE, include.lowest = TRUE)
out$band_any  <- cut(out$nearest_any_m,  bands, lab, right = TRUE, include.lowest = TRUE)

cat("\nNearest CONTINUOUS (hourly) PM2.5 monitor, by AirGradient site type:\n")
print(addmargins(table(out$band_cont, out$location_type)))

cat("\nNearest ANY active PM2.5 monitor (incl. 24-h filter):\n")
print(addmargins(table(out$band_any, out$location_type)))

cat("\nCumulative: outdoor sites within X of a continuous monitor\n")
od <- subset(out, location_type == "Outdoor")
for (x in c(100, 500, 1000, 2000, 5000)) {
  cat(sprintf("  <= %5d m: %4d sites | with >= 1 yr of data: %4d\n", x,
              sum(od$nearest_cont_m <= x),
              sum(od$nearest_cont_m <= x & od$record_days >= 365)))
}

# Monitors shared by several AirGradient sites (useful for clustering)
cat("\nContinuous monitor sites with >= 1 outdoor AirGradient site within 1 km:",
    length(unique(od$nearest_cont_site[od$nearest_cont_m <= 1000])), "\n")
