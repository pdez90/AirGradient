# =============================================================================
# Fire influence for every AirGradient site OUTSIDE North America (NASA FIRMS)
#
# NOAA HMS (script 12) covers North America only. Elsewhere, smoke days are built
# from VIIRS (S-NPP) active-fire detections, then confirmed at the ground in
# script 21 with the same outdoor PM2.5 anomaly test used for HMS (Childs 2022).
#
#   fire influence (site, UTC day) = total fire radiative power (FRP, MW) of
#   VIIRS detections within 100 km and within 300 km of the site that day
#   (vegetation fires only, low-confidence detections dropped)
#   fire_class 0 none (< 50 MW within 300 km), 1 light (50-500), 2 medium
#   (500-2,500), 3 heavy (>= 2,500) - an HMS-like light/medium/heavy scale.
#   Thresholds are first guesses: the script prints the FRP distribution so
#   they can be revisited. Long-range smoke (e.g. Canadian smoke over Europe)
#   is NOT captured by local fires; the PM anomaly test in script 21 still flags
#   those days as "PM anomaly, no local fire".
#
# FIRMS area API: /api/area/csv/[MAP_KEY]/[SOURCE]/[w,s,e,n]/[DAYS 1-5]/[START DATE]
# key in R/firms_key.txt. Standard-processing archive (VIIRS_SNPP_SP) where
# available, near-real-time (VIIRS_SNPP_NRT) after that. Each 5-day request is
# aggregated straight away to 0.25-degree cells and cached in
# data/derived/firms/cache/<region>_<date>.csv.gz, so reruns only fetch what is new.
# Regions (only those containing AirGradient sites are requested):
#   Europe, Southeast Asia, South Asia, East Asia, Central Asia, Oceania
#   (Africa / Middle East / Latin America are optional - set include_all <- TRUE;
#    African dry-season fire counts make those requests very large).
# Outputs: data/derived/firms/fire_site_day.csv.gz  location_id, date, frp_100km,
#          frp_300km, n_300km, fire_class  (site-days with any fire within 300 km)
#          data/derived/firms/coverage.csv      dates and regions downloaded
# Needs DBI + duckdb.
# =============================================================================

library(DBI)
root  <- path.expand("~/Downloads/AirGradient")
rdir  <- file.path(root, "data", "derived")
fdir  <- file.path(rdir, "firms"); cache <- file.path(fdir, "cache")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
key   <- trimws(readLines(file.path(root, "R", "firms_key.txt"), warn = FALSE)[1])
start_date  <- as.Date("2022-01-01")
include_all <- FALSE
boxes <- data.frame(
  region = c("Europe", "SoutheastAsia", "SouthAsia", "EastAsia", "CentralAsia", "Oceania",
             "Africa", "MiddleEast", "LatinAmerica"),
  w = c(-12, 92, 60, 100, 46, 110, -20, 30, -120), s = c(34, -12, 5, 25, 37, -48, -36, 12, -56),
  e = c(35, 128, 92, 147, 92, 180, 52, 60, -30),   n = c(63, 25, 37, 47, 56, -8, 12, 37, 15))
if (!include_all) boxes <- boxes[1:6, ]

sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)
s  <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
s  <- merge(s[, c("location_id", "lat", "lon", "first_utc", "last_utc")], sa[, c("location_id", "country", "region")])
s  <- s[!(s$country %in% c("USA", "Canada", "Mexico")) & !is.na(s$lat), ]
inbox <- function(b) s$lon >= b$w + 3 & s$lon <= b$e - 3 & s$lat >= b$s + 3 & s$lat <= b$n - 3
boxes$sites <- sapply(seq_len(nrow(boxes)), function(i) sum(inbox(boxes[i, ])))
boxes <- boxes[boxes$sites >= 5, ]
end_date <- min(Sys.Date() - 1, as.Date(max(substr(s$last_utc, 1, 10))))
cat("Sites outside North America:", nrow(s), "\n"); print(boxes, row.names = FALSE)

# ---- archive availability ----------------------------------------------------------------------------------
avail <- tryCatch(read.csv(sprintf("https://firms.modaps.eosdis.nasa.gov/api/data_availability/csv/%s/VIIRS_SNPP_SP", key)),
                  error = function(e) NULL)
sp_max <- if (!is.null(avail) && "max_date" %in% names(avail)) as.Date(avail$max_date[1]) else Sys.Date() - 120
cat("VIIRS_SNPP_SP archive available to", format(sp_max), "- near-real-time after that\n\n")

# ---- download in 5-day chunks, aggregate to 0.25-degree cells --------------------------------------------------
starts <- seq(start_date, end_date, by = 5)
jobs <- expand.grid(d = starts, r = seq_len(nrow(boxes)))
n_new <- 0
for (k in seq_len(nrow(jobs))) {
  b <- boxes[jobs$r[k], ]; d <- jobs$d[k]
  cf <- file.path(cache, sprintf("%s_%s.csv.gz", b$region, format(d)))
  if (file.exists(cf)) next
  src <- if (d + 4 <= sp_max) "VIIRS_SNPP_SP" else "VIIRS_SNPP_NRT"
  url <- sprintf("https://firms.modaps.eosdis.nasa.gov/api/area/csv/%s/%s/%g,%g,%g,%g/5/%s", key, src, b$w, b$s, b$e, b$n, format(d))
  tf <- tempfile(fileext = ".csv"); ok <- FALSE
  for (attempt in 1:4) {
    code <- suppressWarnings(system2("curl", c("-sS", "--max-time", "600", "-w", shQuote("%{http_code}"), "-o", shQuote(tf), shQuote(url)),
                                     stdout = TRUE, stderr = TRUE))
    first <- if (file.exists(tf)) readLines(tf, n = 1, warn = FALSE) else ""
    if (identical(tail(code, 1), "200") && length(first) && grepl("^latitude", first[1])) { ok <- TRUE; break }
    msg <- if (length(first)) substr(first[1], 1, 120) else ""
    wait <- if (grepl("limit|exceed", msg, ignore.case = TRUE) || identical(tail(code, 1), "429")) 600 else 30
    message(sprintf("  %s %s: HTTP %s %s - waiting %d s", b$region, format(d), tail(code, 1), msg, wait)); Sys.sleep(wait)
  }
  if (!ok) { message("  giving up on ", b$region, " ", format(d)); next }
  x <- tryCatch(read.csv(tf, stringsAsFactors = FALSE), error = function(e) data.frame())
  unlink(tf)
  if (nrow(x)) {
    if ("type" %in% names(x)) x <- x[is.na(x$type) | x$type == 0, ]          # vegetation fires only
    x <- x[as.character(x$confidence) != "l", ]                                # drop low confidence
    x$cell_lat <- floor(x$latitude * 4) / 4 + 0.125; x$cell_lon <- floor(x$longitude * 4) / 4 + 0.125
    a <- if (nrow(x)) aggregate(cbind(frp = frp, n = 1) ~ cell_lat + cell_lon + acq_date, x, sum) else
      data.frame(cell_lat = numeric(0), cell_lon = numeric(0), acq_date = character(0), frp = numeric(0), n = numeric(0))
  } else a <- data.frame(cell_lat = numeric(0), cell_lon = numeric(0), acq_date = character(0), frp = numeric(0), n = numeric(0))
  a$source <- if (nrow(a)) src else character(0)
  gz <- gzfile(cf, "w"); write.csv(a, gz, row.names = FALSE); close(gz)
  n_new <- n_new + 1
  if (n_new %% 25 == 0) cat(sprintf("  %d new requests (%s %s, %d cells)\n", n_new, b$region, format(d), nrow(a)))
  Sys.sleep(1)
}

# ---- site-day fire influence ---------------------------------------------------------------------------------------
con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
fs <- list.files(cache, "\\.csv\\.gz$", full.names = TRUE); fs <- fs[file.size(fs) > 60]
q("CREATE TABLE cells AS
   SELECT cell_lat, cell_lon, CAST(acq_date AS DATE) AS date, max(frp) AS frp, max(n) AS n
   FROM read_csv([%s], header = true, union_by_name = true,
                 columns = {'cell_lat': 'DOUBLE', 'cell_lon': 'DOUBLE', 'acq_date': 'VARCHAR', 'frp': 'DOUBLE', 'n': 'DOUBLE', 'source': 'VARCHAR'})
   GROUP BY ALL", paste(sprintf("'%s'", fs), collapse = ","))
duckdb::duckdb_register(con, "sites_r", s[, c("location_id", "lat", "lon")])
q("CREATE TABLE sc AS
   WITH c AS (SELECT DISTINCT cell_lat, cell_lon FROM cells)
   SELECT s.location_id, c.cell_lat, c.cell_lon,
     2 * 6371 * asin(sqrt(pow(sin(radians(c.cell_lat - s.lat) / 2), 2) +
       cos(radians(s.lat)) * cos(radians(c.cell_lat)) * pow(sin(radians(c.cell_lon - s.lon) / 2), 2))) AS km
   FROM sites_r s JOIN c ON abs(c.cell_lat - s.lat) < 2.8 AND abs(c.cell_lon - s.lon) < 2.8 / greatest(cos(radians(s.lat)), 0.2)")
q("DELETE FROM sc WHERE km > 300")
fd <- dbGetQuery(con, "
  SELECT sc.location_id, cells.date,
    round(sum(cells.frp) FILTER (WHERE sc.km <= 100), 1) AS frp_100km,
    round(sum(cells.frp), 1) AS frp_300km, CAST(sum(cells.n) AS INTEGER) AS n_300km
  FROM sc JOIN cells USING (cell_lat, cell_lon) GROUP BY sc.location_id, cells.date")
cov <- dbGetQuery(con, "SELECT min(date) AS first, max(date) AS last, count(DISTINCT date) AS days, count(*) AS cell_days FROM cells")
dbDisconnect(con, shutdown = TRUE)

fd$frp_100km[is.na(fd$frp_100km)] <- 0
fd$fire_class <- cut(fd$frp_300km, c(-Inf, 50, 500, 2500, Inf), labels = FALSE, right = FALSE) - 1L
gz <- gzfile(file.path(fdir, "fire_site_day.csv.gz"), "w"); write.csv(fd, gz, row.names = FALSE); close(gz)
write.csv(data.frame(region = boxes$region, sites = boxes$sites, first = format(start_date), last = format(end_date),
                     sp_until = format(sp_max)), file.path(fdir, "coverage.csv"), row.names = FALSE)

# ---- console ---------------------------------------------------------------------------------------------------------
cat(sprintf("\nFire cells: %s cell-days on %d days (%s to %s)\n", format(cov$cell_days, big.mark = ","), cov$days, cov$first, cov$last))
cat(sprintf("Site-days with any fire within 300 km: %s (%d sites)\n", format(nrow(fd), big.mark = ","), length(unique(fd$location_id))))
cat("FRP within 300 km on those days (MW), quantiles:\n"); print(round(quantile(fd$frp_300km, c(.25, .5, .75, .9, .99)), 0))
fd$region <- s$region[match(fd$location_id, s$location_id)]
cat("\nSite-days by fire class and region (0 none <50 MW, 1 light, 2 medium, 3 heavy):\n")
print(table(fd$region, factor(fd$fire_class, 0:3)))
fd$month <- as.integer(format(as.Date(fd$date), "%m"))
cat("\nThailand + rest of Asia: share of fire-affected site-days that are medium/heavy, by month (%):\n")
th <- fd[fd$region %in% c("Thailand", "Asia (other)"), ]
if (nrow(th)) print(round(100 * tapply(th$fire_class >= 2, th$month, mean), 1))
cat("\nFiles in", fdir, "\n")
