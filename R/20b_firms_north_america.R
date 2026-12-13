# 20b_firms_north_america.R
# Fire detections for North America, so that smoke days can be defined the same way on both continents.
#
# The paper identifies smoke with NOAA HMS plumes in North America and with VIIRS fire detections within 300 km
# elsewhere (script 20). To check that this difference does not drive the results, this script
#   1. downloads the same VIIRS (S-NPP) detections for North America from NASA FIRMS, for May-September of each
#      year (the warm season used in the smoke + heat analysis), with the same filters and 0.25-degree cells as script 20;
#   2. for every North American and European home in the smoke + heat analysis, adds up fire radiative power (FRP)
#      within 100, 300 and 500 km on each day.
# Script 35 then re-runs the models with the fire-based definition in both regions.
#
# Needs the FIRMS key in R/firms_key.txt and an internet connection. Each 5-day request is cached in
# data/derived/firms/cache/NorthAmerica_<date>.csv.gz, so the script can be stopped and restarted.
# Inputs : R/firms_key.txt, ag_sites.csv, smoke_heat/home_day.csv.gz (32), firms/cache/Europe_*.csv.gz (20)
# Outputs: data/derived/firms/cache/NorthAmerica_*.csv.gz, data/derived/firms/fire_radii_site_day.csv.gz
#          (location_id, date, frp_100km, frp_300km, frp_500km; site-days with any fire within 500 km)

suppressPackageStartupMessages({ library(DBI); library(duckdb) })
root  <- path.expand("~/Downloads/AirGradient")
rdir  <- file.path(root, "data", "derived")
fdir  <- file.path(rdir, "firms"); cache <- file.path(fdir, "cache")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
key   <- trimws(readLines(file.path(root, "R", "firms_key.txt"), warn = FALSE)[1])
box   <- list(region = "NorthAmerica", w = -170, s = 14, e = -50, n = 72)
years <- 2022:2026

s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
end_date <- min(Sys.Date() - 1, as.Date(max(substr(s$last_utc, 1, 10))))

# ---- 1. download May-September in 5-day requests, aggregate to 0.25-degree cells (as script 20) ----
avail <- tryCatch(read.csv(sprintf("https://firms.modaps.eosdis.nasa.gov/api/data_availability/csv/%s/VIIRS_SNPP_SP", key)), error = function(e) NULL)
sp_max <- if (!is.null(avail) && "max_date" %in% names(avail)) as.Date(avail$max_date[1]) else Sys.Date() - 120
cat("VIIRS_SNPP_SP archive available to", format(sp_max), "- near-real-time after that\n")
starts <- do.call(c, lapply(years, function(y) seq(as.Date(sprintf("%d-04-29", y)), as.Date(sprintf("%d-09-30", y)), by = 5)))
starts <- starts[starts <= end_date]
todo <- starts[!file.exists(file.path(cache, sprintf("%s_%s.csv.gz", box$region, format(starts))))]
cat(sprintf("%d requests in all, %d still to download\n", length(starts), length(todo)))
empty <- data.frame(cell_lat = numeric(0), cell_lon = numeric(0), acq_date = character(0), frp = numeric(0), n = numeric(0))
n_new <- 0
for (k in seq_along(todo)) {
  d <- todo[k]; cf <- file.path(cache, sprintf("%s_%s.csv.gz", box$region, format(d)))
  src <- if (d + 4 <= sp_max) "VIIRS_SNPP_SP" else "VIIRS_SNPP_NRT"
  url <- sprintf("https://firms.modaps.eosdis.nasa.gov/api/area/csv/%s/%s/%g,%g,%g,%g/5/%s", key, src, box$w, box$s, box$e, box$n, format(d))
  tf <- tempfile(fileext = ".csv"); ok <- FALSE
  for (attempt in 1:4) {
    code <- suppressWarnings(system2("curl", c("-sS", "--max-time", "600", "-w", shQuote("%{http_code}"), "-o", shQuote(tf), shQuote(url)), stdout = TRUE, stderr = TRUE))
    first <- if (file.exists(tf)) readLines(tf, n = 1, warn = FALSE) else ""
    if (identical(tail(code, 1), "200") && length(first) && grepl("^latitude", first[1])) { ok <- TRUE; break }
    msg <- if (length(first)) substr(first[1], 1, 120) else ""
    wait <- if (grepl("limit|exceed", msg, ignore.case = TRUE) || identical(tail(code, 1), "429")) 600 else 30
    message(sprintf("  %s: HTTP %s %s - waiting %d s", format(d), tail(code, 1), msg, wait)); Sys.sleep(wait)
  }
  if (!ok) { message("  giving up on ", format(d), " (run the script again later to retry)"); next }
  x <- tryCatch(read.csv(tf, stringsAsFactors = FALSE), error = function(e) data.frame()); unlink(tf)
  a <- empty
  if (nrow(x)) {
    if ("type" %in% names(x)) x <- x[is.na(x$type) | x$type == 0, ]          # vegetation fires only
    x <- x[as.character(x$confidence) != "l", ]                                # drop low confidence
    if (nrow(x)) { x$cell_lat <- floor(x$latitude * 4) / 4 + 0.125; x$cell_lon <- floor(x$longitude * 4) / 4 + 0.125
      a <- aggregate(cbind(frp = frp, n = 1) ~ cell_lat + cell_lon + acq_date, x, sum) }
  }
  a$source <- if (nrow(a)) src else character(0)
  gz <- gzfile(cf, "w"); write.csv(a, gz, row.names = FALSE); close(gz)
  n_new <- n_new + 1
  if (n_new %% 10 == 0) cat(sprintf("  %d of %d downloaded (%s, %d fire cells)\n", n_new, length(todo), format(d), nrow(a)))
  Sys.sleep(1)
}
left <- sum(!file.exists(file.path(cache, sprintf("%s_%s.csv.gz", box$region, format(starts)))))
if (left > 0) stop(left, " requests are still missing. Run the script again to fetch them before going on to script 35.")

# ---- 2. fire radiative power within 100, 300 and 500 km of each home, each day -------------------------
con <- dbConnect(duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
fs <- c(Sys.glob(file.path(cache, "NorthAmerica_*.csv.gz")), Sys.glob(file.path(cache, "Europe_*.csv.gz"))); fs <- fs[file.size(fs) > 60]
q("CREATE TABLE cells AS
   SELECT cell_lat, cell_lon, CAST(acq_date AS DATE) AS date, max(frp) AS frp
   FROM read_csv([%s], header = true, union_by_name = true,
                 columns = {'cell_lat': 'DOUBLE', 'cell_lon': 'DOUBLE', 'acq_date': 'VARCHAR', 'frp': 'DOUBLE', 'n': 'DOUBLE', 'source': 'VARCHAR'})
   WHERE month(CAST(acq_date AS DATE)) BETWEEN 5 AND 9 GROUP BY ALL", paste(sprintf("'%s'", fs), collapse = ","))
q("CREATE TABLE homes AS SELECT DISTINCT h.location_id, CAST(a.lat AS DOUBLE) AS lat, CAST(a.lon AS DOUBLE) AS lon
   FROM read_csv('%s') h JOIN read_csv('%s', nullstr = 'NA') a USING (location_id)
   WHERE h.rgroup IN ('North America', 'Europe') AND a.lat IS NOT NULL", file.path(rdir, "smoke_heat", "home_day.csv.gz"), file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE sc AS
   WITH c AS (SELECT DISTINCT cell_lat, cell_lon FROM cells)
   SELECT s.location_id, c.cell_lat, c.cell_lon,
     2 * 6371 * asin(sqrt(pow(sin(radians(c.cell_lat - s.lat) / 2), 2) +
       cos(radians(s.lat)) * cos(radians(c.cell_lat)) * pow(sin(radians(c.cell_lon - s.lon) / 2), 2))) AS km
   FROM homes s JOIN c ON abs(c.cell_lat - s.lat) < 4.6 AND abs(c.cell_lon - s.lon) < 4.6 / greatest(cos(radians(s.lat)), 0.2)")
q("DELETE FROM sc WHERE km > 500")
q("COPY (SELECT sc.location_id, cells.date,
     round(coalesce(sum(cells.frp) FILTER (WHERE sc.km <= 100), 0), 1) AS frp_100km,
     round(coalesce(sum(cells.frp) FILTER (WHERE sc.km <= 300), 0), 1) AS frp_300km,
     round(sum(cells.frp), 1) AS frp_500km
   FROM sc JOIN cells USING (cell_lat, cell_lon) GROUP BY sc.location_id, cells.date) TO '%s' (HEADER, DELIMITER ',', COMPRESSION gzip)",
  file.path(fdir, "fire_radii_site_day.csv.gz"))
info <- dbGetQuery(con, sprintf("SELECT count(*) AS site_days, count(DISTINCT location_id) AS homes, min(date) AS first, max(date) AS last,
  round(100 * avg(CAST(frp_300km >= 50 AS INTEGER)), 1) AS pct_fire_300km FROM read_csv('%s')", file.path(fdir, "fire_radii_site_day.csv.gz")))
dbDisconnect(con, shutdown = TRUE)
cat(sprintf("\nHome-days with any fire within 500 km: %s in %s homes (%s to %s); %.1f%% of them have >= 50 MW within 300 km\n",
            format(info$site_days, big.mark = ","), info$homes, info$first, info$last, info$pct_fire_300km))
cat("File:", file.path(fdir, "fire_radii_site_day.csv.gz"), "\nNow run 35_smoke_same_definition.R\n")
