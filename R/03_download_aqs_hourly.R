# =============================================================================
# Download hourly EPA AQS data at reference sites near AirGradient sensors
#
#   PM2.5  88101 (FRM/FEM) and 88502 (non-FRM continuous)
#   NO2    42602  (to compare against the AirGradient/Sensirion NOx *index*)
#   CO2    42102  (rarely measured in AQS; kept in case a site has it)
#
# Sites: the nearest continuous PM2.5 monitor site of every outdoor AirGradient
# sensor within `max_dist_m` (from R/ag_ref_nearest.csv, made by script 02).
# Years: the years each site's AirGradient neighbours have data.
#
# Credentials are read from R/aqs_credentials.txt (email=..., key=...).
# Keep that file private (don't commit it to GitHub or share the folder).
#
# Output:
#   R/ref/aqs_cache/<site>_<year>.csv   one file per request (reruns skip these)
#   R/ref/aqs_hourly.csv.gz             combined hourly data
#   R/ref/aqs_download_log.csv          status of every request
#
# AQS asks for <= 10 requests/minute; the script pauses 6 s between calls.
# With the default 1 km radius this is ~100-130 requests (~15 min).
# Recent months may be missing: agencies submit to AQS with a lag of ~1-2
# quarters, so mid-2026 data may not be there yet.
# =============================================================================

if (!requireNamespace("jsonlite", quietly = TRUE))
  install.packages("jsonlite", repos = "https://cloud.r-project.org")

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)
max_dist_m <- 1000                     # try 2000 or 5000 for a larger set
params     <- c("88101", "88502", "42602", "42102")
first_year <- 2019

# ---- credentials ---------------------------------------------------------------
cred <- read.table(file.path(root, "R", "aqs_credentials.txt"), sep = "=",
                   col.names = c("k", "v"), stringsAsFactors = FALSE, strip.white = TRUE)
aqs_email <- cred$v[cred$k == "email"]
aqs_key   <- cred$v[cred$k == "key"]

api <- "https://aqs.epa.gov/data/api"
# Fetch with the system curl so AQS error messages (sent with HTTP 400) are
# shown instead of a bare "cannot open the connection".
get_json <- function(url) {
  for (attempt in 1:3) {
    txt <- tryCatch(system2("curl", c("-sS", "--max-time", "300", shQuote(url)),
                            stdout = TRUE, stderr = TRUE),
                    error = function(e) e)
    if (!inherits(txt, "error") && length(txt)) {
      out <- tryCatch(jsonlite::fromJSON(paste(txt, collapse = "\n"),
                                         simplifyVector = TRUE),
                      error = function(e) e)
      if (!inherits(out, "error")) return(out)
      message("  could not parse response: ", substr(paste(txt, collapse = " "), 1, 300))
    } else message("  retry ", attempt, ": ", if (inherits(txt, "error")) conditionMessage(txt) else "empty response")
    Sys.sleep(20)
  }
  simpleError("request failed after 3 attempts")
}

# Check the key works before starting
chk <- get_json(sprintf("%s/list/states?email=%s&key=%s", api, aqs_email, aqs_key))
if (inherits(chk, "error") || !identical(chk$Header$status[1], "Success"))
  stop("AQS credential check failed: ",
       if (inherits(chk, "error")) conditionMessage(chk) else
         paste(unlist(chk$Header), collapse = " | "),
       "\nIf the key is new, open the activation link in EPA's email first.")
cat("AQS key OK\n")

# ---- which sites and years ---------------------------------------------------------
near <- read.csv(file.path(rdir, "ag_ref_nearest.csv"), stringsAsFactors = FALSE)
near <- subset(near, location_type == "Outdoor" & nearest_cont_m <= max_dist_m)
near$y0 <- pmax(first_year, as.integer(substr(near$first_utc, 1, 4)))
near$y1 <- as.integer(substr(near$last_utc, 1, 4))

jobs <- do.call(rbind, lapply(split(near, near$nearest_cont_site), function(d) {
  yrs <- seq(min(d$y0), max(d$y1))
  data.frame(site = d$nearest_cont_site[1], year = yrs)
}))
jobs <- jobs[order(jobs$site, jobs$year), ]
cat(length(unique(jobs$site)), "AQS sites,", nrow(jobs), "site-year requests\n")

cache <- file.path(rdir, "ref", "aqs_cache")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)

keep_cols <- c("state_code", "county_code", "site_number", "parameter_code", "poc",
               "latitude", "longitude", "date_gmt", "time_gmt", "date_local", "time_local",
               "sample_measurement", "units_of_measure", "sample_duration",
               "method_code", "method", "qualifier")

log <- list()
for (i in seq_len(nrow(jobs))) {
  s <- jobs$site[i]; y <- jobs$year[i]
  f <- file.path(cache, sprintf("%s_%d.csv", s, y))
  if (file.exists(f)) next
  p <- strsplit(s, "-")[[1]]                        # state-county-site
  edate <- if (y == as.integer(format(Sys.Date(), "%Y"))) format(Sys.Date(), "%Y%m%d") else sprintf("%d1231", y)
  url <- sprintf(paste0("%s/sampleData/bySite?email=%s&key=%s&param=%s",
                        "&bdate=%d0101&edate=%s&state=%s&county=%s&site=%s"),
                 api, aqs_email, aqs_key, paste(params, collapse = ","),
                 y, edate, p[1], p[2], p[3])
  res <- get_json(url)
  status <- if (inherits(res, "error")) paste("error:", conditionMessage(res)) else res$Header$status[1]
  n <- 0
  if (!inherits(res, "error") && is.data.frame(res$Data) && nrow(res$Data) > 0) {
    d <- res$Data
    d <- d[d$sample_duration == "1 HOUR", intersect(keep_cols, names(d)), drop = FALSE]
    n <- nrow(d)
    write.csv(d, f, row.names = FALSE)
  } else if (identical(status, "No data matched your selection")) {
    write.csv(data.frame(), f, row.names = FALSE)   # remember: nothing there
  }
  cat(sprintf("[%3d/%d] %s %d  %-30s %7d hourly rows\n", i, nrow(jobs), s, y,
              substr(status, 1, 30), n))
  log[[length(log) + 1]] <- data.frame(site = s, year = y, status = status, rows = n)
  Sys.sleep(6)
}
if (length(log)) {
  lf <- file.path(rdir, "ref", "aqs_download_log.csv")
  write.csv(do.call(rbind, log), lf, row.names = FALSE)
}

# ---- combine ---------------------------------------------------------------------
files <- list.files(cache, pattern = "\\.csv$", full.names = TRUE)
files <- files[file.size(files) > 10]
read_one <- function(f) {
  d <- read.csv(f, colClasses = "character")
  for (k in setdiff(keep_cols, names(d))) d[[k]] <- NA_character_
  d[, keep_cols]
}
all <- do.call(rbind, lapply(files, read_one))
all$site_id  <- sprintf("%02d-%03d-%04d", as.integer(all$state_code),
                        as.integer(all$county_code), as.integer(all$site_number))
all$utc_time <- as.POSIXct(paste(all$date_gmt, all$time_gmt), tz = "UTC")
all$value    <- as.numeric(all$sample_measurement)
out <- all[, c("site_id", "parameter_code", "poc", "utc_time", "value",
               "units_of_measure", "method_code", "method", "qualifier",
               "latitude", "longitude")]
out_w <- out
out_w$utc_time <- format(out$utc_time, "%Y-%m-%d %H:%M:%S")   # keep midnight times
gz <- gzfile(file.path(rdir, "ref", "aqs_hourly.csv.gz"), "w")
write.csv(out_w, gz, row.names = FALSE); close(gz)

cat("\nCombined hourly rows:", nrow(out), "\n")
print(table(out$parameter_code, substr(format(out$utc_time), 1, 4)))
cat("\nSites with NO2 (42602):", length(unique(out$site_id[out$parameter_code == "42602"])),
    "| sites with CO2 (42102):", length(unique(out$site_id[out$parameter_code == "42102"])), "\n")
