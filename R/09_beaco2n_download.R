# =============================================================================
# Download hourly BEACO2N data for nodes near AirGradient sensors
#
# Input : ag_beaco2n_nearest.csv, beaco2n_nodes.csv  (from 04_beaco2n_proximity.R)
# Output: beaco2n/cache/node_<id>_<start>.csv       raw downloads (reruns skip)
#         beaco2n/beaco2n_hourly.csv.gz             combined, -999 -> NA
#
# Endpoint (from the BEACO2N map's download link):
#   https://beacon.berkeley.edu/node/<id>/measurements/csv?name=<name>&interval=60
#     &start=YYYY-MM-DD HH:MM:SS&end=YYYY-MM-DD HH:MM:SS
# Columns: local_timestamp, datetime (UTC, hour-begin), node_id, epoch, julian_day,
#   co_ppm, co2_ppm, o3_ppm, PM_2.5_ug/m3, each with a *_QC_level column.
#   QC levels: 0 raw ... 2 inspected; CO2 also 1a (drift offset applied).
# Requests are split into 90-day chunks with a 3 s pause between them.
# NOTE: start/end are interpreted by BEACO2N in the node's LOCAL time; chunks
# overlap by a few hours at the edges, and duplicates are dropped when combining.
# Failed downloads are renamed *.bad and retried on the next run.
# Base R + system curl.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || !length(a) || is.na(a[1])) b else a
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)
max_dist_m <- 2000            # AirGradient sites (indoor or outdoor) this close to a node
chunk_days <- 90

near  <- read.csv(file.path(rdir, "ag_beaco2n_nearest.csv"), stringsAsFactors = FALSE)
nodes <- read.csv(file.path(rdir, "beaco2n_nodes.csv"), stringsAsFactors = FALSE, check.names = FALSE)
near  <- near[!is.na(near$beaco2n_m) & near$beaco2n_m <= max_dist_m, ]

# period to request per node = span of its nearby AirGradient sites, clipped to the node's life
jobs <- do.call(rbind, lapply(split(near, near$beaco2n_id), function(x) {
  nd <- nodes[nodes$id == x$beaco2n_id[1], ]
  dep <- if (is.na(nd$deployed) || nd$deployed == "") NA else as.POSIXct(nd$deployed, tz = "UTC")
  t0 <- max(as.POSIXct(min(x$first_utc), tz = "UTC"), dep, na.rm = TRUE)
  t1 <- min(as.POSIXct(max(x$last_utc), tz = "UTC"), as.POSIXct(nd$datetime, tz = "UTC") + 86400)
  if (t1 <= t0) return(NULL)
  st <- seq(t0, t1, by = chunk_days * 86400)
  data.frame(id = nd$id, name = nd$node_name_long, start = st,
             end = pmin(st + chunk_days * 86400, t1))
}))
cat(length(unique(jobs$id)), "BEACO2N nodes,", nrow(jobs), "requests\n")

cache <- file.path(rdir, "beaco2n", "cache")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
fmt <- function(t) format(t, "%Y-%m-%d %H:%M:%S", tz = "UTC")

for (i in seq_len(nrow(jobs))) {
  j <- jobs[i, ]
  f <- file.path(cache, sprintf("node_%d_%s.csv", j$id, format(j$start, "%Y%m%d", tz = "UTC")))
  if (file.exists(f) && file.size(f) > 0) next
  if (file.exists(paste0(f, ".bad"))) file.remove(paste0(f, ".bad"))
  url <- sprintf("https://beacon.berkeley.edu/node/%d/measurements/csv?name=%s&interval=60&start=%s&end=%s",
                 j$id, URLencode(j$name, reserved = TRUE), URLencode(fmt(j$start), reserved = TRUE),
                 URLencode(fmt(j$end), reserved = TRUE))
  st <- system2("curl", c("-sSL", "-A", shQuote("Mozilla/5.0 (Macintosh; research download)"),
                          "-w", shQuote("HTTP %{http_code}"), "--max-time", "300",
                          "-o", shQuote(f), shQuote(url)),
                stdout = TRUE, stderr = TRUE)
  n <- if (file.exists(f)) max(0, length(readLines(f, warn = FALSE)) - 1) else 0
  ok <- file.exists(f) && file.size(f) > 0 && grepl("co2_ppm", readLines(f, n = 1, warn = FALSE)[1] %||% "")
  cat(sprintf("[%3d/%d] node %4d %-32s %s  %6d rows %s\n", i, nrow(jobs), j$id, substr(j$name, 1, 32),
              format(j$start, "%Y-%m-%d"), n, if (ok) "" else paste("<- check:", paste(st, collapse = " "))))
  if (!ok && file.exists(f)) file.rename(f, paste0(f, ".bad"))
  Sys.sleep(3)
}

# ---- combine ----------------------------------------------------------------------------------
files <- list.files(cache, pattern = "^node_.*\\.csv$", full.names = TRUE)
if (!length(files)) stop("No BEACO2N files downloaded - see the '<- check' lines above.")
all <- do.call(rbind, lapply(files, function(f) {
  x <- tryCatch(read.csv(f, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
  if (is.null(x) || !nrow(x)) return(NULL)
  data.frame(node_id = as.integer(sub("^node_([0-9]+)_.*", "\\1", basename(f))),  # from file name
             utc_time = x$datetime,
             co2_ppm = x$co2_ppm, co2_qc = as.character(x$co2_ppm_QC_level),
             pm25 = x[["PM_2.5_ug/m3"]], pm25_qc = as.character(x[["PM_2.5_ug/m3_QC_level"]]),
             co_ppm = x$co_ppm, o3_ppm = x$o3_ppm)
}))
for (k in c("co2_ppm", "pm25", "co_ppm", "o3_ppm")) all[[k]][all[[k]] <= -998] <- NA
all <- all[!duplicated(all[, c("node_id", "utc_time")]), ]
gz <- gzfile(file.path(rdir, "beaco2n", "beaco2n_hourly.csv.gz"), "w")
write.csv(all, gz, row.names = FALSE); close(gz)

cat("\nCombined hourly rows:", nrow(all), "from", length(unique(all$node_id)), "nodes\n")
cat("Hours with CO2:", sum(!is.na(all$co2_ppm)), "| CO2 QC levels:\n"); print(table(all$co2_qc[!is.na(all$co2_ppm)]))
cat("Hours with PM2.5:", sum(!is.na(all$pm25)), "\n")
