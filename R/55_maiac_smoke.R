# 55_maiac_smoke.R
# A third smoke indicator measured the same way on both continents: the MODIS MAIAC aerosol product (MCD19A2, version 6.1,
# 1 km, daily). For every cloud-free pixel MAIAC reports the aerosol optical depth and which aerosol model it had to use:
# background, smoke or dust. The "smoke model" flag is the satellite's own smoke detection. Like every column measurement
# it sees smoke anywhere between the ground and the top of the atmosphere, and it is blind under cloud.
#
# Privacy: whole MODIS tiles (about 1,100 km on a side) are downloaded and read on this computer, then deleted. NASA sees
# which tiles and days were fetched, never where a home is.
#
# Needs a free NASA Earthdata login saved in ~/.netrc (one line: machine urs.earthdata.nasa.gov login <user> password <pw>).
# The login stays in your home folder, outside this repository.
#
# First run: leave MAX_DAYS at 3 to check listing, login and reading. The full run is large (the script prints the size).
# Inputs : ag_sites.csv, smoke_heat/home_day.csv.gz (32)
# Outputs: data/derived/maiac/home_day_maiac.csv.gz          (per home-day; stays on this computer)
#          data/derived/maiac/{maiac_coverage.csv, maiac_vs_paper_label.csv, maiac_label_check.csv}   (aggregates)
# Needs terra (with the HDF4 driver) and jsonlite.

suppressPackageStartupMessages({ library(terra); library(jsonlite) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "maiac"); ddir <- file.path(odir, "per_day"); for (p in c(odir, ddir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 230)
PAR <- 8               # tiles downloaded at the same time
MAX_DAYS <- Inf         # set to Inf after a successful test run
CMR <- "https://cmr.earthdata.nasa.gov/search/granules.json?short_name=MCD19A2&version=061&page_size=2000"
REG <- c("North America", "Europe")
netrc <- path.expand("~/.netrc")
if (!file.exists(netrc) || !any(grepl("urs.earthdata.nasa.gov", readLines(netrc, warn = FALSE), fixed = TRUE)))
  stop("No Earthdata login found in ~/.netrc. See the instructions at the top of this script.")
if (!any(grepl("^HDF4$", terra::gdal(drivers = TRUE)$name))) stop("This installation of terra cannot read HDF4 files.")

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE); d <- d[d$rgroup %in% REG, ]
d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m")); d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- merge(unique(d[, c("location_id", "rgroup")]), s, by = "location_id"); h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon); h <- h[is.finite(h$lat) & is.finite(h$lon), ]
# MODIS sinusoidal grid: which tile is each home in?
RE <- 6371007.181; TS <- 1111950.5197
h$sx <- RE * (h$lon * pi / 180) * cos(h$lat * pi / 180); h$sy <- RE * (h$lat * pi / 180)
h$tile <- sprintf("h%02dv%02d", floor((h$sx + 18 * TS) / TS), floor((9 * TS - h$sy) / TS))
tiles <- sort(table(h$tile), decreasing = TRUE)
days <- sort(table(d$date), decreasing = TRUE)
cat(nrow(h), "homes in", length(tiles), "MODIS tiles;", length(days), "warm-season days with data\n")
ntd <- nrow(unique(merge(d[, c("location_id", "date")], h[, c("location_id", "tile")])[, c("tile", "date")]))
cat(sprintf("A full run fetches about %d tile-days (only tiles with a home that has data that day), roughly %.0f GB in total (each file is deleted after it is read)\n", ntd, ntd * 6.7 / 1024))
curl <- function(args) suppressWarnings(system2("curl", args, stdout = TRUE, stderr = TRUE))
cj <- file.path(odir, "cookies.txt"); unlink(cj)   # start every run with a fresh login session

# ---- 1. one day's file list from NASA's catalogue (no login needed) ------------------------------------------------
listing <- function(day) { rf <- tempfile(fileext = ".json"); url <- sprintf("%s&temporal=%sT00:00:00Z,%sT23:59:59Z", CMR, day, day)
  for (try in 1:4) { code <- curl(c("-sS", "--max-time", "120", "-w", shQuote("%{http_code}"), "-o", shQuote(rf), shQuote(url))); if (identical(tail(code, 1), "200")) break; Sys.sleep(10 * try) }
  if (!identical(tail(code, 1), "200")) return(NULL)
  j <- tryCatch(fromJSON(rf, simplifyVector = FALSE), error = function(e) NULL); unlink(rf); if (is.null(j)) return(NULL)
  hr <- unlist(lapply(j$feed$entry, function(e) { u <- vapply(e$links, function(l) if (is.null(l$href)) "" else l$href, ""); u <- u[grepl("^https://.*\\.hdf$", u)]; if (length(u)) u[1] else NULL }))
  if (!length(hr)) return(data.frame(tile = character(0), href = character(0)))
  hr <- hr[grepl(format(day, "\\.A%Y%j\\."), basename(hr))]                       # this day only
  data.frame(tile = regmatches(basename(hr), regexpr("h[0-9]{2}v[0-9]{2}", basename(hr))), href = hr, stringsAsFactors = FALSE) }

# ---- 2. read one tile: smoke-model flag and optical depth at the homes ----------------------------------------------
# AOD_QA bits: 0-2 cloud mask (1 = clear), 8-11 retrieval quality (0 = best), 13-14 aerosol model (0 background, 1 smoke, 2 dust)
# The two layers are opened one after the other and closed before anything else is done: the HDF4 library can crash when
# two layers of one file are open at once.
say <- function(...) if (isTRUE(STEP$on)) { cat("    step:", ..., "\n"); flush(stdout()) }; STEP <- new.env(); STEP$on <- TRUE      # steps are printed for the first tile only
layer <- function(f, v) { hdf4 <- identical(readBin(f, "raw", 4), as.raw(c(0x0e, 0x03, 0x13, 0x01)))
  nm <- if (hdf4) sprintf('HDF4_EOS:EOS_GRID:"%s":grid1km:%s', f, v) else { sd <- terra::describe(f, sds = TRUE); sd$name[which(grepl(paste0("[:/]", v, "$"), sd$name) | sd$var == v)[1]] }
  r <- terra::rast(nm); out <- list(v = terra::values(r, mat = TRUE), nr = terra::nrow(r), nc = terra::ncol(r), e = as.vector(terra::ext(r))); rm(r); invisible(gc()); out }
read_tile <- function(f, hh) { say("open AOD_QA"); L <- layer(f, "AOD_QA"); q <- L$v; say("open Optical_Depth_055"); a <- layer(f, "Optical_Depth_055")$v; storage.mode(q) <- "integer"
  a[!is.finite(a) | a < -100] <- NA; if (any(a > 20, na.rm = TRUE)) a <- a * 0.001      # scale factor, if the reader did not apply it
  tn <- as.integer(substr(hh$tile[1], 2, 3)); tv <- as.integer(substr(hh$tile[1], 5, 6)); x0 <- (tn - 18) * TS; y1 <- (9 - tv) * TS; rs <- TS / L$nc   # the tile's place in the MODIS grid
  if (max(abs(L$e - c(x0, x0 + TS, y1 - TS, y1))) > 2000) stop("the file's extent does not match tile ", hh$tile[1])
  say("values at homes")                                                              # only the cells at and around the homes are worked out
  cl <- pmin(pmax(floor((hh$sx - x0) / rs) + 1, 1), L$nc); rw <- pmin(pmax(floor((y1 - hh$sy) / rs) + 1, 1), L$nr)
  cellv <- function(idx) { qq <- q[idx, , drop = FALSE]; aa <- a[idx, , drop = FALSE]
    ok <- !is.na(aa) & !is.na(qq) & bitwAnd(qq, 7L) == 1L; aa[!ok] <- NA; got <- rowSums(ok) > 0
    md <- bitwAnd(bitwShiftR(qq, 13L), 3L); bst <- bitwAnd(bitwShiftR(qq, 8L), 15L) == 0L
    am <- suppressWarnings(apply(aa, 1, max, na.rm = TRUE)); am[!got] <- NA
    list(got = got, smoke = ifelse(got, as.numeric(rowSums(ok & md == 1L) > 0), NA), dust = ifelse(got, as.numeric(rowSums(ok & md == 2L) > 0), NA),
         best = ifelse(got, as.numeric(rowSums(ok & bst) > 0), NA), aod = am) }
  out <- do.call(rbind, lapply(seq_len(nrow(hh)), function(i) { c0 <- cellv((rw[i] - 1) * L$nc + cl[i])
    g <- expand.grid(r = rw[i] + (-2:2), c = cl[i] + (-2:2)); g <- g[g$r >= 1 & g$r <= L$nr & g$c >= 1 & g$c <= L$nc, ]; w <- cellv((g$r - 1) * L$nc + g$c)   # 5 x 5 cells, about 5 km
    mn <- function(v) if (any(!is.na(v))) mean(v, na.rm = TRUE) else NA
    data.frame(location_id = hh$location_id[i], retrieved = as.integer(c0$got), smoke_px = c0$smoke, dust_px = c0$dust, best_px = c0$best, aod_px = round(c0$aod, 3),
               n_5km = sum(w$got), smoke_frac_5km = round(mn(w$smoke), 3), aod_5km = round(mn(w$aod), 3)) }))
  say("done"); STEP$on <- FALSE; out }

dayhomes <- split(d$location_id, as.character(d$date))
todo <- as.Date(names(days)); todo <- todo[!file.exists(file.path(ddir, paste0(todo, ".csv")))]
if (is.finite(MAX_DAYS)) todo <- head(todo, MAX_DAYS)
cat(length(days) - sum(!file.exists(file.path(ddir, paste0(names(days), ".csv")))), "days already done;", length(todo), "to do in this run\n")
t0 <- Sys.time(); n_fail <- 0; n_ok <- 0; last_url <- ""
for (i in seq_along(todo)) { day <- todo[i]; li <- listing(day)
  if (is.null(li)) { message("  ", day, ": the catalogue did not answer; skipped (run again later to retry)"); next }
  li <- li[li$tile %in% unique(h$tile[h$location_id %in% dayhomes[[as.character(day)]]]) & !duplicated(li$tile), ]; res <- list(); bad <- 0   # only tiles with a home that has data that day
  tfs <- file.path(odir, paste0("tile_", li$tile, ".hdf")); unlink(tfs); cfg <- file.path(odir, "batch.txt")         # fetch the day's tiles several at a time
  writeLines(paste0('url = "', li$href, '"\noutput = "', tfs, '"'), cfg)
  invisible(curl(c("-sSL", "-n", "-b", shQuote(cj), "-c", shQuote(cj), "-Z", "--parallel-max", PAR, "--max-time", "900", "-K", shQuote(cfg)))); unlink(cfg)
  for (k in seq_len(nrow(li))) { tf <- tfs[k]; out <- NULL; code <- "000"
    for (try in 1:3) { if (try == 1 && file.exists(tf) && file.size(tf) > 1e5) code <- "200" else { unlink(tf)
      r <- curl(c("-sSL", "-n", "--max-redirs", "20", "-b", shQuote(cj), "-c", shQuote(cj), "--max-time", "900", "-w", shQuote("%{http_code} %{url_effective}"), "-o", shQuote(tf), shQuote(li$href[k])))
      lr <- strsplit(tail(r, 1), " ")[[1]]; code <- lr[1]; last_url <- sub("[?].*", "", if (length(lr) > 1) lr[2] else "")
      if (code %in% c("302", "401", "403")) { unlink(cj); if (n_ok == 0) message("    ", li$tile[k], ": HTTP ", code, " at ", last_url, "; retrying with a fresh login") } }
      if (try == 3 && code %in% c("401", "403")) break
      if (!identical(code, "200")) { Sys.sleep(5 * try); next }
      out <- tryCatch(suppressWarnings(read_tile(tf, h[h$tile == li$tile[k], ])), error = function(e) { if (try == 3) message("    ", li$tile[k], ": ", conditionMessage(e)); NULL })
      if (!is.null(out)) break; Sys.sleep(5 * try) }
    unlink(tf)
    if (is.null(out)) { bad <- bad + 1; n_fail <- n_fail + 1
      if (n_ok == 0 && n_fail >= 3) stop("The first three files could not be fetched or read (last HTTP code ", code, if (exists("last_url") && nzchar(last_url)) paste0(" at ", last_url) else "", "). ",
        if (code %in% c("401", "403")) "The Earthdata login was refused: check ~/.netrc, and sign in once at https://urs.earthdata.nasa.gov to accept the data-use terms." else "Paste this log and I will look.")
    } else { res[[length(res) + 1]] <- out; n_ok <- n_ok + 1 } }
  if (bad > 0) { message("  ", day, ": ", bad, " of ", nrow(li), " tiles failed; day not saved (run again later to retry)"); next }
  r <- if (length(res)) do.call(rbind, res) else NULL
  miss <- h$location_id[!h$location_id %in% r$location_id]                             # homes whose tile has no file that day
  if (length(miss)) r <- rbind(r, data.frame(location_id = miss, retrieved = 0L, smoke_px = NA, dust_px = NA, best_px = NA, aod_px = NA, n_5km = NA, smoke_frac_5km = NA, aod_5km = NA))
  r$date <- as.character(day); write.csv(r, file.path(ddir, paste0(day, ".csv")), row.names = FALSE)
  if (i <= 3 || i %% 20 == 0 || i == length(todo)) { el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    cat(sprintf("  %d of %d days (%s: %d tiles, %.0f%% of homes with a clear retrieval, %.0f%% of those flagged smoke), %.0f s per day, about %.1f h left\n", i, length(todo), day, nrow(li),
                round(100 * mean(r$retrieved)), round(100 * mean(r$smoke_px[r$retrieved == 1], na.rm = TRUE)), el / i, el / i * (length(todo) - i) / 3600)) }
}
unlink(cj)
fs <- list.files(ddir, "\\.csv$", full.names = TRUE); if (!length(fs)) stop("no days were processed")
a <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE)); a$date <- as.Date(a$date)
gz <- gzfile(file.path(odir, "home_day_maiac.csv.gz"), "w"); write.csv(a, gz, row.names = FALSE); close(gz)
cat("\nMAIAC for", length(fs), "of", length(days), "days (", format(min(a$date)), "to", format(max(a$date)), ")\n")

# ---- 3. coverage and a first check of the smoke flag -----------------------------------------------------------------
x <- merge(d, a, by = c("location_id", "date")); x$usual <- ave(x$out_ref, x$location_id, FUN = function(v) median(v, na.rm = TRUE)); x$anom <- x$out_ref - x$usual
x$near <- ifelse(is.na(x$n_5km) | x$n_5km < 5, NA, x$smoke_frac_5km > 0)              # smoke model anywhere in the 5 km around the home
t1 <- do.call(rbind, lapply(REG, function(r) { z <- x[x$rgroup == r, ]; if (!nrow(z)) return(NULL); g <- z[z$retrieved == 1, ]
  data.frame(region = r, home_days = nrow(z), pct_with_clear_retrieval_at_home = round(100 * mean(z$retrieved), 1), pct_with_5_or_more_pixels_within_5km = round(100 * mean(!is.na(z$near)), 1),
             pct_smoke_model_at_home = round(100 * mean(g$smoke_px, na.rm = TRUE), 1), pct_smoke_model_within_5km = round(100 * mean(z$near, na.rm = TRUE), 1),
             pct_dust_model_at_home = round(100 * mean(g$dust_px, na.rm = TRUE), 1), aod_median = round(median(g$aod_px, na.rm = TRUE), 2), aod_p95 = round(quantile(g$aod_px, 0.95, na.rm = TRUE), 2)) }))
cat("\n1. MAIAC coverage and flags at homes (warm season):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "maiac_coverage.csv"), row.names = FALSE)

pl <- as.integer(substr(x$class, 1, 1)) %in% 1:4; kap <- function(p, q) { po <- mean(p == q); pe <- mean(p) * mean(q) + mean(!p) * mean(!q); (po - pe) / (1 - pe) }
t2 <- do.call(rbind, lapply(REG, function(r) { k <- x$rgroup == r & !is.na(x$near); if (sum(k) < 50) return(NULL); l <- x$near[k]; q <- pl[k]
  data.frame(region = r, paper_label = if (r == "Europe") "fire within 300 km" else "HMS smoke plume", home_days = sum(k), pct_paper_label = round(100 * mean(q), 1), pct_maiac_smoke = round(100 * mean(l), 1),
             pct_of_paper_label_days_with_maiac_smoke = if (sum(q) >= 5) round(100 * mean(l[q]), 1) else NA, pct_of_maiac_smoke_days_with_paper_label = if (sum(l) >= 5) round(100 * mean(q[l]), 1) else NA, kappa = round(kap(l, q), 2)) }))
if (!is.null(t2)) { cat("\n2. MAIAC smoke model within 5 km against the label used so far (cloud-free days only):\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "maiac_vs_paper_label.csv"), row.names = FALSE) }

t3 <- do.call(rbind, lapply(REG, function(r) { k <- x$rgroup == r & !is.na(x$near) & is.finite(x$anom); if (sum(k) < 50 || sum(x$near[k]) < 5) return(NULL); z <- x[k, ]; l <- z$near; big <- z$anom >= 15
  data.frame(region = r, home_days = nrow(z), smoke_days = sum(l), outdoor_pm25_above_usual_smoke = round(mean(z$anom[l]), 1), outdoor_pm25_above_usual_other = round(mean(z$anom[!l]), 1),
             pct_smoke_days_5_above_usual = round(100 * mean(z$anom[l] >= 5)), pct_other_days_5_above_usual = round(100 * mean(z$anom[!l] >= 5)),
             pct_of_big_episodes_labelled = if (sum(big) >= 20) round(100 * mean(l[big])) else NA, big_episode_days = sum(big)) }))
if (!is.null(t3)) { cat("\n3. MAIAC smoke against the homes' own outdoor PM2.5 (cloud-free days only; a big episode is 15 ug/m3 or more above the home's usual level):\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "maiac_label_check.csv"), row.names = FALSE) } else cat("\n3. Too few smoke-flagged days so far to check against outdoor PM2.5.\n")
cat("\nFiles in", odir, "\n"); options(op)
