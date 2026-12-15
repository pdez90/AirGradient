# 79_cams_dust_europe.R
# Is MAIAC "smoke" at European homes really smoke, or Saharan dust? MAIAC's own dust flag is almost never set at these
# homes (script 77), so this uses modelled surface dust (ug/m3) from the CAMS European air-quality ensemble, the same
# source and download as the wildfire PM10 of script 49 (whole-Europe monthly files; no home location is sent).
# Then, for European warm-season days:
#   1. dust and CAMS wildfire PM10 on MAIAC smoke days against other days with a valid retrieval
#   2. the script 77 analysis (MAIAC smoke with outdoor PM2.5 raised) again without dust days, and only on days that
#      CAMS also attributes to wildfire
#   3. the label-free heat effect of the paper again without dust days
# Downloads use Python cdsapi as in script 49 (key in ~/.cdsapirc; dataset terms already accepted for script 49).
# First run: MAX_MONTHS <- 1 checks the download; then set it to Inf.
# Inputs : ag_sites.csv, smoke_heat/home_day.csv.gz, maiac/home_day_maiac.csv.gz, cams/home_day_wildfire_pm10.csv.gz (49)
# Outputs: data/derived/cams/home_day_dust.csv.gz (per home-day; stays on this computer)
#          data/derived/cams/{dust_on_maiac_days, maiac_without_dust, heat_effect_without_dust}.csv (aggregates)
# Needs ncdf4.

suppressPackageStartupMessages(library(ncdf4))
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "cams"); mdir <- file.path(odir, "per_month_dust"); for (p in c(odir, mdir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 220)
MAX_MONTHS <- Inf      # set to Inf after a successful test run
VARIABLE <- "dust"     # the CAMS name of the field; if the first month fails with an invalid request, see the message
PYTHON <- NULL         # the Python that has cdsapi; found automatically below, or give its full path here
ADS <- "https://ads.atmosphere.copernicus.eu/api"
THRESH <- c(5, 10)     # ug/m3 of dust (daily mean) that count as a dust day: main and strict

# ---- homes and months --------------------------------------------------------------------------------------------
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)
d <- d[d$rgroup == "Europe", ]; d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- merge(unique(d[, "location_id", drop = FALSE]), s, by = "location_id"); h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon)
h <- h[is.finite(h$lat) & is.finite(h$lon) & h$lat > 30.05 & h$lat < 71.95 & h$lon > -24.95 & h$lon < 44.95, ]      # the CAMS European domain
ym <- sort(table(format(d$date[d$location_id %in% h$location_id], "%Y-%m")), decreasing = TRUE)
cat(nrow(h), "European homes inside the CAMS domain;", length(ym), "warm-season months with data\n")
todo <- names(ym)[!file.exists(file.path(mdir, paste0(names(ym), ".csv")))]
if (is.finite(MAX_MONTHS)) todo <- head(todo, MAX_MONTHS)

# ---- download helper (Python cdsapi) -----------------------------------------------------------------------------
py <- tempfile(fileext = ".py")
writeLines(c("import sys, json, cdsapi", sprintf("c = cdsapi.Client(url='%s')", ADS), "c.retrieve(sys.argv[1], json.loads(sys.argv[2])).download(sys.argv[3])"), py)
try_py <- function(p) { r <- suppressWarnings(tryCatch(system2(p, c("-c", shQuote("import cdsapi; print('CDSAPI_OK')")), stdout = TRUE, stderr = TRUE), error = function(e) conditionMessage(e)))
  if (any(grepl("CDSAPI_OK", r))) "ok" else paste(tail(r, 1), collapse = " ") }
cand <- if (is.null(PYTHON)) unique(c(Sys.which(c("python", "python3")), "/opt/miniconda3/bin/python", path.expand("~/miniconda3/bin/python"), "/opt/anaconda3/bin/python", path.expand("~/anaconda3/bin/python"),
                                      "/opt/homebrew/bin/python3", "/usr/local/bin/python3", "/usr/bin/python3")) else PYTHON
cand <- cand[nzchar(cand) & file.exists(cand)]; res <- sapply(cand, try_py); PYTHON <- if (any(res == "ok")) cand[res == "ok"][1] else NA
if (!is.na(PYTHON)) cat("using", PYTHON, "for the download\n")
if (length(todo) && is.na(PYTHON)) stop("No Python with a working cdsapi package was found. What each one said:\n", paste0("  ", cand, ": ", res, collapse = "\n"),
  "\nIn Terminal run:  python -m pip install \"cdsapi>=0.7.7\"   (or set PYTHON at the top of this script to the Python that has it)")
q1 <- function(x) sprintf("[%s]", paste0("\"", x, "\"", collapse = ", "))
get <- function(dataset, req, dest) { out <- suppressWarnings(system2(PYTHON, c(shQuote(py), shQuote(dataset), shQuote(req), shQuote(dest)), stdout = TRUE, stderr = TRUE))
  ok <- file.exists(dest) && file.size(dest) > 1000; if (!ok) { unlink(dest); attr(ok, "msg") <- paste(tail(out, 6), collapse = "\n  ") }; ok }
download <- function(m) { y <- substr(m, 1, 4); mm <- substr(m, 6, 7); dest <- file.path(odir, paste0("rawdust_", m, ".zip")); msg <- NULL
  if (as.integer(y) <= as.integer(format(Sys.Date(), "%Y")) - 1) for (ty in c("validated_reanalysis", "interim_reanalysis")) {
    ok <- get("cams-europe-air-quality-reanalyses", sprintf("{\"variable\": [\"%s\"], \"model\": [\"ensemble\"], \"level\": [\"0\"], \"type\": [\"%s\"], \"year\": [\"%s\"], \"month\": [\"%s\"]}", VARIABLE, ty, y, mm), dest)
    if (ok) return(list(file = dest, source = ty)); msg <- c(msg, paste0(ty, ": ", attr(ok, "msg"))) }
  last <- format(seq(as.Date(paste0(m, "-01")), by = "month", length.out = 2)[2] - 1)
  ok <- get("cams-europe-air-quality-forecasts", sprintf("{\"variable\": [\"%s\"], \"model\": [\"ensemble\"], \"level\": [\"0\"], \"date\": [\"%s-01/%s\"], \"type\": [\"analysis\"], \"time\": %s, \"leadtime_hour\": [\"0\"], \"data_format\": \"netcdf_zip\"}",
                                                    VARIABLE, m, last, q1(sprintf("%02d:00", 0:23))), dest)
  if (ok) return(list(file = dest, source = "analysis (forecast archive)"))
  list(file = NULL, msg = paste(c(msg, paste0("analysis: ", attr(ok, "msg"))), collapse = "\n  ")) }

# ---- read one NetCDF file: hourly wildfire PM10 at each home's grid cell ------------------------------------------
read_nc <- function(f, m) { nc <- nc_open(f); on.exit(nc_close(nc))
  vn <- names(nc$var)[sapply(nc$var, function(v) length(v$dim) >= 3)][1]; if (is.na(vn)) stop("no gridded variable in ", basename(f), "; variables: ", paste(names(nc$var), collapse = ", "))
  dn <- sapply(nc$var[[vn]]$dim, function(x) x$name); il <- grep("lon", dn, ignore.case = TRUE)[1]; ia <- grep("lat", dn, ignore.case = TRUE)[1]; it <- grep("time", dn, ignore.case = TRUE)[1]
  if (any(is.na(c(il, ia, it)))) stop("unexpected dimensions in ", basename(f), ": ", paste(dn, collapse = ", "))
  lon <- as.vector(ncvar_get(nc, dn[il])); lon <- ifelse(lon > 180, lon - 360, lon); lat <- as.vector(ncvar_get(nc, dn[ia])); tv <- as.vector(ncvar_get(nc, dn[it]))
  tu <- ncatt_get(nc, dn[it], "units")$value; ln <- ncatt_get(nc, dn[it], "long_name")$value; txt <- paste(tu, ln)
  o1 <- regmatches(txt, regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}([ T][0-9]{2}:[0-9]{2})?", txt)); o2 <- regmatches(txt, regexpr("[0-9]{8}", txt))
  origin <- if (length(o1)) as.POSIXct(sub("T", " ", o1), tz = "UTC") else if (length(o2)) as.POSIXct(o2, format = "%Y%m%d", tz = "UTC") else as.POSIXct(paste0(m, "-01"), tz = "UTC")
  mult <- if (grepl("second", tu, ignore.case = TRUE)) 1 else if (grepl("minute", tu, ignore.case = TRUE)) 60 else if (grepl("day", tu, ignore.case = TRUE)) 86400 else 3600
  tm <- origin + tv * mult
  if (!all(format(range(tm), "%Y-%m") == m)) warning("times in ", basename(f), " run from ", format(min(tm)), " to ", format(max(tm)), ", not within ", m, ": check the time axis")
  ix <- sapply(h$lon, function(x) which.min(abs(lon - x))); iy <- sapply(h$lat, function(x) which.min(abs(lat - x))); cell <- paste(ix, iy)
  do.call(rbind, lapply(unique(cell), function(k) { j <- which(cell == k)[1]; st <- rep(1, length(dn)); ct <- rep(1, length(dn)); st[il] <- ix[j]; st[ia] <- iy[j]; ct[it] <- -1
    v <- as.vector(ncvar_get(nc, vn, start = st, count = ct)); data.frame(cell = k, time = tm, wf = v) })) -> g
  attr(g, "cells") <- data.frame(location_id = h$location_id, cell = cell, lon = h$lon); attr(g, "var") <- vn; g }

for (m in todo) {
  cat("downloading", m, "...\n"); dl <- download(m)
  if (is.null(dl$file)) { message("  ", m, " could not be downloaded:\n  ", dl$msg)
    if (m == todo[1]) stop("The first month failed. If the message mentions a licence, accept the terms on both datasets' Download tab at ads.atmosphere.copernicus.eu.\n",
                           "If it mentions an invalid request, open the Download tab, tick the same choices, press 'Show API request' and send me what it shows.")
    next }
  ex <- file.path(odir, paste0("unzipdust_", m)); unlink(ex, recursive = TRUE)
  fl <- tryCatch(unzip(dl$file, exdir = ex), warning = function(w) character(0), error = function(e) character(0))
  if (!length(fl)) { file.copy(dl$file, file.path(odir, paste0("rawdust_", m, ".nc")), overwrite = TRUE); fl <- file.path(odir, paste0("rawdust_", m, ".nc")) }      # not a zip: a single NetCDF file
  fl <- fl[grepl("\\.nc$", fl)]; g <- tryCatch(do.call(rbind, lapply(fl, function(f) { x <- read_nc(f, m); x <- merge(attr(x, "cells"), x, by = "cell"); x })), error = function(e) NULL)
  if (is.null(g)) { message("  ", m, ": the downloaded file could not be read (often a cut-off download); it is skipped - run the script again to retry this month"); unlink(c(dl$file, fl)); unlink(ex, recursive = TRUE); next }
  g$date <- as.Date(g$time + 3600 * round(g$lon / 15))                                    # local solar day
  a <- aggregate(wf ~ location_id + date, g, function(v) c(mean = mean(v), max = max(v), n = length(v))); a <- data.frame(a[, 1:2], a$wf)
  a <- a[a$n >= 18, ]; names(a)[3:5] <- c("dust_mean", "dust_max", "hours"); a$source <- dl$source
  write.csv(a, file.path(mdir, paste0(m, ".csv")), row.names = FALSE)
  cat(sprintf("  %s (%s): %d files, %d home-days, dust daily mean: median %.3f, 99th percentile %.2f, max %.1f ug/m3\n", m, dl$source, length(fl), nrow(a), median(a$dust_mean), quantile(a$dust_mean, 0.99), max(a$dust_mean)))
  unlink(c(dl$file, fl)); unlink(ex, recursive = TRUE)
}
fs <- list.files(mdir, "\\.csv$", full.names = TRUE); if (!length(fs)) stop("no months were processed")
w <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE)); w$date <- as.Date(w$date); w <- w[!duplicated(w[, c("location_id", "date")]), ]
gz <- gzfile(file.path(odir, "home_day_dust.csv.gz"), "w"); write.csv(w, gz, row.names = FALSE); close(gz)
cat("\n", nrow(w), "home-days with CAMS dust from", length(fs), "of", length(ym), "months\n"); print(table(w$source))


# ---- analysis -----------------------------------------------------------------------------------------------------
RISE <- 5; MIN_HOMES <- 10
flag_runs <- function(s, dates, min_len = 2) { new <- !s | c(TRUE, diff(as.numeric(dates)) != 1) | !c(FALSE, head(s, -1)); rid <- cumsum(new); s & ave(as.numeric(s), rid, FUN = sum) >= min_len }
x <- d[is.finite(d$out_temp) & as.integer(format(d$date, "%m")) %in% 5:9, ]; x <- x[order(x$location_id, x$date), ]
x <- do.call(rbind, lapply(split(x, x$location_id), function(z) { if (nrow(z) < 60) return(NULL); z$heat <- flag_runs(z$out_temp > unname(quantile(z$out_temp, 0.95)), z$date); z$usual <- median(z$out_ref, na.rm = TRUE); z }))
x$rise <- x$out_ref - x$usual >= RISE
x <- merge(x, w[, c("location_id", "date", "dust_mean")], by = c("location_id", "date"), all.x = TRUE)
ma <- read.csv(file.path(rdir, "maiac", "home_day_maiac.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "date", "n_5km", "smoke_frac_5km")]; ma$date <- as.Date(ma$date); ma <- ma[!duplicated(ma[, c("location_id", "date")]), ]
x <- merge(x, ma, by = c("location_id", "date"), all.x = TRUE); x$maiac <- ifelse(is.finite(x$n_5km) & x$n_5km > 0 & is.finite(x$smoke_frac_5km), x$smoke_frac_5km > 0, NA)
wff <- file.path(odir, "home_day_wildfire_pm10.csv.gz"); x$wf_mean <- NA
if (file.exists(wff)) { wf <- read.csv(wff, stringsAsFactors = FALSE)[, c("location_id", "date", "wf_mean")]; wf$date <- as.Date(wf$date); x$wf_mean <- NULL; x <- merge(x, wf[!duplicated(wf[, 1:2]), ], by = c("location_id", "date"), all.x = TRUE) }
x <- x[is.finite(x$dust_mean), ]; cat("\n", format(nrow(x), big.mark = ","), "European warm-season home-days with a dust value;", sum(x$maiac %in% TRUE), "are MAIAC smoke days\n")

grp <- ifelse(x$maiac %in% TRUE & x$rise %in% TRUE, "MAIAC smoke, PM raised", ifelse(x$maiac %in% TRUE, "MAIAC smoke, PM not raised", ifelse(x$maiac %in% FALSE & x$rise %in% TRUE, "no MAIAC smoke, PM raised", ifelse(x$maiac %in% FALSE, "no MAIAC smoke, PM not raised", NA))))
t1 <- do.call(rbind, lapply(split(x[!is.na(grp), ], grp[!is.na(grp)]), function(z) data.frame(home_days = nrow(z), homes = length(unique(z$location_id)), dust_median = signif(median(z$dust_mean), 3), dust_p90 = signif(quantile(z$dust_mean, 0.9), 3),
  pct_dust_5_or_more = round(100 * mean(z$dust_mean >= THRESH[1])), pct_dust_10_or_more = round(100 * mean(z$dust_mean >= THRESH[2])), wildfire_pm10_median = signif(median(z$wf_mean, na.rm = TRUE), 3),
  pct_wildfire_pm10_0.5_or_more = round(100 * mean(z$wf_mean >= 0.5, na.rm = TRUE)), outdoor_pm25_median = round(median(z$out_ref, na.rm = TRUE), 1))))
t1 <- cbind(days = rownames(t1), t1); cat("\n1. Modelled dust and wildfire PM10 on MAIAC smoke days and other days (Europe):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "dust_on_maiac_days.csv"), row.names = FALSE)

slope <- function(z) { z <- z[is.finite(z$in_pm) & is.finite(z$out_ref), ]; z <- z[ave(z$out_ref, z$location_id, FUN = length) >= 3, ]; if (length(unique(z$location_id)) < MIN_HOMES) return(c(NA, NA, length(unique(z$location_id)), nrow(z)))
  u <- z$out_ref - ave(z$out_ref, z$location_id); y <- z$in_pm - ave(z$in_pm, z$location_id); b <- sum(u * y) / sum(u^2); e <- y - b * u; c(b, sqrt(sum(tapply(u * e, z$location_id, sum)^2)) / sum(u^2), length(unique(z$location_id)), nrow(z)) }
fmt <- function(s) if (is.na(s[1])) NA else sprintf("%.3f (%.3f to %.3f)", s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2])
sm <- x$maiac %in% TRUE & x$rise %in% TRUE; cl <- x$maiac %in% FALSE & x$rise %in% FALSE
sets <- list("all MAIAC smoke days with PM raised (as script 77)" = rep(TRUE, nrow(x)), "dust under 5" = x$dust_mean < THRESH[1], "dust under 2" = x$dust_mean < 2, "CAMS wildfire PM10 0.5 or more" = is.finite(x$wf_mean) & x$wf_mean >= 0.5,
             "dust 5 or more (dust days only)" = x$dust_mean >= THRESH[1])
t2 <- do.call(rbind, lapply(names(sets), function(n) { a <- slope(x[sm & sets[[n]], ]); b <- slope(x[cl & x$dust_mean < THRESH[1], ]); data.frame(smoke_days_kept = n, homes = a[3], smoke_days = a[4], slope_smoke_days = fmt(a), slope_other_days_dust_under_5 = fmt(b), smoke_minus_other = if (is.na(a[1])) NA else round(a[1] - b[1], 3)) }))
cat("\n2. Share of outdoor PM2.5 reaching indoors on European MAIAC smoke days, with dust days removed:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "maiac_without_dust.csv"), row.names = FALSE)

he <- function(z, lab) { a <- slope(z[z$heat, ]); b <- slope(z[!z$heat, ]); data.frame(days = lab, homes_heat = a[3], heatwave_days = a[4], slope_heatwave_days = fmt(a), slope_other_days = fmt(b),
  heat_effect = if (is.na(a[1]) || is.na(b[1])) NA else sprintf("%.3f (%.3f to %.3f)", a[1] - b[1], a[1] - b[1] - 1.96 * sqrt(a[2]^2 + b[2]^2), a[1] - b[1] + 1.96 * sqrt(a[2]^2 + b[2]^2))) }
t3 <- rbind(he(x, "all warm-season days"), he(x[x$dust_mean < THRESH[1], ], "dust under 5"), he(x[x$dust_mean < 2, ], "dust under 2"), he(x[x$dust_mean >= THRESH[1], ], "dust 5 or more"))
cat("\n3. Heat effect on the share of outdoor PM2.5 reaching indoors (Europe, no smoke label used), with and without dust days.\n   Simple difference of within-home slopes, so the level differs from the paper's model; what matters is whether it changes:\n"); print(t3, row.names = FALSE)
write.csv(t3, file.path(odir, "heat_effect_without_dust.csv"), row.names = FALSE)
cat("   % of heatwave days with dust 5 or more:", round(100 * mean(x$dust_mean[x$heat] >= THRESH[1])), "; of other days:", round(100 * mean(x$dust_mean[!x$heat] >= THRESH[1])), "\n")
cat("\nFiles in", odir, "\n"); options(op)
