# 49_cams_wildfire_europe.R
# A better smoke label for European homes: modelled wildfire PM10 from the Copernicus Atmosphere Monitoring Service.
#
# Until now European smoke days were days with a large fire within 300 km (script 20), which says a fire was burning,
# not that its smoke reached the home. The CAMS European air-quality ensemble gives hourly surface "PM10, wildfires"
# (ug/m3) on a 0.1-degree (about 10 km) grid: the part of PM10 that the models attribute to wildfire emissions.
# CAMS lists this field as experimental (not routinely validated), so it is used as a label, not as a measurement.
#   years up to 2025: dataset cams-europe-air-quality-reanalyses (validated where available, otherwise interim)
#   2026            : dataset cams-europe-air-quality-forecasts, type "analysis" (three-year rolling archive)
# Whole-Europe monthly files are downloaded, so the provider never learns where a home is; the value for each home
# is looked up on this computer and the big files are deleted.
#
# Downloads use the Copernicus "cdsapi" client, which is Python (the one piece of this project that is not R: the
# service has no supported R client). It reads your key from ~/.cdsapirc. Before the first run:
#   pip install "cdsapi>=0.7.7"
#   on ads.atmosphere.copernicus.eu, open both datasets' Download tab once and accept the terms at the bottom.
# First run: leave MAX_MONTHS at 1 to check the download and the file layout; then set it to Inf.
#
# Inputs : ag_sites.csv, smoke_heat/home_day.csv.gz (32)
# Outputs: data/derived/cams/home_day_wildfire_pm10.csv.gz   (per home-day; stays on this computer)
#          data/derived/cams/{wildfire_pm10_distribution.csv, label_agreement.csv, outdoor_pm_by_label.csv,
#          smoke_heat_cams.csv, smoke_heat_cams_models.csv}   (aggregates)
# Needs ncdf4.

suppressPackageStartupMessages(library(ncdf4))
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "cams"); mdir <- file.path(odir, "per_month"); for (p in c(odir, mdir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 220)
MAX_MONTHS <- Inf      # set to Inf after a successful test run
PYTHON <- NULL         # the Python that has cdsapi; found automatically below, or give its full path here
ADS <- "https://ads.atmosphere.copernicus.eu/api"
THRESH <- c(1, 5)      # ug/m3 of wildfire PM10 (daily mean) that count as a smoke day: main and strict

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
  if (any(trimws(r) == "CDSAPI_OK")) "ok" else paste(tail(r, 1), collapse = " ") }
cand <- if (is.null(PYTHON)) unique(c(Sys.which(c("python", "python3")), "/opt/miniconda3/bin/python", path.expand("~/miniconda3/bin/python"), "/opt/anaconda3/bin/python", path.expand("~/anaconda3/bin/python"),
                                      "/opt/homebrew/bin/python3", "/usr/local/bin/python3", "/usr/bin/python3")) else PYTHON
cand <- cand[nzchar(cand) & file.exists(cand)]; res <- sapply(cand, try_py); PYTHON <- if (any(res == "ok")) cand[res == "ok"][1] else NA
if (!is.na(PYTHON)) cat("using", PYTHON, "for the download\n")
if (length(todo) && is.na(PYTHON)) stop("No Python with a working cdsapi package was found. What each one said:\n", paste0("  ", cand, ": ", res, collapse = "\n"),
  "\nIn Terminal run:  python -m pip install \"cdsapi>=0.7.7\"   (or set PYTHON at the top of this script to the Python that has it)")
q1 <- function(x) sprintf("[%s]", paste0("\"", x, "\"", collapse = ", "))
get <- function(dataset, req, dest) { out <- suppressWarnings(system2(PYTHON, c(shQuote(py), shQuote(dataset), shQuote(req), shQuote(dest)), stdout = TRUE, stderr = TRUE))
  ok <- file.exists(dest) && file.size(dest) > 1000; if (!ok) { unlink(dest); attr(ok, "msg") <- paste(tail(out, 6), collapse = "\n  ") }; ok }
download <- function(m) { y <- substr(m, 1, 4); mm <- substr(m, 6, 7); dest <- file.path(odir, paste0("raw_", m, ".zip")); msg <- NULL
  if (as.integer(y) <= as.integer(format(Sys.Date(), "%Y")) - 1) for (ty in c("validated_reanalysis", "interim_reanalysis")) {
    ok <- get("cams-europe-air-quality-reanalyses", sprintf("{\"variable\": [\"pm10_wildfires\"], \"model\": [\"ensemble\"], \"level\": [\"0\"], \"type\": [\"%s\"], \"year\": [\"%s\"], \"month\": [\"%s\"]}", ty, y, mm), dest)
    if (ok) return(list(file = dest, source = ty)); msg <- c(msg, paste0(ty, ": ", attr(ok, "msg"))) }
  last <- format(seq(as.Date(paste0(m, "-01")), by = "month", length.out = 2)[2] - 1)
  ok <- get("cams-europe-air-quality-forecasts", sprintf("{\"variable\": [\"pm10_wildfires\"], \"model\": [\"ensemble\"], \"level\": [\"0\"], \"date\": [\"%s-01/%s\"], \"type\": [\"analysis\"], \"time\": %s, \"leadtime_hour\": [\"0\"], \"data_format\": \"netcdf_zip\"}",
                                                    m, last, q1(sprintf("%02d:00", 0:23))), dest)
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
  ex <- file.path(odir, paste0("unzip_", m)); unlink(ex, recursive = TRUE)
  fl <- tryCatch(unzip(dl$file, exdir = ex), warning = function(w) character(0), error = function(e) character(0))
  if (!length(fl)) { file.copy(dl$file, file.path(odir, paste0("raw_", m, ".nc")), overwrite = TRUE); fl <- file.path(odir, paste0("raw_", m, ".nc")) }      # not a zip: a single NetCDF file
  fl <- fl[grepl("\\.nc$", fl)]; g <- do.call(rbind, lapply(fl, function(f) { x <- read_nc(f, m); x <- merge(attr(x, "cells"), x, by = "cell"); x }))
  g$date <- as.Date(g$time + 3600 * round(g$lon / 15))                                    # local solar day
  a <- aggregate(wf ~ location_id + date, g, function(v) c(mean = mean(v), max = max(v), n = length(v))); a <- data.frame(a[, 1:2], a$wf)
  a <- a[a$n >= 18, ]; names(a)[3:5] <- c("wf_mean", "wf_max", "hours"); a$source <- dl$source
  write.csv(a, file.path(mdir, paste0(m, ".csv")), row.names = FALSE)
  cat(sprintf("  %s (%s): %d files, %d home-days, wildfire PM10 daily mean: median %.3f, 99th percentile %.2f, max %.1f ug/m3\n", m, dl$source, length(fl), nrow(a), median(a$wf_mean), quantile(a$wf_mean, 0.99), max(a$wf_mean)))
  unlink(c(dl$file, fl)); unlink(ex, recursive = TRUE)
}
fs <- list.files(mdir, "\\.csv$", full.names = TRUE); if (!length(fs)) stop("no months were processed")
w <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE)); w$date <- as.Date(w$date); w <- w[!duplicated(w[, c("location_id", "date")]), ]
gz <- gzfile(file.path(odir, "home_day_wildfire_pm10.csv.gz"), "w"); write.csv(w, gz, row.names = FALSE); close(gz)
cat("\n", nrow(w), "home-days with CAMS wildfire PM10 from", length(fs), "of", length(ym), "months\n"); print(table(w$source))

# ---- 1. distribution and agreement with the fire-based label -----------------------------------------------------
x <- merge(d, w[, c("location_id", "date", "wf_mean", "wf_max")], by = c("location_id", "date")); x$fire <- as.integer(substr(x$class, 1, 1)) %in% 1:4
qs <- c(0.5, 0.75, 0.9, 0.95, 0.99, 1)
t1 <- data.frame(quantile = c("median", "75%", "90%", "95%", "99%", "max"), wildfire_pm10_daily_mean = signif(quantile(x$wf_mean, qs), 3), wildfire_pm10_daily_max = signif(quantile(x$wf_max, qs), 3))
t1 <- rbind(t1, data.frame(quantile = paste0("% of home-days at ", THRESH, " ug/m3 or more"), wildfire_pm10_daily_mean = round(100 * sapply(THRESH, function(k) mean(x$wf_mean >= k)), 2), wildfire_pm10_daily_max = NA))
cat("\n1. CAMS wildfire PM10 at European homes, warm season:\n"); print(t1, row.names = FALSE)
kap <- function(a, b) { po <- mean(a == b); pe <- mean(a) * mean(b) + mean(!a) * mean(!b); (po - pe) / (1 - pe) }
t2 <- do.call(rbind, lapply(THRESH, function(k) { c1 <- x$wf_mean >= k; data.frame(cams_threshold = k, home_days = nrow(x), pct_smoke_cams = round(100 * mean(c1), 1), pct_smoke_fire_within_300km = round(100 * mean(x$fire), 1),
  pct_both = round(100 * mean(c1 & x$fire), 1), pct_of_cams_days_with_fire_label = round(100 * mean(x$fire[c1]), 1), pct_of_fire_days_with_cams_label = round(100 * mean(c1[x$fire]), 1), kappa = round(kap(c1, x$fire), 2)) }))
cat("\n2. Agreement between the CAMS label and the fire-within-300-km label:\n"); print(t2, row.names = FALSE)
# does each label go with higher measured outdoor PM2.5 (relative to the home's usual)?
x$usual <- ave(x$out_ref, x$location_id, FUN = function(v) median(v, na.rm = TRUE)); x$anom <- x$out_ref - x$usual
x$grp <- interaction(ifelse(x$wf_mean >= THRESH[1], "CAMS smoke", "CAMS clear"), ifelse(x$fire, "fire within 300 km", "no fire"), sep = " / ")
t3 <- do.call(rbind, lapply(split(x, x$grp, drop = TRUE), function(z) data.frame(label = z$grp[1], home_days = nrow(z), homes = length(unique(z$location_id)), median_wildfire_pm10 = signif(median(z$wf_mean), 3),
  mean_outdoor_pm25 = round(mean(z$out_ref, na.rm = TRUE), 1), mean_outdoor_pm25_above_usual = round(mean(z$anom, na.rm = TRUE), 1), pct_days_5_above_usual = round(100 * mean(z$anom >= 5, na.rm = TRUE)))))
cat("\n3. Measured outdoor PM2.5 under each combination of labels:\n"); print(t3, row.names = FALSE)

# ---- 2. smoke and heat again, with the CAMS label ----------------------------------------------------------------
x <- x[order(x$location_id, x$date), ]
x <- do.call(rbind, lapply(split(x, x$location_id), function(z) { if (nrow(z) < 30) return(NULL); sx <- z$out_temp > unname(quantile(z$out_temp, 0.95, na.rm = TRUE)); sx[is.na(sx)] <- FALSE
  new <- !sx | c(TRUE, diff(as.numeric(z$date)) != 1) | !c(FALSE, head(sx, -1)); z$h <- as.numeric(sx & ave(as.numeric(sx), cumsum(new), FUN = sum) >= 2); z }))
x$io <- ifelse(is.finite(x$out_ref) & x$out_ref >= 3, x$in_pm / x$out_ref, NA)
fe <- function(df, y, xs) { df <- df[complete.cases(df[, c(y, xs)]), ]; keep <- names(which(table(df$location_id) >= 10)); df <- df[df$location_id %in% keep, ]; if (length(keep) < 20) return(NULL)
  dm <- function(v) v - ave(v, df$location_id); X <- sapply(xs, function(v) dm(df[[v]])); Y <- dm(df[[y]]); if (any(apply(X, 2, sd) == 0)) return(NULL)
  XtXi <- solve(crossprod(X)); b <- as.vector(XtXi %*% crossprod(X, Y)); u <- as.vector(Y - X %*% b); S <- rowsum(X * u, df$location_id); G <- nrow(S); N <- nrow(X)
  V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi * (N - 1) / (N - ncol(X) - length(keep))
  data.frame(term = xs, estimate = signif(b, 3), lo95 = signif(b - 1.96 * sqrt(diag(V)), 3), hi95 = signif(b + 1.96 * sqrt(diag(V)), 3), p = signif(2 * pnorm(-abs(b / sqrt(diag(V)))), 2), homes = length(keep), days = N) }
defs <- c(list("fire within 300 km (as in the paper)" = x$fire), setNames(lapply(THRESH, function(k) x$wf_mean >= k), paste0("CAMS wildfire PM10 >= ", THRESH, " ug/m3")))
t4 <- do.call(rbind, lapply(names(defs), function(nm) { z <- x[defs[[nm]] & is.finite(x$io), ]; a <- aggregate(io ~ location_id + h, z, mean); mm <- merge(a[a$h == 1, ], a[a$h == 0, ], by = "location_id", suffixes = c("_heat", "_other"))
  data.frame(smoke_definition = nm, smoke_days = nrow(z), smoke_heat_days = sum(z$h == 1), homes_with_both = nrow(mm), ratio_smoke_only = if (nrow(mm) >= 5) round(median(mm$io_other), 2) else NA,
             ratio_smoke_heat = if (nrow(mm) >= 5) round(median(mm$io_heat), 2) else NA, pct_homes_higher_in_heat = if (nrow(mm) >= 5) round(100 * mean(mm$io_heat > mm$io_other)) else NA,
             p_wilcoxon = if (nrow(mm) >= 5) signif(suppressWarnings(wilcox.test(mm$io_heat - mm$io_other))$p.value, 2) else NA) }))
cat("\n4. Indoor/outdoor PM2.5 ratio within homes, smoke days without and with a heatwave, under each smoke definition:\n"); print(t4, row.names = FALSE)
x$xo <- (x$out_ref - 10) * x$h
t5 <- do.call(rbind, lapply(names(defs), function(nm) { f <- fe(x[defs[[nm]], ], "in_pm", c("out_ref", "xo", "h")); if (is.null(f)) return(NULL)
  cbind(smoke_definition = nm, f[2, ], meaning = "extra indoor PM2.5 per unit outdoor PM2.5 on heatwave days (smoke days only)") }))
if (!is.null(t5)) { cat("\n5. Fixed-effects model on smoke days: does heat raise the indoor share of outdoor PM2.5?\n"); print(t5[, -2], row.names = FALSE); write.csv(t5, file.path(odir, "smoke_heat_cams_models.csv"), row.names = FALSE) }
write.csv(t1, file.path(odir, "wildfire_pm10_distribution.csv"), row.names = FALSE); write.csv(t2, file.path(odir, "label_agreement.csv"), row.names = FALSE)
write.csv(t3, file.path(odir, "outdoor_pm_by_label.csv"), row.names = FALSE); write.csv(t4, file.path(odir, "smoke_heat_cams.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
