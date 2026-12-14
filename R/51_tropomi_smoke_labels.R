# 51_tropomi_smoke_labels.R
# One smoke indicator measured the same way on both continents (TROPOMI aerosol index), a check of every smoke
# label against the homes' own outdoor PM2.5, and the smoke-and-heat result under each label.
#
# TROPOMI (Sentinel-5P) UV aerosol index: positive values mean ultraviolet-absorbing particles (smoke, desert dust,
# volcanic ash) somewhere in the air column at the early-afternoon overpass. It cannot tell smoke from dust and it
# sees smoke aloft that may never reach the ground, so it is used here as a label to be checked, not as truth.
# Source: German Aerospace Center (DLR) daily global Level-3 composites on a 0.1-degree grid (CC BY 4.0),
# collection S5P_TROPOMI_L3_P1D_AI_v2. Whole-world daily files (a few MB each) are downloaded and deleted after the
# value at each home's grid cell is read on this computer, so the provider learns nothing about the homes.
#
# Labels compared (warm season; North America and Europe):
#   "paper"    the label used so far: HMS smoke plume (North America) or large fire within 300 km (Europe)  [script 21]
#   "TROPOMI"  aerosol index at the home's cell >= AI_CUT[1] (main) or AI_CUT[2] (strict)
#   "VIIRS"    50 MW or more of fire radiative power detected within 300 km (both regions; scripts 20, 20b)
#   "CAMS"     modelled wildfire PM10 >= CAMS_CUT ug/m3 (Europe only; script 49), if that file exists
#   each also "confirmed on the ground": label AND outdoor PM2.5 at least 5 ug/m3 above the home's usual level
# The cut-offs are fixed here, before looking at the smoke-and-heat results.
#
# First run: leave MAX_DAYS at 10 to check the download; then set it to Inf (about 1,200 days).
# Inputs : ag_sites.csv, smoke_heat/home_day.csv.gz (32); optional cams/home_day_wildfire_pm10.csv.gz (49)
# Outputs: data/derived/tropomi/home_day_ai.csv.gz             (per home-day; stays on this computer)
#          data/derived/tropomi/{ai_distribution.csv, labels_vs_hms.csv, labels_vs_cams.csv, label_check.csv, smoke_heat_by_label.csv}   (aggregates)
# Needs terra and jsonlite.

suppressPackageStartupMessages({ library(terra); library(jsonlite) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "tropomi"); ddir <- file.path(odir, "per_day"); ldir <- file.path(odir, "lists"); for (p in c(odir, ddir, ldir)) dir.create(p, showWarnings = FALSE)
op <- options(width = 230)
MAX_DAYS <- Inf        # set to Inf after a successful test run
AI_CUT <- c(1, 2); CAMS_CUT <- 0.5
STAC <- "https://geoservice.dlr.de/eoc/ogc/stac/v1/collections/S5P_TROPOMI_L3_P1D_AI_v2/items"
REG <- c("North America", "Europe")

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE); d <- d[d$rgroup %in% REG, ]
d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m")); d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
h <- merge(unique(d[, c("location_id", "rgroup")]), s, by = "location_id"); h$lat <- as.numeric(h$lat); h$lon <- as.numeric(h$lon); h <- h[is.finite(h$lat) & is.finite(h$lon), ]
days <- sort(table(d$date), decreasing = TRUE); cat(nrow(h), "homes;", length(days), "warm-season days with data\n")
curl <- function(args) suppressWarnings(system2("curl", args, stdout = TRUE, stderr = TRUE))

# ---- 1. list of daily files, month by month --------------------------------------------------------------------
listing <- function(ym) { f <- file.path(ldir, paste0(ym, ".csv")); if (file.exists(f)) return(read.csv(f, stringsAsFactors = FALSE))
  a <- as.Date(paste0(ym, "-01")); b <- seq(a, by = "month", length.out = 2)[2]; rf <- tempfile(fileext = ".json"); out <- NULL
  url <- sprintf("%s?limit=200&datetime=%sT00:00:00Z/%sT00:00:00Z", STAC, a, b)
  for (try in 1:4) { code <- curl(c("-sS", "--max-time", "120", "-w", shQuote("%{http_code}"), "-o", shQuote(rf), shQuote(url))); if (identical(tail(code, 1), "200")) break; Sys.sleep(10 * try) }
  if (!identical(tail(code, 1), "200")) { message("  could not list files for ", ym, " (HTTP ", tail(code, 1), ")"); return(NULL) }
  j <- fromJSON(rf, simplifyVector = FALSE); unlink(rf)
  out <- do.call(rbind, lapply(j$features, function(ft) { hr <- ft$assets$ai$href; if (is.null(hr)) return(NULL)
    day <- regmatches(ft$id, regexpr("[0-9]{8}$", ft$id)); if (!length(day)) day <- gsub("-", "", substr(ft$properties$start_datetime, 1, 10))
    data.frame(id = ft$id, date = as.character(as.Date(day, "%Y%m%d")), nrti = grepl("NRTI", ft$id), href = hr, stringsAsFactors = FALSE) }))
  if (is.null(out)) out <- data.frame(id = character(0), date = character(0), nrti = logical(0), href = character(0))
  if (length(j$features) >= 200) message("  ", ym, ": the list was cut at 200 files; some days may be missing")
  if (b <= Sys.Date()) write.csv(out, f, row.names = FALSE)             # only keep the list once the month is over
  out }

# ---- 2. download each day and read the homes' cells --------------------------------------------------------------
pts <- terra::vect(cbind(h$lon, h$lat), crs = "EPSG:4326")
todo <- as.Date(names(days)); todo <- todo[!file.exists(file.path(ddir, paste0(todo, ".csv")))]
if (is.finite(MAX_DAYS)) todo <- head(todo, MAX_DAYS)
cat(length(days) - sum(!file.exists(file.path(ddir, paste0(names(days), ".csv")))), "days already done;", length(todo), "to do in this run\n")
t0 <- Sys.time(); n_miss <- 0; n_ok <- 0
for (i in seq_along(todo)) { day <- todo[i]; li <- listing(format(day, "%Y-%m")); li <- if (is.null(li)) NULL else li[li$date == as.character(day), ]
  if (is.null(li) || !nrow(li)) { n_miss <- n_miss + 1; if (n_miss <= 5) message("  no file listed for ", day); if (n_miss >= 5 && n_ok == 0) stop("No files were found for the first five days. The archive may not go back that far, or the list request failed (see above)."); next }
  li <- li[order(li$nrti), ][1, ]; tf <- file.path(odir, "day.tif")                       # prefer the offline (final) product over near-real-time
  vals <- NULL
  for (try in 1:3) {                                                                   # a download can arrive truncated: check it reads, else fetch again
    unlink(tf); code <- curl(c("-sSL", "--max-time", "600", "-w", shQuote("%{http_code}"), "-o", shQuote(tf), shQuote(li$href)))
    if (!identical(tail(code, 1), "200")) { Sys.sleep(5 * try); next }
    vals <- tryCatch(suppressWarnings({ r <- terra::rast(tf)[[1]]; r <- terra::ifel(r > 1e30, NA, r)
      list(v = terra::extract(r, pts)[, 2], v3 = terra::extract(terra::focal(r, 3, "mean", na.rm = TRUE), pts)[, 2]) }), error = function(e) NULL)
    if (!is.null(vals)) break; Sys.sleep(5 * try) }
  if (is.null(vals)) { unlink(tf); message("  ", day, ": the file could not be downloaded or read after 3 tries; skipped (run again later to retry)"); n_miss <- n_miss + 1; next }
  v <- vals$v; v3 <- vals$v3
  write.csv(data.frame(location_id = h$location_id, date = as.character(day), ai = round(v, 3), ai_3x3 = round(v3, 3), product = ifelse(li$nrti, "near-real-time", "offline")), file.path(ddir, paste0(day, ".csv")), row.names = FALSE)
  unlink(tf); n_ok <- n_ok + 1
  if (i == 1 || i %% 50 == 0 || i == length(todo)) { el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    cat(sprintf("  %d of %d days (%s: %d%% of homes have a value, median %.2f), %.0f s per day, about %.1f h left\n", i, length(todo), day, round(100 * mean(is.finite(v))), median(v, na.rm = TRUE), el / i, el / i * (length(todo) - i) / 3600)) }
}
fs <- list.files(ddir, "\\.csv$", full.names = TRUE); if (!length(fs)) stop("no days were processed")
a <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE)); a$date <- as.Date(a$date)
gz <- gzfile(file.path(odir, "home_day_ai.csv.gz"), "w"); write.csv(a, gz, row.names = FALSE); close(gz)
cat("\nAerosol index for", length(fs), "of", length(days), "days (", format(min(a$date)), "to", format(max(a$date)), ")\n")

# ---- 3. labels ---------------------------------------------------------------------------------------------------
x <- merge(d, a[, c("location_id", "date", "ai", "ai_3x3")], by = c("location_id", "date"), all.x = TRUE)
x$ai[is.na(x$ai)] <- x$ai_3x3[is.na(x$ai)]                                  # fill single missing cells from their neighbours
cf <- file.path(rdir, "cams", "home_day_wildfire_pm10.csv.gz")
if (file.exists(cf)) { cm <- read.csv(cf, stringsAsFactors = FALSE); cm$date <- as.Date(cm$date); x <- merge(x, cm[, c("location_id", "date", "wf_mean")], by = c("location_id", "date"), all.x = TRUE) } else x$wf_mean <- NA
x$usual <- ave(x$out_ref, x$location_id, FUN = function(v) median(v, na.rm = TRUE)); x$anom <- x$out_ref - x$usual
x <- x[order(x$location_id, x$date), ]
x <- do.call(rbind, lapply(split(x, x$location_id), function(z) { if (nrow(z) < 60) return(NULL); sx <- z$out_temp > unname(quantile(z$out_temp, 0.95, na.rm = TRUE)); sx[is.na(sx)] <- FALSE
  new <- !sx | c(TRUE, diff(as.numeric(z$date)) != 1) | !c(FALSE, head(sx, -1)); z$h <- as.numeric(sx & ave(as.numeric(sx), cumsum(new), FUN = sum) >= 2); z }))
x$eu <- as.numeric(x$rgroup == "Europe")
LAB <- list("paper label (HMS plume in North America, fire within 300 km in Europe)" = as.integer(substr(x$class, 1, 1)) %in% 1:4)
for (k in AI_CUT) LAB[[sprintf("TROPOMI aerosol index >= %g", k)]] <- ifelse(is.na(x$ai), NA, x$ai >= k)
if (any(is.finite(x$wf_mean))) LAB[[sprintf("CAMS wildfire PM10 >= %g ug/m3 (Europe only)", CAMS_CUT)]] <- ifelse(is.na(x$wf_mean), NA, x$wf_mean >= CAMS_CUT)
ff <- file.path(rdir, "firms", "fire_radii_site_day.csv.gz")              # VIIRS fire detections around every home, both regions (scripts 20 and 20b)
if (file.exists(ff)) { fr <- read.csv(ff, stringsAsFactors = FALSE); v <- fr$frp_300km[match(paste(x$location_id, x$date), paste(fr$location_id, fr$date))]
  LAB[["VIIRS: 50 MW or more of fire within 300 km (both regions)"]] <- !is.na(v) & v >= 50 }
# North America only: every other label against the HMS smoke plumes drawn by NOAA analysts
hms <- as.integer(substr(x$class, 1, 1)) %in% 1:4; kap <- function(p, q) { po <- mean(p == q); pe <- mean(p) * mean(q) + mean(!p) * mean(!q); (po - pe) / (1 - pe) }
th <- do.call(rbind, lapply(names(LAB)[-1], function(nm) { l <- LAB[[nm]]; k <- x$eu == 0 & !is.na(l); if (sum(k) < 100 || grepl("CAMS", nm)) return(NULL); l <- l[k]; q <- hms[k]
  data.frame(label = nm, home_days = sum(k), pct_hms_plume = round(100 * mean(q), 1), pct_label = round(100 * mean(l), 1), pct_of_hms_days_with_label = round(100 * mean(l[q]), 1),
             pct_of_label_days_with_hms = if (sum(l) >= 5) round(100 * mean(q[l]), 1) else NA, kappa = round(kap(l, q), 2)) }))
if (!is.null(th)) { cat("\n1b. North America: each label against HMS smoke plumes:\n"); print(th, row.names = FALSE); write.csv(th, file.path(odir, "labels_vs_hms.csv"), row.names = FALSE) }
# Europe only: every other label against CAMS modelled wildfire PM10 (the best smoke indicator available there)
cn <- grep("CAMS", names(LAB), value = TRUE)
if (length(cn)) { cams <- LAB[[cn[1]]]
  te <- do.call(rbind, lapply(setdiff(names(LAB), cn), function(nm) { l <- LAB[[nm]]; k <- x$eu == 1 & !is.na(l) & !is.na(cams); if (sum(k) < 100) return(NULL); l <- l[k]; q <- cams[k]
    data.frame(label = sub("paper label.*", "paper label (fire within 300 km, script 21)", nm), home_days = sum(k), pct_cams_smoke = round(100 * mean(q), 1), pct_label = round(100 * mean(l), 1),
               pct_of_cams_days_with_label = if (sum(q) >= 5) round(100 * mean(l[q]), 1) else NA, pct_of_label_days_with_cams = if (sum(l) >= 5) round(100 * mean(q[l]), 1) else NA, kappa = round(kap(l, q), 2)) }))
  if (!is.null(te)) { cat("\n1c. Europe: each label against CAMS wildfire PM10 >=", CAMS_CUT, "ug/m3:\n"); print(te, row.names = FALSE); write.csv(te, file.path(odir, "labels_vs_cams.csv"), row.names = FALSE) } }
conf <- lapply(LAB, function(l) l & !is.na(x$anom) & x$anom >= 5); names(conf) <- paste(names(LAB), "+ outdoor PM2.5 5 above usual"); LAB <- c(LAB, conf)

t0a <- do.call(rbind, lapply(REG, function(r) { z <- x[x$rgroup == r, ]; data.frame(region = r, home_days = nrow(z), pct_with_aerosol_index = round(100 * mean(is.finite(z$ai)), 1),
  ai_median = signif(median(z$ai, na.rm = TRUE), 2), ai_p90 = signif(quantile(z$ai, 0.9, na.rm = TRUE), 2), ai_p99 = signif(quantile(z$ai, 0.99, na.rm = TRUE), 2), ai_max = signif(max(z$ai, na.rm = TRUE), 3)) }))
cat("\n1. TROPOMI aerosol index at homes:\n"); print(t0a, row.names = FALSE); write.csv(t0a, file.path(odir, "ai_distribution.csv"), row.names = FALSE)

# ---- 4. how well does each label follow measured outdoor PM2.5? ---------------------------------------------------
t1 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(names(LAB)[!grepl("\\+ outdoor", names(LAB))], function(nm) { l <- LAB[[nm]]; k <- x$rgroup == r & !is.na(l) & is.finite(x$anom); if (sum(k) < 100 || sum(l[k]) < 5) return(NULL)
  z <- x[k, ]; l <- l[k]; big <- z$anom >= 15
  data.frame(region = r, label = nm, home_days = nrow(z), pct_days_labelled_smoke = round(100 * mean(l), 1), outdoor_pm25_above_usual_smoke = round(mean(z$anom[l]), 1), outdoor_pm25_above_usual_other = round(mean(z$anom[!l]), 1),
             pct_smoke_days_5_above_usual = round(100 * mean(z$anom[l] >= 5)), pct_other_days_5_above_usual = round(100 * mean(z$anom[!l] >= 5)),
             pct_of_big_episodes_labelled = if (sum(big) >= 20) round(100 * mean(l[big])) else NA, big_episode_days = sum(big)) }))))
cat("\n2. Each label against the homes' own outdoor PM2.5 (a good label has a large gap between 'smoke' and 'other' and catches most big episodes;\n   a big episode is a day with outdoor PM2.5 15 ug/m3 or more above the home's usual level):\n"); print(t1, row.names = FALSE)
write.csv(t1, file.path(odir, "label_check.csv"), row.names = FALSE)

# ---- 5. smoke and heat under each label ---------------------------------------------------------------------------
fe <- function(df, y, xs) { df <- df[complete.cases(df[, c(y, xs)]), ]; keep <- names(which(table(df$location_id) >= 10)); df <- df[df$location_id %in% keep, ]; if (length(keep) < 20) return(NULL)
  dm <- function(v) v - ave(v, df$location_id); X <- sapply(xs, function(v) dm(df[[v]])); Y <- dm(df[[y]]); if (any(apply(X, 2, sd) == 0)) return(NULL)
  XtXi <- tryCatch(solve(crossprod(X)), error = function(e) NULL); if (is.null(XtXi)) return(NULL)
  b <- as.vector(XtXi %*% crossprod(X, Y)); u <- as.vector(Y - X %*% b); S <- rowsum(X * u, df$location_id); G <- nrow(S); N <- nrow(X)
  se <- sqrt(diag(XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi * (N - 1) / (N - ncol(X) - length(keep)))); data.frame(term = xs, b = b, se = se, homes = length(keep), days = N) }
x$xo <- (x$out_ref - 10) * x$h; x$oe <- x$out_ref * x$eu; x$he <- x$h * x$eu; x$xe <- x$xo * x$eu; x$io <- ifelse(is.finite(x$out_ref) & x$out_ref >= 3, x$in_pm / x$out_ref, NA)
est <- function(f, i) if (is.null(f)) NA_character_ else sprintf("%.2f (%.2f to %.2f)", f$b[i], f$b[i] - 1.96 * f$se[i], f$b[i] + 1.96 * f$se[i])
ratio <- function(z) { z <- z[is.finite(z$io), ]; if (!nrow(z)) return(c(NA, NA, 0)); a <- aggregate(io ~ location_id + h, z, mean); mm <- merge(a[a$h == 1, ], a[a$h == 0, ], by = "location_id")
  if (nrow(mm) < 5) c(NA, NA, nrow(mm)) else c(round(median(mm$io.y), 2), round(median(mm$io.x), 2), nrow(mm)) }
t2 <- do.call(rbind, lapply(c("every warm-season day (no smoke label; the paper's primary analysis)", names(LAB)), function(nm) { k <- if (grepl("^every", nm)) rep(TRUE, nrow(x)) else LAB[[nm]] %in% TRUE; z <- x[k, ]
  if (grepl("CAMS", nm)) z <- z[z$eu == 1, ]
  fn <- fe(z[z$eu == 0, ], "in_pm", c("out_ref", "xo", "h")); fu <- fe(z[z$eu == 1, ], "in_pm", c("out_ref", "xo", "h")); fp <- if (grepl("CAMS", nm)) NULL else fe(z, "in_pm", c("out_ref", "xo", "h", "oe", "he", "xe"))
  rn <- ratio(z[z$eu == 0, ]); ru <- ratio(z[z$eu == 1, ])
  data.frame(smoke_definition = nm, days_na = sum(z$eu == 0), heat_days_na = sum(z$eu == 0 & z$h == 1), days_europe = sum(z$eu == 1), heat_days_europe = sum(z$eu == 1 & z$h == 1),
             heat_effect_north_america = est(fn, 2), heat_effect_europe = est(fu, 2), europe_minus_north_america = est(fp, 6), p_difference = if (is.null(fp)) NA else signif(2 * pnorm(-abs(fp$b[6] / fp$se[6])), 2),
             ratio_na_no_heat = rn[1], ratio_na_heat = rn[2], ratio_europe_no_heat = ru[1], ratio_europe_heat = ru[2]) }))
cat("\n3. Smoke and heat under each smoke definition. 'Heat effect' = extra indoor PM2.5 per unit outdoor PM2.5 on heatwave days (95% interval);\n   'ratio' = median within-home indoor/outdoor PM2.5 ratio on days without and with a heatwave:\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "smoke_heat_by_label.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
