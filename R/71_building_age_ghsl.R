# 71_building_age_ghsl.R
# A harmonized construction period for every home from the JRC GHS-AGE R2025A raster (100 m, World Mollweide), and the
# LBNL model of scripts 52 and 70 re-run with it in North America and Europe ("model B": the same age source on both
# continents).
#   GHS-AGE gives, per 100 m cell, the 5-year epoch in which the cell first reached half of its 2020 built-up surface:
#     0 not built-up, 1 before 1975, 2 1975-80, ..., 10 2015-20. Everything before 1975 is one class, which matters for
#     Europe, so that class is set to 1960 (main) and 1930 / 1970 (sensitivity).
#   Home value: the home's own cell if built-up, else the built-up-area median of cells within 250 m.
#   The whole global file (661 MB) is downloaded once, so no home location is sent anywhere.
#   Steps: (1) download and extract; (2) check GHS-AGE against ACS tract year built in the United States; (3) re-run the
#   model with the GHS-AGE year in both regions. Normalized leakage scales air exchange linearly, so predictions are
#   rescaled from scripts 52 and 70 (same floor area, height, shelter, wind and temperature difference).
# Inputs : ag_sites.csv, census/ag_indoor_tract.csv, airexchange/home_predicted.csv (52), airexchange/europe_home_predicted.csv (70)
# Outputs: data/derived/buildings/home_ghs_age.csv (per home; stays on this computer)
#          data/derived/airexchange/ghs_age_{coverage,vs_acs,model,sensitivity,age_vs_measured}.csv (aggregates)
# Needs terra.

suppressPackageStartupMessages(library(terra))
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
gdir <- file.path(root, "data", "raw", "ghsl"); dir.create(gdir, recursive = TRUE, showWarnings = FALSE)
op <- options(width = 220, timeout = 86400); MIN_N <- 5; P <- 0.84; K <- 0.21
PRE1975 <- 1960; PRE_SENS <- c(1930, 1960, 1970); BUFFER_M <- 250
NAME <- "GHS_AGE_1975052020_GLOBE_R2025A_54009_100_V1_0"
URL <- paste0("https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/GHS_AGE_GLOBE_R2025A/V1-0/", NAME, ".zip")
# resumable download with the system curl (keeps a partial file and continues it); falls back to R's downloader
getf <- function(url, f) { if (nzchar(Sys.which("curl"))) { st <- system2("curl", c("-L", "-f", "-sS", "-C", "-", "--retry", "5", "--retry-delay", "30", "--speed-time", "300", "--speed-limit", "1000", "-o", shQuote(f), shQuote(url))); if (st != 0) stop("curl exit status ", st) }
  else download.file(url, f, mode = "wb", quiet = TRUE, method = "libcurl") }
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA
cls_year <- function(k, pre = PRE1975) ifelse(k == 1, pre, ifelse(k >= 2 & k <= 10, 1975 + 5 * (k - 2) + 2.5, NA))
nl <- function(year, fa) exp(20.7 - 0.0107 * year - 0.0022 * fa)

# ---- 1. download and extract ----------------------------------------------------------------------------------------
tif <- list.files(gdir, pattern = paste0(NAME, "\\.tif$"), recursive = TRUE, full.names = TRUE)[1]
if (is.na(tif)) { zf <- file.path(gdir, paste0(NAME, ".zip"))
  # the JRC server sometimes answers 503 (busy); try up to TRIES times, waiting longer each time
  TRIES <- 12
  for (i in seq_len(TRIES)) { if (file.exists(zf) && file.size(zf) >= 6e8) break
    cat("downloading GHS-AGE (661 MB; resumes a partial file), attempt", i, "of", TRIES, "...\n")
    ok <- try(getf(URL, zf), silent = TRUE)
    if (!inherits(ok, "try-error") && file.exists(zf) && file.size(zf) >= 6e8) break
    w <- min(60 * i, 600); cat("  server not available (", if (inherits(ok, "try-error")) trimws(as.character(ok)) else "incomplete file", "); waiting", w, "s\n"); Sys.sleep(w) }
  if (!file.exists(zf) || file.size(zf) < 6e8) stop("GHS-AGE could not be downloaded after ", TRIES, " attempts; the JRC server may be down - try again later")
  unzip(zf, exdir = gdir); tif <- list.files(gdir, pattern = paste0(NAME, "\\.tif$"), recursive = TRUE, full.names = TRUE)[1]; if (is.na(tif)) stop("no .tif in the zip") }
r <- rast(tif)

af <- file.path(rdir, "buildings", "home_ghs_age.csv")
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]; s$lat <- as.numeric(s$lat); s$lon <- as.numeric(s$lon)
na <- read.csv(file.path(odir, "home_predicted.csv"), stringsAsFactors = FALSE); na$region <- "North America"
eu <- read.csv(file.path(odir, "europe_home_predicted.csv"), stringsAsFactors = FALSE); eu$region <- "Europe"
tr <- read.csv(file.path(rdir, "census", "ag_indoor_tract.csv"), stringsAsFactors = FALSE)
ids <- unique(c(na$location_id, eu$location_id, tr$location_id)); s <- s[s$location_id %in% ids & is.finite(s$lat) & is.finite(s$lon), ]
if (!file.exists(af) || !all(s$location_id %in% read.csv(af)$location_id)) {
  v <- project(vect(s, geom = c("lon", "lat"), crs = "EPSG:4326"), crs(r))
  own <- extract(r, v, ID = FALSE)[, 1]
  nb <- extract(r, buffer(v, BUFFER_M), ID = TRUE); names(nb) <- c("ID", "k"); nb <- nb[!is.na(nb$k) & nb$k > 0, ]
  med <- tapply(nb$k, nb$ID, function(x) sort(x)[ceiling(length(x) / 2)]); pre <- tapply(nb$k, nb$ID, function(x) mean(x == 1))
  i <- seq_len(nrow(s)); s$ghs_own <- own; s$ghs_250m <- as.integer(med[as.character(i)]); s$ghs_pre1975_share_250m <- round(as.numeric(pre[as.character(i)]), 3)
  s$ghs_class <- ifelse(!is.na(own) & own > 0, own, s$ghs_250m); s$ghs_from <- ifelse(!is.na(own) & own > 0, "own cell", ifelse(is.na(s$ghs_250m), "none", "250 m median"))
  write.csv(s[, c("location_id", "ghs_own", "ghs_250m", "ghs_pre1975_share_250m", "ghs_class", "ghs_from")], af, row.names = FALSE) }
a <- read.csv(af, stringsAsFactors = FALSE)
reg <- rbind(unique(na[, c("location_id", "region")]), unique(eu[, c("location_id", "region")]))
a2 <- merge(a, reg, by = "location_id")
t0 <- do.call(rbind, lapply(split(a2, a2$region), function(z) data.frame(region = z$region[1], homes = nrow(z), pct_own_cell = round(100 * mean(z$ghs_from == "own cell")), pct_250m = round(100 * mean(z$ghs_from == "250 m median")),
  pct_none = round(100 * mean(z$ghs_from == "none")), pct_before_1975 = round(100 * mean(z$ghs_class == 1, na.rm = TRUE)), pct_1975_1999 = round(100 * mean(z$ghs_class %in% 2:6)), pct_2000_on = round(100 * mean(z$ghs_class %in% 7:10)))))
cat("\n1. GHS-AGE coverage and construction periods at the homes:\n"); print(t0, row.names = FALSE); write.csv(t0, file.path(odir, "ghs_age_coverage.csv"), row.names = FALSE)

# ---- 2. GHS-AGE against ACS tract year built (United States) ------------------------------------------------------------
u <- merge(a, tr[, c("location_id", "median_year_built", "share_built_pre1980")], by = "location_id"); u <- u[is.finite(u$median_year_built) & !is.na(u$ghs_class), ]
u$ghs_year <- cls_year(u$ghs_class); post <- u$ghs_class >= 2
sp <- function(x, y) { k <- is.finite(x) & is.finite(y); if (sum(k) < 15) return(c(NA, NA)); ct <- suppressWarnings(cor.test(x[k], y[k], method = "spearman")); c(round(ct$estimate, 2), signif(ct$p.value, 2)) }
t1 <- rbind(data.frame(comparison = "GHS-AGE class and ACS tract median year built, all homes", homes = nrow(u), spearman = sp(u$ghs_class, u$median_year_built)[1], p = sp(u$ghs_class, u$median_year_built)[2]),
  data.frame(comparison = "same, homes where GHS-AGE says 1975 or later", homes = sum(post), spearman = sp(u$ghs_class[post], u$median_year_built[post])[1], p = sp(u$ghs_class[post], u$median_year_built[post])[2]),
  data.frame(comparison = "GHS-AGE pre-1975 share within 250 m and ACS share built before 1980", homes = sum(is.finite(u$ghs_pre1975_share_250m)), spearman = sp(u$ghs_pre1975_share_250m, u$share_built_pre1980)[1], p = sp(u$ghs_pre1975_share_250m, u$share_built_pre1980)[2]))
cat("\n2. GHS-AGE against ACS tract year built, United States:\n"); print(t1, row.names = FALSE)
u$acs_band <- cut(u$median_year_built, c(-Inf, 1959, 1974, 1989, 1999, Inf), c("before 1960", "1960-74", "1975-89", "1990-99", "2000 on"))
u$ghs_band <- cut(u$ghs_year, c(-Inf, 1974, 1989, 1999, Inf), c("GHS before 1975", "GHS 1975-89", "GHS 1990-99", "GHS 2000 on"))
xt <- as.data.frame.matrix(table(u$acs_band, u$ghs_band)); xt <- cbind(acs_tract_median_year_built = rownames(xt), xt); xt[, -1][xt[, -1] > 0 & xt[, -1] < MIN_N] <- NA
cat("\n   Homes by ACS band (rows) and GHS-AGE band (columns); cells under", MIN_N, "blanked:\n"); print(xt, row.names = FALSE)
cat("   median ACS year where GHS-AGE says before 1975:", md(u$median_year_built[u$ghs_class == 1]), "; where 1975 or later, difference GHS minus ACS (years):", md(u$ghs_year[post] - u$median_year_built[post]), "\n")
write.csv(rbind(transform(t1, detail = ""), data.frame(comparison = "cross-table", homes = nrow(u), spearman = NA, p = NA, detail = paste(capture.output(print(xt, row.names = FALSE)), collapse = " | "))), file.path(odir, "ghs_age_vs_acs.csv"), row.names = FALSE)

# ---- 3. the model with GHS-AGE construction year --------------------------------------------------------------------
# rescale script 52 and 70 predictions: AER is proportional to normalized leakage
m <- rbind(na[, c("region", "location_id", "season", "NL", "floor_m2", "aer_pred", "aer_obs", "finf_obs")], eu[, c("region", "location_id", "season", "NL", "floor_m2", "aer_pred", "aer_obs", "finf_obs")])
m <- merge(m, a[, c("location_id", "ghs_class")], by = "location_id"); m <- m[!is.na(m$ghs_class), ]
redo <- function(pre) { y <- cls_year(m$ghs_class, pre); aer <- m$aer_pred * nl(y, m$floor_m2) / m$NL; data.frame(m, year_ghs = y, aer_b = aer, finf_b = P * aer / (aer + K)) }
mb <- redo(PRE1975); mb$finf_a <- P * mb$aer_pred / (mb$aer_pred + K)
spr <- function(x, y) { k <- is.finite(x) & is.finite(y); if (sum(k) < 15) return(NA); sprintf("%.2f (%d, p=%.2g)", cor(x[k], y[k], method = "spearman"), sum(k), suppressWarnings(cor.test(x[k], y[k], method = "spearman"))$p.value) }
t2 <- do.call(rbind, lapply(split(mb, list(mb$region, mb$season), drop = TRUE), function(z) data.frame(region = z$region[1], season = z$season[1], homes = nrow(z),
  model_a_age = ifelse(z$region[1] == "Europe", "1975 for all", "ACS tract median"), predicted_aer_a = md(z$aer_pred), predicted_aer_b_ghs = md(z$aer_b), measured_aer = md(z$aer_obs),
  spearman_aer_a = spr(z$aer_pred, z$aer_obs), spearman_aer_b = spr(z$aer_b, z$aer_obs), predicted_finf_a = md(z$finf_a), predicted_finf_b = md(z$finf_b), measured_finf = md(z$finf_obs),
  spearman_finf_a = spr(z$finf_a, z$finf_obs), spearman_finf_b = spr(z$finf_b, z$finf_obs), row.names = NULL)))
cat("\n3. Model A (script 52: ACS year; script 70: 1975 for all) against model B (GHS-AGE year, pre-1975 =", PRE1975, ") - medians and Spearman (homes, p):\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "ghs_age_model.csv"), row.names = FALSE)

t3 <- do.call(rbind, lapply(PRE_SENS, function(pre) { z0 <- redo(pre); do.call(rbind, lapply(split(z0, z0$region), function(z) { c0 <- grepl("^cold", z$season)
  data.frame(region = z$region[1], pre1975_year = pre, predicted_aer_cold = md(z$aer_b[c0]), measured_aer_cold = md(z$aer_obs[c0]), spearman_aer_cold = spr(z$aer_b[c0], z$aer_obs[c0]),
             predicted_finf_cold = md(z$finf_b[c0]), predicted_finf_warm = md(z$finf_b[!c0]), spearman_finf_warm = spr(z$finf_b[!c0], z$finf_obs[!c0])) })) }))
cat("\n4. Sensitivity to the year given to the pre-1975 class:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "ghs_age_sensitivity.csv"), row.names = FALSE)

# does building age itself track measured ventilation? (no model, no floor area)
t4 <- do.call(rbind, lapply(split(mb, list(mb$region, mb$season), drop = TRUE), function(z) data.frame(region = z$region[1], season = z$season[1],
  ghs_class_vs_measured_aer = spr(-z$ghs_class, z$aer_obs), ghs_class_vs_measured_finf = spr(-z$ghs_class, z$finf_obs),
  measured_finf_before_1975 = md(z$finf_obs[z$ghs_class == 1]), measured_finf_1975_on = md(z$finf_obs[z$ghs_class >= 2]), measured_aer_before_1975 = md(z$aer_obs[z$ghs_class == 1]), measured_aer_1975_on = md(z$aer_obs[z$ghs_class >= 2]), row.names = NULL)))
cat("\n5. Building age alone against measured values (Spearman with older = higher, so the model expects positive):\n"); print(t4, row.names = FALSE)
write.csv(t4, file.path(odir, "ghs_age_vs_measured.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
