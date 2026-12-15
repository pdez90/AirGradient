# 73_building_age_registers.R
# Construction year from national records for European homes, and the building model of script 70 re-run with it.
#   Netherlands: BAG building register (every building, its footprint and construction year 'bouwjaar'). The whole
#     country is downloaded once (933 MB GeoParquet, CC0 copy of the PDOK BAG-light extract), and homes are matched
#     to their own building locally (point in footprint, else nearest within 20 m).
#   Germany: Zensus 2022 buildings by construction decade on the 100 m grid (whole-country zip, ~22 MB). The home's
#     cell gives the local distribution; its median decade is the home's year.
# Whole-country files only, so no home location leaves this computer.
# Then: (1) coverage and the age distribution; (2) agreement with GHS-AGE (script 71, if run); (3) model with the
# register year against the model with 1975 for all, Spearman with CO2-decay air exchange and measured infiltration;
# (4) building age alone against the measured values.
# Predictions are rescaled from script 70: normalized leakage, and so air exchange, scale by exp(-0.0107 (year - 1975)).
# Inputs : ag_sites.csv, sites/site_attributes.csv (country), airexchange/europe_home_predicted.csv (70),
#          buildings/home_ghs_age.csv (71, optional)
# Outputs: data/derived/buildings/home_register_age.csv (per home; stays on this computer)
#          data/derived/airexchange/register_age_{coverage,model,vs_measured}.csv (aggregates)
# Needs sf, duckdb.

suppressPackageStartupMessages({ library(sf); library(DBI); library(duckdb) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
raw <- file.path(root, "data", "raw", "registers"); dir.create(raw, recursive = TRUE, showWarnings = FALSE)
op <- options(width = 220, timeout = 86400); MIN_N <- 5; P <- 0.84; K <- 0.21; MATCH_M <- 20
NL_URL <- "https://data.source.coop/cholmes/portolan-nl/kadaster/panden/bag-light.parquet"
DE_URL <- "https://www.destatis.de/static/DE/zensus/gitterdaten/Gebaeude_nach_Baujahr_Jahrzehnte.zip"
# resumable download with the system curl (keeps a partial file and continues it); falls back to R's downloader
getf <- function(url, f) { if (nzchar(Sys.which("curl"))) { st <- system2("curl", c("-L", "-f", "-sS", "-C", "-", "--retry", "5", "--retry-delay", "30", "--speed-time", "300", "--speed-limit", "1000", "-o", shQuote(f), shQuote(url))); if (st != 0) stop("curl exit status ", st) }
  else download.file(url, f, mode = "wb", quiet = TRUE, method = "libcurl") }
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 4) else NA
spr <- function(x, y) { k <- is.finite(x) & is.finite(y); if (sum(k) < 10) return(NA); sprintf("%.2f (%d, p=%.2g)", cor(x[k], y[k], method = "spearman"), sum(k), suppressWarnings(cor.test(x[k], y[k], method = "spearman"))$p.value) }
fetch <- function(url, f, min_bytes, tries = 8) { for (i in seq_len(tries)) { if (file.exists(f) && file.size(f) >= min_bytes) return(TRUE)
    cat("downloading", basename(f), "attempt", i, "...\n"); ok <- try(getf(url, f), silent = TRUE)
    if (!inherits(ok, "try-error") && file.exists(f) && file.size(f) >= min_bytes) return(TRUE); Sys.sleep(min(60 * i, 600)) }
  cat("  could not download", url, "\n"); FALSE }

s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]; s$lat <- as.numeric(s$lat); s$lon <- as.numeric(s$lon)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE); cc <- names(sa)[tolower(names(sa)) == "country"][1]
eu <- read.csv(file.path(odir, "europe_home_predicted.csv"), stringsAsFactors = FALSE)
h <- merge(s[s$location_id %in% eu$location_id & is.finite(s$lat), ], setNames(sa[, c("location_id", cc)], c("location_id", "country")), by = "location_id")
out <- list()

# ---- Netherlands: BAG ---------------------------------------------------------------------------------------------------
hn <- h[h$country == "Netherlands", ]
nf <- file.path(raw, "bag-light.parquet")
if (nrow(hn) && fetch(NL_URL, nf, 5e8)) {
  pt <- st_transform(st_as_sf(hn, coords = c("lon", "lat"), crs = 4326), 28992); xy <- st_coordinates(pt)
  con <- dbConnect(duckdb())
  cols <- dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM read_parquet('%s')", nf))$column_name
  if (!all(c("bouwjaar", "geom", "bbox") %in% cols)) stop("BAG file columns not as expected: ", paste(cols, collapse = ", "))
  dbWriteTable(con, "homes", data.frame(location_id = hn$location_id, x = xy[, 1], y = xy[, 2]), overwrite = TRUE)
  cand <- dbGetQuery(con, sprintf("SELECT h.location_id, p.identificatie, p.bouwjaar, p.geom FROM homes h JOIN read_parquet('%s') p
    ON p.bbox.xmin <= h.x + %d AND p.bbox.xmax >= h.x - %d AND p.bbox.ymin <= h.y + %d AND p.bbox.ymax >= h.y - %d", nf, MATCH_M, MATCH_M, MATCH_M, MATCH_M)); dbDisconnect(con, shutdown = TRUE)
  if (nrow(cand)) { g <- st_as_sfc(structure(lapply(cand$geom, as.raw), class = "WKB"), crs = 28992)
    cand$dist <- as.numeric(st_distance(g, pt[match(cand$location_id, hn$location_id), ], by_element = TRUE))
    cand <- cand[order(cand$location_id, cand$dist), ]; best <- cand[!duplicated(cand$location_id) & cand$dist <= MATCH_M, ]
    y <- ifelse(best$bouwjaar >= 1600 & best$bouwjaar <= 2026, best$bouwjaar, NA)
    out$nl <- data.frame(location_id = best$location_id, country = "Netherlands", source = "BAG building register", year = y, match_m = round(best$dist, 1), share_pre1945_cell = NA) } }

# ---- Germany: Zensus 2022 100 m grid -------------------------------------------------------------------------------------
hd <- h[h$country == "Germany", ]
dz <- file.path(raw, "zensus2022_gebaeude_baujahr_jahrzehnte.zip")
if (nrow(hd) && fetch(DE_URL, dz, 1e6)) {
  zl <- unzip(dz, list = TRUE)$Name; cat("Zensus zip contains:", paste(zl, collapse = "; "), "\n")
  num <- function(v) suppressWarnings(as.numeric(gsub(",", ".", gsub("[^0-9,.-]", "", v))))
  # class year from the column or category label: "Vor1919" -> 1899; "a1919bis1949" -> midpoint; "a2016undspaeter" -> 2017
  yr <- function(lab) { n <- as.numeric(regmatches(lab, gregexpr("(1[89]|20)[0-9]{2}", lab))[[1]]); if (!length(n)) return(NA)
    if (grepl("vor|before|bis", lab, ignore.case = TRUE) && length(n) == 1) return(n - 20); if (length(n) >= 2) return(mean(n[1:2]) + 0.5); if (grepl("sp(ae|.)ter|nach|after|later", lab, ignore.case = TRUE)) return(n + 1); NA }
  wmed <- function(v, w) { o <- order(v); v[o][which(cumsum(w[o]) >= sum(w) / 2)[1]] }
  pt <- st_transform(st_as_sf(hd, coords = c("lon", "lat"), crs = 4326), 3035); xy <- st_coordinates(pt)
  # one grid resolution: the median decade of the buildings in the home's cell (cells with few buildings are suppressed, shown as "-")
  grid <- function(res, tag) { fz <- zl[grepl(tag, zl, ignore.case = TRUE) & grepl("\\.csv$", zl, ignore.case = TRUE)][1]; if (is.na(fz)) return(NULL)
    ex <- unzip(dz, files = fz, exdir = raw); l1 <- readLines(ex, n = 1, warn = FALSE); sep <- if (grepl(";", l1)) ";" else ","
    enc <- if (validUTF8(rawToChar(readBin(ex, "raw", 2e5)))) "UTF-8-BOM" else "latin1"
    z <- read.csv(ex, sep = sep, colClasses = "character", check.names = FALSE, fileEncoding = enc, quote = "\"")
    xc <- grep("^x_mp", names(z), ignore.case = TRUE, value = TRUE)[1]; yc <- grep("^y_mp", names(z), ignore.case = TRUE, value = TRUE)[1]
    key <- paste(floor(xy[, 1] / res) * res + res / 2, floor(xy[, 2] / res) * res + res / 2)
    z$key <- paste(num(z[[xc]]), num(z[[yc]])); z <- z[z$key %in% key, ]
    cl <- setdiff(names(z), c(xc, yc, "key", grep("gitter|insgesamt|total|summe", names(z), ignore.case = TRUE, value = TRUE))); cy <- sapply(cl, yr); cl <- cl[is.finite(cy)]
    if (res == 100) cat("Zensus", tag, "columns:", paste(names(z), collapse = " | "), "\nconstruction classes used (column -> year):", paste(sprintf("%s -> %s", cl, cy[cl]), collapse = "; "), "\n")
    lg <- do.call(rbind, lapply(cl, function(k) data.frame(key = z$key, cy = cy[[k]], n = num(z[[k]]), row.names = NULL))); lg <- lg[is.finite(lg$n) & lg$n > 0, ]
    if (!nrow(lg)) return(NULL)
    agg <- do.call(rbind, lapply(split(lg, lg$key), function(g) data.frame(key = g$key[1], year = wmed(g$cy, g$n), share_pre1945_cell = round(sum(g$n[g$cy < 1945]) / sum(g$n), 2))))
    m <- merge(data.frame(location_id = hd$location_id, key = key), agg, by = "key"); m$source <- paste("Zensus 2022", tag, "grid (median decade)"); m }
  g100 <- grid(100, "100m"); g1k <- grid(1000, "1km")
  m <- rbind(g100, if (!is.null(g1k)) g1k[!g1k$location_id %in% g100$location_id, ])
  cat("Germany: ", sum(m$source == "Zensus 2022 100m grid (median decade)"), "homes from the 100 m cell,", sum(m$source != "Zensus 2022 100m grid (median decade)"), "from the 1 km cell (100 m cell suppressed)\n")
  if (!is.null(m) && nrow(m)) {
    out$de <- data.frame(location_id = m$location_id, country = "Germany", source = m$source, year = m$year, match_m = NA, share_pre1945_cell = m$share_pre1945_cell) } }

if (!length(out)) stop("no register data matched")
a <- do.call(rbind, out); write.csv(a, file.path(rdir, "buildings", "home_register_age.csv"), row.names = FALSE)

# ---- 1. coverage ---------------------------------------------------------------------------------------------------------
cold <- grepl("^cold", eu$season); has_aer <- unique(eu$location_id[cold & is.finite(eu$aer_obs)])
t1 <- do.call(rbind, lapply(split(a, a$country), function(z) { n0 <- sum(h$country == z$country[1]); data.frame(country = z$country[1], homes = n0, matched = sum(is.finite(z$year)), with_co2_aer = sum(z$location_id[is.finite(z$year)] %in% has_aer),
  median_year = md(z$year), pct_before_1945 = round(100 * mean(z$year < 1945, na.rm = TRUE)), pct_1945_1974 = round(100 * mean(z$year >= 1945 & z$year < 1975, na.rm = TRUE)), pct_1975_on = round(100 * mean(z$year >= 1975, na.rm = TRUE))) }))
cat("\n1. Construction year from national records:\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "register_age_coverage.csv"), row.names = FALSE)

gf <- file.path(rdir, "buildings", "home_ghs_age.csv")
if (file.exists(gf)) { g <- merge(a, read.csv(gf), by = "location_id"); g <- g[is.finite(g$year) & !is.na(g$ghs_class), ]
  cat("\n2. GHS-AGE (script 71) against the register year: Spearman", spr(g$ghs_class, g$year), "; register year where GHS-AGE says before 1975:", md(g$year[g$ghs_class == 1]),
      "; % of homes GHS-AGE calls before 1975 that the register also puts before 1975:", round(100 * mean(g$year[g$ghs_class == 1] < 1975)), "\n") }

# ---- 3. model with the register year ----------------------------------------------------------------------------------------
m <- merge(eu, a[is.finite(a$year), c("location_id", "country", "year")], by = "location_id")
m$aer_reg <- m$aer_pred * exp(-0.0107 * (pmin(pmax(m$year, 1900), 2020) - 1975)); m$finf_reg <- P * m$aer_reg / (m$aer_reg + K)
grp <- c(split(m, m$season), split(m, paste(m$country, m$season)))
t3 <- do.call(rbind, lapply(names(grp), function(k) { z <- grp[[k]]; data.frame(group = k, homes = nrow(z), median_register_year = md(z$year),
  predicted_aer_1975 = md(z$aer_pred), predicted_aer_register = md(z$aer_reg), measured_aer = md(z$aer_obs), spearman_aer_1975 = spr(z$aer_pred, z$aer_obs), spearman_aer_register = spr(z$aer_reg, z$aer_obs),
  predicted_finf_register = md(z$finf_reg), measured_finf = md(z$finf_obs), spearman_finf_1975 = spr(z$finf_pred, z$finf_obs), spearman_finf_register = spr(z$finf_reg, z$finf_obs)) }))
cat("\n3. Model with 1975 for all against the register year (Spearman: homes, p):\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "register_age_model.csv"), row.names = FALSE)

t4 <- do.call(rbind, lapply(names(grp), function(k) { z <- grp[[k]]; data.frame(group = k, age_vs_measured_aer = spr(-z$year, z$aer_obs), age_vs_measured_finf = spr(-z$year, z$finf_obs),
  measured_aer_before_1945 = md(z$aer_obs[z$year < 1945]), measured_aer_1945_on = md(z$aer_obs[z$year >= 1945]), measured_finf_before_1945 = md(z$finf_obs[z$year < 1945]), measured_finf_1945_on = md(z$finf_obs[z$year >= 1945])) }))
cat("\n4. Building age alone against measured values (older = higher; the model expects positive):\n"); print(t4, row.names = FALSE); write.csv(t4, file.path(odir, "register_age_vs_measured.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
