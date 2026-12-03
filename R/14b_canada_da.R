# =============================================================================
# Canada: link indoor AirGradient homes to 2021 Census dissemination areas (DAs)
# (the Canadian counterpart of script 14's U.S. census tracts)
#
# 1. DA of each Canadian indoor home: Statistics Canada 2021 DA cartographic
#    boundary file (lda_000b21a_e.zip, Lambert conformal conic, NAD83), point in polygon.
# 2. DA characteristics from the 2021 Census Profile web data service (SDMX REST,
#    dataflow DF_DA; no key needed). Characteristic IDs are looked up by name
#    from the codelist at run time, so the script does not depend on hard-coded IDs:
#      population, land area, density, structural type (single-detached, apartment
#      5+ storeys), tenure (renter), period of construction, median household income 2020.
# 3. Urbanicity (U.S. analogue): rural = DA density < 400 people/km2 (Statistics
#    Canada population-centre threshold); urban core = >= 1,930/km2 (= 5,000 per
#    square mile, the U.S. cut in script 14); otherwise suburban.
# 4. Comparison with all households in the same provinces (province profile,
#    dataflow DF_PR when available) and links to the ventilation / smoke metrics
#    (scripts 22 and 25): medians by income, construction period and urbanicity.
#
# Outputs: data/derived/census_canada/ag_indoor_da.csv   (PRIVATE: contains DA identifiers)
#          data/derived/census_canada/da_vs_province.csv, by_group.csv
# Needs sf. Downloads ~80 MB (boundary file, cached in data/raw).
# =============================================================================

library(sf)
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
cdir <- file.path(rdir, "census_canada"); dir.create(cdir, showWarnings = FALSE)
raw  <- file.path(root, "data", "raw")
api  <- "https://api.statcan.gc.ca/census-recensement/profile/sdmx/rest"
op <- options(width = 200)

ua  <- "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"
hdr <- c("-A", shQuote(ua), "-H", shQuote("Accept: */*"), "-H", shQuote("Accept-Language: en-CA,en;q=0.9"))
get <- function(url, dest) {
  if (file.exists(dest) && file.size(dest) > 1000) return(TRUE)
  code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "900", hdr,
                                             "-w", shQuote("%{http_code}"), "-o", shQuote(dest), shQuote(url)), stdout = TRUE, stderr = TRUE))
  ok <- identical(tail(code, 1), "200") && file.exists(dest) && file.size(dest) > 1000
  if (!ok) { cat("  download failed (HTTP", tail(code, 1), "):", url, "\n"); unlink(dest) }
  ok
}
fetch_text <- function(url) {
  tf <- tempfile(); code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "300", hdr, "-w", shQuote("%{http_code}"),
                                                                "-o", shQuote(tf), shQuote(url)), stdout = TRUE, stderr = TRUE))
  txt <- if (file.exists(tf)) readLines(tf, warn = FALSE, encoding = "UTF-8") else character(0); unlink(tf)
  attr(txt, "code") <- tail(code, 1); txt
}

# ---- 1. homes and their DA ---------------------------------------------------------------------------------
s  <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)
s  <- merge(s, sa[, c("location_id", "country")])
s  <- s[s$country == "Canada" & s$location_type == "Indoor" & s$model_class != "outdoor" & !is.na(s$lat), ]
cat("Canadian indoor homes with coordinates:", nrow(s), "\n")
# boundary file: Statistics Canada shapefile, else the geo.ca mirror (file geodatabase), else a copy you saved by hand
cands <- list(
  c(file.path(raw, "lda_000b21a_e.zip"),
    "https://www12.statcan.gc.ca/census-recensement/2021/geo/sip-pis/boundary-limites/files-fichiers/lda_000b21a_e.zip"),
  c(file.path(raw, "dissemination_areas_en.gdb.zip"),
    "https://download-telecharger.services.geo.ca/pub/statcan_statcan/Census_Recensement/dissemination_areas/dissemination_areas_en.gdb.zip"))
zf <- NULL
for (cnd in cands) if (get(cnd[2], cnd[1])) { zf <- cnd[1]; break }
if (is.null(zf)) stop("Could not download a DA boundary file. In a browser, download either\n  ", cands[[1]][2], "\n  or ",
                      cands[[2]][2], "\ninto ", raw, " (keep the file name) and rerun.")
cat("Boundary file:", basename(zf), "\n")
td <- tempfile(); dir.create(td); unzip(zf, exdir = td)
shp <- list.files(td, "\\.shp$", full.names = TRUE, recursive = TRUE)
if (length(shp)) da <- st_read(shp[1], quiet = TRUE) else {
  gdb <- list.files(td, "\\.gdb$", full.names = TRUE, recursive = TRUE, include.dirs = TRUE)[1]
  lyr <- st_layers(gdb)$name; cat("  geodatabase layers:", paste(lyr, collapse = ", "), "\n")
  da <- st_read(gdb, layer = lyr[1], quiet = TRUE)
}
names(da)[toupper(names(da)) %in% c("DAUID", "DGUID", "PRUID", "LANDAREA")] <- toupper(names(da)[toupper(names(da)) %in% c("DAUID", "DGUID", "PRUID", "LANDAREA")])
if (!"DAUID" %in% names(da)) stop("No DAUID column in the boundary file; columns: ", paste(names(da), collapse = ", "))
if (!"PRUID" %in% names(da)) da$PRUID <- substr(da$DAUID, 1, 2)
pts <- st_transform(st_as_sf(s[, c("location_id", "lat", "lon")], coords = c("lon", "lat"), crs = 4326), st_crs(da))
keepcols <- intersect(c("DAUID", "DGUID", "PRUID", "LANDAREA"), names(da))
j <- suppressMessages(st_join(pts, da[, keepcols], join = st_within))
miss <- is.na(j$DAUID)
if (any(miss)) {                      # points on water or just outside: nearest DA
  nn <- st_nearest_feature(pts[miss, ], da); j$DAUID[miss] <- da$DAUID[nn]; if ("DGUID" %in% keepcols) j$DGUID[miss] <- da$DGUID[nn]
  j$PRUID[miss] <- da$PRUID[nn]; if ("LANDAREA" %in% keepcols) j$LANDAREA[miss] <- da$LANDAREA[nn]
}
unlink(td, recursive = TRUE)
hm <- st_drop_geometry(j)
if (!"DGUID" %in% names(hm) || all(is.na(hm$DGUID))) hm$DGUID <- paste0("2021S0512", hm$DAUID)
cat("Homes linked to a DA:", sum(!is.na(hm$DAUID)), "in", length(unique(hm$DAUID)), "DAs (", sum(miss), "by nearest DA )\n")

# ---- 2. characteristic IDs from the codelist ---------------------------------------------------------------------
cl <- paste(fetch_text(paste0(api, "/codelist/STC_CP/CL_CHARACTERISTIC")), collapse = " ")
writeLines(cl, file.path(cdir, "characteristic_codelist.xml"))      # kept for checking
# one chunk per <...:Code ...> element; take its id and its English name
chunks <- strsplit(cl, "<([A-Za-z]+:)?Code[ >]", perl = TRUE)[[1]][-1]
cid <- sub('^[^>]*?\\bid="([^"]+)".*', "\\1", chunks, perl = TRUE)
cnm <- vapply(chunks, function(ch) { m <- regmatches(ch, regexpr(':Name xml:lang="en"[^>]*>[^<]+<', ch, perl = TRUE))
  if (length(m)) trimws(sub('^[^>]*>([^<]+)<$', "\\1", m)) else NA_character_ }, "", USE.NAMES = FALSE)
codes <- data.frame(id = suppressWarnings(as.integer(cid)), name = gsub("&amp;", "&", cnm), stringsAsFactors = FALSE)
codes <- codes[!is.na(codes$id) & !is.na(codes$name), ]
cat("Characteristics in codelist:", nrow(codes), "\n")
if (nrow(codes) < 100) { cat("Codelist response (characters 500-2500):\n", substr(cl, 500, 2500), "\n"); stop("Could not read the characteristic codelist") }
codes <- codes[order(codes$id), ]
first <- function(pat) { k <- which(grepl(pat, codes$name, perl = TRUE)); if (length(k)) codes$id[k[1]] else NA }
after <- function(total_pat, names_exact, window = 25) {
  t0 <- which(grepl(total_pat, codes$name, perl = TRUE))[1]; if (is.na(t0)) return(setNames(rep(NA, length(names_exact)), names_exact))
  sub <- codes[(t0 + 1):min(nrow(codes), t0 + window), ]
  setNames(sapply(names_exact, function(n) { k <- which(sub$name == n); if (length(k)) sub$id[k[1]] else NA }), names_exact)
}
ids <- c(pop = first("^Population, 2021$"), area = first("^Land area in square kilometres$"),
         density = first("^Population density per square kilometre$"),
         dw_total = first("^Total - Occupied private dwellings by structural type of dwelling"),
         income = first("^Median total income of household in 2020"),
         ten_total = first("^Total - Private households by tenure"))
ids <- c(ids, setNames(after("^Total - Occupied private dwellings by structural type of dwelling",
                             c("Single-detached house", "Apartment in a building that has five or more storeys")), c("detached", "apt5")))
ids <- c(ids, setNames(after("^Total - Private households by tenure", c("Owner", "Renter")), c("owner", "renter")))
per <- c("1960 or before", "1961 to 1980", "1981 to 1990", "1991 to 2000", "2001 to 2005", "2006 to 2010", "2011 to 2015", "2016 to 2021")
ids <- c(ids, pc_total = first("^Total - Occupied private dwellings by period of construction"),
         setNames(after("^Total - Occupied private dwellings by period of construction", per), paste0("pc", seq_along(per))))
cat("Characteristic IDs found:\n"); print(ids)
if (any(is.na(ids[c("pop", "income", "detached", "renter", "pc1")]))) cat("WARNING: some characteristics not found - see IDs above\n")
ids <- ids[!is.na(ids)]

# ---- 3. DA data (batches of 40 DAs) --------------------------------------------------------------------------------
read_sdmx_csv <- function(txt) {
  if (!length(txt) || !grepl(",", txt[1])) return(NULL)
  d <- tryCatch(read.csv(text = paste(txt, collapse = "\n"), stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
  if (is.null(d)) return(NULL)
  gcol <- grep("REF_AREA|GEO", names(d), value = TRUE)[1]; ccol <- grep("CHARACTERISTIC", names(d), value = TRUE)[1]
  vcol <- grep("OBS_VALUE", names(d), value = TRUE)[1]
  if (any(is.na(c(gcol, ccol, vcol)))) { cat("  unexpected columns:", paste(names(d), collapse = ", "), "\n"); return(NULL) }
  data.frame(geo = sub(":.*", "", d[[gcol]]), id = as.integer(sub(":.*", "", d[[ccol]])), value = suppressWarnings(as.numeric(d[[vcol]])))
}
fetch_geo <- function(flow, dguids) {
  out <- list(); batches <- split(dguids, ceiling(seq_along(dguids) / 40))
  for (b in batches) {
    url <- sprintf("%s/data/STC_CP,%s/A5.%s.1.%s.1?format=csv", api, flow, paste(b, collapse = "+"), paste(ids, collapse = "+"))
    txt <- fetch_text(url); r <- read_sdmx_csv(txt)
    if (is.null(r)) { cat(sprintf("  %s request failed (HTTP %s); first line: %s\n", flow, attr(txt, "code"), substr(paste(txt[1]), 1, 200))); next }
    out[[length(out) + 1]] <- r; Sys.sleep(0.5)
  }
  if (!length(out)) return(NULL)
  l <- do.call(rbind, out); l <- l[!duplicated(l[, c("geo", "id")]), ]
  w <- reshape(l, idvar = "geo", timevar = "id", direction = "wide")
  names(w) <- sub("^value\\.", "", names(w))
  for (k in names(ids)) names(w)[names(w) == as.character(ids[k])] <- k
  w
}
derive <- function(w) {
  g <- function(k) if (k %in% names(w)) w[[k]] else NA
  data.frame(geo = w$geo, population = g("pop"), density_km2 = g("density"), median_income_cad = g("income"),
             share_single_detached = g("detached") / g("dw_total"), share_apt5 = g("apt5") / g("dw_total"),
             share_renter = g("renter") / g("ten_total"),
             share_built_before_1981 = (g("pc1") + g("pc2")) / g("pc_total"),
             share_built_2001_on = (g("pc5") + g("pc6") + g("pc7") + g("pc8")) / g("pc_total"))
}
daw <- fetch_geo("DF_DA", unique(hm$DGUID))
if (is.null(daw)) stop("No DA data returned from the Census Profile web service (see messages above)")
dd <- derive(daw)
hm <- merge(hm, dd, by.x = "DGUID", by.y = "geo", all.x = TRUE)
hm$urbanicity <- ifelse(is.na(hm$density_km2), NA, ifelse(hm$density_km2 < 400, "rural", ifelse(hm$density_km2 >= 1930, "urban core", "suburban")))
hm$province <- c("10" = "NL", "11" = "PE", "12" = "NS", "13" = "NB", "24" = "QC", "35" = "ON", "46" = "MB", "47" = "SK", "48" = "AB",
                 "59" = "BC", "60" = "YT", "61" = "NT", "62" = "NU")[as.character(hm$PRUID)]
write.csv(hm, file.path(cdir, "ag_indoor_da.csv"), row.names = FALSE)

# ---- 4a. comparison with the provinces --------------------------------------------------------------------------------
pr <- NULL
for (flow in c("DF_PR", "DF_CANPR")) {
  w <- fetch_geo(flow, paste0("2021A0002", unique(na.omit(hm$PRUID))))
  if (!is.null(w)) { pr <- derive(w); pr$PRUID <- sub("2021A0002", "", pr$geo); break }
}
cmp <- do.call(rbind, lapply(split(hm, hm$PRUID), function(z) {
  p <- if (!is.null(pr)) pr[pr$PRUID == z$PRUID[1], ] else NULL
  data.frame(province = z$province[1], homes = nrow(z),
             ag_da_median_income = round(median(z$median_income_cad, na.rm = TRUE)), province_median_income = if (length(p) && nrow(p)) p$median_income_cad else NA,
             ag_da_pct_detached = round(100 * median(z$share_single_detached, na.rm = TRUE)), province_pct_detached = if (length(p) && nrow(p)) round(100 * p$share_single_detached) else NA,
             ag_da_pct_renter = round(100 * median(z$share_renter, na.rm = TRUE)), province_pct_renter = if (length(p) && nrow(p)) round(100 * p$share_renter) else NA,
             ag_da_pct_pre1981 = round(100 * median(z$share_built_before_1981, na.rm = TRUE)), province_pct_pre1981 = if (length(p) && nrow(p)) round(100 * p$share_built_before_1981) else NA,
             pct_homes_rural = round(100 * mean(z$urbanicity == "rural", na.rm = TRUE)), pct_homes_urban_core = round(100 * mean(z$urbanicity == "urban core", na.rm = TRUE)))
}))
cmp <- cmp[order(-cmp$homes), ]
write.csv(cmp, file.path(cdir, "da_vs_province.csv"), row.names = FALSE)

# ---- 4b. links to ventilation and smoke metrics -----------------------------------------------------------------------
vm <- file.path(rdir, "ventilation_global", "home_metrics.csv")
sj <- file.path(rdir, "smoke_joint", "home_patterns.csv")
lk <- hm
if (file.exists(vm)) { v <- read.csv(vm, stringsAsFactors = FALSE)
  lk <- merge(lk, v[, intersect(c("location_id", "cold_co2_night", "aer", "finf", "finf_cold", "finf_warm", "cold_in_pm", "warm_in_pm"), names(v))], all.x = TRUE)
  for (k in c("finf", "finf_cold", "finf_warm")) if (k %in% names(lk)) lk[[k]][!is.na(lk[[k]]) & lk[[k]] > 1] <- NA }
if (file.exists(sj)) { p <- read.csv(sj, stringsAsFactors = FALSE); p <- p[p$version == "atmr", c("location_id", "protection_ratio", "co2_change")]
  lk <- merge(lk, p, all.x = TRUE) }
lk$income_group <- cut(lk$median_income_cad, c(-Inf, 75000, 110000, Inf), c("< $75k CAD", "$75-110k", "> $110k"))
lk$age_group <- ifelse(is.na(lk$share_built_before_1981), NA, ifelse(lk$share_built_before_1981 >= 0.5, "mostly pre-1981", "mostly 1981 or later"))
lk$detached_group <- cut(lk$share_single_detached, c(-Inf, 0.5, 0.8, Inf), c("< 50% detached", "50-80%", "> 80% detached"))
mets <- intersect(c("cold_co2_night", "aer", "finf", "finf_cold", "finf_warm", "cold_in_pm", "warm_in_pm", "protection_ratio", "co2_change"), names(lk))
bg <- do.call(rbind, lapply(c("urbanicity", "income_group", "age_group", "detached_group"), function(by) {
  z <- lk[!is.na(lk[[by]]), ]; if (!nrow(z)) return(NULL)
  do.call(rbind, lapply(split(z, as.character(z[[by]])), function(d) {
    o <- data.frame(by = by, level = as.character(d[[by]][1]), homes = nrow(d))
    for (m in mets) { o[[m]] <- round(median(d[[m]], na.rm = TRUE), 2); o[[paste0("n_", m)]] <- sum(!is.na(d[[m]])) }
    o }))
}))
write.csv(bg, file.path(cdir, "by_group.csv"), row.names = FALSE)

cat("\nAirGradient DAs vs their provinces (medians across homes' DAs):\n"); print(cmp, row.names = FALSE)
cat("\nUrbanicity of Canadian homes:\n"); print(table(lk$urbanicity, useNA = "ifany"))
cat("\nVentilation / infiltration / smoke metrics by DA characteristics (Finf > 1 screened):\n")
print(bg[, c("by", "level", "homes", intersect(c("cold_co2_night", "n_cold_co2_night", "aer", "finf", "n_finf", "finf_warm", "protection_ratio", "n_protection_ratio", "co2_change"), names(bg)))], row.names = FALSE)
sp <- function(a, b) { ok <- !is.na(a) & !is.na(b); if (sum(ok) < 15) NA else round(cor(a[ok], b[ok], method = "spearman"), 2) }
cat("\nSpearman correlations across homes (n >= 15):\n")
for (m in intersect(c("cold_co2_night", "finf", "finf_warm", "protection_ratio"), names(lk)))
  cat(sprintf("  %-17s income %5s | %% detached %5s | %% pre-1981 %5s | density %5s\n", m, sp(lk[[m]], lk$median_income_cad),
              sp(lk[[m]], lk$share_single_detached), sp(lk[[m]], lk$share_built_before_1981), sp(lk[[m]], lk$density_km2)))
options(op)
cat("\nDA identifiers are location information: keep ag_indoor_da.csv private. Files in", cdir, "\n")
