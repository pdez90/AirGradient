# =============================================================================
# Link US indoor AirGradient homes to census-tract housing characteristics
#
# AirGradient has no building information, so each home gets the characteristics
# of the census tract it sits in (American Community Survey 5-year estimates).
# These describe the NEIGHBOURHOOD's housing stock, not the specific home:
# use them for patterns across homes, not to say anything about one home.
#
# Downloads (cached in data/derived/census/, reruns skip):
#   Census cartographic boundary files (2023, 1:500k): states, then tracts for
#     each state that has an indoor sensor
#     https://www2.census.gov/geo/tiger/GENZ2023/shp/
#   ACS 5-year tract tables via the Census API (no key needed at this volume):
#     B25035 median year built        B25034 year built (10 classes)
#     B25024 units in structure       B25040 house heating fuel
#     B25003 tenure (renters)         B25018 median rooms
#     B19013 median household income  B01003 population
#   Tries ACS 2020-2024 first, then 2019-2023. Tract IDs (2020 definitions) match both.
#
#   2020 Census urban areas (TIGER, cb file first, then the full tl file), for
#     urbanicity: rural = outside an urban area; inside one, urban core = tract
#     density >= 5,000 people per square mile, else suburban.
# Output: data/derived/census/ag_indoor_tract.csv  one row per indoor home
#         data/derived/census/acs_tracts.csv        all tracts in those states
# The tract ID locates a home to a neighbourhood: keep these files private
# (Nick asked that locations not be disclosed). Canada / Mexico homes are not linked.
# Needs sf (installed by script 12) and jsonlite.
# =============================================================================

for (p in c("sf", "jsonlite"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages(library(sf))
invisible(suppressMessages(sf_use_s2(FALSE)))

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
cdir <- file.path(rdir, "census"); dir.create(file.path(cdir, "shp"), recursive = TRUE, showWarnings = FALSE)

get <- function(url, dest) {
  if (file.exists(dest) && file.size(dest) > 1000) return(TRUE)
  code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "300", "-A", shQuote("Mozilla/5.0"),
                                             "-w", shQuote("%{http_code}"), "-o", shQuote(dest), shQuote(url)),
                                   stdout = TRUE))
  ok <- identical(tail(code, 1), "200") && file.exists(dest) && file.size(dest) > 1000
  if (!ok) { unlink(dest); cat("  download failed (HTTP", tail(code, 1), "):", url, "\n") }
  ok
}
read_zip_shp <- function(zf) {
  td <- tempfile(); dir.create(td); unzip(zf, exdir = td)
  x <- st_read(list.files(td, "\\.shp$", full.names = TRUE)[1], quiet = TRUE)
  unlink(td, recursive = TRUE); st_transform(x, 4326)
}

# ---- indoor homes (same selection as scripts 13/15) --------------------------------------------
s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
s <- subset(s, location_type == "Indoor" & model_class != "outdoor" & !is.na(lat) & !is.na(lon) &
               lat >= 17 & lat <= 72 & lon >= -170 & lon <= -64)
pts <- st_as_sf(s[, c("location_id", "lat", "lon")], coords = c("lon", "lat"), crs = 4326)

# ---- states, then tracts in states with homes ------------------------------------------------------------
base <- "https://www2.census.gov/geo/tiger/GENZ2023/shp/"
zf <- file.path(cdir, "shp", "cb_2023_us_state_500k.zip")
if (!get(paste0(base, "cb_2023_us_state_500k.zip"), zf)) stop("Could not download state boundaries")
st <- read_zip_shp(zf)
pst <- suppressMessages(st_join(pts, st[, c("STATEFP", "STUSPS")], join = st_within))
pst <- pst[!is.na(pst$STATEFP), ]
states <- sort(unique(pst$STATEFP))
cat("US indoor homes:", nrow(pst), "of", nrow(s), "(rest in Canada/Mexico) | states:", length(states), "\n")

tr <- do.call(rbind, lapply(states, function(fp) {
  f <- sprintf("cb_2023_%s_tract_500k.zip", fp); zf <- file.path(cdir, "shp", f)
  if (!get(paste0(base, f), zf)) return(NULL)
  read_zip_shp(zf)[, c("GEOID", "STATEFP", "ALAND")]
}))
# ---- 2020 urban areas ----------------------------------------------------------------------------------------
ua <- NULL
for (u in c("https://www2.census.gov/geo/tiger/GENZ2023/shp/cb_2023_us_ua20_500k.zip",
            "https://www2.census.gov/geo/tiger/TIGER2023/UAC/tl_2023_us_uac20.zip",
            "https://www2.census.gov/geo/tiger/TIGER2024/UAC/tl_2024_us_uac20.zip")) {
  zf <- file.path(cdir, "shp", basename(u))
  if (get(u, zf)) { ua <- read_zip_shp(zf); break }
}
if (is.null(ua)) cat("Urban areas not available - urbanicity left empty\n")
in_ua <- function(x) if (is.null(ua)) rep(NA, nrow(x)) else lengths(suppressMessages(st_intersects(x, ua))) > 0

hit <- suppressMessages(st_join(pst, tr[, c("GEOID", "ALAND")], join = st_within))
hit$in_urban_area <- in_ua(hit)
hit <- st_drop_geometry(hit)[!duplicated(hit$location_id), c("location_id", "STATEFP", "STUSPS", "GEOID", "ALAND", "in_urban_area")]
# every tract's centroid in or out of an urban area (for the comparison with all housing)
trc <- suppressWarnings(st_point_on_surface(tr))
tr_ua <- data.frame(GEOID = tr$GEOID, ALAND = tr$ALAND, in_urban_area = in_ua(trc))
cat("Homes inside a tract:", sum(!is.na(hit$GEOID)), "\n")

# ---- ACS 5-year ----------------------------------------------------------------------------------------
vars <- c("B25035_001E", sprintf("B25034_%03dE", 1:11), sprintf("B25024_%03dE", 1:11),
          sprintf("B25040_%03dE", 1:10), "B25003_001E", "B25003_003E", "B25018_001E",
          "B19013_001E", "B01003_001E")
acs_file <- file.path(cdir, "acs_tracts.csv")
# optional free API key (https://api.census.gov/data/key_signup.html): put it alone in R/census_key.txt
kf <- file.path(root, "R", "census_key.txt")
key <- if (file.exists(kf)) paste0("&key=", trimws(readLines(kf, warn = FALSE)[1])) else ""
api_get <- function(url) {                    # returns the response text; no browser user-agent for the API
  tf <- tempfile()
  code <- suppressWarnings(system2("curl", c("-sSL", "--max-time", "300", "-w", shQuote("%{http_code}"),
                                             "-o", shQuote(tf), shQuote(url)), stdout = TRUE))
  txt <- if (file.exists(tf)) paste(readLines(tf, warn = FALSE), collapse = "\n") else ""
  unlink(tf); list(code = tail(code, 1), txt = txt)
}
if (!file.exists(acs_file)) {
  acs <- NULL; shown <- FALSE
  for (yr in c(2024, 2023)) {
    acs <- do.call(rbind, lapply(states, function(fp) {
      url <- sprintf("https://api.census.gov/data/%d/acs/acs5?get=%s&for=tract:*&in=state:%s&in=county:*%s",
                     yr, paste(vars, collapse = ","), fp, key)
      r <- api_get(url); Sys.sleep(0.5)
      m <- tryCatch(jsonlite::fromJSON(r$txt), error = function(e) NULL)
      if (is.null(m) || !is.matrix(m) || nrow(m) < 2) {
        if (!shown) {                         # show what the API actually sent back, once
          cat(sprintf("ACS %d state %s: HTTP %s, response starts:\n%s\n\n", yr, fp, r$code, substr(r$txt, 1, 400)))
          writeLines(r$txt, file.path(cdir, sprintf("acs_debug_%d_%s.txt", yr, fp)))
          shown <<- TRUE
        }
        return(NULL)
      }
      d <- as.data.frame(m[-1, , drop = FALSE], stringsAsFactors = FALSE); names(d) <- m[1, ]
      d
    }))
    if (!is.null(acs) && nrow(acs)) { acs$acs_year <- yr; break }
    cat("ACS", yr, "not available, trying the year before\n")
  }
  if (is.null(acs) || !nrow(acs)) stop("ACS download failed - see the response printed above")
  if (length(unique(acs$state)) < length(states))
    cat("NOTE: ACS missing for", length(states) - length(unique(acs$state)), "states\n")
  acs$GEOID <- paste0(acs$state, acs$county, acs$tract)
  for (v in vars) { x <- suppressWarnings(as.numeric(acs[[v]])); x[x < 0] <- NA; acs[[v]] <- x }
  write.csv(acs, acs_file, row.names = FALSE)
}
acs <- read.csv(acs_file, stringsAsFactors = FALSE, colClasses = c(GEOID = "character"))

# ---- derived tract variables ------------------------------------------------------------------------------
sh <- function(num, den) ifelse(den > 0, num / den, NA)
yb <- acs[, sprintf("B25034_%03dE", 1:11)]   # 2: 2020+, 3: 2010-19, 4: 2000-09, ... 11: 1939 or earlier
ut <- acs[, sprintf("B25024_%03dE", 1:11)]
hf <- acs[, sprintf("B25040_%03dE", 1:10)]
tract <- data.frame(
  GEOID = acs$GEOID, acs_year = acs$acs_year,
  housing_units       = yb[, 1],
  median_year_built   = acs$B25035_001E,
  share_built_2000on  = round(sh(rowSums(yb[, 2:4]), yb[, 1]), 3),
  share_built_pre1980 = round(sh(rowSums(yb[, 7:11]), yb[, 1]), 3),
  share_built_pre1960 = round(sh(rowSums(yb[, 9:11]), yb[, 1]), 3),
  share_single_detached = round(sh(ut[, 2], ut[, 1]), 3),
  share_5plus_units   = round(sh(rowSums(ut[, 6:9]), ut[, 1]), 3),
  share_mobile_home   = round(sh(ut[, 10], ut[, 1]), 3),
  share_heat_gas      = round(sh(hf[, 2] + hf[, 3], hf[, 1]), 3),   # utility gas + propane
  share_heat_electric = round(sh(hf[, 4], hf[, 1]), 3),
  share_heat_oil_wood = round(sh(hf[, 5] + hf[, 7], hf[, 1]), 3),
  share_renters       = round(sh(acs$B25003_003E, acs$B25003_001E), 3),
  median_rooms        = acs$B25018_001E,
  median_income       = acs$B19013_001E,
  population          = acs$B01003_001E)
urbanicity_of <- function(in_ua, pop, aland) {
  dens <- ifelse(aland > 0, pop / (aland / 2589988), NA)        # people per square mile
  ifelse(is.na(in_ua), NA, ifelse(!in_ua, "rural", ifelse(!is.na(dens) & dens >= 5000, "urban core", "suburban")))
}
tract <- merge(tract, tr_ua[!duplicated(tr_ua$GEOID), ], by = "GEOID", all.x = TRUE)
tract$density_per_sqmi <- round(ifelse(!is.na(tract$ALAND) & tract$ALAND > 0, tract$population / (tract$ALAND / 2589988), NA))
tract$urbanicity <- urbanicity_of(tract$in_urban_area, tract$population, tract$ALAND)
tract$year_built_group <- cut(tract$median_year_built, c(-Inf, 1959, 1979, 1999, Inf),
                              c("before 1960", "1960-1979", "1980-1999", "2000 or later"))

# census region from state FIPS
region_of <- function(fp) {
  fp <- as.integer(fp)
  ifelse(fp %in% c(9, 23, 25, 33, 44, 50, 34, 36, 42), "Northeast",
  ifelse(fp %in% c(17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46), "Midwest",
  ifelse(fp %in% c(4, 8, 16, 30, 32, 35, 49, 56, 2, 6, 15, 41, 53), "West",
  ifelse(is.na(fp) | fp > 56, NA, "South"))))
}
out <- merge(hit[, c("location_id", "STATEFP", "STUSPS", "GEOID")],
             tract[, setdiff(names(tract), c("ALAND", "in_urban_area"))], by = "GEOID", all.x = TRUE)
# a home's own urban-area status (its point, not its tract's centroid)
out$urbanicity <- urbanicity_of(hit$in_urban_area[match(out$location_id, hit$location_id)], out$population,
                                hit$ALAND[match(out$location_id, hit$location_id)])
out$region <- region_of(out$STATEFP)
out <- out[order(out$location_id), c("location_id", "STUSPS", "region",
                                      setdiff(names(tract), c("GEOID", "acs_year", "ALAND", "in_urban_area")), "acs_year", "GEOID")]
names(out)[2] <- "state"
write.csv(out, file.path(cdir, "ag_indoor_tract.csv"), row.names = FALSE)

# ---- summary: are AirGradient homes typical of the housing stock? ---------------------------------------------
cat(sprintf("ACS 5-year ending %d | tracts in these states: %d | homes linked to ACS: %d\n\n",
            tract$acs_year[1], nrow(tract), sum(!is.na(out$median_year_built))))
cat("Homes by census region:\n"); print(table(out$region, useNA = "ifany"))
wq <- function(x, w) { o <- order(x); x <- x[o]; w <- w[o]; ok <- !is.na(x) & !is.na(w); x <- x[ok]; w <- cumsum(w[ok]) / sum(w[ok]); x[which(w >= 0.5)[1]] }
cmp <- function(v) c(airgradient_homes = round(median(out[[v]], na.rm = TRUE), 3),
                     all_housing_same_states = round(wq(tract[[v]], tract$housing_units), 3))
cat("\nTract characteristics: median across AirGradient homes vs housing-unit-weighted median of all tracts in the same states\n")
print(t(sapply(c("median_year_built", "share_built_pre1980", "share_single_detached", "share_5plus_units",
                 "share_heat_gas", "share_renters", "median_income"), cmp)))
cat("\nHomes by tract median year built:\n"); print(table(out$year_built_group, useNA = "ifany"))
if (!all(is.na(tract$urbanicity))) {
  w <- tapply(tract$housing_units, tract$urbanicity, sum, na.rm = TRUE)
  cat("\nUrbanicity (% of homes): AirGradient homes vs all housing units in the same states\n")
  print(round(cbind(airgradient_homes = 100 * prop.table(table(out$urbanicity)),
                    all_housing_same_states = 100 * w[names(table(out$urbanicity))] / sum(w)), 1))
}
