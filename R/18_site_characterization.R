# =============================================================================
# Where are the AirGradient monitors? Site characterisation for the paper
# (map, SI tables by country / state / climate zone / hardware) and a check of
# the indoor-temperature air-conditioning proxy (script 16) against the EIA
# Residential Energy Consumption Survey (RECS 2020).
#
# Inputs
#   data/derived/ag_sites.csv                           all sites (00)
#   data/derived/climate/county_climate_zones_2021.csv  PNNL county climate zones
#        (Building America zone + IECC 2021 zone), parsed from the PNNL guide
#        (PNNL-32722) by R/18a_parse_climate_zones.py
#   data/raw/recs2020_public_v7.csv                     EIA RECS 2020 microdata
#   data/derived/behaviour/home_behaviour.csv           AC proxy (16), optional
#   Census cartographic county boundaries (cb_2023_us_county_500k, downloaded once)
#   R 'maps' package: world country outlines for the map and country lookup
# Outputs
#   data/derived/sites/site_attributes.csv     location_id, country, US state, county
#                                              FIPS, BA zone, IECC 2021 zone (PRIVATE:
#                                              county = location)
#   data/derived/sites/table_s1_country.csv    sites by country x indoor/outdoor
#   data/derived/sites/table_s2_us_state.csv   US sites by state
#   data/derived/sites/table_s3_climate.csv    US sites by climate zone vs US housing (RECS)
#   data/derived/sites/table_s4_hardware.csv   sites by hardware model
#   data/derived/sites/recs_ac_by_state.csv    RECS weighted AC prevalence and type by state
#   data/derived/sites/ac_proxy_vs_recs.csv    AC proxy share vs RECS, by state and zone
#   figures/fig_map_sites.png                  exact locations (needs AirGradient's OK to publish)
#   figures/fig_map_sites_grid.png             2-degree grid counts (safe to publish)
#   figures/fig16_ac_proxy_vs_recs.png
# Needs sf (script 12), maps.
# =============================================================================

for (p in c("sf", "maps"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages(library(sf))
invisible(suppressMessages(sf_use_s2(FALSE)))

root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
sdir   <- file.path(rdir, "sites"); dir.create(sdir, showWarnings = FALSE)
figdir <- file.path(root, "figures")
cdir   <- file.path(rdir, "census", "shp"); dir.create(cdir, recursive = TRUE, showWarnings = FALSE)

s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
s <- s[!is.na(s$lat) & !is.na(s$lon) & abs(s$lat) <= 90 & abs(s$lon) <= 180, ]
s$first_year <- as.integer(substr(s$first_utc, 1, 4))
s$years_active <- round(as.numeric(difftime(as.POSIXct(s$last_utc, tz = "UTC"), as.POSIXct(s$first_utc, tz = "UTC"), units = "days")) / 365.25, 1)

# ---- country (maps world database; coastal points snapped to the nearest country) --------------------------------
cty <- maps::map.where("world", s$lon, s$lat)
miss <- is.na(cty)
if (any(miss)) {
  w <- st_make_valid(st_set_crs(st_as_sf(maps::map("world", plot = FALSE, fill = TRUE)), 4326))
  w$country <- sub(":.*", "", w$ID)
  near <- suppressMessages(st_nearest_feature(st_as_sf(s[miss, ], coords = c("lon", "lat"), crs = 4326), w))
  cty[miss] <- w$country[near]
}
s$country <- sub(":.*", "", cty)
region_of <- function(cn, lat, lon) {
  ifelse(cn == "USA", "United States", ifelse(cn == "Canada", "Canada", ifelse(cn == "Mexico", "Mexico",
  ifelse(lon >= -25 & lon <= 45 & lat >= 34, "Europe",
  ifelse(cn == "Thailand", "Thailand",
  ifelse(lon >= 60 & lat >= -12, "Asia (other)",
  ifelse(lon >= 110 & lat < -10, "Oceania",
  ifelse(lon < -30, "Latin America & Caribbean", "Africa & Middle East"))))))))
}
s$region <- region_of(s$country, s$lat, s$lon)

# ---- US counties and climate zones ----------------------------------------------------------------------------------------
zf <- file.path(cdir, "cb_2023_us_county_500k.zip")
if (!file.exists(zf) || file.size(zf) < 1000)
  system2("curl", c("-sSL", "--max-time", "300", "-o", shQuote(zf),
                    shQuote("https://www2.census.gov/geo/tiger/GENZ2023/shp/cb_2023_us_county_500k.zip")))
td <- tempfile(); dir.create(td); unzip(zf, exdir = td)
cnty <- st_transform(st_read(list.files(td, "\\.shp$", full.names = TRUE)[1], quiet = TRUE), 4326)
us <- s$country == "USA"
pts <- st_as_sf(s[us, c("location_id", "lon", "lat")], coords = c("lon", "lat"), crs = 4326)
hit <- suppressMessages(st_join(pts, cnty[, c("GEOID", "STUSPS", "NAME", "NAMELSAD")], join = st_within))
hit <- hit[!duplicated(hit$location_id), ]
nb <- is.na(hit$GEOID)
if (any(nb)) {                                            # points just offshore -> nearest county
  k <- suppressMessages(st_nearest_feature(hit[nb, ], cnty)); hit$GEOID[nb] <- cnty$GEOID[k]; hit$STUSPS[nb] <- cnty$STUSPS[k]
  hit$NAME[nb] <- cnty$NAME[k]; hit$NAMELSAD[nb] <- cnty$NAMELSAD[k]
}
cz <- read.csv(file.path(rdir, "climate", "county_climate_zones_2021.csv"), stringsAsFactors = FALSE)
norm <- function(x) {
  x <- iconv(x, "UTF-8", "ASCII//TRANSLIT"); x <- tolower(gsub("[^A-Za-z() ]", "", x))
  x <- sub("^saint ", "st ", x); x <- gsub("\\s+", " ", trimws(x)); x
}
cz$key <- paste(cz$state, norm(cz$county))
# Census marks independent cities in the name ("Alexandria city"); the PNNL list writes "Alexandria (city)"
cn_name <- ifelse(grepl(" city$", hit$NAMELSAD) & !grepl(" city$", hit$NAME) & hit$STUSPS %in% c("VA", "MD", "MO", "NV"),
                  paste0(hit$NAME, " (city)"), hit$NAME)
hit$key <- paste(hit$STUSPS, norm(cn_name))
m <- match(hit$key, cz$key)
# counties missing from the parsed PNNL table -> zone of the nearest matched county in the same state
cnty$key <- paste(cnty$STUSPS, norm(ifelse(grepl(" city$", cnty$NAMELSAD) & !grepl(" city$", cnty$NAME) &
                                            cnty$STUSPS %in% c("VA", "MD", "MO", "NV"), paste0(cnty$NAME, " (city)"), cnty$NAME)))
cnty$zi <- match(cnty$key, cz$key)
filled <- 0
for (i in which(is.na(m))) {
  cand <- cnty[!is.na(cnty$zi) & cnty$STUSPS == hit$STUSPS[i], ]
  if (!nrow(cand)) next
  m[i] <- cand$zi[suppressMessages(st_nearest_feature(hit[i, ], cand))]; filled <- filled + 1
}
att <- data.frame(location_id = hit$location_id, us_state = hit$STUSPS, county_fips = hit$GEOID,
                  ba_zone = cz$ba_zone[m], iecc_zone = cz$iecc_zone[m], iecc_code = cz$iecc_code[m])
s <- merge(s, att, all.x = TRUE)
unlink(td, recursive = TRUE)
write.csv(s[, c("location_id", "location_type", "model", "model_class", "region", "country", "us_state", "county_fips",
                "ba_zone", "iecc_zone", "iecc_code", "first_year", "years_active")],
          file.path(sdir, "site_attributes.csv"), row.names = FALSE)

# ---- SI tables ------------------------------------------------------------------------------------------------------------------
xt <- function(by, d = s) {
  t <- as.data.frame.matrix(table(d[[by]], d$location_type))
  t <- data.frame(level = rownames(t), t, total = rowSums(t), row.names = NULL, check.names = FALSE)
  t[order(-t$total), ]
}
t1 <- xt("country"); t1$region <- s$region[match(t1$level, s$country)]
t1 <- t1[, c("region", "level", setdiff(names(t1), c("region", "level")))]; names(t1)[2] <- "country"
write.csv(t1, file.path(sdir, "table_s1_country.csv"), row.names = FALSE)
t1r <- xt("region"); names(t1r)[1] <- "region"
t2 <- xt("us_state", s[us, ]); names(t2)[1] <- "state"
write.csv(t2, file.path(sdir, "table_s2_us_state.csv"), row.names = FALSE)
t4 <- xt("model", transform(s, model = ifelse(is.na(model), "unknown", model))); names(t4)[1] <- "model"
write.csv(t4, file.path(sdir, "table_s4_hardware.csv"), row.names = FALSE)

# ---- RECS 2020: AC prevalence and US housing by climate zone --------------------------------------------------------------------
rc <- read.csv(file.path(root, "data", "raw", "recs2020_public_v7.csv"), stringsAsFactors = FALSE)
need <- c("state_postal", "BA_climate", "IECC_climate_code", "AIRCOND", "ACEQUIPM_PUB", "NWEIGHT", "TYPEHUQ")
if (length(setdiff(need, names(rc)))) stop("RECS columns missing: ", paste(setdiff(need, names(rc)), collapse = ", "))
rc$BA_climate <- sub("Very-Cold", "Very Cold", rc$BA_climate)
wm <- function(x, w) sum(x * w) / sum(w)
recs_by <- function(v) do.call(rbind, lapply(split(rc, rc[[v]]), function(d) data.frame(
  level = d[[v]][1], households_m = round(sum(d$NWEIGHT) / 1e6, 2), n_survey = nrow(d),
  pct_ac = round(100 * wm(d$AIRCOND == 1, d$NWEIGHT), 1),
  pct_central = round(100 * wm(d$ACEQUIPM_PUB == 1, d$NWEIGHT), 1),
  pct_minisplit = round(100 * wm(d$ACEQUIPM_PUB == 3, d$NWEIGHT), 1),
  pct_window_portable = round(100 * wm(d$ACEQUIPM_PUB %in% c(4, 5), d$NWEIGHT), 1),
  pct_evaporative = round(100 * wm(d$ACEQUIPM_PUB == 6, d$NWEIGHT), 1),
  pct_apartment5 = round(100 * wm(d$TYPEHUQ == 5, d$NWEIGHT), 1))))
r_state <- recs_by("state_postal"); names(r_state)[1] <- "state"
r_ba <- recs_by("BA_climate"); names(r_ba)[1] <- "ba_zone"
write.csv(r_state, file.path(sdir, "recs_ac_by_state.csv"), row.names = FALSE)

# Table S3: AirGradient US sites by Building America climate zone vs share of US households
t3 <- xt("ba_zone", s[us & !is.na(s$ba_zone), ]); names(t3)[1] <- "ba_zone"
t3$pct_ag_indoor <- round(100 * t3$Indoor / sum(t3$Indoor), 1)
t3 <- merge(t3, r_ba[, c("ba_zone", "households_m", "pct_ac", "pct_central")], all.x = TRUE)
t3$pct_us_households <- round(100 * t3$households_m / sum(r_ba$households_m), 1)
t3 <- t3[order(-t3$total), ]
write.csv(t3, file.path(sdir, "table_s3_climate.csv"), row.names = FALSE)
t3i <- xt("iecc_code", s[us & !is.na(s$iecc_code), ]); names(t3i)[1] <- "iecc_2021_zone"
write.csv(t3i, file.path(sdir, "table_s3b_iecc_zone.csv"), row.names = FALSE)

# ---- AC proxy (script 16) vs RECS ---------------------------------------------------------------------------------------------------
hb_f <- file.path(rdir, "behaviour", "home_behaviour.csv")
cmp_state <- cmp_zone <- NULL
if (file.exists(hb_f)) {
  hb <- read.csv(hb_f, stringsAsFactors = FALSE)[, c("location_id", "ac", "tin_p95")]
  hb <- merge(hb[!is.na(hb$ac), ], s[, c("location_id", "us_state", "ba_zone")])
  hb$ac_yes <- hb$ac == "AC likely"
  agg <- function(v) { a <- aggregate(cbind(homes = 1, ac_likely = ac_yes) ~ get(v), hb, sum); names(a)[1] <- v
    a$pct_ac_proxy <- round(100 * a$ac_likely / a$homes, 1); a }
  cmp_state <- merge(agg("us_state"), r_state[, c("state", "pct_ac", "pct_central")], by.x = "us_state", by.y = "state")
  cmp_zone  <- merge(agg("ba_zone"), r_ba[, c("ba_zone", "pct_ac", "pct_central")])
  out <- rbind(data.frame(by = "state", level = cmp_state$us_state, cmp_state[, -1]),
               data.frame(by = "ba_zone", level = cmp_zone$ba_zone, cmp_zone[, -1]))
  write.csv(out, file.path(sdir, "ac_proxy_vs_recs.csv"), row.names = FALSE)
}

# ---- figures --------------------------------------------------------------------------------------------------------------------
col_in <- "#2a78d6"; col_out <- "#eb6834"; col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_land <- "#ecebe6"; col_border <- "#c3c2b7"; col_bg <- "#fcfcfb"
world <- st_as_sf(maps::map("world", plot = FALSE, fill = TRUE))
draw_world <- function(xlim, ylim) {
  par(mar = c(0.5, 0.5, 2, 0.5), bg = col_bg)
  plot(st_geometry(world), xlim = xlim, ylim = ylim, col = col_land, border = col_border, lwd = 0.3, asp = 1.2)
}
# exact locations (for internal use / with AirGradient's agreement)
png(file.path(figdir, "fig_map_sites.png"), width = 2400, height = 2000, res = 200)
layout(matrix(c(1, 1, 2, 3), 2, byrow = TRUE), heights = c(1.1, 1))
par(bg = col_bg)
draw_world(c(-180, 180), c(-58, 78))
ord <- order(s$location_type == "Indoor")                 # indoor on top
points(s$lon[ord], s$lat[ord], pch = 16, cex = 0.35, col = adjustcolor(ifelse(s$location_type[ord] == "Indoor", col_in, col_out), 0.6))
title(sprintf("AirGradient monitors with coordinates: %s outdoor, %s indoor", format(sum(s$location_type == "Outdoor"), big.mark = ","),
              format(sum(s$location_type == "Indoor"), big.mark = ",")), font.main = 1, cex.main = 1, col.main = col_ink)
legend("bottomleft", c("Outdoor", "Indoor"), pch = 16, col = c(col_out, col_in), bty = "n", cex = 0.9, text.col = col_ink2)
for (bx in list(list(x = c(-128, -64), y = c(23, 55), t = "North America"), list(x = c(-12, 32), y = c(35, 62), t = "Europe"))) {
  draw_world(bx$x, bx$y)
  k <- s$lon >= bx$x[1] & s$lon <= bx$x[2] & s$lat >= bx$y[1] & s$lat <= bx$y[2]
  o <- order(s$location_type[k] == "Indoor")
  points(s$lon[k][o], s$lat[k][o], pch = 16, cex = 0.4, col = adjustcolor(ifelse(s$location_type[k][o] == "Indoor", col_in, col_out), 0.6))
  title(sprintf("%s (%s sites)", bx$t, format(sum(k), big.mark = ",")), font.main = 1, cex.main = 0.95, col.main = col_ink)
}
invisible(dev.off())

# 2-degree grid counts (no individual location shown; cells with < 3 sites hidden)
png(file.path(figdir, "fig_map_sites_grid.png"), width = 2400, height = 1300, res = 200)
par(bg = col_bg)
draw_world(c(-180, 180), c(-58, 78))
gx <- floor(s$lon / 2) * 2 + 1; gy <- floor(s$lat / 2) * 2 + 1
gc <- aggregate(n ~ gx + gy, data.frame(gx, gy, n = 1), sum); gc <- gc[gc$n >= 3, ]
pal <- colorRampPalette(c("#cfe0f6", "#2a78d6", "#0b3f80"))(6)
br <- c(3, 5, 10, 25, 50, 100, Inf); ci <- cut(gc$n, br, right = FALSE, labels = FALSE)
rect(gc$gx - 1, gc$gy - 1, gc$gx + 1, gc$gy + 1, col = pal[ci], border = NA)
legend("bottomleft", c("3-4", "5-9", "10-24", "25-49", "50-99", "100+"), fill = pal, border = NA, bty = "n", cex = 0.8,
       title = "Monitors per 2-degree cell", text.col = col_ink2, title.col = col_ink2)
title(sprintf("AirGradient monitors (%s with coordinates; cells with fewer than 3 hidden)", format(nrow(s), big.mark = ",")),
      font.main = 1, cex.main = 1, col.main = col_ink)
invisible(dev.off())

if (!is.null(cmp_state) && nrow(cmp_state)) {
  d <- cmp_state[cmp_state$homes >= 5, ]
  png(file.path(figdir, "fig16_ac_proxy_vs_recs.png"), width = 1500, height = 1400, res = 200)
  par(bg = col_bg, fg = col_border, col.axis = col_muted, col.lab = col_ink2, las = 1, mar = c(4.6, 4.6, 3, 1))
  plot(d$pct_ac, d$pct_ac_proxy, xlim = c(min(c(d$pct_ac, d$pct_ac_proxy), 50), 100), ylim = c(min(c(d$pct_ac, d$pct_ac_proxy), 50), 100),
       pch = 21, bg = adjustcolor(col_in, 0.5), col = col_in, cex = 0.6 + sqrt(d$homes) / 4,
       xlab = "Households with AC, RECS 2020 (%)", ylab = "AirGradient homes classed 'AC likely' (%)")
  abline(0, 1, lty = 2, col = col_border)
  text(d$pct_ac, d$pct_ac_proxy, d$us_state, pos = 3, cex = 0.6, col = col_ink2)
  mtext(sprintf("States with >= 5 homes (n = %d); Spearman %.2f; point size = homes", nrow(d),
                if (nrow(d) > 3) cor(d$pct_ac, d$pct_ac_proxy, method = "spearman") else NA), side = 3, line = 1, cex = 0.8, col = col_ink)
  invisible(dev.off())
}

# ---- console ------------------------------------------------------------------------------------------------------------------------
cat(sprintf("Sites with coordinates: %d (indoor %d, outdoor %d) in %d countries\n\n", nrow(s), sum(s$location_type == "Indoor"),
            sum(s$location_type == "Outdoor"), length(unique(s$country))))
cat("By region:\n"); print(t1r, row.names = FALSE)
cat("\nTop 15 countries:\n"); print(head(t1, 15), row.names = FALSE)
cat(sprintf("\nUS sites: %d in %d states + DC | county climate zone matched: %d (%d filled from the nearest county) | no zone: %d\n",
            sum(us), length(unique(s$us_state[us])), sum(!is.na(s$ba_zone[us])), filled, sum(is.na(s$ba_zone[us]))))
cat("\nTop 15 US states:\n"); print(head(t2, 15), row.names = FALSE)
cat("\nUS sites by Building America climate zone vs US households (RECS 2020):\n"); print(t3, row.names = FALSE)
cat("\nUS sites by IECC 2021 zone:\n"); print(t3i, row.names = FALSE)
cat("\nHardware models:\n"); print(t4, row.names = FALSE)
if (!is.null(cmp_state)) {
  d <- cmp_state[cmp_state$homes >= 5, ]
  cat(sprintf("\nAC proxy vs RECS 2020: %d states with >= 5 homes; Spearman %.2f\n", nrow(d), cor(d$pct_ac, d$pct_ac_proxy, method = "spearman")))
  print(d[order(-d$homes), ], row.names = FALSE)
  cat("\nBy Building America climate zone:\n"); print(cmp_zone, row.names = FALSE)
}
cat("\nFiles in", sdir, "| figures fig_map_sites, fig_map_sites_grid, fig16 in", figdir, "\n")
cat("NOTE: fig_map_sites.png and site_attributes.csv show exact locations / counties - keep private unless AirGradient agrees.\n")
