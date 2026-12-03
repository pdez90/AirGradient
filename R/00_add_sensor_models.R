# =============================================================================
# Add AirGradient hardware model to the site table (ag_sites.csv)
#
# Input : data/raw/public locations with sensor model.csv.zip  (from Nick, 2 Oct 2026;
#         id;latitude;longitude;model - EXACT user-entered coordinates, keep private)
#         data/derived/ag_sites.csv
# Output: data/derived/ag_sites.csv, rewritten with extra columns:
#   model          hardware model (NA if not in Nick's file)
#   model_class    indoor (I-9PSL*, I-1DIY, 8PSL*) / outdoor (O-*) / other (P-1PSG, UNKNOWN, NA)
#   pm_sensors     2 for dual-PM outdoor models (O-1PP, O-1PPT, O-M-1PPST..), else 1
#   has_co2        model includes the SenseAir S8 (an "S" in the sensor code: O-1PST, O-1PS,
#                  O-M-1PPST, I-9PSL, 8PSL), else FALSE; NA if unknown
#   type_mismatch  location_type (as set by the owner) disagrees with model_class,
#                  e.g. an indoor ONE monitor registered as an Outdoor location
# Coordinates: filled from Nick's file where ag_sites.csv had none; otherwise kept.
# Locations whose data come from other networks (Air4Thai, PurpleAir, Tempest) are dropped.
# Re-running is safe. Run this before scripts 11-13. Needs DBI + duckdb.
# =============================================================================

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)
zipf <- file.path(root, "data", "raw", "public locations with sensor model.csv.zip")

z <- unzip(zipf, list = TRUE)$Name
z <- z[grepl("\\.csv$", z) & !grepl("^__MACOSX", z)][1]
m <- read.csv(unz(zipf, z), sep = ";", stringsAsFactors = FALSE)
m$model[m$model %in% c("", "UNKNOWN")] <- NA

s <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
s <- s[, setdiff(names(s), c("model", "model_class", "pm_sensors", "has_co2", "type_mismatch"))]
i <- match(s$location_id, m$id)
fill <- is.na(s$lat) & !is.na(i) & !is.na(m$latitude[i]) &
        abs(m$latitude[i]) <= 90 & abs(m$longitude[i]) <= 180
s$lat[fill] <- m$latitude[i][fill]; s$lon[fill] <- m$longitude[i][fill]

s$model <- m$model[i]
s$model_class <- ifelse(is.na(s$model), "other",
                 ifelse(grepl("^O-", s$model), "outdoor",
                 ifelse(grepl("^I-|^8PSL", s$model), "indoor", "other")))
s$pm_sensors <- ifelse(grepl("^O-(M-)?1PP", s$model), 2L, 1L)
code <- sub("^(O-M-|O-|I-)", "", s$model)
s$has_co2 <- ifelse(is.na(s$model), NA,
             grepl("^(1P{1,2}S|9PS|8PS)", code) | grepl("^8PSL", s$model))
s$type_mismatch <- (s$location_type == "Outdoor" & s$model_class == "indoor") |
                   (s$location_type == "Indoor"  & s$model_class == "outdoor")
# ---- drop locations that relay other networks' data ---------------------------------------
# The export includes a few locations whose Sensor ID is not an AirGradient monitor: an Air4Thai
# government station (location 55127, confirmed by AirGradient on 8 Oct 2026), PurpleAir sensors
# and a Tempest weather station. They are removed here, so every later script (all join to
# ag_sites.csv) excludes them. The list is written to external_sources.csv.
pq <- file.path(root, "data", "parquet", "hourly_*.parquet")
con <- DBI::dbConnect(duckdb::duckdb())
ext <- DBI::dbGetQuery(con, sprintf(
  "SELECT location_id, any_value(split_part(sensor_id, ':', 1)) AS source, count(*) AS hours
   FROM read_parquet('%s')
   WHERE sensor_id IS NOT NULL AND sensor_id NOT LIKE 'airgradient:%%'
   GROUP BY location_id ORDER BY location_id", pq))
DBI::dbDisconnect(con, shutdown = TRUE)
write.csv(ext, file.path(rdir, "external_sources.csv"), row.names = FALSE)
cat("Locations relaying other networks (dropped):", nrow(ext), "\n"); print(table(ext$source))
s <- s[!s$location_id %in% ext$location_id, ]

write.csv(s, file.path(rdir, "ag_sites.csv"), row.names = FALSE)

cat("Sites:", nrow(s), "| with model:", sum(!is.na(s$model)), "| coordinates newly filled:", sum(fill), "\n\n")
print(table(model = ifelse(is.na(s$model), "NA", s$model), type = s$location_type))
cat("\nRegistered Outdoor but indoor hardware:", sum(s$location_type == "Outdoor" & s$model_class == "indoor"),
    "| registered Indoor but outdoor hardware:", sum(s$location_type == "Indoor" & s$model_class == "outdoor"), "\n")
cat("Dual-PM outdoor monitors:", sum(s$pm_sensors == 2), "| monitors with a CO2 sensor:", sum(s$has_co2 %in% TRUE), "\n")
