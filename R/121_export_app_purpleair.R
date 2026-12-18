# =============================================================================
# Export the PurpleAir repeat of the temperature analysis for the public Shiny app
#
# Adds to app/data/ the summary tables behind the section "Does the U.S. result
# hold in a second network?" on the temperature page, so that every number shown
# there is read from a file and none is typed into app.R. It reads the summary
# tables written by scripts 119 and 120 (data/derived/airexchange).
#
# Nothing at the level of a single monitor or home leaves this script:
#   - only tables of counts, medians and model estimates by group are read
#   - a file with a private column (IDs, names, coordinates, tracts) is refused
#   - rows based on fewer than MIN_N homes or sensors are dropped
# Run after scripts 119 and 120:  Rscript R/121_export_app_purpleair.R
# Base R only. Set AG_ROOT to run somewhere other than ~/Downloads/AirGradient.
# =============================================================================

root  <- Sys.getenv("AG_ROOT", path.expand("~/Downloads/AirGradient"))
adir  <- file.path(root, "data", "derived", "airexchange")
odir  <- file.path(root, "app", "data")
dir.create(odir, recursive = TRUE, showWarnings = FALSE)
MIN_N <- 5

rd <- function(f) read.csv(file.path(adir, f), stringsAsFactors = FALSE, check.names = FALSE)
private <- c("location_id", "location_name", "name", "lat", "lon", "latitude", "longitude",
             "site_id", "sensor_id", "sensor_index", "station", "in_st", "out_st", "geoid", "dauid", "dguid", "county_fips")
wr <- function(x, f) {
  bad <- intersect(tolower(names(x)), private)
  if (length(bad)) stop("refusing to export private column(s) ", paste(bad, collapse = ", "), " in ", f)
  write.csv(x, file.path(odir, f), row.names = FALSE, na = "")
  cat(sprintf("  %-34s %4d rows\n", f, nrow(x)))
}
keep_n <- function(x, col) x[!is.na(x[[col]]) & x[[col]] >= MIN_N, , drop = FALSE]
cat("Writing PurpleAir repeat app data to", odir, "\n")

# ---- change between temperature ranges, by group of homes and estimator (script 119, part 2) ----
tc <- keep_n(rd("pa_core_temperature_change.csv"), "homes_both")
wr(tc[, c("homes_group", "estimator", "median_below_10", "median_20_or_more", "homes_both",
          "change_below_10_to_20_or_more", "pct_homes_rising")], "paper_pa_temperature.csv")

# ---- change within home and calendar month (script 119, part 3a) --------------------------------
wm <- keep_n(rd("pa_core_within_month.csv"), "homes")
wr(wm[, c("homes_group", "measure", "months", "homes", "per_home_change_in_slope_per_10C",
          "pct_homes_positive", "pooled_change_in_slope_per_10C")], "paper_pa_within_month.csv")

# ---- change produced by the sensors alone under constant infiltration (script 119, part 4) ------
# range of the mean apparent change across scenarios, as printed in part 4c of the log
sm <- keep_n(rd("pa_core_simulation_change.csv"), "homes")
rg <- do.call(rbind, lapply(split(sm, list(sm$estimator, sm$indoor_sensor), drop = TRUE), function(d)
  data.frame(estimator = d$estimator[1], indoor_sensor = d$indoor_sensor[1], scenarios = nrow(d),
             simulated_change_min = min(d$mean_change), simulated_change_max = max(d$mean_change))))
wr(rg[order(rg$indoor_sensor, rg$estimator), ], "paper_pa_simulation.csv")

# ---- low readings by design of the outdoor sensor (script 120) ----------------------------------
gf <- keep_n(rd("pa_generation_floor.csv"), "sensors")
wr(gf, "paper_pa_generation.csv")
cat("Done.\n")
