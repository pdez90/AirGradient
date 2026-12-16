# =============================================================================
# Export the infiltration-paper results for the public Shiny app (app/)
#
# Adds to app/data/ the summary tables behind the app pages on the sensor floor,
# temperature and particle entry, the building model, indoor exposure and
# health-effect estimates. It reads the summary tables written by scripts 52-109
# (data/derived/airexchange) and leaves the files written by 28_export_app_data.R
# untouched.
#
# Nothing at the level of a single monitor or home leaves this script:
#   - only tables of counts, medians and model estimates by group are read
#   - a file with a private column (IDs, names, coordinates, tracts) is refused
#   - rows based on fewer than MIN_N homes or sensors are dropped
# Run after scripts 52-109:  Rscript R/102_export_app_infiltration.R
# Base R only. Set AG_ROOT to run somewhere other than ~/Downloads/AirGradient.
# =============================================================================

root  <- Sys.getenv("AG_ROOT", path.expand("~/Downloads/AirGradient"))
adir  <- file.path(root, "data", "derived", "airexchange")
odir  <- file.path(root, "app", "data")
dir.create(odir, recursive = TRUE, showWarnings = FALSE)
MIN_N <- 5

rd <- function(f) read.csv(file.path(adir, f), stringsAsFactors = FALSE, check.names = FALSE)
private <- c("location_id", "location_name", "name", "lat", "lon", "latitude", "longitude",
             "site_id", "sensor_id", "sensor_index", "geoid", "dauid", "dguid", "county_fips")
wr <- function(x, f) {
  bad <- intersect(tolower(names(x)), private)
  if (length(bad)) stop("refusing to export private column(s) ", paste(bad, collapse = ", "), " in ", f)
  write.csv(x, file.path(odir, f), row.names = FALSE, na = "")
  cat(sprintf("  %-34s %4d rows\n", f, nrow(x)))
}
keep_n <- function(x, col) x[!is.na(x[[col]]) & x[[col]] >= MIN_N, , drop = FALSE]
cat("Writing infiltration-paper app data to", odir, "\n")

# ---- sensor floor ------------------------------------------------------------------------------
# outdoor AirGradient sensors beside US regulatory monitors (script 83)
fr <- rd("floor_reference.csv")
wr(keep_n(fr, "sensors")[, c("reference_ugm3", "hours", "sensors", "pct_raw_exactly_0", "pct_raw_under_1", "raw_median")],
   "paper_floor_reference.csv")
# raw indoor night-time readings by region and season (script 82)
wr(keep_n(rd("zero_floor_shares.csv"), "homes"), "paper_floor_homes.csv")
# night-time infiltration under each treatment of low readings (script 82)
zs <- rd("zero_floor_slopes.csv")
wr(zs[zs$homes_cold >= MIN_N & zs$homes_warm >= MIN_N, ], "paper_floor_treatments.csv")
# response of each sensor group beside regulatory monitors, as used in the simulation (script 98)
wr(keep_n(rd("floor_simulation_response.csv"), "days"), "paper_floor_response.csv")

# ---- building model against CO2-derived air exchange (scripts 52, 70) --------------------------
pm <- function(f, region) { x <- rd(f); x <- x[grepl("^cold", x$season), ]
  data.frame(region = region, homes = x$homes, predicted_aer = x$predicted_aer, measured_aer_co2 = x$measured_aer_co2,
             homes_with_measured_aer = x$homes_with_measured_aer) }
co <- function(f, region) { x <- rd(f); x <- x[grepl("^cold", x$season) & x$comparison == "predicted and CO2-decay air exchange", ]
  data.frame(region = region, spearman = x$spearman, p = x$p) }
am <- merge(rbind(pm("predicted_vs_measured.csv", "North America"), pm("europe_predicted_vs_measured.csv", "Europe")),
            rbind(co("correlations.csv", "North America"), co("europe_correlations.csv", "Europe")), by = "region")
rp <- rd("checks_co2_repeatability.csv")
am$co2_split_half <- rp$split_half_spearman[1]; am$co2_reliability <- rp$spearman_brown_reliability[1]
am$co2_reliability_homes <- rp$homes_with_6_or_more_decays[1]
wr(keep_n(am, "homes_with_measured_aer"), "paper_model_air_exchange.csv")

# ---- infiltration by outdoor temperature, per home (script 89) ---------------------------------
tc <- rd("temperature_per_home_change.csv")
wr(keep_n(tc, "homes_both"), "paper_temperature_change.csv")
# among days of the same home and calendar month (script 97), humidity terms included
wm <- rd("within_month_model.csv")
wr(keep_n(wm[wm$humidity_terms == "yes", ], "homes"), "paper_within_month.csv")

# ---- simulation with constant true infiltration (script 98) ------------------------------------
sc <- rd("floor_simulation_change.csv")
sc <- sc[!is.na(sc$mean_change) & sc$homes >= MIN_N, ]
key <- c("version", "indoor_sensor", "outdoor_sensor", "S", "estimator", "F_true")
eu <- sc[sc$area == "Europe", c(key, "mean_change")]; us <- sc[sc$area == "United States", c(key, "mean_change")]
names(eu)[names(eu) == "mean_change"] <- "europe"; names(us)[names(us) == "mean_change"] <- "us"
b <- merge(eu, us, by = key, all = TRUE); b$diff <- b$europe - b$us
rg <- function(v) if (all(is.na(v))) c(NA, NA) else range(v, na.rm = TRUE)
grp <- unique(b[, c("estimator", "indoor_sensor")])
sim <- do.call(rbind, lapply(seq_len(nrow(grp)), function(i) {
  g <- b[b$estimator == grp$estimator[i] & b$indoor_sensor == grp$indoor_sensor[i], ]
  data.frame(estimator = grp$estimator[i], indoor_sensor = grp$indoor_sensor[i], scenarios = nrow(g),
             europe_min = rg(g$europe)[1], europe_max = rg(g$europe)[2], us_min = rg(g$us)[1], us_max = rg(g$us)[2],
             diff_min = rg(g$diff)[1], diff_max = rg(g$diff)[2]) }))
wr(sim, "paper_simulation.csv")

# ---- indoor temperature regulation (scripts 95, 100) -------------------------------------------
wr(keep_n(rd("air_conditioning_measures.csv"), "homes")[, c("area", "homes", "median_tracking_slope", "pct_held", "pct_partly", "pct_follows_outdoor")],
   "paper_regulation.csv")
ac <- rd("air_conditioning_by_class.csv")
wr(keep_n(ac, "homes_both"), "paper_regulation_change.csv")
mr <- rd("model_error_regulation_ranges.csv")
wr(keep_n(mr, "homes")[, c("days", "area", "class", "homes", "sensor_derived_median", "model_median", "bias", "mae", "spearman")],
   "paper_regulation_error.csv")

# ---- error of each way of assigning an infiltration factor (script 99) -------------------------
ev <- rd("exposure_validation_metrics.csv")
ev <- ev[grepl("^1\\.", ev$hold_out) & ev$units >= MIN_N,
         c("area", "range", "method", "units", "benchmark_median", "method_median", "bias", "mae", "rmse")]
wr(ev, "paper_method_error.csv")

# ---- calibration-group combinations (script 109) -----------------------------------------------
cg <- rd("calibration_combo_homogeneous.csv")
cg <- cg[cg$indoor_sensor != "not classified" & !is.na(cg$homes_both) & cg$homes_both >= MIN_N, ]
wr(cg, "paper_calibration_groups.csv")

# ---- regional factor by season against regional factor by temperature (script 105) -------------
sv <- rd("season_vs_temperature_cells.csv")
wr(keep_n(sv, "homes")[, c("area", "both", "homes", "benchmark_median", "assigned_C", "mae_C", "assigned_D", "mae_D",
                           "mae_C_minus_D", "season_and_temperature")], "paper_season_temperature.csv")

# ---- health-effect simulation (scripts 106, 107) -----------------------------------------------
hc <- rd("health_simulation_calibration.csv"); hm <- rd("health_simulation_modification.csv")
hm <- merge(hm, hc[, c("area", "assigned_exposure", "homes", "home_days")], by = c("area", "assigned_exposure"))
hm <- hm[!grepl("^0\\.", hm$assigned_exposure), ]
wr(keep_n(hm, "homes"), "paper_health_modification.csv")
hs <- rd("health_simulation_sensitivity.csv")
wr(keep_n(hs, "homes")[, c("true_exposure", "share_of_time_at_home", "area", "homes", "assigned_exposure",
                           "estimate_below_10", "estimate_20_or_more", "apparent_ratio_warm_to_cold")], "paper_health_sensitivity.csv")

writeLines(c(paste("exported", Sys.Date()), paste("min_group_size", MIN_N)), file.path(odir, "paper_export_info.txt"))
cat("Done.\n")
