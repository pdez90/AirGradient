# =============================================================================
# Export summary results for the public Shiny app (app/)
#
# Reads the summary tables written by scripts 07-27 and writes small, aggregated CSVs to
# app/data/. Nothing at the level of a single monitor or home leaves this script:
#   - no location IDs, location names, coordinates, census tracts or dissemination areas
#   - no per-sensor or per-home tables (only counts, medians and model estimates by group)
#   - groups with fewer than MIN_N homes or sensors are dropped, and a metric based on fewer
#     than MIN_N homes is blanked
#   - countries with fewer than 10 monitors are pooled into "Other countries"
# Run after the analysis scripts:  Rscript 28_export_app_data.R
# Base R only. Set AG_ROOT to run somewhere other than ~/Downloads/AirGradient.
# =============================================================================

root  <- Sys.getenv("AG_ROOT", path.expand("~/Downloads/AirGradient"))
rdir  <- file.path(root, "data", "derived")
odir  <- file.path(root, "app", "data")
dir.create(odir, recursive = TRUE, showWarnings = FALSE)
MIN_N <- 5

rd <- function(f) read.csv(file.path(rdir, f), stringsAsFactors = FALSE, check.names = FALSE)
private <- c("location_id", "location_name", "name", "lat", "lon", "latitude", "longitude",
             "site_id", "sensor_id", "geoid", "dauid", "dguid", "county_fips")
wr <- function(x, f) {
  bad <- intersect(tolower(names(x)), private)
  if (length(bad)) stop("refusing to export private column(s) ", paste(bad, collapse = ", "), " in ", f)
  write.csv(x, file.path(odir, f), row.names = FALSE, na = "")
  cat(sprintf("  %-28s %4d rows\n", f, nrow(x)))
}
# blank metric columns whose companion count column n_<metric> is below MIN_N
blank_small <- function(x) {
  for (k in grep("^n_", names(x), value = TRUE)) {
    m <- sub("^n_", "", k)
    if (m %in% names(x)) x[[m]][!is.na(x[[k]]) & x[[k]] < MIN_N] <- NA
  }
  x
}
cat("Writing app data to", odir, "\n")

# ---- network ---------------------------------------------------------------------------------
s1 <- rd("sites/table_s1_country.csv")
big <- s1$total >= 10
oth <- data.frame(region = "", country = "Other countries", Indoor = sum(s1$Indoor[!big]),
                  Outdoor = sum(s1$Outdoor[!big]), total = sum(s1$total[!big]))
net <- rbind(s1[big, c("region", "country", "Indoor", "Outdoor", "total")], oth)
net$n_countries_pooled <- c(rep(NA, sum(big)), sum(!big))
wr(net, "network_country.csv")
hw <- rd("sites/table_s4_hardware.csv")
hw <- rbind(hw[hw$total >= 10, ], data.frame(model = "Other models", Indoor = sum(hw$Indoor[hw$total < 10]),
                                            Outdoor = sum(hw$Outdoor[hw$total < 10]), total = sum(hw$total[hw$total < 10])))
wr(hw, "network_hardware.csv")
wr(rd("sites/table_s3_climate.csv"), "network_us_climate.csv")

# ---- PM2.5 evaluation --------------------------------------------------------------------------
ep <- rd("ref/eval_pooled.csv"); es <- rd("ref/eval_sensor_24h.csv")
g <- function(d) ep[ep$avg == "24-h" & ep$data == d, ]
us <- data.frame(region = "United States", sensors = nrow(es), ref_monitors = length(unique(es$site_id)),
                 days = g("epa")$n, ref_mean = g("epa")$ref_mean,
                 raw_r2 = g("raw")$r2, raw_slope = g("raw")$slope, raw_rmse = g("raw")$rmse, raw_bias = g("raw")$mbe,
                 epa_r2 = g("epa")$r2, epa_slope = g("epa")$slope, epa_rmse = g("epa")$rmse, epa_bias = g("epa")$mbe,
                 fit_rmse = g("agfit")$rmse, fit_bias = g("agfit")$mbe,
                 meet_raw = sum(es$raw_meets_all %in% c(TRUE, "TRUE")), meet_epa = sum(es$epa_meets_all %in% c(TRUE, "TRUE")),
                 meet_fit = sum(es$agfit_meets_all %in% c(TRUE, "TRUE")))
er <- rd("openaq/eval_by_region.csv")
ab <- data.frame(region = er$region, sensors = er$sensors, ref_monitors = er$ref_monitors, days = er$days, ref_mean = er$ref_mean,
                 raw_r2 = er$ag_raw_r2, raw_slope = er$ag_raw_slope, raw_rmse = er$ag_raw_rmse, raw_bias = er$ag_raw_bias,
                 epa_r2 = er$ag_epa_r2, epa_slope = er$ag_epa_slope, epa_rmse = er$ag_epa_rmse, epa_bias = er$ag_epa_bias,
                 fit_rmse = er$ag_regfit_rmse, fit_bias = er$ag_regfit_bias,
                 meet_raw = er$ag_raw_sensors_meeting, meet_epa = er$ag_epa_sensors_meeting, meet_fit = er$ag_regfit_sensors_meeting)
ab$region[ab$region == "Asia (other)"] <- "Other Asia"
pm <- rbind(us, ab[ab$sensors >= MIN_N, ])
wr(pm, "pm_eval_region.csv")
ev <- rd("sensitivity/evaluation_versions.csv")
ev <- ev[!grepl("^all", ev$pairs) & ev$sensors >= MIN_N, c("group", "version", "sensors", "n", "r2", "slope", "intercept", "rmse", "bias", "meeting_targets")]
ev$version <- sub("corrected RH \\(paper\\)", "compensated RH", ev$version)
ev$version <- sub("EPA on ATM, raw RH$", "EPA on ATM, raw RH (main)", ev$version)
names(ev)[1] <- "region"; ev$region[ev$region == "Other"] <- "Other regions"
wr(ev, "pm_eval_versions.csv")
bb <- rd("sensitivity/bias_by_concentration.csv")
bb <- bb[bb$n >= 30 & bb$group != "Other", ]
names(bb) <- c("region", "bin", "days", "ref_mean", "bias_compensated_rh", "bias_raw_rh", "bias_cf1", "raw_ratio")
wr(bb, "pm_bias_by_concentration.csv")
am <- rd("ref/age_model_estimates.csv")
wr(am[, c("model", "design", "sensors", "sensor_months", "estimate", "lo95", "hi95", "p", "unit")], "pm_ageing_models.csv")
wr(rd("sensitivity/zero_hours.csv")[, c("location_type", "yr", "hours", "pct_zero")], "pm_zero_hours.csv")

# ---- CO2 and NOx ----------------------------------------------------------------------------------
co <- rd("co2/co2_network_offset_by_month.csv"); wr(co[, c("month", "noaa", "offset")], "co2_network_offset.csv")
cv <- rd("co2/co2_correction_validation.csv")
wr(data.frame(sensors = nrow(cv), median_before = median(cv$before_median), mae_before = median(cv$before_mae),
              median_network = median(cv$network_median), mae_network = median(cv$network_mae),
              absmed_before = median(abs(cv$before_median)), absmed_network = median(abs(cv$network_median)),
              absmed_sensor = median(abs(cv$sensor_median)), mae_sensor = median(cv$sensor_mae)), "co2_beaco2n_summary.csv")
nu <- rd("nox/nox_index_by_sensor.csv"); np <- rd("nox/nox_index_detection_pooled.csv"); np <- np[np$E == 10 & np$T == 3, ]
nr <- rd("nox_global/nox_index_by_region.csv")
nox <- rbind(data.frame(region = "United States", sensors = nrow(nu), hours = sum(nu$hours), hit = np$hit, false_alarm = np$false_alarm,
                        auc_sensor_median = median(nu$auc, na.rm = TRUE), pct_sensors_auc_gt_0.6 = round(100 * mean(nu$auc > 0.6, na.rm = TRUE))),
             data.frame(region = nr$region, sensors = nr$sensors, hours = nr$hours, hit = nr$hit, false_alarm = nr$false_alarm,
                        auc_sensor_median = nr$auc_sensor_median, pct_sensors_auc_gt_0.6 = nr$`pct_sensors_auc_gt_0.6`))
wr(nox[nox$sensors >= MIN_N, ], "nox_region.csv")
nd <- rbind(cbind(region = "United States", rd("nox/nox_index_diurnal.csv")), rd("nox_global/nox_index_diurnal.csv"))
wr(nd[nd$region %in% nox$region[nox$sensors >= MIN_N], ], "nox_diurnal.csv")
wr(rd("nox_indoor/nox_rise_by_event_type.csv"), "nox_indoor_events.csv")

# ---- smoke ------------------------------------------------------------------------------------------
sm <- rd("smoke_global/summary_by_region_class.csv")
sm <- sm[sm$sensors >= MIN_N & sm$region != "Other", setdiff(names(sm), c("indoor_anom_q25", "indoor_anom_q75"))]
wr(sm, "smoke_by_class.csv")
pi <- rd("smoke_global/paired_infiltration_by_region.csv"); wr(pi[pi$homes >= MIN_N, ], "smoke_paired_io.csv")
wr(rd("smoke_global/seasonal_se_asia.csv"), "smoke_se_asia_month.csv")
rm <- rd("smoke_joint/region_models.csv"); rm$version <- sub("corrected RH \\(paper\\)", "compensated RH", rm$version)
wr(rm[, c("version", "outcome", "region", "estimate", "lo", "hi", "home_days", "homes", "episodes")], "smoke_region_models.csv")
ms <- rd("smoke_joint/matched_summary.csv"); ms$version <- sub("corrected RH \\(paper\\)", "compensated RH", ms$version)
wr(ms[ms$homes >= 10, ], "smoke_matched.csv")
ps <- rd("smoke_joint/pattern_shares.csv")
wr(ps[ps$version == "EPA on ATM, raw RH" & ps$homes >= 10, c("region", "homes", "pattern", "pct", "lo", "hi", "median_ratio", "median_co2", "spearman_ratio_co2")],
   "smoke_patterns.csv")
sp <- rd("sensitivity/smoke_paired_versions.csv"); sp$version <- sub("corrected RH \\(paper\\)", "compensated RH", sp$version)
wr(sp[sp$homes >= MIN_N, ], "smoke_paired_versions.csv")
pa <- rd("purpleair_comparison/comparison.csv")
pa <- pa[grepl("raw RH", pa$pm_version) & pa$homes >= MIN_N, c("study", "metric", "published", "sample", "airgradient", "homes", "definition")]
pa$definition <- gsub(";", ".", gsub(" \\(script [0-9]+\\)", "", pa$definition))
wr(pa, "purpleair_comparison.csv")

# ---- heating season -------------------------------------------------------------------------------
keep <- function(x, cols) x[, intersect(c("level", "homes", cols, paste0("n_", cols)), names(x))]
hcols <- c("cold_co2_night", "warm_co2_night", "cold_pct_h_over1000", "cold_indoor_temp", "aer", "aer_p75", "aer_drop",
           "baseline_excess", "finf_cold", "finf_warm", "cold_in_pm", "warm_in_pm", "cold_io", "warm_io", "pct_over1000")
br <- blank_small(keep(rd("ventilation_global/by_region.csv"), hcols)); wr(br[br$homes >= 10, ], "heat_region.csv")
bc <- blank_small(keep(rd("ventilation_global/by_country.csv"), hcols)); wr(bc[bc$homes >= 10, ], "heat_country.csv")
md <- rd("ventilation_global/models.csv"); wr(md[md$term != "(Intercept)", ], "heat_region_models.csv")
oh <- rd("ventilation_global/outdoor_heating_by_region.csv")
small <- oh$n_both < MIN_N; oh[small, c("cold_pm", "cold_eve_excess", "heating_signal", "pct_signal_gt2")] <- NA
wr(oh[oh$sensors >= MIN_N, ], "heat_outdoor_signature.csv")
hv <- rd("sensitivity/heating_versions.csv")
hv[hv$homes_cold < MIN_N, c("indoor_cold", "cold_minus_warm_within_home", "io_cold")] <- NA
hv[hv$homes_warm < MIN_N, c("indoor_warm", "io_warm")] <- NA
wr(hv[hv$homes_cold >= MIN_N | hv$homes_warm >= MIN_N, ], "heat_versions.csv")

# ---- neighbourhoods and behaviour -----------------------------------------------------------------
tg <- blank_small(rd("ventilation/by_tract_group.csv"))
wr(tg[tg$homes >= 10, intersect(c("by", "level", "homes", "cold_co2_night", "n_cold_co2_night", "aer", "n_aer", "finf", "n_finf",
                                  "finf_cold", "n_finf_cold", "finf_warm", "n_finf_warm", "smoke_days_per_year"), names(tg))], "us_tract_groups.csv")
um <- rd("ventilation/models.csv"); wr(um[um$term != "(Intercept)", ], "us_tract_models.csv")
bg <- rd("behaviour/by_group.csv")
bg$by[bg$by == "gas_cooking"] <- "indoor NOx-index signature (not validated as gas cooking)"
bg$level <- sub("^TRUE$", "yes", sub("^FALSE$", "no", bg$level))
wr(bg[bg$homes >= 10, ], "behaviour_groups.csv")
dp <- rd("census_canada/da_vs_province.csv"); wr(dp[dp$homes >= 10, ], "canada_province.csv")
cg <- blank_small(rd("census_canada/by_group.csv"))
wr(cg[cg$homes >= 10, intersect(c("by", "level", "homes", "cold_co2_night", "n_cold_co2_night", "aer", "n_aer",
                                  "finf_cold", "n_finf_cold", "finf_warm", "n_finf_warm"), names(cg))], "canada_groups.csv")

# ---- same-period PurpleAir comparison, heatwaves, VOC index (scripts 29-31) ----------------------
ex <- function(f) file.exists(file.path(rdir, f))
if (ex("purpleair_same_period/metrics.csv")) {
  pm <- rd("purpleair_same_period/metrics.csv")
  pm <- pm[pm$sample == "Lower 48, Jan 2022-Aug 2025" & pm$homes >= MIN_N & pm$value != "", c("network", "pairing", "pm", "metric", "value", "homes")]
  wr(pm, "pa_same_period.csv")
  pc <- rd("purpleair_same_period/by_class.csv"); wr(pc[pc$sensors >= MIN_N, ], "pa_same_period_class.csv")
}
if (ex("overheating/by_region.csv")) {
  ob <- rd("overheating/by_region.csv"); wr(ob[ob$homes >= 10, ], "overheat_region.csv")
  wr(rd("overheating/models.csv"), "overheat_models.csv")
  wr(rd("overheating/by_outdoor_bin.csv"), "overheat_bins.csv")      # bins already need >= 5 homes
}
if (ex("voc_smoke/by_class.csv")) {
  vc <- rd("voc_smoke/by_class.csv"); wr(vc[vc$homes >= 10, ], "voc_class.csv")
  wr(rd("voc_smoke/episode.csv"), "voc_episode.csv")                 # days already need >= 10 homes
}
# ---- smoke and heatwaves together (script 32) ------------------------------------------------------
if (ex("smoke_heat/by_daytype.csv")) {
  sd <- rd("smoke_heat/by_daytype.csv"); wr(sd[sd$homes >= 10, ], "smokeheat_daytype.csv")
  sc <- rd("smoke_heat/contrasts.csv"); wr(sc[sc$homes >= 10, ], "smokeheat_contrasts.csv")
  sm2 <- rd("smoke_heat/models.csv"); wr(sm2[sm2$homes >= 20, ], "smokeheat_models.csv")   # models already need >= 20 homes
}

writeLines(c(paste("exported", format(Sys.time(), "%Y-%m-%d")), paste("min_group_size", MIN_N)), file.path(odir, "export_info.txt"))
cat("Done.\n")
