# =============================================================================
# Correcting AirGradient CO2 (SenseAir S8) for its automatic baseline correction
#
# Why: the S8's ABC assumes the lowest CO2 seen in each 8-day window is 400 ppm
# (https://senseair.com/the-senseair-abc-algorithm/). Real background is now
# ~425-430 ppm and rising ~2.5 ppm/yr, so readings sit too low. Against nearby
# BEACO2N nodes (script 10), outdoor AirGradient read 12 ppm low in the afternoon
# (median of 16 sensors), with sensor-to-sensor spread of about -28 to +4 ppm.
#
# Two corrections, both additive:  co2_corrected = co2_raw + offset
#   1. NETWORK offset (any sensor, any month):
#        offset(month) = [NOAA Mauna Loa monthly mean - 400] + delta
#      The bracket is what ABC would remove if every site's 8-day minimum were
#      clean background; delta is the empirical difference between that and what
#      BEACO2N shows (urban minima above background, ABC adjusting gradually).
#      delta is fitted on outdoor sensors near BEACO2N nodes and checked
#      leave-one-sensor-out.
#   2. SENSOR offset (sensors near a BEACO2N node only): that sensor's own median
#      afternoon (12-17 local) node - AirGradient difference in each month.
#      Checked by fitting on even ISO weeks and testing on odd weeks.
#
# Inputs : beaco2n/paired_hourly.csv.gz (script 10); NOAA Mauna Loa monthly CO2
#          (downloaded to noaa/co2_mm_mlo.csv on first run)
# Outputs: co2/co2_network_offset_by_month.csv   month, NOAA, offset to add
#          co2/co2_sensor_offsets.csv            location_id, month, offset to add
#          co2/co2_correction_validation.csv     per-sensor before/after
# Base R only.
# =============================================================================

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)
dir.create(file.path(rdir, "co2"), showWarnings = FALSE)
dir.create(file.path(rdir, "noaa"), showWarnings = FALSE)

# ---- NOAA Mauna Loa monthly mean CO2 ----------------------------------------------------
mlo_file <- file.path(rdir, "noaa", "co2_mm_mlo.csv")
if (!file.exists(mlo_file))
  system2("curl", c("-sSL", "-o", shQuote(mlo_file),
                    shQuote("https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_mm_mlo.csv")))
mlo <- read.csv(mlo_file, comment.char = "#", stringsAsFactors = FALSE)
names(mlo) <- tolower(names(mlo))
mlo <- data.frame(month = sprintf("%04d-%02d", mlo$year, mlo$month), noaa = mlo$average)
mlo <- mlo[!is.na(mlo$noaa) & mlo$noaa > 0, ]
noaa_for <- function(m) {                     # months past NOAA's latest: same month a year earlier + 2.5 ppm
  v <- mlo$noaa[match(m, mlo$month)]
  miss <- is.na(v)
  if (any(miss)) {
    prev <- sprintf("%04d-%s", as.integer(substr(m[miss], 1, 4)) - 1, substr(m[miss], 6, 7))
    v[miss] <- mlo$noaa[match(prev, mlo$month)] + 2.5
  }
  v
}

# ---- paired AirGradient / BEACO2N hours ------------------------------------------------------
p <- read.csv(file.path(rdir, "beaco2n", "paired_hourly.csv.gz"), stringsAsFactors = FALSE)
p$dup_conflict <- as.logical(p$dup_conflict)
p <- p[!p$dup_conflict & !is.na(p$ag_co2) & !is.na(p$node_co2) &
       p$ag_co2 >= 300 & p$ag_co2 <= 5000 & p$node_co2 >= 300 & p$node_co2 <= 1000 &
       p$co2_qc %in% c("1a", "2"), ]
p$lh    <- as.integer(substr(p$local_time, 12, 13))
p$month <- substr(p$utc_time, 1, 7)
p$day   <- as.Date(substr(p$utc_time, 1, 10))
p$week_even <- as.integer(format(p$day, "%V")) %% 2 == 0
p$bg_gap <- noaa_for(p$month) - 400
out <- p[p$location_type == "Outdoor" & p$lh >= 12 & p$lh <= 17, ]
ind <- p[p$location_type == "Indoor", ]

# ---- 1. network offset -----------------------------------------------------------------------
# per sensor-month: delta = median(node - ag) - (NOAA - 400)
sm <- aggregate(cbind(d = node_co2 - ag_co2 - bg_gap) ~ location_id + month, out, median)
sm_n <- aggregate(cbind(n = node_co2) ~ location_id + month, out, length)
sm <- merge(sm, sm_n); sm <- sm[sm$n >= 100, ]
sens_delta <- tapply(sm$d, sm$location_id, median)       # one value per sensor
delta_all <- median(sens_delta)
delta_loso <- sapply(names(sens_delta), function(id) median(sens_delta[names(sens_delta) != id]))

months <- sort(unique(c(mlo$month[mlo$month >= "2019-01"], sprintf("%s", format(seq(as.Date("2019-01-01"),
                 as.Date(format(Sys.Date(), "%Y-%m-01")), by = "month"), "%Y-%m")))))
net <- data.frame(month = months, noaa = round(noaa_for(months), 2))
net$noaa_imputed <- is.na(match(net$month, mlo$month))
net$offset <- round(net$noaa - 400 + delta_all, 1)
write.csv(net, file.path(rdir, "co2", "co2_network_offset_by_month.csv"), row.names = FALSE)

# ---- 2. sensor offsets (even/odd week check) ------------------------------------------------------
so <- aggregate(cbind(offset = node_co2 - ag_co2) ~ location_id + month, out, median)
so_n <- aggregate(cbind(hours = node_co2) ~ location_id + month, out, length)
so <- merge(so, so_n); so <- so[so$hours >= 60, ]
so$offset <- round(so$offset, 1)
write.csv(so[order(so$location_id, so$month), ], file.path(rdir, "co2", "co2_sensor_offsets.csv"),
          row.names = FALSE)
ev <- aggregate(cbind(off_even = node_co2 - ag_co2) ~ location_id + month, out[out$week_even, ], median)
out2 <- merge(out[!out$week_even, ], ev, all.x = TRUE)

# ---- validation per outdoor sensor (afternoon hours) ----------------------------------------------
ids <- sort(unique(out$location_id[out$location_id %in% as.numeric(names(sens_delta))]))
val <- do.call(rbind, lapply(ids, function(id) {
  x  <- out[out$location_id == id, ]
  dl <- delta_loso[as.character(id)]
  r0 <- x$node_co2 - x$ag_co2                              # before
  r1 <- x$node_co2 - (x$ag_co2 + x$bg_gap + dl)            # network, leave-one-sensor-out
  y  <- out2[out2$location_id == id & !is.na(out2$off_even), ]
  r2 <- y$node_co2 - (y$ag_co2 + y$off_even)               # sensor offset, odd weeks
  data.frame(location_id = id, name = x$location_name[1], hours = nrow(x),
             before_median = round(median(r0), 1), before_mae = round(mean(abs(r0)), 1),
             network_median = round(median(r1), 1), network_mae = round(mean(abs(r1)), 1),
             sensor_median = if (length(r2)) round(median(r2), 1) else NA,
             sensor_mae = if (length(r2)) round(mean(abs(r2)), 1) else NA)
}))
write.csv(val, file.path(rdir, "co2", "co2_correction_validation.csv"), row.names = FALSE)

# ---- indoor check: share of hours > 10 ppm below outdoor node, before / after network offset ----------
ind$net_off <- ind$bg_gap + delta_all
ind_chk <- aggregate(cbind(below_before = 100 * (ag_co2 < node_co2 - 10),
                           below_after  = 100 * (ag_co2 + net_off < node_co2 - 10)) ~ location_id + location_name,
                     ind, mean)
ind_chk[, 3:4] <- round(ind_chk[, 3:4], 1)

# ---- console summary -----------------------------------------------------------------------------------
cat("NOAA Mauna Loa months available:", nrow(mlo), "| latest:", tail(mlo$month, 1), "\n")
cat("Outdoor sensors used to fit delta:", length(sens_delta), "| sensor-months:", nrow(sm), "\n")
cat(sprintf("delta = %.1f ppm (per-sensor range %.1f to %.1f)\n", delta_all, min(sens_delta), max(sens_delta)))
cat(sprintf("Network offset to ADD to raw CO2: e.g. %s %+.1f ppm | %s %+.1f ppm\n\n",
            "2024-07", net$offset[net$month == "2024-07"], "2026-07", net$offset[net$month == "2026-07"]))
cat("Validation, outdoor afternoon hours (BEACO2N - AirGradient, ppm; 0 = perfect):\n")
print(val, row.names = FALSE)
cat(sprintf("\nAcross sensors: |median bias| before %.1f -> network %.1f -> sensor-specific %.1f ppm\n",
            median(abs(val$before_median)), median(abs(val$network_median)),
            median(abs(val$sensor_median), na.rm = TRUE)))
cat(sprintf("                mean abs. error before %.1f -> network %.1f -> sensor-specific %.1f ppm\n",
            median(val$before_mae), median(val$network_mae), median(val$sensor_mae, na.rm = TRUE)))
cat("\nIndoor sensors: % of hours more than 10 ppm below outdoor node, before / after network offset:\n")
print(ind_chk, row.names = FALSE)
