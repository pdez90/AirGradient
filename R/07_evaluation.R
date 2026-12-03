# =============================================================================
# AirGradient outdoor PM2.5 vs EPA reference monitors: performance evaluation
#
# Input : ref/paired_flagged.rds (from 06_drift.R), ag_sites.csv
# Output: ref/eval_sensor_24h.csv      per-sensor 24-h metrics, raw / EPA / AG-fit
#         ref/eval_pooled.csv          pooled metrics, 1-h and 24-h
#         ref/eval_conc_bins.csv       bias by reference concentration bin
#         ref/eval_precision.csv       precision of co-located sensor groups
#         ref/eval_daily_pairs.csv     the 24-h pairs used
#
# Follows EPA/600/R-20/280 (Duvall et al. 2021) base-testing conventions:
#   24-h averages from >= 75% (18) valid paired hours; OLS with sensor on y;
#   targets R2 >= 0.70, slope 1 +/- 0.35, intercept -5..5, RMSE <= 7 ug/m3
#   (or NRMSE <= 30%), precision SD <= 5 ug/m3 / CV <= 30%.
# Days = local standard-time days (offset from longitude, no DST).
# Corrections compared:
#   raw  : AirGradient pm25_raw
#   epa  : EPA PurpleAir US-wide correction (Barkjohn et al. 2021, extended)
#   agfit: ref ~ raw + RH fitted on these data, evaluated leave-one-sensor-out
# Base R only.
# =============================================================================

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)

d <- readRDS(file.path(rdir, "ref", "paired_flagged.rds"))
d <- d[d$valid & !is.na(d$pm25_epa), ]
sites <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
d$lon <- sites$lon[match(d$location_id, sites$location_id)]
d$local_day <- as.Date(d$utc_time + round(d$lon / 15) * 3600)

# ---- metric helper ------------------------------------------------------------------
mets <- function(y, x) {                 # y = sensor, x = reference
  ok <- is.finite(y) & is.finite(x); y <- y[ok]; x <- x[ok]
  if (length(y) < 5) return(c(n = length(y), r2 = NA, slope = NA, intercept = NA,
                              rmse = NA, nrmse = NA, mbe = NA, mae = NA, ref_mean = NA))
  f <- lm(y ~ x); rmse <- sqrt(mean((y - x)^2))
  c(n = length(y), r2 = summary(f)$r.squared, slope = unname(coef(f)[2]),
    intercept = unname(coef(f)[1]), rmse = rmse, nrmse = 100 * rmse / mean(x),
    mbe = mean(y - x), mae = mean(abs(y - x)), ref_mean = mean(x))
}
pass <- function(m) with(as.list(m),
  c(r2_ok = r2 >= 0.70, slope_ok = abs(slope - 1) <= 0.35, int_ok = abs(intercept) <= 5,
    err_ok = rmse <= 7 | nrmse <= 30))

# ---- 24-h averages (>= 18 valid paired hours) ------------------------------------------------
key <- paste(d$location_id, d$local_day)
g <- split(seq_len(nrow(d)), key)
day <- do.call(rbind, lapply(g, function(i) {
  if (length(i) < 18) return(NULL)
  data.frame(location_id = d$location_id[i[1]], name = d$location_name[i[1]],
             site_id = d$site_id[i[1]], dist_m = d$dist_m[i[1]], day = d$local_day[i[1]],
             hours = length(i), ref = mean(d$ref_pm25[i]), raw = mean(d$pm25_raw[i]),
             epa = mean(d$pm25_epa[i]), rh = mean(d$rh_used[i]),
             ref_method = names(which.max(table(d$ref_method_code[i]))))
}))
day$ref_class <- ifelse(day$ref_method %in% c("170", "209", "731", "171"), "BAM",
                 ifelse(day$ref_method %in% c("236", "238", "636", "638", "736", "738"), "T640",
                        "Other FEM"))

# ---- AirGradient-specific correction, leave-one-sensor-out ---------------------------------
day$agfit <- NA_real_
for (id in unique(day$location_id)) {
  tr <- day[day$location_id != id, ]
  f  <- lm(ref ~ raw + rh, data = tr)
  te <- day$location_id == id
  day$agfit[te] <- predict(f, newdata = day[te, ])
}
fit_all <- lm(ref ~ raw + rh, data = day)
write.csv(day, file.path(rdir, "ref", "eval_daily_pairs.csv"), row.names = FALSE)

# ---- pooled metrics ----------------------------------------------------------------------------
# hourly agfit from the full-data model (hourly is descriptive only)
d$agfit <- predict(fit_all, newdata = data.frame(raw = d$pm25_raw, rh = d$rh_used))
pooled <- rbind(
  data.frame(avg = "1-h",  data = "raw",   t(mets(d$pm25_raw, d$ref_pm25))),
  data.frame(avg = "1-h",  data = "epa",   t(mets(d$pm25_epa, d$ref_pm25))),
  data.frame(avg = "1-h",  data = "agfit", t(mets(d$agfit,    d$ref_pm25))),
  data.frame(avg = "24-h", data = "raw",   t(mets(day$raw,   day$ref))),
  data.frame(avg = "24-h", data = "epa",   t(mets(day$epa,   day$ref))),
  data.frame(avg = "24-h", data = "agfit", t(mets(day$agfit, day$ref))))
pooled[, -(1:2)] <- round(pooled[, -(1:2)], 3)
write.csv(pooled, file.path(rdir, "ref", "eval_pooled.csv"), row.names = FALSE)

# ---- per-sensor 24-h metrics vs EPA targets ----------------------------------------------------
per <- do.call(rbind, lapply(split(day, day$location_id), function(x) {
  if (nrow(x) < 30) return(NULL)                    # >= 30 valid days
  out <- data.frame(location_id = x$location_id[1], name = x$name[1], site_id = x$site_id[1],
                    dist_m = round(x$dist_m[1]), days = nrow(x),
                    ref_class = names(which.max(table(x$ref_class))))
  for (v in c("raw", "epa", "agfit")) {
    m <- mets(x[[v]], x$ref); p <- pass(m)
    m <- round(m[c("r2", "slope", "intercept", "rmse", "nrmse", "mbe")], 2)
    names(m) <- paste(v, names(m), sep = "_")
    out <- cbind(out, t(m), setNames(data.frame(all(p)), paste0(v, "_meets_all")))
  }
  out
}))
per <- per[order(-per$days), ]
write.csv(per, file.path(rdir, "ref", "eval_sensor_24h.csv"), row.names = FALSE)

# ---- bias by concentration -------------------------------------------------------------------
day$bin <- cut(day$ref, c(0, 5, 10, 20, 35, Inf), right = FALSE,
               labels = c("<5", "5-10", "10-20", "20-35", ">=35"))
bins <- do.call(rbind, lapply(split(day, day$bin), function(x) data.frame(
  bin = x$bin[1], days = nrow(x), ref_mean = mean(x$ref),
  raw_ratio = mean(x$raw) / mean(x$ref), epa_mbe = mean(x$epa - x$ref),
  agfit_mbe = mean(x$agfit - x$ref))))
bins[, -(1:2)] <- round(bins[, -(1:2)], 2)
write.csv(bins, file.path(rdir, "ref", "eval_conc_bins.csv"), row.names = FALSE)

# ---- precision: co-located AirGradient groups (EPA SD and CV, 24-h) ---------------------------
# co-located groups (identified from the site table; labels are generic so that no
# owner-entered location names appear in the public code)
groups <- list("Group A (2 sensors)" = c(58248, 58249), "Group B (2 sensors)" = c(58019, 58250),
               "Group C (3 sensors)" = c(61331, 59518, 59516), "Group D (2 sensors)" = c(75194, 75195),
               "Group E (4 sensors)" = c(192933, 195521, 195523, 195524))
prec <- do.call(rbind, lapply(names(groups), function(gname) {
  ids <- groups[[gname]]
  x <- day[day$location_id %in% ids, c("location_id", "day", "epa")]
  w <- reshape(x, idvar = "day", timevar = "location_id", direction = "wide")
  w <- w[complete.cases(w), -1, drop = FALSE]
  if (nrow(w) < 5) return(NULL)
  m <- as.matrix(w); dm <- rowMeans(m)
  sd_ <- sqrt(sum((m - dm)^2) / (length(m) - 1))   # EPA eq. for SD across sensors and days
  data.frame(group = gname, sensors = ncol(m), common_days = nrow(m),
             sd = round(sd_, 2), cv = round(100 * sd_ / mean(m), 1))
}))
write.csv(prec, file.path(rdir, "ref", "eval_precision.csv"), row.names = FALSE)

# ---- console summary -------------------------------------------------------------------------------
cat("Valid paired hours:", nrow(d), "| 24-h pairs:", nrow(day), "| sensors with >=30 days:", nrow(per), "\n")
cat("AirGradient-specific fit (all data): ref =",
    sprintf("%.3f x raw %+.3f x RH %+.2f", coef(fit_all)[2], coef(fit_all)[3], coef(fit_all)[1]), "\n\n")
print(pooled, row.names = FALSE)
cat("\nSensors meeting ALL EPA 24-h targets (of", nrow(per), "):  raw", sum(per$raw_meets_all),
    "| EPA-corrected", sum(per$epa_meets_all), "| AG-fit (LOSO)", sum(per$agfit_meets_all), "\n")
for (v in c("raw", "epa", "agfit")) {
  pp <- t(sapply(seq_len(nrow(per)), function(i) pass(c(
    r2 = per[i, paste0(v, "_r2")], slope = per[i, paste0(v, "_slope")],
    intercept = per[i, paste0(v, "_intercept")], rmse = per[i, paste0(v, "_rmse")],
    nrmse = per[i, paste0(v, "_nrmse")]))))
  cat(sprintf("  %-6s R2 %2d | slope %2d | intercept %2d | error %2d\n", v,
              sum(pp[, 1]), sum(pp[, 2]), sum(pp[, 3]), sum(pp[, 4])))
}
cat("\nBias by reference concentration (24-h):\n"); print(bins, row.names = FALSE)
cat("\nPrecision of co-located AirGradient sensors (EPA-corrected, 24-h):\n"); print(prec, row.names = FALSE)
cat("\nBy reference instrument (24-h, EPA-corrected):\n")
for (k in unique(day$ref_class)) { m <- mets(day$epa[day$ref_class == k], day$ref[day$ref_class == k])
  cat(sprintf("  %-9s days %5d  R2 %.2f  slope %.2f  int %.2f  RMSE %.2f  MBE %.2f\n", k, m["n"], m["r2"],
              m["slope"], m["intercept"], m["rmse"], m["mbe"])) }
