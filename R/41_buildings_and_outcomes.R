# 41_buildings_and_outcomes.R
# Do building form and the built surroundings predict how much outdoor PM2.5 gets indoors and how hot a home gets?
#
# Building measures (script 40, Microsoft building footprints; they describe the whole building the monitor is in,
# not the dwelling, so an apartment takes the size and compactness of its block):
#   envelope_per_volume  exposed wall + roof area per unit volume (1/m), shared walls excluded; low = compact
#   area_m2, height_m, attached (shares a wall), built_share_100m (share of ground covered by buildings within
#   100 m), median_height_100m (height of surrounding buildings), n_buildings_100m
# Outcomes per home, warm season only (May-Sep north, Nov-Mar south), same definitions as script 38:
#   pm_slope     indoor PM2.5 per unit outdoor PM2.5                      (>= 30 days)
#   io_elevated  median indoor/outdoor ratio on days with outdoor PM2.5 >= usual + 5 ug/m3   (>= 5 days)
#   t_slope      indoor daily-mean temperature per outdoor degree         (>= 30 days)
#   night_slope  indoor night temperature per outdoor degree              (>= 30 days)
#   hot_night    indoor night temperature on the home's hottest 10% of days minus the other days
#   h26_hot      hours at 26 C or more per day on the hottest 10% of days
#
# Only aggregates are written (groups of fewer than 5 homes are blanked). Nothing here contains coordinates.
# Inputs : buildings/home_building.csv (40), smoke_heat/home_day.csv.gz (32)
# Outputs: data/derived/buildings/{outcomes_by_building_type.csv, building_correlations.csv,
#          envelope_tertiles.csv, building_models.csv, region_gap_adjusted.csv}

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "buildings")
op <- options(width = 220)
REG <- c("North America", "Europe"); MIN_N <- 5

# ---- per-home outcomes -------------------------------------------------------------------------------------------
d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)
d <- d[d$rgroup %in% REG, ]
d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
slope <- function(y, x, n = 30) { ok <- is.finite(y) & is.finite(x); if (sum(ok) < n || var(x[ok]) == 0) return(NA_real_); cov(y[ok], x[ok]) / var(x[ok]) }
out <- do.call(rbind, lapply(split(d, d$location_id), function(z) {
  if (nrow(z) < 60) return(NULL)
  usual <- median(z$out_ref, na.rm = TRUE)
  el <- is.finite(z$out_ref) & is.finite(z$in_pm) & z$out_ref >= usual + 5 & z$out_ref > 0
  hot <- is.finite(z$out_temp) & z$out_temp > unname(quantile(z$out_temp, 0.90, na.rm = TRUE))
  data.frame(location_id = z$location_id[1], rgroup = z$rgroup[1], warm_days = nrow(z),
             pm_slope = slope(z$in_pm, z$out_ref),
             io_elevated = if (sum(el) >= 5) median(z$in_pm[el] / z$out_ref[el]) else NA_real_,
             t_slope = slope(z$in_mean, z$out_temp), night_slope = slope(z$in_night, z$out_temp),
             hot_night = if (sum(hot) >= 5) mean(z$in_night[hot], na.rm = TRUE) - mean(z$in_night[!hot], na.rm = TRUE) else NA_real_,
             h26_hot = if (sum(hot) >= 5) mean(z$h26[hot], na.rm = TRUE) else NA_real_)
}))
OUT <- c(pm_slope = "indoor PM2.5 per unit outdoor PM2.5", io_elevated = "indoor/outdoor PM2.5 ratio on elevated days",
         t_slope = "indoor C per outdoor C (daily mean)", night_slope = "indoor night C per outdoor C",
         hot_night = "night temperature, hottest 10% of days minus other days (C)", h26_hot = "hours at 26 C or more on the hottest 10% of days")

# ---- building measures -------------------------------------------------------------------------------------------
b <- read.csv(file.path(odir, "home_building.csv"), stringsAsFactors = FALSE)
b <- b[!is.na(b$own_dist_m), ]                       # only homes whose own building was found
b$attached <- as.numeric(as.logical(b$attached)); b$log_area <- log10(b$area_m2)
b$type <- ifelse(b$area_m2 >= 1000, "3 large building (1,000 m2 or more; likely multi-unit or non-residential)",
          ifelse(b$attached == 1, "2 attached, under 1,000 m2 (terrace, semi-detached, small block)", "1 detached, under 1,000 m2"))
m <- merge(out, b[, setdiff(names(b), "rgroup")], by = "location_id")
cat(nrow(out), "homes with warm-season outcomes;", nrow(m), "of them with their own building found\n")
print(table(m$rgroup))
BLD <- c(envelope_per_volume = "exposed envelope per volume (1/m)", log_area = "footprint area (log10 m2)", height_m = "building height (m)",
         attached = "shares a wall with a neighbour", built_share_100m = "share of ground built on within 100 m",
         median_height_100m = "median height of buildings within 100 m (m)", n_buildings_100m = "buildings within 100 m")
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA

# ---- 1. outcomes by building type ---------------------------------------------------------------------------------
t1 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(sort(unique(m$type)), function(ty) { w <- m[m$rgroup == r & m$type == ty, ]
  data.frame(region = r, building_type = ty, homes = nrow(w), pct_of_region = round(100 * nrow(w) / sum(m$rgroup == r), 1),
             median_area_m2 = md(w$area_m2), median_height_m = md(w$height_m), median_envelope_per_volume = md(w$envelope_per_volume),
             as.list(sapply(names(OUT), function(o) md(w[[o]])))) }))))
cat("\n1. Outcomes by building type (medians):\n"); print(t1, row.names = FALSE)

# ---- 2. rank correlations, by region ------------------------------------------------------------------------------
t2 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(names(BLD), function(x) do.call(rbind, lapply(names(OUT), function(o) {
  w <- m[m$rgroup == r & is.finite(m[[x]]) & is.finite(m[[o]]), ]; if (nrow(w) < 20) return(NULL)
  ct <- suppressWarnings(cor.test(w[[x]], w[[o]], method = "spearman"))
  data.frame(region = r, building_measure = BLD[[x]], outcome = OUT[[o]], homes = nrow(w), spearman = round(unname(ct$estimate), 2), p = signif(ct$p.value, 2)) }))))))
t2$p_fdr <- signif(p.adjust(t2$p, "BH"), 2)
cat("\n2. Rank correlations with p below 0.05 after correction for the number of tests (", nrow(t2), "tests):\n"); print(t2[t2$p_fdr < 0.05, ], row.names = FALSE)

# ---- 3. envelope-per-volume thirds (same cut points in both regions) ---------------------------------------------
cuts <- quantile(m$envelope_per_volume, c(1, 2) / 3, na.rm = TRUE)
m$env3 <- cut(m$envelope_per_volume, c(-Inf, cuts, Inf), labels = paste(c("1 compact: under", "2 middle: up to", "3 exposed: over"), signif(c(cuts, cuts[2]), 2), "per m"))
t3 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(levels(m$env3), function(k) { w <- m[m$rgroup == r & !is.na(m$env3) & m$env3 == k, ]
  data.frame(region = r, envelope_per_volume = k, homes = nrow(w), median_area_m2 = md(w$area_m2), pct_attached = round(100 * mean(w$attached), 0),
             as.list(sapply(names(OUT), function(o) md(w[[o]])))) }))))
cat("\n3. Outcomes by envelope per volume:\n"); print(t3, row.names = FALSE)

# ---- 4. models: outcome per 1 SD of each building measure, by region ---------------------------------------------
z <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
t4 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(names(BLD), function(x) do.call(rbind, lapply(names(OUT), function(o) {
  w <- m[m$rgroup == r & is.finite(m[[x]]) & is.finite(m[[o]]), ]; if (nrow(w) < 20 || sd(w[[x]]) == 0) return(NULL)
  lo <- quantile(w[[o]], c(0.01, 0.99)); w$y <- pmin(pmax(w[[o]], lo[1]), lo[2])          # limit the pull of extreme homes
  w$x <- if (x == "attached") w[[x]] else z(w[[x]]); f <- summary(lm(y ~ x, w))$coefficients[2, ]
  data.frame(region = r, building_measure = BLD[[x]], per = if (x == "attached") "attached vs not" else "1 SD", outcome = OUT[[o]], homes = nrow(w),
             estimate = signif(f[1], 3), lo95 = signif(f[1] - 1.96 * f[2], 3), hi95 = signif(f[1] + 1.96 * f[2], 3), p = signif(f[4], 2)) }))))))
cat("\n4. Models: envelope per volume only (all models are in building_models.csv):\n"); print(t4[t4$building_measure == BLD[["envelope_per_volume"]], ], row.names = FALSE)

# ---- 5. does building form account for the Europe - North America difference? -------------------------------------
ADJ <- c("envelope_per_volume", "attached", "log_area", "height_m", "built_share_100m")
t5 <- do.call(rbind, lapply(names(OUT), function(o) { w <- m[complete.cases(m[, c(o, ADJ)]), ]; if (min(table(w$rgroup)) < 20) return(NULL)
  lo <- quantile(w[[o]], c(0.01, 0.99)); w$y <- pmin(pmax(w[[o]], lo[1]), lo[2]); w$eu <- as.numeric(w$rgroup == "Europe")
  a <- summary(lm(y ~ eu, w))$coefficients[2, ]; f <- summary(lm(reformulate(c("eu", ADJ), "y"), w)); g <- f$coefficients[2, ]
  data.frame(outcome = OUT[[o]], homes_north_america = sum(w$eu == 0), homes_europe = sum(w$eu == 1),
             europe_minus_na = signif(a[1], 3), se = signif(a[2], 2), adjusted_for_building = signif(g[1], 3), se_adjusted = signif(g[2], 2),
             pct_of_gap_accounted = round(100 * (1 - g[1] / a[1]), 0), r2_adjusted_model = round(f$r.squared, 3)) }))
cat("\n5. Regional difference before and after adjusting for building form (", paste(ADJ, collapse = ", "), "):\n"); print(t5, row.names = FALSE)

write.csv(t1, file.path(odir, "outcomes_by_building_type.csv"), row.names = FALSE)
write.csv(t2, file.path(odir, "building_correlations.csv"), row.names = FALSE)
write.csv(t3, file.path(odir, "envelope_tertiles.csv"), row.names = FALSE)
write.csv(t4, file.path(odir, "building_models.csv"), row.names = FALSE)
write.csv(t5, file.path(odir, "region_gap_adjusted.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
