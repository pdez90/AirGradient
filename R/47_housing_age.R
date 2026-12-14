# 47_housing_age.R
# Housing age and warm-season indoor conditions in United States homes.
#
# No open dataset gives the construction year of individual buildings across the United States, and AirGradient
# owners do not report it. What we have is the census tract each home is in (script 14): the median year the tract's
# housing was built, and the share built in each period. This describes the neighbourhood's housing, not the home.
# The four age bands are also a rough stand-in for the energy-code era of the surrounding housing:
#   before 1960 (no energy codes), 1960-1979 (first codes arrive in the late 1970s), 1980-1999 (state codes based on
#   ASHRAE 90 / the Model Energy Code), 2000 or later (International Energy Conservation Code).
# Code adoption differs by state, so this is an era, not a code version.
#
# Outcomes per home are computed as in scripts 41 and 42 (warm season only).
# Models: outcome on tract median year built (per 10 years), adjusted for the home's mean outdoor temperature,
# then also for urbanicity and census region, then also for the building (large / attached, script 40).
#
# Inputs : census/ag_indoor_tract.csv (14), smoke_heat/home_day.csv.gz (32), buildings/home_building.csv (40, optional)
# Outputs: data/derived/census/{housing_age_bands.csv, housing_age_models.csv}   (aggregates only)

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "census")
op <- options(width = 220); MIN_N <- 5

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)
d <- d[d$rgroup == "North America", ]
d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m")); d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
slope <- function(y, x, n = 30) { ok <- is.finite(y) & is.finite(x); if (sum(ok) < n || var(x[ok]) == 0) return(NA_real_); cov(y[ok], x[ok]) / var(x[ok]) }
out <- do.call(rbind, lapply(split(d, d$location_id), function(z) {
  if (nrow(z) < 60) return(NULL)
  usual <- median(z$out_ref, na.rm = TRUE)
  el <- is.finite(z$out_ref) & is.finite(z$in_pm) & z$out_ref >= usual + 5 & z$out_ref > 0
  hot <- is.finite(z$out_temp) & z$out_temp > unname(quantile(z$out_temp, 0.90, na.rm = TRUE))
  data.frame(location_id = z$location_id[1], out_temp_warm = mean(z$out_temp, na.rm = TRUE),
             pm_slope = slope(z$in_pm, z$out_ref), io_elevated = if (sum(el) >= 5) median(z$in_pm[el] / z$out_ref[el]) else NA_real_,
             t_slope = slope(z$in_mean, z$out_temp), night_slope = slope(z$in_night, z$out_temp),
             hot_night = if (sum(hot) >= 5) mean(z$in_night[hot], na.rm = TRUE) - mean(z$in_night[!hot], na.rm = TRUE) else NA_real_,
             h26_hot = if (sum(hot) >= 5) mean(z$h26[hot], na.rm = TRUE) else NA_real_,
             in_mean_warm = mean(z$in_mean, na.rm = TRUE)) }))
OUT <- c(pm_slope = "indoor PM2.5 per unit outdoor PM2.5", io_elevated = "indoor/outdoor PM2.5 ratio on elevated days",
         t_slope = "indoor C per outdoor C (daily mean)", night_slope = "indoor night C per outdoor C",
         hot_night = "night temperature, hottest 10% of days minus other days (C)", h26_hot = "hours at 26 C or more on the hottest 10% of days",
         in_mean_warm = "mean indoor temperature, warm season (C)")

tr <- read.csv(file.path(odir, "ag_indoor_tract.csv"), stringsAsFactors = FALSE)
tr <- tr[, c("location_id", "region", "median_year_built", "year_built_group", "share_built_pre1960", "share_built_2000on", "share_single_detached", "urbanicity", "median_income")]
m <- merge(out, tr, by = "location_id"); m <- m[!is.na(m$median_year_built) & !is.na(m$year_built_group), ]
bf <- file.path(rdir, "buildings", "home_building.csv")
if (file.exists(bf)) { b <- read.csv(bf, stringsAsFactors = FALSE); b <- b[!is.na(b$own_dist_m), ]; b$large <- as.numeric(b$area_m2 >= 1000); b$att <- as.numeric(as.logical(b$attached))
  m <- merge(m, b[, c("location_id", "large", "att")], by = "location_id", all.x = TRUE) } else m$large <- m$att <- NA
cat(nrow(m), "United States homes with warm-season outcomes and tract housing age\n")
BANDS <- c("before 1960", "1960-1979", "1980-1999", "2000 or later"); m$band <- factor(m$year_built_group, BANDS)
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA

# ---- 1. by age band ----------------------------------------------------------------------------------------------
t1 <- do.call(rbind, lapply(BANDS, function(k) { w <- m[m$band == k, ]
  data.frame(tract_median_year_built = k, homes = nrow(w), median_outdoor_temp_c = md(w$out_temp_warm), pct_urban_core = round(100 * mean(w$urbanicity == "urban core", na.rm = TRUE)),
             pct_large_building = round(100 * mean(w$large, na.rm = TRUE)), as.list(sapply(names(OUT), function(o) md(w[[o]])))) }))
cat("\n1. Outcomes by the age of the tract's housing (medians across homes):\n"); print(t1, row.names = FALSE)

# ---- 2. models ---------------------------------------------------------------------------------------------------
m$decade <- (m$median_year_built - 1980) / 10; m$urbanicity <- relevel(factor(m$urbanicity), "suburban"); m$region <- relevel(factor(m$region), "Midwest")
fit <- function(o, adj, lab, x = "decade") { w <- m[complete.cases(m[, c(o, x, "out_temp_warm", intersect(adj, names(m)))]), ]; if (nrow(w) < 50) return(NULL)
  lo <- quantile(w[[o]], c(0.01, 0.99)); w$y <- pmin(pmax(w[[o]], lo[1]), lo[2])
  f <- summary(lm(reformulate(c(x, "out_temp_warm", adj), "y"), w))$coefficients; f <- f[grepl(paste0("^", x), rownames(f)), , drop = FALSE]
  data.frame(outcome = OUT[[o]], term = sub("^band", "tract housing ", sub("^decade$", "tract median year built, per 10 years newer", rownames(f))), adjusted_for = lab, homes = nrow(w),
             estimate = signif(f[, 1], 3), lo95 = signif(f[, 1] - 1.96 * f[, 2], 3), hi95 = signif(f[, 1] + 1.96 * f[, 2], 3), p = signif(f[, 4], 2), row.names = NULL) }
ADJ <- list("outdoor temperature" = character(0), "+ urbanicity and census region" = c("urbanicity", "region"), "+ building type (large, attached)" = c("urbanicity", "region", "large", "att"))
t2 <- do.call(rbind, lapply(names(OUT), function(o) do.call(rbind, lapply(names(ADJ), function(a) fit(o, ADJ[[a]], a)))))
cat("\n2. Per 10 years newer tract housing:\n"); print(t2[, -2], row.names = FALSE)
m$band <- relevel(m$band, "1960-1979")
t3 <- do.call(rbind, lapply(names(OUT), function(o) fit(o, c("urbanicity", "region"), "outdoor temperature, urbanicity and census region; compared with 1960-1979", "band")))
cat("\n3. Age bands compared with 1960-1979 (adjusted for outdoor temperature, urbanicity and census region):\n"); print(t3[, c("outcome", "term", "homes", "estimate", "lo95", "hi95", "p")], row.names = FALSE)

write.csv(t1, file.path(odir, "housing_age_bands.csv"), row.names = FALSE)
write.csv(rbind(t2, t3), file.path(odir, "housing_age_models.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
