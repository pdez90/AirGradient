# 46_night_cooling_surroundings.R
# Do homes surrounded by taller buildings, more built-up land or fewer trees cool more slowly at night?
# Hourly version of the day-to-night comparison in script 42.
#
# For every evening of the warm season (May-Sep north, Nov-Mar south) and every home:
#   evening temperature = mean of 19:00-21:00 local time, morning temperature = mean of 04:00-06:00 the next day,
#   indoors and outdoors. Night cooling = evening minus morning (C; about 9 hours apart).
# Per home, on its hot evenings (days above the home's 90th percentile of outdoor daily mean) and on all warm-season
# evenings with outdoor cooling of at least 2 C:
#   night_cooling_c    indoor evening minus morning temperature (C)
#   cooling_share      indoor cooling as a share of outdoor cooling (sum indoors / sum outdoors)
#   morning_excess_c   indoor minus outdoor temperature in the morning (heat still held at dawn)
# These are related to the surroundings (median building height and built share within 100 m from script 40; tree
# cover and built-up land within 250 m from script 42), by region, adjusted for how much the outdoor air cooled and
# for building type. Night cooling reflects behaviour (windows, air conditioning) as well as the building.
#
# Inputs : smoke_heat/home_hour.parquet (36), smoke_heat/home_day.csv.gz (32), buildings/home_building.csv (40),
#          landcover/home_landcover.csv (42)
# Outputs: data/derived/smoke_heat/evening_temps.csv.gz (per home-evening; stays on this computer)
#          data/derived/buildings/{night_cooling_by_region.csv, night_cooling_thirds.csv, night_cooling_models.csv}
# Needs DBI and duckdb (only to build evening_temps.csv.gz the first time).

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "buildings")
op <- options(width = 220)
REG <- c("North America", "Europe"); MIN_N <- 5

# ---- 1. evening and morning temperatures -------------------------------------------------------------------------
ef <- file.path(rdir, "smoke_heat", "evening_temps.csv.gz")
if (!file.exists(ef)) {
  suppressPackageStartupMessages({ library(DBI); library(duckdb) })
  hf <- file.path(rdir, "smoke_heat", "home_hour.parquet"); if (!file.exists(hf)) stop("missing smoke_heat/home_hour.parquet - run script 36 first")
  con <- dbConnect(duckdb())
  dbExecute(con, sprintf("COPY (
    WITH h AS (SELECT location_id, CAST(lt - INTERVAL 12 HOUR AS DATE) AS eve, hour(lt) AS hr, in_t, out_t FROM read_parquet('%s'))
    SELECT location_id, eve,
           avg(CASE WHEN hr IN (19, 20, 21) THEN in_t END) AS tin_e,  avg(CASE WHEN hr IN (4, 5, 6) THEN in_t END) AS tin_m,
           avg(CASE WHEN hr IN (19, 20, 21) THEN out_t END) AS tout_e, avg(CASE WHEN hr IN (4, 5, 6) THEN out_t END) AS tout_m
    FROM h GROUP BY 1, 2
    HAVING tin_e IS NOT NULL AND tin_m IS NOT NULL AND tout_e IS NOT NULL AND tout_m IS NOT NULL
    ORDER BY 1, 2) TO '%s' (FORMAT CSV, HEADER, COMPRESSION GZIP)", hf, ef))
  dbDisconnect(con, shutdown = TRUE)
}
e <- read.csv(ef, stringsAsFactors = FALSE); e$eve <- as.Date(e$eve)
cat(nrow(e), "home-evenings from", length(unique(e$location_id)), "homes\n")

d <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "north", "date", "out_temp")]
d <- d[d$rgroup %in% REG, ]; d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
d$n <- ave(d$out_temp, d$location_id, FUN = length); d <- d[d$n >= 60, ]
d$hot <- d$out_temp > ave(d$out_temp, d$location_id, FUN = function(x) quantile(x, 0.90, na.rm = TRUE))
e <- merge(e, d[, c("location_id", "rgroup", "date", "out_temp", "hot")], by.x = c("location_id", "eve"), by.y = c("location_id", "date"))
e$d_in <- e$tin_e - e$tin_m; e$d_out <- e$tout_e - e$tout_m
e <- e[is.finite(e$d_in) & is.finite(e$d_out) & e$d_out >= 2 & abs(e$d_in) < 15, ]     # nights when the outdoor air cooled by 2 C or more
cat(nrow(e), "warm-season evenings with outdoor cooling of 2 C or more;", sum(e$hot), "of them on hot days\n")

per_home <- function(z, tag) { g <- z$location_id
  o <- data.frame(location_id = as.integer(names(tapply(z$d_in, g, length))), n = as.vector(tapply(z$d_in, g, length)),
                  cool = as.vector(tapply(z$d_in, g, mean)), share = as.vector(tapply(z$d_in, g, sum) / tapply(z$d_out, g, sum)),
                  excess = as.vector(tapply(z$tin_m - z$tout_m, g, mean)), out_cool = as.vector(tapply(z$d_out, g, mean)), out_eve = as.vector(tapply(z$tout_e, g, mean)))
  o <- o[o$n >= 5, ]; names(o)[-1] <- paste0(names(o)[-1], "_", tag); o }
h <- merge(per_home(e, "all"), per_home(e[e$hot, ], "hot"), by = "location_id", all.x = TRUE)
h <- merge(h, unique(d[, c("location_id", "rgroup")]), by = "location_id")

b <- read.csv(file.path(odir, "home_building.csv"), stringsAsFactors = FALSE); b <- b[!is.na(b$own_dist_m), ]
b$large <- as.numeric(b$area_m2 >= 1000); b$att <- as.numeric(as.logical(b$attached)); b$taller_surroundings <- b$median_height_100m - b$height_m
h <- merge(h, b[, c("location_id", "height_m", "median_height_100m", "taller_surroundings", "built_share_100m", "large", "att")], by = "location_id", all.x = TRUE)
lf <- file.path(rdir, "landcover", "home_landcover.csv")
if (file.exists(lf)) h <- merge(h, read.csv(lf)[, c("location_id", "tree_100m", "tree_250m", "built_250m")], by = "location_id", all.x = TRUE) else h$tree_100m <- h$tree_250m <- h$built_250m <- NA
md <- function(x) if (sum(is.finite(x)) >= MIN_N) signif(median(x, na.rm = TRUE), 3) else NA
OUT <- c(cool_hot = "indoor night cooling on hot days (C)", share_hot = "indoor cooling as a share of outdoor cooling, hot days", excess_hot = "indoor minus outdoor temperature at dawn, hot days (C)",
         cool_all = "indoor night cooling, all warm-season nights (C)", share_all = "indoor cooling as a share of outdoor cooling, all nights", excess_all = "indoor minus outdoor temperature at dawn, all nights (C)")
PRED <- c(median_height_100m = "median height of buildings within 100 m (per 3 m, about one storey)", taller_surroundings = "surroundings taller than own building (per 3 m)",
          built_share_100m = "share of ground built on within 100 m (per 10 points)", built_250m = "built-up land within 250 m (per 10 points)",
          tree_250m = "tree cover within 250 m (per 10 points)", tree_100m = "tree cover within 100 m (per 10 points)")
UNIT <- c(median_height_100m = 3, taller_surroundings = 3, built_share_100m = 0.1, built_250m = 0.1, tree_250m = 0.1, tree_100m = 0.1)

# ---- 2. by region ------------------------------------------------------------------------------------------------
t1 <- do.call(rbind, lapply(REG, function(r) { w <- h[h$rgroup == r, ]
  data.frame(region = r, homes = nrow(w), homes_with_hot_nights = sum(is.finite(w$cool_hot)), outdoor_cooling_hot_c = md(w$out_cool_hot), as.list(sapply(names(OUT), function(o) md(w[[o]])))) }))
cat("\n1. Night cooling by region (medians across homes):\n"); print(t1, row.names = FALSE)

# ---- 3. thirds of surrounding building height (same cut points in both regions) -----------------------------------
cuts <- unique(quantile(h$median_height_100m, c(1, 2) / 3, na.rm = TRUE))
h$ht3 <- cut(h$median_height_100m, c(-Inf, cuts, Inf), labels = if (length(cuts) == 2) paste(c("1 lowest: up to", "2 middle: up to", "3 tallest: over"), signif(c(cuts, cuts[2]), 2), "m") else NULL)
t2 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(levels(h$ht3), function(k) { w <- h[h$rgroup == r & !is.na(h$ht3) & h$ht3 == k, ]
  data.frame(region = r, surrounding_height = k, homes = nrow(w), pct_large_building = round(100 * mean(w$large, na.rm = TRUE)), outdoor_cooling_hot_c = md(w$out_cool_hot),
             as.list(sapply(names(OUT)[1:3], function(o) md(w[[o]])))) }))))
cat("\n2. Night cooling on hot days by height of the surrounding buildings:\n"); print(t2, row.names = FALSE)

# ---- 4. models: adjusted for outdoor cooling and evening temperature; then also for building type -----------------
t3 <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(names(PRED), function(x) do.call(rbind, lapply(names(OUT), function(o) {
  tag <- sub(".*_", "", o); cv <- paste0(c("out_cool_", "out_eve_"), tag)
  w <- h[h$rgroup == r, ]; w <- w[complete.cases(w[, c(x, o, cv, "large", "att")]), ]; if (nrow(w) < 30 || sd(w[[x]]) == 0) return(NULL)
  lo <- quantile(w[[o]], c(0.01, 0.99)); w$y <- pmin(pmax(w[[o]], lo[1]), lo[2]); w$x <- w[[x]] / UNIT[[x]]
  f1 <- summary(lm(reformulate(c("x", cv), "y"), w))$coefficients[2, ]; f2 <- summary(lm(reformulate(c("x", cv, "large", "att"), "y"), w))$coefficients[2, ]
  ci <- function(f) sprintf("%.3g (%.3g to %.3g)", f[1], f[1] - 1.96 * f[2], f[1] + 1.96 * f[2])
  data.frame(region = r, surroundings = PRED[[x]], outcome = OUT[[o]], homes = nrow(w), weather_only = ci(f1), p = signif(f1[4], 2),
             also_building_type = ci(f2), p_adjusted = signif(f2[4], 2), estimate_adjusted = signif(f2[1], 3)) }))))))
if (is.null(t3)) cat("\n3. Too few homes for models\n") else { t3$p_fdr_adjusted <- signif(p.adjust(t3$p_adjusted, "BH"), 2)
  cat("\n3. Models with p below 0.10 after adjusting for building type (all", nrow(t3), "models are in night_cooling_models.csv; p_fdr allows for that many tests):\n")
  print(t3[t3$p_adjusted < 0.10, c("region", "surroundings", "outcome", "homes", "weather_only", "also_building_type", "p_adjusted", "p_fdr_adjusted")], row.names = FALSE)
  write.csv(t3, file.path(odir, "night_cooling_models.csv"), row.names = FALSE) }
write.csv(t1, file.path(odir, "night_cooling_by_region.csv"), row.names = FALSE)
write.csv(t2, file.path(odir, "night_cooling_thirds.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
