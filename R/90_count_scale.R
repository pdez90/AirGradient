# 90_count_scale.R
# AirGradient's batch corrections turn the PM0.3 count into mass with a factor that differs several-fold between Plantower
# batches (KB "PM sensor batch correction factors"). Counts from two sensors are then not on one scale, and a home's
# number-infiltration slope (indoor counts on outdoor counts; scripts 83, 84, 88, 89) is multiplied by the ratio of its indoor
# and outdoor sensors' scales. Batches are not recorded, so each sensor's scale is measured from its own data:
#   scale = median of (PM0.3 count / raw PM2.5) over hours with raw PM2.5 of SC_LO to SC_HI ug/m3, where the mass reading is
#   above the range affected by the calibration change (sensors with MIN_SC_HOURS or more such hours).
#   1. How much the scale varies between sensors, and by indoor/outdoor, region, install year and model.
#   2. Each home's indoor scale divided by the scale of its outdoor reference sensors, by region and indoor install year.
#      A ratio that differs between Europe and the United States would bias the regional contrast in number infiltration.
#   3. Number infiltration with every sensor's counts divided by its own scale first (floor-free and on a common scale),
#      next to unscaled counts and raw mass in the same homes: one slope per home and temperature range (as script 89),
#      within-home change from below 10 C to 20 C or more, and Europe minus United States.
#   Caveat: the scale also reflects the aerosol each sensor sees (indoor and outdoor particles differ in size), so part of a
#   home's ratio is real, not batch. Part 3 is a sensitivity analysis, not a correction to adopt.
# Inputs : as script 84.   Outputs: data/derived/airexchange/count_scale_{sensors,homes,slopes}.csv
# Needs DBI, duckdb and survival.

suppressPackageStartupMessages({ library(DBI); library(survival) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); FLOOR <- 1; MIN_DAYS <- 10; MIN_HOMES <- 10; P <- 0.84; K <- 0.21
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- daily raw and count readings, indoor and outdoor reference (as script 82, all hours of the local day) --------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time)
   SELECT h.location_id, s.location_type, h.utc_time, CAST(h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS DATE) AS date,
     CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm_raw, CASE WHEN cnt >= 0 AND pm BETWEEN 0 AND 1000 THEN cnt END AS cnt
   FROM h JOIN sites s USING (location_id)", pq)
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_raw) AS out_raw, median(h.cnt) AS out_n FROM refs r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
dr <- g("SELECT i.location_id, CAST(i.date AS VARCHAR) AS date, avg(i.pm_raw) AS in_raw, avg(o.out_raw) AS out_raw, avg(i.cnt) / 100 AS in_n, avg(o.out_n) / 100 AS out_n
         FROM hourly i JOIN oh o USING (location_id, utc_time)
         WHERE i.location_type = 'Indoor' AND i.pm_raw IS NOT NULL AND o.out_raw IS NOT NULL AND i.cnt IS NOT NULL AND o.out_n IS NOT NULL
         GROUP BY i.location_id, i.date HAVING count(*) >= 18")
say(format(nrow(dr), big.mark = ","), " home-days with raw and count readings")

# ---- merge with the daily EPA-corrected data, temperature and the model inputs (as script 81) -----------------------------------
x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "in_pm", "out_ref")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref) & is.finite(x$in_mean), ]; x$date <- as.character(x$date)
x$mo <- as.integer(substr(x$date, 6, 7)); x$sea <- ifelse(x$mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(x$mo %in% 5:9, "warm", NA)); x <- x[!is.na(x$sea), ]
na <- read.csv(file.path(rdir, "airexchange", "home_predicted.csv"), stringsAsFactors = FALSE); eu <- read.csv(file.path(rdir, "airexchange", "europe_home_predicted.csv"), stringsAsFactors = FALSE)
k <- c("location_id", "season", "adt", "stack_share", "aer_pred"); pr <- rbind(na[, k], eu[, k]); pr$sea <- ifelse(grepl("^cold", pr$season), "cold", "warm")
x <- merge(x, pr[, c("location_id", "sea", "adt", "stack_share", "aer_pred")], by = c("location_id", "sea"))
aer <- x$aer_pred * sqrt(x$stack_share * abs(x$in_mean - x$out_temp) / x$adt + 1 - x$stack_share); x$finf_pred <- P * aer / (aer + K)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% "Canada", "Canada", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA))); x <- x[!is.na(x$area), ]
x$band <- cut(x$out_temp, c(-Inf, 0, 5, 10, 15, 20, 25, Inf), c("below 0", "0-5", "5-10", "10-15", "15-20", "20-25", "25 or more"), right = FALSE); x$mid <- c(-3, 2.5, 7.5, 12.5, 17.5, 22.5, 28)[as.integer(x$band)]
x$broad <- cut(x$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE)
all81 <- x                                                                     # as script 81: all homes, EPA-corrected
x <- merge(x, dr, by = c("location_id", "date"))
cnt <- table(x$location_id, x$broad); keep <- rownames(cnt)[apply(cnt >= MIN_DAYS, 1, all)]; cs <- x[x$location_id %in% keep, ]
cs$cens <- cs$in_raw < FLOOR; cs$fshare <- ave(as.numeric(cs$cens), cs$location_id)
ts <- do.call(rbind, lapply(split(cs, cs$area), function(z) data.frame(area = z$area[1], homes = length(unique(z$location_id)), days = nrow(z), pct_days_indoor_raw_under_1 = round(100 * mean(z$cens)),
  pct_homes_under_floor_on_fewer_than_25pct_of_days = round(100 * mean(tapply(z$fshare, z$location_id, `[`, 1) < 0.25)))))
cat("\nCommon sample: homes with", MIN_DAYS, "or more days below 10 C, at 10-20 C and at 20 C or more, with EPA-corrected, raw and count readings on the same days:\n"); print(ts, row.names = FALSE)
cat("   (homes in script 81's data for the same areas:", paste(names(table(unique(all81[, c("location_id", "area")])$area)), table(unique(all81[, c("location_id", "area")])$area), collapse = ", "), ")\n")

# ---- each sensor's count scale -----------------------------------------------------------------------------------------------------
SC_LO <- 10; SC_HI <- 30; MIN_SC_HOURS <- 30; rngs <- levels(cs$broad)
q("CREATE TABLE sc AS SELECT location_id, median(cnt / pm_raw) AS scale, count(*) AS n FROM hourly WHERE pm_raw BETWEEN %d AND %d AND cnt > 0 GROUP BY location_id HAVING count(*) >= %d", SC_LO, SC_HI, MIN_SC_HOURS)
sc <- g("SELECT s.location_id, s.location_type, s.lon, c.scale, c.n FROM sc c JOIN sites s USING (location_id)")
meta <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE, na.strings = c("NA", ""))[, c("location_id", "model", "first_utc")]; meta$install_year <- substr(meta$first_utc, 1, 4)
sc <- merge(sc, meta[, c("location_id", "model", "install_year")], by = "location_id", all.x = TRUE); sc$region <- ifelse(sc$lon < -50, "North America", "Europe")
say(nrow(sc), " sensors with a count scale (", sum(sc$location_type == "Indoor"), " indoor, ", sum(sc$location_type == "Outdoor"), " outdoor)")
sm <- function(z, by, lab) do.call(rbind, lapply(split(z, z[by], drop = TRUE), function(d) if (nrow(d) < 5) NULL else data.frame(grouping = lab, d[1, by, drop = FALSE], sensors = nrow(d),
  counts_per_ugm3_p10 = round(quantile(d$scale, 0.1), 1), median = round(median(d$scale), 1), p90 = round(quantile(d$scale, 0.9), 1), p90_over_p10 = round(quantile(d$scale, 0.9) / quantile(d$scale, 0.1), 2), row.names = NULL)))
show <- function(t, title) { cat("\n", title, "\n", sep = ""); print(t[, names(t) != "grouping"], row.names = FALSE) }
t1a <- sm(sc, c("location_type", "region"), "type and region"); show(t1a, sprintf("1. Count scale (PM0.3 counts per ug/m3 of raw PM2.5 at %d-%d ug/m3), by sensor:", SC_LO, SC_HI))
t1b <- sm(sc[!is.na(sc$install_year), ], c("location_type", "install_year"), "install year"); show(t1b, "   By install year:")
t1c <- sm(sc[!is.na(sc$model), ], c("location_type", "model"), "model"); show(t1c, "   By model (5 or more sensors):")
al <- function(t) { for (k in c("location_type", "region", "install_year", "model")) if (!k %in% names(t)) t[[k]] <- NA; t[, c("grouping", "location_type", "region", "install_year", "model", "sensors", "counts_per_ugm3_p10", "median", "p90", "p90_over_p10")] }
write.csv(rbind(al(t1a), al(t1b), al(t1c)), file.path(odir, "count_scale_sensors.csv"), row.names = FALSE)

# ---- 2. each home's indoor scale over its outdoor reference scale ----------------------------------------------------------------------
hr <- g("SELECT r.in_id AS location_id, i.scale AS in_scale, median(o.scale) AS out_scale, count(*) AS ref_sensors FROM refs r JOIN sc i ON i.location_id = r.in_id JOIN sc o ON o.location_id = r.out_id GROUP BY r.in_id, i.scale")
hr$ratio <- hr$in_scale / hr$out_scale; ha <- unique(all81[, c("location_id", "area")]); hr <- merge(hr, ha, by = "location_id"); hr <- merge(hr, meta[, c("location_id", "install_year")], by = "location_id", all.x = TRUE)
hr <- hr[hr$area %in% c("Europe", "United States"), ]; hr$common <- hr$location_id %in% cs$location_id
rs <- function(d, lab) if (nrow(d) < 5) NULL else data.frame(group = lab, homes = nrow(d), ratio_p10 = round(quantile(d$ratio, 0.1), 2), ratio_p25 = round(quantile(d$ratio, 0.25), 2), ratio_median = round(median(d$ratio), 2),
  ratio_p75 = round(quantile(d$ratio, 0.75), 2), ratio_p90 = round(quantile(d$ratio, 0.9), 2), pct_homes_ratio_outside_0.67_to_1.5 = round(100 * mean(d$ratio < 2 / 3 | d$ratio > 1.5)), row.names = NULL)
t2 <- do.call(rbind, c(lapply(split(hr, hr$area), function(d) rs(d, paste(d$area[1], "- all homes"))), lapply(split(hr[hr$common, ], hr$area[hr$common]), function(d) rs(d, paste(d$area[1], "- common sample"))),
  lapply(split(hr[!is.na(hr$install_year), ], list(hr$area[!is.na(hr$install_year)], hr$install_year[!is.na(hr$install_year)]), drop = TRUE), function(d) rs(d, paste(d$area[1], "- indoor sensor installed", d$install_year[1])))))
cat("\n2. Indoor count scale divided by the outdoor reference's count scale, per home (1 = same scale):\n"); print(t2, row.names = FALSE)
wt <- tryCatch(wilcox.test(log(ratio) ~ area, hr)$p.value, error = function(e) NA); wc <- tryCatch(wilcox.test(log(ratio) ~ area, hr[hr$common, ])$p.value, error = function(e) NA)
cat(sprintf("   Europe versus United States, rank test on the ratio: all homes p = %.2g; common sample p = %.2g\n", wt, wc)); write.csv(t2, file.path(odir, "count_scale_homes.csv"), row.names = FALSE)

# ---- 3. number infiltration with each sensor's counts divided by its own scale ---------------------------------------------------------
q("CREATE TABLE oh2 AS SELECT r.in_id AS location_id, h.utc_time, median(h.cnt / s.scale) AS out_cm FROM refs r JOIN hourly h ON h.location_id = r.out_id JOIN sc s ON s.location_id = h.location_id
   WHERE h.cnt IS NOT NULL AND h.pm_raw IS NOT NULL GROUP BY r.in_id, h.utc_time")
d2 <- g("SELECT i.location_id, CAST(i.date AS VARCHAR) AS date, avg(i.cnt / s.scale) AS in_cm, avg(o.out_cm) AS out_cm FROM hourly i JOIN sc s USING (location_id) JOIN oh2 o USING (location_id, utc_time)
         WHERE i.location_type = 'Indoor' AND i.pm_raw IS NOT NULL AND i.cnt IS NOT NULL GROUP BY i.location_id, i.date HAVING count(*) >= 18")
z <- merge(cs, d2, by = c("location_id", "date")); say(format(nrow(z), big.mark = ","), " common-sample home-days with scaled counts, in ", length(unique(z$location_id)), " of ", length(unique(cs$location_id)), " homes")
sl <- function(y, x) if (length(x) < MIN_DAYS || var(x) <= 0) NA else cov(x, y) / var(x)
vers <- list("raw mass" = c("in_raw", "out_raw"), "PM0.3 counts, unscaled" = c("in_n", "out_n"), "PM0.3 counts, each sensor divided by its own scale" = c("in_cm", "out_cm"))
ph <- do.call(rbind, lapply(names(vers), function(v) do.call(rbind, lapply(split(z, list(z$location_id, z$broad), drop = TRUE), function(d)
  data.frame(version = v, area = d$area[1], location_id = d$location_id[1], range = as.character(d$broad[1]), b = sl(d[[vers[[v]][1]]], d[[vers[[v]][2]]]))))))
ph <- ph[is.finite(ph$b) & ph$b >= -0.2 & ph$b <= 1.5 & ph$area %in% c("Europe", "United States"), ]
ci <- function(v) { if (length(v) < MIN_HOMES) return(NA); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
wide <- function(d) { w <- merge(d[d$range == rngs[1], c("location_id", "area", "b")], d[d$range == rngs[3], c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); w$dm <- w$b_w - w$b_c; w }
t3 <- do.call(rbind, lapply(split(ph, list(ph$area, ph$version), drop = TRUE), function(d) { w <- wide(d); md <- function(r) round(median(d$b[d$range == r]), 3)
  data.frame(area = d$area[1], version = d$version[1], median_below_10 = md(rngs[1]), median_10_20 = md(rngs[2]), median_20_or_more = md(rngs[3]), homes_both = nrow(w), change_below_10_to_20_or_more = ci(w$dm), pct_homes_rising = if (nrow(w)) round(100 * mean(w$dm > 0)) else NA) }))
t3 <- t3[order(t3$area, match(t3$version, names(vers))), ]
cat("\n3. One slope per home and temperature range, homes with a count scale for the indoor sensor and its outdoor reference:\n"); print(t3, row.names = FALSE)
t3b <- do.call(rbind, lapply(names(vers), function(v) { w <- wide(ph[ph$version == v, ]); if (min(table(factor(w$area, c("Europe", "United States")))) < MIN_HOMES) return(NULL)
  k <- summary(lm(dm ~ I(area == "Europe"), w))$coefficients[2, ]; k2 <- summary(lm(b_w ~ I(area == "Europe"), w))$coefficients[2, ]; f <- function(k) sprintf("%+.3f (%.3f to %.3f)", k[1], k[1] - 1.96 * k[2], k[1] + 1.96 * k[2])
  data.frame(version = v, europe_minus_us_change = f(k), europe_minus_us_level_at_20_or_more = f(k2)) }))
cat("\n   Europe minus United States:\n"); print(t3b, row.names = FALSE)
t3$europe_minus_us_change <- t3b$europe_minus_us_change[match(t3$version, t3b$version)]; write.csv(t3, file.path(odir, "count_scale_slopes.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
