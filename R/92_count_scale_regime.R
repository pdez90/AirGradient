# 92_count_scale_regime.R
# Script 90 found that sensors fall into two groups by count scale (PM0.3 counts per ug/m3 of raw PM2.5 at 10-30 ug/m3): about 120
# (sensors installed in 2023 and most indoor sensors installed in 2026) and about 40 (most 2025 installs). AirGradient's batch
# factors imply the same two groups. If the low-scale group is the one affected by Plantower's calibration change, the count
# scale identifies affected sensors without batch records. This tests that and uses it:
#   0. The distribution of the scale, and the split at CUT counts per ug/m3.
#   1. Outdoor sensors next to regulatory monitors (as script 83): share of hours under 1 by reference concentration, for each
#      group, and by group and calendar year at reference 3-10.
#   2. Indoor sensors: share of hours under 1 when the outdoor reference reads 5-15 (raw), by group, region and install year.
#   3. Temperature result (one slope per home and range, as script 89) by the indoor sensor's group, and in homes where the indoor
#      sensor and every outdoor reference sensor are in the high-scale group.
#   4. Cold-to-warm change in night-time infiltration (as script 83) by the indoor sensor's group.
# Inputs : as script 84, plus ref/paired_ag_aqs_hourly.csv.gz.   Outputs: data/derived/airexchange/scale_regime_{reference,indoor,temperature,season}.csv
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

# ---- 0. each sensor's count scale and group ---------------------------------------------------------------------------------------
SC_LO <- 10; SC_HI <- 30; MIN_SC_HOURS <- 30; CUT <- 70; MIN_NIGHTS <- 20; rngs <- levels(cs$broad); pct <- function(x) if (length(x)) round(100 * mean(x, na.rm = TRUE), 1) else NA
LOWG <- "low count scale (under 70)"; HIGHG <- "high count scale (70 or more)"
q("CREATE TABLE sc AS SELECT location_id, median(cnt / pm_raw) AS scale, CASE WHEN median(cnt / pm_raw) < %d THEN '%s' ELSE '%s' END AS grp FROM hourly WHERE pm_raw BETWEEN %d AND %d AND cnt > 0 GROUP BY location_id HAVING count(*) >= %d", CUT, LOWG, HIGHG, SC_LO, SC_HI, MIN_SC_HOURS)
sc <- g("SELECT s.location_id, s.location_type, s.lon, c.scale, c.grp FROM sc c JOIN sites s USING (location_id)"); sc$region <- ifelse(sc$lon < -50, "North America", "Europe")
meta <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE, na.strings = c("NA", ""))[, c("location_id", "model", "first_utc")]; meta$install_year <- substr(meta$first_utc, 1, 4); sc <- merge(sc, meta[, c("location_id", "install_year")], by = "location_id", all.x = TRUE)
h0 <- as.data.frame(table(location_type = sc$location_type, counts_per_ugm3 = cut(sc$scale, c(0, 30, 50, 70, 90, 110, 130, 150, Inf), right = FALSE)), responseName = "sensors"); h0 <- reshape(h0, idvar = "counts_per_ugm3", timevar = "location_type", direction = "wide")
cat("\n0. Sensors by count scale:\n"); print(h0, row.names = FALSE); cat("   Split at", CUT, ":", paste(names(table(sc$grp)), table(sc$grp), collapse = "; "), "\n")
cat("   Share of sensors in the low-scale group by install year:\n"); print(do.call(rbind, lapply(split(sc[!is.na(sc$install_year), ], list(sc$location_type[!is.na(sc$install_year)], sc$install_year[!is.na(sc$install_year)]), drop = TRUE), function(d)
  data.frame(location_type = d$location_type[1], install_year = d$install_year[1], sensors = nrow(d), pct_low_scale = pct(d$grp == LOWG)))), row.names = FALSE)

# ---- 1. outdoor sensors against regulatory monitors, by group -----------------------------------------------------------------------
pf <- file.path(rdir, "ref", "paired_ag_aqs_hourly.csv.gz")
if (file.exists(pf)) {
  pr <- g("SELECT p.location_id, year(p.utc_time) AS yr, p.pm25_raw AS raw, p.ref_pm25 AS ref, c.grp, c.scale FROM read_csv('%s', quote = '\"', sample_size = -1) p JOIN sc c USING (location_id)
           WHERE p.pm25_raw BETWEEN 0 AND 1000 AND p.ref_pm25 BETWEEN 0 AND 500 AND NOT coalesce(TRY_CAST(p.dup_conflict AS BOOLEAN), false)", pf)
  say(format(nrow(pr), big.mark = ","), " outdoor sensor-hours next to a regulatory monitor, ", length(unique(pr$location_id)), " sensors with a count scale")
  pr$bin <- cut(pr$ref, c(0, 1, 2, 3, 5, 7.5, 10, 15, Inf), c("under 1", "1-2", "2-3", "3-5", "5-7.5", "7.5-10", "10-15", "15 or more"), right = FALSE)
  f1 <- function(z, lab, lev) data.frame(grouping = lab, level = lev, group = z$grp[1], sensors = length(unique(z$location_id)), hours = nrow(z), pct_exactly_0 = pct(z$raw == 0), pct_under_1 = pct(z$raw < FLOOR), sensor_median = round(median(z$raw), 2), sensor_over_reference = round(median(z$raw / z$ref), 2))
  t1 <- do.call(rbind, lapply(split(pr, list(pr$grp, pr$bin), drop = TRUE), function(z) f1(z, "reference concentration", as.character(z$bin[1])))); t1 <- t1[order(t1$group, match(t1$level, levels(pr$bin))), ]
  rr <- pr[pr$ref >= 3 & pr$ref < 10, ]; t1b <- do.call(rbind, lapply(split(rr, list(rr$grp, rr$yr), drop = TRUE), function(z) f1(z, "calendar year, reference 3-10", as.character(z$yr[1])))); t1b <- t1b[order(t1b$group, t1b$level), ]
  t1c <- do.call(rbind, lapply(split(rr, rr$grp, drop = TRUE), function(z) f1(z, "all years, reference 3-10", "all")))
  cat("\n1. Outdoor sensors against regulatory monitors, by count-scale group:\n"); print(rbind(t1c, t1, t1b)[, -1], row.names = FALSE)
  ps <- do.call(rbind, lapply(split(rr, rr$location_id), function(z) data.frame(location_id = z$location_id[1], scale = z$scale[1], under = mean(z$raw < FLOOR), n = nrow(z)))); ps <- ps[ps$n >= 200, ]
  if (nrow(ps) >= 8) cat(sprintf("   Across %d sensors with 200 or more hours at reference 3-10: rank correlation of count scale with share under 1 = %.2f\n", nrow(ps), cor(ps$scale, ps$under, method = "spearman")))
  write.csv(rbind(t1c, t1, t1b), file.path(odir, "scale_regime_reference.csv"), row.names = FALSE)
} else cat("\n1. ref/paired_ag_aqs_hourly.csv.gz not found; skipped.\n")

# ---- 2. indoor floor by group ------------------------------------------------------------------------------------------------------
ind <- g("SELECT i.location_id, c.grp, avg(CASE WHEN i.pm_raw < 1 THEN 1.0 ELSE 0.0 END) AS under_all, count(*) AS hours,
            avg(CASE WHEN o.out_raw >= 5 AND o.out_raw < 15 THEN CASE WHEN i.pm_raw < 1 THEN 1.0 ELSE 0.0 END END) AS under_515, count(CASE WHEN o.out_raw >= 5 AND o.out_raw < 15 THEN 1 END) AS hours_515
          FROM hourly i JOIN sc c USING (location_id) JOIN oh o USING (location_id, utc_time) WHERE i.location_type = 'Indoor' AND i.pm_raw IS NOT NULL AND o.out_raw IS NOT NULL GROUP BY 1, 2 HAVING count(*) >= 500")
ind <- merge(ind, sc[, c("location_id", "region", "install_year")], by = "location_id")
f2 <- function(d, lab) if (nrow(d) < 5) NULL else data.frame(group = lab, sensors = nrow(d), pct_hours_under_1_median = round(100 * median(d$under_all), 1), pct_under_1_at_outdoor_5_15_median = round(100 * median(d$under_515[d$hours_515 >= 100], na.rm = TRUE), 1),
  pct_sensors_under_1_over_half_the_time = pct(d$under_all > 0.5), row.names = NULL)
t2 <- do.call(rbind, c(lapply(split(ind, list(ind$region, ind$grp), drop = TRUE), function(d) f2(d, paste(d$region[1], "-", d$grp[1]))),
  lapply(split(ind[!is.na(ind$install_year), ], list(ind$grp[!is.na(ind$install_year)], ind$install_year[!is.na(ind$install_year)]), drop = TRUE), function(d) f2(d, paste("installed", d$install_year[1], "-", d$grp[1])))))
cat("\n2. Indoor sensors: share of hours with raw PM2.5 under 1, by count-scale group (median across sensors):\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "scale_regime_indoor.csv"), row.names = FALSE)

# ---- 3. temperature result by the indoor sensor's group -----------------------------------------------------------------------------
hg <- g("SELECT r.in_id AS location_id, i.grp AS in_grp, avg(CASE WHEN o.grp = '%s' THEN 1.0 ELSE 0.0 END) AS ref_high, count(o.grp) AS refs_scaled, count(*) AS refs
         FROM refs r JOIN sc i ON i.location_id = r.in_id LEFT JOIN sc o ON o.location_id = r.out_id GROUP BY 1, 2", HIGHG)
hg$all_high <- hg$in_grp == HIGHG & hg$refs_scaled == hg$refs & hg$ref_high == 1
z <- merge(cs, hg[, c("location_id", "in_grp", "all_high")], by = "location_id"); z <- z[z$area %in% c("Europe", "United States"), ]
sl <- function(y, x) if (length(x) < MIN_DAYS || var(x) <= 0) NA else cov(x, y) / var(x)
vers <- list("EPA-corrected" = c("in_pm", "out_ref"), "raw mass" = c("in_raw", "out_raw"), "PM0.3 counts" = c("in_n", "out_n"))
ph <- do.call(rbind, lapply(names(vers), function(v) do.call(rbind, lapply(split(z, list(z$location_id, z$broad), drop = TRUE), function(d)
  data.frame(version = v, area = d$area[1], location_id = d$location_id[1], in_grp = d$in_grp[1], all_high = d$all_high[1], floor_share = d$fshare[1], range = as.character(d$broad[1]), b = sl(d[[vers[[v]][1]]], d[[vers[[v]][2]]]))))))
ph <- ph[is.finite(ph$b) & ph$b >= -0.2 & ph$b <= 1.5, ]
ci <- function(v) { if (length(v) < MIN_HOMES) return(NA); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
f3 <- function(d, lab) { w <- merge(d[d$range == rngs[1], c("location_id", "b")], d[d$range == rngs[3], c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); dm <- w$b_w - w$b_c; md <- function(r) if (any(d$range == r)) round(median(d$b[d$range == r]), 3) else NA
  data.frame(area = d$area[1], version = d$version[1], homes_group = lab, median_share_of_days_under_1 = round(median(tapply(d$floor_share, d$location_id, `[`, 1)), 2), median_below_10 = md(rngs[1]), median_10_20 = md(rngs[2]), median_20_or_more = md(rngs[3]),
             homes_both = nrow(w), change_below_10_to_20_or_more = ci(dm), pct_homes_rising = if (nrow(w)) round(100 * mean(dm > 0)) else NA) }
t3 <- do.call(rbind, lapply(split(ph, list(ph$area, ph$version), drop = TRUE), function(d) rbind(f3(d[d$in_grp == HIGHG, ], "indoor sensor high scale"), f3(d[d$in_grp == LOWG, ], "indoor sensor low scale"), f3(d[d$all_high, ], "indoor and all outdoor reference sensors high scale"))))
t3 <- t3[!is.na(t3$area), ]; t3 <- t3[order(t3$area, match(t3$version, names(vers))), ]
cat("\n3. Temperature result (one slope per home and range) by the indoor sensor's count-scale group, common sample:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "scale_regime_temperature.csv"), row.names = FALSE)

# ---- 4. cold-to-warm change at night by the indoor sensor's group ---------------------------------------------------------------------
n <- g("SELECT i.location_id, CAST(CAST(i.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS DATE) AS VARCHAR) AS date, avg(i.pm_raw) AS in_raw, avg(o.out_raw) AS out_raw, avg(i.cnt) / 100 AS in_n, avg(o.out_n) / 100 AS out_n
        FROM hourly i JOIN sites s USING (location_id) JOIN oh o USING (location_id, utc_time)
        WHERE i.location_type = 'Indoor' AND hour(i.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER))) BETWEEN 0 AND 5 AND i.pm_raw IS NOT NULL AND o.out_raw IS NOT NULL AND i.cnt IS NOT NULL AND o.out_n IS NOT NULL
        GROUP BY 1, 2 HAVING count(*) >= 4")
mo <- as.integer(substr(n$date, 6, 7)); n$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(mo %in% 5:9, "warm", NA)); n <- n[!is.na(n$season), ]; n <- merge(n, hg[, c("location_id", "in_grp", "all_high")], by = "location_id"); n <- merge(n, sc[, c("location_id", "region")], by = "location_id")
n$fshare <- ave(as.numeric(n$in_raw < FLOOR), n$location_id); sn <- function(y, x) if (length(x) < MIN_NIGHTS || sd(x) < 1) NA else cov(x, y) / var(x)
v4 <- list("raw mass" = c("in_raw", "out_raw"), "PM0.3 counts" = c("in_n", "out_n"))
p4 <- do.call(rbind, lapply(names(v4), function(v) do.call(rbind, lapply(split(n, list(n$location_id, n$season), drop = TRUE), function(d)
  data.frame(version = v, region = d$region[1], location_id = d$location_id[1], in_grp = d$in_grp[1], all_high = d$all_high[1], fshare = d$fshare[1], season = d$season[1], b = sn(d[[v4[[v]][1]]], d[[v4[[v]][2]]]))))))
p4 <- p4[is.finite(p4$b) & p4$b >= -0.2 & p4$b <= 1.5, ]
f4 <- function(d, lab) { w <- merge(d[d$season == "cold", c("location_id", "b")], d[d$season == "warm", c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); dm <- w$b_w - w$b_c
  data.frame(region = d$region[1], version = d$version[1], homes_group = lab, median_share_of_nights_under_1 = round(median(tapply(d$fshare, d$location_id, `[`, 1)), 2), homes_cold = sum(d$season == "cold"), cold_median = round(median(d$b[d$season == "cold"]), 3),
             homes_warm = sum(d$season == "warm"), warm_median = round(median(d$b[d$season == "warm"]), 3), homes_both = nrow(w), change_cold_to_warm = ci(dm), pct_homes_rising = if (nrow(w)) round(100 * mean(dm > 0)) else NA) }
t4 <- do.call(rbind, lapply(split(p4, list(p4$region, p4$version), drop = TRUE), function(d) rbind(f4(d[d$in_grp == HIGHG, ], "indoor sensor high scale"), f4(d[d$in_grp == LOWG, ], "indoor sensor low scale"), f4(d[d$all_high, ], "indoor and all outdoor reference sensors high scale"))))
t4 <- t4[!is.na(t4$region), ]; t4 <- t4[order(t4$region, match(t4$version, names(v4))), ]
cat("\n4. Night-time infiltration by season (one slope per home and season) by the indoor sensor's count-scale group:\n"); print(t4, row.names = FALSE); write.csv(t4, file.path(odir, "scale_regime_season.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
