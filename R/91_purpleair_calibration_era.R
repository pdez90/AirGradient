# 91_purpleair_calibration_era.R
# AirGradient attributes its low readings to a change in Plantower's factory calibration around 2022-2023. PurpleAir monitors use
# Plantower sensors too, and script 85 found their indoor floor rising from 33% of nights (2019-20) to 55% (2025). This asks
# whether PurpleAir shows the same calibration-era pattern, and uses its older sensors as a check on the US seasonal result.
#   1. Indoor night-time readings under 1 ug/m3 by the year the sensor first appears in the paired data (a stand-in for install
#      year; 2018 is the first year of data, so that cohort includes older sensors) and by calendar year, on all nights and on
#      nights with outdoor raw 5-15 (similar outdoor air). A batch effect shows as newer cohorts at the floor more often in the
#      same calendar year; ageing shows as a rise within a cohort.
#   2. Outdoor PurpleAir against regulatory monitors within REF_KM km (ref/aqs_hourly.csv.gz, the monitors used for AirGradient
#      in script 05, 2023 on): share of hours under 1 by reference concentration, calendar year and cohort.
#   3. Night-time infiltration (raw, one slope per home and season, as scripts 83 and 85): cold-to-warm change within homes, for
#      all homes, homes rarely at the floor, sensors first seen by 2020, and both. Does the US seasonal rise hold where the floor
#      is rare and the sensors predate the calibration change?
#   4. Lists the variables in the PurpleAir archive (PA_DIR), to see whether particle counts are available for a count-scale check.
# PurpleAir raw readings here are CF=1 (A/B mean), AirGradient's are CF=ATM; the two are identical below about 30 ug/m3.
# Inputs : purpleair_same_period/hourly_v2/*.parquet (29, 62), ref/aqs_hourly.csv.gz (05)
# Outputs: data/derived/airexchange/pa_era_{cohort,reference,season}.csv
# Needs DBI and duckdb. Runs in about 10-20 minutes.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); pdir <- file.path(rdir, "purpleair_same_period")
pa_dir <- path.expand(Sys.getenv("PA_DIR", "~/Downloads/PurpleAir_EPA"))
op <- options(width = 230); FLOOR <- 1; CAP <- 1000; LOW <- 0.25; MIN_NIGHTS <- 20; MIN_HOMES <- 10; REF_KM <- 2
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
pct <- function(x) if (length(x)) round(100 * mean(x, na.rm = TRUE), 1) else NA
hv <- file.path(pdir, "hourly_v2", "*.parquet")

# ---- night-time (00-05 h local) means per home-night, and each sensor's first year in the paired data -------------------------------
n <- g("WITH h AS (SELECT in_st AS location_id, h + to_hours(CAST(round(lon / 15) AS INTEGER)) AS lt, in_raw, out_raw FROM read_parquet('%s')
                   WHERE in_raw BETWEEN 0 AND %d AND out_raw BETWEEN 0 AND %d)
        SELECT location_id, CAST(CAST(lt AS DATE) AS VARCHAR) AS date, avg(in_raw) AS in_raw, avg(out_raw) AS out_raw
        FROM h WHERE hour(lt) BETWEEN 0 AND 5 GROUP BY 1, 2 HAVING count(*) >= 4", hv, CAP, CAP)
fi <- g("SELECT in_st AS location_id, year(min(h)) AS first_year FROM read_parquet('%s') GROUP BY 1", hv)
n <- merge(n, fi, by = "location_id"); n$yr <- as.integer(substr(n$date, 1, 4)); mo <- as.integer(substr(n$date, 6, 7)); n$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(mo %in% 5:9, "warm", NA))
n$under <- n$in_raw < FLOOR; n$fshare <- ave(as.numeric(n$under), n$location_id); n$age <- n$yr - n$first_year
say(format(nrow(n), big.mark = ","), " PurpleAir home-nights in ", length(unique(n$location_id)), " homes")

# ---- 1. floor by cohort and calendar year ---------------------------------------------------------------------------------------------
t1 <- do.call(rbind, lapply(split(n, list(n$first_year, n$yr), drop = TRUE), function(z) { m <- z[z$out_raw >= 5 & z$out_raw < 15, ]
  data.frame(first_year = z$first_year[1], year = z$yr[1], homes = length(unique(z$location_id)), nights = nrow(z), pct_nights_under_1 = pct(z$under), nights_outdoor_5_15 = nrow(m), pct_under_1_at_outdoor_5_15 = pct(m$under),
             indoor_median_at_outdoor_5_15 = if (nrow(m)) round(median(m$in_raw), 2) else NA) }))
t1 <- t1[order(t1$first_year, t1$year), ]; write.csv(t1, file.path(odir, "pa_era_cohort.csv"), row.names = FALSE)
wd <- function(v) { w <- reshape(t1[t1$homes >= MIN_HOMES, c("first_year", "year", v)], idvar = "first_year", timevar = "year", direction = "wide"); names(w) <- sub(paste0(v, "."), "", names(w), fixed = TRUE); w[, c("first_year", sort(setdiff(names(w), "first_year")))] }
cat("\n1. Share of nights with raw indoor PM2.5 under 1, by year the sensor first appears (rows) and calendar year (columns); cells with", MIN_HOMES, "or more homes:\n"); print(wd("pct_nights_under_1"), row.names = FALSE)
cat("\n   The same on nights with outdoor raw 5-15 ug/m3:\n"); print(wd("pct_under_1_at_outdoor_5_15"), row.names = FALSE)
cat("\n   Median raw indoor reading on those nights:\n"); print(wd("indoor_median_at_outdoor_5_15"), row.names = FALSE)
m <- n[n$out_raw >= 5 & n$out_raw < 15, ]; m$cohort <- factor(m$first_year); m$cal <- factor(m$yr)
f <- tryCatch(glm(under ~ cohort + cal + log(out_raw), family = binomial, data = m), error = function(e) NULL)
if (!is.null(f)) { k <- coef(f); k <- k[grepl("^cohort|^cal", names(k))]; cat("\n   Odds of a night under 1 at outdoor 5-15, cohort and calendar year together (relative to the first of each; sizes only, errors not clustered):\n")
  print(data.frame(term = sub("^cal", "calendar year ", sub("^cohort", "first seen ", names(k))), odds_ratio = round(exp(k), 2)), row.names = FALSE) }
a <- do.call(rbind, lapply(split(m, m$age), function(z) data.frame(years_since_first_seen = z$age[1], homes = length(unique(z$location_id)), pct_under_1_at_outdoor_5_15 = pct(z$under))))
cat("\n   By years since the sensor first appeared (all cohorts pooled):\n"); print(a, row.names = FALSE)

# ---- 2. outdoor PurpleAir against regulatory monitors -----------------------------------------------------------------------------------
af <- file.path(rdir, "ref", "aqs_hourly.csv.gz"); t2 <- NULL
if (file.exists(af)) {
  q("CREATE TABLE aq AS SELECT site_id, CAST(utc_time AS TIMESTAMP) AS h, avg(value) AS ref, any_value(CAST(latitude AS DOUBLE)) AS lat, any_value(CAST(longitude AS DOUBLE)) AS lon
     FROM read_csv('%s', nullstr = 'NA', quote = '\"', sample_size = -1) WHERE parameter_code = 88101 AND value IS NOT NULL GROUP BY 1, 2", af)
  q("CREATE TABLE ost AS SELECT out_st, median(lon) AS lon, median(lat) AS lat, year(min(h)) AS first_year FROM read_parquet('%s') WHERE out_raw IS NOT NULL GROUP BY 1", hv)
  q("CREATE TABLE am AS SELECT site_id, any_value(lat) AS lat, any_value(lon) AS lon FROM aq GROUP BY 1")
  q("CREATE TABLE pm AS SELECT out_st, first_year, site_id, km FROM (SELECT o.out_st, o.first_year, a.site_id,
       2 * 6371 * asin(sqrt(pow(sin(radians(a.lat - o.lat) / 2), 2) + cos(radians(o.lat)) * cos(radians(a.lat)) * pow(sin(radians(a.lon - o.lon) / 2), 2))) AS km,
       row_number() OVER (PARTITION BY o.out_st ORDER BY abs(a.lat - o.lat) + abs(a.lon - o.lon)) AS rk
     FROM ost o JOIN am a ON abs(a.lat - o.lat) < 0.05 AND abs(a.lon - o.lon) < 0.05) WHERE rk = 1 AND km <= %f", REF_KM)
  r <- g("WITH o AS (SELECT out_st, h, avg(out_raw) AS raw FROM read_parquet('%s') WHERE out_raw BETWEEN 0 AND %d AND out_st IN (SELECT out_st FROM pm) GROUP BY 1, 2)
          SELECT o.out_st, p.first_year, year(o.h) AS yr, o.raw, a.ref FROM o JOIN pm p USING (out_st) JOIN aq a ON a.site_id = p.site_id AND a.h = o.h WHERE a.ref BETWEEN 0 AND 500", hv, CAP)
  say(format(nrow(r), big.mark = ","), " paired hours from ", length(unique(r$out_st)), " outdoor PurpleAir sensors within ", REF_KM, " km of a regulatory monitor")
  if (length(unique(r$out_st)) >= 5) {
    r$bin <- cut(r$ref, c(0, 1, 2, 3, 5, 7.5, 10, 15, Inf), c("under 1", "1-2", "2-3", "3-5", "5-7.5", "7.5-10", "10-15", "15 or more"), right = FALSE)
    t2a <- do.call(rbind, lapply(split(r, r$bin, drop = TRUE), function(z) data.frame(grouping = "reference concentration", level = as.character(z$bin[1]), sensors = length(unique(z$out_st)), hours = nrow(z), pct_exactly_0 = pct(z$raw == 0), pct_under_1 = pct(z$raw < FLOOR), sensor_median = round(median(z$raw), 2))))
    cat("\n2. Outdoor PurpleAir (raw) by regulatory PM2.5 at the nearest monitor:\n"); print(t2a[, -1], row.names = FALSE); cat("   (AirGradient, script 83: under 1 on 33% of hours at reference 3-5 and 13% at 5-7.5)\n")
    rr <- r[r$ref >= 3 & r$ref < 10, ]; byf <- function(v, lab) do.call(rbind, lapply(split(rr, rr[[v]], drop = TRUE), function(z) data.frame(grouping = lab, level = as.character(z[[v]][1]), sensors = length(unique(z$out_st)), hours = nrow(z), pct_exactly_0 = pct(z$raw == 0), pct_under_1 = pct(z$raw < FLOOR), sensor_median = round(median(z$raw), 2))))
    t2b <- rbind(byf("yr", "calendar year, reference 3-10"), byf("first_year", "sensor first seen, reference 3-10")); cat("\n   At reference 3-10 ug/m3, by calendar year and by the year the sensor first appears:\n"); print(t2b, row.names = FALSE)
    t2 <- rbind(t2a, t2b); write.csv(t2, file.path(odir, "pa_era_reference.csv"), row.names = FALSE)
  } else cat("\n2. Fewer than 5 outdoor PurpleAir sensors lie within", REF_KM, "km of a monitor in ref/aqs_hourly.csv.gz; skipped.\n")
} else cat("\n2. ref/aqs_hourly.csv.gz not found; skipped.\n")

# ---- 3. cold-to-warm change in night-time infiltration, by floor group and cohort ------------------------------------------------------
s <- n[!is.na(n$season), ]; sl <- function(z) if (nrow(z) < MIN_NIGHTS || sd(z$out_raw) < 1) NA else cov(z$in_raw, z$out_raw) / var(z$out_raw)
ps <- do.call(rbind, lapply(split(s, list(s$location_id, s$season), drop = TRUE), function(z) data.frame(location_id = z$location_id[1], season = z$season[1], b = sl(z), first_year = z$first_year[1], fshare = z$fshare[1])))
ps <- ps[is.finite(ps$b) & ps$b >= -0.2 & ps$b <= 1.5, ]
ci <- function(v) { if (length(v) < MIN_HOMES) return(NA); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
grp <- list("all homes" = rep(TRUE, nrow(ps)), "under the floor on fewer than 25% of nights" = ps$fshare < LOW, "under the floor on 25% of nights or more" = ps$fshare >= LOW,
            "sensor first seen 2018-2020" = ps$first_year <= 2020, "sensor first seen 2021-2022" = ps$first_year %in% 2021:2022, "sensor first seen 2023 or later" = ps$first_year >= 2023,
            "first seen 2018-2020 and rarely at the floor" = ps$first_year <= 2020 & ps$fshare < LOW, "first seen 2023 or later and rarely at the floor" = ps$first_year >= 2023 & ps$fshare < LOW)
t3 <- do.call(rbind, lapply(names(grp), function(k) { z <- ps[grp[[k]], ]; w <- merge(z[z$season == "cold", c("location_id", "b")], z[z$season == "warm", c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); dm <- w$b_w - w$b_c
  data.frame(homes_group = k, homes_cold = sum(z$season == "cold"), cold_median = round(median(z$b[z$season == "cold"]), 3), homes_warm = sum(z$season == "warm"), warm_median = round(median(z$b[z$season == "warm"]), 3),
             homes_both = nrow(w), change_cold_to_warm = ci(dm), pct_homes_rising = if (nrow(w)) round(100 * mean(dm > 0)) else NA) }))
cat("\n3. PurpleAir night-time infiltration (raw, one slope per home and season) and its cold-to-warm change within homes:\n"); print(t3, row.names = FALSE)
cat("   (AirGradient North America, script 82-83: raw 0.07 cold and 0.14 warm; homes rarely at the floor 0.28-0.31 cold)\n"); write.csv(t3, file.path(odir, "pa_era_season.csv"), row.names = FALSE)

# ---- 4. what the PurpleAir archive holds ---------------------------------------------------------------------------------------------
fl <- if (dir.exists(pa_dir)) list.files(pa_dir, pattern = "_purpleair_conus_(indoor|outdoor)_.*\\.txt$") else character(0)
if (length(fl)) { v <- sub("\\.txt$", "", sub("^[0-9]{4}_[0-9]{2}_purpleair_conus_", "", fl)); tv <- as.data.frame(table(variable = v), responseName = "monthly_files")
  cat("\n4. Variables in the PurpleAir archive (", pa_dir, "):\n", sep = ""); print(tv, row.names = FALSE) } else cat("\n4. PurpleAir archive not found at", pa_dir, "(set PA_DIR); variable list skipped.\n")
cat("\nFiles in", odir, "\n"); options(op)
