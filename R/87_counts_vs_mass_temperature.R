# 87_counts_vs_mass_temperature.R
# Script 84: in European homes, mass infiltration rises with daily outdoor temperature under every estimator, but
# particle-number infiltration (PM0.3 counts) falls slightly. Script 83: at NIGHT, number infiltration rises from winter
# to summer, as mass does. Which explains the daily disagreement?
#   1. Night-time (00-05 h) versus whole-day slopes by temperature band, for raw mass and counts, in the same common
#      sample as script 84. If counts rise at night but not over the whole day, daytime indoor sources of small particles
#      (cooking, candles) are diluting the daily count slope.
#   2. Outdoor particle size by band: counts per ug/m3 of raw PM2.5 and the PM1/PM2.5 ratio outdoors. Fewer counts per
#      ug/m3 in warm weather means a shift toward larger particles, which mass weights more than number.
#   3. Indoor daytime excess of counts over the same home's night level, by band (an indoor-source indicator).
# Inputs and common sample as script 84. Outputs: data/derived/airexchange/counts_vs_mass_{slopes,size}.csv
# Needs DBI and duckdb. Runs in about 10-20 minutes.

suppressPackageStartupMessages({ library(DBI); library(survival) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); FLOOR <- 1; MIN_DAYS <- 10; MIN_HOMES <- 10; P <- 0.84; K <- 0.21
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- night and whole-day means per home-day -----------------------------------------------------------------------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time),
   h2 AS (SELECT h.*, s.location_type, h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt FROM h JOIN sites s USING (location_id))
   SELECT location_id, location_type, utc_time, CAST(lt AS DATE) AS date, hour(lt) AS hr,
     CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm_raw, CASE WHEN pm1 BETWEEN 0 AND 1000 THEN pm1 END AS pm1,
     CASE WHEN cnt >= 0 AND pm BETWEEN 0 AND 1000 THEN cnt END AS cnt FROM h2", pq)
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_raw) AS out_raw, median(h.cnt) AS out_n, median(h.pm1) AS out_pm1 FROM refs r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
dr <- g("SELECT i.location_id, CAST(i.date AS VARCHAR) AS date,
           avg(i.pm_raw) AS in_raw, avg(o.out_raw) AS out_raw, avg(i.cnt) / 100 AS in_n, avg(o.out_n) / 100 AS out_n, avg(o.out_pm1) AS out_pm1,
           avg(CASE WHEN i.hr BETWEEN 0 AND 5 THEN i.pm_raw END) AS in_raw_night, avg(CASE WHEN i.hr BETWEEN 0 AND 5 THEN o.out_raw END) AS out_raw_night,
           avg(CASE WHEN i.hr BETWEEN 0 AND 5 THEN i.cnt END) / 100 AS in_n_night, avg(CASE WHEN i.hr BETWEEN 0 AND 5 THEN o.out_n END) / 100 AS out_n_night,
           avg(CASE WHEN i.hr BETWEEN 10 AND 21 THEN i.cnt END) / 100 AS in_n_day, count(CASE WHEN i.hr BETWEEN 0 AND 5 THEN 1 END) AS night_hours
         FROM hourly i JOIN oh o USING (location_id, utc_time)
         WHERE i.location_type = 'Indoor' AND i.pm_raw IS NOT NULL AND o.out_raw IS NOT NULL AND i.cnt IS NOT NULL AND o.out_n IS NOT NULL
         GROUP BY i.location_id, i.date HAVING count(*) >= 18")
say(format(nrow(dr), big.mark = ","), " home-days")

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
# (common-sample summary is written by script 84; not rewritten here)

cs$night_ok <- cs$night_hours >= 4

# ---- 1. night versus whole-day slopes ---------------------------------------------------------------------------------------------
slope <- function(z, iv, ov) { z <- z[is.finite(z[[iv]]) & is.finite(z[[ov]]), ]; z <- z[ave(z[[ov]], z$location_id, FUN = length) >= 3, ]; if (length(unique(z$location_id)) < MIN_HOMES) return(c(NA, NA, 0))
  xx <- z[[ov]] - ave(z[[ov]], z$location_id); yy <- z[[iv]] - ave(z[[iv]], z$location_id); b <- sum(xx * yy) / sum(xx^2); e <- yy - b * xx
  c(b, sqrt(sum(tapply(xx * e, z$location_id, sum)^2)) / sum(xx^2), length(unique(z$location_id))) }
vers <- list("raw mass, whole day" = c("in_raw", "out_raw", FALSE), "raw mass, night" = c("in_raw_night", "out_raw_night", TRUE),
             "particle number, whole day" = c("in_n", "out_n", FALSE), "particle number, night" = c("in_n_night", "out_n_night", TRUE))
fmt <- function(s) if (is.na(s[1])) NA else sprintf("%.3f (%.3f to %.3f)", s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2])
t1 <- do.call(rbind, lapply(split(cs, list(cs$area, cs$band), drop = TRUE), function(z) do.call(rbind, lapply(names(vers), function(v) { a <- vers[[v]]; zz <- if (a[3] == "TRUE") z[z$night_ok, ] else z
  s <- slope(zz, a[1], a[2]); data.frame(area = z$area[1], version = v, outdoor_temp_c = z$band[1], mid = z$mid[1], homes = s[3], finf = fmt(s), b = s[1], se = s[2]) }))))
t1 <- t1[order(t1$area, match(t1$version, names(vers)), t1$mid), ]
cat("\n1. Infiltration by daily outdoor temperature, night (00-05 h) and whole day, raw mass and particle number (common sample as script 84):\n")
for (a in unique(t1$area)) { z <- t1[t1$area == a, ]; w <- reshape(z[, c("version", "outdoor_temp_c", "finf")], idvar = "version", timevar = "outdoor_temp_c", direction = "wide"); names(w) <- sub("finf.", "", names(w), fixed = TRUE); cat("\n  ", a, "\n"); print(w, row.names = FALSE) }
tr <- do.call(rbind, lapply(split(t1, list(t1$area, t1$version), drop = TRUE), function(z) { z <- z[is.finite(z$b) & is.finite(z$se) & z$se > 0, ]; if (nrow(z) < 4) return(NULL); f <- summary(lm(b ~ mid, z, weights = 1 / z$se^2))$coefficients
  data.frame(area = z$area[1], version = z$version[1], per_10c = sprintf("%.3f (%.3f to %.3f)", 10 * f[2, 1], 10 * (f[2, 1] - 1.96 * f[2, 2]), 10 * (f[2, 1] + 1.96 * f[2, 2]))) }))
cat("\n   Trend per 10 C:\n"); print(tr[order(tr$area, match(tr$version, names(vers))), ], row.names = FALSE)
write.csv(t1[, !names(t1) %in% c("mid", "b", "se")], file.path(odir, "counts_vs_mass_slopes.csv"), row.names = FALSE)

# ---- 2-3. outdoor particle size and indoor daytime count excess by band -------------------------------------------------------------
md <- function(v) round(median(v, na.rm = TRUE), 2)
t2 <- do.call(rbind, lapply(split(cs, list(cs$area, cs$band), drop = TRUE), function(z) { o <- z[z$out_raw >= 3, ]
  data.frame(area = z$area[1], outdoor_temp_c = z$band[1], days = nrow(z), outdoor_raw_median = md(z$out_raw), outdoor_counts_per_ugm3 = md(100 * o$out_n / o$out_raw), outdoor_pm1_to_pm25 = md(o$out_pm1 / o$out_raw),
             indoor_counts_per_ugm3 = md(100 * z$in_n[z$in_raw >= 3] / z$in_raw[z$in_raw >= 3]), indoor_day_minus_night_count_per_100 = md(z$in_n_day - z$in_n_night)) }))
t2 <- t2[order(t2$area, as.integer(t2$outdoor_temp_c)), ]
cat("\n2-3. Outdoor particle size (counts per ug/m3, PM1/PM2.5; outdoor raw 3 or more) and indoor daytime count excess, by band:\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "counts_vs_mass_size.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
