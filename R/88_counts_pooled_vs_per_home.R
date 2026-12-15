# 88_counts_pooled_vs_per_home.R
# Script 83 found night-time particle-number infiltration RISING from the cold to the warm season in Europe (0.27 to 0.49), using one slope
# per home and season. Scripts 84 and 87 found it FALLING with daily outdoor temperature, using one pooled within-home slope per
# temperature band. A pooled slope weights each day by its squared outdoor deviation, so a few days with very high outdoor counts can
# carry it. This script puts both methods on script 84's common sample (homes with 10+ days below 10 C, at 10-20 C and at 20 C or more).
#   1. One slope per home and temperature range (as script 83: kept if between -0.2 and 1.5): median by range, and the within-home
#      change from below 10 C to 20 C or more. Raw mass and PM0.3 counts, night and whole day.
#   2. Pooled within-home slope per range (as script 87), on all days and without each home's days above its own 95th and 90th percentile
#      of the outdoor reading.
#   3. How concentrated the pooled slope is: share of the outdoor sum of squares carried by the top 1% of days and by the top 5 homes.
# Reads: data/parquet, data/derived/ag_sites.csv, smoke_heat/home_day.csv.gz, airexchange/{home_predicted,europe_home_predicted}.csv,
#        sites/site_attributes.csv.  Writes: airexchange/counts_pooled_vs_per_home_{per_home,pooled,leverage}.csv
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
cs$night_ok <- cs$night_hours >= 4
vers <- list("raw mass, whole day" = c("in_raw", "out_raw", FALSE), "raw mass, night" = c("in_raw_night", "out_raw_night", TRUE),
             "particle number, whole day" = c("in_n", "out_n", FALSE), "particle number, night" = c("in_n_night", "out_n_night", TRUE))
pick <- function(z, a) { zz <- if (a[3] == "TRUE") z[z$night_ok, ] else z; zz$iv <- zz[[a[1]]]; zz$ov <- zz[[a[2]]]; zz[is.finite(zz$iv) & is.finite(zz$ov), ] }
ci <- function(v) { if (length(v) < 10) return(NA); tt <- t.test(v); sprintf("%.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
rngs <- levels(cs$broad)

# ---- 1. one slope per home and temperature range (as script 83) ---------------------------------------------------------------------
ph <- do.call(rbind, lapply(names(vers), function(v) { z <- pick(cs, vers[[v]])
  do.call(rbind, lapply(split(z, list(z$location_id, z$broad), drop = TRUE), function(d) if (nrow(d) < MIN_DAYS || var(d$ov) <= 0) NULL else
    data.frame(version = v, area = d$area[1], location_id = d$location_id[1], range = as.character(d$broad[1]), b = cov(d$iv, d$ov) / var(d$ov)))) }))
ph <- ph[is.finite(ph$b) & ph$b >= -0.2 & ph$b <= 1.5, ]
t1 <- do.call(rbind, lapply(split(ph, list(ph$area, ph$version), drop = TRUE), function(z) { w <- merge(z[z$range == rngs[1], c("location_id", "b")], z[z$range == rngs[3], c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); dm <- w$b_w - w$b_c
  data.frame(area = z$area[1], version = z$version[1], median_below_10 = round(median(z$b[z$range == rngs[1]]), 3), median_10_20 = round(median(z$b[z$range == rngs[2]]), 3), median_20_or_more = round(median(z$b[z$range == rngs[3]]), 3),
             homes_both = nrow(w), change_below_10_to_20_or_more = ci(dm), pct_homes_rising = round(100 * mean(dm > 0))) }))
t1 <- t1[order(t1$area, match(t1$version, names(vers))), ]
cat("\n1. One slope per home and temperature range (median across homes; change within homes):\n"); print(t1, row.names = FALSE)
write.csv(t1, file.path(odir, "counts_pooled_vs_per_home_per_home.csv"), row.names = FALSE)

# ---- 2. pooled within-home slope per range, with and without each home's highest outdoor days -----------------------------------------
pool <- function(z) { z <- z[ave(z$ov, z$location_id, FUN = length) >= 3, ]; if (length(unique(z$location_id)) < MIN_HOMES) return(NA)
  xx <- z$ov - ave(z$ov, z$location_id); yy <- z$iv - ave(z$iv, z$location_id); b <- sum(xx * yy) / sum(xx^2); e <- yy - b * xx
  se <- sqrt(sum(tapply(xx * e, z$location_id, sum)^2)) / sum(xx^2); sprintf("%.3f (%.3f to %.3f)", b, b - 1.96 * se, b + 1.96 * se) }
t2 <- do.call(rbind, lapply(names(vers), function(v) { z <- pick(cs, vers[[v]]); z$p95 <- ave(z$ov, z$location_id, FUN = function(u) quantile(u, 0.95)); z$p90 <- ave(z$ov, z$location_id, FUN = function(u) quantile(u, 0.90))
  do.call(rbind, lapply(split(z, list(z$area, z$broad), drop = TRUE), function(d) data.frame(area = d$area[1], version = v, range = as.character(d$broad[1]), days = nrow(d),
    all_days = pool(d), without_days_above_home_p95 = pool(d[d$ov <= d$p95, ]), without_days_above_home_p90 = pool(d[d$ov <= d$p90, ])))) }))
t2 <- t2[order(t2$area, match(t2$version, names(vers)), match(t2$range, rngs)), ]
cat("\n2. Pooled within-home slope per range (as script 87), on all days and without each home's highest outdoor days:\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "counts_pooled_vs_per_home_pooled.csv"), row.names = FALSE)

# ---- 3. how concentrated the pooled slope is ---------------------------------------------------------------------------------------
t3 <- do.call(rbind, lapply(names(vers), function(v) { z <- pick(cs, vers[[v]])
  do.call(rbind, lapply(split(z, list(z$area, z$broad), drop = TRUE), function(d) { xx <- (d$ov - ave(d$ov, d$location_id))^2; hs <- sort(tapply(xx, d$location_id, sum), decreasing = TRUE)
    data.frame(area = d$area[1], version = v, range = as.character(d$broad[1]), homes = length(hs), pct_of_outdoor_sum_of_squares_from_top_1pct_days = round(100 * sum(sort(xx, decreasing = TRUE)[seq_len(ceiling(length(xx) / 100))]) / sum(xx)),
               pct_from_top_5_homes = round(100 * sum(hs[1:min(5, length(hs))]) / sum(hs)), outdoor_p50 = round(median(d$ov), 2), outdoor_p99 = round(quantile(d$ov, 0.99), 2)) })) }))
t3 <- t3[order(t3$area, match(t3$version, names(vers)), match(t3$range, rngs)), ]; rownames(t3) <- NULL
cat("\n3. Concentration of the pooled slope (outdoor units: ug/m3 for mass, counts per 100 for number):\n"); print(t3, row.names = FALSE)
write.csv(t3, file.path(odir, "counts_pooled_vs_per_home_leverage.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
