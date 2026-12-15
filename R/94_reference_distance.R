# 94_reference_distance.R
# Does the distance to the outdoor reference change the infiltration results? Outdoor PM2.5 for each home is its own outdoor
# monitor when one is within 100 m, otherwise the median of the nearest outdoor monitors (up to 5) within 25 km. A distant
# reference measures the home's outdoor air with error, which pulls the indoor-on-outdoor slope down, and could do so differently
# by season or region.
#   1. Homes by distance to the nearest outdoor reference, by area.
#   2. One slope per home and temperature range (as script 89), by distance class: EPA-corrected (all homes), raw and PM0.3 counts
#      (common sample). Median by range and the within-home change from below 10 C to 20 C or more.
#   3. Europe minus United States difference in the change: all homes, homes with their own outdoor monitor only, and adjusted for
#      log distance.
#   4. Same homes, two references: for homes with their own outdoor monitor that also have other outdoor monitors 1-25 km away,
#      every slope is computed twice on the same days, once against the home's own monitor and once against the median of the
#      (up to 5) nearest monitors 1-25 km away, as if the home had no monitor of its own. Whole-record slope, slope by range,
#      change with temperature, and the daily correlation between the two outdoor series, by distance of the stand-in monitors.
# Inputs : as script 89.   Outputs: data/derived/airexchange/reference_distance_{homes,by_class,europe_us,same_homes}.csv
# Needs DBI and duckdb.

suppressPackageStartupMessages(library(DBI))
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

# ---- per-home slopes ----------------------------------------------------------------------------------------------------------------
rngs <- levels(cs$broad); AR <- c("Europe", "United States")
wsl <- function(y, x) { k <- is.finite(x) & is.finite(y); x <- x[k]; y <- y[k]; if (length(x) < MIN_DAYS) return(NA); v <- sum((x - mean(x))^2); if (!is.finite(v) || v <= 0) NA else sum((x - mean(x)) * (y - mean(y))) / v }
slopes <- function(src, ycol, xcol, by_range = TRUE) { f <- if (by_range) list(src$location_id, src$broad) else list(src$location_id)
  o <- do.call(rbind, lapply(split(src, f, drop = TRUE), function(d) data.frame(location_id = d$location_id[1], area = d$area[1], range = if (by_range) as.character(d$broad[1]) else "all days", b = wsl(d[[ycol]], d[[xcol]]), days = nrow(d))))
  o[is.finite(o$b) & o$b >= -0.2 & o$b <= 1.5 & o$area %in% AR, ] }
ci <- function(v) { v <- v[is.finite(v)]; if (length(v) < MIN_HOMES) return(NA); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
wide <- function(z) { w <- merge(z[z$range == rngs[1], c("location_id", "area", "b")], z[z$range == rngs[3], c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); w$dm <- w$b_w - w$b_c; w }
md <- function(v) if (length(v) >= MIN_N) round(median(v), 3) else NA; MIN_N <- 5

# ---- 1. distance to the outdoor reference ---------------------------------------------------------------------------------------
hm <- g("SELECT in_id AS location_id, min(m) AS ref_m, median(m) AS ref_med_m, count(*) AS n_ref FROM refs GROUP BY in_id")
DC <- c("own monitor (within 100 m)", "0.1-2 km", "2-10 km", "10-25 km"); hm$dclass <- cut(hm$ref_m, c(-1, 100, 2000, 10000, 25000.1), DC)
ha <- merge(unique(all81[all81$area %in% AR, c("location_id", "area")]), hm, by = "location_id")
t1 <- do.call(rbind, lapply(split(ha, list(ha$area, ha$dclass), drop = TRUE), function(z) data.frame(area = z$area[1], reference = z$dclass[1], homes = nrow(z), median_distance_km = signif(median(z$ref_med_m) / 1000, 2), median_monitors_used = median(z$n_ref))))
t1 <- t1[order(t1$area, t1$reference), ]; t1$pct_of_area <- round(100 * t1$homes / ave(t1$homes, t1$area, FUN = sum))
cat("\n1. Homes by distance to the nearest outdoor reference (homes in script 81's data):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "reference_distance_homes.csv"), row.names = FALSE)

# ---- 2. temperature dependence by distance class --------------------------------------------------------------------------------
ph <- rbind(cbind(estimator = "EPA-corrected, all homes", slopes(all81, "in_pm", "out_ref")), cbind(estimator = "raw, common sample", slopes(cs, "in_raw", "out_raw")),
            cbind(estimator = "PM0.3 counts, common sample", slopes(cs, "in_n", "out_n")))
ph <- merge(ph, hm[, c("location_id", "ref_m", "dclass")], by = "location_id"); ph$dclass2 <- ifelse(ph$ref_m <= 100, "own monitor (within 100 m)", "other monitors, 0.1-25 km"); say(format(nrow(ph), big.mark = ","), " home-range slopes")
tab <- function(z, lab) { w <- wide(z); data.frame(area = z$area[1], estimator = z$estimator[1], reference = lab, homes_below_10 = sum(z$range == rngs[1]), median_below_10 = md(z$b[z$range == rngs[1]]), median_10_20 = md(z$b[z$range == rngs[2]]),
  median_20_or_more = md(z$b[z$range == rngs[3]]), homes_both = nrow(w), change_below_10_to_20_or_more = ci(w$dm), pct_homes_rising = if (nrow(w) >= MIN_N) round(100 * mean(w$dm > 0)) else NA) }
eo <- unique(ph$estimator)
t2 <- do.call(rbind, c(lapply(split(ph, list(ph$area, ph$estimator, ph$dclass), drop = TRUE), function(z) tab(z, as.character(z$dclass[1]))), lapply(split(ph, list(ph$area, ph$estimator, ph$dclass2), drop = TRUE), function(z) tab(z, z$dclass2[1])),
  lapply(split(ph, list(ph$area, ph$estimator), drop = TRUE), function(z) tab(z, "all"))))
t2 <- unique(t2); t2 <- t2[order(t2$area, match(t2$estimator, eo), match(t2$reference, c("all", DC, "other monitors, 0.1-25 km"))), ]
cat("\n2. One slope per home and temperature range, by distance to the outdoor reference (median across homes; change within homes, 95% interval):\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "reference_distance_by_class.csv"), row.names = FALSE)

# ---- 3. Europe minus United States, by reference ------------------------------------------------------------------------------------
cf <- function(f, w, term = 2) { if (min(table(factor(w$area, AR))) < MIN_HOMES) return(c(NA, NA)); k <- summary(lm(f, w))$coefficients; if (nrow(k) < term) return(c(NA, NA)); c(sprintf("%+.3f (%.3f to %.3f)", k[term, 1], k[term, 1] - 1.96 * k[term, 2], k[term, 1] + 1.96 * k[term, 2]), signif(k[term, 4], 2)) }
t3 <- do.call(rbind, lapply(eo, function(e) { w <- wide(ph[ph$estimator == e, ]); w <- merge(w, hm[, c("location_id", "ref_m")], by = "location_id"); w$eu <- w$area == "Europe"; w$ld <- log10(pmax(w$ref_m, 10)); own <- w[w$ref_m <= 100, ]; oth <- w[w$ref_m > 100, ]
  a <- cf(dm ~ eu, w); b <- cf(dm ~ eu, own); o <- cf(dm ~ eu, oth); c2 <- cf(dm ~ eu + ld, w); d <- cf(dm ~ eu + ld, w, 3)
  data.frame(estimator = e, homes = nrow(w), europe_minus_us_all = a[1], homes_own_monitor = nrow(own), europe_minus_us_own_monitor = b[1], homes_other = nrow(oth), europe_minus_us_other_monitors = o[1],
             europe_minus_us_adjusted_for_log_distance = c2[1], change_per_tenfold_distance = d[1], p_distance = d[2]) }))
cat("\n3. Europe minus United States, difference in the within-home change with temperature, by outdoor reference:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "reference_distance_europe_us.csv"), row.names = FALSE)

# ---- 4. same homes, own monitor against stand-in monitors 1-25 km away --------------------------------------------------------------
q("CREATE TABLE refs2 AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk FROM dist
   WHERE m > 1000 AND m <= 25000 AND in_id IN (SELECT in_id FROM dist WHERE m <= 100)) WHERE rk <= 5")
q("CREATE TABLE oh2 AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_raw) AS out_raw2, median(h.cnt) AS out_n2 FROM refs2 r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
d2 <- g("SELECT i.location_id, CAST(i.date AS VARCHAR) AS date, avg(o.out_raw2) AS out_raw2, avg(o.out_n2) / 100 AS out_n2 FROM hourly i JOIN oh2 o USING (location_id, utc_time)
         WHERE i.location_type = 'Indoor' AND i.pm_raw IS NOT NULL AND o.out_raw2 IS NOT NULL AND o.out_n2 IS NOT NULL GROUP BY i.location_id, i.date HAVING count(*) >= 18")
h2 <- g("SELECT in_id AS location_id, median(m) AS alt_m, count(*) AS n_alt FROM refs2 GROUP BY in_id")
s2 <- merge(merge(x[x$area %in% AR, ], d2, by = c("location_id", "date")), h2, by = "location_id"); s2 <- s2[s2$location_id %in% hm$location_id[hm$ref_m <= 100], ]
s2$alt <- cut(s2$alt_m, c(1000, 5000, 10000, 25000.1), c("stand-in 1-5 km", "stand-in 5-10 km", "stand-in 10-25 km"), include.lowest = TRUE)
say(length(unique(s2$location_id)), " homes with their own outdoor monitor and other monitors 1-25 km away; ", format(nrow(s2), big.mark = ","), " days with both")
if (nrow(s2)) {
  pair <- function(yc, xo, xa, lab) { one <- function(br) { a <- slopes(s2, yc, xo, br); b <- slopes(s2, yc, xa, br); merge(a, b[, c("location_id", "range", "b")], by = c("location_id", "range"), suffixes = c("_own", "_alt")) }
    m <- rbind(one(FALSE), one(TRUE)); m$measure <- lab; m }
  pp <- rbind(pair("in_raw", "out_raw", "out_raw2", "raw PM2.5"), pair("in_n", "out_n", "out_n2", "PM0.3 counts")); pp <- merge(pp, unique(s2[, c("location_id", "alt", "alt_m")]), by = "location_id")
  rr <- do.call(rbind, lapply(split(s2, s2$location_id), function(d) data.frame(location_id = d$location_id[1], r_raw = if (nrow(d) >= MIN_DAYS) suppressWarnings(cor(d$out_raw, d$out_raw2)) else NA,
    ratio_raw = if (nrow(d) >= MIN_DAYS) median(d$out_raw2) / median(d$out_raw) else NA)))
  pp <- merge(pp, rr, by = "location_id")
  lev <- function(z, lab) data.frame(area = z$area[1], measure = z$measure[1], stand_in = lab, range = z$range[1], homes = nrow(z), median_slope_own_monitor = md(z$b_own), median_slope_stand_in = md(z$b_alt),
    stand_in_minus_own = ci(z$b_alt - z$b_own), median_ratio = md(z$b_alt[z$b_own > 0.05] / z$b_own[z$b_own > 0.05]))
  ro <- c("all days", rngs)
  t4 <- do.call(rbind, c(lapply(split(pp, list(pp$area, pp$measure, pp$range), drop = TRUE), lev, lab = "all (1-25 km)"), lapply(split(pp[pp$range == "all days", ], list(pp$area[pp$range == "all days"], pp$measure[pp$range == "all days"], pp$alt[pp$range == "all days"]), drop = TRUE), function(z) lev(z, as.character(z$alt[1])))))
  t4 <- t4[order(t4$area, t4$measure, t4$stand_in != "all (1-25 km)", match(t4$range, ro), t4$stand_in), ]
  cat("\n4a. Same homes and days, slope against the home's own outdoor monitor and against stand-in monitors 1-25 km away:\n"); print(t4, row.names = FALSE)
  r1 <- unique(pp[, c("location_id", "area", "alt", "r_raw", "ratio_raw")]); r1$alt <- as.character(r1$alt)
  r1 <- rbind(r1, transform(r1, alt = "all (1-25 km)"))
  t4b <- do.call(rbind, lapply(split(r1, list(r1$area, r1$alt), drop = TRUE), function(z) data.frame(area = z$area[1], stand_in = z$alt[1], homes = nrow(z), median_daily_correlation_of_the_two_outdoor_series = md(z$r_raw), median_stand_in_over_own_outdoor_level = md(z$ratio_raw))))
  cat("\n4b. Agreement between the home's own outdoor monitor and the stand-in monitors (daily raw PM2.5):\n"); print(t4b[order(t4b$area, t4b$stand_in), ], row.names = FALSE)
  chg <- function(z) { a <- z[z$range == rngs[1], ]; b <- z[z$range == rngs[3], ]; w <- merge(a[, c("location_id", "b_own", "b_alt")], b[, c("location_id", "b_own", "b_alt")], by = "location_id", suffixes = c("_c", "_w"))
    data.frame(area = z$area[1], measure = z$measure[1], homes_both = nrow(w), change_own_monitor = ci(w$b_own_w - w$b_own_c), change_stand_in = ci(w$b_alt_w - w$b_alt_c), difference_stand_in_minus_own = ci((w$b_alt_w - w$b_alt_c) - (w$b_own_w - w$b_own_c))) }
  t4c <- do.call(rbind, lapply(split(pp[pp$range != "all days", ], list(pp$area[pp$range != "all days"], pp$measure[pp$range != "all days"]), drop = TRUE), chg))
  cat("\n4c. Same homes: change in the slope from below 10 C to 20 C or more, with each reference:\n"); print(t4c, row.names = FALSE)
  t4$table <- "4a"; t4c$table <- "4c"; write.csv(merge(t4, t4c, all = TRUE), file.path(odir, "reference_distance_same_homes.csv"), row.names = FALSE)
}
cat("\nFiles in", odir, "\n"); options(op)
