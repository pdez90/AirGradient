# 109_calibration_group_combinations.R
# Review question: Plantower calibration differs between sensor batches. Script 92 classified each sensor from its count scale
# (PM0.3 counts per ug/m3 of raw PM2.5 at 10-30 ug/m3; 70 or more = less affected, under 70 = more affected) and compared homes by the
# INDOOR sensor's group. Indoor and outdoor sensors sit on different parts of the response curve, so errors need not cancel even when
# both are in the same group. This script adds:
#   A1. The temperature result (change in the per-home slope from days below 10 C to days at 20 C or more, as scripts 89 and 92) in
#       each combination of indoor group and outdoor-reference group (all references less affected, all more affected, mixed).
#   A2. The same with the outdoor reference rebuilt from sensors of ONE group only (raw mass and particle counts), so that homes with
#       mixed references contribute to both outdoor groups and the four combinations are homogeneous.
#   B.  Balance of the groups between regions: share more affected indoors and outdoors, share not classified, install year, and how
#       often the indoor sensor and its outdoor references are in different groups; share more affected by install year.
#   C.  Stability of each sensor's count scale over time: scale by calendar quarter, quarters spent in the other group, abrupt changes
#       between consecutive quarters, trend per year, and the ratio of warm-quarter to cold-quarter scale.
# Inputs: as script 92. Outputs: data/derived/airexchange/calibration_combo_{temperature,homogeneous,balance,by_install_year,stability,jumps}.csv
# No sensor or home identifiers are written. Needs DBI and duckdb. About 10 minutes.

suppressPackageStartupMessages({ library(DBI) })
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
LOWG <- "more affected"; HIGHG <- "less affected"
q("CREATE TABLE sc AS SELECT location_id, median(cnt / pm_raw) AS scale, CASE WHEN median(cnt / pm_raw) < %d THEN '%s' ELSE '%s' END AS grp FROM hourly WHERE pm_raw BETWEEN %d AND %d AND cnt > 0 GROUP BY location_id HAVING count(*) >= %d", CUT, LOWG, HIGHG, SC_LO, SC_HI, MIN_SC_HOURS)
sc <- g("SELECT s.location_id, s.location_type, s.lon, c.scale, c.grp FROM sc c JOIN sites s USING (location_id)"); sc$region <- ifelse(sc$lon < -50, "North America", "Europe")
meta <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE, na.strings = c("NA", ""))[, c("location_id", "model", "first_utc")]; meta$install_year <- substr(meta$first_utc, 1, 4); sc <- merge(sc, meta[, c("location_id", "install_year")], by = "location_id", all.x = TRUE)
# ---- extra queries -------------------------------------------------------------------------------------------------------------------
hg <- g("SELECT r.in_id AS location_id, i.grp AS in_grp, avg(CASE WHEN o.grp = '%s' THEN 1.0 WHEN o.grp = '%s' THEN 0.0 END) AS ref_high, count(o.grp) AS refs_scaled, count(*) AS refs
         FROM refs r LEFT JOIN sc i ON i.location_id = r.in_id LEFT JOIN sc o ON o.location_id = r.out_id GROUP BY 1, 2", HIGHG, LOWG)
q("CREATE TABLE ohg AS SELECT r.in_id AS location_id, c.grp AS out_grp, h.utc_time, median(h.pm_raw) AS out_raw, median(h.cnt) AS out_n
   FROM refs r JOIN sc c ON c.location_id = r.out_id JOIN hourly h ON h.location_id = r.out_id GROUP BY 1, 2, 3")
drg <- g("SELECT i.location_id, o.out_grp, CAST(i.date AS VARCHAR) AS date, avg(i.pm_raw) AS in_raw, avg(o.out_raw) AS out_raw, avg(i.cnt) / 100 AS in_n, avg(o.out_n) / 100 AS out_n
          FROM hourly i JOIN ohg o USING (location_id, utc_time)
          WHERE i.location_type = 'Indoor' AND i.pm_raw IS NOT NULL AND o.out_raw IS NOT NULL AND i.cnt IS NOT NULL AND o.out_n IS NOT NULL
          GROUP BY 1, 2, 3 HAVING count(*) >= 18")
sq <- g("SELECT location_id, year(utc_time) AS yr, quarter(utc_time) AS qtr, median(cnt / pm_raw) AS scale, count(*) AS hours FROM hourly
         WHERE pm_raw BETWEEN %d AND %d AND cnt > 0 GROUP BY 1, 2, 3 HAVING count(*) >= %d", SC_LO, SC_HI, MIN_SC_HOURS)
allsites <- g("SELECT location_id, location_type, lon FROM sites")
say("queries done: ", nrow(hg), " homes with references, ", format(nrow(drg), big.mark = ","), " home-days by outdoor group, ", nrow(sq), " sensor-quarters")

# ---- analysis ------------------------------------------------------------------------------------------------------------------------
NC <- "not classified"; MIX <- "mixed or partly classified"; MIN_CI <- 5; AREAS <- c("Europe", "United States")
hg$in_grp[is.na(hg$in_grp)] <- NC
hg$out_grp <- ifelse(hg$refs_scaled == 0, NC, ifelse(hg$refs_scaled == hg$refs & hg$ref_high == 1, HIGHG, ifelse(hg$refs_scaled == hg$refs & hg$ref_high == 0, LOWG, MIX)))
sl <- function(y, x) if (length(x) < MIN_DAYS || var(x) <= 0) NA else cov(x, y) / var(x)
ci <- function(v) { if (!length(v)) return(NA_character_); if (length(v) < MIN_CI || sd(v) == 0) return(sprintf("%+.3f", mean(v))); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
chg <- function(d, keys) { if (!nrow(d)) return(NULL)                         # d: one slope per home and range; returns one row per group in keys
  do.call(rbind, lapply(split(d, d[keys], drop = TRUE), function(e) { w <- merge(e[e$range == rngs[1], c("location_id", "b")], e[e$range == rngs[3], c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); dm <- w$b_w - w$b_c
    md <- function(r) if (any(e$range == r)) round(median(e$b[e$range == r]), 3) else NA
    cbind(e[1, keys, drop = FALSE], homes_any_range = length(unique(e$location_id)), median_below_10 = md(rngs[1]), median_20_or_more = md(rngs[3]), homes_both = nrow(w), change_below_10_to_20_or_more = ci(dm), pct_homes_rising = if (nrow(w)) round(100 * mean(dm > 0)) else NA, row.names = NULL) })) }
GO <- c(HIGHG, LOWG, MIX, NC); ord <- function(t, extra = NULL) t[do.call(order, c(list(match(t$area, AREAS)), if (!is.null(extra)) list(match(t[[extra]], names(vers))), list(match(t$indoor_sensor, GO), match(t$outdoor_reference, GO)))), ]

# ---- A1. temperature result by combination of indoor and outdoor-reference group ----------------------------------------------------
z <- merge(cs, hg[, c("location_id", "in_grp", "out_grp")], by = "location_id"); z <- z[z$area %in% AREAS, ]
vers <- list("EPA-corrected" = c("in_pm", "out_ref"), "raw mass" = c("in_raw", "out_raw"), "PM0.3 counts" = c("in_n", "out_n"))
slopes <- function(z, vv, extra) do.call(rbind, lapply(names(vv), function(v) do.call(rbind, lapply(split(z, z[c("location_id", "broad", extra)], drop = TRUE), function(d)
  data.frame(version = v, area = d$area[1], location_id = d$location_id[1], indoor_sensor = d$in_grp[1], outdoor_reference = d$out_grp[1], range = as.character(d$broad[1]), b = sl(d[[vv[[v]][1]]], d[[vv[[v]][2]]]), stringsAsFactors = FALSE)))))
ph <- slopes(z, vers, NULL); ph <- ph[is.finite(ph$b) & ph$b >= -0.2 & ph$b <= 1.5, ]
tA1 <- ord(chg(ph, c("area", "version", "indoor_sensor", "outdoor_reference")), "version")
cat("\nA1. Temperature result by the indoor sensor's group and the group of its outdoor references (common sample of script 92; one slope per home and range).\n    Mean change with 95% CI where", MIN_CI, "or more homes have both ranges:\n"); print(tA1, row.names = FALSE)
write.csv(tA1, file.path(odir, "calibration_combo_temperature.csv"), row.names = FALSE)

# ---- A2. outdoor reference rebuilt from one group only -------------------------------------------------------------------------------
xt <- unique(all81[all81$area %in% AREAS, c("location_id", "date", "area", "broad")]); zg <- merge(xt, drg, by = c("location_id", "date")); zg <- merge(zg, hg[, c("location_id", "in_grp")], by = "location_id")
v2 <- vers[c("raw mass", "PM0.3 counts")]; pg <- slopes(zg, v2, "out_grp"); pg <- pg[is.finite(pg$b) & pg$b >= -0.2 & pg$b <= 1.5, ]
pg$location_id <- paste(pg$location_id, pg$outdoor_reference)                  # a home with references in both groups counts once in each outdoor group
tA2 <- ord(chg(pg, c("area", "version", "indoor_sensor", "outdoor_reference")), "version"); names(tA2)[names(tA2) == "outdoor_reference"] <- "outdoor_reference_built_from"
cat("\nA2. The same with the outdoor reference built only from sensors of one group (homes with", MIN_DAYS, "or more days in the range; a home with references in\n    both groups appears under each):\n"); print(tA2, row.names = FALSE)
write.csv(tA2, file.path(odir, "calibration_combo_homogeneous.csv"), row.names = FALSE)

# ---- B. balance of groups between regions --------------------------------------------------------------------------------------------
allsites$region <- ifelse(allsites$lon < -50, "North America", "Europe"); as2 <- merge(allsites, sc[, c("location_id", "grp", "install_year")], by = "location_id", all.x = TRUE)
my <- merge(allsites, meta[, c("location_id", "install_year")], by = "location_id", all.x = TRUE)
hb <- merge(hg, allsites[, c("location_id", "region")], by = "location_id"); cl <- hb[hb$in_grp != NC & hb$out_grp != NC, ]
tB <- do.call(rbind, lapply(c("Europe", "North America"), function(r) { a <- as2[as2$region == r, ]; i <- a[a$location_type == "Indoor", ]; o <- a[a$location_type == "Outdoor", ]; h <- hb[hb$region == r, ]; cc <- cl[cl$region == r, ]
  yr <- function(t) suppressWarnings(median(as.integer(my$install_year[my$region == r & my$location_type == t]), na.rm = TRUE))
  data.frame(region = r, indoor_sensors = nrow(i), pct_indoor_not_classified = pct(is.na(i$grp)), pct_classified_indoor_more_affected = pct(i$grp[!is.na(i$grp)] == LOWG),
             outdoor_sensors = nrow(o), pct_outdoor_not_classified = pct(is.na(o$grp)), pct_classified_outdoor_more_affected = pct(o$grp[!is.na(o$grp)] == LOWG),
             median_install_year_indoor = yr("Indoor"), median_install_year_outdoor = yr("Outdoor"), homes_with_references = nrow(h), homes_indoor_and_outdoor_classified = nrow(cc),
             pct_same_group = pct(cc$in_grp == cc$out_grp), pct_indoor_more_outdoor_less = pct(cc$in_grp == LOWG & cc$out_grp == HIGHG), pct_indoor_less_outdoor_more = pct(cc$in_grp == HIGHG & cc$out_grp == LOWG), pct_outdoor_mixed = pct(cc$out_grp == MIX)) }))
cat("\nB. Calibration groups by region (all sensors in the study area; pairs are homes with outdoor references within the pairing rule):\n"); print(as.data.frame(t(tB)), quote = FALSE)
write.csv(tB, file.path(odir, "calibration_combo_balance.csv"), row.names = FALSE)
s2 <- as2[!is.na(as2$grp) & !is.na(as2$install_year), ]
tB2 <- do.call(rbind, lapply(split(s2, s2[c("region", "location_type", "install_year")], drop = TRUE), function(d) data.frame(region = d$region[1], location_type = d$location_type[1], install_year = d$install_year[1], sensors = nrow(d), pct_more_affected = pct(d$grp == LOWG))))
tB2 <- tB2[tB2$sensors >= 5, ]; tB2 <- tB2[order(tB2$location_type, tB2$install_year, tB2$region), ]
cat("\n   Share more affected by install year and region (cells with 5 or more sensors):\n"); print(tB2, row.names = FALSE); write.csv(tB2, file.path(odir, "calibration_combo_by_install_year.csv"), row.names = FALSE)

# ---- C. stability of each sensor's count scale over time ------------------------------------------------------------------------------
sq <- merge(sq, sc[, c("location_id", "location_type", "region", "grp", "scale")], by = "location_id", suffixes = c("", "_all")); sq$t <- sq$yr + (sq$qtr - 1) / 4; sq$other <- (sq$scale < CUT) != (sq$grp == LOWG)
per <- do.call(rbind, lapply(split(sq, sq$location_id), function(d) { if (nrow(d) < 3) return(NULL); d <- d[order(d$t), ]; r <- exp(abs(diff(log(d$scale)))); adj <- diff(d$t) <= 0.26
  wq <- d$scale[d$qtr %in% 2:3]; cq <- d$scale[d$qtr %in% c(1, 4)]
  data.frame(location_type = d$location_type[1], region = d$region[1], grp = d$grp[1], quarters = nrow(d), any_other = any(d$other), n_other = sum(d$other), maxmin = max(d$scale) / min(d$scale),
             jump = if (any(adj)) max(r[adj]) else NA, jump_t = if (any(adj)) d$t[-1][adj][which.max(r[adj])] else NA, jump_dir = if (any(adj)) sign(diff(log(d$scale))[adj][which.max(r[adj])]) else NA,
             pct_per_year = if (diff(range(d$t)) >= 1) 100 * (exp(coef(lm(log(scale) ~ t, d))[2]) - 1) else NA, warm_cold = if (length(wq) && length(cq)) median(wq) / median(cq) else NA) }))
fC <- function(d) data.frame(location_type = d$location_type[1], region = d$region[1], overall_group = d$grp[1], sensors_with_3_or_more_quarters = nrow(d), median_quarters = median(d$quarters), pct_with_any_quarter_in_other_group = pct(d$any_other),
  pct_with_half_or_more_quarters_in_other_group = pct(d$n_other >= d$quarters / 2), median_max_over_min_scale = round(median(d$maxmin), 2), pct_max_over_min_under_1.2 = pct(d$maxmin < 1.2), pct_change_of_1.5_fold_between_consecutive_quarters = pct(d$jump[!is.na(d$jump)] >= 1.5),
  median_pct_change_per_year = round(median(d$pct_per_year, na.rm = TRUE), 1), p10_pct_change_per_year = round(quantile(d$pct_per_year, 0.1, na.rm = TRUE), 1), p90_pct_change_per_year = round(quantile(d$pct_per_year, 0.9, na.rm = TRUE), 1),
  median_warm_over_cold_quarter_scale = round(median(d$warm_cold, na.rm = TRUE), 2), row.names = NULL)
tC <- do.call(rbind, lapply(split(per, per[c("location_type", "region", "grp")], drop = TRUE), fC)); tC <- tC[order(tC$location_type, tC$region, tC$overall_group), ]
cat("\nC. Stability of each sensor's count scale across calendar quarters (quarters with", MIN_SC_HOURS, "or more hours at", SC_LO, "-", SC_HI, "ug/m3):\n"); print(as.data.frame(t(tC)), quote = FALSE)
write.csv(tC, file.path(odir, "calibration_combo_stability.csv"), row.names = FALSE)
jp <- per[!is.na(per$jump) & per$jump >= 1.5, ]
if (nrow(jp)) { tJ <- as.data.frame(table(location_type = jp$location_type, quarter_of_change = sprintf("%d Q%d", floor(jp$jump_t), round((jp$jump_t %% 1) * 4) + 1), direction = ifelse(jp$jump_dir > 0, "scale rose", "scale fell")), responseName = "sensors"); tJ <- tJ[tJ$sensors > 0, ]
  cat("\n   Sensors whose scale changed 1.5-fold or more between consecutive quarters, by the quarter of the change:\n"); print(tJ, row.names = FALSE); write.csv(tJ, file.path(odir, "calibration_combo_jumps.csv"), row.names = FALSE)
} else cat("\n   No sensor changed 1.5-fold or more between consecutive quarters.\n")
cat("\nReading: A1 and A2 show whether the temperature result holds when indoor and outdoor sensors are both less affected, and whether mismatched pairs behave\ndifferently. B shows whether the groups are unevenly distributed between regions. C shows whether a sensor's group is a stable property of the instrument:\nfew quarters in the other group, a max/min ratio near 1 and no 1.5-fold changes support a manufacturing difference over ageing or aerosol effects.\n")
cat("\nFiles in", odir, "\n"); options(op)
