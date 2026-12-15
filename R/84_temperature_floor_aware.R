# 84_temperature_floor_aware.R
# Script 81 found that sensor-derived infiltration rises with outdoor temperature in Europe (about 0.20 below 15 C, 0.60 at
# 25 C or more) while the building model predicts a fall. It used EPA-corrected daily readings and whichever homes had data
# in each temperature band. This repeats it so that neither the indoor sensor floor (scripts 80, 82, 83) nor a changing mix of
# homes can produce the pattern:
#   - a COMMON SAMPLE: homes with at least MIN_DAYS days in each of the three broad bands (below 10, 10-20, 20 C or more),
#     with EPA-corrected, raw and PM0.3-count readings on the same days; every estimator below uses only these homes and days
#   - estimators, each by 5 C band: EPA-corrected (as script 81, all homes and common sample); raw; raw on days with outdoor raw
#     10 or more; raw in homes under the floor (daily mean under 1) on fewer than 25% of days; PM0.3 counts (number
#     infiltration, no mass floor); censored (Tobit) regression on raw readings with home fixed effects, treating daily
#     means under 1 as left-censored; and raw with the outdoor distribution MATCHED across bands (days with outdoor raw
#     5-40, reweighted so every band has the area's overall mix of outdoor levels)
#   - for each estimator, the trend per 10 C (weighted by the band's precision), next to the model's predicted trend.
# Inputs : data/parquet/*.parquet, ag_sites.csv, smoke_heat/home_day.csv.gz, airexchange/{home_predicted,europe_home_predicted}.csv,
#          sites/site_attributes.csv
# Outputs: data/derived/airexchange/temperature_floor_{bands,trend,sample}.csv
# Needs DBI, duckdb and survival. Runs in about 10-20 minutes.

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
write.csv(ts, file.path(odir, "temperature_floor_sample.csv"), row.names = FALSE)

# ---- estimators ------------------------------------------------------------------------------------------------------------------
slope <- function(z, iv, ov, w = NULL) { if (is.null(w)) w <- rep(1, nrow(z)); ok <- ave(z[[ov]], z$location_id, FUN = length) >= 3; z <- z[ok, ]; w <- w[ok]; if (length(unique(z$location_id)) < MIN_HOMES) return(c(NA, NA, 0, 0))
  mx <- ave(z[[ov]] * w, z$location_id, FUN = sum) / ave(w, z$location_id, FUN = sum); my <- ave(z[[iv]] * w, z$location_id, FUN = sum) / ave(w, z$location_id, FUN = sum)
  xx <- z[[ov]] - mx; yy <- z[[iv]] - my; b <- sum(w * xx * yy) / sum(w * xx^2); e <- yy - b * xx; v <- sum(tapply(w * xx * e, z$location_id, sum)^2)
  c(b, sqrt(v) / sum(w * xx^2), length(unique(z$location_id)), nrow(z)) }
tobit <- function(z) { z <- z[ave(z$out_raw, z$location_id, FUN = length) >= 3, ]; z <- z[ave(as.numeric(!z$cens), z$location_id, FUN = sum) >= 2, ]
  if (length(unique(z$location_id)) < MIN_HOMES) return(c(NA, NA, 0, 0)); z$hid <- factor(z$location_id)
  f <- tryCatch(suppressWarnings(survreg(Surv(pmax(in_raw, FLOOR), !cens, type = "left") ~ out_raw + hid, data = z, dist = "gaussian", robust = TRUE, cluster = z$location_id)), error = function(e) NULL)
  if (is.null(f)) return(c(NA, NA, 0, 0)); c(unname(coef(f)["out_raw"]), sqrt(vcov(f)["out_raw", "out_raw"]), length(unique(z$location_id)), nrow(z)) }
matched <- function(z, pool) { z <- z[z$out_raw >= 5 & z$out_raw < 40, ]; br <- c(5, 10, 15, 20, 30, 40); zb <- cut(z$out_raw, br, right = FALSE); pb <- cut(pool$out_raw[pool$out_raw >= 5 & pool$out_raw < 40], br, right = FALSE)
  tgt <- prop.table(table(pb)); own <- prop.table(table(zb)); w <- as.numeric(tgt[as.character(zb)] / own[as.character(zb)]); w[!is.finite(w)] <- 0; slope(z, "in_raw", "out_raw", w) }
est <- list(
  "EPA-corrected, all homes (as script 81)" = function(z, a) slope(all81[all81$area == a & all81$band == z$band[1], ], "in_pm", "out_ref"),
  "EPA-corrected, common sample" = function(z, a) slope(z, "in_pm", "out_ref"),
  "raw" = function(z, a) slope(z, "in_raw", "out_raw"),
  "raw, outdoor raw 10 or more" = function(z, a) slope(z[z$out_raw >= 10, ], "in_raw", "out_raw"),
  "raw, homes under the floor on fewer than 25% of days" = function(z, a) slope(z[z$fshare < 0.25, ], "in_raw", "out_raw"),
  "raw, outdoor distribution matched across bands" = function(z, a) matched(z, cs[cs$area == a, ]),
  "PM0.3 counts (number infiltration)" = function(z, a) slope(z, "in_n", "out_n"),
  "censored (Tobit), home fixed effects" = function(z, a) tobit(z))
fmt <- function(s) if (is.na(s[1])) NA else sprintf("%.3f (%.3f to %.3f)", s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2])
tb <- do.call(rbind, lapply(split(cs, list(cs$area, cs$band), drop = TRUE), function(z) { a <- z$area[1]; pm <- mean(tapply(z$finf_pred, z$location_id, mean))
  do.call(rbind, lapply(names(est), function(e) { s <- est[[e]](z, a); data.frame(area = a, estimator = e, outdoor_temp_c = z$band[1], mid = z$mid[1], homes = s[3], days = s[4], predicted_finf = round(pm, 3), sensor_derived_finf = fmt(s), b = s[1], se = s[2]) })) }))
tb <- tb[order(tb$area, match(tb$estimator, names(est)), tb$mid), ]; say("estimates done")
cat("\n1. Sensor-derived infiltration by daily outdoor temperature, common sample, by estimator (predicted = building model, same homes and days):\n")
for (a in unique(tb$area)) { z <- tb[tb$area == a, ]; cat("\n  ", a, "\n"); w <- reshape(z[, c("estimator", "outdoor_temp_c", "sensor_derived_finf")], idvar = "estimator", timevar = "outdoor_temp_c", direction = "wide")
  names(w) <- sub("sensor_derived_finf.", "", names(w), fixed = TRUE); pr2 <- unique(z[, c("outdoor_temp_c", "predicted_finf")]); w <- rbind(w, c(estimator = "building model (predicted)", setNames(as.character(pr2$predicted_finf), as.character(pr2$outdoor_temp_c)))[names(w)]); print(w, row.names = FALSE) }
write.csv(tb[, !names(tb) %in% c("mid", "b", "se")], file.path(odir, "temperature_floor_bands.csv"), row.names = FALSE)

tt <- do.call(rbind, lapply(split(tb, list(tb$area, tb$estimator), drop = TRUE), function(z) { z <- z[is.finite(z$b) & is.finite(z$se) & z$se > 0, ]; if (nrow(z) < 4) return(NULL)
  f <- summary(lm(b ~ mid, z, weights = 1 / z$se^2))$coefficients; f2 <- summary(lm(I(b - predicted_finf) ~ mid, z, weights = 1 / z$se^2))$coefficients; f3 <- coef(lm(predicted_finf ~ mid, z))
  data.frame(area = z$area[1], estimator = z$estimator[1], bands = nrow(z), sensor_derived_per_10c = sprintf("%.3f (%.3f to %.3f)", 10 * f[2, 1], 10 * (f[2, 1] - 1.96 * f[2, 2]), 10 * (f[2, 1] + 1.96 * f[2, 2])),
             predicted_per_10c = round(10 * f3[2], 3), model_error_per_10c = sprintf("%.3f (se %.3f)", 10 * f2[2, 1], 10 * f2[2, 2]),
             below_10c = round(weighted.mean(z$b[z$mid < 10], 1 / z$se[z$mid < 10]^2), 3), at_20c_or_more = round(weighted.mean(z$b[z$mid >= 20], 1 / z$se[z$mid >= 20]^2), 3)) }))
tt <- tt[order(tt$area, match(tt$estimator, names(est))), ]
cat("\n2. Trend per 10 C under each estimator (bands weighted by precision; 95% interval):\n"); print(tt, row.names = FALSE); write.csv(tt, file.path(odir, "temperature_floor_trend.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
