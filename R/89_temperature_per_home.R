# 89_temperature_per_home.R
# Script 84 compared eight estimators of how infiltration changes with daily outdoor temperature, each as ONE POOLED within-home
# slope per temperature band. Script 88 showed that a pooled slope can be carried by a few days and homes (for PM0.3 counts at
# 20 C or more in Europe, 1% of days carried 73% of it). This repeats script 84's estimators HOME BY HOME, so every home has equal
# weight: one slope per home and temperature range (below 10, 10-20, 20 C or more), kept if between -0.2 and 1.5 (as scripts
# 83 and 88), then the median by range and the within-home change from below 10 C to 20 C or more.
#   Same common sample as script 84 (homes with MIN_DAYS or more days in each range, all readings on the same days).
#   Estimators: EPA-corrected (all homes with data in both ranges, and common sample); raw; raw on days with outdoor raw 10 or more;
#   raw in homes under the floor on fewer than 25% of days; raw with outdoor levels matched across ranges (days with outdoor raw
#   5-40, reweighted within each home-range to the area's overall mix); PM0.3 counts; censored (Tobit) regression per home and
#   range (needs MIN_UNCENS or more uncensored days). The building model's predicted change is for the same homes.
#   Also: Europe minus United States difference in the change, per estimator.
# Inputs : as script 84.   Outputs: data/derived/airexchange/temperature_per_home_{change,slopes}.csv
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

# ---- one slope per home and temperature range ---------------------------------------------------------------------------------------
MIN_UNCENS <- 5; rngs <- levels(cs$broad)
wsl <- function(y, x, w = rep(1, length(x))) { if (length(x) < MIN_DAYS || sum(w > 0) < MIN_DAYS) return(NA); mx <- sum(w * x) / sum(w); my <- sum(w * y) / sum(w); v <- sum(w * (x - mx)^2); if (!is.finite(v) || v <= 0) NA else sum(w * (x - mx) * (y - my)) / v }
tob1 <- function(d) { if (nrow(d) < MIN_DAYS || sum(!d$cens) < MIN_UNCENS) return(NA); if (!any(d$cens)) return(wsl(d$in_raw, d$out_raw))
  f <- tryCatch(suppressWarnings(survreg(Surv(pmax(in_raw, FLOOR), !cens, type = "left") ~ out_raw, data = d, dist = "gaussian")), error = function(e) NULL); if (is.null(f)) NA else unname(coef(f)["out_raw"]) }
br <- c(5, 10, 15, 20, 30, 40)
mat1 <- function(d, tgt) { d <- d[d$out_raw >= 5 & d$out_raw < 40, ]; if (nrow(d) < MIN_DAYS) return(NA); zb <- cut(d$out_raw, br, right = FALSE); own <- prop.table(table(zb)); w <- as.numeric(tgt[as.character(zb)] / own[as.character(zb)]); w[!is.finite(w)] <- 0; wsl(d$in_raw, d$out_raw, w) }
est <- list(
  "EPA-corrected, all homes" = function(d, tgt) wsl(d$in_pm, d$out_ref),
  "EPA-corrected, common sample" = function(d, tgt) wsl(d$in_pm, d$out_ref),
  "raw" = function(d, tgt) wsl(d$in_raw, d$out_raw),
  "raw, outdoor raw 10 or more" = function(d, tgt) { d <- d[d$out_raw >= 10, ]; wsl(d$in_raw, d$out_raw) },
  "raw, homes under the floor on fewer than 25% of days" = function(d, tgt) if (d$fshare[1] < 0.25) wsl(d$in_raw, d$out_raw) else NA,
  "raw, outdoor levels matched across ranges" = function(d, tgt) mat1(d, tgt),
  "PM0.3 counts (number infiltration)" = function(d, tgt) wsl(d$in_n, d$out_n),
  "censored (Tobit), per home" = function(d, tgt) tob1(d))
tgts <- lapply(split(cs, cs$area), function(z) prop.table(table(cut(z$out_raw[z$out_raw >= 5 & z$out_raw < 40], br, right = FALSE))))
ph <- do.call(rbind, lapply(names(est), function(e) { src <- if (e == "EPA-corrected, all homes") all81 else cs
  do.call(rbind, lapply(split(src, list(src$location_id, src$broad), drop = TRUE), function(d) data.frame(estimator = e, area = d$area[1], location_id = d$location_id[1], range = as.character(d$broad[1]),
    b = est[[e]](d, tgts[[d$area[1]]]), pred = mean(d$finf_pred), days = nrow(d)))) }))
ph <- ph[is.finite(ph$b) & ph$b >= -0.2 & ph$b <= 1.5 & ph$area %in% c("Europe", "United States"), ]; say(format(nrow(ph), big.mark = ","), " home-range slopes")
write.csv(ph, file.path(odir, "temperature_per_home_slopes.csv"), row.names = FALSE)

ci <- function(v) { if (length(v) < MIN_HOMES) return(NA); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
wide <- function(z) { w <- merge(z[z$range == rngs[1], c("location_id", "area", "b", "pred")], z[z$range == rngs[3], c("location_id", "b", "pred")], by = "location_id", suffixes = c("_c", "_w")); w$dm <- w$b_w - w$b_c; w$dp <- w$pred_w - w$pred_c; w }
t1 <- do.call(rbind, lapply(split(ph, list(ph$area, ph$estimator), drop = TRUE), function(z) { w <- wide(z); md <- function(r) round(median(z$b[z$range == r]), 3)
  data.frame(area = z$area[1], estimator = z$estimator[1], homes_below_10 = sum(z$range == rngs[1]), median_below_10 = md(rngs[1]), median_10_20 = md(rngs[2]), median_20_or_more = md(rngs[3]), homes_both = nrow(w),
             change_below_10_to_20_or_more = ci(w$dm), pct_homes_rising = if (nrow(w)) round(100 * mean(w$dm > 0)) else NA, model_predicted_change = if (nrow(w)) round(mean(w$dp), 3) else NA, model_error_change = ci(w$dm - w$dp)) }))
t1 <- t1[order(t1$area, match(t1$estimator, names(est))), ]
cat("\n1. One slope per home and temperature range, by estimator (median across homes; change within homes, 95% interval):\n"); print(t1, row.names = FALSE)
t2 <- do.call(rbind, lapply(names(est), function(e) { w <- wide(ph[ph$estimator == e, ]); if (min(table(factor(w$area, c("Europe", "United States")))) < MIN_HOMES) return(NULL)
  k <- summary(lm(dm ~ I(area == "Europe"), w))$coefficients[2, ]; data.frame(estimator = e, europe_minus_us_change = sprintf("%+.3f (%.3f to %.3f)", k[1], k[1] - 1.96 * k[2], k[1] + 1.96 * k[2]), p = signif(k[4], 2)) }))
cat("\n2. Europe minus United States, difference in the within-home change:\n"); print(t2, row.names = FALSE)
t1$europe_minus_us_change <- t2$europe_minus_us_change[match(t1$estimator, t2$estimator)]; write.csv(t1, file.path(odir, "temperature_per_home_change.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
