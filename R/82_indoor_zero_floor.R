# 82_indoor_zero_floor.R
# Script 80 showed that indoor sensors in North American homes read zero (raw) on most nights: the median raw night-time
# indoor reading is 0 in the cold season and 0.2 in the warm season, against 1.8 and 1.4 in Europe. A sensor that cannot
# read below about 1 ug/m3 flattens the slope of indoor on outdoor PM2.5, so low infiltration in North America, the low
# implied penetration, and part of the regional difference could come from this floor. Four checks, raw readings,
# night-time (00-05 h) means per night, by home and season:
#   1. how often indoor readings sit at the floor, by region and season
#   2. slopes only on nights when outdoor air is polluted enough for indoor readings to clear the floor
#      (outdoor raw 10 or more, and 20 or more)
#   3. slopes by how often the home's indoor sensor is at the floor (homes grouped by share of nights under 1)
#   4. a censored (Tobit) regression per home and season that treats readings under 1 as "somewhere below 1"
#   For each: infiltration in each season, the cold-to-warm change, and Europe minus North America.
# Inputs : data/parquet/*.parquet, ag_sites.csv
# Outputs: data/derived/airexchange/zero_floor_{shares,slopes,difference}.csv
# Needs DBI, duckdb and survival (survival comes with R).

suppressPackageStartupMessages({ library(DBI); library(survival) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); FLOOR <- 1; MIN_NIGHTS <- 20
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon,
     CASE WHEN lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50 THEN 'North America' ELSE 'Europe' END AS region
   FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time),
   h2 AS (SELECT h.location_id, s.location_type, h.utc_time, h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
            CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm FROM h JOIN sites s USING (location_id))
   SELECT location_id, location_type, utc_time, CAST(lt AS DATE) AS date, hour(lt) AS hr, pm AS pm_raw FROM h2", pq)
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_raw) AS out_raw FROM refs r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
n <- g("SELECT i.location_id, s.region, i.date, CASE WHEN month(i.date) IN (11, 12, 1, 2, 3) THEN 'cold' WHEN month(i.date) BETWEEN 5 AND 9 THEN 'warm' END AS season,
          avg(i.pm_raw) AS in_raw, avg(o.out_raw) AS out_raw, avg(CASE WHEN i.pm_raw < %g THEN 1.0 ELSE 0.0 END) AS hours_under
        FROM hourly i JOIN oh o USING (location_id, utc_time) JOIN sites s USING (location_id)
        WHERE i.location_type = 'Indoor' AND i.hr BETWEEN 0 AND 5 AND i.pm_raw IS NOT NULL AND o.out_raw IS NOT NULL GROUP BY i.location_id, s.region, i.date HAVING count(*) >= 4", FLOOR)
n <- n[!is.na(n$season), ]; cat(format(nrow(n), big.mark = ","), "home-nights in", length(unique(n$location_id)), "homes\n")
n$under <- n$in_raw < FLOOR; n$zshare <- ave(as.numeric(n$under), n$location_id)

# ---- 1. how often indoor readings sit at the floor ---------------------------------------------------------------------------
t1 <- do.call(rbind, lapply(split(n, list(n$region, n$season)), function(z) data.frame(region = z$region[1], season = z$season[1], homes = length(unique(z$location_id)), nights = nrow(z), outdoor_raw_median = round(median(z$out_raw), 1),
  indoor_raw_median = round(median(z$in_raw), 1), pct_nights_indoor_exactly_0 = round(100 * mean(z$in_raw == 0)), pct_nights_indoor_under_1 = round(100 * mean(z$under)), pct_homes_over_half_nights_under_1 = round(100 * mean(tapply(z$under, z$location_id, mean) > 0.5)),
  pct_nights_under_1_when_outdoor_10_or_more = round(100 * mean(z$under[z$out_raw >= 10])), row.names = NULL)))
cat("\n1. Raw night-time indoor readings at the floor (under", FLOOR, "ug/m3):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "zero_floor_shares.csv"), row.names = FALSE)

# ---- per-home slopes under each approach ---------------------------------------------------------------------------------------
ols <- function(z) if (nrow(z) < MIN_NIGHTS || sd(z$out_raw) < 1) NA else cov(z$in_raw, z$out_raw) / var(z$out_raw)
tob <- function(z) { if (nrow(z) < MIN_NIGHTS || sd(z$out_raw) < 1 || sum(!z$under) < 10) return(NA); if (!any(z$under)) return(ols(z))
  f <- tryCatch(suppressWarnings(survreg(Surv(pmax(in_raw, FLOOR), !under, type = "left") ~ out_raw, data = z, dist = "gaussian")), error = function(e) NULL); if (is.null(f)) NA else unname(coef(f)[2]) }
per <- function(z, fun) { r <- do.call(rbind, lapply(split(z, list(z$location_id, z$season), drop = TRUE), function(gp) data.frame(location_id = gp$location_id[1], region = gp$region[1], season = gp$season[1], b = fun(gp), zshare = gp$zshare[1])))
  if (is.null(r) || !nrow(r)) return(list(r = data.frame(location_id = integer(0), region = character(0), season = character(0), b = numeric(0)), w = data.frame(region = character(0), dm = numeric(0))))
  r <- r[is.finite(r$b) & r$b >= -0.2 & r$b <= 1.5, ]; w <- merge(r[r$season == "cold", ], r[r$season == "warm", c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w"), all = TRUE); w$dm <- w$b_w - w$b_c; list(r = r, w = w[is.finite(w$dm), ]) }
summ <- function(p, label) { s <- do.call(rbind, lapply(c("North America", "Europe"), function(rg) { r <- p$r[p$r$region == rg, ]; w <- p$w[p$w$region %in% rg, ]; mdn <- function(v) if (length(v) >= 5) round(median(v), 3) else NA
    if (nrow(w) < 10) return(data.frame(approach = label, region = rg, homes_cold = sum(r$season == "cold"), cold_median = mdn(r$b[r$season == "cold"]), homes_warm = sum(r$season == "warm"), warm_median = mdn(r$b[r$season == "warm"]), homes_both = nrow(w), change = NA, pct_rising = NA))
    tt <- t.test(w$dm); data.frame(approach = label, region = rg, homes_cold = sum(r$season == "cold"), cold_median = round(median(r$b[r$season == "cold"]), 3), homes_warm = sum(r$season == "warm"), warm_median = round(median(r$b[r$season == "warm"]), 3),
               homes_both = nrow(w), change = sprintf("%.3f (%.3f to %.3f)", mean(w$dm), tt$conf.int[1], tt$conf.int[2]), pct_rising = round(100 * mean(w$dm > 0))) }))
  w <- p$w[!is.na(p$w$region), ]; w$eur <- w$region == "Europe"; lv <- function(se) { r <- p$r[p$r$season == se, ]; r$eur <- r$region == "Europe"; if (length(unique(r$eur)) < 2 || min(table(r$eur)) < 10) return(NA); k <- summary(lm(b ~ eur, r))$coefficients["eurTRUE", ]; sprintf("%.3f (%.3f to %.3f)", k[1], k[1] - 1.96 * k[2], k[1] + 1.96 * k[2]) }
  d <- if (length(unique(w$eur)) == 2 && min(table(w$eur)) >= 10) { k <- summary(lm(dm ~ eur, w))$coefficients["eurTRUE", ]; sprintf("%.3f (%.3f to %.3f), p=%.2g", k[1], k[1] - 1.96 * k[2], k[1] + 1.96 * k[2], k[4]) } else NA
  list(s = s, d = data.frame(approach = label, europe_minus_na_cold_level = lv("cold"), europe_minus_na_warm_level = lv("warm"), europe_minus_na_seasonal_change = d)) }
runs <- list(summ(per(n, ols), "all nights, ordinary slope (as script 80, raw)"),
             summ(per(n[n$out_raw >= 10, ], ols), "nights with outdoor raw 10 or more"),
             summ(per(n[n$out_raw >= 20, ], ols), "nights with outdoor raw 20 or more"),
             summ(per(n[n$zshare < 0.25, ], ols), "homes under the floor on fewer than 25% of nights"),
             summ(per(n[n$zshare >= 0.25 & n$zshare < 0.6, ], ols), "homes under the floor on 25-60% of nights"),
             summ(per(n[n$zshare >= 0.6, ], ols), "homes under the floor on 60% or more of nights"),
             summ(per(n, tob), "censored (Tobit) regression, all nights"),
             summ(per(n[n$out_raw >= 10, ], tob), "censored (Tobit) regression, outdoor raw 10 or more"))
t2 <- do.call(rbind, lapply(runs, `[[`, "s")); t3 <- do.call(rbind, lapply(runs, `[[`, "d"))
cat("\n2-4. Night-time infiltration (raw readings) under each approach:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "zero_floor_slopes.csv"), row.names = FALSE)
cat("\n   Europe minus North America under each approach:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "zero_floor_difference.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
