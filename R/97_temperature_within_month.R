# 97_temperature_within_month.R
# Review question: is the rise in infiltration with outdoor temperature independent of season, particle characteristics and
# the homes that happen to be in the sample? Scripts 84 and 89 compared days below 10 C with days at 20 C or more, which fall in
# different seasons. This script asks the same question in ways that hold the season fixed, and adds the checks a reviewer
# would ask for. Every part uses EPA-corrected PM2.5, raw PM2.5 and PM0.3 counts, and gives every home equal weight.
#   1. Within home and calendar month: (a) per home, a regression with home-by-year-month fixed effects,
#        indoor = a(home, month) + b*outdoor + g*T + d*(outdoor x T) [+ humidity terms], where d is the change in the
#        indoor-outdoor slope per degree; reported per 10 C as the mean across homes, and as a pooled fit clustered by home.
#        (b) with no model: in each home-month, the slope on the warmer half of days minus the slope on the cooler half.
#   2. Particle and weather checks on the primary change (below 10 C to 20 C or more, one slope per home and range):
#        the drier half of each home's days only; adjusted for the indoor-outdoor humidity difference; no smoke or dust days; days matched
#        within each home on outdoor PM2.5 and outdoor humidity; split by the outdoor count-to-mass ratio.
#        Daily wind is not in the data (ERA5 wind here is monthly), so days are not matched on wind.
#   3. Who carries the result: by country, leaving each country out, by latitude, and with intervals from resampling
#        2 x 2 degree cells (homes that share weather and pollution events are resampled together).
#   4. Estimation choices: how many slopes fall outside -0.2 to 1.5 and the result with none excluded; the result when a
#        minimum spread of outdoor concentrations is required.
# Inputs : data/parquet/*.parquet, data/derived/ag_sites.csv, smoke_heat/home_day.csv.gz, sites/site_attributes.csv,
#          cams/home_day_dust.csv.gz (optional, Europe).
# Outputs: data/derived/airexchange/within_month_{model,halves,checks,country,leave_out,bootstrap,exclusions}.csv
# Needs DBI and duckdb. About 10 minutes.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); MIN_DAYS <- 10; MIN_HOMES <- 10; set.seed(97)
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- daily raw, count and humidity readings, indoor and outdoor reference (as script 89) ----------------------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt, avg(rh_raw) AS rh
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time)
   SELECT h.location_id, s.location_type, h.utc_time, CAST(h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS DATE) AS date,
     CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm_raw, CASE WHEN cnt >= 0 AND pm BETWEEN 0 AND 1000 THEN cnt END AS cnt,
     CASE WHEN rh BETWEEN 0 AND 100 THEN rh END AS rh
   FROM h JOIN sites s USING (location_id)", pq)
q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
     2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
   FROM sites i JOIN sites o ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
q("CREATE TABLE refs AS SELECT in_id, out_id, m FROM (SELECT *, row_number() OVER (PARTITION BY in_id ORDER BY m) AS rk, min(m) OVER (PARTITION BY in_id) AS mn FROM dist WHERE m <= 25000)
   WHERE (mn <= 100 AND m <= 100) OR (mn > 100 AND rk <= 5)")
q("CREATE TABLE oh AS SELECT r.in_id AS location_id, h.utc_time, median(h.pm_raw) AS out_raw, median(h.cnt) AS out_n, median(h.rh) AS out_rh FROM refs r JOIN hourly h ON h.location_id = r.out_id GROUP BY r.in_id, h.utc_time")
dr <- g("SELECT i.location_id, CAST(i.date AS VARCHAR) AS date, avg(i.pm_raw) AS in_raw, avg(o.out_raw) AS out_raw, avg(i.cnt) / 100 AS in_n, avg(o.out_n) / 100 AS out_n,
           avg(i.rh) AS in_rh, avg(o.out_rh) AS out_rh
         FROM hourly i JOIN oh o USING (location_id, utc_time)
         WHERE i.location_type = 'Indoor' AND i.pm_raw IS NOT NULL AND o.out_raw IS NOT NULL AND i.cnt IS NOT NULL AND o.out_n IS NOT NULL
         GROUP BY i.location_id, i.date HAVING count(*) >= 18")
ll <- g("SELECT location_id, lat, lon FROM sites WHERE location_type = 'Indoor'")
say(format(nrow(dr), big.mark = ","), " home-days with raw, count and humidity readings")

x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "class", "in_pm", "out_ref")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref), ]; x$date <- as.character(x$date)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA)); x <- x[!is.na(x$area), ]
x <- merge(merge(x, dr, by = c("location_id", "date")), ll, by = "location_id")
df <- file.path(rdir, "cams", "home_day_dust.csv.gz")
if (file.exists(df)) { du <- read.csv(df, stringsAsFactors = FALSE)[, c("location_id", "date", "dust_mean")]; du$date <- as.character(du$date); x <- merge(x, du, by = c("location_id", "date"), all.x = TRUE) } else x$dust_mean <- NA
x$ym <- substr(x$date, 1, 7); x$mo <- as.integer(substr(x$date, 6, 7)); x$hm <- paste(x$location_id, x$ym)
x$broad <- cut(x$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE)
x$clean <- (is.na(x$class) | x$class == "0 no smoke") & (is.na(x$dust_mean) | x$dust_mean < 5)
x$cell <- paste(floor(x$lat / 2), floor(x$lon / 2)); x$ratio <- ifelse(x$out_raw >= 2, x$out_n / x$out_raw, NA)
meas <- list("EPA-corrected PM2.5" = c("in_pm", "out_ref"), "raw PM2.5" = c("in_raw", "out_raw"), "PM0.3 counts" = c("in_n", "out_n"))
say(format(nrow(x), big.mark = ","), " home-days in ", length(unique(x$location_id)), " homes (", paste(names(table(unique(x[, c("location_id", "area")])$area)), table(unique(x[, c("location_id", "area")])$area), collapse = ", "), ")")

ok <- function(b) is.finite(b) & b >= -0.2 & b <= 1.5
ci <- function(v) { v <- v[is.finite(v)]; if (length(v) < MIN_HOMES) return(NA_character_); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
wsl <- function(y, x, w = rep(1, length(x))) { k <- is.finite(y) & is.finite(x) & w > 0; y <- y[k]; x <- x[k]; w <- w[k]; if (length(x) < MIN_DAYS) return(NA); mx <- sum(w * x) / sum(w); my <- sum(w * y) / sum(w); v <- sum(w * (x - mx)^2); if (!is.finite(v) || v <= 0) NA else sum(w * (x - mx) * (y - my)) / v }
dm <- function(v, grp) v - ave(v, grp)

# ---- 1a. home-by-month fixed effects: does the slope change with temperature inside a month? -----------------------------------------
fe1 <- function(d, yv, xv, rh) { d <- d[is.finite(d[[yv]]) & is.finite(d[[xv]]) & (!rh | is.finite(d$out_rh)), ]; tb <- table(d$hm); d <- d[d$hm %in% names(tb)[tb >= 10], ]
  if (nrow(d) < 60 || length(unique(d$hm)) < 3) return(NULL); tc <- d$out_temp - mean(d$out_temp); rc <- if (rh) d$out_rh - mean(d$out_rh) else 0
  M <- cbind(o = dm(d[[xv]], d$hm), t = dm(tc, d$hm), ot = dm(d[[xv]] * tc, d$hm)); if (rh) M <- cbind(M, r = dm(rc, d$hm), or = dm(d[[xv]] * rc, d$hm))
  y <- dm(d[[yv]], d$hm); f <- tryCatch(lm.fit(M, y), error = function(e) NULL); if (is.null(f) || any(!is.finite(f$coefficients))) return(NULL)
  list(b = unname(f$coefficients["o"]), d10 = 10 * unname(f$coefficients["ot"]), M = M, y = y, id = d$location_id) }
t1 <- NULL
for (a in c("Europe", "United States")) for (m in names(meas)) for (rh in c(FALSE, TRUE)) for (sub in c("all months", "May-September")) {
  z <- x[x$area == a & (sub == "all months" | x$mo %in% 5:9), ]
  fits <- Filter(Negate(is.null), lapply(split(z, z$location_id), fe1, yv = meas[[m]][1], xv = meas[[m]][2], rh = rh)); if (length(fits) < MIN_HOMES) next
  d10 <- sapply(fits, `[[`, "d10"); lim <- quantile(d10, c(0.025, 0.975)); dw <- pmin(pmax(d10, lim[1]), lim[2])                          # per home, winsorized at 2.5%
  M <- do.call(rbind, lapply(fits, `[[`, "M")); y <- unlist(lapply(fits, `[[`, "y")); id <- unlist(lapply(fits, `[[`, "id"))                # pooled, clustered by home
  XtXi <- solve(crossprod(M)); bb <- drop(XtXi %*% crossprod(M, y)); u <- drop(y - M %*% bb); S <- rowsum(M * u, id); V <- XtXi %*% crossprod(S) %*% XtXi; se <- sqrt(diag(V))
  t1 <- rbind(t1, data.frame(area = a, measure = m, months = sub, humidity_terms = if (rh) "yes" else "no", homes = length(fits), days = length(y),
    per_home_change_in_slope_per_10C = ci(dw), median_per_home = round(median(d10), 3), pct_homes_positive = round(100 * mean(d10 > 0)),
    pooled_change_in_slope_per_10C = sprintf("%+.3f (%.3f to %.3f)", 10 * bb["ot"], 10 * (bb["ot"] - 1.96 * se["ot"]), 10 * (bb["ot"] + 1.96 * se["ot"]))))
}
cat("\n1a. Change in the indoor-outdoor slope per 10 C of daily temperature, WITHIN home and calendar month (home-by-year-month fixed effects).\n    Per home = one estimate per home, mean across homes (winsorized at 2.5%); pooled = one fit, standard errors clustered by home:\n"); print(t1, row.names = FALSE)
write.csv(t1, file.path(odir, "within_month_model.csv"), row.names = FALSE)

# ---- 1b. no model: warmer half minus cooler half of each home-month --------------------------------------------------------------------
half1 <- function(d, yv, xv) { if (nrow(d) < 16) return(NULL); md <- median(d$out_temp); lo <- d[d$out_temp <= md, ]; hi <- d[d$out_temp > md, ]; if (nrow(lo) < 8 || nrow(hi) < 8) return(NULL)
  gap <- mean(hi$out_temp) - mean(lo$out_temp); if (gap < 3) return(NULL); bl <- wsl8(lo[[yv]], lo[[xv]]); bh <- wsl8(hi[[yv]], hi[[xv]]); if (!ok(bl) || !ok(bh)) return(NULL)
  data.frame(location_id = d$location_id[1], area = d$area[1], mo = d$mo[1], gap = gap, diff = bh - bl, out_lo = mean(lo[[xv]]), out_hi = mean(hi[[xv]])) }
wsl8 <- function(y, x) { k <- is.finite(y) & is.finite(x); y <- y[k]; x <- x[k]; if (length(x) < 8) return(NA); v <- sum((x - mean(x))^2); if (v <= 0) NA else sum((x - mean(x)) * (y - mean(y))) / v }
t2 <- do.call(rbind, lapply(names(meas), function(m) { hv <- do.call(rbind, lapply(split(x, x$hm), half1, yv = meas[[m]][1], xv = meas[[m]][2])); if (is.null(hv)) return(NULL)
  do.call(rbind, lapply(c("all months", "May-September", "October-April"), function(sub) { z <- hv[sub == "all months" | (sub == "May-September") == (hv$mo %in% 5:9), ]
    do.call(rbind, lapply(split(z, z$area), function(w) { ph <- aggregate(cbind(diff, gap) ~ location_id, w, mean); if (nrow(ph) < MIN_HOMES) return(NULL)
      data.frame(measure = m, area = w$area[1], months = sub, homes = nrow(ph), home_months = nrow(w), mean_temperature_gap_C = round(mean(ph$gap), 1),
                 slope_warmer_half_minus_cooler_half = ci(ph$diff), pct_homes_positive = round(100 * mean(ph$diff > 0)), per_10C = ci(10 * ph$diff / ph$gap),
                 mean_outdoor_cooler_half = round(mean(w$out_lo), 1), mean_outdoor_warmer_half = round(mean(w$out_hi), 1)) })) })) }))
cat("\n1b. Within each home and calendar month (16 or more days, halves 3 C or more apart): slope on the warmer half of days minus the cooler half.\n    One value per home (its months averaged), mean across homes:\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "within_month_halves.csv"), row.names = FALSE)

# ---- 2. primary change (below 10 C to 20 C or more) under particle and weather checks -------------------------------------------------
chg <- function(z, yv, xv, fun = function(d) wsl(d[[yv]], d[[xv]]), keep_all = FALSE) { z <- z[z$broad != "10-20", ]
  s <- do.call(rbind, lapply(split(z, list(z$location_id, z$broad), drop = TRUE), function(d) data.frame(location_id = d$location_id[1], area = d$area[1], range = as.character(d$broad[1]), b = fun(d))))
  s <- s[if (keep_all) is.finite(s$b) else ok(s$b), ]; w <- merge(s[s$range == "below 10", c("location_id", "area", "b")], s[s$range == "20 or more", c("location_id", "b")], by = "location_id", suffixes = c("_c", "_w")); w$d <- w$b_w - w$b_c; w }
rhadj <- function(yv, xv) function(d) { d <- d[is.finite(d$in_rh) & is.finite(d$out_rh) & is.finite(d[[yv]]) & is.finite(d[[xv]]), ]; if (nrow(d) < MIN_DAYS + 2) return(NA); f <- tryCatch(lm.fit(cbind(1, d[[xv]], d$in_rh - d$out_rh), d[[yv]])$coefficients[2], error = function(e) NA); unname(f) }
cells <- function(d) paste(cut(d$out_raw, c(0, 5, 10, 20, 40), right = FALSE), cut(d$out_rh, c(0, 60, 75, 90, 101), right = FALSE))
matched <- function(z, yv, xv) { z <- z[z$broad != "10-20" & is.finite(z$out_rh) & z$out_raw < 40, ]; z$cellm <- cells(z)
  w <- do.call(rbind, lapply(split(z, z$location_id), function(d) { co <- d[d$broad == "below 10", ]; wa <- d[d$broad == "20 or more", ]; if (nrow(co) < MIN_DAYS || nrow(wa) < MIN_DAYS) return(NULL)
    pc <- prop.table(table(co$cellm)); pw <- prop.table(table(wa$cellm)); cm <- intersect(names(pc), names(pw)); if (!length(cm)) return(NULL); tg <- pmin(pc[cm], pw[cm]); ov <- sum(tg); if (ov < 0.2) return(NULL); tg <- tg / ov
    wc <- as.numeric(tg[co$cellm] / pc[co$cellm]); ww <- as.numeric(tg[wa$cellm] / pw[wa$cellm]); wc[!is.finite(wc)] <- 0; ww[!is.finite(ww)] <- 0; if (sum(wc > 0) < MIN_DAYS || sum(ww > 0) < MIN_DAYS) return(NULL)
    bc <- wsl(co[[yv]], co[[xv]], wc); bw <- wsl(wa[[yv]], wa[[xv]], ww); if (!ok(bc) || !ok(bw)) return(NULL)
    data.frame(location_id = d$location_id[1], area = d$area[1], b_c = bc, b_w = bw, d = bw - bc, overlap = ov) })); w }
x$hmed <- ave(x$out_rh, x$location_id, FUN = function(v) median(v, na.rm = TRUE)); x$rmed <- ave(x$ratio, x$location_id, FUN = function(v) median(v, na.rm = TRUE))
checks <- list("all days" = function(m) chg(x, meas[[m]][1], meas[[m]][2]),
  "outdoor humidity below the home's median" = function(m) chg(x[is.finite(x$out_rh) & x$out_rh < x$hmed, ], meas[[m]][1], meas[[m]][2]),
  "adjusted for indoor minus outdoor humidity" = function(m) chg(x, meas[[m]][1], meas[[m]][2], rhadj(meas[[m]][1], meas[[m]][2])),
  "no smoke or dust days" = function(m) chg(x[x$clean, ], meas[[m]][1], meas[[m]][2]),
  "days matched within home on outdoor PM2.5 and humidity" = function(m) matched(x, meas[[m]][1], meas[[m]][2]),
  "outdoor count-to-mass ratio below the home's median" = function(m) chg(x[is.finite(x$ratio) & x$ratio < x$rmed, ], meas[[m]][1], meas[[m]][2]),
  "outdoor count-to-mass ratio above the home's median" = function(m) chg(x[is.finite(x$ratio) & x$ratio >= x$rmed, ], meas[[m]][1], meas[[m]][2]))
base <- lapply(names(meas), function(m) checks[["all days"]](m)); names(base) <- names(meas)
t3 <- do.call(rbind, lapply(names(checks), function(cn) do.call(rbind, lapply(names(meas), function(m) { w <- if (cn == "all days") base[[m]] else checks[[cn]](m); if (is.null(w) || !nrow(w)) return(NULL)
  eu <- w$d[w$area == "Europe"]; us <- w$d[w$area == "United States"]; dif <- if (min(length(eu), length(us)) >= MIN_HOMES) { tt <- t.test(eu, us); sprintf("%+.3f (%.3f to %.3f)", mean(eu) - mean(us), tt$conf.int[1], tt$conf.int[2]) } else NA
  data.frame(check = cn, measure = m, europe_homes = length(eu), europe_change = ci(eu), us_homes = length(us), us_change = ci(us), europe_minus_us = dif) }))))
cat("\n2. Change in infiltration from days below 10 C to days at 20 C or more (one slope per home and range), under each check:\n"); print(t3, row.names = FALSE)
write.csv(t3, file.path(odir, "within_month_checks.csv"), row.names = FALSE)
hum <- aggregate(cbind(out_rh, in_rh, out_raw, ratio) ~ area + broad, x, function(v) round(median(v), 1)); cat("\n   Median outdoor and indoor humidity, outdoor raw PM2.5 and outdoor count-to-mass ratio by temperature range:\n"); print(hum, row.names = FALSE)

# ---- 3. who carries the result: country, latitude, spatial resampling -----------------------------------------------------------------
hi <- unique(x[, c("location_id", "country", "lat", "lon", "cell")]); mt <- aggregate(out_temp ~ location_id, x, median)
t4 <- do.call(rbind, lapply(names(meas), function(m) { w <- merge(merge(base[[m]], hi, by = "location_id"), mt, by = "location_id"); tb <- table(w$country); w$grp <- ifelse(w$country %in% names(tb)[tb >= 5], w$country, ifelse(w$area == "Europe", "Other European countries", "Other"))
  w$lat_band <- ifelse(w$area == "Europe", ifelse(w$lat < 45, "Europe south of 45 N", "Europe 45 N or north"), ifelse(w$lat < 37, "United States south of 37 N", "United States 37 N or north"))
  one <- function(z, lab, kind) data.frame(measure = m, grouping = kind, group = lab, homes = nrow(z), median_outdoor_temperature_C = round(median(z$out_temp), 1), median_slope_below_10 = round(median(z$b_c), 3),
    median_slope_20_or_more = round(median(z$b_w), 3), within_home_change = if (nrow(z) >= MIN_HOMES) ci(z$d) else sprintf("%+.3f (too few homes for an interval)", mean(z$d)), pct_homes_rising = round(100 * mean(z$d > 0)))
  rbind(do.call(rbind, lapply(split(w, w$grp), function(z) one(z, z$grp[1], "country"))), do.call(rbind, lapply(split(w, w$lat_band), function(z) one(z, z$lat_band[1], "latitude")))) }))
t4 <- t4[order(t4$measure, t4$grouping, -t4$homes), ]; cat("\n3a. The primary change by country (countries with 5 or more homes) and by latitude:\n"); print(t4, row.names = FALSE); write.csv(t4, file.path(odir, "within_month_country.csv"), row.names = FALSE)
t5 <- do.call(rbind, lapply(names(meas), function(m) { w <- merge(base[[m]], hi, by = "location_id"); w <- w[w$area == "Europe", ]; tb <- table(w$country); cs <- names(tb)[tb >= 5]
  do.call(rbind, lapply(cs, function(cc) data.frame(measure = m, country_left_out = cc, homes_left_out = sum(w$country == cc), europe_change_without_it = ci(w$d[w$country != cc])))) }))
cat("\n3b. Europe, leaving out one country at a time:\n"); print(t5, row.names = FALSE); write.csv(t5, file.path(odir, "within_month_leave_out.csv"), row.names = FALSE)
B <- 2000
t6 <- do.call(rbind, lapply(names(meas), function(m) { w <- merge(base[[m]], hi, by = "location_id"); bs <- function(z) { sp <- split(z$d, z$cell); nm <- names(sp); replicate(B, mean(unlist(sp[sample(nm, length(nm), replace = TRUE)]))) }
  eu <- w[w$area == "Europe", ]; us <- w[w$area == "United States", ]; be <- bs(eu); bu <- bs(us); f <- function(est, b) sprintf("%+.3f (%.3f to %.3f)", est, quantile(b, 0.025), quantile(b, 0.975))
  data.frame(measure = m, europe_homes = nrow(eu), europe_cells = length(unique(eu$cell)), europe_change_cell_bootstrap = f(mean(eu$d), be), us_homes = nrow(us), us_cells = length(unique(us$cell)),
             us_change_cell_bootstrap = f(mean(us$d), bu), europe_minus_us_cell_bootstrap = f(mean(eu$d) - mean(us$d), be - bu), europe_change_t_interval = ci(eu$d), us_change_t_interval = ci(us$d)) }))
cat("\n3c. Intervals from resampling 2 x 2 degree cells (", B, " draws), beside the ordinary intervals that treat homes as independent:\n", sep = ""); print(t6, row.names = FALSE); write.csv(t6, file.path(odir, "within_month_bootstrap.csv"), row.names = FALSE)

# ---- 4. estimation choices ------------------------------------------------------------------------------------------------------------
t7 <- do.call(rbind, lapply(names(meas), function(m) { yv <- meas[[m]][1]; xv <- meas[[m]][2]; z <- x[x$broad != "10-20", ]
  s <- do.call(rbind, lapply(split(z, list(z$location_id, z$broad), drop = TRUE), function(d) data.frame(location_id = d$location_id[1], area = d$area[1], range = as.character(d$broad[1]), b = wsl(d[[yv]], d[[xv]]),
    spread = diff(quantile(d[[xv]], c(0.1, 0.9), na.rm = TRUE)), sdx = sd(d[[xv]], na.rm = TRUE)))); s <- s[is.finite(s$b), ]
  ex <- aggregate(cbind(slopes = 1, below = s$b < -0.2, above = s$b > 1.5) ~ area + range, s, sum); ex$measure <- m; ex$median_outdoor_p10_to_p90 <- round(tapply(s$spread, list(s$area, s$range), median)[cbind(ex$area, ex$range)], 2)
  wa <- chg(x, yv, xv, keep_all = TRUE); med <- function(a) round(median(wa$d[wa$area == a]), 3); thr <- if (m == "PM0.3 counts") quantile(s$spread, 0.25) else 5
  good <- s[s$spread >= thr & ok(s$b), ]; wg <- merge(good[good$range == "below 10", c("location_id", "area", "b")], good[good$range == "20 or more", c("location_id", "b")], by = "location_id"); wg$d <- wg$b.y - wg$b.x
  ex$change_no_exclusion_median <- sapply(ex$area, med); ex$change_no_exclusion_mean <- sapply(ex$area, function(a) ci(wa$d[wa$area == a]))
  ex$change_with_minimum_spread <- sapply(ex$area, function(a) ci(wg$d[wg$area == a])); ex$homes_with_minimum_spread <- sapply(ex$area, function(a) sum(wg$area == a)); ex$minimum_spread <- round(thr, 2)
  ex[, c("measure", "area", "range", "slopes", "below", "above", "median_outdoor_p10_to_p90", "change_no_exclusion_median", "change_no_exclusion_mean", "minimum_spread", "homes_with_minimum_spread", "change_with_minimum_spread")] }))
names(t7)[5:6] <- c("slopes_below_minus_0.2", "slopes_above_1.5")
cat("\n4. Slopes outside -0.2 to 1.5 by region and range; the change with no slope excluded; and the change when the outdoor 10th-to-90th percentile\n   spread in each range must reach a minimum (5 ug/m3 for mass, the lowest quarter dropped for counts):\n"); print(t7, row.names = FALSE)
write.csv(t7, file.path(odir, "within_month_exclusions.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
