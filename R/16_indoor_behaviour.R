# =============================================================================
# Indoor behaviour and building response, after the published PurpleAir studies
#
#  1. Hourly distributed-lag infiltration (Burke et al. 2022, Nat Hum Behav)
#     Per home: indoor PM2.5 on outdoor PM2.5 at lags 0-3 h, with hour-of-day
#     and weekend fixed effects; infiltration = sum of the lag coefficients.
#     Fitted on non-smoke and surface-smoke days separately, with and without
#     indoor-source hours, and by outdoor PM2.5 level (Burke: infiltration falls
#     as outdoor PM rises).
#  2. Staying home during smoke (Burke 2022): weekday daytime (10-16) and night
#     (00-05) indoor CO2 vs the same home's non-smoke days in the same month,
#     by tract income, controlling for outdoor temperature. If people stay home,
#     daytime CO2 rises more than night-time CO2 (night: home either way).
#  3. Particle loss rate after indoor peaks (Liang et al. 2021 PNAS; May et al.
#     2021 AAQR): rate at which indoor PM2.5 falls after a spike (air exchange +
#     deposition + filtration), from the hourly drops. Fast loss with low
#     infiltration = likely portable air cleaner / good filtration. Compared on
#     smoke vs non-smoke days (purifiers switched on?).
#  4. Air conditioning from indoor temperature (Liang 2021): homes whose indoor
#     95th-percentile temperature on hot days (outdoor daily mean >= 24 C)
#     reaches 30 C are treated as having no AC.
#  5. Indoor sources and gas cooking (Shrestha et al. 2019; Liang 2021): indoor
#     PM peaks (>= 10 ug/m3 above the home's median and above outdoor) and
#     whether the SGP41 NOx index rises within +/- 1 h. Homes where >= 25% of
#     >= 20 peaks carry a NOx rise (index >= 3; base rate ~3% of hours) are
#     flagged as likely gas cooking.
#
# Outdoor reference: nearest outdoor AirGradient within 5 km (hourly);
# "paired" = within 100 m. Smoke classes from script 13; tract income/region
# from script 14; Finf, air change rate from script 15.
# Outputs: data/derived/behaviour/*.csv; figures/fig11-fig14.
# Needs DBI + duckdb. No coordinates are written out.
# =============================================================================

library(DBI)
root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
bdir   <- file.path(rdir, "behaviour"); dir.create(bdir, showWarnings = FALSE)
figdir <- file.path(root, "figures"); dir.create(figdir, showWarnings = FALSE)
pq     <- file.path(root, "data", "parquet", "*.parquet")
near_m <- 5000; pair_m <- 100
hot_c  <- 24; noac_c <- 30

con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# ---- data ------------------------------------------------------------------------------------------
q("CREATE TABLE sites AS
   SELECT location_id, location_type, lat, lon,
          CAST(first_utc AS TIMESTAMP) AS t0, CAST(last_utc AS TIMESTAMP) AS t1
   FROM read_csv('%s', nullstr = 'NA')
   WHERE lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50
     AND ((location_type = 'Indoor'  AND model_class <> 'outdoor') OR
          (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE net AS SELECT \"month\" AS ym, \"offset\" AS co2_off FROM read_csv('%s')",
  file.path(rdir, "co2", "co2_network_offset_by_month.csv"))
q("CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
q("CREATE TABLE hourly AS
   WITH h AS (
     SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(rh_raw) AS rh,
            avg(pm1) AS pm1, avg(pm10) AS pm10, avg(co2_raw) AS co2,
            avg(coalesce(temp_corr, temp_raw)) AS temp,
            avg(CASE WHEN nox_index BETWEEN 1 AND 500 THEN nox_index END) AS nox
     FROM read_parquet('%s')
     WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites)
     GROUP BY location_id, utc_time)
   SELECT h.location_id, s.location_type, h.utc_time,
     h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
     epa(CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END, rh) AS pm,
     CASE WHEN co2 BETWEEN 300 AND 10000 THEN co2 END AS co2,
     CASE WHEN temp BETWEEN -40 AND 60 THEN temp END AS temp, nox
   FROM h JOIN sites s USING (location_id)
   ORDER BY h.location_id, h.utc_time", pq)
q("ALTER TABLE hourly ADD COLUMN date DATE"); q("UPDATE hourly SET date = CAST(lt AS DATE)")

# nearest outdoor sensor (<= near_m) that overlaps in time
q("CREATE TABLE nn AS
   WITH d AS (
     SELECT i.location_id AS in_id, o.location_id AS out_id,
       2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) +
         cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
     FROM sites i JOIN sites o
       ON i.location_type = 'Indoor' AND o.location_type = 'Outdoor'
      AND abs(o.lat - i.lat) < 0.06 AND abs(o.lon - i.lon) < 0.1 AND o.t0 < i.t1 AND o.t1 > i.t0)
   SELECT in_id, arg_min(out_id, m) AS out_id, min(m) AS m FROM d WHERE m <= %d GROUP BY in_id", near_m)

# outdoor hourly with lags 1-3 (only when the earlier hour exists)
q("CREATE TABLE olag AS
   SELECT location_id, utc_time, pm AS o0,
     CASE WHEN lag(utc_time, 1) OVER w = utc_time - INTERVAL 1 HOUR THEN lag(pm, 1) OVER w END AS o1,
     CASE WHEN lag(utc_time, 2) OVER w = utc_time - INTERVAL 2 HOUR THEN lag(pm, 2) OVER w END AS o2,
     CASE WHEN lag(utc_time, 3) OVER w = utc_time - INTERVAL 3 HOUR THEN lag(pm, 3) OVER w END AS o3
   FROM hourly WHERE location_type = 'Outdoor' AND location_id IN (SELECT out_id FROM nn)
   WINDOW w AS (PARTITION BY location_id ORDER BY utc_time)")

# smoke classes (script 13) and outdoor daily temperature at the home
q("CREATE TABLE sm AS SELECT location_id, CAST(date AS DATE) AS date, class, CAST(surface_smoke AS BOOLEAN) AS smoke
   FROM read_csv('%s')", file.path(rdir, "smoke", "indoor_site_day.csv.gz"))
q("CREATE TABLE otemp AS
   SELECT n.in_id AS location_id, h.date, avg(h.temp) AS out_temp, avg(h.pm) AS out_pm
   FROM nn n JOIN hourly h ON h.location_id = n.out_id
   GROUP BY n.in_id, h.date HAVING count(h.temp) >= 18")

# ---- indoor PM peaks (events) with the following 6 hours ---------------------------------------------
q("CREATE TABLE ev AS
   WITH i AS (
     SELECT h.*, o.o0 AS out_pm,
       lag(h.pm) OVER w AS pprev, lead(h.pm) OVER w AS pnext,
       median(h.pm) OVER (PARTITION BY h.location_id) AS pmed,
       max(h.nox) OVER (PARTITION BY h.location_id ORDER BY h.lt
                        RANGE BETWEEN INTERVAL 1 HOUR PRECEDING AND INTERVAL 1 HOUR FOLLOWING) AS noxw,
       lead(h.pm, 1) OVER w AS p1, lead(h.pm, 2) OVER w AS p2, lead(h.pm, 3) OVER w AS p3,
       lead(h.pm, 4) OVER w AS p4, lead(h.pm, 5) OVER w AS p5, lead(h.pm, 6) OVER w AS p6,
       lead(h.lt, 6) OVER w AS lt6,
       CASE WHEN lag(h.lt, 2) OVER w = h.lt - INTERVAL 2 HOUR THEN h.co2 - lag(h.co2, 2) OVER w END AS co2_jump
     FROM hourly h LEFT JOIN nn ON nn.in_id = h.location_id
     LEFT JOIN olag o ON o.location_id = nn.out_id AND o.utc_time = h.utc_time
     WHERE h.location_type = 'Indoor'
     WINDOW w AS (PARTITION BY h.location_id ORDER BY h.lt))
   SELECT i.location_id, i.lt, i.date, hour(i.lt) AS hr, i.pm, i.out_pm, i.pmed, i.noxw, i.co2_jump,
     CASE WHEN i.lt6 = i.lt + INTERVAL 6 HOUR THEN [i.pm, i.p1, i.p2, i.p3, i.p4, i.p5, i.p6] END AS seq,
     coalesce(s.smoke, false) AS smoke, s.class
   FROM i LEFT JOIN sm s USING (location_id, date)
   WHERE i.pm >= 15 AND i.pm >= i.pmed + 10 AND i.pm >= i.pprev AND i.pm > i.pnext
     AND (i.out_pm IS NULL OR i.pm >= i.out_pm + 10)")

q("CREATE TABLE evhours AS
   SELECT DISTINCT location_id, lt + to_hours(CAST(k AS INTEGER)) AS lt
   FROM (SELECT location_id, lt, unnest(range(-1, 4)) AS k FROM ev)")
# hourly indoor/outdoor pairs for the lag models, with event hours (peak -1 to +3 h) flagged
q("CREATE TABLE hp AS
   SELECT h.location_id, h.date, hour(h.lt) AS hr, CAST(isodow(h.lt) >= 6 AS INTEGER) AS wkend,
     h.pm AS ind, o.o0, o.o1, o.o2, o.o3, coalesce(s.smoke, false) AS smoke, s.class,
     eh.location_id IS NOT NULL AS evh
   FROM hourly h JOIN nn ON nn.in_id = h.location_id
   LEFT JOIN evhours eh ON eh.location_id = h.location_id AND eh.lt = h.lt
   JOIN olag o ON o.location_id = nn.out_id AND o.utc_time = h.utc_time
   LEFT JOIN sm s ON s.location_id = h.location_id AND s.date = h.date
   WHERE h.location_type = 'Indoor' AND h.pm IS NOT NULL AND o.o0 IS NOT NULL AND o.o1 IS NOT NULL
     AND o.o2 IS NOT NULL AND o.o3 IS NOT NULL
   ORDER BY h.location_id")

# ---- 2. CO2 occupancy per home-day ---------------------------------------------------------------------
co2d <- g("
  WITH d AS (
    SELECT h.location_id, h.date, month(h.date) AS cm, isodow(h.date) >= 6 AS wkend,
      avg(h.co2 + n.co2_off) FILTER (WHERE hour(h.lt) BETWEEN 10 AND 16) AS day_co2,
      count(h.co2) FILTER (WHERE hour(h.lt) BETWEEN 10 AND 16) AS day_h,
      avg(h.co2 + n.co2_off) FILTER (WHERE hour(h.lt) <= 5) AS night_co2,
      count(h.co2) FILTER (WHERE hour(h.lt) <= 5) AS night_h
    FROM hourly h LEFT JOIN net n ON n.ym = concat(year(h.date), '-', lpad(CAST(month(h.date) AS VARCHAR), 2, '0'))
    WHERE h.location_type = 'Indoor' GROUP BY h.location_id, h.date),
  d2 AS (SELECT d.*, s.class, coalesce(s.smoke, false) AS smoke, t.out_temp FROM d
         JOIN sm s USING (location_id, date) LEFT JOIN otemp t USING (location_id, date)
         WHERE d.day_h >= 5 AND d.night_h >= 4),
  b AS (SELECT location_id, cm, wkend, median(day_co2) AS day_b, median(night_co2) AS night_b, count(*) AS nb
        FROM d2 WHERE class = '0 no smoke (HMS)' GROUP BY location_id, cm, wkend)
  SELECT d2.location_id, d2.date, d2.wkend, d2.class, d2.smoke, d2.out_temp,
    d2.day_co2 - b.day_b AS day_anom, d2.night_co2 - b.night_b AS night_anom
  FROM d2 JOIN b USING (location_id, cm, wkend) WHERE b.nb >= 5")

co2d$wkend <- as.logical(co2d$wkend); co2d$smoke <- as.logical(co2d$smoke)

# ---- 4. warm-day indoor temperature per home ------------------------------------------------------------
act <- g("
  SELECT h.location_id, count(DISTINCT h.date) AS hot_days,
    quantile_cont(h.temp, 0.95) AS tin_p95, median(h.temp) AS tin_med
  FROM hourly h JOIN otemp t ON t.location_id = h.location_id AND t.date = h.date
  WHERE h.location_type = 'Indoor' AND t.out_temp >= %f AND h.temp IS NOT NULL
  GROUP BY h.location_id", hot_c)

evs <- g("SELECT location_id, lt, date, hr, pm, out_pm, noxw, co2_jump, smoke, class, seq FROM ev")
nn  <- g("SELECT in_id AS location_id, out_id, m FROM nn")
ids <- g("SELECT location_id, count(*) AS n FROM hp GROUP BY location_id HAVING count(*) >= 500")$location_id

# ---- 1. distributed-lag infiltration, one home at a time ---------------------------------------------------
dl_fit <- function(x, minn) {
  if (nrow(x) < minn || sd(x$o0) < 1) return(c(NA, NA))
  X <- cbind(model.matrix(~ factor(hr) + wkend, x), x$o0, x$o1, x$o2, x$o3)
  f <- lm.fit(X, x$ind); b <- tail(f$coefficients, 4)
  if (any(is.na(b))) return(c(NA, NA))
  r2 <- 1 - sum(f$residuals^2) / sum((x$ind - mean(x$ind))^2)
  c(sum(b), r2)
}
bins <- c(0, 10, 25, 50, Inf); bl <- c("0-10", "10-25", "25-50", "50+")
chunks <- split(ids, ceiling(seq_along(ids) / 100))       # read 100 homes at a time
dl <- do.call(rbind, lapply(chunks, function(ch) {
 xa <- g("SELECT * FROM hp WHERE location_id IN (%s)", paste(ch, collapse = ","))
 xa$smoke <- as.logical(xa$smoke); xa$evh <- as.logical(xa$evh)
 do.call(rbind, lapply(split(xa, xa$location_id), function(x) {
  id <- x$location_id[1]
  x$ma <- (x$o0 + x$o1 + x$o2 + x$o3) / 4
  ns <- x[x$class %in% "0 no smoke (HMS)", ]; sk <- x[x$smoke, ]
  a  <- dl_fit(x, 500); a2 <- dl_fit(x[!x$evh, ], 500)
  n0 <- dl_fit(ns, 500); s0 <- dl_fit(sk, 72)
  bslope <- sapply(seq_along(bl), function(k) {          # slope within outdoor-level bins (any day)
    z <- x[x$ma >= bins[k] & x$ma < bins[k + 1], ]
    if (nrow(z) < 48 || sd(z$ma) < 0.5) return(NA)
    unname(coef(lm(ind ~ ma + factor(hr %/% 6) + wkend, z))["ma"])
  })
  data.frame(location_id = id, hours = nrow(x), smoke_hours = nrow(sk),
             finf_dl = a[1], r2 = a[2], finf_dl_noevents = a2[1],
             finf_dl_nonsmoke = n0[1], finf_dl_smoke = s0[1],
             finf_out_0_10 = bslope[1], finf_out_10_25 = bslope[2], finf_out_25_50 = bslope[3], finf_out_50p = bslope[4])
 }))
}))
dbDisconnect(con, shutdown = TRUE)
dl <- merge(dl, nn, all.x = TRUE); dl$paired <- dl$m <= pair_m

# ---- 3. particle loss rate after indoor peaks -----------------------------------------------------------------
loss_one <- function(s) {                     # s = peak + next 6 hours; use the falling run from the peak
  if (is.character(s)) s <- suppressWarnings(as.numeric(strsplit(trimws(gsub("\\[|\\]|,", " ", s)), "\\s+")[[1]]))
  s <- unlist(s); if (length(s) < 7 || any(is.na(s[1:4]))) return(NA)
  k <- 1; while (k < 7 && !is.na(s[k + 1]) && s[k + 1] < s[k]) k <- k + 1
  if (k < 4) return(NA)                       # need >= 3 falling hours (3 drops)
  d <- -diff(s[1:k]); if (any(d <= 0)) return(NA)
  t <- seq_along(d); f <- lm.fit(cbind(1, t), log(d))
  r2 <- 1 - sum(f$residuals^2) / sum((log(d) - mean(log(d)))^2)
  rate <- -f$coefficients[2]
  if (is.na(r2) || r2 < 0.8 || rate <= 0.05 || rate > 5) NA else rate
}
evs$loss <- vapply(evs$seq, loss_one, numeric(1))
evs$nox_rise <- evs$noxw >= 3
evs$smoke <- as.logical(evs$smoke)
ev_out <- evs[, setdiff(names(evs), "seq")]
write.csv(ev_out, file.path(bdir, "indoor_events.csv"), row.names = FALSE)

hm <- do.call(rbind, lapply(split(evs, evs$location_id), function(e) {
  data.frame(location_id = e$location_id[1], events = nrow(e),
             events_per_week = NA,
             nox_events = sum(!is.na(e$noxw)), pct_nox_rise = 100 * mean(e$nox_rise, na.rm = TRUE),
             peak_hour = as.integer(names(which.max(table(e$hr)))),
             loss_n = sum(!is.na(e$loss)), loss_rate = median(e$loss, na.rm = TRUE),
             loss_n_smoke = sum(!is.na(e$loss) & e$smoke), loss_rate_smoke = median(e$loss[e$smoke], na.rm = TRUE),
             loss_n_clear = sum(!is.na(e$loss) & e$class %in% "0 no smoke (HMS)"),
             loss_rate_clear = median(e$loss[e$class %in% "0 no smoke (HMS)"], na.rm = TRUE))
}))
hm$loss_rate[hm$loss_n < 5] <- NA
hm$loss_rate_smoke[hm$loss_n_smoke < 3] <- NA
hm$loss_rate_clear[hm$loss_n_clear < 5] <- NA
hm$gas_cooking <- ifelse(hm$nox_events >= 20, hm$pct_nox_rise >= 25, NA)

# ---- assemble per home ---------------------------------------------------------------------------------------
home <- Reduce(function(a, b) merge(a, b, all = TRUE), list(dl, hm, act))
home$ac <- ifelse(home$hot_days >= 10, ifelse(home$tin_p95 >= noac_c, "no AC (hot indoors)", "AC likely"), NA)
vf <- file.path(rdir, "ventilation", "home_metrics.csv")
if (file.exists(vf)) home <- merge(home, read.csv(vf)[, c("location_id", "finf", "finf_warm", "aer", "indoor_generated_pm")], all.x = TRUE)
cf <- file.path(rdir, "census", "ag_indoor_tract.csv")
has_census <- file.exists(cf)
if (has_census) {
  ct <- read.csv(cf, stringsAsFactors = FALSE)
  ct <- ct[, intersect(c("location_id", "region", "median_income", "share_heat_gas", "urbanicity"), names(ct))]
  ct$income_group <- cut(ct$median_income, c(-Inf, 75000, 125000, Inf), c("< $75k", "$75-125k", "> $125k"))
  home <- merge(home, ct, all.x = TRUE)
}
# purifier-like: fast particle loss AND low infiltration (top / bottom quartile)
lq <- quantile(home$loss_rate, 0.75, na.rm = TRUE); fq <- quantile(home$finf_dl, 0.25, na.rm = TRUE)
home$purifier_like <- ifelse(is.na(home$loss_rate) | is.na(home$finf_dl), NA, home$loss_rate >= lq & home$finf_dl <= fq)
home$filtration_extra <- home$loss_rate - home$aer        # loss beyond air exchange (rough: deposition + filtration)
write.csv(home, file.path(bdir, "home_behaviour.csv"), row.names = FALSE)

# validation of the gas signature: burning gas also emits CO2, so peaks with a NOx rise in
# flagged homes should come with a larger CO2 jump (peak hour minus 2 h before) than other peaks
ej <- merge(evs[!is.na(evs$co2_jump) & abs(evs$co2_jump) < 3000 & !is.na(evs$nox_rise), c("location_id", "nox_rise", "co2_jump")],
            home[!is.na(home$gas_cooking), c("location_id", "gas_cooking")])
gas_check <- if (nrow(ej)) aggregate(co2_jump ~ gas_cooking + nox_rise, ej, function(v) c(peaks = length(v), median = median(v), mean = mean(v))) else NULL
if (!is.null(gas_check)) {
  gas_check <- do.call(data.frame, gas_check); names(gas_check) <- c("gas_cooking_home", "nox_rise_at_peak", "peaks", "co2_jump_median", "co2_jump_mean")
  gas_check[, 4:5] <- round(gas_check[, 4:5], 1)
  write.csv(gas_check, file.path(bdir, "gas_signature_co2_check.csv"), row.names = FALSE)
}

# ---- 2. regressions: CO2 anomalies on smoke days, by income, with temperature control ----------------------------
co2d$tbin <- cut(co2d$out_temp, c(-Inf, 0, 10, 20, 25, 30, Inf))
cl_lm <- function(y, X, gid) {                 # OLS with standard errors clustered by home
  ok <- complete.cases(y, X); y <- y[ok]; X <- X[ok, , drop = FALSE]; gid <- gid[ok]
  X <- X[, colSums(X != 0) > 0, drop = FALSE]
  qx <- qr(X); b <- qr.coef(qx, y); keep <- !is.na(b); X <- X[, keep, drop = FALSE]; b <- b[keep]
  u <- y - X %*% b; bread <- chol2inv(qr.R(qr(X)))
  meat <- crossprod(rowsum(X * as.vector(u), gid)); G <- length(unique(gid))
  V <- bread %*% meat %*% bread * G / (G - 1)
  data.frame(term = colnames(X), estimate = b, se = sqrt(diag(V)), n = length(y), homes = G)
}
co2_models <- NULL
if (has_census) {
  z <- merge(co2d[!co2d$wkend & co2d$class %in% c("0 no smoke (HMS)", "1 smoke aloft only", "2 surface +5-15",
                                                   "3 surface +15-35", "4 surface +35"), ],
             ct[, c("location_id", "income_group")], all.x = FALSE)
  z <- z[!is.na(z$income_group) & !is.na(z$tbin), ]
  z$smoke <- as.numeric(z$smoke)
  for (v in c("day_anom", "night_anom")) {
    X <- model.matrix(~ tbin + income_group + smoke:income_group, z)
    r <- cl_lm(z[[v]], X, z$location_id); r$outcome <- v
    co2_models <- rbind(co2_models, r)
  }
  z$diff <- z$day_anom - z$night_anom
  X <- model.matrix(~ tbin + income_group + smoke:income_group, z)
  r <- cl_lm(z$diff, X, z$location_id); r$outcome <- "day minus night"
  co2_models <- rbind(co2_models, r)
  co2_models <- co2_models[grepl("^income_group.*:smoke$|^smoke:income_group", co2_models$term), ]
  co2_models$term <- paste("smoke x income", sub(":smoke$", "", sub("^smoke:", "", sub("income_group", "", co2_models$term))))
  co2_models[, c("estimate", "se")] <- round(co2_models[, c("estimate", "se")], 1)
  write.csv(co2_models, file.path(bdir, "co2_occupancy_models.csv"), row.names = FALSE)
}
# all homes pooled, temperature-adjusted smoke effect (weekdays)
zz <- co2d[!co2d$wkend & !is.na(co2d$tbin) & co2d$class %in% c("0 no smoke (HMS)", "2 surface +5-15",
                                                              "3 surface +15-35", "4 surface +35"), ]
pooled <- do.call(rbind, lapply(c("day_anom", "night_anom"), function(v) {
  r <- cl_lm(zz[[v]], model.matrix(~ tbin + smoke, zz), zz$location_id); r$outcome <- v; r[r$term == "smokeTRUE", ] }))

# ---- summaries ----------------------------------------------------------------------------------------------------------
md <- function(x, d = 2) round(median(x, na.rm = TRUE), d)
iq <- function(x, d = 2) sprintf("%s [%s-%s], n=%d", md(x, d), round(quantile(x, .25, na.rm = TRUE), d),
                                 round(quantile(x, .75, na.rm = TRUE), d), sum(!is.na(x)))
by_group <- function(var, mets) {
  x <- home[!is.na(home[[var]]), ]
  if (!nrow(x)) return(NULL)
  do.call(rbind, lapply(split(x, x[[var]], drop = TRUE), function(d) {
    o <- data.frame(by = var, level = as.character(d[[var]][1]), homes = nrow(d))
    for (m in mets) if (m %in% names(d)) o[[m]] <- md(d[[m]])
    o
  }))
}
mets <- c("finf_dl", "finf_dl_smoke", "finf_dl_nonsmoke", "finf_warm", "loss_rate", "loss_rate_smoke", "pct_nox_rise", "indoor_generated_pm")
grp <- do.call(rbind, lapply(intersect(c("ac", "gas_cooking", "purifier_like", "income_group", "region", "urbanicity"), names(home)),
                             by_group, mets = mets))
write.csv(grp, file.path(bdir, "by_group.csv"), row.names = FALSE)

# ---- figures --------------------------------------------------------------------------------------------------------------
col_ag <- "#2a78d6"; col_ref <- "#eb6834"; col_fail <- "#d03b3b"
col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"
setup_par <- function(...) par(bg = col_bg, fg = col_axis, col.axis = col_muted, col.lab = col_ink2,
                               col.main = col_ink, family = "sans", las = 1, tcl = -0.25, mgp = c(2.4, 0.5, 0), ...)
qrow <- function(x) c(quantile(x, c(.25, .5, .75), na.rm = TRUE), n = sum(!is.na(x)))
range_plot <- function(st, labs, ylab, main, ref = NULL) {
  x <- seq_len(nrow(st))
  plot(x, st[, 2], type = "n", xlim = c(0.5, nrow(st) + 0.5), ylim = range(c(0, st[, 1:3]), na.rm = TRUE),
       xaxt = "n", xlab = "", ylab = ylab, main = main, font.main = 1, cex.main = 1)
  if (!is.null(ref)) abline(h = ref, col = col_grid)
  segments(x, st[, 1], x, st[, 3], col = col_ag, lwd = 6, lend = 1)
  points(x, st[, 2], pch = 21, bg = col_bg, col = col_ink, cex = 1.3)
  axis(1, at = x, labels = sprintf("%s\n(n=%d)", labs, st[, 4]), cex.axis = 0.75, padj = 0.5, col = NA)
}

# fig 11: infiltration by outdoor PM level, and smoke vs non-smoke
png(file.path(figdir, "fig11_infiltration_by_level.png"), width = 2200, height = 950, res = 170)
setup_par(mfrow = c(1, 2), mar = c(4.8, 4.4, 3, 1))
st <- t(sapply(c("finf_out_0_10", "finf_out_10_25", "finf_out_25_50", "finf_out_50p"), function(v) qrow(dl[[v]])))
range_plot(st, paste(bl, "ug/m3"), "Indoor rise per unit outdoor", "By outdoor PM2.5 level (4-h mean)", 0)
st <- t(sapply(c("finf_dl_nonsmoke", "finf_dl_smoke", "finf_dl", "finf_dl_noevents"), function(v) qrow(dl[[v]])))
range_plot(st, c("Non-smoke days", "Surface smoke days", "All hours", "All, no indoor\nsource hours"),
           "Infiltration (sum of lags 0-3 h)", "Hourly distributed-lag infiltration", 0)
invisible(dev.off())

# fig 12: CO2 on smoke days by income (temperature adjusted, weekdays)
if (!is.null(co2_models) && nrow(co2_models)) {
  png(file.path(figdir, "fig12_co2_smoke_by_income.png"), width = 2000, height = 950, res = 170)
  setup_par(mar = c(4.8, 4.6, 3, 1))
  levs <- unique(sub("smoke x income ", "", co2_models$term))
  outs <- c("day_anom", "night_anom", "day minus night"); cols <- c(col_ag, col_ink2, col_ref)
  y <- sapply(outs, function(o) co2_models$estimate[co2_models$outcome == o])
  s <- sapply(outs, function(o) co2_models$se[co2_models$outcome == o])
  yl <- range(c(0, y - 1.96 * s, y + 1.96 * s), na.rm = TRUE)
  yl[2] <- yl[2] + 0.35 * diff(yl)                       # room for the legend
  plot(NA, xlim = c(0.5, length(levs) + 0.5), ylim = yl, xaxt = "n", xlab = "Tract median household income",
       ylab = "CO2 change on smoke weekdays (ppm)", main = "")
  abline(h = 0, col = col_grid)
  for (k in seq_along(outs)) {
    xx <- seq_along(levs) + (k - 2) * 0.18
    segments(xx, y[, k] - 1.96 * s[, k], xx, y[, k] + 1.96 * s[, k], col = cols[k], lwd = 2)
    points(xx, y[, k], pch = 21, bg = cols[k], col = cols[k])
  }
  axis(1, at = seq_along(levs), labels = levs, col = NA)
  legend("topleft", c("Daytime 10-16", "Night 00-05", "Daytime minus night (staying home)"), col = cols, pch = 19,
         lwd = 2, bty = "n", cex = 0.8, text.col = col_ink2)
  mtext("Surface-smoke vs non-smoke weekdays, same home and month, adjusted for outdoor temperature; 95% CI clustered by home",
        side = 3, line = 1, cex = 0.75, col = col_ink)
  invisible(dev.off())
}

# fig 13: particle loss rate vs infiltration (purifier signature) + smoke vs clear loss
d13 <- home[!is.na(home$loss_rate) & !is.na(home$finf_dl), ]
if (nrow(d13)) {
  png(file.path(figdir, "fig13_loss_vs_infiltration.png"), width = 2200, height = 1000, res = 170)
  setup_par(mfrow = c(1, 2), mar = c(4.6, 4.6, 3, 1))
  cc <- ifelse(d13$purifier_like, col_ag, col_muted)
  plot(pmin(pmax(d13$finf_dl, -0.05), 1), pmin(d13$loss_rate, 4), pch = 21, bg = adjustcolor(cc, 0.5), col = cc,
       xlab = "Infiltration (distributed lag)", ylab = "Particle loss rate after indoor peaks (/h)")
  abline(v = fq, h = lq, col = col_grid, lty = 2)
  mtext(sprintf("%d homes; blue = fast loss and low infiltration (%d, likely air cleaners)", nrow(d13),
                sum(d13$purifier_like)), side = 3, line = 1, cex = 0.8, col = col_ink)
  w <- home[!is.na(home$loss_rate_smoke) & !is.na(home$loss_rate_clear), ]
  if (nrow(w)) {
    lim <- c(0, min(4, max(c(w$loss_rate_clear, w$loss_rate_smoke))))
    plot(pmin(w$loss_rate_clear, lim[2]), pmin(w$loss_rate_smoke, lim[2]), xlim = lim, ylim = lim, pch = 21,
         bg = adjustcolor(col_ag, 0.5), col = col_ag, xlab = "Loss rate, non-smoke days (/h)", ylab = "Loss rate, smoke days (/h)")
    abline(0, 1, col = col_grid, lty = 2)
    mtext(sprintf("%d homes; faster on smoke days in %d", nrow(w), sum(w$loss_rate_smoke > w$loss_rate_clear)),
          side = 3, line = 1, cex = 0.8, col = col_ink)
  }
  invisible(dev.off())
}

# fig 14: AC and gas cooking
png(file.path(figdir, "fig14_ac_gas.png"), width = 2200, height = 950, res = 170)
setup_par(mfrow = c(1, 2), mar = c(4.8, 4.4, 3, 1))
for (v in c("ac", "gas_cooking")) {
  x <- home[!is.na(home[[v]]), ]
  if (!nrow(x)) { plot.new(); next }
  lv <- sort(unique(as.character(x[[v]])))
  m <- if (v == "ac") "finf_warm" else "indoor_generated_pm"
  if (!m %in% names(x)) m <- "finf_dl"
  st <- t(sapply(lv, function(l) qrow(x[[m]][as.character(x[[v]]) == l])))
  range_plot(st, if (v == "gas_cooking") c("No NOx with peaks", "NOx-index rise\nat >= 25% of peaks") else lv,
             c(finf_warm = "Infiltration, warm nights", indoor_generated_pm = "Indoor-generated PM2.5 (ug/m3)",
               finf_dl = "Infiltration")[m],
             if (v == "ac") "Air conditioning (indoor p95 on hot days)" else "Indoor NOx-index signature (not validated)", 0)
}
invisible(dev.off())

# ---- console -------------------------------------------------------------------------------------------------------------------
cat(sprintf("Indoor homes with an outdoor sensor <= %d m: %d (<= %d m: %d) | fitted (>= 500 paired hours): %d\n\n",
            near_m, nrow(nn), pair_m, sum(nn$m <= pair_m), nrow(dl)))
cat("1. Distributed-lag infiltration (sum of lags 0-3 h), median [IQR]\n")
for (v in c("finf_dl", "finf_dl_noevents", "finf_dl_nonsmoke", "finf_dl_smoke")) cat(sprintf("   %-18s %s\n", v, iq(dl[[v]])))
cat("   paired homes only (<= 100 m):", iq(dl$finf_dl[dl$paired]), "\n")
cat("   by outdoor PM2.5 (4-h mean):\n")
for (k in seq_along(bl)) cat(sprintf("     %-6s ug/m3  %s\n", bl[k], iq(dl[[c("finf_out_0_10", "finf_out_10_25", "finf_out_25_50", "finf_out_50p")[k]]])))
w <- dl[!is.na(dl$finf_dl_smoke) & !is.na(dl$finf_dl_nonsmoke), ]
if (nrow(w)) cat(sprintf("   lower on smoke days in %d of %d homes\n", sum(w$finf_dl_smoke < w$finf_dl_nonsmoke), nrow(w)))

cat("\n2. Indoor CO2 on surface-smoke weekdays vs non-smoke (same home, month), adjusted for outdoor temperature (ppm, SE by home):\n")
print(transform(pooled[, c("outcome", "estimate", "se", "n", "homes")], estimate = round(estimate, 1), se = round(se, 1)), row.names = FALSE)
if (!is.null(co2_models)) { cat("   by tract income:\n"); print(co2_models[, c("outcome", "term", "estimate", "se", "homes")], row.names = FALSE) }

cat(sprintf("\n3. Indoor PM peaks: %d events in %d homes; loss-rate fits: %d\n", nrow(evs), length(unique(evs$location_id)), sum(!is.na(evs$loss))))
cat("   loss rate per home (/h):", iq(home$loss_rate), "\n")
w <- home[!is.na(home$loss_rate_smoke) & !is.na(home$loss_rate_clear), ]
if (nrow(w)) cat(sprintf("   smoke vs non-smoke days: %s vs %s; faster on smoke days in %d of %d homes\n",
                         md(w$loss_rate_smoke), md(w$loss_rate_clear), sum(w$loss_rate_smoke > w$loss_rate_clear), nrow(w)))
cat("   loss beyond air exchange (loss - CO2 air change rate):", iq(home$filtration_extra), "\n")
cat(sprintf("   purifier-like homes (loss >= %.2f /h and infiltration <= %.2f): %d of %d\n", lq, fq,
            sum(home$purifier_like, na.rm = TRUE), sum(!is.na(home$purifier_like))))

cat(sprintf("\n4. Hot-day indoor temperature (outdoor daily mean >= %g C, >= 10 days): %d homes\n", hot_c, sum(!is.na(home$ac))))
print(table(home$ac))
cat(sprintf("\n5. NOx-index signature, not validated as gas cooking (>= 20 peaks with NOx data, >= 25%% with NOx index >= 3 within 1 h): %d of %d homes\n",
            sum(home$gas_cooking, na.rm = TRUE), sum(!is.na(home$gas_cooking))))
if (!is.null(gas_check)) { cat("   check - CO2 jump (ppm, peak hour minus 2 h before) at indoor PM peaks:
"); print(gas_check, row.names = FALSE) }
cat("   most common local hour of indoor peaks:", names(sort(table(home$peak_hour), decreasing = TRUE))[1:3], "\n")

cat("\nBy group (medians across homes):\n"); print(grp, row.names = FALSE)
cat("\nFiles in", bdir, "| figures fig11-fig14 in", figdir, "\n")
