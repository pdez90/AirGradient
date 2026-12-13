# 36_smoke_heat_hourly.R
# Hourly and mechanism analyses for the smoke + heat result (North American and European homes).
#
# A. Hours with both hazards indoors. Each hour of each warm-season day is put in one of four groups:
#    indoor temperature >= 26 C or not, and indoor PM2.5 elevated or not. "Elevated" is an analytical cutoff,
#    not a health standard: (i) >= 15 ug/m3, or (ii) >= 5 ug/m3 above the home's usual level (its median on days
#    with neither smoke nor heat). 28 C is used as a second temperature cutoff.
# B. Night cooling. For each evening we find the first hour from 16:00 on when outdoor air becomes cooler than
#    indoor air (it was warmer the hour before), and follow indoor temperature, CO2 and PM2.5 from 4 hours before
#    to 8 hours after. If homes are cooled by opening windows, indoor temperature and CO2 should fall and indoor
#    PM2.5 should follow outdoor PM2.5 more closely after that hour.
# C. Thermal response of each home, from days with neither smoke nor heat only: how much the indoor daily mean
#    rises per degree outdoors (slope) and the indoor day-night swing. Homes are put in four groups by the pooled
#    medians of the two, and the heat x outdoor PM2.5 interaction is re-estimated within groups and with the
#    groups in the pooled regional model (does the regional difference shrink?).
# D. Progression through a heatwave: day 1, 2 and 3 or later of each heatwave.
# E. The same outdoor conditions in both regions: indoor temperature, indoor PM2.5 and the share of home-days
#    with both hazards, in bands of outdoor temperature and outdoor PM2.5 that occur in both regions.
# F. CO2 and protection from smoke: homes grouped by whether smoke-day indoor PM2.5 was below what their clear
#    days predict and whether CO2 rose on smoke days.
#
# Inputs : data/parquet/hourly_*.parquet, ag_sites.csv, smoke_heat/home_day.csv.gz (32),
#          behaviour/home_behaviour.csv (16, optional, for particle loss rates)
# Outputs: data/derived/smoke_heat/{home_hour.parquet, hours_both.csv, hours_both_matched.csv, night_cooling.csv,
#          night_cooling_coupling.csv, thermal_groups.csv, thermal_models.csv, heatwave_day.csv, scenarios.csv,
#          co2_protection.csv}

suppressPackageStartupMessages({ library(DBI); library(duckdb) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "smoke_heat")
op <- options(width = 230)
need <- function(f) { p <- file.path(rdir, f); if (!file.exists(p)) stop("missing ", f, " - run the script that makes it first"); p }
REG <- c("North America", "Europe")

# ---- 1. hourly indoor and outdoor PM2.5, temperature and CO2 for the homes of script 32 --------
hfile <- file.path(odir, "home_hour.parquet")
if (!file.exists(hfile)) {
  con <- dbConnect(duckdb())                       # utc_time is a plain TIMESTAMP, so no time-zone setting is needed
  q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
  q("CREATE MACRO epa(pa, rh) AS CASE
     WHEN pa IS NULL OR rh IS NULL THEN NULL
     WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
     WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
     WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
     WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                        + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
     ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END")
  q("CREATE TABLE sites AS SELECT location_id, location_type, lat, lon FROM read_csv('%s', nullstr = 'NA')
     WHERE lat IS NOT NULL AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", need("ag_sites.csv"))
  q("CREATE TABLE homes AS SELECT DISTINCT h.location_id, s.lat, s.lon FROM read_csv('%s') h JOIN sites s USING (location_id)
     WHERE h.rgroup IN ('North America', 'Europe')", need("smoke_heat/home_day.csv.gz"))
  # outdoor reference as in scripts 21 and 24: the monitor within 100 m if there is one, otherwise the median within 25 km
  q("CREATE TABLE dist AS SELECT i.location_id AS in_id, o.location_id AS out_id,
       2 * 6371000 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) + cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
     FROM homes i JOIN sites o ON o.location_type = 'Outdoor' AND abs(o.lat - i.lat) < 0.3 AND abs(o.lon - i.lon) < 0.5")
  q("DELETE FROM dist WHERE m > 25000")
  q("CREATE TABLE hh (location_id INTEGER, lt TIMESTAMP, in_pm DOUBLE, in_t DOUBLE, in_co2 DOUBLE, out_pm DOUBLE, out_t DOUBLE)")
  for (f in sort(Sys.glob(file.path(root, "data", "parquet", "hourly_*.parquet")))) for (mm in 4:10) {   # one year-month at a time keeps memory low
    q("CREATE OR REPLACE TABLE h AS
       WITH x AS (SELECT location_id, utc_time, avg(pm25_raw) pm, avg(rh_raw) rh, avg(pm1) pm1, avg(pm10) pm10, avg(co2_raw) co2,
                         avg(temp_raw) traw, avg(coalesce(temp_corr, temp_raw)) tc
                  FROM read_parquet('%s') WHERE month(utc_time) = %d AND location_id IN (SELECT location_id FROM homes UNION SELECT out_id FROM dist) GROUP BY 1, 2)
       SELECT location_id, utc_time,
         epa(CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END, rh) AS pm,
         CASE WHEN co2 BETWEEN 300 AND 10000 THEN co2 END AS co2, CASE WHEN traw BETWEEN 5 AND 45 THEN traw END AS t_in,
         CASE WHEN tc BETWEEN -40 AND 60 THEN tc END AS t_out FROM x", f, mm)
    q("CREATE OR REPLACE TABLE ref AS SELECT d.in_id AS location_id, o.utc_time,
         coalesce(arg_min(o.pm, d.m) FILTER (WHERE d.m <= 100 AND o.pm IS NOT NULL), median(o.pm)) AS out_pm,
         coalesce(arg_min(o.t_out, d.m) FILTER (WHERE d.m <= 100 AND o.t_out IS NOT NULL), median(o.t_out)) AS out_t
       FROM dist d JOIN h o ON o.location_id = d.out_id GROUP BY 1, 2")
    q("INSERT INTO hh SELECT i.location_id, i.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
         round(i.pm, 2), round(i.t_in, 2), round(i.co2, 0), round(r.out_pm, 2), round(r.out_t, 2)
       FROM h i JOIN homes s USING (location_id) LEFT JOIN ref r USING (location_id, utc_time)
       WHERE month(i.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER))) BETWEEN 5 AND 9")
  }
  q("COPY hh TO '%s' (FORMAT parquet, COMPRESSION zstd)", hfile)
  dbDisconnect(con, shutdown = TRUE)
}
con <- dbConnect(duckdb())
hh <- dbGetQuery(con, sprintf("SELECT location_id, CAST(lt AS DATE) AS date, hour(lt) AS hr, in_pm, in_t, in_co2, out_pm, out_t FROM read_parquet('%s')", hfile))
dbDisconnect(con, shutdown = TRUE)
hh$date <- as.Date(hh$date)

# ---- 2. home-days and flags, as in script 32 ---------------------------------------------------
d <- read.csv(need("smoke_heat/home_day.csv.gz"), stringsAsFactors = FALSE)
d$date <- as.Date(d$date)
mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) {
  if (nrow(z) < 60) return(NULL)
  s <- z$out_temp > unname(quantile(z$out_temp, 0.95))
  new <- !s | c(TRUE, diff(as.numeric(z$date)) != 1) | !c(FALSE, head(s, -1)); rid <- cumsum(new)
  z$heat <- s & ave(as.numeric(s), rid, FUN = sum) >= 2
  z$hw_day <- ifelse(z$heat, ave(as.numeric(s), rid, FUN = cumsum), 0)        # 1, 2, 3 ... within a heatwave
  z }))
d$cls <- as.integer(substr(d$class, 1, 1))
d$smoke <- ifelse(d$cls %in% 2:4, TRUE, ifelse(d$cls %in% 0, FALSE, NA))
d <- d[!is.na(d$smoke) & d$rgroup %in% REG, ]
lab <- c("neither", "heat only", "smoke only", "smoke + heat")
d$type <- factor(lab[1 + d$heat + 2 * d$smoke], levels = lab)
d$region <- factor(d$rgroup, levels = REG)
d$h <- as.numeric(d$heat); d$s <- as.numeric(d$smoke); d$eu <- as.numeric(d$rgroup == "Europe")
key <- function(id, date) paste(id, as.integer(date))
d$key <- key(d$location_id, d$date)
med <- function(x) if (sum(!is.na(x)) >= 5) median(x, na.rm = TRUE) else NA
mean_ <- function(x) if (sum(!is.na(x))) mean(x, na.rm = TRUE) else NA
cat(sprintf("Home-days: %s in %s homes; hourly rows: %s\n", format(nrow(d), big.mark = ","), length(unique(d$location_id)), format(nrow(hh), big.mark = ",")))

# fixed-effects regression, standard errors clustered by home
fe <- function(df, y, xs) {
  df <- df[complete.cases(df[, c(y, xs)]), ]
  keep <- names(which(table(df$location_id) >= 10)); df <- df[df$location_id %in% keep, ]
  if (length(keep) < 20) return(NULL)
  dm <- function(v) v - ave(v, df$location_id)
  X <- sapply(xs, function(v) dm(as.numeric(df[[v]]))); Y <- dm(df[[y]])
  if (any(apply(X, 2, sd) == 0)) return(NULL)
  XtXi <- solve(crossprod(X)); b <- as.vector(XtXi %*% crossprod(X, Y)); u <- as.vector(Y - X %*% b)
  S <- rowsum(X * u, df$location_id); G <- nrow(S); N <- nrow(X)
  V <- XtXi %*% crossprod(S) %*% XtXi * (G / (G - 1)) * ((N - 1) / (N - ncol(X) - G))
  data.frame(term = xs, estimate = round(b, 4), se = round(sqrt(diag(V)), 4), p = signif(2 * pnorm(-abs(b / sqrt(diag(V)))), 2), homes = G, n = N)
}

# ---- 3. A. hours with both hazards --------------------------------------------------------------
i <- match(key(hh$location_id, hh$date), d$key)
a <- hh[!is.na(i) & !is.na(hh$in_t) & !is.na(hh$in_pm), ]; i <- i[!is.na(i) & !is.na(hh$in_t) & !is.na(hh$in_pm)]
a$type <- d$type[i]; a$region <- d$region[i]; a$out_temp <- d$out_temp[i]; a$out_ref <- d$out_ref[i]
usual <- tapply(a$in_pm[a$type == "neither"], a$location_id[a$type == "neither"], median)
a$usual <- usual[as.character(a$location_id)]
a$night <- a$hr <= 5
longest <- function(x) { r <- rle(x); if (any(r$values)) max(r$lengths[r$values]) else 0L }
both_tab <- function(a, hot_c, pm_def, label) {
  hot <- a$in_t >= hot_c
  pm <- if (pm_def == "abs") a$in_pm >= 15 else a$in_pm >= a$usual + 5
  ok <- !is.na(pm); a <- a[ok, ]; hot <- hot[ok]; pm <- pm[ok]
  cat4 <- ifelse(hot & pm, "both", ifelse(hot, "heat only", ifelse(pm, "PM2.5 only", "neither hazard")))
  g <- paste(a$region, a$type, a$location_id, sep = "|")
  ph <- data.frame(g = sort(unique(g)))
  for (k in c("both", "heat only", "PM2.5 only", "neither hazard")) ph[[k]] <- as.vector(tapply(cat4 == k, g, mean)[ph$g])
  ph$hours <- as.vector(table(g)[ph$g]); ph$both_h_per_day <- 24 * ph$both
  ph$both_night <- as.vector(tapply(ifelse(a$night, cat4 == "both", NA), g, mean_)[ph$g])
  ph$both_day <- as.vector(tapply(ifelse(!a$night, cat4 == "both", NA), g, mean_)[ph$g])
  o <- order(a$location_id, a$date, a$hr)
  ph$longest <- as.vector(tapply((cat4 == "both")[o], g[o], longest)[ph$g])
  sp <- do.call(rbind, strsplit(ph$g, "|", fixed = TRUE)); ph$region <- sp[, 1]; ph$type <- sp[, 2]
  ph <- ph[ph$hours >= 12, ]
  do.call(rbind, lapply(split(ph, list(ph$region, ph$type), drop = TRUE), function(z) data.frame(
    definition = label, region = z$region[1], day_type = z$type[1], homes = nrow(z), hours = sum(z$hours),
    pct_both = round(100 * mean(z$both), 1), pct_heat_only = round(100 * mean(z$`heat only`), 1),
    pct_pm_only = round(100 * mean(z$`PM2.5 only`), 1), pct_neither = round(100 * mean(z$`neither hazard`), 1),
    both_hours_per_day = round(mean(z$both_h_per_day), 2), pct_homes_any_both = round(100 * mean(z$both > 0), 1),
    median_longest_run_h = median(z$longest), pct_both_night = round(100 * mean(z$both_night, na.rm = TRUE), 1),
    pct_both_daytime = round(100 * mean(z$both_day, na.rm = TRUE), 1))))
}
hb <- rbind(both_tab(a, 26, "abs", ">= 26 C and >= 15 ug/m3"), both_tab(a, 26, "rel", ">= 26 C and >= usual + 5 ug/m3"),
            both_tab(a, 28, "abs", ">= 28 C and >= 15 ug/m3"), both_tab(a, 28, "rel", ">= 28 C and >= usual + 5 ug/m3"))
hb <- hb[order(hb$definition, match(hb$region, REG), match(hb$day_type, lab)), ]
write.csv(hb, file.path(odir, "hours_both.csv"), row.names = FALSE)
cat("\nA. Share of hours in each indoor condition (mean across homes of each home's share):\n")
print(hb[hb$definition == ">= 26 C and >= 15 ug/m3", -1], row.names = FALSE)
cat("\nSmoke + heat days under the other definitions:\n"); print(hb[hb$day_type == "smoke + heat" & hb$definition != ">= 26 C and >= 15 ug/m3", c(1, 2, 4, 6:9, 10, 11)], row.names = FALSE)
am <- a[a$type == "smoke + heat" & a$out_temp >= 27 & a$out_temp < 33 & !is.na(a$out_ref) & a$out_ref >= 10 & a$out_ref < 35, ]
hbm <- rbind(both_tab(am, 26, "abs", ">= 26 C and >= 15 ug/m3"), both_tab(am, 26, "rel", ">= 26 C and >= usual + 5 ug/m3"))
hbm <- hbm[order(hbm$definition, match(hbm$region, REG)), ]
write.csv(hbm, file.path(odir, "hours_both_matched.csv"), row.names = FALSE)
cat("\nSmoke + heat days with the same outdoor conditions (daily mean 27-33 C and 10-35 ug/m3):\n"); print(hbm[, c(1, 2, 4:11)], row.names = FALSE)
for (df in unique(hbm$definition)) { z <- hbm[hbm$definition == df, ]
  if (nrow(z) == 2) cat(sprintf("  %s: Europe/North America ratio of hours with both hazards = %.1f\n", df, z$both_hours_per_day[z$region == "Europe"] / z$both_hours_per_day[z$region == "North America"])) }

# ---- 4. B. night cooling ------------------------------------------------------------------------
# evenings run from noon to the next noon; k = hours since noon
ev_date <- hh$date - (hh$hr < 12); k <- (hh$hr - 12) %% 24
ek <- key(hh$location_id, ev_date); j <- match(ek, d$key)
u <- !is.na(j); ids <- unique(ek[u]); row <- match(ek[u], ids)
mat <- function(v) { m <- matrix(NA_real_, length(ids), 24); m[cbind(row, k[u] + 1)] <- v[u]; m }
Tin <- mat(hh$in_t); Tout <- mat(hh$out_t); Co2 <- mat(hh$in_co2); Pin <- mat(hh$in_pm); Pout <- mat(hh$out_pm)
cool <- Tout < Tin; cross <- cool[, 5:16] & !cool[, 4:15]            # first becomes cooler outdoors at 16:00-03:00
cross[is.na(cross)] <- FALSE
t0 <- apply(cross, 1, function(r) if (any(r)) which(r)[1] + 4 else NA)   # column index (1 = noon)
e <- which(!is.na(t0)); dj <- match(ids, d$key)
rel <- -4:8
grab <- function(M) sapply(rel, function(r) { col <- t0[e] + r; ok <- col >= 1 & col <= 24; v <- rep(NA_real_, length(e)); v[ok] <- M[cbind(e[ok], col[ok])]; v })
gT <- grab(Tin); gC <- grab(Co2); gPi <- grab(Pin); gPo <- grab(Pout); gTo <- grab(Tout)
z0 <- which(rel == 0)
E <- data.frame(location_id = d$location_id[dj[e]], region = d$region[dj[e]], type = d$type[dj[e]], clock = (t0[e] - 1 + 12) %% 24)
nc <- do.call(rbind, lapply(split(seq_len(nrow(E)), list(E$region, E$type), drop = TRUE), function(ix) {
  hm <- function(M) { x <- M[ix, , drop = FALSE] - M[ix, z0]; apply(x, 2, function(col) mean(tapply(col, E$location_id[ix], mean_), na.rm = TRUE)) }
  data.frame(region = E$region[ix[1]], day_type = E$type[ix[1]], evenings = length(ix), homes = length(unique(E$location_id[ix])),
             median_clock_hour = median(E$clock[ix]), hour = rel, indoor_temp_change = round(hm(gT), 2), outdoor_temp_change = round(hm(gTo), 2),
             co2_change = round(hm(gC), 1), indoor_pm_change = round(hm(gPi), 2), outdoor_pm_change = round(hm(gPo), 2))
}))
tot <- table(d$region[dj], d$type[dj])
nc$pct_evenings_with_crossing <- round(100 * nc$evenings / as.vector(tot[cbind(as.character(nc$region), as.character(nc$day_type))]), 1)
nc <- nc[order(match(nc$region, REG), match(nc$day_type, lab), nc$hour), ]
write.csv(nc, file.path(odir, "night_cooling.csv"), row.names = FALSE)
cat("\nB. Night cooling: change from the hour outdoor air first becomes cooler than indoor air (mean across homes), 6 hours later:\n")
print(nc[nc$hour == 6, c("region", "day_type", "evenings", "homes", "pct_evenings_with_crossing", "median_clock_hour", "indoor_temp_change", "outdoor_temp_change", "co2_change", "indoor_pm_change", "outdoor_pm_change")], row.names = FALSE)
# does indoor PM2.5 follow outdoor PM2.5 more closely after that hour? hourly values, each home its own intercept
L <- data.frame(location_id = rep(E$location_id, length(rel)), region = rep(E$region, length(rel)), type = rep(E$type, length(rel)),
                rel = rep(rel, each = nrow(E)), in_pm = as.vector(gPi), out_pm = as.vector(gPo))
L$after <- as.numeric(L$rel >= 1); L$out_after <- L$out_pm * L$after
cp <- do.call(rbind, lapply(split(L, list(L$region, L$type), drop = TRUE), function(z) { r <- fe(z, "in_pm", c("out_pm", "out_after", "after"))
  if (is.null(r)) NULL else cbind(region = z$region[1], day_type = z$type[1], r) }))
cp$term <- c(out_pm = "outdoor PM2.5 (before)", out_after = "change in slope after outdoor air is cooler", after = "after (level)")[cp$term]
write.csv(cp, file.path(odir, "night_cooling_coupling.csv"), row.names = FALSE)
cat("\nHourly indoor on outdoor PM2.5 before and after that hour (home fixed effects):\n"); print(cp[cp$term != "after (level)", ], row.names = FALSE)

# ---- 5. C. thermal response groups, from days with neither smoke nor heat ----------------------
b <- d[d$type == "neither" & d$out_temp >= 18 & !is.na(d$in_mean), ]
hh$key <- key(hh$location_id, hh$date)
hb_ <- hh[hh$key %in% b$key & !is.na(hh$in_t), c("key", "in_t")]
rng <- tapply(hb_$in_t, hb_$key, function(x) if (length(x) >= 18) max(x) - min(x) else NA)
b$swing <- as.vector(rng[b$key])
th <- do.call(rbind, lapply(split(b, b$location_id), function(z) { if (nrow(z) < 20 || sd(z$out_temp) < 1) return(NULL)
  data.frame(location_id = z$location_id[1], region = z$region[1], slope = unname(coef(lm(in_mean ~ out_temp, z))[2]),
             swing = mean(z$swing, na.rm = TRUE), warm_days = nrow(z), indoor_mean = mean(z$in_mean)) }))
th <- th[!is.na(th$swing), ]
ms <- median(th$slope); mw <- median(th$swing)
glab <- c("stable (low slope, small swing)", "low slope, large swing", "follows outdoors, small swing (stays warm)", "follows outdoors, large swing (cools at night)")
th$group <- factor(glab[1 + (th$swing >= mw) + 2 * (th$slope >= ms)], levels = glab)
tg <- do.call(rbind, lapply(split(th, list(th$region, th$group), drop = TRUE), function(z) data.frame(region = z$region[1], group = z$group[1], homes = nrow(z),
  median_slope = round(median(z$slope), 2), median_swing_c = round(median(z$swing), 2), median_indoor_c = round(median(z$indoor_mean), 1))))
tg$pct_of_region <- round(100 * tg$homes / as.vector(table(th$region)[as.character(tg$region)]), 1)
tg <- tg[order(match(tg$region, REG), tg$group), ]
write.csv(tg, file.path(odir, "thermal_groups.csv"), row.names = FALSE)
cat(sprintf("\nC. Thermal response from days with neither smoke nor heat (outdoor >= 18 C, >= 20 days): %d homes; pooled medians: slope %.2f C per C, swing %.2f C\n", nrow(th), ms, mw))
print(tg, row.names = FALSE)
d$tgroup <- th$group[match(d$location_id, th$location_id)]
d$out_x_heat <- (d$out_ref - 10) * d$h
tm <- do.call(rbind, lapply(glab, function(gk) do.call(rbind, lapply(REG, function(r) { x <- fe(d[!is.na(d$tgroup) & d$tgroup == gk & d$rgroup == r, ], "in_pm", c("out_ref", "out_x_heat", "h"))
  if (is.null(x)) NULL else cbind(model = "by thermal group", region = r, group = gk, x) }))))
tm <- tm[tm$term == "out_x_heat", ]
d$out_eu <- d$out_ref * d$eu; d$heat_eu <- d$h * d$eu; d$out_x_heat_eu <- d$out_x_heat * d$eu
dd <- d[!is.na(d$tgroup), ]
base_x <- c("out_ref", "h", "out_x_heat", "out_eu", "heat_eu", "out_x_heat_eu")
gx <- c()
for (gi in 2:4) for (v in c("out_ref", "h", "out_x_heat")) { nm <- paste0(v, "_g", gi); dd[[nm]] <- dd[[v]] * (as.integer(dd$tgroup) == gi); gx <- c(gx, nm) }
p1 <- fe(dd, "in_pm", base_x); p2 <- fe(dd, "in_pm", c(base_x, gx))
pm_ <- rbind(cbind(model = "pooled, homes with a thermal group", region = "Europe minus North America", group = "not adjusted", p1[p1$term == "out_x_heat_eu", ]),
             cbind(model = "pooled, homes with a thermal group", region = "Europe minus North America", group = "adjusted for thermal group", p2[p2$term == "out_x_heat_eu", ]))
tm <- rbind(tm, pm_); tm$term <- "change in share of outdoor PM2.5 indoors on heatwave days"
write.csv(tm, file.path(odir, "thermal_models.csv"), row.names = FALSE)
cat("\nHeat x outdoor PM2.5 interaction within thermal groups, and the regional difference with and without the groups:\n"); print(tm[, -4], row.names = FALSE)

# ---- 6. D. progression through a heatwave ------------------------------------------------------
d$hw3 <- pmin(d$hw_day, 3)
for (kk in 1:3) { d[[paste0("hd", kk)]] <- as.numeric(d$hw3 == kk); d[[paste0("out_x_hd", kk)]] <- (d$out_ref - 10) * d[[paste0("hd", kk)]] }
hwm <- do.call(rbind, lapply(REG, function(r) { z <- d[d$rgroup == r, ]
  x1 <- fe(z, "in_pm", c("out_ref", "out_x_hd1", "out_x_hd2", "out_x_hd3", "hd1", "hd2", "hd3"))
  x2 <- fe(z, "in_mean", c("out_temp", "hd1", "hd2", "hd3")); x3 <- fe(z, "in_night", c("out_temp", "hd1", "hd2", "hd3")); x4 <- fe(z, "co2_anom", c("hd1", "hd2", "hd3"))
  rbind(cbind(region = r, outcome = "share of outdoor PM2.5 indoors: change", x1[grepl("out_x_hd", x1$term), ]),
        cbind(region = r, outcome = "indoor daily mean, given outdoor temperature (C)", x2[grepl("^hd", x2$term), ]),
        cbind(region = r, outcome = "indoor night temperature, given outdoor temperature (C)", x3[grepl("^hd", x3$term), ]),
        cbind(region = r, outcome = "CO2 anomaly (ppm)", x4)) }))
hwm$heatwave_day <- c("1" = "day 1", "2" = "day 2", "3" = "day 3 or later")[sub(".*hd", "", hwm$term)]
kd <- paste(hwm$region, sub(".*hd", "", hwm$term)); kk <- paste(d$rgroup, d$hw3)
hwm$home_days <- as.vector(table(kk)[kd]); hwm$smoke_days <- as.vector(tapply(d$s, kk, sum)[kd])
hwm <- hwm[, c("region", "outcome", "heatwave_day", "estimate", "se", "p", "homes", "home_days", "smoke_days")]
write.csv(hwm, file.path(odir, "heatwave_day.csv"), row.names = FALSE)
cat("\nD. By day of the heatwave (home fixed effects; estimates relative to days outside heatwaves):\n"); print(hwm, row.names = FALSE)

# ---- 7. E. the same outdoor conditions in both regions -------------------------------------------
d$tb <- cut(d$out_temp, c(15, 20, 25, 30, 40), right = FALSE, labels = c("15-20", "20-25", "25-30", ">=30"))
d$pb <- cut(d$out_ref, c(0, 10, 25, 50, Inf), right = FALSE, labels = c("<10", "10-25", "25-50", ">=50"))
d$both_day <- as.numeric(d$in_mean >= 26 & d$in_pm >= 15)
x <- d[!is.na(d$tb) & !is.na(d$pb) & !is.na(d$in_pm) & !is.na(d$in_mean), ]
phs <- aggregate(cbind(in_mean, in_pm, both_day, h26, n = 1) ~ location_id + rgroup + tb + pb, cbind(x[, c("location_id", "rgroup", "tb", "pb", "in_mean", "in_pm", "both_day", "h26")]), mean)
cnt <- aggregate(n ~ location_id + rgroup + tb + pb, cbind(x[, c("location_id", "rgroup", "tb", "pb")], n = 1), sum)
sc <- do.call(rbind, lapply(split(phs, list(phs$rgroup, phs$tb, phs$pb), drop = TRUE), function(z) data.frame(region = z$rgroup[1], outdoor_temp_c = z$tb[1], outdoor_pm = z$pb[1],
  homes = nrow(z), indoor_temp = round(mean(z$in_mean), 1), indoor_pm = round(mean(z$in_pm), 1), hours_ge26 = round(mean(z$h26), 1), pct_days_both = round(100 * mean(z$both_day), 1))))
sc$home_days <- sapply(seq_len(nrow(sc)), function(k) sum(cnt$n[cnt$rgroup == sc$region[k] & cnt$tb == sc$outdoor_temp_c[k] & cnt$pb == sc$outdoor_pm[k]]))
okc <- with(sc, tapply(homes >= 20 & home_days >= 50, paste(outdoor_temp_c, outdoor_pm), function(v) length(v) == 2 && all(v)))
sc <- sc[okc[paste(sc$outdoor_temp_c, sc$outdoor_pm)] %in% TRUE, ]
sc <- sc[order(sc$outdoor_temp_c, sc$outdoor_pm, match(sc$region, REG)), ]
write.csv(sc, file.path(odir, "scenarios.csv"), row.names = FALSE)
cat("\nE. Same outdoor conditions (bands with >= 20 homes and >= 50 home-days in both regions; mean across homes; 'both' = daily mean >= 26 C and >= 15 ug/m3):\n"); print(sc, row.names = FALSE)

# ---- 8. F. CO2 and protection from smoke --------------------------------------------------------
pr <- do.call(rbind, lapply(split(d, d$location_id), function(z) { cl <- z[!z$smoke & !is.na(z$in_pm) & !is.na(z$out_ref), ]; sm <- z[z$smoke & !is.na(z$in_pm) & !is.na(z$out_ref), ]
  if (nrow(cl) < 20 || nrow(sm) < 5 || sd(cl$out_ref) == 0) return(NULL)
  f <- lm(in_pm ~ out_ref, cl); ex <- pmax(predict(f, sm), 0.5)
  hw <- z$in_mean[z$heat]; ot <- z$in_mean[!z$heat]
  data.frame(location_id = z$location_id[1], region = z$region[1], protection = median(sm$in_pm / ex), co2_change = median(sm$co2_anom, na.rm = TRUE),
             smoke_days = nrow(sm), heat_rise = if (length(hw) >= 2) mean(hw, na.rm = TRUE) - mean(ot, na.rm = TRUE) else NA,
             h26_smoke = mean(sm$h26, na.rm = TRUE)) }))
pr <- pr[!is.na(pr$co2_change), ]
pr$swing <- th$swing[match(pr$location_id, th$location_id)]; pr$slope <- th$slope[match(pr$location_id, th$location_id)]
bf <- file.path(rdir, "behaviour", "home_behaviour.csv")
pr$loss_rate <- if (file.exists(bf)) { hbv <- read.csv(bf, stringsAsFactors = FALSE); hbv$loss_rate[match(pr$location_id, hbv$location_id)] } else NA
pr$grp <- paste(ifelse(pr$protection < 1, "less indoor PM2.5 than expected", "as much or more than expected"), ifelse(pr$co2_change > 0, "CO2 up", "CO2 flat or down"), sep = "; ")
cpn <- do.call(rbind, lapply(split(pr, list(pr$region, pr$grp), drop = TRUE), function(z) data.frame(region = z$region[1], group = z$grp[1], homes = nrow(z),
  median_protection = round(median(z$protection), 2), median_co2_change = round(median(z$co2_change), 0), heatwave_indoor_rise_c = round(med(z$heat_rise), 2),
  hours_ge26_smoke_days = round(med(z$h26_smoke), 1), thermal_slope = round(med(z$slope), 2), day_night_swing_c = round(med(z$swing), 2),
  particle_loss_rate_per_h = round(med(z$loss_rate), 2), homes_with_loss_rate = sum(!is.na(z$loss_rate)))))
cpn$pct_of_region <- round(100 * cpn$homes / as.vector(table(pr$region)[as.character(cpn$region)]), 1)
rho <- sapply(REG, function(r) cor(pr$protection[pr$region == r], pr$co2_change[pr$region == r], method = "spearman"))
cpn <- cpn[order(match(cpn$region, REG), cpn$group), ]
write.csv(cpn, file.path(odir, "co2_protection.csv"), row.names = FALSE)
cat(sprintf("\nF. CO2 change and protection on smoke days (warm season): Spearman correlation %.2f in North America, %.2f in Europe\n", rho[1], rho[2]))
print(cpn, row.names = FALSE)
cat("\nFiles in", odir, "\n")
options(op)
