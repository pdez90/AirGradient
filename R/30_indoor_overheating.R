# =============================================================================
# Indoor overheating during heatwaves (SI Section S16)
#
# How hot do AirGradient homes get indoors when it is hot outside, and how does this
# differ between North America (mostly air-conditioned) and Europe (mostly not)?
#
# Homes     : indoor AirGradient monitors with an outdoor reference (the homes in
#             sensitivity/home_day.csv.gz from script 24: outdoor monitor within 100 m,
#             otherwise the median of outdoor monitors within 25 km).
# Indoor T  : hourly temp_raw of the indoor monitor, local standard time from longitude.
#             Hours below 5 or above 45 C are dropped. Daily values need >= 18 hours, the
#             night (00-05 h) value >= 4 hours.
# Outdoor T : daily mean outdoor temperature from the same outdoor reference (home_day).
# Warm season: May-September (November-March south of the equator); homes need >= 60 days.
# Heatwaves : (main) at least 2 consecutive days with outdoor daily mean above the home's
#             own 95th percentile of warm-season days; (check) outdoor daily mean >= 27 C.
# Outcomes  : indoor daily maximum, mean and night mean; hours at or above 26, 28 and 30 C;
#             the share of homes whose night-time indoor temperature exceeds 26 C on most
#             heatwave nights (the bedroom limit in CIBSE TM59); and the warm-season slope of
#             indoor on outdoor daily mean. Each is compared within the home with its other
#             warm-season days, and regions are compared with linear models across homes
#             adjusted for the outdoor rise (heteroskedasticity-robust HC1 standard errors).
#
# Inputs : data/parquet/hourly_*.parquet, ag_sites.csv, sensitivity/home_day.csv.gz (24)
# Outputs: data/derived/overheating/{home_day_temp.parquet, per_home_hw_local.csv,
#          per_home_hw_fixed.csv, by_region.csv, models.csv, by_outdoor_bin.csv}
# Run    : Rscript 30_indoor_overheating.R   (a few minutes)
# =============================================================================

suppressPackageStartupMessages({ library(DBI); library(duckdb) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "overheating"); dir.create(odir, showWarnings = FALSE)
pq <- file.path(root, "data", "parquet", "hourly_*.parquet")
op <- options(width = 220)

# ---- 1. daily indoor temperature for the homes with an outdoor reference -------------------------
hd <- read.csv(file.path(rdir, "sensitivity", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "paired", "out_temp")]
hd$date <- as.Date(hd$date)
sites <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
homes <- sites[sites$location_id %in% unique(hd$location_id), ]
tfile <- file.path(odir, "home_day_temp.parquet")
con <- dbConnect(duckdb())                       # utc_time is a plain TIMESTAMP, so no time-zone setting is needed
if (!file.exists(tfile)) {
  dbWriteTable(con, "homes", homes, overwrite = TRUE)
  invisible(dbExecute(con, sprintf("COPY (
    WITH x AS (SELECT p.location_id, p.utc_time + to_hours(CAST(round(h.lon / 15) AS INTEGER)) AS lt, p.temp_raw AS t
               FROM read_parquet('%s') p JOIN homes h USING (location_id)
               WHERE p.temp_raw BETWEEN 5 AND 45)
    SELECT location_id, CAST(lt AS DATE) AS date,
      CASE WHEN count(t) >= 18 THEN max(t) END AS in_max,
      CASE WHEN count(t) >= 18 THEN avg(t) END AS in_mean,
      CASE WHEN count(t) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(t) FILTER (WHERE hour(lt) <= 5) END AS in_night,
      CASE WHEN count(t) >= 18 THEN count(*) FILTER (WHERE t >= 26) END AS h26,
      CASE WHEN count(t) >= 18 THEN count(*) FILTER (WHERE t >= 28) END AS h28,
      CASE WHEN count(t) >= 18 THEN count(*) FILTER (WHERE t >= 30) END AS h30
    FROM x GROUP BY 1, 2) TO '%s' (FORMAT parquet)", pq, tfile)))
}
tt <- dbGetQuery(con, sprintf("SELECT * FROM read_parquet('%s') WHERE in_mean IS NOT NULL", tfile))
dbDisconnect(con, shutdown = TRUE)
tt$date <- as.Date(tt$date)
d <- merge(merge(hd, tt, by = c("location_id", "date")), homes[, c("location_id", "lat")], by = "location_id")
d <- d[!is.na(d$out_temp), ]
mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$lat >= 0, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
cat(sprintf("Warm-season home-days with indoor and outdoor temperature: %s in %s homes\n",
            format(nrow(d), big.mark = ","), format(length(unique(d$location_id)), big.mark = ",")))

# ---- 2. heatwave days ----------------------------------------------------------------------------
flag_runs <- function(s, dates, min_len = 2) {   # TRUE on days in a run of >= min_len consecutive days with s TRUE
  new <- !s | c(TRUE, diff(as.numeric(dates)) != 1) | !c(FALSE, head(s, -1))
  rid <- cumsum(new)
  s & ave(as.numeric(s), rid, FUN = sum) >= min_len
}
d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) {
  if (nrow(z) < 60) return(NULL)
  z$p95 <- unname(quantile(z$out_temp, 0.95, type = 7))
  z$hw_local <- flag_runs(z$out_temp > z$p95, z$date)
  z$hw_fixed <- z$out_temp >= 27
  z }))
cat(sprintf("Homes with >= 60 warm-season days: %s; local heatwave days: %s; days >= 27 C: %s\n\n",
            format(length(unique(d$location_id)), big.mark = ","), format(sum(d$hw_local), big.mark = ","), format(sum(d$hw_fixed), big.mark = ",")))

# ---- 3. per home: heatwave vs other warm-season days ---------------------------------------------
per_home <- function(z, col) {
  h <- z[z[[col]], ]; o <- z[!z[[col]], ]
  if (nrow(h) < 2 || nrow(o) < 20) return(NULL)
  sl <- if (sd(z$out_temp) > 1) unname(coef(lm(in_mean ~ out_temp, z))[2]) else NA
  m <- function(v) mean(v, na.rm = TRUE)
  data.frame(location_id = z$location_id[1], rgroup = z$rgroup[1], hw_days = nrow(h),
             out_hw = m(h$out_temp), out_other = m(o$out_temp), in_max_hw = m(h$in_max), in_max_other = m(o$in_max),
             in_mean_hw = m(h$in_mean), in_mean_other = m(o$in_mean), in_night_hw = m(h$in_night), in_night_other = m(o$in_night),
             h26_hw = m(h$h26), h28_hw = m(h$h28), h30_hw = m(h$h30),
             night_over26_hw = mean(!is.na(h$in_night) & h$in_night > 26), max_over30_hw = mean(!is.na(h$in_max) & h$in_max >= 30), slope = sl)
}
hc1 <- function(f) {             # heteroskedasticity-robust (HC1) standard errors
  X <- model.matrix(f); e <- residuals(f); n <- nrow(X); k <- ncol(X)
  B <- solve(crossprod(X)); V <- B %*% crossprod(X * e) %*% B * n / (n - k); sqrt(diag(V))
}
med <- function(v) median(v, na.rm = TRUE)
regs <- NULL; mods <- NULL
for (col in c("hw_local", "hw_fixed")) {
  lab <- if (col == "hw_local") "local 95th percentile, 2+ days" else "outdoor daily mean >= 27 C"
  ph <- do.call(rbind, lapply(split(d, d$location_id), per_home, col = col))
  if (is.null(ph)) next
  ph$d_out <- ph$out_hw - ph$out_other; ph$d_max <- ph$in_max_hw - ph$in_max_other
  ph$d_mean <- ph$in_mean_hw - ph$in_mean_other; ph$d_night <- ph$in_night_hw - ph$in_night_other
  ph$ratio <- ph$d_mean / ph$d_out
  write.csv(ph, file.path(odir, paste0("per_home_", col, ".csv")), row.names = FALSE)
  g <- do.call(rbind, lapply(split(ph, ph$rgroup), function(z) data.frame(heatwave = lab, rgroup = z$rgroup[1],
         homes = nrow(z), hw_days = med(z$hw_days), outdoor_hw = med(z$out_hw), outdoor_rise = med(z$d_out),
         indoor_max_hw = med(z$in_max_hw), indoor_max_rise = med(z$d_max), indoor_mean_rise = med(z$d_mean),
         indoor_night_hw = med(z$in_night_hw), indoor_night_rise = med(z$d_night), indoor_per_outdoor = med(z$ratio),
         hours_ge26 = med(z$h26_hw), hours_ge28 = med(z$h28_hw), hours_ge30 = med(z$h30_hw),
         pct_homes_night_over26 = 100 * mean(z$night_over26_hw > 0.5), pct_homes_max_over30 = 100 * mean(z$max_over30_hw > 0.5),
         warm_season_slope = med(z$slope))))
  regs <- rbind(regs, g)
  x <- ph[ph$rgroup %in% g$rgroup[g$homes >= 10], ]
  if ("North America" %in% x$rgroup) {
    x$rgroup <- relevel(factor(x$rgroup), ref = "North America")
    for (y in c("d_mean", "d_night", "in_night_hw", "slope")) {
      xx <- x[!is.na(x[[y]]) & !is.na(x$d_out), ]
      f <- lm(as.formula(paste(y, "~ rgroup + d_out")), xx); se <- hc1(f); b <- coef(f)
      for (term in grep("^rgroup", names(b), value = TRUE)) {
        z <- b[term] / se[term]
        mods <- rbind(mods, data.frame(heatwave = lab, outcome = y, region = sub("^rgroup", "", term),
                                       estimate = round(unname(b[term]), 3), se = round(unname(se[term]), 3),
                                       p = signif(2 * pnorm(-abs(unname(z))), 2), homes = nrow(xx)))
      }
    }
  }
}
num <- vapply(regs, is.numeric, TRUE); regs[num] <- lapply(regs[num], round, 2)
write.csv(regs, file.path(odir, "by_region.csv"), row.names = FALSE)
write.csv(mods, file.path(odir, "models.csv"), row.names = FALSE)

# ---- 4. indoor temperature by outdoor temperature band (all warm-season home-days) -------------
d$bin <- cut(d$out_temp, c(-50, 15, 20, 24, 27, 30, 60), right = TRUE, labels = c("<15", "15-20", "20-24", "24-27", "27-30", ">=30"))
hb <- aggregate(cbind(in_mean, in_max, in_night) ~ rgroup + bin + location_id, d, function(v) mean(v, na.rm = TRUE), na.action = na.pass)
bb <- do.call(rbind, lapply(split(hb, list(hb$rgroup, hb$bin), drop = TRUE), function(z) data.frame(rgroup = z$rgroup[1],
        bin = as.character(z$bin[1]), homes = nrow(z), in_mean = round(med(z$in_mean), 1), in_max = round(med(z$in_max), 1),
        in_night = round(med(z$in_night), 1))))
bb <- bb[bb$homes >= 5, ]; bb <- bb[order(bb$rgroup, match(bb$bin, levels(d$bin))), ]
write.csv(bb, file.path(odir, "by_outdoor_bin.csv"), row.names = FALSE)

cat("Heatwave days vs other warm-season days in the same home (medians across homes; temperatures in C):\n")
print(regs, row.names = FALSE)
cat("\nRegion contrasts with North America (OLS across homes, adjusted for the outdoor rise; HC1 SE):\n")
print(mods, row.names = FALSE)
cat("\nIndoor temperature by outdoor daily mean (warm season; median across homes of each home's mean):\n")
print(bb, row.names = FALSE)
options(op)
cat("\nFiles in", odir, "\n")
