# =============================================================================
# The VOC index on wildfire smoke days (SI Section S17)
#
# Smoke carries volatile organic compounds as well as particles. AirGradient monitors
# report a Sensirion SGP41 VOC index. Like the NOx index it is not a concentration: it
# compares the sensor signal with its own average over roughly the past day and sits at
# 100 when conditions are normal. A daily average therefore stays close to 100 by design,
# and a rise shows up as short peaks, mostly when smoke first arrives.
#
# Homes and days: indoor homes and smoke classes from script 21 (smoke_global/indoor_site_day):
#   0 no smoke, 1 plume or fire but no ground-level rise, 2-4 surface smoke (+5-15, +15-35,
#   +35 or more ug/m3), 5 a rise of 15 or more with no plume or fire.
# Daily VOC metrics from the hourly index (local standard time, >= 18 hours):
#   daily maximum, hours at or above 200 and 300, and the daily mean.
# Comparisons (within each home, against its smoke-free days in the same calendar month, >= 5):
#   A. by smoke class and region, medians per home then across homes
#   B. the first days of a smoke episode (day 0 = first surface-smoke day after 2
#      smoke-free days), days -2 to +4, to show the index adapting
#   C. whether homes with a larger VOC rise also had a larger indoor PM2.5 rise (Spearman)
#
# Inputs : data/parquet/hourly_*.parquet, ag_sites.csv, smoke_global/indoor_site_day.csv.gz (21)
# Outputs: data/derived/voc_smoke/{home_day_voc.parquet, by_class.csv, episode.csv, spearman.csv}
# Run    : Rscript 31_voc_smoke.R   (a few minutes)
# =============================================================================

suppressPackageStartupMessages({ library(DBI); library(duckdb) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "voc_smoke"); dir.create(odir, showWarnings = FALSE)
pq <- file.path(root, "data", "parquet", "hourly_*.parquet")
op <- options(width = 220)

sd <- read.csv(file.path(rdir, "smoke_global", "indoor_site_day.csv.gz"), stringsAsFactors = FALSE)[,
        c("location_id", "rgroup", "date", "class", "in_anom", "out_anom")]
sd$date <- as.Date(sd$date); sd$k <- substr(sd$class, 1, 1)
sites <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lon")]
homes <- sites[sites$location_id %in% unique(sd$location_id), ]

vfile <- file.path(odir, "home_day_voc.parquet")
con <- dbConnect(duckdb())                       # utc_time is a plain TIMESTAMP, so no time-zone setting is needed
if (!file.exists(vfile)) {
  dbWriteTable(con, "homes", homes, overwrite = TRUE)
  invisible(dbExecute(con, sprintf("COPY (
    WITH x AS (SELECT p.location_id, p.utc_time + to_hours(CAST(round(h.lon / 15) AS INTEGER)) AS lt, p.tvoc_index AS v
               FROM read_parquet('%s') p JOIN homes h USING (location_id)
               WHERE p.tvoc_index BETWEEN 1 AND 500)
    SELECT location_id, CAST(lt AS DATE) AS date, count(v) AS n,
      max(v) AS voc_max, avg(v) AS voc_mean,
      count(*) FILTER (WHERE v >= 200) AS h200, count(*) FILTER (WHERE v >= 300) AS h300
    FROM x GROUP BY 1, 2 HAVING count(v) >= 18) TO '%s' (FORMAT parquet)", pq, vfile)))
}
v <- dbGetQuery(con, sprintf("SELECT * FROM read_parquet('%s')", vfile)); dbDisconnect(con, shutdown = TRUE)
v$date <- as.Date(v$date)
d <- merge(sd, v, by = c("location_id", "date"))
d$mon <- as.integer(format(d$date, "%m"))
cat(sprintf("Indoor home-days with smoke class and VOC index: %s in %s homes\n\n",
            format(nrow(d), big.mark = ","), format(length(unique(d$location_id)), big.mark = ",")))

# baseline: the same home's smoke-free days in the same calendar month (>= 5 days)
med <- function(v) median(v, na.rm = TRUE)
z0 <- d[d$k == "0", ]
base <- do.call(rbind, lapply(split(z0, list(z0$location_id, z0$mon), drop = TRUE), function(z)
  data.frame(location_id = z$location_id[1], mon = z$mon[1], n0 = nrow(z), b_max = med(z$voc_max),
             b_mean = med(z$voc_mean), b200 = mean(z$h200), b300 = mean(z$h300))))
base <- base[base$n0 >= 5, ]
x <- merge(d, base, by = c("location_id", "mon"))
x$d_max <- x$voc_max - x$b_max; x$d_mean <- x$voc_mean - x$b_mean
x$d200 <- x$h200 - x$b200; x$d300 <- x$h300 - x$b300

# ---- A. by smoke class and region ---------------------------------------------------------------
lab <- c("1" = "1 plume/fire, no ground rise", "2" = "2 surface +5-15", "3" = "3 surface +15-35", "4" = "4 surface +35",
         "5" = "5 PM +15, no plume/fire")
xs <- x[x$k %in% names(lab), ]
ph <- do.call(rbind, lapply(split(xs, list(xs$rgroup, xs$k, xs$location_id), drop = TRUE), function(z)
  data.frame(rgroup = z$rgroup[1], k = z$k[1], location_id = z$location_id[1], d_max = med(z$d_max), d_mean = med(z$d_mean),
             d200 = med(z$d200), d300 = med(z$d300), voc_max = med(z$voc_max), in_anom = med(z$in_anom))))
A <- do.call(rbind, lapply(split(ph, list(ph$rgroup, ph$k), drop = TRUE), function(z) data.frame(rgroup = z$rgroup[1],
       k = lab[[z$k[1]]], homes = nrow(z), voc_max = med(z$voc_max), rise_daily_max = med(z$d_max),
       pct_homes_max_up = 100 * mean(!is.na(z$d_max) & z$d_max > 0), rise_daily_mean = med(z$d_mean),
       extra_hours_ge200 = med(z$d200), extra_hours_ge300 = med(z$d300), indoor_pm_rise = med(z$in_anom))))
A <- A[A$homes >= 5, ]; A <- A[order(A$rgroup, A$k), ]
num <- vapply(A, is.numeric, TRUE); A[num] <- lapply(A[num], round, 2)
write.csv(A, file.path(odir, "by_class.csv"), row.names = FALSE)

# ---- B. first days of a smoke episode ------------------------------------------------------------
ev <- list()
for (z in split(x[order(x$date), ], x$location_id[order(x$date)])) {
  surf <- z$k %in% c("2", "3", "4")
  for (t0 in as.numeric(z$date[surf])) {             # dates as day numbers
    dn <- as.numeric(z$date); prev <- z[dn >= t0 - 2 & dn < t0, ]
    if (nrow(prev) < 2 || !all(prev$k == "0")) next
    w <- z[dn >= t0 - 2 & dn <= t0 + 4, ]
    ev[[length(ev) + 1]] <- data.frame(location_id = z$location_id[1], rgroup = z$rgroup[1], day = as.numeric(w$date) - t0,
                                       d_max = w$d_max, in_anom = w$in_anom, smoke = w$k %in% c("2", "3", "4"))
  }
}
E <- NULL
if (length(ev)) {
  E <- do.call(rbind, ev)
  E <- do.call(rbind, lapply(split(E, list(E$rgroup, E$day, E$location_id), drop = TRUE), function(z)
    data.frame(rgroup = z$rgroup[1], day = z$day[1], location_id = z$location_id[1], d_max = med(z$d_max),
               in_anom = med(z$in_anom), smoke = med(as.numeric(z$smoke)))))
  E <- do.call(rbind, lapply(split(E, list(E$rgroup, E$day), drop = TRUE), function(z) data.frame(rgroup = z$rgroup[1],
         day = z$day[1], homes = nrow(z), voc_max_rise = med(z$d_max), indoor_pm_rise = med(z$in_anom),
         pct_still_smoke = 100 * mean(z$smoke))))
  E <- E[E$homes >= 10, ]; E <- E[order(E$rgroup, E$day), ]
  num <- vapply(E, is.numeric, TRUE); E[num] <- lapply(E[num], round, 2)
  write.csv(E, file.path(odir, "episode.csv"), row.names = FALSE)
}

# ---- C. VOC rise vs indoor PM2.5 rise across homes (surface-smoke days) ------------------------
s <- x[x$k %in% c("2", "3", "4"), ]
s <- do.call(rbind, lapply(split(s, list(s$rgroup, s$location_id), drop = TRUE), function(z)
  data.frame(rgroup = z$rgroup[1], d_max = med(z$d_max), in_anom = med(z$in_anom))))
s <- s[complete.cases(s), ]
C <- do.call(rbind, lapply(split(s, s$rgroup), function(z) if (nrow(z) >= 20)
  data.frame(region = z$rgroup[1], homes = nrow(z), spearman = round(cor(z$d_max, z$in_anom, method = "spearman"), 2))))
write.csv(C, file.path(odir, "spearman.csv"), row.names = FALSE)

cat("A. VOC index on smoke days vs the same home's smoke-free days in that month (medians per home, then across homes):\n")
print(A, row.names = FALSE)
cat("\nB. First days of a smoke episode (day 0 = first surface-smoke day after 2 smoke-free days):\n")
if (!is.null(E)) print(E, row.names = FALSE)
cat("\nC. Across homes, rise in daily VOC maximum vs rise in indoor PM2.5 on surface-smoke days:\n")
print(C, row.names = FALSE)
options(op)
cat("\nFiles in", odir, "\n")
