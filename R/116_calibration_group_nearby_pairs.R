# 116_calibration_group_nearby_pairs.R
# Review question: the two calibration groups are identified from the count scale (PM0.3 counts per ug/m3 of raw PM2.5 at 10-30 ug/m3;
# 70 or more = less affected, under 70 = more affected). That ratio could partly reflect the particle size distribution, which differs
# between places and seasons. This script checks the classification independently of the aerosol by comparing OUTDOOR sensors that
# operate close to each other in the same hours, so that both sample the same air:
#   A. Count scale of each sensor of a nearby pair, calculated only from hours in which both read 10-30 ug/m3. If the scale were a
#      property of the aerosol, the two scales would agree. If it is a property of the instrument, pairs fall into two sets: ratio
#      near 1 (same group) and ratio near 3 (different groups), while their mass readings agree.
#   B. Distribution of the ratio of the two scales across pairs (two separate modes or a continuum).
#   C. Stability of that ratio across calendar quarters within pairs, and agreement of the group assigned from shared hours with the
#      group assigned from all of a sensor's hours (script 109).
# Pairs are outdoor sensors within 100 m (co-located) and within 100 m to 1 km. Inputs: as script 109.
# Outputs: data/derived/airexchange/calibration_pairs_{summary,ratio_distribution,stability}.csv
# No sensor identifiers or coordinates are written, and cells with fewer than 5 pairs are dropped. Needs DBI and duckdb. A few minutes.
# Run:  Rscript R/116_calibration_group_nearby_pairs.R 2>&1 | tee R/log_116.txt

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pqf <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230)
SC_LO <- 10; SC_HI <- 30; MIN_SC_HOURS <- 30; CUT <- 70; MAX_M <- 1000; NEAR_M <- 100; MIN_N <- 5
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
pct <- function(x) if (length(x)) round(100 * mean(x, na.rm = TRUE), 1) else NA
med <- function(x, d = 2) round(median(x, na.rm = TRUE), d)

# ---- outdoor sensors and their hours at 10-30 ug/m3 (as script 109) ------------------------------------------------------------------
q("CREATE TABLE sites AS SELECT location_id, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND location_type = 'Outdoor' AND model_class <> 'indoor'", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time)
   SELECT location_id, utc_time, pm AS pm_raw, cnt / pm AS scale FROM h
   WHERE pm BETWEEN %d AND %d AND NOT (pm1 = pm AND pm10 = pm) AND cnt > 0", pqf, SC_LO, SC_HI)
q("CREATE TABLE sc AS SELECT location_id, median(scale) AS scale_all FROM hourly GROUP BY location_id HAVING count(*) >= %d", MIN_SC_HOURS)
q("CREATE TABLE pairs AS SELECT * FROM (SELECT a.location_id AS a, b.location_id AS b, CASE WHEN a.lon < -50 THEN 'North America' ELSE 'Europe' END AS region,
     2 * 6371000 * asin(sqrt(pow(sin(radians(b.lat - a.lat) / 2), 2) + cos(radians(a.lat)) * cos(radians(b.lat)) * pow(sin(radians(b.lon - a.lon) / 2), 2))) AS m
   FROM sites a JOIN sites b ON a.location_id < b.location_id AND abs(b.lat - a.lat) < 0.02 AND abs(b.lon - a.lon) < 0.06) WHERE m <= %d", MAX_M)
q("CREATE TABLE shared AS SELECT p.a, p.b, x.utc_time, x.scale AS sa, y.scale AS sb, x.pm_raw AS pa, y.pm_raw AS pb
   FROM pairs p JOIN hourly x ON x.location_id = p.a JOIN hourly y ON y.location_id = p.b AND y.utc_time = x.utc_time")
pr <- g("SELECT p.region, p.m, s.a, s.b, count(*) AS hours, median(s.sa) AS sa, median(s.sb) AS sb, median(s.pa / s.pb) AS mass_ab, corr(ln(s.sa), ln(s.sb)) AS r_scale,
           ca.scale_all AS sa_all, cb.scale_all AS sb_all
         FROM shared s JOIN pairs p USING (a, b) LEFT JOIN sc ca ON ca.location_id = s.a LEFT JOIN sc cb ON cb.location_id = s.b
         GROUP BY p.region, p.m, s.a, s.b, ca.scale_all, cb.scale_all HAVING count(*) >= %d", MIN_SC_HOURS)
pqt <- g("SELECT a, b, year(utc_time) AS yr, quarter(utc_time) AS qtr, count(*) AS hours, median(sa / sb) AS ratio_ab FROM shared GROUP BY 1, 2, 3, 4 HAVING count(*) >= %d", MIN_SC_HOURS)
say(nrow(g("SELECT * FROM pairs")), " outdoor pairs within ", MAX_M, " m, of which ", nrow(pr), " share ", MIN_SC_HOURS, " or more hours with both sensors at ", SC_LO, "-", SC_HI, " ug/m3")
if (!nrow(pr)) stop("no nearby pairs with enough shared hours")

# ---- A. scales of the two sensors in the same air ------------------------------------------------------------------------------------
pr$dist <- ifelse(pr$m <= NEAR_M, "within 100 m", "100 m to 1 km")
pr$ga <- ifelse(pr$sa < CUT, "more", "less"); pr$gb <- ifelse(pr$sb < CUT, "more", "less")
pr$type <- ifelse(pr$ga != pr$gb, "different groups", ifelse(pr$ga == "less", "both less affected", "both more affected"))
pr$scale_ratio <- pmax(pr$sa, pr$sb) / pmin(pr$sa, pr$sb)                                  # higher scale over lower scale
pr$mass_ratio <- ifelse(pr$sa >= pr$sb, pr$mass_ab, 1 / pr$mass_ab)                        # raw mass of the higher-scale sensor over the lower-scale sensor
pr$agree_all <- ((pr$sa < CUT) == (pr$sa_all < CUT)) & ((pr$sb < CUT) == (pr$sb_all < CUT)) # same group from shared hours as from all hours
fA <- function(d) data.frame(region = d$region[1], distance = d$dist[1], pair_type = d$type[1], pairs = nrow(d), median_shared_hours = median(d$hours),
  median_higher_scale = med(pmax(d$sa, d$sb), 0), median_lower_scale = med(pmin(d$sa, d$sb), 0), median_scale_ratio = med(d$scale_ratio),
  p10_scale_ratio = round(quantile(d$scale_ratio, 0.1), 2), p90_scale_ratio = round(quantile(d$scale_ratio, 0.9), 2),
  pct_scale_ratio_under_1.3 = pct(d$scale_ratio < 1.3), pct_scale_ratio_2_or_more = pct(d$scale_ratio >= 2),
  median_mass_ratio_at_10_to_30 = med(d$mass_ratio), median_hourly_correlation_of_scales = med(d$r_scale),
  pct_same_group_as_from_all_hours = pct(d$agree_all), row.names = NULL)
al <- pr; al$region <- "Both regions"; al2 <- rbind(pr, al); al3 <- al2; al3$dist <- "all within 1 km"; al2 <- rbind(al2, al3)
tA <- do.call(rbind, lapply(split(al2, al2[c("region", "dist", "type")], drop = TRUE), fA)); tA <- tA[tA$pairs >= MIN_N, ]
tA <- tA[order(match(tA$region, c("Europe", "North America", "Both regions")), match(tA$distance, c("within 100 m", "100 m to 1 km", "all within 1 km")), tA$pair_type), ]
cat("\nA. Count scale of nearby outdoor sensors in the same hours (both at ", SC_LO, "-", SC_HI, " ug/m3). Cells with fewer than ", MIN_N, " pairs are dropped:\n", sep = "")
print(as.data.frame(t(tA)), quote = FALSE); write.csv(tA, file.path(odir, "calibration_pairs_summary.csv"), row.names = FALSE)

# ---- B. distribution of the ratio of the two scales ----------------------------------------------------------------------------------
br <- c(1, 1.1, 1.2, 1.3, 1.5, 1.75, 2, 2.5, 3, 3.5, 4, 5, Inf)
lab <- paste0(head(br, -1), " to ", br[-1]); lab[length(lab)] <- "5 or more"
pr$bin <- cut(pr$scale_ratio, br, lab, right = FALSE)
tB <- do.call(rbind, lapply(c("within 100 m", "100 m to 1 km"), function(dd) { d <- pr[pr$dist == dd, ]; if (!nrow(d)) return(NULL)
  n <- as.integer(table(d$bin)); data.frame(distance = dd, scale_ratio = lab, pairs = ifelse(n > 0 & n < MIN_N, NA, n), pct_of_pairs = ifelse(n > 0 & n < MIN_N, NA, round(100 * n / nrow(d), 1))) }))
cat("\nB. Pairs by the ratio of the higher to the lower count scale (NA = fewer than ", MIN_N, " pairs):\n", sep = ""); print(tB, row.names = FALSE)
write.csv(tB, file.path(odir, "calibration_pairs_ratio_distribution.csv"), row.names = FALSE)

# ---- C. stability of the ratio across calendar quarters within pairs -----------------------------------------------------------------
pqt <- merge(pqt, pr[, c("a", "b", "sa", "sb", "type", "dist")], by = c("a", "b"))
pqt$ratio <- ifelse(pqt$sa >= pqt$sb, pqt$ratio_ab, 1 / pqt$ratio_ab)                      # oriented as the pair's overall ratio (higher over lower)
per <- do.call(rbind, lapply(split(pqt, paste(pqt$a, pqt$b)), function(d) { if (nrow(d) < 3) return(NULL)
  data.frame(type = d$type[1], quarters = nrow(d), min_ratio = min(d$ratio), max_ratio = max(d$ratio), spread = max(d$ratio) / min(d$ratio)) }))
if (!is.null(per) && nrow(per)) {
  fC <- function(d) data.frame(pair_type = d$type[1], pairs_with_3_or_more_quarters = nrow(d), median_quarters = median(d$quarters),
    median_lowest_quarterly_ratio = med(d$min_ratio), median_highest_quarterly_ratio = med(d$max_ratio), median_highest_over_lowest = med(d$spread),
    pct_every_quarter_ratio_2_or_more = pct(d$min_ratio >= 2), pct_every_quarter_ratio_under_1.3 = pct(d$max_ratio < 1.3 & d$min_ratio > 1 / 1.3),
    pct_any_quarter_crossing = if (d$type[1] == "different groups") pct(d$min_ratio < 1.3) else pct(d$max_ratio >= 2), row.names = NULL)
  tC <- do.call(rbind, lapply(split(per, per$type), fC)); tC <- tC[tC$pairs_with_3_or_more_quarters >= MIN_N, ]
  cat("\nC. Ratio of the two scales by calendar quarter within pairs (quarters with ", MIN_SC_HOURS, " or more shared hours). 'Crossing' means a quarter in which a\n   pair in different groups had a ratio under 1.3, or a pair in the same group had a ratio of 2 or more:\n", sep = "")
  print(as.data.frame(t(tC)), quote = FALSE); write.csv(tC, file.path(odir, "calibration_pairs_stability.csv"), row.names = FALSE)
} else cat("\nC. No pair had three or more quarters with enough shared hours.\n")

cat("\nReading: if the count scale reflected the aerosol, nearby sensors in the same hours would have similar scales and the ratios in B would form one\ncluster near 1. Two separate clusters (near 1 and near 3), mass ratios near 1 in both, and ratios that persist across quarters indicate a difference\nbetween instruments. The hourly correlation of the two scales shows how much the aerosol moves the scale within a group.\n")
cat("\nFiles in", odir, "\n"); options(op)
