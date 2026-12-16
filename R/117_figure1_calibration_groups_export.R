# 117_figure1_calibration_groups_export.R
# Histogram tables for Figure 1 of the infiltration paper (calibration groups). No new analysis: the quantities are those of
# scripts 109 (count scale per sensor and per calendar quarter) and 116 (nearby outdoor pairs in the same hours), binned for plotting.
#   fig1_scale_hist.csv     sensors by count scale (PM0.3 counts per ug/m3 of raw PM2.5 at 10-30 ug/m3), indoor and outdoor
#   fig1_quarter_hist.csv   sensor-quarters by quarterly count scale, split by the sensor's overall group (sensors with 3+ quarters)
#   fig1_pair_hist.csv      nearby outdoor pairs by the ratio of the higher to the lower count scale, split by same or different group
# Only bin counts are written: no sensor identifiers, coordinates or values of single sensors.
# Run:  Rscript R/117_figure1_calibration_groups_export.R 2>&1 | tee R/log_117.txt

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pqf <- file.path(root, "data", "parquet", "*.parquet")
SC_LO <- 10; SC_HI <- 30; MIN_SC_HOURS <- 30; CUT <- 70; MAX_M <- 1000
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# sensors and hours at 10-30 ug/m3, as scripts 109 and 116
q("CREATE TABLE sites AS SELECT location_id, location_type, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time)
   SELECT location_id, utc_time, pm AS pm_raw, cnt / pm AS scale FROM h
   WHERE pm BETWEEN %d AND %d AND NOT (pm1 = pm AND pm10 = pm) AND cnt > 0", pqf, SC_LO, SC_HI)
sc <- g("SELECT s.location_type, c.* FROM (SELECT location_id, median(scale) AS scale FROM hourly GROUP BY location_id HAVING count(*) >= %d) c JOIN sites s USING (location_id)", MIN_SC_HOURS)
sq <- g("SELECT location_id, year(utc_time) AS yr, quarter(utc_time) AS qtr, median(scale) AS qscale FROM hourly GROUP BY 1, 2, 3 HAVING count(*) >= %d", MIN_SC_HOURS)
cat(nrow(sc), "sensors with a count scale:", sum(sc$scale >= CUT), "less affected and", sum(sc$scale < CUT), "more affected\n")

# common logarithmic bins for the count scale
edges <- 10^seq(log10(10), log10(500), length.out = 61)
hist_tab <- function(v, by, name) { v <- pmin(pmax(v, edges[1]), edges[length(edges)] * 0.9999); b <- cut(v, edges, right = FALSE, labels = FALSE)
  t <- as.data.frame(table(bin = factor(b, levels = seq_len(length(edges) - 1)), group = by), responseName = name, stringsAsFactors = FALSE)
  i <- as.integer(t$bin); data.frame(group = t$group, lower = signif(edges[i], 5), upper = signif(edges[i + 1], 5), n = t[[name]]) }
tA <- hist_tab(sc$scale, sc$location_type, "sensors"); names(tA)[c(1, 4)] <- c("location_type", "sensors")
write.csv(tA, file.path(odir, "fig1_scale_hist.csv"), row.names = FALSE)

# quarterly scale of sensors with three or more quarters, by the sensor's overall group
sq <- merge(sq, sc, by = "location_id"); nq <- table(sq$location_id); sq <- sq[sq$location_id %in% names(nq)[nq >= 3], ]
sq$grp <- ifelse(sq$scale < CUT, "more affected", "less affected")
tD <- hist_tab(sq$qscale, sq$grp, "sensor_quarters"); names(tD)[c(1, 4)] <- c("overall_group", "sensor_quarters")
write.csv(tD, file.path(odir, "fig1_quarter_hist.csv"), row.names = FALSE)
cat(length(unique(sq$location_id)), "sensors with three or more quarters,", nrow(sq), "sensor-quarters;",
    round(100 * mean((sq$qscale < CUT) != (sq$scale < CUT)), 2), "% of sensor-quarters fall on the other side of", CUT, "\n")

# nearby outdoor pairs in the same hours (as script 116)
q("CREATE TABLE pairs AS SELECT * FROM (SELECT a.location_id AS a, b.location_id AS b,
     2 * 6371000 * asin(sqrt(pow(sin(radians(b.lat - a.lat) / 2), 2) + cos(radians(a.lat)) * cos(radians(b.lat)) * pow(sin(radians(b.lon - a.lon) / 2), 2))) AS m
   FROM sites a JOIN sites b ON a.location_type = 'Outdoor' AND b.location_type = 'Outdoor' AND a.location_id < b.location_id
     AND abs(b.lat - a.lat) < 0.02 AND abs(b.lon - a.lon) < 0.06) WHERE m <= %d", MAX_M)
pr <- g("SELECT p.a, p.b, median(x.scale) AS sa, median(y.scale) AS sb FROM pairs p JOIN hourly x ON x.location_id = p.a JOIN hourly y ON y.location_id = p.b AND y.utc_time = x.utc_time
         GROUP BY p.a, p.b HAVING count(*) >= %d", MIN_SC_HOURS)
pr$ratio <- pmax(pr$sa, pr$sb) / pmin(pr$sa, pr$sb); pr$type <- ifelse((pr$sa < CUT) == (pr$sb < CUT), "same group", "different groups")
re <- c(seq(1, 5, by = 0.1), Inf); rb <- cut(pr$ratio, re, right = FALSE, labels = FALSE)
tC <- as.data.frame(table(bin = factor(rb, levels = seq_len(length(re) - 1)), pair_type = pr$type), responseName = "pairs", stringsAsFactors = FALSE)
i <- as.integer(tC$bin); tC <- data.frame(pair_type = tC$pair_type, lower = re[i], upper = re[i + 1], pairs = tC$pairs)
write.csv(tC, file.path(odir, "fig1_pair_hist.csv"), row.names = FALSE)
cat(nrow(pr), "pairs:", sum(pr$type == "same group"), "in the same group and", sum(pr$type == "different groups"), "in different groups\n")
cat("Files in", odir, "\n")
