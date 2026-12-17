# 118_table1_counts.R
# Counts quoted in Table 1 of the manuscript that no other script prints.
#   1. AirGradient homes analysed, by country. Countries with fewer than five homes are pooled within their region, so that
#      no home can be singled out.
#   2. PurpleAir: outdoor monitors paired with the homes analysed (homes with at least one day on which both the indoor and the
#      outdoor daily mean exist, as in script 62), next to the count over all pairs.
# Inputs : data/derived/smoke_heat/home_day.csv.gz (32), data/derived/sites/site_attributes.csv,
#          data/derived/purpleair_same_period/hourly_v2/*.parquet and pa_home_day_2018on.parquet (62)
# Outputs: data/derived/sites/table1_country_counts.csv, data/derived/sites/table1_purpleair_counts.csv (aggregates only)
# Needs DBI and duckdb.

suppressPackageStartupMessages(library(DBI))
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "sites")
MIN_HOMES <- 5; CAP <- 1000; op <- options(width = 200)
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# ---- 1. AirGradient homes analysed, by country --------------------------------------------------------------------------------------
hd <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "in_pm", "out_ref")]
hd <- hd[hd$rgroup %in% c("North America", "Europe") & is.finite(hd$in_pm) & is.finite(hd$out_ref), ]
homes <- unique(hd[, c("location_id", "rgroup")])
at <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]
homes <- merge(homes, at, by = "location_id", all.x = TRUE); homes$country[is.na(homes$country)] <- "unknown"
t1 <- aggregate(location_id ~ rgroup + country, homes, length); names(t1) <- c("region", "country", "homes")
small <- t1$homes < MIN_HOMES; t1$country[small] <- sprintf("Other countries (fewer than %d homes each)", MIN_HOMES)
t1 <- aggregate(homes ~ region + country, t1, sum); t1 <- t1[order(t1$region, -t1$homes), ]
cat("1. AirGradient homes analysed, by country (", nrow(homes), " homes):\n", sep = ""); print(t1, row.names = FALSE)
cat("   Region totals:\n"); print(aggregate(homes ~ region, t1, sum), row.names = FALSE)
write.csv(t1, file.path(odir, "table1_country_counts.csv"), row.names = FALSE)

# ---- 2. PurpleAir outdoor monitors behind the homes analysed ------------------------------------------------------------------------
pah <- file.path(rdir, "purpleair_same_period", "hourly_v2", "*.parquet"); pad <- file.path(rdir, "purpleair_same_period", "pa_home_day_2018on.parquet")
if (length(Sys.glob(pah)) && file.exists(pad)) {
  invisible(dbExecute(con, sprintf("CREATE TABLE ah AS SELECT location_id, count(*) AS home_days FROM read_parquet('%s')
    WHERE in_pm IS NOT NULL AND out_pm IS NOT NULL AND in_pm BETWEEN -5 AND %d AND out_pm BETWEEN -5 AND %d GROUP BY location_id", pad, CAP, CAP)))
  invisible(dbExecute(con, sprintf("CREATE TABLE pr AS SELECT in_st, out_st, count(*) AS hours, count(out_pm) AS paired_hours FROM read_parquet('%s') GROUP BY in_st, out_st", pah)))
  t2 <- g("SELECT 'all pairs' AS sample, count(DISTINCT in_st) AS indoor_monitors, count(DISTINCT out_st) AS outdoor_monitors, sum(hours) AS indoor_hours, sum(paired_hours) AS paired_hours,
             CAST(NULL AS BIGINT) AS home_days FROM pr
           UNION ALL
           SELECT 'homes analysed', count(DISTINCT in_st), count(DISTINCT out_st), sum(hours), sum(paired_hours), (SELECT sum(home_days) FROM ah)
           FROM pr WHERE in_st IN (SELECT location_id FROM ah)
           UNION ALL
           SELECT 'homes analysed, outdoor monitors with paired hours', count(DISTINCT in_st), count(DISTINCT out_st), sum(hours), sum(paired_hours), (SELECT sum(home_days) FROM ah)
           FROM pr WHERE in_st IN (SELECT location_id FROM ah) AND paired_hours > 0")
  cat("\n2. PurpleAir monitors (Table 1 quotes the homes analysed):\n"); print(t2, row.names = FALSE)
  write.csv(t2, file.path(odir, "table1_purpleair_counts.csv"), row.names = FALSE)
} else cat("\n2. PurpleAir files not found, skipped.\n")
options(op)
