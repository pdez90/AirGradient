# 100_model_error_by_temperature_regulation.R
# Question: does the building model perform better in homes that hold their indoor temperature? If homes that regulate indoor
# temperature keep windows closed in warm weather, the envelope model should describe them best, and its error should grow as
# indoor temperature follows outdoor temperature more closely.
#   Indoor temperature regulation (as script 95): slope of daily mean indoor on daily mean outdoor temperature across days at
#   20 C or more (15 or more days). Classes: held (below 0.2), partly (0.2-0.4), follows outdoor (0.4 or more).
#   Benchmark: the home's own indoor-outdoor PM2.5 slope in each temperature range (EPA-corrected, 10 or more days, kept if
#   -0.2 to 1.5), as scripts 89 and 95. Model: mean predicted infiltration factor on the same days.
# Tables:
#   1. model against benchmark by area, class and temperature range: bias, mean absolute error, rank correlation;
#   2. the same on days at 25 C or more (hottest days);
#   3. change from below 10 C to 20 C or more: sensor-derived, modelled, and the model's error in the change, by class;
#   4. trend tests: absolute model error at 20 C or more against the tracking slope (within area), and Europe minus US
#      difference in that error before and after adjusting for the tracking slope;
#   5. tables 1 and 3 restricted to homes whose indoor sensor is less affected (count scale 70 or more; needs DBI and duckdb);
#   6. United States: model error at 20 C or more by state prevalence of central air conditioning (RECS 2020);
#   7. CO2-derived against predicted air exchange by class (warm and cold season), which does not depend on the PM sensors.
# Inputs : smoke_heat/home_day.csv.gz, airexchange/{home_predicted,europe_home_predicted}.csv, sites/site_attributes.csv,
#          sites/recs_ac_by_state.csv (optional), the hourly parquet files (optional, for table 5)
# Outputs: data/derived/airexchange/model_error_regulation_{ranges,change,trend,less_affected,state_ac,co2}.csv
# About 3 minutes.

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); MIN_DAYS <- 10; MIN_HOMES <- 10; TRACK_DAYS <- 15; P <- 0.84; K <- 0.21
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
TC <- c("held (below 0.2)", "partly (0.2-0.4)", "follows outdoor (0.4 or more)"); AR <- c("Europe", "United States"); RG <- c("below 10", "10-20", "20 or more")

x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "in_pm", "out_ref")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref) & is.finite(x$in_mean), ]; x$date <- as.character(x$date)
x$mo <- as.integer(substr(x$date, 6, 7)); x$sea <- ifelse(x$mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(x$mo %in% 5:9, "warm", NA)); x <- x[!is.na(x$sea), ]
na <- read.csv(file.path(odir, "home_predicted.csv"), stringsAsFactors = FALSE); eu <- read.csv(file.path(odir, "europe_home_predicted.csv"), stringsAsFactors = FALSE)
k <- c("location_id", "season", "adt", "stack_share", "aer_pred", "aer_obs"); pr <- rbind(na[, k], eu[, k]); pr$sea <- ifelse(grepl("^cold", pr$season), "cold", "warm")
x <- merge(x, pr[, c("location_id", "sea", "adt", "stack_share", "aer_pred")], by = c("location_id", "sea"))
aer <- x$aer_pred * sqrt(x$stack_share * abs(x$in_mean - x$out_temp) / x$adt + 1 - x$stack_share); x$finf_pred <- P * aer / (aer + K)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country", "us_state")]; sa <- sa[!duplicated(sa$location_id), ]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA)); x <- x[!is.na(x$area), ]
x$broad <- as.character(cut(x$out_temp, c(-Inf, 10, 20, Inf), RG, right = FALSE))

# ---- indoor temperature regulation -------------------------------------------------------------------------------------------
wsl <- function(y, v, n) { k <- is.finite(v) & is.finite(y); v <- v[k]; y <- y[k]; if (length(v) < n) return(NA); s <- sum((v - mean(v))^2); if (!is.finite(s) || s <= 0) NA else sum((v - mean(v)) * (y - mean(y))) / s }
w20 <- x[x$out_temp >= 20, ]; hc <- do.call(rbind, lapply(split(w20, w20$location_id), function(d) data.frame(location_id = d$location_id[1], track = wsl(d$in_mean, d$out_temp, TRACK_DAYS))))
hc <- hc[is.finite(hc$track), ]; hc$tclass <- as.character(cut(hc$track, c(-Inf, 0.2, 0.4, Inf), TC, right = FALSE))
x <- merge(x, hc, by = "location_id"); say(format(nrow(x), big.mark = ","), " home-days in ", length(unique(x$location_id)), " homes with a tracking slope")
cat("\nHomes by area and class:\n"); print(table(unique(x[, c("location_id", "area", "tclass")])[, c("area", "tclass")])[, TC])

# ---- one unit per home and temperature range -----------------------------------------------------------------------------------
unit <- function(z, by) do.call(rbind, lapply(split(z, z[c("location_id", by)], drop = TRUE), function(d) { b <- wsl(d$in_pm, d$out_ref, MIN_DAYS); if (!is.finite(b) || b < -0.2 || b > 1.5) return(NULL)
  cbind(d[1, c("location_id", "area", "tclass", "track", "us_state", by)], obs = b, mod = mean(d$finf_pred), out = mean(d$out_ref), days = nrow(d)) }))
u <- unit(x, "broad"); say(nrow(u), " home-range units")
ci <- function(v) { v <- v[is.finite(v)]; if (length(v) < MIN_HOMES) return(NA); tt <- t.test(v); sprintf("%+.3f (%.3f to %.3f)", mean(v), tt$conf.int[1], tt$conf.int[2]) }
perf <- function(z, lab) do.call(rbind, lapply(AR, function(a) do.call(rbind, lapply(c(TC, "all classes"), function(cc) { d <- z[z$area == a & (cc == "all classes" | z$tclass == cc), ]; if (nrow(d) < MIN_HOMES) return(NULL); e <- d$mod - d$obs
  data.frame(days = lab, area = a, class = cc, homes = nrow(d), sensor_derived_median = round(median(d$obs), 3), model_median = round(median(d$mod), 3), bias = ci(e), mae = round(mean(abs(e)), 3),
    rmse = round(sqrt(mean(e^2)), 3), spearman = round(suppressWarnings(cor(d$mod, d$obs, method = "spearman")), 2), exposure_bias_ugm3 = round(mean(e * d$out), 2), exposure_mae_ugm3 = round(mean(abs(e * d$out)), 2), row.names = NULL) }))))
t1 <- do.call(rbind, lapply(RG, function(r) perf(u[u$broad == r, ], r)))
cat("\n1. Building model against each home's own slope, by indoor temperature regulation. Bias = model minus sensor-derived (mean, 95% CI):\n"); print(t1, row.names = FALSE)

x$hot <- ifelse(x$out_temp >= 25, "25 or more", NA); uh <- unit(x[!is.na(x$hot), ], "hot"); t2 <- if (is.null(uh)) NULL else perf(uh, "25 or more")
cat("\n2. The same on days at 25 C or more:\n"); print(t2, row.names = FALSE)
write.csv(rbind(t1, t2), file.path(odir, "model_error_regulation_ranges.csv"), row.names = FALSE)

# ---- change from below 10 C to 20 C or more ---------------------------------------------------------------------------------------
wide <- function(z) { w <- merge(z[z$broad == RG[1], c("location_id", "area", "tclass", "track", "obs", "mod")], z[z$broad == RG[3], c("location_id", "obs", "mod")], by = "location_id", suffixes = c("_c", "_w"))
  w$d_obs <- w$obs_w - w$obs_c; w$d_mod <- w$mod_w - w$mod_c; w$d_err <- w$d_mod - w$d_obs; w }
chg <- function(w) do.call(rbind, lapply(AR, function(a) do.call(rbind, lapply(c(TC, "all classes"), function(cc) { d <- w[w$area == a & (cc == "all classes" | w$tclass == cc), ]; if (nrow(d) < MIN_HOMES) return(NULL)
  data.frame(area = a, class = cc, homes = nrow(d), sensor_derived_change = ci(d$d_obs), modelled_change = ci(d$d_mod), model_error_in_change = ci(d$d_err), mae_of_change = round(mean(abs(d$d_err)), 3), row.names = NULL) }))))
w <- wide(u); t3 <- chg(w)
cat("\n3. Change in infiltration factor from days below 10 C to days at 20 C or more, by class (same homes in both ranges):\n"); print(t3, row.names = FALSE)
write.csv(t3, file.path(odir, "model_error_regulation_change.csv"), row.names = FALSE)

# ---- trend tests -------------------------------------------------------------------------------------------------------------------
cf <- function(f, d, term) { k <- tryCatch(summary(lm(f, d))$coefficients, error = function(e) NULL); if (is.null(k) || !term %in% rownames(k)) return(NA); sprintf("%+.3f (%.3f to %.3f), p = %.2g", k[term, 1], k[term, 1] - 1.96 * k[term, 2], k[term, 1] + 1.96 * k[term, 2], k[term, 4]) }
uw <- u[u$broad == RG[3], ]; uw$ae <- abs(uw$mod - uw$obs); uw$er <- uw$mod - uw$obs; uw$eur <- as.integer(uw$area == "Europe"); w$eur <- as.integer(w$area == "Europe")
t4 <- rbind(
  do.call(rbind, lapply(AR, function(a) data.frame(test = paste0(a, ": per 0.1 of tracking slope"), homes = sum(uw$area == a), absolute_error_at_20_or_more = cf(ae ~ I(track * 10), uw[uw$area == a, ], "I(track * 10)"),
    signed_error_at_20_or_more = cf(er ~ I(track * 10), uw[uw$area == a, ], "I(track * 10)"), error_in_change = cf(d_err ~ I(track * 10), w[w$area == a, ], "I(track * 10)")))),
  data.frame(test = "Europe minus United States, unadjusted", homes = nrow(uw), absolute_error_at_20_or_more = cf(ae ~ eur, uw, "eur"), signed_error_at_20_or_more = cf(er ~ eur, uw, "eur"), error_in_change = cf(d_err ~ eur, w, "eur")),
  data.frame(test = "Europe minus United States, adjusted for tracking slope", homes = nrow(uw), absolute_error_at_20_or_more = cf(ae ~ eur + track, uw, "eur"), signed_error_at_20_or_more = cf(er ~ eur + track, uw, "eur"), error_in_change = cf(d_err ~ eur + track, w, "eur")))
cat("\n4. Does model error rise as indoor temperature follows outdoor temperature? Coefficients with 95% CI:\n"); print(t4, row.names = FALSE)
write.csv(t4, file.path(odir, "model_error_regulation_trend.csv"), row.names = FALSE)

# ---- homes with less affected indoor sensors (optional) ---------------------------------------------------------------------------
if (requireNamespace("DBI", quietly = TRUE) && requireNamespace("duckdb", quietly = TRUE) && length(Sys.glob(pq))) tryCatch({
  con <- DBI::dbConnect(duckdb::duckdb()); ids <- paste(unique(u$location_id), collapse = ",")
  sc <- DBI::dbGetQuery(con, sprintf("SELECT location_id, median(pm03_count / pm25_raw) AS scale, count(*) AS n FROM read_parquet('%s')
     WHERE location_id IN (%s) AND pm25_raw BETWEEN 10 AND 30 AND pm03_count > 0 GROUP BY location_id HAVING count(*) >= 30", pq, ids)); DBI::dbDisconnect(con, shutdown = TRUE)
  la <- sc$location_id[sc$scale >= 70]; say(length(la), " of ", nrow(sc), " homes with a count scale have a less affected indoor sensor")
  ul <- u[u$location_id %in% la, ]; t5 <- do.call(rbind, lapply(RG, function(r) perf(ul[ul$broad == r, ], r)))
  cat("\n5a. Table 1 restricted to homes with a less affected indoor sensor:\n"); print(t5, row.names = FALSE)
  t5b <- chg(wide(ul)); cat("\n5b. Table 3 restricted to the same homes:\n"); print(t5b, row.names = FALSE)
  if (!is.null(t5)) write.csv(t5, file.path(odir, "model_error_regulation_less_affected.csv"), row.names = FALSE)
}, error = function(e) cat("\n5. Failed:", conditionMessage(e), "\n")) else cat("\n5. Skipped (needs DBI, duckdb and the parquet files).\n")

# ---- United States: state prevalence of central air conditioning ------------------------------------------------------------------
rf <- file.path(rdir, "sites", "recs_ac_by_state.csv")
if (file.exists(rf)) { rc <- read.csv(rf, stringsAsFactors = FALSE); us <- uw[uw$area == "United States", ]; us$central <- rc$pct_central[match(us$us_state, rc$state)]; us <- us[is.finite(us$central), ]
  wu <- w[w$area == "United States", ]; wu$central <- rc$pct_central[match(u$us_state[match(wu$location_id, u$location_id)], rc$state)]; wu <- wu[is.finite(wu$central), ]
  us$c10 <- us$central / 10; wu$c10 <- wu$central / 10; us$grp <- cut(us$central, quantile(us$central, c(0, 1/3, 2/3, 1)), include.lowest = TRUE, dig.lab = 3)
  t6 <- do.call(rbind, lapply(split(us, us$grp), function(d) data.frame(state_pct_central_ac = as.character(d$grp[1]), homes = nrow(d), states = length(unique(d$us_state)), sensor_derived_median = round(median(d$obs), 3),
    model_median = round(median(d$mod), 3), bias = ci(d$er), mae = round(mean(abs(d$er)), 3), spearman = round(suppressWarnings(cor(d$mod, d$obs, method = "spearman")), 2), row.names = NULL)))
  cat("\n6. United States, days at 20 C or more: model error by state prevalence of central air conditioning (thirds of homes):\n"); print(t6, row.names = FALSE)
  cat("   Per 10 percentage points of central air conditioning: absolute error ", cf(ae ~ c10, us, "c10"), "; signed error ", cf(er ~ c10, us, "c10"),
      "; error in the change ", cf(d_err ~ c10, wu, "c10"), "\n   (states: ", length(unique(us$us_state)), "; homes share a state, so these intervals are too narrow)\n", sep = "")
  write.csv(t6, file.path(odir, "model_error_regulation_state_ac.csv"), row.names = FALSE)
} else cat("\n6. Skipped (sites/recs_ac_by_state.csv not found).\n")

# ---- CO2-derived against predicted air exchange by class ---------------------------------------------------------------------------
a <- merge(pr[is.finite(pr$aer_obs) & is.finite(pr$aer_pred), ], unique(x[, c("location_id", "area", "tclass", "track")]), by = "location_id")
t7 <- do.call(rbind, lapply(split(a, list(a$sea, a$area), drop = TRUE), function(s) do.call(rbind, lapply(c(TC, "all classes"), function(cc) { d <- s[cc == "all classes" | s$tclass == cc, ]; if (nrow(d) < MIN_HOMES) return(NULL)
  data.frame(season = d$sea[1], area = d$area[1], class = cc, homes = nrow(d), co2_derived_median_per_h = round(median(d$aer_obs), 3), predicted_median_per_h = round(median(d$aer_pred), 3),
    ratio_of_medians = round(median(d$aer_obs) / median(d$aer_pred), 2), mae_per_h = round(mean(abs(d$aer_pred - d$aer_obs)), 3), spearman = round(suppressWarnings(cor(d$aer_pred, d$aer_obs, method = "spearman")), 2), row.names = NULL) }))))
cat("\n7. CO2-derived against predicted air exchange by class (independent of the PM sensors):\n"); print(t7, row.names = FALSE)
if (!is.null(t7)) write.csv(t7, file.path(odir, "model_error_regulation_co2.csv"), row.names = FALSE)
cat("\nCaveats: the tracking slope is measured on days at 20 C or more and is a proxy for how a home is operated, not a record of air conditioning;\nclasses with few homes have wide intervals; US levels below 10 C are sensitive to the sensor floor.\n")
cat("\nFiles in", odir, "\n"); options(op)
