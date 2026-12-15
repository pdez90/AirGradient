# 93_exposure_error.R
# How much error does each way of assigning an infiltration factor (Finf) put into estimated exposure to outdoor PM2.5 indoors?
# Outdoor-origin indoor PM2.5 on a day = Finf x outdoor PM2.5. Six ways to get Finf are compared on days and homes held out
# from fitting (EPA-corrected daily readings, cold season Nov-Mar and warm season May-Sep, as scripts 81 and 84):
#   needing no indoor sensor in the home (what an exposure study can use):
#     A. one constant per region (median of the per-home slopes of other homes)
#     B. the building model (LBNL chain, each day's indoor-outdoor temperature difference; scripts 52 / 70 / 74)
#     C. sensor-derived by region and season (median per-home slope of other homes, cold / warm)
#     D. sensor-derived by region and temperature range (median per-home slope of other homes; below 10, 10-20, 20 C or more)
#   needing the home's own sensors (the ceiling):
#     E. the home's own constant slope        F. the home's own slope by temperature range
#   Hold-out: slopes are fitted on even ISO weeks and tested on odd weeks; regional values for a home come from homes in the
#   other four of five folds. Slopes outside -0.2 to 1.5 are dropped and values used for prediction are kept within 0 to 1.
#   1. Finf error: each method's Finf against the home's own held-out slope (fitted on the test weeks), by region and condition
#      (cold season, warm season, days below 10 C, days at 20 C or more): ratio, absolute error and rank correlation across homes.
#   2. Exposure error by day type on test days (cold season; warm ordinary; heatwave only; smoke only; smoke and heatwave, as
#      script 74): estimated outdoor-origin indoor PM2.5 under each method relative to method F, and the error in predicted
#      indoor PM2.5 (prediction = the home's training-week baseline + Finf x outdoor).
#   3. Part 1 again in homes whose indoor sensor is in the less affected (high count scale) group of script 92.
# Inputs : smoke_heat/home_day.csv.gz, airexchange/{home_predicted,europe_home_predicted}.csv, sites/site_attributes.csv,
#          data/parquet and ag_sites.csv (count scale only).   Outputs: data/derived/airexchange/exposure_error_{finf,daytype,finf_less_affected}.csv
# Needs DBI, duckdb and survival.

suppressPackageStartupMessages({ library(DBI); library(survival) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
pq <- file.path(root, "data", "parquet", "*.parquet"); op <- options(width = 230); FLOOR <- 1; MIN_DAYS <- 10; MIN_HOMES <- 10; P <- 0.84; K <- 0.21
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- daily raw and count readings, indoor and outdoor reference (as script 82, all hours of the local day) --------------------------
q("CREATE TABLE sites AS SELECT location_id, location_type, model_class, lat, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE ((lat BETWEEN 10 AND 75 AND lon BETWEEN -170 AND -50) OR (lat BETWEEN 34 AND 72 AND lon BETWEEN -25 AND 45))
     AND ((location_type = 'Indoor' AND model_class <> 'outdoor') OR (location_type = 'Outdoor' AND model_class <> 'indoor'))", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE hourly AS
   WITH h AS (SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(pm1) AS pm1, avg(pm10) AS pm10, avg(pm03_count) AS cnt
              FROM read_parquet('%s') WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites) GROUP BY location_id, utc_time)
   SELECT h.location_id, s.location_type, h.utc_time, CAST(h.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS DATE) AS date,
     CASE WHEN pm BETWEEN 0 AND 1000 AND NOT (pm > 5 AND pm1 = pm AND pm10 = pm) THEN pm END AS pm_raw, CASE WHEN cnt >= 0 AND pm BETWEEN 0 AND 1000 THEN cnt END AS cnt
   FROM h JOIN sites s USING (location_id)", pq)
# ---- merge with the daily EPA-corrected data, temperature and the model inputs (as script 81) -----------------------------------
x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "in_pm", "out_ref", "class")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref) & is.finite(x$in_mean), ]; x$date <- as.character(x$date)
x$mo <- as.integer(substr(x$date, 6, 7)); x$sea <- ifelse(x$mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(x$mo %in% 5:9, "warm", NA)); x <- x[!is.na(x$sea), ]
na <- read.csv(file.path(rdir, "airexchange", "home_predicted.csv"), stringsAsFactors = FALSE); eu <- read.csv(file.path(rdir, "airexchange", "europe_home_predicted.csv"), stringsAsFactors = FALSE)
k <- c("location_id", "season", "adt", "stack_share", "aer_pred"); pr <- rbind(na[, k], eu[, k]); pr$sea <- ifelse(grepl("^cold", pr$season), "cold", "warm")
x <- merge(x, pr[, c("location_id", "sea", "adt", "stack_share", "aer_pred")], by = c("location_id", "sea"))
aer <- x$aer_pred * sqrt(x$stack_share * abs(x$in_mean - x$out_temp) / x$adt + 1 - x$stack_share); x$finf_pred <- P * aer / (aer + K)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% "Canada", "Canada", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA))); x <- x[!is.na(x$area), ]
x$band <- cut(x$out_temp, c(-Inf, 0, 5, 10, 15, 20, 25, Inf), c("below 0", "0-5", "5-10", "10-15", "15-20", "20-25", "25 or more"), right = FALSE); x$mid <- c(-3, 2.5, 7.5, 12.5, 17.5, 22.5, 28)[as.integer(x$band)]
x$broad <- cut(x$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE)
all81 <- x                                                                     # as script 81: all homes, EPA-corrected
stopifnot("class" %in% names(x)); x <- x[x$area %in% c("Europe", "United States"), ]; x$d <- as.Date(x$date)
SC_LO <- 10; SC_HI <- 30; MIN_SC_HOURS <- 30; CUT <- 70; MIN_FIT <- 10; NFOLD <- 5; rngs <- levels(x$broad)
hi <- g("SELECT location_id FROM hourly WHERE location_type = 'Indoor' AND pm_raw BETWEEN %d AND %d AND cnt > 0 GROUP BY location_id HAVING count(*) >= %d AND median(cnt / pm_raw) >= %d", SC_LO, SC_HI, MIN_SC_HOURS, CUT)$location_id

# ---- day types (as script 74) and the hold-out split -----------------------------------------------------------------------------------
flag_runs <- function(s, dates, min_len = 2) { new <- !s | c(TRUE, diff(as.numeric(dates)) != 1) | !c(FALSE, head(s, -1)); rid <- cumsum(new); s & ave(as.numeric(s), rid, FUN = sum) >= min_len }
x <- x[order(x$location_id, x$d), ]; x$heat <- FALSE
for (id in unique(x$location_id)) { i <- which(x$location_id == id & x$sea == "warm"); if (length(i) >= 60) x$heat[i] <- flag_runs(x$out_temp[i] > unname(quantile(x$out_temp[i], 0.95)), x$d[i]) }
cls <- suppressWarnings(as.integer(substr(x$class, 1, 1))); x$smoke <- ifelse(cls %in% 2:4, TRUE, ifelse(cls %in% 0, FALSE, NA))
x$type <- ifelse(x$sea == "cold", "cold season", ifelse(is.na(x$smoke), NA, c("warm season, ordinary", "heatwave only", "smoke only", "smoke and heatwave")[1 + x$heat + 2 * x$smoke]))
x$test <- as.integer(format(x$d, "%V")) %% 2 == 1; x$fold <- x$location_id %% NFOLD
say(format(nrow(x), big.mark = ","), " home-days in ", length(unique(x$location_id)), " homes; ", format(sum(x$test), big.mark = ","), " held out (odd weeks)")

# ---- per-home slopes on training and on test weeks -------------------------------------------------------------------------------------
sl <- function(d) if (nrow(d) < MIN_FIT || var(d$out_ref) <= 0) NA else { b <- cov(d$in_pm, d$out_ref) / var(d$out_ref); if (b < -0.2 || b > 1.5) NA else b }
fit <- function(z, by) { s <- split(z, z[c("location_id", by)], drop = TRUE); r <- do.call(rbind, lapply(s, function(d) cbind(d[1, c("location_id", "area", "fold", by), drop = FALSE], b = sl(d)))); r[is.finite(r$b), ] }
tr <- x[!x$test, ]; te <- x[x$test, ]; tr$one <- "all"; te$one <- "all"
f_all <- fit(tr, "one"); f_sea <- fit(tr, "sea"); f_rng <- fit(tr, "broad")
cl <- function(v) pmin(pmax(v, 0), 1)
reg <- function(f, by) { o <- do.call(rbind, lapply(0:(NFOLD - 1), function(k) { a <- aggregate(f$b[f$fold != k], f[f$fold != k, c("area", by), drop = FALSE], median); names(a)[ncol(a)] <- "v"; a$fold <- k; a })); o }
key <- function(d, by) do.call(paste, c(d[c("area", "fold", by)], sep = "|")); hkey <- function(d, by) do.call(paste, c(d[c("location_id", by)], sep = "|"))
lk <- function(tab, d, by) { tab$v[match(key(d, by), key(tab, by))] }
assign_f <- function(d) { d$one <- "all"
  d$F_A <- lk(reg(f_all, "one"), d, "one"); d$F_B <- d$finf_pred; d$F_C <- lk(reg(f_sea, "sea"), d, "sea"); d$F_D <- lk(reg(f_rng, "broad"), d, "broad")
  d$F_E <- f_all$b[match(d$location_id, f_all$location_id)]; fr <- f_rng$b[match(hkey(d, "broad"), hkey(f_rng, "broad"))]; d$F_F <- ifelse(is.finite(fr), fr, d$F_E)
  for (m in paste0("F_", LETTERS[1:6])) d[[m]] <- cl(d[[m]]); d }
te <- assign_f(te); tr <- assign_f(tr)
ML <- c(F_A = "A. regional constant", F_B = "B. building model", F_C = "C. regional, by season", F_D = "D. regional, by temperature range", F_E = "E. home's own constant", F_F = "F. home's own, by temperature range")

# ---- 1. Finf against the home's held-out slope ----------------------------------------------------------------------------------------
conds <- list("cold season" = te$sea == "cold", "warm season" = te$sea == "warm", "days below 10 C" = te$broad == rngs[1], "days at 20 C or more" = te$broad == rngs[3])
finf_tab <- function(te, keep = rep(TRUE, nrow(te))) do.call(rbind, lapply(names(conds), function(cn) { z <- te[conds[[cn]] & keep, ]; if (!nrow(z)) return(NULL)
  h <- do.call(rbind, lapply(split(z, z$location_id), function(d) { b <- sl(d); if (is.na(b)) return(NULL); cbind(d[1, c("location_id", "area")], held = b, t(colMeans(d[, names(ML)], na.rm = TRUE))) }))
  if (is.null(h)) return(NULL); do.call(rbind, lapply(split(h, h$area), function(a) do.call(rbind, lapply(names(ML), function(m) { ok <- is.finite(a[[m]]); if (sum(ok) < MIN_HOMES) return(NULL); e <- a[[m]][ok] - a$held[ok]
    data.frame(area = a$area[1], condition = cn, method = ML[[m]], homes = sum(ok), held_out_finf_median = round(median(a$held[ok]), 3), method_finf_median = round(median(a[[m]][ok]), 3), ratio_of_medians = round(median(a[[m]][ok]) / median(a$held[ok]), 2),
               mean_error = round(mean(e), 3), mean_absolute_error = round(mean(abs(e)), 3), rank_correlation_across_homes = if (sd(a[[m]][ok]) > 0) round(cor(a[[m]][ok], a$held[ok], method = "spearman"), 2) else NA, row.names = NULL) })))) }))
t1 <- finf_tab(te); t1 <- t1[order(t1$area, match(t1$condition, names(conds)), t1$method), ]
cat("\n1. Infiltration factor from each method against the home's own held-out slope (test weeks):\n"); print(t1, row.names = FALSE); write.csv(t1, file.path(odir, "exposure_error_finf.csv"), row.names = FALSE)

# ---- 2. exposure and indoor PM2.5 error by day type ---------------------------------------------------------------------------------------
types <- c("cold season", "warm season, ordinary", "heatwave only", "smoke only", "smoke and heatwave")
base <- function(m) { a <- tapply(tr$in_pm - tr[[m]] * tr$out_ref, tr$location_id, mean, na.rm = TRUE); a[as.character(te$location_id)] }
for (m in names(ML)) te[[paste0("P_", m)]] <- base(m) + te[[m]] * te$out_ref
t2 <- do.call(rbind, lapply(split(te[!is.na(te$type), ], list(te$area[!is.na(te$type)], te$type[!is.na(te$type)]), drop = TRUE), function(z) { z <- z[is.finite(z$F_F), ]; if (length(unique(z$location_id)) < MIN_HOMES) return(NULL)
  do.call(rbind, lapply(names(ML), function(m) { ok <- is.finite(z[[m]]) & is.finite(z[[paste0("P_", m)]]); e <- z[[paste0("P_", m)]][ok] - z$in_pm[ok]
    data.frame(area = z$area[1], day_type = z$type[1], method = ML[[m]], homes = length(unique(z$location_id[ok])), days = sum(ok), outdoor_pm25_mean = round(mean(z$out_ref[ok]), 1), indoor_pm25_mean = round(mean(z$in_pm[ok]), 1),
               outdoor_origin_indoor_pm25 = round(mean(z[[m]][ok] * z$out_ref[ok]), 2), relative_to_method_F = round(sum(z[[m]][ok] * z$out_ref[ok]) / sum(z$F_F[ok] * z$out_ref[ok]), 2),
               indoor_prediction_bias = round(mean(e), 2), indoor_prediction_mae = round(mean(abs(e)), 2), row.names = NULL) })) }))
t2 <- t2[order(t2$area, match(t2$day_type, types), t2$method), ]
cat("\n2. Estimated outdoor-origin indoor PM2.5 (ug/m3) and error in predicted indoor PM2.5 on held-out days, by day type:\n"); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "exposure_error_daytype.csv"), row.names = FALSE)

# ---- 3. part 1 in homes with a less affected indoor sensor -----------------------------------------------------------------------------
t3 <- finf_tab(te, te$location_id %in% hi)
if (!is.null(t3)) { t3 <- t3[order(t3$area, match(t3$condition, names(conds)), t3$method), ]; cat("\n3. As 1, homes whose indoor sensor is in the less affected (high count scale) group:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "exposure_error_finf_less_affected.csv"), row.names = FALSE)
} else cat("\n3. Too few homes with a less affected indoor sensor.\n")
cat("\nFiles in", odir, "\n"); options(op)
