# 99_exposure_assignment_validation.R
# Review question: if an epidemiological study has no indoor monitors, which infiltration factor should it use, how large is
# the error in absolute terms, and does a regional temperature-dependent factor transfer to places and years it was not fitted
# on? Script 93 compared six methods (A-F) with ratios on odd-week hold-outs. This script reports absolute errors and repeats the
# comparison under stricter hold-outs. EPA-corrected daily readings, cold season (Nov-Mar) and warm season (May-Sep), as script 93.
#   Methods: A regional constant; B building model; C regional by season; D regional by temperature range (below 10, 10-20,
#            20 C or more); E the home's own constant; F the home's own slope by temperature range. A-D need no indoor monitor.
#   Benchmark: the home's own slope in each temperature range, fitted ONLY on the held-out days (it has its own sampling error).
#   Hold-outs: 1. odd weeks, regional values from other homes (random fifths)          - as script 93
#              2. leave one year out: fitted on the other years, tested on that year
#              3. Europe, leave one country out: regional values from homes in other countries
#              4. United States, spatial blocks: regional values from homes in other 2 x 2 degree cells (cells in five groups)
#   Metrics, across home-by-range units: mean error (bias), mean absolute error, root mean square error, Spearman rank
#   correlation and calibration slope (benchmark regressed on the method; 1 = spread reproduced; shown only where the method varies between homes),
#   for the infiltration factor and, in ug/m3, for outdoor-origin indoor PM2.5 (factor x mean outdoor PM2.5 on the held-out days).
# Inputs : smoke_heat/home_day.csv.gz, airexchange/{home_predicted,europe_home_predicted}.csv, sites/site_attributes.csv, ag_sites.csv
# Outputs: data/derived/airexchange/exposure_validation_{metrics,d_versus_b}.csv
# Base R only. About 5 minutes.

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
op <- options(width = 230); MIN_FIT <- 10; MIN_HOMES <- 10; P <- 0.84; K <- 0.21; NFOLD <- 5; set.seed(99)
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "in_pm", "out_ref")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref) & is.finite(x$in_mean), ]; x$date <- as.character(x$date)
x$mo <- as.integer(substr(x$date, 6, 7)); x$sea <- ifelse(x$mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(x$mo %in% 5:9, "warm", NA)); x <- x[!is.na(x$sea), ]
na <- read.csv(file.path(rdir, "airexchange", "home_predicted.csv"), stringsAsFactors = FALSE); eu <- read.csv(file.path(rdir, "airexchange", "europe_home_predicted.csv"), stringsAsFactors = FALSE)
k <- c("location_id", "season", "adt", "stack_share", "aer_pred"); pr <- rbind(na[, k], eu[, k]); pr$sea <- ifelse(grepl("^cold", pr$season), "cold", "warm")
x <- merge(x, pr[, c("location_id", "sea", "adt", "stack_share", "aer_pred")], by = c("location_id", "sea"))
aer <- x$aer_pred * sqrt(x$stack_share * abs(x$in_mean - x$out_temp) / x$adt + 1 - x$stack_share); x$finf_pred <- P * aer / (aer + K)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA)); x <- x[!is.na(x$area), ]
st <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE, na.strings = "NA")[, c("location_id", "lat", "lon")]; st <- st[!duplicated(st$location_id), ]; x <- merge(x, st, by = "location_id")
x$broad <- as.character(cut(x$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE)); x$d <- as.Date(x$date); x$year <- as.integer(substr(x$date, 1, 4)); x$one <- "all"
x$odd <- as.integer(format(x$d, "%V")) %% 2 == 1; x$rand <- x$location_id %% NFOLD
cellid <- paste(floor(x$lat / 2), floor(x$lon / 2)); cg <- setNames(sample(rep_len(0:(NFOLD - 1), length(unique(cellid)))), unique(cellid)); x$block <- unname(cg[cellid])
x$ctry <- ifelse(is.na(x$country) | x$country == "", "unknown", x$country)
say(format(nrow(x), big.mark = ","), " home-days in ", length(unique(x$location_id)), " homes (", paste(names(table(unique(x[, c("location_id", "area")])$area)), table(unique(x[, c("location_id", "area")])$area), collapse = ", "), "); years ", paste(range(x$year), collapse = "-"))

sl <- function(d) if (nrow(d) < MIN_FIT || var(d$out_ref) <= 0) NA else { b <- cov(d$in_pm, d$out_ref) / var(d$out_ref); if (b < -0.2 || b > 1.5) NA else b }
fit <- function(z, by) { s <- split(z, z[c("location_id", by)], drop = TRUE); r <- do.call(rbind, lapply(s, function(d) cbind(d[1, c("location_id", "area", "fold", by), drop = FALSE], b = sl(d), out = mean(d$out_ref), days = nrow(d)))); r[is.finite(r$b), ] }
cl <- function(v) pmin(pmax(v, 0), 1)
reg <- function(f, by) do.call(rbind, lapply(unique(f$fold), function(k) { o <- f[f$fold != k, ]; if (!nrow(o)) return(NULL); a <- aggregate(o$b, o[, c("area", by), drop = FALSE], median); names(a)[ncol(a)] <- "v"; a$fold <- k; a }))
ML <- c(F_A = "A. regional constant", F_B = "B. building model", F_C = "C. regional, by season", F_D = "D. regional, by temperature range", F_E = "E. home's own constant", F_F = "F. home's own, by temperature range")

# one hold-out: returns home-by-range units with the benchmark and each method's factor
units <- function(z, train, test, fold) { z$fold <- fold; tr <- z[train, ]; te <- z[test, ]; if (!nrow(tr) || !nrow(te)) return(NULL)
  f_all <- fit(tr, "one"); f_sea <- fit(tr, "sea"); f_rng <- fit(tr, "broad"); if (!nrow(f_rng)) return(NULL)
  ra <- reg(f_all, "one"); rs <- reg(f_sea, "sea"); rr <- reg(f_rng, "broad"); kk <- function(d, by) do.call(paste, c(d[c("area", "fold", by)], sep = "|")); lk <- function(tab, d, by) if (is.null(tab)) NA else tab$v[match(kk(d, by), kk(tab, by))]
  te$F_A <- lk(ra, te, "one"); te$F_B <- te$finf_pred; te$F_C <- lk(rs, te, "sea"); te$F_D <- lk(rr, te, "broad"); te$F_E <- f_all$b[match(te$location_id, f_all$location_id)]
  fr <- f_rng$b[match(paste(te$location_id, te$broad), paste(f_rng$location_id, f_rng$broad))]; te$F_F <- ifelse(is.finite(fr), fr, te$F_E); for (m in names(ML)) te[[m]] <- cl(te[[m]])
  do.call(rbind, lapply(split(te, list(te$location_id, te$broad), drop = TRUE), function(d) { b <- sl(d); if (is.na(b)) return(NULL)
    cbind(d[1, c("location_id", "area", "broad")], held = b, out = mean(d$out_ref), days = nrow(d), t(colMeans(d[, names(ML)], na.rm = TRUE))) })) }

u1 <- units(x, !x$odd, x$odd, x$rand); say("1. odd weeks: ", nrow(u1), " home-range units")
u2 <- do.call(rbind, lapply(sort(unique(x$year)), function(y) { u <- units(x, x$year != y, x$year == y, x$rand); if (!is.null(u)) u$year <- y; u })); u2$location_id <- paste(u2$location_id, u2$year); u2$year <- NULL; say("2. leave one year out: ", nrow(u2), " units")
e <- x[x$area == "Europe", ]; u3 <- units(e, !e$odd, e$odd, e$ctry); say("3. Europe, leave one country out: ", nrow(u3), " units, ", length(unique(e$ctry)), " countries")
s <- x[x$area == "United States", ]; u4 <- units(s, !s$odd, s$odd, s$block); say("4. United States, spatial blocks: ", nrow(u4), " units, ", length(unique(cellid[x$area == "United States"])), " cells")
schemes <- list("1. odd weeks, other homes (random fifths)" = u1, "2. leave one year out" = u2, "3. Europe, leave one country out" = u3, "4. United States, 2 x 2 degree blocks" = u4)

metrics <- function(u, scheme) do.call(rbind, lapply(split(u, u$area), function(a) do.call(rbind, lapply(c("all ranges", "below 10", "10-20", "20 or more"), function(cn) { z <- if (cn == "all ranges") a else a[a$broad == cn, ]
  do.call(rbind, lapply(names(ML), function(m) { ok <- is.finite(z[[m]]); if (length(unique(z$location_id[ok])) < MIN_HOMES) return(NULL); f <- z[[m]][ok]; h <- z$held[ok]; er <- f - h; ex <- er * z$out[ok]; vary <- sd(f) > 1e-9 && m != "F_A" && !(m %in% c("F_C", "F_D") && cn != "all ranges")
    data.frame(hold_out = scheme, area = a$area[1], range = cn, method = ML[[m]], units = sum(ok), benchmark_median = round(median(h), 3), method_median = round(median(f), 3),
      bias = round(mean(er), 3), mae = round(mean(abs(er)), 3), rmse = round(sqrt(mean(er^2)), 3), spearman = if (vary) round(cor(f, h, method = "spearman"), 2) else NA,
      calibration_slope = if (vary) round(unname(coef(lm(h ~ f))[2]), 2) else NA, mean_outdoor_ugm3 = round(mean(z$out[ok]), 1),
      exposure_bias_ugm3 = round(mean(ex), 2), exposure_mae_ugm3 = round(mean(abs(ex)), 2), exposure_rmse_ugm3 = round(sqrt(mean(ex^2)), 2), row.names = NULL) })) }))))
t1 <- do.call(rbind, lapply(names(schemes), function(n) if (is.null(schemes[[n]])) NULL else metrics(schemes[[n]], n)))
cat("\n1. Each method against the home's own held-out slope. Errors are method minus benchmark; exposure = factor x outdoor PM2.5 (ug/m3):\n"); print(t1, row.names = FALSE)
write.csv(t1, file.path(odir, "exposure_validation_metrics.csv"), row.names = FALSE)

g <- function(m, col) t1[[col]][match(paste(t2$hold_out, t2$area, t2$range, m), paste(t1$hold_out, t1$area, t1$range, t1$method))]
t2 <- unique(t1[, c("hold_out", "area", "range")]); rownames(t2) <- NULL
t2$building_model_mae <- g(ML[["F_B"]], "mae"); t2$regional_constant_mae <- g(ML[["F_A"]], "mae"); t2$regional_temperature_mae <- g(ML[["F_D"]], "mae"); t2$home_own_temperature_mae <- g(ML[["F_F"]], "mae")
t2$mae_reduction_D_vs_B_pct <- round(100 * (1 - t2$regional_temperature_mae / t2$building_model_mae)); t2$mae_reduction_D_vs_A_pct <- round(100 * (1 - t2$regional_temperature_mae / t2$regional_constant_mae))
t2$building_model_exposure_mae_ugm3 <- g(ML[["F_B"]], "exposure_mae_ugm3"); t2$regional_temperature_exposure_mae_ugm3 <- g(ML[["F_D"]], "exposure_mae_ugm3")
t2$building_model_exposure_bias_ugm3 <- g(ML[["F_B"]], "exposure_bias_ugm3"); t2$regional_temperature_exposure_bias_ugm3 <- g(ML[["F_D"]], "exposure_bias_ugm3")
cat("\n2. The regional temperature-dependent factor (D) against the building model (B) and the regional constant (A). Mean absolute error of the\n   infiltration factor, and of outdoor-origin indoor PM2.5 in ug/m3. Method F is shown as the floor set by the benchmark's own sampling error:\n"); print(t2, row.names = FALSE)
write.csv(t2, file.path(odir, "exposure_validation_d_versus_b.csv"), row.names = FALSE)

rv <- aggregate(held ~ area + broad, u1, function(v) sprintf("%.3f (n = %d)", median(v), length(v)))
cat("\n3. The regional temperature-specific factors themselves (median per-home slope, all homes, odd-week benchmark), for use where no indoor monitor exists:\n"); print(rv, row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
