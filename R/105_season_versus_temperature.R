# 105_season_versus_temperature.R
# Review question: European infiltration is known to be higher in summer. Does outdoor temperature tell an exposure study anything
# that the calendar season does not? Script 99 found that a regional factor by season and a regional factor by temperature range
# have the same error on warm days. This script compares them where season and temperature DISAGREE.
#   Seasons: cold (Nov-Mar), shoulder (Apr, Oct), warm (May-Sep). Temperature ranges: below 10, 10-20, 20 C or more (daily mean outdoors).
#   Methods (none needs an indoor monitor): C regional factor by season; D regional factor by temperature range;
#            G regional factor by season AND temperature range (the most a study could do with both).
#   Regional factors are medians of per-home slopes in OTHER homes (random fifths), fitted on even weeks. The benchmark is the
#   home's own slope on the held-out odd weeks within each cell, so it has its own sampling error.
#   1. Season-by-range cells: cells where season and temperature agree (cold and below 10, warm and 20 or more) against cells
#      where they disagree (for example warm-season days at 10-20 C, shoulder-season days at 20 C or more).
#   2. Temperature anomalies: days at least 3 C warmer or cooler than the home's own average for that calendar month.
#   3. Timing of warm days: days at 20 C or more early (Apr-Jun), in mid-summer (Jul-Aug) and late (Sep-Oct). The benchmark shows
#      whether infiltration at the same temperature differs through the year, which a temperature factor cannot capture.
#   EPA-corrected daily readings, as scripts 93 and 99. US results depend on the sensor floor (scripts 83-98).
# Inputs : smoke_heat/home_day.csv.gz, sites/site_attributes.csv
# Outputs: data/derived/airexchange/season_vs_temperature_{cells,anomalies,timing}.csv
# Base R only. About 5 minutes.

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
op <- options(width = 230); MIN_FIT <- 10; MIN_HOMES <- 10; NFOLD <- 5; ANOM <- 3
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_pm", "out_ref")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref), ]; x$date <- as.character(x$date)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA)); x <- x[!is.na(x$area), ]
x$mo <- as.integer(substr(x$date, 6, 7)); x$sea <- ifelse(x$mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(x$mo %in% 5:9, "warm", "shoulder"))
x$broad <- as.character(cut(x$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE)); x$both <- paste(x$sea, x$broad, sep = " | ")
x$odd <- as.integer(format(as.Date(x$date), "%V")) %% 2 == 1; x$fold <- x$location_id %% NFOLD
clim <- aggregate(out_temp ~ location_id + mo, x, mean); names(clim)[3] <- "clim"; x <- merge(x, clim, by = c("location_id", "mo")); x$anom <- x$out_temp - x$clim
x$anom_class <- ifelse(x$anom >= ANOM, "unusually warm for the month", ifelse(x$anom <= -ANOM, "unusually cool for the month", "typical for the month"))
x$timing <- ifelse(x$broad != "20 or more", NA, ifelse(x$mo %in% 4:6, "early (Apr-Jun)", ifelse(x$mo %in% 7:8, "mid-summer (Jul-Aug)", ifelse(x$mo %in% 9:10, "late (Sep-Oct)", NA))))
say(format(nrow(x), big.mark = ","), " home-days in ", length(unique(x$location_id)), " homes (", paste(names(table(unique(x[, c("location_id", "area")])$area)), table(unique(x[, c("location_id", "area")])$area), collapse = ", "), ")")

sl <- function(d) if (nrow(d) < MIN_FIT || var(d$out_ref) <= 0) NA else { b <- cov(d$in_pm, d$out_ref) / var(d$out_ref); if (b < -0.2 || b > 1.5) NA else b }
cl <- function(v) pmin(pmax(v, 0), 1)
# per-home slopes on the training days, then the regional median from homes in the other folds
regional <- function(tr, by) { s <- split(tr, tr[c("location_id", by)], drop = TRUE)
  f <- do.call(rbind, lapply(s, function(d) cbind(d[1, c("area", "fold", by), drop = FALSE], b = sl(d)))); f <- f[is.finite(f$b), ]
  do.call(rbind, lapply(0:(NFOLD - 1), function(k) { o <- f[f$fold != k, ]; n <- aggregate(o$b, o[, c("area", by), drop = FALSE], length); a <- aggregate(o$b, o[, c("area", by), drop = FALSE], median)
    names(a)[ncol(a)] <- "v"; a$v[n$x < MIN_HOMES] <- NA; a$fold <- k; a })) }
tr <- x[!x$odd, ]; te <- x[x$odd, ]
lk <- function(tab, d, by) tab$v[match(do.call(paste, c(d[c("area", "fold", by)], sep = "|")), do.call(paste, c(tab[c("area", "fold", by)], sep = "|")))]
te$F_C <- cl(lk(regional(tr, "sea"), te, "sea")); te$F_D <- cl(lk(regional(tr, "broad"), te, "broad")); g <- cl(lk(regional(tr, "both"), te, "both")); te$F_G <- ifelse(is.finite(g), g, te$F_D)
ML <- c(F_C = "C. regional, by season", F_D = "D. regional, by temperature range", F_G = "G. regional, by season and range")
say("regional factors fitted on even weeks; ", format(nrow(te), big.mark = ","), " held-out home-days")

# units: one per home and cell, with the home's own held-out slope and the mean factor each method assigned to those days
units <- function(te, cell) { te <- te[!is.na(te[[cell]]), ]; do.call(rbind, lapply(split(te, list(te$location_id, te[[cell]]), drop = TRUE), function(d) { b <- sl(d); if (is.na(b)) return(NULL)
  cbind(d[1, c("location_id", "area", cell)], held = b, out = mean(d$out_ref), temp = mean(d$out_temp), days = nrow(d), t(colMeans(d[, names(ML)], na.rm = TRUE))) })) }
tab <- function(u, cell) { r <- do.call(rbind, lapply(split(u, list(u$area, u[[cell]]), drop = TRUE), function(z) { if (length(unique(z$location_id)) < MIN_HOMES) return(NULL)
  o <- data.frame(area = z$area[1], cell = z[[cell]][1], homes = nrow(z), mean_outdoor_temp = round(mean(z$temp), 1), benchmark_median = round(median(z$held), 3))
  for (m in names(ML)) { e <- z[[m]] - z$held; o[[paste0("assigned_", sub("F_", "", m))]] <- round(median(z[[m]], na.rm = TRUE), 3); o[[paste0("bias_", sub("F_", "", m))]] <- round(mean(e, na.rm = TRUE), 3); o[[paste0("mae_", sub("F_", "", m))]] <- round(mean(abs(e), na.rm = TRUE), 3) }
  d <- abs(z$F_C - z$held) - abs(z$F_D - z$held); d <- d[is.finite(d)]; tt <- if (length(d) >= MIN_HOMES && sd(d) > 0) t.test(d) else NULL
  o$mae_C_minus_D <- if (is.null(tt)) NA else sprintf("%+.3f (%.3f to %.3f)", mean(d), tt$conf.int[1], tt$conf.int[2])
  o$exposure_mae_C_ugm3 <- round(mean(abs(z$F_C - z$held) * z$out, na.rm = TRUE), 2); o$exposure_mae_D_ugm3 <- round(mean(abs(z$F_D - z$held) * z$out, na.rm = TRUE), 2); o })); rownames(r) <- NULL; names(r)[2] <- cell; r }

u1 <- units(te, "both"); t1 <- tab(u1, "both")
agree <- c("cold | below 10", "warm | 20 or more"); t1$season_and_temperature <- ifelse(t1$both %in% agree, "agree", "disagree"); t1 <- t1[order(t1$area, t1$season_and_temperature, t1$both), ]
cat("\n1. Season-by-temperature cells. C = factor by season, D = factor by temperature range, G = by both. Errors are assigned minus the home's own held-out slope.\n   mae_C_minus_D above zero means temperature did better than season:\n"); print(t1, row.names = FALSE)
write.csv(t1, file.path(odir, "season_vs_temperature_cells.csv"), row.names = FALSE)
u1$agree <- ifelse(u1$both %in% agree, "agree", "disagree")
s1 <- do.call(rbind, lapply(split(u1, list(u1$area, u1$agree), drop = TRUE), function(z) { d <- abs(z$F_C - z$held) - abs(z$F_D - z$held); k <- is.finite(d); tt <- t.test(d[k])
  data.frame(area = z$area[1], season_and_temperature = z$agree[1], units = sum(k), homes = length(unique(z$location_id[k])), mae_C = round(mean(abs(z$F_C - z$held)[k]), 3), mae_D = round(mean(abs(z$F_D - z$held)[k]), 3), mae_G = round(mean(abs(z$F_G - z$held)[k]), 3),
             mae_C_minus_D = sprintf("%+.3f (%.3f to %.3f)", mean(d[k]), tt$conf.int[1], tt$conf.int[2]), reduction_D_vs_C_pct = round(100 * (1 - mean(abs(z$F_D - z$held)[k]) / mean(abs(z$F_C - z$held)[k]))), share_of_days_pct = NA) }))
dd <- aggregate(days ~ area + agree, u1, sum); s1$share_of_days_pct <- round(100 * dd$days[match(paste(s1$area, s1$season_and_temperature), paste(dd$area, dd$agree))] / tapply(dd$days, dd$area, sum)[s1$area])
cat("\n1b. The same, pooled over cells where season and temperature agree and where they disagree (intervals treat home-cell units as independent):\n"); print(s1, row.names = FALSE)

u2 <- units(te, "anom_class"); t2 <- tab(u2, "anom_class")
cat("\n2. Days at least ", ANOM, " C warmer or cooler than the home's own mean for that calendar month:\n", sep = ""); print(t2, row.names = FALSE); write.csv(t2, file.path(odir, "season_vs_temperature_anomalies.csv"), row.names = FALSE)
te$sea_anom <- ifelse(te$anom_class == "typical for the month", NA, paste(te$sea, te$anom_class, sep = " | ")); u2b <- units(te, "sea_anom")
if (!is.null(u2b)) { t2b <- tab(u2b, "sea_anom"); cat("\n2b. The unusual days, by season:\n"); print(t2b, row.names = FALSE) }

u3 <- units(te, "timing"); t3 <- tab(u3, "timing")
cat("\n3. Days at 20 C or more, by time of year. The benchmark column shows whether infiltration at these temperatures differs through the year:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "season_vs_temperature_timing.csv"), row.names = FALSE)
w <- merge(u3[u3$timing == "early (Apr-Jun)", c("location_id", "area", "held", "temp")], u3[u3$timing == "late (Sep-Oct)", c("location_id", "held", "temp")], by = "location_id", suffixes = c("_early", "_late"))
if (nrow(w)) { cat("\n3b. Same homes, early minus late warm days (benchmark slope and mean outdoor temperature):\n")
  print(do.call(rbind, lapply(split(w, w$area), function(z) if (nrow(z) < MIN_HOMES) NULL else { tt <- t.test(z$held_early - z$held_late)
    data.frame(area = z$area[1], homes = nrow(z), early_minus_late_infiltration = sprintf("%+.3f (%.3f to %.3f)", mean(z$held_early - z$held_late), tt$conf.int[1], tt$conf.int[2]), early_minus_late_temp_C = round(mean(z$temp_early - z$temp_late), 1)) })), row.names = FALSE) }
cat("\nCaveats: the benchmark is the home's own slope on few held-out days and is noisy, so differences between methods matter more than levels;\nUS values depend on the sensor floor; cells with fewer than", MIN_HOMES, "homes are not shown.\n")
cat("\nFiles in", odir, "\n"); options(op)
