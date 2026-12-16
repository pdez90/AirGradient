# 106_health_effect_simulation.R
# Review question: what does the error in assigned infiltration do to a health-effect estimate? In particular, can it make the
# effect of PM2.5 appear to depend on temperature when it does not?
#   Design. The homes and days are real. The "true" exposure of each home-day is outdoor-origin indoor PM2.5:
#     true exposure = the home's own infiltration factor in that temperature range x outdoor PM2.5.
#   A health outcome is defined as outcome = beta x true exposure + noise, with the SAME beta on every day (no effect modification).
#   A study without indoor monitors would replace the true exposure with one of:
#     1 outdoor PM2.5 alone; 2 building-model factor x outdoor; 3 regional factor by season x outdoor;
#     4 regional factor by temperature range x outdoor; 5 regional constant x outdoor.
#   Regional factors come from other homes (random fifths). The analysis is a within-home (fixed-effects) regression of the
#   outcome on the assigned exposure, adjusted for temperature range and month, as in a panel or case-crossover study.
#   Because the outcome is linear in the true exposure, the expected estimate does not depend on the noise or on beta: it equals
#   beta x (coefficient of the true exposure regressed on the assigned exposure). This script reports that coefficient exactly
#   and obtains intervals by resampling homes. No health data are used.
#   Reported for each region and method:
#     a. calibration: expected estimate / beta, per ug/m3 of the assigned exposure (1 = unbiased);
#     b. the same per interquartile range of the assigned exposure, relative to the true exposure (comparable between methods);
#     c. precision: the within-home correlation between assigned and true exposure, squared (share of the information retained);
#     d. apparent effect modification: expected estimate on days at 20 C or more divided by that on days below 10 C. The truth is 1.
#   Limits: the "true" factor is sensor-derived and noisy, it is the home's own slope by temperature range (so it assumes the
#   temperature dependence found in this study), and US values depend on the sensor floor. This is an illustration of consequences
#   under the paper's estimates, not evidence about any health effect.
# Inputs : smoke_heat/home_day.csv.gz, airexchange/{home_predicted,europe_home_predicted}.csv, sites/site_attributes.csv
# Outputs: data/derived/airexchange/health_simulation_{calibration,modification}.csv
# Base R only. About 5 minutes.

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
op <- options(width = 230); MIN_FIT <- 10; MIN_HOMES <- 10; P <- 0.84; K <- 0.21; NFOLD <- 5; NBOOT <- 500; set.seed(106)
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

# ---- data, as script 99 ------------------------------------------------------------------------------------------------------------
x <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "rgroup", "date", "out_temp", "in_mean", "in_pm", "out_ref")]
x <- x[x$rgroup %in% c("North America", "Europe") & is.finite(x$out_temp) & is.finite(x$in_pm) & is.finite(x$out_ref) & is.finite(x$in_mean), ]; x$date <- as.character(x$date)
x$mo <- as.integer(substr(x$date, 6, 7)); x$sea <- ifelse(x$mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(x$mo %in% 5:9, "warm", NA)); x <- x[!is.na(x$sea), ]
na <- read.csv(file.path(rdir, "airexchange", "home_predicted.csv"), stringsAsFactors = FALSE); eu <- read.csv(file.path(rdir, "airexchange", "europe_home_predicted.csv"), stringsAsFactors = FALSE)
k <- c("location_id", "season", "adt", "stack_share", "aer_pred"); pr <- rbind(na[, k], eu[, k]); pr$sea <- ifelse(grepl("^cold", pr$season), "cold", "warm")
x <- merge(x, pr[, c("location_id", "sea", "adt", "stack_share", "aer_pred")], by = c("location_id", "sea"))
aer <- x$aer_pred * sqrt(x$stack_share * abs(x$in_mean - x$out_temp) / x$adt + 1 - x$stack_share); x$F_model <- P * aer / (aer + K)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]; x <- merge(x, sa, by = "location_id", all.x = TRUE)
x$area <- ifelse(x$rgroup == "Europe", "Europe", ifelse(x$country %in% c("USA", "United States", "US"), "United States", NA)); x <- x[!is.na(x$area) & is.finite(x$F_model), ]
x$broad <- as.character(cut(x$out_temp, c(-Inf, 10, 20, Inf), c("below 10", "10-20", "20 or more"), right = FALSE)); x$one <- "all"; x$fold <- x$location_id %% NFOLD; x$out <- pmax(x$out_ref, 0)

# ---- infiltration factors ------------------------------------------------------------------------------------------------------------
sl <- function(d) if (nrow(d) < MIN_FIT || var(d$out_ref) <= 0) NA else { b <- cov(d$in_pm, d$out_ref) / var(d$out_ref); if (b < -0.2 || b > 1.5) NA else b }
cl <- function(v) pmin(pmax(v, 0), 1)
fit <- function(by) { s <- split(x, x[c("location_id", by)], drop = TRUE); f <- do.call(rbind, lapply(s, function(d) cbind(d[1, c("location_id", "area", "fold", by), drop = FALSE], b = sl(d)))); f[is.finite(f$b), ] }
reg <- function(f, by) do.call(rbind, lapply(0:(NFOLD - 1), function(kk) { o <- f[f$fold != kk, ]; a <- aggregate(o$b, o[, c("area", by), drop = FALSE], median); names(a)[ncol(a)] <- "v"; a$fold <- kk; a }))
lk <- function(tab, by) tab$v[match(do.call(paste, c(x[c("area", "fold", by)], sep = "|")), do.call(paste, c(tab[c("area", "fold", by)], sep = "|")))]
f_rng <- fit("broad"); f_sea <- fit("sea"); f_all <- fit("one")
x$F_true <- cl(f_rng$b[match(paste(x$location_id, x$broad), paste(f_rng$location_id, f_rng$broad))])
x$F_const <- cl(lk(reg(f_all, "one"), "one")); x$F_season <- cl(lk(reg(f_sea, "sea"), "sea")); x$F_temp <- cl(lk(reg(f_rng, "broad"), "broad"))
x <- x[is.finite(x$F_true) & is.finite(x$F_const) & is.finite(x$F_season) & is.finite(x$F_temp), ]
nr <- tapply(x$broad, x$location_id, function(v) length(unique(v))); x <- x[x$location_id %in% names(nr)[nr >= 2], ]                 # homes observed in at least two temperature ranges
x$E_true <- x$F_true * x$out
EX <- list("0. true exposure (check)" = x$E_true, "1. outdoor PM2.5 alone" = x$out, "2. building model x outdoor" = x$F_model * x$out, "3. regional factor by season x outdoor" = x$F_season * x$out,
           "4. regional factor by temperature range x outdoor" = x$F_temp * x$out, "5. regional constant x outdoor" = x$F_const * x$out)
say(format(nrow(x), big.mark = ","), " home-days in ", length(unique(x$location_id)), " homes (", paste(names(table(unique(x[, c("location_id", "area")])$area)), table(unique(x[, c("location_id", "area")])$area), collapse = ", "), ")")
cat("\n   Median true factor and outdoor PM2.5 by region and temperature range:\n"); print(aggregate(cbind(F_true, out) ~ area + broad, x, function(v) round(median(v), 3)), row.names = FALSE)

# ---- within-home regressions through per-home cross-products, so homes can be resampled quickly ------------------------------------------
# covariates: temperature range and month (dummies). All columns are centred within home.
cov_mat <- function(d) { m <- cbind(r2 = d$broad == "10-20", r3 = d$broad == "20 or more", sapply(sort(unique(x$mo))[-1], function(mm) d$mo == mm)) * 1; m }
centre <- function(m, id) m - rowsum(m, id)[as.character(id), , drop = FALSE] / as.vector(table(id)[as.character(id)])
solve_safe <- function(A, b) { ok <- diag(A) > 1e-10; out <- rep(NA_real_, length(b)); if (any(ok)) out[ok] <- tryCatch(qr.solve(A[ok, ok, drop = FALSE], b[ok]), error = function(e) MASS_ginv(A[ok, ok, drop = FALSE]) %*% b[ok]); out }
MASS_ginv <- function(A) { s <- svd(A); pos <- s$d > max(s$d) * 1e-10; s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos]) }
run <- function(a) { d <- x[x$area == a, ]; id <- d$location_id; hid <- sort(unique(id)); C <- cov_mat(d); y <- d$E_true
  res <- lapply(names(EX), function(nm) { e <- EX[[nm]][x$area == a]
    X1 <- centre(cbind(e = e, C), id)                                                                    # one slope
    cold <- (d$broad == "below 10") * 1; mild <- (d$broad == "10-20") * 1; warm <- (d$broad == "20 or more") * 1
    X2 <- centre(cbind(e_cold = e * cold, e_mild = e * mild, e_warm = e * warm, C), id)                  # one slope per temperature range
    yc <- centre(cbind(y), id)[, 1]; ec <- X1[, 1]
    per <- function(X) { g <- factor(id, hid); list(A = lapply(split(seq_len(nrow(X)), g), function(i) crossprod(X[i, , drop = FALSE])), b = lapply(split(seq_len(nrow(X)), g), function(i) crossprod(X[i, , drop = FALSE], yc[i]))) }
    p1 <- per(X1); p2 <- per(X2)
    est <- function(w) { A1 <- Reduce(`+`, Map(`*`, p1$A, w)); b1 <- Reduce(`+`, Map(`*`, p1$b, w)); A2 <- Reduce(`+`, Map(`*`, p2$A, w)); b2 <- Reduce(`+`, Map(`*`, p2$b, w))
      c(slope = solve_safe(A1, b1)[1], solve_safe(A2, b2)[1:3]) }
    full <- est(rep(1, length(hid))); bt <- t(replicate(NBOOT, est(as.vector(table(factor(sample(hid, replace = TRUE), hid))))))
    iq <- IQR(ec); r2 <- cor(ec, yc)^2
    list(name = nm, full = full, bt = bt, iqr = iq, r2 = r2, homes = length(hid), days = nrow(d)) })
  names(res) <- names(EX); res }
qi <- function(v) sprintf("%.2f (%.2f to %.2f)", v[1], quantile(v[-1], 0.025, na.rm = TRUE), quantile(v[-1], 0.975, na.rm = TRUE))
out <- lapply(c("Europe", "United States"), function(a) { if (length(unique(x$location_id[x$area == a])) < MIN_HOMES) return(NULL); r <- run(a); say(a, ": regressions and ", NBOOT, " resamples of homes done")
  tru <- r[["0. true exposure (check)"]]
  cal <- do.call(rbind, lapply(r, function(m) data.frame(area = a, assigned_exposure = m$name, homes = m$homes, home_days = m$days,
    expected_estimate_over_beta_per_ugm3 = qi(c(m$full[1], m$bt[, 1])), iqr_of_assigned_ugm3 = round(m$iqr, 2),
    per_iqr_relative_to_true = qi(c(m$full[1] * m$iqr, m$bt[, 1] * m$iqr) / (tru$full[1] * tru$iqr)), information_retained_r2 = round(m$r2, 2), row.names = NULL)))
  mod <- do.call(rbind, lapply(r, function(m) data.frame(area = a, assigned_exposure = m$name, estimate_below_10 = qi(c(m$full[2], m$bt[, 2])), estimate_10_to_20 = qi(c(m$full[3], m$bt[, 3])), estimate_20_or_more = qi(c(m$full[4], m$bt[, 4])),
    apparent_ratio_warm_to_cold = qi(c(m$full[4] / m$full[2], m$bt[, 4] / m$bt[, 2])), row.names = NULL)))
  list(cal = cal, mod = mod) })
cal <- do.call(rbind, lapply(out, `[[`, "cal")); mod <- do.call(rbind, lapply(out, `[[`, "mod"))
cat("\n1. Expected health-effect estimate relative to the true effect (beta), within-home regression adjusted for temperature range and month.\n   Per ug/m3 of the assigned exposure, and per interquartile range relative to the true exposure. Intervals from resampling homes:\n"); print(cal, row.names = FALSE)
write.csv(cal, file.path(odir, "health_simulation_calibration.csv"), row.names = FALSE)
cat("\n2. Apparent modification of the PM2.5 effect by temperature when the true effect is the same on every day (true ratio = 1).\n   Columns give the expected estimate over beta within each temperature range:\n"); print(mod, row.names = FALSE)
write.csv(mod, file.path(odir, "health_simulation_modification.csv"), row.names = FALSE)
cat("\nReading the tables: with outdoor PM2.5 alone the expected estimate per ug/m3 is the average infiltration factor, so it is far below 1 by construction;\nthe per-IQR column and the ratio in table 2 are the comparable quantities. A ratio above 1 in table 2 means a study would report a larger PM2.5 effect\non warm days although none exists. The 'true' exposure rests on sensor-derived factors by temperature range (see the limits in the header).\n")
cat("\nFiles in", odir, "\n"); options(op)
