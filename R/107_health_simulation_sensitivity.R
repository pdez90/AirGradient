# 107_health_simulation_sensitivity.R
# Review questions on the health-effect simulation (script 106):
#   A. The "true" exposure there is the home's own factor BY TEMPERATURE RANGE x outdoor PM2.5, which favours the temperature-specific
#      regional factor by construction. Does the apparent warm-to-cold ratio survive other definitions of the true exposure?
#        T1 home's factor by temperature range, EPA-corrected (script 106)
#        T2 home's factor by season (cold Nov-Mar, warm May-Sep)
#        T3 home's factor by season and temperature range together
#        T4 home's factor by temperature range from particle counts (script 89; common sample)
#        T5 home's factor by temperature range from raw mass, homes under the sensor floor on fewer than 25% of days (script 89)
#        T6 home's factor by temperature range from censored (Tobit) regression (script 89)
#   B. People are not always at home. If a share h of time is spent in the home and the rest outdoors, the true exposure is
#        (h x F + 1 - h) x outdoor PM2.5.   h = 1, 0.9, 0.8, 0.7 (illustrative; time elsewhere indoors is not represented).
#      The methods that assign a factor are given the same h, so only the error in F differs between them.
# For every scenario the script reports the expected estimate on days at 20 C or more divided by that on days below 10 C when the true
# effect per ug/m3 of exposure is the same on every day (truth = 1), for: outdoor PM2.5 alone, building model, regional constant,
# regional factor by season, regional factor by temperature range. Within-home regression adjusted for temperature range and month;
# intervals from resampling homes. Regional factors are always the EPA-corrected ones from other homes, as a study would have them.
# No health data are used. Inputs: as script 106, plus airexchange/temperature_per_home_slopes.csv (script 89).
# Outputs: data/derived/airexchange/health_simulation_sensitivity.csv. Base R only. About 5 minutes.

root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
op <- options(width = 230); MIN_FIT <- 10; MIN_HOMES <- 10; P <- 0.84; K <- 0.21; NFOLD <- 5; NBOOT <- 500; set.seed(107)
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
f_rng <- fit("broad"); f_sea <- fit("sea"); f_all <- fit("one"); x$sr <- paste(x$sea, x$broad); f_sr <- fit("sr")
x$F_const <- cl(lk(reg(f_all, "one"), "one")); x$F_season <- cl(lk(reg(f_sea, "sea"), "sea")); x$F_temp <- cl(lk(reg(f_rng, "broad"), "broad"))
x <- x[is.finite(x$F_const) & is.finite(x$F_season) & is.finite(x$F_temp), ]
own <- function(f, by) cl(f$b[match(paste(x$location_id, x[[by]]), paste(f$location_id, f[[by]]))])
ps <- read.csv(file.path(odir, "temperature_per_home_slopes.csv"), stringsAsFactors = FALSE)
ext <- function(pattern) { p <- ps[grepl(pattern, ps$estimator, fixed = TRUE), ]; if (!nrow(p)) return(rep(NA_real_, nrow(x))); cl(p$b[match(paste(x$location_id, x$broad), paste(p$location_id, p$range))]) }
TRUTH <- list("T1 home's factor by temperature range (EPA-corrected)" = own(f_rng, "broad"), "T2 home's factor by season" = own(f_sea, "sea"), "T3 home's factor by season and temperature range" = own(f_sr, "sr"),
              "T4 by temperature range, particle counts" = ext("PM0.3 counts"), "T5 by temperature range, raw mass, homes rarely at the floor" = ext("fewer than 25%"), "T6 by temperature range, censored (Tobit)" = ext("censored (Tobit)"))
METH <- c("1. outdoor PM2.5 alone", "2. building model", "5. regional constant", "3. regional factor by season", "4. regional factor by temperature range")

cov_mat <- function(d) cbind(r2 = d$broad == "10-20", r3 = d$broad == "20 or more", sapply(sort(unique(x$mo))[-1], function(mm) d$mo == mm)) * 1
centre <- function(m, id) m - rowsum(m, id)[as.character(id), , drop = FALSE] / as.vector(table(id)[as.character(id)])
ginv <- function(A) { s <- svd(A); pos <- s$d > max(s$d) * 1e-10; s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos]) }
solve_safe <- function(A, b) { ok <- diag(A) > 1e-10; out <- rep(NA_real_, length(b)); if (any(ok)) out[ok] <- tryCatch(qr.solve(A[ok, ok, drop = FALSE], b[ok]), error = function(e) ginv(A[ok, ok, drop = FALSE]) %*% b[ok]); out }
qi <- function(v) sprintf("%.2f (%.2f to %.2f)", v[1], quantile(v[-1], 0.025, na.rm = TRUE), quantile(v[-1], 0.975, na.rm = TRUE))
scenario <- function(tname, h) { Ft <- TRUTH[[tname]]; do.call(rbind, lapply(c("Europe", "United States"), function(a) { k <- x$area == a & is.finite(Ft); d <- x[k, ]; ft <- Ft[k]
    cold_h <- unique(d$location_id[d$broad == "below 10"]); warm_h <- unique(d$location_id[d$broad == "20 or more"]); keep <- d$location_id %in% intersect(cold_h, warm_h); d <- d[keep, ]; ft <- ft[keep]   # homes with a true factor in both ranges
    if (length(unique(d$location_id)) < MIN_HOMES) return(NULL)
    id <- d$location_id; hid <- sort(unique(id)); g <- factor(id, hid); idx <- split(seq_len(nrow(d)), g); C <- cov_mat(d); eff <- function(f) (h * f + 1 - h) * d$out; yc <- centre(cbind(eff(ft)), id)[, 1]
    E <- list(d$out, eff(d$F_model), eff(d$F_const), eff(d$F_season), eff(d$F_temp)); cold <- (d$broad == "below 10") * 1; mild <- (d$broad == "10-20") * 1; warm <- (d$broad == "20 or more") * 1
    pick <- replicate(NBOOT, as.vector(table(factor(sample(hid, replace = TRUE), hid))), simplify = FALSE)
    do.call(rbind, lapply(seq_along(E), function(j) { e <- E[[j]]; X <- centre(cbind(e * cold, e * mild, e * warm, C), id)
      A <- lapply(idx, function(i) crossprod(X[i, , drop = FALSE])); b <- lapply(idx, function(i) crossprod(X[i, , drop = FALSE], yc[i]))
      est <- function(w) { cf <- solve_safe(Reduce(`+`, Map(`*`, A, w)), Reduce(`+`, Map(`*`, b, w))); c(cf[1], cf[3], cf[3] / cf[1]) }
      full <- est(rep(1, length(hid))); bt <- t(sapply(pick, est))
      data.frame(true_exposure = tname, share_of_time_at_home = h, area = a, homes = length(hid), home_days = nrow(d), true_factor_below_10 = round(median(ft[d$broad == "below 10"]), 2), true_factor_20_or_more = round(median(ft[d$broad == "20 or more"]), 2),
                 assigned_exposure = METH[j], estimate_below_10 = qi(c(full[1], bt[, 1])), estimate_20_or_more = qi(c(full[2], bt[, 2])), apparent_ratio_warm_to_cold = qi(c(full[3], bt[, 3])), ratio = round(full[3], 2), row.names = NULL) })) })) }

resA <- do.call(rbind, lapply(names(TRUTH), function(tn) { r <- scenario(tn, 1); say(tn, " done"); r }))
cat("\nA. Apparent warm-to-cold ratio of the health-effect estimate under six definitions of the true exposure (all time at home; truth = 1):\n"); print(resA[, 1:11], row.names = FALSE)
wide <- reshape(resA[, c("true_exposure", "area", "homes", "assigned_exposure", "ratio")], idvar = c("true_exposure", "area", "homes"), timevar = "assigned_exposure", direction = "wide"); names(wide) <- sub("^ratio\\.", "", names(wide))
cat("\n   The same, ratios only:\n"); print(wide[order(wide$area, wide$true_exposure), ], row.names = FALSE)
resB <- do.call(rbind, lapply(c(0.9, 0.8, 0.7), function(h) { r <- scenario(names(TRUTH)[1], h); say("share of time at home ", h, " done"); r })); resB <- rbind(resA[resA$true_exposure == names(TRUTH)[1], ], resB)
cat("\nB. The same ratio when a share of time is spent outdoors (true exposure T1). Effective factor = h x F + 1 - h:\n"); print(resB[order(resB$area, -resB$share_of_time_at_home), c(2:5, 8:11)], row.names = FALSE)
write.csv(rbind(resA, resB[resB$share_of_time_at_home < 1, ]), file.path(odir, "health_simulation_sensitivity.csv"), row.names = FALSE)
cat("\nReading: ratios near 1 mean the method would not create an apparent difference in the PM2.5 effect between warm and cold days. With outdoor PM2.5 alone the\nratio is close to the ratio of the true effective factors in the two ranges, which is arithmetic; the question is how large that ratio is in real homes,\nwhether it holds under other definitions of the true exposure, and which assignment methods remove it. US values depend on the sensor floor.\n")
cat("\nFiles in", odir, "\n"); options(op)
