# 69_income_scale_checks.R
# Follow-up to scripts 67-68 on the geographic scale of the income gradient in smoke protection and on the uncertainty of
# the indoor smoke burden ratio.
#   A. Why does the gradient grow when housing is added (M6) but vanish within counties? M5 plus each housing variable
#      in turn (tract median year built, share renters, share single-family, the home's everyday infiltration), with the
#      correlation of each with tract income among these homes.
#   B. Relative rather than absolute income: the tract's income percentile among all tracts in its county and in its state
#      (ACS, all US tracts), in place of income, with and without regional-event fixed effects.
#   C. Indoor smoke burden ratio and its parts with intervals from resampling whole states (block bootstrap), which allows
#      for homes and smoke events in the same state being related.
# Inputs, outputs and requirements as script 68. Outputs: data/derived/airexchange/scale_{housing,relative_income,burden_state_bootstrap}.csv

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); pdir <- file.path(rdir, "purpleair_same_period"); cdir <- file.path(rdir, "census")
op <- options(width = 230); GAP <- 2; SMOKE <- 35; CAP <- 1000; MIN_WARM_DAYS <- 60; NBOOT <- 300; WARM_DAYS <- 153
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
num <- function(v) { v <- suppressWarnings(as.numeric(v)); v[!is.finite(v) | v < 0] <- NA; v }
acs <- read.csv(file.path(cdir, "acs_tracts.csv"), colClasses = c(GEOID = "character")); acs <- data.frame(GEOID = acs$GEOID, income = num(acs$B19013_001E), renters = num(acs$B25003_003E) / num(acs$B25003_001E), single = num(acs$B25024_002E) / num(acs$B25024_001E), year_built = num(acs$B25035_001E)); acs$year_built[acs$year_built < 1900] <- NA
acs$county <- substr(acs$GEOID, 1, 5); acs$st <- substr(acs$GEOID, 1, 2); pr <- function(v, gr) ave(v, gr, FUN = function(x) rank(x, na.last = "keep") / sum(!is.na(x)))
acs$pct_county <- pr(acs$income, acs$county); acs$pct_state <- pr(acs$income, acs$st); acs$st <- NULL; acs$county <- NULL
pt <- read.csv(file.path(odir, "pa_home_tract.csv"), colClasses = c(GEOID = "character"))[, c("location_id", "GEOID")]; pt <- merge(pt, acs, by = "GEOID"); pt <- pt[is.finite(pt$income), ]
pt$state <- substr(pt$GEOID, 1, 2); pt$county <- substr(pt$GEOID, 1, 5)
er <- read.csv(file.path(odir, "pa2018_episode_responses.csv"), stringsAsFactors = FALSE); er$start <- as.Date(er$start); er <- merge(er, pt, by = "location_id"); er <- er[is.finite(er$response), ]
er$l2inc <- log2(er$income / 1e5); er$lpeak <- log(er$peak); er$ldur <- log1p(er$hours_35)
w <- er[er$season == "warm", ]; q3 <- quantile(unique(w[, c("location_id", "income")])$income, c(1, 2) / 3)
third <- function(v, q = q3) factor(ifelse(v <= q[1], "1 lowest third", ifelse(v <= q[2], "2 middle third", "3 highest third")), levels = c("1 lowest third", "2 middle third", "3 highest third"))
evid <- function(d) { d <- d[order(d$state, d$start), ]; d$event <- paste(d$season, d$state, cumsum(c(TRUE, diff(as.numeric(d$start)) > GAP | d$state[-1] != d$state[-nrow(d)]))); d }
er <- do.call(rbind, lapply(split(er, er$season), evid)); w <- er[er$season == "warm", ]; w$inc3 <- third(w$income)

# ---- model fitting: up to two levels of fixed effects (alternating projections), clustered by home and event -------------
fit <- function(d, y, xs, fe = character(0)) { d <- d[complete.cases(d[, c(y, xs, fe)]), ]; if (nrow(d) < 100) return(NULL)
  for (f in fe) { k <- ave(seq_len(nrow(d)), d[[f]], FUN = length) > 1; d <- d[k, ] }
  X <- as.matrix(d[, xs, drop = FALSE]); Y <- d[[y]]
  if (length(fe)) { M <- cbind(Y, X); for (it in 1:200) { M0 <- M; for (f in fe) M <- M - apply(M, 2, function(v) ave(v, d[[f]])); if (max(abs(M - M0)) < 1e-9) break }; Y <- M[, 1]; X <- M[, -1, drop = FALSE] } else X <- cbind(int = 1, X)
  colnames(X) <- if (length(fe)) xs else c("int", xs); keep <- apply(X, 2, function(v) sd(v) > 1e-12 | all(v == 1)); X <- X[, keep, drop = FALSE]
  XtXi <- tryCatch(solve(crossprod(X)), error = function(e) NULL); if (is.null(XtXi)) return(NULL); b <- as.vector(XtXi %*% crossprod(X, Y)); names(b) <- colnames(X); u <- as.vector(Y - X %*% b)
  meat <- function(cl) { S <- rowsum(X * u, cl); G <- nrow(S); crossprod(S) * G / (G - 1) }
  V <- XtXi %*% (meat(d$location_id) + meat(d$event) - meat(paste(d$location_id, d$event))) %*% XtXi; dimnames(V) <- list(names(b), names(b))
  list(b = b, V = V, n = nrow(d), homes = length(unique(d$location_id)), events = length(unique(d$event)), counties = length(unique(d$county))) }
pc <- function(b, s) sprintf("%.1f%% (%.1f%% to %.1f%%)", 100 * (exp(b) - 1), 100 * (exp(b - 1.96 * s) - 1), 100 * (exp(b + 1.96 * s) - 1))
row <- function(f, label, term = "l2inc") { if (is.null(f) || !term %in% names(f$b)) return(NULL); s <- sqrt(f$V[term, term])
  data.frame(model = label, episodes = f$n, homes = f$homes, regional_events = f$events, counties = f$counties, pct_change_per_doubling_of_income = pc(f$b[term], s), p = signif(2 * pnorm(-abs(f$b[term] / s)), 2)) }


# ---- A. housing variables one at a time -----------------------------------------------------------------------------------
w$lfinf <- log(pmin(pmax(w$finf_clean, 0.01), 1.5)); X0 <- c("l2inc", "lpeak", "ldur")
HV <- c(year_built = "tract median year built", renters = "share renters", single = "share single-family", lfinf = "home's everyday infiltration (log)")
wa <- w[complete.cases(w[, names(HV)]), ]
rr <- function(xs, label, v = NULL) { r <- row(fit(wa, "response", xs, "event"), label); if (is.null(r)) return(NULL)
  r$spearman_of_this_variable_with_income <- if (is.null(v)) NA else round(cor(wa[[v]], wa$income, method = "spearman", use = "complete.obs"), 2); r }
tA <- rbind(rr(X0, "M5 on homes with all housing variables"), do.call(rbind, lapply(names(HV), function(v) rr(c(X0, v), paste("M5 +", HV[[v]]), v))), rr(c(X0, names(HV)), "M5 + all four (M6)"))
cat("A. Income gradient within regional events with each housing variable added (same homes throughout):\n"); print(tA, row.names = FALSE)
write.csv(tA, file.path(odir, "scale_housing.csv"), row.names = FALSE)

# ---- B. relative income ---------------------------------------------------------------------------------------------------
w$pc_county <- w$pct_county * 10; w$pc_state <- w$pct_state * 10        # per 10 percentile points
rowp <- function(f, label, term) { r <- row(f, label, term); if (!is.null(r)) names(r)[names(r) == "pct_change_per_doubling_of_income"] <- "pct_change_per_10_percentile_points"; r }
tB <- rbind(rowp(fit(w, "response", c("pc_county", "lpeak", "ldur")), "percentile within county, no fixed effects", "pc_county"),
            rowp(fit(w, "response", c("pc_county", "lpeak", "ldur"), "event"), "percentile within county, regional-event fixed effects", "pc_county"),
            rowp(fit(w, "response", c("pc_state", "lpeak", "ldur")), "percentile within state, no fixed effects", "pc_state"),
            rowp(fit(w, "response", c("pc_state", "lpeak", "ldur"), "event"), "percentile within state, regional-event fixed effects", "pc_state"))
cat("\nB. Relative income (tract income percentile among all tracts in its county or state) and the smoke response:\n"); print(tB, row.names = FALSE)
write.csv(tB, file.path(odir, "scale_relative_income.csv"), row.names = FALSE)

# ---- C. state block bootstrap of the burden ratio -------------------------------------------------------------------------
pa <- g("SELECT location_id, CAST(date AS DATE) AS date, out_pm FROM read_parquet('%s') WHERE in_pm BETWEEN -5 AND %d AND out_pm BETWEEN -5 AND %d AND month(CAST(date AS DATE)) BETWEEN 5 AND 9",
        file.path(pdir, "pa_home_day_2018on.parquet"), CAP, CAP); pa <- merge(pa, pt[, c("location_id", "income", "state")], by = "location_id")
w$pred_ex <- pmax(w$pred_0_48 - w$base_in, 0); w$obs_ex <- pmax(w$obs_0_48 - w$base_in, 0)
pa$one <- 1; pa$sm <- as.numeric(pa$out_pm >= SMOKE); h0 <- aggregate(cbind(days = one, smoke = sm) ~ location_id + income + state, pa, sum); h0 <- h0[h0$days >= MIN_WARM_DAYS, ]
decomp <- function(h, e) { r <- sapply(c("1 lowest third", "3 highest third"), function(l) { hh <- h[as.character(third(h$income)) == l, ]; ee <- e[as.character(third(e$income)) == l, ]
  fr <- WARM_DAYS * sum(hh$smoke) / sum(hh$days); it <- mean(ee$pred_ex); pr <- sum(ee$obs_ex) / sum(ee$pred_ex); c(fr * it * pr, fr, it, pr) }); r[, 1] / r[, 2] }
d0 <- decomp(h0, w); sts <- unique(h0$state); set.seed(1)
bt <- t(replicate(NBOOT, { s <- sample(sts, replace = TRUE); hb <- do.call(rbind, lapply(s, function(x) h0[h0$state == x, ])); eb <- do.call(rbind, lapply(s, function(x) w[w$state == x, ])); tryCatch(decomp(hb, eb), error = function(e) rep(NA, 4)) }))
tC <- data.frame(component = c("indoor smoke burden per warm season (total)", "smoke days per warm season", "predicted indoor excess per smoke day", "protection during smoke (observed / predicted)"),
  ratio_lowest_to_highest_third = round(d0, 2), interval_resampling_states = sprintf("%.2f to %.2f", apply(bt, 2, quantile, 0.025, na.rm = TRUE), apply(bt, 2, quantile, 0.975, na.rm = TRUE)), states = length(sts))
cat("\nC. Burden ratio with 95% intervals from resampling whole states:\n"); print(tC, row.names = FALSE)
write.csv(tC, file.path(odir, "scale_burden_state_bootstrap.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
