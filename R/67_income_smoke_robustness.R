# 67_income_smoke_robustness.R
# Checks on the finding (script 65) that PurpleAir homes in higher-income tracts cut indoor PM2.5 more during smoke:
#   1. Selection: how monitored tracts compare with all US tracts (national household-weighted income fifths), monitors per
#      10,000 households, and the main estimate reweighted to the national income distribution.
#   2. Progressively adjusted models of the smoke response on tract income (per doubling), standard errors clustered two
#      ways (by home and by regional smoke event): M1 peak; M2 + duration; M3 + month and year; M4 + county fixed effects;
#      M5 regional-event fixed effects (homes in the same state hit by smoke starting within the same few days);
#      M6 M5 + tract housing age, renters, single-family share and the home's everyday infiltration.
#   3. M5 without California, leaving out each state and the largest event, and with an event bootstrap.
#   4. Timing: the income gradient in each window from 24 h before smoke arrives to 2-4 days after (M5 model), and the
#      mean observed/predicted indoor PM2.5 by income third. A gradient before arrival would point to the prediction model.
#   5. Smoke-period exposure by income third: outdoor, predicted and observed indoor PM2.5 during episodes, and the
#      yearly indoor smoke excess split into frequency x intensity x protection.
#   6. Non-smoke comparison: high-PM episodes in the cold season (mostly heating and inversions).
# "Income third" = thirds of tract median household income among PurpleAir homes; monitor owners are not a random sample.
# Inputs : airexchange/pa2018_episode_responses.csv (62), airexchange/pa_home_tract.csv (65), census/acs_tracts.csv (14),
#          census/ag_indoor_tract.csv (14), purpleair_same_period/pa_home_day_2018on.parquet (62)
# Outputs: data/derived/airexchange/income_smoke_{selection,models,robustness,timing,exposure,placebo}.csv (aggregates)
# Needs DBI and duckdb.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); pdir <- file.path(rdir, "purpleair_same_period"); cdir <- file.path(rdir, "census")
op <- options(width = 230); GAP <- 2; CLEAN <- 20
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
num <- function(v) { v <- suppressWarnings(as.numeric(v)); v[!is.finite(v) | v < 0] <- NA; v }
acs <- read.csv(file.path(cdir, "acs_tracts.csv"), colClasses = c(GEOID = "character"))
acs <- data.frame(GEOID = acs$GEOID, income = num(acs$B19013_001E), households = num(acs$B25003_001E), renters = num(acs$B25003_003E) / num(acs$B25003_001E),
                  single = num(acs$B25024_002E) / num(acs$B25024_001E), year_built = num(acs$B25035_001E)); acs$year_built[acs$year_built < 1900] <- NA
pt <- read.csv(file.path(odir, "pa_home_tract.csv"), colClasses = c(GEOID = "character"))[, c("location_id", "GEOID")]
er <- read.csv(file.path(odir, "pa2018_episode_responses.csv"), stringsAsFactors = FALSE); er$start <- as.Date(er$start)
er <- merge(merge(er, pt, by = "location_id"), acs, by = "GEOID"); er <- er[is.finite(er$income) & is.finite(er$response), ]
er$state <- substr(er$GEOID, 1, 2); er$county <- substr(er$GEOID, 1, 5); er$l2inc <- log2(er$income / 1e5); er$lpeak <- log(er$peak); er$ldur <- log1p(er$hours_35)
er$month <- format(er$start, "%m"); er$year <- format(er$start, "%Y")
w <- er[er$season == "warm", ]; cold <- er[er$season == "cold", ]
q3 <- quantile(unique(w[, c("location_id", "income")])$income, c(1, 2) / 3); third <- function(v) factor(ifelse(v <= q3[1], "1 lowest third", ifelse(v <= q3[2], "2 middle third", "3 highest third")))
w$inc3 <- third(w$income); cold$inc3 <- third(cold$income)
# regional events: same state, smoke arriving within GAP days of the previous home's arrival
w <- w[order(w$state, w$start), ]; w$event <- paste(w$state, cumsum(c(TRUE, diff(as.numeric(w$start)) > GAP | w$state[-1] != w$state[-nrow(w)])))
cat("Warm-season smoke episodes with tract income:", nrow(w), "in", length(unique(w$location_id)), "homes,", length(unique(w$event)), "regional events,", length(unique(w$state)), "states\n")
cat("Episodes in events with homes from more than one income third:", sum(ave(as.integer(w$inc3), w$event, FUN = function(v) length(unique(v))) > 1), "\n")

# ---- 1. selection --------------------------------------------------------------------------------------------------------
us <- acs[is.finite(acs$income) & is.finite(acs$households), ]; o <- order(us$income); cw <- cumsum(us$households[o]) / sum(us$households)
cuts <- sapply(1:4 / 5, function(p) us$income[o][which(cw >= p)[1]]); fifth <- function(v) cut(v, c(-Inf, cuts, Inf), labels = paste("national fifth", 1:5))
us$f5 <- fifth(us$income); pah <- unique(er[, c("location_id", "GEOID", "income")]); pah$f5 <- fifth(pah$income)
agt <- file.path(cdir, "ag_indoor_tract.csv"); ag <- if (file.exists(agt)) read.csv(agt, colClasses = c(GEOID = "character")) else NULL; if (!is.null(ag)) ag$f5 <- fifth(num(ag$median_income))
t1 <- data.frame(income_fifth = levels(us$f5), tract_income_range = c(paste("under", round(cuts[1] / 1e3), "k"), paste(round(cuts[1:3] / 1e3), "-", round(cuts[2:4] / 1e3), "k"), paste("over", round(cuts[4] / 1e3), "k")),
  pct_us_households = round(100 * tapply(us$households, us$f5, sum) / sum(us$households), 1), pct_purpleair_homes_with_smoke_episodes = round(100 * as.vector(table(pah$f5)) / nrow(pah), 1),
  pct_airgradient_homes = if (is.null(ag)) NA else round(100 * as.vector(table(ag$f5)) / sum(!is.na(ag$f5)), 1),
  purpleair_homes_per_100k_households = round(1e5 * as.vector(table(pah$f5)) / tapply(us$households, us$f5, sum), 2))
cat("\n1. Monitored homes against US households by national tract-income fifth (household-weighted):\n"); print(t1, row.names = FALSE)
wt <- (t1$pct_us_households / t1$pct_purpleair_homes_with_smoke_episodes)[match(fifth(w$income), t1$income_fifth)]

# ---- model fitting with one level of fixed effects and two-way clustering --------------------------------------------------
fit <- function(d, y, xs, fe = NULL, wts = NULL) { d <- d[complete.cases(d[, c(y, xs)]), ]; if (nrow(d) < 100) return(NULL)
  X <- as.matrix(d[, xs, drop = FALSE]); Y <- d[[y]]; W <- if (is.null(wts)) rep(1, nrow(d)) else wts[as.integer(rownames(d))]
  if (!is.null(fe)) { gr <- d[[fe]]; keep <- ave(seq_along(gr), gr, FUN = length) > 1; d <- d[keep, ]; X <- X[keep, , drop = FALSE]; Y <- Y[keep]; W <- W[keep]; gr <- gr[keep]
    dm <- function(v) v - ave(v * W, gr, FUN = sum) / ave(W, gr, FUN = sum); X <- apply(X, 2, dm); Y <- dm(Y) } else { X <- cbind(int = 1, X) }
  X <- X[, apply(X, 2, function(v) sd(v) > 0 | all(v == 1)), drop = FALSE]; Xw <- X * W
  XtXi <- tryCatch(solve(crossprod(X, Xw)), error = function(e) NULL); if (is.null(XtXi)) return(NULL); b <- as.vector(XtXi %*% crossprod(Xw, Y)); names(b) <- colnames(X); u <- as.vector(Y - X %*% b)
  meat <- function(cl) { S <- rowsum(Xw * u, cl); G <- nrow(S); crossprod(S) * G / (G - 1) }
  V <- XtXi %*% (meat(d$location_id) + meat(d$event) - meat(paste(d$location_id, d$event))) %*% XtXi; se <- sqrt(pmax(diag(V), 0)); names(se) <- colnames(X)
  list(b = b, se = se, n = nrow(d), homes = length(unique(d$location_id)), events = length(unique(d$event))) }
show <- function(f, label, term = "l2inc") { if (is.null(f) || !term %in% names(f$b)) return(NULL); b <- f$b[term]; s <- f$se[term]
  data.frame(model = label, episodes = f$n, homes = f$homes, regional_events = f$events, pct_change_per_doubling_of_income = sprintf("%.1f%% (%.1f%% to %.1f%%)", 100 * (exp(b) - 1), 100 * (exp(b - 1.96 * s) - 1), 100 * (exp(b + 1.96 * s) - 1)),
             p = signif(2 * pnorm(-abs(b / s)), 2)) }
dummies <- function(v, p) { m <- model.matrix(~ factor(v) - 1)[, -1, drop = FALSE]; colnames(m) <- paste0(p, seq_len(ncol(m))); m }
w <- cbind(w, dummies(w$month, "m"), dummies(w$year, "y")); MY <- grep("^[my][0-9]+$", names(w), value = TRUE); w$lfinf <- log(pmin(pmax(w$finf_clean, 0.01), 1.5)); rownames(w) <- NULL
H <- c("year_built", "renters", "single", "lfinf")
t2 <- rbind(show(fit(w, "response", c("l2inc", "lpeak")), "M1 peak"), show(fit(w, "response", c("l2inc", "lpeak", "ldur")), "M2 + duration"),
  show(fit(w, "response", c("l2inc", "lpeak", "ldur", MY)), "M3 + month and year"), show(fit(w, "response", c("l2inc", "lpeak", "ldur", MY), fe = "county"), "M4 + county fixed effects"),
  show(fit(w, "response", c("l2inc", "lpeak", "ldur"), fe = "event"), "M5 regional smoke-event fixed effects"), show(fit(w, "response", c("l2inc", "lpeak", "ldur", H), fe = "event"), "M6 M5 + housing and everyday infiltration"),
  show(fit(w, "response", c("l2inc", "lpeak"), wts = wt), "M1 reweighted to national income fifths"), show(fit(w, "response", c("l2inc", "lpeak", "ldur"), fe = "event", wts = wt), "M5 reweighted to national income fifths"))
cat("\n2. Smoke response (indoor PM2.5 relative to the home's usual behaviour) per doubling of tract income; negative = more protection in higher-income tracts.\n   Standard errors clustered by home and by regional smoke event:\n"); print(t2, row.names = FALSE)
write.csv(t1, file.path(odir, "income_smoke_selection.csv"), row.names = FALSE); write.csv(t2, file.path(odir, "income_smoke_models.csv"), row.names = FALSE)

# ---- 3. robustness of M5 -------------------------------------------------------------------------------------------------
m5 <- function(d) fit(d, "response", c("l2inc", "lpeak", "ldur"), fe = "event"); big <- names(sort(table(w$event), decreasing = TRUE))[1]
st <- names(which(table(w$state) >= 50)); los <- sapply(st, function(s) { f <- m5(w[w$state != s, ]); if (is.null(f)) NA else 100 * (exp(f$b["l2inc"]) - 1) })
set.seed(1); evs <- unique(w$event); bt <- replicate(300, { e <- sample(evs, replace = TRUE); d <- do.call(rbind, lapply(seq_along(e), function(i) { z <- w[w$event == e[i], ]; z$event <- paste0(z$event, "_", i); z })); f <- m5(d); if (is.null(f)) NA else f$b["l2inc"] })
t3 <- rbind(show(m5(w[w$state != "06", ]), "M5 without California"), show(m5(w[w$event != big, ]), sprintf("M5 without the largest event (%d episodes)", sum(w$event == big))))
t3 <- rbind(t3, data.frame(model = c(sprintf("M5 leaving out each state with 50 or more episodes (%d states): range", length(st)), "M5 with regional events resampled (300 bootstrap draws)"),
  episodes = nrow(w), homes = length(unique(w$location_id)), regional_events = length(evs),
  pct_change_per_doubling_of_income = c(sprintf("%.1f%% to %.1f%%", min(los, na.rm = TRUE), max(los, na.rm = TRUE)), sprintf("%.1f%% (%.1f%% to %.1f%%)", 100 * (exp(median(bt, na.rm = TRUE)) - 1), 100 * (exp(quantile(bt, 0.025, na.rm = TRUE)) - 1), 100 * (exp(quantile(bt, 0.975, na.rm = TRUE)) - 1))), p = NA))
cat("\n3. Robustness of M5:\n"); print(t3, row.names = FALSE); write.csv(t3, file.path(odir, "income_smoke_robustness.csv"), row.names = FALSE)

# ---- 4. timing -----------------------------------------------------------------------------------------------------------
WN <- c(lr_pre = "24 h before arrival", lr_0_5 = "hours 0-5", lr_6_12 = "hours 6-12", lr_13_24 = "hours 13-24", lr_25_48 = "hours 25-48", lr_49_96 = "days 2-4 after (outdoor back under 20)")
w$clear <- is.finite(w$out_49_96) & w$out_49_96 < CLEAN
t4 <- do.call(rbind, lapply(names(WN), function(v) { d <- if (v == "lr_49_96") w[w$clear, ] else w; d$yv <- if (v == "lr_pre") d[[v]] else d[[v]] - d$lr_pre
  f <- fit(d, "yv", c("l2inc", "lpeak", "ldur"), fe = "event"); s <- show(f, WN[[v]]); mm <- tapply(d[[v]], d$inc3, function(x) 100 * (exp(mean(x, na.rm = TRUE)) - 1))
  if (is.null(s)) return(NULL); data.frame(window = WN[[v]], episodes = s$episodes, observed_vs_predicted_lowest = sprintf("%.0f%%", mm[1]), middle = sprintf("%.0f%%", mm[2]), highest = sprintf("%.0f%%", mm[3]),
                                           income_gradient_within_events_per_doubling = s$pct_change_per_doubling_of_income, p = s$p) }))
cat("\n4. Timing: observed vs predicted indoor PM2.5 by income third (raw means), and the income gradient within regional events (change from the 24 h before arrival,\n   except the first row, which is the level before arrival and should be near zero):\n"); print(t4, row.names = FALSE)
write.csv(t4, file.path(odir, "income_smoke_timing.csv"), row.names = FALSE)

# ---- 5. smoke-period exposure and decomposition --------------------------------------------------------------------------
yrs <- g("SELECT location_id, (max(CAST(date AS DATE)) - min(CAST(date AS DATE)) + 1) / 365.25 AS years, avg(out_pm) AS out_mean FROM read_parquet('%s') WHERE out_pm BETWEEN -5 AND 1000 GROUP BY location_id", file.path(pdir, "pa_home_day_2018on.parquet"))
w$one <- 1; w$pred_ex <- 48 * pmax(w$pred_0_48 - w$base_in, 0); w$obs_ex <- 48 * pmax(w$obs_0_48 - w$base_in, 0); hh <- aggregate(cbind(n = one, pred_ex, obs_ex) ~ location_id, w, sum)
hh <- merge(hh, yrs, by = "location_id"); hh <- hh[hh$years >= 0.5, ]
allh <- merge(unique(pt[, c("location_id", "GEOID")]), acs[, c("GEOID", "income")], by = "GEOID"); allh <- merge(allh, yrs, by = "location_id"); allh <- allh[allh$years >= 0.5 & is.finite(allh$income), ]; allh$inc3 <- third(allh$income)
allh <- merge(allh, hh[, c("location_id", "n", "pred_ex", "obs_ex")], by = "location_id", all.x = TRUE); for (v in c("n", "pred_ex", "obs_ex")) allh[[v]][is.na(allh[[v]])] <- 0
t5 <- do.call(rbind, lapply(levels(w$inc3), function(l) { z <- w[w$inc3 == l, ]; a <- allh[allh$inc3 == l, ]
  data.frame(income_third = l, homes = nrow(a), annual_outdoor_pm25 = round(mean(a$out_mean), 2), smoke_episodes_per_home_year = round(sum(a$n) / sum(a$years), 3),
             smoke_period_outdoor = round(mean(z$out_0_48), 1), smoke_period_indoor_predicted = round(mean(z$pred_0_48), 1), smoke_period_indoor_observed = round(mean(z$obs_0_48), 1),
             yearly_indoor_smoke_excess_predicted_ug_h = round(sum(a$pred_ex) / sum(a$years)), yearly_indoor_smoke_excess_observed_ug_h = round(sum(a$obs_ex) / sum(a$years))) }))
t5$observed_over_predicted_excess <- round(t5$yearly_indoor_smoke_excess_observed_ug_h / t5$yearly_indoor_smoke_excess_predicted_ug_h, 2)
r <- t5[1, ]; h <- t5[3, ]; fr <- r$smoke_episodes_per_home_year / h$smoke_episodes_per_home_year; tot <- r$yearly_indoor_smoke_excess_observed_ug_h / h$yearly_indoor_smoke_excess_observed_ug_h
inten <- (r$yearly_indoor_smoke_excess_predicted_ug_h / r$smoke_episodes_per_home_year) / (h$yearly_indoor_smoke_excess_predicted_ug_h / h$smoke_episodes_per_home_year); prot <- r$observed_over_predicted_excess / h$observed_over_predicted_excess
dec <- data.frame(component = c("total (yearly observed indoor smoke excess)", "frequency of smoke episodes", "predicted indoor excess per episode (outdoor smoke x everyday infiltration)", "protection during smoke (observed / predicted)"),
                  ratio_lowest_to_highest_third = round(c(tot, fr, inten, prot), 2), pct_of_log_gap = if (abs(log(tot)) < 0.05) NA else c(100, round(100 * log(c(fr, inten, prot)) / log(tot))))   # shares are meaningless when there is hardly any gap
cat("\n5. Smoke-period exposure by income third (PurpleAir homes; ug/m3, and ug/m3 x hours per year above the pre-episode indoor level):\n"); print(t5, row.names = FALSE)
cat("\n   Lowest-to-highest ratio of yearly indoor smoke excess, split into its parts (the three parts multiply to the total):\n"); print(dec, row.names = FALSE)
write.csv(t5, file.path(odir, "income_smoke_exposure.csv"), row.names = FALSE); write.csv(dec, file.path(odir, "income_smoke_decomposition.csv"), row.names = FALSE)

# ---- 6. non-smoke comparison ---------------------------------------------------------------------------------------------
cold <- cold[order(cold$state, cold$start), ]; if (nrow(cold)) cold$event <- paste(cold$state, cumsum(c(TRUE, diff(as.numeric(cold$start)) > GAP | cold$state[-1] != cold$state[-nrow(cold)])))
t6 <- rbind(data.frame(episodes = "warm season (smoke)", n = nrow(w), mean_response = sprintf("%.0f%%", 100 * (exp(mean(w$response)) - 1)), by_income_third = paste(sprintf("%.0f%%", 100 * (exp(tapply(w$response, w$inc3, mean)) - 1)), collapse = " / ")),
            if (nrow(cold) >= 30) data.frame(episodes = "cold season (mostly heating and inversions)", n = nrow(cold), mean_response = sprintf("%.0f%%", 100 * (exp(mean(cold$response)) - 1)), by_income_third = paste(sprintf("%.0f%%", 100 * (exp(tapply(cold$response, cold$inc3, mean)) - 1)), collapse = " / ")) else NULL)
fc <- if (nrow(cold) >= 100) show(fit(cold, "response", c("l2inc", "lpeak")), "cold-season episodes, M1") else NULL
cat("\n6. Non-smoke comparison (response = indoor relative to usual behaviour, hours 6-48; lowest / middle / highest income third):\n"); print(t6, row.names = FALSE); if (!is.null(fc)) print(fc, row.names = FALSE)
write.csv(t6, file.path(odir, "income_smoke_placebo.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
