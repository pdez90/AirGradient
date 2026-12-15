# 68_indoor_smoke_burden.R
# Robustness of the finding (script 67) that monitored homes in lower-income tracts receive about three times the yearly
# indoor smoke burden, and three further model checks on the protection gradient.
#   A. Models: (1) regional-event and county fixed effects together; (2) smoke vs cold-season (non-smoke) episodes in one
#      model, with a test of the difference in the income gradient; (3) the income gradient in indoor PM2.5 relative to
#      prediction before arrival and during smoke, and its change. Standard errors clustered by home and regional event.
#   B. Indoor smoke burden per warm season, built from days rather than from usable episodes, so every home counts,
#      including homes with no smoke:  burden = smoke days per warm season (outdoor daily PM2.5 of 35 or more)
#      x predicted indoor excess per smoke day (outdoor smoke x everyday infiltration, from episodes)
#      x protection (observed / predicted indoor excess during episodes). Ratio of the lowest to the highest income third
#      and its parts, with intervals from resampling homes; monitoring completeness by income third.
#   C. The same ratio within states (income thirds defined within each state), without California, without 2020, for
#      2021-2025, with a 55 ug/m3 threshold, with smoke days confirmed by an HMS plume (2022-2025), and without the largest
#      regional event.
# Inputs : as script 67, plus purpleair_same_period/pa_hms.parquet (29)
# Outputs: data/derived/airexchange/burden_{models,completeness,decomposition,sensitivity}.csv (aggregates)
# Needs DBI and duckdb. Optional: PA_KEEP_HOMES=<csv with location_id> PA_TAG=<suffix> restricts to those homes (script 85).

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); pdir <- file.path(rdir, "purpleair_same_period"); cdir <- file.path(rdir, "census")
op <- options(width = 230); GAP <- 2; SMOKE <- 35; CAP <- 1000; MIN_WARM_DAYS <- 60; NBOOT <- 300; WARM_DAYS <- 153
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
num <- function(v) { v <- suppressWarnings(as.numeric(v)); v[!is.finite(v) | v < 0] <- NA; v }
acs <- read.csv(file.path(cdir, "acs_tracts.csv"), colClasses = c(GEOID = "character")); acs <- data.frame(GEOID = acs$GEOID, income = num(acs$B19013_001E))
pt <- read.csv(file.path(odir, "pa_home_tract.csv"), colClasses = c(GEOID = "character"))[, c("location_id", "GEOID")]; pt <- merge(pt, acs, by = "GEOID"); pt <- pt[is.finite(pt$income), ]
keep <- Sys.getenv("PA_KEEP_HOMES"); TAG <- Sys.getenv("PA_TAG")   # optional: restrict to listed homes (script 85) and tag the output files
if (nzchar(keep)) { pt <- pt[pt$location_id %in% read.csv(keep)$location_id, ]; cat("Restricted to", nrow(pt), "homes listed in", keep, "\n") }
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

# ---- A. models ------------------------------------------------------------------------------------------------------------
X0 <- c("l2inc", "lpeak", "ldur")
a1 <- rbind(row(fit(w, "response", X0, "event"), "M5 regional-event fixed effects (as script 67)"), row(fit(w, "response", X0, c("event", "county")), "M5 + county fixed effects"))
nv <- function(f) sum(tapply(w$income, w[[f]], function(v) length(unique(v)) > 1 & (max(v) / min(v) >= 1.5)))
cat("Events with at least a 1.5-fold income range among their homes:", nv("event"), "of", length(unique(w$event)), "| counties:", nv("county"), "of", length(unique(w$county)), "\n")
b2 <- er[er$season %in% c("warm", "cold"), ]; b2$cold <- as.numeric(b2$season == "cold"); b2$l2inc_cold <- b2$l2inc * b2$cold
f2 <- fit(b2, "response", c("l2inc", "l2inc_cold", "lpeak", "ldur"), "event")
a2 <- if (is.null(f2)) NULL else data.frame(model = c("smoke (warm-season) episodes", "cold-season episodes minus smoke episodes"), episodes = f2$n, homes = f2$homes, regional_events = f2$events, counties = f2$counties,
  pct_change_per_doubling_of_income = c(pc(f2$b["l2inc"], sqrt(f2$V["l2inc", "l2inc"])), sprintf("%+.1f points (%.1f to %.1f)", 100 * f2$b["l2inc_cold"], 100 * (f2$b["l2inc_cold"] - 1.96 * sqrt(f2$V["l2inc_cold", "l2inc_cold"])), 100 * (f2$b["l2inc_cold"] + 1.96 * sqrt(f2$V["l2inc_cold", "l2inc_cold"])))),
  p = signif(2 * pnorm(-abs(f2$b[c("l2inc", "l2inc_cold")] / sqrt(diag(f2$V)[c("l2inc", "l2inc_cold")]))), 2))
st <- rbind(transform(w, y = lr_pre, smoke = 0), transform(w, y = response + lr_pre, smoke = 1)); st$l2inc_smoke <- st$l2inc * st$smoke; st$event <- paste(st$event, st$smoke)
f3 <- fit(st, "y", c("l2inc", "l2inc_smoke", "lpeak", "ldur"), "event")
a3 <- if (is.null(f3)) NULL else data.frame(model = c("gradient in the 24 h before arrival (level)", "change in the gradient during smoke (hours 6-48 minus before)"), episodes = f3$n / 2, homes = f3$homes, regional_events = f3$events / 2, counties = f3$counties,
  pct_change_per_doubling_of_income = c(pc(f3$b["l2inc"], sqrt(f3$V["l2inc", "l2inc"])), pc(f3$b["l2inc_smoke"], sqrt(f3$V["l2inc_smoke", "l2inc_smoke"]))), p = signif(2 * pnorm(-abs(f3$b[c("l2inc", "l2inc_smoke")] / sqrt(diag(f3$V)[c("l2inc", "l2inc_smoke")]))), 2))
tA <- rbind(a1, a2, a3); cat("\nA. Protection gradient per doubling of tract income (negative = more protection in higher-income tracts):\n"); print(tA, row.names = FALSE)
write.csv(tA, file.path(odir, paste0("burden_models", TAG, ".csv")), row.names = FALSE)

# ---- B. day-based indoor smoke burden -------------------------------------------------------------------------------------
pa <- g("SELECT location_id, CAST(date AS DATE) AS date, out_pm FROM read_parquet('%s') WHERE in_pm BETWEEN -5 AND %d AND out_pm BETWEEN -5 AND %d AND month(CAST(date AS DATE)) BETWEEN 5 AND 9",
        file.path(pdir, "pa_home_day_2018on.parquet"), CAP, CAP); pa$date <- as.Date(pa$date); pa <- pa[pa$location_id %in% pt$location_id, ]
hf <- file.path(pdir, "pa_hms.parquet"); hms <- if (file.exists(hf)) g("SELECT location_id, CAST(date AS DATE) AS date, hms FROM read_parquet('%s')", hf) else NULL
if (!is.null(hms)) { hms$date <- as.Date(hms$date); pa$hms <- hms$hms[match(paste(pa$location_id, pa$date), paste(hms$location_id, hms$date))] } else pa$hms <- NA
pa$year <- as.integer(format(pa$date, "%Y")); pa <- merge(pa, pt[, c("location_id", "income", "state")], by = "location_id")
w$pred_ex <- pmax(w$pred_0_48 - w$base_in, 0); w$obs_ex <- pmax(w$obs_0_48 - w$base_in, 0)
home_days <- function(d, thr = SMOKE, smoke = d$out_pm >= thr) { d$one <- 1; d$sm <- as.numeric(smoke); h <- aggregate(cbind(days = one, smoke = sm) ~ location_id + income + state, data = d, FUN = sum); h[h$days >= MIN_WARM_DAYS, ] }
decomp <- function(h, e, q = q3, within_state = FALSE) {
  if (within_state) { qs <- tapply(h$income, h$state, function(v) quantile(v, c(1, 2) / 3)); h$inc3 <- unlist(Map(function(v, s) as.character(third(v, qs[[s]])), h$income, h$state)); e$inc3 <- as.character(h$inc3[match(e$location_id, h$location_id)]) } else { h$inc3 <- as.character(third(h$income, q)); e$inc3 <- as.character(third(e$income, q)) }
  r <- sapply(c("1 lowest third", "3 highest third"), function(l) { hh <- h[h$inc3 %in% l, ]; ee <- e[e$inc3 %in% l, ]
    fr <- WARM_DAYS * sum(hh$smoke) / sum(hh$days); it <- mean(ee$pred_ex); pr <- sum(ee$obs_ex) / sum(ee$pred_ex); c(burden = fr * it * pr, freq = fr, inten = it, prot = pr) })
  r[, 1] / r[, 2] }
h0 <- home_days(pa); d0 <- decomp(h0, w)
set.seed(1); bt <- t(replicate(NBOOT, { hb <- do.call(rbind, lapply(split(h0, third(h0$income)), function(z) z[sample(nrow(z), replace = TRUE), ]))
  idx <- unlist(lapply(hb$location_id, function(id) which(w$location_id == id))); decomp(hb, w[idx, ]) }))
ci <- function(j) sprintf("%.2f (%.2f to %.2f)", d0[j], quantile(bt[, j], 0.025, na.rm = TRUE), quantile(bt[, j], 0.975, na.rm = TRUE))
tB <- data.frame(component = c("indoor smoke burden per warm season (total)", "smoke days per warm season", "predicted indoor excess per smoke day (outdoor smoke x everyday infiltration)", "protection during smoke (observed / predicted)"),
  ratio_lowest_to_highest_third = sapply(1:4, ci), pct_of_log_gap = c(100, round(100 * log(d0[2:4]) / log(d0[1]))))
h0$inc3 <- third(h0$income)
tc <- do.call(rbind, lapply(levels(h0$inc3), function(l) { z <- h0[h0$inc3 == l, ]; ee <- w[w$inc3 == l, ]
  data.frame(income_third = l, homes = nrow(z), median_warm_season_days_observed = median(z$days), pct_homes_with_any_smoke_day = round(100 * mean(z$smoke > 0)), smoke_days_per_warm_season = round(WARM_DAYS * sum(z$smoke) / sum(z$days), 2),
             usable_episodes = nrow(ee), usable_episodes_per_100_smoke_days = round(100 * nrow(ee) / max(1, sum(z$smoke)), 1)) }))
cat("\nB. Monitoring completeness and smoke days by income third (warm season, homes with", MIN_WARM_DAYS, "or more observed days, including homes with no smoke):\n"); print(tc, row.names = FALSE)
cat("\n   Indoor smoke burden, lowest income third relative to the highest, and its parts (95% intervals from resampling homes):\n"); print(tB, row.names = FALSE)
write.csv(tc, file.path(odir, paste0("burden_completeness", TAG, ".csv")), row.names = FALSE); write.csv(tB, file.path(odir, paste0("burden_decomposition", TAG, ".csv")), row.names = FALSE)

# ---- C. sensitivity of the ratio ------------------------------------------------------------------------------------------
big <- names(sort(table(w$event), decreasing = TRUE))[1]; bw <- w[w$event == big, ]; bst <- bw$state[1]; br <- range(bw$start)
sens <- list(
  "main (as B)" = list(h = h0, e = w),
  "income thirds defined within each state" = list(h = h0, e = w, ws = TRUE),
  "without California" = list(h = home_days(pa[pa$state != "06", ]), e = w[w$state != "06", ]),
  "without 2020" = list(h = home_days(pa[pa$year != 2020, ]), e = w[format(w$start, "%Y") != "2020", ]),
  "2021-2025 only" = list(h = home_days(pa[pa$year >= 2021, ]), e = w[as.integer(format(w$start, "%Y")) >= 2021, ]),
  "smoke days at 55 ug/m3 or more" = list(h = home_days(pa, 55), e = w[w$peak >= 55, ]),
  "smoke days confirmed by an HMS plume (2022-2025)" = list(h = home_days(pa[pa$year >= 2022 & !is.na(pa$hms), ], SMOKE, smoke = (pa$out_pm >= SMOKE & pa$hms %in% 1)[pa$year >= 2022 & !is.na(pa$hms)]), e = w[as.integer(format(w$start, "%Y")) >= 2022, ]),
  "without the largest regional event" = list(h = home_days(pa[!(pa$state == bst & pa$date >= br[1] & pa$date <= br[2] + 7), ]), e = w[w$event != big, ]))
tC <- do.call(rbind, lapply(names(sens), function(nm) { s <- sens[[nm]]; r <- tryCatch(decomp(s$h, s$e, within_state = isTRUE(s$ws)), error = function(e) rep(NA, 4))
  data.frame(version = nm, homes = nrow(s$h), episodes = nrow(s$e), burden_ratio = round(r[1], 2), smoke_days_ratio = round(r[2], 2), intensity_ratio = round(r[3], 2), protection_ratio = round(r[4], 2)) }))
cat("\nC. Lowest-to-highest income third ratios under other choices:\n"); print(tC, row.names = FALSE); write.csv(tC, file.path(odir, paste0("burden_sensitivity", TAG, ".csv")), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
