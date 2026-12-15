# 85_purpleair_floor.R
# The AirGradient indoor sensors often read under 1 ug/m3 (scripts 80, 82, 83). The smoke-response and income results come
# from PurpleAir, so the same question is asked there before relying on them:
#   1. How often PurpleAir indoor readings (raw, A/B average as exported) are 0 or under 1 at night, overall, by year and on
#      nights when the outdoor PurpleAir reads 10 or more.
#   2. Whether that varies with tract income (thirds as in scripts 67-68).
#   3. Whether the smoke-episode response (script 62: indoor PM2.5 against the home's own clean-period mass balance) and its
#      income gradient change when homes often at the floor are left out.
#   4. Night-time infiltration (raw readings) by floor group and income third.
#   It also writes the list of homes rarely at the floor (pa_low_floor_homes.csv). Script 68 run with
#   PA_KEEP_HOMES=<that file> and PA_TAG=_lowfloor repeats the indoor smoke burden decomposition in those homes only.
# Inputs : purpleair_same_period/hourly_v2/*.parquet (29, 62), airexchange/{pa_home_tract,pa2018_episode_responses}.csv, census/acs_tracts.csv
# Outputs: data/derived/airexchange/pa_floor_{by_year,by_income,response,infiltration}.csv, pa_low_floor_homes.csv
# Needs DBI and duckdb. Runs in about 10-20 minutes (reads every month of the PurpleAir pairs).

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient"); rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); pdir <- file.path(rdir, "purpleair_same_period")
op <- options(width = 230); FLOOR <- 1; CAP <- 1000; LOW <- 0.25; HIGH <- 0.6; MIN_NIGHTS <- 20; NBOOT <- 500
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...))); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")
pct <- function(x) round(100 * mean(x, na.rm = TRUE), 1)

# ---- night-time (00-05 h local) means per home-night ---------------------------------------------------------------------------
n <- g("WITH h AS (SELECT in_st AS location_id, h + to_hours(CAST(round(lon / 15) AS INTEGER)) AS lt, in_raw, out_raw FROM read_parquet('%s')
                   WHERE in_raw BETWEEN 0 AND %d AND out_raw BETWEEN 0 AND %d)
        SELECT location_id, CAST(CAST(lt AS DATE) AS VARCHAR) AS date, avg(in_raw) AS in_raw, avg(out_raw) AS out_raw, avg(CASE WHEN in_raw = 0 THEN 1.0 ELSE 0.0 END) AS h0
        FROM h WHERE hour(lt) BETWEEN 0 AND 5 GROUP BY 1, 2 HAVING count(*) >= 4", file.path(pdir, "hourly_v2", "*.parquet"), CAP, CAP)
n$yr <- substr(n$date, 1, 4); mo <- as.integer(substr(n$date, 6, 7)); n$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(mo %in% 5:9, "warm", NA))
n$under <- n$in_raw < FLOOR; n$fshare <- ave(as.numeric(n$under), n$location_id)
say(format(nrow(n), big.mark = ","), " PurpleAir home-nights in ", length(unique(n$location_id)), " homes")
grp <- function(s) cut(s, c(-Inf, LOW, HIGH, Inf), c(sprintf("under the floor on fewer than %d%% of nights", 100 * LOW), sprintf("%d-%d%%", 100 * LOW, 100 * HIGH), sprintf("%d%% or more", 100 * HIGH)), right = FALSE)
hs <- unique(n[, c("location_id", "fshare")]); hs$fgroup <- grp(hs$fshare)

# ---- 1. how often, by year ------------------------------------------------------------------------------------------------------
t1 <- do.call(rbind, lapply(split(n, n$yr), function(z) data.frame(year = z$yr[1], homes = length(unique(z$location_id)), nights = nrow(z), outdoor_raw_median = round(median(z$out_raw), 1), indoor_raw_median = round(median(z$in_raw), 1),
  pct_nights_indoor_exactly_0 = pct(z$in_raw == 0), pct_nights_indoor_under_1 = pct(z$under), pct_nights_under_1_when_outdoor_10_or_more = pct(z$under[z$out_raw >= 10]),
  pct_homes_over_half_nights_under_1 = pct(tapply(z$under, z$location_id, mean) > 0.5))))
tot <- data.frame(year = "all", homes = length(unique(n$location_id)), nights = nrow(n), outdoor_raw_median = round(median(n$out_raw), 1), indoor_raw_median = round(median(n$in_raw), 1), pct_nights_indoor_exactly_0 = pct(n$in_raw == 0),
  pct_nights_indoor_under_1 = pct(n$under), pct_nights_under_1_when_outdoor_10_or_more = pct(n$under[n$out_raw >= 10]), pct_homes_over_half_nights_under_1 = pct(hs$fshare > 0.5))
t1 <- rbind(t1, tot); cat("\n1. PurpleAir raw night-time indoor readings at the floor (under", FLOOR, "ug/m3):\n"); print(t1, row.names = FALSE)
cat("   (AirGradient, script 82: North America 73% of cold-season and 65% of warm-season nights under 1)\n"); write.csv(t1, file.path(odir, "pa_floor_by_year.csv"), row.names = FALSE)
write.csv(hs[hs$fshare < LOW, "location_id", drop = FALSE], file.path(odir, "pa_low_floor_homes.csv"), row.names = FALSE)

# ---- 2. by tract income ---------------------------------------------------------------------------------------------------------
num <- function(v) { v <- suppressWarnings(as.numeric(v)); v[!is.finite(v) | v < 0] <- NA; v }
acs <- read.csv(file.path(rdir, "census", "acs_tracts.csv"), colClasses = c(GEOID = "character")); acs <- data.frame(GEOID = acs$GEOID, income = num(acs$B19013_001E))
pt <- read.csv(file.path(odir, "pa_home_tract.csv"), colClasses = c(GEOID = "character"))[, c("location_id", "GEOID")]; pt <- merge(pt, acs, by = "GEOID"); pt <- pt[is.finite(pt$income), ]
er <- read.csv(file.path(odir, "pa2018_episode_responses.csv"), stringsAsFactors = FALSE); er <- merge(er, pt, by = "location_id"); er <- er[is.finite(er$response), ]
q3 <- quantile(unique(er[er$season == "warm", c("location_id", "income")])$income, c(1, 2) / 3)          # thirds as script 68 (homes with warm-season episodes)
third <- function(v) cut(v, c(-Inf, q3, Inf), c("1 lowest third", "2 middle third", "3 highest third"))
hi <- merge(hs, pt[, c("location_id", "income")], by = "location_id"); hi$inc3 <- third(hi$income)
t2 <- do.call(rbind, lapply(split(hi, hi$inc3), function(z) data.frame(income_third = z$inc3[1], homes = nrow(z), median_pct_nights_under_1 = round(100 * median(z$fshare)), pct_homes_over_half_nights_under_1 = pct(z$fshare > 0.5),
  pct_homes_rarely_at_floor = pct(z$fshare < LOW))))
cat("\n2. Indoor floor by tract-income third (homes with a tract):\n"); print(t2, row.names = FALSE)
cat("   Spearman, home share of nights under 1 vs tract income:", round(cor(hi$fshare, hi$income, method = "spearman"), 3), "(", nrow(hi), "homes )\n"); write.csv(t2, file.path(odir, "pa_floor_by_income.csv"), row.names = FALSE)

# ---- 3. smoke-episode response and its income gradient, by floor group ----------------------------------------------------------
er <- merge(er, hs[, c("location_id", "fshare", "fgroup")], by = "location_id"); w <- er[er$season == "warm", ]; w$l2inc <- log2(w$income / 1e5); w$lpeak <- log(w$peak); w$ldur <- log1p(w$hours_35)
bootm <- function(v, id) { m <- tapply(v, id, mean); set.seed(1); b <- replicate(NBOOT, mean(sample(m, replace = TRUE))); sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * (exp(mean(m)) - 1), 100 * (exp(quantile(b, 0.025)) - 1), 100 * (exp(quantile(b, 0.975)) - 1)) }
clfit <- function(d, f) { m <- lm(f, d); X <- model.matrix(m); e <- resid(m); B <- solve(crossprod(X)); u <- rowsum(X * e, d$location_id[as.integer(rownames(X))]); V <- B %*% crossprod(u) %*% B; list(b = coef(m), se = sqrt(diag(V)), n = nrow(X), homes = nrow(u)) }
rownames(w) <- NULL
t3 <- do.call(rbind, lapply(list(list("all homes", w), list("homes under the floor on fewer than 25% of nights", w[w$fshare < LOW, ]), list("homes under the floor on 25-60%", w[w$fshare >= LOW & w$fshare < HIGH, ]),
                                  list("homes under the floor on 60% or more", w[w$fshare >= HIGH, ])), function(s) { d <- s[[2]]; rownames(d) <- NULL; if (length(unique(d$location_id)) < 20) return(NULL)
  f <- clfit(d, response ~ l2inc + lpeak + ldur); k <- f$b["l2inc"]; se <- f$se["l2inc"]
  data.frame(homes = s[[1]], episodes = nrow(d), n_homes = length(unique(d$location_id)), mean_response = bootm(d$response, d$location_id),
             income_gradient_pct_per_doubling = sprintf("%.1f%% (%.1f%% to %.1f%%)", 100 * (exp(k) - 1), 100 * (exp(k - 1.96 * se) - 1), 100 * (exp(k + 1.96 * se) - 1)), p = signif(2 * pnorm(-abs(k / se)), 2)) }))
cat("\n3. Warm-season smoke-episode response (indoor PM2.5 vs the home's own mass balance, hours 6-48 minus the day before; script 62) and its income gradient, by floor group:\n"); print(t3, row.names = FALSE)
f <- clfit(w, response ~ fshare + lpeak + ldur); cat("   response per 10 points more nights under the floor:", sprintf("%.1f%% (se %.1f points)", 100 * (exp(0.1 * f$b["fshare"]) - 1), 10 * f$se["fshare"]), "\n")
write.csv(t3, file.path(odir, "pa_floor_response.csv"), row.names = FALSE)

# ---- 4. night-time infiltration (raw) by floor group and income third -----------------------------------------------------------
n <- n[!is.na(n$season), ]; sl <- function(z) if (nrow(z) < MIN_NIGHTS || sd(z$out_raw) < 1) NA else cov(z$in_raw, z$out_raw) / var(z$out_raw)
ps <- do.call(rbind, lapply(split(n, list(n$location_id, n$season), drop = TRUE), function(z) data.frame(location_id = z$location_id[1], season = z$season[1], b = sl(z))))
ps <- merge(ps[is.finite(ps$b) & ps$b >= -0.2 & ps$b <= 1.5, ], hi[, c("location_id", "fgroup", "inc3")], by = "location_id")
t4 <- aggregate(b ~ season + fgroup + inc3, data = ps, FUN = function(v) c(homes = length(v), median = round(median(v), 3))); t4 <- do.call(data.frame, t4); names(t4)[4:5] <- c("homes", "median_infiltration")
t4 <- t4[order(t4$season, t4$fgroup, t4$inc3), ]; cat("\n4. PurpleAir night-time infiltration (raw readings), by floor group and income third:\n"); print(t4, row.names = FALSE); write.csv(t4, file.path(odir, "pa_floor_infiltration.csv"), row.names = FALSE)
cat("\nNext: PA_KEEP_HOMES=", file.path(odir, "pa_low_floor_homes.csv"), " PA_TAG=_lowfloor Rscript 68_indoor_smoke_burden.R\n", sep = "")
cat("Files in", odir, "\n"); options(op)
