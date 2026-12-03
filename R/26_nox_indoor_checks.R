# =============================================================================
# Is the indoor NOx-index "gas cooking" signature real? (follow-up to scripts 16, 17, 23)
#
# Outdoors the SGP41 NOx index does not track NO2 (AUC ~0.4, scripts 17/23) and
# peaks at ~4 am, pointing to an overnight driver (temperature, humidity or its
# own baseline adaptation). Script 16 flagged homes as "likely gas cooking" when
# >= 25% of >= 20 indoor PM peaks came with a NOx-index rise (>= 3 within +/- 1 h).
# Cooking of any kind also raises humidity and temperature, so the index could be
# reacting to those rather than to NO2. Checks:
#  1. At indoor PM peaks: does a NOx-index rise go with the CO2 jump (combustion)
#     or with the humidity / temperature jump? Logistic model with home fixed
#     effects (linear probability, SEs clustered by home): NOx rise ~ CO2 jump +
#     RH jump + temperature jump + log PM + hour block.
#  2. Events WITHOUT a PM peak: humidity rises (>= 10 %RH in 2 h, e.g. showers,
#     kettles) and temperature rises (>= 2 C in 2 h, e.g. heating) with no PM peak
#     and no CO2 jump. If the index rises as often at these as at cooking peaks,
#     it is not specific to combustion.
#  3. Within flagged homes: CO2 jump at peaks with vs without a NOx rise (paired
#     by home). Combustion (gas) adds CO2 on top of people; electric cooking does not.
#  4. Ecological check: share of AirGradient homes flagged per U.S. state vs the
#     share of households cooking with gas or propane (RECS 2020, RANGEFUEL /
#     COOKTOPFUEL, weighted).
# Changes in jumps are peak hour minus 2 h earlier (as script 16). RH is raw RH.
#
# Inputs : data/parquet, ag_sites.csv, sites/site_attributes.csv, behaviour/home_behaviour.csv (16),
#          data/raw/recs2020_public_v7.csv
# Outputs: data/derived/nox_indoor/*.csv
# Needs DBI + duckdb.
# =============================================================================

library(DBI)
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
ndir <- file.path(rdir, "nox_indoor"); dir.create(ndir, showWarnings = FALSE)
pq   <- file.path(root, "data", "parquet", "*.parquet")
op <- options(width = 200)

con <- dbConnect(duckdb::duckdb())
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
q("CREATE TABLE sites AS SELECT location_id, lon FROM read_csv('%s', nullstr = 'NA')
   WHERE location_type = 'Indoor' AND model_class <> 'outdoor' AND lat IS NOT NULL", file.path(rdir, "ag_sites.csv"))
q("CREATE TABLE h AS
   WITH a AS (
     SELECT location_id, utc_time, avg(pm25_raw) AS pm, avg(rh_raw) AS rh, avg(coalesce(temp_corr, temp_raw)) AS temp,
            avg(co2_raw) AS co2, avg(CASE WHEN nox_index BETWEEN 1 AND 500 THEN nox_index END) AS nox
     FROM read_parquet('%s')
     WHERE utc_time >= TIMESTAMP '2022-01-01' AND location_id IN (SELECT location_id FROM sites)
     GROUP BY location_id, utc_time)
   SELECT a.location_id, a.utc_time + to_hours(CAST(round(s.lon / 15) AS INTEGER)) AS lt,
     CASE WHEN pm BETWEEN 0 AND 1000 THEN pm END AS pm, CASE WHEN rh BETWEEN 0 AND 100 THEN rh END AS rh,
     CASE WHEN temp BETWEEN -10 AND 50 THEN temp END AS temp, CASE WHEN co2 BETWEEN 300 AND 10000 THEN co2 END AS co2, nox
   FROM a JOIN sites s USING (location_id)", pq)
q("CREATE TABLE w AS
   SELECT *, hour(lt) AS hr,
     median(pm) OVER (PARTITION BY location_id) AS pmed,
     lag(pm) OVER o AS pprev, lead(pm) OVER o AS pnext,
     max(nox) OVER (PARTITION BY location_id ORDER BY lt RANGE BETWEEN INTERVAL 1 HOUR PRECEDING AND INTERVAL 1 HOUR FOLLOWING) AS noxw,
     CASE WHEN lag(lt, 2) OVER o = lt - INTERVAL 2 HOUR THEN co2 - lag(co2, 2) OVER o END AS co2_jump,
     CASE WHEN lag(lt, 2) OVER o = lt - INTERVAL 2 HOUR THEN rh - lag(rh, 2) OVER o END AS rh_jump,
     CASE WHEN lag(lt, 2) OVER o = lt - INTERVAL 2 HOUR THEN temp - lag(temp, 2) OVER o END AS temp_jump,
     CASE WHEN lag(lt, 2) OVER o = lt - INTERVAL 2 HOUR THEN pm - lag(pm, 2) OVER o END AS pm_jump
   FROM h WINDOW o AS (PARTITION BY location_id ORDER BY lt)")
q("DELETE FROM w WHERE noxw IS NULL")
base <- g("SELECT count(*) AS hours, round(100 * avg(CAST(noxw >= 3 AS INTEGER)), 2) AS pct_nox_ge3 FROM w")
# PM peaks as in script 16 (raw PM, no outdoor condition)
pk <- g("SELECT location_id, hr, pm, pmed, CAST(noxw >= 3 AS INTEGER) AS nox_rise, co2_jump, rh_jump, temp_jump
         FROM w WHERE pm >= 10 AND pm >= pmed + 10 AND pm >= pprev AND pm > pnext
           AND co2_jump IS NOT NULL AND rh_jump IS NOT NULL AND temp_jump IS NOT NULL AND abs(co2_jump) < 3000")
# events without a PM peak
ev <- g("SELECT 'humidity rise, no PM peak, no CO2 jump' AS event, count(*) AS hours, round(100 * avg(CAST(noxw >= 3 AS INTEGER)), 2) AS pct_nox_ge3
         FROM w WHERE rh_jump >= 10 AND coalesce(pm_jump, 0) < 3 AND pm < pmed + 5 AND abs(coalesce(co2_jump, 0)) < 50
         UNION ALL
         SELECT 'temperature rise, no PM peak, no CO2 jump', count(*), round(100 * avg(CAST(noxw >= 3 AS INTEGER)), 2)
         FROM w WHERE temp_jump >= 2 AND coalesce(pm_jump, 0) < 3 AND pm < pmed + 5 AND abs(coalesce(co2_jump, 0)) < 50
         UNION ALL
         SELECT 'CO2 rise >= 200 ppm, no PM peak (people arriving)', count(*), round(100 * avg(CAST(noxw >= 3 AS INTEGER)), 2)
         FROM w WHERE co2_jump >= 200 AND coalesce(pm_jump, 0) < 3 AND pm < pmed + 5 AND abs(coalesce(rh_jump, 0)) < 5
         UNION ALL
         SELECT 'quiet hours (no PM, RH, temperature or CO2 change)', count(*), round(100 * avg(CAST(noxw >= 3 AS INTEGER)), 2)
         FROM w WHERE abs(rh_jump) < 2 AND abs(temp_jump) < 0.5 AND abs(co2_jump) < 30 AND abs(coalesce(pm_jump, 0)) < 2")
dbDisconnect(con, shutdown = TRUE)
ev <- rbind(ev, data.frame(event = "indoor PM peaks (cooking and other sources)", hours = nrow(pk), pct_nox_ge3 = round(100 * mean(pk$nox_rise), 2)))
write.csv(ev, file.path(ndir, "nox_rise_by_event_type.csv"), row.names = FALSE)

# ---- 1. logistic model at peaks ---------------------------------------------------------------------------------------
pk$hrb <- cut(pk$hr, c(-1, 5, 10, 15, 20, 23), c("00-05", "06-10", "11-15", "16-20", "21-23"))
z <- function(v) (v - mean(v)) / sd(v)
pk$z_co2 <- z(pk$co2_jump); pk$z_rh <- z(pk$rh_jump); pk$z_temp <- z(pk$temp_jump)
nh <- table(pk$location_id); pk2 <- pk[pk$location_id %in% names(nh)[nh >= 20], ]
# linear probability model with home fixed effects (within-home demeaning; fast and memory-light):
# coefficient x 100 = change in the chance (percentage points) of a NOx rise per SD of each jump
dm <- function(v, g) v - ave(v, g)
X <- cbind(z_co2 = pk2$z_co2, z_rh = pk2$z_rh, z_temp = pk2$z_temp, log_pm = log(pk2$pm), model.matrix(~ hrb, pk2)[, -1])
Xd <- apply(X, 2, dm, g = pk2$location_id); yd <- dm(pk2$nox_rise, pk2$location_id)
f <- lm.fit(Xd, yd); res <- f$residuals; XtXi <- solve(crossprod(Xd))
meat <- Reduce(`+`, lapply(split(seq_along(res), pk2$location_id), function(ix) { s <- crossprod(Xd[ix, , drop = FALSE], res[ix]); s %*% t(s) }))
se <- sqrt(diag(XtXi %*% meat %*% XtXi))                     # clustered by home
k <- c("z_co2", "z_rh", "z_temp", "log_pm"); b <- f$coefficients[k]; s0 <- se[match(k, colnames(Xd))]
lm1 <- data.frame(term = c("CO2 jump (per SD)", "RH jump (per SD)", "temperature jump (per SD)", "log PM at peak"),
                  sd_of_jump = c(round(sd(pk$co2_jump)), round(sd(pk$rh_jump), 1), round(sd(pk$temp_jump), 2), NA),
                  pp_change = round(100 * b, 2), lo = round(100 * (b - 1.96 * s0), 2), hi = round(100 * (b + 1.96 * s0), 2),
                  p = signif(2 * pnorm(-abs(b / s0)), 2), base_pct = round(100 * mean(pk2$nox_rise), 1),
                  peaks = nrow(pk2), homes = length(unique(pk2$location_id)), row.names = NULL)
write.csv(lm1, file.path(ndir, "peak_logistic.csv"), row.names = FALSE)

# ---- 3. within flagged homes: CO2 jump with vs without NOx rise --------------------------------------------------------
hb <- read.csv(file.path(rdir, "behaviour", "home_behaviour.csv"), stringsAsFactors = FALSE)
hb$gas_cooking <- as.logical(hb$gas_cooking)
wh <- do.call(rbind, lapply(split(pk, pk$location_id), function(d) {
  if (sum(d$nox_rise) < 5 || sum(!d$nox_rise) < 5) return(NULL)
  data.frame(location_id = d$location_id[1], co2_with = median(d$co2_jump[d$nox_rise == 1]), co2_without = median(d$co2_jump[d$nox_rise == 0]),
             rh_with = median(d$rh_jump[d$nox_rise == 1]), rh_without = median(d$rh_jump[d$nox_rise == 0]),
             temp_with = median(d$temp_jump[d$nox_rise == 1]), temp_without = median(d$temp_jump[d$nox_rise == 0]))
}))
wh$flag <- hb$gas_cooking[match(wh$location_id, hb$location_id)]
within <- do.call(rbind, lapply(list(all = wh, flagged = wh[wh$flag %in% TRUE, ], not_flagged = wh[wh$flag %in% FALSE, ]), function(d) {
  if (nrow(d) < 5) return(NULL)
  data.frame(homes = nrow(d),
    co2_with = round(median(d$co2_with)), co2_without = round(median(d$co2_without)),
    co2_diff = round(median(d$co2_with - d$co2_without)), co2_p = signif(wilcox.test(d$co2_with, d$co2_without, paired = TRUE)$p.value, 2),
    rh_diff = round(median(d$rh_with - d$rh_without), 1), rh_p = signif(wilcox.test(d$rh_with, d$rh_without, paired = TRUE)$p.value, 2),
    temp_diff = round(median(d$temp_with - d$temp_without), 2), temp_p = signif(wilcox.test(d$temp_with, d$temp_without, paired = TRUE)$p.value, 2))
}))
within <- cbind(group = rownames(within), within); rownames(within) <- NULL
write.csv(within, file.path(ndir, "within_home_jumps.csv"), row.names = FALSE)

# ---- 4. state-level check against RECS gas cooking ----------------------------------------------------------------------
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)
hb$state <- sa$us_state[match(hb$location_id, sa$location_id)]
st <- aggregate(cbind(homes = 1, flagged = gas_cooking) ~ state, hb[!is.na(hb$gas_cooking) & !is.na(hb$state), ], sum)
rf <- file.path(root, "data", "raw", "recs2020_public_v7.csv")
state_cmp <- NULL
if (file.exists(rf)) {
  recs <- read.csv(rf, stringsAsFactors = FALSE)
  recs$gas <- recs$RANGEFUEL %in% c(1, 2, 13) | recs$COOKTOPFUEL %in% c(1, 2)
  rg <- sapply(split(recs, recs$state_postal), function(d) 100 * sum(d$NWEIGHT[d$gas]) / sum(d$NWEIGHT))
  st$pct_flagged <- round(100 * st$flagged / st$homes, 1)
  st$pct_gas_recs <- round(rg[st$state], 1)
  state_cmp <- st[st$homes >= 5, ]
  state_cmp <- state_cmp[order(-state_cmp$pct_gas_recs), ]
  write.csv(state_cmp, file.path(ndir, "state_flagged_vs_recs.csv"), row.names = FALSE)
}

# ---- console ---------------------------------------------------------------------------------------------------------
cat(sprintf("Indoor hours with NOx-index data: %s; share with index >= 3 within +/- 1 h: %.1f%%\n\n", format(base$hours, big.mark = ","), base$pct_nox_ge3))
cat("2. How often the NOx index rises (>= 3 within +/- 1 h) at different kinds of indoor events:\n"); print(ev, row.names = FALSE)
cat("\n1. At indoor PM peaks: change (percentage points) in the chance of a NOx-index rise per SD of each jump\n   (home fixed effects, hour-of-day block, SEs clustered by home):\n"); print(lm1, row.names = FALSE)
cat("\n3. Within homes: peaks with vs without a NOx rise (median per home; paired Wilcoxon):\n"); print(within, row.names = FALSE)
if (!is.null(state_cmp)) {
  cat(sprintf("\n4. States with >= 5 homes (n = %d): %% of homes flagged vs %% of households cooking with gas/propane (RECS 2020)\n", nrow(state_cmp)))
  print(state_cmp, row.names = FALSE)
  cat(sprintf("   Spearman = %.2f\n", cor(state_cmp$pct_flagged, state_cmp$pct_gas_recs, method = "spearman", use = "complete.obs")))
}
options(op)
cat("\nReading: a combustion signature should rise with the CO2 jump but not with RH/temperature jumps alone,\n",
    "and should be rare at humidity/temperature events without PM. Files in", ndir, "\n")
