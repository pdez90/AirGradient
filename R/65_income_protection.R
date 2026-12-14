# 65_income_protection.R
# Does the protection a home gives against outdoor PM2.5 differ by neighbourhood income, and does accounting for it widen
# or narrow the income gap in exposure? Tract median household income (ACS 5-year, B19013; script 14).
#   AirGradient (US homes): CO2-decay air exchange, measured infiltration (script 15), building-model air exchange and
#     infiltration (script 52), outdoor PM2.5, by income third.
#   PurpleAir (indoor/outdoor pairs within 100 m, 2018-2025; scripts 29, 62): everyday infiltration on clean days, the
#     response to smoke episodes (script 62, per episode), outdoor PM2.5 and smoke days, by income third.
#   Exposure gap: outdoor-origin indoor PM2.5 under three assignments - outdoor only (as in most epidemiology), outdoor x
#     building-model infiltration (Rosofsky-type), outdoor x measured infiltration - and the ratio of the lowest to the
#     highest income third under each. Monitor owners are not a random sample of households; results describe the sample.
# Inputs : census/acs_tracts.csv and census/shp (14), census/ag_indoor_tract.csv or ventilation/home_metrics.csv (15),
#          airexchange/home_predicted.csv (52), smoke_heat/home_day.csv.gz (32), purpleair_same_period/pa_home_day_2018on.parquet
#          and hourly_v2 (29, 62), airexchange/pa2018_episode_responses.csv (62)
# Outputs: data/derived/airexchange/income_{ag,pa,exposure_gap,pa_response_model}.csv (aggregates)
# Needs DBI, duckdb and sf.

suppressPackageStartupMessages({ library(DBI); library(sf) })
invisible(suppressMessages(sf_use_s2(FALSE)))
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); pdir <- file.path(rdir, "purpleair_same_period"); cdir <- file.path(rdir, "census")
op <- options(width = 230); CLEAN <- 20; SMOKE <- 35; CAP <- 1000; MIN_DAYS <- 30
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
md <- function(v) if (sum(is.finite(v)) >= 5) signif(median(v, na.rm = TRUE), 3) else NA
third <- function(v) { q <- quantile(v, c(1, 2) / 3, na.rm = TRUE); factor(ifelse(is.na(v), NA, ifelse(v <= q[1], "1 lowest third", ifelse(v <= q[2], "2 middle third", "3 highest third")))) }
slope <- function(y, x) { k <- is.finite(y) & is.finite(x); if (sum(k) < MIN_DAYS || var(x[k]) == 0) return(NA); cov(y[k], x[k]) / var(x[k]) }
boot_ratio <- function(v, grp) { lo <- v[grp == "1 lowest third"]; hi <- v[grp == "3 highest third"]; lo <- lo[is.finite(lo)]; hi <- hi[is.finite(hi)]; if (length(lo) < 10 || length(hi) < 10) return(c(NA, NA, NA))
  set.seed(1); b <- replicate(1000, mean(sample(lo, replace = TRUE)) / mean(sample(hi, replace = TRUE))); c(mean(lo) / mean(hi), quantile(b, c(0.025, 0.975))) }
fmt <- function(r) if (is.na(r[1])) NA_character_ else sprintf("%.2f (%.2f to %.2f)", r[1], r[2], r[3])
acs <- read.csv(file.path(cdir, "acs_tracts.csv"), colClasses = c(GEOID = "character")); acs$income <- suppressWarnings(as.numeric(acs$B19013_001E)); acs$income[acs$income <= 0] <- NA
acs$year_built <- suppressWarnings(as.numeric(acs$B25035_001E)); acs$year_built[acs$year_built < 1900] <- NA

# ---- AirGradient ---------------------------------------------------------------------------------------------------------
hm <- read.csv(file.path(rdir, "ventilation", "home_metrics.csv"), stringsAsFactors = FALSE)
hp <- file.path(odir, "home_predicted.csv"); hp <- if (file.exists(hp)) read.csv(hp, stringsAsFactors = FALSE) else NULL
if (!is.null(hp)) { pc <- hp[grepl("cold", hp$season), c("location_id", "aer_pred", "finf_pred")]; names(pc)[2:3] <- c("aer_pred_cold", "finf_pred_cold")
  pw <- hp[grepl("warm", hp$season), c("location_id", "finf_pred")]; names(pw)[2] <- "finf_pred_warm"; hm <- merge(merge(hm, pc, all.x = TRUE), pw, all.x = TRUE) }
hd <- read.csv(file.path(rdir, "smoke_heat", "home_day.csv.gz"), stringsAsFactors = FALSE); hd <- hd[hd$rgroup == "North America" & is.finite(hd$out_ref), ]
ex <- aggregate(cbind(out_mean = out_ref, smoke_day = out_ref >= SMOKE) ~ location_id, hd, mean); ex$smoke35_days_per_year <- 365 * ex$smoke_day
a <- merge(hm, ex[, c("location_id", "out_mean", "smoke35_days_per_year")], by = "location_id"); a$inc3 <- third(a$median_income); a <- a[!is.na(a$inc3), ]
cl <- function(v, lo = 0, hi = 1) ifelse(is.finite(v) & v >= lo & v <= hi, v, NA)
a$finf_meas <- rowMeans(cbind(cl(a$finf_cold), cl(a$finf_warm)), na.rm = TRUE); a$finf_model <- rowMeans(cbind(a$finf_pred_cold, a$finf_pred_warm), na.rm = TRUE)
ta <- do.call(rbind, lapply(levels(a$inc3), function(l) { z <- a[a$inc3 == l, ]
  data.frame(network = "AirGradient", income_third = l, homes = nrow(z), median_income = md(z$median_income), co2_air_exchange = md(z$aer), homes_with_co2 = sum(is.finite(z$aer)),
             model_air_exchange_cold = md(z$aer_pred_cold), measured_infiltration_cold = md(cl(z$finf_cold)), measured_infiltration_warm = md(cl(z$finf_warm)), model_infiltration_cold = md(z$finf_pred_cold),
             outdoor_pm25_mean = md(z$out_mean), days_35_or_more_per_year_mean = round(mean(z$smoke35_days_per_year, na.rm = TRUE), 1)) }))
cat("1. AirGradient homes by tract income third:\n"); print(ta, row.names = FALSE)
sp <- function(v) { k <- is.finite(v) & is.finite(a$median_income); if (sum(k) < 30) return(c(NA, NA)); ct <- suppressWarnings(cor.test(v[k], a$median_income[k], method = "spearman")); c(round(ct$estimate, 2), signif(ct$p.value, 2)) }
tsp <- do.call(rbind, lapply(c(co2_air_exchange = "aer", model_air_exchange_cold = "aer_pred_cold", measured_infiltration_cold = "finf_cold", measured_infiltration_warm = "finf_warm", outdoor_pm25_mean = "out_mean"),
  function(v) { s <- sp(a[[v]]); data.frame(spearman_with_income = s[1], p = s[2]) })); tsp <- cbind(measure = rownames(tsp), tsp)
cat("\n   Rank correlation with tract income (AirGradient homes):\n"); print(tsp, row.names = FALSE)
write.csv(ta, file.path(odir, "income_ag.csv"), row.names = FALSE)

# ---- PurpleAir: tract of each home ---------------------------------------------------------------------------------------
loc <- g("SELECT in_st AS location_id, median(lat) AS lat, median(lon) AS lon FROM read_parquet('%s/*.parquet') GROUP BY in_st", file.path(pdir, "hourly_v2"))
read_zip_shp <- function(zf) { d <- tempfile(); dir.create(d); unzip(zf, exdir = d); s <- st_read(list.files(d, "\\.shp$", full.names = TRUE)[1], quiet = TRUE); unlink(d, recursive = TRUE); s }
pts <- st_as_sf(loc, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
stt <- st_transform(read_zip_shp(file.path(cdir, "shp", "cb_2023_us_state_500k.zip")), 4326); pts <- suppressMessages(st_join(pts, stt[, "STATEFP"], join = st_within))
tr <- do.call(rbind, lapply(sort(unique(na.omit(pts$STATEFP))), function(fp) { zf <- file.path(cdir, "shp", sprintf("cb_2023_%s_tract_500k.zip", fp)); if (!file.exists(zf)) return(NULL); st_transform(read_zip_shp(zf)[, "GEOID"], 4326) }))
pts <- suppressMessages(st_join(pts, tr, join = st_within)); pl <- st_drop_geometry(pts)[, c("location_id", "GEOID")]
write.csv(pl, file.path(odir, "pa_home_tract.csv"), row.names = FALSE)   # PurpleAir home to tract; stays on this computer (script 67)
pl <- merge(pl, acs[, c("GEOID", "income", "year_built")], by = "GEOID", all.x = TRUE)
cat("\nPurpleAir homes:", nrow(loc), "| with a tract:", sum(!is.na(pl$GEOID)), "| with tract income:", sum(is.finite(pl$income)), "\n")

pa <- g("SELECT location_id, CAST(date AS DATE) AS date, in_pm, out_pm FROM read_parquet('%s') WHERE in_pm BETWEEN -5 AND %d AND out_pm BETWEEN -5 AND %d", file.path(pdir, "pa_home_day_2018on.parquet"), CAP, CAP)
pa$date <- as.Date(pa$date); mo <- as.integer(format(pa$date, "%m")); pa$season <- ifelse(mo %in% c(11, 12, 1, 2, 3), "cold", ifelse(mo %in% 5:9, "warm", NA))
ph <- do.call(rbind, lapply(split(pa, pa$location_id), function(z) { c0 <- z[z$out_pm < CLEAN, ]
  data.frame(location_id = z$location_id[1], years = as.numeric(diff(range(z$date))) / 365.25 + 1 / 365.25, out_mean = mean(z$out_pm), smoke35_days_per_year = 365 * mean(z$out_pm >= SMOKE),
             finf_cold = slope(c0$in_pm[c0$season %in% "cold"], c0$out_pm[c0$season %in% "cold"]), finf_warm = slope(c0$in_pm[c0$season %in% "warm"], c0$out_pm[c0$season %in% "warm"])) }))
p <- merge(ph, pl, by = "location_id"); p <- p[is.finite(p$income), ]; p$inc3 <- third(p$income)
p$finf_meas <- rowMeans(cbind(cl(p$finf_cold), cl(p$finf_warm)), na.rm = TRUE)
ef <- file.path(odir, "pa2018_episode_responses.csv"); er <- if (file.exists(ef)) merge(read.csv(ef), p[, c("location_id", "income", "inc3")], by = "location_id") else NULL
if (!is.null(er) && "season" %in% names(er)) er <- er[er$season == "warm", ]
tp <- do.call(rbind, lapply(levels(p$inc3), function(l) { z <- p[p$inc3 == l, ]; e <- if (is.null(er)) NULL else er[er$inc3 == l, ]
  data.frame(network = "PurpleAir", income_third = l, homes = nrow(z), median_income = md(z$income), everyday_infiltration_cold = md(cl(z$finf_cold)), everyday_infiltration_warm = md(cl(z$finf_warm)),
             outdoor_pm25_mean = md(z$out_mean), days_35_or_more_per_year_mean = round(mean(z$smoke35_days_per_year, na.rm = TRUE), 1), smoke_episodes = if (is.null(e)) NA else nrow(e),
             smoke_response = if (is.null(e) || nrow(e) < 10) NA else sprintf("%.0f%%", 100 * (exp(mean(e$response)) - 1))) }))
cat("\n2. PurpleAir homes by tract income third (smoke response: indoor PM2.5 relative to the home's usual behaviour, hours 6-48 after smoke arrives):\n"); print(tp, row.names = FALSE)
write.csv(tp, file.path(odir, "income_pa.csv"), row.names = FALSE)

# smoke response and income, episode level, standard errors clustered by home
if (!is.null(er) && nrow(er) >= 100) { er$linc <- log(er$income / 1e5); er$lpeak <- log(er$peak)
  X <- cbind(1, er$linc, er$lpeak); colnames(X) <- c("intercept", "log income (per e-fold, about 2.7x)", "log peak"); b <- solve(crossprod(X), crossprod(X, er$response)); u <- as.vector(er$response - X %*% b)
  S <- rowsum(X * u, er$location_id); G <- nrow(S); XtXi <- solve(crossprod(X)); V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi; se <- sqrt(diag(V))
  tm <- data.frame(term = colnames(X)[-1], episodes = nrow(er), homes = G, pct_change_in_indoor_relative_to_usual = sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * (exp(b[-1]) - 1), 100 * (exp(b[-1] - 1.96 * se[-1]) - 1), 100 * (exp(b[-1] + 1.96 * se[-1]) - 1)), p = signif(2 * pnorm(-abs(b[-1] / se[-1])), 2))
  cat("\n   Smoke response and tract income (negative = stronger protection in higher-income tracts, for income):\n"); print(tm, row.names = FALSE); write.csv(tm, file.path(odir, "income_pa_response_model.csv"), row.names = FALSE) }

# ---- exposure gap under three assignments -------------------------------------------------------------------------------
gap <- function(d, net, finf_model = NULL) { r <- list(
  "outdoor PM2.5 only" = boot_ratio(d$out_mean, d$inc3),
  "outdoor x building-model infiltration" = if (is.null(finf_model)) c(NA, NA, NA) else boot_ratio(d$out_mean * finf_model, d$inc3),
  "outdoor x measured infiltration" = boot_ratio(d$out_mean * d$finf_meas, d$inc3))
  data.frame(network = net, assignment = names(r), homes = sum(is.finite(d$out_mean) & !is.na(d$inc3)), ratio_lowest_to_highest_income_third = vapply(r, fmt, "")) }
tg <- rbind(gap(a, "AirGradient", a$finf_model), gap(p, "PurpleAir"))
cat("\n3. Outdoor-origin indoor PM2.5, lowest income third relative to the highest (above 1: lower-income homes more exposed), under three ways of assigning exposure:\n"); print(tg, row.names = FALSE)
write.csv(tg, file.path(odir, "income_exposure_gap.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n"); options(op)
