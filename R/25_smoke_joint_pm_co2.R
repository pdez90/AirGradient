# =============================================================================
# Joint PM2.5-CO2 response to wildfire smoke within homes (reviewer point 4)
#
# A lower indoor/outdoor ratio on smoke days does not by itself show protection:
# if indoor sources stay constant while outdoor PM2.5 rises, I/O falls mechanically.
# So protection is measured against each home's own clear-day relationship:
#   clear days (class 0 in script 21): fit indoor = a + b x outdoor (daily means,
#     robust Huber fit) using clear days in the same calendar months as the home's
#     smoke days (+/- 1 month) when >= 30 such days, otherwise all clear days
#   smoke days (surface smoke, classes 2-4): expected indoor = a + b x outdoor
#     protection ratio = observed / expected indoor (median over smoke days)
#     excess = observed - expected (ug/m3)
#   CO2 change = median indoor CO2 anomaly on smoke days (script 21: vs the home's
#     smoke-free median in the same month); night (00-05 h) CO2 anomaly as well
# Per home (>= 30 clear and >= 3 smoke days with an outdoor reference), joint patterns:
#   A  lower PM than expected (ratio <= 0.8) and CO2 up (>= +20 ppm)
#   B  lower PM than expected, CO2 not up
#   C  PM as expected or higher (ratio > 0.8), CO2 up
#   D  PM as expected or higher, CO2 not up
# Region contrast on smoke home-days: log(protection ratio) and CO2 anomaly on region,
#   adjusted for log outdoor PM2.5, outdoor temperature (quadratic), calendar month,
#   day within the smoke run (1, 2, 3+), the home's clear-day indoor median (log),
#   and paired outdoor sensor; 95% CIs from a cluster bootstrap over smoke episodes
#   (region x ISO week; homes in the same episode resampled together).
# Matched comparison: smoke days with outdoor 15-60 ug/m3, May-September, outdoor
#   temperature 15-30 C only.
# Run for each PM version from script 24 (EPA on ATM with raw RH = main analysis;
#   compensated RH; CF=1 approx.; raw ATM uncorrected).
#
# Inputs : sensitivity/home_day.csv.gz (24), smoke_global/indoor_site_day.csv.gz (21)
# Outputs: data/derived/smoke_joint/{home_patterns, pattern_shares, region_models,
#          matched_summary}.csv; figures/fig21_smoke_joint.png
# Needs MASS (ships with R).
# =============================================================================

root   <- path.expand("~/Downloads/AirGradient")
rdir   <- file.path(root, "data", "derived")
jdir   <- file.path(rdir, "smoke_joint"); dir.create(jdir, showWarnings = FALSE)
figdir <- file.path(root, "figures")
set.seed(25)
B <- 500                                   # bootstrap replicates
regions <- c("North America", "Europe", "Southeast Asia", "Other Asia", "Oceania", "Other")
vers <- c(atm = "EPA on ATM, compensated RH", atmr = "EPA on ATM, raw RH", cf1 = "EPA on CF=1 approx., raw RH",
          raw = "Raw ATM (no correction)")
op <- options(width = 200)

hd <- read.csv(file.path(rdir, "sensitivity", "home_day.csv.gz"), stringsAsFactors = FALSE)
hd$date <- as.Date(hd$date); hd$paired <- as.logical(hd$paired)
sm <- read.csv(file.path(rdir, "smoke_global", "indoor_site_day.csv.gz"), stringsAsFactors = FALSE)
sm$date <- as.Date(sm$date)
sm <- sm[, c("location_id", "date", "class", "co2_anom", "co2n_anom")]
x <- merge(hd, sm, by = c("location_id", "date"))
x$k <- substr(x$class, 1, 1)
x <- x[x$k %in% c("0", "2", "3", "4"), ]
x$smoke <- x$k != "0"
x$month <- as.integer(format(x$date, "%m"))
x <- x[order(x$location_id, x$date), ]
# day within a run of consecutive smoke days
run <- integer(nrow(x)); for (i in seq_len(nrow(x))) {
  run[i] <- if (!x$smoke[i]) 0L else if (i > 1 && x$smoke[i - 1] && x$location_id[i] == x$location_id[i - 1] &&
                                         x$date[i] - x$date[i - 1] == 1) run[i - 1] + 1L else 1L }
x$run_day <- factor(pmin(run, 3), levels = 1:3, labels = c("1", "2", "3+"))
x$episode <- paste(x$rgroup, format(x$date, "%G-%V"))

one_version <- function(v) {
  iv <- paste0("in_", v); ov <- paste0("out_", v)
  d <- x[!is.na(x[[iv]]) & !is.na(x[[ov]]), ]
  d$i <- d[[iv]]; d$o <- d[[ov]]
  homes <- list(); days <- list()
  for (z in split(d, d$location_id)) {
    cl <- z[!z$smoke, ]; sk <- z[z$smoke, ]
    if (nrow(sk) < 3 || nrow(cl) < 30) next
    mm <- unique(c(sk$month, (sk$month %% 12) + 1, ((sk$month - 2) %% 12) + 1))
    cs <- cl[cl$month %in% mm, ]; seasonal <- nrow(cs) >= 30
    if (!seasonal) cs <- cl
    if (sd(cs$o) < 0.5) next
    f <- tryCatch(coef(MASS::rlm(i ~ o, data = cs, maxit = 50)), error = function(e) coef(lm(i ~ o, cs)))
    pred <- f[1] + f[2] * sk$o
    ok <- pred > 0.5
    homes[[length(homes) + 1]] <- data.frame(location_id = z$location_id[1], rgroup = z$rgroup[1], version = v,
      clear_days = nrow(cs), smoke_days = nrow(sk), seasonal_fit = seasonal, paired = any(z$paired),
      clear_intercept = round(f[1], 2), clear_slope = round(f[2], 3),
      outdoor_smoke = round(median(sk$o), 1), indoor_smoke = round(median(sk$i), 2), expected_smoke = round(median(pred), 2),
      protection_ratio = round(if (sum(ok) >= 3) median(sk$i[ok] / pred[ok]) else NA, 3),
      excess = round(median(sk$i - pred), 2),
      io_clear = round(median(cs$i[cs$o >= 3] / cs$o[cs$o >= 3]), 3), io_smoke = round(median(sk$i[sk$o >= 3] / sk$o[sk$o >= 3]), 3),
      co2_change = round(median(sk$co2_anom, na.rm = TRUE), 1), co2_night_change = round(median(sk$co2n_anom, na.rm = TRUE), 1))
    days[[length(days) + 1]] <- data.frame(location_id = z$location_id[1], rgroup = z$rgroup[1], date = sk$date, episode = sk$episode,
      o = sk$o, temp = sk$out_temp, month = sk$month, run_day = sk$run_day, paired = sk$paired,
      base_in = median(cs$i), ratio = ifelse(ok, sk$i / pred, NA), excess = sk$i - pred, co2 = sk$co2_anom)
  }
  if (!length(homes)) return(NULL)
  hm <- do.call(rbind, homes); dy <- do.call(rbind, days)
  hm$pattern <- ifelse(is.na(hm$protection_ratio) | is.na(hm$co2_change), NA,
                ifelse(hm$protection_ratio <= 0.8 & hm$co2_change >= 20, "A lower PM, CO2 up",
                ifelse(hm$protection_ratio <= 0.8, "B lower PM, CO2 not up",
                ifelse(hm$co2_change >= 20, "C PM as expected, CO2 up", "D PM as expected, CO2 not up"))))
  list(hm = hm, dy = dy)
}
res <- lapply(names(vers), one_version); names(res) <- names(vers)
res <- res[!vapply(res, is.null, TRUE)]
hm_all <- do.call(rbind, lapply(res, `[[`, "hm"))
write.csv(hm_all, file.path(jdir, "home_patterns.csv"), row.names = FALSE)

# ---- pattern shares by region, bootstrap CI over homes ------------------------------------------------
shares <- do.call(rbind, lapply(names(res), function(v) {
  hm <- res[[v]]$hm; hm <- hm[!is.na(hm$pattern), ]
  do.call(rbind, lapply(split(hm, hm$rgroup), function(z) {
    pats <- sort(unique(hm$pattern))
    bs <- replicate(B, { s <- z[sample(nrow(z), replace = TRUE), ]; sapply(pats, function(p) mean(s$pattern == p)) })
    bs <- matrix(bs, nrow = length(pats))
    data.frame(version = vers[v], region = z$rgroup[1], homes = nrow(z), pattern = pats,
               pct = round(100 * sapply(pats, function(p) mean(z$pattern == p)), 1),
               lo = round(100 * apply(bs, 1, quantile, 0.025), 1), hi = round(100 * apply(bs, 1, quantile, 0.975), 1),
               median_ratio = round(median(z$protection_ratio), 2), median_excess = round(median(z$excess), 2),
               median_co2 = round(median(z$co2_change), 1),
               spearman_ratio_co2 = round(suppressWarnings(cor(z$protection_ratio, z$co2_change, method = "spearman")), 2),
               io_clear = round(median(z$io_clear, na.rm = TRUE), 2), io_smoke = round(median(z$io_smoke, na.rm = TRUE), 2),
               row.names = NULL)
  }))
}))
shares <- shares[order(shares$version, match(shares$region, regions), shares$pattern), ]
write.csv(shares, file.path(jdir, "pattern_shares.csv"), row.names = FALSE)

# ---- region contrast: adjusted models with episode-cluster bootstrap ---------------------------------------
region_model <- function(dy, y) {
  d <- dy[!is.na(dy[[y]]) & !is.na(dy$temp) & dy$o > 0 & dy$base_in > 0, ]
  if (y == "ratio") d <- d[d[[y]] > 0, ]
  d$yv <- if (y == "ratio") log(d[[y]]) else d[[y]]
  keep <- names(which(tapply(d$location_id, d$rgroup, function(v) length(unique(v))) >= 10))
  d <- d[d$rgroup %in% keep, ]
  if (!"North America" %in% keep || length(keep) < 2) return(NULL)
  d$rgroup <- relevel(factor(d$rgroup), "North America"); d$month <- factor(d$month)
  f <- yv ~ rgroup + log(o) + temp + I(temp^2) + month + run_day + log(base_in) + paired
  fit <- function(dd) { m <- tryCatch(lm(f, dd), error = function(e) NULL); if (is.null(m)) return(NULL)
    cf <- coef(m); cf[grep("^rgroup", names(cf))] }
  est <- fit(d)
  eps <- unique(d$episode); idx <- split(seq_len(nrow(d)), d$episode)
  bs <- replicate(B, { s <- sample(eps, replace = TRUE); e <- fit(d[unlist(idx[s], use.names = FALSE), ]); e[names(est)] })
  bs <- matrix(bs, nrow = length(est))
  data.frame(outcome = if (y == "ratio") "log protection ratio (smoke-day indoor / expected)" else "indoor CO2 anomaly (ppm)",
             region = sub("^rgroup", "", names(est)), estimate = round(est, 3),
             lo = round(apply(bs, 1, quantile, 0.025, na.rm = TRUE), 3), hi = round(apply(bs, 1, quantile, 0.975, na.rm = TRUE), 3),
             home_days = nrow(d), homes = length(unique(d$location_id)), episodes = length(eps), row.names = NULL)
}
models <- do.call(rbind, lapply(names(res), function(v) {
  r <- rbind(region_model(res[[v]]$dy, "ratio"), region_model(res[[v]]$dy, "co2"))
  if (!is.null(r)) cbind(version = vers[v], r)
}))
if (!is.null(models)) {
  models$ratio_scale <- ifelse(grepl("log", models$outcome), sprintf("x%.2f [%.2f-%.2f]", exp(models$estimate), exp(models$lo), exp(models$hi)), "")
  write.csv(models, file.path(jdir, "region_models.csv"), row.names = FALSE)
}

# ---- matched comparison --------------------------------------------------------------------------------------
matched <- do.call(rbind, lapply(names(res), function(v) {
  dy <- res[[v]]$dy
  m <- dy[dy$o >= 15 & dy$o <= 60 & dy$month %in% 5:9 & !is.na(dy$temp) & dy$temp >= 15 & dy$temp <= 30, ]
  if (!nrow(m)) return(NULL)
  ph <- aggregate(cbind(ratio = m$ratio, excess = m$excess, co2 = m$co2, o = m$o, temp = m$temp) ~ location_id + rgroup, m,
                  median, na.action = na.pass)
  do.call(rbind, lapply(split(ph, ph$rgroup), function(z) data.frame(version = vers[v], region = z$rgroup[1], homes = nrow(z),
    outdoor = round(median(z$o), 1), temp = round(median(z$temp), 1), protection_ratio = round(median(z$ratio, na.rm = TRUE), 2),
    pct_ratio_le_0.8 = round(100 * mean(z$ratio <= 0.8, na.rm = TRUE)), excess = round(median(z$excess, na.rm = TRUE), 2),
    co2 = round(median(z$co2, na.rm = TRUE), 1), row.names = NULL)))
}))
if (!is.null(matched)) write.csv(matched, file.path(jdir, "matched_summary.csv"), row.names = FALSE)

# ---- figure 21: protection ratio vs CO2 change per home (main version) -------------------------------------------
v0 <- if ("atmr" %in% names(res)) "atmr" else names(res)[1]
hm <- res[[v0]]$hm; hm <- hm[!is.na(hm$pattern), ]
rr <- intersect(c("North America", "Europe", "Southeast Asia"), unique(hm$rgroup))
if (length(rr)) {
  col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#ffffff"
  rc <- c("North America" = "#2a78d6", "Europe" = "#eb6834", "Southeast Asia" = "#3aa17e")
  png(file.path(figdir, "fig21_smoke_joint.png"), width = 2400, height = 900, res = 170)
  par(mfrow = c(1, length(rr)), mar = c(4.5, 4.5, 3, 1), bg = col_bg, fg = col_axis, col.axis = col_ink2, col.lab = col_ink2, las = 1, tcl = -0.25)
  for (r in rr) {
    z <- hm[hm$rgroup == r, ]
    plot(pmin(pmax(z$protection_ratio, 0), 2.5), pmax(pmin(z$co2_change, 300), -150), pch = 21, bg = adjustcolor(rc[r], 0.5), col = rc[r],
         xlim = c(0, 2.5), ylim = c(-150, 300), xlab = "Smoke-day indoor PM2.5 / expected from clear days", ylab = "Indoor CO2 change on smoke days (ppm)")
    abline(v = c(0.8, 1), h = c(0, 20), col = col_grid, lty = c(2, 1, 1, 2))
    tab <- round(100 * prop.table(table(factor(substr(z$pattern, 1, 1), c("A", "B", "C", "D")))))
    mtext(sprintf("%s: %d homes; A %d%%, B %d%%, C %d%%, D %d%%", r, nrow(z), tab["A"], tab["B"], tab["C"], tab["D"]), side = 3, line = 1, cex = 0.8, col = col_ink)
  }
  invisible(dev.off())
}

# ---- console ----------------------------------------------------------------------------------------------
cat("Homes with >= 30 clear and >= 3 surface-smoke days and an outdoor reference, by PM version:\n")
print(table(hm_all$version, factor(hm_all$rgroup, regions)))
cat("\n1. Joint patterns per home (A lower PM & CO2 up; B lower PM, CO2 not up; C PM as expected, CO2 up; D neither); % with 95% CI\n")
print(shares[, c("version", "region", "homes", "pattern", "pct", "lo", "hi")], row.names = FALSE)
cat("\n   Per-region medians: protection ratio (smoke-day indoor / expected), excess (ug/m3), CO2 change, Spearman(ratio, CO2), I/O clear -> smoke\n")
print(unique(shares[, c("version", "region", "homes", "median_ratio", "median_excess", "median_co2", "spearman_ratio_co2", "io_clear", "io_smoke")]), row.names = FALSE)
if (!is.null(models)) { cat("\n2. Adjusted region contrasts vs North America (smoke home-days; 95% CI, episode-cluster bootstrap):\n")
  print(models[, c("version", "outcome", "region", "estimate", "lo", "hi", "ratio_scale", "homes", "episodes")], row.names = FALSE) }
if (!is.null(matched)) { cat("\n3. Matched smoke days (outdoor 15-60 ug/m3, May-Sep, 15-30 C), medians of per-home medians:\n"); print(matched, row.names = FALSE) }
options(op)
cat("\nFiles in", jdir, "| figure fig21 in", figdir, "\n")
