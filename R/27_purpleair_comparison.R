# =============================================================================
# AirGradient homes vs published PurpleAir indoor/outdoor studies, same metrics
#
# Recomputes the headline metric of each study on AirGradient homes, as close to
# its definition as these data allow:
#  Liang et al. 2021 PNAS (1,400 California buildings, 2020): geometric mean (GM)
#    across buildings of the infiltration ratio (indoor PM2.5 of outdoor origin /
#    outdoor) - 0.42 (IQR 0.35-0.56) on days with outdoor < 35 ug/m3 and 0.19
#    (0.13-0.31) on days > 55.4 ug/m3. Liang removed indoor-source peaks; here
#    night-time (00-05 h) means stand in for "outdoor origin" (few indoor sources
#    at night). Per home: median daily night I/O on each class of day (>= 3 days).
#  O'Dell et al. 2023 ERH (western U.S., 2020): on HMS smoke-impacted vs smoke-
#    free days, indoor PM2.5 +4.2 ug/m3 (+82%) (median across monitors, IQR
#    2.0-7.2); daily indoor rises 2.1 ug/m3 per 10 ug/m3 outdoor on smoke days
#    (median of significant per-pair slopes, IQR 1.0-4.3); I/O < 1 at nearly
#    all pairs on smoke days; indoor can exceed 35 ug/m3 when outdoor > 55.
#    Smoke-impacted = HMS plume overhead (any density), as in O'Dell (classes 1-4
#    of script 21 in North America); western U.S. = WA OR CA ID NV UT AZ MT WY CO NM.
#  Burke et al. 2022 NHB (1,520 U.S. homes): pooled distributed-lag infiltration
#    0.145 (sum over 6 h); infiltration falls by 0.028 per 10 ug/m3 outdoor without
#    smoke. Script 16 estimated per-home infiltration with 0-3 h lags.
# PM version: EPA on ATM with raw RH (main analysis) and with compensated RH.
#
# Inputs : sensitivity/home_day.csv.gz (24), smoke_global/indoor_site_day.csv.gz (21),
#          sites/site_attributes.csv, behaviour/home_behaviour.csv (16)
# Output : data/derived/purpleair_comparison/comparison.csv
# =============================================================================

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "purpleair_comparison"); dir.create(odir, showWarnings = FALSE)
op <- options(width = 200)
west <- c("WA", "OR", "CA", "ID", "NV", "UT", "AZ", "MT", "WY", "CO", "NM")

hd <- read.csv(file.path(rdir, "sensitivity", "home_day.csv.gz"), stringsAsFactors = FALSE); hd$date <- as.Date(hd$date)
sm <- read.csv(file.path(rdir, "smoke_global", "indoor_site_day.csv.gz"), stringsAsFactors = FALSE)[, c("location_id", "date", "class")]
sm$date <- as.Date(sm$date); sm$k <- substr(sm$class, 1, 1)
sa <- read.csv(file.path(rdir, "sites", "site_attributes.csv"), stringsAsFactors = FALSE)
x <- merge(hd, sm[, c("location_id", "date", "k")], all.x = TRUE)
x$state <- sa$us_state[match(x$location_id, sa$location_id)]
x$west <- x$state %in% west

gm <- function(v) { v <- v[!is.na(v) & v > 0]; if (length(v) < 5) NA else exp(mean(log(v))) }
q3 <- function(v) sprintf("%.2f (%.2f-%.2f)", median(v, na.rm = TRUE), quantile(v, .25, na.rm = TRUE), quantile(v, .75, na.rm = TRUE))
row <- function(study, metric, published, sub, v, n, def) data.frame(study, metric, published, sample = sub, airgradient = v, homes = n, definition = def)

one <- function(d, sub, ver) {
  if (nrow(d) < 30) return(NULL)
  i <- d[[paste0("in_", ver)]]; o <- d[[paste0("out_", ver)]]; inn <- d[[paste0("in_", ver, "_night")]]; on <- d[[paste0("out_", ver, "_night")]]
  out <- NULL
  # Liang: GM of per-home night I/O, outdoor < 35 vs > 55.4 (daily mean outdoor)
  lr <- data.frame(id = d$location_id, cls = ifelse(o < 35, "low", ifelse(o > 55.4, "high", NA)), r = inn / on)
  lr <- lr[!is.na(lr$cls) & !is.na(lr$r) & is.finite(lr$r) & on >= 1, ]
  ph <- if (nrow(lr)) aggregate(r ~ id + cls, lr, function(v) if (length(v) >= 3) median(v) else NA) else data.frame(r = numeric(0), cls = character(0))
  if (nrow(ph)) for (cl in c("low", "high")) { v <- ph$r[ph$cls == cl]
    out <- rbind(out, row("Liang 2021", paste0("GM infiltration ratio, outdoor ", ifelse(cl == "low", "< 35", "> 55.4"), " ug/m3"),
                          ifelse(cl == "low", "0.42 (0.35-0.56)", "0.19 (0.13-0.31)"), sub,
                          sprintf("%.2f (IQR of homes %.2f-%.2f)", gm(v), quantile(v, .25, na.rm = TRUE), quantile(v, .75, na.rm = TRUE)), sum(!is.na(v)),
                          "night (00-05 h) indoor / outdoor, median per home, GM across homes")) }
  # O'Dell: HMS smoke-impacted (classes 1-4) vs smoke-free (0)
  od <- data.frame(id = d$location_id, s = ifelse(d$k %in% c("1", "2", "3", "4"), TRUE, ifelse(d$k == "0", FALSE, NA)), i = i, o = o)
  od <- od[!is.na(od$s) & !is.na(od$i), ]
  per <- if (!nrow(od)) NULL else do.call(rbind, lapply(split(od, od$id), function(z) {
    if (sum(z$s) < 5 || sum(!z$s) < 10) return(NULL)
    zs <- z[z$s & !is.na(z$o), ]
    sl <- if (nrow(zs) >= 10 && sd(zs$o) > 0) { f <- summary(lm(i ~ o, zs))$coefficients; if (nrow(f) == 2 && f[2, 4] < 0.05) 10 * f[2, 1] else NA } else NA
    data.frame(diff = median(z$i[z$s]) - median(z$i[!z$s]), pct = 100 * (median(z$i[z$s]) / median(z$i[!z$s]) - 1), slope10 = sl,
               io_smoke = if (nrow(zs) >= 3) median(zs$i / pmax(zs$o, 0.1)) else NA)
  }))
  if (!is.null(per)) out <- rbind(out,
    row("O'Dell 2023", "indoor PM2.5 on smoke-impacted vs smoke-free days (ug/m3)", "+4.2 (2.0-7.2)", sub, q3(per$diff), nrow(per), "median per home, smoke = HMS plume"),
    row("O'Dell 2023", "same, percent", "+82%", sub, sprintf("%+.0f%%", median(per$pct, na.rm = TRUE)), nrow(per), "median per home"),
    row("O'Dell 2023", "indoor rise per 10 ug/m3 outdoor on smoke days", "2.1 (1.0-4.3)", sub, q3(per$slope10), sum(!is.na(per$slope10)), "significant per-home slopes (>= 10 smoke days)"),
    row("O'Dell 2023", "share of homes with I/O < 1 on smoke days", "nearly all", sub, sprintf("%.0f%%", 100 * mean(per$io_smoke < 1, na.rm = TRUE)), sum(!is.na(per$io_smoke)), "median daily I/O on smoke days"))
  hi <- od[!is.na(od$o) & od$o > 55, ]
  if (nrow(hi)) out <- rbind(out, row("O'Dell 2023", "home-days with indoor > 35 when outdoor > 55 ug/m3", "occurs", sub,
                                      sprintf("%.1f%% of %d home-days", 100 * mean(hi$i > 35), nrow(hi)), length(unique(hi$id)), "daily means"))
  out
}
res <- NULL
for (ver in c("atm", "atmr")) {
  na <- x[x$rgroup == "North America", ]
  r <- rbind(one(na, "North America", ver), one(na[na$west, ], "Western U.S.", ver), one(x[x$rgroup == "Europe", ], "Europe", ver))
  if (!is.null(r)) res <- rbind(res, cbind(pm_version = ifelse(ver == "atm", "EPA, compensated RH", "EPA, raw RH (paper)"), r))
}
hb <- file.path(rdir, "behaviour", "home_behaviour.csv")
if (file.exists(hb)) {
  b <- read.csv(hb, stringsAsFactors = FALSE)
  res <- rbind(res, cbind(pm_version = "EPA, raw RH (paper)", row("Burke 2022", "distributed-lag infiltration (indoor per unit outdoor)", "0.145 (pooled, 6 h)",
               "U.S. + Canada", q3(b$finf_dl), sum(!is.na(b$finf_dl)), "per-home, lags 0-3 h (script 16); Burke pooled, lags 0-6 h")))
}
write.csv(res, file.path(odir, "comparison.csv"), row.names = FALSE)
print(res[, c("pm_version", "study", "metric", "published", "sample", "airgradient", "homes")], row.names = FALSE)
options(op)
cat("\nFile:", file.path(odir, "comparison.csv"), "\n")
