# 32_smoke_heat.R
# What happens indoors when wildfire smoke and a heatwave arrive together?
#
# Each warm-season day in each home is put in one of four groups:
#   neither          no smoke plume/fire (class 0) and not a heatwave day
#   heat only        heatwave day, no smoke plume/fire
#   smoke only       surface smoke (classes 2-4: outdoor PM2.5 at least 5 ug/m3 above the home's usual level, with a plume/fire)
#   smoke + heat     both
# Days in classes 1, 5 and 6 (plume with no ground rise, PM rise without a plume, no outdoor reference) are left out.
# Heatwave = 2 or more consecutive days above the home's own 95th percentile of warm-season daily mean outdoor
# temperature (as in script 30); a single hot day above the 90th percentile is used as a check.
# Warm season = May-Sep (Nov-Mar in the southern hemisphere); homes need >= 60 warm-season days.
#
# A. Medians across homes of each home's mean on each kind of day (indoor/outdoor PM2.5, indoor temperature, CO2).
# B. Within-home contrasts: on smoke days, does heat change how much smoke gets in (indoor/outdoor ratio)?
#    On heatwave days, does smoke change how hot the home gets?
# C. Pooled regressions with a separate intercept for each home (home fixed effects), standard errors clustered by home:
#      indoor PM2.5   = home + b1 outdoor PM2.5 + b2 outdoor PM2.5 x heat + b3 heat
#      indoor temp    = home + c1 outdoor temp + c2 outdoor temp x smoke + c3 smoke   (daily mean and night)
#      CO2 anomaly    = home + d1 heat + d2 smoke + d3 heat x smoke
#    by region and by whether the home seems to have air conditioning (AC proxy, below).
# AC proxy: on days with outdoor daily mean >= 24 C (>= 10 such days), if the 95th percentile of the home's daily indoor
#    maximum is >= 30 C the home is "hot indoors (AC unlikely)", otherwise "stays cool (AC likely)".
#
# Inputs : sensitivity/home_day.csv.gz (24), overheating/home_day_temp.parquet (30),
#          smoke_global/indoor_site_day.csv.gz (21), ag_sites.csv (hemisphere only)
# Outputs: data/derived/smoke_heat/{home_day.csv.gz, by_daytype.csv, contrasts.csv, models.csv, per_home.csv}

suppressPackageStartupMessages({ library(DBI); library(duckdb) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "smoke_heat"); dir.create(odir, showWarnings = FALSE)
op <- options(width = 220)

# ---- 1. one row per home-day: outdoor and indoor temperature, smoke class, PM2.5, CO2 -------------
xfile <- file.path(odir, "home_day.csv.gz")
if (!file.exists(xfile)) {
  for (f in c("sensitivity/home_day.csv.gz", "overheating/home_day_temp.parquet", "smoke_global/indoor_site_day.csv.gz", "ag_sites.csv"))
    if (!file.exists(file.path(rdir, f))) stop("missing ", f, " - run the script that makes it first")
  con <- dbConnect(duckdb())
  invisible(dbExecute(con, sprintf("COPY (
    WITH hd AS (SELECT location_id, rgroup, date, TRY_CAST(out_temp AS DOUBLE) AS out_temp
                FROM read_csv('%1$s/sensitivity/home_day.csv.gz', all_varchar = true, types = {'location_id': 'BIGINT', 'date': 'DATE'})),
         s  AS (SELECT location_id, date, class, in_pm, out_ref, co2_anom FROM read_csv('%1$s/smoke_global/indoor_site_day.csv.gz')),
         st AS (SELECT location_id, (TRY_CAST(lat AS DOUBLE) >= 0)::INT AS north
                FROM read_csv('%1$s/ag_sites.csv', all_varchar = true, types = {'location_id': 'BIGINT'}))
    SELECT hd.location_id, hd.rgroup, st.north, hd.date, hd.out_temp, t.in_mean, t.in_night, t.in_max, t.h26,
           s.class, s.in_pm, s.out_ref, s.co2_anom
    FROM hd JOIN read_parquet('%1$s/overheating/home_day_temp.parquet') t USING (location_id, date)
            JOIN st USING (location_id) LEFT JOIN s USING (location_id, date)
    WHERE hd.out_temp IS NOT NULL AND t.in_mean IS NOT NULL) TO '%2$s' (HEADER)", rdir, xfile)))
  dbDisconnect(con, shutdown = TRUE)
}
d <- read.csv(xfile, stringsAsFactors = FALSE)
d$date <- as.Date(d$date)
mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]

# ---- 2. heat and smoke flags ------------------------------------------------------------------
flag_runs <- function(s, dates, min_len = 2) {   # TRUE on days in a run of >= min_len consecutive days with s TRUE
  new <- !s | c(TRUE, diff(as.numeric(dates)) != 1) | !c(FALSE, head(s, -1))
  rid <- cumsum(new)
  s & ave(as.numeric(s), rid, FUN = sum) >= min_len
}
d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) {
  if (nrow(z) < 60) return(NULL)
  z$heat  <- flag_runs(z$out_temp > unname(quantile(z$out_temp, 0.95)), z$date)
  z$hot90 <- z$out_temp > unname(quantile(z$out_temp, 0.90))
  z }))
d$cls <- as.integer(substr(d$class, 1, 1))
d$smoke <- ifelse(d$cls %in% 2:4, TRUE, ifelse(d$cls %in% 0, FALSE, NA))
d <- d[!is.na(d$smoke), ]
lab <- c("neither", "heat only", "smoke only", "smoke + heat")
dtype <- function(h, s) factor(lab[1 + h + 2 * s], levels = lab)
d$type  <- dtype(d$heat, d$smoke)
d$type9 <- dtype(d$hot90, d$smoke)
d$io <- ifelse(!is.na(d$out_ref) & d$out_ref >= 1 & !is.na(d$in_pm), d$in_pm / d$out_ref, NA)

# AC proxy
ac <- do.call(rbind, lapply(split(d, d$location_id), function(z) {
  w <- z$in_max[z$out_temp >= 24 & !is.na(z$in_max)]
  data.frame(location_id = z$location_id[1],
             ac = if (length(w) >= 10) ifelse(quantile(w, 0.95) >= 30, "hot indoors (AC unlikely)", "stays cool (AC likely)") else NA)
}))
d <- merge(d, ac, by = "location_id")
d$ac[is.na(d$ac)] <- "unknown (fewer than 10 days at 24 C or more)"
d$region <- ifelse(d$rgroup %in% c("North America", "Europe"), d$rgroup, "Other regions")

cat(sprintf("Warm-season home-days with a smoke class: %s in %s homes\n", format(nrow(d), big.mark = ","), length(unique(d$location_id))))
print(as.data.frame.matrix(table(d$region, d$type)))
cat("\nHomes with at least one smoke + heat day:\n")
print(tapply(d$location_id[d$type == "smoke + heat"], d$region[d$type == "smoke + heat"], function(x) length(unique(x))))
cat("\nAC proxy (homes):\n"); print(table(unique(d[, c("location_id", "region", "ac")])[, c("region", "ac")], useNA = "ifany"))

# ---- 3. A. per home, mean on each kind of day; then medians across homes -----------------------------
vars <- c("out_temp", "in_mean", "in_night", "in_max", "h26", "out_ref", "in_pm", "io", "co2_anom")
ph <- aggregate(d[, vars], by = list(location_id = d$location_id, region = d$region, ac = d$ac, type = d$type),
                FUN = function(v) mean(v, na.rm = TRUE))
ph$days <- aggregate(d$out_temp, by = list(d$location_id, d$region, d$ac, d$type), FUN = length)$x
for (v in vars) ph[[v]][is.nan(ph[[v]])] <- NA
write.csv(ph, file.path(odir, "per_home.csv"), row.names = FALSE)
med <- function(x) if (sum(!is.na(x)) >= 5) round(median(x, na.rm = TRUE), 2) else NA
summ <- function(p, grp) do.call(rbind, lapply(split(p, p[, grp], drop = TRUE), function(z)
  data.frame(z[1, grp, drop = FALSE], homes = nrow(z), days = sum(z$days), lapply(z[vars], med), check.names = FALSE)))
bt <- rbind(summ(transform(ph, region = "All"), c("region", "type")), summ(ph, c("region", "type")))
bt <- bt[order(match(bt$region, c("All", "North America", "Europe", "Other regions")), bt$type), ]
write.csv(bt, file.path(odir, "by_daytype.csv"), row.names = FALSE)
cat("\nA. Each kind of warm-season day (medians across homes of each home's mean; temperatures in C, PM2.5 in ug/m3):\n")
print(bt, row.names = FALSE)

# ---- 4. B. within-home contrasts ---------------------------------------------------------------
pair <- function(a, b, v, region) {     # per home: mean on day type a minus mean on day type b (both needed)
  x <- ph[ph$type == a & !is.na(ph[[v]]), c("location_id", "region", "ac", v, "days")]
  y <- ph[ph$type == b & !is.na(ph[[v]]), c("location_id", v)]
  m <- merge(x, y, by = "location_id", suffixes = c("_a", "_b"))
  if (region != "All") m <- m[m$region == region, ]
  dd <- m[[paste0(v, "_a")]] - m[[paste0(v, "_b")]]
  if (length(dd) < 5) return(NULL)
  wt <- suppressWarnings(wilcox.test(dd))
  data.frame(region = region, contrast = paste(a, "minus", b), outcome = v, homes = length(dd),
             median_a = round(median(m[[paste0(v, "_a")]]), 4), median_b = round(median(m[[paste0(v, "_b")]]), 4),
             median_diff = round(median(dd), 4), pct_homes_up = round(100 * mean(dd > 0), 1), p_wilcoxon = signif(wt$p.value, 2))
}
ct <- do.call(rbind, lapply(c("All", "North America", "Europe", "Other regions"), function(r) rbind(
  pair("smoke + heat", "smoke only", "io", r), pair("smoke + heat", "smoke only", "in_pm", r), pair("smoke + heat", "smoke only", "out_ref", r),
  pair("smoke + heat", "smoke only", "co2_anom", r),
  pair("smoke + heat", "heat only", "in_mean", r), pair("smoke + heat", "heat only", "in_night", r),
  pair("smoke + heat", "heat only", "out_temp", r), pair("smoke + heat", "heat only", "h26", r), pair("smoke + heat", "heat only", "co2_anom", r),
  pair("smoke + heat", "neither", "in_pm", r), pair("smoke + heat", "neither", "in_mean", r))))
write.csv(ct, file.path(odir, "contrasts.csv"), row.names = FALSE)
cat("\nB. Within-home contrasts (homes with both kinds of day):\n"); print(ct, row.names = FALSE)

# ---- 5. C. pooled regressions with home fixed effects, SEs clustered by home -------------------
fe <- function(df, y, xs, label, region, ac_group, heatdef) {
  df <- df[complete.cases(df[, c(y, xs)]), ]
  keep <- names(which(table(df$location_id) >= 10)); df <- df[df$location_id %in% keep, ]
  G <- length(unique(df$location_id)); if (G < 20) return(NULL)
  dm <- function(v) v - ave(v, df$location_id)                  # remove each home's own mean
  X <- sapply(xs, function(v) dm(as.numeric(df[[v]]))); Y <- dm(df[[y]])
  ok <- apply(X, 2, function(v) sd(v) > 0); if (!all(ok)) return(NULL)
  XtXi <- solve(crossprod(X)); b <- XtXi %*% crossprod(X, Y); u <- as.vector(Y - X %*% b)
  S <- rowsum(X * u, df$location_id); N <- nrow(X); K <- ncol(X) + G
  V <- XtXi %*% crossprod(S) %*% XtXi * (G / (G - 1)) * ((N - 1) / (N - K))
  se <- sqrt(diag(V))
  data.frame(model = label, heat_definition = heatdef, region = region, ac = ac_group, term = xs, estimate = round(as.vector(b), 4),
             se = round(se, 4), p = signif(2 * pnorm(-abs(as.vector(b) / se)), 2), homes = G, days = N)
}
run_models <- function(df, region, ac_group, hcol, heatdef) {
  df$h <- as.numeric(df[[hcol]]); df$s <- as.numeric(df$smoke)
  # interactions use outdoor PM2.5 - 10 and outdoor temperature - 25 C, so the "heat" and "smoke_day" terms are the shifts
  # at 10 ug/m3 and 25 C rather than at zero
  df$out_pm_x_heat <- (df$out_ref - 10) * df$h; df$out_t_x_smoke <- (df$out_temp - 25) * df$s; df$heat_x_smoke <- df$h * df$s
  names(df)[names(df) == "h"] <- "heat"; names(df)[names(df) == "s"] <- "smoke_day"
  rbind(fe(df, "in_pm", c("out_ref", "out_pm_x_heat", "heat"), "indoor PM2.5", region, ac_group, heatdef),
        fe(df, "in_mean", c("out_temp", "out_t_x_smoke", "smoke_day"), "indoor daily mean temperature", region, ac_group, heatdef),
        fe(df, "in_night", c("out_temp", "out_t_x_smoke", "smoke_day"), "indoor night temperature", region, ac_group, heatdef),
        fe(df, "co2_anom", c("heat", "smoke_day", "heat_x_smoke"), "CO2 anomaly", region, ac_group, heatdef))
}
grid <- expand.grid(region = c("All", "North America", "Europe"), ac = c("all homes", "stays cool (AC likely)", "hot indoors (AC unlikely)"),
                    heatdef = c("heat", "hot90"), stringsAsFactors = FALSE)
mods <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]; z <- d
  if (g$region != "All") z <- z[z$region == g$region, ]
  if (g$ac != "all homes") z <- z[!is.na(z$ac) & z$ac == g$ac, ]
  run_models(z, g$region, g$ac, g$heatdef, ifelse(g$heatdef == "heat", "heatwave (local 95th pct, 2+ days)", "hot day (local 90th pct)"))
}))
write.csv(mods, file.path(odir, "models.csv"), row.names = FALSE)
cat("\nC. Fixed-effects models (each home its own intercept; SEs clustered by home):\n")
print(mods[mods$heat_definition == "heatwave (local 95th pct, 2+ days)", ], row.names = FALSE)

# ---- 6. figure: the four kinds of day, North America vs Europe --------------------------------
figdir <- file.path(root, "figures"); dir.create(figdir, showWarnings = FALSE)
col_na <- "#2a78d6"; col_eu <- "#eb6834"; col_ink <- "#0b0b0b"; col_ink2 <- "#52514e"; col_muted <- "#898781"
col_grid <- "#e1e0d9"; col_axis <- "#c3c2b7"; col_bg <- "#fcfcfb"
panel <- function(v, main, ref = NULL) {
  rs <- c("North America", "Europe"); cols <- c(col_na, col_eu); off <- c(-0.15, 0.15)
  st <- lapply(rs, function(r) t(sapply(lab, function(k) { z <- ph[[v]][ph$region == r & ph$type == k]; z <- z[!is.na(z)]
    if (length(z) >= 5) quantile(z, c(.25, .5, .75), names = FALSE) else rep(NA, 3) })))
  yl <- range(unlist(st), ref, na.rm = TRUE)
  plot(NA, xlim = c(0.5, 4.5), ylim = yl, xaxt = "n", xlab = "", ylab = "", main = main, font.main = 1, cex.main = 0.95)
  if (!is.null(ref)) abline(h = ref, col = col_grid, lty = 2)
  for (k in 1:2) {
    segments(1:4 + off[k], st[[k]][, 1], 1:4 + off[k], st[[k]][, 3], col = adjustcolor(cols[k], 0.7), lwd = 6, lend = 1)
    points(1:4 + off[k], st[[k]][, 2], pch = 21, bg = col_bg, col = cols[k], cex = 1.2)
  }
  axis(1, at = 1:4, labels = c("neither", "heat\nonly", "smoke\nonly", "smoke +\nheat"), cex.axis = 0.8, padj = 0.6, col = NA, mgp = c(2, 1.4, 0))
}
png(file.path(figdir, "fig20_smoke_heat.png"), width = 2600, height = 1600, res = 170)
par(bg = col_bg, fg = col_axis, col.axis = col_muted, col.lab = col_ink2, family = "sans", las = 1, tcl = -0.25,
    mfrow = c(2, 3), mar = c(5.2, 3.6, 3, 1), oma = c(0, 0, 1.5, 0))
panel("out_ref", "(a) Outdoor PM2.5 (ug/m3)")
panel("in_pm", "(b) Indoor PM2.5 (ug/m3)")
panel("io", "(c) Indoor/outdoor PM2.5 ratio")
panel("in_mean", "(d) Indoor daily mean temperature (C)")
panel("h26", "(e) Hours indoors at 26 C or more")
panel("co2_anom", "(f) Indoor CO2 above the home's usual level (ppm)", ref = 0)
legend("topleft", c("North America", "Europe"), col = c(col_na, col_eu), pch = 21, pt.bg = col_bg, lwd = 4, bty = "n", cex = 0.8, text.col = col_ink2)
mtext("Median and IQR across homes of each home's mean on each kind of warm-season day", side = 3, outer = TRUE, cex = 0.8, col = col_ink)
invisible(dev.off())

cat("\nFiles in", odir, "| figure fig20 in", figdir, "\n")
options(op)
