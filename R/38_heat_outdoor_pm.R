# 38_heat_outdoor_pm.R
# Main analysis without any smoke classification: does heat change how much outdoor PM2.5 gets indoors?
#
# Smoke days are identified differently on the two continents (HMS plumes in North America, fire detections in
# Europe), and script 35 showed that the choice matters. This analysis avoids the problem: it uses every warm-season
# day and only quantities measured the same way in both regions (indoor and outdoor PM2.5 and temperature).
#   indoor PM2.5 = home + b1 outdoor PM2.5 + b2 (outdoor PM2.5 - 10) x heat + b3 heat      (by region)
#   pooled: the same with every term also multiplied by Europe; the triple term is the regional difference
# Heat = heatwave day (>= 2 consecutive days above the home's 95th percentile of warm-season outdoor daily means).
# Samples: all warm-season days; days with outdoor PM2.5 >= 5 above the home's usual (its warm-season median);
#          days with outdoor PM2.5 >= 15 ug/m3.
# Also: within-home indoor/outdoor ratio on elevated-PM2.5 days with and without heat; indoor temperature on
# elevated-PM2.5 days; the regional difference leaving out one year at a time; and how many of the elevated days
# carry a smoke label (HMS in North America, fires in Europe).
#
# Inputs : smoke_heat/home_day.csv.gz (32), ag_sites.csv (only to form 5-degree cells for clustering)
# Outputs: data/derived/smoke_heat/{heat_pm_models.csv, heat_pm_ratio.csv, heat_pm_leave_year_out.csv, heat_pm_smoke_share.csv}

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "smoke_heat")
op <- options(width = 220)
REG <- c("North America", "Europe")

d <- read.csv(file.path(odir, "home_day.csv.gz"), stringsAsFactors = FALSE)
d <- d[d$rgroup %in% REG, ]
d$date <- as.Date(d$date); mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) {
  if (nrow(z) < 60) return(NULL)
  s <- z$out_temp > unname(quantile(z$out_temp, 0.95))
  new <- !s | c(TRUE, diff(as.numeric(z$date)) != 1) | !c(FALSE, head(s, -1))
  z$h <- as.numeric(s & ave(as.numeric(s), cumsum(new), FUN = sum) >= 2)
  z$usual <- median(z$out_ref, na.rm = TRUE)
  z }))
sites <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
sites$cell <- as.integer(factor(paste(floor(as.numeric(sites$lat) / 5), floor(as.numeric(sites$lon) / 5))))
d$week <- paste(sites$cell[match(d$location_id, sites$location_id)], format(d$date, "%G-%V"))
d$year <- as.integer(format(d$date, "%Y"))
d$eu <- as.numeric(d$rgroup == "Europe")
d$elev <- as.numeric(!is.na(d$out_ref) & d$out_ref >= d$usual + 5)
d$x <- (d$out_ref - 10) * d$h; d$oe <- d$out_ref * d$eu; d$he <- d$h * d$eu; d$xe <- d$x * d$eu
d$tp <- (d$out_temp - 25) * d$elev; d$te <- d$out_temp * d$eu; d$pe <- d$elev * d$eu; d$tpe <- d$tp * d$eu
cat(sprintf("Warm-season home-days: %s in %s homes (North America %s, Europe %s); heatwave days %s and %s\n", format(nrow(d), big.mark = ","), length(unique(d$location_id)),
            length(unique(d$location_id[d$eu == 0])), length(unique(d$location_id[d$eu == 1])), format(sum(d$h[d$eu == 0]), big.mark = ","), format(sum(d$h[d$eu == 1]), big.mark = ",")))

fe <- function(df, y, xs, cl2 = NULL) {
  df <- df[complete.cases(df[, c(y, xs)]), ]
  keep <- names(which(table(df$location_id) >= 10)); df <- df[df$location_id %in% keep, ]
  if (length(keep) < 20) return(NULL)
  dm <- function(v) v - ave(v, df$location_id)
  X <- sapply(xs, function(v) dm(df[[v]])); Y <- dm(df[[y]])
  if (any(apply(X, 2, sd) == 0)) return(NULL)
  XtXi <- solve(crossprod(X)); b <- as.vector(XtXi %*% crossprod(X, Y)); u <- as.vector(Y - X %*% b)
  meat <- function(g) { S <- rowsum(X * u, g); G <- nrow(S); crossprod(S) * G / (G - 1) }
  N <- nrow(X); adj <- (N - 1) / (N - ncol(X) - length(keep))
  out <- data.frame(term = xs, estimate = b, se = sqrt(diag(XtXi %*% meat(df$location_id) %*% XtXi * adj)), homes = length(keep), days = N)
  if (!is.null(cl2)) out$se2 <- sqrt(pmax(diag(XtXi %*% (meat(df$location_id) + meat(df[[cl2]]) - meat(paste(df$location_id, df[[cl2]]))) %*% XtXi * adj), 0))
  out
}
row <- function(r, sample, region, quantity) if (is.null(r)) NULL else data.frame(sample = sample, region = region, quantity = quantity, estimate = round(r$estimate, 3), se = round(r$se, 3),
  ci_low = round(r$estimate - 1.96 * r$se, 3), ci_high = round(r$estimate + 1.96 * r$se, 3), p = signif(2 * pnorm(-abs(r$estimate / r$se)), 2),
  p_twoway = if (is.null(r$se2)) NA else signif(2 * pnorm(-abs(r$estimate / r$se2)), 2), homes = r$homes, days = r$days)
samples <- list("all warm-season days" = rep(TRUE, nrow(d)), "outdoor PM2.5 >= usual + 5 ug/m3" = d$elev == 1, "outdoor PM2.5 >= 15 ug/m3" = !is.na(d$out_ref) & d$out_ref >= 15)
q1 <- "change in share of outdoor PM2.5 indoors on heatwave days"
mods <- do.call(rbind, lapply(names(samples), function(nm) { z <- d[samples[[nm]], ]
  rbind(do.call(rbind, lapply(REG, function(r) rbind(row(fe(z[z$rgroup == r, ], "in_pm", c("out_ref", "x", "h"))[1, ], nm, r, "share of outdoor PM2.5 indoors on other days"),
                                                    row(fe(z[z$rgroup == r, ], "in_pm", c("out_ref", "x", "h"))[2, ], nm, r, q1)))),
        row(fe(z, "in_pm", c("out_ref", "h", "x", "oe", "he", "xe"), "week")[6, ], nm, "Europe minus North America", q1)) }))
tm <- rbind(do.call(rbind, lapply(REG, function(r) { f <- fe(d[d$rgroup == r, ], "in_mean", c("out_temp", "tp", "elev"))
  rbind(row(f[2, ], "all warm-season days", r, "change in indoor C per outdoor C on elevated-PM2.5 days"), row(f[3, ], "all warm-season days", r, "indoor temperature on elevated-PM2.5 days at 25 C outdoors")) })),
  row(fe(d, "in_mean", c("out_temp", "elev", "tp", "te", "pe", "tpe"), "week")[6, ], "all warm-season days", "Europe minus North America", "change in indoor C per outdoor C on elevated-PM2.5 days"))
mods <- rbind(mods, tm)
write.csv(mods, file.path(odir, "heat_pm_models.csv"), row.names = FALSE)
cat("\nA. Fixed-effects models (each home its own intercept; SEs clustered by home; p_twoway also clusters by 5-degree cell x week):\n"); print(mods, row.names = FALSE)

# ---- B. within-home indoor/outdoor ratio on elevated-PM2.5 days, with and without heat -------------
e <- d[d$elev == 1 & !is.na(d$in_pm) & d$out_ref >= 1, ]; e$io <- e$in_pm / e$out_ref
rt <- do.call(rbind, lapply(REG, function(r) { w <- e[e$rgroup == r, ]
  a <- aggregate(cbind(io, in_pm, out_ref, in_mean) ~ location_id + h, w, mean); m <- merge(a[a$h == 1, ], a[a$h == 0, ], by = "location_id", suffixes = c("_heat", "_other"))
  data.frame(region = r, homes = nrow(m), elevated_days_other = sum(w$h == 0), elevated_days_heat = sum(w$h == 1), ratio_other = round(median(m$io_other), 2), ratio_heat = round(median(m$io_heat), 2),
             pct_homes_higher_in_heat = round(100 * mean(m$io_heat > m$io_other), 1), p_wilcoxon = signif(suppressWarnings(wilcox.test(m$io_heat - m$io_other))$p.value, 2),
             indoor_pm_other = round(median(m$in_pm_other), 1), indoor_pm_heat = round(median(m$in_pm_heat), 1), outdoor_pm_other = round(median(m$out_ref_other), 1), outdoor_pm_heat = round(median(m$out_ref_heat), 1),
             indoor_temp_other = round(median(m$in_mean_other), 1), indoor_temp_heat = round(median(m$in_mean_heat), 1)) }))
write.csv(rt, file.path(odir, "heat_pm_ratio.csv"), row.names = FALSE)
cat("\nB. Days with elevated outdoor PM2.5: within-home indoor/outdoor ratio without and with a heatwave (homes with both):\n"); print(rt, row.names = FALSE)

# ---- C. leave one year out --------------------------------------------------------------------
ly <- do.call(rbind, lapply(c(NA, sort(unique(d$year))), function(y) { z <- if (is.na(y)) d else d[d$year != y, ]
  cbind(left_out = if (is.na(y)) "none" else as.character(y),
        rbind(row(fe(z, "in_pm", c("out_ref", "h", "x", "oe", "he", "xe"))[6, ], "all warm-season days", "Europe minus North America", q1),
              row(fe(z[z$elev == 1, ], "in_pm", c("out_ref", "h", "x", "oe", "he", "xe"))[6, ], "outdoor PM2.5 >= usual + 5 ug/m3", "Europe minus North America", q1),
              row(fe(z[z$eu == 1, ], "in_pm", c("out_ref", "x", "h"))[2, ], "all warm-season days", "Europe", q1))) }))
ly$p_twoway <- NULL
hy <- as.data.frame.matrix(table(d$year[d$h == 1], d$rgroup[d$h == 1]))
write.csv(ly, file.path(odir, "heat_pm_leave_year_out.csv"), row.names = FALSE)
cat("\nC. Leaving out one year at a time:\n"); print(ly[, c("left_out", "sample", "region", "estimate", "se", "p", "homes", "days")], row.names = FALSE)
cat("\nHeatwave home-days by year:\n"); print(hy)

# ---- D. how many elevated days carry a smoke label --------------------------------------------
cls <- as.integer(substr(d$class, 1, 1))
ss <- do.call(rbind, lapply(REG, function(r) do.call(rbind, lapply(c(0, 1), function(hh) { w <- d$rgroup == r & d$elev == 1 & d$h == hh
  data.frame(region = r, days = ifelse(hh == 1, "heatwave days", "other days"), elevated_pm_days = sum(w), pct_with_plume_or_fire = round(100 * mean(cls[w] %in% c(1, 2, 3, 4, 6), na.rm = TRUE), 1),
             pct_surface_smoke = round(100 * mean(cls[w] %in% 2:4, na.rm = TRUE), 1), pct_no_plume_or_fire = round(100 * mean(cls[w] %in% c(0, 5), na.rm = TRUE), 1), pct_unclassified = round(100 * mean(is.na(cls[w])), 1)) }))))
write.csv(ss, file.path(odir, "heat_pm_smoke_share.csv"), row.names = FALSE)
cat("\nD. Elevated-PM2.5 days that carry a smoke label (HMS plume in North America, fire within 300 km in Europe):\n"); print(ss, row.names = FALSE)
cat("\nFiles in", odir, "\n")
options(op)
