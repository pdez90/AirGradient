# 35_smoke_same_definition.R
# Does the smoke + heat result depend on how smoke days are identified?
#
# The main analysis uses NOAA HMS plumes in North America and VIIRS fire detections within 300 km in Europe,
# each confirmed by a rise in outdoor PM2.5. Here the fire-based definition is applied to both continents
# (script 20b), with fire radii of 100, 300 and 500 km, and the smoke + heat models of scripts 32 and 34 are re-run.
#   "plume or fire" day = HMS plume (original, North America) or >= 50 MW of fire radiative power within the radius
#   surface-smoke day   = plume/fire day with outdoor PM2.5 >= 5 ug/m3 above the home's usual level, where usual is
#                         the median on plume/fire-free days in the same calendar month (>= 10 days), or over all
#                         months (>= 30 days)
#   comparison day      = no plume/fire and outdoor PM2.5 less than 15 above usual
# A. North America: how often the two definitions agree.
# B. Day counts, within-home indoor/outdoor ratios and the fixed-effects models under each definition.
#
# Inputs : smoke_heat/home_day.csv.gz (32), firms/fire_radii_site_day.csv.gz (20b)
# Outputs: data/derived/smoke_heat/{smoke_definition_agreement.csv, smoke_definition_days.csv, smoke_definition_models.csv}

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "smoke_heat")
op <- options(width = 220)
need <- function(f) { p <- file.path(rdir, f); if (!file.exists(p)) stop("missing ", f, " - run the script that makes it first"); p }
REG <- c("North America", "Europe")

d <- read.csv(need("smoke_heat/home_day.csv.gz"), stringsAsFactors = FALSE)
d <- d[d$rgroup %in% REG, ]
d$date <- as.Date(d$date); d$mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$north == 1, d$mo %in% 5:9, d$mo %in% c(11, 12, 1, 2, 3)), ]
d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) {          # heatwave days, as in script 32
  if (nrow(z) < 60) return(NULL)
  s <- z$out_temp > unname(quantile(z$out_temp, 0.95))
  new <- !s | c(TRUE, diff(as.numeric(z$date)) != 1) | !c(FALSE, head(s, -1)); rid <- cumsum(new)
  z$heat <- s & ave(as.numeric(s), rid, FUN = sum) >= 2
  z }))
d$cls <- as.integer(substr(d$class, 1, 1))
d <- d[!is.na(d$cls), ]
d$orig_flag <- as.numeric(d$cls %in% c(1, 2, 3, 4, 6))                  # HMS plume (North America) or fire within 300 km (Europe)
fr <- read.csv(need("firms/fire_radii_site_day.csv.gz"), stringsAsFactors = FALSE)
i <- match(paste(d$location_id, d$date), paste(fr$location_id, fr$date))
for (r in c(100, 300, 500)) { v <- fr[[sprintf("frp_%dkm", r)]][i]; d[[sprintf("fire%d", r)]] <- as.numeric(!is.na(v) & v >= 50) }
if (sum(d$fire300[d$rgroup == "North America"]) == 0) stop("no North American fire days found - run 20b_firms_north_america.R first")

# classify each day from a plume/fire flag (same rules as script 21; baselines from this home's warm-season days)
classify <- function(flag) {
  free <- flag == 0 & !is.na(d$out_ref)
  km <- paste(d$location_id, d$mo)
  n_m <- tapply(free, km, sum)[km]; b_m <- tapply(ifelse(free, d$out_ref, NA), km, median, na.rm = TRUE)[km]
  n_y <- tapply(free, d$location_id, sum)[as.character(d$location_id)]
  b_y <- tapply(ifelse(free, d$out_ref, NA), d$location_id, median, na.rm = TRUE)[as.character(d$location_id)]
  base <- ifelse(n_m >= 10, b_m, ifelse(n_y >= 30, b_y, NA)); an <- d$out_ref - base
  ifelse(flag == 0, ifelse(!is.na(an) & an >= 15, NA, FALSE), ifelse(is.na(an), NA, ifelse(an >= 5, TRUE, NA)))   # TRUE smoke, FALSE comparison, NA left out
}
defs <- list("original (HMS in North America, fire within 300 km in Europe)" = d$orig_flag, "fire within 300 km, both regions" = d$fire300,
             "fire within 100 km, both regions" = d$fire100, "fire within 500 km, both regions" = d$fire500)
sm <- lapply(defs, classify)
chk <- table(original = ifelse(d$cls %in% 2:4, "smoke", ifelse(d$cls == 0, "comparison", "left out")),
             rebuilt = ifelse(is.na(sm[[1]]), "left out", ifelse(sm[[1]], "smoke", "comparison")))
cat(sprintf("Check: classes rebuilt here from the original plume/fire flag match script 21 on %.1f%% of home-days\n", 100 * sum(diag(chk)) / sum(chk)))

# ---- A. agreement in North America -------------------------------------------------------------
na <- d$rgroup == "North America"
kappa <- function(a, b) { t <- table(a, b); po <- sum(diag(t)) / sum(t); pe <- sum(rowSums(t) * colSums(t)) / sum(t)^2; (po - pe) / (1 - pe) }
ag <- do.call(rbind, lapply(c(100, 300, 500), function(r) { f <- d[[sprintf("fire%d", r)]][na]; h <- d$orig_flag[na]
  s1 <- sm[[1]][na] %in% TRUE; s2 <- classify(d[[sprintf("fire%d", r)]])[na] %in% TRUE
  data.frame(fire_radius_km = r, home_days = sum(na), pct_hms_plume = round(100 * mean(h), 1), pct_fire = round(100 * mean(f), 1),
             pct_agree_flag = round(100 * mean(f == h), 1), kappa_flag = round(kappa(f, h), 2),
             pct_hms_days_with_fire = round(100 * mean(f[h == 1]), 1), pct_fire_days_with_plume = round(100 * mean(h[f == 1]), 1),
             surface_smoke_days_hms = sum(s1), surface_smoke_days_fire = sum(s2), surface_smoke_days_both = sum(s1 & s2), kappa_surface_smoke = round(kappa(s1, s2), 2)) }))
write.csv(ag, file.path(odir, "smoke_definition_agreement.csv"), row.names = FALSE)
cat("\nA. North America, warm season: HMS plumes compared with fire detections\n"); print(ag, row.names = FALSE)

# ---- B. results under each definition ---------------------------------------------------------
fe <- function(df, y, xs) {
  df <- df[complete.cases(df[, c(y, xs)]), ]
  keep <- names(which(table(df$location_id) >= 10)); df <- df[df$location_id %in% keep, ]
  if (length(keep) < 20) return(NULL)
  dm <- function(v) v - ave(v, df$location_id)
  X <- sapply(xs, function(v) dm(as.numeric(df[[v]]))); Y <- dm(df[[y]])
  if (any(apply(X, 2, sd) == 0)) return(NULL)
  XtXi <- solve(crossprod(X)); b <- as.vector(XtXi %*% crossprod(X, Y)); u <- as.vector(Y - X %*% b)
  S <- rowsum(X * u, df$location_id); G <- nrow(S); N <- nrow(X)
  V <- XtXi %*% crossprod(S) %*% XtXi * (G / (G - 1)) * ((N - 1) / (N - ncol(X) - G))
  data.frame(term = xs, estimate = round(b, 4), se = round(sqrt(diag(V)), 4), p = signif(2 * pnorm(-abs(b / sqrt(diag(V)))), 2), homes = G, days = N)
}
d$h <- as.numeric(d$heat); d$eu <- as.numeric(d$rgroup == "Europe")
d$io <- ifelse(!is.na(d$out_ref) & d$out_ref >= 1 & !is.na(d$in_pm), d$in_pm / d$out_ref, NA)
days <- NULL; mods <- NULL
for (nm in names(sm)) {
  z <- d[!is.na(sm[[nm]]), ]; z$smoke <- sm[[nm]][!is.na(sm[[nm]])]; z$s <- as.numeric(z$smoke)
  z$out_x_heat <- (z$out_ref - 10) * z$h; z$out_eu <- z$out_ref * z$eu; z$heat_eu <- z$h * z$eu; z$out_x_heat_eu <- z$out_x_heat * z$eu
  z$t_x_smoke <- (z$out_temp - 25) * z$s; z$t_eu <- z$out_temp * z$eu; z$smoke_eu <- z$s * z$eu; z$t_x_smoke_eu <- z$t_x_smoke * z$eu
  for (r in REG) { w <- z[z$rgroup == r, ]
    a <- aggregate(io ~ location_id + I(heat & smoke), w[w$smoke, ], mean); names(a)[2] <- "sh"
    m <- merge(a[a$sh, c("location_id", "io")], a[!a$sh, c("location_id", "io")], by = "location_id")
    days <- rbind(days, data.frame(definition = nm, region = r, homes = length(unique(w$location_id)), smoke_only_days = sum(w$smoke & !w$heat), heat_only_days = sum(!w$smoke & w$heat),
      smoke_heat_days = sum(w$smoke & w$heat), homes_with_smoke_heat = length(unique(w$location_id[w$smoke & w$heat])), homes_with_both_kinds = nrow(m),
      io_smoke_only = round(median(m$io.y), 2), io_smoke_heat = round(median(m$io.x), 2), pct_homes_higher_on_smoke_heat = round(100 * mean(m$io.x > m$io.y), 1),
      p_wilcoxon = if (nrow(m) >= 5) signif(suppressWarnings(wilcox.test(m$io.x - m$io.y))$p.value, 2) else NA))
    x <- fe(w, "in_pm", c("out_ref", "out_x_heat", "h")); y <- fe(w, "in_mean", c("out_temp", "t_x_smoke", "s"))
    if (!is.null(x)) mods <- rbind(mods, cbind(definition = nm, region = r, quantity = "change in share of outdoor PM2.5 indoors on heatwave days", x[2, ]))
    if (!is.null(y)) mods <- rbind(mods, cbind(definition = nm, region = r, quantity = "change in indoor C per outdoor C on smoke days", y[2, ]),
                                         cbind(definition = nm, region = r, quantity = "indoor temperature on smoke days at 25 C outdoors", y[3, ]))
  }
  p1 <- fe(z, "in_pm", c("out_ref", "h", "out_x_heat", "out_eu", "heat_eu", "out_x_heat_eu"))
  p2 <- fe(z[z$smoke, ], "in_pm", c("out_ref", "h", "out_x_heat", "out_eu", "heat_eu", "out_x_heat_eu"))
  p3 <- fe(z, "in_mean", c("out_temp", "s", "t_x_smoke", "t_eu", "smoke_eu", "t_x_smoke_eu"))
  add <- function(p, q) if (!is.null(p)) mods <<- rbind(mods, cbind(definition = nm, region = "Europe minus North America", quantity = q, p[6, ]))
  add(p1, "change in share of outdoor PM2.5 indoors on heatwave days"); add(p2, "same, surface-smoke days only"); add(p3, "change in indoor C per outdoor C on smoke days")
}
mods$term <- NULL
write.csv(days, file.path(odir, "smoke_definition_days.csv"), row.names = FALSE)
write.csv(mods, file.path(odir, "smoke_definition_models.csv"), row.names = FALSE)
cat("\nB. Day counts and within-home indoor/outdoor PM2.5 ratio (smoke-only -> smoke + heat days) under each definition:\n"); print(days, row.names = FALSE)
cat("\nFixed-effects estimates under each definition:\n"); print(mods, row.names = FALSE)
cat("\nFiles in", odir, "\n")
options(op)
