# 34_smoke_heat_robustness.R
# Checks on the smoke + heat result of script 32 (North America vs Europe).
#
# A. Is the regional difference itself statistically significant?
#    One pooled model for North American and European homes, each home with its own intercept:
#      indoor PM2.5 = home + b1 out + b2 heat + b3 (out-10) x heat
#                     + b4 out x Europe + b5 heat x Europe + b6 (out-10) x heat x Europe
#    b6 is the difference between Europe and North America in how much heat changes the share of outdoor PM2.5
#    that gets indoors. The same model is fitted for indoor temperature with smoke in place of heat:
#      indoor temp  = home + c1 Tout + c2 smoke + c3 (Tout-25) x smoke + (the same three terms) x Europe
#    Each is fitted on (i) all warm-season days used in script 32 and (ii) for PM2.5, surface-smoke days only,
#    so that the interaction cannot come from particles that are not smoke.
#    Standard errors: clustered by home, and two-way clustered by home and by regional episode
#    (5-degree grid cell x calendar week), because homes under the same plume and heatwave are not independent.
# B. How many separate smoke + heat events are there? An event is a run of dates (gaps of up to 2 days allowed)
#    with at least one smoke + heat home-day in the same 5-degree grid cell.
# C. Does any one event, country or year drive the result? b6 and the Europe-only interaction are re-estimated
#    leaving out one event, one European country or one year at a time.
#
# Inputs : smoke_heat/home_day.csv.gz (32), ag_sites.csv (coordinates, used only to form 5-degree cells),
#          sites/site_attributes.csv (country)
# Outputs: data/derived/smoke_heat/{pooled_models.csv, events.csv, events_summary.csv, leave_one_out.csv}

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
odir <- file.path(rdir, "smoke_heat")
op <- options(width = 220)
need <- function(f) { p <- file.path(rdir, f); if (!file.exists(p)) stop("missing ", f, " - run the script that makes it first"); p }

# ---- 1. the same home-days and flags as script 32 ------------------------------------------------
d <- read.csv(need("smoke_heat/home_day.csv.gz"), stringsAsFactors = FALSE)
d$date <- as.Date(d$date)
mo <- as.integer(format(d$date, "%m"))
d <- d[ifelse(d$north == 1, mo %in% 5:9, mo %in% c(11, 12, 1, 2, 3)), ]
flag_runs <- function(s, dates, min_len = 2) {
  new <- !s | c(TRUE, diff(as.numeric(dates)) != 1) | !c(FALSE, head(s, -1))
  rid <- cumsum(new)
  s & ave(as.numeric(s), rid, FUN = sum) >= min_len
}
d <- d[order(d$location_id, d$date), ]
d <- do.call(rbind, lapply(split(d, d$location_id), function(z) {
  if (nrow(z) < 60) return(NULL)
  z$heat <- flag_runs(z$out_temp > unname(quantile(z$out_temp, 0.95)), z$date)
  z }))
d$cls <- as.integer(substr(d$class, 1, 1))
d$smoke <- ifelse(d$cls %in% 2:4, TRUE, ifelse(d$cls %in% 0, FALSE, NA))
d <- d[!is.na(d$smoke) & d$rgroup %in% c("North America", "Europe"), ]

sites <- read.csv(need("ag_sites.csv"), stringsAsFactors = FALSE)[, c("location_id", "lat", "lon")]
sites$cell <- as.integer(factor(paste(floor(as.numeric(sites$lat) / 5), floor(as.numeric(sites$lon) / 5))))   # 5-degree cell, as an index only
att <- read.csv(need("sites/site_attributes.csv"), stringsAsFactors = FALSE)[, c("location_id", "country")]
d <- merge(merge(d, sites[, c("location_id", "cell")], by = "location_id"), att, by = "location_id", all.x = TRUE)
d$eu <- as.numeric(d$rgroup == "Europe"); d$h <- as.numeric(d$heat); d$s <- as.numeric(d$smoke)
d$week <- paste(d$cell, format(d$date, "%G-%V"))            # regional episode cluster: cell x ISO week
d$year <- as.integer(format(d$date, "%Y"))
cat(sprintf("Home-days: %s in %s homes (North America %s, Europe %s)\n", format(nrow(d), big.mark = ","), length(unique(d$location_id)),
            length(unique(d$location_id[d$eu == 0])), length(unique(d$location_id[d$eu == 1]))))

# ---- 2. fixed-effects regression with one-way and two-way clustered standard errors ------------
fe <- function(df, y, xs, cl2 = NULL) {
  df <- df[complete.cases(df[, c(y, xs)]), ]
  keep <- names(which(table(df$location_id) >= 10)); df <- df[df$location_id %in% keep, ]
  dm <- function(v) v - ave(v, df$location_id)
  X <- sapply(xs, function(v) dm(df[[v]])); Y <- dm(df[[y]])
  if (any(apply(X, 2, sd) == 0)) return(NULL)
  XtXi <- solve(crossprod(X)); b <- as.vector(XtXi %*% crossprod(X, Y)); u <- as.vector(Y - X %*% b)
  meat <- function(g) { S <- rowsum(X * u, g); G <- nrow(S); crossprod(S) * G / (G - 1) }
  N <- nrow(X); K <- ncol(X) + length(keep); adj <- (N - 1) / (N - K)
  V1 <- XtXi %*% meat(df$location_id) %*% XtXi * adj
  out <- data.frame(term = xs, estimate = b, se_home = sqrt(diag(V1)), homes = length(keep), days = N)
  if (!is.null(cl2)) {                                       # two-way: home + episode - (home x episode)
    V2 <- XtXi %*% (meat(df$location_id) + meat(df[[cl2]]) - meat(paste(df$location_id, df[[cl2]]))) %*% XtXi * adj
    out$se_twoway <- sqrt(pmax(diag(V2), 0)); out$episodes <- length(unique(df[[cl2]]))
  }
  out
}
mk <- function(df) { df$out_x_heat <- (df$out_ref - 10) * df$h
  df$out_eu <- df$out_ref * df$eu; df$heat_eu <- df$h * df$eu; df$out_x_heat_eu <- df$out_x_heat * df$eu
  df$t_x_smoke <- (df$out_temp - 25) * df$s
  df$t_eu <- df$out_temp * df$eu; df$smoke_eu <- df$s * df$eu; df$t_x_smoke_eu <- df$t_x_smoke * df$eu; df }
d <- mk(d)
pm_x <- c("out_ref", "h", "out_x_heat", "out_eu", "heat_eu", "out_x_heat_eu")
t_x  <- c("out_temp", "s", "t_x_smoke", "t_eu", "smoke_eu", "t_x_smoke_eu")
lab <- c(out_ref = "outdoor PM2.5", h = "heat day", out_x_heat = "outdoor PM2.5 x heat", out_eu = "outdoor PM2.5 x Europe", heat_eu = "heat x Europe",
         out_x_heat_eu = "outdoor PM2.5 x heat x Europe (regional difference)", out_temp = "outdoor temperature", s = "smoke day",
         t_x_smoke = "outdoor temperature x smoke", t_eu = "outdoor temperature x Europe", smoke_eu = "smoke x Europe",
         t_x_smoke_eu = "outdoor temperature x smoke x Europe (regional difference)")
fit <- function(df, y, xs, model, sample) { r <- fe(df, y, xs, "week"); if (is.null(r)) return(NULL)
  data.frame(model = model, sample = sample, term = lab[r$term], estimate = round(r$estimate, 4), se_home = round(r$se_home, 4),
             p_home = signif(2 * pnorm(-abs(r$estimate / r$se_home)), 2), se_twoway = round(r$se_twoway, 4),
             p_twoway = signif(2 * pnorm(-abs(r$estimate / r$se_twoway)), 2), homes = r$homes, days = r$days, episodes = r$episodes) }
pooled <- rbind(fit(d, "in_pm", pm_x, "indoor PM2.5", "all warm-season days"),
                fit(d[d$smoke, ], "in_pm", pm_x, "indoor PM2.5", "surface-smoke days only"),
                fit(d, "in_mean", t_x, "indoor daily mean temperature", "all warm-season days"),
                fit(d, "in_night", t_x, "indoor night temperature", "all warm-season days"))
write.csv(pooled, file.path(odir, "pooled_models.csv"), row.names = FALSE)
cat("\nA. Pooled models, North America and Europe together (SEs clustered by home, and two-way by home and cell-week):\n")
print(pooled, row.names = FALSE)

# ---- 3. B. separate smoke + heat events ----------------------------------------------------------
ce <- d[d$heat & d$smoke, c("location_id", "rgroup", "country", "cell", "date", "year")]
ce <- ce[order(ce$cell, ce$date), ]
ce$event <- cumsum(c(TRUE, ce$cell[-1] != ce$cell[-nrow(ce)] | diff(as.numeric(ce$date)) > 3))
ev <- do.call(rbind, lapply(split(ce, ce$event), function(z) data.frame(event = z$event[1], region = z$rgroup[1], cell = z$cell[1],
  start = min(z$date), end = max(z$date), days = as.numeric(max(z$date) - min(z$date)) + 1, homes = length(unique(z$location_id)), home_days = nrow(z))))
write.csv(ev[, c("event", "region", "start", "end", "days", "homes", "home_days")], file.path(odir, "events.csv"), row.names = FALSE)
evs <- do.call(rbind, lapply(split(ev, ev$region), function(z) data.frame(region = z$region[1], events = nrow(z), home_days = sum(z$home_days),
  median_homes = median(z$homes), max_homes = max(z$homes), median_length_days = median(z$days),
  pct_home_days_largest_event = round(100 * max(z$home_days) / sum(z$home_days), 1),
  pct_home_days_top5_events = round(100 * sum(head(sort(z$home_days, decreasing = TRUE), 5)) / sum(z$home_days), 1),
  grid_cells = length(unique(z$cell)), years = paste(range(as.integer(format(z$start, "%Y"))), collapse = "-"))))
cy <- do.call(rbind, lapply(split(ce, ce$rgroup), function(z) { t <- sort(table(z$year), decreasing = TRUE)
  data.frame(region = z$rgroup[1], pct_home_days_top_year = round(100 * t[1] / sum(t), 1), top_year = names(t)[1],
             countries = length(unique(z$country)), pct_home_days_top_country = round(100 * max(table(z$country)) / nrow(z), 1)) }))
evs <- merge(evs, cy, by = "region")
write.csv(evs, file.path(odir, "events_summary.csv"), row.names = FALSE)
cat("\nB. Separate smoke + heat events (same 5-degree cell, dates within 2 days of each other):\n"); print(evs, row.names = FALSE)

# ---- 4. C. leave one event, country or year out ----------------------------------------------------
est <- function(df) {      # regional difference (b6) and the Europe-only interaction
  a <- fe(df, "in_pm", pm_x); b <- fe(df[df$eu == 1, ], "in_pm", c("out_ref", "h", "out_x_heat"))
  c(diff = a$estimate[6], diff_se = a$se_home[6], eu = b$estimate[3], eu_se = b$se_home[3])
}
full <- est(d)
loo <- function(what, ids, drop) do.call(rbind, lapply(ids, function(i) { e <- est(d[!drop(i), ])
  data.frame(left_out = what, id = as.character(i), diff = e["diff"], diff_se = e["diff_se"], europe = e["eu"], europe_se = e["eu_se"], row.names = NULL) }))
big <- ev[order(-ev$home_days), ]; big <- big[seq_len(min(nrow(big), 60)), ]          # the 60 largest events
in_event <- function(i) { e <- ev[ev$event == i, ]; d$cell == e$cell & d$date >= e$start & d$date <= e$end }
res <- rbind(loo("event (60 largest)", big$event, in_event),
             loo("European country", names(which(table(d$country[d$eu == 1 & d$heat & d$smoke]) > 0)), function(i) d$eu == 1 & !is.na(d$country) & d$country == i),
             loo("year", sort(unique(d$year)), function(i) d$year == i))
write.csv(res, file.path(odir, "leave_one_out.csv"), row.names = FALSE)
sm <- do.call(rbind, lapply(split(res, res$left_out), function(z) data.frame(left_out = z$left_out[1], fits = nrow(z),
  diff_min = round(min(z$diff), 3), diff_max = round(max(z$diff), 3), diff_pct_p_below_0.05 = round(100 * mean(abs(z$diff / z$diff_se) > 1.96)),
  europe_min = round(min(z$europe), 3), europe_max = round(max(z$europe), 3), europe_pct_p_below_0.05 = round(100 * mean(abs(z$europe / z$europe_se) > 1.96)))))
cat(sprintf("\nC. Full sample: regional difference %.3f (SE %.3f); Europe-only interaction %.3f (SE %.3f)\n", full["diff"], full["diff_se"], full["eu"], full["eu_se"]))
cat("Range of the estimates when one event, European country or year is left out:\n"); print(sm, row.names = FALSE)
w <- res[res$left_out != "event (60 largest)", ]; w$id <- paste(w$left_out, w$id)
cat("\nBy European country and by year left out:\n"); print(data.frame(left_out = w$id, diff = round(w$diff, 3), se = round(w$diff_se, 3), europe = round(w$europe, 3), europe_se = round(w$europe_se, 3)), row.names = FALSE)
cat("\nFiles in", odir, "\n")
options(op)
