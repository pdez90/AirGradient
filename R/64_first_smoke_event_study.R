# 64_first_smoke_event_study.R
# Do homes let in less outdoor PM2.5 on ordinary days after their first observed smoke episode, and is that a real change?
# Script 62 found ordinary-day infiltration 12% lower before later episodes than before the first one in the same homes.
# Here, PurpleAir indoor/outdoor pairs (within 100 m; scripts 29 and 62), 2018 to August 2025:
#   Event   : a home's first day with outdoor PM2.5 of 35 ug/m3 or more, after at least 180 days of record.
#   Controls: up to 5 other homes within 300 km with data around the same date and no day of 35 or more within a year either
#             side of it (a placebo event on the same calendar date).
#   Outcome : ordinary-day infiltration (indoor on outdoor PM2.5, clean days only: outdoor under 20, not within a week of
#             the event), in windows 180-91, 90-31, 30-1 days before and 1-30, 31-90, 91-180, 181-365 days after.
#   Model   : within each event's group of homes (stacked design), the change in infiltration in each window relative to the
#             30 days before, in the event home minus the controls (difference-in-differences). Windows before the event
#             test for pre-existing trends. Season is the same for event and control homes because the dates are the same.
#   Also    : dose-response by the severity of the first episode, and the same model adjusted for indoor-sensor age
#             (PurpleAir readings drift as sensors age).
# Inputs : purpleair_same_period/pa_home_day_2018on.parquet (62) and hourly_v2 (station coordinates)
# Outputs: data/derived/airexchange/first_smoke_{event_study,dose,balance}.csv (aggregates)
# Needs DBI and duckdb.

suppressPackageStartupMessages({ library(DBI) })
root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange"); pdir <- file.path(rdir, "purpleair_same_period")
op <- options(width = 230)
SMOKE <- 35; CLEAN <- 20; CAP <- 1000; PRE <- 180; POST <- 365; NCTRL <- 5; MAX_KM <- 300; MIN_CLEAN <- 60
WIN <- c(-180, -91, -31, -1, 30, 90, 180, 365); WLAB <- c("180-91 days before", "90-31 days before", "30-1 days before (reference)", "1-30 days after", "31-90 days after", "91-180 days after", "181-365 days after")
con <- dbConnect(duckdb::duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE); g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
t0 <- Sys.time(); say <- function(...) cat(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n", sep = "")

pa <- g("SELECT location_id, CAST(date AS DATE) AS date, in_pm, out_pm FROM read_parquet('%s') WHERE in_pm BETWEEN -5 AND %d AND out_pm BETWEEN -5 AND %d", file.path(pdir, "pa_home_day_2018on.parquet"), CAP, CAP)
pa$date <- as.Date(pa$date); pa <- pa[order(pa$location_id, pa$date), ]
loc <- g("SELECT in_st AS location_id, median(lat) AS lat, median(lon) AS lon FROM read_parquet('%s/*.parquet') GROUP BY in_st", file.path(pdir, "hourly_v2"))
say(nrow(pa), " home-days in ", length(unique(pa$location_id)), " homes")

# ---- events and controls ------------------------------------------------------------------------------------------------
first_day <- tapply(pa$date, pa$location_id, min); first_day <- as.Date(first_day, origin = "1970-01-01")
sm <- pa[pa$out_pm >= SMOKE, ]; first_smoke <- tapply(sm$date, sm$location_id, min); first_smoke <- as.Date(first_smoke, origin = "1970-01-01")
ev <- data.frame(location_id = as.numeric(names(first_smoke)), event = first_smoke); ev$start <- first_day[as.character(ev$location_id)]
ev <- ev[as.numeric(ev$event - ev$start) >= PRE, ]
ev$peak <- mapply(function(id, d) max(pa$out_pm[pa$location_id == id & pa$date >= d & pa$date <= d + 6]), ev$location_id, ev$event)
ev <- merge(ev, loc, by = "location_id"); say(nrow(ev), " homes whose first smoke day comes after at least ", PRE, " days of record")
span <- aggregate(date ~ location_id, pa, range); span <- data.frame(location_id = span$location_id, d0 = as.Date(span$date[, 1], origin = "1970-01-01"), d1 = as.Date(span$date[, 2], origin = "1970-01-01"))
span <- merge(span, loc, by = "location_id")
smoke_by_home <- split(sm$date, sm$location_id)
km <- function(la1, lo1, la2, lo2) 6371 * 2 * asin(sqrt(sin((la2 - la1) * pi / 360)^2 + cos(la1 * pi / 180) * cos(la2 * pi / 180) * sin((lo2 - lo1) * pi / 360)^2))
set.seed(1)
stk <- lapply(seq_len(nrow(ev)), function(i) { e <- ev[i, ]; c0 <- span[span$location_id != e$location_id & span$d0 <= e$event - PRE & span$d1 >= e$event + 30, ]
  if (!nrow(c0)) return(NULL); c0$km <- km(e$lat, e$lon, c0$lat, c0$lon); c0 <- c0[c0$km <= MAX_KM, ]; if (!nrow(c0)) return(NULL)
  ok <- vapply(as.character(c0$location_id), function(id) { s <- smoke_by_home[[id]]; is.null(s) || !any(abs(as.numeric(s - e$event)) <= 365) }, TRUE); c0 <- c0[ok, ]
  if (!nrow(c0)) return(NULL); c0 <- c0[order(c0$km), ][seq_len(min(NCTRL, nrow(c0))), ]
  data.frame(stack = i, location_id = c(e$location_id, c0$location_id), treated = c(1, rep(0, nrow(c0))), event = e$event, peak = e$peak) })
stk <- do.call(rbind, stk); say(length(unique(stk$stack)), " events with at least one control home; ", sum(stk$treated == 0), " control home-events")

# ---- clean days in the windows ---------------------------------------------------------------------------------------------
x <- merge(stk, pa, by = "location_id"); x$rel <- as.numeric(x$date - x$event)
x <- x[x$rel >= -PRE & x$rel <= POST & (x$rel < -3 | x$rel > 7) & x$out_pm < CLEAN, ]
x$w <- cut(x$rel, WIN, labels = WLAB, include.lowest = TRUE); x <- x[!is.na(x$w), ]
x$sensor_age_y <- as.numeric(x$date - first_day[as.character(x$location_id)]) / 365.25
cnt <- aggregate(cbind(pre = rel < 0, post = rel > 0) ~ stack + location_id, x, sum); keep <- cnt[cnt$pre >= MIN_CLEAN & cnt$post >= MIN_CLEAN, ]
x <- merge(x, keep[, c("stack", "location_id")], by = c("stack", "location_id")); tre <- unique(x$stack[x$treated == 1]); ctl <- unique(x$stack[x$treated == 0]); x <- x[x$stack %in% intersect(tre, ctl), ]
say(length(unique(x$stack)), " events kept (event home and at least one control with ", MIN_CLEAN, " clean days before and after); ", nrow(x), " clean home-days")

# ---- difference-in-differences of the infiltration slope by window ---------------------------------------------------------
did <- function(d, extra = NULL, label) { if (length(unique(d$stack)) < 20) return(NULL)
  ws <- setdiff(levels(d$w), WLAB[3]); D <- sapply(ws, function(l) as.numeric(d$w == l)); colnames(D) <- paste0("w", seq_along(ws))
  X <- cbind(out = d$out_pm, D, D * d$treated, d$out_pm * D, d$out_pm * D * d$treated); colnames(X) <- c("out", paste0("lvl", seq_along(ws)), paste0("lvlT", seq_along(ws)), paste0("sl", seq_along(ws)), paste0("slT", seq_along(ws)))
  if (!is.null(extra)) X <- cbind(X, out_age = d$out_pm * d[[extra]], age = d[[extra]])
  gid <- paste(d$stack, d$location_id); dm <- function(v) v - ave(v, gid); Xd <- apply(X, 2, dm); Y <- dm(d$in_pm); keepc <- apply(Xd, 2, sd) > 0; Xd <- Xd[, keepc, drop = FALSE]
  XtXi <- solve(crossprod(Xd)); b <- as.vector(XtXi %*% crossprod(Xd, Y)); names(b) <- colnames(Xd); u <- as.vector(Y - Xd %*% b)
  S <- rowsum(Xd * u, d$stack); G <- nrow(S); V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi; se <- sqrt(diag(V)); names(se) <- colnames(Xd)
  base <- mean(tapply(seq_len(nrow(d)), d$stack, function(k) { z <- d[k, ]; z <- z[z$treated == 1 & z$w == WLAB[3], ]; if (nrow(z) < 10 || var(z$out_pm) == 0) NA else cov(z$in_pm, z$out_pm) / var(z$out_pm) }), na.rm = TRUE)
  rows <- lapply(seq_along(ws), function(j) { nm <- paste0("slT", j); if (!nm %in% names(b)) return(NULL)
    data.frame(model = label, window = ws[j], events = G, change_in_infiltration_event_vs_controls = sprintf("%.3f (%.3f to %.3f)", b[nm], b[nm] - 1.96 * se[nm], b[nm] + 1.96 * se[nm]),
               pct_of_event_homes_baseline = round(100 * b[nm] / base), p = signif(2 * pnorm(-abs(b[nm] / se[nm])), 2)) })
  out <- do.call(rbind, rows); attr(out, "base") <- base; out }
r1 <- did(x, NULL, "difference-in-differences"); r2 <- did(x, "sensor_age_y", "adjusted for indoor-sensor age")
cat("\nInfiltration in the event homes before the event (30-1 days, clean days): ", round(attr(r1, "base"), 3), "\n")
cat("\n1. Change in ordinary-day infiltration relative to the 30 days before the first smoke episode, event homes minus control homes on the same dates:\n"); print(rbind(r1, r2), row.names = FALSE)
write.csv(rbind(r1, r2), file.path(odir, "first_smoke_event_study.csv"), row.names = FALSE)

# ---- dose-response: pooled 31-365 days after, by severity of the first episode ---------------------------------------------
x$post_late <- x$rel > 30; x$sev <- cut(x$peak, c(SMOKE, 55, 100, Inf), labels = c("peak 35-55", "peak 55-100", "peak over 100"), include.lowest = TRUE)
dose <- do.call(rbind, lapply(levels(x$sev), function(s) { d <- x[x$sev == s & (x$w == WLAB[3] | x$post_late), ]; if (length(unique(d$stack)) < 20) return(NULL)
  d$post <- as.numeric(d$post_late); X <- cbind(out = d$out_pm, post = d$post, postT = d$post * d$treated, sl = d$out_pm * d$post, slT = d$out_pm * d$post * d$treated)
  gid <- paste(d$stack, d$location_id); dm <- function(v) v - ave(v, gid); Xd <- apply(X, 2, dm); Y <- dm(d$in_pm); XtXi <- solve(crossprod(Xd)); b <- as.vector(XtXi %*% crossprod(Xd, Y)); u <- as.vector(Y - Xd %*% b)
  S <- rowsum(Xd * u, d$stack); G <- nrow(S); V <- XtXi %*% (crossprod(S) * G / (G - 1)) %*% XtXi; se <- sqrt(diag(V))
  data.frame(first_episode = s, events = G, change_in_infiltration_31_365_days_after = sprintf("%.3f (%.3f to %.3f)", b[5], b[5] - 1.96 * se[5], b[5] + 1.96 * se[5]), p = signif(2 * pnorm(-abs(b[5] / se[5])), 2)) }))
cat("\n2. Dose-response: change 31-365 days after, by the peak of the first episode (event minus controls):\n"); if (!is.null(dose)) print(dose, row.names = FALSE) else cat("   too few events\n")
if (!is.null(dose)) write.csv(dose, file.path(odir, "first_smoke_dose.csv"), row.names = FALSE)

# ---- balance -------------------------------------------------------------------------------------------------------------
bal <- do.call(rbind, lapply(c(1, 0), function(t) { z <- x[x$treated == t, ]
  data.frame(homes = if (t == 1) "event homes" else "control homes", home_events = nrow(unique(z[, c("stack", "location_id")])), median_sensor_age_at_event_y = round(median(tapply(z$sensor_age_y - z$rel / 365.25, paste(z$stack, z$location_id), median)), 2),
             median_outdoor_clean_days = round(median(z$out_pm), 1), median_indoor_clean_days = round(median(z$in_pm), 1), median_km_to_event_home = if (t == 1) 0 else NA) }))
cat("\n3. Event and control homes:\n"); print(bal, row.names = FALSE); write.csv(bal, file.path(odir, "first_smoke_balance.csv"), row.names = FALSE)
say("done. Files in ", odir); options(op)
