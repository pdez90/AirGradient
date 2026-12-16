# =============================================================================
# Temperature dependence of infiltration by building type
#
# The floor on which a monitor sits is unknown, and the building model applies the height of the
# whole building to every dwelling. This script asks whether apartment blocks differ from houses
# and small buildings in (a) the change in infiltration between days below 10 C and days at 20 C
# or more and (b) the error of the building model at 20 C or more, in Europe and the United States.
#
# Building type follows script 72: apartment block = matched footprint of 1,000 m2 or more;
# house or small building = matched footprint under 1,000 m2. Storeys follow script 52:
# max(1, round((height - 0.5) / 2.5)), from the footprint dataset of script 40.
# Inputs : data/derived/airexchange/temperature_per_home_slopes.csv (script 89)
#          data/derived/buildings/home_building.csv (script 40)
# Output : data/derived/airexchange/building_type_temperature.csv, building_type_storeys.csv
# Run    : Rscript R/103_building_type_temperature.R > R/log_103.txt 2>&1
# =============================================================================
root <- Sys.getenv("AG_ROOT", path.expand("~/Downloads/AirGradient"))
rdir <- file.path(root, "data", "derived"); odir <- file.path(rdir, "airexchange")
MIN_N <- 5

b <- read.csv(file.path(rdir, "buildings", "home_building.csv"), stringsAsFactors = FALSE)[, c("location_id", "own_dist_m", "area_m2", "height_m")]
b$type <- ifelse(is.na(b$own_dist_m) | !is.finite(b$area_m2), "no building matched",
                 ifelse(b$area_m2 >= 1000, "apartment block (footprint 1,000 m2 or more)", "house or small building"))
b$storeys <- pmax(1, round((b$height_m - 0.5) / 2.5))
s <- read.csv(file.path(odir, "temperature_per_home_slopes.csv"), stringsAsFactors = FALSE)
s <- merge(s, b[, c("location_id", "type", "storeys")], by = "location_id", all.x = TRUE); s$type[is.na(s$type)] <- "no building matched"

ci <- function(x) { x <- x[is.finite(x)]; n <- length(x); if (n < MIN_N) return(NA_character_)
  m <- mean(x); h <- qt(0.975, n - 1) * sd(x) / sqrt(n); sprintf("%+.3f (%.3f to %.3f)", m, m - h, m + h) }
nn <- function(x) sum(is.finite(x))
md <- function(x) if (nn(x) >= MIN_N) round(median(x, na.rm = TRUE), 3) else NA
wide <- function(x, id) { w <- reshape(x[x$range %in% c("below 10", "20 or more"), c(id, "range", "b", "pred")], idvar = id, timevar = "range", direction = "wide")
  w$change <- w[["b.20 or more"]] - w[["b.below 10"]]; w$bias20 <- w[["pred.20 or more"]] - w[["b.20 or more"]]; w }
types <- c("apartment block (footprint 1,000 m2 or more)", "house or small building")

out <- NULL
for (e in unique(s$estimator)) {
  w <- wide(s[s$estimator == e, ], c("location_id", "area", "type"))
  for (a in c("Europe", "United States")) {
    for (t in types) { k <- w$area == a & w$type == t
      out <- rbind(out, data.frame(estimator = e, area = a, building = t, homes_with_both_ranges = nn(w$change[k]), median_below_10 = md(w[["b.below 10"]][k]),
        median_20_or_more = md(w[["b.20 or more"]][k]), change_below_10_to_20_or_more = ci(w$change[k]), homes_at_20_or_more = nn(w$bias20[k]),
        model_bias_at_20_or_more = ci(w$bias20[k]), apartment_minus_house_change = NA_character_, p = NA_real_)) }
    k <- w$area == a & w$type %in% types & is.finite(w$change)
    if (all(table(factor(w$type[k], types)) >= MIN_N)) { tt <- t.test(w$change[k & w$type == types[1]], w$change[k & w$type == types[2]])
      out$apartment_minus_house_change[nrow(out) - 1] <- sprintf("%+.3f (%.3f to %.3f)", tt$estimate[1] - tt$estimate[2], tt$conf.int[1], tt$conf.int[2]); out$p[nrow(out) - 1] <- signif(tt$p.value, 2) }
  }
}
cat("1. Change in infiltration factor between days below 10 C and days at 20 C or more, and model bias (modelled minus sensor-derived) at 20 C or more, by building type:\n")
print(out, row.names = FALSE); write.csv(out, file.path(odir, "building_type_temperature.csv"), row.names = FALSE)

st <- NULL
for (e in c("EPA-corrected, all homes", "raw")) {
  w <- wide(s[s$estimator == e & is.finite(s$storeys), ], c("location_id", "area", "storeys"))
  w$group <- cut(w$storeys, c(0, 2, 3, Inf), labels = c("1-2 storeys", "3 storeys", "4 or more storeys"))
  for (a in c("Europe", "United States")) for (g in levels(w$group)) { k <- w$area == a & w$group == g
    st <- rbind(st, data.frame(estimator = e, area = a, building_height = g, homes = nn(w$change[k]), change_below_10_to_20_or_more = ci(w$change[k]))) }
}
cat("\n2. The same change by number of storeys of the matched building (height known):\n"); print(st, row.names = FALSE)
write.csv(st, file.path(odir, "building_type_storeys.csv"), row.names = FALSE)
cat("\nFiles in", odir, "\n")
