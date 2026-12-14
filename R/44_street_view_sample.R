# 44_street_view_sample.R
# Pick a random sample of homes for hand-coding the Street View photos (script 43), and later check agreement
# between two coders.
#
# Sample: N_PER_REGION homes in each region, split across building types (from script 40) in proportion to how
# common each type is, with at least MIN_PER_TYPE homes of each type where that many exist. Only homes whose
# photos show the home's direction from 25 m or closer are eligible (so the building is large enough to code).
# N_SECOND of the sampled homes (half in each region) are also put on a sheet for a second coder, in a different
# order, so the two coders work independently.
#
# Run once to make the sheets. The sheets are never overwritten, so running again after coding only reports
# progress and, once both coders are done, agreement (percent agreement and Cohen's kappa for each feature).
#
# Inputs : street_view_google/{home_panorama.csv, img/} (43), buildings/home_building.csv (40)
# Outputs: data/derived/street_view_google/sample/
#            coding_sheet_coder1.csv   one row per sampled home (fill this in)
#            coding_sheet_coder2.csv   the second-coder homes, different order
#            codebook.csv              allowed answers for each feature
#            img/<row>_<location_id>_<view>.jpg   copies of the photos, numbered in the order of coder 1's sheet
#            agreement.csv             written once both coders have finished (aggregate; safe to share)
# All stay on this computer.

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")
gdir <- file.path(rdir, "street_view_google"); sdir <- file.path(gdir, "sample"); simg <- file.path(sdir, "img")
dir.create(simg, recursive = TRUE, showWarnings = FALSE)
op <- options(width = 200)
N_PER_REGION <- 100; MIN_PER_TYPE <- 10; N_SECOND <- 50; MAX_DIST <- 25; SEED <- 2026
REG <- c("North America", "Europe")
s1 <- file.path(sdir, "coding_sheet_coder1.csv"); s2 <- file.path(sdir, "coding_sheet_coder2.csv")

CB <- list(
  home_visible         = c("yes", "partly", "no"),
  building_type        = c("detached house", "semi-detached or terrace", "low-rise apartments (2-4 storeys)", "mid/high-rise apartments (5+ storeys)", "other or unclear"),
  storeys              = c("1", "2", "3", "4", "5+", "unclear"),
  window_share         = c("low (under ~15% of facade)", "medium (~15-30%)", "high (over ~30%)", "unclear"),
  window_type          = c("sliding", "hung (up-down)", "casement or tilt-turn", "mostly fixed", "mixed or unclear"),
  window_ac_unit       = c("yes", "no", "unclear"),
  condenser_visible    = c("yes", "no", "unclear"),
  shutters_or_awnings  = c("external shutters or roller blinds", "awnings", "none", "unclear"),
  balcony              = c("yes", "no", "unclear"),
  trees_shading_facade = c("none", "some", "substantial", "unclear"),
  visible_damage       = c("yes", "no", "unclear"))
FEAT <- names(CB)

if (!file.exists(s1)) {
  # ---- make the sample -------------------------------------------------------------------------------
  p <- read.csv(file.path(gdir, "home_panorama.csv"), stringsAsFactors = FALSE)
  p <- p[p$found & p$n_photos > 0 & !is.na(p$dist_m) & p$dist_m <= MAX_DIST, ]
  b <- read.csv(file.path(rdir, "buildings", "home_building.csv"), stringsAsFactors = FALSE)
  b$attached <- as.logical(b$attached)
  b$type <- ifelse(is.na(b$own_dist_m) | is.na(b$area_m2), "unknown (no footprint found)",
            ifelse(b$area_m2 >= 1000, "large building (1,000 m2 or more)", ifelse(b$attached %in% TRUE, "attached, under 1,000 m2", "detached, under 1,000 m2")))
  p$type <- b$type[match(p$location_id, b$location_id)]; p$type[is.na(p$type)] <- "unknown (no footprint found)"
  cat("Homes eligible (photo within", MAX_DIST, "m):\n"); print(table(p$rgroup, p$type))
  set.seed(SEED)
  pick <- do.call(rbind, lapply(REG, function(r) { w <- p[p$rgroup == r, ]; n <- table(w$type)
    k <- pmin(n, pmax(MIN_PER_TYPE, round(N_PER_REGION * n / sum(n))))
    while (sum(k) > N_PER_REGION) { j <- which.max(k - MIN_PER_TYPE * (k > MIN_PER_TYPE)); k[j] <- k[j] - 1 }   # trim the largest groups
    while (sum(k) < N_PER_REGION && any(k < n)) { j <- which.max((n - k) / n); k[j] <- k[j] + 1 }
    do.call(rbind, lapply(names(k), function(t) { x <- w[w$type == t, ]; x[sample(nrow(x), k[[t]]), ] })) }))
  pick <- pick[sample(nrow(pick)), ]                                  # mix regions and types in the coding order
  pick$row <- sprintf("%03d", seq_len(nrow(pick)))
  for (i in seq_len(nrow(pick))) for (f in list.files(file.path(gdir, "img"), paste0("^", pick$location_id[i], "_[0-9]+\\.jpg$")))
    file.copy(file.path(gdir, "img", f), file.path(simg, paste0(pick$row[i], "_", f)), overwrite = FALSE)
  sheet <- data.frame(row = pick$row, location_id = pick$location_id, region = pick$rgroup, footprint_type = pick$type,
                      photo_date = pick$photo_date, camera_distance_m = round(pick$dist_m), stringsAsFactors = FALSE)
  for (v in c(FEAT, "notes")) sheet[[v]] <- ""
  write.csv(sheet, s1, row.names = FALSE)
  sec <- unlist(lapply(REG, function(r) { x <- sheet$row[sheet$region == r]; sample(x, min(length(x), N_SECOND / 2)) }))
  sh2 <- sheet[sheet$row %in% sec, ]; sh2 <- sh2[sample(nrow(sh2)), ]
  write.csv(sh2, s2, row.names = FALSE)
  cb <- data.frame(feature = FEAT, allowed_answers = sapply(CB, paste, collapse = " | "), stringsAsFactors = FALSE)
  cb <- rbind(cb, data.frame(feature = "notes", allowed_answers = "free text (do not write addresses, names, or anything readable from signs)"))
  write.csv(cb, file.path(sdir, "codebook.csv"), row.names = FALSE)
  cat("\nSample by region and footprint type:\n"); print(table(sheet$region, sheet$footprint_type))
  cat("\n", nrow(sheet), "homes for coder 1,", nrow(sh2), "for coder 2;", length(list.files(simg)), "photos copied to", simg, "\n")
  cat("Photo _1 faces the home; _2 and _3 are turned 35 degrees either side. Answers must match codebook.csv exactly.\n")
} else {
  # ---- progress and agreement ------------------------------------------------------------------------
  rd <- function(f) read.csv(f, stringsAsFactors = FALSE, colClasses = "character", na.strings = character(0))
  a <- rd(s1); b2 <- rd(s2)
  done <- function(x) rowSums(sapply(FEAT, function(v) nzchar(trimws(x[[v]])))) == length(FEAT)
  cat("Coder 1:", sum(done(a)), "of", nrow(a), "homes complete;  coder 2:", sum(done(b2)), "of", nrow(b2), "\n")
  bad <- do.call(rbind, lapply(list(coder1 = a, coder2 = b2), function(x) do.call(rbind, lapply(FEAT, function(v) {
    z <- trimws(x[[v]]); k <- nzchar(z) & !z %in% CB[[v]]; if (any(k)) data.frame(row = x$row[k], feature = v, answer = z[k]) }))))
  if (!is.null(bad) && nrow(bad)) { cat("\nAnswers not in the codebook (fix these):\n"); print(bad, row.names = FALSE) }
  if (all(done(b2))) {
    m <- merge(a, b2, by = "row", suffixes = c("_1", "_2")); m <- m[done(setNames(m[paste0(FEAT, "_1")], FEAT)), ]
    kappa <- function(x, y) { l <- union(x, y); t <- table(factor(x, l), factor(y, l)) / length(x); po <- sum(diag(t)); pe <- sum(rowSums(t) * colSums(t))
      if (pe == 1) NA else (po - pe) / (1 - pe) }
    ag <- do.call(rbind, lapply(FEAT, function(v) { x <- trimws(m[[paste0(v, "_1")]]); y <- trimws(m[[paste0(v, "_2")]])
      sure <- x != "unclear" & y != "unclear"
      data.frame(feature = v, homes = length(x), pct_agree = round(100 * mean(x == y)), kappa = round(kappa(x, y), 2),
                 pct_agree_both_sure = if (any(sure)) round(100 * mean(x[sure] == y[sure])) else NA, pct_unclear = round(100 * mean(c(x, y) %in% c("unclear", "other or unclear", "mixed or unclear")))) }))
    cat("\nAgreement between coders (kappa above 0.6 is usually called substantial):\n"); print(ag, row.names = FALSE)
    write.csv(ag, file.path(sdir, "agreement.csv"), row.names = FALSE)
  } else cat("Agreement is reported once coder 2 has finished all rows.\n")
}
options(op)
