# 45_street_view_vision_model.R
# Code the Street View photos (script 43) automatically with a vision-language model that runs on this computer
# (Ollama). The photos never leave the computer.
#
# For each home the model is shown its three photos (photo 1 faces the home). It first describes the building in
# words (which makes small details such as shutters more likely to be noticed), then answers 10 questions from the
# hand-coding sheet (script 44; window type is left out because it cannot be judged reliably from the street).
# Ollama is told to reply only with the allowed answers. Settings are fixed (temperature 0, fixed seed).
# Homes whose panorama was not taken by Google (often the inside of a business) are left out.
# Each model's answers go to their own file, so models can be compared.
# A small check file (sample/pilot_check.csv: 9 homes whose photos were inspected by eye on 13 Dec 2026) gives an
# immediate accuracy check for the test run.
# Once some homes in the hand-coding sample are filled in (sample/coding_sheet_coder1.csv), the script also reports
# how often the model agrees with the person, feature by feature.
#
# Before running:
#   1. Ollama is open (its icon is in the menu bar).
#   2. In Terminal, download the model once (about 21 GB):   ollama pull qwen2.5vl:32b
# First run: leave MAX_HOMES at 10 to check it works and how long a home takes; then set it to Inf.
# The script can be stopped and restarted; homes already done are kept.
#
# Inputs : street_view_google/{home_panorama.csv, img/} (43), street_view_google/sample/coding_sheet_coder1.csv (44, optional)
# Outputs: data/derived/street_view_google/model_coding_<model>.csv   one row per home (stays on this computer)
#          data/derived/street_view_google/model_vs_person.csv     agreement with the hand-coding (aggregate)
#          data/derived/street_view_google/model_summary.csv       share of homes with each answer, by region (aggregate)
# Needs jsonlite.

suppressPackageStartupMessages(library(jsonlite))
root <- path.expand("~/Downloads/AirGradient")
gdir <- file.path(root, "data", "derived", "street_view_google"); idir <- file.path(gdir, "img")
op <- options(width = 200)
MODEL     <- "qwen2.5vl:32b"
OLLAMA    <- "http://localhost:11434"
MAX_HOMES <- 50        # 50 = the homes Claude coded (run first); 200 = the whole sample; Inf = every home
out_f <- file.path(gdir, paste0("model_coding_", gsub("[^A-Za-z0-9.]+", "_", MODEL), "_v2.csv"))   # v2 = questions as revised on 14 Dec 2026

GATE <- c("yes", "no")     # asked first; if "no", nothing else is asked and every feature is "unclear"
CB <- list(
  building_type        = c("detached house", "semi-detached or terrace", "low-rise apartments (2-4 storeys)", "mid/high-rise apartments (5+ storeys)", "other or unclear"),
  storeys              = c("1", "2", "3", "4", "5+", "unclear"),
  balcony              = c("yes", "no", "unclear"),
  ac_equipment         = c("yes", "no", "unclear"),
  shutters_or_awnings  = c("external shutters or roller blinds", "awnings", "none", "unclear"))
FEAT <- names(CB)
QUESTION <- c(
  building_type        = "What kind of residential building is the building in the centre of photo 1?",
  storeys              = "How many storeys above ground does that building have? Count rows of windows from the ground up, including the ground floor, in all three photos. If the top of the building is out of the picture, count what you can see.",
  balcony              = "Does that building have balconies? A fire escape is not a balcony.",
  ac_equipment         = "Is any air-conditioning equipment visible on that building: a unit in a window or through a wall, or an outdoor unit (a box with a fan grille) on a wall, balcony, roof or the ground beside it?",
  shutters_or_awnings  = "Does that building have working external shading on its windows: shutters that can close over a window, external roller blinds (a slatted blind lowered over the outside of a window, or a box above the window that holds one), or awnings? Answer 'none' if the windows are bare. These do not count: decorative fixed panels beside a window that are too narrow to cover it, window frames, decorative timber, cladding panels, ventilation louvres, and blinds or curtains inside the glass.")

intro <- paste0(
  "You are coding building features for an indoor air-quality study. You are shown three street-level photos taken from the ",
  "same spot. Photo 1 faces the building of interest, which is near the centre of photo 1. Photos 2 and 3 are turned 35 ",
  "degrees left and right and may show more of the same building. Look only at the building of interest, not at its neighbours.")
gate_prompt <- paste0(intro, "\n\nFirst decide whether this building can be coded at all. Answer 'no' if any of these is true: the photos ",
  "are taken indoors; there is no building near the centre of photo 1 (for example an empty plot, a field, a car park or a road); the ",
  "building is almost entirely hidden by trees, hedges, fences or walls; only a blank wall with no windows is seen; or the building is ",
  "so far away that its windows cannot be made out. Otherwise answer 'yes'.")
gate_schema <- list(type = "object", properties = list(home_seen = list(type = "string", enum = GATE)), required = list("home_seen"))
prompt1 <- paste0(intro, "\n\nDescribe the building of interest in plain words, in this order: (1) how well it can be seen; (2) what kind of ",
  "building it is and whether it shares walls with neighbours; (3) the number of rows of windows from the ground up; (4) the windows, and ",
  "anything on or over them: hinged shutters, roller blinds or the boxes that hold them, awnings, air-conditioning units; (5) balconies; ",
  "(6) any air-conditioning equipment on walls, balconies, ground or roof. ",
  "Say 'cannot tell' where you cannot see. Do not describe people, vehicles, signs or anything readable.")
prompt2 <- function(desc) paste0(intro, "\n\nYour own description of the building:\n", desc,
  "\n\nNow answer every question with exactly one of the allowed answers, using the photos and your description. If you cannot see ",
  "enough to answer, choose 'unclear' (or 'other or unclear'); do not guess.\n\n",
  paste(sprintf("%s: %s Allowed answers: %s.", FEAT, QUESTION[FEAT], sapply(CB, function(a) paste0("'", a, "'", collapse = ", "))), collapse = "\n"))
schema <- list(type = "object", properties = setNames(lapply(FEAT, function(v) list(type = "string", enum = CB[[v]])), FEAT), required = FEAT)

# ---- check Ollama and the model -------------------------------------------------------------------------
curl <- function(args) suppressWarnings(system2("curl", args, stdout = TRUE, stderr = TRUE))
tags <- curl(c("-sS", "--max-time", "10", paste0(OLLAMA, "/api/tags")))
if (!any(grepl("models", tags))) stop("Ollama is not answering at ", OLLAMA, ". Open the Ollama app (it should appear in the menu bar) and run this again.")
have <- tryCatch(fromJSON(paste(tags, collapse = ""))$models$name, error = function(e) character(0))
if (!MODEL %in% have) stop("The model ", MODEL, " is not downloaded yet. In Terminal run:  ollama pull ", MODEL,
                           if (length(have)) paste0("\n(Models you have: ", paste(have, collapse = ", "), ")"))

# ---- homes to code --------------------------------------------------------------------------------------
p <- read.csv(file.path(gdir, "home_panorama.csv"), stringsAsFactors = FALSE)
p <- p[p$found & p$n_photos > 0, ]
google <- sapply(p$location_id, function(id) { f <- file.path(gdir, "metadata", paste0(id, ".json"))
  j <- if (file.exists(f)) tryCatch(fromJSON(f), error = function(e) NULL) else NULL; !is.null(j$copyright) && grepl("Google", j$copyright) })
cat(sum(!google), "homes left out because their panorama was not taken by Google (often indoors)\n"); p <- p[google, ]
s1 <- file.path(gdir, "sample", "coding_sheet_coder1.csv")
samp <- if (file.exists(s1)) read.csv(s1, stringsAsFactors = FALSE, colClasses = "character") else NULL
if (!is.null(samp)) p <- p[order(!as.character(p$location_id) %in% samp$location_id, p$location_id), ]   # the hand-coding sample first
done <- if (file.exists(out_f)) read.csv(out_f, stringsAsFactors = FALSE)$location_id else integer(0)
todo <- p[!p$location_id %in% done, ]
pcf <- file.path(gdir, "sample", "pilot_check.csv")
clf <- file.path(gdir, "sample", "coding_sheet_claude.csv"); if (file.exists(clf)) pcf <- clf
if (file.exists(pcf)) { first <- read.csv(pcf, colClasses = "character")$location_id; todo <- todo[order(!as.character(todo$location_id) %in% first), ] }   # the checked homes first
if (is.finite(MAX_HOMES)) todo <- head(todo, max(0, MAX_HOMES - length(done)))
cat(nrow(p), "homes with photos;", length(done), "already coded;", nrow(todo), "to code in this run\n")

call <- function(prompt, imgs, format = NULL) {
  body <- list(model = MODEL, prompt = prompt, images = imgs, stream = FALSE, options = list(temperature = 0, seed = 1, num_predict = 600))
  if (!is.null(format)) body$format <- format
  bf <- tempfile(fileext = ".json"); writeLines(toJSON(body, auto_unbox = TRUE), bf); on.exit(unlink(bf))
  r <- curl(c("-sS", "--max-time", "900", "-H", shQuote("Content-Type: application/json"), "-d", paste0("@", shQuote(bf)), paste0(OLLAMA, "/api/generate")))
  j <- tryCatch(fromJSON(paste(r, collapse = "")), error = function(e) NULL)
  if (is.null(j) || !is.null(j$error)) return(list(error = if (is.null(j)) paste(r, collapse = " ") else j$error))
  j$response }
ask <- function(id) {
  files <- sort(list.files(idir, paste0("^", id, "_[0-9]+\\.jpg$"), full.names = TRUE))
  imgs <- lapply(files, function(f) base64_enc(readBin(f, "raw", file.size(f))))
  g <- call(gate_prompt, imgs, gate_schema); if (is.list(g)) return(g)
  g <- tryCatch(fromJSON(g)$home_seen, error = function(e) NULL); if (is.null(g) || !g %in% GATE) return(list(error = "unreadable answer to the first question"))
  if (g == "no") return(c(list(home_seen = "no"), setNames(lapply(FEAT, function(v) tail(CB[[v]], 1)), FEAT)))
  desc <- call(prompt1, imgs); if (is.list(desc)) return(desc)
  r <- call(prompt2(desc), imgs, schema); if (is.list(r)) return(r)
  a <- tryCatch(fromJSON(r), error = function(e) NULL)
  if (is.null(a)) return(list(error = paste("unreadable answer:", substr(r, 1, 200))))
  a$home_seen <- "yes"; a }

t0 <- Sys.time(); n_err <- 0
for (i in seq_len(nrow(todo))) {
  id <- todo$location_id[i]; a <- ask(id)
  if (!is.null(a$error)) { n_err <- n_err + 1; message("  home ", id, ": ", a$error); if (n_err >= 5 && i == n_err) stop("The first five homes all failed; see the messages above."); next }
  row <- data.frame(location_id = id, region = todo$rgroup[i], model = MODEL, home_seen = a$home_seen,
                    as.list(sapply(FEAT, function(v) { x <- a[[v]]; if (is.null(x) || !x %in% CB[[v]]) NA_character_ else x })), stringsAsFactors = FALSE)
  write.table(row, out_f, sep = ",", append = file.exists(out_f), col.names = !file.exists(out_f), row.names = FALSE, qmethod = "double")
  if (i == 1 || i %% 25 == 0 || i == nrow(todo)) { el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    cat(sprintf("  %d of %d homes, %.0f s per home, about %.1f h left\n", i, nrow(todo), el / i, el / i * (nrow(todo) - i) / 3600)) }
}
if (!file.exists(out_f)) stop("nothing was coded")
m <- read.csv(out_f, stringsAsFactors = FALSE, colClasses = "character")
cat("\n", nrow(m), "homes coded in total\n")

# ---- quick check against the 9 homes inspected by eye --------------------------------------------------
pc <- file.path(gdir, "sample", "pilot_check.csv")
if (FALSE && file.exists(pc)) { k <- read.csv(pc, stringsAsFactors = FALSE, colClasses = "character", na.strings = ""); x <- merge(k, m, by = "location_id", suffixes = c("_seen", "_model"))
  if (nrow(x) > 0) { chk <- do.call(rbind, lapply(intersect(FEAT, names(k)), function(v) { a <- x[[paste0(v, "_seen")]]; b <- x[[paste0(v, "_model")]]; ok <- !is.na(a)
      if (!any(ok)) NULL else data.frame(feature = v, homes_checked = sum(ok), model_correct = sum(a[ok] == b[ok]),
        model_wrong = paste(sprintf("row %s: said '%s', is '%s'", x$row[ok][a[ok] != b[ok]], b[ok][a[ok] != b[ok]], a[ok][a[ok] != b[ok]]), collapse = "; ")) }))
    cat("\nCheck against", nrow(x), "homes inspected by eye:\n"); print(chk, row.names = FALSE, right = FALSE) } }

# ---- summary by region (aggregate) ----------------------------------------------------------------------
sm <- do.call(rbind, lapply(FEAT, function(v) do.call(rbind, lapply(split(m, m$region), function(z) {
  tb <- table(factor(z[[v]], CB[[v]])); data.frame(region = z$region[1], feature = v, answer = names(tb), homes = as.integer(tb), pct = round(100 * as.numeric(tb) / nrow(z))) }))))
if (nrow(m) >= 10) { cat("\nShare of homes with each answer (features where 'yes' applies):\n")
  print(reshape(sm[sm$answer %in% c("yes", "external shutters or roller blinds"), c("region", "feature", "pct")], idvar = "feature", timevar = "region", direction = "wide"), row.names = FALSE) }
write.csv(sm[sm$homes >= 5 | sm$homes == 0, ], file.path(gdir, "model_summary.csv"), row.names = FALSE)

# ---- agreement with the hand-coding --------------------------------------------------------------------
agree <- function(samp, label, outfile) {    # each feature is scored on the homes where it has been coded
  FEAT <- c("home_seen", FEAT); for (v in setdiff(FEAT, names(samp))) samp[[v]] <- ""
  x <- merge(samp, m, by = "location_id", suffixes = c("_person", "_model"))
  kappa <- function(a, b) { l <- union(a, b); t <- table(factor(a, l), factor(b, l)) / length(a); pe <- sum(rowSums(t) * colSums(t)); if (pe == 1) NA else (sum(diag(t)) - pe) / (1 - pe) }
  unc <- c("unclear", "other or unclear")
  ag <- do.call(rbind, lapply(FEAT, function(v) { a <- trimws(x[[paste0(v, "_person")]]); b <- x[[paste0(v, "_model")]]; ok <- nzchar(a) & !is.na(b)
    if (sum(ok) < 10) return(NULL); a <- a[ok]; b <- b[ok]; sure <- !a %in% unc & !b %in% unc
    data.frame(feature = v, homes = length(a), pct_agree = round(100 * mean(a == b)), kappa = round(kappa(a, b), 2),
               pct_agree_both_sure = if (any(sure)) round(100 * mean(a[sure] == b[sure])) else NA,
               person_unclear_pct = round(100 * mean(a %in% unc)), model_unclear_pct = round(100 * mean(b %in% unc))) }))
  if (is.null(ag)) cat("\n", label, ": agreement is reported for each feature once it is coded for at least 10 homes.\n", sep = "") else {
    cat("\nModel versus ", label, " (kappa above 0.6 is usually called substantial):\n", sep = ""); print(ag, row.names = FALSE)
    write.csv(ag, file.path(gdir, outfile), row.names = FALSE)
    ex <- do.call(rbind, lapply(FEAT, function(v) { a <- trimws(x[[paste0(v, "_person")]]); b <- x[[paste0(v, "_model")]]; k <- nzchar(a) & !is.na(b) & a != b
      if (any(k)) data.frame(row = x$row[k], feature = v, person = a[k], model = b[k]) }))
    if (!is.null(ex)) { cat("\nDisagreements (look at these rows' photos to see who is right):\n"); print(ex[order(ex$feature, ex$row), ], row.names = FALSE) } }
  invisible(x) }
if (!is.null(samp)) agree(samp, "person", "model_vs_person.csv")
cl <- file.path(gdir, "sample", "coding_sheet_claude.csv")       # 50 homes coded from the photos by Claude (an AI), not a person
if (file.exists(cl)) { k <- read.csv(cl, stringsAsFactors = FALSE, colClasses = "character"); x <- agree(k, "Claude's coding of 50 homes", "model_vs_claude.csv")
  sure <- k[k$confident == "yes", ]; if (nrow(sure) >= 10) { cat("\n--- the same, only homes Claude was confident about ---"); sink(tempfile()); z <- agree(sure, "x", "model_vs_claude_confident.csv"); sink()
    print(read.csv(file.path(gdir, "model_vs_claude_confident.csv")), row.names = FALSE) } }
options(op)
