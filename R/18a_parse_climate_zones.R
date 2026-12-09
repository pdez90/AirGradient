# =============================================================================
# Parse the PNNL county climate-zone table (Building America + IECC 2021) into a CSV
#
# Input : data/raw/pnnl_climate_zones_2021.pdf  (PNNL-32722, OSTI 1893981)
# Output: data/derived/climate/county_climate_zones_2021.csv
#         state, county, ba_zone, iecc_zone, moisture, iecc_code
# Needs the pdftotext command (poppler; on a Mac: brew install poppler). Counties whose
# zone changed in 2021 are printed old->new (e.g. 6->5, Very Cold->Marine): the new value
# is kept. The District of Columbia row wraps over two lines in the PDF and is added by hand.
# Run before 18_site_characterization.R:  Rscript 18a_parse_climate_zones.R
# =============================================================================

root <- path.expand(Sys.getenv("AG_ROOT", "~/Downloads/AirGradient"))
pdf <- file.path(root, "data", "raw", "pnnl_climate_zones_2021.pdf")
txt <- system2("pdftotext", c("-layout", shQuote(pdf), "-"), stdout = TRUE)
Encoding(txt) <- "UTF-8"                                  # pdftotext writes UTF-8
txt <- gsub("\u2010", "-", txt)

A <- "\u2192"
ba <- "((?i:Hot-Humid|Mixed-Humid|Hot-Dry|Mixed-Dry|Very Cold|Cold|Subarctic|Marine))"
pat <- paste0("\\b([A-Z]{2})\\s+([A-Za-z.'(),\\- ]+?)\\s{2,}", ba, "(?:", A, ba, ")?\\s+([1-8])(?:", A,
              "([1-8]))?\\s+(A|B|C|NONE)(?:", A, "(A|B|C|NONE))?\\b")
states <- strsplit("AL AK AZ AR CA CO CT DE DC FL GA HI ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH NJ NM NY NC ND OH OK OR PA RI SC SD TN TX UT VT VA WA WV WI WY", " ")[[1]]
cap <- function(x) paste(vapply(strsplit(x, "-")[[1]], function(w) paste0(toupper(substr(w, 1, 1)), tolower(substring(w, 2))), ""), collapse = "-")

rows <- list()
for (line in txt) {
  if (grepl("Previous|Updated", line)) next
  ms <- regmatches(line, gregexpr(pat, line, perl = TRUE))[[1]]
  for (m in ms) {
    g <- regmatches(m, regexec(pat, m, perl = TRUE))[[1]][-1]   # st, county, bz0, bz1, z0, z1, mo0, mo1
    st <- g[1]; if (!st %in% states) next
    bz <- if (nzchar(g[4])) g[4] else g[3]; z <- if (nzchar(g[6])) g[6] else g[5]; mo <- if (nzchar(g[8])) g[8] else g[7]
    rows[[paste(st, trimws(g[2]), sep = "|")]] <- c(st, trimws(g[2]), sub("Very cold", "Very Cold", cap(bz)), z, if (mo == "NONE") "" else mo)
  }
}
rows[["DC|District of"]] <- NULL
rows[["DC|District of Columbia"]] <- c("DC", "District of Columbia", "Mixed-Humid", "4", "A")
out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
names(out) <- c("state", "county", "ba_zone", "iecc_zone", "moisture")
out$iecc_code <- paste0(out$iecc_zone, out$moisture)
out <- out[order(out$state, out$county, method = "radix"), ]
odir <- file.path(root, "data", "derived", "climate"); dir.create(odir, recursive = TRUE, showWarnings = FALSE)
write.csv(out, file.path(odir, "county_climate_zones_2021.csv"), row.names = FALSE)
cat(nrow(out), "counties;", length(unique(out$state)), "states\n")
