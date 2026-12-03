# =============================================================================
# AirGradient sensors near BEACO2N nodes (Berkeley Environmental Air-quality
# & CO2 Network; https://beacon.berkeley.edu)
#
# BEACO2N nodes measure CO2 (NDIR, with drift correction: QC level 1a/2),
# CO and O3 (electrochemical; some nodes also NO/NO2) and PM2.5 (Plantower),
# hourly. Check the node download for which gases each node reports.
# This script pulls the public node list and finds AirGradient sites nearby.
# Output: R/ag_beaco2n_nearest.csv and a console summary. Base R only.
# =============================================================================

root <- path.expand("~/Downloads/AirGradient")
rdir <- file.path(root, "data", "derived")   # datasets (scripts live in R/)

nodes <- read.csv("https://beacon.berkeley.edu/get_latest_nodes/csv/",
                  stringsAsFactors = FALSE, check.names = FALSE)
write.csv(nodes, file.path(rdir, "beaco2n_nodes.csv"), row.names = FALSE)
nodes$last <- as.POSIXct(nodes$datetime, tz = "UTC")
nodes <- subset(nodes, !is.na(lat) & !is.na(lng))
cat("BEACO2N nodes:", nrow(nodes), "| reporting since 2023:",
    sum(nodes$last >= as.POSIXct("2023-01-01", tz = "UTC"), na.rm = TRUE), "\n")

ag <- read.csv(file.path(rdir, "ag_sites.csv"), stringsAsFactors = FALSE)
ag <- subset(ag, !is.na(lat) & abs(lat) <= 90 & abs(lon) <= 180)

hav_m <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 +
       cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371000 * asin(pmin(1, sqrt(a)))
}

act <- subset(nodes, last >= as.POSIXct("2023-01-01", tz = "UTC"))
res <- do.call(rbind, lapply(seq_len(nrow(ag)), function(i) {
  d <- hav_m(ag$lat[i], ag$lon[i], act$lat, act$lng)
  j <- which.min(d)
  data.frame(beaco2n_m = d[j], beaco2n_id = act$id[j],
             beaco2n_node = act$node_name[j], beaco2n_name = act$node_name_long[j],
             beaco2n_deployed = act$deployed[j], beaco2n_last = act$datetime[j],
             beaco2n_groups = act$groups[j])
}))
out <- cbind(ag, res)
out <- out[order(out$beaco2n_m), ]
write.csv(out, file.path(rdir, "ag_beaco2n_nearest.csv"), row.names = FALSE)

bands <- c(0, 100, 500, 1000, 2000, 5000, Inf)
lab   <- c("<=100 m", "100-500 m", "0.5-1 km", "1-2 km", "2-5 km", ">5 km")
out$band <- cut(out$beaco2n_m, bands, lab, include.lowest = TRUE)
cat("\nAirGradient sites by distance to nearest active BEACO2N node:\n")
print(addmargins(table(out$band, out$location_type)))

cat("\nAirGradient sites within 2 km of a BEACO2N node:\n")
close <- subset(out, beaco2n_m <= 2000)
print(data.frame(ag_id = close$location_id, ag_name = substr(close$location_name, 1, 28),
                 type = close$location_type, dist_m = round(close$beaco2n_m),
                 node = substr(close$beaco2n_name, 1, 30),
                 ag_from = substr(close$first_utc, 1, 10), ag_to = substr(close$last_utc, 1, 10),
                 node_last = substr(close$beaco2n_last, 1, 10)), row.names = FALSE)
