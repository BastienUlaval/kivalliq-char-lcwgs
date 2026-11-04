#!/usr/bin/env Rscript
# =============================================================================
# 14D_marmap_distances.R - Marine least-cost distances with marmap
#   (same method as compute_hydro_distances.R, used in the first manuscript)
#
# Changes compared with compute_hydro_distances.R:
#   - TIN at its true position (Tinujjivik cove between NOP and SUP)
#   - NOP enters the sea at the TIN cove (same mouth as TIN)
#   - PAM drains NORTH: it is snapped to the nearest sea cell, which is the
#     head of Ross Inlet (Committee Bay). The old script placed its mouth in
#     Repulse Bay, which was wrong.
#   - No river / channel length is added (mouth-to-mouth distances; dispersal
#     of anadromous charr happens at sea). ACCESS_KM below keeps the option.
#   - Bathymetry: same NOAA grid at 0.5 arc-minute, but extended to 71 N /
#     77 W. The old grid stopped at 68 N, so Committee Bay was closed and PAM
#     could not be routed north (it connects via Fury and Hecla Strait).
#
# Output (14_ibd_marmap/):
#   snap_QC.csv          entry point and snap displacement per population
#   hydro_distances.csv  Pop1, Pop2, Hydro_km (input of ibd_analysis.R)
#
# Run from the pipeline root:
#   Rscript 01_scripts/R/14D_marmap_distances.R <base_dir>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
BASE_DIR <- if (length(args) >= 1) args[1] else getwd()

suppressPackageStartupMessages(library(marmap))

RES_ARCMIN <- 0.5   # same resolution as compute_hydro_distances.R
OUT_DIR <- file.path(BASE_DIR, "14_ibd_marmap")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
SNAP_WARN_KM <- 10

# --- 1. Sampling coordinates (as on the maps, fig_common.R) ------------------
coords <- data.frame(
  Pop = c("AKL","AUL","CRB","DIA","MEL","HOR","ITI","KGJ","NOP","PAM","TIN","SUP","WHI"),
  Lat = c(62.8372049, 62.8118048, 62.466667, 62.833333, 62.866667, 64.723358,
          66.311737, 66.459357, 66.633333, 67.083333, 66.516667, 66.383333, 65.96663),
  Lon = c(-91.3071148, -91.3700786, -92.333333, -92.44444, -92.116667, -97.933631,
          -84.4652392, -85.254424, -86.883333, -87.055555, -86.733333, -86.716667, -85.0426395),
  stringsAsFactors = FALSE)

# --- 2. Manual marine entry points --------------------------------------------
# HOR: entrance of Chesterfield Inlet into Hudson Bay (as before).
# NOP: same mouth as TIN (Tinujjivik cove).
# PAM: not listed -> its lake coordinates are snapped to the nearest sea cell
#      (head of Ross Inlet, checked below).
manual_entry <- data.frame(
  Pop       = c("HOR",        "NOP"),
  Lon_mouth = c(-90.5847847,  -86.733333),
  Lat_mouth = c( 63.3731790,   66.516667),
  stringsAsFactors = FALSE)
ACCESS_KM <- c(HOR = 402, NOP = 0, PAM = 0)  # HOR: Baker Lake -> Chesterfield Inlet entrance (Google Earth); no river length for the others

coords$entry_lon <- coords$Lon
coords$entry_lat <- coords$Lat
for (k in seq_len(nrow(manual_entry))) {
  i <- which(coords$Pop == manual_entry$Pop[k])
  coords$entry_lon[i] <- manual_entry$Lon_mouth[k]
  coords$entry_lat[i] <- manual_entry$Lat_mouth[k]
}
coords$access_km <- ifelse(coords$Pop %in% names(ACCESS_KM), ACCESS_KM[coords$Pop], 0)
coords$access_km[is.na(coords$access_km)] <- 0

hav_km <- function(lat1, lon1, lat2, lon2) {
  dlat <- (lat2 - lat1) * pi / 180; dlon <- (lon2 - lon1) * pi / 180
  a <- sin(dlat / 2)^2 + cos(lat1 * pi / 180) * cos(lat2 * pi / 180) * sin(dlon / 2)^2
  2 * 6371 * asin(sqrt(a))
}

# --- 3. Bathymetry: NOAA ETOPO via marmap, 0.5 arc-minute (as before) ------
# Same source and resolution as compute_hydro_distances.R, but extended north
# to 71 N and east to 77 W, so that Committee Bay connects to the rest of the
# sea through the Gulf of Boothia and Fury and Hecla Strait.
BATHY_FILE <- file.path(OUT_DIR, "bathy_kivalliq_ext.csv")
if (file.exists(BATHY_FILE)) {
  cat("Reading cached bathymetry:", BATHY_FILE, "\n")
  bathy <- read.bathy(BATHY_FILE, header = TRUE, sep = ",")
} else {
  cat("Downloading bathymetry from NOAA (res =", RES_ARCMIN, "arc-min) ...\n")
  bathy <- getNOAA.bathy(lon1 = -99, lon2 = -77, lat1 = 61, lat2 = 71,
                         resolution = RES_ARCMIN, keep = FALSE)
  write.csv(as.xyz(bathy), BATHY_FILE, row.names = FALSE)
}
xyz <- as.xyz(bathy); names(xyz) <- c("lon", "lat", "depth")

# --- 4. Snap every entry point to the nearest sea cell ------------------------
sea <- xyz[is.finite(xyz$depth) & xyz$depth < 0, ]
snap_one <- function(lon, lat) {
  d2 <- ((sea$lon - lon) * cos(lat * pi / 180))^2 + (sea$lat - lat)^2
  k <- which.min(d2)
  c(lon = sea$lon[k], lat = sea$lat[k])
}
sn <- t(mapply(snap_one, coords$entry_lon, coords$entry_lat))
coords$snap_lon <- sn[, "lon"]; coords$snap_lat <- sn[, "lat"]
coords$snap_km  <- round(mapply(hav_km, coords$entry_lat, coords$entry_lon,
                                coords$snap_lat, coords$snap_lon), 2)
qc <- coords[, c("Pop", "Lat", "Lon", "entry_lat", "entry_lon",
                 "snap_lat", "snap_lon", "snap_km", "access_km")]
write.csv(qc, file.path(OUT_DIR, "snap_QC.csv"), row.names = FALSE)
cat("\n--- Entry snap displacement (km) ---\n")
print(qc[order(-qc$snap_km), c("Pop", "snap_lat", "snap_lon", "snap_km")], row.names = FALSE)
far <- qc$Pop[qc$snap_km > SNAP_WARN_KM]
if (length(far)) cat("\nWARNING: snapped >", SNAP_WARN_KM, "km:", paste(far, collapse = ", "), "\n")
pam <- qc[qc$Pop == "PAM", ]
if (pam$snap_lat < 66.9)
  stop("PAM snapped south (", pam$snap_lat, " N), not to Ross Inlet: check the raster.")
cat(sprintf("\nPAM enters the sea at %.3f N, %.3f W (Ross Inlet head expected)\n",
            pam$snap_lat, -pam$snap_lon))

# --- 5. Least-cost marine distances (marmap) ----------------------------------
cat("\nBuilding transition matrix (this takes a while)...\n")
trans <- trans.mat(bathy, min.depth = 0, max.depth = NULL)
lc <- as.matrix(lc.dist(trans, coords[, c("snap_lon", "snap_lat")], res = "dist"))
rownames(lc) <- colnames(lc) <- coords$Pop
if (any(!is.finite(lc))) stop("Non-finite marine distances: some entry points are not connected.")

# --- 6. Pairwise table ----------------------------------------------------------
acc <- setNames(coords$access_km, coords$Pop)
pops <- coords$Pop; out <- NULL
for (i in seq_along(pops)) for (j in seq_along(pops)) if (i < j)
  out <- rbind(out, data.frame(Pop1 = pops[i], Pop2 = pops[j],
                               Hydro_km = round(lc[i, j] + acc[[i]] + acc[[j]], 2)))
write.csv(out, file.path(OUT_DIR, "hydro_distances.csv"), row.names = FALSE)
cat("\nWrote", file.path(OUT_DIR, "hydro_distances.csv"), "-", nrow(out), "pairs\n")
cat("Range:", round(min(out$Hydro_km), 1), "-", round(max(out$Hydro_km), 1), "km\n")
print(out[out$Pop1 %in% c("NOP", "PAM", "TIN") | out$Pop2 %in% c("NOP", "PAM", "TIN"), ][1:8, ])
