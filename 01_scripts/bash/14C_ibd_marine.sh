#!/bin/bash
#SBATCH -J 14C_ibd
#SBATCH -p small
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH --time=0-02:00
#SBATCH -o 99_logs/14C_%j.out
#SBATCH -e 99_logs/14C_%j.err
# =============================================================================
# 14C_ibd_marine.sh - Isolation by distance with the marine distances of
#   14A_marine_distances.R (same distance network as the corridor analysis).
#
# 14A gives pairwise least-cost marine distances on ETOPO 2022: each site is
# snapped to the nearest cell of the connected marine network (so distances
# run from river mouth to river mouth), PAM is routed north (its drainage
# flows into Committee Bay) and HOR gets a fixed 300 km freshwater leg.
# This replaces the earlier marmap distances, which routed PAM south.
#
# Input : 02_info/hydro_dist_pops.csv (matrix from 14A), ${FST_DIR}/fst_results.tsv
# Output: 14_ibd_v2/ (Table_IBD_pairwise.csv, Table_IBD_Mantel.csv, figures),
#         read by 18_Fig6_differentiation_diversity.R
# Run:    sbatch 01_scripts/bash/14C_ibd_marine.sh   (after 06_fst.sh and 14A)
# =============================================================================
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh
set +e
# SCENARIO=_PAMsouth reads 02_info/hydro_dist_pops_PAMsouth.csv (14A run with
# PAM_SOUTH=1) and writes to 14_ibd_v2_PAMsouth/
SCENARIO="${SCENARIO:-}"
OUT=14_ibd_v2${SCENARIO}; mkdir -p "$OUT"
export HYDRO_MAT="02_info/hydro_dist_pops${SCENARIO}.csv" OUT

# matrix -> long format (Pop1, Pop2, Hydro_km)
"$RSCRIPT" -e '
m <- as.matrix(read.csv(Sys.getenv("HYDRO_MAT"), row.names = 1))
p <- rownames(m); d <- NULL
for (i in 1:(length(p) - 1)) for (j in (i + 1):length(p))
  d <- rbind(d, data.frame(Pop1 = p[i], Pop2 = p[j], Hydro_km = m[i, j]))
write.csv(d, file.path(Sys.getenv("OUT"), "hydro_distances_14A.csv"), row.names = FALSE)'

"$RSCRIPT" 01_scripts/R/ibd_analysis.R "${FST_DIR}/fst_results.tsv" "${INFO_DIR}" \
    "$OUT" "$OUT" "$OUT/hydro_distances_14A.csv"
