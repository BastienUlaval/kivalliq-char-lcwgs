#!/bin/bash
#SBATCH -J 14C_ibd
#SBATCH -p small
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH --time=0-02:00
#SBATCH -o 99_logs/14C_%j.out
#SBATCH -e 99_logs/14C_%j.err
# =============================================================================
# 14C_ibd_marine.sh - Isolation by distance (Mantel tests) with the marine
#   least-cost distances of 14D_marmap_distances.R.
#
# Distances run from river mouth to river mouth (no river length), except HOR
# (+402 km, Baker Lake to the entrance of Chesterfield Inlet). NOP enters the
# sea at the TIN cove; PAM drains north into Ross Inlet (Committee Bay).
# The Naujaat test with and without PAM, and the leave-one-out sensitivity,
# are computed in 18_Fig6_differentiation_diversity.R from the same files.
#
# Input : 14_ibd_marmap/hydro_distances.csv (14D), ${FST_DIR}/fst_results.tsv
# Output: 14_ibd_marmap/ (Table_IBD_pairwise.csv, Table_IBD_Mantel.csv, figures)
# Run:    sbatch 01_scripts/bash/14C_ibd_marine.sh   (after 06_fst.sh and 14D)
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh

OUT=14_ibd_marmap
DIST="$OUT/hydro_distances.csv"
[[ -s "$DIST" ]] || { echo "Missing $DIST: run 14D_marmap_distances.R first" >&2; exit 1; }

"$RSCRIPT" 01_scripts/R/ibd_analysis.R "${FST_DIR}/fst_results.tsv" "${INFO_DIR}" \
    "$OUT" "$OUT" "$DIST"
