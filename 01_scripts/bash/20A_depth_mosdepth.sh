#!/bin/bash
#SBATCH -J 20A_depth
#SBATCH -p small
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH --time=0-02:00
#SBATCH -o 99_logs/20A_%A_%a.out
#SBATCH -e 99_logs/20A_%A_%a.err
# =============================================================================
# 20A_depth_mosdepth.sh - Mean depth per individual (mosdepth, fast mode),
# for a supplementary figure of depth by population (Xavier, comments 196/345).
# One task per line of 02_info/bamlists/triangle.popmap (Kivalliq + JAY + LLS).
#   N=$(wc -l < 02_info/bamlists/triangle.popmap)
#   sbatch --array=1-${N}%50 01_scripts/bash/20A_depth_mosdepth.sh
# Then: cat 27_depth/*.depth.tsv > depth_by_ind.tsv; $RSCRIPT 01_scripts/R/20B_FigS_depth.R $PWD
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
MOSDEPTH="${MOSDEPTH:-mosdepth}"
mkdir -p 27_depth
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" 02_info/bamlists/triangle.popmap)
BAM=$(cut -f1 <<< "$LINE"); POP=$(cut -f2 <<< "$LINE")
ID=$(printf "%03d_%s" "$SLURM_ARRAY_TASK_ID" "$(basename "$BAM" | sed -E 's/\..*$//')")
"$MOSDEPTH" --no-per-base --fast-mode -t 2 "27_depth/$ID" "$BAM"
# last line "total" of the summary = genome-wide mean depth
MEAN=$(awk '$1=="total"{print $4}' "27_depth/$ID.mosdepth.summary.txt")
echo -e "$ID\t$POP\t$MEAN" > "27_depth/$ID.depth.tsv"
echo "$ID $POP mean depth = $MEAN"
