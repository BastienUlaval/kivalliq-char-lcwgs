#!/bin/bash
#SBATCH -J 13E_jay_fst
#SBATCH -p medium
#SBATCH -c 6
#SBATCH --mem=40G
#SBATCH --time=3-00:00
#SBATCH -o 99_logs/13E_%A_%a.out
#SBATCH -e 99_logs/13E_%A_%a.err
# =============================================================================
# 13E_jay_fst.sh - FST between a reference population (default JAY, pure
# Arctic, Kitikmeot) and each of the 13 Kivalliq populations.
# Suggested by X. Dallaire: compare JAY-HOR and JAY-PAM with JAY-Naujaat and
# JAY-Rankin (recolonisation route of HOR, Keewatin Ice Divide).
#
# No SNP list: the SNPs of 06_fst.sh were called in the 13 Kivalliq pops only,
# which drops sites fixed in Kivalliq but variable in JAY and can change the
# ranking of FST with JAY. Here we reuse the ALL-SITES SAF files of
# 07_thetas.sh (-doSaf 5 -doMajorMinor 4 -ref genome_masked_deviants.fasta),
# polarised on the reference allele in every population, so their 2D-SFS is
# valid. The reference population needs its own 07_thetas.sh run first.
# Sample sizes differ (no subsampling), so we use the Hudson/Bhatia estimator
# (-whichFst 1), which is robust to unequal N (Bhatia et al. 2013).
#
# From the pipeline root:
#   1. SAF of JAY (same script as the 13 pops):
#        J=$(POP_ONLY=JAY sbatch --parsable --export=ALL 01_scripts/bash/07_thetas.sh)
#   2. 13 pairs, after the 14 thetas jobs:
#        sbatch --dependency=afterok:$J:<13 thetas job ids> --array=1-13 01_scripts/bash/13E_jay_fst.sh
#   3. cat 27_jay_fst/pairs/*.tsv > 27_jay_fst/fst_jay_vs_pops.tsv
# Options: REF=LLS (Atlantic reference); CHRS="chr1 chr2 ..." to limit the
#   2D-SFS to some chromosomes (faster; default = all autosomes in the SAF).
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh
module load angsd/0.931
NB_CPU=${SLURM_CPUS_PER_TASK:-6}

REF="${REF:-JAY}"
THETA_DIR="${THETA_MASKED_DIR:-${BASE_DIR}/08_thetas_masked}"   # masked SAF, not THETA_DIR (unmasked)
OUT="27_${REF,,}_fst"; mkdir -p "$OUT/pairs"
POPS=($ALL_POPS)
POP="${POPS[$((SLURM_ARRAY_TASK_ID - 1))]}"

saf() { echo "${THETA_DIR}/${1}_pctind${PERCENT_IND}_maxdepth${MAX_DEPTH_FACTOR}.saf.idx"; }
S1=$(saf "$REF"); S2=$(saf "$POP")
for f in "$S1" "$S2"; do
    [[ -s "$f" ]] || { echo "Missing $f (run 07_thetas.sh for this population)" >&2; exit 1; }
done

P="$OUT/${REF}_${POP}"
# 2D-SFS: realSFS only accepts one -r; loop over chromosomes if CHRS is set
if [[ -z "${CHRS:-}" ]]; then
    "$REALSFS_PATH" "$S1" "$S2" -P $NB_CPU -maxIter 30 -nSites 500000 > "$P.2dsfs"
else
    : > "$P.2dsfs"
    for c in $CHRS; do
        "$REALSFS_PATH" "$S1" "$S2" -r "$c" -P $NB_CPU -maxIter 30 >> "$P.2dsfs"
    done
fi
"$RSCRIPT" 01_scripts/R/sum_2dsfs.R "$P.2dsfs"

"$REALSFS_PATH" fst index "$S1" "$S2" -sfs "$P.2dsfs.summed" -whichFst 1 \
    -P $NB_CPU -fstout "$P"
L=$("$REALSFS_PATH" fst stats "$P.fst.idx" -P $NB_CPU)
echo -e "${REF}\t${POP}\t$(awk '{print $1"\t"$2}' <<< "$L")" | tee "$OUT/pairs/${REF}_${POP}.tsv"
