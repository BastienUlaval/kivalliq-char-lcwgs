#!/bin/bash
#SBATCH -J 13E_jay_fst
#SBATCH -p medium
#SBATCH -c 6
#SBATCH --mem=40G
#SBATCH --time=3-00:00
#SBATCH -o 99_logs/13E_%A_%a.out
#SBATCH -e 99_logs/13E_%A_%a.err
# =============================================================================
# 13E_jay_fst.sh - Weighted FST between a reference population (default JAY,
# pure Arctic, Kitikmeot) and each of the 13 Kivalliq populations.
# Suggested by X. Dallaire: compare JAY-HOR and JAY-PAM with JAY-Naujaat and
# JAY-Rankin (recolonisation route of HOR, Keewatin Ice Divide).
#
# Same settings as 06_fst.sh: canonical autosomal sites, -GL 2, -doSaf 1,
# same depth filters, reference subsampled to the same N as the 13 pops
# (N of the *_subset.bamlist files written by 06_fst.sh). The 13 population
# SAF files of 06_fst.sh (07_fst/<POP>_<SUFFIX>.saf.idx) are reused.
#
# Two steps (from the pipeline root):
#   J=$(sbatch --parsable 01_scripts/bash/13E_jay_fst.sh)                 # SAF of JAY
#   sbatch --dependency=afterok:$J --array=1-13 01_scripts/bash/13E_jay_fst.sh  # 13 pairs
#   cat 27_jay_fst/pairs/*.tsv > 27_jay_fst/fst_jay_vs_pops.tsv           # when done
# Option: REF=LLS to do the same with the Atlantic reference.
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh
module load angsd/0.931
NB_CPU=${SLURM_CPUS_PER_TASK:-6}

REF="${REF:-JAY}"
OUT="27_${REF,,}_fst"; mkdir -p "$OUT/pairs"
SITES="${INFO_DIR}/sites_all_${SUFFIX}_canonical_nosex"
POPS=($ALL_POPS)

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    # ---- Step 1: SAF of the reference, subsampled to the same N -------------
    N_SUB=$(wc -l < "${FST_DIR}/${POPS[0]}_subset.bamlist")
    shuf -n "$N_SUB" --random-source=<(yes) "${INFO_DIR}/bamlists/${REF}.bamlist" \
        > "$OUT/${REF}_subset.bamlist"
    echo "$REF: $(wc -l < "$OUT/${REF}_subset.bamlist") of $(wc -l < "${INFO_DIR}/bamlists/${REF}.bamlist") fish (N of the other pops: $N_SUB)"

    read -r N_IND MIN_IND MAX_DEPTH <<< "$(compute_filters "$OUT/${REF}_subset.bamlist")"
    angsd -P $NB_CPU -doSaf 1 -GL 2 -doMajorMinor 1 \
      -anc "${INFO_DIR}/genome.fasta" -rf "${INFO_DIR}/regions_nosex.txt" -sites "$SITES" \
      -remove_bads 1 -minMapQ 30 -minQ 20 -minInd "$MIN_IND" -setMinDepthInd "$MIN_DEPTH" \
      -b "$OUT/${REF}_subset.bamlist" -out "$OUT/${REF}"
    exit 0
fi

# ---- Step 2: one pair per array task ----------------------------------------
POP="${POPS[$((SLURM_ARRAY_TASK_ID - 1))]}"
SAF_POP="${FST_DIR}/${POP}_${SUFFIX}.saf.idx"
[[ -s "$SAF_POP" ]] || { echo "Missing $SAF_POP (run 06_fst.sh first)" >&2; exit 1; }
P="$OUT/${REF}_${POP}"

"$REALSFS_PATH" "$OUT/${REF}.saf.idx" "$SAF_POP" -P $NB_CPU -maxIter 30 -nSites 500000 > "$P.2dsfs"
"$RSCRIPT" 01_scripts/R/sum_2dsfs.R "$P.2dsfs"
"$REALSFS_PATH" fst index "$OUT/${REF}.saf.idx" "$SAF_POP" -sfs "$P.2dsfs.summed" -P $NB_CPU -fstout "$P"
L=$("$REALSFS_PATH" fst stats "$P.fst.idx" -P $NB_CPU)
echo -e "${REF}\t${POP}\t$(awk '{print $1"\t"$2}' <<< "$L")" | tee "$OUT/pairs/${REF}_${POP}.tsv"
