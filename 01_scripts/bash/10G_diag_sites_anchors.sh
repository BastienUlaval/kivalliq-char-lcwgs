#!/bin/bash
#SBATCH -J 10G_anchors
#SBATCH -p small
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH --time=1-00:00
#SBATCH -o 99_logs/10G_%A_%a.out
#SBATCH -e 99_logs/10G_%A_%a.err
# =============================================================================
# 10G_diag_sites_anchors.sh - Diagnostic SNP discovery from the two anchors ONLY
#   (JAY = Arctic, LLS = Atlantic), one chromosome per array task.
#
# Why: in the first version of the triangle, SNPs were called on Kivalliq + JAY + LLS with MAF > 0.05.
# LLS is only 10 of ~446 fish, so an allele found only in LLS (frequency ~0.02
# overall) was removed, and the retained diagnostic sites were those where
# Kivalliq fish also carry the Atlantic allele -> HI overestimated.
# Here SNPs are called on JAY + LLS (41 fish): an allele fixed in LLS and absent
# from JAY has frequency ~0.24 and passes MAF 0.05. Kivalliq fish play no role
# in site choice.
#
# Step 1: SNP calling on JAY + LLS (-SNP_pval 1e-6, MAF >= 0.05)
# Step 2: allele frequency of the same alleles in JAY and in LLS separately
#         (-doMajorMinor 3 with the step-1 sites)
#
# Submit (one task per autosome):
#   N=$(wc -l < 02_info/regions_nosex.txt)
#   sbatch --array=1-${N} 01_scripts/bash/10G_diag_sites_anchors.sh
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh
module load angsd 2>/dev/null || true
set +u

OUT=28_triangle_anchors/per_chr; mkdir -p "$OUT"
CHR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${INFO_DIR}/regions_nosex.txt" | cut -f1)
B=02_info/bamlists
ANCH=28_triangle_anchors/anchors.bamlist   # JAY + LLS, written by 10_RUN_triangle_sfs.sh
N=$(wc -l < "$ANCH")
echo "Chromosome $CHR, $N anchor fish"

# --- Step 1: SNPs on JAY + LLS --------------------------------------------
angsd -b "$ANCH" -ref "$GENOME" -r "$CHR" \
    -GL 2 -doMajorMinor 1 -doMaf 1 -doCounts 1 \
    -SNP_pval 1e-6 -minMaf 0.05 \
    -minInd $(( N / 2 )) -setMaxDepth $(( N * 8 )) \
    -remove_bads 1 -minMapQ 30 -minQ 20 \
    -nThreads 2 -out "$OUT/${CHR}_anchors"

zcat "$OUT/${CHR}_anchors.mafs.gz" | tail -n +2 | cut -f1-4 > "$OUT/${CHR}.sites"
NS=$(wc -l < "$OUT/${CHR}.sites")
echo "SNPs called on anchors: $NS"
if [[ "$NS" -eq 0 ]]; then echo "no SNP on $CHR"; exit 0; fi
angsd sites index "$OUT/${CHR}.sites"

# --- Step 2: frequency in each anchor, same alleles ------------------------
for A in JAY LLS; do
    NA=$(wc -l < "$B/$A.bamlist")
    angsd -b "$B/$A.bamlist" -ref "$GENOME" -r "$CHR" -sites "$OUT/${CHR}.sites" \
        -GL 2 -doMajorMinor 3 -doMaf 1 -doCounts 1 \
        -minInd $(( (NA + 1) / 2 )) \
        -remove_bads 1 -minMapQ 30 -minQ 20 \
        -nThreads 2 -out "$OUT/${CHR}_${A}"
done
echo "done $CHR"
