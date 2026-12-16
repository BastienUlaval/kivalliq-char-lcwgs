#!/bin/bash
#SBATCH -J 10G_allfish
#SBATCH -p medium
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH --time=7-00:00
#SBATCH -o 99_logs/10G_allfish_%A_%a.out
#SBATCH -e 99_logs/10G_allfish_%A_%a.err
# =============================================================================
# 10G_diag_sites_allfish.sh - ALTERNATIVE diagnostic SNP discovery, as suggested by
#   X. Dallaire: SNPs called on ALL fish (Kivalliq + JAY + LLS, triangle.bamlist)
#   with MAF >= 0.01 instead of 0.05, one chromosome per array task.
#
# With ~446 fish, MAF 0.01 = ~9 allele copies, so an allele fixed in LLS only
# (20 copies) is kept. Runs in parallel with the anchor-only version (10G_diag_sites_anchors) so
# both can be compared.
#
# Step 1: SNP calling on all fish (-SNP_pval 1e-6, MAF >= 0.01, data in >= 50%)
# Step 2: allele frequency of the same alleles in JAY and in LLS separately
#
# Submit (one task per autosome):
#   N=$(wc -l < 02_info/regions_nosex.txt)
#   sbatch --array=1-${N} 01_scripts/bash/10G_diag_sites_allfish.sh
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh
module load angsd 2>/dev/null || true
set +u

OUT=29_triangle_allmaf001/per_chr; mkdir -p "$OUT"
CHR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${INFO_DIR}/regions_nosex.txt" | cut -f1)
B=02_info/bamlists
ANCH=02_info/bamlists/triangle.bamlist   # all fish: Kivalliq + JAY + LLS
N=$(wc -l < "$ANCH")
echo "Chromosome $CHR, $N fish"

# --- Step 1: SNPs on JAY + LLS --------------------------------------------
angsd -b "$ANCH" -ref "$GENOME" -r "$CHR" \
    -GL 2 -doMajorMinor 1 -doMaf 1 -doCounts 1 \
    -SNP_pval 1e-6 -minMaf 0.01 \
    -minInd $(( N / 2 )) -setMaxDepth $(( N * 8 )) \
    -remove_bads 1 -minMapQ 30 -minQ 20 \
    -nThreads 4 -out "$OUT/${CHR}_all"

zcat "$OUT/${CHR}_all.mafs.gz" | tail -n +2 | cut -f1-4 > "$OUT/${CHR}.sites"
NS=$(wc -l < "$OUT/${CHR}.sites")
echo "SNPs called on all fish: $NS"
if [[ "$NS" -eq 0 ]]; then echo "no SNP on $CHR"; exit 0; fi
angsd sites index "$OUT/${CHR}.sites"

# --- Step 2: frequency in each anchor, same alleles ------------------------
for A in JAY LLS; do
    NA=$(wc -l < "$B/$A.bamlist")
    angsd -b "$B/$A.bamlist" -ref "$GENOME" -r "$CHR" -sites "$OUT/${CHR}.sites" \
        -GL 2 -doMajorMinor 3 -doMaf 1 -doCounts 1 \
        -minInd $(( (NA + 1) / 2 )) \
        -remove_bads 1 -minMapQ 30 -minQ 20 \
        -nThreads 4 -out "$OUT/${CHR}_${A}"
done
echo "done $CHR"
