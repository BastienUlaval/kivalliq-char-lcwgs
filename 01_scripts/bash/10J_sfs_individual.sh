#!/bin/bash
#SBATCH --job-name=10J_sfs_ind
#SBATCH --partition=small
#SBATCH --time=0-04:00
#SBATCH --mem=6G
#SBATCH --cpus-per-task=2
#SBATCH --output=99_logs/10J_%A_%a.out
#SBATCH --error=99_logs/10J_%A_%a.err
# =============================================================================
# 10J_sfs_individual.sh - One SFS per individual at the diagnostic SNPs
#
# For one BAM (line SLURM_ARRAY_TASK_ID of triangle.popmap):
#   ANGSD -doSaf 1 with -anc arctic_anc.fa  ->  site allele frequency
#   likelihoods, "derived" = Atlantic allele
#   realSFS (EM)  ->  expected number of sites with 0, 1 or 2 Atlantic copies
#     - genome-wide            sfs/<id>.sfs
#     - one per chromosome     sfs/<id>.<chr>.sfs   (blocks for the bootstrap)
#
# Submit (one task per individual, 50 at a time):
#   sbatch --array=1-$(wc -l < 02_info/bamlists/triangle.popmap)%50 \
#          01_scripts/bash/10J_sfs_individual.sh
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh

OUTDIR="${SFS_DIR:-26_triangle_sfs}"
POPMAP="02_info/bamlists/triangle.popmap"
GL_MODEL="${GL_MODEL:-2}"            # same genotype-likelihood model as the main pipeline
REALSFS="${REALSFS_PATH:-realSFS}"
mkdir -p "$OUTDIR/saf" "$OUTDIR/sfs"

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$POPMAP")
BAM=$(cut -f1 <<< "$LINE"); POP=$(cut -f2 <<< "$LINE")
# unique, sortable id: task number + BAM basename without extensions
ID=$(printf "%03d_%s" "$SLURM_ARRAY_TASK_ID" "$(basename "$BAM" | sed -E 's/\.bam$//; s/\..*$//')")
echo "Task $SLURM_ARRAY_TASK_ID  pop=$POP  id=$ID  bam=$BAM"

${ANGSD:-angsd} \
    -i "$BAM" \
    -ref "$GENOME" \
    -anc "$OUTDIR/arctic_anc.fa" \
    -sites "$OUTDIR/diag.sites" \
    -rf "$OUTDIR/diag.chrs" \
    -GL "$GL_MODEL" \
    -doSaf 1 \
    -minMapQ 30 -minQ 20 \
    -remove_bads 1 -uniqueOnly 1 \
    -nThreads "$SLURM_CPUS_PER_TASK" \
    -out "$OUTDIR/saf/$ID"

"$REALSFS" "$OUTDIR/saf/$ID.saf.idx" -P "$SLURM_CPUS_PER_TASK" \
    > "$OUTDIR/sfs/$ID.sfs" 2> /dev/null

while read -r CHR; do
    "$REALSFS" "$OUTDIR/saf/$ID.saf.idx" -r "$CHR" -P "$SLURM_CPUS_PER_TASK" \
        > "$OUTDIR/sfs/$ID.$CHR.sfs" 2> /dev/null || true
done < "$OUTDIR/diag.chrs"

echo -e "$ID\t$BAM\t$POP" > "$OUTDIR/sfs/$ID.info"
echo "SFS (0, 1, 2 Atlantic copies): $(cat "$OUTDIR/sfs/$ID.sfs")"
# saf files are only needed to rerun realSFS; remove to save space
rm -f "$OUTDIR/saf/$ID".saf.*
