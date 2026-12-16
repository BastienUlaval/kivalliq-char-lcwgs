#!/bin/bash
#SBATCH -J 13D_rk_fst
#SBATCH -p medium
#SBATCH -c 6
#SBATCH --mem=40G
#SBATCH --time=3-00:00
#SBATCH -o 99_logs/13D_%j.out
#SBATCH -e 99_logs/13D_%j.err
# =============================================================================
# 13D_rankin_group_fst.sh - Weighted FST between the Rankin Inlet PCA groups
# (Xavier, comment 208): Main group vs PC1 cluster vs PC2 tail.
# Same settings as 06_fst.sh (canonical autosomal sites, -GL 2, realSFS).
# Groups come from 04_pca/rankin_groups_check/rankin_pca_3groups.tsv (13B_plot_rankin_chrom_cor.R),
# whose rows are in the order of 02_info/bamlists/rankin.bamlist.
# For comparison with Naujaat, see 06_fst results (mean within Naujaat 0.062).
#   sbatch 01_scripts/bash/13D_rankin_group_fst.sh
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh
module load angsd/0.931
NB_CPU=6
OUT=27_rankin_fst; mkdir -p "$OUT"
GRP=04_pca/rankin_groups_check/rankin_pca_3groups.tsv
SITES="${INFO_DIR}/sites_all_${SUFFIX}_canonical_nosex"

# group bamlists (rows of GRP follow the order of rankin.bamlist)
paste 02_info/bamlists/rankin.bamlist <(tail -n +2 "$GRP" | cut -f5) > "$OUT/bam_group.tsv"
declare -A NAME=( ["Main group"]=main ["PC1 cluster"]=pc1 ["PC2 tail"]=pc2 )
for G in "Main group" "PC1 cluster" "PC2 tail"; do
    awk -F'\t' -v g="$G" '$2==g{print $1}' "$OUT/bam_group.tsv" > "$OUT/${NAME[$G]}.bamlist"
    echo "${NAME[$G]}: $(wc -l < "$OUT/${NAME[$G]}.bamlist") fish"
done

for G in main pc1 pc2; do
    read -r N_IND MIN_IND MAX_DEPTH <<< "$(compute_filters "$OUT/$G.bamlist")"
    angsd -P $NB_CPU -doSaf 1 -GL 2 -doMajorMinor 1 \
      -anc "${INFO_DIR}/genome.fasta" -rf "${INFO_DIR}/regions_nosex.txt" -sites "$SITES" \
      -remove_bads 1 -minMapQ 30 -minQ 20 -minInd "$MIN_IND" -setMinDepthInd "$MIN_DEPTH" \
      -b "$OUT/$G.bamlist" -out "$OUT/$G"
done

echo -e "Group1\tGroup2\tFst_unweighted\tFst_weighted" > "$OUT/fst_rankin_groups.tsv"
for P in "main pc1" "main pc2" "pc1 pc2"; do
    set -- $P
    "$REALSFS_PATH" "$OUT/$1.saf.idx" "$OUT/$2.saf.idx" -P $NB_CPU -maxIter 30 -nSites 500000 > "$OUT/$1_$2.2dsfs"
    "$RSCRIPT" 01_scripts/R/sum_2dsfs.R "$OUT/$1_$2.2dsfs"
    "$REALSFS_PATH" fst index "$OUT/$1.saf.idx" "$OUT/$2.saf.idx" -sfs "$OUT/$1_$2.2dsfs.summed" -P $NB_CPU -fstout "$OUT/$1_$2"
    L=$("$REALSFS_PATH" fst stats "$OUT/$1_$2.fst.idx" -P $NB_CPU)
    echo -e "$1\t$2\t$(awk '{print $1"\t"$2}' <<< "$L")" >> "$OUT/fst_rankin_groups.tsv"
done
cat "$OUT/fst_rankin_groups.tsv"
