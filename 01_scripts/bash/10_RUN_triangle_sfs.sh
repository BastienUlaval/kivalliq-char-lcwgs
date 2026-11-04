#!/bin/bash
# =============================================================================
# 10_RUN_triangle_sfs.sh - Hybrid index (HI) and interancestry heterozygosity
#   (IH) from one site frequency spectrum (SFS) per individual. Submits the
#   whole chain, each step starting only if the previous one succeeded:
#
#   10G  diagnostic SNP discovery, one chromosome per task
#   10H  merge anchor frequencies -> diagnostic_snps.tsv
#   10I  thresholds 0.95/0.05, deviant masking, SNPs >= 50 kb apart,
#        Arctic-polarised reference (Arctic allele = "ancestral")
#   10J  one SFS per fish (ANGSD -doSaf 5 -doMajorMinor 3, realSFS), genome-wide and
#        per chromosome
#   10K  HI = (f1 + 2 f2) / 2N, IH = f1 / N, 95% CI from 1,000 bootstrap
#        replicates resampling chromosomes; triangle plot
#
# Two ways to choose the diagnostic SNPs (MODE):
#   anchors (default)  SNPs called on JAY + LLS only (MAF 0.05 among the 42
#                      anchor fish), so Kivalliq fish play no role in site choice
#   allfish            SNPs called on all fish (Kivalliq + JAY + LLS), MAF 0.01
#
# Prerequisite: 10A_triangle_bamlist.sh (triangle.bamlist / triangle.popmap)
# Run with bash (not sbatch) from the pipeline root:
#   bash 01_scripts/bash/10_RUN_triangle_sfs.sh            # MODE=anchors
#   MODE=allfish bash 01_scripts/bash/10_RUN_triangle_sfs.sh
# =============================================================================
MODE="${MODE:-anchors}"
mkdir -p 99_logs
for f in 02_info/bamlists/JAY.bamlist 02_info/bamlists/LLS.bamlist 02_info/bamlists/triangle.popmap 02_info/regions_nosex.txt; do
    [[ -s $f ]] || { echo "Missing $f"; exit 1; }
done
RS=$(bash -c 'source config/00_config.sh >/dev/null 2>&1; echo "$RSCRIPT"')
NCHR=$(wc -l < 02_info/regions_nosex.txt)
NIND=$(wc -l < 02_info/bamlists/triangle.popmap)

if [[ "$MODE" == "anchors" ]]; then
    export DIAG_DIR=28_triangle_anchors SFS_DIR=26_triangle_sfs_v2 FIG_DIR=04_figures/triangle_sfs_v2
    STEP1=01_scripts/bash/10G_diag_sites_anchors.sh
    mkdir -p "$DIAG_DIR/per_chr"
    cat 02_info/bamlists/JAY.bamlist 02_info/bamlists/LLS.bamlist > "$DIAG_DIR/anchors.bamlist"
elif [[ "$MODE" == "allfish" ]]; then
    export DIAG_DIR=29_triangle_allmaf001 SFS_DIR=26_triangle_sfs_v3 FIG_DIR=04_figures/triangle_sfs_v3
    STEP1=01_scripts/bash/10G_diag_sites_allfish.sh
    mkdir -p "$DIAG_DIR/per_chr"
else
    echo "MODE must be anchors or allfish"; exit 1
fi
export DIAG="$DIAG_DIR/diagnostic_snps.tsv" THIN_BP=50000

J1=$(sbatch --parsable --array=1-${NCHR} "$STEP1")
J2=$(sbatch --parsable --export=ALL --dependency=afterok:$J1 01_scripts/bash/10H_merge_diagnostic.sh)
J3=$(sbatch --parsable --export=ALL --dependency=afterok:$J2 01_scripts/bash/10I_sfs_prepare.sh)
J4=$(sbatch --parsable --export=ALL --dependency=afterok:$J3 --array=1-${NIND}%30 01_scripts/bash/10J_sfs_individual.sh)
J5=$(sbatch --parsable --export=ALL --dependency=afterok:$J4 -J 10K_${MODE} -p small -c 1 --mem=8G -t 0-02:00 \
     -o 99_logs/10K_${MODE}_%j.out -e 99_logs/10K_${MODE}_%j.err \
     --wrap="$RS 01_scripts/R/10K_sfs_hybrid_index.R")
echo "MODE=$MODE  10G=$J1 (${NCHR} chromosomes)  10H=$J2  10I=$J3  10J=$J4 (${NIND} fish)  10K=$J5"
