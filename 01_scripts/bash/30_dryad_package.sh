#!/bin/bash
# =============================================================================
# 30_dryad_package.sh - Gather the processed data of the manuscript into one
#   folder (dryad/) ready to upload to Dryad. Files are COPIED (the pipeline
#   folders are not changed). Raw reads go to NCBI SRA, code to GitHub/Zenodo.
#
# Run from the pipeline root, on a login node (a few minutes, no sbatch):
#   bash 01_scripts/bash/30_dryad_package.sh            # writes ./dryad/
#   OUT=/path/to/dryad bash 01_scripts/bash/30_dryad_package.sh
#
# Output:
#   dryad/<folders>/...      the files (see README_dryad.md in the repository)
#   dryad/MANIFEST.tsv       folder, file, size, md5, source path
#   dryad/MISSING.txt        expected files that were not found (check them!)
# Then: copy 01_scripts/README_dryad.md to dryad/README.md, check MISSING.txt,
#   and zip each folder (zip -r 03_structure.zip 03_structure ...) for upload.
# =============================================================================
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh
OUT="${OUT:-dryad}"
S="${SUFFIX}"                      # maf0.05_pctind0.50_maxdepth8
mkdir -p "$OUT"
: > "$OUT/MISSING.txt"
echo -e "folder\tfile\tsize_bytes\tmd5\tsource" > "$OUT/MANIFEST.tsv"

# put <dest_folder> <new_name or -> <source glob...>
put() {
    local dest="$1" name="$2"; shift 2
    mkdir -p "$OUT/$dest"
    local found=0 f
    for f in "$@"; do
        for g in $f; do
            [[ -f "$g" ]] || continue
            found=1
            local n; n=$([[ "$name" == "-" ]] && basename "$g" || echo "$name")
            cp -p "$g" "$OUT/$dest/$n"
            echo -e "$dest\t$n\t$(stat -c %s "$g")\t$(md5sum "$g" | cut -d' ' -f1)\t$g" >> "$OUT/MANIFEST.tsv"
        done
    done
    [[ $found == 1 ]] || echo -e "$dest\t$name\t$*" >> "$OUT/MISSING.txt"
}

# --- 01 metadata ---------------------------------------------------------------
put 01_metadata bam.filelist                 "${INFO_DIR}/bam.filelist"
put 01_metadata -                            "${INFO_DIR}/bamlists/*.bamlist"
put 01_metadata depth_by_individual.tsv      "depth_by_ind.tsv"
put 01_metadata Table_depth_by_pop.csv       "99_tables/supp/Table_depth_by_pop.csv"

# --- 02 filters (sites removed or kept) -----------------------------------------
put 02_filters regions_nosex.txt             "${INFO_DIR}/regions_nosex.txt"
# deviant (paralogous) sites: one file per chromosome in 02_info/sites_by_chr/,
# merged here into one file (chromosome, position)
DEV=$(ls "${INFO_DIR}"/sites_by_chr/sites_${S}_*_deviant 2>/dev/null | sort -V)
if [[ -n "$DEV" ]]; then
    mkdir -p "$OUT/02_filters"
    cat $DEV > "$OUT/02_filters/deviant_sites_${S}.tsv"
    f="$OUT/02_filters/deviant_sites_${S}.tsv"
    echo -e "02_filters\tdeviant_sites_${S}.tsv\t$(stat -c %s "$f")\t$(md5sum "$f" | cut -d' ' -f1)\t${INFO_DIR}/sites_by_chr/*_deviant ($(echo "$DEV" | wc -l) files)" >> "$OUT/MANIFEST.tsv"
else
    echo -e "02_filters\tdeviant_sites\t${INFO_DIR}/sites_by_chr/sites_${S}_*_deviant" >> "$OUT/MISSING.txt"
fi
put 02_filters -                             "${INFO_DIR}/mask_deviants_combined*"
put 02_filters -                             "${INFO_DIR}/sites_ldpruned_${S}_nosex"

# --- 03 structure (PCA, NGSadmix) -----------------------------------------------
put 03_structure -                           "${LD_DIR}/all_${S}.prunednosex.beagle.gz"
put 03_structure -                           "${LD_DIR}/rankin_${S}*prunednosex*.beagle.gz" "${LD_DIR}/naujaat_${S}*prunednosex*.beagle.gz"
put 03_structure -                           "${PCA_DIR}/*_${S}_prunednosex.cov" "${PCA_DIR}/*_${S}_prunednosex.cov.eig"
put 03_structure/rankin_pca_groups -         "${PCA_DIR}/rankin_groups_check/rankin_pca_3groups.tsv"
# only the K reported in the paper (global 2-13, Rankin 2-7, Naujaat 2-9)
declare -A KMAX=([global]=13 [rankin]=7 [naujaat]=9)
for z in global rankin naujaat; do
    for k in $(seq 2 ${KMAX[$z]}); do
        for q in "${ADMIX_DIR}/${z}/${z}_K${k}"_rep*.qopt; do   # skip failed runs (log without qopt)
            [[ -f "$q" ]] && put "03_structure/ngsadmix_${z}" - "$q" "${q%.qopt}.log"
        done
    done
done
put 03_structure Table_admix_convergence.csv "99_tables/supp/Table_admix_convergence.csv"

# --- 04 differentiation (FST, isolation by distance) ----------------------------
put 04_differentiation fst_pairwise_13pops.tsv   "${FST_DIR}/fst_results.tsv"
put 04_differentiation fst_rankin_pca_groups.tsv "27_rankin_fst/fst_rankin_groups.tsv"
put 04_differentiation fst_JAY_vs_pops.tsv       "27_jay_fst/fst_jay_vs_pops.tsv"
put 04_differentiation/fst_JAY_pairs -           "27_jay_fst/pairs/*.tsv"
put 04_differentiation marine_distances.csv      "14_ibd_marmap/hydro_distances.csv"
put 04_differentiation marine_snap_QC.csv        "14_ibd_marmap/snap_QC.csv"
put 04_differentiation -                         "14_ibd_marmap/Table_IBD_*.csv"

# --- 05 introgression (D-statistics, hybrid index) ------------------------------
put 05_introgression/dstats_allsites -       "14_dstats_allsites/*_Dstat.Observed.txt" "14_dstats_allsites/*_Dstat.TransRem.txt"
put 05_introgression diagnostic_sites_arctic_atlantic.tsv \
                                             "26_triangle_sfs_v2/diag_majmin.sites"
put 05_introgression diagnostic_sites_alleles_freq.tsv "26_triangle_sfs_v2/diag_alleles.tsv"
put 05_introgression -                       "04_figures/triangle_sfs_v2/Table_HybridIndex_SFS.csv" \
                                             "04_figures/triangle_sfs_v2/Table_HybridIndex_SFS_by_pop.csv"
put 05_introgression Table_Introgression_by_pop.csv "99_tables/main/Table_Introgression_by_pop.csv"
put 05_introgression -                       "24_mito/mito_lineage_individuals.tsv" "24_mito/Table_mito_lineage_by_pop.tsv"

# --- 06 diversity ---------------------------------------------------------------
put 06_diversity -                           "${THETA_MASKED_DIR:-${BASE_DIR}/08_thetas_masked}/*.thetas.idx.pestPG"
put 06_diversity -                           "${THETA_MASKED_DIR:-${BASE_DIR}/08_thetas_masked}/*.thetaswindow.pestPG"
# pi table from the MASKED thetas only (DIV_TABLE to override)
put 06_diversity Table_Diversity_masked.csv  "${DIV_TABLE:-*/thetas_masked*/Table_Diversity.csv}"

# --- summary --------------------------------------------------------------------
n=$(($(wc -l < "$OUT/MANIFEST.tsv") - 1)); m=$(wc -l < "$OUT/MISSING.txt")
echo "Copied $n files to $OUT/ ($(du -sh "$OUT" | cut -f1))."
if (( m > 0 )); then
    echo "WARNING: $m expected item(s) not found, see $OUT/MISSING.txt:"
    cut -f1,2 "$OUT/MISSING.txt"
fi
du -sh "$OUT"/*/ 2>/dev/null
