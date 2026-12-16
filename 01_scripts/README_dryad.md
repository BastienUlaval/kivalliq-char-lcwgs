# Data from: Fine-scale structure of a postglacial Atlantic–Arctic contact zone in anadromous Arctic Charr (*Salvelinus alpinus*), western Hudson Bay

Bastien Rubin, Laurie Lecomte, Charles Babin, Connor Faulkner, Amanda Olsen,
Lauren Wiens, Eric Normandeau, Xavier Dallaire, Les Harris, Jean-Sébastien Moore

Contact: Bastien Rubin (Université Laval), [email]

## Description of the data

Low-coverage whole-genome sequencing (about 2×) of 405 anadromous Arctic Charr
from 13 sites in the Kivalliq region (Nunavut, Canada): Rankin Inlet (AKL, AUL,
CRB, DIA, MEL), Naujaat (ITI, KGJ, NOP, PAM, SUP, TIN, WHI) and Baker Lake
(HOR). Two references were added: JAY (Arctic lineage, Kitikmeot) and LLS
(Atlantic lineage, Sweden; Saha et al. 2024). Dolly Varden (DV, *S. malma*) was
the outgroup for D-statistics. All analyses use genotype likelihoods (ANGSD).

This dataset holds the processed data needed to repeat the analyses and
figures. Raw reads are in the NCBI Sequence Read Archive (BioProject
[accession]). Scripts are at https://github.com/BastienUlaval/kivalliq-charr-lcwgs
(archived on Zenodo, [DOI]); the script that makes each file is given below.

Reference genome: *S. alpinus* GCF_002910315.2 (ASM291031v2). Positions are
given as chromosome (RefSeq name) and position (1-based).

Population codes are used in all file names. Missing values: `NA`.

## Files and variables

### 01_metadata
- `bam.filelist` — the 405 Kivalliq BAM files used for PCA and admixture (order = order of individuals in the Beagle, covariance and `.qopt` files).
- `<POP>.bamlist`, `rankin.bamlist`, `naujaat.bamlist`, `triangle.popmap` — individuals used in the per-population, per-zone and hybrid-index analyses (same order as the matching output files).
- `depth_by_individual.tsv` — no header; columns: individual ID, population, mean sequencing depth (×, mosdepth). 443 fish (401 Kivalliq, 32 JAY, 10 LLS). Script `20A_depth_mosdepth.sh`.
- `Table_depth_by_pop.csv` — population, zone, n, mean, median, min and max depth. Script `20B_FigS_depth.R`.

### 02_filters
- `regions_nosex.txt` — genomic regions kept (sex-linked regions removed; Beemelmanns et al. 2025).
- `deviant_sites_maf0.05_pctind0.50_maxdepth8.tsv` — no header; chromosome and position of the sites flagged as paralogous (deviant) by ngsParalog, all chromosomes merged. Script `01_ngsparalog.sh`.
- `mask_deviants_combined*` — regions masked in the reference for diversity and FST with JAY (150 bp around each deviant site). Script `08_mask_deviants.sh`.
- `sites_ldpruned_maf0.05_pctind0.50_maxdepth8_nosex` — LD-pruned SNPs used for PCA and admixture (chromosome, position, major, minor). Script `03C_ld_pruning.sh`.

### 03_structure
- `*.prunednosex.beagle.gz` — genotype likelihoods (Beagle format: marker, allele1, allele2, then three likelihoods per individual, individuals in the order of the matching bamlist) for the LD-pruned SNPs, all 405 fish and each zone. Script `02_genotype_likelihoods.sh` → `03D_concat_pruned.sh`.
- `*.cov`, `*.cov.eig` — PCAngsd covariance matrices and eigenvalues (global, Rankin Inlet, Naujaat). Script `04_pca.sh`.
- `rankin_pca_groups/rankin_pca_3groups.tsv` — PC scores and PCA group (main, PC1, PC2) of each Rankin Inlet fish. Script `13B_plot_rankin_chrom_cor.R`.
- `ngsadmix_<zone>/<zone>_K<k>_rep<r>.qopt` — ancestry proportions (one row per fish, one column per cluster); `.log` — NGSadmix log with the likelihood (`best like=`). Global K = 2–13, Rankin Inlet K = 2–7, Naujaat K = 2–9, 10 replicates each. Script `05_admixture.sh`.
- `Table_admix_convergence.csv` — zone, K, number of replicates, best log-likelihood, replicates within 2 log-likelihood units of the best. Script `19B_plot_admix_all_K.R`.

### 04_differentiation
- `fst_pairwise_13pops.tsv` — pairwise FST among the 13 populations (unweighted and weighted). Script `06_fst.sh`.
- `fst_rankin_pca_groups.tsv` — Group1, Group2, Fst_unweighted, Fst_weighted between the Rankin Inlet PCA groups. Script `13D_rankin_group_fst.sh`.
- `fst_JAY_pairs/JAY_<POP>.tsv` (and `fst_JAY_vs_pops.tsv`) — reference, population, unweighted FST, weighted FST between JAY and each population (all sites, masked reference, Hudson estimator). Use the weighted value. Script `13E_jay_fst.sh`.
- `marine_distances.csv` — Pop1, Pop2, Hydro_km: least-cost marine distance (km) between river mouths; HOR includes 402 km to the entrance of Chesterfield Inlet. Script `14D_marmap_distances.R`.
- `marine_snap_QC.csv` — sampling and sea-entry coordinates (decimal degrees, WGS84) of each site, and distance moved to the nearest sea cell (km).
- `Table_IBD_*.csv` — pairwise linearised FST with distances, and Mantel test results (r, p) for each scale. Script `14C_ibd_marine.sh`.

### 05_introgression
- `dstats_allsites/<POP>_vs_JAY_H3-LLS_H4-DV_Dstat.Observed.txt` — D(H1, H2; H3, H4) from ANGSD `-doAbbababa2` (columns: D, JK-D, V(JK-D), Z, pvalue, nABBA, nBABA, nBlocks, H1–H4); the first row is D(JAY, POP; LLS, DV). `*.TransRem.txt` — the same with transitions removed. Script `11_dstats.sh`.
- `diagnostic_sites_arctic_atlantic.tsv` — no header; chromosome, position, Arctic allele, Atlantic allele for the 23,487 ancestry-informative sites (ANGSD sites file). `diagnostic_sites_alleles_freq.tsv` — the same with allele frequencies in LLS and JAY. Script `10I_sfs_prepare.sh`.
- `Table_HybridIndex_SFS.csv` — one row per fish: population, f0, f1, f2 (proportions of sites with 0, 1, 2 Atlantic alleles), hybrid index HI = (f1 + 2 f2)/2, interancestry heterozygosity IH = f1, and 95% bootstrap CIs. `Table_HybridIndex_SFS_by_pop.csv` — population means. Script `10K_sfs_hybrid_index.R`.
- `Table_Introgression_by_pop.csv` — D, Z and mean hybrid index per population. Script `21_Fig5_introgression.R`.
- `mito_lineage_individuals.tsv`, `Table_mito_lineage_by_pop.tsv` — mitochondrial lineage (Arctic or Atlantic) per fish and per population. Script `12B_mito_lineage.R`.

### 06_diversity
- `<POP>*.thetas.idx.pestPG` — per-chromosome theta estimates (thetaStat output) on the deviant-masked genome, all sites; `*.thetaswindow.pestPG` — the same in 25 kb windows (5 kb step). Columns follow ANGSD thetaStat (tW, tP, …, nSites). Only pi (tP / nSites) is used in the paper. Script `07_thetas.sh`.
- `Table_Diversity_masked.csv` — nucleotide diversity (pi), theta_W, Tajima's D and number of sites per population, from the masked thetas (only pi is used in the paper). Script `plot_thetas.R`.

## Sharing and access

Samples were collected with the Hunters and Trappers Organizations of Rankin
Inlet, Naujaat and Baker Lake and the Kivalliq Wildlife Board, under Fisheries
and Oceans Canada licences. [Add any condition agreed with the communities.]

Data from other studies: JAY (Dallaire et al. 2025), LLS (Saha et al. 2024) and
DV (Bernatchez lab) reads are available from the original studies.

## Code/software

ANGSD 0.931, realSFS, thetaStat, PCAngsd, NGSadmix, ngsParalog, ngsLD, mosdepth,
R 4.x (vegan, marmap, ggplot2). See `environment.yml` and the README of the
GitHub repository for versions and the order of the scripts.
