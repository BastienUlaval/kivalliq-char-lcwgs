#!/usr/bin/env Rscript
# =============================================================================
# 10K_sfs_hybrid_index.R - Hybrid index (HI) and interancestry heterozygosity
#   (IH) from one SFS per individual at diagnostic SNPs (output of 10J).
#
# realSFS gives, for each individual, the expected number of diagnostic sites
# with 0, 1 or 2 Atlantic copies (f0, f1, f2), estimated by EM over all sites
# while accounting for genotype uncertainty.
#   IH = f1 / (f0 + f1 + f2)
#   HI = (f1 + 2 f2) / (2 (f0 + f1 + f2))
# 95% CI: bootstrap over chromosomes (blocks), so linked sites are resampled
# together. Each replicate sums the per-chromosome SFS of the sampled
# chromosomes.
#
# Outputs (04_figures/triangle_sfs/):
#   Table_HybridIndex_SFS.csv          per individual: f0 f1 f2, HI, IH, CIs
#   Table_HybridIndex_SFS_by_pop.csv   per population
#   Fig_Triangle_SFS.png/.pdf          HI vs IH with the theoretical envelope
#   Fig_HI_old_vs_SFS.png              old GL-average HI/IH vs new (if found)
#
# Run from the pipeline root:
#   /home/barub/miniconda/bin/Rscript 01_scripts/R/10K_sfs_hybrid_index.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

BASE_SFS <- Sys.getenv("SFS_DIR", "26_triangle_sfs")
SFS_DIR <- file.path(BASE_SFS, "sfs")
FIG_DIR <- Sys.getenv("FIG_DIR", "04_figures/triangle_sfs")
OLD_TAB <- "04_figures/main/Table_HybridIndex.csv"     # previous GL-average version
N_BOOT  <- 1000
MIN_FRAC_SITES <- 0.10   # drop individuals covering < 10% of the diagnostic sites
set.seed(20261102)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

read_sfs <- function(f) {
    v <- scan(f, quiet = TRUE)
    if (length(v) != 3) return(c(NA, NA, NA))
    v
}
hi_ih <- function(s) {
    tot <- sum(s)
    c(HI = (s[2] + 2 * s[3]) / (2 * tot), IH = s[2] / tot, n = tot)
}

info <- rbindlist(lapply(list.files(SFS_DIR, "\\.info$", full.names = TRUE), fread,
                         header = FALSE, col.names = c("id", "bam", "pop")))
chrs <- readLines(file.path(BASE_SFS, "diag.chrs"))
n_diag <- length(readLines(file.path(BASE_SFS, "diag.sites")))
cat(sprintf("Individuals: %d   diagnostic sites: %s   chromosomes: %d\n",
            nrow(info), format(n_diag, big.mark = ","), length(chrs)))

res <- rbindlist(lapply(seq_len(nrow(info)), function(i) {
    id <- info$id[i]
    g  <- read_sfs(file.path(SFS_DIR, paste0(id, ".sfs")))
    pc <- do.call(rbind, lapply(chrs, function(ch) {
        f <- file.path(SFS_DIR, paste0(id, ".", ch, ".sfs"))
        if (file.exists(f) && file.size(f) > 0) read_sfs(f) else c(0, 0, 0)
    }))
    pc[is.na(pc)] <- 0
    boot <- replicate(N_BOOT, {
        s <- colSums(pc[sample.int(nrow(pc), replace = TRUE), , drop = FALSE])
        hi_ih(s)[1:2]
    })
    est <- hi_ih(g)
    data.table(id = id, bam = info$bam[i], pop = info$pop[i],
               f0 = g[1], f1 = g[2], f2 = g[3], n_sites = est[["n"]],
               HI = est[["HI"]], HI_lo = quantile(boot[1, ], 0.025), HI_hi = quantile(boot[1, ], 0.975),
               IH = est[["IH"]], IH_lo = quantile(boot[2, ], 0.025), IH_hi = quantile(boot[2, ], 0.975))
}))

min_sites <- MIN_FRAC_SITES * n_diag
cat(sprintf("Dropping %d individuals with < %.0f covered diagnostic sites\n",
            sum(res$n_sites < min_sites, na.rm = TRUE), min_sites))
res <- res[n_sites >= min_sites]
fwrite(res, file.path(FIG_DIR, "Table_HybridIndex_SFS.csv"))

bypop <- res[, .(n = .N, HI_mean = mean(HI), HI_sd = sd(HI), HI_median = median(HI),
                 IH_mean = mean(IH), IH_sd = sd(IH),
                 mean_sites = round(mean(n_sites))), by = pop][order(HI_mean)]
fwrite(bypop, file.path(FIG_DIR, "Table_HybridIndex_SFS_by_pop.csv"))
cat("\nPer population (sorted by mean HI):\n"); print(bypop, digits = 3)

# --- Coverage check (Xavier's point): HI/IH should not track depth --------
ct <- res[!pop %in% c("JAY", "LLS"),
          .(r_HI_sites = cor(HI, n_sites, method = "spearman"),
            r_IH_sites = cor(IH, n_sites, method = "spearman"))]
cat("\nSpearman correlation with number of covered sites (Kivalliq fish):\n"); print(ct, digits = 3)

# --- Triangle plot -------------------------------------------------------
region <- c(AKL = "Rankin Inlet", AUL = "Rankin Inlet", CRB = "Rankin Inlet",
            DIA = "Rankin Inlet", MEL = "Rankin Inlet", HOR = "Baker Lake",
            ITI = "Naujaat", KGJ = "Naujaat", NOP = "Naujaat", PAM = "Naujaat",
            SUP = "Naujaat", TIN = "Naujaat", WHI = "Naujaat",
            JAY = "Arctic reference (JAY)", LLS = "Atlantic reference (LLS)")
res[, group := factor(region[pop], levels = unique(region))]
cols <- c("Rankin Inlet" = "#D55E00", "Baker Lake" = "#009E73", "Naujaat" = "#0072B2",
          "Arctic reference (JAY)" = "grey20", "Atlantic reference (LLS)" = "grey60")
env <- data.frame(x = c(0, 0.5, 1), y = c(0, 1, 0))
p <- ggplot(res, aes(HI, IH, colour = group)) +
    geom_polygon(data = env, aes(x, y), inherit.aes = FALSE,
                 fill = NA, colour = "grey50", linetype = 2, linewidth = 0.3) +
    annotate("text", x = 0.5, y = 1.03, label = "F1", size = 3) +
    annotate("text", x = 0.5, y = 0.53, label = "F2", size = 3) +
    annotate("point", x = 0.5, y = 0.5, shape = 4, size = 2) +
    geom_point(size = 1.4, alpha = 0.8) +
    scale_colour_manual(values = cols, name = NULL) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1.05)) +
    labs(x = "Hybrid index (proportion of Atlantic alleles)",
         y = "Interancestry heterozygosity") +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(FIG_DIR, "Fig_Triangle_SFS.png"), p, width = 6, height = 6.5, dpi = 300)
ggsave(file.path(FIG_DIR, "Fig_Triangle_SFS.pdf"), p, width = 6, height = 6.5)

# --- Old (GL average) vs new (SFS) --------------------------------------
if (file.exists(OLD_TAB)) {
    old <- fread(OLD_TAB)
    m <- merge(res[, .(bam, pop, HI_new = HI, IH_new = IH)],
               old[, .(bam, HI_old = HI, IH_old = IH)], by = "bam")
    if (nrow(m) > 0) {
        long <- rbind(m[, .(pop, metric = "HI", old = HI_old, new = HI_new)],
                      m[, .(pop, metric = "IH", old = IH_old, new = IH_new)])
        q <- ggplot(long, aes(old, new)) +
            geom_abline(linetype = 2, colour = "grey50") +
            geom_point(size = 0.8, alpha = 0.6) +
            facet_wrap(~ metric, scales = "free") +
            labs(x = "Previous (mean of genotype likelihoods)", y = "Per-individual SFS") +
            theme_bw(base_size = 9)
        ggsave(file.path(FIG_DIR, "Fig_HI_old_vs_SFS.png"), q, width = 7, height = 3.5, dpi = 300)
        cat(sprintf("\nOld vs new (n = %d): Spearman r HI = %.3f, IH = %.3f\n", nrow(m),
                    cor(m$HI_old, m$HI_new, method = "spearman"),
                    cor(m$IH_old, m$IH_new, method = "spearman")))
        pr <- m[, .(HI_old = mean(HI_old), HI_new = mean(HI_new),
                    IH_old = mean(IH_old), IH_new = mean(IH_new)), by = pop][order(HI_new)]
        cat("Population means, old vs new:\n"); print(pr, digits = 3)
    }
}
cat("\nOutputs in", FIG_DIR, "\n")
