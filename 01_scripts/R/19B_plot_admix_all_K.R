#!/usr/bin/env Rscript
# =============================================================================
# 19B_plot_admix_all_K.R - NGSadmix barplots for ALL K (supplementary figures)
#   global : K = 2-15   rankin : K = 2-7   naujaat : K = 2-9
#
# - Best replicate (highest likelihood) for each K, same style as Fig. 2b/3.
# - Colours are anchored on the K shown in the main figures (global 8,
#   Rankin 2, Naujaat 5; same colours as Fig. 2b and 3) and carried to the
#   other K by matching clusters between neighbouring K (correlation of Q).
# - Each panel gives the number of replicates within 2 log-likelihood units
#   of the best one (convergence, asked by X. Dallaire).
#
# Usage (from the pipeline root, < 2 min, no sbatch needed):
#   $RSCRIPT 01_scripts/R/19B_plot_admix_all_K.R $PWD
# Output: 99_figures/heredity/FigS_admix_{global,rankin,naujaat}_allK.{pdf,png,tiff}
#         99_tables/supp/Table_admix_convergence.csv
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
BASE_DIR <- if (length(args) >= 1) args[1] else getwd()
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "fig_common.R"))

FIG_DIR <- file.path(BASE_DIR, "99_figures", "heredity")
TAB_DIR <- file.path(BASE_DIR, "99_tables", "supp")
dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
INFO <- file.path(BASE_DIR, "02_info")

# 12 Tol colours + 3 extra (distinct) colours for K up to 15
EXTRA <- c("#E69F00", "#000000", "#999933")
ZONES <- list(
  global  = list(name = "All populations", Ks = 2:15, K0 = 8, regions = TRUE,
                 bam = file.path(INFO, "bam.filelist"),
                 pal = c(CLUSTER_COLORS, EXTRA)),
  rankin  = list(name = "Rankin Inlet", Ks = 2:7, K0 = 2, regions = FALSE,
                 bam = file.path(INFO, "bamlists", "rankin.bamlist"),
                 pal = unique(c(PALETTE_RANKIN, CLUSTER_COLORS, EXTRA))),
  naujaat = list(name = "Naujaat", Ks = 2:9, K0 = 5, regions = FALSE,
                 bam = file.path(INFO, "bamlists", "naujaat.bamlist"),
                 pal = unique(c(PALETTE_NAUJAAT, CLUSTER_COLORS, EXTRA)),
                 order = c("SUP", "TIN", "NOP", "PAM", "KGJ", "ITI", "WHI")))

conv_tab <- NULL
for (zn in names(ZONES)) {
  z <- ZONES[[zn]]
  adir <- file.path(BASE_DIR, "05_admixture", zn)
  lnL <- parse_all_lnL(adir, zn)
  Ks <- intersect(z$Ks, unique(lnL$K))
  if (!length(Ks)) { cat("No runs for", zn, "\n"); next }

  # convergence: replicates within 2 lnL units of the best
  conv <- do.call(rbind, lapply(Ks, function(K) {
    l <- lnL$lnL[lnL$K == K]
    data.frame(zone = zn, K = K, n_rep = length(l), best_lnL = max(l),
               n_within2 = sum(max(l) - l <= 2))
  }))
  conv_tab <- rbind(conv_tab, conv)

  geo <- POP_ORDER_GEO
  if (!is.null(z$order)) POP_ORDER_GEO <<- c(z$order, setdiff(geo, z$order))

  # colour chain: anchor K0 (as in the main figure), then outwards
  qf <- setNames(lapply(Ks, function(K) best_qopt(adir, zn, K)), Ks)
  refs <- list()
  K0 <- if (z$K0 %in% Ks) z$K0 else Ks[1]
  refs[[as.character(K0)]] <- admix_colour_ref(qf[[as.character(K0)]], z$bam, z$pal)
  for (K in Ks[Ks > K0])
    refs[[as.character(K)]] <- admix_colour_ref(qf[[as.character(K)]], z$bam, z$pal,
                                                ref = refs[[as.character(K - 1)]])
  for (K in rev(Ks[Ks < K0]))
    refs[[as.character(K)]] <- admix_colour_ref(qf[[as.character(K)]], z$bam, z$pal,
                                                ref = refs[[as.character(K + 1)]])

  plots <- lapply(Ks, function(K) {
    r <- if (K == K0) NULL else refs[[as.character(if (K > K0) K - 1 else K + 1)]]
    cv <- conv[conv$K == K, ]
    plot_admix(qf[[as.character(K)]], z$bam, show_regions = z$regions,
               palette = z$pal, ref = r) +
      labs(subtitle = sprintf("K = %d (%d/%d replicates within 2 lnL)%s", K,
                              cv$n_within2, cv$n_rep, if (K == K0) "  [main text]" else "")) +
      theme(plot.subtitle = element_text(size = 7, hjust = 0))
  })
  POP_ORDER_GEO <<- geo

  ncol <- 2
  nrow <- ceiling(length(plots) / ncol)
  fig <- wrap_plots(plots, ncol = ncol, byrow = FALSE) +
    plot_annotation(title = z$name, theme = theme(plot.title = element_text(size = 9, face = "bold")))
  save_fig(fig, FIG_DIR, paste0("FigS_admix_", zn, "_allK"),
           WIDTH_2COL, 0.2 + nrow * 1.25)
}
write.csv(conv_tab, file.path(TAB_DIR, "Table_admix_convergence.csv"), row.names = FALSE)
print(conv_tab, row.names = FALSE)
