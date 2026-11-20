#!/usr/bin/env Rscript
# =============================================================================
# 06C_FigS5_fst_with_JAY.R - Fig. S5: pairwise FST heat map of the 13 Kivalliq
#   populations (06_fst.sh), with FST to the Arctic reference JAY (13E_jay_fst.sh)
#   added as a separate row under the heat map.
#
# The two sets of values are NOT computed the same way, so JAY has its own
# colour scale and is drawn apart from the matrix:
#   - 13 x 13 matrix: SNPs variable in the Kivalliq (MAF 0.05), equal sample
#     sizes, realSFS default estimator (06_fst.sh)
#   - JAY row: all sites on the deviant-masked genome, all fish, Hudson
#     estimator (-whichFst 1) (13E_jay_fst.sh)
#
# Usage (pipeline root, login node, < 1 min):
#   $RSCRIPT 01_scripts/R/06C_FigS5_fst_with_JAY.R $PWD
#   env: FST_FILE (default 07_fst/fst_results.tsv), JAY_DIR (27_jay_fst/pairs)
# Output: 99_figures/heredity/FigS5_FST_heatmap_JAY.{pdf,png,tiff}
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
BASE_DIR <- if (length(args) >= 1) args[1] else getwd()
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "fig_common.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

FST_FILE <- file.path(BASE_DIR, Sys.getenv("FST_FILE", "07_fst/fst_results.tsv"))
JAY_DIR  <- file.path(BASE_DIR, Sys.getenv("JAY_DIR", "27_jay_fst/pairs"))
POPS <- c("AKL", "AUL", "CRB", "DIA", "MEL", "HOR", "ITI", "KGJ", "NOP", "PAM", "SUP", "TIN", "WHI")

# --- 13 x 13 matrix ------------------------------------------------------------
fst <- read.delim(FST_FILE)
m <- rbind(data.frame(P1 = fst$Pop1, P2 = fst$Pop2, FST = fst$Fst_weighted),
           data.frame(P1 = fst$Pop2, P2 = fst$Pop1, FST = fst$Fst_weighted))
m <- m[m$P1 %in% POPS & m$P2 %in% POPS, ]
m$P1 <- factor(m$P1, levels = POPS); m$P2 <- factor(m$P2, levels = rev(POPS))

# --- JAY row ---------------------------------------------------------------------
jf <- list.files(JAY_DIR, pattern = "^JAY_.*\\.tsv$", full.names = TRUE)
if (!length(jf)) stop("No JAY_*.tsv in ", JAY_DIR)
jay <- do.call(rbind, lapply(jf, function(f) {
  x <- read.delim(f, header = FALSE)
  data.frame(P1 = x$V2[1], FST = x$V4[1])          # columns: REF POP unweighted weighted
}))
jay <- jay[jay$P1 %in% POPS, ]
jay$P1 <- factor(jay$P1, levels = POPS); jay$P2 <- "JAY"
cat("JAY pairs found:", nrow(jay), "of", length(POPS), "\n")

base_theme <- theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.title = element_blank(),
        axis.text = element_text(face = "bold"))

p_mat <- ggplot(m, aes(P1, P2, fill = FST)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", FST)), size = 2.2) +
  scale_fill_gradient(low = "white", high = "darkred", limits = c(0, NA),
                      name = expression(F[ST] ~ "(Kivalliq SNPs)")) +
  scale_x_discrete(drop = FALSE) +
  base_theme + theme(aspect.ratio = 1, axis.text.x = element_blank())

p_jay <- ggplot(jay, aes(P1, P2, fill = FST)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", FST)), size = 2.2) +
  scale_fill_gradient(low = "white", high = "#08306B", limits = c(0, NA),
                      name = expression(F[ST] ~ "with JAY (all sites)")) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(labels = "JAY") +
  base_theme + theme(aspect.ratio = 1 / length(POPS)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

fig <- p_mat / plot_spacer() / p_jay +
  plot_layout(heights = c(13, 0.4, 1), guides = "collect") &
  theme(legend.position = "right", legend.title = element_text(size = 8))
save_fig(fig, file.path(BASE_DIR, "99_figures", "heredity"), "FigS5_FST_heatmap_JAY",
         WIDTH_2COL, WIDTH_2COL * 0.92)
