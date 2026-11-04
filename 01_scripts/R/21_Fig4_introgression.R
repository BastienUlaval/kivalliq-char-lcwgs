#!/usr/bin/env Rscript
# =============================================================================
# 21_Fig4_introgression.R — Figure 4 (Heredity): Atlantic introgression
#   Merges the old Fig. 4 (D-statistics) and Fig. 5 (triangle plot), as
#   suggested by X. Dallaire.
#   (a) D(JAY, pop; LLS, DV) per population, +/- 3 SE (block jackknife)
#   (b) Hybrid index (HI) per fish, population mean
#   (c) Triangle plot HI vs interancestry heterozygosity (IH), zoomed on
#       HI 0-0.3, with the HWE expectation IH = 2 HI (1 - HI)
#   (d) D vs mean HI per population
#
# Inputs:
#   <base_dir>/<TRI_DIR>/Table_HybridIndex_SFS.csv    one row per fish (10K / 26G)
#   <base_dir>/<DSTAT_DIR>/*_Dstat.Observed.txt       ANGSD estAvgError output
# Environment (optional):
#   TRI_DIR   default 04_figures/triangle_sfs_v2
#   DSTAT_DIR default 14_dstats_allsites
#
# Usage:
#   Rscript 21_Fig4_introgression.R <base_dir> [<r_lib_path>]
# Outputs:
#   <base_dir>/99_figures/heredity/Fig4_introgression.{pdf,png,tiff}
#   <base_dir>/99_tables/main/Table_Introgression_by_pop.csv
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 21_Fig4_introgression.R <base_dir> [<r_lib_path>]")
BASE_DIR <- args[1]
if (length(args) >= 2) .libPaths(args[2])
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "fig_common.R"))
suppressPackageStartupMessages(library(data.table))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)

TRI_DIR   <- file.path(BASE_DIR, Sys.getenv("TRI_DIR",   "04_figures/triangle_sfs_v2"))
DSTAT_DIR <- file.path(BASE_DIR, Sys.getenv("DSTAT_DIR", "14_dstats_allsites"))
FIG_DIR   <- file.path(BASE_DIR, "99_figures", "heredity")
TAB_DIR   <- file.path(BASE_DIR, "99_tables", "main")
HI_ZOOM   <- 0.30     # upper limit of the triangle zoom
dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)

# --- D-statistics -------------------------------------------------------------
dfiles <- list.files(DSTAT_DIR, "_Dstat\\.Observed\\.txt$", full.names = TRUE)
if (!length(dfiles)) stop("No *_Dstat.Observed.txt in ", DSTAT_DIR)
dst <- rbindlist(lapply(dfiles, function(f) {
    x <- fread(f, header = TRUE, check.names = TRUE)
    setnames(x, 1:12, c("D", "JK_D", "V_JK_D", "Z", "p", "nABBA", "nBABA",
                        "nBlocks", "H1", "H2", "H3", "H4"))
    x[H1 == "JAY" & H3 == "LLS"]
}))
dst <- unique(dst, by = "H2")[, .(pop = H2, D, SE = sqrt(V_JK_D), Z)]
cat("D-statistics read for", nrow(dst), "populations\n")

# --- Hybrid index ---------------------------------------------------------------
hi <- fread(file.path(TRI_DIR, "Table_HybridIndex_SFS.csv"))
kiv <- hi[pop %in% POP_ORDER_GEO]
kiv[, pop := factor(pop, levels = POP_ORDER_GEO)]
kiv[, region := factor(POP_REGION[as.character(pop)], levels = REGION_ORDER)]
ref <- hi[pop %in% c("JAY", "LLS"), .(HI = mean(HI), IH = mean(IH)), by = pop]
cat("Reference means:\n"); print(ref, digits = 3)

bypop <- kiv[, .(n = .N, HI = mean(HI), HI_sd = sd(HI), IH = mean(IH)), by = .(pop, region)]
bypop[, IH_hwe := 2 * HI * (1 - HI)]
bypop[, IH_ratio := IH / IH_hwe]
tab <- merge(bypop, dst, by = "pop")
tab[, pop := factor(pop, levels = POP_ORDER_GEO)]
setorder(tab, pop)
fwrite(tab[, .(pop, region, n, D = round(D, 4), SE_D = round(SE, 4), Z = round(Z, 1),
               HI = round(HI, 4), HI_sd = round(HI_sd, 4), IH = round(IH, 4),
               IH_hwe = round(IH_hwe, 4), IH_ratio = round(IH_ratio, 3),
               HI_over_D = round(HI / D, 3))],
       file.path(TAB_DIR, "Table_Introgression_by_pop.csv"))

ct <- cor.test(tab$D, tab$HI, method = "pearson")
cs <- cor.test(tab$D, tab$HI, method = "spearman", exact = FALSE)
cat(sprintf("D vs HI: Pearson r = %.3f (p = %.2g), Spearman rho = %.3f\n",
            ct$estimate, ct$p.value, cs$estimate))

# Shared x axis for (a) and (b): geographic order, regions as background bands
region_bands <- function() {
    br <- data.frame(pop = factor(POP_ORDER_GEO, levels = POP_ORDER_GEO),
                     region = factor(POP_REGION[POP_ORDER_GEO], levels = REGION_ORDER))
    br$x <- as.integer(br$pop)
    b <- aggregate(x ~ region, br, range)
    data.frame(region = b$region, xmin = b$x[, 1] - 0.5, xmax = b$x[, 2] + 0.5)
}
bands <- region_bands()
band_layer <- list(
    scale_x_discrete(limits = POP_ORDER_GEO),   # discrete axis set first, so the bands can use numeric x
    geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, fill = region),
              ymin = -Inf, ymax = Inf, alpha = 0.08, inherit.aes = FALSE))

# --- (a) D per population -------------------------------------------------------
pa <- ggplot(tab, aes(pop, D, colour = region)) +
    band_layer +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
    geom_errorbar(aes(ymin = D - 3 * SE, ymax = D + 3 * SE), width = 0, linewidth = 0.4) +
    geom_point(aes(shape = region), size = 1.8) +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    scale_fill_manual(values = REGION_COLORS, guide = "none") +
    scale_shape_manual(values = REGION_SHAPES, name = NULL) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "D(JAY, pop; LLS, DV)") +
    theme_hered() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          legend.position = "none")

# --- (b) HI per fish -----------------------------------------------------------
set.seed(1)
pb <- ggplot(kiv, aes(pop, HI)) +
    band_layer +
    geom_hline(yintercept = ref[pop == "JAY", HI], linetype = 2, linewidth = 0.3, colour = "grey30") +
    geom_jitter(aes(colour = pop), width = 0.2, height = 0, size = 0.6, alpha = 0.7) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 1.8,
                 fill = "white", colour = "black", stroke = 0.4) +
    scale_colour_manual(values = POP_COLORS, guide = "none") +
    scale_fill_manual(values = REGION_COLORS, guide = "none") +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Hybrid index (HI)") +
    theme_hered() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

# --- (c) Triangle plot, zoomed -------------------------------------------------
hwe <- data.frame(HI = seq(0, HI_ZOOM, length.out = 200))
hwe$IH <- 2 * hwe$HI * (1 - hwe$HI)
edge <- data.frame(HI = c(0, HI_ZOOM), IH = c(0, 2 * HI_ZOOM))   # IH = 2 HI (F1 side)
jay <- hi[pop == "JAY"]
pc <- ggplot(kiv, aes(HI, IH)) +
    geom_line(data = edge, linetype = 2, linewidth = 0.3, colour = "grey50") +
    geom_line(data = hwe, linewidth = 0.4, colour = "black") +
    geom_point(data = jay, colour = "grey50", shape = 1, size = 0.9) +
    geom_point(aes(colour = pop), size = 0.8, alpha = 0.8) +
    scale_colour_manual(values = POP_COLORS, breaks = POP_ORDER_GEO, name = NULL) +
    coord_cartesian(xlim = c(0, HI_ZOOM), ylim = c(0, 2 * HI_ZOOM * (1 - HI_ZOOM) * 1.05),
                    expand = FALSE) +
    labs(x = "Hybrid index (HI)", y = "Interancestry heterozygosity (IH)") +
    theme_hered() +
    guides(colour = guide_legend(ncol = 2, override.aes = list(size = 1.5, alpha = 1))) +
    theme(legend.position = c(0.98, 0.02),
          legend.justification = c(1, 0), legend.key.size = unit(2.5, "mm"),
          legend.background = element_blank())

# --- (d) D vs HI ---------------------------------------------------------------
# Labels: one per population, except the five Rankin Inlet pops (tight
# cluster) which get a single label
lab_pop <- tab[region != "Rankin Inlet"]
lab_rk  <- tab[region == "Rankin Inlet", .(D = min(D), HI = max(HI), pop = "Rankin Inlet")]
lab_layer <- list(
    if (has_repel) ggrepel::geom_text_repel(data = lab_pop, aes(label = pop), size = 2.2,
                                            min.segment.length = 0.2, seed = 1)
    else geom_text(data = lab_pop, aes(label = pop), size = 2.2, nudge_y = 0.008),
    geom_text(data = lab_rk, aes(label = pop), size = 2.2, hjust = 1.1, vjust = -0.6))
pd <- ggplot(tab, aes(D, HI)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.3,
                colour = "grey50", linetype = 2) +
    geom_errorbarh(aes(xmin = D - 3 * SE, xmax = D + 3 * SE, colour = region),
                   height = 0, linewidth = 0.3) +
    geom_point(aes(colour = region, shape = region), size = 1.8) +
    lab_layer +
    annotate("text", x = min(tab$D), y = max(tab$HI), hjust = 0, vjust = 1, size = 2.5,
             label = sprintf("r = %.2f", ct$estimate)) +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    scale_shape_manual(values = REGION_SHAPES, name = NULL) +
    labs(x = "D(JAY, pop; LLS, DV)", y = "Mean hybrid index (HI)") +
    theme_hered() +
    theme(legend.position = c(0.98, 0.02),
          legend.justification = c(1, 0), legend.background = element_blank())

fig4 <- (pa | pb) / (pc | pd) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold"))
save_fig(fig4, FIG_DIR, "Fig4_introgression", WIDTH_2COL, WIDTH_2COL * 0.85)
cat("Table ->", file.path(TAB_DIR, "Table_Introgression_by_pop.csv"), "\n")
