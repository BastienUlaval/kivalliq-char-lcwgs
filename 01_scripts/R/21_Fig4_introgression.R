#!/usr/bin/env Rscript
# =============================================================================
# 21_Fig4_introgression.R — Figure 4 (Heredity): Atlantic introgression
#   Merges the old Fig. 4 (D-statistics) and Fig. 5 (triangle plot), as
#   suggested by X. Dallaire.
#   (a) D(JAY, pop; LLS, DV) per population, +/- 3 SE (block jackknife)
#   (b) Hybrid index (HI) per fish, population mean
#   (a) and (b) list the populations vertically, sorted by increasing D
#   (c) Triangle plot HI vs interancestry heterozygosity (IH), zoomed on
#       HI 0-0.3, with the HWE expectation IH = 2 HI (1 - HI); inset = full
#       triangle with JAY and LLS (zoom area in red)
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

# Shared population axis for (a) and (b): populations listed vertically,
# sorted by increasing D (lowest at the top), so the two panels line up
D_ORDER <- as.character(tab[order(D), pop])
AXIS_ORDER <- c("JAY", D_ORDER)                # Arctic reference on top
pop_axis <- scale_y_discrete(limits = rev(AXIS_ORDER))
tab[, pop_d := factor(as.character(pop), levels = AXIS_ORDER)]
# Kivalliq fish + JAY (reference shown in b and c)
kivj <- hi[pop %in% AXIS_ORDER]
kivj[, pop_d := factor(as.character(pop), levels = AXIS_ORDER)]
COLS_J   <- c(POP_COLORS, JAY = "black")
SHAPES_J <- c(setNames(rep(16, length(POP_COLORS)), names(POP_COLORS)), JAY = 4)

# --- (a) D per population -------------------------------------------------------
pa <- ggplot(tab, aes(D, pop_d, colour = region)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
    geom_errorbarh(aes(xmin = D - 3 * SE, xmax = D + 3 * SE), height = 0, linewidth = 0.4) +
    geom_point(aes(shape = region), size = 1.8) +
    annotate("text", x = 0.005, y = "JAY", label = "H1 (Arctic reference)",
             hjust = 0, size = 2.3, colour = "grey30") +
    pop_axis +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    scale_shape_manual(values = REGION_SHAPES, name = NULL) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(y = NULL, x = "D(JAY, pop; LLS, DV)") +
    theme_hered() +
    theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1),
          legend.background = element_blank())

# --- (b) HI per fish -----------------------------------------------------------
set.seed(1)
pb <- ggplot(kivj, aes(HI, pop_d)) +
    geom_jitter(aes(colour = pop, shape = pop), width = 0, height = 0.2, size = 0.6, alpha = 0.7) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 1.8,
                 fill = "white", colour = "black", stroke = 0.4,
                 orientation = "y") +
    pop_axis +
    scale_colour_manual(values = COLS_J, guide = "none") +
    scale_shape_manual(values = SHAPES_J, guide = "none") +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(y = NULL, x = "Hybrid index (HI)") +
    theme_hered()

# --- (c) Triangle plot, zoomed -------------------------------------------------
hwe <- data.frame(HI = seq(0, HI_ZOOM, length.out = 200))
hwe$IH <- 2 * hwe$HI * (1 - hwe$HI)
YMAX_C <- 2 * HI_ZOOM * (1 - HI_ZOOM) * 1.05
edge <- data.frame(HI = c(0, YMAX_C / 2), IH = c(0, YMAX_C))      # IH = 2 HI (F1 side), stops at the top
jay <- hi[pop == "JAY"]
pc <- ggplot(kivj, aes(HI, IH)) +
    geom_line(data = edge, linetype = 2, linewidth = 0.3, colour = "grey50") +
    geom_line(data = hwe, linewidth = 0.4, colour = "black") +
    geom_point(aes(colour = pop, shape = pop), size = 0.8, alpha = 0.8) +
    scale_colour_manual(values = COLS_J, breaks = AXIS_ORDER, name = NULL) +
    scale_shape_manual(values = SHAPES_J, breaks = AXIS_ORDER, name = NULL) +
    coord_cartesian(xlim = c(0, HI_ZOOM), ylim = c(0, 2 * HI_ZOOM * (1 - HI_ZOOM) * 1.05),
                    expand = FALSE, clip = "off") +   # clip off: JAY crosses sit on the axes
    labs(x = "Hybrid index (HI)", y = "Interancestry heterozygosity (IH)") +
    theme_hered() +
    guides(colour = guide_legend(ncol = 2, override.aes = list(size = 1.5, alpha = 1)),
           shape  = guide_legend(ncol = 2)) +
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

# Inset: full triangle (all fish, JAY and LLS), zoom area in red
YMAX_ZOOM <- 2 * HI_ZOOM * (1 - HI_ZOOM) * 1.05
hwe_full <- data.frame(HI = seq(0, 1, length.out = 200))
hwe_full$IH <- 2 * hwe_full$HI * (1 - hwe_full$HI)
tri <- data.frame(HI = c(0, 0.5, 1, 0), IH = c(0, 1, 0, 0))
allf <- hi[pop %in% c(AXIS_ORDER, "LLS")]
pin <- ggplot(allf, aes(HI, IH)) +
    geom_path(data = tri, linetype = 2, linewidth = 0.25, colour = "grey50") +
    geom_line(data = hwe_full, linewidth = 0.3) +
    annotate("rect", xmin = 0, xmax = HI_ZOOM, ymin = 0, ymax = YMAX_ZOOM,
             fill = NA, colour = "#B2182B", linewidth = 0.35) +
    annotate("text", x = 0.5, y = 1, label = "F1", size = 1.8, vjust = -0.4) +
    geom_point(aes(colour = pop, shape = pop), size = 0.35) +
    scale_colour_manual(values = c(COLS_J, LLS = "grey50"), guide = "none") +
    scale_shape_manual(values = c(SHAPES_J, LLS = 16), guide = "none") +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1.1), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_hered(base_size = 6) +
    theme(plot.background = element_rect(fill = "white", colour = "grey60", linewidth = 0.3),
          plot.margin = margin(3, 4, 2, 2))
pc <- pc + inset_element(pin, left = 0.03, bottom = 0.56, right = 0.45, top = 0.99,
                         align_to = "panel", ignore_tag = TRUE)
# Panel letters set by hand (automatic tags skip or shift with an inset)
pa <- pa + labs(tag = "a"); pb <- pb + labs(tag = "b")
pc[[1]] <- pc[[1]] + labs(tag = "c"); pd <- pd + labs(tag = "d")

fig4 <- (pa | pb) / (pc | pd)
save_fig(fig4, FIG_DIR, "Fig4_introgression", WIDTH_2COL, WIDTH_2COL * 0.85)
cat("Table ->", file.path(TAB_DIR, "Table_Introgression_by_pop.csv"), "\n")
