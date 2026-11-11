#!/usr/bin/env Rscript
# =============================================================================
# 20B_FigS_depth.R - Supplementary figure: genome-wide mean depth per fish
#   (mosdepth, 20A_depth_mosdepth.sh), boxplots by population, same order and
#   colours as the main figures. The references JAY and LLS are shown on the
#   right (LLS has a much higher depth, so the y axis is on a log scale).
#
# Usage (from the pipeline root):
#   cat 27_depth/*.depth.tsv > depth_by_ind.tsv
#   $RSCRIPT 01_scripts/R/20B_FigS_depth.R $PWD [depth_by_ind.tsv]
# Output: 99_figures/heredity/FigS_depth_by_pop.{pdf,png,tiff}
#         99_tables/supp/Table_depth_by_pop.csv
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
BASE_DIR <- if (length(args) >= 1) args[1] else getwd()
IN <- if (length(args) >= 2) args[2] else file.path(BASE_DIR, "depth_by_ind.tsv")
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "fig_common.R"))

d <- read.table(IN, col.names = c("id", "pop", "depth"))
REFS <- c("JAY", "LLS")
d$zone <- ifelse(d$pop %in% REFS, "References", POP_REGION[d$pop])
d$zone <- factor(d$zone, levels = c(REGION_ORDER, "References"))
d$pop  <- factor(d$pop, levels = c(POP_ORDER_GEO, REFS))
d <- droplevels(d)
cols <- c(POP_COLORS, JAY = "grey35", LLS = "grey65")

tab <- do.call(rbind, lapply(split(d, d$pop), function(x)
  data.frame(pop = x$pop[1], zone = x$zone[1], n = nrow(x),
             mean = round(mean(x$depth), 2), median = round(median(x$depth), 2),
             min = min(x$depth), max = max(x$depth))))
dir.create(file.path(BASE_DIR, "99_tables", "supp"), showWarnings = FALSE, recursive = TRUE)
write.csv(tab, file.path(BASE_DIR, "99_tables", "supp", "Table_depth_by_pop.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
k <- d$depth[!d$pop %in% REFS]
cat(sprintf("\nKivalliq: n = %d, mean = %.2fx, range %.2f-%.2fx\n", length(k), mean(k), min(k), max(k)))

p <- ggplot(d, aes(pop, depth, fill = pop)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.3, alpha = 0.6) +
  geom_jitter(aes(colour = pop), width = 0.15, height = 0, size = 0.7) +
  geom_hline(yintercept = mean(k), linetype = "dashed", linewidth = 0.3, colour = "grey30") +
  facet_grid(. ~ zone, scales = "free_x", space = "free_x",
             labeller = labeller(zone = c(ZONE_SHORT, References = "References"))) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_colour_manual(values = cols, guide = "none") +
  scale_y_log10(breaks = c(1, 1.5, 2, 3, 5, 8)) +
  labs(x = NULL, y = "Mean depth per fish (X, log scale)") +
  theme_hered() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        panel.border = element_rect(fill = NA, linewidth = 0.3),
        strip.background = element_blank())
save_fig(p, file.path(BASE_DIR, "99_figures", "heredity"), "FigS_depth_by_pop",
         WIDTH_2COL, WIDTH_2COL * 0.45)
