#!/usr/bin/env Rscript
# 20B_plot_depth.R - Boxplots of mean depth per population (output of 20A).
# Run from the pipeline root. Writes 04_figures/depth/FigS_depth_by_pop.png
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
f <- list.files("27_depth", "\\.depth\\.tsv$", full.names = TRUE)
d <- rbindlist(lapply(f, fread, header = FALSE, col.names = c("id", "pop", "depth")))
ord <- c("JAY","HOR","AKL","AUL","CRB","DIA","MEL","ITI","KGJ","NOP","PAM","SUP","TIN","WHI","LLS")
d[, pop := factor(pop, levels = intersect(ord, unique(pop)))]
print(d[, .(n = .N, mean = round(mean(depth), 2), median = round(median(depth), 2),
            min = round(min(depth), 2), max = round(max(depth), 2)), by = pop][order(pop)])
k <- d[!pop %in% c("JAY","LLS")]
kt <- kruskal.test(depth ~ pop, data = k)
cat(sprintf("\nKruskal-Wallis among the 13 Kivalliq populations: chi2 = %.1f, p = %.3g\n",
            kt$statistic, kt$p.value))
dir.create("04_figures/depth", showWarnings = FALSE, recursive = TRUE)
p <- ggplot(d, aes(pop, depth)) + geom_boxplot(outlier.size = 0.6, fill = "grey90") +
    geom_jitter(width = 0.15, size = 0.5, alpha = 0.5) +
    labs(x = NULL, y = "Mean depth (x)") + theme_bw(base_size = 9)
ggsave("04_figures/depth/FigS_depth_by_pop.png", p, width = 7, height = 3.5, dpi = 300)
fwrite(d, "04_figures/depth/Table_depth_by_individual.csv")
