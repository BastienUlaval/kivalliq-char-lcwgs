#!/usr/bin/env Rscript
# =============================================================================
# 22_population_correlations.R - correlations among population-level values
#   reported in the Results (13 Kivalliq populations):
#   - pi vs mean hybrid index (Pearson)
#   - pi vs mean sequencing depth, without HOR (Pearson)
#   - weighted FST with JAY vs mean hybrid index (Pearson)
#   - D vs mean hybrid index (Pearson and Spearman; also printed by 21_Fig5)
#   - ratio HI / D per population
#
# Inputs (from the pipeline root):
#   99_tables/main/Table_Diversity.csv           07_thetas.sh (masked), cols Pop, pi
#   99_tables/main/Table_Introgression_by_pop.csv 21_Fig5_introgression.R
#   99_tables/supp/Table_depth_by_pop.csv        20B_FigS_depth.R
#   27_jay_fst/pairs/JAY_*.tsv                   13E_jay_fst.sh (REF POP unweighted weighted)
# Usage:
#   $RSCRIPT 01_scripts/R/22_population_correlations.R $PWD
#   env: JAY_DIR (default 27_jay_fst/pairs)
# Output: 99_tables/main/Table_population_values.csv (one row per population)
#         99_tables/main/Table_population_correlations.csv
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
BASE_DIR <- if (length(args) >= 1) args[1] else getwd()
f <- function(...) file.path(BASE_DIR, ...)

dv  <- read.csv(f("99_tables", "main", "Table_Diversity.csv"))
dv  <- data.frame(pop = dv$Pop, pi = dv$pi)
it  <- read.csv(f("99_tables", "main", "Table_Introgression_by_pop.csv"))
it  <- it[, c("pop", "region", "D", "HI")]
dp  <- read.csv(f("99_tables", "supp", "Table_depth_by_pop.csv"))
dp  <- data.frame(pop = dp$pop, depth = dp$mean)
jd  <- f(Sys.getenv("JAY_DIR", "27_jay_fst/pairs"))
jf  <- list.files(jd, pattern = "^JAY_.*\\.tsv$", full.names = TRUE)
if (!length(jf)) stop("No JAY_*.tsv in ", jd)
jay <- do.call(rbind, lapply(jf, function(x) {
  y <- read.delim(x, header = FALSE)
  data.frame(pop = y$V2[1], fst_jay = y$V4[1])
}))

tab <- Reduce(function(a, b) merge(a, b, by = "pop"), list(it, dv, dp, jay))
tab$HI_over_D <- tab$HI / tab$D
if (nrow(tab) != 13) warning("Expected 13 populations, got ", nrow(tab))

one <- function(label, x, y, method = "pearson") {
  ct <- cor.test(x, y, method = method, exact = FALSE)
  data.frame(test = label, method = method, n = length(x),
             r = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3))
}
noH <- tab$pop != "HOR"
res <- rbind(
  one("pi vs hybrid index", tab$pi, tab$HI),
  one("pi vs depth (without HOR)", tab$pi[noH], tab$depth[noH]),
  one("FST with JAY vs hybrid index", tab$fst_jay, tab$HI),
  one("D vs hybrid index", tab$D, tab$HI),
  one("D vs hybrid index", tab$D, tab$HI, "spearman"))
print(res, row.names = FALSE)
cat("\nHI / D per population:\n")
print(tab[order(tab$HI_over_D), c("pop", "D", "HI", "HI_over_D")], row.names = FALSE, digits = 3)

dir.create(f("99_tables", "main"), showWarnings = FALSE, recursive = TRUE)
write.csv(tab, f("99_tables", "main", "Table_population_values.csv"), row.names = FALSE)
write.csv(res, f("99_tables", "main", "Table_population_correlations.csv"), row.names = FALSE)
