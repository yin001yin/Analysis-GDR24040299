#!/usr/bin/env Rscript
# =====================================================================
# monocle_heatmap.R
#
# plot_pseudotime_heatmap along the Monocle2 trajectory
#
# Inputs  : Trajectory.obj.rds (from monocle_pseudotime.R) + gene.list
# Outputs (into outdir):
#   - figure: Diff.pseudotime_heatmap.pdf

in1 = "Trajectory.obj.rds"
library(monocle)
library(igraph)
library(dplyr)
mnc_obj <- readRDS(in1)
#gene.list.xls: List of genes of interest, one id per line
sig_gene_names=readLines("gene.list.xls")
nstates <- 3
p3 <- plot_pseudotime_heatmap(mnc_obj[sig_gene_names,], num_clusters = nstates, cores = 1, show_rownames = T, return_heatmap = T)
ggsave(p3[["ph_res"]], file = "Diff.pseudotime_heatmap.pdf", width = 7, height = min(30, max(7, length(sig_gene_names) * 0.1)), limitsize = FALSE)
#done
