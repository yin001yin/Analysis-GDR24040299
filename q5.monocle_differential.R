#!/usr/bin/env Rscript
# =====================================================================
# monocle_differential.R
#
# Differential expression along the Monocle2 trajectory:
#   - diff_pseudotime : genes changing along pseudotime
#   - diff_state      : genes changing between states
#   - diff_branch     : genes changing between branches (BEAM,
#                       only if a branch point exists)
#
# Inputs  : Trajectory.obj.rds (from monocle_pseudotime.R) + monocle.yaml
# Outputs (into outdir):
#   - Diff.pseudotime.xls, Diff.state.xls, Diff.branch.xls (when run)
#   - figure: Diff.pseudotime.top.pdf (top genes along pseudotime)
# =====================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript monocle_differential.R <Trajectory.obj.rds> <monocle.yaml> [outdir]")
}
traj_file <- normalizePath(args[1])
config_file <- args[2]
outdir <- if (length(args) >= 3) args[3] else "."

suppressMessages({
  library(monocle)
  library(dplyr)
  library(yaml)
})
sessionInfo()

`%||%` <- function(a, b) if (is.null(a)) b else a

parameter <- yaml::yaml.load_file(config_file)
analyse <- parameter$analyse %||% c("diff_pseudotime", "diff_state", "diff_branch")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
outdir <- normalizePath(outdir)
setwd(outdir)

cds <- readRDS(traj_file)
qval_th <- parameter$diff$qval_threshold %||% 0.01
top_n   <- parameter$diff$top_genes %||% 20
message("Cells: ", ncol(cds), " | States: ",
        paste(levels(pData(cds)$State), collapse = ","))

# =====================================================================
# 1. DE along pseudotime
# =====================================================================
if ("diff_pseudotime" %in% analyse) {
  message("==> DE along pseudotime")
  diff_pseudo <- differentialGeneTest(cds,
                                      fullModelFormulaStr = "~sm.ns(Pseudotime)",
                                      reducedModelFormulaStr = "~1")
  diff_pseudo$gene <- rownames(diff_pseudo)
  diff_pseudo <- arrange(diff_pseudo, qval)
  write.table(diff_pseudo, file = "Diff.pseudotime.xls", sep = "\t",
              quote = FALSE, row.names = FALSE)

  top.genes <- head(diff_pseudo$gene, top_n)
#top.genes can change to specific genes, such as FHL1/TNNT3/ACTN2, input corresponding gene ID
#top.genes=c(ID1,ID2,...)
  p <- plot_genes_in_pseudotime(cds[top.genes, ], color_by = "Cluster") +
    ggtitle("Top genes along pseudotime") + theme(plot.title = element_text(hjust = 0.5))
  ggsave(p, file = "Diff.pseudotime.top.pdf", width = 9, height = 6)
}

# =====================================================================
# 2. DE between states
# =====================================================================
if ("diff_state" %in% analyse && nlevels(pData(cds)$State) > 1) {
  message("==> DE between states")
  diff_state <- differentialGeneTest(cds,
                                     fullModelFormulaStr = "~State",
                                     reducedModelFormulaStr = "~1")
  diff_state$gene <- rownames(diff_state)
  diff_state <- arrange(diff_state, qval)
  write.table(diff_state, file = "Diff.state.xls", sep = "\t",
              quote = FALSE, row.names = FALSE)
}

# =====================================================================
# 3. DE between branches (BEAM)
# =====================================================================
# Branch points are stored in cds@auxOrderingData[[dim_reduce_type]]$branch_points
branch_points <- cds@auxOrderingData[[cds@dim_reduce_type]]$branch_points
if ("diff_branch" %in% analyse &&
    length(branch_points) > 0 && nlevels(pData(cds)$State) > 1) {
  message("==> DE between branches (BEAM), branch points found: ",
          paste(branch_points, collapse = ","))
  diff_branch <- BEAM(cds, branch_point = 1, cores = 1)
  diff_branch$gene <- rownames(diff_branch)
  diff_branch <- arrange(diff_branch, qval)
  write.table(diff_branch, file = "Diff.branch.xls", sep = "\t",
              quote = FALSE, row.names = FALSE)
} else {
  message("[skip] no branch point detected, skip BEAM")
}

message("==> All done! Outputs written to ", outdir)
