#!/usr/bin/env Rscript
# =====================================================================
# monocle_pseudotime.R
#
# Monocle2 pseudotime trajectory analysis:
#   Seurat object -> CellDataSet -> estimateSizeFactors/Dispersions
#   -> setOrderingFilter -> reduceDimension (DDRTree) -> orderCells
#
# Inputs  (monocle.yaml):
#   - object : Seurat object with counts
#   - feature_method / nfeatures : ordering genes
#   - root_state : optional root state
# Outputs (into outdir):
#   - Trajectory.obj.rds : CellDataSet with pseudotime
#   - figure: Trajectory.pdf (State + Pseudotime)
# =====================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript monocle_pseudotime.R <monocle.yaml> [outdir]")
config_file <- args[1]
outdir <- if (length(args) >= 2) args[2] else "."

suppressMessages({
  library(monocle)
  library(Seurat)
  library(dplyr)
  library(yaml)
})
sessionInfo()

`%||%` <- function(a, b) if (is.null(a)) b else a
LoadObj <- function(file) {
  if (grepl("\\.rds$", file, ignore.case = TRUE)) readRDS(file) else get(load(file))
}

# ---- resolve paths relative to the config file ------------------------
cfg_dir <- dirname(normalizePath(config_file))
res <- function(p) {
  if (is.null(p) || is.na(p) || !nzchar(p) || grepl("^/", p)) return(p)
  file.path(cfg_dir, p)
}

parameter <- yaml::yaml.load_file(config_file)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
outdir <- normalizePath(outdir)
setwd(outdir)
set.seed(42)

# =====================================================================
# 1. Load Seurat object
# =====================================================================
obj <- LoadObj(res(parameter$object))
assay <- parameter$assay %||% "RNA"
slot  <- parameter$slot  %||% "counts"
counts <- GetAssayData(obj, assay = assay, slot = slot)
message("Counts matrix: ", nrow(counts), " genes x ", ncol(counts), " cells")

# =====================================================================
# 2. Build CellDataSet
# =====================================================================
pd <- new("AnnotatedDataFrame", data = obj@meta.data)
fd <- new("AnnotatedDataFrame",
          data = data.frame(gene_short_name = rownames(counts),
                            row.names = rownames(counts)))
cds <- newCellDataSet(counts, phenoData = pd, featureData = fd,
                      lowerDetectionLimit = 0.5,
                      expressionFamily = negbinomial.size())
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

# =====================================================================
# 3. Ordering genes
# =====================================================================
feature_method <- parameter$feature_method %||% "default"
nfeatures <- parameter$nfeatures %||% 1000
if (feature_method == "Seurat") {
  obj <- FindVariableFeatures(obj, nfeatures = nfeatures)
  ord_genes <- VariableFeatures(obj)
} else if (feature_method == "monocle2") {
  disp <- dispersionTable(cds)
  ord_genes <- subset(disp, mean_expression >= 0.5 &
                        dispersion_empirical >= 1 * dispersion_fit)$gene_id
} else {
  ord_genes <- VariableFeatures(obj)
}
ord_genes <- intersect(ord_genes, rownames(cds))
if (length(ord_genes) > nfeatures) ord_genes <- ord_genes[1:nfeatures]
message("Ordering genes: ", length(ord_genes))
cds <- setOrderingFilter(cds, ord_genes)

# =====================================================================
# 4. Reduce dimension (DDRTree) + order cells
# =====================================================================
cds <- reduceDimension(cds, max_components = 2, reduction_method = "DDRTree")
cds <- orderCells(cds)
root_state <- parameter$root_state
if (!is.null(root_state)) {
  message("Setting root state: ", root_state)
  cds <- orderCells(cds, root_state = root_state)
}

# =====================================================================
# 5. Figure: trajectory (Cluster + Pseudotime)
# =====================================================================
p1 <- plot_cell_trajectory(cds, color_by = "Cluster") +
  ggtitle("Trajectory colored by Cluster") + theme(plot.title = element_text(hjust = 0.5))
ggsave(paste0("Pseudotime",".byCluster.pdf"),p1,height=7,width=6)
p2 <- plot_cell_trajectory(cds, color_by = "Pseudotime") +
  ggtitle("Trajectory colored by Pseudotime") + theme(plot.title = element_text(hjust = 0.5))
ggsave(paste0("Pseudotime",".pdf"),p2,height=7,width=6)
# =====================================================================
# 6. Save
# =====================================================================
saveRDS(cds, file = "Trajectory.obj.rds")
write.table(pData(cds), file = "pseudotime.xls", sep = "\t",
            quote = FALSE, row.names = TRUE)
message("==> All done! Trajectory.obj.rds saved to ", outdir)
