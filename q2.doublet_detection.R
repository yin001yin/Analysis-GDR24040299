#!/usr/bin/env Rscript
# =====================================================================
# doublet_detection.R
#
# Detect doublets with DoubletFinder and write the list of doublet cell
# barcodes, which can be fed back into seurat_pipeline.R
#
# Inputs:
#   - data_dir      : 10x directory / .h5 file / count matrix
#   - sample        : sample name
#   - outdir        : output directory
#   - expected_rate : expected doublet rate (fraction of cells)
# Outputs (into outdir):
#   - doublet classification table, doublet cell list
#   - figure: Doublet.UMAP.pdf
# =====================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript doublet_detection.R <10x directory> <sample name> <outdir> <expected_rate>")
data_dir   <- args[1]
sample  <- args[2]
outdir  <- args[3]
expected_rate    <- as.numeric(args[4])

suppressMessages({
  library(Seurat)
  library(DoubletFinder)
  library(ggplot2)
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

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
outdir <- normalizePath(outdir)
setwd(outdir)
set.seed(42)

# =====================================================================
# 1. Load object and (if needed) preprocess
# =====================================================================
message("==> Reading data: ", data_dir)
counts <- if (dir.exists(data_dir)) {
  Read10X(data.dir = data_dir, gene.column=1)
} else if (grepl("\\.h5$", data_dir, ignore.case = TRUE)) {
  Read10X_h5(data_dir)
} else {
  sep <- if (grepl("\\.csv$", data_dir, ignore.case = TRUE)) "," else "\t"
  read.table(data_dir, header = TRUE, row.names = 1, sep = sep, check.names = FALSE)
}
if (is.list(counts)) counts <- counts[[1]]   # multi-assay h5: keep the first assay
obj <- CreateSeuratObject(counts,project = sample)
rm(counts); gc(verbose = FALSE)

n_pcs <- 50
if (!("pca" %in% Reductions(obj))) {
  message("==> Preprocessing object (Normalize/Scale/PCA/Cluster/UMAP/tSNE)")
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, nfeatures = 2000)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, npcs = npcs, features = VariableFeatures(obj))
  obj <- FindNeighbors(obj, dims = 1:n_pcs)
  obj <- FindClusters(obj, resolution = 0.5)
  obj <- RunUMAP(obj, dims = 1:n_pcs)
  obj <- RunTSNE(obj, dims = 1:n_pcs)
}

# =====================================================================
# 2. pK selection (sweep)
# =====================================================================
# DoubletFinder helpers draw intermediate base plots; send them to a null
# device so no Rplots.pdf is produced.
pdf(NULL)
sweep.res.list <- paramSweep(obj, PCs = 1:n_pcs, sct = FALSE)
sweep.stats    <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn          <- find.pK(sweep.stats)
dev.off()
pK <- as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
message("Selected pK = ", pK)

# =====================================================================
# 3. Expected number of doublets (with homotypic correction)
# =====================================================================
nExp_poi <- round((expected_rate %||% 0.075) * ncol(obj))
if ("seurat_clusters" %in% colnames(obj@meta.data)) {
  homotypic.prop <- modelHomotypic(obj@meta.data$seurat_clusters)
  nExp_poi <- round(nExp_poi * (1 - homotypic.prop))
}
message("Expected doublets: ", nExp_poi)

# =====================================================================
# 4. Run DoubletFinder
# =====================================================================
obj <- doubletFinder(obj, PCs = 1:n_pcs, pN = 0.25, pK = pK,
                        nExp = nExp_poi, sct = FALSE)
classif <- grep("DF.classifications", colnames(obj@meta.data), value = TRUE)
pann    <- grep("pANN", colnames(obj@meta.data), value = TRUE)
message("Classification column: ", classif)

# =====================================================================
# 5. Outputs
# =====================================================================
df <- obj@meta.data[, c(classif, pann), drop = FALSE]
colnames(df) <- c("classification", "pANN")
WriteTable <- function(x, file) write.table(x, file = file, sep = "\t",
                                            quote = FALSE, row.names = TRUE)
WriteTable(df, file = "doublet.classification.xls")

doublets <- rownames(df)[df$classification == "Doublet"]
outfile <- "doublet.xls"
writeLines(doublets, con = outfile)
message("Doublet cells: ", length(doublets), " -> ", outfile)

# minimal figure: UMAP colored by doublet classification
obj@meta.data[["DF"]] <- obj@meta.data[[classif]]
p <- DimPlot(obj, reduction = "umap", group.by = "DF",
             cols = c("Singlet" = "black", "Doublet" = "red")) +
  ggtitle("DoubletFinder") + theme(plot.title = element_text(hjust = 0.5))
ggsave(p, file = "Doublet.UMAP.pdf", width = 7, height = 6)
message("==> All done!")
