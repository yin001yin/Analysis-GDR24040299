#!/usr/bin/env Rscript
# =====================================================================
# seurat_pipeline.R
#
# Main Seurat clustering pipeline:
#   read 10x data -> QC -> filter -> normalize/scale -> PCA
#   -> (optional) batch integration -> clustering -> UMAP/tSNE
#   -> cluster markers -> save object & results
#
# Inputs  (see parameter.yaml):
#   - 10x directory
# Outputs (into outdir):
#   - obj.Rda, markers.Rda
#   - metadata.xls, Cluster.stat.xls, markers.xls
#   - figures: Cluster.UMAP.tSNE.pdf, Cluster.stat.pdf, TopMarkers.heatmap.pdf
# =====================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript seurat_pipeline.R <parameter.yaml> [outdir]")
config_file <- args[1]
outdir <- if (length(args) >= 2) args[2] else "."

suppressMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(yaml)
})
sessionInfo()

`%||%` <- function(a, b) if (is.null(a)) b else a
WriteTable <- function(x, file) write.table(x, file = file, sep = "\t",
                                            quote = FALSE, row.names = FALSE)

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
# 1. Load data (10x dir)
# =====================================================================
MergeObject <- function (object.list, data_name = do.call(c, lapply(object.list, function(x) levels(x@meta.data$orig.ident)))) 
{
    if (class(object.list) == "list") {
        if (length(object.list) == 1) {
            object <- RenameCells(object.list[[1]], add.cell.id = data_name)
            return(object)
        }
        else {
            object <- merge(object.list[[1]], object.list[-1], 
                add.cell.ids = data_name)
            if (Version(object) >= 5) {
                object <- JoinLayers(object)
            }
            return(object)
        }
    }
    else {
        return(object.list)
    }
}
MakeSeuratObj <- function (parameter = list(), assay = "RNA", data_name = parameter$data$name, 
    data_dir = parameter$data$dir, name_list = parameter$name_list, 
    group.use = parameter$Groups, use.names = FALSE) 
{
    object.list <- list()
    for (i in seq(data_name)) {
        mat <- Read10X(data_dir[i], gene.column=1)
        object.list[[i]] <- CreateSeuratObject(counts = mat, 
            project = data_name[i], assay = assay)
    }
    object <- MergeObject(object.list)
    return(object)
}

obj <- MakeSeuratObj(parameter)
# =====================================================================
# 2. QC metrics
# =====================================================================
mito_list=readLines(parameter$mito_list)
obj[["percent.mito"]] <- PercentageFeatureSet(obj, features = mito_list)
WriteTable(tibble::rownames_to_column(obj@meta.data, "Cells"), file = "metadata.xls")

# =====================================================================
# 3. Filter cells (and optional doublets)
# =====================================================================
f <- parameter$filter
obj <- subset(obj, subset =
                nFeature_RNA >= f$min_genes & nFeature_RNA <= f$max_genes &
                nCount_RNA   <= f$max_counts & percent.mito <= f$max_mito)
message("Cells after filtering: ", ncol(obj))

if (!is.null(f$doublet_file) && file.exists(res(f$doublet_file))) {
  doublets <- readLines(res(f$doublet_file))
  doublets <- intersect(doublets, colnames(obj))
  if (length(doublets) > 0) obj <- obj[, setdiff(colnames(obj), doublets)]
  message("Removed ", length(doublets), " doublet cells")
}

# =====================================================================
# 4. Normalize / find variable features / scale
# =====================================================================
obj <- NormalizeData(obj, scale.factor = parameter$normalization$scale_factor)
obj <- FindVariableFeatures(obj, nfeatures = parameter$variable_features$nfeatures)
obj <- ScaleData(obj, vars.to.regress = "percent.mito")

# =====================================================================
# 5. PCA
# =====================================================================
obj <- RunPCA(obj, npcs = 50, features = VariableFeatures(obj))

# =====================================================================
# 6. Optional batch integration
# =====================================================================
reduc.use <- "pca"
integration <- parameter$integration$method %||% "none"
if (integration != "none") {
  group_by <- parameter$integration$group_by %||% "orig.ident"
  if (nlevels(droplevels(obj@meta.data[[group_by]])) > 1) {
    message("==> Integration method: ", integration)
    if (integration == "harmony") {
      obj <- harmony::RunHarmony(obj, group.by.vars = group_by)
      reduc.use <- "harmony"
    } else if (integration == "CCA") {
      obj.list <- SplitObject(obj, split.by = group_by)
      anchors <- FindIntegrationAnchors(object.list = obj.list, dims = 1:30)
      obj <- IntegrateData(anchorset = anchors, dims = 1:30)
      DefaultAssay(obj) <- "integrated"
      obj <- ScaleData(obj)
      obj <- RunPCA(obj, npcs = 50, features = VariableFeatures(obj))
      reduc.use <- "pca"
    } else {
      stop("Unknown integration method: ", integration)
    }
  } else {
    message("[skip] only one level in '", group_by, "', skip integration")
  }
}

# =====================================================================
# 7. Cluster + UMAP / tSNE
# =====================================================================
n_pcs <- parameter$n_pcs %||% 15
obj <- FindNeighbors(obj, reduction = reduc.use, dims = 1:n_pcs)
obj <- FindClusters(obj, resolution = parameter$cluster_resolution)
obj <- RunUMAP(obj, reduction = reduc.use, dims = 1:n_pcs)
obj <- RunTSNE(obj, reduction = reduc.use, dims = 1:n_pcs)

# =====================================================================
# 8. Figures (main ones only)
# =====================================================================
# 8.1 cluster UMAP + tSNE (one combined figure)
p1 <- DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle("UMAP") + theme(plot.title = element_text(hjust = 0.5))
p2 <- DimPlot(obj, reduction = "tsne", group.by = "seurat_clusters", label = TRUE) +
  ggtitle("tSNE") + theme(plot.title = element_text(hjust = 0.5))
ggsave(p1 + p2, file = "Cluster.UMAP.tSNE.pdf", width = 12, height = 5)

# 8.2 cluster cell-number statistics
clust.stat <- obj@meta.data %>%
  count(seurat_clusters) %>%
  mutate(seurat_clusters = factor(seurat_clusters, levels = levels(obj$seurat_clusters)))
WriteTable(clust.stat, file = "Cluster.stat.xls")
p3 <- ggplot(clust.stat, aes(x = seurat_clusters, y = n, fill = seurat_clusters)) +
  geom_col() + labs(x = "Cluster", y = "Number of cells", fill = "Cluster") +
  theme_bw() + theme(legend.position = "none")
ggsave(p3, file = "Cluster.stat.pdf", width = 6, height = 5)

# =====================================================================
# 9. Cluster markers
# =====================================================================
markers <- FindAllMarkers(obj, only.pos = TRUE,
                          logfc.threshold = parameter$find_markers$logfc_threshold,
                          min.pct = parameter$find_markers$min_pct,
                          return.thresh = parameter$find_markers$pvalue,base = exp(1),
                          test.use = parameter$find_markers$test_use)
markers$gene <- rownames(markers)
WriteTable(markers, file = "markers.xls")
save(markers, file = "markers.Rda")

# 8.3 top-marker heatmap
top_n <- parameter$plots$top_markers %||% 5
top.genes <- markers %>%
  group_by(cluster) %>%
  top_n(n = top_n, wt = avg_log2FC) %>%
  pull(gene)
p4 <- DoHeatmap(obj, features = unique(top.genes), size = 3) +
  theme(axis.text.y = element_text(size = 7))
ggsave(p4, file = "TopMarkers.heatmap.pdf", width = 10, height = 8)

# =====================================================================
# 10. Save object
# =====================================================================
save(obj, file = "obj.Rda")
message("==> All done! Outputs written to ", outdir)
