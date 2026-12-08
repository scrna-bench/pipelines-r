#!/usr/bin/env Rscript
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "..", "src", "common.R"), chdir = TRUE)

# OSCA (scran/scater/bluster) pipeline.

suppressPackageStartupMessages({
  library(scuttle)
  library(AnnotationDbi)
  library(scran)
  library(scater)
  library(bluster)
  library(EnsDb.Hsapiens.v75)
})

args <- pipeline_args()
sce <- read_input(args)
n_cluster <- n_cluster_target(args)

df <- with_logger_phase("find_mit_gene", {
  chr_loc <- mapIds(EnsDb.Hsapiens.v75, keys = rownames(sce), keytype = "SYMBOL", column = "SEQNAME")
  df <- perCellQCMetrics(sce, subsets = list(Mito = which(chr_loc == "MT")))
  colData(sce) <- cbind(colData(sce), df)
  df
})

write(paste0("cells before: ", ncol(sce)), stderr())
sce <- with_logger_phase("filter", {
  if (args$filter == "manual") {
    qc <- metadata(sce)$qc_thresholds
    keep <- df$detected > qc[qc$metric == "nFeature", "min"] &
      df$detected < qc[qc$metric == "nFeature", "max"] &
      df$subsets_Mito_percent < qc[qc$metric == "percent.mt", "max"] &
      df$sum < qc[qc$metric == "nCount", "max"]
  } else {
    keep <- !perCellQCFilters(df, sub.fields = "subsets_Mito_percent")$discard
  }
  sce[, keep]
})
write(paste0("cells after: ", ncol(sce)), stderr())

sce <- with_logger_phase("normalization", logNormCounts(sce))
hvgs <- with_logger_phase("hvg", getTopHVGs(modelGeneVar(sce), n = args$n_hvg))
sce <- with_logger_phase("pca", runPCA(sce, subset_row = hvgs, ncomponents = args$n_comp))
sce <- with_logger_phase("t_sne", {
  set.seed(100000)
  runTSNE(sce, dimred = "PCA")
})
sce <- with_logger_phase("umap", {
  set.seed(1000000)
  runUMAP(sce, dimred = "PCA")
})

graph <- with_logger_phase("neighbors", makeSNNGraph(reducedDim(sce, "PCA"), k = args$n_neig))

cluster_fn <- function(algorithm) {
  cluster <- switch(algorithm, louvain = igraph::cluster_louvain, leiden = igraph::cluster_leiden)
  function(g, resolution) factor(igraph::membership(cluster(g, resolution = resolution)))
}
louvain <- with_logger_phase("louvain", binary_search(
  graph, cluster_fn("louvain"), function(result) length(unique(result)), n_cluster,
  name = "louvain"
))
leiden <- with_logger_phase("leiden", binary_search(
  graph, cluster_fn("leiden"), function(result) length(unique(result)), n_cluster,
  name = "leiden"
))

write_outputs(
  args,
  cell_ids = colnames(sce),
  pca = reducedDim(sce, "PCA"),
  hvgs = hvgs,
  louvain = louvain$result,
  leiden = leiden$result,
  info = clustering_info(louvain, leiden)
)
