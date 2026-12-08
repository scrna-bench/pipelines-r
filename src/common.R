# Shared by every pipeline entrypoint: arguments, input loading, the target
# number of clusters, and writing the stage outputs. Source with chdir = TRUE.

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(obkit)
})

source("timing.R")
source("search.R")

OUTPUTS <- c(
  "methods_clusters", "methods_pca", "methods_hvgs",
  "methods_clustering_info", "methods_events"
)

# Parse the command line with obkit, start the event log on the
# methods_events output, and return the parsed arguments.
pipeline_args <- function(filters = c("manual", "auto")) {
  args <- cli_params(
    data_h5ad = "character",
    data_clusters_truth_num = "character",
    d_cluster = "integer", # target clusters = true clusters + d_cluster
    n_comp = cli_param("integer", default = 50), # number of PCs
    n_neig = cli_param("integer", default = 15), # number of neighbours (kNN)
    n_hvg = cli_param("integer", default = 1000), # number of highly variable genes
    # manual: the dataset's suggested QC thresholds; auto: scuttle's outliers
    filter = cli_param("character", default = filters[1], choices = filters)
  ) |>
    cli_outputs(OUTPUTS) |>
    cli_parse()
  timing_init(args$outputs$methods_events)
  args
}

# The input h5ad as a SingleCellExperiment with a `counts` assay.
read_input <- function(args) {
  with_phase("load", {
    sce <- anndataR::read_h5ad(args$data_h5ad, as = "SingleCellExperiment")
    names(assays(sce))[names(assays(sce)) == "X"] <- "counts"
    sce
  })
}

n_cluster_target <- function(args) {
  as.integer(readLines(args$data_clusters_truth_num, n = 1)) + args$d_cluster
}

# Run a binary_search() inside a timed phase; the end event carries the chosen
# resolution and the number of clustering runs.
search_phase <- function(name, search) {
  with_phase(name, search, attrs = function(s) {
    list(resolution = s$resolution, num_runs = s$num_runs)
  })
}

clustering_info <- function(louvain, leiden) {
  list(
    resolutions = list(louvain = louvain$resolution, leiden = leiden$resolution),
    num_runs = list(louvain = louvain$num_runs, leiden = leiden$num_runs)
  )
}

# pca: cells x PCs matrix with cell ids as rownames.
write_outputs <- function(args, cell_ids, pca, hvgs, louvain, leiden, info) {
  with_phase("write", {
    write.table(
      data.frame(cell_id = cell_ids, louvain = louvain, leiden = leiden),
      args$outputs$methods_clusters,
      sep = "\t", quote = FALSE, row.names = FALSE
    )
    pca <- as.matrix(pca)
    colnames(pca) <- paste0("PC", seq_len(ncol(pca)))
    write.table(
      data.frame(cell_id = rownames(pca), pca, check.names = FALSE),
      args$outputs$methods_pca,
      sep = "\t", quote = FALSE, row.names = FALSE
    )
    writeLines(as.character(hvgs), args$outputs$methods_hvgs)
    jsonlite::write_json(info, args$outputs$methods_clustering_info, auto_unbox = TRUE, pretty = TRUE)
  })
}
