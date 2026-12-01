## Shared functions for the cartilage vs osteoblast subclustering analysis.
## Sourced by every script in this folder (run from the repo root).

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr); library(ggplot2)
})
source("analysis/zscape_fabian_counts/markers.R")   # cart_genes, ob_genes, gate genes

sub_dir   <- "analysis/cart_ob_subclustering"
res_dir   <- file.path(sub_dir, "results")
obj_dir   <- file.path(res_dir, "objects")          # gitignored
dir.create(obj_dir, showWarnings = FALSE, recursive = TRUE)

resolutions <- c(0.1, 0.2, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0)
n_dims      <- 15     # fixed for every subset so that subsets (and subsamples) are comparable

subset_ids <- c("zs72_cart", "zs72_jaw", "zs72_ob", "fab5_cart", "fab5_ob", "fab3_cart")
subset_info <- data.frame(
  id      = subset_ids,
  dataset = c("zscape 72 hpf", "zscape 72 hpf", "zscape 72 hpf", "Fabian 5 dpf", "Fabian 5 dpf", "Fabian 3 dpf"),
  group   = c("cartilage", "cartilage (jaw only)", "osteoblast", "cartilage", "osteoblast", "cartilage")
)

## ---- gene panels ------------------------------------------------------------
# Regional / state genes with known restricted expression in the pharyngeal
# skeleton. Used to ask whether subclusters line up with known spatial domains.
# Symbols differ between zscape and Fabian annotations, so aliases are listed
# (only those present in an object are used).
spatial_panel <- list(
  "dorsal hyoid / HM"     = c("jag1b", "hey1", "pou3f3a", "pou3f3b", "emx2", "nr2f2"),
  "ventral"               = c("hand2", "dlx5a", "dlx6a", "msx1b"),
  "joint / interzone"     = c("nkx3.2", "nkx3-2", "gdf5", "barx1", "prg4a", "prg4b", "trps1"),
  "perichondrium"         = c("col1a1a", "col1a2", "sp7", "col12a1a"),
  "maturation / hypertr." = c("ihha", "col10a1a", "pthlha", "pth1ra", "pth1r"),
  "cartilage core"        = cart_genes,
  "osteoblast"            = ob_genes,
  "proliferation"         = c("mki67", "pcna", "top2a", "ccnb1")
)
cycle_genes <- c("mki67", "pcna", "top2a", "ccnb1", "cdk1", "hmgb2a", "rrm2", "aurkb",
                 "mcm2", "mcm5", "mcm6", "tubb2b", "stmn1a", "h2az2a")

## ---- pipeline ---------------------------------------------------------------
# counts -> SCT v2 -> PCA -> SNN -> Leiden at each resolution -> UMAP.
# Also stores log-normalised RNA data for marker tests.
subcluster <- function(obj, res = resolutions, dims = n_dims, umap = TRUE, seed = 1, verbose = FALSE) {
  set.seed(seed)
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- SCTransform(obj, vst.flavor = "v2", method = "glmGamPoi", verbose = FALSE,
                     variable.features.n = 2000, seed.use = seed)
  obj <- RunPCA(obj, npcs = 50, verbose = FALSE, seed.use = seed)
  obj <- FindNeighbors(obj, dims = 1:dims, verbose = FALSE)
  obj <- FindClusters(obj, resolution = res, algorithm = 4, random.seed = seed,
                      method = "igraph", verbose = FALSE)
  if (umap) obj <- RunUMAP(obj, dims = 1:dims, verbose = FALSE, seed.use = seed)
  obj
}
res_col <- function(r) paste0("SCT_snn_res.", r)

# A cluster is "supported" if it has >= min_genes markers vs the rest of the
# subset with AUC >= 0.7, padj < 0.05 and detection >= 20% in the cluster.
# Ribosomal, mitochondrial and heat-shock genes do not count as markers, so
# clusters that differ only in quality / stress are not counted as heterogeneity.
technical_re <- "^(rp[ls]|RP[LS]|mt-|hsp|NC-002333|rplp)"
cluster_markers <- function(obj, clusters) {
  x <- GetAssayData(obj, assay = "RNA", layer = "data")
  presto::wilcoxauc(x, as.character(clusters))
}
supported_clusters <- function(obj, clusters, min_genes = 5, auc = 0.7, padj = 0.05, pct = 20) {
  if (length(unique(clusters)) < 2) return(list(n_supported = 1, per_cluster = NULL, markers = NULL))
  m <- cluster_markers(obj, clusters)
  good <- m |> filter(!grepl(technical_re, feature), auc >= !!auc, padj < !!padj, pct_in >= !!pct) |> count(group, name = "n_markers")
  per <- data.frame(group = as.character(sort(unique(clusters)))) |>
    left_join(good, by = "group") |> mutate(n_markers = coalesce(n_markers, 0L),
                                            supported = n_markers >= min_genes)
  list(n_supported = sum(per$supported), per_cluster = per, markers = m)
}

mean_silhouette <- function(obj, clusters, dims = n_dims) {
  if (length(unique(clusters)) < 2) return(NA_real_)
  pcs <- Embeddings(obj, "pca")[, 1:dims]
  mean(bluster::approxSilhouette(pcs, clusters)$width)
}

# normalised Shannon entropy of batch labels within each cluster
# (1 = cells evenly spread over the batches present in the subset, 0 = one batch)
batch_entropy <- function(clusters, batch) {
  nb <- length(unique(batch))
  data.frame(cluster = clusters, batch = batch) |>
    count(cluster, batch) |> group_by(cluster) |>
    summarise(n_cells = sum(n), top_batch = batch[which.max(n)], top_batch_frac = max(n) / sum(n),
              entropy = { p <- n / sum(n); if (nb > 1) -sum(p * log(p)) / log(nb) else NA_real_ },
              .groups = "drop")
}

# per-cell % mitochondrial and ribosomal UMI (QC, to flag technical clusters)
qc_fractions <- function(obj) {
  cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
  tot <- Matrix::colSums(cnt)
  data.frame(pct_mt   = 100 * Matrix::colSums(cnt[grepl("^mt-", rownames(cnt)), , drop = FALSE]) / tot,
             pct_ribo = 100 * Matrix::colSums(cnt[grepl("^rp[ls]", rownames(cnt)), , drop = FALSE]) / tot)
}

cycle_score <- function(obj) {
  g <- intersect(cycle_genes, rownames(obj))
  Matrix::colMeans(GetAssayData(obj, assay = "RNA", layer = "data")[g, , drop = FALSE])
}

## ---- cluster-free heterogeneity metrics -------------------------------------
# effective dimensionality by parallel analysis: number of PCs whose variance
# exceeds the top PC of the same SCT-scaled matrix with each gene permuted
# across cells (i.e. structure above what noise alone gives)
n_signal_pcs <- function(obj, n_perm = 3, npcs = 30) {
  x <- GetAssayData(obj, assay = "SCT", layer = "scale.data")
  x <- x[intersect(VariableFeatures(obj), rownames(x)), ]
  ev <- Stdev(obj, "pca")[1:npcs]^2
  null_top <- max(replicate(n_perm, {
    xp <- t(apply(x, 1, sample))
    irlba::prcomp_irlba(t(xp), n = 1, center = TRUE, scale. = FALSE)$sdev[1]^2
  }))
  sum(ev > null_top)
}
# mean Euclidean distance of cells to the centroid in the first `dims` PCs
dispersion <- function(obj, dims = n_dims) {
  pcs <- Embeddings(obj, "pca")[, 1:dims]
  mean(sqrt(rowSums(sweep(pcs, 2, colMeans(pcs))^2)))
}
# genes whose variance exceeds the Poisson technical expectation
n_bio_var_genes <- function(counts, fdr = 0.05) {
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  sce <- scuttle::logNormCounts(sce)
  dec <- scran::modelGeneVarByPoisson(sce)
  sum(dec$FDR < fdr & dec$bio > 0, na.rm = TRUE)
}
# genes detected in 10-50% of cells that correlate (r >= r_min) with >= 3 other such genes:
# candidate co-regulated, partially restricted genes (what Tangram-style mapping needs)
module_genes <- function(obj, lo = 0.10, hi = 0.5, r_min = 0.3, min_partners = 3) {
  x   <- GetAssayData(obj, assay = "RNA", layer = "data")
  det <- Matrix::rowMeans(x > 0)
  g   <- names(det)[det >= lo & det <= hi]
  g   <- g[!grepl("^(rp[ls]|mt-)", g)]
  if (length(g) < 2) return(list(genes = character(0), cor = NULL))
  r <- cor(as.matrix(Matrix::t(x[g, ])))
  diag(r) <- 0
  keep <- rowSums(r >= r_min) >= min_partners
  list(genes = g[keep], cor = r[keep, keep, drop = FALSE])
}
