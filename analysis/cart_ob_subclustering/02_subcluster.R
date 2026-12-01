## 02_subcluster.R
## Subcluster each cartilage / osteoblast subset at several resolutions.
##
## Pipeline (helpers.R::subcluster): SCTransform v2 -> PCA -> SNN on 15 PCs ->
## Leiden at res 0.1-2.0 -> UMAP. For every resolution we record the number of
## clusters, the number of "supported" clusters (>= 5 markers vs the rest of the
## subset with AUC >= 0.7, padj < 0.05, detected in >= 20% of the cluster) and
## the mean silhouette width. Marker tables, batch composition and plots are
## written per subset.
##
## NB raw cluster counts are not comparable between subsets of different size;
## see 03_matched_comparison.R for the size/depth-matched comparison.
##
## Run from the repo root: Rscript analysis/cart_ob_subclustering/02_subcluster.R

source("analysis/cart_ob_subclustering/helpers.R")
suppressPackageStartupMessages({ library(clustree); library(patchwork) })

summary_rows <- list()
for (id in subset_ids) {
  message("== ", id)
  out <- file.path(res_dir, id); dir.create(out, showWarnings = FALSE)
  s <- readRDS(file.path(obj_dir, paste0(id, ".rds")))
  s <- subcluster(s)
  s$cycle_score <- cycle_score(s)
  qc <- qc_fractions(s); s$pct_mt <- qc$pct_mt; s$pct_ribo <- qc$pct_ribo

  ## per-resolution summaries, markers and batch composition
  sizes <- list(); ent <- list()
  for (r in resolutions) {
    cl <- s[[res_col(r)]][, 1]
    sup <- supported_clusters(s, cl)
    summary_rows[[paste(id, r)]] <- data.frame(
      id = id, resolution = r, n_cells = ncol(s), n_clusters = length(unique(cl)),
      n_supported = sup$n_supported, mean_silhouette = mean_silhouette(s, cl))
    if (!is.null(sup$markers)) {
      top <- sup$markers |> filter(padj < 0.05, auc >= 0.6, logFC > 0) |>
        group_by(group) |> arrange(desc(auc), .by_group = TRUE) |> slice_head(n = 50) |>
        mutate(across(where(is.numeric), \(x) signif(x, 3)))
      write.csv(top, file.path(out, sprintf("markers_res%s.csv", r)), row.names = FALSE)
    }
    qc_cl <- data.frame(cluster = as.character(cl), umi = s$nCount_RNA, pct_mt = s$pct_mt,
                        pct_ribo = s$pct_ribo, cycle = s$cycle_score) |>
      group_by(cluster) |> summarise(n_cells = n(), median_umi = median(umi),
                                     mean_pct_mt = round(mean(pct_mt), 2), mean_pct_ribo = round(mean(pct_ribo), 2),
                                     mean_cycle_score = round(mean(cycle), 3), .groups = "drop")
    sizes[[as.character(r)]] <- data.frame(resolution = r, qc_cl) |>
      left_join(if (is.null(sup$per_cluster)) data.frame(cluster = character(0), n_markers = integer(0))
                else transmute(sup$per_cluster, cluster = group, n_markers), by = "cluster")
    ent[[as.character(r)]] <- data.frame(resolution = r, batch_entropy(cl, s$batch))
  }
  write.csv(bind_rows(sizes), file.path(out, "cluster_sizes.csv"), row.names = FALSE)
  write.csv(bind_rows(ent) |> mutate(across(where(is.numeric), \(x) round(x, 3))),
            file.path(out, "cluster_batch_composition.csv"), row.names = FALSE)

  # how the subclusters split the original label / parent cluster (res 0.5 and 1.0)
  comp <- lapply(c(0.5, 1.0), function(r) data.frame(resolution = r,
    as.data.frame(table(cluster = s[[res_col(r)]][, 1], orig_label = s$orig_label))) |> filter(Freq > 0))
  write.csv(bind_rows(comp), file.path(out, "cluster_vs_orig_label.csv"), row.names = FALSE)

  ## plots
  p_tree <- clustree(s, prefix = "SCT_snn_res.") + ggtitle(id)
  ggsave(file.path(out, "clustree.pdf"), p_tree, width = 9, height = 9)

  umaps <- lapply(resolutions, function(r)
    DimPlot(s, group.by = res_col(r), label = TRUE, pt.size = 0.6) + NoLegend() +
      ggtitle(paste("res", r)) + theme(axis.title = element_blank()))
  meta_plots <- list(
    DimPlot(s, group.by = "orig_label", pt.size = 0.6) + ggtitle("original label"),
    DimPlot(s, group.by = "batch", pt.size = 0.6) + ggtitle("batch"),
    FeaturePlot(s, "nCount_RNA", pt.size = 0.6) + ggtitle("UMI"),
    FeaturePlot(s, "cycle_score", pt.size = 0.6) + ggtitle("cycling score"))
  ggsave(file.path(out, "umap_resolutions.pdf"),
         wrap_plots(c(umaps, meta_plots), ncol = 4) + plot_annotation(title = id),
         width = 20, height = 15)
  ggsave(file.path(out, "umap_resolutions.png"),
         wrap_plots(c(umaps, meta_plots), ncol = 4) + plot_annotation(title = id),
         width = 20, height = 15, dpi = 90)

  saveRDS(s, file.path(obj_dir, paste0(id, "_subclustered.rds")))
  rm(s); gc()
}

summ <- bind_rows(summary_rows) |> left_join(subset_info, by = "id") |>
  mutate(mean_silhouette = round(mean_silhouette, 3))
write.csv(summ, file.path(res_dir, "subcluster_summary.csv"), row.names = FALSE)
print(summ |> select(id, resolution, n_cells, n_clusters, n_supported, mean_silhouette))
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_02.txt"))
