## 04_spatial_markers.R
## Do the subclusters / gene programs look like spatial domains, and how many
## candidate spatially restricted genes does each population offer?
##
## For each subclustered subset (from 02):
##  A. known regional genes (helpers.R::spatial_panel): % of cells detecting the
##     gene, and the subcluster (res 1.0) it marks best (presto AUC)
##  B. co-varying gene modules: genes detected in 10-50% of cells that correlate
##     (r >= 0.3) with >= 3 others, grouped by average-linkage clustering on 1 - r;
##     modules >= 5 genes are written out with the subcluster where they are
##     highest and the fraction of technical (ribosomal/mito/heat-shock) genes
##  C. a dot plot of the panel across res 1.0 subclusters
## Full-size subsets differ in n, so module counts here are descriptive; the
## matched comparison of module-gene counts is in 03.
##
## Run from the repo root: Rscript analysis/cart_ob_subclustering/04_spatial_markers.R

source("analysis/cart_ob_subclustering/helpers.R")
res_use <- 1.0
panel_df <- data.frame(category = rep(names(spatial_panel), lengths(spatial_panel)),
                       gene = unlist(spatial_panel), row.names = NULL) |> distinct(gene, .keep_all = TRUE)

panel_rows <- list(); module_rows <- list(); module_summary <- list()
for (id in subset_ids) {
  message("== ", id)
  s  <- readRDS(file.path(obj_dir, paste0(id, "_subclustered.rds")))
  cl <- as.character(s[[res_col(res_use)]][, 1])
  x  <- GetAssayData(s, assay = "RNA", layer = "data")

  ## A. panel genes
  g <- intersect(panel_df$gene, rownames(x))
  auc <- presto::wilcoxauc(x[g, , drop = FALSE], cl)
  best <- auc |> group_by(feature) |> slice_max(auc, n = 1, with_ties = FALSE) |>
    transmute(gene = feature, best_cluster = group, best_auc = round(auc, 3),
              pct_in_best = round(pct_in, 1), padj = signif(padj, 2))
  panel_rows[[id]] <- panel_df |> filter(gene %in% g) |>
    mutate(id = id, pct_cells = round(100 * Matrix::rowMeans(x[gene, , drop = FALSE] > 0), 1)) |>
    left_join(best, by = "gene")

  ## B. gene modules
  mg <- module_genes(s)
  if (length(mg$genes) >= 5) {
    hc  <- hclust(as.dist(1 - mg$cor), method = "average")
    mod <- cutree(hc, h = 0.8)
    big <- names(which(table(mod) >= 5))
    for (m in big) {
      gm <- names(mod)[mod == m]
      sc <- Matrix::colMeans(x[gm, , drop = FALSE])
      by_cl <- tapply(sc, cl, mean)
      rr <- mg$cor[gm, gm]
      module_rows[[paste(id, m)]] <- data.frame(
        id = id, module = paste0("M", m), n_genes = length(gm),
        mean_r = round(mean(rr[upper.tri(rr)]), 3),
        frac_technical = round(mean(grepl(technical_re, gm)), 2),
        top_cluster = names(which.max(by_cl)),
        top_vs_rest = round(max(by_cl) / mean(sc), 2),
        genes = paste(head(gm[order(-rowSums(rr))], 40), collapse = " "))
    }
  }
  module_summary[[id]] <- data.frame(id = id, n_cells = ncol(s), n_module_genes = length(mg$genes),
                                     n_modules = sum(grepl(paste0("^", id, " "), names(module_rows))))

  ## C. dot plot
  p <- DotPlot(s, features = unique(g), group.by = res_col(res_use), assay = "RNA") +
    RotatedAxis() + ggtitle(paste(id, "- res", res_use)) + theme(axis.text.x = element_text(size = 7))
  ggsave(file.path(res_dir, id, "spatial_panel_dotplot.pdf"), p, width = 14, height = 4.5)
}

panel <- bind_rows(panel_rows)
write.csv(panel, file.path(res_dir, "spatial_panel_by_subset.csv"), row.names = FALSE)
modules <- bind_rows(module_rows)
write.csv(modules, file.path(res_dir, "gene_modules.csv"), row.names = FALSE)
msum <- bind_rows(module_summary) |>
  left_join(modules |> group_by(id) |> summarise(n_nontechnical_modules = sum(frac_technical < 0.25)), by = "id")
write.csv(msum, file.path(res_dir, "gene_module_summary.csv"), row.names = FALSE)
print(msum)
print(modules |> select(-genes) |> as.data.frame())

# panel genes that are restricted: detected in 5-60% of cells and mark a subcluster (AUC >= 0.65)
restricted <- panel |> filter(pct_cells >= 5, pct_cells <= 60, best_auc >= 0.65) |>
  group_by(id) |> summarise(n_restricted_panel_genes = n(), genes = paste(gene, collapse = " "))
write.csv(restricted, file.path(res_dir, "spatial_panel_restricted.csv"), row.names = FALSE)
print(as.data.frame(restricted))
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_04.txt"))
