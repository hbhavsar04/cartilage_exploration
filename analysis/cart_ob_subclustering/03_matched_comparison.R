## 03_matched_comparison.R
## Is cartilage more heterogeneous than osteoblasts once cell number and depth
## are equalised?
##
## Within each dataset (zscape 72 hpf, Fabian 5 dpf) both groups are subsampled
## to the same n (90% of the osteoblast count) n_rep times:
##   - osteoblasts: random 90% of OB cells
##   - cartilage:   cells drawn with weights that match the OB log-UMI
##                  distribution (10 quantile bins), so depth is matched too
## Each subsample is run through the same pipeline as 02 (no UMAP) and we record:
##   clusters and supported clusters at each resolution; clustering stability at
##   res 1.0 (mean ARI between the clustering and re-clusterings of random 80%
##   of the cells); genes with variance above Poisson noise; n PCs above a
##   gene-permutation null (effective dimensionality); dispersion (mean distance
##   to centroid in 15 PCs); co-varying "module" genes (helpers.R::module_genes).
##
## Run from the repo root: Rscript analysis/cart_ob_subclustering/03_matched_comparison.R

source("analysis/cart_ob_subclustering/helpers.R")
suppressPackageStartupMessages({ library(parallel); library(bluster) })

n_rep   <- 50
n_cores <- 12
comparisons <- list(
  "zscape 72 hpf" = c(cartilage = "zs72_cart", "cartilage (jaw only)" = "zs72_jaw", osteoblast = "zs72_ob"),
  "Fabian 5 dpf"  = c(cartilage = "fab5_cart", osteoblast = "fab5_ob"))

# re-cluster PCs of random 80% of cells, ARI vs the full clustering of those cells
stability_ari <- function(pcs, ref, res = 1.0, n_boot = 10, k = 20) {
  if (length(unique(ref)) < 2) return(NA_real_)
  mean(replicate(n_boot, {
    i  <- sample(nrow(pcs), round(0.8 * nrow(pcs)))
    cl <- clusterRows(pcs[i, ], NNGraphParam(k = k, cluster.fun = "leiden",
                      cluster.args = list(resolution_parameter = res, objective_function = "modularity")))
    aricode::ARI(cl, ref[i])
  }))
}

depth_matched_sample <- function(umi_pool, umi_target, n, bins = 10) {
  br <- unique(quantile(log10(umi_target), seq(0, 1, length.out = bins + 1)))
  br[1] <- -Inf; br[length(br)] <- Inf
  pool_bin <- cut(log10(umi_pool), br); targ_bin <- cut(log10(umi_target), br)
  w <- (table(targ_bin) / length(targ_bin))[pool_bin] / (table(pool_bin) / length(pool_bin))[pool_bin]
  w[!is.finite(w)] <- 0
  sample(seq_along(umi_pool), n, prob = as.numeric(w))
}

run_one <- function(obj, seed) {
  s <- subcluster(obj, umap = FALSE, seed = seed)
  pcs <- Embeddings(s, "pca")[, 1:n_dims]
  per_res <- lapply(resolutions, function(r) {
    cl <- s[[res_col(r)]][, 1]
    data.frame(resolution = r, n_clusters = length(unique(cl)),
               n_supported = supported_clusters(s, cl)$n_supported)
  })
  set.seed(seed)
  ref <- clusterRows(pcs, NNGraphParam(k = 20, cluster.fun = "leiden",
                     cluster.args = list(resolution_parameter = 1.0, objective_function = "modularity")))
  global <- data.frame(
    stability_ari_res1 = stability_ari(pcs, ref),
    n_bio_var_genes    = n_bio_var_genes(GetAssayData(s, assay = "RNA", layer = "counts")),
    n_signal_pcs       = n_signal_pcs(s),
    dispersion         = dispersion(s),
    n_module_genes     = length(module_genes(s)$genes),
    median_umi         = median(s$nCount_RNA))
  list(per_res = bind_rows(per_res), global = global)
}

per_res_all <- list(); global_all <- list()
for (ds in names(comparisons)) {
  objs <- lapply(comparisons[[ds]], function(id) readRDS(file.path(obj_dir, paste0(id, ".rds"))))
  ob   <- objs[["osteoblast"]]
  n    <- floor(0.9 * ncol(ob))
  message(ds, ": n per subsample = ", n)
  for (grp in names(objs)) {
    o <- objs[[grp]]
    res <- mclapply(seq_len(n_rep), function(rep) {
      set.seed(1000 + rep)
      idx <- if (grp == "osteoblast") sample(ncol(o), n)
             else depth_matched_sample(o$nCount_RNA, ob$nCount_RNA, n)
      out <- tryCatch(run_one(o[, idx], seed = rep), error = function(e) { message(e$message); NULL })
      if (is.null(out)) return(NULL)
      list(per_res = data.frame(dataset = ds, group = grp, rep = rep, out$per_res),
           global  = data.frame(dataset = ds, group = grp, rep = rep, out$global))
    }, mc.cores = n_cores, mc.set.seed = TRUE)
    res <- Filter(Negate(is.null), res)
    message("  ", grp, ": ", length(res), "/", n_rep, " reps ok")
    per_res_all[[paste(ds, grp)]] <- bind_rows(lapply(res, `[[`, "per_res"))
    global_all[[paste(ds, grp)]]  <- bind_rows(lapply(res, `[[`, "global"))
  }
}
per_res_all <- bind_rows(per_res_all); global_all <- bind_rows(global_all)
write.csv(per_res_all, file.path(res_dir, "matched_clusters_by_resolution.csv"), row.names = FALSE)
write.csv(global_all,  file.path(res_dir, "matched_global_metrics.csv"), row.names = FALSE)

## summaries: median [IQR] per group, and a Wilcoxon test cartilage vs OB
q <- function(x) sprintf("%.3g [%.3g-%.3g]", median(x, na.rm = TRUE),
                         quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
metrics <- c("stability_ari_res1", "n_bio_var_genes", "n_signal_pcs", "dispersion", "n_module_genes", "median_umi")
glob_long <- global_all |> pivot_longer(all_of(metrics), names_to = "metric")
summ <- glob_long |> group_by(dataset, metric, group) |> summarise(value = q(value), .groups = "drop") |>
  pivot_wider(names_from = group, values_from = value)
pv <- glob_long |> group_by(dataset, metric) |>
  summarise(p_cart_vs_ob = tryCatch(signif(wilcox.test(value[group == "cartilage"], value[group == "osteoblast"])$p.value, 2),
                                    error = function(e) NA), .groups = "drop")
summ <- left_join(summ, pv, by = c("dataset", "metric"))
write.csv(summ, file.path(res_dir, "matched_global_summary.csv"), row.names = FALSE)
print(as.data.frame(summ))

res_summ <- per_res_all |> group_by(dataset, group, resolution) |>
  summarise(clusters = q(n_clusters), supported = q(n_supported),
            mean_supported = round(mean(n_supported), 2), .groups = "drop")
write.csv(res_summ, file.path(res_dir, "matched_clusters_summary.csv"), row.names = FALSE)
print(as.data.frame(res_summ))

writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_03.txt"))
