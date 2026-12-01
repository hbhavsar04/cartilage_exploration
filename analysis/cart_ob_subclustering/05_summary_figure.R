## 05_summary_figure.R
## One summary figure: results/cart_ob_heterogeneity_summary.{pdf,png}
##  A. clusters vs resolution on the full subsets (raw = dashed, supported = solid)
##  B. supported clusters vs resolution on size/depth-matched subsamples (median, IQR)
##  C. cluster-free heterogeneity metrics on the matched subsamples
##  D. % of cells detecting known regional genes in each subset
##
## Run from the repo root: Rscript analysis/cart_ob_subclustering/05_summary_figure.R

source("analysis/cart_ob_subclustering/helpers.R")
suppressPackageStartupMessages(library(patchwork))

grp_cols <- c("cartilage" = "#257de0", "osteoblast" = "#f47230", "cartilage (jaw only)" = "#00b894")
theme_set(theme_minimal(base_size = 10) +
          theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey88"),
                legend.position = "bottom", strip.text = element_text(face = "bold")))

## A
summ <- read.csv(file.path(res_dir, "subcluster_summary.csv")) |>
  pivot_longer(c(n_clusters, n_supported), names_to = "count", values_to = "n") |>
  mutate(count = recode(count, n_clusters = "all clusters", n_supported = "supported"),
         dataset = factor(dataset, c("zscape 72 hpf", "Fabian 5 dpf", "Fabian 3 dpf")))
pA <- ggplot(summ, aes(resolution, n, colour = group, linetype = count)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
  facet_wrap(~dataset) + scale_colour_manual(values = grp_cols) +
  scale_linetype_manual(values = c("all clusters" = "dashed", "supported" = "solid")) +
  labs(title = "A. Subclusters on full subsets (not size-matched)", x = "Leiden resolution", y = "clusters",
       colour = NULL, linetype = NULL)

## B
mr <- read.csv(file.path(res_dir, "matched_clusters_by_resolution.csv")) |>
  group_by(dataset, group, resolution) |>
  summarise(med = median(n_supported), lo = quantile(n_supported, .25), hi = quantile(n_supported, .75), .groups = "drop")
n_lab <- read.csv(file.path(res_dir, "subset_sizes.csv")) |> filter(group == "osteoblast") |>
  transmute(dataset, lab = paste0(dataset, " (n = ", floor(0.9 * n_cells), " per subsample)"))
mr <- left_join(mr, n_lab, by = "dataset")
pB <- ggplot(mr, aes(resolution, med, colour = group, fill = group)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
  facet_wrap(~lab) + scale_colour_manual(values = grp_cols) + scale_fill_manual(values = grp_cols) +
  labs(title = "B. Supported subclusters after matching cell number and depth (median, IQR of 50 subsamples)",
       x = "Leiden resolution", y = "supported clusters", colour = NULL, fill = NULL)

## C
metric_lab <- c(stability_ari_res1 = "cluster stability\n(ARI, res 1.0)",
                n_bio_var_genes = "genes above\nPoisson noise",
                n_signal_pcs = "PCs above\npermutation null",
                n_module_genes = "co-varying\nmodule genes",
                dispersion = "dispersion\n(dist. to centroid)")
gm <- read.csv(file.path(res_dir, "matched_global_metrics.csv")) |>
  pivot_longer(all_of(names(metric_lab)), names_to = "metric") |>
  mutate(metric = factor(metric_lab[metric], metric_lab))
pC <- ggplot(gm, aes(group, value, colour = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.4) +
  geom_jitter(width = 0.12, size = 0.5, alpha = 0.5) +
  facet_wrap(metric ~ dataset, scales = "free", ncol = 2, labeller = label_wrap_gen(multi_line = FALSE)) +
  scale_colour_manual(values = grp_cols) +
  labs(title = "C. Cluster-free metrics, matched subsamples", x = NULL, y = NULL) +
  theme(legend.position = "none", strip.text = element_text(size = 7), axis.text.x = element_text(angle = 25, hjust = 1))

## D
pan <- read.csv(file.path(res_dir, "spatial_panel_by_subset.csv")) |>
  filter(category %in% c("dorsal hyoid / HM", "ventral", "joint / interzone", "perichondrium", "maturation / hypertr.")) |>
  mutate(gene = recode(gene, "nkx3-2" = "nkx3.2", "pth1r" = "pth1ra"),   # same gene, different annotation
         gene = factor(gene, unique(gene)), id = factor(id, rev(subset_ids)),
         category = factor(category, unique(category)))
pD <- ggplot(pan, aes(gene, id, fill = pct_cells)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = round(pct_cells)), size = 2.4,
            colour = ifelse(pan$pct_cells > 45, "white", "grey20")) +
  facet_grid(~category, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "#cce3fd", high = "#0e3d7e", limits = c(0, 100), name = "% cells detected") +
  labs(title = "D. Detection of known regional genes", x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 7), panel.grid = element_blank(),
        strip.text = element_text(size = 7))

fig <- (pA / pB / pD) | pC
fig <- fig + plot_layout(widths = c(2.2, 1))
ggsave(file.path(res_dir, "cart_ob_heterogeneity_summary.pdf"), fig, width = 17, height = 14)
ggsave(file.path(res_dir, "cart_ob_heterogeneity_summary.png"), fig, width = 17, height = 14, dpi = 110)
