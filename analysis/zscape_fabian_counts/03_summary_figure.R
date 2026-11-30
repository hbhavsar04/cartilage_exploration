## 03_summary_figure.R
## Cartilage vs osteoblast cell counts across zscape and Fabian, from the
## tables written by scripts 01 and 02.
## Run from the repo root: Rscript analysis/zscape_fabian_counts/03_summary_figure.R

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
res <- "analysis/zscape_fabian_counts/results"

z <- read.csv(file.path(res, "zscape_annotation_summary.csv")) |>
  filter(timepoint %in% c(48, 72, 96)) |>
  transmute(dataset = "zscape (annotation)", sample = paste(timepoint, "hpf"), cartilage, osteoblast)
f <- read.csv(file.path(res, "fabian_cluster_counts.csv")) |>
  transmute(dataset = paste("Fabian", modality), sample = stage, cartilage, osteoblast)

d <- bind_rows(z, f) |>
  pivot_longer(c(cartilage, osteoblast), names_to = "cell_type", values_to = "n") |>
  mutate(dataset = factor(dataset, c("zscape (annotation)", "Fabian scRNA-seq", "Fabian snATAC-seq")))

p <- ggplot(d, aes(sample, n, fill = cell_type)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "white", linewidth = 0.5) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.4, size = 3, colour = "grey20") +
  facet_wrap(~dataset, scales = "free_x") +
  scale_fill_manual(values = c(cartilage = "#257de0", osteoblast = "#f47230"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "cells / nuclei",
       title = "Chondrocytes outnumber osteoblasts in zscape and Fabian scRNA-seq",
       subtitle = "zscape: cell_type_sub labels. Fabian: clusters called from marker genes (see 02_fabian_counts.R)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "top", legend.justification = "left")

ggsave(file.path(res, "cartilage_vs_osteoblast_counts.pdf"), p, width = 10, height = 4.5)
ggsave(file.path(res, "cartilage_vs_osteoblast_counts.png"), p, width = 10, height = 4.5, dpi = 150, bg = "white")
