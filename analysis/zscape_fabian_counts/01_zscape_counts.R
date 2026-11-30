## 01_zscape_counts.R
## How many chondrocytes vs osteoblasts are in zscape (Saunders et al. 2023)?
##
## Two independent counts:
##  A. the authors' annotation (cell_type_sub), per timepoint
##  B. a per-cell marker gate (same rule as script 02 uses for Fabian), to check
##     that A is not just an annotation artefact
## Also reports sequencing depth (UMIs, genes) for each group, because low depth
## was the main weakness of the osteoblast data.
##
## Run from the repo root: Rscript analysis/zscape_fabian_counts/01_zscape_counts.R

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr); library(ggplot2)
})

zscape_rds <- "/Volumes/kwongroup/Hayden Bhavsar/R files/RDS_seurat_objects/saunders.rds"
out_dir <- "analysis/zscape_fabian_counts/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source("analysis/zscape_fabian_counts/markers.R")

## ---- annotation groups ------------------------------------------------------
# Clean skeletal annotations. "pharyngeal arch (contains muscle, early cartilage)"
# and "head mesenchyme/PA cartilage" are mixed clusters, so they are reported
# separately as "mixed (contains cartilage)" rather than counted as cartilage.
ann_groups <- c(
  "jaw chondrocyte"                                    = "cartilage",
  "chondrocranium"                                     = "cartilage",
  "osteoblast"                                         = "osteoblast",
  "mineralized tissue, bone"                           = "osteoblast",
  "pharyngeal arch (contains muscle, early cartilage)" = "mixed (contains cartilage)",
  "head mesenchyme/PA cartilage"                       = "mixed (contains cartilage)"
)

o  <- readRDS(zscape_rds)
md <- o@meta.data
md$ann_group <- unname(ann_groups[md$cell_type_sub])
md$ann_group[is.na(md$ann_group)] <- "other"

## ---- A. annotation counts ---------------------------------------------------
ann_counts <- md |>
  filter(ann_group != "other") |>
  count(timepoint, ann_group, cell_type_sub, name = "n_cells") |>
  arrange(timepoint, ann_group)
write.csv(ann_counts, file.path(out_dir, "zscape_annotation_counts_by_timepoint.csv"), row.names = FALSE)

ann_wide <- md |>
  filter(ann_group != "other", !is.na(timepoint)) |>   # a few cells lack a timepoint
  count(timepoint, ann_group) |>
  pivot_wider(names_from = ann_group, values_from = n, values_fill = 0) |>
  left_join(count(md, timepoint, name = "total_cells"), by = "timepoint") |>
  mutate(cart_to_ob_ratio = ifelse(osteoblast > 0, round(cartilage / osteoblast, 1), NA))
write.csv(ann_wide, file.path(out_dir, "zscape_annotation_summary.csv"), row.names = FALSE)
message("Annotation counts by timepoint (hpf):"); print(as.data.frame(ann_wide))

## ---- B. marker-gate counts --------------------------------------------------
cnt  <- GetAssayData(o, assay = "RNA", layer = "counts")
gate <- marker_gate(cnt)
md$gate <- gate$call[match(rownames(md), gate$cell)]

gate_counts <- md |>
  filter(timepoint %in% c(48, 72, 96)) |>
  count(timepoint, gate) |>
  pivot_wider(names_from = gate, values_from = n, values_fill = 0)
write.csv(gate_counts, file.path(out_dir, "zscape_marker_gate_counts.csv"), row.names = FALSE)
message("Marker-gate counts:"); print(as.data.frame(gate_counts))

# how well do the gate and the annotation agree (72 hpf)?
agree <- md |> filter(timepoint == 72) |> count(ann_group, gate) |>
  pivot_wider(names_from = gate, values_from = n, values_fill = 0)
write.csv(agree, file.path(out_dir, "zscape_72hpf_annotation_vs_gate.csv"), row.names = FALSE)
print(as.data.frame(agree))

## ---- depth and marker detection per annotated group (48-96 hpf) -------------
sk <- md |> filter(ann_group %in% c("cartilage", "osteoblast"), timepoint %in% c(48, 72, 96))
depth <- sk |> group_by(timepoint, cell_type_sub) |>
  summarise(n_cells = n(), median_umi = median(nCount_RNA),
            median_genes = median(nFeature_RNA), .groups = "drop")
write.csv(depth, file.path(out_dir, "zscape_depth_by_celltype.csv"), row.names = FALSE)
print(as.data.frame(depth))

g   <- intersect(c(cart_genes, ob_genes), rownames(cnt))
grp <- paste(sk$timepoint, sk$cell_type_sub, sep = " hpf | ")
det <- sapply(split(rownames(sk), grp), function(i) Matrix::rowMeans(cnt[g, i, drop = FALSE] > 0))
write.csv(round(t(det), 3), file.path(out_dir, "zscape_marker_detection_by_celltype.csv"))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_01_zscape.txt"))
