## 02_fabian_counts.R
## How many chondrocytes vs osteoblasts are in the Fabian et al. 2022 sox10+ data
## (3 and 5 dpf; scRNA-seq and snATAC-seq)?
##
## The objects have no cell-type labels, only clusters (res 0.8). Clusters were
## called cartilage or osteoblast by hand from the marker tables this script
## writes (*_cluster_markers.csv) plus each cluster's top FindAllMarkers genes:
##   3dpf RNA  cartilage 7, 9 (col2a1a/matn1/col9a1a ~100%), 15 (ucmab, loxl4,
##             col8a2, hapln1b: perichondrium/early chondrocyte)
##             osteoblast: NONE. sp7 <= 3% in every cluster. Note that
##             sox10_sc_analysis called cluster 2 the OB cluster, but cluster 2
##             is cycling cells (hmgb2a, rrm2, aurkb) with sp7 in 3% of cells.
##   5dpf RNA  cartilage 9, 11; osteoblast 14 (ifitm5, col10a1a, spp1, sp7)
##   3dpf ATAC cartilage 6 (acana, mia, wisp3), 14 (loxl4, col8a2, like RNA 15);
##             osteoblast 8
##   5dpf ATAC cartilage 11; osteoblast 2
## The RNA data also get the same per-cell marker gate as zscape (markers.R).
##
## Run from the repo root: Rscript analysis/zscape_fabian_counts/02_fabian_counts.R

suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(Matrix); library(dplyr); library(tidyr)
})

raw_dir <- "/Users/msbl/Desktop/Hayden/git_repos/sox10_sc_analysis/data/raw"
out_dir <- "analysis/zscape_fabian_counts/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source("analysis/zscape_fabian_counts/markers.R")

calls <- list(
  RNA  = list("3dpf" = list(cartilage = c("7", "9", "15"), osteoblast = character(0)),
              "5dpf" = list(cartilage = c("9", "11"),      osteoblast = "14")),
  ATAC = list("3dpf" = list(cartilage = c("6", "14"),      osteoblast = "8"),
              "5dpf" = list(cartilage = "11",              osteoblast = "2"))
)

label_clusters <- function(clu, cl) {
  ifelse(clu %in% cl$cartilage, "cartilage", ifelse(clu %in% cl$osteoblast, "osteoblast", "other"))
}

rows <- list(); gate_rows <- list(); depth_rows <- list()

for (s in c("3dpf", "5dpf")) {
  ## ---- scRNA-seq -------------------------------------------------------------
  rna <- readRDS(file.path(raw_dir, paste0(s, "_scRNA.rds")))
  cnt <- GetAssayData(rna, assay = "RNA", layer = "counts")
  clu <- as.character(rna$RNA_snn_res.0.8)

  g   <- intersect(c(cart_genes, ob_genes), rownames(cnt))
  det <- sapply(split(seq_len(ncol(cnt)), clu), function(i) Matrix::rowMeans(cnt[g, i, drop = FALSE] > 0))
  write.csv(data.frame(cluster = colnames(det), n_cells = as.integer(table(clu)[colnames(det)]),
                       round(t(det), 3)),
            file.path(out_dir, paste0("fabian_", s, "_RNA_cluster_markers.csv")), row.names = FALSE)

  lab <- label_clusters(clu, calls$RNA[[s]])
  rows[[paste(s, "RNA")]] <- data.frame(stage = s, modality = "scRNA-seq",
                                        cartilage = sum(lab == "cartilage"),
                                        osteoblast = sum(lab == "osteoblast"), total = length(lab))

  gate <- marker_gate(cnt)
  gate_rows[[s]] <- data.frame(stage = s, t(as.matrix(table(factor(gate$call,
                    levels = c("cartilage", "osteoblast", "both", "neither"))))), total = ncol(cnt))

  depth_rows[[s]] <- data.frame(stage = s, group = lab, umi = rna$nCount_RNA, genes = rna$nFeature_RNA) |>
    group_by(stage, group) |>
    summarise(n_cells = n(), median_umi = median(umi), median_genes = median(genes), .groups = "drop")
  rm(rna, cnt); gc()

  ## ---- snATAC-seq (imputed gene activity) ------------------------------------
  atac <- readRDS(file.path(raw_dir, paste0(s, "_snATAC_SnapATAC.rds")))
  aclu <- as.character(atac$ATAC_snn_res.0.8)
  act  <- GetAssayData(atac, assay = "ACTIVITY", layer = "data")
  g    <- intersect(c(cart_genes, ob_genes), rownames(act))
  m    <- sapply(split(seq_len(ncol(act)), aclu), function(i) Matrix::rowMeans(act[g, i, drop = FALSE]))
  z    <- t(scale(t(m)))   # z-score each gene across clusters
  write.csv(data.frame(cluster = colnames(z), n_nuclei = as.integer(table(aclu)[colnames(z)]),
                       round(t(z), 2)),
            file.path(out_dir, paste0("fabian_", s, "_ATAC_cluster_markers_z.csv")), row.names = FALSE)

  alab <- label_clusters(aclu, calls$ATAC[[s]])
  rows[[paste(s, "ATAC")]] <- data.frame(stage = s, modality = "snATAC-seq",
                                         cartilage = sum(alab == "cartilage"),
                                         osteoblast = sum(alab == "osteoblast"), total = length(alab))
  rm(atac, act); gc()
}

cluster_counts <- bind_rows(rows) |> mutate(cart_to_ob_ratio = ifelse(osteoblast > 0, round(cartilage / osteoblast, 1), NA))
gate_counts    <- bind_rows(gate_rows)
depth          <- bind_rows(depth_rows)
write.csv(cluster_counts, file.path(out_dir, "fabian_cluster_counts.csv"), row.names = FALSE)
write.csv(gate_counts,    file.path(out_dir, "fabian_RNA_marker_gate_counts.csv"), row.names = FALSE)
write.csv(depth,          file.path(out_dir, "fabian_RNA_depth_by_group.csv"), row.names = FALSE)
print(cluster_counts); print(gate_counts); print(as.data.frame(depth))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_02_fabian.txt"))
