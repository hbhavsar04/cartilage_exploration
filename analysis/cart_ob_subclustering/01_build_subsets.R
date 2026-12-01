## 01_build_subsets.R
## Pull the cartilage and osteoblast cells out of zscape (72 hpf) and the Fabian
## sox10+ scRNA-seq (3 and 5 dpf) and save each as a small Seurat object with
## raw counts only, so later scripts don't reload the 2-3 GB parent objects.
##
## Group calls are the same as in analysis/zscape_fabian_counts:
##   zscape  cartilage = jaw chondrocyte + chondrocranium; osteoblast = osteoblast
##           + mineralized tissue, bone
##   Fabian  5 dpf cartilage = clusters 9, 11; osteoblast = 14
##           3 dpf cartilage = clusters 7, 9, 15 (no osteoblast cluster at 3 dpf)
## Batch: zscape embryo and experiment (embryo name minus the well); Fabian bio.rep.
##
## Run from the repo root: Rscript analysis/cart_ob_subclustering/01_build_subsets.R

source("analysis/cart_ob_subclustering/helpers.R")

zscape_rds <- "/Volumes/kwongroup/Hayden Bhavsar/R files/RDS_seurat_objects/saunders.rds"
fabian_dir <- "/Users/msbl/Desktop/Hayden/git_repos/sox10_sc_analysis/data/raw"

make_subset <- function(parent, cells, meta) {
  cnt <- GetAssayData(parent, assay = "RNA", layer = "counts")[, cells]
  cnt <- cnt[Matrix::rowSums(cnt) > 0, ]
  CreateSeuratObject(cnt, meta.data = meta[cells, , drop = FALSE])
}

sizes <- list()

## ---- zscape 72 hpf ------------------------------------------------------------
o  <- readRDS(zscape_rds)
md <- o@meta.data
md$experiment <- sub("_[A-H][0-9]+$", "", md$embryo)
md$batch      <- md$experiment
md$orig_label <- md$cell_type_sub
md$parent_cluster <- as.character(md$RNA_snn_res.0.8)

cart_cells <- rownames(md)[md$timepoint %in% 72 & md$cell_type_sub %in% c("jaw chondrocyte", "chondrocranium")]
jaw_cells  <- rownames(md)[md$timepoint %in% 72 & md$cell_type_sub == "jaw chondrocyte"]
ob_cells   <- rownames(md)[md$timepoint %in% 72 & md$cell_type_sub %in% c("osteoblast", "mineralized tissue, bone")]
message("zscape gene_target among selected cells:")
print(table(md[c(cart_cells, ob_cells), "gene_target"], useNA = "ifany"))
message("zscape experiments among selected cells:")
print(table(md[c(cart_cells, ob_cells), "experiment"], md[c(cart_cells, ob_cells), "tissue"]))

keep_cols <- c("nCount_RNA", "nFeature_RNA", "orig_label", "parent_cluster", "embryo", "experiment", "batch", "gene_target")
for (x in list(list("zs72_cart", cart_cells), list("zs72_jaw", jaw_cells), list("zs72_ob", ob_cells))) {
  s <- make_subset(o, x[[2]], md[, keep_cols])
  saveRDS(s, file.path(obj_dir, paste0(x[[1]], ".rds")))
  sizes[[x[[1]]]] <- c(n_cells = ncol(s), median_umi = median(s$nCount_RNA))
}
rm(o, md); gc()

## ---- Fabian scRNA ---------------------------------------------------------------
fab <- list("5dpf" = list(fab5_cart = c("9", "11"), fab5_ob = "14"),
            "3dpf" = list(fab3_cart = c("7", "9", "15")))
for (s in names(fab)) {
  r  <- readRDS(file.path(fabian_dir, paste0(s, "_scRNA.rds")))
  md <- r@meta.data
  md$parent_cluster <- as.character(md$RNA_snn_res.0.8)
  md$orig_label <- paste0("Fabian cl", md$parent_cluster)
  md$batch <- as.character(md$bio.rep)
  for (id in names(fab[[s]])) {
    cells <- rownames(md)[md$parent_cluster %in% fab[[s]][[id]]]
    sub <- make_subset(r, cells, md[, c("nCount_RNA", "nFeature_RNA", "orig_label", "parent_cluster", "batch")])
    saveRDS(sub, file.path(obj_dir, paste0(id, ".rds")))
    sizes[[id]] <- c(n_cells = ncol(sub), median_umi = median(sub$nCount_RNA))
    message(id, " batches:"); print(table(sub$batch))
  }
  rm(r, md); gc()
}

sizes <- data.frame(id = names(sizes), do.call(rbind, sizes)) |> left_join(subset_info, by = "id")
write.csv(sizes, file.path(res_dir, "subset_sizes.csv"), row.names = FALSE)
print(sizes)
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_01.txt"))
