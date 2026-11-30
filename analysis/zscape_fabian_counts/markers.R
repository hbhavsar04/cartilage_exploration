## Shared marker sets and the per-cell gate used for every dataset.

# cartilage: core chondrocyte matrix genes (sox9a is barely detected in either
# dataset, and col11a2 is also high in mature osteoblasts, so neither is in the gate)
cart_gate_genes <- c("col2a1a", "matn1", "col9a1a", "ucmab")
# osteoblast: sp7 plus bone matrix / mineralisation genes
ob_gate_genes   <- c("sp7", "col10a1a", "ifitm5", "spp1", "entpd5a")
min_hits <- 2   # a cell must detect >= 2 genes of a set to be called

# wider panels used only for descriptive tables
cart_genes <- c("col2a1a", "sox9a", "matn1", "col9a1a", "ucmab", "acanb", "col11a2")
ob_genes   <- c("sp7", "runx2b", "col10a1a", "ifitm5", "spp1", "entpd5a", "bglap")

# counts: genes x cells (raw UMI). Returns one row per cell.
marker_gate <- function(counts) {
  cg <- intersect(cart_gate_genes, rownames(counts))
  og <- intersect(ob_gate_genes,   rownames(counts))
  n_cart <- Matrix::colSums(counts[cg, , drop = FALSE] > 0)
  n_ob   <- Matrix::colSums(counts[og, , drop = FALSE] > 0)
  call <- ifelse(n_cart >= min_hits & n_ob >= min_hits, "both",
          ifelse(n_cart >= min_hits, "cartilage",
          ifelse(n_ob   >= min_hits, "osteoblast", "neither")))
  data.frame(cell = colnames(counts), n_cart = n_cart, n_ob = n_ob, call = call)
}
