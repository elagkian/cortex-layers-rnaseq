# Step 4 (optional): GO biological-process enrichment of the DEGs, grouped by peak layer.
# Hypergeometric test, BH-corrected, background = all expressed (tested) genes. Needs no internet.
# Rscript analysis_enrich.R <all_genes.csv> <go.csv> <go_dotplot.png>
suppressMessages({library(clusterProfiler); library(org.Hs.eg.db); library(ggplot2)})
a <- commandArgs(trailingOnly = TRUE); stopifnot(length(a) == 3)
r <- read.csv(a[1]); strip <- function(x) sub("\\..*$", "", x)
r <- r[!grepl("_PAR_Y", r$gene_id), ]
universe <- unique(strip(r$gene_id))
layers <- c("L1", "L2", "L3", "L4", "L5", "L6", "WM")
gl <- split(strip(r$gene_id[r$DE]), factor(r$peak_layer[r$DE], levels = layers))
gl <- gl[lengths(gl) >= 5]                                   # too few genes for a meaningful test
res <- if (length(gl)) tryCatch(compareCluster(gl, fun = "enrichGO", OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = "BP",
                                               universe = universe, pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05,
                                               readable = TRUE), error = function(e) NULL) else NULL
df <- if (is.null(res)) data.frame() else as.data.frame(res)
write.csv(df, a[2], row.names = FALSE)
if (nrow(df)) {
  ggsave(a[3], dotplot(res, showCategory = 4, font.size = 8), width = 9, height = 9, dpi = 130)
} else {
  png(a[3], 600, 300); plot.new(); text(0.5, 0.5, "no significant GO terms"); invisible(dev.off())
}
cat("GO terms:", nrow(df), " groups with terms:", length(unique(df$Cluster)), "\n")
