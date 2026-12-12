# Step 1 of the analysis: choose samples, filter expressed genes, sample-level QC (PCA, correlation).
# Rscript analysis_prepare.R <tpm.tsv> <counts.tsv> <sample_table.csv> <drop_samples|none> <out.rds> <pca.png> <corr.png> <qc.txt>
suppressMessages(library(ggplot2))
a <- commandArgs(trailingOnly = TRUE); stopifnot(length(a) == 8)
layers <- c("L1", "L2", "L3", "L4", "L5", "L6", "WM")
meta <- read.csv(a[3], stringsAsFactors = FALSE)
drop <- if (a[4] == "none") character(0) else strsplit(a[4], ",")[[1]]
unknown <- setdiff(drop, c(meta$run, meta$sample))
if (length(unknown)) stop("drop_samples not found in the sample table: ", paste(unknown, collapse = ", "))
meta <- meta[!(meta$run %in% drop | meta$sample %in% drop), ]
meta$layer <- factor(meta$layer, levels = layers); meta$individual <- factor(meta$individual)

rd <- function(f) {
  m <- as.matrix(read.delim(f, row.names = 1, check.names = FALSE))
  miss <- setdiff(meta$run, colnames(m))
  if (length(miss)) stop("samples missing in ", f, ": ", paste(miss, collapse = ", "))
  m[, meta$run, drop = FALSE]
}
tpm <- rd(a[1]); counts <- rd(a[2])
stopifnot(identical(rownames(tpm), rownames(counts)))

# expression filter: detected in at least half of the samples OR mean TPM >= 1
keep <- rowMeans(tpm > 0) >= 0.5 | rowMeans(tpm) >= 1
saveRDS(list(tpm = tpm[keep, ], counts = counts[keep, ], meta = meta), a[5])

x <- log1p(tpm[keep, ])
pca <- prcomp(t(x), center = TRUE, scale. = TRUE)
ve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
df <- data.frame(pca$x[, 1:2], meta)
p <- ggplot(df, aes(PC1, PC2, colour = layer, shape = individual)) + geom_point(size = 4) + theme_bw() +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), title = sprintf("PCA, %d samples", nrow(meta)))
ggsave(a[6], p, width = 7, height = 5, dpi = 130)

cs <- cor(tpm[keep, ], method = "spearman"); o <- order(meta$layer, meta$individual)
lab <- paste(meta$layer, meta$individual, sep = "_")
png(a[7], 1000, 900, res = 130); par(mar = c(6, 6, 3, 1))
image(seq_along(o), seq_along(o), cs[o, rev(o)], col = hcl.colors(50, "YlOrRd", rev = TRUE), axes = FALSE, xlab = "", ylab = "",
      main = "Spearman correlation between samples")
axis(1, seq_along(o), lab[o], las = 2, cex.axis = 0.65); axis(2, seq_along(o), rev(lab[o]), las = 2, cex.axis = 0.65)
invisible(dev.off())

r2 <- function(k, f) summary(lm(pca$x[, k] ~ f))$r.squared
writeLines(c(sprintf("samples: %d (dropped: %s)", nrow(meta), if (length(drop)) paste(drop, collapse = ", ") else "none"),
             sprintf("genes: %d total, %d expressed", nrow(tpm), sum(keep)),
             sprintf("PC%d: %.1f%% variance, R2 layer %.2f, R2 individual %.2f", 1:3, ve[1:3],
                     sapply(1:3, r2, meta$layer), sapply(1:3, r2, meta$individual))), a[8])
