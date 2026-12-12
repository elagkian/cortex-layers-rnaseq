# Step 2: differential expression across layers, accounting for the individual. One p-value per gene.
# Rscript analysis_de.R <prepared.rds> <ancova|deseq2> <out.csv>
#   ancova : lm(log1p(TPM) ~ individual + layer) vs lm(~ individual), F-test
#   deseq2 : DESeq2 likelihood-ratio test on rounded counts, full ~ individual + layer, reduced ~ individual
# Fold change (max/min layer mean of log1p TPM) and peak layer (highest mean TPM) are the same for both tests.
a <- commandArgs(trailingOnly = TRUE); stopifnot(length(a) == 3, a[2] %in% c("ancova", "deseq2"))
d <- readRDS(a[1]); meta <- d$meta; layers <- levels(meta$layer)
present <- layers[layers %in% meta$layer]
y <- t(log1p(d$tpm))
X1 <- model.matrix(~ individual + layer, droplevels(meta)); X0 <- model.matrix(~ individual, droplevels(meta))
if (nrow(X1) - ncol(X1) < 1) stop("too few samples for the model ~ individual + layer")

if (a[2] == "ancova") {
  rss1 <- colSums(lm.fit(X1, y)$residuals^2); rss0 <- colSums(lm.fit(X0, y)$residuals^2)
  df1 <- ncol(X1) - ncol(X0); df2 <- nrow(X1) - ncol(X1)
  p <- pf((pmax(rss0 - rss1, 0) / df1) / (rss1 / df2), df1, df2, lower.tail = FALSE)
} else {
  suppressMessages(library(DESeq2))
  dds <- DESeqDataSetFromMatrix(round(d$counts), droplevels(meta), ~ individual + layer)
  dds <- suppressMessages(DESeq(dds, test = "LRT", reduced = ~ individual, quiet = TRUE))
  p <- results(dds)$pvalue; names(p) <- rownames(dds); p <- p[colnames(y)]
}
logavg <- sapply(present, function(l) colMeans(y[meta$layer == l, , drop = FALSE]))
tpmavg <- sapply(present, function(l) rowMeans(d$tpm[, meta$layer == l, drop = FALSE]))
out <- data.frame(gene_id = colnames(y), pval = unname(p),
                  fc = unname(exp(apply(logavg, 1, max) - apply(logavg, 1, min))),
                  peak_layer = present[max.col(tpmavg, ties.method = "first")])
write.csv(out, a[3], row.names = FALSE)
cat(a[2], ": ", nrow(out), " genes tested, ", sum(is.na(out$pval)), " without p-value\n", sep = "")
