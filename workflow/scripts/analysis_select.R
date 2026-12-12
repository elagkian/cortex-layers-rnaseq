# Step 3: multiple-testing correction and DEG selection (adjusted p < cutoff and fold change > cutoff).
# Rscript analysis_select.R <pvalues.csv> <gene_names.tsv> <correction> <padj_cutoff> <fc_cutoff> <all_genes.csv> <degs.csv> <volcano.png>
# correction: any method of R's p.adjust (holm, hochberg, hommel, bonferroni, BH, BY, none)
suppressMessages(library(ggplot2))
a <- commandArgs(trailingOnly = TRUE); stopifnot(length(a) == 8, a[3] %in% p.adjust.methods)
r <- read.csv(a[1]); gn <- read.delim(a[2], header = FALSE, col.names = c("id", "name"))
cut_p <- as.numeric(a[4]); cut_fc <- as.numeric(a[5])
r$gene_name <- gn$name[match(r$gene_id, gn$id)]
r$padj <- p.adjust(r$pval, method = a[3])
r$DE <- !is.na(r$padj) & r$padj < cut_p & r$fc > cut_fc
r <- r[order(r$pval), c("gene_id", "gene_name", "pval", "padj", "fc", "peak_layer", "DE")]
write.csv(r, a[6], row.names = FALSE)
write.csv(r[r$DE, ], a[7], row.names = FALSE)

r$lab <- ifelse(r$DE & seq_len(nrow(r)) <= 15, r$gene_name, NA)
p <- ggplot(r[!is.na(r$padj), ], aes(log(fc), -log10(padj), colour = DE)) + geom_point(size = 0.6, alpha = 0.6) +
  geom_text(aes(label = lab), size = 2.6, vjust = -0.6, na.rm = TRUE, show.legend = FALSE) +
  geom_vline(xintercept = log(cut_fc), linetype = "dotted") + geom_hline(yintercept = -log10(cut_p), linetype = "dotted") +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "red")) + theme_minimal() +
  labs(x = "log(fold change, max/min layer)", y = sprintf("-log10(%s-adjusted p)", a[3]), title = sprintf("%d DEGs", sum(r$DE)))
ggsave(a[8], p, width = 7, height = 5, dpi = 130)
cat(a[3], ": ", sum(r$DE), " DEGs\n", sep = "")
