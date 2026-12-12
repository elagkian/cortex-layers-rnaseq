# Compare the mapping methods. Run on your own computer (needs only base R):
#   Rscript compare_methods.R <matrices folder> <sample_table.csv> <gene_names.tsv> <output folder>
# Everything after mapping is identical for all methods: same expression filter, same ANCOVA,
# Holm correction, fold change > 2.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4)
mdir <- args[1]; out <- args[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
meta <- read.csv(args[2])
gn <- read.delim(args[3], header = FALSE, col.names = c("id", "name"))
layers <- c("L1", "L2", "L3", "L4", "L5", "L6", "WM")
meta$layer <- factor(meta$layer, levels = layers); meta$individual <- factor(meta$individual)

methods <- c("star_rsem", "star_counts", "kallisto")
methods <- methods[file.exists(file.path(mdir, paste0(methods, "_tpm.tsv")))]
stopifnot(length(methods) >= 2)
read_m <- function(f) {
  m <- as.matrix(read.delim(file.path(mdir, f), row.names = 1, check.names = FALSE))
  stopifnot(all(meta$run %in% colnames(m)))
  m[, meta$run]
}
tpm <- setNames(lapply(paste0(methods, "_tpm.tsv"), read_m), methods)
counts <- setNames(lapply(paste0(methods, "_counts.tsv"), read_m), methods)
ids <- rownames(tpm[[1]])
for (m in methods) { stopifnot(setequal(rownames(tpm[[m]]), ids)); tpm[[m]] <- tpm[[m]][ids, ]; counts[[m]] <- counts[[m]][ids, ] }

analyse <- function(x) {
  keep <- rowMeans(x > 0) >= 0.5 | rowMeans(x) >= 1                     # expression filter (as in analysis_prepare.R)
  y <- t(log1p(x[keep, ]))                                              # samples x genes
  X1 <- model.matrix(~ individual + layer, meta); X0 <- model.matrix(~ individual, meta)
  rss1 <- colSums(lm.fit(X1, y)$residuals^2); rss0 <- colSums(lm.fit(X0, y)$residuals^2)
  df1 <- ncol(X1) - ncol(X0); df2 <- nrow(X1) - ncol(X1)
  p <- pf((pmax(rss0 - rss1, 0) / df1) / (rss1 / df2), df1, df2, lower.tail = FALSE)
  logavg <- sapply(layers, function(l) colMeans(y[meta$layer == l, , drop = FALSE]))
  fc <- exp(apply(logavg, 1, max) - apply(logavg, 1, min))
  de <- which(p.adjust(p, "holm") < 0.1 & fc > 2)
  rawavg <- sapply(layers, function(l) rowMeans(x[keep, meta$layer == l, drop = FALSE]))
  list(keep = rownames(x)[keep], de = colnames(y)[de], peak = setNames(layers[max.col(rawavg, ties.method = "first")], rownames(rawavg)))
}
res <- lapply(tpm, analyse)

# 1. overview per method
overview <- data.frame(method = methods,
  genes_expressed = sapply(res, function(r) length(r$keep)),
  DE_genes = sapply(res, function(r) length(r$de)))
rf <- file.path(mdir, "reads_total.tsv")
if (file.exists(rf)) {
  total <- read.delim(rf); total <- total$reads[match(meta$run, total$sample)]
  overview$median_pct_reads_assigned <- sapply(methods, function(m) round(100 * median(colSums(counts[[m]]) / total), 1))
}
write.csv(overview, file.path(out, "overview.csv"), row.names = FALSE)

# 2. agreement between pairs of methods
pairs <- combn(methods, 2, simplify = FALSE)
common <- Reduce(intersect, lapply(res, `[[`, "keep"))
agree <- do.call(rbind, lapply(pairs, function(q) {
  a <- q[1]; b <- q[2]
  r <- sapply(meta$run, function(s) cor(tpm[[a]][common, s], tpm[[b]][common, s], method = "spearman"))
  da <- res[[a]]$de; db <- res[[b]]$de
  data.frame(pair = paste(a, "vs", b), median_spearman = median(r), min_spearman = min(r),
             DE_shared = length(intersect(da, db)), DE_only_first = length(setdiff(da, db)),
             DE_only_second = length(setdiff(db, da)), jaccard = length(intersect(da, db)) / length(union(da, db)))
}))
write.csv(agree, file.path(out, "agreement.csv"), row.names = FALSE)

# 3. marker genes: does the peak layer stay the same?
mk <- c("RELN", "NDNF", "CUX2", "LAMP5", "RORB", "BCL11B", "FEZF2", "TLE4", "FOXP2", "NR4A2", "MBP", "PLP1", "MOBP")
mid <- gn$id[match(mk, gn$name)]
markers <- data.frame(gene = mk)
for (m in methods) {
  markers[[paste0(m, "_peak")]] <- unname(res[[m]]$peak[mid])
  markers[[paste0(m, "_DE")]] <- mid %in% res[[m]]$de
}
write.csv(markers, file.path(out, "markers.csv"), row.names = FALSE)

# 4. genes on which the methods disagree most, and one scatter plot per pair
avg <- sapply(tpm, function(x) rowMeans(log1p(x[common, ])))
spread <- apply(avg, 1, function(v) max(v) - min(v))
top <- names(sort(spread, decreasing = TRUE))[1:30]
write.csv(data.frame(gene_id = top, gene_name = gn$name[match(top, gn$id)], round(expm1(avg[top, ]), 2)),
          file.path(out, "disagreeing_genes.csv"), row.names = FALSE)
png(file.path(out, "scatter_methods.png"), 600 * length(pairs), 600, res = 120)
par(mfrow = c(1, length(pairs)))
for (q in pairs) {
  plot(avg[, q[1]], avg[, q[2]], pch = 16, cex = 0.35, col = rgb(0, 0, 0, 0.3), xlab = q[1], ylab = q[2],
       main = sprintf("mean log(TPM+1), r = %.3f", cor(avg[, q[1]], avg[, q[2]])))
  abline(0, 1, col = "red")
}
invisible(dev.off())
print(overview, row.names = FALSE); print(agree, row.names = FALSE); print(markers, row.names = FALSE)
