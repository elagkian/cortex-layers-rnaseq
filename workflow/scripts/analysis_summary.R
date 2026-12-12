# Step 5: compare every combination of quantification method x DE test x correction.
# Rscript analysis_summary.R <gene_names.tsv> <out_dir> <degs.csv> [<degs.csv> ...]
# Each degs.csv must sit in .../<method>/<test>/<correction>/degs.csv (the analysis folder layout).
a <- commandArgs(trailingOnly = TRUE); stopifnot(length(a) >= 3)
gn <- read.delim(a[1], header = FALSE, col.names = c("id", "name")); out <- a[2]; files <- a[-(1:2)]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
layers <- c("L1", "L2", "L3", "L4", "L5", "L6", "WM")
parts <- do.call(rbind, lapply(files, function(f) rev(strsplit(dirname(f), "/")[[1]])[3:1]))
label <- apply(parts, 1, paste, collapse = " / ")
degs <- setNames(lapply(files, read.csv), label)

counts <- data.frame(method = parts[, 1], test = parts[, 2], correction = parts[, 3], DEGs = sapply(degs, nrow),
                     t(sapply(degs, function(d) table(factor(d$peak_layer, levels = layers)))), check.names = FALSE)
write.csv(counts, file.path(out, "deg_counts.csv"), row.names = FALSE)

ids <- lapply(degs, `[[`, "gene_id")
jac <- outer(seq_along(ids), seq_along(ids), Vectorize(function(i, j) {
  u <- length(union(ids[[i]], ids[[j]])); if (u == 0) NA else length(intersect(ids[[i]], ids[[j]])) / u }))
dimnames(jac) <- list(label, label)
write.csv(round(jac, 3), file.path(out, "deg_overlap_jaccard.csv"))
if (length(ids) > 1) {
  png(file.path(out, "deg_overlap_jaccard.png"), 300 + 60 * length(ids), 250 + 60 * length(ids), res = 120)
  par(mar = c(12, 12, 2, 1))
  image(seq_along(ids), seq_along(ids), jac[, rev(seq_along(ids))], zlim = c(0, 1), col = hcl.colors(50, "Blues", rev = TRUE),
        axes = FALSE, xlab = "", ylab = "", main = "DEG overlap (Jaccard)")
  axis(1, seq_along(ids), label, las = 2, cex.axis = 0.7); axis(2, seq_along(ids), rev(label), las = 2, cex.axis = 0.7)
  invisible(dev.off())
}
core <- Reduce(intersect, ids)
write.csv(data.frame(gene_id = core, gene_name = gn$name[match(core, gn$id)]), file.path(out, "degs_in_all_combinations.csv"), row.names = FALSE)

mk <- c("RELN", "NDNF", "CUX2", "LAMP5", "RORB", "BCL11B", "FEZF2", "TLE4", "FOXP2", "NR4A2", "MBP", "PLP1", "MOBP")
mid <- gn$id[match(mk, gn$name)]
markers <- data.frame(gene = mk, sapply(degs, function(d) ifelse(mid %in% d$gene_id, d$peak_layer[match(mid, d$gene_id)], "-")),
                      check.names = FALSE)
write.csv(markers, file.path(out, "markers_DE.csv"), row.names = FALSE)
print(counts[, 1:4], row.names = FALSE); cat("DEGs found in all", length(ids), "combinations:", length(core), "\n")
