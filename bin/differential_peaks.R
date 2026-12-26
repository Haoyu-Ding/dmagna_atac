args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(DESeq2))
counts <- read.delim(args[1], row.names = 1, check.names = FALSE)
metadata <- read.delim(args[2], row.names = 1, check.names = FALSE, colClasses = "character")
output <- args[3]
design_formula <- as.formula(paste("~", args[4]))
control <- args[5]
treated <- args[6]
fdr <- as.numeric(args[7])
minimum_count <- as.integer(args[8])
stopifnot(identical(colnames(counts), rownames(metadata)))
terms <- all.vars(design_formula)
if (!all(terms %in% c("clone", "batch", "treatment")) || !"treatment" %in% terms) {
    stop("Design must contain treatment and optional clone/batch terms")
}
for (term in terms) {
    if (anyNA(metadata[[term]]) || any(metadata[[term]] == "")) stop("Blank design metadata")
    metadata[[term]] <- factor(metadata[[term]])
    if (nlevels(metadata[[term]]) < 2) stop(paste("Design term has only one level:", term))
}
metadata$treatment <- relevel(metadata$treatment, ref = control)
replicates <- table(metadata$treatment)
if (any(replicates < 2)) stop("Differential modeling requires at least two biological replicates per treatment")
model <- model.matrix(design_formula, metadata)
if (qr(model)$rank < ncol(model)) stop("Design is not full rank; clone/batch may be confounded with treatment")
if (nrow(model) <= ncol(model)) stop("Design has no residual degrees of freedom")
dataset <- DESeqDataSetFromMatrix(as.matrix(counts), metadata, design_formula)
keep <- rowSums(counts(dataset)) >= minimum_count
if (sum(keep) < 2) stop("Fewer than two consensus peaks pass minimum total count")
dataset <- dataset[keep, ]
dataset <- DESeq(dataset, sfType = "poscounts", minReplicatesForReplace = Inf)
result <- results(dataset, contrast = c("treatment", treated, control), alpha = fdr)
result <- result[order(result$padj, na.last = TRUE), ]
write.table(as.data.frame(result), file.path(output, "differential_peaks.tsv"), sep = "\t", quote = FALSE, col.names = NA)
significant <- result[!is.na(result$padj) & result$padj < fdr, ]
write.table(as.data.frame(significant), file.path(output, "significant_peaks.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(counts(dataset, normalized = TRUE), file.path(output, "normalized_counts.tsv"), sep = "\t", quote = FALSE, col.names = NA)
pdf(file.path(output, "MA.pdf"))
plotMA(result, alpha = fdr, main = paste(treated, "vs", control))
dev.off()
transformed <- varianceStabilizingTransformation(dataset, blind = FALSE)
coordinates <- prcomp(t(assay(transformed)))
pdf(file.path(output, "PCA.pdf"))
colors <- as.integer(metadata$treatment)
plot(coordinates$x[, 1], coordinates$x[, 2], col = colors, pch = 19, xlab = "PC1", ylab = "PC2")
text(coordinates$x[, 1], coordinates$x[, 2], labels = rownames(metadata), pos = 3, cex = 0.6)
legend("topright", legend = levels(metadata$treatment), col = seq_along(levels(metadata$treatment)), pch = 19)
dev.off()
write.table(data.frame(sample_id = rownames(metadata), coordinates$x), file.path(output, "pca_coordinates.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
jsonlite::write_json(list(design = args[4], control = control, treated = treated, fdr = fdr,
    minimum_total_count = minimum_count, size_factor_type = "poscounts", samples = rownames(metadata),
    model_columns = colnames(model), modeled_peaks = sum(keep), excluded_low_count_peaks = sum(!keep)),
    file.path(output, "design_metadata.json"), pretty = TRUE, auto_unbox = TRUE)
capture.output(sessionInfo(), file = file.path(output, "sessionInfo.txt"))
