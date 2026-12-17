# Differential expression for one study's paired RNA-seq (PLAN.md §7.2, items 4-5), from the
# plan `whale rnaseq-differential` wrote (design.tsv, contrasts.tsv). Run from the repository
# root in the pinned DESeq2 container:
#
#   Rscript workflows/differential/deseq2.R <STUDY_ID> data/studies/<STUDY_ID>/rnaseq/differential
#
# Input: the study's committed Salmon gene tables (data/studies/<ID>/rnaseq/: gene_counts =
# estimated reads, rounded here; gene_length = each library's average transcript length, used as
# DESeq2's avgTxLength offset as tximport would). design.tsv has one row per sample: `library` names
# the sample, `libraries` its comma-separated libraries (summed: counts added, lengths averaged),
# `set` its comparison set, `group` its group, and any covariates. contrasts.tsv names each group
# tested against the reference group of its set, with the set's formula.
#
# Model: one DESeq2 fit per comparison set, with the set's formula (covariates + group), Wald test
# per contrast, Benjamini-Hochberg with DESeq2's independent filtering, and the log2 fold change also
# shrunk with lfcShrink(type = "normal") so that low-count genes do not dominate |log2FC|.
#
# Output (in the output folder): <contrast_id>.tsv.gz per contrast (gene_id, base_mean, log2fc,
# lfc_se, stat, p, fdr, log2fc_shrunk) and run_info.tsv.

suppressPackageStartupMessages(library(DESeq2))

MIN_COUNT_LIBS <- 3     # a gene is fitted when at least this many libraries have >= 10 reads

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
study <- args[1]; out <- args[2]
rna_dir <- file.path("data", "studies", study, "rnaseq")

design <- read.delim(file.path(out, "design.tsv"), colClasses = "character", check.names = FALSE)
contrasts <- read.delim(file.path(out, "contrasts.tsv"), colClasses = "character", check.names = FALSE)

libs_of <- strsplit(design$libraries, ",", fixed = TRUE)
read_matrix <- function(name, combine) {
  m <- read.delim(gzfile(file.path(rna_dir, name)), check.names = FALSE, colClasses = c(gene_id = "character"))
  rownames(m) <- m$gene_id
  m <- as.matrix(m[, unique(unlist(libs_of)), drop = FALSE])
  out <- sapply(libs_of, function(l) combine(m[, l, drop = FALSE]))
  if (is.null(dim(out))) out <- matrix(out, ncol = length(libs_of))
  dimnames(out) <- list(rownames(m), design$library)
  out
}
counts_all <- round(read_matrix("gene_counts.tsv.gz", rowSums))
lengths_all <- read_matrix("gene_length.tsv.gz", rowMeans)
stopifnot(identical(rownames(counts_all), rownames(lengths_all)))
storage.mode(counts_all) <- "integer"

fmt <- function(x, digits) ifelse(is.na(x), "", formatC(x, digits = digits, format = "g"))
fitted <- c()
for (set in unique(contrasts$set)) {
  cts <- contrasts[contrasts$set == set, , drop = FALSE]
  in_set <- design$set == set
  counts <- counts_all[, in_set, drop = FALSE]
  lengths <- lengths_all[, in_set, drop = FALSE]
  keep <- rowSums(counts >= 10) >= MIN_COUNT_LIBS
  counts <- counts[keep, , drop = FALSE]
  lengths <- lengths[keep, , drop = FALSE]
  lengths[lengths <= 0 | is.na(lengths)] <- 1
  fitted[set] <- sum(keep)

  formula <- as.formula(cts$formula[1])
  cd <- design[in_set, all.vars(formula), drop = FALSE]
  rownames(cd) <- design$library[in_set]
  for (col in names(cd)) cd[[col]] <- factor(cd[[col]])
  cd$group <- relevel(cd$group, ref = cts$reference_group[1])

  dds <- DESeqDataSetFromMatrix(counts, cd, formula)
  assays(dds)[["avgTxLength"]] <- lengths
  dds <- DESeq(dds, quiet = TRUE)

  for (i in seq_len(nrow(cts))) {
    ct <- cts[i, ]
    coef <- paste0("group_", ct$group, "_vs_", ct$reference_group)
    res <- results(dds, name = coef, alpha = 0.05)
    shr <- lfcShrink(dds, coef = coef, type = "normal", quiet = TRUE)
    tab <- data.frame(gene_id = rownames(res),
                      base_mean = fmt(res$baseMean, 6),
                      log2fc = fmt(res$log2FoldChange, 5),
                      lfc_se = fmt(res$lfcSE, 4),
                      stat = fmt(res$stat, 5),
                      p = fmt(res$pvalue, 4),
                      fdr = fmt(res$padj, 4),
                      log2fc_shrunk = fmt(shr$log2FoldChange, 5),
                      check.names = FALSE)
    con <- gzfile(file.path(out, paste0(ct$contrast_id, ".tsv.gz")), "w")
    write.table(tab, con, sep = "\t", quote = FALSE, row.names = FALSE)
    close(con)
    cat(sprintf("%s: %d genes fitted, %d at FDR < 0.05\n", ct$contrast_id, nrow(res),
                sum(res$padj < 0.05, na.rm = TRUE)))
  }
}

genes_fitted <- if (length(fitted) == 1) as.character(fitted[[1]]) else
  paste(sprintf("%s:%d", names(fitted), fitted), collapse = ";")
info <- data.frame(key = c("deseq2_version", "r_version", "genes_input", "genes_fitted", "min_count_libs"),
                   value = c(as.character(packageVersion("DESeq2")), paste(R.version$major, R.version$minor, sep = "."),
                             nrow(counts_all), genes_fitted, MIN_COUNT_LIBS))
write.table(info, file.path(out, "run_info.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
