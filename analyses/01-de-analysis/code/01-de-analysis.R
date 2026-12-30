################################################################################
# GSE144304: Differential expression analysis (DESeq2)
# Prefrailty-Mito-Project
#
# Run from the project root (Prefrailty-Mito-Project).
# If needed: BiocManager::install(c("DESeq2", "org.Hs.eg.db", "AnnotationDbi"))
################################################################################

library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)

set.seed(1234)

# 1. Set directories -----------------------------------------------------------

root_dir <- getwd()
data_dir <- file.path(root_dir, "data", "GSE144304")
analysis_dir <- file.path(root_dir, "analyses", "01-de-analysis")
results_dir <- file.path(analysis_dir, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# Minimum expression: at least 10 reads in at least 5 samples.
min_count <- 10
min_samples <- 5

# 2. Import raw counts and metadata --------------------------------------------

raw_counts <- read.csv(file.path(data_dir, "GSE144304_raw_counts.csv"),
                       row.names = 1, check.names = FALSE)
count_matrix <- as.matrix(raw_counts)

# Use the complete clinical metadata as the only metadata source.
complete_meta <- read.csv(file.path(data_dir, "GSE144304_complete_meta.csv"),
                          check.names = FALSE, fileEncoding = "UTF-8-BOM")

# Check that sample IDs are unique and match the count matrix.
stopifnot(!anyDuplicated(complete_meta$StudyID),
          !anyDuplicated(colnames(count_matrix)),
          setequal(colnames(count_matrix), complete_meta$StudyID))

# Reorder metadata to match the count matrix.
complete_meta <- complete_meta[match(colnames(count_matrix),
                                     complete_meta$StudyID), ]

# Prepare metadata for DESeq2.
metadata <- data.frame(
  sample_id = complete_meta$StudyID,
  age = complete_meta$Age,
  sex = factor(tolower(complete_meta$Sex)),
  condition = factor(tolower(complete_meta[["Frailty status"]]),
                     levels = c("young", "fit", "frail")),
  fried_score = complete_meta[["Fried frailty score"]]
)
rownames(metadata) <- metadata$sample_id

# Confirm sample alignment and valid input data.
stopifnot(identical(colnames(count_matrix), rownames(metadata)),
          !anyNA(metadata$condition), !anyNA(metadata$sex),
          !anyNA(metadata$age), !anyNA(count_matrix),
          all(is.finite(count_matrix)), all(count_matrix >= 0),
          all(count_matrix == round(count_matrix)))

print(table(metadata$condition, metadata$sex))
write.csv(metadata, file.path(results_dir, "metadata_used.csv"),
          row.names = FALSE)

# 3. Filter low-count genes ----------------------------------------------------

# Retain original versioned Ensembl IDs to avoid merging distinct features.
count_matrix <- count_matrix[
  rowSums(count_matrix >= min_count) >= min_samples, , drop = FALSE]

# Convert Ensembl IDs to human gene symbols for downstream fgsea.
# Remove the version suffix ONLY for annotation, not for DESeq2.
ensembl <- sub("\\..*$", "", rownames(count_matrix))

gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = unique(ensembl),
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "asNA")

annotation <- data.frame(
  ENSEMBL_ID = rownames(count_matrix),
  ENSEMBL = ensembl,
  Gene_Symbol = unname(gene_symbols[ensembl])
)
write.csv(annotation, file.path(results_dir, "gene_annotation.csv"),
          row.names = FALSE)

# 4. Run DESeq2 ---------------------------------------------------------------

# Sex-adjusted three-group model.
# Do not include age here: young and older participants have nonoverlapping ages.
dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = metadata,
                              design = ~ sex + condition)
dds <- DESeq(dds)

# Save the DESeq2 object and normalized counts.
saveRDS(dds, file.path(results_dir, "DESeq2_object.rds"))
normalized_counts <- counts(dds, normalized = TRUE)
write.csv(cbind(annotation, as.data.frame(normalized_counts)),
          file.path(results_dir, "normalized_counts.csv"), row.names = FALSE)

# Variance-stabilizing transformation for PCA and later manuscript figures.
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
saveRDS(vsd, file.path(results_dir, "VST_object.rds"))

# 5. Export differential expression results ------------------------------------

# Save ALL tested genes, including nonsignificant genes, for fgsea.
# Positive log2FoldChange and Wald stat = higher expression in the numerator.
save_de <- function(dds, variable, numerator, denominator, comparison) {
  res <- results(dds, contrast = c(variable, numerator, denominator),
                 alpha = 0.05)
  res <- as.data.frame(res)
  gene_info <- annotation[match(rownames(res), annotation$ENSEMBL_ID), ]
  res <- cbind(gene_info, res)
  res <- res[order(res$padj, na.last = TRUE), ]
  write.csv(res, file.path(results_dir, paste0(comparison, "_DE_results.csv")),
            row.names = FALSE)
}

save_de(dds, "condition", "frail", "fit",   "Frail_vs_Fit")
save_de(dds, "condition", "frail", "young", "Frail_vs_Young")
save_de(dds, "condition", "fit",   "young", "Fit_vs_Young")

# 6. Age-adjusted analysis of older adults only ---------------------------------

# Recommended frailty-specific comparison: adjust for age and sex within older
# adults, where the age ranges overlap.
older_meta <- droplevels(metadata[metadata$condition != "young", ])
# Center age for numerical stability; this does not change the group contrast.
older_meta$age_centered <- older_meta$age - mean(older_meta$age)
older_counts <- count_matrix[, rownames(older_meta), drop = FALSE]
older_counts <- older_counts[
  rowSums(older_counts >= min_count) >= min_samples, , drop = FALSE]

dds_older <- DESeqDataSetFromMatrix(countData = older_counts,
                                    colData = older_meta,
                                    design = ~ age_centered + sex + condition)
dds_older <- DESeq(dds_older)

save_de(dds_older, "condition", "frail", "fit", "Frail_vs_Fit_age_adjusted")
saveRDS(dds_older, file.path(results_dir, "DESeq2_older_object.rds"))

# 7. Frail versus all nonfrail participants (exploratory) -----------------------

# Preserved from the prior Prefrailty workflow; the reference combines young
# and fit older participants, so this contrast is NOT frailty-specific.
metadata$frailty <- factor(ifelse(metadata$condition == "frail",
                                 "frail", "nonfrail"),
                           levels = c("nonfrail", "frail"))

dds_all <- DESeqDataSetFromMatrix(countData = count_matrix,
                                  colData = metadata,
                                  design = ~ sex + frailty)
dds_all <- DESeq(dds_all)
save_de(dds_all, "frailty", "frail", "nonfrail", "Frail_vs_All_exploratory")

# Record R and package versions for reproducibility.
writeLines(capture.output(sessionInfo()),
           file.path(results_dir, "sessionInfo.txt"))
