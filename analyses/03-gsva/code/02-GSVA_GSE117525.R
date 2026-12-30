################################################################################
# GSE117525: Gene Set Variation Analysis (GSVA)
# Prefrailty-Mito-Project
#
# Run from the project root AFTER 01-limma_GSE117525.R.
# Requires a recent GSVA release with the gsvaParam interface.
# If needed: BiocManager::install("GSVA")
################################################################################

library(GSVA)
source("utils/read_SpaceBio.R", local = TRUE)

# 1. Directories and settings --------------------------------------------------

root_dir <- getwd()
de_dir <- file.path(root_dir, "analyses", "01-de-analysis", "results",
                    "GSE117525")
geneset_dir <- file.path(root_dir, "data", "genesets")

# FALSE: baseline-only GSVA for the main cross-sectional validation.
# TRUE: calculate GSVA jointly on pre/post samples for exercise analysis.
# The two analyses use separate directories because scores are cohort-relative.
include_followup <- FALSE
sample_set <- if (include_followup) "all_samples" else "baseline"

results_dir <- file.path(root_dir, "analyses", "03-gsva", "results",
                         "GSE117525", sample_set)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

min_size <- 5
max_size <- 500

# 2. Load log2 RMA expression and metadata ------------------------------------

expr <- readRDS(file.path(de_dir, "normalized_expression.rds"))
meta <- read.csv(file.path(de_dir, "metadata_used.csv"),
                 stringsAsFactors = FALSE)

if (!include_followup) {
  meta <- meta[meta$visit == "pre", ]
}

expr <- expr[, meta$StudyID, drop = FALSE]
expr <- expr[apply(expr, 1, sd) > 0, , drop = FALSE]
stopifnot(identical(colnames(expr), meta$StudyID),
          !anyDuplicated(rownames(expr)), all(is.finite(expr)))

# 3. Import SpaceBio only -----------------------------------------------------------
spacebio <- read_spacebio(file.path(geneset_dir, "24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt"))
gene_sets <- setNames(spacebio, paste0("SpaceBio::", names(spacebio)))
stopifnot(all(unname(spacebio_focus) %in% names(gene_sets)))

# Record coverage, including pathways that cannot be scored.
matched_sets <- lapply(gene_sets, intersect, y = rownames(expr))
pathway_info <- data.frame(
  Pathway_ID = names(gene_sets),
  Collection = sub("::.*$", "", names(gene_sets)),
  Pathway = sub("^[^:]+::", "", names(gene_sets)),
  N_GMT = lengths(gene_sets),
  N_Matched = lengths(matched_sets),
  Focus_Label = names(spacebio_focus)[match(names(gene_sets), unname(spacebio_focus))],
  Percent_Coverage = round(100 * lengths(matched_sets) /
                             lengths(gene_sets), 1)
)
eligible <- pathway_info$N_Matched >= min_size &
            pathway_info$N_Matched <= max_size

# 4. Calculate sample-level GSVA scores ---------------------------------------

# Gaussian kernel is appropriate for continuous log2 microarray expression.
param <- gsvaParam(exprData = expr, geneSets = matched_sets[eligible],
                   kcdf = "Gaussian", minSize = min_size, maxSize = max_size)

gsva_result <- gsva(param, verbose = TRUE)
stopifnot(identical(colnames(gsva_result), meta$StudyID))

# 5. Export data for subsequent statistical analysis and figures --------------

pathway_info$Scored <- pathway_info$Pathway_ID %in% rownames(gsva_result)
write.csv(pathway_info, file.path(results_dir, "GSVA_pathways.csv"),
          row.names = FALSE)
saveRDS(gsva_result, file.path(results_dir, "GSVA_scores.rds"))

# Wide format: one sample per row, one pathway per column.
scores <- data.frame(StudyID = colnames(gsva_result),
                     t(gsva_result), check.names = FALSE)
write.csv(scores, file.path(results_dir, "GSVA_scores.csv"),
          row.names = FALSE)

# Long format: one sample/pathway combination per row.
scores_long <- data.frame(
  StudyID = rep(colnames(gsva_result), each = nrow(gsva_result)),
  Pathway_ID = rep(rownames(gsva_result), times = ncol(gsva_result)),
  GSVA_score = as.vector(gsva_result)
)
write.csv(scores_long, file.path(results_dir, "GSVA_scores_long.csv"),
          row.names = FALSE)

write.csv(meta, file.path(results_dir, "GSVA_clinical_metadata.csv"),
          row.names = FALSE)
writeLines(capture.output(sessionInfo()),
           file.path(results_dir, "sessionInfo.txt"))

# GSVA scores are relative to the samples analyzed.
# Compare group effects within each dataset, not raw cross-study scores.
