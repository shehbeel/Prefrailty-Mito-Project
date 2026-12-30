################################################################################
# GSE144304: Gene Set Variation Analysis (GSVA)
# Prefrailty-Mito-Project
#
# Run from the project root after 01-de-analysis.R.
# Requires a current GSVA release (gsvaParam interface).
# If needed: BiocManager::install(c("GSVA", "DESeq2"))
################################################################################

library(DESeq2)
library(GSVA)
source("utils/read_SpaceBio.R", local = TRUE)

# 1. Directories ---------------------------------------------------------------

root_dir <- getwd()
de_dir <- file.path(root_dir, "analyses", "01-de-analysis", "results")
data_dir <- file.path(root_dir, "data", "GSE144304")
geneset_dir <- file.path(root_dir, "data", "genesets")
results_dir <- file.path(root_dir, "analyses", "03-gsva", "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

min_size <- 5
max_size <- 500

# 2. Load VST expression and assign gene symbols -------------------------------

vsd <- readRDS(file.path(de_dir, "VST_object.rds"))
expr <- SummarizedExperiment::assay(vsd)

annotation <- read.csv(file.path(de_dir, "gene_annotation.csv"))
annotation <- annotation[match(rownames(expr), annotation$ENSEMBL_ID), ]
stopifnot(identical(rownames(expr), annotation$ENSEMBL_ID))

# Retain mapped genes and resolve duplicate symbols using mean VST expression.
# Do not select genes using differential expression significance.
symbols <- annotation$Gene_Symbol
keep <- !is.na(symbols) & nzchar(symbols) & apply(expr, 1, sd) > 0
expr <- expr[keep, , drop = FALSE]
symbols <- symbols[keep]

index <- order(-rowMeans(expr), rownames(expr))
expr <- expr[index, , drop = FALSE]
rownames(expr) <- symbols[index]
expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
stopifnot(all(is.finite(expr)), !anyDuplicated(rownames(expr)))

# 3. Import SpaceBio only -----------------------------------------------------------
spacebio <- read_spacebio(file.path(geneset_dir, "24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt"))
gene_sets <- setNames(spacebio, paste0("SpaceBio::", names(spacebio)))

# 4. Named, data-informed candidates (all eligible SpaceBio pathways are scored).
focus <- spacebio_focus
stopifnot(all(unname(focus) %in% names(gene_sets)))

# Audit coverage and keep pathways containing 5-500 expressed genes.
matched_sets <- lapply(gene_sets, intersect, y = rownames(expr))
pathway_info <- data.frame(
  Pathway_ID = names(gene_sets),
  Collection = sub("::.*$", "", names(gene_sets)),
  Pathway = sub("^[^:]+::", "", names(gene_sets)),
  N_GMT = lengths(gene_sets),
  N_Matched = lengths(matched_sets),
  Focus_Label = names(focus)[match(names(gene_sets), unname(focus))]
)
eligible <- pathway_info$N_Matched >= min_size &
            pathway_info$N_Matched <= max_size
matched_sets <- matched_sets[eligible]

# 5. Run GSVA on the VST matrix (all 80 samples) --------------------------------

# Gaussian kernel is appropriate for continuous VST expression.
param <- gsvaParam(exprData = expr, geneSets = matched_sets,
                   kcdf = "Gaussian", minSize = min_size, maxSize = max_size)
gsva_result <- gsva(param, verbose = TRUE)

# Rows = pathways, columns = samples.
stopifnot(identical(colnames(gsva_result), colnames(expr)))
pathway_info$Scored <- pathway_info$Pathway_ID %in% rownames(gsva_result)
write.csv(pathway_info, file.path(results_dir, "GSVA_pathways.csv"),
          row.names = FALSE)
print(table(pathway_info$Collection, pathway_info$Scored))

# Export pathway-by-sample matrix and sample-by-pathway table.
saveRDS(gsva_result, file.path(results_dir, "GSVA_scores.rds"))
scores <- data.frame(StudyID = colnames(gsva_result),
                     t(gsva_result), check.names = FALSE)
write.csv(scores, file.path(results_dir, "GSVA_scores.csv"),
          row.names = FALSE)

# Long-format scores for later manuscript figures.
scores_long <- data.frame(
  StudyID = rep(colnames(gsva_result), each = nrow(gsva_result)),
  Pathway_ID = rep(rownames(gsva_result), times = ncol(gsva_result)),
  GSVA_score = as.vector(gsva_result)
)
write.csv(scores_long, file.path(results_dir, "GSVA_scores_long.csv"),
          row.names = FALSE)

# 6. Prepare clinical metadata ------------------------------------------------

# Use ONLY the complete clinical metadata file.
meta <- read.csv(file.path(data_dir, "GSE144304_complete_meta.csv"),
                 check.names = FALSE, fileEncoding = "UTF-8-BOM")
stopifnot(!anyDuplicated(meta$StudyID),
          setequal(meta$StudyID, scores$StudyID))
meta <- meta[match(scores$StudyID, meta$StudyID), ]

# Older metadata versions label elapsed walk time differently.
# The supplied CSV calls it 900m_Walktime; use that field or 400m_Walktime.
walk_col <- intersect(c("400m_Walktime", "900m_Walktime"), names(meta))
stopifnot(length(walk_col) == 1)
walk_time <- meta[[walk_col]]

clinical <- data.frame(
  StudyID = meta$StudyID,
  Age = meta$Age,
  Sex = tolower(meta$Sex),
  Condition = tolower(meta[["Frailty status"]]),
  FriedScore = meta[["Fried frailty score"]],
  BMI = meta$BMI,
  Weight = meta$Weight,
  Grip = meta$MeanGrip,
  SPPB = meta$SPPB,
  ChairTime = meta$Time5Stands,
  WalkTime = walk_time
)

# Retain the original analysis convention: 400-m walk, capped at 900 s.
# Verify the distance against study documentation before interpreting speed units.
# WalkSpeed is a coded speed (a floor of 400/900 for noncompleters).
# WalkCompleted = 0 denotes right censoring at 900 seconds.
clinical$WalkSpeed <- 400 / clinical$WalkTime
clinical$WalkCompleted <- ifelse(is.na(clinical$WalkTime), NA,
                                 as.integer(clinical$WalkTime < 900))
write.csv(clinical, file.path(results_dir, "GSVA_clinical_metadata.csv"),
          row.names = FALSE)

# Reproducibility
writeLines(capture.output(sessionInfo()),
           file.path(results_dir, "sessionInfo.txt"))
