################################################################################
# GSE117525: Differential expression analysis (limma)
# Prefrailty-Mito-Project
#
# Run from the project root. Requires an internet connection for GEO metadata.
# Install packages once if needed:
# install.packages("BiocManager")
# BiocManager::install(c("GEOquery", "limma", "oligo",
#   "pd.hugene.1.1.st.v1", "hugene11sttranscriptcluster.db",
#   "org.Hs.eg.db", "AnnotationDbi"))
################################################################################

library(GEOquery)
library(limma)
library(AnnotationDbi)
library(org.Hs.eg.db)

# 1. Directories and settings --------------------------------------------------

root_dir <- getwd()
data_dir <- file.path(root_dir, "data")
geo_dir <- file.path(data_dir, "GSE117525")
results_dir <- file.path(root_dir, "analyses", "01-de-analysis",
                         "results", "GSE117525")
dir.create(geo_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# TRUE: reprocess your raw CEL files with the standard Affymetrix annotation.
# FALSE: use the authors' published Brainarray v18 RMA-normalized data.
# These use different probe definitions. Do not mix their expression matrices.
use_raw_cels <- TRUE

# Optional: adjust for the array-series prefix from the GEO sample title
# ONLY after confirming it represents a real batch and is not confounded.
adjust_for_batch <- FALSE

# 2. Download GEO metadata -----------------------------------------------------

# The series matrix includes the sample metadata and published RMA expression.
gse <- getGEO("GSE117525", GSEMatrix = TRUE, AnnotGPL = FALSE,
              destdir = geo_dir)[[1]]
geo_meta <- Biobase::pData(gse)
write.csv(geo_meta, file.path(results_dir, "GEO_metadata.csv"))

# Match metadata column names without worrying about capitalization.
names(geo_meta) <- tolower(names(geo_meta))
required <- c("group:ch1", "sex:ch1", "age (yrs):ch1", "subjectid:ch1",
              "title", "supplement:ch1")
stopifnot(all(required %in% names(geo_meta)))

group <- tolower(trimws(geo_meta[["group:ch1"]]))
print(table(group))

# Use the exact GEO group labels (confirmed from the sample records).
group_labels <- c(
  "young (baseline)" = "young",
  "healthy older (baseline)" = "fit",
  "frail (baseline)" = "frail",
  "healthy older (after training)" = "fit",
  "frail (after training)" = "frail"
)
condition <- unname(group_labels[group])
visit <- ifelse(grepl("baseline", group), "pre", "post")

# Keep additional clinical measurements when present in GEO.
numeric_meta <- function(column) {
  if (!column %in% names(geo_meta)) return(rep(NA_real_, nrow(geo_meta)))
  as.numeric(geo_meta[[column]])
}

metadata <- data.frame(
  StudyID = rownames(geo_meta),
  subject_id = as.character(geo_meta[["subjectid:ch1"]]),
  age = numeric_meta("age (yrs):ch1"),
  height_m = numeric_meta("height (m):ch1"),
  weight_kg = numeric_meta("weight (kg):ch1"),
  BMI = numeric_meta("bmi (kg/m2):ch1"),
  sex = factor(tolower(trimws(geo_meta[["sex:ch1"]]))),
  condition = factor(condition, levels = c("young", "fit", "frail")),
  visit = factor(visit, levels = c("pre", "post")),
  supplement = geo_meta[["supplement:ch1"]],
  title = geo_meta$title,
  original_group = geo_meta[["group:ch1"]],
  array_series = factor(sub("_.*$", "", geo_meta$title)),
  stringsAsFactors = FALSE
)
rownames(metadata) <- metadata$StudyID

# Check the reported numbers before proceeding.
stopifnot(!anyNA(metadata$condition), !anyNA(metadata$visit),
          !anyDuplicated(metadata$StudyID))
print(table(metadata$condition, metadata$visit))
stopifnot(all(table(metadata$condition, metadata$visit) ==
                matrix(c(53, 73, 61, 0, 41, 31), nrow = 3)))
print(table(metadata$array_series, metadata$condition))
write.csv(metadata, file.path(results_dir, "metadata_used.csv"),
          row.names = FALSE)

# 3. Normalize expression and map gene symbols ---------------------------------

if (use_raw_cels) {
  library(oligo)
  library(pd.hugene.1.1.st.v1)
  library(hugene11sttranscriptcluster.db)

  # Extract the raw archive in its own data subfolder.
  tar_file <- file.path(data_dir, "GSE117525_RAW.tar")
  cel_dir <- file.path(geo_dir, "CEL")
  dir.create(cel_dir, showWarnings = FALSE)
  if (!length(list.files(cel_dir, pattern = "\\.CEL(\\.gz)?$",
                         recursive = TRUE, ignore.case = TRUE))) {
    stopifnot(file.exists(tar_file))
    untar(tar_file, exdir = cel_dir)
  }

  cel_files <- list.files(cel_dir, pattern = "\\.CEL(\\.gz)?$",
                          recursive = TRUE, full.names = TRUE,
                          ignore.case = TRUE)

  # Match filenames using their GEO accession (GSM), never by file order.
  gsm <- sub("^(GSM[0-9]+).*", "\\1", basename(cel_files))
  stopifnot(!anyDuplicated(gsm), setequal(gsm, metadata$StudyID))
  cel_files <- cel_files[match(metadata$StudyID, gsm)]

  # RMA performs background correction, quantile normalization and log2
  # transcript-cluster summarization. This can require substantial RAM.
  raw <- read.celfiles(filenames = cel_files,
                       pkgname = "pd.hugene.1.1.st.v1",
                       sampleNames = metadata$StudyID)
  rma_data <- oligo::rma(raw, target = "core")
  expr <- Biobase::exprs(rma_data)
  stopifnot(identical(colnames(expr), metadata$StudyID))

  # Standard Affymetrix transcript cluster -> official gene symbol.
  symbols <- mapIds(hugene11sttranscriptcluster.db,
                    keys = rownames(expr), keytype = "PROBEID",
                    column = "SYMBOL", multiVals = "asNA")

  rm(raw, rma_data)
  gc()
  normalization <- "Raw CEL; oligo RMA, core; Affymetrix annotation"
} else {
  # Published data are ALREADY RMA-normalized and on the log2 scale.
  # Do not log-transform or quantile-normalize them again.
  expr <- Biobase::exprs(gse)
  stopifnot(all(grepl("^[0-9]+_at$", rownames(expr))))
  entrez_ids <- sub("_at$", "", rownames(expr))

  symbols <- mapIds(org.Hs.eg.db,
                    keys = entrez_ids, keytype = "ENTREZID",
                    column = "SYMBOL", multiVals = "asNA")
  normalization <- "GEO published log2 RMA; Brainarray v18 Entrez annotation"
}

# Save annotation, including unmapped and ambiguous features.
annotation <- data.frame(Feature_ID = rownames(expr),
                         Gene_Symbol = unname(symbols))
write.csv(annotation, file.path(results_dir, "gene_annotation.csv"),
          row.names = FALSE)

# Exclude unmapped genes; average features that map to the same symbol.
# This is done BEFORE DE, without using p-values or disease labels.
keep <- !is.na(symbols) & nzchar(symbols) &
        apply(expr, 1, function(x) all(is.finite(x)))
expr <- avereps(expr[keep, , drop = FALSE], ID = symbols[keep])
expr <- expr[apply(expr, 1, sd) > 0, , drop = FALSE]

# Match expression columns to the metadata.
expr <- expr[, metadata$StudyID, drop = FALSE]
stopifnot(identical(colnames(expr), rownames(metadata)),
          !anyDuplicated(rownames(expr)), all(is.finite(expr)))

write.csv(data.frame(Gene_Symbol = rownames(expr), expr,
                     check.names = FALSE),
          file.path(results_dir, "normalized_expression.csv"),
          row.names = FALSE)
saveRDS(expr, file.path(results_dir, "normalized_expression.rds"))
writeLines(normalization, file.path(results_dir, "normalization_method.txt"))

# Check mitochondrial-genome coverage for pathway interpretation.
mt_genes <- c("MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L",
              "MT-ND5", "MT-ND6", "MT-CO1", "MT-CO2", "MT-CO3",
              "MT-CYB", "MT-ATP6", "MT-ATP8")
write.csv(data.frame(Gene_Symbol = mt_genes,
                     Present = mt_genes %in% rownames(expr)),
          file.path(results_dir, "mtDNA_gene_coverage.csv"), row.names = FALSE)

# Export PCA coordinates for QC and future plotting (no plots here).
pca <- prcomp(t(expr), center = TRUE, scale. = FALSE)
write.csv(data.frame(StudyID = rownames(pca$x), pca$x[, 1:5]),
          file.path(results_dir, "PCA_scores.csv"), row.names = FALSE)

# 4. Helper to fit limma and save all tested genes ------------------------------

save_de <- function(expression, design, contrasts) {
  stopifnot(ncol(expression) == nrow(design))
  if (qr(design)$rank < ncol(design)) {
    stop("Design is not full rank. Check for confounding or empty groups.")
  }
  fit <- lmFit(expression, design)
  fit <- contrasts.fit(fit, contrasts)
  fit <- eBayes(fit, trend = TRUE)

  for (comparison in colnames(contrasts)) {
    res <- topTable(fit, coef = comparison, number = Inf, sort.by = "P")

    # Match the column names from the GSE144304 DESeq2 results.
    output <- data.frame(
      Gene_Symbol = rownames(res),
      AveExpr = res$AveExpr,
      log2FoldChange = res$logFC,
      stat = res$t,                 # Moderated t-statistic for fgsea
      pvalue = res$P.Value,
      padj = res$adj.P.Val
    )

    write.csv(output,
              file.path(results_dir, paste0(comparison, "_DE_results.csv")),
              row.names = FALSE)
  }
}

# 5. Baseline aging and frailty comparisons -----------------------------------

# Baseline samples only: do NOT mix pre- and post-training samples.
# Remove samples missing sex for the sex-adjusted models.
# Select baseline samples with valid sex metadata
base_meta <- droplevels(
  metadata[metadata$visit == "pre" &
             !is.na(metadata$sex) &
             nzchar(as.character(metadata$sex)), ]
)
base_expr <- expr[, base_meta$StudyID, drop = FALSE]
stopifnot(!anyNA(base_meta$subject_id),
          all(nzchar(base_meta$subject_id)),
          !anyDuplicated(base_meta$subject_id))
print(table(base_meta$condition, base_meta$sex))

# Adjust for sex, not chronological age across young and older participants.
design <- model.matrix(~ 0 + condition + sex, data = base_meta)
if (adjust_for_batch) {
  design <- model.matrix(~ 0 + condition + sex + array_series, data = base_meta)
}
colnames(design) <- make.names(colnames(design))

contrasts <- makeContrasts(
  Fit_vs_Young = conditionfit - conditionyoung,
  Frail_vs_Young = conditionfrail - conditionyoung,
  Frail_vs_Fit = conditionfrail - conditionfit,
  levels = design
)
save_de(base_expr, design, contrasts)

# 6. Age-adjusted frailty comparison among older adults -----------------------

older_meta <- droplevels(base_meta[base_meta$condition != "young" &
                                   is.finite(base_meta$age), ])
older_meta$age_centered <- older_meta$age - mean(older_meta$age)
older_expr <- expr[, older_meta$StudyID, drop = FALSE]

design_older <- model.matrix(~ 0 + condition + sex + age_centered,
                              data = older_meta)
if (adjust_for_batch) {
  design_older <- model.matrix(~ 0 + condition + sex + age_centered +
                                 array_series, data = older_meta)
}
colnames(design_older) <- make.names(colnames(design_older))

contrast_older <- makeContrasts(
  Frail_vs_Fit_age_adjusted = conditionfrail - conditionfit,
  levels = design_older
)
save_de(older_expr, design_older, contrast_older)

# 7. Frail vs all non-frail (exploratory) -------------------------------------

# The reference combines younger and fit older adults; NOT frailty-specific.
base_meta$frailty <- factor(ifelse(base_meta$condition == "frail",
                                   "frail", "nonfrail"))
design_all <- model.matrix(~ 0 + frailty + sex, data = base_meta)
if (adjust_for_batch) {
  design_all <- model.matrix(~ 0 + frailty + sex + array_series, data = base_meta)
}
colnames(design_all) <- make.names(colnames(design_all))
contrast_all <- makeContrasts(
  Frail_vs_All_exploratory = frailtyfrail - frailtynonfrail,
  levels = design_all
)
save_de(base_expr, design_all, contrast_all)

# 8. Paired exercise-training comparisons -------------------------------------

# Match each person's post-training biopsy to their own baseline biopsy.
# Fixed subject effects account for sex, baseline age and other stable traits.
# The effect is the change during the intervention, not exercise alone:
# protein supplementation and other time-varying influences may contribute.

for (group in c("fit", "frail")) {
  paired_meta <- droplevels(metadata[metadata$condition == group &
                                     !is.na(metadata$subject_id) &
                                     nzchar(metadata$subject_id), ])
  pair_counts <- table(paired_meta$subject_id, paired_meta$visit)
  paired_ids <- rownames(pair_counts)[pair_counts[, "pre"] == 1 &
                                      pair_counts[, "post"] == 1]
  paired_meta <- droplevels(paired_meta[paired_meta$subject_id %in%
                                        paired_ids, ])
  paired_meta$person <- factor(paired_meta$subject_id)
  paired_expr <- expr[, paired_meta$StudyID, drop = FALSE]
  message(group, ": ", length(paired_ids), " complete pairs")
  stopifnot(length(paired_ids) >= 2)

  design_pair <- model.matrix(~ person + visit, data = paired_meta)
  if (adjust_for_batch) {
    design_pair <- model.matrix(~ person + visit + array_series,
                                data = paired_meta)
  }
  colnames(design_pair) <- make.names(colnames(design_pair))
  contrast_pair <- makeContrasts(Post_vs_Pre = visitpost,
                                  levels = design_pair)
  colnames(contrast_pair) <- if (group == "fit") {
    "Fit_Post_vs_Pre"
  } else {
    "Frail_Post_vs_Pre"
  }
  save_de(paired_expr, design_pair, contrast_pair)
  write.csv(paired_meta, file.path(results_dir,
                                  paste0(group, "_paired_metadata.csv")),
            row.names = FALSE)
}

# Positive log2FoldChange/stat = higher expression in the numerator.
writeLines(capture.output(sessionInfo()),
           file.path(results_dir, "sessionInfo.txt"))
