################################################################################
# GSE144304: Preranked gene set enrichment analysis (fgsea)
# Prefrailty-Mito-Project
#
# Run 01-de-analysis.R first, then run this script from the project root.
# If needed: BiocManager::install("fgsea")
################################################################################

library(fgsea)
source("utils/read_SpaceBio.R", local = TRUE)

set.seed(42)

# 1. Set directories and options -----------------------------------------------

root_dir <- getwd()
de_dir <- file.path(root_dir, "analyses", "01-de-analysis", "results")
geneset_dir <- file.path(root_dir, "data", "genesets")
results_dir <- file.path(root_dir, "analyses", "02-fgsea", "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

min_size <- 5
max_size <- 500
fdr_cutoff <- 0.25

# 2. Load SpaceBio only -------------------------------------------------------------
# Standard GMT: pathway name, description, then gene symbols.
pathways <- read_spacebio(file.path(geneset_dir, "24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt"))
collection <- "SpaceBio"

# 3. Identify differential expression files ------------------------------------

de_files <- list.files(de_dir, pattern = "_DE_results[.]csv$",
                       full.names = TRUE)
stopifnot(length(de_files) > 0)

all_results <- list()

# 4. Perform fgsea for each contrast (SpaceBio only) -------------------

for (de_file in de_files) {

  comparison <- sub("_DE_results[.]csv$", "", basename(de_file))
  de <- read.csv(de_file)

  # Retain all genes with a valid symbol and Wald statistic.
  # Do NOT filter genes by p-value threshold or adjusted p-value threshold.
  de <- de[!is.na(de$Gene_Symbol) & nzchar(de$Gene_Symbol) &
             is.finite(de$stat) & is.finite(de$pvalue), ]

  # Resolve repeated gene symbols using the highest mean expression.
  # Do not select the largest absolute Wald statistic (can bias enrichment).
  de <- de[order(-de$baseMean, de$ENSEMBL_ID), ]
  de <- de[!duplicated(de$Gene_Symbol), ]

  # Rank genes by the signed DESeq2 Wald statistic.
  ranks <- de$stat
  names(ranks) <- de$Gene_Symbol
  ranks <- sort(ranks, decreasing = TRUE)
  stopifnot(length(ranks) > 0)

  
  message("Running ", comparison, " | ", collection)

  # The BH-adjusted p-values are calculated separately for each
  # comparison (SpaceBio only).
  set.seed(42)
  fg <- fgseaMultilevel(pathways = pathways,
                        stats = ranks,
                        minSize = min_size,
                        maxSize = max_size,
                        eps = 0,
                        scoreType = "std",
                        nproc = 1)

  if (nrow(fg) == 0) {
    warning("No eligible pathways: ", comparison, " | ", collection)
    next
  }

  fg <- as.data.frame(fg)

  # Convert leading-edge gene lists to semicolon-separated strings for CSV.
  fg$leadingEdge <- vapply(fg$leadingEdge, paste, character(1),
                           collapse = ";")

  fg$Comparison <- comparison
  fg$Gene_Set <- collection
  fg <- fg[order(fg$padj, na.last = TRUE), ]

  # Save all pathways, including nonsignificant pathways.
  filename <- paste0(comparison, "_", collection, "_fgsea.csv")
  write.csv(fg, file.path(results_dir, filename), row.names = FALSE)

  all_results[[paste(comparison, collection, sep = "_")]] <- fg
}

# 5. Merge all fgsea results ---------------------------------------------------

stopifnot(length(all_results) > 0)
merged_results <- do.call(rbind, all_results)

write.csv(merged_results,
          file.path(results_dir, "ALL_fgsea_merged_results.csv"),
          row.names = FALSE)

# Exploratory GSEA threshold, consistent with prior projects.
significant <- merged_results[!is.na(merged_results$padj) &
                                merged_results$padj < fdr_cutoff, ]
write.csv(significant, file.path(results_dir, "ALL_fgsea_FDR025.csv"),
          row.names = FALSE)

# Positive NES: enriched in the first group of the comparison.
# Negative NES: enriched in the second group of the comparison.
writeLines(capture.output(sessionInfo()),
           file.path(results_dir, "sessionInfo.txt"))
