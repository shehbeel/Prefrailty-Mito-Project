################################################################################
# GSE117525: Pathway enrichment analysis (fgsea)
# Prefrailty-Mito-Project
#
# Run from the project root AFTER 01-limma_GSE117525.R.
# If needed: BiocManager::install("fgsea")
################################################################################

library(fgsea)
source("utils/read_SpaceBio.R", local = TRUE)
set.seed(1234)

# 1. Directories and parameters ------------------------------------------------

root_dir <- getwd()
de_dir <- file.path(root_dir, "analyses", "01-de-analysis", "results",
                    "GSE117525")
geneset_dir <- file.path(root_dir, "data", "genesets")
results_dir <- file.path(root_dir, "analyses", "02-fgsea", "results",
                         "GSE117525")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

min_size <- 5
max_size <- 500

# 2. Load SpaceBio only -------------------------------------------------------------
# Standard GMT: pathway name, description, then gene symbols.
pathways <- read_spacebio(file.path(geneset_dir, "24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt"))
collection <- "SpaceBio"

# 3. Define comparisons --------------------------------------------------------

comparisons <- c("Fit_vs_Young", "Frail_vs_Young", "Frail_vs_Fit",
                 "Frail_vs_Fit_age_adjusted", "Frail_vs_All_exploratory",
                 "Fit_Post_vs_Pre", "Frail_Post_vs_Pre")

# 4. Run fgsea for each comparison (SpaceBio only) ---------------------

all_results <- list()
all_coverage <- list()

for (comparison in comparisons) {

  de <- read.csv(file.path(de_dir, paste0(comparison, "_DE_results.csv")))

  # Rank ALL tested genes using the signed limma moderated t-statistic.
  # Do not filter by statistical significance or log2 fold change.
  de <- de[!is.na(de$Gene_Symbol) & nzchar(de$Gene_Symbol) &
             is.finite(de$stat), ]
  stopifnot(!anyDuplicated(de$Gene_Symbol))
  ranks <- sort(setNames(de$stat, de$Gene_Symbol), decreasing = TRUE)

  
  # Audit the number of genes measured by the microarray for each pathway.
  overlap <- lengths(lapply(pathways, intersect, y = names(ranks)))
  coverage <- data.frame(
    Comparison = comparison, Gene_Set = collection,
    pathway = names(pathways), N_GMT = lengths(pathways),
    N_Matched = overlap, Percent_Coverage = round(100 * overlap /
                                                lengths(pathways), 1),
    Eligible = overlap >= min_size & overlap <= max_size
  )
  all_coverage[[length(all_coverage) + 1]] <- coverage
  if (!any(coverage$Eligible)) next

  # fgseaMultilevel uses the actual measured gene universe.
  res <- fgseaMultilevel(pathways = pathways, stats = ranks,
                          minSize = min_size, maxSize = max_size,
                          eps = 0, nproc = 1)
  res <- as.data.frame(res)
  res$leadingEdge <- vapply(res$leadingEdge, paste,
                            character(1), collapse = ";")
  res$Comparison <- comparison
  res$Gene_Set <- collection

  # Export all pathways, not just significant ones.
  res <- res[order(res$padj, na.last = TRUE), ]
  write.csv(res, file.path(results_dir,
                           paste0(comparison, "_", collection, "_fgsea.csv")),
            row.names = FALSE)
  all_results[[length(all_results) + 1]] <- res
}

# 5. Combine results for future manuscript figures -----------------------------

# padj is calculated within each comparison across eligible SpaceBio pathways.
merged <- do.call(rbind, all_results)
coverage <- do.call(rbind, all_coverage)

write.csv(merged, file.path(results_dir, "ALL_fgsea_merged_results.csv"),
          row.names = FALSE)
write.csv(coverage, file.path(results_dir, "pathway_gene_coverage.csv"),
          row.names = FALSE)

# Positive NES = enrichment in the numerator; negative NES = depletion.
# FDR 0.05: stringent; FDR 0.25: exploratory GSEA threshold.
writeLines(capture.output(sessionInfo()),
           file.path(results_dir, "sessionInfo.txt"))
