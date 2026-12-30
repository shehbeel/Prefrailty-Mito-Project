################################################################################
# GSE144304: GSVA pathway scores and (pre-)frailty
# Multivariable logistic regression
#
# Run 01-GSVA.R first, then run this script from the project root.
# No extra R packages are required.
################################################################################

# 1. Directories and options ----------------------------------------------------

root_dir <- getwd()
gsva_dir <- file.path(root_dir, "analyses", "03-gsva", "results")
results_dir <- file.path(root_dir, "analyses", "04-logistic-regression", "results")

# FALSE = test every scored pathway; TRUE = test the named SpaceBio focus pathways only.
focused_only <- FALSE
if (focused_only) results_dir <- file.path(results_dir, "focused_only")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Import GSVA scores and clinical metadata ----------------------------------

scores <- read.csv(file.path(gsva_dir, "GSVA_scores.csv"),
                   row.names = "StudyID", check.names = FALSE)
meta <- read.csv(file.path(gsva_dir, "GSVA_clinical_metadata.csv"))
info <- read.csv(file.path(gsva_dir, "GSVA_pathways.csv"))

# Fail fast if an older mixed-collection result is accidentally supplied.
stopifnot(all(info$Collection == "SpaceBio"),
          all(startsWith(colnames(scores), "SpaceBio::")))

stopifnot(!anyDuplicated(meta$StudyID), setequal(meta$StudyID, rownames(scores)))
meta <- meta[meta$Condition %in% c("fit", "frail"), ]
meta$Sex <- factor(meta$Sex)
meta$Age_c <- meta$Age - mean(meta$Age)
meta$BMI_c <- meta$BMI - mean(meta$BMI)

# Case = 1 for the dataset's (pre-)frail group; case = 0 for fit older adults.
# This includes 22 prefrail and 2 frail participants in the complete metadata.
meta$Case <- as.integer(meta$Condition == "frail")
print(table(meta$Condition, meta$Sex))

# Standardize each pathway among all older adults (OR per 1 SD higher score).
scores <- as.matrix(scores[meta$StudyID, , drop = FALSE])
stopifnot(identical(rownames(scores), meta$StudyID), all(is.finite(scores)))
scores <- scores[, apply(scores, 2, sd) > 0, drop = FALSE]
scores_z <- scale(scores)

pathways <- colnames(scores_z)
if (focused_only) {
  pathways <- intersect(pathways, info$Pathway_ID[!is.na(info$Focus_Label)])
}
stopifnot(length(pathways) > 0)

# 3. Define primary and sensitivity models ------------------------------------

# Primary: age and sex.
# Sensitivity 1: additional adjustment for BMI.
# Sensitivity 2: exclude established frailty (Fried score >= 3).
models <- list(
  Age_Sex = Case ~ Score + Age_c + Sex,
  Age_Sex_BMI = Case ~ Score + Age_c + Sex + BMI_c,
  Strict_Prefrail = Case ~ Score + Age_c + Sex
)

# 4. Fit one pathway at a time -------------------------------------------------

# Keeping one pathway per model avoids fitting many correlated scores together.
run_logistic <- function(d, formula) {
  d <- d[complete.cases(d[, all.vars(formula)]), ]
  output <- data.frame(N = nrow(d), Cases = sum(d$Case),
                       Beta = NA_real_, OR = NA_real_,
                       CI_low = NA_real_, CI_high = NA_real_,
                       P = NA_real_, Status = "not fitted")

  fit <- tryCatch(glm(formula, data = d, family = binomial()),
                  error = function(e) NULL)
  if (is.null(fit)) return(output)

  # Flag nonconvergence or extreme fitted probabilities (possible separation).
  if (!fit$converged || fit$boundary ||
      any(fitted(fit) < 1e-8 | fitted(fit) > 1 - 1e-8)) {
    output$Status <- "possible separation/nonconvergence"
    return(output)
  }

  co <- coef(summary(fit))
  if (!"Score" %in% rownames(co)) return(output)
  beta <- co["Score", "Estimate"]
  se <- co["Score", "Std. Error"]
  if (!is.finite(beta) || !is.finite(se) || se <= 0) return(output)

  output$Beta <- beta
  output$OR <- exp(beta)
  output$CI_low <- exp(beta - 1.96 * se)
  output$CI_high <- exp(beta + 1.96 * se)
  output$P <- co["Score", "Pr(>|z|)"]
  output$Status <- "OK"
  output
}

all_results <- list()

for (pathway in pathways) {
  d <- meta
  d$Score <- scores_z[, pathway]

  for (model_name in names(models)) {
    model_data <- d

    # Strict prefrailty sensitivity: retain the 30 fit and 22 prefrail adults.
    if (model_name == "Strict_Prefrail") {
      model_data <- d[d$FriedScore <= 2, ]
    }

    result <- run_logistic(model_data, models[[model_name]])
    result$Pathway_ID <- pathway
    result$Model <- model_name
    all_results[[length(all_results) + 1]] <- result
  }
}

results <- do.call(rbind, all_results)

# BH correction across all pathways tested within each adjustment model.
results$FDR <- ave(results$P, results$Model, FUN = function(p) {
  p.adjust(p, method = "BH")
})

results <- merge(results, info, by = "Pathway_ID", sort = FALSE)
results <- results[order(results$Model, results$FDR, results$P,
                         na.last = TRUE), ]
write.csv(results, file.path(results_dir, "ALL_logistic_results.csv"),
          row.names = FALSE)
write.csv(results[!is.na(results$Focus_Label), ],
          file.path(results_dir, "Focus_logistic_results.csv"),
          row.names = FALSE)
write.csv(results[!is.na(results$FDR) & results$FDR < 0.05, ],
          file.path(results_dir, "Significant_logistic_FDR05.csv"),
          row.names = FALSE)

# 5. Exploratory two-pathway model ---------------------------------------------

# Test TCA cycle and mitochondrial ribosome in the same exploratory model.
# These are distinct biological processes (energy metabolism and translation).
# This is a new biologically motivated pair, not a validated predictive model.
tca <- "SpaceBio::Metabolism: TCA Cycle"
mt_ribosome <- "SpaceBio::OXPHOS: MT-Ribosome"

if (all(c(tca, mt_ribosome) %in% colnames(scores_z))) {
  joint_data <- meta
  joint_data$TCA_score <- scores_z[, tca]
  joint_data$Mito_Ribosome_score <- scores_z[, mt_ribosome]
  joint_data <- joint_data[complete.cases(joint_data[, c(
    "Case", "Age_c", "Sex", "TCA_score", "Mito_Ribosome_score")]), ]

  baseline <- glm(Case ~ Age_c + Sex, data = joint_data,
                  family = binomial())
  joint <- glm(Case ~ Age_c + Sex + TCA_score + Mito_Ribosome_score,
               data = joint_data, family = binomial())

  if (joint$converged && !joint$boundary &&
      all(fitted(joint) > 1e-8 & fitted(joint) < 1 - 1e-8)) {
    co <- coef(summary(joint))
    joint_results <- data.frame(
      Term = rownames(co), Beta = co[, "Estimate"],
      OR = exp(co[, "Estimate"]),
      CI_low = exp(co[, "Estimate"] - 1.96 * co[, "Std. Error"]),
      CI_high = exp(co[, "Estimate"] + 1.96 * co[, "Std. Error"]),
      P = co[, "Pr(>|z|)"],
      N = nrow(joint_data), Cases = sum(joint_data$Case)
    )
    write.csv(joint_results, file.path(results_dir, "TCA_Mito_Ribosome_joint_model.csv"),
              row.names = FALSE)

    # Likelihood-ratio test for improvement in apparent fit, NOT validation.
    comparison <- as.data.frame(anova(baseline, joint, test = "Chisq"))
    write.csv(comparison, file.path(results_dir, "Joint_vs_baseline_LRT.csv"))
  } else {
    warning("Joint model showed possible separation/nonconvergence.")
  }
} else {
  warning("TCA cycle or mitochondrial ribosome was not scored; joint model skipped.")
}

# 6. Save older-adult standardized pathway scores for downstream figures -------

write.csv(data.frame(StudyID = rownames(scores_z), scores_z,
                     check.names = FALSE),
          file.path(results_dir, "Older_GSVA_scores_z.csv"),
          row.names = FALSE)

writeLines(capture.output(sessionInfo()),
           file.path(results_dir, "sessionInfo.txt"))

# These are cross-sectional associations. An internally or externally validated
# predictive model requires a separate, leakage-controlled validation workflow.
