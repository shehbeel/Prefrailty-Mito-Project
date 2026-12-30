################################################################################
# GSE144304: GSVA pathway scores and clinical performance
# Prefrailty-Mito-Project
#
# Run 01-GSVA.R first, then run this script from the project root.
# Uses recommended R packages survival and MASS.
################################################################################

library(survival)
library(MASS)

# 1. Directories and options ----------------------------------------------------

root_dir <- getwd()
gsva_dir <- file.path(root_dir, "analyses", "03-gsva", "results")
results_dir <- file.path(root_dir, "analyses", "05-clinical-associations", "results")

# FALSE = test all scored pathways; TRUE = only the named SpaceBio focus pathways.
focused_only <- FALSE
if (focused_only) results_dir <- file.path(results_dir, "focused_only")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Read GSVA scores and clinical data ----------------------------------------

scores <- read.csv(file.path(gsva_dir, "GSVA_scores.csv"),
                   row.names = "StudyID", check.names = FALSE)
meta <- read.csv(file.path(gsva_dir, "GSVA_clinical_metadata.csv"))
info <- read.csv(file.path(gsva_dir, "GSVA_pathways.csv"))

# Fail fast if an older mixed-collection result is accidentally supplied.
stopifnot(all(info$Collection == "SpaceBio"),
          all(startsWith(colnames(scores), "SpaceBio::")))

stopifnot(!anyDuplicated(meta$StudyID), setequal(meta$StudyID, rownames(scores)))

# Physical function is available only in the older cohort.
meta <- meta[meta$Condition %in% c("fit", "frail"), ]
meta$Sex <- factor(meta$Sex)
meta$Condition <- factor(meta$Condition, levels = c("fit", "frail"))
meta$Age_c <- meta$Age - mean(meta$Age)
meta$BMI_c <- meta$BMI - mean(meta$BMI)

# SPPB has sparse individual scores; use three ordered categories for polr.
# Retain the original 0-12 score for the rank correlation analysis.
stopifnot(all(is.na(meta$SPPB) | meta$SPPB %in% 0:12),
          all(is.na(meta$WalkTime) | meta$WalkTime > 0 & meta$WalkTime <= 900),
          all(is.na(meta$ChairTime) | meta$ChairTime > 0))
meta$SPPB_category <- cut(meta$SPPB, breaks = c(-Inf, 6, 9, 12),
                         labels = c("0-6", "7-9", "10-12"),
                         ordered_result = TRUE)

# Standardize each pathway among older adults (effects per 1 SD higher score).
scores <- as.matrix(scores[meta$StudyID, , drop = FALSE])
stopifnot(identical(rownames(scores), meta$StudyID), all(is.finite(scores)))
scores <- scores[, apply(scores, 2, sd) > 0, drop = FALSE]
scores_z <- scale(scores)
pathways <- colnames(scores_z)
if (focused_only) {
  pathways <- intersect(pathways, info$Pathway_ID[!is.na(info$Focus_Label)])
}
stopifnot(length(pathways) > 0)

# Age and sex adjustment is primary; BMI adjustment is a sensitivity analysis.
adjustments <- list(
  Age_Sex = c("Age_c", "Sex"),
  Age_Sex_BMI = c("Age_c", "Sex", "BMI_c")
)

# 3. Adjusted partial Spearman correlations ------------------------------------

# Rank both the pathway and clinical outcome, then remove covariate effects
# from both ranks. Correlate the residuals. P-values use a t approximation.
# WalkSpeed includes tied values for the two participants capped at 900 s.
partial_spearman <- function(d, outcome, covariates) {
  d <- d[complete.cases(d[, c("Score", outcome, covariates)]), ]
  d$Score_rank <- rank(d$Score)
  d$Outcome_rank <- rank(d[[outcome]])
  d$Age_c <- rank(d$Age_c)
  d$BMI_c <- rank(d$BMI_c)

  X <- model.matrix(reformulate(covariates), data = d)
  rx <- lm.fit(X, d$Score_rank)$residuals
  ry <- lm.fit(X, d$Outcome_rank)$residuals
  r <- if (sd(rx) > 0 && sd(ry) > 0) cor(rx, ry) else NA_real_
  df <- nrow(d) - qr(X)$rank - 1
  p <- if (is.finite(r) && df > 0) {
    2 * pt(-abs(r * sqrt(df / max(1 - r^2, .Machine$double.eps))), df)
  } else NA_real_

  data.frame(N = nrow(d), Partial_r = r, P = p)
}

clinical_outcomes <- c("Grip", "WalkSpeed", "SPPB", "ChairTime")
cor_results <- list()

# An additional group-adjusted correlation is a sensitivity analysis only.
# Frailty status overlaps with physical function; do not interpret it as causal.
cor_adjustments <- c(adjustments,
                     list(Age_Sex_Group = c("Age_c", "Sex", "Condition")))

for (pathway in pathways) {
  d <- meta
  d$Score <- scores_z[, pathway]

  for (outcome in clinical_outcomes) {
    for (model_name in names(cor_adjustments)) {
      result <- partial_spearman(d, outcome, cor_adjustments[[model_name]])
      result$Pathway_ID <- pathway
      result$Outcome <- outcome
      result$Model <- model_name
      cor_results[[length(cor_results) + 1]] <- result
    }
  }
}

cor_results <- do.call(rbind, cor_results)

# Correct across all pathway x clinical-outcome tests within each model.
cor_results$FDR <- ave(cor_results$P, cor_results$Model, FUN = function(p) {
  p.adjust(p, method = "BH")
})

cor_results <- merge(cor_results, info, by = "Pathway_ID", sort = FALSE)
cor_results <- cor_results[order(cor_results$Model, cor_results$FDR,
                                 cor_results$P, na.last = TRUE), ]
write.csv(cor_results, file.path(results_dir, "ALL_partial_Spearman_results.csv"),
          row.names = FALSE)
write.csv(cor_results[!is.na(cor_results$Focus_Label), ],
          file.path(results_dir, "Focus_partial_Spearman_results.csv"),
          row.names = FALSE)

# 4. Multivariable clinical regression models ---------------------------------

# Grip: linear regression (difference in kg).
# Chair time: log-linear regression (time ratio).
# Walking time: lognormal accelerated failure time model (time ratio);
#   the 900-s observations are RIGHT-CENSORED, not completed tests.
# SPPB: proportional odds ordinal logistic regression (OR for higher category).

fit_clinical <- function(d, outcome, covariates) {
  output <- data.frame(N = NA_integer_, Model_type = NA_character_,
                       Effect_type = NA_character_, Beta = NA_real_,
                       Estimate = NA_real_, CI_low = NA_real_,
                       CI_high = NA_real_, P = NA_real_, Status = "not fitted")
  rhs <- paste(c("Score", covariates), collapse = " + ")

  # Select the outcome-specific model.
  if (outcome == "Grip") {
    formula <- as.formula(paste("Grip ~", rhs))
    model_type <- "Linear"
    effect_type <- "Difference in kg"
  } else if (outcome == "ChairTime") {
    formula <- as.formula(paste("log(ChairTime) ~", rhs))
    model_type <- "Log-linear"
    effect_type <- "Time ratio"
  } else if (outcome == "WalkTime") {
    formula <- as.formula(paste("Surv(WalkTime, WalkCompleted) ~", rhs))
    model_type <- "Lognormal AFT"
    effect_type <- "Time ratio"
  } else {
    formula <- as.formula(paste("SPPB_category ~", rhs))
    model_type <- "Ordinal logistic"
    effect_type <- "OR for higher SPPB category"
  }

  d <- d[complete.cases(d[, all.vars(formula)]), ]
  output$N <- nrow(d)
  output$Model_type <- model_type
  output$Effect_type <- effect_type

  # Fit the chosen model and extract its Score coefficient.
  fit <- tryCatch({
    if (model_type %in% c("Linear", "Log-linear")) {
      lm(formula, data = d)
    } else if (model_type == "Lognormal AFT") {
      survreg(formula, data = d, dist = "lognormal")
    } else {
      polr(formula, data = d, method = "logistic", Hess = TRUE)
    }
  }, error = function(e) e, warning = function(w) w)
  if (inherits(fit, "condition")) {
    output$Status <- conditionMessage(fit)
    return(output)
  }

  if (model_type == "Ordinal logistic" && fit$convergence != 0) {
    output$Status <- "nonconvergence"
    return(output)
  }

  # Coefficient tables for lm, survreg and polr have different column names;
  # the first two columns are the coefficient and standard error in all three.
  co <- tryCatch({
    if (model_type == "Lognormal AFT") {
      summary(fit)$table
    } else {
      coef(summary(fit))
    }
  }, error = function(e) NULL)
  if (is.null(co) || !"Score" %in% rownames(co)) return(output)

  beta <- co["Score", 1]
  se <- co["Score", 2]
  if (!is.finite(beta) || !is.finite(se) || se <= 0) return(output)

  # Linear models use t-based confidence intervals.
  # AFT and ordinal models use normal/Wald approximations.
  if (model_type %in% c("Linear", "Log-linear")) {
    critical <- qt(0.975, df.residual(fit))
    p <- 2 * pt(-abs(beta / se), df.residual(fit))
  } else {
    critical <- 1.96
    p <- 2 * pnorm(-abs(beta / se))
  }
  ci <- beta + c(-1, 1) * critical * se

  # Exponentiate the coefficients from the log-time and ordinal models.
  effect <- c(beta, ci)
  if (model_type != "Linear") effect <- exp(effect)

  output$Beta <- beta
  output$Estimate <- effect[1]
  output$CI_low <- effect[2]
  output$CI_high <- effect[3]
  output$P <- p
  output$Status <- "OK"
  output
}

regression_outcomes <- c("Grip", "ChairTime", "WalkTime", "SPPB")
reg_results <- list()

for (pathway in pathways) {
  d <- meta
  d$Score <- scores_z[, pathway]

  for (outcome in regression_outcomes) {
    for (model_name in names(adjustments)) {
      result <- fit_clinical(d, outcome, adjustments[[model_name]])
      result$Pathway_ID <- pathway
      result$Outcome <- outcome
      result$Model <- model_name
      reg_results[[length(reg_results) + 1]] <- result
    }
  }
}

reg_results <- do.call(rbind, reg_results)
reg_results$FDR <- ave(reg_results$P, reg_results$Model, FUN = function(p) {
  p.adjust(p, method = "BH")
})

reg_results <- merge(reg_results, info, by = "Pathway_ID", sort = FALSE)
reg_results <- reg_results[order(reg_results$Model, reg_results$FDR,
                                 reg_results$P, na.last = TRUE), ]
write.csv(reg_results, file.path(results_dir, "ALL_clinical_regression_results.csv"),
          row.names = FALSE)
write.csv(reg_results[!is.na(reg_results$Focus_Label), ],
          file.path(results_dir, "Focus_clinical_regression_results.csv"),
          row.names = FALSE)
write.csv(reg_results[!is.na(reg_results$FDR) & reg_results$FDR < 0.05, ],
          file.path(results_dir, "Significant_clinical_regression_FDR05.csv"),
          row.names = FALSE)

# 5. Save clinical data and session information --------------------------------

write.csv(meta, file.path(results_dir, "Older_clinical_metadata.csv"),
          row.names = FALSE)

writeLines(capture.output(sessionInfo()),
           file.path(results_dir, "sessionInfo.txt"))

# Positive grip coefficient = stronger grip.
# Time ratio > 1 = slower walking or chair stands (poorer function).
# SPPB OR > 1 = greater odds of a higher performance category.
# Positive partial r with chair time = slower chair stands.
# The two clinical analyses are complementary and exploratory.
