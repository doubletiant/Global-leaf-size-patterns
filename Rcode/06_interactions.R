# =============================================================================
# 06_interactions.R
#
# Description: Analysis of interactions between plant group and environmental
#              predictors of leaf area across the full dataset
#
# Outputs: Supplementary Table 3
# =============================================================================

# =============================================================================
# 1. Load required packages
# =============================================================================

library(tidyverse)
library(lme4)
library(lmerTest)
library(MuMIn)
library(car)
library(performance)
library(broom.mixed)
library(glmm.hp)

# Define the output directory
out_dir <- "Output"

# Create the output directory
if (!dir.exists(out_dir)) {
  dir.create(out_dir)
}


# =============================================================================
# 2. Data preparation
# =============================================================================

# Load the environmental predictors selected in 05_selection.R
core_vars <- readLines(
  file.path(out_dir, "core_variables_for_stage2.txt")
)

core_vars <- core_vars[core_vars != ""]

print(core_vars)

# Load the processed leaf area dataset
wright.leafarea012 <- read_csv(
  "Data/Global_leaf_size_data_20261221.csv",
  show_col_types = FALSE
)

analysis_data <- wright.leafarea012 %>%
  mutate(
    # Define plant groups with native plants as the reference group
    alien_status_cat = factor(
      case_when(
        alien.status == 0 ~ "native",
        alien.status == 1 ~ "non-naturalized",
        alien.status == 2 ~ "naturalized"
      ),
      levels = c("native", "non-naturalized", "naturalized")
    ),
    
    # Apply the natural logarithm transformation to leaf area
    logLeafSize = log(Leaf.size..cm2.),
    
    # Calculate absolute latitude
    Latitude_abs = abs(Latitude),
    
    # Standardize environmental predictors
    Elevation_scaled = scale(Elevation..m.)[, 1],
    AWC_scaled       = scale(AWC)[, 1],
    pH_scaled        = scale(PH_WATER)[, 1],
    SOC_scaled       = scale(ORG_CARBON)[, 1],
    TN_scaled        = scale(TOTAL_N)[, 1],
    CN_scaled        = scale(CN_RATIO)[, 1],
    MAT_scaled       = scale(MAT)[, 1],
    TWM_scaled       = scale(TWM)[, 1],
    TCM_scaled       = scale(TCM)[, 1],
    MAP_scaled       = scale(MAP)[, 1],
    RADann_scaled    = scale(RADann)[, 1]
  ) %>%
  
  # Retain variables required for the interaction analysis
  dplyr::select(
    Site.number,
    alien_status_cat,
    logLeafSize,
    all_of(core_vars)
  ) %>%
  
  # Exclude observations with missing values
  drop_na() %>%
  
  # Convert sampling plot identifiers to a factor
  mutate(
    Site.number = as.factor(Site.number)
  )

# Summarize sample sizes
cat("Number of records:", nrow(analysis_data), "\n")

cat("Number of records in each plant group:\n")
print(table(analysis_data$alien_status_cat))

cat("Number of sampling plots:", nlevels(analysis_data$Site.number), "\n")


# =============================================================================
# 3. Specify the linear mixed-effects models
# =============================================================================

# Specify the full model including interactions between plant group
# and each selected environmental predictor
formula_inter <- as.formula(paste(
  "logLeafSize ~ alien_status_cat * (",
  paste(core_vars, collapse = " + "),
  ") + (1 | Site.number)"
))

# Specify the additive model including only the main effects
# of plant group and environmental predictors
formula_main <- as.formula(paste(
  "logLeafSize ~ alien_status_cat +",
  paste(core_vars, collapse = " + "),
  "+ (1 | Site.number)"
))

# Display model formulas
print(formula_inter)
print(formula_main)


# =============================================================================
# 4. Fit and compare models using maximum likelihood
# =============================================================================

# Fit the additive model
model_main_ml <- lmer(
  formula_main,
  data = analysis_data,
  REML = FALSE
)

# Fit the full interaction model
model_inter_ml <- lmer(
  formula_inter,
  data = analysis_data,
  REML = FALSE
)

# Assess the overall significance of the interaction terms
# using a likelihood ratio test
anova(model_main_ml, model_inter_ml)


# =============================================================================
# 5. Refit the interaction model using restricted maximum likelihood
# =============================================================================

# Refit the full interaction model for parameter estimation
best_model_reml <- lmer(
  formula_inter,
  data = analysis_data,
  REML = TRUE
)

# Summarize model results
print(summary(best_model_reml))


# =============================================================================
# 6. Calculate marginal and conditional R-squared
# =============================================================================

r2_best <- r.squaredGLMM(best_model_reml)

cat("\nMarginal R-squared:", round(r2_best[1], 4), "\n")
cat("\nConditional R-squared:", round(r2_best[2], 4), "\n")

# Export marginal and conditional R-squared
model_r2 <- tibble::tibble(
  R2m = r2_best[1, "R2m"],
  R2c = r2_best[1, "R2c"]
)

write_csv(
  model_r2,
  file.path(out_dir, "Table_S3_interactions_model_R2.csv")
)

# =============================================================================
# 7. Extract fixed effects and confidence intervals
# =============================================================================

# Extract fixed-effect terms excluding the intercept
final_predictors <- names(fixef(best_model_reml))[-1]

cat("\nFixed-effect terms:\n")
print(final_predictors)

# Calculate 95% Wald confidence intervals for fixed effects
ci <- confint(
  best_model_reml,
  parm = "beta_",
  method = "Wald"
)

print(ci)


# =============================================================================
# 8. Export model results
# =============================================================================

# Extract model coefficients, standard errors, test statistics,
# P-values and 95% confidence intervals
model_summary <- broom.mixed::tidy(
  best_model_reml,
  conf.int = TRUE,
  conf.method = "Wald"
) %>%
  mutate(across(where(is.numeric), ~round(., 4)))

# Export the interaction model summary
write_csv(
  model_summary,
  file.path(out_dir, "Table_S3_interactions_LMM.csv")
)