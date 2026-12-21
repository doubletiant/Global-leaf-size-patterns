# =============================================================================
# 05_selection.R
#
# Description: Selection of environmental predictors of leaf area and
#              hierarchical partitioning of their individual contributions
#              across the full dataset
#
# Outputs: Supplementary Table 2
# =============================================================================

# =============================================================================
# 1. Load required packages
# =============================================================================

library(tidyverse)
library(lme4)
library(lmerTest)
library(car)
library(glmm.hp)
library(dplyr)
library(tibble)
library(readr)
library(MuMIn)
library(broom.mixed)

# Create the output directory
if (!dir.exists("Output")) {
  dir.create("Output")
}


# =============================================================================
# 2. Data preparation
# =============================================================================

# Load the processed leaf area dataset
wright.leafarea012 <- read_csv(
  "Data/Global_leaf_size_data_20261221.csv",
  show_col_types = FALSE
)

wright.leafarea012b <- wright.leafarea012 %>%
  mutate(
    # Define plant groups
    alien_status_cat = case_when(
      alien.status == 0 ~ "native",
      alien.status == 1 ~ "non-naturalized",
      alien.status == 2 ~ "naturalized"
    ),
    
    alien_status_cat = factor(
      alien_status_cat,
      levels = c("native", "non-naturalized", "naturalized")
    ),
    
    # Standardize species names
    tip_label = gsub(" ", "_", taxon_name),
    species = gsub(" ", "_", taxon_name),
    
    # Apply the natural logarithm transformation to leaf area
    logLeafSize = log(Leaf.size..cm2.),
    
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
    RADann_scaled    = scale(RADann)[, 1],
    
    # Calculate absolute latitude
    Latitude_abs = abs(Latitude)
  )


# =============================================================================
# 3. Prepare the full dataset for variable selection
# =============================================================================

# Include all records regardless of plant group
catergory <- "all"

analysis_data <- wright.leafarea012b %>%
  dplyr::select(
    tip_label, species, Site.number, logLeafSize, Latitude_abs,
    MAT_scaled, TWM_scaled, TCM_scaled, MAP_scaled, RADann_scaled,
    AWC_scaled, pH_scaled, CN_scaled, SOC_scaled, TN_scaled
  ) %>%
  mutate(
    Site.number = as.factor(Site.number)
  )

# Summarize sample sizes
cat("Number of records:", nrow(analysis_data), "\n")
cat("Number of sampling plots:", nlevels(analysis_data$Site.number), "\n")


# =============================================================================
# 4. Assess multicollinearity among environmental predictors
# =============================================================================

# Define the ten candidate environmental predictors,
# comprising five climatic variables and five soil properties
all_predictors <- c(
  "MAT_scaled",
  "TWM_scaled",
  "TCM_scaled",
  "MAP_scaled",
  "RADann_scaled",
  "AWC_scaled",
  "pH_scaled",
  "CN_scaled",
  "SOC_scaled",
  "TN_scaled"
)

# Specify the full linear mixed-effects model
formula_full <- as.formula(paste(
  "logLeafSize ~",
  paste(all_predictors, collapse = " + "),
  "+ (1 | Site.number)"
))

print(formula_full)

# Fit the full model using maximum likelihood
glmm_full <- lmer(
  formula_full,
  data = analysis_data,
  REML = FALSE
)

print(summary(glmm_full))

# Calculate variance inflation factors (VIFs)
vif_values <- vif(glmm_full)

print(sort(vif_values, decreasing = TRUE))


# =============================================================================
# 5. Select environmental predictors based on VIFs
# =============================================================================

# Specify the VIF threshold
vif_threshold <- 5

current_predictors <- all_predictors

# Iteratively remove the predictor with the highest VIF until
# all remaining predictors have VIFs below 5
repeat {
  
  formula_tmp <- as.formula(paste(
    "logLeafSize ~",
    paste(current_predictors, collapse = " + "),
    "+ (1 | Site.number)"
  ))
  
  model_tmp <- lmer(
    formula_tmp,
    data = analysis_data,
    REML = FALSE
  )
  
  vif_tmp <- vif(model_tmp)
  
  if (max(vif_tmp) < vif_threshold) break
  
  # Remove the predictor with the highest VIF
  remove_var <- names(which.max(vif_tmp))
  
  cat(
    "Removing:", remove_var,
    "(VIF =", round(max(vif_tmp), 2), ")\n"
  )
  
  current_predictors <- setdiff(current_predictors, remove_var)
}

# Extract predictors retained after VIF filtering
selected_predictors <- current_predictors

cat("\nRetained predictors after VIF filtering:\n")
print(selected_predictors)

cat("\nRemoved predictors:\n")
print(setdiff(all_predictors, selected_predictors))

# Calculate VIFs for the retained predictors
vif_final <- vif(lmer(
  as.formula(paste(
    "logLeafSize ~",
    paste(selected_predictors, collapse = " + "),
    "+ (1 | Site.number)"
  )),
  data = analysis_data,
  REML = FALSE
))

# Summarize the results of VIF filtering
vif_df <- data.frame(
  Variable = names(vif_final),
  VIF = round(as.numeric(vif_final), 2),
  Status = paste0("Retained (VIF<", vif_threshold, ")")
) %>%
  bind_rows(
    data.frame(
      Variable = setdiff(all_predictors, selected_predictors),
      VIF = NA,
      Status = paste0("Removed (VIF≥", vif_threshold, ")")
    )
  ) %>%
  arrange(desc(VIF))

# Export VIF results
write_csv(
  vif_df,
  paste0("Output/vif_results_", catergory, ".csv")
)


# =============================================================================
# 6. Fit the linear mixed-effects model with retained predictors
# =============================================================================

# Specify the model using predictors retained after VIF filtering
formula_selected <- as.formula(paste(
  "logLeafSize ~",
  paste(selected_predictors, collapse = " + "),
  "+ (1 | Site.number)"
))

# Fit the model using maximum likelihood
glmm_selected <- lmer(
  formula_selected,
  data = analysis_data,
  REML = FALSE
)

# Summarize model results
print(summary(glmm_selected))

# Calculate VIFs for the selected model
print(vif(glmm_selected))


# =============================================================================
# 7. Perform backward elimination of fixed effects
# =============================================================================

# Remove non-significant fixed effects using a significance
# threshold of 0.05 while retaining sampling plot as a random effect
step_result <- step(
  glmm_selected,
  direction = "backward",
  alpha.fixed = 0.05,
  reduce.random = FALSE
)

print(step_result)

# Extract the final model and its formula
best_model <- get_model(step_result)

best_formula <- formula(best_model)

# Extract the retained fixed-effect predictors excluding the intercept
final_predictors <- names(fixef(best_model))[-1]

cat("\nFinal model formula:\n")
print(best_formula)

cat("\nFinal retained predictors:\n")
print(final_predictors)

# Summarize the results of backward elimination
step_df <- as.data.frame(step_result$fixed)

step_df$Variable <- rownames(step_df)

# Export variable selection results
write_csv(
  step_df,
  paste0("Output/step_selection_", catergory, ".csv")
)


# =============================================================================
# 8. Export the selected environmental predictors
# =============================================================================

# Save the retained environmental predictors for subsequent
# analyses of interactions between plant group and environment
writeLines(
  final_predictors,
  "Output/core_variables_for_stage2.txt"
)


# =============================================================================
# 9. Hierarchical partitioning of environmental predictors
# =============================================================================

# Specify the model formula for hierarchical partitioning
formula_hp <- as.formula(paste(
  "logLeafSize ~",
  paste(final_predictors, collapse = " + "),
  "+ (1 | Site.number)"
))

print(formula_hp)

# Refit the selected model using maximum likelihood
best_model_ml <- lmer(
  formula_hp,
  data = analysis_data,
  REML = FALSE
)

# Explicitly specify the five retained environmental predictors
# for hierarchical partitioning using glmm.hp
best_model_ml <- lme4::lmer(
  logLeafSize ~ TWM_scaled + MAP_scaled + AWC_scaled +
    pH_scaled + CN_scaled + (1 | Site.number),
  data = analysis_data,
  REML = FALSE
)

# Calculate the individual contribution of each environmental
# predictor to marginal R-squared
hp_result <- glmm.hp(best_model_ml)

print(hp_result)

# Extract individual R-squared values and relative contributions
hp_df <- as.data.frame(hp_result$hierarchical.partitioning) %>%
  rownames_to_column("Predictor") %>%
  rename(
    Ind_R2 = Individual,
    Ind_perc = `I.perc(%)`
  ) %>%
  mutate(
    Ind_R2 = round(Ind_R2, 4),
    Ind_perc = round(Ind_perc, 2)
  ) %>%
  arrange(desc(Ind_R2))

print(hp_df)

# Export hierarchical partitioning results
write_csv(
  hp_df,
  paste0("Output/Table_S2_all_R2.csv")
)


# =============================================================================
# 10. Refit the final model using restricted maximum likelihood
# =============================================================================

# Refit the final linear mixed-effects model using REML
best_model_reml <- lmer(
  best_formula,
  data = analysis_data,
  REML = TRUE
)

print(summary(best_model_reml))

# Calculate marginal and conditional R-squared
r2_best <- r.squaredGLMM(best_model_reml)

cat("\nMarginal R-squared:", round(r2_best[1], 4))
cat("\nConditional R-squared:", round(r2_best[2], 4), "\n")

# Export marginal and conditional R-squared
model_r2 <- tibble::tibble(
  R2m = r2_best[1, "R2m"],
  R2c = r2_best[1, "R2c"]
)

write_csv(
  model_r2,
  "Output/Table_S2_all_model_R2.csv"
)

# Calculate VIFs for the final model
final_vif <- car::vif(best_model_reml)

print(final_vif)

# Prepare VIF values for inclusion in the model summary
vif_df <- data.frame(
  term = names(final_vif),
  VIF = round(as.numeric(final_vif), 3)
)


# =============================================================================
# 11. Export the final model results
# =============================================================================

# Extract model coefficients, standard errors, P-values,
# 95% confidence intervals and VIFs
model_summary <- broom.mixed::tidy(
  best_model_reml,
  conf.int = TRUE,
  conf.method = "Wald"
) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  left_join(vif_df, by = "term")

# Export the final model summary
write_csv(
  model_summary,
  paste0("Output/Table_S2_all_LMM.csv")
)