# =============================================================================
# 10_native_shared_non_naturalized.R
#
# Description: Effects of environmental predictors on leaf area in native
#              plants restricted to sampling plots shared with
#              non-naturalized plants
#
# Outputs: Fig. 3a, c, e, g, i, Table 2A and Supplementary Table 5A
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
library(ggeffects)
library(patchwork)
library(ggpubr)
library(glmm.hp)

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
    
    # Standardize species names for phylogenetic matching
    tip_label = gsub(" ", "_", taxon_name),
    species = gsub(" ", "_", taxon_name),
    
    # Apply the natural logarithm transformation to leaf area
    logLeafSize = log(Leaf.size..cm2.),
    
    # Standardize environmental predictors across the full dataset
    AWC_scaled    = scale(AWC)[, 1],
    pH_scaled     = scale(PH_WATER)[, 1],
    SOC_scaled    = scale(ORG_CARBON)[, 1],
    TN_scaled     = scale(TOTAL_N)[, 1],
    CN_scaled     = scale(CN_RATIO)[, 1],
    MAT_scaled    = scale(MAT)[, 1],
    TWM_scaled    = scale(TWM)[, 1],
    TCM_scaled    = scale(TCM)[, 1],
    MAP_scaled    = scale(MAP)[, 1],
    RADann_scaled = scale(RADann)[, 1],
    
    # Calculate absolute latitude
    Latitude_abs = abs(Latitude)
  )

# Prepare the full dataset before restricting sampling plots
analysis_data_full <- wright.leafarea012b %>%
  dplyr::select(
    alien_status_cat,
    tip_label,
    species,
    Site.number, logLeafSize, Latitude_abs,
    MAT_scaled, TWM_scaled, TCM_scaled, MAP_scaled, RADann_scaled,
    AWC_scaled, pH_scaled, CN_scaled, SOC_scaled, TN_scaled
  ) %>%
  mutate(
    Site.number = as.factor(Site.number)
  )

# Summarize sample sizes
cat("Total number of records:", nrow(analysis_data_full), "\n")
cat("Total number of sampling plots:",
    nlevels(analysis_data_full$Site.number), "\n")


# =============================================================================
# 3. Identify sampling plots occupied by each plant group
# =============================================================================

# Identify sampling plots containing native plants
native_sites <- analysis_data_full %>%
  filter(alien_status_cat == "native") %>%
  pull(Site.number) %>%
  unique()

cat("Number of sampling plots containing native plants:",
    length(native_sites), "\n")

# Identify sampling plots containing non-naturalized plants
non_naturalized_sites <- analysis_data_full %>%
  filter(alien_status_cat == "non-naturalized") %>%
  pull(Site.number) %>%
  unique()

cat("Number of sampling plots containing non-naturalized plants:",
    length(non_naturalized_sites), "\n")


# =============================================================================
# 4. Define graphical settings
# =============================================================================

# Define a common graphical theme
theme_pub <- function() {
  theme_classic() +
    theme(
      axis.ticks = element_line(
        colour = "black",
        linetype = "solid",
        size = 1
      ),
      axis.text = element_text(
        family = "serif", colour = "black", size = 14
      ),
      axis.title = element_text(
        family = "serif", colour = "black", size = 14
      ),
      legend.title = element_text(
        family = "serif", colour = "black", size = 14
      ),
      legend.text = element_text(
        family = "serif", colour = "black", size = 14
      )
    )
}

# Define axis labels for environmental variables
var_labels <- c(
  "Latitude_abs"  = "Absolute latitude (°)",
  "MAT_scaled"    = "MAT (°C)(scaled)",
  "TWM_scaled"    = "TWM (°C)(scaled)",
  "TCM_scaled"    = "TCM (°C)(scaled)",
  "MAP_scaled"    = "MAP (mm)(scaled)",
  "RADann_scaled" = "RADann (W/m²)(scaled)",
  "AWC_scaled"    = "AWC (mm)(scaled)",
  "pH_scaled"     = "pH (scaled)",
  "CN_scaled"     = "C:N ratio (scaled)",
  "SOC_scaled"    = "SOC (g/kg)(scaled)",
  "TN_scaled"     = "TN (g/kg)(scaled)"
)


# =============================================================================
# 5. Specify the environmental predictors
# =============================================================================

# Retain the five environmental predictors identified in 05_selection.R
# without further variable selection within the restricted dataset
core_predictors <- c(
  "TWM_scaled",
  "MAP_scaled",
  "AWC_scaled",
  "pH_scaled",
  "CN_scaled"
)

print(core_predictors)


# =============================================================================
# 6. Restrict native records to plots shared with non-naturalized plants
# =============================================================================

# Define the suffix for output filenames
suffix <- "native_in_non_naturalized_sites"

# Retain native plant records from sampling plots in which
# non-naturalized plants also occur
analysis_data <- analysis_data_full %>%
  filter(
    alien_status_cat == "native" &
      Site.number %in% non_naturalized_sites
  )

# Summarize the spatially restricted dataset
cat("Number of records:", nrow(analysis_data), "\n")

cat("Number of species:",
    length(unique(analysis_data$species)), "\n")

cat("Number of shared sampling plots:",
    length(unique(analysis_data$Site.number)), "\n")


# =============================================================================
# 7. Fit the linear mixed-effects model using maximum likelihood
# =============================================================================

# Specify the model with environmental predictors as fixed effects
# and sampling plot as a random intercept
best_formula <- as.formula(paste(
  "logLeafSize ~",
  paste(core_predictors, collapse = " + "),
  "+ (1 | Site.number)"
))

print(best_formula)

# Fit the model using maximum likelihood for preliminary assessment
best_model <- lmer(
  best_formula,
  data = analysis_data,
  REML = FALSE
)

print(summary(best_model))

# Calculate variance inflation factors (VIFs) for diagnostic purposes
# without further variable selection
print(vif(best_model))


# =============================================================================
# 8. Refit the model using restricted maximum likelihood
# =============================================================================

# Refit the model using restricted maximum likelihood
best_model_reml <- lmer(
  best_formula,
  data = analysis_data,
  REML = TRUE
)

# Summarize model results
print(summary(best_model_reml))

# Calculate marginal and conditional R-squared
r2_best <- r.squaredGLMM(best_model_reml)

cat("\nMarginal R-squared:", round(r2_best[1], 4), "\n")
cat("Conditional R-squared:", round(r2_best[2], 4), "\n")

# Extract fixed-effect predictors excluding the intercept
final_predictors <- names(fixef(best_model_reml))[-1]

print(final_predictors)

# Calculate 95% Wald confidence intervals for fixed effects
ci <- confint(
  best_model_reml,
  parm = "beta_",
  method = "Wald"
)

print(ci)


# =============================================================================
# 9. Hierarchical partitioning and intraclass correlation coefficients
# =============================================================================

# Update the fitted model using the specified model formula
best_model_reml <- update(best_model_reml, best_formula)

# Calculate the individual contribution of each environmental
# predictor to marginal R-squared
hp_results <- glmm.hp(best_model_reml)

# Extract model R-squared values
r.squaredGLMM <- data.frame(
  variable = "full model",
  hp_results$r.squaredGLMM
)

# Extract hierarchical partitioning results
hierarchical.partitioning <- data.frame(
  variable = rownames(hp_results$hierarchical.partitioning),
  hp_results$hierarchical.partitioning
)

# Combine model R-squared and hierarchical partitioning results
complete_table <- bind_rows(
  r.squaredGLMM,
  hierarchical.partitioning
)

# Export hierarchical partitioning results
write_csv(
  complete_table,
  "Output/Table_2A_native_shared_non_naturalized_R2.csv"
)

# Calculate intraclass correlation coefficients (ICCs)
icc_results <- icc(best_model_reml)

print(icc_results)

# Export ICC results
write_csv(
  as.data.frame(icc_results),
  "Output/icc_results_native_in_non_naturalized_sites.csv"
)


# =============================================================================
# 10. Export linear mixed-effects model results
# =============================================================================

# Extract and summarize model parameters
model_summary <- broom.mixed::tidy(best_model_reml) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

# Export the model summary
write_csv(
  model_summary,
  "Output/Table_2A_native_shared_non_naturalized_LMM.csv"
)


# =============================================================================
# 11. Visualize relationships between leaf area and environmental predictors
# =============================================================================

# Extract P-values for fixed effects using Satterthwaite's approximation
coef_tab <- summary(best_model_reml)$coefficients

pval_vec <- coef_tab[, "Pr(>|t|)"]

print(round(pval_vec, 4))

# Specify the significance threshold
sig_threshold <- 0.05

# Initialize a list for storing individual plots
plot_list <- list()

# Generate a scatterplot for each environmental predictor
for (i in seq_along(final_predictors)) {
  
  pred_var <- final_predictors[i]
  
  # Determine whether the fixed effect is statistically significant
  is_sig <- !is.na(pval_vec[pred_var]) &&
    pval_vec[pred_var] < sig_threshold
  
  # Generate model predictions and 95% confidence intervals
  pred_data <- ggpredict(
    best_model_reml,
    terms = pred_var
  )
  
  # Extract observed values for plotting
  plot_data <- analysis_data %>%
    dplyr::select(
      x = all_of(pred_var),
      y = logLeafSize
    )
  
  # Plot observed leaf area against the environmental predictor
  p <- ggplot() +
    geom_point(
      data = plot_data,
      aes(x = x, y = y),
      size = 3,
      alpha = 0.2,
      color = "#2E86AB"
    )
  
  # Add fitted lines and 95% confidence intervals only for
  # statistically significant fixed effects
  if (is_sig) {
    
    p <- p +
      geom_ribbon(
        data = pred_data,
        aes(x = x, ymin = conf.low, ymax = conf.high),
        fill = "grey",
        alpha = 0.5
      ) +
      geom_line(
        data = pred_data,
        aes(x = x, y = predicted),
        color = "black",
        linewidth = 1
      )
  }
  
  # Add axis labels and apply the common graphical theme
  p <- p +
    labs(
      x = var_labels[pred_var],
      y = "Log(leaf area; cm\u00B2)"
    ) +
    theme_pub()
  
  # Store the individual plot
  plot_list[[pred_var]] <- p
}


# =============================================================================
# 12. Specify axis limits and breaks
# =============================================================================

# Mean temperature of the warmest month
plot_list$TWM_scaled <- plot_list$TWM_scaled +
  scale_x_continuous(
    limits = c(-4, 2),
    breaks = seq(-4, 2, by = 2)
  ) +
  scale_y_continuous(
    limits = c(-5, 10),
    breaks = seq(-5, 10, by = 5)
  )

# Mean annual precipitation
plot_list$MAP_scaled <- plot_list$MAP_scaled +
  scale_x_continuous(
    limits = c(-2, 4),
    breaks = seq(-2, 4, by = 2)
  ) +
  scale_y_continuous(
    limits = c(-5, 10),
    breaks = seq(-5, 10, by = 5)
  )

# Available water capacity
plot_list$AWC_scaled <- plot_list$AWC_scaled +
  scale_x_continuous(
    limits = c(-3, 2),
    breaks = seq(-3, 2, by = 2)
  ) +
  scale_y_continuous(
    limits = c(-5, 10),
    breaks = seq(-5, 10, by = 5)
  )

# Soil pH
plot_list$pH_scaled <- plot_list$pH_scaled +
  scale_x_continuous(
    limits = c(-2, 4),
    breaks = seq(-2, 4, by = 2)
  ) +
  scale_y_continuous(
    limits = c(-5, 10),
    breaks = seq(-5, 10, by = 5)
  )

# Soil carbon-to-nitrogen ratio
plot_list$CN_scaled <- plot_list$CN_scaled +
  scale_x_continuous(
    limits = c(-3, 5),
    breaks = seq(-2, 4, by = 2)
  ) +
  scale_y_continuous(
    limits = c(-5, 10),
    breaks = seq(-5, 10, by = 5)
  )


# =============================================================================
# 13. Combine and export figure panels
# =============================================================================

# Combine the five environmental response plots
combined_plot <-
  plot_list$TWM_scaled +
  plot_list$MAP_scaled +
  plot_list$AWC_scaled +
  plot_list$pH_scaled +
  plot_list$CN_scaled +
  plot_layout(ncol = 2, byrow = FALSE) +
  plot_annotation(tag_levels = "A")

# Display the combined figure
print(combined_plot)

# Define the output filename
filename <- "Output/figure_leaf_size_native_in_non_naturalized_sites.png"

# Export the combined figure
ggexport(
  combined_plot,
  filename = filename,
  width = 2400,
  height = 3600,
  pointsize = 12,
  res = 300
)

# Save individual panels for subsequent assembly of Fig. 3
saveRDS(
  plot_list$TWM_scaled,
  paste0("Output/plot_", suffix, "_TWM.rds")
)

saveRDS(
  plot_list$MAP_scaled,
  paste0("Output/plot_", suffix, "_MAP.rds")
)

saveRDS(
  plot_list$AWC_scaled,
  paste0("Output/plot_", suffix, "_AWC.rds")
)

saveRDS(
  plot_list$pH_scaled,
  paste0("Output/plot_", suffix, "_pH.rds")
)

saveRDS(
  plot_list$CN_scaled,
  paste0("Output/plot_", suffix, "_CN.rds")
)


# =============================================================================
# 14. Prepare the phylogenetic tree
# =============================================================================

# Load packages required for phylogenetic analyses
library(phytools)
library(geiger)
library(phyr)
library(ape)
library(nlme)
library(rtrees)

# Load the phylogenetic tree
phylo_tree <- read.tree("Data/Global_leaf_size_phylogeny_20261221.tre")

# Check whether the phylogenetic tree is rooted
if (!is.rooted(phylo_tree)) {
  message("The phylogenetic tree is unrooted.")
}

# Match species in the analysis dataset to the phylogenetic tree
analysis_data01 <- tibble(
  tip_label = phylo_tree$tip.label
) %>%
  inner_join(analysis_data, by = "tip_label")

# Retain unique species for phylogenetic matching
analysis_data01 <- analysis_data01 %>%
  distinct(tip_label, species) %>%
  column_to_rownames("tip_label")

# Extract the phylogenetic subtree for native plants occurring
# in sampling plots shared with non-naturalized plants
matched <- geiger::treedata(
  phylo_tree,
  analysis_data01,
  sort = TRUE,
  warnings = FALSE
)

sub.tree <- matched$phy
matched_data <- matched$data

# Unroot the matched phylogenetic subtree
sub.tree <- sub.tree %>% unroot()

# Check the rooting status and consistency of species names
is.rooted(sub.tree)

all(sub.tree$tip.label == analysis_data01$species)


# =============================================================================
# 15. Prepare data for phylogenetic analysis
# =============================================================================

# Convert sampling plot and species identifiers to factors
analysis_data <- analysis_data %>%
  mutate(
    Site.number = as.factor(Site.number),
    species = as.factor(species)
  )

# Extract species names from the phylogenetic tree and analysis dataset
tree_species <- sub.tree$tip.label

data_species <- unique(as.character(analysis_data$species))

# Identify unmatched species
missing_in_tree <- setdiff(data_species, tree_species)

missing_in_data <- setdiff(tree_species, data_species)

cat(
  "Number of species absent from the phylogenetic tree:",
  length(missing_in_tree), "\n"
)

cat(
  "Number of species absent from the analysis dataset:",
  length(missing_in_data), "\n"
)


# =============================================================================
# 16. Fit the phylogenetic generalized linear mixed-effects model
# =============================================================================

# Specify the same five environmental predictors as in the LMM,
# accounting for phylogenetic relatedness and sampling plot effects
formula_str <- paste(
  "logLeafSize ~",
  paste(final_predictors, collapse = " + "),
  "+ (1 | species__) + (1 | Site.number)"
)

cat("PGLMM formula:", formula_str, "\n")

# Fit the PGLMM using restricted maximum likelihood
phylo.model <- phyr::pglmm(
  as.formula(formula_str),
  data = analysis_data,
  cov_ranef = list(species = sub.tree),
  REML = TRUE,
  verbose = TRUE
)

# Save the fitted phylogenetic model
saveRDS(
  phylo.model,
  "Output/phylo.model.rds"
)


# =============================================================================
# 17. Extract phylogenetic model results
# =============================================================================

# Extract fixed-effect estimates, standard errors and P-values
fixed_part <- data.frame(
  type = "Fixed",
  component = if (!is.null(colnames(phylo.model$X))) {
    colnames(phylo.model$X)
  } else {
    c("(Intercept)", "Predictor")
  },
  value = as.vector(phylo.model$B),
  std_error = as.vector(phylo.model$B.se),
  p_value = as.vector(phylo.model$B.pvalue)
)

# Extract random-effect and residual variance components
random_part <- data.frame(
  type = "Random",
  component = c(names(phylo.model$s2r), "residual"),
  variance = c(phylo.model$s2r, phylo.model$s2resid),
  std_dev = sqrt(c(phylo.model$s2r, phylo.model$s2resid)),
  p_value = NA
)

# Calculate likelihood-based and prediction-based R-squared
R2.phylo <- rr2::R2(phylo.model)

# Extract variance components
var_fixed <- var(fitted(phylo.model))
var_random <- sum(phylo.model$s2r)
var_residual <- phylo.model$s2resid

R2_part <- data.frame(
  type = "R2",
  component = c("likelihood", "predicted"),
  value = c(
    R2.phylo["R2_lik"],
    R2.phylo["R2_pred"]
  ),
  std_error = NA,
  p_value = NA
)

# Combine fixed effects, variance components and R-squared values
all_results <- bind_rows(
  fixed_part,
  random_part,
  R2_part
)

print(all_results, row.names = FALSE)


# =============================================================================
# 18. Export phylogenetic model results
# =============================================================================

# Export the complete PGLMM results
write_csv(
  all_results,
  "Output/Table_S5A_native_shared_non_naturalized_PGLMM.csv"
)

# Save the fitted model and associated statistical results
save(
  phylo.model,
  R2.phylo,
  all_results,
  file = "Output/pglmm_native_in_non_naturalized_sites.RData"
)