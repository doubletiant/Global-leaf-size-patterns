# =============================================================================
# 03_correlations.R
#
# Description: Pairwise Pearson correlations among absolute latitude,
#              climatic variables and soil properties across sampling plots
#
# Output: Supplementary Fig. 1
# =============================================================================


# =============================================================================
# 1. Load required packages
# =============================================================================

library(ggplot2)
library(ggpubr)
library(ggthemes)
library(GGally)
library(readr)
library(dplyr)

# Create the output directory
if (!dir.exists("Output")) {
  dir.create("Output")
}


# =============================================================================
# 2. Data preparation
# =============================================================================

# Load the processed leaf area dataset
leaf_data <- read_csv(
  "Data/Global_leaf_size_data_20261221.csv",
  show_col_types = FALSE
)

# Standardize environmental predictors using the full dataset
# and retain absolute latitude in degrees
plot_data <- leaf_data %>%
  transmute(
    Site.number,
    
    # Calculate absolute latitude
    Latitude_abs = abs(Latitude),
    
    # Standardize climatic variables
    MAT_scaled    = as.numeric(scale(MAT)),
    MAP_scaled    = as.numeric(scale(MAP)),
    TCM_scaled    = as.numeric(scale(TCM)),
    TWM_scaled    = as.numeric(scale(TWM)),
    RADann_scaled = as.numeric(scale(RADann)),
    
    # Standardize soil variables
    pH_scaled     = as.numeric(scale(PH_WATER)),
    AWC_scaled    = as.numeric(scale(AWC)),
    SOC_scaled    = as.numeric(scale(ORG_CARBON)),
    TN_scaled     = as.numeric(scale(TOTAL_N)),
    CN_scaled     = as.numeric(scale(CN_RATIO))
  ) %>%
  
  # Retain one set of environmental observations per sampling plot
  distinct()

# Check for missing or inconsistent environmental data
if (anyNA(plot_data) || anyDuplicated(plot_data$Site.number) > 0L) {
  stop("Missing or inconsistent environmental data within sampling plots.")
}

# Verify the number of sampling plots
if (nrow(plot_data) != 639L) {
  stop("Expected 639 sampling plots, found ", nrow(plot_data), ".")
}

cat("Number of sampling plots:", nrow(plot_data), "\n")


# =============================================================================
# 3. Select variables for the correlation analysis
# =============================================================================

# Remove sampling plot identifiers from the correlation matrix
cor_data <- plot_data %>%
  dplyr::select(-Site.number)

# Define variable labels in the order shown in Supplementary Fig. 1
var_labels <- c(
  "Latitude",
  "MAT",
  "MAP",
  "TCM",
  "TWM",
  "RADann",
  "pH",
  "AWC",
  "SOC",
  "TN",
  "CN"
)


# =============================================================================
# 4. Define the upper panels of the correlation matrix
# =============================================================================

# Calculate Pearson correlation coefficients and associated P-values
my_cor <- function(data, mapping, ...) {
  
  # Extract the two variables
  x <- eval_data_col(data, mapping$x)
  y <- eval_data_col(data, mapping$y)
  
  # Perform Pearson correlation tests
  test <- cor.test(
    x,
    y,
    method = "pearson"
  )
  
  r <- unname(test$estimate)
  
  # Assign colours according to the direction and statistical
  # significance of the correlation
  panel_color <- if (test$p.value >= 0.05) {
    "grey"
  } else if (r > 0) {
    "#E1612A"
  } else {
    "#1A76C0"
  }
  
  # Display correlation coefficients rounded to three decimal places
  ggally_text(
    label = as.character(round(r, 3)),
    color = panel_color,
    size = 5
  ) +
    theme(
      panel.grid = element_blank()
    )
}


# =============================================================================
# 5. Define the lower panels of the correlation matrix
# =============================================================================

# Generate scatterplots with fitted linear regression lines
# and 95% confidence intervals
my_smooth <- function(data, mapping, ...) {
  
  ggplot(data, mapping) +
    
    geom_point(
      color = "grey",
      alpha = 0.5,
      size = 0.5
    ) +
    
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      level = 0.95,
      color = "#1A76C0",
      fill = "#1A76C0",
      alpha = 0.5,
      linewidth = 0.5
    )
}


# =============================================================================
# 6. Construct the pairwise correlation matrix
# =============================================================================

pair_plot <- GGally::ggpairs(
  
  data = cor_data,
  
  columnLabels = var_labels,
  
  # Upper panels: Pearson correlation coefficients
  upper = list(
    continuous = my_cor
  ),
  
  # Lower panels: scatterplots with linear regression lines
  lower = list(
    continuous = my_smooth
  ),
  
  # Diagonal panels: kernel density distributions
  diag = list(
    continuous = GGally::wrap(
      "densityDiag",
      alpha = 0.5,
      fill = "#1A76C0",
      color = "#1A76C0",
      linewidth = 0.5
    )
  )
)


# =============================================================================
# 7. Format the correlation matrix
# =============================================================================

pair_plot <- pair_plot +
  theme_base() +
  theme(
    
    panel.background = element_rect(
      fill = NA
    ),
    
    strip.background = element_blank(),
    
    axis.text = element_text(
      family = "serif",
      colour = "black",
      size = 12
    ),
    
    axis.title = element_text(
      family = "serif",
      colour = "black",
      size = 12
    )
  )


# =============================================================================
# 8. Export the correlation matrix
# =============================================================================

ggexport(
  pair_plot,
  filename = "Output/Supplementary_Fig.1.png",
  width = 4500,
  height = 4500,
  pointsize = 12,
  res = 300
)