# =============================================================================
# 04_boxplots.R
#
# Description: Comparison of absolute latitude and environmental variables
#              among native, non-naturalized and naturalized plants
#
# Output: Supplementary Fig. 2
# =============================================================================


# =============================================================================
# 1. Load required packages
# =============================================================================

library(tidyverse)
library(patchwork)
library(multcompView)

# Define the output directory
output_dir <- "Output"

# Create the output directory
dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Define output file paths
out <- function(file) {
  file.path(output_dir, file)
}

# Define colours for the three plant groups
group_colors <- c(
  "Native"          = "#2E86AB",
  "Non-naturalized" = "#A23B72",
  "Naturalized"     = "#F18F01"
)

# Define the order of plant groups
group_order <- names(group_colors)

# Specify the significance threshold
sig_threshold <- 0.05

# Define the font family
font_family <- "Arial"


# =============================================================================
# 2. Data preparation
# =============================================================================

# Load the processed leaf area dataset
leaf_data <- read_csv(
  "Data/Global_leaf_size_data_20261221.csv",
  show_col_types = FALSE
)

# Standardize environmental predictors across the full dataset before
# retaining unique combinations of sampling plots and plant groups
boxplot_data <- leaf_data %>%
  mutate(
    
    # Define plant groups
    alien_status_cat = factor(
      alien.status,
      levels = 0:2,
      labels = tolower(group_order)
    ),
    
    # Standardize species names
    tip_label = gsub(" ", "_", taxon_name),
    species = tip_label,
    
    # Apply the natural logarithm transformation to leaf area
    logLeafSize = log(Leaf.size..cm2.),
    
    # Standardize environmental predictors
    Elevation_scaled = as.numeric(scale(Elevation..m.)),
    AWC_scaled       = as.numeric(scale(AWC)),
    pH_scaled        = as.numeric(scale(PH_WATER)),
    SOC_scaled       = as.numeric(scale(ORG_CARBON)),
    TN_scaled        = as.numeric(scale(TOTAL_N)),
    CN_scaled        = as.numeric(scale(CN_RATIO)),
    MAT_scaled       = as.numeric(scale(MAT)),
    TWM_scaled       = as.numeric(scale(TWM)),
    TCM_scaled       = as.numeric(scale(TCM)),
    MAP_scaled       = as.numeric(scale(MAP)),
    RADann_scaled    = as.numeric(scale(RADann)),
    
    # Calculate absolute latitude
    Latitude_abs = abs(Latitude),
    
    # Define plant group labels for plotting
    Group = factor(
      alien.status,
      levels = 0:2,
      labels = group_order
    )
  ) %>%
  
  # Retain one observation per sampling plot and plant group
  distinct(
    Site.number,
    Group,
    .keep_all = TRUE
  )


# =============================================================================
# 3. Summarize sample sizes
# =============================================================================

# Check sampling plot identifiers and plant group classifications
if (anyNA(boxplot_data$Site.number) ||
    anyNA(boxplot_data$Group)) {
  stop("Missing plot identifiers or invalid plant group codes.")
}

# Calculate the number of sampling plots in each plant group
sample_counts <- boxplot_data %>%
  count(
    Group,
    name = "n_site_status"
  )

# Display sample sizes
cat(
  "Original records:",
  nrow(leaf_data), "\n"
)

cat(
  "Sampling plots:",
  n_distinct(boxplot_data$Site.number), "\n"
)

cat(
  "Plot-group combinations:",
  nrow(boxplot_data), "\n"
)

print(sample_counts)

# Export the dataset and sample sizes
write_csv(
  boxplot_data,
  out("boxplot_data.csv")
)

write_csv(
  sample_counts,
  out("sample_counts.csv")
)


# =============================================================================
# 4. Define environmental variables and graphical settings
# =============================================================================

# Define variable labels and panel order
var_labels <- c(
  Latitude_abs  = "Absolute latitude (°)",
  MAT_scaled    = "MAT (°C)(scaled)",
  MAP_scaled    = "MAP (mm)(scaled)",
  TCM_scaled    = "TCM (°C)(scaled)",
  TWM_scaled    = "TWM (°C)(scaled)",
  RADann_scaled = "RADann (W/m²)(scaled)",
  pH_scaled     = "pH (scaled)",
  AWC_scaled    = "AWC (mm)(scaled)",
  SOC_scaled    = "SOC (g/kg)(scaled)",
  TN_scaled     = "TN (g/kg)(scaled)",
  CN_scaled     = "C:N ratio (scaled)"
)

# Define a common graphical theme
theme_pub <- theme_classic(
  base_size = 12,
  base_family = font_family
) +
  theme(
    
    legend.position = "none",
    
    axis.text = element_text(
      family = font_family,
      size = 12.25,
      colour = "black",
      face = "plain"
    ),
    
    axis.text.x = element_text(
      angle = 25,
      hjust = 1,
      vjust = 1
    ),
    
    axis.title.y = element_text(
      size = 12.25,
      margin = margin(r = 1.75)
    ),
    
    axis.line = element_line(
      linewidth = 0.31,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.31,
      colour = "black"
    ),
    
    axis.ticks.length = grid::unit(2, "pt"),
    
    plot.margin = margin(2, 3.5, 3, 1.5)
  )


# =============================================================================
# 5. Perform one-way ANOVA and SNK tests
# =============================================================================

# Initialize lists for storing plots and statistical results
plot_list <- list()
overall_tables <- list()
pairwise_tables <- list()
group_tables <- list()

# Perform statistical analyses for each environmental variable
for (variable in names(var_labels)) {
  
  # Extract the selected variable and exclude non-finite observations
  d <- boxplot_data %>%
    transmute(
      Group,
      value = .data[[variable]]
    ) %>%
    filter(is.finite(value))
  
  # Check the number of valid observations in each group
  if (any(table(d$Group) < 2L)) {
    stop("Insufficient observations for ", variable)
  }
  
  # Perform one-way ANOVA using each unique combination of
  # sampling plot and plant group as an observation
  fit <- aov(
    value ~ Group,
    data = d
  )
  
  # Extract ANOVA statistics
  tab <- summary(fit)[[1]]
  
  p_value <- tab["Group", "Pr(>F)"]
  
  r_squared <- summary.lm(fit)$r.squared
  
  if (!is.finite(p_value) || !is.finite(r_squared)) {
    stop("Cannot estimate ANOVA statistics for ", variable)
  }
  
  # Student-Newman-Keuls (SNK) test for three ordered group means.
  # Use the harmonic mean of group sizes for this unbalanced design.
  means <- tapply(d$value, d$Group, mean)
  n_harmonic <- 1 / mean(1 / as.numeric(table(d$Group)))
  se_range <- sqrt(tab["Residuals", "Mean Sq"] / n_harmonic)
  pairs_snk <- combn(group_order, 2)
  first <- pairs_snk[1, ]
  second <- pairs_snk[2, ]
  differences <- means[second] - means[first]
  ranks <- rank(means, ties.method = "first")
  span <- abs(ranks[second] - ranks[first]) + 1L
  p_range <- ptukey(
    abs(differences) / se_range,
    nmeans = span,
    df = df.residual(fit),
    lower.tail = FALSE
  )
  
  # Adjacent comparisons require rejection of the full range first.
  stopifnot(length(means) == 3L, all(is.finite(p_range)))
  snk_p <- setNames(
    pmax(p_range, p_range[span == 3L]),
    paste(second, first, sep = "-")
  )
  
  
  # ---------------------------------------------------------------------------
  # 5.1. Extract overall and pairwise statistical results
  # ---------------------------------------------------------------------------
  
  # Store the results of the overall ANOVA
  overall_tables[[variable]] <- tibble(
    variable = variable,
    n = nrow(d),
    n_excluded = nrow(boxplot_data) - nrow(d),
    F_value = tab["Group", "F value"],
    df_group = tab["Group", "Df"],
    df_residual = tab["Residuals", "Df"],
    P_value = p_value,
    R_squared = r_squared
  )
  
  # Store the results of SNK tests
  pairwise_tables[[variable]] <- tibble(
    variable = variable,
    comparison = names(snk_p),
    difference = as.numeric(differences),
    P_SNK = as.numeric(snk_p)
  )
  
  
  # ---------------------------------------------------------------------------
  # 5.2. Assign significance letters
  # ---------------------------------------------------------------------------
  
  # Construct a matrix of significant pairwise differences
  # to preserve the hyphen in "Non-naturalized"
  significant <- matrix(
    FALSE,
    nrow = 3,
    ncol = 3,
    dimnames = list(
      group_order,
      group_order
    )
  )
  
  # Assign pairwise significance using SNK P-values
  for (pair in combn(group_order, 2, simplify = FALSE)) {
    
    key <- paste(
      pair[2],
      pair[1],
      sep = "-"
    )
    
    significant[pair[1], pair[2]] <-
      snk_p[key] < sig_threshold
    
    significant[pair[2], pair[1]] <-
      significant[pair[1], pair[2]]
  }
  
  # Arrange group means in descending order
  ord <- names(
    sort(means, decreasing = TRUE)
  )
  
  # Generate compact letter displays
  letters_by_group <- multcompView::multcompLetters(
    significant[ord, ord, drop = FALSE]
  )$Letters
  
  
  # ---------------------------------------------------------------------------
  # 5.3. Calculate group-level summary statistics
  # ---------------------------------------------------------------------------
  
  # Calculate quartiles and upper whiskers following the
  # standard 1.5 interquartile range criterion
  group_summary <- bind_rows(
    lapply(group_order, function(g) {
      
      x <- d$value[d$Group == g]
      
      q <- quantile(
        x,
        c(0.25, 0.5, 0.75),
        names = FALSE
      )
      
      upper <- max(
        x[x <= q[3] + 1.5 * (q[3] - q[1])]
      )
      
      tibble(
        variable = variable,
        Group = g,
        n = length(x),
        mean = mean(x),
        Q1 = q[1],
        median = q[2],
        Q3 = q[3],
        upper_whisker = upper,
        letter = unname(letters_by_group[g])
      )
    })
  )
  
  group_tables[[variable]] <- group_summary
  
  
  # ---------------------------------------------------------------------------
  # 5.4. Define axis limits and statistical annotations
  # ---------------------------------------------------------------------------
  
  # Specify axis limits and breaks for each variable
  if (variable == "Latitude_abs") {
    
    y_limits <- c(-5, 105)
    y_breaks <- seq(0, 100, 20)
    
  } else if (variable == "MAP_scaled") {
    
    y_limits <- c(-2.4, 6.4)
    y_breaks <- seq(-2, 6, 2)
    
  } else {
    
    y_limits <- c(-4.4, 4.4)
    y_breaks <- seq(-4, 4, 2)
  }
  
  # Format the ANOVA P-value
  p_text <- if (p_value < 0.001) {
    
    "italic(P) < 0.001"
    
  } else {
    
    sprintf("italic(P) == %.3f", p_value)
  }
  
  # Format the coefficient of determination
  r_text <- if (r_squared < 0.001) {
    
    "italic(R)^2 < 0.001"
    
  } else {
    
    sprintf("italic(R)^2 == %.3f", r_squared)
  }
  
  # Combine statistical annotations
  stats_label <- paste0(
    "paste(",
    p_text,
    ", '; ', ",
    r_text,
    ")"
  )
  
  
  # ---------------------------------------------------------------------------
  # 5.5. Generate environmental boxplots
  # ---------------------------------------------------------------------------
  
  # Suppress the display of outliers while retaining all finite
  # observations for statistical analyses and boxplot calculations
  p <- ggplot(
    d,
    aes(
      x = Group,
      y = value,
      fill = Group
    )
  ) +
    
    geom_boxplot(
      width = 0.6,
      outlier.shape = NA,
      alpha = 0.75,
      linewidth = 0.31,
      colour = "black"
    ) +
    
    scale_fill_manual(
      values = group_colors
    ) +
    
    scale_x_discrete(
      limits = group_order,
      drop = FALSE
    ) +
    
    scale_y_continuous(
      breaks = y_breaks,
      expand = expansion(mult = 0)
    ) +
    
    coord_cartesian(
      ylim = y_limits
    ) +
    
    # Display the unadjusted overall ANOVA P-value and R-squared
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = stats_label,
      parse = TRUE,
      hjust = 1,
      vjust = 1,
      size = 3.58,
      family = font_family
    ) +
    
    labs(
      x = NULL,
      y = var_labels[[variable]]
    ) +
    
    theme_pub
  
  # Display significance letters only when at least one
  # SNK pairwise comparison is statistically significant
  if (p_value < sig_threshold && any(significant)) {
    
    group_summary$label_y <-
      group_summary$upper_whisker +
      0.042 * diff(y_limits)
    
    p <- p +
      geom_text(
        data = group_summary,
        aes(
          x = Group,
          y = label_y,
          label = letter
        ),
        inherit.aes = FALSE,
        size = 4,
        family = font_family
      )
  }
  
  # Store the individual boxplot
  plot_list[[variable]] <- p
}


# =============================================================================
# 6. Combine individual boxplots
# =============================================================================

# Arrange the eleven panels in three columns and four rows
combined_plot <- wrap_plots(
  plot_list,
  ncol = 3,
  byrow = TRUE
) +
  plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme(
    plot.tag = element_text(
      size = 12.25,
      family = font_family
    )
  )

# Display the combined figure
if (interactive()) {
  print(combined_plot)
}


# =============================================================================
# 7. Export figures
# =============================================================================

# Export the combined figure in PNG format
ggsave(
  out("Supplementary_Fig.2.png"),
  plot = combined_plot,
  width = 9,
  height = 10.8,
  units = "in",
  dpi = 400,
  bg = "white"
)

# Save the combined plot object
saveRDS(
  combined_plot,
  out("combined_env_boxplot.rds")
)


# =============================================================================
# 8. Export statistical results
# =============================================================================

# Combine ANOVA results and apply the Benjamini-Hochberg correction
# across the eleven variables
# Adjusted P-values are included in the CSV file only
anova_results <- bind_rows(overall_tables) %>%
  mutate(
    P_BH_across_11_variables = p.adjust(
      P_value,
      method = "BH"
    )
  )

# Combine pairwise comparison results
snk_results <- bind_rows(pairwise_tables)

# Combine group-level summary statistics
group_results <- bind_rows(group_tables)

# Export ANOVA results
write_csv(
  anova_results,
  out("ANOVA_results.csv")
)

# Export SNK pairwise comparisons
write_csv(
  snk_results,
  out("SNK_pairwise_results.csv")
)

# Export descriptive statistics and significance letters
write_csv(
  group_results,
  out("group_summary_and_letters.csv")
)

# Save R session information
writeLines(
  capture.output(sessionInfo()),
  out("sessionInfo.txt")
)

# Display the complete ANOVA results
print(
  as_tibble(anova_results),
  n = Inf,
  width = Inf
)
