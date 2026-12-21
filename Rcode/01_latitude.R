# =============================================================================
# 01_latitude.R
#
# Description: Relationships between leaf area and absolute latitude
#              in native, non-naturalized and naturalized plants
#
# Outputs: Fig. 1c–e and Supplementary Table 1
# =============================================================================


# =============================================================================
# 1. Load required packages
# =============================================================================

library(readr)
library(dplyr)
library(lme4)
library(broom.mixed)
library(ggplot2)
library(patchwork)
library(ggpubr)
library(lmerTest)
library(MuMIn)
library(ggeffects)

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

df <- wright.leafarea012 %>%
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
    
    # Apply the natural logarithm transformation to leaf area
    logLeafSize = log(Leaf.size..cm2.),
    
    # Calculate absolute latitude
    Latitude_abs = abs(Latitude),
    
    # Convert sampling plot identifiers to a factor
    Site.number = as.factor(Site.number)
  )


# =============================================================================
# 3. Subset the dataset by plant group
# =============================================================================

df_native <- df %>% filter(alien_status_cat == "native")

df_nonnat <- df %>% filter(alien_status_cat == "non-naturalized")

df_nat <- df %>% filter(alien_status_cat == "naturalized")


# =============================================================================
# 4. Fit linear mixed-effects models
# =============================================================================

# Native plants
model_lat_native <- lmer(
  logLeafSize ~ Latitude_abs + (1 | Site.number),
  data = df_native,
  REML = TRUE
)

# Non-naturalized plants
model_lat_nonnat <- lmer(
  logLeafSize ~ Latitude_abs + (1 | Site.number),
  data = df_nonnat,
  REML = TRUE
)

# Naturalized plants
model_lat_nat <- lmer(
  logLeafSize ~ Latitude_abs + (1 | Site.number),
  data = df_nat,
  REML = TRUE
)

# Summarize model results
print(summary(model_lat_native))
print(summary(model_lat_nonnat))
print(summary(model_lat_nat))


# =============================================================================
# 5. Extract and export model coefficients
# =============================================================================

lmm_coef_table <- bind_rows(
  tidy(model_lat_native) %>%
    mutate(group = "native"),
  
  tidy(model_lat_nonnat) %>%
    mutate(group = "non-naturalized"),
  
  tidy(model_lat_nat) %>%
    mutate(group = "naturalized")
)

write_csv(lmm_coef_table, "Output/Table_S1_latitude_LMM.csv")


# =============================================================================
# 6. Calculate marginal and conditional R-squared
# =============================================================================

# Calculate marginal and conditional R-squared for each model
r2_native <- MuMIn::r.squaredGLMM(model_lat_native)
r2_nonnat <- MuMIn::r.squaredGLMM(model_lat_nonnat)
r2_nat    <- MuMIn::r.squaredGLMM(model_lat_nat)

# Extract R-squared values without rounding
lmm_r2_table <- tibble::tibble(
  group = c("native", "non-naturalized", "naturalized"),
  
  R2m = c(
    r2_native[1, "R2m"],
    r2_nonnat[1, "R2m"],
    r2_nat[1, "R2m"]
  ),
  
  R2c = c(
    r2_native[1, "R2c"],
    r2_nonnat[1, "R2c"],
    r2_nat[1, "R2c"]
  )
)

# Export R-squared values at full precision
write_csv(
  lmm_r2_table,
  "Output/Table_S1_latitude_R2.csv"
)

# =============================================================================
# 7. Visualize the relationships between leaf area and absolute latitude
# =============================================================================

# Define colours for the three plant groups
status_cols <- c(
  "native"          = "#2E86AB",
  "non-naturalized" = "#A23B72",
  "naturalized"     = "#F18F01"
)

# Generate individual panels for the three plant groups
plot_lmm_lat_panel <- function(data, model, status_label,
                               r2m_value, r2c_value,
                               p_value, slope_value) {
  
  col_this <- status_cols[[status_label]]
  
  # Define panel titles
  title_text <- case_when(
    status_label == "native" ~ "Native",
    status_label == "non-naturalized" ~ "Non-naturalized",
    status_label == "naturalized" ~ "Naturalized"
  )
  
  # Generate model predictions and 95% confidence intervals
  newdat <- ggpredict(model, terms = "Latitude_abs [all]") %>%
    as_tibble() %>%
    rename(
      Latitude_abs = x,
      pred = predicted,
      ci_low = conf.low,
      ci_high = conf.high
    ) %>%
    select(Latitude_abs, pred, ci_low, ci_high)
  
  # Prepare statistical annotations
  
  # Regression slope
  slope_label <- sprintf("Slope: %.3f", slope_value)
  
  # Marginal R-squared
  r2m_label <- bquote(
    italic(R)[m]^2 ~ "=" ~ .(sprintf("%.3f", r2m_value))
  )
  
  # Conditional R-squared
  r2c_label <- bquote(
    italic(R)[c]^2 ~ "=" ~ .(sprintf("%.3f", r2c_value))
  )
  
  # P-value
  if (p_value < 0.001) {
    p_label <- bquote(italic(P) ~ " < 0.001")
  } else {
    p_label <- bquote(
      italic(P) ~ "=" ~ .(sprintf("%.3f", p_value))
    )
  }
  
  # Plot observed data and fitted relationships
  p <- ggplot(data, aes(x = Latitude_abs, y = logLeafSize)) +
    geom_point(
      alpha = 0.2,
      color = col_this,
      size = 4
    ) +
    geom_ribbon(
      data = newdat,
      inherit.aes = FALSE,
      aes(x = Latitude_abs, ymin = ci_low, ymax = ci_high),
      fill = "grey70",
      alpha = 0.5
    ) +
    geom_line(
      data = newdat,
      inherit.aes = FALSE,
      aes(x = Latitude_abs, y = pred),
      linewidth = 1,
      color = col_this
    ) +
    scale_x_continuous(
      name = "Absolute latitude (°)",
      limits = c(0, 80),
      breaks = seq(0, 80, 20)
    ) +
    scale_y_continuous(
      name = "Log(leaf area; cm²)",
      limits = c(-5, 10),
      breaks = seq(-5, 10, 5)
    ) +
    ggtitle(title_text) +
    theme_classic(base_size = 14) +
    theme(
      panel.border = element_rect(
        color = "black", fill = NA, linewidth = 1
      ),
      axis.line = element_line(
        colour = "black", linewidth = 1
      ),
      axis.ticks = element_line(
        colour = "black", linewidth = 1
      ),
      axis.text = element_text(family = "serif", size = 20),
      axis.title = element_text(family = "serif", size = 20),
      plot.title = element_text(
        family = "serif",
        size = 20,
        hjust = 0.5
      ),
      legend.position = "none"
    )
  
  # Add statistical annotations
  p <- p +
    
    # Regression slope
    annotation_custom(
      grob = grid::textGrob(
        label = slope_label,
        x = 0.95,
        y = 0.95,
        hjust = 1,
        vjust = 1,
        gp = grid::gpar(fontsize = 14, fontfamily = "serif")
      )
    ) +
    
    # Marginal R-squared
    annotation_custom(
      grob = grid::textGrob(
        label = r2m_label,
        x = 0.95,
        y = 0.85,
        hjust = 1,
        vjust = 1,
        gp = grid::gpar(fontsize = 14, fontfamily = "serif")
      )
    ) +
    
    # Conditional R-squared
    annotation_custom(
      grob = grid::textGrob(
        label = r2c_label,
        x = 0.95,
        y = 0.75,
        hjust = 1,
        vjust = 1,
        gp = grid::gpar(fontsize = 14, fontfamily = "serif")
      )
    ) +
    
    # P-value
    annotation_custom(
      grob = grid::textGrob(
        label = p_label,
        x = 0.95,
        y = 0.65,
        hjust = 1,
        vjust = 1,
        gp = grid::gpar(fontsize = 14, fontfamily = "serif")
      )
    )
  
  return(p)
}


# =============================================================================
# 8. Extract regression slopes and P-values
# =============================================================================

# Native plants
p_native <- summary(model_lat_native)$coefficients[
  "Latitude_abs", "Pr(>|t|)"
]

slope_native <- summary(model_lat_native)$coefficients[
  "Latitude_abs", "Estimate"
]

# Non-naturalized plants
p_nonnat <- summary(model_lat_nonnat)$coefficients[
  "Latitude_abs", "Pr(>|t|)"
]

slope_nonnat <- summary(model_lat_nonnat)$coefficients[
  "Latitude_abs", "Estimate"
]

# Naturalized plants
p_nat <- summary(model_lat_nat)$coefficients[
  "Latitude_abs", "Pr(>|t|)"
]

slope_nat <- summary(model_lat_nat)$coefficients[
  "Latitude_abs", "Estimate"
]


# =============================================================================
# 9. Generate individual panels
# =============================================================================

# Native plants
pA <- plot_lmm_lat_panel(
  df_native,
  model_lat_native,
  "native",
  r2m_value = r2_native[1, "R2m"],
  r2c_value = r2_native[1, "R2c"],
  p_value = p_native,
  slope_value = slope_native
)

# Non-naturalized plants
pB <- plot_lmm_lat_panel(
  df_nonnat,
  model_lat_nonnat,
  "non-naturalized",
  r2m_value = r2_nonnat[1, "R2m"],
  r2c_value = r2_nonnat[1, "R2c"],
  p_value = p_nonnat,
  slope_value = slope_nonnat
)

# Naturalized plants
pC <- plot_lmm_lat_panel(
  df_nat,
  model_lat_nat,
  "naturalized",
  r2m_value = r2_nat[1, "R2m"],
  r2c_value = r2_nat[1, "R2c"],
  p_value = p_nat,
  slope_value = slope_nat
)


# =============================================================================
# 10. Combine and export figure panels
# =============================================================================

combined_plot_LMM <-
  pA +
  pB +
  pC +
  plot_layout(ncol = 3) +
  plot_annotation(
    tag_levels = list(c("C", "D", "E"))
  ) &
  theme(
    plot.tag = element_text(
      family = "serif",
      size = 14,
      face = "bold"
    )
  )

# Display the combined figure
print(combined_plot_LMM)

# Export the combined figure
ggexport(
  combined_plot_LMM,
  filename = "Output/LMM_latitude.png",
  width = 3600,
  height = 1200,
  res = 300
)

# Save the combined plot object
saveRDS(
  combined_plot_LMM,
  file = "Output/combined_plot_LMM.rds"
)

# Save individual panels for subsequent assembly of Figure 1
saveRDS(pA, file = "Output/plot_native_LMM.rds")
saveRDS(pB, file = "Output/plot_nonnat_LMM.rds")
saveRDS(pC, file = "Output/plot_nat_LMM.rds")