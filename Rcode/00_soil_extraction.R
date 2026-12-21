# =============================================================================
# 00_soil_extraction.R
#
# Description: Extraction and area-weighted aggregation of soil properties
#              from the Harmonized World Soil Database (HWSD v2.0)
#
# Outputs: Area-weighted soil properties for each sampling location
# =============================================================================


# =============================================================================
# 1. Load required packages
# =============================================================================

library(tidyverse)
library(terra)
library(sf)
library(dplyr)
library(readr)
library(readxl)

# Create the output directory
if (!dir.exists("Output")) {
  dir.create("Output")
}


# =============================================================================
# 2. Load the HWSD v2.0 raster
# =============================================================================

# Load the global raster of soil mapping units (SMUs)
hwsd_raster <- rast("HWSD2_RASTER/HWSD2.bil")

print(hwsd_raster)


# =============================================================================
# 3. Prepare soil attribute data
# =============================================================================

# Load the soil attribute table from HWSD v2.0
dlay <- read_xlsx("HWSD2_RASTER/HWSD2_LAYERS.xlsx")

# Replace negative values in numeric columns with missing values
dlay <- dlay %>%
  mutate(
    across(
      where(is.numeric),
      ~ replace(.x, .x < 0, NA)
    )
  )

# Extract soil properties from the surface soil layer
# (D1, 0-20 cm depth)
dlay_d1 <- dlay %>%
  filter(LAYER == "D1") %>%
  dplyr::select(
    HWSD2_SMU_ID,
    SEQUENCE,
    SHARE,
    AWC,
    PH_WATER,
    CN_RATIO,
    ORG_CARBON,
    TOTAL_N
  )


# =============================================================================
# 4. Prepare sampling coordinates
# =============================================================================

# Extract unique geographic coordinates from the leaf area dataset
wright.leafarea012geo <- read_csv(
  "Data/Global_leaf_size_data_20261221.csv",
  col_select = c(Latitude, Longitude),
  show_col_types = FALSE
) %>%
  distinct(Latitude, Longitude)

# Convert sampling coordinates into spatial point features
points_sf <- st_as_sf(
  wright.leafarea012geo,
  coords = c("Longitude", "Latitude"),
  crs = 4326,
  remove = FALSE
)

# Match the coordinate reference system of the HWSD raster
points_sf <- st_transform(
  points_sf,
  crs = terra::crs(hwsd_raster)
)


# =============================================================================
# 5. Identify soil mapping units for sampling locations
# =============================================================================

# Extract the corresponding soil mapping unit identifier
# for each sampling location
points_sf$HWSD2_SMU_ID <- terra::extract(
  hwsd_raster,
  vect(points_sf)
)[, 2]


# =============================================================================
# 6. Match soil mapping units with soil attributes
# =============================================================================

# Associate each soil mapping unit with its constituent soil types
# and their corresponding surface soil properties
ID_with_soil <- points_sf %>%
  st_drop_geometry() %>%
  distinct(HWSD2_SMU_ID) %>%
  left_join(
    dlay_d1,
    by = "HWSD2_SMU_ID"
  )


# =============================================================================
# 7. Calculate area-weighted soil properties
# =============================================================================

# Calculate area-weighted means of soil properties using the
# relative area proportion (SHARE) of each soil type within an SMU
soil_weighted <- ID_with_soil %>%
  distinct() %>%
  group_by(HWSD2_SMU_ID) %>%
  summarise(
    # Available water capacity
    AWC = weighted.mean(
      AWC, SHARE, na.rm = TRUE
    ),
    
    # Soil pH
    PH_WATER = weighted.mean(
      PH_WATER, SHARE, na.rm = TRUE
    ),
    
    # Soil carbon-to-nitrogen ratio
    CN_RATIO = weighted.mean(
      CN_RATIO, SHARE, na.rm = TRUE
    ),
    
    # Soil organic carbon
    ORG_CARBON = weighted.mean(
      ORG_CARBON, SHARE, na.rm = TRUE
    ),
    
    # Total soil nitrogen
    TOTAL_N = weighted.mean(
      TOTAL_N, SHARE, na.rm = TRUE
    ),
    
    .groups = "drop"
  )


# =============================================================================
# 8. Assign soil properties to sampling locations
# =============================================================================

# Match area-weighted soil properties to sampling locations
# using soil mapping unit identifiers
final_data <- points_sf %>%
  st_drop_geometry() %>%
  left_join(
    soil_weighted,
    by = "HWSD2_SMU_ID"
  )


# =============================================================================
# 9. Export soil extraction results
# =============================================================================

# Export area-weighted soil properties for unique sampling locations
write_csv(
  final_data,
  "Output/HWSD2_weighted_D1_only.csv"
)