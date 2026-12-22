# Global leaf-size patterns are consistent across native and alien plants

Tian Tian, Ying Wang, Min Tang, Fei-Hai Yu, Bi-Cheng Dong, Mark van Kleunen

## Overview

This repository contains the processed data, R scripts and analysis outputs supporting the manuscript “Global leaf-size patterns are consistent across native and alien plants”.

## Data

The `Data/` directory contains the following files.

| File | Description |
| --- | --- |
| `Global_leaf_size_data_20261221.csv` | Processed dataset containing leaf area, taxonomic information, geographic coordinates, invasion status, climatic variables and soil properties. |
| `Global_leaf_size_phylogeny_20261221.tre` | Phylogenetic tree of 6,282 vascular plant species in Newick format. |
| `Global_leaf_size_graft_status_20261221.csv` | Species grafting status and phylogenetic tip information. |

Invasion status is encoded in the variable `alien.status`.

| Code | Plant group | Records | Species | Sampling plots |
| --- | --- | ---: | ---: | ---: |
| 0 | Native | 10,446 | 5,819 | 634 |
| 1 | Non-naturalized | 650 | 462 | 248 |
| 2 | Naturalized | 161 | 133 | 48 |
|  | **Total** | **11,257** | **6,282** | **639** |

Invasion status was determined at the regional level. A species may belong to different plant groups across regions, and a sampling plot may contain multiple plant groups.

Leaf area (cm²) was natural-log transformed, and all environmental predictors were standardized prior to model fitting.

## Software and packages

All analyses were conducted using R version 4.6.0.

The following R packages are required to reproduce the analyses.

```r
packages <- c(
  "tidyverse", "readr", "tibble", "dplyr", "tidyr", "stringr",
  "ggplot2", "patchwork", "ggpubr", "ggthemes", "GGally",
  "multcompView", "sf", "rnaturalearth", "rnaturalearthdata",
  "ggforce", "scatterpie", "lme4", "lmerTest", "MuMIn",
  "car", "performance", "glmm.hp", "broom.mixed",
  "ggeffects", "ape", "phytools", "geiger", "nlme",
  "phyr", "rr2"
)

missing_packages <- setdiff(packages, rownames(installed.packages()))

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}
```

## R scripts

The `Rcode/` directory contains the following scripts.

| Script | Description | Corresponding figures and tables |
| --- | --- | --- |
| `00_phylogeny.R` | Reconstruct the phylogenetic tree. | — |
| `00_soil_extraction.R` | Extract and aggregate soil properties from HWSD v2.0. | — |
| `01_latitude.R` | Examine relationships between leaf area and absolute latitude. | Fig. 1c–e, Supplementary Table 1 |
| `02_map.R` | Map global sampling locations and assemble Fig. 1. | Fig. 1 |
| `03_correlations.R` | Calculate Pearson correlations among absolute latitude and environmental variables. | Supplementary Fig. 1 |
| `04_boxplots.R` | Compare environmental conditions among plant groups using one-way ANOVA and Student–Newman–Keuls tests. | Supplementary Fig. 2 |
| `05_selection.R` | Perform predictor selection, multicollinearity assessment and hierarchical partitioning. | Supplementary Table 2 |
| `06_interactions.R` | Test interactions between plant group and environmental predictors. | Supplementary Table 3 |
| `07_native.R` | Fit LMMs and PGLMMs for native species. | Table 1A, Fig. 2, Supplementary Table 4A |
| `08_non_naturalized.R` | Fit LMMs and PGLMMs for non-naturalized species. | Table 1B, Fig. 2, Supplementary Table 4B |
| `09_naturalized.R` | Fit LMMs and PGLMMs for naturalized species. | Table 1C, Fig. 2, Supplementary Table 4C |
| `10_native_shared_non_naturalized.R` | Analyze native species in plots shared with non-naturalized species. | Table 2A, Fig. 3, Supplementary Table 5A |
| `11_native_shared_naturalized.R` | Analyze native species in plots shared with naturalized species. | Table 2B, Fig. 3, Supplementary Table 5B |
| `12_figure2.R` | Assemble Fig. 2. | Fig. 2 |
| `13_figure3.R` | Assemble Fig. 3. | Fig. 3 |

## Running the analyses

1. Download or clone this repository and set the R working directory to the repository root.
2. Install the required R packages.
3. Run scripts `01_latitude.R` through `13_figure3.R` in numerical order.

All outputs are saved in the `Output/` directory. Retain intermediate files until all figures have been generated.

The two scripts beginning with `00_` are optional because the processed dataset and phylogenetic tree are provided.

- `00_phylogeny.R` requires `rtrees` (v1.0.4) and `megatrees` (v0.1.4) to reconstruct the original phylogeny.
- `00_soil_extraction.R` requires `terra`, `readxl` and the original HWSD v2.0 raster and soil attribute files.

## Data sources

- **Leaf area, sampling locations and climatic data**  
  Wright et al. (2017). Global climatic drivers of leaf size. *Science*.  
  DOI: `10.1126/science.aal4760`

- **Taxonomic information and invasion status**  
  World Checklist of Vascular Plants (WCVP), version 12.  
  DOI: `10.34885/jdh2-dr22`  
  Plants of the World Online (POWO).  
  URL: `https://powo.science.kew.org/`  
  Global Naturalized Alien Flora (GloNAF), version 2.0.  
  DOI: `10.1002/ecy.70245`

- **Soil properties**  
  FAO and IIASA (2023). Harmonized World Soil Database (HWSD), version 2.0.  
  DOI: `10.4060/cc3823en`

- **Phylogenetic data**  
  Smith and Brown (2018).  
  DOI: `10.1002/ajb2.1019`

- **Map boundaries**  
  Natural Earth.  
  URL: `https://www.naturalearthdata.com/`

## Citation

Please cite the associated manuscript and original data sources when using the data and scripts provided in this repository. Third-party data are subject to their respective terms of use.
