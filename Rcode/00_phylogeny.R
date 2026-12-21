# =============================================================================
# 00_phylogeny.R
#
# Description: Reconstruction of the phylogenetic tree for all plant species
#              included in the study using the backbone phylogeny of
#              Smith and Brown (2018)
#
# Outputs: Phylogenetic tree, species grafting status and unmatched species
# =============================================================================


# =============================================================================
# 1. Load required packages
# =============================================================================

library(readr)
library(dplyr)
library(stringr)
library(ape)
library(rtrees)

# Package versions used for phylogenetic reconstruction:
# rtrees version 1.0.4
# megatrees version 0.1.4

# Check package versions to ensure reproducibility
if (as.character(packageVersion("rtrees")) != "1.0.4" ||
    as.character(packageVersion("megatrees")) != "0.1.4") {
  warning(
    "The original phylogeny was reconstructed using rtrees v1.0.4 ",
    "and megatrees v0.1.4. Other versions may produce different results."
  )
}

# Define the output directory
results_path <- "Output/rebuilt_tree"

# Create the output directory
if (!dir.exists(results_path)) {
  dir.create(results_path, recursive = TRUE)
}


# =============================================================================
# 2. Data preparation
# =============================================================================

# Load the processed leaf area dataset
leaf_data <- read_csv(
  "Data/Global_leaf_size_data_20261221.csv",
  show_col_types = FALSE
)

# Extract unique species identifiers, accepted scientific names
# and family names for phylogenetic reconstruction
species_list <- leaf_data %>%
  distinct(
    accepted_plant_name_id,
    taxon_name,
    Family
  )


# =============================================================================
# 3. Standardize species names
# =============================================================================

# Replace spaces with underscores to ensure consistency between
# species names and phylogenetic tip labels
species_list <- species_list %>%
  mutate(
    species = str_replace_all(taxon_name, " ", "_")
  ) %>%
  rename(
    family = Family
  ) %>%
  distinct(
    species,
    accepted_plant_name_id,
    family
  )


# =============================================================================
# 4. Harmonize family names with the backbone phylogeny
# =============================================================================

# Harmonize family names between the taxonomic dataset and the
# backbone phylogeny to facilitate phylogenetic matching and grafting
family_map <- c(
  "Xanthorrhoeaceae" = "Asphodelaceae",
  "Adiantaceae"      = "Pteridaceae",
  "Erythropalaceae"  = "Olacaceae",
  "Strombosiaceae"   = "Olacaceae",
  "Octoknemaceae"    = "Olacaceae",
  "Coulaceae"        = "Olacaceae",
  "Ximeniaceae"      = "Olacaceae",
  "Aptandraceae"     = "Olacaceae",
  "Amphorogynaceae"  = "Santalaceae",
  "Thesiaceae"       = "Santalaceae",
  "Cervantesiaceae"  = "Santalaceae",
  "Comandraceae"     = "Santalaceae"
)

# Apply the family name mapping
species_list <- species_list %>%
  mutate(
    family = if_else(
      family %in% names(family_map),
      family_map[family],
      family
    )
  )


# =============================================================================
# 5. Reconstruct the phylogenetic tree
# =============================================================================

# Match species to the backbone phylogeny of Smith and Brown (2018)
# Species absent from the backbone are grafted as polytomies at
# the basal nodes of their corresponding genera or families
checklist_tree <- get_tree(
  sp_list = species_list,
  taxon = "plant",
  scenario = "at_basal_node",
  show_grafted = FALSE
)

# Export the reconstructed phylogenetic tree in Newick format
write.tree(
  checklist_tree,
  file.path(
    results_path,
    "Global_leaf_size_phylogeny_20261221.tre"
  )
)


# =============================================================================
# 6. Extract species grafting status
# =============================================================================

# Load the reconstructed phylogenetic tree
phylo_tree <- read.tree(
  file.path(
    results_path,
    "Global_leaf_size_phylogeny_20261221.tre"
  )
)

# Extract phylogenetic tip labels and their corresponding order
phylo_tree_df <- data.frame(
  tip_label = phylo_tree$tip.label,
  tip_order = seq_along(phylo_tree$tip.label)
)

# Match grafting information to the order of phylogenetic tips
checklist_graft_status <- checklist_tree$graft_status %>%
  left_join(
    phylo_tree_df,
    by = "tip_label"
  ) %>%
  arrange(tip_order)

# Export species grafting status
write_csv(
  checklist_graft_status,
  file.path(
    results_path,
    "Global_leaf_size_graft_status_20261221.csv"
  )
)


# =============================================================================
# 7. Assess phylogenetic coverage
# =============================================================================

# Extract all unique species from the input dataset
all_species <- unique(species_list$species)

# Extract species represented in the reconstructed phylogeny
tree_species <- phylo_tree$tip.label

# Identify matched and unmatched species
matched_species <- intersect(all_species, tree_species)

unmatched_species <- setdiff(all_species, tree_species)

# Summarize phylogenetic coverage
cat(
  "Total number of species in the dataset:",
  length(all_species), "\n"
)

cat(
  "Number of species represented in the phylogeny:",
  length(matched_species), "\n"
)

cat(
  "Number of unmatched species:",
  length(unmatched_species), "\n"
)

cat(
  "Phylogenetic coverage:",
  round(length(matched_species) / length(all_species) * 100, 2),
  "%\n"
)

# Export the list of unmatched species
write_csv(
  data.frame(
    Unmatched_species = unmatched_species
  ),
  file.path(
    results_path,
    "Global_leaf_size_unmatched_species_20261221.csv"
  )
)


# =============================================================================
# 8. Identify species grafted at the genus and family levels
# =============================================================================

# Combine grafting status with the original taxonomic information
graft_details <- checklist_graft_status %>%
  left_join(
    leaf_data %>%
      transmute(
        species = str_replace_all(taxon_name, " ", "_"),
        taxon_name,
        original_family = Family
      ) %>%
      distinct(),
    by = "species"
  ) %>%
  mutate(
    genus = sub("_.*$", "", species)
  )

# Identify species grafted at the family level
family_species <- graft_details %>%
  filter(status == "grafted at family level") %>%
  arrange(original_family, genus, species)

# Identify species grafted at the genus level
genus_species <- graft_details %>%
  filter(status == "grafted at genus level") %>%
  arrange(original_family, genus, species)

# Identify species already represented in the backbone phylogeny
# The original status label returned by rtrees is retained
existing_species <- graft_details %>%
  filter(status == "exisiting species in the megatree") %>%
  arrange(original_family, genus, species)


# =============================================================================
# 9. Summarize species grafting status
# =============================================================================

# Calculate the number and percentage of species in each grafting
# category using the original grafting status table to avoid
# duplicate counts following the taxonomic join
graft_summary <- checklist_graft_status %>%
  distinct(species, status) %>%
  count(status, name = "n_species") %>%
  mutate(
    category = case_when(
      status == "grafted at family level" ~
        "Grafted at the family level",
      
      status == "grafted at genus level" ~
        "Grafted at the genus level",
      
      status == "exisiting species in the megatree" ~
        "Present in the backbone phylogeny",
      
      TRUE ~ status
    ),
    
    # Calculate percentages relative to the total number of species
    percent = round(n_species / length(all_species) * 100, 1)
  ) %>%
  select(category, n_species, percent, status)

# Display the summary of phylogenetic grafting
print(graft_summary)