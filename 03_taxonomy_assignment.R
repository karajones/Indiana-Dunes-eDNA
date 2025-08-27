
# Load libraries
library(tidyverse) # data wrangling
library(rBLAST) # run BLAST within R
library(taxonomizr) # NCBI taxonomy database functions

# Set environment --------------------------------------------------------------

# Set path to raw demultiplexed reads
path <- here::here("results")

# Suffix to add to output files
suffix <- "INDU_98ident"

# Bees -------------------------------------------------------------------------

in_bees <- readr::read_lines(here::here("metadata/indiana_bees.txt")) %>%
  unique()
species_list <- readr::read_csv("/Users/ksjones/Library/CloudStorage/OneDrive-DOI/Documents/beeDB_updated/species_lists/corrected_species_list_ITIS.csv")

species_filtered <- species_list %>%
  filter(species_synonym %in% in_bees) %>%
  distinct(species_final) %>% 
  pull()

#species_missing <- species_filtered %>% pull(species_final)
#in_bees[!in_bees %in% species_missing]

bee_db <- readr::read_tsv("/Users/ksjones/Library/CloudStorage/OneDrive-DOI/Documents/beeDB_updated/results/final_beeDB.tsv") %>%
  filter(
    primer == "ANML",
    species %in% species_filtered
  )

bee_db_indiana <- species_filtered %>%
  distinct(species_final) %>%
  rename("species" = species_final) %>%
  left_join(bee_db) %>%
  group_by(species) %>%
  mutate(n_sequences = n_distinct(sequence, na.rm = TRUE)) %>%
  dplyr::summarise(
    across(everything(), ~ toString(na.omit(unique(.x)))), .groups = "drop") %>%
  select(family, genus, species, conflict_taxa, n_sequences)

write_tsv(bee_db_indiana, here::here("results/bee_db_indiana.tsv"))

# BLAST ASVs against reference database-----------------------------------------

# Define BLAST settings
blastn <- rBLAST::blast(db = here::here("database/beeDB_ANML_with_insects.fa"), type = "blastn")

# Load ASV fasta
#ASVs <- Biostrings::readDNAStringSet(paste0(path, "/ASVs_", suffix,".fasta"), format="fasta", use.names = TRUE)

# Run BLAST
blast_results <- predict(blastn, ASVs, 
                         BLAST_args = "-perc_identity 90 -qcov_hsp_perc 90 -max_target_seqs 200 -num_threads 6",
                         custom_format = "qseqid sseqid pident length qcovs mismatch gapopen evalue bitscore")


# Import and clean BLAST results -----------------------------------------------
# Set column names
col_names <- c("ASV" = "qseqid",
               "accession" = "sseqid1",
               "kingdom" = "sseqid2",
               "phylum" = "sseqid3",
               "class" = "sseqid4",
               "order" = "sseqid5",
               "family" = "sseqid6",
               "genus" = "sseqid7",
               "species" = "sseqid8",
               "pident" = "pident",
               "length" = "length",
               "qcovs" = "qcovs",
               "mismatch" = "mismatch",
               "gapopen" = "gapopen",
               "evalue" = "evalue",
               "bitscore" = "bitscore")




blast_clean <- blast_results %>% 
  # Separate taxonomy from reference sequences into separate columns using delimiter (semi-colon)
  separate_wider_delim(sseqid, delim = ";", names_sep = "", too_few = "align_start") %>%
  # Set column names
  dplyr::rename(all_of(col_names)) %>%
  # Replace underscores with spaces
  mutate(species = stringr::str_replace_all(species, "_", " ")) %>%
  # Set species as NA if missing
  mutate(species = case_when(stringr::str_detect(species, " ") == FALSE ~ NA_character_,
                             stringr::str_detect(species, "NA") ~ NA_character_,
                             .default = species)) %>%
  # Change the columns that are numbers to numeric
  # otherwise the filtering below will not work correctly
  mutate_at(c("pident", "length", "qcovs", "mismatch", "gapopen", "evalue", "bitscore"), as.numeric)

write_tsv(blast_clean, here::here(paste0(path,"/blast_results_", suffix,".tsv")))


# Species ----------------------------------------------------------------------
# Subset out species to apply more stringent settings
possible_species <- blast_clean %>%
  # Return only matches that are identified to species level with at least 99% identity and 90% coverage
  dplyr::filter(!is.na(species) & pident >= 99 & qcovs >= 90 & bitscore > 100) %>%
  # Filter matches that deviate >5% from max bitscore
  dplyr::group_by(ASV) %>%
  dplyr::filter(bitscore > max(bitscore)-(max(bitscore)*0.05)) %>%
  ungroup()

# Return list of species with multiple "good" hits
problematic_species <- possible_species %>%
  #filter(family %in% c("Halictidae", "Apidae", "Megachilidae")) %>%
  dplyr::group_by(ASV) %>%
  # Return only hits that have two different species per ASV
  dplyr::distinct(species, .keep_all = TRUE) %>%
  # Return ONLY ASVs that have multiple "best" blast hits
  dplyr::filter(n()>1) 

write_tsv(problematic_species, paste0(here::here(), "/results/problematic_matches_", suffix,".tsv"))


# Not species ------------------------------------------------------------------
# ! this breaks if there is nothing that matches !
not_species <- blast_clean %>%
  # Remove species-level matches (dealt with above)
  dplyr::filter(!ASV %in% unique(possible_species$ASV)) %>%
  # Return only matches that are identified to species level with at least 90% identity and 90% coverage
  dplyr::filter(pident >= 90 & qcovs >= 90 & bitscore > 100) %>%
  # Filter only bitscores within 5% of the maximum bitscore for each ASV
  dplyr::group_by(ASV) %>%
  dplyr::filter(bitscore > max(bitscore)-(max(bitscore)*0.05)) %>%
  dplyr::ungroup() %>%
  # Remove species column to limit taxonomic assignments to max genus level
  dplyr::select(-species)


# LCA --------------------------------------------------------------------------
# Combine possible_species and not_species for LCA
final <- dplyr::bind_rows(possible_species, not_species) %>%
  dplyr::select(ASV, accession, kingdom, phylum, class, order, family, genus, species)

# Run LCA function
final_lca <- aggregate(
  # Ignore first two columns (ASV and Accession)
  final[, 3:ncol(final)], 
  # Apply function per ASV
  by = list(ASV = final$ASV), 
  FUN = function(taxonomy_levels) {
    # Return taxonomy columns, reduced to the taxonomic level where they all share the same value
    lca <- Reduce(base::intersect, taxonomy_levels)
    # Otherwise return NA
    return(ifelse(length(lca) == 0, NA, paste(lca, collapse = NULL))) 
  }
)

# Aggregate the second column (Accession) using a comma as a delimiter
# this returns all accessions that were used in the LCA for each ASV
accession_column <- aggregate(
  final[, 2], 
  by = list(ASV = final$ASV), 
  FUN = function(info_values) {
    paste(unique(info_values), collapse = ",")
  }
)

# Rename the first column back to ASV and clean up
lca_clean <- left_join(final_lca, accession_column, by = "ASV") %>%
  # Replace stray "NA"s with true NA character
  mutate(species = str_replace(species, "NA", NA_character_),
         genus = str_replace(genus, "NA", NA_character_),
         family = str_replace(family, "NA", NA_character_),
         class = str_replace(class, "NA", NA_character_),
         order = str_replace(order, "NA", NA_character_),
         phylum = str_replace(phylum, "NA", NA_character_),
         kingdom = str_replace(kingdom, "NA", NA_character_),
         accession = str_replace(accession, "NA", NA_character_)
         ) %>%
  # Remove any duplicate values
  distinct() %>%
  arrange(kingdom, phylum, class, order, family, genus, species)

lca_join <- lca_clean %>%
  filter(family %in% c("Halictidae", "Apidae", "Megachilidae","Colletidae")) %>%
  left_join(bee_db)

write_tsv(lca_join, paste0(path, "/lca_", suffix, ".tsv"))


# Output taxa list
final_taxa_list <- lca_clean %>%
  select(kingdom, phylum, class, order, family, genus, species) %>%
  dplyr::distinct(.keep_all = FALSE) %>%
  arrange(kingdom, phylum, class, order, family, genus, species) %>%
  drop_na(kingdom) %>%
  mutate(taxon = case_when(!is.na(species) ~ species,
                           is.na(species) & !is.na(genus) ~ paste0(genus, " sp."),
                           is.na(genus) & !is.na(family) ~ paste0("Family ", family),
                           is.na(family) & !is.na(order) ~ paste0("Order ", order),
                           is.na(order) & !is.na(class) ~ paste0("Class ", class),
                           is.na(class) & !is.na(phylum) ~ paste0("Phylum ", phylum),
                           is.na(phylum) & !is.na(kingdom) ~ paste0("Kingdom ", kingdom)
  ))

final_taxa_bees <- final_taxa_list %>%
  filter(family %in% c("Halictidae", "Apidae", "Megachilidae","Colletidae")) %>%
  filter(!is.na(species)) %>%
  distinct(genus, species)




write_tsv(final_taxa_list, paste0(path, "/taxa_list_", suffix,".tsv"))

# Save data
save.image(paste0(path, "/", suffix, ".RData"))


