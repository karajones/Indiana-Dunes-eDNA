library(tidyverse)
library(phyloseq)

# Set environment --------------------------------------------------------------

# Set path to raw demultiplexed reads
path <- here::here("results")

# Suffix to add to output files
suffix <- "INDU"

# Import taxonomy

final_lca <- readr::read_tsv(paste0(path, "/lca_", suffix, ".tsv")) %>%
  # replace problematic bees
  mutate(species = if_else(ASV == "ASV019376:1ac9349df41a58c945200d4f79fcd918", 
                           "Bombus maculatus", species),
         species = if_else(str_detect(ASV, "ASV000180|ASV003234|ASV013498|ASV018251|ASV020233"), 
                           "Ceratina dupla/calcarata/strenua", species),
         species = if_else(str_detect(ASV, "ASV000733|ASV000822|ASV002175|ASV016564|ASV026209"), 
                           "Halictus ligatus/confusus", species),
         species = if_else(str_detect(ASV, "ASV000937|ASV010400|ASV011738|ASV014836"), 
                           "Lasioglossum weemsi/rozeni", species)) %>%
  # split ASV column
  separate(ASV, into = c("id", "ASV"), sep = ":", extra = "drop") %>%
  # remove accession column
  select(-c(accession, id))

# Grab ASV names from asv.tab to merge with taxa
taxa_all_ASVs <- as_tibble(rownames(asv.tab)) %>% 
  # rename columm to ASV so it matches lca
  dplyr::rename("ASV" = value) %>%
  # split ASV column
  separate(ASV, into = c("id", "ASV"), sep = ":", extra = "drop") %>%
  # join to LCA
  left_join(final_lca, by = "ASV") %>%
  # remove accession column
  select(-id) %>%
  select(ASV, kingdom:species)

otu_table <- asv.tab %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  # split ASV column
  separate(rowname, into = c("id", "ASV"), sep = ":", extra = "drop") %>%
  select(-id) %>%
  pivot_longer(-ASV, names_to = "sample", values_to = "abundance") %>%
  mutate(sample = str_replace(sample, "INDU", ""))

  
# import metadata
site_meta <- readr::read_csv(here::here("metadata/INDU_site_metadata.csv"))
meta <- readr::read_csv(here::here("metadata/INDU_metadata.csv")) %>%
  # split last three letters in sample column into a separate column named site_code
  mutate(site_code = if_else(str_detect(sample, "[A-Za-z]{3}$"), 
                             substr(sample, nchar(sample) - 2, nchar(sample)), 
                             NA_character_)) %>%
  # manually change value that has 0 instead of O
  mutate(site_code = if_else(str_detect(sample, "732-INDU202207140DE"), "ODE", site_code)) %>%
  mutate(site_code = if_else(site_code == "NTC", NA_character_, site_code)) %>%
  # merge sample and site metadata
  left_join(site_meta, by = join_by(site_code))

# join all data
INDU_data <- full_join(otu_table, taxa_all_ASVs, by = join_by(ASV)) %>%
  left_join(meta, by = join_by(sample)) %>%
  # fix sample with typo
  mutate(sample = if_else(str_detect(sample, "732-INDU202207140DE"), "732-INDU20220714ODE", sample),
         sample = if_else(str_detect(sample, "NTC"), "NTC", sample)) %>%
  dplyr::filter(abundance > 0)


# save phyloseq object and environment
save.image(paste0(path, "/", suffix, ".RData"))
  


