library(tidyverse)
library(ggtext)
library(conflicted)
conflicts_prefer(dplyr::filter)

# get ASVs from blanks ---------------------------------------------------------

## no template controls (NTCs) ----
ntc_blanks <- INDU_data %>%
  dplyr::filter(sample == "NTC") %>%
  pull(ASV) %>%
  unique()
# 
# # extraction blanks
# extraction_blanks <- INDU_data %>%
#   dplyr::filter(is.na(sample_type)) %>%
#   pull(OTU) %>%
#   unique()

# Remove contaminants from data ------------------------------------------------

INDU_clean <- INDU_data %>%
  # remove ASVs in NTC
  dplyr::filter(!ASV %in% ntc_blanks) %>%
  # remove non-arthropods
  dplyr::filter(is.na(phylum) | phylum != "Chordata") %>%
  mutate(taxon = case_when(!is.na(species) ~ species,
                           is.na(species) & !is.na(genus) ~ paste0(genus, " sp."),
                           is.na(genus) & !is.na(family) ~ paste0("Family ", family),
                           is.na(family) & !is.na(order) ~ paste0("Order ", order),
                           is.na(order) & !is.na(class) ~ paste0("Class ", class),
                           is.na(class) & !is.na(phylum) ~ paste0("Phylum ", phylum),
                           is.na(phylum) & !is.na(kingdom) ~ paste0("Kingdom ", kingdom),
                           is.na(kingdom) ~ "Unclassified"
  )) %>%
  # FIX DATES
  # split sample column into columns
  separate_wider_delim(sample, delim = "-", names = c("sample_num", "date"), cols_remove = FALSE) %>%
  # remove all letters from date column
  mutate(date = str_replace_all(date, "[^0-9]", "")) %>%
  # add hyphen delimiter before the last two digits
  mutate(date = str_replace(date, "(\\d{2})$", "-\\1")) %>%
  # add hyphen delimiter after the first four digits
  mutate(date = str_replace(date, "(\\d{4})", "\\1-")) %>%
  mutate(date = ifelse(str_detect(date, "2022-005-19"), "2022-05-19", date),
         date = ifelse(date == "2022--21", "2022-06-21", date)) %>%
  # convert to date
  mutate(date = lubridate::ymd(date))

write_tsv(INDU_clean, here::here("results/INDU_full_data.tsv"))
  

# INDU_clean currently has not had ASVs from extraction blanks removed
INDU_bees <- INDU_clean %>%
  dplyr::filter(family %in% c("Halictidae", "Apidae", "Megachilidae","Colletidae"))







