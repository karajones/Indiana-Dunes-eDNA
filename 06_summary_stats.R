# Set environment --------------------------------------------------------------
## load libraries ----
library(tidyverse)
library(conflicted)
library(here)

## load data ----
load(here::here("results/INDU.RData"))

## load metadata ----
site_meta <- readr::read_csv(here::here("metadata/INDU_site_metadata.csv"), show_col_types = FALSE) %>%
  select(site_code, habitat)

## load annotated taxa list
annotations <- read_tsv(here::here("results/taxa_list_annotated.tsv"), show_col_types = FALSE)


# Generate stats ---------------------------------------------------------------

## generate full species list ----
species_list <- INDU_clean %>%
  dplyr::filter(taxon != "Unclassified") %>%
  dplyr::mutate(sample_type = str_replace(sample_type, "Filter from flower processing", "Flower filter")) %>%
  dplyr::group_by(sample_name) %>%
  dplyr::mutate(total = sum(abundance)) %>%
  dplyr::group_by(order, family, genus, species, taxon) %>%
  dplyr::mutate(n_ASVs = n_distinct(ASV), 
                total_abundance = sum(abundance),
                n_samples = n_distinct(sample_name)) %>%
  # concatenate results (delimited by a comma) if they share taxa
  dplyr::summarise(
    across(everything(), ~ toString(na.omit(unique(.x)))), .groups = "drop") %>%
  left_join(annotations) %>%
  select(taxon, order:species, "common name":"detection notes", n_ASVs, n_samples, total_abundance, sample_type, site_code) %>%
  arrange(order, family, genus, species)

## save species list ----
write.table(species_list, here::here("results/INDU_species_list_annotated.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)


# match bees from survey dates to eDNA detections ------------------------------
# get dates of eDNA surveys ----
eDNA_dates <- INDU_bees %>%
  distinct(date) %>%
  pull()
# there are 43 eDNA collection dates

# import collection survey data ----
survey_data <- readr::read_tsv(here::here("metadata/bee_survey_2022.tsv"), show_col_types = FALSE) %>%
  # convert to date format
  mutate(date = lubridate::ymd(date)) %>%
  # make column for combined species
  mutate(species = survey_species) %>%
  # combine species groups to match eDNA
  mutate(species = ifelse(str_detect(species, 
                                            "Ceratina dupla|Ceratina calcarata|Ceratina strenua"), 
                                            "Ceratina dupla/calcarata/strenua", species),
         species = ifelse(str_detect(species, 
                                            "Halictus ligatus|Halictus confusus"), 
                                 "Halictus ligatus/confusus", species),
         species = ifelse(str_detect(species, 
                                            "Lasioglossum weemsi|Lasioglossum rozeni"), 
                                 "Lasioglossum weemsi/rozeni", species)) %>%
  # remove ambigous species
  mutate(species = ifelse(str_detect(species, "\\."), NA_character_, species),
         species = ifelse(str_detect(species, "\""), NA_character_, species)) %>%
  # change ambiguous species to genus
  #mutate(species = ifelse(str_detect(species, "\\."), str_split_i(species, " ", 1), species),
  #       species = ifelse(str_detect(species, "\""), str_split_i(species, " ", 1), species)) %>%
  # remove dates where eDNA surveys didn't take place
  filter(date %in% eDNA_dates,
         # remove rows with no bee species
         !is.na(survey_species),
         survey_species != "Non Bee",
         !is.na(species)) %>%
  # add column indicating data source
  mutate(detection_source = "visual")

## summarize bee detections ----
bee_detections <- INDU_bees %>%
  filter(!is.na(species)) %>%
  # add genus to species column if there's no species
  #mutate(species = ifelse(is.na(species), genus, species)) %>%
  select(ASV, date, species, site_code) %>%
  # add column indicating data source
  mutate(detection_source = "eDNA") %>%
  full_join(survey_data, relationship = "many-to-many") %>%
  # add habitat info
  left_join(site_meta) %>%
  dplyr::mutate(species = str_to_sentence(species),
                survey_species = str_to_sentence(species))

write_csv(bee_detections, here::here("results/INDU_bee_detections.csv"))

## summarize overlap between survey methods ----
bee_detections_summarized <- bee_detections %>%
  group_by(date, site_code, species, habitat) %>%
  dplyr::summarise(
    across(everything(), ~ toString(na.omit(unique(.x)))), .groups = "drop")

write_csv(bee_detections_summarized, here::here("results/INDU_eDNA_survey_overlap.csv"))


# plot bee detection comparison ------------------------------------------------

colors <- c("eDNA, visual" = "#f5d000", "visual" = "#4c4637", "eDNA" = "#b2ab99")
habitat_levels <- c("Forest", "Woodland", "Savanna", "Scrub", "Open")

## prepare plot data for bee detections ----
bee_detections_summary <- bee_detections_summarized %>%
  mutate(date = str_remove(date, "2022-")) %>%
  filter(!is.na(site_code)) %>%
  group_by(site_code, date, detection_source, habitat) %>%
  summarise(n_species = n_distinct(species), .groups = "drop") 

write_csv(bee_detections_summary, here::here("results/INDU_eDNA_survey_overlap_summary.csv"))


## plot bee detections summary ----
bee_detections_summary %>%
  ggplot(aes(x = as.factor(date), 
             y = n_species, 
             fill = detection_source)) + 
  geom_bar(position="stack", stat="identity", width = 0.9) +
  ggh4x::facet_nested(. ~ factor(habitat, levels = habitat_levels)+site_code, scales = "free", space = "free", nest_line = element_line(linetype = 1)) +
  scale_fill_manual(values = colors, 
                    name = "Bee species detected with ",
                    labels = c("eDNA only", "eDNA and netting/bowls", "netting/bowls only")) +
  xlab("Survey date") +
  ylab("Number of species") +
  scale_y_continuous(expand = c(0,0)) +
  theme_minimal() +
  theme(
    text = element_text(family = "Whitney", size = 12),
    axis.text = element_text(family = "Whitney", size = 10),
    legend.title = element_text(family = "Whitney", size = 10),
    axis.text.x.bottom = element_text(angle = 45, hjust = 1),
    axis.line = element_line(color = "gray80", linewidth = 0.2),
    axis.ticks.y = element_line(color = "gray80", linewidth = 0.2),
    panel.grid.major.y = element_line(linewidth = 0.2, linetype = 2, color = "gray80"),
    panel.grid.minor.y = element_line(linewidth = 0.2, linetype = 2, color = "gray80"),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "top",
    ggh4x.facet.nestline = element_line(colour = "#b2ab99")
    )
ggsave(here::here("results/bee_detection_plot.png"), height = 4, width = 15, dpi = 300, bg = "white")


# Bee species per survey -------------------------------------------------------

## import families for each genus ----
families <- read_tsv(here::here("metadata/INDU_family_genus.tsv"), show_col_types = FALSE)

## add families and fix formatting ----
bee_detections_survey <- bee_detections %>%
  filter(!is.na(site_code)) %>%
  mutate(genus = str_split_i(species, " ", 1)) %>%
  left_join(families) %>%
  group_by(detection_source, site_code) %>%
  mutate(max_surveys = max(n_distinct(date))) %>%
  group_by(species, detection_source, site_code) %>%
  mutate(n_surveys = (n_distinct(date))/max_surveys) %>%
  ungroup() %>%
  distinct(family, species, site_code, detection_source, n_surveys, max_surveys) %>%
  mutate(species = paste0("*", species, "*"),
         detection_source = paste0(detection_source, " survey"),
         family = ifelse(family == "Colletidae", "Collet.", family),
         site_code = paste0(site_code, "-", max_surveys))

# plot number of surveys where each species was detected ----
bee_detections_survey %>%
  ggplot(aes(
    x = site_code, 
    y = fct_rev(species))) +
  geom_tile(aes(fill = n_surveys), color = "white", linewidth = 0.2) +
  # facet by family/site 
  facet_grid(family~detection_source, scales = "free", space = "free", switch = "y") +
  xlab("") +
  ylab("") +
  scale_x_discrete(expand = c(0,0)) +
  scale_y_discrete(expand = c(0,0)) +
  scale_fill_gradientn(colours = c('#ffe458', '#e6b424', '#b98d00', '#8d6700', '#644300', '#422000'), name = "Proportion of surveys\nspecies was detected") +
  theme_minimal() +
  theme(
    text = element_text(family = "Whitney", size = 10),
    axis.text = element_markdown(family = "Whitney", size = 8),
    legend.title = element_text(family = "Whitney", size = 8, hjust = 0.5),
    legend.text = element_text(family = "Whitney", size = 8),
    strip.text = element_markdown(family = "Whitney", size = 10, margin = margin(1,0.5,0.5,1, unit = "mm")),
    axis.text.x.bottom = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    strip.placement = "outside",
    strip.background = element_rect(fill = "grey95", linewidth = 0),
    panel.grid.major.y = element_line(linewidth = 0.2, color = "grey95"),
    panel.grid.minor.y = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.x = element_line(linewidth = 0.2, color = "grey95"),
    legend.position = "right",
    legend.justification = "bottom"
  )
 
ggsave(here::here("results/bee_detections_survey.tif"), bg = "white", height = 12, width = 7, dpi = 300, units = "in")

