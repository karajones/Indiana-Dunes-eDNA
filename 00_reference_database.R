# NOTES ------------------------------------------------------------------------
# Used COIns v4: https://figshare.com/articles/dataset/COins_database/19130465
# Sent through pipeline to find on-target sequences for Jusino marker

# BOLD DNA Barcode Reference Library 27-JUN-2025: doi.org/10.5883/DP-BOLD_Public.27-Jun-2025

# Download hexapods and arachnids from NCBI: 
# txid6960 = Subphylum Hexapoda
# txid6854 = Class Arachnida
# excludes bees (already downloaded)
# esearch -db nuccore -query '"txid6960"[ORGN] OR "txid6854"[ORGN] AND mitochondrion[filter] AND ("CO1"[All fields] OR "COX1"[All fields] OR "CYTOCHROME"[All fields]) NOT "PREDICTED"[Title] NOT "UNVERIFIED"[Title] NOT "unclassified"[Title] NOT "environmental"[Title] NOT "scaffold"[Title] NOT "BOLD"[All Fields] NOT "sp."[All Fields] NOT "txid48719"[ORGN] NOT "txid7458"[ORGN] NOT "txid156309"[ORGN] NOT "txid77572"[ORGN] NOT "txid124286"[ORGN] NOT "txid156323"[ORGN] AND ("150"[SLEN] : "50000"[SLEN])' | efetch -format fasta > NCBI_hexapoda_and_arachnids_2025-07-07.fa

# Download potential contaminant genera from NCBI:
# Rattus (rat): txid10114
# Mus (mouse): txid10088
# Gallus (chicken): txid9030
# Sus (pig): txid9822
# Canis (dog): txid9611
# Felis (cat): txid9682
# Homo (human): txid9605
# Bos (cow): txid9903
# esearch -db nucleotide -query '"txid10114"[ORGN] OR "txid10088"[ORGN] OR "txid9030"[ORGN] OR "txid9822"[ORGN] OR "txid9611"[ORGN] OR "txid9682"[ORGN] OR "txid9605"[ORGN] OR "txid9903"[ORGN] AND "mitochondrion"[filter] AND ("CO1"[All Fields] OR "COX1"[All Fields] OR "COI"[All Fields]) AND ("200"[SLEN] : "1000"[SLEN]) NOT "UNVERIFIED"[All Fields]' | \
# efetch -format fasta > contaminant_seqs_CO1_NCBI_2025-07-08.fa

# Download Wolbachia endosymbiont sequences from NCBI:
# esearch -db nucleotide -query '"txid953"[ORGN] AND ("bacteria"[FILTER] AND "refseq"[FILTER] AND ("150"[SLEN] : "50000"[SLEN]))' | efetch -format fasta > wolbachia_seqs_CO1_NCBI_2025-07-08.fa

# Combine files together
# cat NCBI_hexapoda_and_arachnids_2025-07-07.fa contaminant_seqs_CO1_NCBI_2025-07-08.fa wolbachia_seqs_CO1_NCBI_2025-07-08.fa > combined_CO1_seqs_NCBI_2025-07-08.fa

library(tidyverse)
library(conflicted)

# Create a list of common ambiguous phrases in species names
ambiguous <- c(",",
               " aff ",
               " aff. ",
               " sp ",
               " cf ",
               " cf. ",
               " sp.",
               ".*[0-9].*",
               " x ")

# Process BOLD data ------------------------------------------------------------

# Import BOLD data
bold <- read.table(here::here("/Users/ksjones/Downloads/BOLD_Public.27-Jun-2025/BOLD_Public.27-Jun-2025.tsv"), sep = "\t", header = TRUE, fill = TRUE, quote = "")

# Clean and filter data
bold_clean <- bold %>%
  dplyr::filter(
    # remove bees (those will come from the beeDB)
    family != "Andrenidae", 
    family != "Apidae", 
    family != "Colletidae",
    family != "Megachilidae",
    family != "Colletidae",
    family != "Melittidae",
    # remove entries outside the US
    country_iso == "US",
    # remove entries with no sequence info
    !is.na(nuc), 
    nuc != "",
    # remove entries with no species info
    !is.na(species),
    species != "",
    species != "None",
    # remove species with ambiguous phrases in name
    str_detect(species, paste(ambiguous, collapse = '|'), negate = TRUE)
  ) %>%
  # remove unneeded columns (just keep accession, taxonomy, and sequence)
  dplyr::select("accession" = processid, kingdom, phylum, class, order, family, genus, species, "sequence" = nuc) %>%  
  dplyr::mutate(
    # remove gaps from sequences
    sequence = stringr::str_to_upper(stringr::str_remove_all(sequence, "-")),
    # remove leading/trailing Ns
    sequence = stringr::str_remove(sequence, "^N+"),
    length = str_length(sequence)
  ) %>%
  dplyr::filter(length > 150)

# There were 405,937 species-level BOLD accessions after initial filtering
write_csv(bold_clean, here::here("database/filtered_seqs_BOLD.csv"))

bold_clean <- read_csv(here::here("database/filtered_seqs_BOLD.csv")) %>%
  dplyr::select(-length)

# Process NCBI data ------------------------------------------------------------

# Import new NCBI data from fasta ----
ncbi_new <- Biostrings::readDNAStringSet("/Users/ksjones/Downloads/combined_CO1_seqs_NCBI_2025-07-08.fa", format="fasta")
ncbi_new_names <- names(ncbi_new) %>% 
  as.data.frame() %>%
  dplyr::rename("header" = ".")

# as data frame
ncbi <- as.data.frame(ncbi_new) %>%
  dplyr::bind_cols(ncbi_new_names) %>%
  # split accession (first value before space) into one column and description into another column
  tidyr::separate(header, into = "accession", sep = " ", extra = "drop") %>%
  dplyr::rename("sequence" = "x") %>%
  distinct(accession, .keep_all = TRUE)



# Get taxonomy data ------------------------------------------------------------
# Get accessions and taxids
accession <- ncbi$accession
taxaId <- taxonomizr::accessionToTaxa(accession,"/Users/ksjones/taxonomizr_database/accessionTaxa.sql")

# Get taxonomy and merge with sequences
ncbi_clean <- taxonomizr::getTaxonomy(taxaId,"/Users/ksjones/taxonomizr_database/accessionTaxa.sql",
                                      desiredTaxa = c("kingdom", "phylum", "class", "order", "family", "genus",
                                                      "species")) %>%
  as.data.frame() %>%
  bind_cols(as.data.frame(accession)) %>%
  bind_cols(as.data.frame(taxaId)) %>%
  left_join(ncbi, by = join_by(accession)) %>%
  # Remove species with ambiguity phrases
  dplyr::filter(str_detect(species, paste(ambiguous, collapse = '|'), negate = TRUE),
                !is.na(species),
                !is.na(kingdom)) %>%
  dplyr::select(accession, kingdom:species, sequence) %>%
  dplyr::mutate(kingdom = if_else(kingdom == "Metazoa", "Animalia", kingdom)) %>%
  bind_rows(bold_clean) %>%
  distinct()

# Export as fasta --------------------------------------------------------------
# create header
ncbi_fasta <- ncbi_clean %>%
  tidyr::unite(accession:species, col = "header", sep = ";") %>%
  dplyr::mutate(header = str_replace_all(header, " ", "_"))

# convert to DNAStringSet
ncbi_seqs <- Biostrings::DNAStringSet(ncbi_fasta$sequence)
names(ncbi_seqs) <- ncbi_fasta$header

# export
Biostrings::writeXStringSet(ncbi_seqs, here::here("database/ncbi_bold_seqs.fa"), append=FALSE, compress=FALSE, format="fasta")


# in silico PCR ----------------------------------------------------------------

# Look for primers in sequences ----------------------------------------------
## define primer sequences ----
primer_name <- "Jusino"
primer_gene <- "COX1"
forward_primer <- "GGTCAACAAATCATAAAGATATTGG"
reverse_primer <- "GGWACTAATCAATTTCCAAATCC"
expected_length <- 181

# get primer lengths
forward_primer_length <- str_count(forward_primer)
reverse_primer_length <- str_count(reverse_primer)
  
# get reverse complement of reverse primer (3' --> 5')
reverse_primer_reversecomp <- bioseq::as_dna(reverse_primer) %>%
  bioseq::seq_complement() %>%
  bioseq::seq_reverse()
  
# create dictionary of disambiguated sequences for forward and reverse primers
forward_primer_dictionary <- bioseq::seq_disambiguate_IUPAC(bioseq::as_dna(forward_primer)) %>%
  unlist() %>%
  as.data.frame() %>%
  dplyr::rename("forward_primer_disambiguated" = ".") %>%
  mutate(forward_primer = forward_primer)
  
reverse_primer_dictionary <- bioseq::seq_disambiguate_IUPAC(bioseq::as_dna(reverse_primer_reversecomp)) %>%
  unlist() %>%
  as.data.frame() %>%
  dplyr::rename("reverse_primer_disambiguated" = ".") %>%
  mutate(reverse_primer = reverse_primer_reversecomp)
  
# calculate min/max length (±20%)
min_length <- expected_length-(expected_length*0.2)
max_length <- expected_length+(expected_length*0.2)
  
# convert sequences to bioseq dna format
seqs <- bioseq::as_dna(ncbi_clean$sequence)
names(seqs) <- ncbi_clean$accession
  

# Extract amplicons using primer sequences ------------------------------------- 
# allows error in primers
# return without primer portion of sequence

# extract sequences using primers; allow 20% error in primers
seed_seqs <- 
  bioseq::seq_crop_pattern(
    seqs,
    forward_primer,
    reverse_primer_reversecomp,
    max_error_in = 0.2,
    max_error_out = 0.2,
    include_patterns = TRUE
    # remove sequences that don't have matches 
  ) %>% na.omit() %>%
  # convert to tibble
  bioseq::as_tibble.bioseq_dna() 

# if there were sequences extracted, then continue...
seed_seqs_with_primers <- seed_seqs %>%
  dplyr::rename(accession = label) %>%
  # extract primer sequences
  mutate(sequence_length = str_count(sequence),
         forward_primer_match = str_sub(sequence, 1, forward_primer_length),
         reverse_primer_match = str_sub(sequence, start = sequence_length-reverse_primer_length, end = sequence_length),
         length_without_primers = sequence_length-(forward_primer_length+reverse_primer_length)) %>%
  # join by dictionary and calculate number of errors in forward primer sequence
  fuzzyjoin::stringdist_full_join(forward_primer_dictionary, by = c("forward_primer_match" = "forward_primer_disambiguated"), 
                                  max_dist = forward_primer_length,
                                  ignore_case = TRUE,
                                  distance_col = "forward_primer_errors") %>%
  # keep only the matches with the lowest number of errors
  dplyr::arrange(forward_primer_errors) %>%
  dplyr::distinct(accession, .keep_all = TRUE) %>%
  # join by dictionary and calculate number of errors in forward reverse sequence
  # the stringdist call will throw an error if there are no sequences that pass the length filter
  fuzzyjoin::stringdist_full_join(reverse_primer_dictionary, by = c("reverse_primer_match" = "reverse_primer_disambiguated"), 
                                  max_dist = reverse_primer_length,
                                  ignore_case = TRUE,
                                  distance_col = "reverse_primer_errors") %>%
  dplyr::filter(length_without_primers > min_length,
                length_without_primers < max_length) %>%
  dplyr::arrange(reverse_primer_errors) %>%
  dplyr::distinct(accession, .keep_all = TRUE) %>%
  dplyr::mutate(sequence_without_primers = str_sub(sequence, 1+forward_primer_length, sequence_length-reverse_primer_length)) %>%
  dplyr::select(accession, sequence = sequence_without_primers, length = length_without_primers, forward_primer_match, forward_primer_errors, reverse_primer_match, reverse_primer_errors)

# write CSV of seed sequences
write_csv(seed_seqs_with_primers, here::here("database/seed_seqs_with_primers.csv"))

# BEGIN BLAST ------------------------------------------------

# convert to DNAStringSet
blast_seqs <- Biostrings::DNAStringSet(seed_seqs$sequence)
names(blast_seqs) <- seed_seqs$label

min_length <- expected_length-(expected_length*0.05)
max_length <- expected_length+(expected_length*0.05)

blast_db_path <- here::here("database/ncbi_bold_seqs.fa")
rBLAST::makeblastdb(file = blast_db_path, dbtype = "nucl")

## BLAST seeds against database -----------------------------------------------
      
# prep for blastn
blastn <- rBLAST::blast(db = blast_db_path, type = "blastn")
      
# run BLAST
blast_results <- predict(
  blastn,
  blast_seqs,
  BLAST_args = "-num_threads 10",
  custom_format = "qseqid sseqid sstart send length qcovs bitscore"
)

# remove duplicates
blast_results_filtered <- blast_results %>%
  # remove qseqid
  dplyr::select(-qseqid) %>%
  # sort by longest length
  # there may be duplicate entries and this will ensure only the longest are kept
  dplyr::arrange(desc(bitscore)) %>%
  # remove duplicate entries
  dplyr::distinct(sseqid, .keep_all = TRUE)


# Add taxonomy to sequences and save -----------------------------------------

# Begin loop: Check if there are results -------------------------------------------------


taxa_accessions <- blast_results_filtered %>%
  tidyr::separate(sseqid, into = c("accession"), sep = ";", extra = "drop") %>%
  dplyr::left_join(ncbi_clean, by = join_by(accession)) %>%
  #dplyr::left_join(seed_seqs, by = join_by(sseqid == label)) %>%
  dplyr::mutate(species = str_replace_all(species, "_", " ")) %>%
  # check for reversed sequences
  dplyr::mutate(start = dplyr::case_when(sstart > send ~ send, .default = sstart),
                end = dplyr::case_when(sstart > send ~ sstart, .default = send),
                reversed = dplyr::case_when(sstart > send ~ TRUE, .default = FALSE))

# write CSV of candidate sequences
write_csv(seed_seqs_with_primers, here::here("database/blast_results_unfiltered.csv"))


# Crop sequences by position ---------------------------------------------------

# initiate tibble for cropped sequences
cropped_sequences <- tibble::tibble(this_accession = character(), sequence = character())

# cropping progress bar
cli::cli_progress_bar("Cropping sequences",
                      type = "iterator",
                      total = nrow(taxa_accessions))

# extract sequence based on BLAST position
for (i in 1:nrow(taxa_accessions)) {
  cli::cli_progress_update()
  
  this_accession <- taxa_accessions[i, ]$accession
  this_sstart <- taxa_accessions[i, ]$start
  this_ssend <- taxa_accessions[i, ]$end
  this_seq <- taxa_accessions[i, ]$sequence
  
  sequence <- stringr::str_sub(this_seq, start = this_sstart, end = this_ssend)
  new_seq <- cbind(this_accession, sequence)
  cropped_sequences <- rbind(cropped_sequences, new_seq)
}

# merge cropped sequences with the rest of the data
sequence_database <- taxa_accessions %>%
  # remove uncropped sequence
  dplyr::select(-c(sequence, sstart, send, bitscore, qcovs)) %>%
  # add cropped sequence
  dplyr::left_join(cropped_sequences, by = join_by(accession == this_accession), relationship = "many-to-many") %>%
  dplyr::distinct() %>%
  dplyr::filter(length > min_length,
                length < max_length) 

# pull out sequences that need to be reversed
sequence_database_reversed <- sequence_database %>%
  dplyr::filter(reversed == TRUE)

# reverse complement sequences
reverse_seq <- bioseq::as_dna(sequence_database_reversed$sequence) %>%
  bioseq::seq_complement() %>%
  bioseq::seq_reverse() %>%
  tibble::as_tibble()

sequence_database_revcomp <- cbind(sequence_database_reversed, reverse_seq) %>%
  # remove old sequence
  dplyr::select(-sequence) %>%
  # rename new sequence column
  dplyr::rename("sequence" = value)

# Aquatic taxa to remove
rm_phylum <- c("Cnidaria", "Rhodophyta", "Heterokontophyta", "Porifera")
rm_class <- c("Bivalvia", "Actinopterygii", "Malacostraca", "Branchiopoda", "Thecostraca", "Polyplacophora", "Polychaeta", "Cephalopoda", "Hoplonemertea", "Elasmobranchii", "Copepoda")

# Import bee database
bees <- read_csv(here::here("database/beeDB_ANML.csv"))

# merge sequences back with data
sequence_database_fixed <- sequence_database %>%
  dplyr::filter(reversed == FALSE) %>%
  dplyr::bind_rows(sequence_database_revcomp) %>%
  # filter sequences from aquatic taxa
  dplyr::filter(!phylum %in% rm_phylum,
                !class %in% rm_class) %>%
  # add bees
  bind_rows(bees) %>%
  dplyr::mutate(primer_name = primer_name, gene = gene)

write_csv(sequence_database_fixed, here::here("database/blast_results_filtered.csv"))

cli::cli_alert_info(
  "There were {nrow(sequence_database_fixed)} candidate sequences for {primer_name} after filtering."
)

# Remove duplicates ------------------------------------------------------------
# identify duplicate sequences with same taxonomy
duplicate_sequences <- sequence_database_fixed %>%
  # identify all duplicates
  janitor::get_dupes(sequence, species)

duplicates_to_keep <- duplicate_sequences %>%
  # group identical sequences
  dplyr::group_by(sequence) %>%
  # select one sequence to represent each group of duplicates
  dplyr::slice_head(n = 1) %>%
  dplyr::ungroup() %>%
  # get vector of accessions
  dplyr::pull(accession)

duplicates_to_remove <- duplicate_sequences %>%
  # remove accessions to keep
  dplyr::filter(!accession %in% duplicates_to_keep) %>%
  dplyr::pull(accession)

# remove duplicates from database
sequence_database_dedup <- sequence_database_fixed %>%
  # filter duplicates
  dplyr::filter(!accession %in% duplicates_to_remove)


# Add sequence conflicts -----------------------------------------------------


# identify duplicate sequences with different taxonomy
sequence_conflicts <- sequence_database_dedup %>%
  janitor::get_dupes(sequence) %>%
  dplyr::group_by(sequence) %>%
  # create column with count of number of conflicts
  dplyr::mutate(species_count = dplyr::n_distinct(species, na.rm = TRUE),
                genus_count = dplyr::n_distinct(genus, na.rm = TRUE),
                family_count = dplyr::n_distinct(family, na.rm = TRUE)) %>%
  # identify highest taxonomic level of conflict
  dplyr::mutate(conflict_level = case_when(family_count > 1 ~ "family",
                                           genus_count > 1 ~ "genus",
                                           species_count > 1 ~ "species",
                                           .default = NA_character_)) %>%
  # combine names of conflicts into a single column
  # stri_remove_empty_na to remove empty strings and NAs
  # stri_unique to only list each conflict once
  dplyr::mutate(conflict_taxa = case_when(conflict_level == "species" ~ paste0(stringi::stri_remove_empty_na(stringi::stri_unique(species)), collapse = ", "),
                                          conflict_level == "genus" ~ paste0(stringi::stri_remove_empty_na(stringi::stri_unique(genus)), collapse = ", "),
                                          conflict_level == "family" ~ paste0(stringi::stri_remove_empty_na(stringi::stri_unique(family)), collapse = ", "),
                                          .default = NA_character_)) %>%
  dplyr::select(sequence, accession:species, conflict_count = dupe_count, conflict_level, conflict_taxa)

# add conflict flags to database
sequence_database_with_conflicts <- sequence_database_dedup %>%
  dplyr::left_join(sequence_conflicts) 

write_csv(sequence_database_with_conflicts, here::here("database/beeDB_ANML_sequence_database_with_insects.csv"))
sequence_database_with_conflicts <- read_csv(here::here("database/beeDB_ANML_sequence_database_with_insects.csv"))


# ------------------------------------------------------------------------------

# Create fasta file
fasta <- sequence_database_with_conflicts %>%
  # Create fasta header
  tidyr::unite(col = header, c(accession, kingdom, phylum, class, order, family, genus, species), sep = ";", remove = TRUE, na.rm = FALSE) %>%
  # Replace underscores with spaces
  dplyr::mutate(header = str_replace_all(header, " ", "_"))

# convert to DNAStringSet
seqs <- Biostrings::DNAStringSet(fasta$sequence)
names(seqs) <- fasta$header

Biostrings::writeXStringSet(seqs, here::here("database/beeDB_ANML_with_insects.fa"), append=FALSE, compress=FALSE, format="fasta")
Biostrings::writeXStringSet(seqs, "/Users/ksjones/Downloads/beeDB_ANML_with_insects.fa", append=FALSE, compress=FALSE, format="fasta")



