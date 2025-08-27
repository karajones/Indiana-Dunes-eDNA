# load libraries
library(dada2)
library(Biostrings)
library(tidyverse)
library(conflicted)
library(patchwork)

# Modified from: https://benjjneb.github.io/dada2/tutorial.html

suffix <- "INDU"
path <- here::here("results")

# Importing reads ----

# Forward and reverse fastq filenames
fnFs <- sort(list.files(here::here("clean"), pattern="_R1.clean.fq.gz", full.names = TRUE))
fnRs <- sort(list.files(here::here("clean"), pattern="_R2.clean.fq.gz", full.names = TRUE))

# return sample names without _R1/_R2 or fastq.gz
# this assumes sample names do NOT have an underscore in them!
sample.names <- str_split_i(basename(fnFs), "_", 1)

# Filter and trim ----

# Create subdirectory named filtered and place files in that directory
filtFs <- file.path(here::here("filtered"), paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(here::here("filtered"), paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, maxEE=c(2,2), maxN=0, truncLen=120, rm.phix=TRUE, compress=TRUE, multithread=TRUE)
# remove files with zero reads (otherwise they will cause an error during the inference step)
filtFs <- filtFs[file.exists(filtFs)]
filtRs <- filtRs[file.exists(filtRs)]


filtFs <- file.path("/Users/ksjones/Desktop/filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path("/Users/ksjones/Desktop/filtered", paste0(sample.names, "_R_filt.fastq.gz"))
# Learn error rates ----
# machine learning of error rates in the data set (this may take a little while...)

binnedQs <- c(2, 12, 24, 40) # NextSeq quality score bins
binnedQualErrfun <- makeBinnedQualErrfun(binnedQs)
errF_binned <- learnErrors(filtFs, errorEstimationFunction=binnedQualErrfun, multithread = TRUE, randomize = TRUE, nbases = 2e+9, MAX_CONSIST = 20, verbose = TRUE)
# converged after 13 rounds
errR_binned <- learnErrors(filtRs, errorEstimationFunction=binnedQualErrfun, multithread = TRUE, randomize = TRUE, nbases = 2e+9, MAX_CONSIST = 20, verbose = TRUE)
# converged after  8  rounds

#errF <- learnErrors(filtFs, multithread=TRUE, randomize = TRUE, nbases = 2e+9, MAX_CONSIST = 20, verbose = TRUE)
#errR <- learnErrors(filtRs, multithread=TRUE, randomize = TRUE, nbases = 2e+9, MAX_CONSIST = 20, verbose = TRUE)

# plot errors
plotF <- plotErrors(errF_binned, err_in = TRUE) +
  labs(title = "Forward reads")
plotR <- plotErrors(errR_binned, err_in = TRUE) + 
  theme(axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.y = element_blank()) +
  labs(title = "Reverse reads")
plotF + plotR
ggsave(here::here("results/plotErrors.svg"), height = 6, width = 10, units = "in", dpi = 300)

# pseudo-pooling
dadaFs <- dada(filtFs, err = errF_binned, multithread = TRUE, pool = "pseudo")
dadaRs <- dada(filtRs, err = errR_binned, multithread = TRUE, pool = "pseudo")

# Merge paired reads ----
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, trimOverhang = TRUE, verbose=TRUE)

# make a sequence table from merged reads
seqtab <- makeSequenceTable(mergers)

# Remove chimeric sequences
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)

###

expected_length <- 181
min_length <- round(expected_length*0.9,0)
max_length <- round(expected_length*1.1,0)
seqtab.filtered <- seqtab.nochim[,nchar(colnames(seqtab.nochim)) %in% min_length:max_length]

# Make read stats table --------------------------------------------------------

getN <- function(x) sum(dada2::getUniques(x))

# Prepare data frames with statistics for merging
filtered <- as.data.frame(out) %>%
  tibble::rownames_to_column() %>%
  dplyr::mutate(rowname = str_replace(rowname, "_R1.clean.fq.gz", "")) %>%
  dplyr::rename("input" = "reads.in", "filtered" = "reads.out")

denoisedF <- as.data.frame(sapply(dadaFs, getN)) %>%
  tibble::rownames_to_column() %>%
  dplyr::rename("denoisedF" = "sapply(dadaFs, getN)") %>%
  mutate(rowname = paste0(str_split_i(rowname, "_", 1)))

denoisedR <- as.data.frame(sapply(dadaRs, getN)) %>%
  tibble::rownames_to_column() %>%
  dplyr::rename("denoisedR" = "sapply(dadaRs, getN)") %>%
  mutate(rowname = paste0(str_split_i(rowname, "_", 1)))

merged <- as.data.frame(sapply(mergers, getN)) %>%
  tibble::rownames_to_column() %>%
  dplyr::rename("merged" = "sapply(mergers, getN)") %>%
  mutate(rowname = paste0(str_split_i(rowname, "_", 1)))

nonchim <- as.data.frame(rowSums(seqtab.nochim)) %>%
  tibble::rownames_to_column() %>%
  dplyr::rename("nonchim" = "rowSums(seqtab.nochim)") %>%
  mutate(rowname = paste0(str_split_i(rowname, "_", 1)))

sized <- as.data.frame(rowSums(seqtab.filtered)) %>%
  tibble::rownames_to_column() %>%
  dplyr::rename("sized" = "rowSums(seqtab.filtered)") %>%
  mutate(rowname = paste0(str_split_i(rowname, "_", 1)))


# Merge the data frames and clean up
track <- plyr::join_all(list(filtered,denoisedF,denoisedR,merged,nonchim,sized), by = "rowname", type = "full") %>%
  # replace NAs with 0
  mutate(across(where(is.numeric), ~replace_na(.,0)),
         rowname = case_when(str_detect(rowname, "^INDU") ~ rowname,
                               .default = paste0("INDU", rowname))) %>%
  # set row names
  column_to_rownames(var = "rowname")

write.csv(track, paste0(path, "/dada2_denoising_stats_", suffix, ".csv"), row.names = TRUE)


# Export data ------------------------------------------------------------------

# Extract ASV sequences
ASVs <- Biostrings::DNAStringSet(colnames(seqtab.filtered))

# Rename ASVs with unique ASV number followed by MD5 hash
# i.e., ASV000001:5d41402abc4b2a76b9719d911017c592
names(ASVs) <- paste0("ASV", stringr::str_pad(1:ncol(seqtab.filtered), 6, pad = "0"), ":", openssl::md5(dada2::getSequences(seqtab.filtered)))

# Export ASVs to fasta
Biostrings::writeXStringSet(ASVs, paste0(path, "/ASVs_", suffix, ".fasta"), append=FALSE, compress=FALSE, format="fasta")

# Create a table of counts for each ASV sequence and export
seq <- seqtab.filtered %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  mutate(rowname = paste0(str_split_i(rowname, "_", 1)),
         rowname = case_when(str_detect(rowname, "^INDU") ~ rowname,
                             .default = paste0("INDU", rowname))) %>%
    column_to_rownames() %>%
  as.matrix()
colnames(seq) <- names(ASVs)
asv.tab <- t(seq)
write.table(asv.tab, paste0(path, "/ASVs_counts_", suffix, ".tsv"), sep="\t", quote=F, col.names=NA)

# Save
save.image(paste0(path, "/", suffix, ".RData"))
