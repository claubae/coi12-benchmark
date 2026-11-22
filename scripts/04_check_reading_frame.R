#!/usr/bin/env Rscript
# env: envs/orf_check.yml
#
# This R script counts stop codons with ORF +1, +2 and +3 of each sequence using the correspondent mitochondrial 
#genetic code for each taxon. The objective is to check the +2 assumption.
#
# Usage:
# Rscript scripts/04_check_reading_frame.R <input_fasta> <taxid_lineage.tsv> <output_folder>
# The input fasta must have clean headers (check 02_clean_headers.sh script)
# taxid_lineage.tsv is obtained with the 03_get_lineages.sh script

suppressPackageStartupMessages({
  library(tidyverse)
  library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Uso: Rscript 03_check_reading_frame.R <fasta> <lineages.tsv> <outdir>")
input_fasta  <- args[1]
lineage_file <- args[2]
out_dir      <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- Define count_stops function ---
count_stop_codons <- function(seqs, frame, code) {
  dss <- subseq(DNAStringSet(seqs), start = frame)
  aa  <- suppressWarnings(translate(dss, genetic.code = getGeneticCode(as.character(code))))
  as.numeric(letterFrequency(aa, "*"))
}

# --- Read sequences and taxIDs ---
seqs <- readDNAStringSet(input_fasta)
db <- tibble(header = names(seqs), dna_seq = as.character(seqs)) |>
  mutate(taxid = as.numeric(str_extract(header, "(?<=_)\\d+")))

# --- Assign each lineage to its corresponding mitochondrial CG ---
assign_mitocode <- function(kingdom, phylum, class) {
  case_when(
    class == "Ascidiacea" ~ 13,
    phylum == "Chordata" ~ 2,
    kingdom == "Viridiplantae" ~ 1,
    phylum == "Rhodophyta" ~ 1,
    class == "Trematoda" ~ 21,
    class == "Rhabditophora" ~ 14,
    class == "Pterobranchia" ~ 24,
    phylum %in% c("Echinodermata", "Platyhelminthes") ~ 9,
    phylum %in% c("Basidiomycota", "Ascomycota") ~ 4,
    phylum %in% c(
      "Arthropoda", "Mollusca", "Annelida", "Nematoda", "Bryozoa", "Brachiopoda",
      "Porifera", "Nemertea", "Chaetognatha", "Onychophora", "Tardigrada",
      "Rotifera", "Gastrotricha", "Kinorhyncha"
    ) ~ 5,
    TRUE ~ 5   # Everything that is not listed receives CG 5
  )
}

mitocodes <- read_tsv(lineage_file, col_names = c("taxid", "lineage"),
                      na = c("", "NA"), show_col_types = FALSE) |>
  separate(lineage, into = c("kingdom", "phylum", "class"),
           sep = ";", extra = "drop", fill = "right") |>
  mutate(across(c(kingdom, phylum, class), ~ na_if(.x, "")),
         mitocode = assign_mitocode(kingdom, phylum, class))
write_csv(mitocodes, file.path(out_dir, "taxid_2_mitocode.csv"))

db <- left_join(db, mitocodes, by = "taxid")
message(sum(is.na(db$taxid)), " secuencias sin taxid (cabecera no reconocida)")
message(sum(is.na(db$kingdom) & is.na(db$phylum)),
        " secuencias sin kingdom/phylum: reciben el código por defecto")

# --- Counting stop codons per frame ---
safe_count_stops <- possibly(count_stop_codons, otherwise = NA_real_)
count_frame <- function(seq, code, frame) {
  safe_count_stops(sequence = seq, codon = frame, dictionary = code, format = "character")
}

valid <- str_detect(db$dna_seq, "^[ATGC]+$") & str_length(db$dna_seq) > 3
message(sum(!valid), " Non ATGC bases or < 4 pb)")

results <- db |>
  filter(valid, !is.na(mitocode)) |>
  group_by(mitocode) |>
  mutate(
    trad_1 = count_stop_codons(dna_seq, 1, dplyr::first(mitocode)),
    trad_2 = count_stop_codons(dna_seq, 2, dplyr::first(mitocode)),
    trad_3 = count_stop_codons(dna_seq, 3, dplyr::first(mitocode))
  ) |>
  ungroup() |>
  rowwise() |>
  mutate(
    best_frame = if (all(is.na(c(trad_1, trad_2, trad_3)))) NA_integer_
                 else which.min(c(trad_1, trad_2, trad_3)),
    min_stops  = suppressWarnings(min(c(trad_1, trad_2, trad_3), na.rm = TRUE))
  ) |>
  ungroup() |>
  select(-dna_seq)

# --- Output files ---
write_csv(results, file.path(out_dir, "orf_check_results.csv"))

results |>
  count(best_frame, name = "n_sequences") |>
  mutate(pct = round(100 * n_sequences / sum(n_sequences), 2)) |>
  write_csv(file.path(out_dir, "best_frame_summary.csv"))

# Sequences that have stop codons in everyframe (possible NUMTs, pseudogenes, indels...) 
results |> filter(min_stops > 0) |>
  write_csv(file.path(out_dir, "flagged_sequences.csv"))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
