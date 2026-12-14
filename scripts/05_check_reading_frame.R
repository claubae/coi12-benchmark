#!/usr/bin/env Rscript
# env: envs/orf_check.yml
#
# This R script counts internal stop codons in ORF +1, +2 and +3 of each
# sequence using the corresponding mitochondrial genetic code for each taxon,
# and picks the reading frame of each sequence. The objective is to check the
# +2 assumption (Leray fragment after removing the forward primer).
#
# Usage:
#   Rscript scripts/05_check_reading_frame.R <input_fasta> <taxid_lineage.tsv> <output_folder> [taxid_mitocode.tsv]
#
#   input_fasta        clean headers ">accession_taxid" (02_clean_headers.sh)
#   taxid_lineage.tsv  taxid <TAB> kingdom;phylum;class (03_get_lineages.sh)
#   output_folder      created if needed
#   taxid_mitocode.tsv OPTIONAL (04b_taxid2mitocode_ncbi.R): taxid <TAB> NCBI mito code.
#                      Recommended. If missing, or a taxid is not in it, the
#                      lineage-based rule below is used, and code 5 as last resort.
#
# Decision per sequence (internal stops = stops before the last codon):
#   1. exactly one frame without internal stops   -> that frame       ("unique")
#   2. several frames without internal stops      -> the most common frame among
#      the "unique" sequences of the dataset (expected +2); if it is not among
#      them, the first open frame                  -> "tie_majority" / "tie_first"
#   3. internal stops in all three frames         -> frame with fewest stops,
#      flagged (possible NUMT, pseudogene, indel)  -> "flagged"
#
# Outputs (output_folder):
#   taxid_2_mitocode.csv     taxid, lineage, code used and its source
#   orf_check_results.csv    one row per sequence: stops per frame, best frame, reason
#   best_frame_summary.csv   n and % per best frame
#   best_frame_by_code.csv   n per best frame and genetic code
#   flagged_sequences.csv    sequences with internal stops in every frame
#   sessionInfo.txt

suppressPackageStartupMessages({
  library(tidyverse)
  library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3)
  stop("Usage: Rscript 05_check_reading_frame.R <fasta> <lineages.tsv> <outdir> [taxid_mitocode.tsv]")
input_fasta  <- args[1]
lineage_file <- args[2]
out_dir      <- args[3]
mitocode_file <- if (length(args) >= 4) args[4] else NA
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- Count INTERNAL stop codons in one frame (vectorised over sequences) ---
# Codons with ambiguous bases (N, R, Y...) are translated as X instead of
# discarding the sequence; the last codon is ignored because a terminal stop
# can be an artefact of where the fragment was cut.
count_internal_stops <- function(seqs, frame, code) {
  n_cod <- pmax((width(seqs) - (frame - 1)) %/% 3, 0)
  sub <- subseq(seqs, start = frame, width = n_cod * 3)
  aa  <- suppressWarnings(translate(sub, genetic.code = getGeneticCode(as.character(code)),
                                    if.fuzzy.codon = "X", no.init.codon = TRUE))
  internal <- subseq(aa, start = 1, width = pmax(width(aa) - 1, 0))
  vcountPattern("*", internal)
}

# --- Read sequences and taxIDs ---
seqs <- readDNAStringSet(input_fasta)
seqs <- DNAStringSet(gsub("-", "", toupper(as.character(seqs))))
db <- tibble(header = names(seqs), length = width(seqs)) |>
    # ">accession_taxid", optionally followed by " rc" (cutadapt --rc)
  mutate(taxid = as.numeric(str_match(header, "_(\\d+)(?:\\s+rc)?\\s*$")[, 2]))

# --- Fallback: lineage -> mitochondrial genetic code (NCBI tables) ---
# Only used for taxids without an NCBI code. Groups checked against NCBI
# nodes.dmp; the classes are needed because Chordata mixes codes 2, 5 and 13.
assign_mitocode <- function(kingdom, phylum, class) {
  case_when(
    class %in% c("Ascidiacea", "Thaliacea")                    ~ 13L,
    class %in% c("Leptocardii", "Appendicularia")              ~ 5L,
    phylum == "Chordata"                                       ~ 2L,   # vertebrates
    class == "Saccharomycetes"                                 ~ 3L,
    phylum %in% c("Rhodophyta", "Cnidaria", "Porifera",
                  "Ctenophora", "Placozoa", "Apicomplexa")     ~ 4L,
    kingdom == "Fungi"                                         ~ 4L,
    kingdom == "Viridiplantae"                                 ~ 1L,
    phylum %in% c("Oomycota", "Bacillariophyta")               ~ 1L,
    class %in% c("Phaeophyceae", "Chrysophyceae")              ~ 1L,
    phylum %in% c("Echinodermata", "Platyhelminthes")          ~ 9L,
    class == "Pterobranchia"                                   ~ 24L,
    TRUE                                                       ~ 5L    # default
  )
}

lineages <- read_tsv(lineage_file, col_names = c("taxid", "lineage"),
                     col_types = "cc", na = c("", "NA"), quote = "") |>
  # taxids of reverse-complemented reads come as "1217140 rc" (cutadapt --rc)
  mutate(taxid = as.numeric(str_extract(taxid, "^\\d+"))) |>
  filter(!is.na(taxid)) |>
  distinct(taxid, .keep_all = TRUE) |>
  separate(lineage, into = c("kingdom", "phylum", "class"),
           sep = ";", extra = "drop", fill = "right") |>
  mutate(across(c(kingdom, phylum, class), ~ na_if(.x, "")),
         mitocode_lineage = assign_mitocode(kingdom, phylum, class))

if (!is.na(mitocode_file)) {
  ncbi <- read_tsv(mitocode_file, col_names = c("taxid", "mitocode_ncbi"),
                   col_types = "di", na = c("", "NA"), quote = "")
  lineages <- left_join(lineages, ncbi, by = "taxid")
} else {
  lineages$mitocode_ncbi <- NA_integer_
}
mitocodes <- lineages |>
  mutate(mitocode = coalesce(mitocode_ncbi, mitocode_lineage),
         code_source = if_else(is.na(mitocode_ncbi), "lineage_rule", "ncbi"))
write_csv(mitocodes, file.path(out_dir, "taxid_2_mitocode.csv"))

db <- left_join(db, select(mitocodes, taxid, kingdom, phylum, class, mitocode, code_source),
                by = "taxid") |>
  mutate(code_source = if_else(is.na(mitocode), "default_5", code_source),
         mitocode    = coalesce(mitocode, 5L))
message(sum(is.na(db$taxid)), " sequences without taxid (header not recognised)")
message(sum(db$code_source == "default_5"), " sequences without lineage: code 5 by default")
message("Code source: ", paste(names(table(db$code_source)), table(db$code_source),
                               sep = "=", collapse = "  "))

# --- Counting internal stop codons per frame, per genetic code ---
evaluable <- db$length >= 9
stops <- matrix(NA_integer_, nrow(db), 3)
for (code in unique(db$mitocode[evaluable])) {
  idx <- which(evaluable & db$mitocode == code)
  for (f in 1:3) stops[idx, f] <- count_internal_stops(seqs[idx], f, code)
}
db <- db |> mutate(trad_1 = stops[, 1], trad_2 = stops[, 2], trad_3 = stops[, 3])

# --- Choose the frame ---
open    <- stops == 0
n_open  <- rowSums(open)
uniq    <- max.col(open, ties.method = "first")[which(n_open == 1)]
majority <- as.integer(names(which.max(table(uniq))))
message("Most common frame among unambiguous sequences: +", majority)

best <- rep(NA_integer_, nrow(db)); reason <- rep("too_short", nrow(db))
ok <- !is.na(n_open)
i1 <- ok & n_open == 1
best[i1] <- max.col(open[i1, , drop = FALSE], ties.method = "first"); reason[i1] <- "unique"
iT <- ok & n_open > 1
tm <- iT & open[, majority]
best[tm] <- majority; reason[tm] <- "tie_majority"
tf <- iT & !open[, majority]
best[tf] <- max.col(open[tf, , drop = FALSE], ties.method = "first"); reason[tf] <- "tie_first"
i0 <- ok & n_open == 0
best[i0] <- max.col(-stops[i0, , drop = FALSE], ties.method = "first"); reason[i0] <- "flagged"

results <- db |>
  mutate(best_frame = best,
         min_stops  = suppressWarnings(pmin(trad_1, trad_2, trad_3)),
         n_open_frames = n_open,
         reason = reason)

# --- Output files ---
write_csv(results, file.path(out_dir, "orf_check_results.csv"))

results |>
  count(best_frame, name = "n_sequences") |>
  mutate(pct = round(100 * n_sequences / sum(n_sequences), 4)) |>
  write_csv(file.path(out_dir, "best_frame_summary.csv"))

results |>
  count(mitocode, best_frame, name = "n_sequences") |>
  write_csv(file.path(out_dir, "best_frame_by_code.csv"))

# Sequences that have internal stop codons in every frame (possible NUMTs, pseudogenes, indels...)
results |> filter(reason == "flagged") |>
  write_csv(file.path(out_dir, "flagged_sequences.csv"))

print(count(results, best_frame, reason))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
