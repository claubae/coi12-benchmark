#!/usr/bin/env Rscript
# env: envs/orf_check.yml
#
# Assigns to each taxid its mitochondrial genetic code as defined by NCBI
# Taxonomy (nodes.dmp, field 9 "mitochondrial genetic code id"). This is the
# code NCBI itself uses to translate mitochondrial CDS of each organism, so it
# replaces a hand-made kingdom/phylum/class mapping.
#
# Usage:
#   Rscript scripts/04b_taxid2mitocode_ncbi.R <taxid_lineage.tsv> <nodes.dmp> <output_tsv>
#
#   taxid_lineage.tsv : output of 03_get_lineages.sh (taxid <TAB> kingdom;phylum;class)
#   nodes.dmp         : from https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
#                       (wget ...taxdump.tar.gz && tar -xzf taxdump.tar.gz nodes.dmp)
#   output_tsv        : taxid <TAB> mitocode  (input of 05_check_reading_frame.R)
#
# Taxids not found in nodes.dmp (merged/deleted taxids) get NA here; the 04
# script then falls back to the lineage-based rule and finally to code 5.
#
# Reference: NCBI genetic codes, https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3)
  stop("Usage: Rscript 04b_taxid2mitocode_ncbi.R <taxid_lineage.tsv> <nodes.dmp> <output_tsv>")
lineage_file <- args[1]
nodes_file   <- args[2]
out_file     <- args[3]

# --- Taxids of interest ---
taxids <- read_tsv(lineage_file, col_names = c("taxid", "lineage"),
                   col_types = "cc", na = c("", "NA"), quote = "") |>
  # taxids of reverse-complemented reads come as "1217140 rc" (cutadapt --rc)
  mutate(taxid = as.numeric(str_extract(taxid, "^\\d+"))) |>
  filter(!is.na(taxid)) |>
  distinct(taxid)

# --- nodes.dmp: fields separated by "\t|\t"; keep field 1 (taxid) and 9 (mito code) ---
nodes <- read_lines(nodes_file) |>
  str_split_fixed(fixed("\t|\t"), 10)
nodes <- tibble(taxid    = as.numeric(nodes[, 1]),
                mitocode = as.integer(nodes[, 9]))

out <- left_join(taxids, nodes, by = "taxid")
write_tsv(out, out_file, col_names = FALSE)

message(nrow(out), " taxids; ", sum(is.na(out$mitocode)),
        " not found in nodes.dmp (they will use the fallback rule in 05)")
message("Codes: ", paste(names(table(out$mitocode)), table(out$mitocode),
                         sep = "=", collapse = "  "))
