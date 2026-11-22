#!/usr/bin/env bash
# env: envs/orf_check.yml
#
# Extracts taxID from the database and gets kingdom;phylum;class using TaxonKit for each sequence. 
# This is needed to get the mitochondrial genetic code and check the reading frame of the sequences 
# Usage: bash scripts/03_get_lineages.sh <input_fasta> <output_folder> [config.yaml]
# Input fasta must have clean headers (important to use 02_clean_headers.sh script before executing this one)

set -euo pipefail

INPUT_FASTA="${1:?input fasta missing!}"
OUTPUT_DIR="${2:?Output folder not specified!}"
CONFIG="${3:-config/configs.yaml}"

TAXDUMP_DIR=$(yq '.orf_check.taxdump_dir' "${CONFIG}")

mkdir -p "${OUTPUT_DIR}"

# List with all taxIDs 
awk -F'_' '/^>/{print $2}' "${INPUT_FASTA}" | sort -u > "${OUTPUT_DIR}/taxids.txt"

taxonkit lineage --data-dir "${TAXDUMP_DIR}" "${OUTPUT_DIR}/taxids.txt" \
  | taxonkit reformat --data-dir "${TAXDUMP_DIR}" -f "{K};{p};{c}" \
  | cut -f 1,3 > "${OUTPUT_DIR}/taxid_lineage.tsv"
