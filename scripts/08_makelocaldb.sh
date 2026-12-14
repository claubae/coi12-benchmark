#!/usr/bin/env bash
# env: envs/preprocessing.yml 
# It builds a local nucleotide BLAST database. It is important that the `scripts/02_clean_headers.sh` script has been run first.
# Because FASTA headers must be: >accession_taxid.
# IMPORTANT: This script must be executed once per database (COI123 and COI12).
#
# Usage (from repo root folder):
#   bash scripts/08_makelocaldb.sh <input_fasta> <output_db_prefix>
# Example:
#   bash scripts/08_makelocaldb.sh data/processed/midori_cleaned.fasta coi123

set -euo pipefail

INPUT_FASTA="${1:?Input fasta needed!}"
DB_NAME="${2:?Output database name needed!}"

#Define db base name and output directory
DB_BASENAME="$(basename "${DB_NAME}")"
OUT_DIR="databases"
DB_PREFIX="${OUT_DIR}/${DB_BASENAME}"

mkdir -p "${OUT_DIR}"

UNIQ_FASTA="${DB_PREFIX}_uniq.fasta" #The unique fasta file will be created by removing duplicate sequences from the input fasta file.
TAXMAP="${DB_PREFIX}.taxmap.txt"
LOG_FILE="${DB_PREFIX}.makeblastdb.log"

awk '/^>/ {keep = !seen[$0]++} keep' "${INPUT_FASTA}" > "${UNIQ_FASTA}"
echo "Number of sequences in ${INPUT_FASTA}: $(grep -c '^>' "${INPUT_FASTA}")"
echo "Number of unique sequences in ${UNIQ_FASTA}: $(grep -c '^>' "${UNIQ_FASTA}")"

awk -F'_' -v OFS='\t' '/^>/ { print substr($0, 2), $NF }' "${UNIQ_FASTA}" > "${TAXMAP}"

makeblastdb -in "${UNIQ_FASTA}" \
            -dbtype nucl \
            -out "${DB_PREFIX}" \
            -parse_seqids \
            -taxid_map "${TAXMAP}" \
            -logfile "${LOG_FILE}" > /dev/null