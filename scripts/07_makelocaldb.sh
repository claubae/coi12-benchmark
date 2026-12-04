#!/usr/bin/env bash
# env: envs/preprocessing.yml 
# It builds a local nucleotide BLAST database. It is important that the `scripts/02_clean_headers.sh` script has been run first.
# Because FASTA headers must be: >accession_taxid.
# IMPORTANT: This script must be executed once per database (COI123 and COI12).
#
# Usage (from repo root folder):
#   bash scripts/06_make_blast_db.sh <input_fasta> <output_db_prefix>
# Example:
#   bash scripts/06_make_blast_db.sh data/processed/coi123.fasta data/processed/blastdb/coi123

set -euo pipefail

INPUT_FASTA="${1:?Input fasta needed!}"
DB_PREFIX="${2:?Output database prefix needed!}"

mkdir -p "$(dirname "${DB_PREFIX}")"
TAXMAP="${DB_PREFIX}.taxmap.txt"

# Creating a taxid map file for makeblastdb. The format is: accession\ttaxid. This is needed in order to create a taxonomic database
awk -F'_' -v OFS='\t' '/^>/ { print substr($0, 2), $NF }' "${INPUT_FASTA}" > "${TAXMAP}"

makeblastdb -in "${INPUT_FASTA}" \
            -dbtype nucl \
            -out "${DB_PREFIX}" \
            -parse_seqids \
            -taxid_map "${TAXMAP}" \
            -logfile "${DB_PREFIX}.makeblastdb.log" > /dev/null
