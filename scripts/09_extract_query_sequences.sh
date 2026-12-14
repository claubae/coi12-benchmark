#!/usr/bin/env bash
# env: envs/preprocessing.yml
# This script extracts sequences from a BLAST database based on a specific taxonomic ID (can be modified in the config file), and returns 
# IMPORTANT: Make sure to download the NCBI taxonomy file first, as well as the taxdb.btd and taxdb.bti files (see ftp://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz). Those files must be in the root folder. 
# Usage: bash scripts/09_extract_query_sequences.sh <db_prefix> <output_file> [config.yaml]
#
#   <db_prefix>    Name of the BLAST database: the path given to `makeblastdb -out`,
#                  without any file extension. It is NOT the FASTA file, nor any of
#                  the files makeblastdb creates (.nsq, .nhr, .nin...).
#                  Example: if the database files are data/processed/blastdb/coi123.nsq,
#                  data/processed/blastdb/coi123.nhr, ..., use data/processed/blastdb/coi123
#   <output_file>  Output file name. It will be a CSV file with the following columns: TaxID, Sequence, Accession, Species name
set -euo pipefail
INPUT_DB="${1:?Input database needed!}"
OUTPUT_FILE="${2:?Output file not specified!}"
CONFIG="${3:-config/configs.yaml}"
# - Config parameters -
TAXID=$(yq '.query_data.taxID' "${CONFIG}")

export BLASTDB=$(yq '.reference_db.database_dir' "${CONFIG}")
blastdbcmd -db "$INPUT_DB" \
           -taxids "${TAXID}" \
           -outfmt %T,%s,%a,%S \
           -out "$OUTPUT_FILE" \
