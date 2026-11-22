#!usr/bin/env bash
#env: none
#This cleans MIDORI2 headers, keeping only accession and taxID
# e.g : >MG559732.1.<1.>690<TAB>root_1;...;species_Clydonella sawyeri_2201168
#   -> >MG559732_2201168
# Sequences aren't modified.

# Usage: bash scripts/02_clean_headers.sh <input_fasta> <output_fasta>
# Input fasta has to be trimmed_reverse.fasta

set -euo pipefail

INPUT_FILE="${1:?input fasta needed!}"
OUTPUT_FILE="${2:?output fasta not specified!}"

mkdir -p "$(dirname "${OUTPUT_FILE}")"

awk -F'[.;_]' -v OFS='_' '
  /^>/ {
        print $1, $NF
    } 
    !/^>/ {
        print $0
    }
' "${INPUT_FILE}" > "${OUTPUT_FILE}"
