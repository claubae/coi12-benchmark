#!/usr/bin/env bash
# env: envs/preprocessing.yml
#
# Looks for the Leray forward primer in the database sequences and removes them, so all the sequences have the same reading frame.
# For every sequence, it checks both the read and the reverse complement for primer matches. 
# Discards the sequences without the fwd primer.
#
# Usage: bash scripts/01a_trim_forward.sh <input_fasta> <output_folder> [configs.yaml]

set -euo pipefail

INPUT_FASTA="${1:?Input fasta missing!}"
OUTPUT_DIR="${2:?Output folder missing!}"
CONFIG="${3:-config/configs.yaml}"

# --- Config parameters ---
FWD_SEQ=$(yq '.leray.forward_primer_sequence' "${CONFIG}")
ERRORS=$(yq '.trimming.max_errors' "${CONFIG}")
MIN_OVERLAP=$(yq '.trimming.min_overlap' "${CONFIG}")
MIN_LENGTH=$(yq '.trimming.min_length' "${CONFIG}")
LOG_DIR=$(yq '.paths.logs' "${CONFIG}")

mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}"

cutadapt \
  -g "${FWD_SEQ};min_overlap=${MIN_OVERLAP}" \
  -e "${ERRORS}" \
  --revcomp \
  --discard-untrimmed \
  --minimum-length "${MIN_LENGTH}" \
  -o "${OUTPUT_DIR}/trimmed_forward.fasta" \
  "${INPUT_FASTA}" \
  > "${LOG_DIR}/cutadapt_forward.log"
