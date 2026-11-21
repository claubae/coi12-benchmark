#!/usr/bin/env bash
# env: envs/preprocessing.yml
#
# Looks for the Leray reverse primer in 3' end. We do NOT discard sequences that do not contain the reverse primer.
#
# Usage (the input have to be the output of 01a_trim_forward.sh):
# bash scripts/01b_trim_reverse.sh <input_fasta> <output_folder> [config.yaml]

set -euo pipefail

INPUT_FASTA="${1:?Falta el fasta de entrada}"
OUTPUT_DIR="${2:?Falta la carpeta de salida}"
CONFIG="${3:-config/configs.yaml}"

# --- Parámetros del config ---
RV_SEQ=$(yq '.leray.reverse_primer_sequence' "${CONFIG}")
ERRORS=$(yq '.trimming.max_errors' "${CONFIG}")
MIN_OVERLAP=$(yq '.trimming.min_overlap' "${CONFIG}")
LOG_DIR=$(yq '.paths.logs' "${CONFIG}")

mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}"

cutadapt \
  -a "${RV_SEQ};min_overlap=${MIN_OVERLAP}" \
  -e "${ERRORS}" \
  -o "${OUTPUT_DIR}/trimmed_reverse.fasta" \
  "${INPUT_FASTA}" \
  > "${LOG_DIR}/cutadapt_reverse.log"
