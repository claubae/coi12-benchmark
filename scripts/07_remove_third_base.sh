#!/usr/bin/env bash
# env: none
#
# This script removes third base of every codon.
# Usage: bash scripts/07_remove_third_base.sh <input_fasta> <output_fasta> <frames_tsv> [config.yaml]
# the frames_tsv file is the output of the script scripts/05_check_reading_frames.sh
set -euo pipefail

# Read input arguments (or fail with a descriptive message if missing)
INPUT_FASTA="${1:?input fasta missing!}"
OUTPUT_FILE="${2:?Output fasta name not specified!}"
FRAME_FILE="${3:?Frame file missing!}"
CONFIG="${4:-config/configs.yaml}"

# Create the output directory if it does not already exist
mkdir -p "$(dirname "$OUTPUT_FILE")"

# Pass the TSV path to awk and process the FASTA file
awk -v frames_file="$FRAME_FILE" '
# Run once before reading the FASTA file to load sequence frames into memory
BEGIN {
  # Set tab as field separator
  FS = "\t"
  # Read the frames TSV file line by line
  while ((getline line < frames_file) > 0) {
    # Detect the header row and locate the column indices for id, frame, and kept
    if (line ~ /^id([[:space:]]|$)/) {
      split(line, hdr, "\t")
      for (c = 1; c <= length(hdr); c++) {
        if (hdr[c] == "id")    col_id    = c
        if (hdr[c] == "frame") col_frame = c
        if (hdr[c] == "kept")  col_kept  = c
      }
      continue
    }
    # Skip empty lines
    if (line == "") continue
    # Split the current TSV row by tabs
    split(line, f, "\t")
    # Extract sequence ID and strip any leading ">"
    id = f[col_id]
    sub(/^>/, "", id)
    # Extract the assigned frame and the kept flag (defaulting to TRUE if absent)
    fr = f[col_frame]
    kp = (col_kept > 0 ? f[col_kept] : "TRUE")
    # Store the numeric frame in an associative array if the sequence is valid and kept
    if ((fr == "1" || fr == "2" || fr == "3") && (kp == "TRUE" || kp == "true" || kp == "1")) {
      frames[id] = fr + 0
    }
  }
  # Close the frames TSV file handle
  close(frames_file)
}

# Match FASTA header lines starting with ">"
/^>/ {
  # Extract clean sequence ID (remove ">" and anything after the first whitespace)
  id = $0
  sub(/^>/, "", id)
  sub(/[[:space:]].*$/, "", id)
  # Look up the reading frame for this ID (0 if not found or excluded)
  frame = (id in frames ? frames[id] : 0)
  # Flag whether this sequence should be kept (valid frame 1, 2, or 3)
  keep = (frame == 1 || frame == 2 || frame == 3)
  # Print the FASTA header only if the sequence is kept
  if (keep) print $0
  # Move to the next line in the FASTA file
  next
}

# Process sequence lines for records marked with keep == 1
keep {
  # Remove any whitespace or carriage returns from the sequence line
  gsub(/[[:space:]]+/, "", $0)
  # Initialize an empty string to accumulate retained bases
  out = ""
  # Loop through each nucleotide position (1-based index)
  for (i = 1; i <= length($0); i++) {
    # Frame +1: skip positions 3, 6, 9, 12 ... (positions where (i % 3) == 0)
    if (frame == 1 && i % 3 == 0) continue
    # Frame +2: skip positions 1, 4, 7, 10... (positions where (i % 3 == 1)
    if (frame == 2 && (i - 1) % 3 == 0) continue
    # Frame +3: skip positions 2, 5, 8, 11... (positions where (i % 3 == 2)
    if (frame == 3 && (i - 2) % 3 == 0) continue
    # Append retained nucleotide to the output sequence
    out = out substr($0, i, 1)
  }
  # Print the filtered sequence line
  print out
}
' "$INPUT_FASTA" > "$OUTPUT_FILE"
