# Reading-frame (ORF) check

Before building coi12 (dropping the 3rd codon position), every sequence must be in the
right reading frame. Instead of assuming frame +2 for all, `05_check_reading_frame.R`
picks, for each sequence, the frame with no internal stop codons, using the
mitochondrial genetic code of its own taxon.

## Pipeline

```
03_get_lineages.sh          -> taxid_lineage.tsv        (taxid \t kingdom;phylum;class)
04b_taxid2mitocode_ncbi.R         -> taxid_mitocode.tsv       (taxid \t NCBI mito code)
05_check_reading_frame.R    -> orf_check/               (per-sequence frame + tables)
06_orf_figures.R            -> orf_check/figures/       (figures + summary_statistics.csv)
app/app_orf_check.R         -> Shiny app for checking single sequences / small FASTAs
```

```bash
# NCBI taxonomy (nodes.dmp, field 9 = mitochondrial genetic code)
wget https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
tar -xzf taxdump.tar.gz nodes.dmp

Rscript scripts/04b_taxid2mitocode_ncbi.R data/taxid_lineage.tsv nodes.dmp data/taxid_mitocode.tsv
Rscript scripts/05_check_reading_frame.R <fasta> data/taxid_lineage.tsv results/orf_check data/taxid_mitocode.tsv
Rscript scripts/06_orf_figures.R results/orf_check
Rscript -e 'shiny::runApp("app/app_orf_check.R")'
```

The 4th argument of `04` is optional: without it, the code comes from a lineage rule
(kingdom/phylum/class), and anything not covered gets code 5.

## How the frame is chosen

1. Translate frames +1, +2, +3 with the taxon's code (NCBI table).
2. Count **internal** stops only (the last codon is ignored, it can be a real stop or
   a truncated codon).
3. One frame without stops -> that frame (`unique`).
   Several -> the dataset's majority frame (`tie_majority`).
   All three with stops -> `flagged` (possible NUMT, pseudogene, indel or wrong code).

## Why the genetic code matters (and why 5 is the default)

Stop codons are **not** the same in every mitochondrial code: vertebrates (table 2)
also stop at AGA/AGG; most invertebrates (5) only at TAA/TAG; red algae, cnidarians,
sponges and fungi (4) and plants (1) also at TGA; flatworms (14) only at TAG.
Using a code with extra stops creates false stops (table 2 on all MIDORI sequences
would flag ~712k invertebrate sequences). Table 5 only has TAA/TAG, which are stops in
almost every mito code, so it is the safest single default. Codes are taken from NCBI
(`nodes.dmp`) per taxid; the lineage rule and code 5 are only fallbacks.

## Results on MIDORI (1,518,144 sequences)

| | n | % |
|---|---|---|
| Frame +2 | 1,518,017 | 99.992 |
| Frame +1 | 64 | 0.0042 |
| Frame +3 | 34 | 0.0022 |
| Flagged (stops in all 3 frames) | 29 | 0.0019 |
| Resolved by tie-break | 15,295 | 1.01 |

Codes: NCBI for 1,513,156 sequences, lineage rule for 990, default 5 for 3,998
(no lineage). 14 different mito codes applied.

## Outputs of `04`

`orf_check_results.csv` (one row per sequence: stops per frame, best_frame, mitocode,
code_source, reason), `best_frame_summary.csv`, `best_frame_by_code.csv`,
`flagged_sequences.csv`, `taxid_2_mitocode.csv`, `sessionInfo.txt`.

## Notes

- Headers like `..._12345 rc` (from `cutadapt --rc`) are handled.
- Sequences with non-ACGT characters are kept (ambiguous codons translate to X).
- Requires R with Biostrings, tidyverse; figures need patchwork; app needs shiny, bslib, DT.
