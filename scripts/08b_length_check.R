#!/usr/bin/env Rscript
# env: envs/reading_frame.yml (r-base, bioconductor-biostrings, r-yaml)
#Makes a quick check to see if sequence length was reduced by 1/3 after the `06_remove_third_base.sh` script`
#Usage: Rscript scripts/08b_length_check.R <fasta_123> <fasta_12> <figures_outdir> [config.yaml] [output_dir]
# IMPORTANT: The fasta file must be the _uniq generated in the `07_makelocaldb.sh` script, otherwise the length check will not be accurate.
# This script will generate a density plot of the sequence lengths before and after the removal of the third base, it is not part of the pipeline, it is just a quick check to see if the length reduction is as expected.

#!/usr/bin/env Rscript

# Load packages and define the arguments 
suppressPackageStartupMessages({
  library(Biostrings)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript scripts/08b_length_check.R <fasta_123> <fasta_12> <figures_outdir>")
}

fasta_file_123 <- args[1]
fasta_file_12  <- args[2]
fig_dir        <- args[3]

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Read the fasta files
seqs_123 <- readDNAStringSet(fasta_file_123)
seqs_12  <- readDNAStringSet(fasta_file_12)

# Crear tablas por separado y combinarlas con rbind
df_123 <- data.frame(
  header = names(seqs_123),
  length = width(seqs_123),
  type   = "123",
  stringsAsFactors = FALSE
)

df_12 <- data.frame(
  header = names(seqs_12),
  length = width(seqs_12),
  type   = "12",
  stringsAsFactors = FALSE
)

lens_density <- rbind(df_123, df_12)

p_density <- ggplot(lens_density, aes(x = length, fill = type)) +
  geom_density(alpha = 0.5) +
  labs(
    title = "Density Plot of Sequence Lengths",
    x = "Sequence Length",
    y = "Density"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(fig_dir, "08b_length_check.png"),
  plot     = p_density,
  width    = 6,
  height   = 4.5,
  dpi      = 300
)


