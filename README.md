# coi12-benchmark <img src="https://img.shields.io/badge/status-development-orange" align="right"/>
Reproducible pipeline to compare the precision of the taxonomic assignment between complete Leray region sequences and Leray region sequences after removing saturated bases (the third codon base).

## Background
Metabarcoding of environmental DNA (eDNA) with the mitochondrial cytochrome oxidase subunit I (COI) is widely used to assess ecosystem-wide changes in community composition due to its precision when discriminating between species and the many resources invested into building curated COI databases. 
However, databases suffer from taxonomic and geographical biases, compromising taxonomic assignment. When there aren't closely related relatives of a sequence in the reference database used, it may remain unassigned or even misassigned. 
In addition to database gaps, the sequence properties of COI as a protein-coding marker introduces a second challenge. Because of the degeneracy of the genetic code, most third-position substitutions do not change the aminoacid it codifies. Unlike non-coding markersm the rapid variation of the third position is crucial to discriminate at species level. 
Third codon position fast substitution rate lowers identity between close relatives, potentially pushing correct hits below BLAST identity thresholds, but paradoxically can inflate the similarity between distant sequences by chance. That means, substitution saturations introduce noise to the phylogenetic information contained in sequences. We hypothesise that this problem is more relevant in taxons with less representatives in the reference database. Therefore, the decrease in the identity percentage reported by BLAST can discard hits that are correct. 
Already proposed mitigations propose translating the nucleotide sequence to the aminoacid sequence to reduce the impact of the saturated third codon base, improving taxonomic assignment. However, it has some disadvantages: translating sequences into aminoacids discards informative changes (that can be synonymous variation, especially in the first codon position) that can help resolve closely related taxa. Aditionally, BLASTx is generally more computationally demanding than BLASTn. 
Removing the 3rd codon position from both database and query sequences (i.e COI12) would keep the information given by the 1st and 2nd position, while discarding the noisiest position. We expect the use of COI12 database and COI12 query sequences to improve assignment when there are taxonomic gaps in the reference database, possibly at the cost of specific level assignment when conspecific sequences are present in the reference database. Therefore, we propose this method to be *complimentary*, when a taxonomic gap in the taxon of interest in the reference database is suspected.
**Approach** We used Calanoida (taxID = 6833) as a proof of concept. For each Calanoida sequence we simulate gaps in the reference database, at species, genus, family, order and class level, and compare outcomes (correct, incorrect or unassigned) and the distribution of identity percentages between a database with all codon positions (COI123) and a database without the 3rd codon position (COI12).

## Experimental design
<img width="1920" height="1080" alt="TFG_explicado_EN" src="https://github.com/user-attachments/assets/1b52d6a8-f5bd-4f47-90d5-33498c9913f8" />


**Question:** Third codon positions of COI evolve fast and become saturated with substitutions. Does removing them improve taxonomic assignment, especially when the true species (or its close relatives) is missing from the reference database?

**Two versions of the same database.**

| Name | Reference database | Query sequences |
|---|---|---|
| **COI123** | MIDORI2 Leray region, all codon positions | Calanoida sequences, all positions |
| **COI12** | Same sequences, third codon position removed | Same Calanoida sequences, third position removed |

**Simulating taxonomic gaps.** Each query is searched with BLASTn under six experimental conditions: no blocking (control), and exclusion of all database sequences of its own
species, genus, family, order or class (using `-negative_taxids` blastn subcommand), simulating taxons that are not yet in the database. In total: 2 databases × 6 conditions = 12 BLASTn runs per query.

Calanoida (taxID 6833) is used as a proof of concept; the taxID can be changed in
`config/configs.yaml` to repeat the study on other orders.

## Workflow

| # | Step | Script |
|---|---|---|
| 1 | Download MIDORI2 GB274 (or the current version) | see *Downloading the data* |
| 2 | Extract the Leray region (cutadapt) | `scripts/01a_trim_forward.sh` and `scripts/01b_trim_reverse.sh`|
| 3 | Looking for the mitochondrial genetic code of each sequence (needed for checking the open reading frame) | `scripts/04_taxid2mitocode_ncbi.R` |
| 3 | Reading-frame check | `scripts/05_check_reading_frame.R` and `scripts/06_orf_figures.R` |
| 4 | Remove third codon position → COI12 | `scripts/07_remove_third_base.sh` |
| 5 | Build BLAST databases (COI123, COI12) | `scripts/08_makelocaldb.sh` and `scripts/08b_length_check.R` |
| 6 | Extract Calanoida queries and their known lineage | `scripts/09_extract_query_sequences.sh` |
| 7 | BLASTn: 2 databases × 6 conditions | `scripts/…` |
| 8 | Filter hits (*e-value*, *p-ident*) and assign using the Lowest Common Ancestor approach | `scripts/…` |
| 9 | Ordered beta regression | `scripts/…` |

The reading-frame scripts (`scripts/05_find_reading_frame.R` and
`scripts/06_make_coi12.R`) have their own README, which explains how the reading frame
of each sequence is selected.

This workflow works with the Leray region (see `scripts/01a_trim_forward.sh`
and `scripts/01b_trim_reverse.sh`), but the primer set can be changed in
`config/config.yaml` to test other COI regions. 

The workflow is designed for MIDORI2 and will probably not work as is with another
database, because the scripts expect `>accession_taxid`, obtained with the `scripts/02_clean_headers.sh` script,
that is adapted to MIDORI2 headers. To use another database, you will need to adapt `scripts/02_clean_headers.sh` 
to produce that same format.

## Usage
Each analysis step has its own conda environment, defined in `envs/`. You must have conda/[Miniconda](https://www.anaconda.com/docs/getting-started/installation)/[MiniForge](https://github.com/conda-forge/miniforge#install) already installed. Every
script states in its header which one it needs (`# env: ...`). To create and
activate one (taking the preprocessing env as an example):

```bash
conda env create -f envs/preprocessing.yml
conda activate coi12-preprocessing
```

## Downloading the data

Run all commands from the repository root. Only `curl` and `unzip` are
needed (both come with macOS and most Linux distributions).

### Reference database: MIDORI2 GB274

[DOI 10.5281/zenodo.24122066](https://doi.org/10.5281/zenodo.24122066). We need the
nucleotide, RAW, UNIQ, CO1 file.

```bash
mkdir -p data/raw
curl -L --fail -o data/raw/MIDORI2_GB274_RAW.zip \
  "https://zenodo.org/records/24122066/files/MIDORI2_GB274_RAW.zip?download=1"
```

Verify the download (expected md5: `46ce984ddf2165956e3d5366def0680a`):

```bash
md5sum data/raw/MIDORI2_GB274_RAW.zip      # Linux
md5 -q data/raw/MIDORI2_GB274_RAW.zip      # macOS
```

Extract only the file we need (.fasta extension):

```bash
unzip -j data/raw/MIDORI2_GB274_RAW.zip \
  "*MIDORI2_UNIQ_NUC_GB274_CO1_RAW.fasta" -d data/raw
```
Query sequences  will be extracted from the MIDORI2 database (check the `script...`)

### NCBI taxonomy (taxdump)

Downloaded on 2026-11-22. NCBI updates it frequently, so results may vary slightly
with other versions.

```bash
mkdir -p data/raw/taxdump
curl -L --fail -o data/raw/taxdump/taxdump.tar.gz \
  https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
curl -L --fail -o data/raw/taxdump/taxdump.tar.gz.md5 \
  https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz.md5
```

Verify that the hash (md5) printed by the first command matches the second one.

```bash
cat data/raw/taxdump/taxdump.tar.gz.md5
md5 -q data/raw/taxdump/taxdump.tar.gz     # Linux: md5sum
```

Extract the files TaxonKit needs:

```bash
tar -xzf data/raw/taxdump/taxdump.tar.gz -C data/raw/taxdump \
  names.dmp nodes.dmp delnodes.dmp merged.dmp
```

## Clone this repository 
```bash
git clone https://github.com/claubae/coi12-benchmark.git
cd coi12-benchmark
```

You don't have to change anything if you want to rerun the exact same experiment, but you can test it with another taxa, changing the query_taxa data (taxon_name, taxon_level and taxID) in the `config/configs.yaml` file. 
If you have any suggestions feel free to fork this repository and open a pull request, or contact us to alba.pintado.rodrigo@gmail.com, ramongallego@gmail.com or claudia.baeglz@protonmail.com.

## Important references
### Conceptual
- Cheng, Y. et al. Improved COI taxonomic assignment workflow enhances detection of invertebrates in environmental DNA. *Limnol. Oceanogr. Methods* **24**, e70021 (2026).
- Hebert, P. D. N., Cywinska, A., Ball, S. L. & deWaard, J. R. Biological identifications through DNA barcodes. *Proc. R. Soc. B Biol. Sci.* **270**, 313–321 (2003).
- Keck, F., Couton, M. & Altermatt, F. Navigating the seven challenges of taxonomic reference databases in metabarcoding analyses. *Mol. Ecol. Resour.* **23**, 742–755 (2023).
- Leray, M. et al. A new versatile primer set targeting a short fragment of the mitochondrial COI region for metabarcoding metazoan diversity: application for characterizing coral reef fish gut contents. *Front. Zool.* **10**, 34 (2013).
- Lopez, P., Forterre, P. & Philippe, H. The Root of the Tree of Life in the Light of the Covarion Model. *J. Mol. Evol.* **49**, 496–508 (1999).
- Rach, J. et al. The marker choice: Unexpected resolving power of an unexplored CO1 region for layered DNA barcoding approaches. *PLOS ONE* **12**, e0174842 (2017).
- Xia, X., Xie, Z., Salemi, M., Chen, L. & Wang, Y. An index of substitution saturation and its application. *Mol. Phylogenet. Evol.* **26**, 1–7 (2003).


### Databases
- Leray, M., Knowlton, N. & Machida, R. J. MIDORI2: A collection of quality controlled, preformatted, and regularly updated reference databases for taxonomic assignment of eukaryotic mitochondrial sequences. *Environ. DNA* **4**, 894–907 (2022).
- Schoch, C. L. et al. NCBI Taxonomy: a comprehensive update on curation, resources and tools. *Database* **2020**, baaa062 (2020)

### Tools, methodology and statistics
- Altschul, S. F., Gish, W., Miller, W., Myers, E. W. & Lipman, D. J. Basic local alignment search tool. *J. Mol. Biol.* **215**, 403–410 (1990).	
- Brooks, M., E. et al. glmmTMB Balances Speed and Flexibility Among Packages for Zero-inflated Generalized Linear Mixed Modeling. *R J.* **9**, 378 (2017).
- Camacho, C. et al. BLAST+: architecture and applications. *BMC Bioinformatics* **10**, 421 (2009).
- Ferrari, S. & Cribari-Neto, F. Beta Regression for Modelling Rates and Proportions. *J. Appl. Stat.* **31**, 799–815 (2004).
- Kubinec, R. Ordered Beta Regression: A Parsimonious, Well-Fitting Model for Continuous Data with Lower and Upper Bounds. *Polit. Anal.* **31**, 519–536 (2023).
- Lenth, R. V. & Piaskowski, J. Emmeans: *Estimated Marginal Means, Aka Least-Squares Means.* (2026). 
- Martin, M. Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* **17**, 10–12 (2011).
- Shen, W., Le, S., Li, Y. & Hu, F. SeqKit: A Cross-Platform and Ultrafast Toolkit for FASTA/Q File Manipulation. *PloS One* **11**, e0163962 (2016).
- Shen, W. & Ren, H. TaxonKit: A practical and efficient NCBI taxonomy toolkit. *J. Genet. Genomics* **48**, 844–850 (2021)
