# coi12-benchmark
Reproducible pipeline to compare the precision of the taxonomic assignment between complete Leray region sequences and Leray region sequences after removing saturated bases (the third codon base).

## State of the problem/ Theoretic background/ Overview
Metabarcoding of environmental DNA (eDNA) with the mitochondrial cytochrome oxidase subunit I (COI) is widely used to assess ecosystem-wide changes in community composition due to its precision when discriminating between species and the many resources invested into building curated COI databases. 
However, databases suffer from taxonomic and geographical biases. Due to this, there is a considerable percentage of ASVs or OTUs dismissed from further analysis due to a lack of closely related sequences in the reference database used. 
We suspect that this problem is amplified by the saturation of the 3rd codon base. The extreme variation of the 3rd codon position can inflate similarity between distant sequences, but paradoxically can also reduce the similarity between close phylogenetically sequences. The decrease in the identity percentage reported by BLAST can discard hits that are correct.
In order to improve the taxonomic assignment when taxonomic gaps are suspected in the reference database, we propose to delete from COI sequences and the database the 3rd codon position to reduce the noise resulting from its extreme variation. 

## Experiment
## Experimental design
![alt text](TFG_explicado.png)
**Question.** Third codon positions of COI evolve fast and become saturated with substitutions. Does removing them improve taxonomic assignment, especially when the true species (or its close relatives) is missing from the reference database?

**Two versions of the same database.**

| Name | Reference database | Query sequences |
|---|---|---|
| **COI123** | MIDORI2 Leray region, all codon positions | Calanoida sequences, all positions |
| **COI12** | Same sequences, third codon position removed | Same Calanoida sequences, third position removed |

**Simulating taxonomic gaps.** Each query is searched with BLASTn under six experimental conditions: no blocking (control), and exclusion of all database sequences of its own
species, genus, family, order or class (using `-negative_taxids` blastn subcommand), simulating taxons that are not yet in the database. In total: 2 databases × 6 conditions = 12 BLASTn runs per query.

Calanoida (taxID 6833) is used as a proof of concept; the taxID can be changed in
`config/config.yaml` to repeat the study on other orders.

![Workflow scheme] <img width="1920" height="1080" alt="TFG_explicado_EN" src="https://github.com/user-attachments/assets/7ca58784-5d57-444f-9938-7ea0b43ea5ad" />

## Workflow

| # | Step | Script |
|---|---|---|
| 1 | Download MIDORI2 GB274 | see *Downloading the data* |
| 2 | Extract the Leray region (cutadapt) | `scripts/…` |
| 3 | Reading-frame check | `scripts/…` |
| 4 | Remove third codon position → COI12 | `scripts/…` |
| 5 | Build BLAST databases (COI123, COI12) | `scripts/…` |
| 6 | Extract Calanoida queries and their known lineage | `scripts/…` |
| 7 | BLASTn: 2 databases × 6 conditions | `scripts/…` |
| 8 | Filter hits (e-value, pident) and assign using the Lowest Common Ancestor approach | `scripts/…` |
| 9 | Ordered beta regression | `scripts/…` |


## Usage
Each analysis step has its own conda environment, defined in `envs/`. You must have conda/ [Miniconda] (https://www.anaconda.com/docs/getting-started/installation)/[MiniForge] (https://github.com/conda-forge/miniforge#install) already installed. Every
script states in its header which one it needs (`# env: ...`). To create and
activate one (taking the preprocessing env as an example):

```bash
conda env create -f envs/preprocessing.yml
conda activate wobbleless-preprocessing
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
Query sequences  will be extracted from the MIDORI2 database (check the ... script)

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

Verify: the hash printed by the first command must match the second.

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
cd wobbleless-benchmark
git checkout v1.0  
```

You don't have to change anything if you want to rerun the exact same experiment, but you can test it with another taxa, changing the query_taxa data (taxon_name, taxon_level and taxID) in the `config/configs.yaml` file. 
If you have any suggestions feel free to fork this repository and open a pull request, or contact us to alba.pintado.rodrigo@gmail.com or claudia.baeglz@protonmail.com.
