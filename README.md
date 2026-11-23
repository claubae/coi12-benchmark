# wobbleless-benchmark
Reproducible pipeline to compare the precision of the taxonomic assignment between complete Leray region sequences and Leray region sequences without saturated bases (removing the third codon base).

## State of the problem/ Theoretic background/ Overview
Metabarcoding of environmental DNA (eDNA) with the mitochondrial cytochrome oxidase subunit I (COI) is widely used to assess ecosystem-wide changes in community composition due to its precision when discriminating between species and the many resources invested into building curated COI databases. 
However, databases suffer from taxonomic and geographical biases. Due to this, there is a considerable percentage of ASVs or OTUs dismissed from further analysis due to a lack of closely related sequences in the reference database used.
In order to improve the taxonomic assignment when taxonomic gaps are suspected in the reference database, we propose to delete from COI sequences and the database the 3rd codon position to reduce the noise resulting from its extreme variation. This extreme variation can inflate similarity between distant sequences, but paradoxically can also reduce the similarity between close phylogenetically sequences.

## Experiment

## Usage
Environments and packages needed are precised in the envs/ folder. Each script specifies which environment have to be activated for its execution.
```bash
 conda activate [env]]
 ```

## Datasets
The databases and the query sequences are extracted from the MIDORI2 database (GB274). In order to download:
```bash
curl -L --fail -o data/raw/MIDORI2_GB274_RAW.zip https://zenodo.org/records/24122066/files/MIDORI2_GB274_RAW_AA.zip?download=1 
```

Taxdump from the NCBI taxonomy database is also needed in order to realize the taxonomic assignment of the sequences after the BLASTn experiments.

```bash 
curl -L --fail -o data/raw/taxdump/taxdump.tar.gz https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz 
curl -L --fail -o data/raw/taxdump/taxdump.tar.gz.md5  https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz.md5
tar -xzf data/raw/taxdump/taxdump.tar.gz -C data/raw/taxdump names.dmp nodes.dmp delnodes.dmp merged.dmp    
```