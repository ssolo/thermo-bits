# Data and their sources

Every input of the paper is listed here with its source and release, the script that
reads it, and where it is in this repository or in the data archive.

## 1. Genomes and proteins: GTDB release 232

| what | source | where |
|---|---|---|
| genomes, taxonomy | Genome Taxonomy Database (GTDB), release 232 (`VERSION.txt`: v232, released Apr 15, 2026), representative genomes; Parks et al., Nucleic Acids Res. 50, D785 (2022) | `data/genomes/master_genomes.tsv.gz` |
| proteins | `gtdb_proteins_aa_reps.tar.gz` of the same release (`https://data.gtdb.ecogenomic.org/releases/latest/genomic_files_reps/` at the time of download, i.e. R232) | sequences of the families: data archive |
| genome metadata | `bac120_metadata_r232.tsv.gz`, `ar53_metadata_r232.tsv.gz` (`https://data.gtdb.ecogenomic.org/releases/release232/232.0/`) | columns used: `data/genomes/source/gtdb_r232_metadata_subset.tsv.gz` |
| species tree | `bac120.tree.gz` of the same release (the topology of all fits, and the tree from which RED is computed) | not redistributed, cf. `data/THIRD_PARTY.md`; RED and the pruned topology of our genomes are in `data/` |

We read GTDB through a local database (DuckDB 1.5.4 views over parquet files: one table
of genomes, one of proteins with their annotations). The queries are in
`code/pipeline/01_genomes` and `02_ogt`, and they use only the columns named there, so
that they can be run on any table with the same columns.

Quality filter: CheckM2 completeness of at least 90% and contamination of at most 5%
(columns `checkm2_completeness`, `checkm2_contamination` of the GTDB metadata). Of the
199,923 genomes (618,638,921 proteins) 124,672 pass; with the 71 genomes that have a
measured growth temperature and do not pass, the tables have 124,743 genomes (120,297
bacteria, 4,446 archaea).

Genome accessions are those of GTDB (`RS_GCF_...` RefSeq, `GB_GCA_...` GenBank), i.e. the
NCBI assembly accession with a prefix, from which the assemblies can be downloaded.

## 2. Homology: root-level orthologous groups of eggNOG 5

A family is a root-level COG of eggNOG 5 (Huerta-Cepas et al., Nucleic Acids Res. 47,
D309 (2019)): the proteins whose first (broadest) eggNOG 5 group is `COGxxxx@1|root`.
The proteins of all genomes (the Prodigal protein sets of GTDB) were annotated with
eggNOG-mapper 2.1.13 in diamond mode against the eggNOG 5.0.2 data (`emapper.py --itype
proteins -m diamond --dbmem`, all thresholds at their defaults: sensitive mode, e-value
0.001, automatic taxonomic scope); of the output only the column of orthologous groups was
kept. Proteins that are
assigned to two root groups (fusions) are counted in the first.

Selection of families (`code/pipeline/03_families/select_fams.py`): median length 70 to
250 residues, exactly one member in at least 80% of the genomes that carry the family,
and enough orders in both temperature classes; of every family we keep the genomes with
exactly one member, whose length is within 20% of the median. The lists are in
`data/families/` (866 families of bacteria with predicted temperatures, 982,561 sequences
of 23,657 genomes; 507 of bacteria with measured temperatures, 239,424 sequences of 2,739
genomes; 513 of archaea, 119,742 sequences of 562 genomes), and for every sequence
`family_members_*.tsv.gz` (data archive) gives the genome, the
protein identifier of GTDB (contig and gene number of Prodigal), the coordinates on the
contig, all eggNOG 5 groups of the protein from the root to the most specific level, its
KEGG orthologue and its Pfam domains.

## 3. Growth temperatures

| what | source | where |
|---|---|---|
| measured | BacDive (Reimer et al., Nucleic Acids Res. 50, D741 (2022)) and TEMPURA (Sato et al., Microbes Environ. 35, ME20074 (2020)), as compiled for Koldaeva et al., bioRxiv 10.64898/2026.06.29.735159 (2026). We took the compiled table as it is; the dates of the BacDive and TEMPURA downloads are those of that study | `data/genomes/source/ogt.tsv` (3,112 genomes, of which 3,035 are in our database and 2,739 are bacteria that pass the quality filter) |
| predicted | gene content (counts of 4,789 root COGs per genome), mixture of experts of gradient-boosted trees trained with noise augmentation, after Koldaeva et al. (2026); `code/pipeline/02_ogt` | `data/genomes/master_genomes.tsv.gz`, columns `ogt_pred`, `sd_splits`, `p_hot` |

The predictor, the training script and its validation are described in
`code/pipeline/02_ogt/README.md`.

## 4. The master table of genomes

`data/genomes/master_genomes.tsv.gz`: one row for each of the 124,743 genomes, written by
`code/pipeline/02_ogt/build_master_table.py`. `NA` is a missing value.

| columns | meaning | source |
|---|---|---|
| `acc` | GTDB genome accession | GTDB R232 |
| `domain` ... `species` | GTDB taxonomy | GTDB R232 |
| `completeness`, `contamination` | the values used in the quality filter (CheckM2) | GTDB R232 metadata |
| `gc_percentage`, `genome_size`, `coding_density`, `protein_count`, `trna_count`, `ssu_count` | genome features | GTDB R232 metadata |
| `checkm2_*`, `checkm_*`, `gtdb_representative`, `ncbi_taxid`, `ncbi_organism_name`, `ncbi_assembly_level`, `ncbi_genome_category`, `ncbi_isolation_source` | as in the GTDB metadata | GTDB R232 metadata |
| `ogt_pred` | predicted optimal growth temperature (degrees C), mean of the ten models | `predict_ogt.py` |
| `sd_splits` | standard deviation of the prediction over the ten models | `predict_ogt.py` |
| `p_hot` | mean probability of the gating classifier that the genome grows at 45 degrees C or above | `predict_ogt.py` |
| `ogt_measured` | measured optimal growth temperature | section 3 |
| `class_predicted`, `class_measured` | temperature class of `pick_genomes.py`: C below 20, M 20 to 40, X 40 to 50, W 50 to 60, T 60 to 75, H 75 or above | |
| `in_predicted_set` | 1 for the 25,119 genomes from which the families of the main analysis are built (one genome per domain, genus and temperature class) | `pick_genomes.py` |
| `in_measured_set` | 1 for the 3,035 genomes with a measured temperature | |
| `has_covariates` | 1 for the 26,012 genomes with the covariates below | |
| `dt_grodon`, `dt_combo` | predicted minimal doubling time (h) | Phydon tables, cf. `data/THIRD_PARTY.md` |
| `host_iso`, `aqua_iso`, `soil_iso`, `eng_iso`, `plant_iso`, `host_bd`, `host_any`, `mag` | habitat from the isolation source, host association from BacDive, metagenome-assembled genome | `code/pipeline/06_covariates` |
| `aerobe`, `spore`, `motile`, `grampos`, `cell_d1`, `opt_ph` | phenotypes from the trait compilations | `code/pipeline/06_covariates`, cf. `data/THIRD_PARTY.md` |
| `tt4`, `n_ko`, `core_frac`, `n_repair`, `p_aerobe` | gene content: KEGG orthologues, share of the core, repair genes, predicted aerobe | `code/pipeline/06_covariates` |
| `d_ord`, `rate_ord`, `d_phy`, `rate_phy` | path length in the GTDB tree to the last common ancestor of the order (phylum) in our set, and log2 of it over the median of the order (phylum): the relative rate of the lineage | `code/pipeline/06_covariates` |

## 5. Other sources

Listed with the files and the scripts that read them in `data/THIRD_PARTY.md`: the dated
tree of Davin et al., Science 388, eadp1853 (2025); the meltome atlas (Jarzab et al.,
Nat. Methods 17, 495 (2020)); the stability measurements of Tsuboyama et al., Nature
620, 434 (2023); the mixtures of Schrempf et al., Mol. Biol. Evol. 37, 3616 (2020); the
trait compilations used for the lifestyle covariates; structures of the AlphaFold
database. These files are not redistributed here.

## 6. Software

Listed with versions in `docs/SOFTWARE.md`.

## 7. Counts of genomes in the table and in the sequence sets

`in_predicted_set` marks 23,661 bacterial genomes, of which 23,657 carry a sequence in one of the 866 retained
families. `in_measured_set` marks 2,806 bacterial genomes with a measured temperature, of which 2,739 meet the
completeness and contamination limits and enter the families.
