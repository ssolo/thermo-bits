# Site configuration of the cluster pipeline. Every launcher in code/pipeline reads its locations from here and from
# nowhere else. Usage: edit the values, then, in the shell from which the jobs are submitted,
#     source code/pipeline/config.sh
# The launchers source the file again through THERMO_BITS_CONFIG (under sbatch the job script is a spool copy, so
# a path relative to the script does not work); the Python scripts read the same names from the environment.
# The values below are the ones of the runs of the paper (OIST clusters Deigo and Saion); they are examples and do not
# exist elsewhere. ASCII only.

# this directory (code/pipeline) and this file
export PIPELINE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export THERMO_BITS_CONFIG="$PIPELINE/config.sh"
# small inputs shipped with the repository (data/): profile bank, RED tree, exchangeabilities, covariate table, family list
export THERMO_BITS_DATA="$(cd "$PIPELINE/../../data" && pwd)"

# work directory: every launcher changes into it (or into a sub-directory) and writes its results there
export THERMO_WORK=/flash/SzollosiU/gergely-szollosi/thermo_bits

# GTDB proteome database (parquet: genome.parquet, protein_v4/part_NNNN.parquet, protein_dna/part_NNNN.parquet) and DuckDB binary
export GTDB_PROTEOME_PARQUET=/saion_work/SzollosiU/gergely-szollosi/gtdb_proteome_db/parquet
export DUCKDB=/flash/SzollosiU/gergely-szollosi/zhou2018/afcov/db/bin/duckdb
# GTDB metadata table and bac120 tree (third-party downloads, see data/THIRD_PARTY.md)
export GTDB_META=/saion_work/SzollosiU/gergely-szollosi/gtdb_proteome_db/meta/bac120_metadata_r232.tsv.gz
export GTDB_BAC120_TREE=/saion_work/SzollosiU/gergely-szollosi/gtdb_esmc/data/bac120.tree.gz
# AlphaFold database structures linked to GTDB proteins (DuckDB file; 08_plm_structure/struct_map.sbatch)
export GTDB_STRUCTURE_DB=/bucket/SzollosiU/gergely-szollosi/gtdb_structure/gtdb_structure.duckdb

# growth temperature predictor (02_ogt): model pickle, directory of the per-split refits, training tables
export OGT_MODEL=/flash/SzollosiU/gergely-szollosi/ogt_refit/ogt_robust_refit10.pkl
export OGT_MODEL_DIR=/flash/SzollosiU/gergely-szollosi/ogt_refit
export OGT_TRAINING_DIR=/saion_work/SzollosiU/anzhelika-koldaeva/gene-context/phenotype_prediction/data_ogt

# language model and structure study (08_plm_structure; GPU cluster): work directory with venv/, dl/, weights/, sets/<set>/,
# the same sets/ directory as seen from the CPU cluster, and the checkout that holds prosst_fast.py (structure tokens)
export PLM_WORK=/work/SzollosiU/gergely-szollosi/thermo_plm
export PLM_SETS=/saion_work/SzollosiU/gergely-szollosi/thermo_plm/sets
export AFDB_TOK=/work/SzollosiU/gergely-szollosi/afdb_tok

# optional: a script that defines qg_require (disk quota check run at the start of the rate fit jobs); empty = no check
export QUOTA_GUARD=/flash/SzollosiU/gergely-szollosi/bin/quota_guard.sh
