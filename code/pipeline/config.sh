# Site configuration of the pipeline. Every launcher in code/pipeline reads its locations from here and from
# nowhere else. Usage: edit the values, then, in the shell from which the jobs are submitted,
#     source code/pipeline/config.sh
# The launchers source the file again through THERMO_BITS_CONFIG (under sbatch the job script is a spool copy, so
# a path relative to the script does not work); the Python scripts read the same names from the environment.
# The values below are placeholders: set them to your own locations. ASCII only.

# this directory (code/pipeline) and this file
export PIPELINE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export THERMO_BITS_CONFIG="$PIPELINE/config.sh"
# small inputs shipped with the repository (data/): profile bank, RED tree, exchangeabilities, covariate table, family list
export THERMO_BITS_DATA="$(cd "$PIPELINE/../../data" && pwd)"

# work directory: every launcher changes into it (or into a sub-directory) and writes its results there
export THERMO_WORK=/path/to/work/thermo_bits

# GTDB proteome database (parquet: genome.parquet, protein_v4/part_NNNN.parquet, protein_dna/part_NNNN.parquet) and DuckDB binary
export GTDB_PROTEOME_PARQUET=/path/to/gtdb_proteome_db/parquet
export DUCKDB=/path/to/bin/duckdb
# GTDB metadata table and bac120 tree (third-party downloads, see data/THIRD_PARTY.md)
export GTDB_META=/path/to/gtdb/bac120_metadata_r232.tsv.gz
export GTDB_BAC120_TREE=/path/to/gtdb/bac120.tree.gz
# AlphaFold database structures linked to GTDB proteins (DuckDB file; 08_plm_structure/struct_map.sbatch)
export GTDB_STRUCTURE_DB=/path/to/gtdb_structure/gtdb_structure.duckdb

# growth temperature predictor (02_ogt): model pickle, directory of the per-split refits, training tables
export OGT_MODEL=/path/to/ogt_model/ogt_robust_refit10.pkl
export OGT_MODEL_DIR=/path/to/ogt_model
export OGT_TRAINING_DIR=/path/to/ogt_training

# language model and structure study (08_plm_structure; GPU jobs): work directory with venv/, dl/, weights/, sets/<set>/,
# the same sets/ directory as seen from the CPU jobs, and the checkout that holds prosst_fast.py (structure tokens)
export PLM_WORK=/path/to/work/thermo_plm
export PLM_SETS=/path/to/work/thermo_plm/sets
export AFDB_TOK=/path/to/afdb_tok

# optional: a script that defines qg_require (disk quota check run at the start of the rate fit jobs); empty = no check
export QUOTA_GUARD=
