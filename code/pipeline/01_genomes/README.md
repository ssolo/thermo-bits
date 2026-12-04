# 01_genomes: genome sets and their proteins

Run on Deigo (SLURM, partition `short`). Source `code/pipeline/config.sh` in the submitting shell, then submit from
`$THERMO_WORK` (logs are written relative to the submit directory). DuckDB (`$DUCKDB`) reads the GTDB proteome database
(`$GTDB_PROTEOME_PARQUET`: `genome.parquet`, `protein_v4/*.parquet`).

| script | does | reads | writes (in `$THERMO_WORK`) |
|---|---|---|---|
| `extract.sbatch` | measured-temperature set: genome table and the proteins (root COG of eggNOG 5, 60 to 301 residues) of the genomes with a measured growth temperature | `ogt.tsv` (accession, measured temperature; no script recorded, see below), proteome database | `genomes.tsv`, `prot.tsv` |
| `pick_genomes.py` | predicted-temperature set: one genome per (GTDB genus, predicted temperature bin), best completeness | `genomes_all.tsv`, `pred_ogt.tsv` (both from `02_ogt/predict.sbatch`) | `pred/genomes.tsv`, `pred/acc.tsv` |
| `pred_pipeline.sbatch` | runs `pick_genomes.py`, extracts the proteins of the chosen genomes, runs `03_families/select_fams.py` for Bacteria and Archaea | as above, proteome database | `pred/prot.tsv`, `pred/fam_Bacteria/*.fa`, `pred/fam_Archaea/*.fa` |
| `pick_arc.py` | Archaea, second set: genomes with at least 798 distinct COGs, halophile classes dropped, GTDB family written in the `order` column | `genomes_all.tsv`, `pred_ogt.tsv`, `cogcounts.tsv` | `arc2/genomes.tsv`, `arc2/acc.tsv` |
| `arc2.sbatch` | runs `pick_arc.py`, extracts the proteins, runs `03_families/select_fams_arc.py` | as above | `arc2/prot.tsv`, `arc2/fam_Archaea/*.fa` |

Commands (the launchers take no arguments; the submit lines were not logged):

    sbatch $PIPELINE/01_genomes/extract.sbatch
    sbatch $PIPELINE/01_genomes/pred_pipeline.sbatch      # after 02_ogt/predict.sbatch
    sbatch $PIPELINE/01_genomes/arc2.sbatch

Not recorded: the script that wrote `ogt.tsv` (genomes with a measured growth temperature) is not in the project.
The genome tables that the paper uses are in `data/genomes` (see `DATA.md`).
