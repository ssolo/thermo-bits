# 03_families: single-copy short COG families

| script | does | reads | writes |
|---|---|---|---|
| `select_fams.py genomes.tsv prot.tsv outdir domain` | picks single-copy short COG families present in thermophile and mesophile genomes; one FASTA per family, header `acc|ogt|bin|phylum|order|genus` | genome table and protein table of `01_genomes` | `<outdir>/<COG>.fa` |
| `select_fams_arc.py` | the same for the second Archaea set (called by `01_genomes/arc2.sbatch`) | `arc2/genomes.tsv`, `arc2/prot.tsv` | `arc2/fam_Archaea/<COG>.fa` |
| `select.sbatch` | `select_fams.py` on the measured-temperature set, Bacteria and Archaea | `$THERMO_WORK/genomes.tsv`, `prot.tsv` | `$THERMO_WORK/fam_Bacteria`, `fam_Archaea` |
| `protein_ids.sbatch` | recovers the database protein of every family sequence (see its header) | family FASTA files, proteome database | protein identifier tables |

Commands (no arguments; submit from `$THERMO_WORK` after sourcing `config.sh`):

    sbatch $PIPELINE/03_families/select.sbatch                      # measured-temperature set
    # the predicted-temperature and Archaea sets are selected inside 01_genomes/pred_pipeline.sbatch and arc2.sbatch

## Protein identifiers of the family members

`protein_ids.sbatch` (run on 4 Dec 2026, after the analysis, for this repository): the FASTA headers carry the
genome but not the protein, so the job matches every sequence of the three family sets back to the GTDB proteome
database by genome, root COG and sequence, and writes `repo_export/family_members.tsv.gz` with the protein
identifier, contig, start, end, strand, length, MD5 of the sequence, all eggNOG 5 groups, the KEGG orthologue and the
Pfam domains. All 1,341,727 sequences were matched, each to one protein. The table is split by set in the data
archive (`family_members_<set>.tsv.gz`).
