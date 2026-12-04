# 04_alignment: one MAFFT alignment per family

`align.sbatch [family dir]` (array of 32 tasks, `module load mafft/7.526`): `mafft --auto --thread 8 --quiet` on every
`<family dir>/*.fa` of `$THERMO_WORK`, written to `<family dir>/aln/<COG>.aln`. Resume-safe (an existing alignment is
skipped). The default family directory is `fam_Bacteria`.

Commands as run (from `$THERMO_WORK`, after sourcing `config.sh`):

    sbatch $PIPELINE/04_alignment/align.sbatch                      # fam_Bacteria (measured temperatures)
    sbatch $PIPELINE/04_alignment/align.sbatch fam_Archaea
    sbatch $PIPELINE/04_alignment/align.sbatch pred/fam_Bacteria    # the set of the paper's main analyses
    sbatch $PIPELINE/04_alignment/align.sbatch pred/fam_Archaea
    sbatch $PIPELINE/04_alignment/align.sbatch arc2/fam_Archaea

The argument is the only thing that differs between the runs; the launcher takes it as `$1`. The five invocations above
are inferred from the alignment directories that the later steps read; the submit lines themselves were not logged.
