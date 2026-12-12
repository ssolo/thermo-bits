# 08_plm_structure: structure-conditioned language model scores, burial, meltome

Two work directories: sequence picking, structure mapping and the acceptance curves run on CPUs in `$THERMO_WORK`;
folding and scoring run on GPUs in `$PLM_WORK` (sets in `$PLM_WORK/sets/<set>`; `$PLM_SETS` is the same directory as
seen from the CPU jobs). Submit after sourcing `config.sh`: CPU jobs from `$THERMO_WORK` (the acceptance curves from
`$THERMO_WORK/plm_tilt`), GPU jobs from `$PLM_WORK`.

| script | does | reads | writes |
|---|---|---|---|
| `pick_plm.sbatch`, `pick_plm.py alndir out n bins maxlen` | per family n thermophile and n mesophile sequences, each from a different order, same orders per phylum (one draw); run with n = 8 (`plm`) and 16 (`plm16`) | `pred/fam_Bacteria/aln` | set directories `plm`, `plm16` (`seqs.fa`, `map.tsv`, `aln/`) |
| `install.sbatch` | venv, OmegaFold checkout and weights, ProSST-2048 files (downloads) | - | `$PLM_WORK` environment |
| `fold.sbatch <set>`, `fold_rev.sbatch <set>` | OmegaFold (model 1) on 32 slices of `sets/<set>/seqs.fa`; the second worker takes each slice from the long end | `seqs.fa` | `sets/<set>/pdb/<id>.pdb` |
| `tokscore.sbatch <set>`, `prosst_score.py` | ProSST structure tokens of the models, then ProSST-2048 log-probabilities | `pdb/` | `sets/<set>/score/*.npz` |
| `esmif_install.sbatch`, `esmif_score.sbatch <set>`, `esmif_score.py` | second model: ESM-IF1 scores of the same structures | `seqs.fa`, `pdb/` | `sets/<set>/score_if/slice<k>.npz` |
| `esmif_analyze.py <tsu set dir> <plm set dir> <out prefix>` | the same comparison from the ESM-IF1 scores, their calibration against measured stability changes, and the families scored by both models | set directories with `score_if/` | printed summary (`results/plm/summary_esmif.txt`) |
| `plm_analyze.py <set dir> <out prefix>` | thermophile against mesophile from the ProSST scores, per protein and per substitution | `map.tsv`, `aln/`, `score/*.npz` | `<prefix>.proteins.tsv`, `.logratio.{hot,meso}.tsv` (`results/plm/full.*`) |
| `site_test.py` | per alignment column: excess against the cost of substitutions at the site | set directory | `<prefix>.site.tsv` (`results/plm/full.site.tsv`) |
| `accept_curves2.sbatch`, `accept_curves2.py <set dir> out.npz` | per-family histograms of accepted and possible substitutions against ProSST score and pair identity | `$PLM_SETS/plm` | `accept_curves2.npz` (`results/plm/accept_curves2.npz`, input of `code/analysis/tilt_*.py`) |
| `tsu_prep.py`, `tsu_calib.py <set dir> <out prefix>` | ProSST score against measured stability changes (Tsuboyama et al. 2023) | third-party tables | `tsu.bins.tsv` (`results/plm/tsu/`) |
| `struct_map.sbatch` | which sequences of the alignments have an identical AFDB structure | `$GTDB_STRUCTURE_DB` (read only) | `st/hits.tsv` |
| `struct_burial.sbatch` (0-2), `struct_burial.py hits.tsv alndir out.tsv` | burial per alignment column from AFDB models (task 0); per-column information with `PERCOL=1` of `05_counts/analyze_x.py` (tasks 1, 2) | `st/hits.tsv`, alignments, `chains.tsv` | `st/burial.tsv`, `st/percol_hot60_n16.tsv`, `st/percol_hot60_n8_tm.tsv` (`data/structure/`) |
| `meltome.py`, `meltome_fam.py` | Meltome atlas (Jarzab et al. 2020): melting against growth temperature, and per family | third-party tables | meltome tables |

External code, not in this repository: `tokscore.sbatch` calls `$AFDB_TOK/code/prosst_fast.py` (ProSST structure
tokeniser from a separate project checkout); OmegaFold, ProSST and ESM-IF1 are installed by the two install launchers.

Usage lines of the Python scripts are in their docstrings. The printed summaries of `plm_analyze.py` and
`esmif_analyze.py` are `results/plm/full_summary.txt` and `results/plm/summary_esmif.txt`.
