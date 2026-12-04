# 02_ogt: growth temperatures from gene content

The optimal growth temperature (OGT) of every genome is predicted from the number of
proteins it has in each of 4,789 root-level COGs of eggNOG 5, following Koldaeva et al.,
bioRxiv 10.64898/2026.06.29.735159 (2026): gradient-boosted trees trained on genomes
with a measured OGT, to which noise is added during training (genes lost and gained at
random), so that the prediction does not rest on the presence of single genes and holds
for incomplete genomes.

## Model

For each of ten splits of the measured genomes into training and held-out genomes
(splits by phylum, those of Koldaeva et al.):

1. the count vector of every training genome is copied 100 times with noise: in each
   copy every gene is lost with a Poisson rate drawn from an exponential distribution of
   mean 1.0 per copy of the gene, and genes are gained at a Poisson rate drawn from an
   exponential distribution of mean 0.1 per COG;
2. a gating classifier (XGBoost, classes weighted to balance) is trained to separate
   genomes of 45 degrees C or above from the others;
3. two regressors (XGBoost, squared error) are trained, one on the genomes below 45
   degrees C and one on those at or above (and, for each, the 10% and 90% quantile
   regressors, which the paper does not use).

The prediction of a split is `p_low * regressor_low + p_high * regressor_high`, with the
probabilities of the gating classifier. We report the mean over the ten splits
(`ogt_pred`), the standard deviation over splits (`sd_splits`) and the mean probability
of the high class (`p_hot`).

XGBoost parameters: 500 trees, learning rate 0.05, depth 5, subsample 0.7, columns per
tree 0.7, L1 1.0, L2 2.0, minimal child weight 5, histogram method; seed 42 + split.

## Scripts, in order

| script | does | input | output |
|---|---|---|---|
| `train_ogt_model.sbatch`, `train_ogt_model.py <split>` | trains the model of one split (array of ten) | `$OGT_TRAINING_DIR/ogt_cog.csv` (3,677 genomes by COG counts, with the measured OGT), `input_data/COGs/phylum/train_annot_phylum_tax_level_split_<s>` | `$OGT_MODEL_DIR/refit_split_<s>.pkl` |
| `assemble_ogt_model.py $OGT_MODEL_DIR` | collects the ten models | the ten files | `ogt_robust_refit10.pkl` (92 MB; data archive) |
| `predict.sbatch` | applies the quality filter, counts proteins per root COG and genome, writes the genome table, and calls `predict_ogt.py` | GTDB proteome database | `cogcounts.tsv`, `genomes_all.tsv`, `pred_ogt.tsv` |
| `predict_ogt.py cogcounts.tsv pred_ogt.tsv` | predicts all genomes and validates (below) | `cogcounts.tsv`, the model, `$THERMO_WORK/annots/test_annot_phylum_tax_level_split_<s>` | `pred_ogt.tsv` |
| `build_master_table.py` | joins temperatures, taxonomy, genome features and covariates | `data/genomes/source/`, `data/rate_cov.tsv` | `data/genomes/master_genomes.tsv.gz` |

Environment of the runs: Python 3.11.4, xgboost 3.1.1, scikit-learn 1.6.1, numpy 2.2.3,
pandas 2.2.3; DuckDB 1.5.4.

## Validation (log of the run that produced `pred_ogt.tsv`)

Our COG counts against those of the training table, for the 3,543 of 3,677 training
genomes that are in our database: 99.2% of the cells are identical and presence or
absence agrees in 99.8%.

Held-out genomes (every genome is predicted by the models of the splits in which it was
not used for training; 10,069 predictions over the ten splits): RMSE 6.98 K, mean
absolute error 5.01 K, r = 0.834. By measured temperature:

| measured (degrees C) | n | mean prediction | RMSE (K) | predicted >= 60 | predicted 20 to 40 |
|---|---|---|---|---|---|
| below 20 | 793 | 26.5 | 12.53 | 0.00 | 1.00 |
| 20 to 40 | 7,731 | 29.7 | 5.10 | 0.00 | 0.97 |
| 40 to 50 | 536 | 38.6 | 10.40 | 0.02 | 0.65 |
| 50 to 60 | 471 | 47.1 | 11.66 | 0.09 | 0.32 |
| 60 to 75 | 364 | 59.0 | 9.15 | 0.48 | 0.04 |
| 75 or above | 174 | 79.2 | 8.26 | 1.00 | 0.00 |

Predictions are pulled toward the mesophile range (genomes measured at 50 to 60 degrees C
are predicted at 47.1 degrees C on average, and a third of them at 20 to 40). The
classes of the paper are defined on the predicted temperature, and the analysis is
repeated on the genomes with measured temperatures (SI Appendix, sections S1 and S2).

## What is not here

The training table `ogt_cog.csv` and the split files are those of Koldaeva et al. (2026)
and are distributed with that study. The held-out lists (`annots/`) and the fitted model
are in the data archive.
