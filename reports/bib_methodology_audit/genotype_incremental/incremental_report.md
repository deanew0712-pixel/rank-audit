# Genotype-Specific Increment Beyond Drug Identity

Drug-only and drug-plus-class-by-drug models were evaluated with complete biological-model holdout and grouped inner regularization selection. Confidence intervals quantify compatibility with the observed small benchmark; they are not equivalence intervals.

| screen   | method                         |   n_outer_models |   mean_spearman |   ci95_lower |   ci95_upper |   delta_interaction_vs_drug_only |   delta_ci95_lower |   delta_ci95_upper |   positive_outer_models_interaction_vs_drug_only |
|:---------|:-------------------------------|-----------------:|----------------:|-------------:|-------------:|---------------------------------:|-------------------:|-------------------:|-------------------------------------------------:|
| GDSC2    | drug_identity_mean             |               10 |          0.78   |       0.7    |       0.86   |                        nan       |        nan         |           nan      |                                              nan |
| GDSC2    | drug_only_ridge                |               10 |          0.78   |       0.7    |       0.86   |                        nan       |        nan         |           nan      |                                              nan |
| GDSC2    | drug_plus_genotype_interaction |               10 |          0.78   |       0.7    |       0.86   |                          0       |          0         |             0      |                                                0 |
| PRISM    | drug_identity_mean             |                8 |          0.7125 |       0.5    |       0.875  |                        nan       |        nan         |           nan      |                                              nan |
| PRISM    | drug_only_ridge                |                8 |          0.7125 |       0.5    |       0.875  |                        nan       |        nan         |           nan      |                                              nan |
| PRISM    | drug_plus_genotype_interaction |                8 |          0.8125 |       0.6375 |       0.9375 |                          0.10062 |          0.0246875 |             0.1875 |                                                5 |
