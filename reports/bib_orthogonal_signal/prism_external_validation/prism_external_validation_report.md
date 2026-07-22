# PRISM External and Cross-Source Validation

- PRISM classifiable EGFR-mutant models: 8.
- PRISM TKI set: afatinib, dacomitinib, erlotinib, gefitinib, osimertinib.
- Cross-dataset gate: PASS (7 models, 4 TKIs).
- The MTS010 preference, STR requirement and fallback to highest curve-fit R-squared were specified without reference to potency magnitude or drug-rank outcomes.
- PC3 was excluded before potency or rank inspection because its resource-level identity/tissue labels conflict.

## PRISM rank validation

| method            |   n_models |   mean_spearman |   ci95_lower |   ci95_upper |
|:------------------|-----------:|----------------:|-------------:|-------------:|
| epdri_class_prior |          8 |        0.342491 |     0.13466  |     0.550322 |
| loo_global_drug   |          8 |        0.7125   |     0.5      |     0.8875   |
| oncokb_exact      |          8 |        0.064059 |    -0.220971 |     0.349089 |
| uninformative     |          8 |        0        |     0        |     0        |

## Exact paired tests

| comparison                           |   n_models |   mean_paired_spearman_difference |   paired_difference_ci95_lower |   paired_difference_ci95_upper |   two_sided_exact_p |
|:-------------------------------------|-----------:|----------------------------------:|-------------------------------:|-------------------------------:|--------------------:|
| epdri_class_prior_vs_oncokb_exact    |          8 |                          0.278432 |                       0.045952 |                       0.51022  |           0.09375   |
| epdri_class_prior_vs_loo_global_drug |          8 |                         -0.370009 |                      -0.607304 |                      -0.110636 |           0.0390625 |

## GDSC2-PRISM consistency

| model_id   | cell_line   |   n_matched_drugs |   spearman_gdsc_ln_ic50_vs_prism_auc |   spearman_gdsc_auc_vs_prism_auc |
|:-----------|:------------|------------------:|-------------------------------------:|---------------------------------:|
| SIDM00237  | PC-14       |                 4 |                                  1   |                              0.8 |
| SIDM00341  | LOU-NH91    |                 4 |                                 -0.4 |                              0.4 |
| SIDM00745  | NCI-H1650   |                 4 |                                  0   |                              0.8 |
| SIDM00759  | NCI-H1975   |                 4 |                                  1   |                              1   |
| SIDM00837  | SW48        |                 4 |                                  0.8 |                             -0.2 |
| SIDM01029  | KYSE-270    |                 4 |                                  0.4 |                              0.8 |
| SIDM01067  | HCC-827     |                 4 |                                  0.8 |                              0.8 |

## Interpretation

Cross-source agreement is itself an audited property. Weak agreement limits the attainable performance of any model trained on one screen and evaluated on the other and must not be hidden by pooling the datasets.
