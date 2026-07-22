# Cross-Screen Drug-Identity Transport Audit

The empirical mean response for each drug was learned in the other screen. When the same biological model existed in both resources, it was excluded from the source-screen mean before scoring the target model.

The result is a platform-transport benchmark, not an estimate of intrinsic pharmacological potency. It may retain differences in concentration ranges, assay design and curve fitting.

## Results

| target_screen   | method                      |   n_models |   mean_spearman |   ci95_lower |   ci95_upper |   delta_cross_vs_within |   delta_cross_vs_within_ci_lower |   delta_cross_vs_within_ci_upper |
|:----------------|:----------------------------|-----------:|----------------:|-------------:|-------------:|------------------------:|---------------------------------:|---------------------------------:|
| GDSC2           | cross_screen_drug_identity  |         10 |        0.5      |  0.16        |     0.8      |               -0.281056 |                            -0.66 |                             0.06 |
| GDSC2           | epdri_class_prior           |         10 |        0.784078 |  0.670292    |     0.885438 |              nan        |                           nan    |                           nan    |
| GDSC2           | within_screen_drug_identity |         10 |        0.78     |  0.7         |     0.86     |              nan        |                           nan    |                           nan    |
| PRISM           | cross_screen_drug_identity  |          8 |        0.375    |  0.05        |     0.675    |               -0.046775 |                            -0.55 |                             0.5  |
| PRISM           | epdri_class_prior           |          8 |        0.383461 |  0.0685854   |     0.68516  |              nan        |                           nan    |                           nan    |
| PRISM           | within_screen_drug_identity |          8 |        0.425    |  1.38778e-17 |     0.75     |              nan        |                           nan    |                           nan    |

## Post-result PRISM panel-composition diagnostic

This diagnostic was added after the primary results and is not a prespecified robustness test.

| omitted_drug   |   n_drugs |   n_models |   mean_within_model_spearman | analysis_status                          |
|:---------------|----------:|-----------:|-----------------------------:|:-----------------------------------------|
| none           |         5 |          8 |                       0.7125 | post_result_panel_composition_diagnostic |
| afatinib       |         4 |          8 |                       0.625  | post_result_panel_composition_diagnostic |
| dacomitinib    |         4 |          8 |                       0.425  | post_result_panel_composition_diagnostic |
| erlotinib      |         4 |          8 |                       0.7    | post_result_panel_composition_diagnostic |
| gefitinib      |         4 |          8 |                       0.875  | post_result_panel_composition_diagnostic |
| osimertinib    |         4 |          8 |                       0.85   | post_result_panel_composition_diagnostic |

## Raw model-wise cross-screen consistency

|   n_models |   mean_spearman |   minimum_spearman |   maximum_spearman |   bootstrap_ci95_lower |   bootstrap_ci95_upper | interpretation                                               |
|-----------:|----------------:|-------------------:|-------------------:|-----------------------:|-----------------------:|:-------------------------------------------------------------|
|          7 |        0.514286 |               -0.4 |                  1 |               0.114286 |               0.857143 | coarse four-rank distribution; not a reliability coefficient |
