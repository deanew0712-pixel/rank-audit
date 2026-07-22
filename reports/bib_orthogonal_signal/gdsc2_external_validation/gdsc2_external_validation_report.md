# Frozen EPDRI Prior: GDSC2 External Quantitative Validation

## Design

- Primary endpoint: within-cell-model ranking of four EGFR TKIs by LN(IC50); lower observed LN(IC50) means greater sensitivity.
- Primary metric: mean within-model Spearman correlation, clustered by biological cell model.
- EPDRI input: frozen class-drug prior only. No GDSC2 value and no patient outcome was used to alter it.
- Models with an unknown EPDRI mutation class were excluded before scoring.
- The leave-one-model-out drug-identity baseline estimates each drug's empirical mean response without using the held-out model. It may capture pharmacology and screen-design effects and is not labelled intrinsic potency.

## Primary result

| endpoint   | metric   | method            |   n_models |   point_mean |   bootstrap_mean |   ci95_lower |   ci95_upper |   delta_vs_oncokb |   delta_vs_oncokb_ci_lower |   delta_vs_oncokb_ci_upper |   delta_vs_loo_global |   delta_vs_loo_global_ci_lower |   delta_vs_loo_global_ci_upper |
|:-----------|:---------|:------------------|-----------:|-------------:|-----------------:|-------------:|-------------:|------------------:|---------------------------:|---------------------------:|----------------------:|-------------------------------:|-------------------------------:|
| LN_IC50    | spearman | epdri_class_prior |         10 |     0.784078 |         0.783926 |    0.670292  |     0.88111  |          0.628052 |                   0.439765 |                  0.788406  |             0.0041545 |                      -0.116199 |                       0.107324 |
| LN_IC50    | spearman | loo_global_drug   |         10 |     0.78     |         0.779772 |    0.7       |     0.86     |          0.623897 |                   0.392702 |                  0.82      |             0         |                       0        |                       0        |
| LN_IC50    | spearman | oncokb_exact      |         10 |     0.154919 |         0.155875 |   -0.0258199 |     0.387298 |          0        |                   0        |                  0         |            -0.623897  |                      -0.82     |                      -0.392702 |
| LN_IC50    | spearman | uninformative     |         10 |     0        |         0        |    0         |     0        |         -0.155875 |                  -0.387298 |                  0.0258199 |            -0.779772  |                      -0.86     |                      -0.7      |

## Exact paired tests

| endpoint   | metric   | comparison                           |   n_models |   mean_paired_difference |   two_sided_exact_p |
|:-----------|:---------|:-------------------------------------|-----------:|-------------------------:|--------------------:|
| LN_IC50    | spearman | epdri_class_prior_vs_oncokb_exact    |         10 |               0.629159   |          0.00195312 |
| LN_IC50    | spearman | epdri_class_prior_vs_loo_global_drug |         10 |               0.00407831 |          0.9375     |

## Uncommon/PACC coverage

| SANGER_MODEL_ID   | CELL_LINE_NAME   | protein_variants   | primary_class   |
|:------------------|:-----------------|:-------------------|:----------------|
| SIDM00837         | SW48             | G719S              | pacc            |
| SIDM01027         | KYSE-450         | S768I              | pacc            |
| SIDM01029         | KYSE-270         | L861Q              | classical_like  |

## Interpretation boundary

This benchmark tests ranking transport to public cell-line pharmacology, not clinical benefit. The three uncommon/PACC models are retained as individual coverage examples only; they do not support subgroup inference or a pooled comparison. Non-detection of an increment is not interpreted as equivalence or evidence that a moderate effect is absent.
