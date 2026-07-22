# Fixed ESM-by-Drug Interaction Validation

- Outer split: complete biological cell model holdout.
- Inner split: grouped by biological model for ridge-alpha selection.
- Target: within-model centered negative LN(IC50).
- Fixed variant features: three ESM-2 35M delta norms; no fine-tuning.
- Fixed drug features: eight RDKit physicochemical descriptors from PRISM 19Q4 structures.
- Evaluable outer models: 5; model-drug observations: 20.

## Results

| method                    |   n_outer_models |   mean_spearman |   mean_ndcg |   mean_mrr |   mean_pairwise_concordance |   spearman_ci95_lower |   spearman_ci95_upper |   delta_vs_epdri |   delta_vs_epdri_ci95_lower |   delta_vs_epdri_ci95_upper |   delta_vs_loo_global |   delta_vs_loo_global_ci95_lower |   delta_vs_loo_global_ci95_upper |
|:--------------------------|-----------------:|----------------:|------------:|-----------:|----------------------------:|----------------------:|----------------------:|-----------------:|----------------------------:|----------------------------:|----------------------:|---------------------------------:|---------------------------------:|
| additive                  |                5 |        0.76     |    0.931259 |        0.8 |                    0.833333 |               0.56    |              0.92     |      -0.00691033 |                  -0.0789466 |                  0.0475445  |             0.079528  |                       0          |                         0.16     |
| drug_descriptor           |                5 |        0.76     |    0.931259 |        0.8 |                    0.833333 |               0.56    |              0.92     |      -0.00691033 |                  -0.0789466 |                  0.0475445  |             0.079528  |                       0          |                         0.16     |
| epdri_class_prior         |                5 |        0.767046 |    0.927805 |        0.8 |                    0.816667 |               0.57731 |              0.918947 |       0          |                   0         |                  0          |             0.0864383 |                      -0.00105336 |                         0.167046 |
| esm_drug_interaction      |                5 |        0.72     |    0.916752 |        0.8 |                    0.8      |               0.52    |              0.88     |      -0.0465823  |                  -0.116783  |                  0.0205267  |             0.039856  |                       0          |                         0.12     |
| esm_only_negative_control |                5 |        0        |    0.772884 |        0.4 |                    0.5      |               0       |              0        |      -0.767806   |                  -0.918947  |                 -0.57731    |            -0.681368  |                      -0.88       |                        -0.52     |
| loo_global_drug           |                5 |        0.68     |    0.902244 |        0.8 |                    0.766667 |               0.52    |              0.88     |      -0.0864383  |                  -0.167046  |                  0.00105336 |             0         |                       0          |                         0        |

## Prespecified gate

```json
{
  "passed": false,
  "rule": "mean Spearman exceeds both frozen EPDRI and LOO-global baselines, with improvement over LOO-global in at least half of outer models",
  "interaction_mean_spearman": 0.72,
  "epdri_mean_spearman": 0.7670462766947299,
  "loo_global_mean_spearman": 0.6799999999999999,
  "positive_outer_models_vs_loo_global": 1,
  "n_outer_models": 5,
  "boltz2_decision": "do_not_run_for_predictive_claim"
}
```

## Interpretation

This small benchmark is a leakage-controlled feasibility analysis. Failure of the interaction gate does not establish equivalence or prove that structural features lack value. It prevents a predictive Boltz-2 escalation because five outer models cannot support a stable additional feature comparison.
