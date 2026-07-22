# Public Quantitative Drug-Sensitivity Audit

## Locked interpretation

- Unit of independence: one biological cell model-drug pair.
- Multiple EGFR variants in one model are retained as a compound genotype and never counted as separate drug-response observations.
- The 31-patient clinical outcomes were not read or used by this script.
- GDSC2 is suitable for public quantitative ranking validation; it is not a clinical efficacy dataset.

## Feasibility gates

| gate             | passed   | observed                                      | threshold                                          |
|:-----------------|:---------|:----------------------------------------------|:---------------------------------------------------|
| external_ranking | True     | 21 models; 4 TKIs; 84 model-drug observations | >=5 models; >=3 TKIs; >=15 model-drug observations |
| uncommon_variant | True     | 3 models; 3 buckets (G719X; L861Q; S768I)     | >=3 uncommon/PACC models across >=2 buckets        |
| cross_dataset    | False    | PRISM not yet audited                         | >=3 matched TKIs and >=5 models in each source     |

## Coverage

- EGFR-mutant models in current CMP mutation summary: 27.
- EGFR-mutant models with at least one mapped GDSC2 TKI response: 21.
- Unique model-drug observations: 84.
- Mapped TKI set: afatinib, erlotinib, gefitinib, osimertinib.

## Model classes

| primary_class   | major_uncommon_or_pacc   |   n_models |
|:----------------|:-------------------------|-----------:|
| classical_like  | False                    |          8 |
| classical_like  | True                     |          1 |
| pacc            | True                     |          2 |
| t790m_like      | False                    |          1 |
| unknown         | False                    |         15 |

## Source assets

| asset                      | version       | source_url                                                                    | local_path                                                                         |    bytes | sha256                                                           | file_modified_utc                |
|:---------------------------|:--------------|:------------------------------------------------------------------------------|:-----------------------------------------------------------------------------------|---------:|:-----------------------------------------------------------------|:---------------------------------|
| GDSC2 fitted dose response | GDSC2 27Oct23 | https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx | data/public_drug_sensitivity/gdsc2_27Oct23/GDSC2_fitted_dose_response_27Oct23.xlsx | 22112537 | 0e99120a14a003dcbd3c27c020f1cfd35e38ee091067a2406f66c0d4dbc1c899 | 2026-07-20T06:23:44.430000+00:00 |
| CMP screened compounds     | release 8.5   | https://cmp.cog.sanger.ac.uk/download/screened_compounds_rel_8.5.csv          | data/public_drug_sensitivity/gdsc2_27Oct23/screened_compounds_rel_8.5.csv          |    46414 | d3cbb8b595980b36bf92d54af1da1dd995d2e2ce624c7cc70aacf2a754dce782 | 2026-07-20T06:20:10.810000+00:00 |
| CMP mutation summary       | 20260316      | https://cog.sanger.ac.uk/cmp/download/mutations_summary_20260316.zip          | data/public_drug_sensitivity/gdsc2_27Oct23/mutations_summary_20260316.zip          |   534613 | 7266cd47e96a49785d4c5ff9923f8aa4e31339c1cc8169e5afe45ff0135b7f34 | 2026-07-20T06:20:17.480000+00:00 |

## Mapped compound records

|   DRUG_ID | DRUG_NAME   | TARGET             | TARGET_PATHWAY   |
|----------:|:------------|:-------------------|:-----------------|
|         1 | Erlotinib   | EGFR               | EGFR signaling   |
|       363 | PF-00299804 | EGFR, ERBB2, ERBB4 | RTK signaling    |
|      1010 | Gefitinib   | EGFR               | EGFR signaling   |
|      1032 | Afatinib    | EGFR, ERBB2        | EGFR signaling   |
|      1168 | Erlotinib   | EGFR               | EGFR signaling   |
|      1377 | Afatinib    | EGFR, ERBB2        | EGFR signaling   |
|      1919 | Osimertinib | EGFR               | EGFR signaling   |

## Limitations fixed before modelling

- Cell-line lineage and co-alterations may affect absolute sensitivity; primary evaluation must therefore use within-model drug ranking and grouped resampling.
- The mutation summary is a current CMP release whereas fitted responses are GDSC2 27Oct23; model identifiers, not names, are the join key.
- Unknown/non-kinase-domain EGFR variants are preserved for audit but excluded from the primary EPDRI class-prior comparison.
- PRISM remains necessary for cross-source confirmation; until audited, the cross-dataset gate is failed by design.
