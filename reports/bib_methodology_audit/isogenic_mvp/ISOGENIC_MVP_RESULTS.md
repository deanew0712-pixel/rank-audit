# Minimal isogenic EGFR-TKI benchmark results

This report implements protocol v0.1.0. It is descriptive and does not estimate a random-effects variance component.

## Coverage

- Curated programmes: 5 (4 peer-reviewed; one poster programme).
- Variant-drug edges meeting the frozen three-programme gate: 5.
- G719S lacks three exact afatinib programmes and therefore does not meet the paired-primary-drug gate; it remains a documented coverage gap.

## Programme-level heterogeneity

| variant   | drug        |   n_programmes |   n_laboratory_clusters |   median_ic50_nm |   minimum_ic50_nm |   maximum_ic50_nm |   fold_range |   mad_log10_ic50 | meets_three_programme_gate   |
|:----------|:------------|---------------:|------------------------:|-----------------:|------------------:|------------------:|-------------:|-----------------:|:-----------------------------|
| G719S     | afatinib    |              1 |                       1 |            1.500 |             1.500 |             1.500 |        1.000 |            0.000 | False                        |
| G719S     | osimertinib |              3 |                       3 |           55.400 |            34.920 |           158.000 |        4.525 |            0.200 | True                         |
| L861Q     | afatinib    |              4 |                       3 |            0.875 |             0.200 |             3.600 |       18.000 |            0.398 | True                         |
| L861Q     | osimertinib |              5 |                       4 |           13.670 |             4.500 |            35.800 |        7.956 |            0.254 | True                         |
| S768I     | afatinib    |              3 |                       2 |            1.500 |             0.700 |             2.100 |        3.000 |            0.146 | True                         |
| S768I     | osimertinib |              4 |                       3 |           58.500 |            48.100 |            85.500 |        1.778 |            0.075 | True                         |

Absolute IC50 values varied across programmes, including an 18-fold range for L861Q-afatinib. A raw afatinib-lower direction was observed in every paired L861Q and S768I programme, but this direction is not interpreted as genotype-specific without the L858R drug-identity anchor below.

## Paired-drug direction

| variant   |   n_paired_programmes |   n_laboratory_clusters |   n_afatinib_lower_ic50 |   direction_proportion |   reporting_bound_lower |   reporting_bound_upper |   median_log10_ratio |   minimum_log10_ratio |   maximum_log10_ratio |
|:----------|----------------------:|------------------------:|------------------------:|-----------------------:|------------------------:|------------------------:|---------------------:|----------------------:|----------------------:|
| G719S     |                     1 |                       1 |                       1 |                  1.000 |                   1.000 |                   1.000 |                2.023 |                 2.023 |                 2.023 |
| L858R     |                     3 |                       2 |                       2 |                  0.667 |                   0.667 |                   0.667 |                1.014 |                -0.290 |                 1.097 |
| L861Q     |                     4 |                       3 |                       4 |                  1.000 |                   1.000 |                   1.000 |                1.147 |                 0.998 |                 1.352 |
| S768I     |                     3 |                       2 |                       3 |                  1.000 |                   1.000 |                   1.000 |                1.656 |                 1.360 |                 1.845 |

## Prespecified temporal split

| variant   | split       |   n_paired_programmes |   n_laboratory_clusters |   n_afatinib_lower_ic50 |   direction_proportion |   median_log10_osimertinib_to_afatinib_ratio |
|:----------|:------------|----------------------:|------------------------:|------------------------:|-----------------------:|---------------------------------------------:|
| G719S     | development |                     1 |                       1 |                       1 |                  1.000 |                                        2.023 |
| L861Q     | development |                     2 |                       2 |                       2 |                  1.000 |                                        1.126 |
| L861Q     | validation  |                     2 |                       2 |                       2 |                  1.000 |                                        1.196 |
| S768I     | development |                     1 |                       1 |                       1 |                  1.000 |                                        1.845 |
| S768I     | validation  |                     2 |                       2 |                       2 |                  1.000 |                                        1.508 |

The development direction was reproduced in the available validation programmes for L861Q and S768I. The split remains descriptive because each cell contains only one or two programmes and Banno 2016 and Oiki 2025 share a laboratory lineage.

## Drug-identity control

| programme_id             | split       | laboratory_cluster    |   afatinib |   osimertinib |   log10_osimertinib_to_afatinib_ratio | paired_l858r_anchor_available   | anchor_status                                   |
|:-------------------------|:------------|:----------------------|-----------:|--------------:|--------------------------------------:|:--------------------------------|:------------------------------------------------|
| BANNO_2016_CAS           | development | KINDAI_SHARED_AUTHORS |      0.200 |         2.500 |                                 1.097 | True                            | paired L858R afatinib and osimertinib available |
| MASUZAWA_2017_ONCOTARGET | development | KEIO_YASUDA           |      0.600 |         6.200 |                                 1.014 | True                            | paired L858R afatinib and osimertinib available |
| OIKI_2025_CELLS          | validation  | KINDAI_SHARED_AUTHORS |      0.390 |         0.200 |                                -0.290 | True                            | paired L858R afatinib and osimertinib available |
| SHI_2023_APSB            | validation  | nan                   |    nan     |       nan     |                               nan     | False                           | paired L858R values not reported                |

A paired L858R anchor was available in three of four primary programmes: two of two development programmes and one of two validation programmes. Shi 2023 did not report paired L858R values, so the strong-baseline control could not be applied to that validation programme.

| programme_id             | split       | laboratory_cluster    | variant   |   afatinib |   osimertinib |   uncommon_log10_ratio |   l858r_log10_ratio |   genotype_by_drug_log10_contrast |   ratio_of_drug_ratios | uncommon_afatinib_lower_ic50   | l858r_afatinib_lower_ic50   | drug_order_differs_from_l858r   |
|:-------------------------|:------------|:----------------------|:----------|-----------:|--------------:|-----------------------:|--------------------:|----------------------------------:|-----------------------:|:-------------------------------|:----------------------------|:--------------------------------|
| MASUZAWA_2017_ONCOTARGET | development | KEIO_YASUDA           | G719S     |      1.500 |       158.000 |                  2.023 |               1.014 |                             1.008 |                 10.194 | True                           | True                        | False                           |
| BANNO_2016_CAS           | development | KINDAI_SHARED_AUTHORS | L861Q     |      0.500 |         9.000 |                  1.255 |               1.097 |                             0.158 |                  1.440 | True                           | True                        | False                           |
| MASUZAWA_2017_ONCOTARGET | development | KEIO_YASUDA           | L861Q     |      3.600 |        35.800 |                  0.998 |               1.014 |                            -0.017 |                  0.962 | True                           | True                        | False                           |
| OIKI_2025_CELLS          | validation  | KINDAI_SHARED_AUTHORS | L861Q     |      0.200 |         4.500 |                  1.352 |              -0.290 |                             1.642 |                 43.875 | True                           | False                       | True                            |
| BANNO_2016_CAS           | development | KINDAI_SHARED_AUTHORS | S768I     |      0.700 |        49.000 |                  1.845 |               1.097 |                             0.748 |                  5.600 | True                           | True                        | False                           |
| OIKI_2025_CELLS          | validation  | KINDAI_SHARED_AUTHORS | S768I     |      1.500 |        68.000 |                  1.656 |              -0.290 |                             1.946 |                 88.400 | True                           | False                       | True                            |

L858R showed the same afatinib-lower order in the two development programmes, so those raw uncommon-variant directions do not exceed drug identity. In Oiki 2025, afatinib and osimertinib IC50 values were 0.39 and 0.20 nM for L858R, 0.20 and 4.50 nM for L861Q, and 1.50 and 68.0 nM for S768I, producing programme-internal genotype-by-drug order reversals. Oiki and development-set Banno share four authors and Kindai University affiliations: the calendar split provides temporal separation but not laboratory separation. This result is a positive control for identifiability, not laboratory-independent genotype-specific efficacy evidence. No exact paired Ba/F3 WT or exon-19-deletion anchor was available in the qualifying programmes.

The reporting bounds collapse to the observed proportion only within programmes whose complete tables or figures establish that both drugs were tested and numerically reported. They do not bound unpublished programmes; publication bias remains unidentified.

## Independence qualification

Banno 2016 and Oiki 2025 are separate experimental programmes but share four authors and Kindai University affiliations. L861Q therefore represents four programmes from three laboratory clusters; S768I represents three programmes from two clusters. No inferential p-value treats these programmes as exchangeable independent studies.
