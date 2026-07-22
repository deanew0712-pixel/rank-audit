# Supplementary Methods and Results

## S1. Audit Protocol and Amendment

The original quantitative-signal sequence was frozen on 20 July 2026 before the GDSC2, PRISM, ESM-8M interaction and Boltz stopping analyses; those analyses were not changed afterward. Following methodological critique, cross-screen transport, categorical genotype increment, ESM capacity sensitivity, the literature terminology audit and the minimal isogenic benchmark were added as a 22 July post-result layer. A further same-day correction applied an L858R drug-identity anchor to the isogenic release and reported its already specified calendar split. Each correction is versioned and labelled post-result; none is described as preregistered before the original response results.

The final staged sequence was:

1. Verify source provenance, biological-model identity, response-label uniqueness and genotype coverage.
2. Compare the frozen case model with a tied null, exact-variant OncoKB reference and leave-one-model-out drug-identity baseline.
3. Transport drug-identity ranks between screens without target-screen recalibration.
4. Test drug-plus-genotype and frozen ESM-by-drug increment using complete-model outer holdout and grouped inner validation.
5. Escalate to Boltz-2 only if an upstream interaction produced a stable model-level increment.
6. Retain post-lock contradictions without updating the evaluated release.
7. Curate programme-level isogenic evidence without pooling cellular systems, endpoints or variant subtypes.

Feasibility and performance were deliberately separated. A passed coverage gate means that the predefined computation could be performed. It does not mean that the model passed external validation.

The institutional patient-outcome file was not accessed by any supplementary script. It was not used for feature selection, fitting, hyperparameter selection, stopping, subgroup definition or significance testing.

## S2. Response-Label and Identity Audit

### S2.1 GDSC2

The official GDSC2 27 October 2023 dose-response matrix was linked to Cell Model Passports by Sanger model identifier. The audit retained one row per biological model-drug pair. Four EGFR TKIs were available: afatinib, erlotinib, gefitinib and osimertinib. Twenty-one EGFR-mutant models supplied 84 unique labels. Ten models could be assigned a frozen EPDRI class and contributed 40 primary rows.

Mutation classification was completed from protein variants before response scores were calculated. Models with unresolved or unsupported classes remained in the coverage table and were excluded from frozen-prior scoring. This was a mapping limitation, not a response-based exclusion.

### S2.2 PRISM

The official PRISM Repurposing secondary-screen 19Q4 version 4 curve-parameter file was used. Five TKIs were identified by normalized compound name. Only STR-passing models were retained. The MTS010 technical redo was preferred when available; otherwise the converged curve with the highest fit R-squared was selected. This hierarchy was defined from release guidance and curve-fit quality without reference to potency magnitude or model rank.

Cell-line names were normalized and linked to Cell Model Passports. PC3 was excluded before potency or rank inspection because PRISM mapped `PC3_PROSTATE`, whereas the corresponding Cell Model Passports/GDSC label was `PC-3 [JPC-3]`, creating an unresolved tissue and identity conflict. No ambiguous identity was resolved using response similarity.

PRISM supplied 40 evaluable labels across eight classifiable models and five TKIs. Seven models and four TKIs overlapped GDSC2.

## S3. Ranking Metrics and Statistical Resolution

For every biological model, observed utility was negative LN(IC50) in GDSC2 or negative AUC in PRISM. The primary statistic was Spearman correlation between predicted and observed within-model drug ranks. A constant predictor received a correlation of zero. Secondary metrics were NDCG@3, reciprocal rank, top-one credit with fractional tie handling and pairwise concordance.

Intervals were generated from 5,000 resamples of complete biological models. These intervals condition on the observed collection of models and do not represent uncertainty over all possible cell-line panels or assay designs.

The exact paired sign-flip test enumerated all `2^n` sign assignments when `n` was at most 20. At `n=10`, the minimum attainable two-sided p value is `2/2^10 = 0.001953`. The EPDRI-OncoKB result reached this discrete boundary; the value is therefore reported as a secondary descriptor rather than evidence of unusually precise estimation.

No equivalence margin was prespecified. A non-significant paired contrast is described as non-detection and is not interpreted as evidence that a moderate increment is absent.

## S4. Drug-Identity and Cross-Screen Analyses

### S4.1 Within-screen baseline

For each held-out model and drug, the drug-identity score was the mean utility for that drug among all other classifiable models in the same screen. The held-out model contributed no row to its own score. This control contains no mutation, expression, tissue or chemical descriptor.

The baseline is an empirical screen-specific drug effect. It may combine general pharmacological activity with tested concentration ranges, curve dynamic range, assay technology and panel composition. It is not labelled intrinsic potency.

### S4.2 Cross-screen transport

Transport was restricted to afatinib, erlotinib, gefitinib and osimertinib. For a GDSC2 target model, each drug score was the mean PRISM utility; for a PRISM target model, it was the mean GDSC2 utility. If the same biological model was represented in the source, it was removed before calculating the source mean. Target-screen response labels were never used to recalibrate transported scores.

The transported baseline achieved mean Spearman 0.500 (95% interval 0.160-0.800) in GDSC2 and 0.375 (0.050-0.675) in PRISM. Within-screen values over the same four drugs were 0.780 and 0.425, respectively. Cross-minus-within differences were -0.281 (-0.660 to 0.060) and -0.047 (-0.550 to 0.500). Both intervals included zero: point estimates favoured within-screen fitting, but transport loss was imprecisely estimated.

The seven raw GDSC2-PRISM model correlations were 1.00, -0.40, 0.00, 1.00, 0.80, 0.40 and 0.80 (mean 0.514; model-bootstrap interval 0.114-0.857). They were not converted to a reliability coefficient or performance ceiling. A post-result PRISM panel diagnostic yielded mean baseline correlations from 0.425 to 0.875 after omission of one of five TKIs; removal of dacomitinib produced the four-drug transport panel value of 0.425.

## S5. Genotype-Specific Increment

Responses were centred within biological model. Drug-only ridge regression used one-hot drug identity. The incremental model added one-hot mutation-class-by-drug interactions. Outer validation held out one complete model. Within every outer training set, alpha was selected by grouped cross-validation over `0.01, 0.1, 1, 10, 100, 1000`. An interaction absent from the outer training set was zero in the test design, while the drug main effect remained available.

| Screen | Model | Outer models | Mean Spearman | 95% interval | Delta vs drug only | Models improved |
|---|---|---:|---:|---:|---:|---:|
| GDSC2 | Drug only | 10 | 0.780 | 0.700-0.860 | - | - |
| GDSC2 | Drug + class-by-drug | 10 | 0.780 | 0.700-0.860 | 0.000 (0.000-0.000) | 0/10 |
| PRISM | Drug only | 8 | 0.713 | 0.500-0.875 | - | - |
| PRISM | Drug + class-by-drug | 8 | 0.813 | 0.638-0.937 | +0.101 (0.025-0.188) | 5/8 |

The positive PRISM increment was not reproduced in GDSC2. Within PRISM, it nevertheless distinguishes a learnable class-by-drug pattern from the underperforming frozen prior. It is an internally held-out but platform-specific observation, not confirmatory evidence of a portable genotype interaction.

## S6. Frozen ESM Sensitivity Analysis

UniProt P00533 sequence version 2 was frozen and reference residues were checked before inference. Residues 688-1022 were encoded. For each substitution-only genotype, wild-type and mutant residue embeddings were differenced. The mean mutation-site vector and mean local-neighbourhood vector were concatenated for archival storage, while three L2 norms were used for modelling to keep fitted dimensionality fixed across checkpoint capacities.

Complex deletions and delins were marked unevaluable rather than approximated as point substitutions. Five GDSC2 models spanning classical-like, PACC and T790M-like classes were evaluable. Variant-only features were constant across drugs within a model and consequently served only as a non-identifiability control. The predictive model included drug descriptors and ESM-by-drug interactions.

The 8M checkpoint interaction achieved mean Spearman 0.720 (0.520-0.880), improved over its drug-identity comparator in 1/5 outer models and failed the prespecified gate. The 35M checkpoint also achieved 0.720 (0.520-0.880) and 1/5 improvements. Continuous predictions differed in all outer folds (overall mean absolute difference 0.286; maximum 0.811), but all 20 within-model drug ranks were identical. Ridge alpha was 100 in four folds for both checkpoints and 100 versus 1000 in the fifth. The matched rank result therefore reflects the coarse four-drug ordering under regularization, not absent feature entry or copied output.

The capacity analysis changes the pretrained checkpoint from 8M to 35M parameters but not the sequence window, response rows, three fitted feature summaries, split assignments, alpha grid or interpretation gate. It is a capacity-direction sensitivity analysis, not evidence that still larger checkpoints cannot differ. A 650M analysis was not used to make a stronger negative claim because the number of independent outer models remained five regardless of checkpoint size.

## S7. Uncommon-Variant Coverage Examples

The three GDSC2 models carrying major uncommon variants are reported individually. They are not pooled as a subgroup.

| Model | Cell line | Variant | Tissue context | EPDRI Spearman | Drug-identity Spearman |
|---|---|---|---|---:|---:|
| SIDM00837 | SW48 | G719S | Colorectal | 0.400 | 0.800 |
| SIDM01027 | KYSE-450 | S768I | Oesophageal | 0.800 | 0.600 |
| SIDM01029 | KYSE-270 | L861Q | Oesophageal | 0.949 | 0.800 |

These observations demonstrate evaluable labels, not PACC effectiveness or lineage-independent mutation effects.

## S8. Furmonertinib Falsification Event

The post-lock evidence comprised one conference-poster experimental programme [27]. Thirteen evaluable constructs had paired furmonertinib and osimertinib IC50 values. All 13 favoured furmonertinib; the median osimertinib-to-furmonertinib IC50 ratio was 3.91 and ranged from 2.20 to 6.46. The frozen class prior preferred furmonertinib in 0/13 comparisons.

The dependency structure does not justify treating these as 13 independent studies. No inferential p value was calculated. The event supports the narrow statement that the audit detected a coherent post-lock model-data conflict in one programme. It does not establish clinical superiority or global framework invalidity.

Under the version policy, the affected comparison has state `quarantine`. The evaluated prior remains unchanged; a successor requires a dated evidence review, a new frozen release and evaluation on evidence not used for updating.

## S9. Minimal Isogenic EGFR-TKI Benchmark

The frozen protocol limited the primary release to exact Ba/F3 cell-viability IC50 values and treated an experimental programme as the evidence unit. The reproducible PubMed search returned 65 records: 60 were excluded at title/abstract screening and five full texts were assessed. Citation chaining added one full text and the retained archive added one poster. Four peer-reviewed programmes were included in the primary release, the poster was secondary and two reports were excluded for endpoint or cellular system. The full 65-record screening table is supplied.

| Variant | Drug | Programmes | Laboratory clusters | Median IC50 (nM) | Range (nM) | Fold range |
|---|---|---:|---:|---:|---:|---:|
| L861Q | Afatinib | 4 | 3 | 0.875 | 0.2-3.6 | 18.0 |
| L861Q | Osimertinib | 5 | 4 | 13.67 | 4.5-35.8 | 7.96 |
| S768I | Afatinib | 3 | 2 | 1.5 | 0.7-2.1 | 3.0 |
| S768I | Osimertinib | 4 | 3 | 58.5 | 48.1-85.5 | 1.78 |

The raw afatinib-lower direction replicated across the prespecified calendar split:

| Variant | Split | Paired programmes | Laboratory clusters | Afatinib lower |
|---|---|---:|---:|---:|
| L861Q | Development | 2 | 2 | 2/2 |
| L861Q | Validation | 2 | 2 | 2/2 |
| S768I | Development | 1 | 1 | 1/1 |
| S768I | Validation | 2 | 2 | 2/2 |

This split is descriptive, not an inferential replication test. Banno 2016 and Oiki 2025 are different programmes but share four authors and Kindai University affiliations. The calendar rule therefore separates time but not laboratories, and the only L858R-versus-uncommon order reversal occurred in Oiki within that previously represented cluster.

### S9.1 Drug-identity anchor

Paired L858R values were available in three of four L861Q programmes: Banno 2016, Masuzawa 2017 and Oiki 2025. Both development programmes were anchored, but only one of two validation programmes was anchored; Shi 2023 did not report paired L858R values. Banno and Masuzawa had lower afatinib IC50 for L858R, matching the raw uncommon-variant drug order. Those development observations therefore did not identify genotype-specific direction. In Oiki 2025, afatinib and osimertinib IC50 values were 0.39 and 0.20 nM for L858R, 0.20 and 4.50 nM for L861Q, and 1.50 and 68.0 nM for S768I.

| Programme | Split | Paired L858R anchor | Consequence |
|---|---|---|---|
| Banno 2016 | Development | Available | Drug-identity control applied |
| Masuzawa 2017 | Development | Available | Drug-identity control applied |
| Shi 2023 | Validation | Not reported | Drug-identity control not identifiable |
| Oiki 2025 | Validation | Available | Drug-identity control applied |

| Programme | Split | Variant | log10 osimertinib/afatinib | L858R log10 ratio | Uncommon-minus-L858R | Ratio of drug ratios | Order differs from L858R |
|---|---|---|---:|---:|---:|---:|---|
| Banno 2016 | Development | L861Q | 1.255 | 1.097 | 0.158 | 1.44 | No |
| Masuzawa 2017 | Development | L861Q | 0.998 | 1.014 | -0.017 | 0.96 | No |
| Oiki 2025 | Validation | L861Q | 1.352 | -0.290 | 1.642 | 43.88 | Yes |
| Banno 2016 | Development | S768I | 1.845 | 1.097 | 0.748 | 5.60 | No |
| Oiki 2025 | Validation | S768I | 1.656 | -0.290 | 1.946 | 88.40 | Yes |

The Oiki order reversal demonstrates that a genotype-by-drug contrast is identifiable within one programme. It does not provide laboratory-independent replication: Oiki and development-set Banno share four authors and Kindai University affiliations, while the other validation programme lacked an L858R anchor. Exact paired Ba/F3 WT and exon-19-deletion controls were unavailable in the qualifying programmes. Publication bias remains unidentified. Separately, the title/abstract-limited PubMed query may have missed studies in which the drugs or Ba/F3 system were reported only in full text, figures or tables, and non-PubMed coverage was not systematic.

### S9.2 Ba/F3 pharmacology and measurement qualification

Afatinib irreversibly inhibits multiple ErbB-family kinases, whereas osimertinib is mutant selective. In IL-3-withdrawn Ba/F3 proliferation, a system-wide afatinib order is therefore plausible and cannot be assumed to represent clinical preference. The 18-fold L861Q-afatinib range also shows sensitivity to programme conditions. Exposure was consistently 72 h when reported, but assay chemistry differed (MTT, MTS, CellTiter-Glo and WST-8), IL-3 reporting was incomplete in some programmes, and receptor-expression comparability was not numerically harmonized.

## S10. Prospective Evidence-Lock Monitoring

The monitoring specification defines an independent programme as one sequential increment. Within a programme, eligible construct directions are aggregated by their median before update. For the prespecified primary prior entry, the null bounds the conditional probability of programme-level contradiction at 0.50 and the fixed betting alternative is 0.80. The e-process multiplies by 1.6 after a contradiction and by 0.4 otherwise; statistical quarantine occurs at 20 for one monitored entry. The historical poster is excluded because it was known before the rule was frozen. The specification must receive a persistent timestamp before the next eligible programme is inspected; accordingly, this manuscript claims a protocol, not a validated e-process result.

## S11. Boltz-2 Stopping Decision

Boltz-2 was not run and no predicted affinity was generated or inspected. Failure of the ESM interaction does not logically falsify structure-based information. The stop was retained because only five complete outer models were available, covalent and noncovalent inhibitors required separate interpretation, and another feature family would not support a stable incremental test. Boltz-2 is unevaluated in this study, not demonstrated ineffective.

## S12. Targeted Literature Method Audit

The fixed Europe PMC query was:

`TITLE_ABS:"drug response prediction" AND (GDSC OR PRISM OR CCLE OR CTRP) AND FIRST_PDATE:[2019-01-01 TO 2026-07-22] AND OPEN_ACCESS:Y`

The query returned 164 records. The first 30 returned records had retrievable machine-readable open full text. Prespecified term families detected explicit drug-identity/mean-drug baseline language in 1/30, whole-model holdout language in 12/30 and cross-dataset validation language in 20/30.

This single-reviewer automated search was designed to identify explicit reporting language, not to determine whether a mathematically equivalent procedure was hidden under different terminology. Non-detection is not classified as absence. The complete title, DOI, PMCID, context snippets, text hashes, regular expressions and search URL are supplied in Supplementary Table S10 and the audit manifest.

## Supplementary Data Files

- Supplementary Table S1: GDSC2 audited model-drug labels.
- Supplementary Table S2: GDSC2 model-wise and summary ranking metrics.
- Supplementary Table S3: PRISM audited model-drug labels and ranking metrics.
- Supplementary Table S4: matched GDSC2-PRISM model-drug consistency.
- Supplementary Table S5: cross-screen transported drug-identity scores and metrics.
- Supplementary Table S6: genotype-increment outer predictions and metrics.
- Supplementary Table S7: frozen ESM feature status and interaction results.
- Supplementary Table S8: uncommon-variant individual coverage examples.
- Supplementary Table S9: furmonertinib paired construct audit.
- Supplementary Table S10: open-full-text methodology term audit.
- Supplementary Table S11: PRISM drug-panel sensitivity diagnostic.
- Supplementary Tables S12-S14: isogenic programme metadata, exact observations, search log, complete screening records and search flow.
- Supplementary Table S15: isogenic edge, paired-programme, temporal-split and L858R drug-identity-control summaries.
- Supplementary Table S16: ESM 8M-35M continuous-prediction and rank diagnostic.
- Supplementary Decision S1: prior versioning and falsification policy.
- Supplementary Decision S2: prospective evidence-lock e-process specification.
- Supplementary Decision S3: minimal isogenic benchmark protocol, post-result strong-baseline amendment and data dictionary.
- Supplementary Table S15f: programme-level availability of the paired L858R anchor.
- Supplementary Decision S4: Boltz-2 stopping record.
