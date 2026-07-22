# Isogenic EGFR-TKI MVP amendment: strong baseline and temporal split

Date: 22 July 2026  
Status: post-result methodological correction  
Parent protocol: `ISOGENIC_EGFR_TKI_MVP_PROTOCOL_2026-07-22.md`  

## Reason for amendment

The parent protocol required programme-level evidence and recorded L858R/WT anchors, but the first report interpreted the afatinib-osimertinib direction for L861Q and S768I without first applying a within-programme drug-identity control. That interpretation did not meet the strong-baseline standard applied elsewhere in RANK-AUDIT. The first report also pooled development and validation programmes despite prespecifying a calendar split.

This amendment was written after inspection of the initial isogenic summaries. It is not preregistered and must not be described as such. The parent protocol and its hash remain unchanged.

## Corrected analyses

1. Calculate `log10(osimertinib IC50 / afatinib IC50)` separately for every complete variant-programme pair.
2. Use paired L858R values from the same experimental programme as the primary drug-identity anchor. WT and exon-19-deletion anchors are reported as unavailable when exact paired Ba/F3 viability values are absent.
3. For each uncommon variant with a same-programme L858R anchor, calculate the genotype-by-drug contrast as `uncommon log10 ratio - L858R log10 ratio`.
4. Interpret a stable raw uncommon-variant direction as drug identity unless it differs from, or materially shifts relative to, the same-programme L858R order.
5. Report the prespecified development (`<=2020`) and validation (`>=2021`) programme summaries separately. These are descriptive replication strata because programme counts are too small for an inferential split comparison.
6. Retain laboratory-cluster qualifications. Banno 2016 and Oiki 2025 remain separate experiments but one Kindai/Nishio laboratory lineage.

## Search-flow correction

The reproducible PubMed query, title/abstract screening table, citation-chaining additions and grey-literature addition are released with the benchmark. Search reconstruction occurred after the initial result and is labelled as such. It improves reproducibility but does not retroactively make the first extraction prospective.

## Interpretation rule

The corrected release may report programme-specific genotype-by-drug contrasts. It may not claim replicated mutation-specific superiority unless the contrast is reproduced across independent validation laboratory clusters. Clinical treatment superiority is outside the estimand.
