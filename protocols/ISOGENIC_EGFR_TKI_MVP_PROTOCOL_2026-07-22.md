# Minimal isogenic EGFR-TKI benchmark protocol

Protocol version: 0.1.0  
Frozen: 22 July 2026  
Status: frozen before systematic numerical extraction beyond the already known furmonertinib poster programme

## Objective

Build a small, auditable benchmark of quantitative EGFR-variant TKI sensitivity measured in engineered isogenic systems. The first release is designed to answer one narrow question: how heterogeneous are reported drug-sensitivity effects across independent experimental programmes that tested the same variant-drug relation?

The benchmark is not intended to estimate clinical efficacy, prove equivalence, or combine unlike assay endpoints into a single potency scale.

## Primary scope

- Biological system: engineered Ba/F3 cell-viability assays only.
- Variants: G719S, S768I and L861Q. L858R and EGFR wild type may be retained only as within-program anchors.
- Drugs: afatinib and osimertinib are primary. Erlotinib, dacomitinib and furmonertinib are secondary when reported in the same eligible programme.
- Endpoint: exact quantitative cell-viability IC50, convertible to nM.
- Evidence unit: an independent experimental programme, not a construct row, figure panel, paper, or technical replicate.

NIH-3T3, human tumour cell lines, xenografts, biochemical kinase assays, GI50, AUC, fixed-dose viability and qualitative sensitivity calls are recorded in the search log but excluded from the primary quantitative table. They may enter separate endpoint-specific tables in later releases.

## Programme independence

A programme receives a unique identifier when its construct generation, assay execution and response measurement are attributable to one laboratory or coordinated experimental campaign. Multiple papers, posters or supplements reporting the same underlying experiment remain one programme. Programmes sharing authors are not automatically merged, but shared constructs, identical values, stated reuse or common contract-research execution trigger duplicate adjudication.

Independence is classified as `independent`, `possibly_overlapping`, `same_programme` or `unclear`. Only `independent` programmes contribute to the primary programme count.

## Inclusion criteria

1. The EGFR variant is explicitly named and expressed in engineered Ba/F3 cells.
2. Cell viability is measured across drug concentration and an IC50 is reported or recoverable from an author-supplied numerical supplement.
3. Drug identity, IC50 unit and source locator are unambiguous.
4. The experimental programme and publication provenance can be identified.
5. Exact values are extracted from text, table, supplement or deposited data. Figure digitisation is retained as a separate extraction tier and is not mixed silently with reported values.

## Exclusion criteria

- Values inferred only from qualitative labels, colour scales or narrative claims.
- Values reported only as greater than or less than a limit, unless interval censoring is explicitly preserved.
- Mixed cellular systems without separable Ba/F3 values.
- Secondary reviews that do not provide traceable primary values.
- Duplicate reports of the same programme.
- Poster values without a stable local copy or source record.

## Development-validation split

The split is chronological and fixed before systematic numerical extraction:

- Development programmes: first public report on or before 31 December 2020.
- Validation programmes: first public report on or after 1 January 2021.

The split is used for workflow development and prospective demonstrations, not to imply that later programmes are unbiased random samples. No analysis rule developed from validation values may be relabelled as prespecified.

## Primary estimands

For each variant-drug edge covered by at least three independent programmes:

1. The programme-level distribution of `log10(IC50_nM)`.
2. The within-programme log ratio to L858R for the same drug, when an L858R anchor is reported.
3. The within-programme log ratio between two drugs for the same variant, when both drugs are reported.
4. Directional agreement across programmes for the paired-drug comparison.

The primary report shows individual programme estimates, median, range and median absolute deviation. Random-effects heterogeneity estimates and I-squared are not primary because three programmes do not support stable variance estimation.

## Partial-identification analysis

For a prespecified paired-drug direction, let `K` be eligible programmes known to have tested both drugs for the variant, `O` the programmes with extractable paired values and `S` the observed programmes favouring the indexed drug. If outcome-dependent missingness cannot be excluded, the compatible programme-level preference proportion is bounded by:

`lower = S / K` and `upper = (S + K - O) / K`.

This bound is reported only when `K` can be established from a construct or assay inventory. Otherwise the result is labelled not identified rather than assuming that unreported values were not tested.

## Publication-bias and missingness audit

Each programme must record:

- total EGFR constructs stated as tested;
- number of constructs with exact extractable IC50 values;
- whether a complete assay inventory is available;
- whether null or non-differential results appear selectively omitted;
- sponsorship and evidence tier;
- reason each screened source or construct was excluded.

No prevalence statement is made from the included programmes. Missing exact values are never coded as resistant, sensitive or no effect.

## Quality-control rules

- Two-pass extraction: machine-assisted extraction followed by manual source verification.
- Variant and drug names are normalized without changing the source string.
- Units are converted to nM while retaining the original value and unit.
- Each included row requires a source locator and extraction method.
- Duplicate and overlap decisions are recorded separately from numerical data.
- Every release includes a machine-readable manifest and SHA-256 checksums.

## Versioning and evidence-lock monitoring

Release `r1` contains the frozen development/validation split and the first curated programmes. Later releases append evidence; they do not overwrite historical rows. Each public release should receive a persistent DOI before it is used as a time anchor for an evidence-monitoring claim.

The current furmonertinib poster programme is historical evidence known before this protocol. It may be included descriptively in `r1`, but it cannot serve as a prospective e-process increment. A separate e-process specification must be published before the next independent programme is inspected.

## Known-at-freeze disclosure

Before this protocol was frozen, the investigators had already inspected one IASLC furmonertinib Ba/F3 poster and were aware from bibliographic searches that published Ba/F3 studies existed for uncommon EGFR variants. Exact values from other programmes had not yet been systematically entered into the benchmark. This is a prospective extraction and reporting protocol, not a preregistration of an unseen research question.
