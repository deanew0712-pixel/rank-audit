# BiB Methodology-Audit Amendment

Date: 22 July 2026  
Status: post-result methodological amendment

## Context

The original orthogonal-signal protocol was frozen on 20 July 2026 before the GDSC2, PRISM, ESM-8M interaction and Boltz-2 stopping analyses. Those results showed that a leave-one-model-out drug-level baseline was strong within each screen and that the original ESM interaction gate failed.

Methodological critique received after those results identified additional questions. This amendment records their estimands and fixed analyses. It is not represented as preregistered before the original results. The PRISM leave-one-drug panel diagnostic was developed after inspection of the five-drug versus four-drug discrepancy and remains explicitly post-result.

## Amended analyses

### 1. Cross-screen drug-identity transport

Estimand: portability of a drug order learned in one screen to the other screen.

- Restrict to four common TKIs.
- Learn per-drug mean utility in the source screen.
- Exclude the same biological model from the source mean when it appears in the target.
- Apply the order without target-screen recalibration.
- Report model-wise Spearman means and model-bootstrap intervals.

### 2. Categorical genotype increment

Estimand: incremental within-model ranking from mutation-class-by-drug interactions beyond drug identity.

- Centre response utility within biological model.
- Compare drug-only ridge with drug plus class-by-drug ridge.
- Hold out complete biological models.
- Select alpha by grouped inner cross-validation.
- Report paired model-wise delta and interval separately in GDSC2 and PRISM.
- Do not call a screen-specific increment replicated unless its direction is supported in both screens.

### 3. ESM capacity sensitivity

Estimand: whether the original 8M checkpoint result is qualitatively dependent on minimal pretrained capacity.

- Replace ESM-2 8M with ESM-2 35M as a fixed capacity-direction sensitivity analysis.
- Keep sequence window, fitted summary count, response rows, split assignments, alpha grid and gate unchanged.
- Interpret as a 4.375-fold capacity-direction sensitivity analysis, not as proof about all larger checkpoints. Do not claim that a 650M checkpoint would be equivalent when only five independent outer models are available.

### 4. Open-full-text methodology term audit

Estimand: explicit reporting of drug-identity/mean-drug baselines, whole-model holdout and cross-dataset validation terminology in a fixed open-access sample.

- Use a dated Europe PMC query.
- Audit the first 30 returned machine-readable open full texts.
- Publish regular expressions, context snippets and text hashes.
- Treat non-detection as non-detection, not confirmed methodological absence.

### 5. Minimal isogenic EGFR-TKI benchmark

Estimand: programme-level heterogeneity for exact Ba/F3 cell-viability IC50 measurements on repeatedly covered uncommon-variant and TKI pairs.

- Keep Ba/F3 separate from NIH-3T3 and human tumour cell lines.
- Keep viability IC50 separate from kinase, phosphorylation, pooled AUC and fixed-dose endpoints.
- Preserve exact variant labels; do not merge G719A with G719S.
- Count independent experimental programmes rather than constructs or technical replicates.
- Require three programmes per primary edge and report individual estimates, median, range and median absolute deviation without a random-effects variance estimate.
- Record complete assay inventory, extractability, sponsorship and laboratory overlap.

### 6. PRISM panel-composition diagnostic

Estimand: sensitivity of the empirical drug-identity rank to removal of one TKI from the five-drug PRISM panel.

- Recalculate mean within-model Spearman after omitting each drug in turn.
- Retain the original leave-one-model-out drug scores.
- Label the entire analysis post-result and descriptive.
- Do not select a favourable panel for any primary comparison.

## Interpretation changes

- Replace “global-drug potency” with “empirical drug-identity effect.”
- Do not claim equivalence from non-significance.
- Report uncommon variants individually, without subgroup inference.
- Register the furmonertinib conflict as a local falsification event and quarantine the affected comparison.
- Treat Boltz-2 as unevaluated rather than scientifically rejected.
