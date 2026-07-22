# Boltz-2 Auxiliary-Feature Decision

## Decision

Boltz-2 was **not run for a predictive claim**. The prespecified escalation gate failed: the nested whole-model holdout ESM-by-drug interaction achieved mean Spearman 0.720, below the frozen EPDRI class prior (0.767), and improved over the leave-one-model-out global-drug baseline in only 1 of 5 outer models.

This is a protocol-driven stop, not a software failure and not a selective omission of an unfavourable Boltz result. No Boltz affinity value was generated, inspected or used to alter the analysis.

The failed ESM gate does not imply that structure-based features are uninformative. The stop is also an inferential-governance decision: with only five evaluable outer models, another feature family would not support a stable incremental comparison. Boltz-2 remains an unevaluated auxiliary route rather than a rejected scientific hypothesis.

## Technical feasibility

- Local hardware: Apple M4 Pro, 24 GB unified memory; PyTorch MPS is available and CUDA is unavailable.
- The official Boltz repository states that CPU/non-CUDA inference is supported but significantly slower than recent NVIDIA GPU execution.
- Official prediction documentation supports explicit covalent-bond constraints and a small-molecule affinity property, but this does not establish that affinity outputs are quantitatively validated for mutation-dependent irreversible EGFR inhibition.
- The five-drug panel must be stratified before any future structural analysis: afatinib, dacomitinib and osimertinib are treated as covalent/irreversible inhibitors; erlotinib and gefitinib as noncovalent inhibitors.
- All five ligands are below the official 56-atom recommended affinity-module size threshold (29-37 heavy atoms in the frozen RDKit structures).

## Scientific boundary

Even if generated later, `affinity_pred_value` would enter as one frozen auxiliary covariate. It would not be described as experimental affinity, would not be pooled across covalent and noncovalent mechanisms without stratification, and would require incremental validation beyond ESM and ligand descriptors under the same whole-model holdouts.

## Primary references

- Official implementation and hardware guidance: https://github.com/jwohlwend/boltz
- Official prediction and covalent-constraint documentation: https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md
- Boltz-2 technical report: https://www.biorxiv.org/content/10.1101/2025.06.14.659707v1
