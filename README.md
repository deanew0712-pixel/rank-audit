# RANK-AUDIT

RANK-AUDIT is a staged workflow for auditing sparse mutation-specific drug-ranking claims. It evaluates label feasibility, drug-identity baselines, genotype-specific increment, cross-screen transport, fixed variant features, programme-level isogenic controls and versioned post-lock conflicts.

This release accompanies an EGFR tyrosine kinase inhibitor case study. The frozen EPDRI model is an audited example, not a claim of clinical treatment superiority.

## Reproduce the archived analysis

Create a Python environment and install the frozen requirements:

```bash
python -m venv .venv
.venv/bin/pip install -r requirements-bib-orthogonal.txt
.venv/bin/python scripts/run_bib_rank_audit_pipeline.py --release-replay --skip-docs --skip-package --run-tests
```

`--release-replay` starts from the archived GDSC2 and PRISM scored tables because the upstream source releases remain subject to their original access and redistribution terms. Source identifiers, retrieval metadata and cryptographic hashes are included. Users who obtain the original public releases can omit `--release-replay` to repeat label construction.

## Manual and automated steps

Literature screening, numerical extraction and source verification are manual curation steps. After those inputs are frozen, the pipeline automates quantitative audits, isogenic summaries, figures and run manifests. It does not automate literature judgement.

## Repository layout

- `scripts/`: executable audit and release scripts.
- `tests/`: unit and end-to-end tests.
- `configs/`: frozen priors and benchmark configuration.
- `data/`: redistributable curated inputs and source manifests.
- `reports/`: archived scored tables, analysis outputs and figures used for release replay.
- `protocols/`: versioned decision records and evidence-lock specifications.

## Scope

The outputs are methodological and hypothesis-generating. They do not establish patient-level efficacy, clinical treatment preference or regulatory equivalence.

## Citation

Please cite RANK-AUDIT v1.0.0 using the version-specific DOI: https://doi.org/10.5281/zenodo.21498048. Citation metadata are provided in `CITATION.cff`.

## Licensing

Source code and repository documentation are licensed under the MIT License. Author-curated data are licensed under CC BY 4.0 where rights permit. Third-party source releases retain their original terms; see `LICENSE` and the source manifests for details.
