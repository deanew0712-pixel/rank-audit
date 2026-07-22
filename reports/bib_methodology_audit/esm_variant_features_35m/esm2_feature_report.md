# Fixed ESM-2 Variant Feature Build

- Checkpoint: `esm2_t12_35M_UR50D` (frozen; no fine-tuning).
- UniProt sequence: `>sp|P00533|EGFR_HUMAN Epidermal growth factor receptor OS=Homo sapiens OX=9606 GN=EGFR PE=1 SV=2`; SHA-256 `684e2da1f3ef05d0ce90d0aefe9125c6f7e9cdcfeac27ae72ed35243b64a73e8`.
- Encoded window: residues 688-1022 inclusive.
- Evaluable models: 5; classes: classical_like, pacc, t790m_like.
- Technical coverage gate: PASS.
- Complex deletions/delins are not approximated as substitutions and remain explicitly unevaluable in this feature build.
- ESM-only within-model drug ranking is non-identifiable because the variant vector is constant across drugs.

## Model status

| model_id   | model_name   | protein_variants        | primary_class   | esm_status                                     |
|:-----------|:-------------|:------------------------|:----------------|:-----------------------------------------------|
| SIDM00046  | H3255        | L858R                   | classical_like  | evaluable                                      |
| SIDM01598  | HCC-2935     | E746_S752DELINSI        | classical_like  | unsupported_non_substitution:E746_S752DELINSI  |
| SIDM01067  | HCC-827      | E746K;E746_A750DELELREA | classical_like  | unsupported_non_substitution:E746_A750DELELREA |
| SIDM01596  | HCC4006      | A750P;L747_E749DELLRE   | classical_like  | unsupported_non_substitution:L747_E749DELLRE   |
| SIDM01029  | KYSE-270     | L861Q                   | classical_like  | evaluable                                      |
| SIDM00341  | LOU-NH91     | L747_P753DELINSS        | classical_like  | unsupported_non_substitution:L747_P753DELINSS  |
| SIDM00745  | NCI-H1650    | E746_A750DELELREA       | classical_like  | unsupported_non_substitution:E746_A750DELELREA |
| SIDM00237  | PC-14        | E746_A750DELELREA       | classical_like  | unsupported_non_substitution:E746_A750DELELREA |
| SIDM00361  | PC-3_[JPC-3] | A750P;L747_E749DELLRE   | classical_like  | unsupported_non_substitution:L747_E749DELLRE   |
| SIDM01027  | KYSE-450     | S768I                   | pacc            | evaluable                                      |
| SIDM00837  | SW48         | G719S                   | pacc            | evaluable                                      |
| SIDM00759  | NCI-H1975    | L858R;T790M             | t790m_like      | evaluable                                      |
