# Prospective evidence-lock monitoring specification

Specification version: 0.1.0  
Frozen: 22 July 2026  
Status: prospective protocol; no validated e-process result is claimed

## Purpose

This specification defines how a frozen class-drug ordering may be monitored as new isogenic experimental programmes become public. It prevents construct rows from being treated as independent sequential observations and prevents a betting rule from being selected after a new programme's direction is known.

The historical 2022 furmonertinib poster was inspected before this specification. It is a motivating falsification event and is permanently excluded from the prospective e-process.

## Sequential unit

The sequential unit is one independent experimental programme under the independence rules in `ISOGENIC_EGFR_TKI_MVP_PROTOCOL_2026-07-22.md`. Technical replicates, constructs, panels, papers that reuse the same experiment and multiple dose points do not create additional increments.

Each programme is eligible only when it reports at least three exact, paired Ba/F3 cell-viability IC50 comparisons that map to the same frozen class-level drug ordering. Programme eligibility is decided from methods and assay inventory before its response direction is calculated.

## Frozen programme score

For programme `t`, each eligible construct comparison is coded `+1` when its observed lower-IC50 drug agrees with the frozen ordering, `-1` when it contradicts the ordering and `0` for an exact tie. The programme aggregate is the median construct code.

`X_t = 1` when the programme aggregate is `-1`; otherwise `X_t = 0`. Thus a tie or an internally split programme does not count as a contradiction. Magnitudes are retained descriptively but do not alter the sequential score.

## Null, alternative and betting factor

For the prespecified primary prior entry:

- Null: conditional on all earlier eligible programmes, the probability that the next programme contradicts the frozen ordering is at most `q0 = 0.50`.
- Fixed alternative used only to define the bet: `q1 = 0.80`.
- Initial evidence value: `E_0 = 1`.
- Update: `E_t = E_(t-1) * 1.6` when `X_t = 1`, and `E_t = E_(t-1) * 0.4` when `X_t = 0`.

Under the stated conditional null, the expected update factor is at most one, so `E_t` is an e-process for the programme sequence. The rule is not claimed to remain valid if programmes are selected for monitoring after their response direction is seen or if dependent reports from one programme are entered repeatedly.

## Decision rule

- Statistical quarantine: trigger when `E_t >= 20` for the one prespecified primary prior entry, corresponding to an anytime-valid type-I error bound of at most 0.05 by Ville's inequality.
- Administrative quarantine: may occur earlier for safety, provenance or factual-correction reasons, but must not be described as an e-process rejection.
- Release updates append the programme, source hash, eligibility decision, `X_t`, update factor and cumulative `E_t`; historical rows are never overwritten.

If multiple prior entries are monitored as one family, the number `M` must be frozen before monitoring and each entry uses threshold `20 * M` unless a separately frozen e-value multiple-testing procedure is supplied.

## Missingness and publication bias

An unreported or non-extractable programme creates no update. This preserves the mechanical e-process calculation but does not remove publication or availability bias. Therefore the monitor is an audit of the observed programme stream, not an unbiased estimate of all conducted experiments.

## Version alignment

Each monitor record must identify the frozen prior version and isogenic benchmark release DOI. A prior revision closes the old monitor and starts a new one at `E_0 = 1`; evidence accumulated against an older prior is retained in its historical ledger and is not transferred numerically to the new version.

## Before activation

This file and its SHA-256 hash must be deposited with a persistent timestamp before the response direction of the next eligible independent programme is inspected. Until that occurs, the framework is a specified future mechanism, not an empirically validated sequential procedure.
