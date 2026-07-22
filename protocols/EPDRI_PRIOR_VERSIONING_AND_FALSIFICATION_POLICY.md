# EPDRI Prior Versioning and Falsification Policy

Version: 1.0  
Effective date: 22 July 2026

## Purpose

An evidence lock makes the origin of each score auditable, but it also allows a prior to become stale as external evidence accumulates. This policy defines how post-lock evidence is detected, quarantined, reviewed and incorporated without silently rewriting a previously evaluated model.

## Immutable release record

Every evaluated prior release must retain:

1. A semantic version and freeze timestamp.
2. The complete prior table and cryptographic hash.
3. Included evidence identifiers and extraction dates.
4. Prespecified mapping, weighting and uncertainty rules.
5. Validation datasets that were inaccessible during construction.
6. Known falsification events and unresolved evidence conflicts.

Published validation results remain attached to the exact frozen release and are never reassigned to a later version.

## Post-lock evidence states

- `monitor`: potentially relevant evidence identified, but quantitative extraction or provenance review is incomplete.
- `challenge`: eligible post-lock evidence disagrees with at least one frozen ranking or calibration statement.
- `quarantine`: the challenged class-drug comparison must not support a prospective superiority claim until independent review is complete.
- `update_candidate`: extraction, risk-of-bias review and mapping are complete; a new prior version may be constructed.
- `resolved`: a prospectively frozen successor version has been evaluated on evidence not used for its construction.

## Falsification trigger

A comparison enters `challenge` when eligible post-lock evidence shows a directionally coherent conflict with the frozen ranking. Coherence may arise within one experimental programme, but such constructs are not counted as independent studies. A challenge is evidence of local model-data incompatibility, not proof that the entire framework is invalid.

The furmonertinib-versus-osimertinib Ba/F3 series meets the challenge trigger because all 13 evaluable constructs favoured furmonertinib while the frozen class prior favoured it in none. Because the constructs share one programme, no binomial or sign-test p value is assigned and the event is not generalized to clinical efficacy.

## Required actions after a challenge

1. Preserve the frozen prior and its published validation unchanged.
2. Register the evidence source, extraction, direction, dependency structure and limitations.
3. Quarantine the affected comparison from prospective superiority language.
4. Search for independent experimental and clinical evidence using a dated protocol.
5. Construct any successor prior without accessing its reserved evaluation data.
6. Report whether the successor resolves the challenge; do not describe versioning as validated until this prospective step is complete.

## Update rule

Updates are release-based, not continuous. Post-lock observations never overwrite the evaluated prior in place. A major change in ranking rules increments the major version; new evidence under unchanged rules increments the minor version; documentation-only corrections increment the patch version.

## Interpretation boundary

Auditable falsifiability means that disagreement can be detected, localized and retained. It does not mean that evidence-locked priors do not deteriorate, that every challenge mandates a score reversal, or that an updated prior is valid before independent evaluation.
