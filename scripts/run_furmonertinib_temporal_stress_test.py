from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml


ROOT = Path(__file__).resolve().parents[1]


def load_yaml(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def frozen_class(bucket: object, mutation: object) -> str:
    bucket_text = str(bucket).lower()
    mutation_text = str(mutation).upper()
    if bucket_text == "pacc":
        return "pacc"
    if mutation_text == "L861Q" or "classical" in bucket_text and "resistance" not in bucket_text:
        return "classical_like"
    if "resistance" in bucket_text or "T790M" in mutation_text:
        return "t790m_like"
    if "ex20ins" in bucket_text:
        return "ex20ins"
    return "unknown"


def prior_score(priors: dict[str, Any], class_name: str, drug: str) -> float:
    return float(priors.get("class_drug_priors", {}).get(class_name, {}).get(drug, {}).get("score", 0.05))


def main() -> None:
    parser = argparse.ArgumentParser(description="Register the post-lock furmonertinib falsification event.")
    parser.add_argument(
        "--input",
        type=Path,
        default=ROOT / "data/processed/reference/furmonertinib_preclinical_pacc_evidence.csv",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "reports/bib_orthogonal_signal/furmonertinib_temporal_stress_test",
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    data = pd.read_csv(args.input)
    frame = data.loc[data["assay"].eq("cell_viability_IC50")].copy()
    frame["frozen_class"] = frame.apply(lambda row: frozen_class(row["mutation_bucket"], row["mutation"]), axis=1)
    priors = load_yaml(ROOT / "configs/priors.yaml")
    frame["frozen_furmonertinib_score"] = frame["frozen_class"].map(lambda value: prior_score(priors, value, "furmonertinib"))
    frame["frozen_osimertinib_score"] = frame["frozen_class"].map(lambda value: prior_score(priors, value, "osimertinib"))
    frame["frozen_prefers_furmonertinib"] = frame["frozen_furmonertinib_score"] > frame["frozen_osimertinib_score"]
    frame["observed_prefers_furmonertinib"] = frame["furmonertinib_ic50_nm"] < frame["osimertinib_ic50_nm"]
    frame["recomputed_fold_lower_ic50"] = frame["osimertinib_ic50_nm"] / frame["furmonertinib_ic50_nm"]
    frame["pairwise_direction_concordant"] = frame["frozen_prefers_furmonertinib"] == frame["observed_prefers_furmonertinib"]

    evaluable = frame.loc[frame["frozen_class"].ne("unknown")].copy()
    summary = {
        "source_count": int(evaluable["source"].nunique()),
        "evaluable_mutant_constructs": len(evaluable),
        "observed_furmonertinib_lower_ic50_count": int(evaluable["observed_prefers_furmonertinib"].sum()),
        "frozen_prior_furmonertinib_preferred_count": int(evaluable["frozen_prefers_furmonertinib"].sum()),
        "pairwise_direction_concordant_count": int(evaluable["pairwise_direction_concordant"].sum()),
        "median_furmonertinib_fold_lower_ic50": float(evaluable["recomputed_fold_lower_ic50"].median()),
        "range_furmonertinib_fold_lower_ic50": [
            float(evaluable["recomputed_fold_lower_ic50"].min()),
            float(evaluable["recomputed_fold_lower_ic50"].max()),
        ],
        "inferential_test_performed": False,
        "reason_no_p_value": "All constructs derive from one conference-poster experimental program and are not treated as independent external studies.",
        "event_state": "quarantine",
        "update_rule": "Retain the frozen release unchanged; quarantine superiority language for the affected comparison and evaluate any successor prospectively.",
    }
    frame.to_csv(args.out_dir / "furmonertinib_pairwise_construct_audit.csv", index=False)
    (args.out_dir / "temporal_stress_test_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    report = [
        "# Post-Lock Furmonertinib Falsification Event",
        "",
        f"- Evaluable mutation constructs: {summary['evaluable_mutant_constructs']} from one conference-poster experimental program.",
        f"- Furmonertinib had lower IC50 than osimertinib in {summary['observed_furmonertinib_lower_ic50_count']}/{summary['evaluable_mutant_constructs']} constructs.",
        f"- Median observed fold-lower IC50: {summary['median_furmonertinib_fold_lower_ic50']:.2f} (range {summary['range_furmonertinib_fold_lower_ic50'][0]:.2f}-{summary['range_furmonertinib_fold_lower_ic50'][1]:.2f}).",
        f"- The frozen class prior preferred furmonertinib in {summary['frozen_prior_furmonertinib_preferred_count']}/{summary['evaluable_mutant_constructs']} comparisons; direction concordance was {summary['pairwise_direction_concordant_count']}/{summary['evaluable_mutant_constructs']}.",
        "- No p value is reported because constructs from one poster are not independent external studies.",
        "",
        "## Interpretation",
        "",
        "The post-lock series identifies a coherent model-data conflict within one Ba/F3 experimental programme. The audit therefore places the furmonertinib-versus-osimertinib comparison in quarantine for prospective superiority language. The event demonstrates that disagreement can be detected and localized; it does not establish clinical superiority, invalidate every class-drug prior, or validate a successor version.",
        "",
        "## Version record",
        "",
        "The frozen `configs/priors.yaml` contained furmonertinib on 2026-06-15, while mutation-specific quantitative evidence from this experimental programme was post-lock. The frozen file and its validation remain unchanged. Any successor prior must be constructed and evaluated under the prospective versioning policy rather than overwriting the evaluated release.",
    ]
    (args.out_dir / "furmonertinib_temporal_stress_test.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
