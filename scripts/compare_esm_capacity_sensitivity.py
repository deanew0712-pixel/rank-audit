#!/usr/bin/env python3
"""Explain identical rank metrics from the frozen ESM-2 8M and 35M analyses."""

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/bib_methodology_audit/esm_capacity_diagnostic.csv"


def main() -> None:
    p8 = pd.read_csv(
        ROOT / "reports/bib_orthogonal_signal/variant_drug_interaction/outer_holdout_predictions.csv"
    )
    p35 = pd.read_csv(
        ROOT / "reports/bib_methodology_audit/variant_drug_interaction_35m/outer_holdout_predictions.csv"
    )
    keys = ["SANGER_MODEL_ID", "drug_normalized", "method"]
    merged = p8.merge(p35, on=keys, suffixes=("_8m", "_35m"), validate="one_to_one")
    frame = merged[merged.method.eq("esm_drug_interaction")].copy()
    rows = []
    for model_id, group in frame.groupby("SANGER_MODEL_ID"):
        rank8 = group.prediction_8m.rank(method="average").to_numpy()
        rank35 = group.prediction_35m.rank(method="average").to_numpy()
        rows.append(
            {
                "model_id": model_id,
                "n_drugs": len(group),
                "selected_alpha_8m": float(group.selected_alpha_8m.iloc[0]),
                "selected_alpha_35m": float(group.selected_alpha_35m.iloc[0]),
                "mean_absolute_prediction_difference": float(
                    np.mean(np.abs(group.prediction_8m - group.prediction_35m))
                ),
                "maximum_absolute_prediction_difference": float(
                    np.max(np.abs(group.prediction_8m - group.prediction_35m))
                ),
                "within_model_rank_identical": bool(np.array_equal(rank8, rank35)),
            }
        )
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(OUT)


if __name__ == "__main__":
    main()
