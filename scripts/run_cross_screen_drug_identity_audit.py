from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[1]
COMMON_TKIS = ["afatinib", "erlotinib", "gefitinib", "osimertinib"]


def safe_spearman(observed: pd.Series, predicted: pd.Series) -> float:
    observed_values = pd.to_numeric(observed, errors="coerce").to_numpy(dtype=float)
    predicted_values = pd.to_numeric(predicted, errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(observed_values) & np.isfinite(predicted_values)
    if valid.sum() < 3 or np.ptp(predicted_values[valid]) == 0:
        return 0.0
    return float(spearmanr(observed_values[valid], predicted_values[valid]).statistic)


def normalize_inputs(gdsc: pd.DataFrame, prism: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    gdsc_out = gdsc.rename(
        columns={"SANGER_MODEL_ID": "model_id", "CELL_LINE_NAME": "cell_line"}
    ).copy()
    gdsc_out["screen"] = "GDSC2"
    gdsc_out["utility"] = -pd.to_numeric(gdsc_out["LN_IC50"], errors="coerce")
    gdsc_out["within_screen_drug_identity_score"] = pd.to_numeric(
        gdsc_out["loo_global_drug_score"], errors="coerce"
    )

    prism_out = prism.copy()
    prism_out["screen"] = "PRISM"
    prism_out["cell_line"] = prism_out["model_name"]
    prism_out["utility"] = -pd.to_numeric(prism_out["auc"], errors="coerce")
    prism_out["within_screen_drug_identity_score"] = pd.to_numeric(
        prism_out["loo_global_drug_score"], errors="coerce"
    )

    columns = [
        "screen",
        "model_id",
        "cell_line",
        "drug_normalized",
        "primary_class",
        "protein_variants",
        "utility",
        "epdri_class_prior_score",
        "within_screen_drug_identity_score",
    ]
    return gdsc_out[columns], prism_out[columns]


def transport_scores(source: pd.DataFrame, target: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for target_row in target.itertuples(index=False):
        training = source.loc[
            source["drug_normalized"].eq(target_row.drug_normalized)
            & ~source["model_id"].eq(target_row.model_id)
        ]
        rows.append(
            {
                **target_row._asdict(),
                "source_screen": source["screen"].iloc[0],
                "cross_screen_drug_identity_score": float(training["utility"].mean()),
                "source_models_for_score": int(training["model_id"].nunique()),
            }
        )
    return pd.DataFrame(rows)


def per_model_metrics(frame: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    methods = {
        "epdri_class_prior": "epdri_class_prior_score",
        "within_screen_drug_identity": "within_screen_drug_identity_score",
        "cross_screen_drug_identity": "cross_screen_drug_identity_score",
    }
    for (target_screen, source_screen, model_id), group in frame.groupby(
        ["screen", "source_screen", "model_id"]
    ):
        for method, score_column in methods.items():
            rows.append(
                {
                    "target_screen": target_screen,
                    "source_screen": source_screen,
                    "model_id": model_id,
                    "cell_line": group["cell_line"].iloc[0],
                    "primary_class": group["primary_class"].iloc[0],
                    "protein_variants": group["protein_variants"].iloc[0],
                    "n_drugs": len(group),
                    "method": method,
                    "spearman": safe_spearman(group["utility"], group[score_column]),
                }
            )
    return pd.DataFrame(rows)


def bootstrap_summary(metrics: pd.DataFrame, n_bootstrap: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows: list[dict[str, Any]] = []
    for target_screen, screen_frame in metrics.groupby("target_screen"):
        pivot = screen_frame.pivot(index="model_id", columns="method", values="spearman").dropna()
        model_ids = pivot.index.to_numpy()
        replicates: dict[str, list[float]] = {method: [] for method in pivot.columns}
        deltas: list[float] = []
        for _ in range(n_bootstrap):
            sampled = rng.choice(model_ids, len(model_ids), replace=True)
            sample = pivot.loc[sampled]
            for method in pivot.columns:
                replicates[method].append(float(sample[method].mean()))
            deltas.append(
                float(
                    (
                        sample["cross_screen_drug_identity"]
                        - sample["within_screen_drug_identity"]
                    ).mean()
                )
            )
        for method in pivot.columns:
            values = np.asarray(replicates[method])
            rows.append(
                {
                    "target_screen": target_screen,
                    "method": method,
                    "n_models": len(pivot),
                    "mean_spearman": float(pivot[method].mean()),
                    "ci95_lower": float(np.quantile(values, 0.025)),
                    "ci95_upper": float(np.quantile(values, 0.975)),
                    "delta_cross_vs_within": (
                        float(np.mean(deltas)) if method == "cross_screen_drug_identity" else math.nan
                    ),
                    "delta_cross_vs_within_ci_lower": (
                        float(np.quantile(deltas, 0.025))
                        if method == "cross_screen_drug_identity"
                        else math.nan
                    ),
                    "delta_cross_vs_within_ci_upper": (
                        float(np.quantile(deltas, 0.975))
                        if method == "cross_screen_drug_identity"
                        else math.nan
                    ),
                }
            )
    return pd.DataFrame(rows)


def prism_panel_sensitivity(prism: pd.DataFrame) -> pd.DataFrame:
    """Post-result diagnostic: recompute rank performance after omitting each TKI."""
    rows: list[dict[str, Any]] = []
    drugs = sorted(prism["drug_normalized"].unique())
    for omitted in [None, *drugs]:
        subset = prism if omitted is None else prism.loc[prism["drug_normalized"].ne(omitted)]
        model_values = [
            safe_spearman(group["utility"], group["within_screen_drug_identity_score"])
            for _, group in subset.groupby("model_id")
        ]
        rows.append(
            {
                "omitted_drug": "none" if omitted is None else omitted,
                "n_drugs": int(subset["drug_normalized"].nunique()),
                "n_models": int(subset["model_id"].nunique()),
                "mean_within_model_spearman": float(np.mean(model_values)),
                "analysis_status": "post_result_panel_composition_diagnostic",
            }
        )
    return pd.DataFrame(rows)


def consistency_summary(path: Path, n_bootstrap: int, seed: int) -> pd.DataFrame:
    frame = pd.read_csv(path)
    values = frame["spearman_gdsc_ln_ic50_vs_prism_auc"].to_numpy(dtype=float)
    rng = np.random.default_rng(seed)
    replicates = np.mean(rng.choice(values, size=(n_bootstrap, len(values)), replace=True), axis=1)
    return pd.DataFrame(
        [{
            "n_models": len(values),
            "mean_spearman": float(np.mean(values)),
            "minimum_spearman": float(np.min(values)),
            "maximum_spearman": float(np.max(values)),
            "bootstrap_ci95_lower": float(np.quantile(replicates, 0.025)),
            "bootstrap_ci95_upper": float(np.quantile(replicates, 0.975)),
            "interpretation": "coarse four-rank distribution; not a reliability coefficient",
        }]
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit cross-screen transport of drug-identity ranks.")
    parser.add_argument("--bootstrap", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=20260722)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "reports/bib_methodology_audit/cross_screen_drug_identity",
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    gdsc = pd.read_csv(
        ROOT / "reports/bib_orthogonal_signal/gdsc2_external_validation/gdsc2_scored_model_drug_rows.csv"
    )
    prism = pd.read_csv(
        ROOT / "reports/bib_orthogonal_signal/prism_external_validation/prism_egfr_tki_scored_rows.csv"
    )
    gdsc, prism = normalize_inputs(gdsc, prism)
    panel_sensitivity = prism_panel_sensitivity(prism)
    consistency = consistency_summary(
        ROOT / "reports/bib_orthogonal_signal/prism_external_validation/gdsc_prism_rank_consistency.csv",
        args.bootstrap,
        args.seed,
    )
    gdsc = gdsc.loc[gdsc["drug_normalized"].isin(COMMON_TKIS)].copy()
    prism = prism.loc[prism["drug_normalized"].isin(COMMON_TKIS)].copy()

    gdsc_target = transport_scores(prism, gdsc)
    prism_target = transport_scores(gdsc, prism)
    scored = pd.concat([gdsc_target, prism_target], ignore_index=True)
    scored = scored.loc[scored["cross_screen_drug_identity_score"].notna()].copy()
    metrics = per_model_metrics(scored)
    summary = bootstrap_summary(metrics, args.bootstrap, args.seed)

    decision = {
        "analysis_date": "2026-07-22",
        "interpretation": "Cross-screen drug-identity transport estimates platform portability; it is not an intrinsic-potency estimate.",
        "same_model_excluded_from_source_screen": True,
        "common_tkis": COMMON_TKIS,
        "target_models": {
            screen: int(group["model_id"].nunique()) for screen, group in scored.groupby("screen")
        },
    }
    scored.to_csv(args.out_dir / "cross_screen_scored_rows.csv", index=False)
    metrics.to_csv(args.out_dir / "cross_screen_per_model_metrics.csv", index=False)
    summary.to_csv(args.out_dir / "cross_screen_metric_summary.csv", index=False)
    panel_sensitivity.to_csv(args.out_dir / "prism_panel_sensitivity.csv", index=False)
    consistency.to_csv(args.out_dir / "cross_screen_consistency_summary.csv", index=False)
    (args.out_dir / "cross_screen_design.json").write_text(
        json.dumps(decision, indent=2), encoding="utf-8"
    )
    report = [
        "# Cross-Screen Drug-Identity Transport Audit",
        "",
        "The empirical mean response for each drug was learned in the other screen. When the same biological model existed in both resources, it was excluded from the source-screen mean before scoring the target model.",
        "",
        "The result is a platform-transport benchmark, not an estimate of intrinsic pharmacological potency. It may retain differences in concentration ranges, assay design and curve fitting.",
        "",
        "## Results",
        "",
        summary.to_markdown(index=False),
        "",
        "## Post-result PRISM panel-composition diagnostic",
        "",
        "This diagnostic was added after the primary results and is not a prespecified robustness test.",
        "",
        panel_sensitivity.to_markdown(index=False),
        "",
        "## Raw model-wise cross-screen consistency",
        "",
        consistency.to_markdown(index=False),
    ]
    (args.out_dir / "cross_screen_report.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
