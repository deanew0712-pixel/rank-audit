from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_squared_error
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from run_public_drug_sensitivity_validation import model_metrics

ALPHAS = np.asarray([0.01, 0.1, 1.0, 10.0, 100.0, 1000.0])
METHODS = ["drug_identity_mean", "drug_only_ridge", "drug_plus_genotype_interaction"]


def normalize_gdsc(frame: pd.DataFrame) -> pd.DataFrame:
    output = frame.rename(
        columns={"SANGER_MODEL_ID": "model_id", "CELL_LINE_NAME": "cell_line"}
    ).copy()
    output["screen"] = "GDSC2"
    output["utility"] = -pd.to_numeric(output["LN_IC50"], errors="coerce")
    output["endpoint_value"] = pd.to_numeric(output["LN_IC50"], errors="coerce")
    return output


def normalize_prism(frame: pd.DataFrame) -> pd.DataFrame:
    output = frame.copy()
    output["cell_line"] = output["model_name"]
    output["screen"] = "PRISM"
    output["utility"] = -pd.to_numeric(output["auc"], errors="coerce")
    output["endpoint_value"] = pd.to_numeric(output["auc"], errors="coerce")
    return output


def design_columns(frame: pd.DataFrame, family: str) -> list[str]:
    drugs = sorted(frame["drug_normalized"].astype(str).unique())
    columns = [f"drug::{drug}" for drug in drugs]
    if family == "drug_plus_genotype_interaction":
        interactions = sorted(
            {
                f"class_drug::{class_name}::{drug}"
                for class_name, drug in zip(frame["primary_class"], frame["drug_normalized"])
            }
        )
        columns.extend(interactions)
    return columns


def make_design(frame: pd.DataFrame, columns: list[str]) -> np.ndarray:
    matrix = np.zeros((len(frame), len(columns)), dtype=float)
    index = {column: position for position, column in enumerate(columns)}
    for row_position, row in enumerate(frame.itertuples(index=False)):
        drug_key = f"drug::{row.drug_normalized}"
        if drug_key in index:
            matrix[row_position, index[drug_key]] = 1.0
        interaction_key = f"class_drug::{row.primary_class}::{row.drug_normalized}"
        if interaction_key in index:
            matrix[row_position, index[interaction_key]] = 1.0
    return matrix


def choose_alpha(x: np.ndarray, y: np.ndarray, groups: np.ndarray) -> float:
    unique_groups = np.unique(groups)
    if len(unique_groups) < 3:
        return 10.0
    splitter = GroupKFold(n_splits=min(4, len(unique_groups)))
    losses = {float(alpha): [] for alpha in ALPHAS}
    for train_index, valid_index in splitter.split(x, y, groups):
        for alpha in ALPHAS:
            model = Ridge(alpha=float(alpha), fit_intercept=True).fit(x[train_index], y[train_index])
            prediction = model.predict(x[valid_index])
            losses[float(alpha)].append(mean_squared_error(y[valid_index], prediction) ** 0.5)
    return min(losses, key=lambda alpha: (float(np.mean(losses[alpha])), alpha))


def fit_predict(
    train: pd.DataFrame, test: pd.DataFrame, family: str
) -> tuple[np.ndarray, float, int]:
    columns = design_columns(train, family)
    x_train = make_design(train, columns)
    x_test = make_design(test, columns)
    y_train = train["target_centered"].to_numpy(dtype=float)
    groups = train["model_id"].to_numpy()
    alpha = choose_alpha(x_train, y_train, groups)
    model = Ridge(alpha=alpha, fit_intercept=True).fit(x_train, y_train)
    return model.predict(x_test), alpha, len(columns)


def outer_validate(frame: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    frame = frame.copy()
    frame["target_centered"] = frame.groupby("model_id")["utility"].transform(
        lambda values: values - values.mean()
    )
    prediction_rows: list[pd.DataFrame] = []
    metric_rows: list[dict[str, Any]] = []
    for heldout_model in sorted(frame["model_id"].unique()):
        train = frame.loc[~frame["model_id"].eq(heldout_model)].copy()
        test = frame.loc[frame["model_id"].eq(heldout_model)].copy()
        drug_means = train.groupby("drug_normalized")["target_centered"].mean()
        predictions: dict[str, np.ndarray] = {
            "drug_identity_mean": test["drug_normalized"].map(drug_means).to_numpy(dtype=float)
        }
        metadata: dict[str, tuple[float, int]] = {"drug_identity_mean": (np.nan, len(drug_means))}
        for family in ["drug_only_ridge", "drug_plus_genotype_interaction"]:
            feature_family = "drug_only" if family == "drug_only_ridge" else family
            predictions[family], alpha, dimensions = fit_predict(train, test, feature_family)
            metadata[family] = (alpha, dimensions)

        for method, values in predictions.items():
            output = test[
                [
                    "screen",
                    "model_id",
                    "cell_line",
                    "protein_variants",
                    "primary_class",
                    "drug_normalized",
                    "endpoint_value",
                    "utility",
                    "target_centered",
                ]
            ].copy()
            output["method"] = method
            output["prediction"] = values
            output["selected_alpha"] = metadata[method][0]
            output["design_dimensions"] = metadata[method][1]
            prediction_rows.append(output)

            temp = test.copy()
            temp["prediction"] = values
            temp["analysis_endpoint"] = -temp["utility"]
            metric = {
                "screen": test["screen"].iloc[0],
                "model_id": heldout_model,
                "cell_line": test["cell_line"].iloc[0],
                "protein_variants": test["protein_variants"].iloc[0],
                "primary_class": test["primary_class"].iloc[0],
                "method": method,
                "selected_alpha": metadata[method][0],
                "design_dimensions": metadata[method][1],
            }
            metric.update(model_metrics(temp, "prediction", "analysis_endpoint"))
            metric_rows.append(metric)
    return pd.concat(prediction_rows, ignore_index=True), pd.DataFrame(metric_rows)


def summarize(metrics: pd.DataFrame, n_bootstrap: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows: list[dict[str, Any]] = []
    for screen, screen_frame in metrics.groupby("screen"):
        pivot = screen_frame.pivot(index="model_id", columns="method", values="spearman").dropna()
        model_ids = pivot.index.to_numpy()
        replicate_means = {method: [] for method in METHODS}
        replicate_delta: list[float] = []
        for _ in range(n_bootstrap):
            sampled = rng.choice(model_ids, len(model_ids), replace=True)
            sample = pivot.loc[sampled]
            for method in METHODS:
                replicate_means[method].append(float(sample[method].mean()))
            replicate_delta.append(
                float(
                    (
                        sample["drug_plus_genotype_interaction"] - sample["drug_only_ridge"]
                    ).mean()
                )
            )
        for method in METHODS:
            values = np.asarray(replicate_means[method])
            rows.append(
                {
                    "screen": screen,
                    "method": method,
                    "n_outer_models": len(pivot),
                    "mean_spearman": float(pivot[method].mean()),
                    "ci95_lower": float(np.quantile(values, 0.025)),
                    "ci95_upper": float(np.quantile(values, 0.975)),
                    "delta_interaction_vs_drug_only": (
                        float(np.mean(replicate_delta))
                        if method == "drug_plus_genotype_interaction"
                        else np.nan
                    ),
                    "delta_ci95_lower": (
                        float(np.quantile(replicate_delta, 0.025))
                        if method == "drug_plus_genotype_interaction"
                        else np.nan
                    ),
                    "delta_ci95_upper": (
                        float(np.quantile(replicate_delta, 0.975))
                        if method == "drug_plus_genotype_interaction"
                        else np.nan
                    ),
                    "positive_outer_models_interaction_vs_drug_only": (
                        int((pivot["drug_plus_genotype_interaction"] > pivot["drug_only_ridge"]).sum())
                        if method == "drug_plus_genotype_interaction"
                        else np.nan
                    ),
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit genotype-specific increment beyond drug identity.")
    parser.add_argument("--bootstrap", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=20260722)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "reports/bib_methodology_audit/genotype_incremental",
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    gdsc = normalize_gdsc(
        pd.read_csv(
            ROOT / "reports/bib_orthogonal_signal/gdsc2_external_validation/gdsc2_scored_model_drug_rows.csv"
        )
    )
    prism = normalize_prism(
        pd.read_csv(
            ROOT / "reports/bib_orthogonal_signal/prism_external_validation/prism_egfr_tki_scored_rows.csv"
        )
    )
    required = [
        "screen",
        "model_id",
        "cell_line",
        "protein_variants",
        "primary_class",
        "drug_normalized",
        "utility",
        "endpoint_value",
    ]
    frame = pd.concat([gdsc[required], prism[required]], ignore_index=True)
    prediction_parts = []
    metric_parts = []
    for _, screen_frame in frame.groupby("screen"):
        predictions, metrics = outer_validate(screen_frame)
        prediction_parts.append(predictions)
        metric_parts.append(metrics)
    predictions = pd.concat(prediction_parts, ignore_index=True)
    metrics = pd.concat(metric_parts, ignore_index=True)
    summary = summarize(metrics, args.bootstrap, args.seed)

    predictions.to_csv(args.out_dir / "incremental_outer_predictions.csv", index=False)
    metrics.to_csv(args.out_dir / "incremental_outer_metrics.csv", index=False)
    summary.to_csv(args.out_dir / "incremental_metric_summary.csv", index=False)
    design = {
        "outer_split": "complete biological model holdout",
        "inner_split": "grouped biological model cross-validation",
        "outcome": "within-model centered response utility",
        "primary_contrast": "drug_plus_genotype_interaction minus drug_only_ridge",
        "interpretation_boundary": "Failure to detect an increment is not an equivalence claim.",
    }
    (args.out_dir / "incremental_design.json").write_text(
        json.dumps(design, indent=2), encoding="utf-8"
    )
    report = [
        "# Genotype-Specific Increment Beyond Drug Identity",
        "",
        "Drug-only and drug-plus-class-by-drug models were evaluated with complete biological-model holdout and grouped inner regularization selection. Confidence intervals quantify compatibility with the observed small benchmark; they are not equivalence intervals.",
        "",
        summary.to_markdown(index=False),
    ]
    (args.out_dir / "incremental_report.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
