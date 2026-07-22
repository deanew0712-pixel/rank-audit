from __future__ import annotations

import argparse
import itertools
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml
from scipy.stats import rankdata, spearmanr
from sklearn.metrics import ndcg_score


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


LEVEL_SCORE = {
    "LEVEL_1": 1.00,
    "LEVEL_2": 0.85,
    "LEVEL_3A": 0.65,
    "LEVEL_3B": 0.60,
    "LEVEL_4": 0.45,
    "LEVEL_R1": 0.05,
    "LEVEL_R2": 0.00,
}

METHODS = ["epdri_class_prior", "oncokb_exact", "loo_global_drug", "uninformative"]


def load_yaml(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def epdri_score(priors: dict[str, Any], class_name: str, drug: str) -> float:
    return float(priors.get("class_drug_priors", {}).get(class_name, {}).get(drug, {}).get("score", 0.05))


def oncokb_query_variants(protein_variants: str) -> list[str]:
    variants = [item for item in str(protein_variants).split(";") if item]
    mapped = []
    for variant in variants:
        if "DEL" in variant and any(729 <= int(pos) <= 761 for pos in __import__("re").findall(r"\d+", variant)):
            mapped.append("EXON 19 DELETION")
        else:
            mapped.append(variant.upper())
    return sorted(set(mapped))


def oncokb_score(matrix: pd.DataFrame, protein_variants: str, drug: str) -> tuple[float, str]:
    variants = oncokb_query_variants(protein_variants)
    subset = matrix.loc[
        matrix["alteration_norm"].isin(variants) & matrix["drug_norm"].eq(drug)
    ].copy()
    if subset.empty:
        return 0.0, "not_found"
    if subset["is_resistance_bool"].any():
        levels = sorted(subset.loc[subset["is_resistance_bool"], "best_level"].astype(str).unique())
        return 0.0, ";".join(levels)
    subset["level_score"] = subset["best_level"].map(LEVEL_SCORE).fillna(0.0)
    best = subset.sort_values("level_score", ascending=False).iloc[0]
    return float(best["level_score"]), str(best["best_level"])


def pairwise_concordance(observed_utility: np.ndarray, predicted: np.ndarray) -> float:
    concordance: list[float] = []
    for left, right in itertools.combinations(range(len(observed_utility)), 2):
        observed_delta = observed_utility[left] - observed_utility[right]
        predicted_delta = predicted[left] - predicted[right]
        if observed_delta == 0:
            continue
        if predicted_delta == 0:
            concordance.append(0.5)
        else:
            concordance.append(float(np.sign(observed_delta) == np.sign(predicted_delta)))
    return float(np.mean(concordance)) if concordance else math.nan


def model_metrics(frame: pd.DataFrame, score_col: str, endpoint: str) -> dict[str, float]:
    observed = -pd.to_numeric(frame[endpoint], errors="coerce").to_numpy(dtype=float)
    predicted = pd.to_numeric(frame[score_col], errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(observed) & np.isfinite(predicted)
    observed = observed[valid]
    predicted = predicted[valid]
    if len(observed) < 3:
        return {metric: math.nan for metric in ["spearman", "ndcg", "mrr", "top1_credit", "pairwise_concordance"]}
    rho = 0.0 if np.ptp(predicted) == 0 else spearmanr(observed, predicted).statistic
    observed_ranks = rankdata(-observed, method="average")
    relevance = len(observed) + 1 - observed_ranks
    ndcg = ndcg_score(relevance.reshape(1, -1), predicted.reshape(1, -1), k=min(3, len(observed)))
    observed_best = np.flatnonzero(observed == observed.max())
    predicted_ranks = rankdata(-predicted, method="average")
    mrr = 1.0 / float(predicted_ranks[observed_best].min())
    predicted_best = np.flatnonzero(predicted == predicted.max())
    top1_credit = len(set(observed_best).intersection(predicted_best)) / len(predicted_best)
    return {
        "spearman": float(rho) if np.isfinite(rho) else 0.0,
        "ndcg": float(ndcg),
        "mrr": float(mrr),
        "top1_credit": float(top1_credit),
        "pairwise_concordance": pairwise_concordance(observed, predicted),
    }


def score_rows(labels: pd.DataFrame, priors: dict[str, Any], oncokb: pd.DataFrame) -> pd.DataFrame:
    frame = labels.loc[labels["primary_class"].isin(["pacc", "classical_like", "t790m_like", "ex20ins"])].copy()
    frame["observed_utility_ln_ic50"] = -frame["LN_IC50"]
    frame["observed_utility_auc"] = -frame["AUC"]
    frame["epdri_class_prior_score"] = frame.apply(
        lambda row: epdri_score(priors, row["primary_class"], row["drug_normalized"]), axis=1
    )
    oncokb_values = frame.apply(
        lambda row: oncokb_score(oncokb, row["protein_variants"], row["drug_normalized"]), axis=1
    )
    frame["oncokb_exact_score"] = [item[0] for item in oncokb_values]
    frame["oncokb_exact_level"] = [item[1] for item in oncokb_values]
    frame["uninformative_score"] = 0.0
    loo_scores = []
    for _, row in frame.iterrows():
        training = frame.loc[~frame["SANGER_MODEL_ID"].eq(row["SANGER_MODEL_ID"])]
        loo_scores.append(float(training.loc[training["drug_normalized"].eq(row["drug_normalized"]), "observed_utility_ln_ic50"].mean()))
    frame["loo_global_drug_score"] = loo_scores
    return frame


def metric_table(scored: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    score_columns = {
        "epdri_class_prior": "epdri_class_prior_score",
        "oncokb_exact": "oncokb_exact_score",
        "loo_global_drug": "loo_global_drug_score",
        "uninformative": "uninformative_score",
    }
    for endpoint in ["LN_IC50", "AUC"]:
        for model_id, group in scored.groupby("SANGER_MODEL_ID"):
            for method, score_col in score_columns.items():
                row = {
                    "endpoint": endpoint,
                    "model_id": model_id,
                    "cell_line": group["CELL_LINE_NAME"].iloc[0],
                    "primary_class": group["primary_class"].iloc[0],
                    "major_uncommon_or_pacc": bool(group["major_uncommon_or_pacc"].iloc[0]),
                    "method": method,
                    "n_drugs": len(group),
                }
                row.update(model_metrics(group, score_col, endpoint))
                rows.append(row)
    return pd.DataFrame(rows)


def bootstrap_summary(per_model: pd.DataFrame, n_bootstrap: int, seed: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(seed)
    replicate_rows: list[dict[str, Any]] = []
    for (endpoint, metric), metric_frame in (
        per_model.melt(
            id_vars=["endpoint", "model_id", "method", "major_uncommon_or_pacc"],
            value_vars=["spearman", "ndcg", "mrr", "top1_credit", "pairwise_concordance"],
            var_name="metric",
            value_name="value",
        ).groupby(["endpoint", "metric"])
    ):
        pivot = metric_frame.pivot(index="model_id", columns="method", values="value").dropna()
        model_ids = pivot.index.to_numpy()
        for iteration in range(1, n_bootstrap + 1):
            sampled = rng.choice(model_ids, size=len(model_ids), replace=True)
            sample = pivot.loc[sampled]
            for method in METHODS:
                replicate_rows.append(
                    {
                        "endpoint": endpoint,
                        "metric": metric,
                        "iteration": iteration,
                        "method": method,
                        "mean": float(sample[method].mean()),
                        "delta_vs_oncokb": float((sample[method] - sample["oncokb_exact"]).mean()),
                        "delta_vs_loo_global": float((sample[method] - sample["loo_global_drug"]).mean()),
                    }
                )
    replicates = pd.DataFrame(replicate_rows)
    summary_rows: list[dict[str, Any]] = []
    for keys, group in replicates.groupby(["endpoint", "metric", "method"]):
        endpoint, metric, method = keys
        base = per_model.loc[(per_model["endpoint"].eq(endpoint)) & (per_model["method"].eq(method)), metric]
        row = {
            "endpoint": endpoint,
            "metric": metric,
            "method": method,
            "n_models": int(base.notna().sum()),
            "point_mean": float(base.mean()),
            "bootstrap_mean": float(group["mean"].mean()),
            "ci95_lower": float(group["mean"].quantile(0.025)),
            "ci95_upper": float(group["mean"].quantile(0.975)),
            "delta_vs_oncokb": float(group["delta_vs_oncokb"].mean()),
            "delta_vs_oncokb_ci_lower": float(group["delta_vs_oncokb"].quantile(0.025)),
            "delta_vs_oncokb_ci_upper": float(group["delta_vs_oncokb"].quantile(0.975)),
            "delta_vs_loo_global": float(group["delta_vs_loo_global"].mean()),
            "delta_vs_loo_global_ci_lower": float(group["delta_vs_loo_global"].quantile(0.025)),
            "delta_vs_loo_global_ci_upper": float(group["delta_vs_loo_global"].quantile(0.975)),
        }
        summary_rows.append(row)
    return replicates, pd.DataFrame(summary_rows)


def exact_sign_flip_test(per_model: pd.DataFrame, endpoint: str, metric: str, comparator: str) -> dict[str, Any]:
    pivot = per_model.loc[per_model["endpoint"].eq(endpoint)].pivot(index="model_id", columns="method", values=metric)
    differences = (pivot["epdri_class_prior"] - pivot[comparator]).dropna().to_numpy()
    observed = abs(float(differences.mean()))
    if len(differences) <= 20:
        null = [abs(float(np.mean(differences * np.asarray(signs)))) for signs in itertools.product([-1, 1], repeat=len(differences))]
    else:
        rng = np.random.default_rng(20260720)
        null = [abs(float(np.mean(differences * rng.choice([-1, 1], len(differences))))) for _ in range(100000)]
    p_value = (sum(value >= observed - 1e-12 for value in null)) / len(null)
    return {
        "endpoint": endpoint,
        "metric": metric,
        "comparison": f"epdri_class_prior_vs_{comparator}",
        "n_models": len(differences),
        "mean_paired_difference": float(differences.mean()),
        "two_sided_exact_p": float(p_value),
    }


def write_report(out_dir: Path, scored: pd.DataFrame, summary: pd.DataFrame, tests: pd.DataFrame) -> None:
    primary = summary.loc[(summary["endpoint"].eq("LN_IC50")) & (summary["metric"].eq("spearman"))]
    uncommon = scored.loc[scored["major_uncommon_or_pacc"], ["SANGER_MODEL_ID", "CELL_LINE_NAME", "protein_variants", "primary_class"]].drop_duplicates()
    lines = [
        "# Frozen EPDRI Prior: GDSC2 External Quantitative Validation",
        "",
        "## Design",
        "",
        "- Primary endpoint: within-cell-model ranking of four EGFR TKIs by LN(IC50); lower observed LN(IC50) means greater sensitivity.",
        "- Primary metric: mean within-model Spearman correlation, clustered by biological cell model.",
        "- EPDRI input: frozen class-drug prior only. No GDSC2 value and no patient outcome was used to alter it.",
        "- Models with an unknown EPDRI mutation class were excluded before scoring.",
        "- The leave-one-model-out drug-identity baseline estimates each drug's empirical mean response without using the held-out model. It may capture pharmacology and screen-design effects and is not labelled intrinsic potency.",
        "",
        "## Primary result",
        "",
        primary.to_markdown(index=False),
        "",
        "## Exact paired tests",
        "",
        tests.to_markdown(index=False),
        "",
        "## Uncommon/PACC coverage",
        "",
        uncommon.to_markdown(index=False),
        "",
        "## Interpretation boundary",
        "",
        "This benchmark tests ranking transport to public cell-line pharmacology, not clinical benefit. The three uncommon/PACC models are retained as individual coverage examples only; they do not support subgroup inference or a pooled comparison. Non-detection of an increment is not interpreted as equivalence or evidence that a moderate effect is absent.",
    ]
    (out_dir / "gdsc2_external_validation_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate frozen EGFR class-drug priors on GDSC2.")
    parser.add_argument(
        "--labels",
        type=Path,
        default=ROOT / "reports/bib_orthogonal_signal/public_drug_sensitivity_audit/gdsc2_egfr_tki_model_drug_labels.csv",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "reports/bib_orthogonal_signal/gdsc2_external_validation",
    )
    parser.add_argument("--bootstrap", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=20260720)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    labels = pd.read_csv(args.labels)
    priors = load_yaml(ROOT / "configs/priors.yaml")
    oncokb = pd.read_csv(ROOT / "data/processed/reference/oncokb_egfr_drug_level_matrix.csv")
    oncokb["alteration_norm"] = oncokb["alteration"].astype(str).str.upper()
    oncokb["drug_norm"] = oncokb["drug"].astype(str).str.lower()
    oncokb["is_resistance_bool"] = oncokb["is_resistance"].astype(str).str.lower().eq("true")

    scored = score_rows(labels, priors, oncokb)
    per_model = metric_table(scored)
    replicates, summary = bootstrap_summary(per_model, args.bootstrap, args.seed)
    tests = pd.DataFrame(
        [
            exact_sign_flip_test(per_model, "LN_IC50", "spearman", comparator)
            for comparator in ["oncokb_exact", "loo_global_drug"]
        ]
    )

    scored.to_csv(args.out_dir / "gdsc2_scored_model_drug_rows.csv", index=False)
    per_model.to_csv(args.out_dir / "gdsc2_per_model_rank_metrics.csv", index=False)
    replicates.to_csv(args.out_dir / "gdsc2_cluster_bootstrap_replicates.csv", index=False)
    summary.to_csv(args.out_dir / "gdsc2_metric_summary.csv", index=False)
    tests.to_csv(args.out_dir / "gdsc2_exact_paired_tests.csv", index=False)
    write_report(args.out_dir, scored, summary, tests)
    print(summary.loc[(summary["endpoint"].eq("LN_IC50")) & (summary["metric"].eq("spearman"))].to_string(index=False))
    print(tests.to_string(index=False))


if __name__ == "__main__":
    main()
