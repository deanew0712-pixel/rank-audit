from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from run_public_drug_sensitivity_validation import (
    METHODS as GDSC_METHODS,
    epdri_score,
    load_yaml,
    model_metrics,
    oncokb_score,
)


PRISM_ARTICLE = "https://figshare.com/articles/dataset/9393293"
PRISM_FILE_ID = "20237739"
CORE_TKIS = ["afatinib", "dacomitinib", "erlotinib", "gefitinib", "osimertinib"]
EXCLUDED_NAME_KEYS = {
    "PC3": "Ambiguous cross-resource identity: CMP/GDSC labels this model PC-3 [JPC-3], whereas PRISM maps PC3_PROSTATE; excluded before response review."
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def name_key(value: object) -> str:
    prefix = str(value).split("_")[0]
    return re.sub(r"[^A-Z0-9]", "", prefix.upper())


def read_selected_curves(path: Path) -> pd.DataFrame:
    columns = [
        "broad_id", "depmap_id", "ccle_name", "screen_id", "r2", "auc", "ec50", "ic50",
        "name", "passed_str_profiling", "row_name",
    ]
    selected = []
    for chunk in pd.read_csv(path, usecols=columns, chunksize=200_000, low_memory=False):
        keep = chunk["name"].astype(str).str.lower().isin(CORE_TKIS)
        selected.append(chunk.loc[keep].copy())
    frame = pd.concat(selected, ignore_index=True)
    frame["drug_normalized"] = frame["name"].astype(str).str.lower()
    frame["passed_str_bool"] = frame["passed_str_profiling"].astype(str).str.lower().eq("true")
    frame = frame.loc[frame["passed_str_bool"]].copy()
    frame["screen_priority"] = frame["screen_id"].eq("MTS010").astype(int)
    frame["r2_numeric"] = pd.to_numeric(frame["r2"], errors="coerce").fillna(-np.inf)
    frame = frame.sort_values(
        ["depmap_id", "drug_normalized", "screen_priority", "r2_numeric"],
        ascending=[True, True, False, False],
    )
    frame = frame.drop_duplicates(["depmap_id", "drug_normalized"], keep="first")
    return frame.drop(columns=["screen_priority", "r2_numeric"])


def map_models(curves: pd.DataFrame, cell_info: pd.DataFrame, model_audit: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    cells = cell_info.copy()
    cells["name_key"] = cells["ccle_name"].map(name_key)
    models = model_audit.copy()
    models["name_key"] = models["model_name"].map(name_key)
    cells = cells.loc[cells["name_key"].isin(models["name_key"])].copy()
    crosswalk = models.merge(cells, on="name_key", suffixes=("_cmp", "_prism"), validate="one_to_one")
    crosswalk["identity_status"] = crosswalk["name_key"].map(EXCLUDED_NAME_KEYS).fillna("accepted_name_key_match")
    accepted = crosswalk.loc[~crosswalk["name_key"].isin(EXCLUDED_NAME_KEYS)].copy()
    labels = curves.merge(
        accepted[["depmap_id", "model_id", "model_name", "protein_variants", "primary_class", "major_uncommon_or_pacc", "name_key"]],
        on="depmap_id",
        how="inner",
        validate="many_to_one",
    )
    labels = labels.loc[labels["primary_class"].ne("unknown")].copy()
    labels["auc"] = pd.to_numeric(labels["auc"], errors="coerce")
    labels = labels.loc[labels["auc"].notna()].copy()
    return labels.sort_values(["model_id", "drug_normalized"]), crosswalk


def score_prism(labels: pd.DataFrame, priors: dict[str, Any], oncokb: pd.DataFrame) -> pd.DataFrame:
    frame = labels.copy()
    frame["epdri_class_prior_score"] = frame.apply(
        lambda row: epdri_score(priors, row["primary_class"], row["drug_normalized"]), axis=1
    )
    values = frame.apply(
        lambda row: oncokb_score(oncokb, row["protein_variants"], row["drug_normalized"]), axis=1
    )
    frame["oncokb_exact_score"] = [item[0] for item in values]
    frame["oncokb_exact_level"] = [item[1] for item in values]
    frame["uninformative_score"] = 0.0
    utility = -frame["auc"]
    frame["loo_global_drug_score"] = [
        float(utility.loc[~frame["model_id"].eq(row.model_id) & frame["drug_normalized"].eq(row.drug_normalized)].mean())
        for row in frame.itertuples()
    ]
    return frame


def per_model_metrics(scored: pd.DataFrame) -> pd.DataFrame:
    score_columns = {
        "epdri_class_prior": "epdri_class_prior_score",
        "oncokb_exact": "oncokb_exact_score",
        "loo_global_drug": "loo_global_drug_score",
        "uninformative": "uninformative_score",
    }
    rows = []
    for model_id, group in scored.groupby("model_id"):
        for method, score_col in score_columns.items():
            row = {
                "model_id": model_id,
                "cell_line": group["model_name"].iloc[0],
                "protein_variants": group["protein_variants"].iloc[0],
                "primary_class": group["primary_class"].iloc[0],
                "method": method,
                "n_drugs": len(group),
            }
            row.update(model_metrics(group, score_col, "auc"))
            rows.append(row)
    return pd.DataFrame(rows)


def bootstrap(metrics: pd.DataFrame, n_bootstrap: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    models = metrics["model_id"].unique()
    rows = []
    for iteration in range(1, n_bootstrap + 1):
        sampled = rng.choice(models, len(models), replace=True)
        sample = pd.concat([metrics.loc[metrics["model_id"].eq(model)] for model in sampled], ignore_index=True)
        for method in ["epdri_class_prior", "oncokb_exact", "loo_global_drug", "uninformative"]:
            values = sample.loc[sample["method"].eq(method), "spearman"]
            rows.append({"iteration": iteration, "method": method, "mean_spearman": float(values.mean())})
    replicate = pd.DataFrame(rows)
    summary = []
    for method, group in replicate.groupby("method"):
        point = metrics.loc[metrics["method"].eq(method), "spearman"]
        summary.append(
            {
                "method": method,
                "n_models": int(point.notna().sum()),
                "mean_spearman": float(point.mean()),
                "ci95_lower": float(group["mean_spearman"].quantile(0.025)),
                "ci95_upper": float(group["mean_spearman"].quantile(0.975)),
            }
        )
    return pd.DataFrame(summary)


def exact_sign_flip(
    metrics: pd.DataFrame,
    comparator: str,
    n_bootstrap: int = 5000,
    seed: int = 20260720,
) -> dict[str, Any]:
    pivot = metrics.pivot(index="model_id", columns="method", values="spearman").dropna()
    differences = (pivot["epdri_class_prior"] - pivot[comparator]).to_numpy(dtype=float)
    observed = abs(float(differences.mean()))
    null = [
        abs(float(np.mean(differences * np.asarray(signs))))
        for signs in itertools.product([-1, 1], repeat=len(differences))
    ]
    rng = np.random.default_rng(seed)
    bootstrap_differences = [
        float(rng.choice(differences, size=len(differences), replace=True).mean())
        for _ in range(n_bootstrap)
    ]
    return {
        "comparison": f"epdri_class_prior_vs_{comparator}",
        "n_models": len(differences),
        "mean_paired_spearman_difference": float(differences.mean()),
        "paired_difference_ci95_lower": float(np.quantile(bootstrap_differences, 0.025)),
        "paired_difference_ci95_upper": float(np.quantile(bootstrap_differences, 0.975)),
        "two_sided_exact_p": float(sum(value >= observed - 1e-12 for value in null) / len(null)),
    }


def cross_source_consistency(prism: pd.DataFrame, gdsc: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    common = prism.merge(
        gdsc[["SANGER_MODEL_ID", "drug_normalized", "LN_IC50", "AUC"]],
        left_on=["model_id", "drug_normalized"],
        right_on=["SANGER_MODEL_ID", "drug_normalized"],
        how="inner",
        validate="one_to_one",
    )
    rows = []
    for model_id, group in common.groupby("model_id"):
        ln = pd.DataFrame({"gdsc": group["LN_IC50"], "prism": group["auc"]}).corr(method="spearman").iloc[0, 1]
        auc = pd.DataFrame({"gdsc": group["AUC"], "prism": group["auc"]}).corr(method="spearman").iloc[0, 1]
        rows.append(
            {
                "model_id": model_id,
                "cell_line": group["model_name"].iloc[0],
                "n_matched_drugs": len(group),
                "spearman_gdsc_ln_ic50_vs_prism_auc": float(ln),
                "spearman_gdsc_auc_vs_prism_auc": float(auc),
            }
        )
    consistency = pd.DataFrame(rows)
    gate = {
        "passed": common["drug_normalized"].nunique() >= 3 and common["model_id"].nunique() >= 5,
        "matched_tkis": int(common["drug_normalized"].nunique()),
        "matched_models": int(common["model_id"].nunique()),
        "matched_model_drug_rows": len(common),
        "mean_modelwise_spearman_gdsc_ln_ic50_vs_prism_auc": float(consistency["spearman_gdsc_ln_ic50_vs_prism_auc"].mean()),
    }
    return consistency, gate


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit PRISM EGFR-TKI labels and run cross-source validation.")
    parser.add_argument("--bootstrap", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=20260720)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "reports/bib_orthogonal_signal/prism_external_validation")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    prism_dir = ROOT / "data/public_drug_sensitivity/prism_19Q4"
    curve_path = prism_dir / "secondary-screen-dose-response-curve-parameters.csv"
    curves = read_selected_curves(curve_path)
    cells = pd.read_csv(prism_dir / "secondary-screen-cell-line-info.csv")
    models = pd.read_csv(ROOT / "reports/bib_orthogonal_signal/public_drug_sensitivity_audit/egfr_mutant_model_audit.csv")
    labels, crosswalk = map_models(curves, cells, models)

    priors = load_yaml(ROOT / "configs/priors.yaml")
    oncokb = pd.read_csv(ROOT / "data/processed/reference/oncokb_egfr_drug_level_matrix.csv")
    oncokb["alteration_norm"] = oncokb["alteration"].astype(str).str.upper()
    oncokb["drug_norm"] = oncokb["drug"].astype(str).str.lower()
    oncokb["is_resistance_bool"] = oncokb["is_resistance"].astype(str).str.lower().eq("true")
    scored = score_prism(labels, priors, oncokb)
    metrics = per_model_metrics(scored)
    summary = bootstrap(metrics, args.bootstrap, args.seed)
    paired_tests = pd.DataFrame(
        [
            exact_sign_flip(metrics, comparator, args.bootstrap, args.seed)
            for comparator in ["oncokb_exact", "loo_global_drug"]
        ]
    )

    gdsc = pd.read_csv(ROOT / "reports/bib_orthogonal_signal/public_drug_sensitivity_audit/gdsc2_egfr_tki_model_drug_labels.csv")
    consistency, gate = cross_source_consistency(scored, gdsc)
    manifest = {
        "release": "PRISM Repurposing 19Q4, version 4",
        "article_url": PRISM_ARTICLE,
        "figshare_file_id": PRISM_FILE_ID,
        "figshare_computed_md5": "e629b9d505ad3d6bf65fde96f1c54bee",
        "curve_file_bytes": curve_path.stat().st_size,
        "curve_file_sha256": sha256(curve_path),
        "preferred_screen": "MTS010 when available; otherwise highest-r2 available screen. This hierarchy uses screen identity and curve-fit quality, not potency magnitude or rank outcome.",
        "identity_exclusions": EXCLUDED_NAME_KEYS,
    }

    curves.to_csv(args.out_dir / "prism_selected_egfr_tki_curves_all_models.csv", index=False)
    crosswalk.to_csv(args.out_dir / "prism_cmp_model_crosswalk_audit.csv", index=False)
    scored.to_csv(args.out_dir / "prism_egfr_tki_scored_rows.csv", index=False)
    metrics.to_csv(args.out_dir / "prism_per_model_rank_metrics.csv", index=False)
    summary.to_csv(args.out_dir / "prism_metric_summary.csv", index=False)
    paired_tests.to_csv(args.out_dir / "prism_exact_paired_tests.csv", index=False)
    consistency.to_csv(args.out_dir / "gdsc_prism_rank_consistency.csv", index=False)
    (args.out_dir / "cross_dataset_gate.json").write_text(json.dumps(gate, indent=2), encoding="utf-8")
    (args.out_dir / "prism_source_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    report = [
        "# PRISM External and Cross-Source Validation",
        "",
        f"- PRISM classifiable EGFR-mutant models: {scored['model_id'].nunique()}.",
        f"- PRISM TKI set: {', '.join(sorted(scored['drug_normalized'].unique()))}.",
        f"- Cross-dataset gate: {'PASS' if gate['passed'] else 'FAIL'} ({gate['matched_models']} models, {gate['matched_tkis']} TKIs).",
        "- The MTS010 preference, STR requirement and fallback to highest curve-fit R-squared were specified without reference to potency magnitude or drug-rank outcomes.",
        "- PC3 was excluded before potency or rank inspection because its resource-level identity/tissue labels conflict.",
        "",
        "## PRISM rank validation",
        "",
        summary.to_markdown(index=False),
        "",
        "## Exact paired tests",
        "",
        paired_tests.to_markdown(index=False),
        "",
        "## GDSC2-PRISM consistency",
        "",
        consistency.to_markdown(index=False),
        "",
        "## Interpretation",
        "",
        "Cross-source agreement is itself an audited property. Weak agreement limits the attainable performance of any model trained on one screen and evaluated on the other and must not be hidden by pooling the datasets.",
    ]
    (args.out_dir / "prism_external_validation_report.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(summary.to_string(index=False))
    print(json.dumps(gate, indent=2))


if __name__ == "__main__":
    main()
