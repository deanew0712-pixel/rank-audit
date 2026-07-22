from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_squared_error
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from run_public_drug_sensitivity_validation import model_metrics


ALPHAS = np.asarray([0.01, 0.1, 1.0, 10.0, 100.0, 1000.0])
METHODS = [
    "epdri_class_prior",
    "loo_global_drug",
    "drug_descriptor",
    "esm_only_negative_control",
    "additive",
    "esm_drug_interaction",
]
DRUG_FEATURES = ["mol_wt", "logp", "tpsa", "hbd", "hba", "rotatable", "fraction_csp3", "ring_count"]
ESM_FEATURES = ["delta_l2_global", "delta_l2_mutation_sites", "delta_l2_local_mean"]


def first_structure(value: object) -> str:
    return str(value).split(", ")[0].strip()


def descriptor_row(drug: str, smiles: str) -> dict[str, Any]:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"RDKit could not parse {drug}: {smiles}")
    canonical = Chem.MolToSmiles(molecule, canonical=True)
    return {
        "drug_normalized": drug,
        "canonical_smiles": canonical,
        "mol_wt": Descriptors.MolWt(molecule),
        "logp": Crippen.MolLogP(molecule),
        "tpsa": rdMolDescriptors.CalcTPSA(molecule),
        "hbd": Lipinski.NumHDonors(molecule),
        "hba": Lipinski.NumHAcceptors(molecule),
        "rotatable": Lipinski.NumRotatableBonds(molecule),
        "fraction_csp3": rdMolDescriptors.CalcFractionCSP3(molecule),
        "ring_count": Lipinski.RingCount(molecule),
    }


def build_drug_descriptors(metadata: pd.DataFrame, drugs: list[str]) -> pd.DataFrame:
    rows = []
    for drug in drugs:
        subset = metadata.loc[metadata["name"].astype(str).str.lower().eq(drug)].copy()
        if subset.empty:
            raise ValueError(f"No PRISM structure metadata for {drug}")
        preferred = subset.loc[subset["screen_id"].eq("MTS010")]
        source = preferred if not preferred.empty else subset
        smiles = first_structure(source["smiles"].dropna().iloc[0])
        row = descriptor_row(drug, smiles)
        row["prism_broad_id"] = str(source["broad_id"].iloc[0])
        row["prism_screen_id"] = str(source["screen_id"].iloc[0])
        rows.append(row)
    return pd.DataFrame(rows)


def prepare_matrix(scored: pd.DataFrame, esm: pd.DataFrame, descriptors: pd.DataFrame) -> pd.DataFrame:
    evaluable = esm.loc[esm["esm_status"].eq("evaluable"), ["model_id"] + ESM_FEATURES].copy()
    frame = scored.merge(evaluable, left_on="SANGER_MODEL_ID", right_on="model_id", how="inner", validate="many_to_one")
    frame = frame.merge(descriptors, on="drug_normalized", how="inner", validate="many_to_one")
    frame["target_centered"] = frame.groupby("SANGER_MODEL_ID")["observed_utility_ln_ic50"].transform(lambda values: values - values.mean())
    return frame.sort_values(["SANGER_MODEL_ID", "drug_normalized"]).reset_index(drop=True)


def feature_matrix(frame: pd.DataFrame, family: str) -> np.ndarray:
    drug = frame[DRUG_FEATURES].to_numpy(dtype=float)
    esm = frame[ESM_FEATURES].to_numpy(dtype=float)
    prior = frame[["epdri_class_prior_score"]].to_numpy(dtype=float)
    if family == "drug_descriptor":
        return drug
    if family == "esm_only_negative_control":
        return esm
    if family == "additive":
        return np.column_stack([prior, drug, esm])
    if family == "esm_drug_interaction":
        interaction = np.einsum("ij,ik->ijk", esm, drug).reshape(len(frame), -1)
        return np.column_stack([prior, drug, esm, interaction])
    raise ValueError(family)


def choose_alpha(x: np.ndarray, y: np.ndarray, groups: np.ndarray) -> float:
    unique_groups = np.unique(groups)
    if len(unique_groups) < 3:
        return 10.0
    splitter = GroupKFold(n_splits=min(4, len(unique_groups)))
    losses = {float(alpha): [] for alpha in ALPHAS}
    for train_index, valid_index in splitter.split(x, y, groups):
        scaler = StandardScaler().fit(x[train_index])
        x_train = scaler.transform(x[train_index])
        x_valid = scaler.transform(x[valid_index])
        for alpha in ALPHAS:
            model = Ridge(alpha=float(alpha)).fit(x_train, y[train_index])
            losses[float(alpha)].append(mean_squared_error(y[valid_index], model.predict(x_valid)) ** 0.5)
    return min(losses, key=lambda alpha: (float(np.mean(losses[alpha])), alpha))


def fit_predict(train: pd.DataFrame, test: pd.DataFrame, family: str) -> tuple[np.ndarray, float]:
    x_train = feature_matrix(train, family)
    x_test = feature_matrix(test, family)
    y_train = train["target_centered"].to_numpy(dtype=float)
    groups = train["SANGER_MODEL_ID"].to_numpy()
    alpha = choose_alpha(x_train, y_train, groups)
    scaler = StandardScaler().fit(x_train)
    model = Ridge(alpha=alpha).fit(scaler.transform(x_train), y_train)
    return model.predict(scaler.transform(x_test)), alpha


def run_outer_validation(frame: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    prediction_rows: list[pd.DataFrame] = []
    metric_rows: list[dict[str, Any]] = []
    for heldout_model in sorted(frame["SANGER_MODEL_ID"].unique()):
        train = frame.loc[~frame["SANGER_MODEL_ID"].eq(heldout_model)].copy()
        test = frame.loc[frame["SANGER_MODEL_ID"].eq(heldout_model)].copy()
        predictions: dict[str, np.ndarray] = {
            "epdri_class_prior": test["epdri_class_prior_score"].to_numpy(dtype=float),
            "loo_global_drug": test["drug_normalized"].map(train.groupby("drug_normalized")["target_centered"].mean()).to_numpy(dtype=float),
        }
        alpha_by_method: dict[str, float] = {}
        for family in METHODS[2:]:
            predictions[family], alpha_by_method[family] = fit_predict(train, test, family)
        for method, values in predictions.items():
            output = test[["SANGER_MODEL_ID", "CELL_LINE_NAME", "protein_variants", "primary_class", "drug_normalized", "LN_IC50", "AUC", "target_centered"]].copy()
            output["method"] = method
            output["prediction"] = values
            output["selected_alpha"] = alpha_by_method.get(method, np.nan)
            prediction_rows.append(output)
            metric = {
                "model_id": heldout_model,
                "cell_line": test["CELL_LINE_NAME"].iloc[0],
                "protein_variants": test["protein_variants"].iloc[0],
                "primary_class": test["primary_class"].iloc[0],
                "method": method,
            }
            temp = test.copy()
            temp["prediction"] = values
            metric.update(model_metrics(temp, "prediction", "LN_IC50"))
            metric_rows.append(metric)
    return pd.concat(prediction_rows, ignore_index=True), pd.DataFrame(metric_rows)


def summarize(metrics: pd.DataFrame, n_bootstrap: int, seed: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(seed)
    model_ids = metrics["model_id"].unique()
    replicate_rows = []
    for iteration in range(1, n_bootstrap + 1):
        sampled = rng.choice(model_ids, size=len(model_ids), replace=True)
        sample = pd.concat([metrics.loc[metrics["model_id"].eq(model)] for model in sampled], ignore_index=True)
        pivot = sample.pivot_table(index=sample.index // len(METHODS), columns="method", values="spearman")
        for method in METHODS:
            values = sample.loc[sample["method"].eq(method), "spearman"]
            replicate_rows.append(
                {
                    "iteration": iteration,
                    "method": method,
                    "mean_spearman": float(values.mean()),
                    "delta_vs_epdri": float(values.mean() - sample.loc[sample["method"].eq("epdri_class_prior"), "spearman"].mean()),
                    "delta_vs_loo_global": float(values.mean() - sample.loc[sample["method"].eq("loo_global_drug"), "spearman"].mean()),
                }
            )
    replicates = pd.DataFrame(replicate_rows)
    rows = []
    for method, group in replicates.groupby("method"):
        point = metrics.loc[metrics["method"].eq(method)]
        rows.append(
            {
                "method": method,
                "n_outer_models": point["model_id"].nunique(),
                "mean_spearman": float(point["spearman"].mean()),
                "mean_ndcg": float(point["ndcg"].mean()),
                "mean_mrr": float(point["mrr"].mean()),
                "mean_pairwise_concordance": float(point["pairwise_concordance"].mean()),
                "spearman_ci95_lower": float(group["mean_spearman"].quantile(0.025)),
                "spearman_ci95_upper": float(group["mean_spearman"].quantile(0.975)),
                "delta_vs_epdri": float(group["delta_vs_epdri"].mean()),
                "delta_vs_epdri_ci95_lower": float(group["delta_vs_epdri"].quantile(0.025)),
                "delta_vs_epdri_ci95_upper": float(group["delta_vs_epdri"].quantile(0.975)),
                "delta_vs_loo_global": float(group["delta_vs_loo_global"].mean()),
                "delta_vs_loo_global_ci95_lower": float(group["delta_vs_loo_global"].quantile(0.025)),
                "delta_vs_loo_global_ci95_upper": float(group["delta_vs_loo_global"].quantile(0.975)),
            }
        )
    return replicates, pd.DataFrame(rows)


def interaction_gate(metrics: pd.DataFrame, summary: pd.DataFrame) -> dict[str, Any]:
    pivot = metrics.pivot(index="model_id", columns="method", values="spearman")
    interaction = float(summary.loc[summary["method"].eq("esm_drug_interaction"), "mean_spearman"].iloc[0])
    epdri = float(summary.loc[summary["method"].eq("epdri_class_prior"), "mean_spearman"].iloc[0])
    global_score = float(summary.loc[summary["method"].eq("loo_global_drug"), "mean_spearman"].iloc[0])
    positive_folds = int((pivot["esm_drug_interaction"] > pivot["loo_global_drug"]).sum())
    passed = interaction > max(epdri, global_score) and positive_folds >= math.ceil(len(pivot) / 2)
    return {
        "passed": bool(passed),
        "rule": "mean Spearman exceeds both frozen EPDRI and LOO-global baselines, with improvement over LOO-global in at least half of outer models",
        "interaction_mean_spearman": interaction,
        "epdri_mean_spearman": epdri,
        "loo_global_mean_spearman": global_score,
        "positive_outer_models_vs_loo_global": positive_folds,
        "n_outer_models": len(pivot),
        "boltz2_decision": "proceed_to_feasibility_only" if passed else "do_not_run_for_predictive_claim",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Nested grouped validation of fixed ESM-by-drug interactions.")
    parser.add_argument("--bootstrap", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=20260720)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "reports/bib_orthogonal_signal/variant_drug_interaction")
    parser.add_argument(
        "--esm-features",
        type=Path,
        default=ROOT / "reports/bib_orthogonal_signal/esm_variant_features/esm2_fixed_genotype_features.csv",
    )
    parser.add_argument("--esm-label", default="ESM-2 8M")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    scored = pd.read_csv(ROOT / "reports/bib_orthogonal_signal/gdsc2_external_validation/gdsc2_scored_model_drug_rows.csv")
    esm = pd.read_csv(args.esm_features)
    metadata = pd.read_csv(ROOT / "data/public_drug_sensitivity/prism_19Q4/secondary-screen-replicate-collapsed-treatment-info.csv")
    descriptors = build_drug_descriptors(metadata, sorted(scored["drug_normalized"].unique()))
    frame = prepare_matrix(scored, esm, descriptors)
    predictions, metrics = run_outer_validation(frame)
    replicates, summary = summarize(metrics, args.bootstrap, args.seed)
    gate = interaction_gate(metrics, summary)

    descriptors.to_csv(args.out_dir / "fixed_drug_descriptors.csv", index=False)
    frame.to_csv(args.out_dir / "interaction_analysis_matrix.csv", index=False)
    predictions.to_csv(args.out_dir / "outer_holdout_predictions.csv", index=False)
    metrics.to_csv(args.out_dir / "outer_holdout_metrics.csv", index=False)
    replicates.to_csv(args.out_dir / "cluster_bootstrap_replicates.csv", index=False)
    summary.to_csv(args.out_dir / "interaction_metric_summary.csv", index=False)
    (args.out_dir / "interaction_gate.json").write_text(json.dumps(gate, indent=2), encoding="utf-8")
    report = [
        "# Fixed ESM-by-Drug Interaction Validation",
        "",
        "- Outer split: complete biological cell model holdout.",
        "- Inner split: grouped by biological model for ridge-alpha selection.",
        "- Target: within-model centered negative LN(IC50).",
        f"- Fixed variant features: three {args.esm_label} delta norms; no fine-tuning.",
        "- Fixed drug features: eight RDKit physicochemical descriptors from PRISM 19Q4 structures.",
        f"- Evaluable outer models: {frame['SANGER_MODEL_ID'].nunique()}; model-drug observations: {len(frame)}.",
        "",
        "## Results",
        "",
        summary.to_markdown(index=False),
        "",
        "## Prespecified gate",
        "",
        "```json",
        json.dumps(gate, indent=2),
        "```",
        "",
        "## Interpretation",
        "",
        "This small benchmark is a leakage-controlled feasibility analysis. Failure of the interaction gate does not establish equivalence or prove that structural features lack value. It prevents a predictive Boltz-2 escalation because five outer models cannot support a stable additional feature comparison.",
    ]
    (args.out_dir / "interaction_validation_report.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(summary.to_string(index=False))
    print(json.dumps(gate, indent=2))


if __name__ == "__main__":
    main()
