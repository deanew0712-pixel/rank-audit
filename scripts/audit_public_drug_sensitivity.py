from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from egfr_pacc.classifier import classify_robichaux, normalize_variant


GDSC2_URL = "https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx"
COMPOUND_URL = "https://cmp.cog.sanger.ac.uk/download/screened_compounds_rel_8.5.csv"
MUTATION_URL = "https://cog.sanger.ac.uk/cmp/download/mutations_summary_20260316.zip"

CORE_TKI_NAMES = {
    "afatinib": "afatinib",
    "erlotinib": "erlotinib",
    "gefitinib": "gefitinib",
    "osimertinib": "osimertinib",
    "pf-00299804": "dacomitinib",
    "dacomitinib": "dacomitinib",
}

MAJOR_UNCOMMON = {"G719A", "G719C", "G719D", "G719S", "S768I", "L861Q"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalize_protein_change(value: object) -> str:
    raw = str(value).strip()
    if not raw or raw.lower() == "nan":
        return ""
    return normalize_variant(raw)


def is_exon19_deletion(variant: str) -> bool:
    upper = variant.upper()
    if "DEL" not in upper:
        return False
    positions = [int(item) for item in re.findall(r"\d+", upper)]
    return any(729 <= position <= 761 for position in positions)


def classify_model_variants(variants: list[str]) -> dict[str, Any]:
    normalized = sorted({normalize_protein_change(item) for item in variants if normalize_protein_change(item)})
    classifier_input = ["exon19del" if is_exon19_deletion(item) else item for item in normalized]
    result = classify_robichaux(classifier_input)
    major = sorted(set(normalized).intersection(MAJOR_UNCOMMON))
    is_uncommon = bool(major) or result.primary_class == "pacc"
    buckets: list[str] = []
    if any(item.startswith("G719") for item in normalized):
        buckets.append("G719X")
    if "S768I" in normalized:
        buckets.append("S768I")
    if "L861Q" in normalized:
        buckets.append("L861Q")
    if result.primary_class == "pacc" and not buckets:
        buckets.append("other_PACC")
    return {
        "protein_variants": ";".join(normalized),
        "classifier_variants": ";".join(result.normalized_variants),
        "primary_class": result.primary_class,
        "class_set": ";".join(result.classes),
        "compound_egfr": len(normalized) > 1,
        "compound_conflict": result.compound_conflict_flag,
        "major_uncommon_or_pacc": is_uncommon,
        "uncommon_buckets": ";".join(buckets),
    }


def load_inputs(data_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    response_path = data_dir / "GDSC2_fitted_dose_response_27Oct23.xlsx"
    mutation_path = data_dir / "extracted" / "mutations_summary_20260316.csv"
    compound_path = data_dir / "screened_compounds_rel_8.5.csv"
    for path in (response_path, mutation_path, compound_path):
        if not path.exists():
            raise FileNotFoundError(path)
    responses = pd.read_excel(response_path)
    mutations = pd.read_csv(mutation_path)
    compounds = pd.read_csv(compound_path)
    return responses, mutations, compounds


def build_model_table(mutations: pd.DataFrame) -> pd.DataFrame:
    egfr = mutations.loc[mutations["gene_symbol"].eq("EGFR")].copy()
    rows: list[dict[str, Any]] = []
    for (model_id, model_name), group in egfr.groupby(["model_id", "model_name"], dropna=False):
        row = {"model_id": model_id, "model_name": model_name}
        row.update(classify_model_variants(group["protein_mutation"].dropna().astype(str).tolist()))
        row["egfr_variant_row_count"] = len(group)
        row["max_egfr_vaf"] = pd.to_numeric(group["vaf"], errors="coerce").max()
        row["all_driver_flagged"] = group["cancer_driver"].astype(str).str.lower().eq("t").all()
        rows.append(row)
    return pd.DataFrame(rows).sort_values(["primary_class", "model_name"]).reset_index(drop=True)


def build_response_table(responses: pd.DataFrame, models: pd.DataFrame) -> pd.DataFrame:
    frame = responses.copy()
    frame["drug_normalized"] = frame["DRUG_NAME"].astype(str).str.strip().str.lower().map(CORE_TKI_NAMES)
    frame = frame.loc[frame["drug_normalized"].notna()].copy()
    joined = frame.merge(models, left_on="SANGER_MODEL_ID", right_on="model_id", how="inner", validate="many_to_one")
    key = ["DATASET", "SANGER_MODEL_ID", "drug_normalized"]
    duplicate = joined.duplicated(key, keep=False)
    if duplicate.any():
        duplicate_rows = joined.loc[duplicate, key + ["NLME_CURVE_ID"]]
        raise ValueError(f"Duplicate biological model-drug rows found:\n{duplicate_rows.to_string(index=False)}")
    columns = [
        "DATASET", "SANGER_MODEL_ID", "CELL_LINE_NAME", "CANCER_TYPE", "drug_normalized",
        "DRUG_ID", "DRUG_NAME", "LN_IC50", "AUC", "RMSE", "Z_SCORE", "protein_variants",
        "classifier_variants", "primary_class", "class_set", "compound_egfr", "compound_conflict",
        "major_uncommon_or_pacc", "uncommon_buckets",
    ]
    return joined[columns].sort_values(["SANGER_MODEL_ID", "drug_normalized"]).reset_index(drop=True)


def source_manifest(data_dir: Path) -> pd.DataFrame:
    specs = [
        ("GDSC2 fitted dose response", "GDSC2 27Oct23", GDSC2_URL, data_dir / "GDSC2_fitted_dose_response_27Oct23.xlsx"),
        ("CMP screened compounds", "release 8.5", COMPOUND_URL, data_dir / "screened_compounds_rel_8.5.csv"),
        ("CMP mutation summary", "20260316", MUTATION_URL, data_dir / "mutations_summary_20260316.zip"),
    ]
    return pd.DataFrame(
        [
            {
                "asset": name,
                "version": version,
                "source_url": url,
                "local_path": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
                "file_modified_utc": datetime.fromtimestamp(path.stat().st_mtime, tz=timezone.utc).isoformat(),
            }
            for name, version, url, path in specs
        ]
    )


def evaluate_gates(response_table: pd.DataFrame) -> pd.DataFrame:
    model_drug = response_table.drop_duplicates(["SANGER_MODEL_ID", "drug_normalized"])
    uncommon = model_drug.loc[model_drug["major_uncommon_or_pacc"]]
    buckets = {
        bucket
        for value in uncommon["uncommon_buckets"].dropna().astype(str)
        for bucket in value.split(";")
        if bucket
    }
    rows = [
        {
            "gate": "external_ranking",
            "passed": model_drug["SANGER_MODEL_ID"].nunique() >= 5
            and model_drug["drug_normalized"].nunique() >= 3
            and len(model_drug) >= 15,
            "observed": f"{model_drug['SANGER_MODEL_ID'].nunique()} models; {model_drug['drug_normalized'].nunique()} TKIs; {len(model_drug)} model-drug observations",
            "threshold": ">=5 models; >=3 TKIs; >=15 model-drug observations",
        },
        {
            "gate": "uncommon_variant",
            "passed": uncommon["SANGER_MODEL_ID"].nunique() >= 3 and len(buckets) >= 2,
            "observed": f"{uncommon['SANGER_MODEL_ID'].nunique()} models; {len(buckets)} buckets ({'; '.join(sorted(buckets))})",
            "threshold": ">=3 uncommon/PACC models across >=2 buckets",
        },
        {
            "gate": "cross_dataset",
            "passed": False,
            "observed": "PRISM not yet audited",
            "threshold": ">=3 matched TKIs and >=5 models in each source",
        },
    ]
    return pd.DataFrame(rows)


def write_report(
    out_dir: Path,
    manifest: pd.DataFrame,
    models: pd.DataFrame,
    responses: pd.DataFrame,
    compounds: pd.DataFrame,
    gates: pd.DataFrame,
) -> None:
    mapped_compounds = compounds.loc[
        compounds["DRUG_NAME"].astype(str).str.lower().isin(CORE_TKI_NAMES)
    ].copy()
    lines = [
        "# Public Quantitative Drug-Sensitivity Audit",
        "",
        "## Locked interpretation",
        "",
        "- Unit of independence: one biological cell model-drug pair.",
        "- Multiple EGFR variants in one model are retained as a compound genotype and never counted as separate drug-response observations.",
        "- The 31-patient clinical outcomes were not read or used by this script.",
        "- GDSC2 is suitable for public quantitative ranking validation; it is not a clinical efficacy dataset.",
        "",
        "## Feasibility gates",
        "",
        gates.to_markdown(index=False),
        "",
        "## Coverage",
        "",
        f"- EGFR-mutant models in current CMP mutation summary: {models['model_id'].nunique()}.",
        f"- EGFR-mutant models with at least one mapped GDSC2 TKI response: {responses['SANGER_MODEL_ID'].nunique()}.",
        f"- Unique model-drug observations: {len(responses.drop_duplicates(['SANGER_MODEL_ID', 'drug_normalized']))}.",
        f"- Mapped TKI set: {', '.join(sorted(responses['drug_normalized'].unique()))}.",
        "",
        "## Model classes",
        "",
        models.groupby(["primary_class", "major_uncommon_or_pacc"], dropna=False).size().rename("n_models").reset_index().to_markdown(index=False),
        "",
        "## Source assets",
        "",
        manifest.to_markdown(index=False),
        "",
        "## Mapped compound records",
        "",
        mapped_compounds[["DRUG_ID", "DRUG_NAME", "TARGET", "TARGET_PATHWAY"]].to_markdown(index=False),
        "",
        "## Limitations fixed before modelling",
        "",
        "- Cell-line lineage and co-alterations may affect absolute sensitivity; primary evaluation must therefore use within-model drug ranking and grouped resampling.",
        "- The mutation summary is a current CMP release whereas fitted responses are GDSC2 27Oct23; model identifiers, not names, are the join key.",
        "- Unknown/non-kinase-domain EGFR variants are preserved for audit but excluded from the primary EPDRI class-prior comparison.",
        "- PRISM remains necessary for cross-source confirmation; until audited, the cross-dataset gate is failed by design.",
    ]
    (out_dir / "public_drug_sensitivity_audit.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit public EGFR-TKI quantitative sensitivity coverage.")
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=ROOT / "data/public_drug_sensitivity/gdsc2_27Oct23",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "reports/bib_orthogonal_signal/public_drug_sensitivity_audit",
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    responses_raw, mutations, compounds = load_inputs(args.data_dir)
    models = build_model_table(mutations)
    responses = build_response_table(responses_raw, models)
    manifest = source_manifest(args.data_dir)
    gates = evaluate_gates(responses)

    models.to_csv(args.out_dir / "egfr_mutant_model_audit.csv", index=False)
    responses.to_csv(args.out_dir / "gdsc2_egfr_tki_model_drug_labels.csv", index=False)
    manifest.to_csv(args.out_dir / "source_manifest.csv", index=False)
    gates.to_csv(args.out_dir / "feasibility_gates.csv", index=False)
    (args.out_dir / "feasibility_gates.json").write_text(
        json.dumps(gates.to_dict(orient="records"), indent=2), encoding="utf-8"
    )
    write_report(args.out_dir, manifest, models, responses, compounds, gates)
    print(gates.to_string(index=False))
    print({"out_dir": str(args.out_dir.resolve()), "model_drug_rows": len(responses)})


if __name__ == "__main__":
    main()
