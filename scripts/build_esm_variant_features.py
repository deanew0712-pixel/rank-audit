from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MODEL_NAME = "esm2_t6_8M_UR50D"
ALLOWED_MODELS = {
    "esm2_t6_8M_UR50D",
    "esm2_t12_35M_UR50D",
    "esm2_t30_150M_UR50D",
    "esm2_t33_650M_UR50D",
}
WINDOW_START = 688
WINDOW_END = 1022
SUBSTITUTION = re.compile(r"^([A-Z])(\d+)([A-Z])$")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_fasta(path: Path) -> tuple[str, str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    header = next(line for line in lines if line.startswith(">"))
    sequence = "".join(line.strip() for line in lines if line and not line.startswith(">"))
    if not sequence or not set(sequence).issubset(set("ACDEFGHIKLMNPQRSTVWY")):
        raise ValueError("FASTA does not contain one canonical amino-acid sequence")
    return header, sequence


def parse_substitution(variant: str, sequence: str) -> tuple[int, str, str] | None:
    match = SUBSTITUTION.fullmatch(variant)
    if not match:
        return None
    reference, position_text, alternate = match.groups()
    position = int(position_text)
    if position < 1 or position > len(sequence):
        raise ValueError(f"Variant outside sequence: {variant}")
    observed = sequence[position - 1]
    if observed != reference:
        raise ValueError(f"Reference mismatch for {variant}: UniProt has {observed}{position}")
    return position, reference, alternate


def genotype_sequence(variants: list[str], sequence: str) -> tuple[str | None, str]:
    substitutions = []
    for variant in variants:
        parsed = parse_substitution(variant, sequence)
        if parsed is None:
            return None, f"unsupported_non_substitution:{variant}"
        substitutions.append(parsed)
    positions = [item[0] for item in substitutions]
    if len(positions) != len(set(positions)):
        return None, "duplicate_substitution_position"
    mutant = list(sequence)
    for position, _, alternate in substitutions:
        mutant[position - 1] = alternate
    return "".join(mutant), "evaluable"


def load_esm_model(model_name: str):
    import esm
    import torch

    if model_name not in ALLOWED_MODELS:
        allowed = ", ".join(sorted(ALLOWED_MODELS))
        raise ValueError(f"Checkpoint must be one of the frozen sensitivity models: {allowed}")
    model_loader = getattr(esm.pretrained, model_name)
    model, alphabet = model_loader()
    model.eval()
    return model, alphabet, torch


def embed_sequences(sequences: dict[str, str], model_name: str) -> tuple[dict[str, np.ndarray], Path | None]:
    model, alphabet, torch = load_esm_model(model_name)
    batch_converter = alphabet.get_batch_converter()
    labels_and_sequences = [(label, sequence[WINDOW_START - 1 : WINDOW_END]) for label, sequence in sequences.items()]
    _, _, tokens = batch_converter(labels_and_sequences)
    with torch.no_grad():
        output = model(tokens, repr_layers=[model.num_layers], return_contacts=False)
    representations = output["representations"][model.num_layers].cpu().numpy()
    embeddings = {
        label: representations[index, 1 : 1 + (WINDOW_END - WINDOW_START + 1), :]
        for index, (label, _) in enumerate(labels_and_sequences)
    }
    checkpoint = None
    hub_dir = Path(torch.hub.get_dir()) / "checkpoints"
    exact_checkpoint = hub_dir / f"{model_name}.pt"
    if exact_checkpoint.exists():
        checkpoint = exact_checkpoint
    return embeddings, checkpoint


def build_features(models: pd.DataFrame, sequence: str, model_name: str) -> tuple[pd.DataFrame, dict[str, np.ndarray], list[dict[str, Any]], Path | None]:
    records: list[dict[str, Any]] = []
    sequences = {"WT": sequence}
    genotype_by_model: dict[str, str] = {}
    for row in models.itertuples(index=False):
        variants = [item for item in str(row.protein_variants).split(";") if item]
        mutant, status = genotype_sequence(variants, sequence)
        label = f"{row.model_id}|{'+'.join(variants)}"
        genotype_by_model[str(row.model_id)] = label
        records.append(
            {
                "model_id": row.model_id,
                "model_name": row.model_name,
                "protein_variants": row.protein_variants,
                "primary_class": row.primary_class,
                "major_uncommon_or_pacc": row.major_uncommon_or_pacc,
                "esm_status": status,
                "sequence_label": label if mutant is not None else "",
            }
        )
        if mutant is not None:
            sequences[label] = mutant

    embeddings, checkpoint = embed_sequences(sequences, model_name)
    wt = embeddings["WT"]
    feature_rows: list[dict[str, Any]] = []
    delta_arrays: dict[str, np.ndarray] = {}
    for record in records:
        row = dict(record)
        label = row["sequence_label"]
        if not label:
            row.update({"delta_l2_global": np.nan, "delta_l2_mutation_sites": np.nan, "delta_l2_local_mean": np.nan})
            feature_rows.append(row)
            continue
        delta = embeddings[label] - wt
        variants = [item for item in str(row["protein_variants"]).split(";") if item]
        positions = [parse_substitution(item, sequence)[0] for item in variants]
        local_indices = sorted(
            {
                index
                for position in positions
                for index in range(max(0, position - WINDOW_START - 8), min(len(delta), position - WINDOW_START + 9))
            }
        )
        site_indices = [position - WINDOW_START for position in positions]
        site_delta = delta[site_indices].mean(axis=0)
        local_delta = delta[local_indices].mean(axis=0)
        pooled = np.concatenate([site_delta, local_delta])
        delta_arrays[str(row["model_id"])] = pooled.astype(np.float32)
        row.update(
            {
                "delta_l2_global": float(np.linalg.norm(delta.mean(axis=0))),
                "delta_l2_mutation_sites": float(np.linalg.norm(site_delta)),
                "delta_l2_local_mean": float(np.linalg.norm(local_delta)),
            }
        )
        for index, value in enumerate(pooled):
            row[f"esm_delta_{index:03d}"] = float(value)
        feature_rows.append(row)
    return pd.DataFrame(feature_rows), delta_arrays, records, checkpoint


def main() -> None:
    parser = argparse.ArgumentParser(description="Build fixed ESM-2 EGFR genotype delta features.")
    parser.add_argument("--model", default=DEFAULT_MODEL_NAME, choices=sorted(ALLOWED_MODELS))
    parser.add_argument(
        "--fasta", type=Path, default=ROOT / "data/public_sequences/EGFR_P00533_UniProt.fasta"
    )
    parser.add_argument(
        "--models",
        type=Path,
        default=ROOT / "reports/bib_orthogonal_signal/public_drug_sensitivity_audit/egfr_mutant_model_audit.csv",
    )
    parser.add_argument(
        "--out-dir", type=Path, default=ROOT / "reports/bib_orthogonal_signal/esm_variant_features"
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    header, sequence = read_fasta(args.fasta)
    models = pd.read_csv(args.models)
    models = models.loc[models["primary_class"].isin(["pacc", "classical_like", "t790m_like", "ex20ins"])].copy()
    features, arrays, records, checkpoint = build_features(models, sequence, args.model)
    features.to_csv(args.out_dir / "esm2_fixed_genotype_features.csv", index=False)
    np.savez_compressed(args.out_dir / "esm2_fixed_genotype_delta_vectors.npz", **arrays)

    evaluable = features.loc[features["esm_status"].eq("evaluable")]
    coverage_pass = evaluable["model_id"].nunique() >= 3 and evaluable["primary_class"].nunique() >= 2
    manifest = {
        "model_name": args.model,
        "fair_esm_version": importlib.metadata.version("fair-esm"),
        "torch_version": importlib.metadata.version("torch"),
        "checkpoint_url": f"https://dl.fbaipublicfiles.com/fair-esm/models/{args.model}.pt",
        "model_frozen": True,
        "fine_tuned": False,
        "sequence_header": header,
        "sequence_length": len(sequence),
        "sequence_sha256": sha256(args.fasta),
        "window_uniprot_inclusive": [WINDOW_START, WINDOW_END],
        "checkpoint_path": f"$TORCH_HOME/checkpoints/{checkpoint.name}" if checkpoint else None,
        "checkpoint_sha256": sha256(checkpoint) if checkpoint else None,
        "embedding_dimensions": int(next(iter(arrays.values())).shape[0]) if arrays else 0,
        "evaluable_models": int(evaluable["model_id"].nunique()),
        "evaluable_classes": sorted(evaluable["primary_class"].unique().tolist()),
        "coverage_gate_passed": bool(coverage_pass),
        "non_identifiability_note": "Variant-only features are constant across drugs within a model; predictive value is tested only through a prespecified variant-drug interaction.",
    }
    (args.out_dir / "esm2_feature_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    status = features[["model_id", "model_name", "protein_variants", "primary_class", "esm_status"]]
    report = [
        "# Fixed ESM-2 Variant Feature Build",
        "",
        f"- Checkpoint: `{args.model}` (frozen; no fine-tuning).",
        f"- UniProt sequence: `{header}`; SHA-256 `{manifest['sequence_sha256']}`.",
        f"- Encoded window: residues {WINDOW_START}-{WINDOW_END} inclusive.",
        f"- Evaluable models: {manifest['evaluable_models']}; classes: {', '.join(manifest['evaluable_classes'])}.",
        f"- Technical coverage gate: {'PASS' if coverage_pass else 'FAIL'}.",
        "- Complex deletions/delins are not approximated as substitutions and remain explicitly unevaluable in this feature build.",
        "- ESM-only within-model drug ranking is non-identifiable because the variant vector is constant across drugs.",
        "",
        "## Model status",
        "",
        status.to_markdown(index=False),
    ]
    (args.out_dir / "esm2_feature_report.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
