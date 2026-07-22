#!/usr/bin/env python3
"""Run the reusable RANK-AUDIT workflow from curated inputs to submission outputs."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PYTHON = ROOT / ".venv" / "bin" / "python"
REPORT = ROOT / "reports" / "bib_methodology_audit"


def run(label: str, command: list[str]) -> None:
    print(f"[RANK-AUDIT] {label}", flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def require(path: Path, label: str) -> None:
    if not path.exists():
        raise FileNotFoundError(f"{label} is missing: {path}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run label audit, strong baselines, increment tests, transport, "
        "versioned falsification and the minimal isogenic benchmark."
    )
    parser.add_argument(
        "--refresh-esm",
        action="store_true",
        help="Rebuild the frozen ESM-2 8M and 35M features before validation.",
    )
    parser.add_argument(
        "--refresh-literature",
        action="store_true",
        help="Repeat the network-dependent Europe PMC terminology audit.",
    )
    parser.add_argument("--skip-docs", action="store_true")
    parser.add_argument("--skip-package", action="store_true")
    parser.add_argument("--run-tests", action="store_true")
    parser.add_argument(
        "--release-replay",
        action="store_true",
        help="Reuse the archived GDSC2/PRISM scored tables when raw source releases are not redistributed.",
    )
    args = parser.parse_args()

    python = str(PYTHON if PYTHON.exists() else Path(sys.executable))
    commands: list[tuple[str, list[str]]] = []
    if args.release_replay:
        require(
            ROOT / "reports/bib_orthogonal_signal/gdsc2_external_validation/gdsc2_scored_model_drug_rows.csv",
            "Archived GDSC2 scored table",
        )
        require(
            ROOT / "reports/bib_orthogonal_signal/prism_external_validation/prism_egfr_tki_scored_rows.csv",
            "Archived PRISM scored table",
        )
    else:
        commands.extend(
            [
                ("public-label audit", [python, "scripts/audit_public_drug_sensitivity.py"]),
                ("GDSC2 ranking audit", [python, "scripts/run_public_drug_sensitivity_validation.py"]),
                ("PRISM ranking audit", [python, "scripts/audit_prism_external_validation.py"]),
            ]
        )
    commands.extend(
        [
            ("cross-screen transport", [python, "scripts/run_cross_screen_drug_identity_audit.py"]),
            ("categorical genotype increment", [python, "scripts/run_genotype_incremental_audit.py"]),
        ]
    )
    for label, command in commands:
        run(label, command)

    esm8 = ROOT / "reports/bib_orthogonal_signal/esm_variant_features/esm2_fixed_genotype_features.csv"
    esm35 = REPORT / "esm_variant_features_35m/esm2_fixed_genotype_features.csv"
    if args.refresh_esm:
        run(
            "ESM-2 8M feature build",
            [python, "scripts/build_esm_variant_features.py", "--model", "esm2_t6_8M_UR50D", "--out-dir", "reports/bib_orthogonal_signal/esm_variant_features"],
        )
        run(
            "ESM-2 35M feature build",
            [python, "scripts/build_esm_variant_features.py", "--model", "esm2_t12_35M_UR50D", "--out-dir", "reports/bib_methodology_audit/esm_variant_features_35m"],
        )
    require(esm8, "Frozen ESM-2 8M feature table")
    require(esm35, "Frozen ESM-2 35M feature table")
    run("ESM-2 8M interaction audit", [python, "scripts/run_variant_drug_interaction_validation.py"])
    run(
        "ESM-2 35M capacity sensitivity",
        [python, "scripts/run_variant_drug_interaction_validation.py", "--esm-features", str(esm35.relative_to(ROOT)), "--esm-label", "ESM-2 35M", "--out-dir", "reports/bib_methodology_audit/variant_drug_interaction_35m"],
    )
    run("ESM capacity diagnostic", [python, "scripts/compare_esm_capacity_sensitivity.py"])
    run("post-lock furmonertinib audit", [python, "scripts/run_furmonertinib_temporal_stress_test.py"])
    run("isogenic search flow", [python, "scripts/build_isogenic_search_flow.py"])
    run("minimal isogenic benchmark", [python, "scripts/analyze_isogenic_egfr_tki_mvp.py"])
    if not args.release_replay:
        run("isogenic Zenodo archive", [python, "scripts/build_isogenic_zenodo_deposit.py"])

    if args.refresh_literature:
        run("literature terminology audit", [python, "scripts/audit_drug_response_benchmark_literature.py"])
    else:
        require(
            REPORT / "literature_method_audit/open_fulltext_method_term_audit.csv",
            "Cached literature terminology audit",
        )

    run("figures", [python, "scripts/make_bib_methodology_audit_figures.py"])
    if not args.release_replay:
        run("public release candidate", [python, "scripts/build_rank_audit_public_release.py"])
    if not args.skip_docs:
        run("Word documents", [python, "scripts/build_bib_methodology_audit_docs.py"])
    if not args.skip_package:
        run("submission package", [python, "scripts/build_bib_methodology_audit_package.py"])
    if args.run_tests:
        run("test suite", [python, "-m", "pytest", "-q"])

    manifest = {
        "workflow": "RANK-AUDIT",
        "release_replay": args.release_replay,
        "esm_features_refreshed": args.refresh_esm,
        "literature_audit_refreshed": args.refresh_literature,
        "documents_built": not args.skip_docs,
        "package_built": not args.skip_package,
        "tests_run": args.run_tests,
    }
    REPORT.mkdir(parents=True, exist_ok=True)
    (REPORT / "rank_audit_run_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print("[RANK-AUDIT] complete", flush=True)


if __name__ == "__main__":
    main()
