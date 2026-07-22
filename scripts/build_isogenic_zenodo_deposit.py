#!/usr/bin/env python3
"""Build the rights-conscious Zenodo archive for the isogenic benchmark."""

from __future__ import annotations

import hashlib
import shutil
import zipfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "deposition/isogenic_egfr_tki_mvp"
STAGE = ROOT / "reports/bib_methodology_audit/isogenic_zenodo_v1.1.0"
ARCHIVE = ROOT / "reports/bib_methodology_audit/EGFR_ISOGENIC_TKI_MINIMAL_BENCHMARK_v1.1.0_zenodo.zip"


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def clean_stage() -> None:
    for _ in range(3):
        if not STAGE.exists():
            return
        shutil.rmtree(STAGE, ignore_errors=True)
    if STAGE.exists():
        raise OSError(f"Could not remove old staging directory: {STAGE}")


def copy(source: Path, target: str) -> None:
    destination = STAGE / target
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


def main() -> None:
    clean_stage()
    STAGE.mkdir(parents=True)
    for name in ["README.md", "LICENSE.md", "CITATION.cff", "zenodo.json"]:
        copy(META / name, name)
    for name in [
        "programmes.csv",
        "observations.csv",
        "search_log.csv",
        "search_screening_records.csv",
        "search_flow.csv",
        "pubmed_search_2026-07-22_q1.json",
    ]:
        copy(ROOT / "data/processed/isogenic_egfr_tki_mvp" / name, f"data/{name}")
    for name in [
        "isogenic_edge_summary.csv",
        "isogenic_paired_programme_estimates.csv",
        "isogenic_paired_summary.csv",
        "isogenic_temporal_replication.csv",
        "isogenic_drug_identity_control.csv",
        "isogenic_l858r_anchor_coverage.csv",
        "ISOGENIC_MVP_RESULTS.md",
        "isogenic_programme_estimates.png",
    ]:
        copy(ROOT / "reports/bib_methodology_audit/isogenic_mvp" / name, f"derived/{name}")
    for name in [
        "ISOGENIC_EGFR_TKI_MVP_PROTOCOL_2026-07-22.md",
        "ISOGENIC_EGFR_TKI_MVP_AMENDMENT_2026-07-22.md",
        "ISOGENIC_EGFR_TKI_MVP_AMENDMENT_SHA256_2026-07-22.txt",
        "ISOGENIC_EGFR_TKI_DATA_DICTIONARY.md",
        "ISOGENIC_EGFR_TKI_PROTOCOL_SHA256_2026-07-22.txt",
    ]:
        copy(ROOT / "docs" / name, f"protocol/{name}")
    copy(ROOT / "configs/isogenic_benchmark_mvp.yaml", "config/isogenic_benchmark_mvp.yaml")
    for name in ["build_isogenic_search_flow.py", "analyze_isogenic_egfr_tki_mvp.py"]:
        copy(ROOT / "scripts" / name, f"code/{name}")

    files = sorted(path for path in STAGE.rglob("*") if path.is_file() and not path.name.startswith("."))
    (STAGE / "SHA256SUMS.txt").write_text(
        "\n".join(f"{digest(path)}  {path.relative_to(STAGE)}" for path in files) + "\n",
        encoding="utf-8",
    )
    with zipfile.ZipFile(ARCHIVE, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as output:
        for path in sorted(STAGE.rglob("*")):
            if path.is_file() and not path.name.startswith("."):
                output.write(path, path.relative_to(STAGE))
    print(ARCHIVE)
    print(digest(ARCHIVE))


if __name__ == "__main__":
    main()
