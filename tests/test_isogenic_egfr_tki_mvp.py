from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "analyze_isogenic_egfr_tki_mvp",
    ROOT / "scripts/analyze_isogenic_egfr_tki_mvp.py",
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_isogenic_edges_count_programmes_not_construct_rows() -> None:
    _, observations = MODULE.load_inputs()
    summary = MODULE.edge_summary(observations).set_index(["variant", "drug"])
    assert summary.loc[("L861Q", "afatinib"), "n_programmes"] == 4
    assert summary.loc[("S768I", "afatinib"), "n_programmes"] == 3
    assert summary.loc[("G719S", "afatinib"), "n_programmes"] == 1


def test_paired_direction_and_laboratory_cluster_qualification() -> None:
    _, observations = MODULE.load_inputs()
    _, paired = MODULE.paired_summary(observations)
    paired = paired.set_index("variant")
    assert paired.loc["L861Q", "n_paired_programmes"] == 4
    assert paired.loc["L861Q", "n_laboratory_clusters"] == 3
    assert paired.loc["S768I", "n_paired_programmes"] == 3
    assert paired.loc["S768I", "n_laboratory_clusters"] == 2
    assert paired.loc["L861Q", "direction_proportion"] == 1.0
    assert paired.loc["S768I", "direction_proportion"] == 1.0


def test_isogenic_drug_identity_control_uses_within_programme_l858r_anchor() -> None:
    programmes, observations = MODULE.load_inputs()
    paired_rows, _ = MODULE.paired_summary(observations)
    control = MODULE.drug_identity_control(paired_rows, programmes)
    oiki = control[control.programme_id.eq("OIKI_2025_CELLS")].set_index("variant")
    assert set(oiki.index) == {"L861Q", "S768I"}
    assert not bool(oiki.loc["L861Q", "l858r_afatinib_lower_ic50"])
    assert bool(oiki.loc["L861Q", "uncommon_afatinib_lower_ic50"])
    assert bool(oiki.loc["L861Q", "drug_order_differs_from_l858r"])
    assert (oiki.genotype_by_drug_log10_contrast > 0).all()


def test_l858r_anchor_coverage_is_three_of_four_and_one_of_two_in_validation() -> None:
    programmes, observations = MODULE.load_inputs()
    paired_rows, _ = MODULE.paired_summary(observations)
    coverage = MODULE.l858r_anchor_coverage(paired_rows, programmes)
    assert len(coverage) == 4
    assert int(coverage.paired_l858r_anchor_available.sum()) == 3
    validation = coverage[coverage.split.eq("validation")]
    assert int(validation.paired_l858r_anchor_available.sum()) == 1
    shi = coverage[coverage.programme_id.eq("SHI_2023_APSB")].iloc[0]
    assert not bool(shi.paired_l858r_anchor_available)


def test_prespecified_temporal_split_is_reported() -> None:
    programmes, observations = MODULE.load_inputs()
    paired_rows, _ = MODULE.paired_summary(observations)
    temporal = MODULE.temporal_replication_summary(paired_rows, programmes).set_index(
        ["variant", "split"]
    )
    assert temporal.loc[("L861Q", "development"), "n_paired_programmes"] == 2
    assert temporal.loc[("L861Q", "validation"), "n_paired_programmes"] == 2
    assert temporal.loc[("S768I", "development"), "n_paired_programmes"] == 1
    assert temporal.loc[("S768I", "validation"), "n_paired_programmes"] == 2


def test_isogenic_search_flow_accounts_for_all_records() -> None:
    flow = pd.read_csv(
        ROOT / "data/processed/isogenic_egfr_tki_mvp/search_flow.csv"
    ).set_index("stage")["n_records"]
    assert flow["PubMed records identified"] == 65
    assert flow["Title/abstract exclusions"] == 60
    assert flow["Database full texts assessed"] == 5
    assert flow["Primary peer-reviewed programmes included"] == 4
    assert flow["Full-text reports excluded from primary release"] == 2


def test_prospective_eprocess_specification_hash_is_frozen() -> None:
    path = ROOT / "docs/EVIDENCE_LOCK_EPROCESS_SPECIFICATION_2026-07-22.md"
    expected = "470a2472118a21224344cb43c61377b51761be97b1420e1067ab619584ba47ba"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected
