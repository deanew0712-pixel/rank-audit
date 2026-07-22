from __future__ import annotations

import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "audit_public_drug_sensitivity", ROOT / "scripts/audit_public_drug_sensitivity.py"
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_exon19_deletion_normalization() -> None:
    result = MODULE.classify_model_variants(["p.E746_A750delELREA"])
    assert result["primary_class"] == "classical_like"
    assert result["classifier_variants"] == "exon19del"


def test_major_uncommon_buckets() -> None:
    result = MODULE.classify_model_variants(["p.G719S", "p.S768I"])
    assert result["primary_class"] == "pacc"
    assert result["major_uncommon_or_pacc"] is True
    assert result["uncommon_buckets"] == "G719X;S768I"


def test_compound_model_is_one_genotype() -> None:
    result = MODULE.classify_model_variants(["p.L858R", "p.T790M"])
    assert result["compound_egfr"] is True
    assert result["protein_variants"] == "L858R;T790M"
    assert result["primary_class"] == "t790m_like"
