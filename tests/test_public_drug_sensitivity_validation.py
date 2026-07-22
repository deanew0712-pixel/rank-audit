from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "run_public_drug_sensitivity_validation",
    ROOT / "scripts/run_public_drug_sensitivity_validation.py",
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_pairwise_concordance_perfect_and_tied() -> None:
    observed = np.array([4.0, 3.0, 2.0, 1.0])
    assert MODULE.pairwise_concordance(observed, observed) == 1.0
    assert MODULE.pairwise_concordance(observed, np.zeros(4)) == 0.5


def test_oncokb_exon19_alias() -> None:
    assert MODULE.oncokb_query_variants("E746_A750DELELREA") == ["EXON 19 DELETION"]


def test_oncokb_compound_preserves_variants() -> None:
    assert MODULE.oncokb_query_variants("L858R;T790M") == ["L858R", "T790M"]
