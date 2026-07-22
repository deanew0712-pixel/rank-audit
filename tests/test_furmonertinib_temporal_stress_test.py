from __future__ import annotations

import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "run_furmonertinib_temporal_stress_test",
    ROOT / "scripts/run_furmonertinib_temporal_stress_test.py",
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_temporal_bucket_mapping() -> None:
    assert MODULE.frozen_class("PACC", "G719S") == "pacc"
    assert MODULE.frozen_class("classical_resistance", "L858R/T790M") == "t790m_like"
    assert MODULE.frozen_class("ex20ins", "D770_N771insSVD") == "ex20ins"
