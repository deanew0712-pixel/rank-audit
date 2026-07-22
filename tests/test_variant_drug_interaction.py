from __future__ import annotations

import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "run_variant_drug_interaction_validation",
    ROOT / "scripts/run_variant_drug_interaction_validation.py",
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_repeated_prism_smiles_is_reduced_to_one_structure() -> None:
    assert MODULE.first_structure("CCO, CCO, CCO") == "CCO"


def test_descriptor_schema_is_fixed() -> None:
    row = MODULE.descriptor_row("test", "CCO")
    assert set(MODULE.DRUG_FEATURES).issubset(row)
    assert row["canonical_smiles"] == "CCO"
