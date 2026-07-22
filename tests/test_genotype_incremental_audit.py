import importlib.util
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "run_genotype_incremental_audit",
    ROOT / "scripts/run_genotype_incremental_audit.py",
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_unseen_class_interaction_is_zero_but_drug_identity_is_retained():
    train = pd.DataFrame(
        {
            "primary_class": ["classical_like", "classical_like"],
            "drug_normalized": ["a", "b"],
        }
    )
    test = pd.DataFrame({"primary_class": ["pacc"], "drug_normalized": ["a"]})
    columns = MODULE.design_columns(train, "drug_plus_genotype_interaction")
    matrix = MODULE.make_design(test, columns)
    assert matrix[0, columns.index("drug::a")] == 1.0
    assert matrix[0].sum() == 1.0
