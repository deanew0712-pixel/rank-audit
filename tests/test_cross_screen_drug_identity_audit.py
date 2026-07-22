import importlib.util
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "run_cross_screen_drug_identity_audit",
    ROOT / "scripts/run_cross_screen_drug_identity_audit.py",
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_transport_excludes_same_model_from_source_mean():
    source = pd.DataFrame(
        {
            "screen": ["A", "A", "A"],
            "model_id": ["M1", "M2", "M3"],
            "drug_normalized": ["d1", "d1", "d1"],
            "utility": [100.0, 2.0, 4.0],
        }
    )
    target = pd.DataFrame(
        {
            "screen": ["B"],
            "model_id": ["M1"],
            "cell_line": ["cell"],
            "drug_normalized": ["d1"],
            "primary_class": ["pacc"],
            "protein_variants": ["G719S"],
            "utility": [0.0],
            "epdri_class_prior_score": [0.0],
            "within_screen_drug_identity_score": [0.0],
        }
    )
    result = MODULE.transport_scores(source, target)
    assert result.loc[0, "cross_screen_drug_identity_score"] == 3.0
    assert result.loc[0, "source_models_for_score"] == 2


def test_safe_spearman_returns_zero_for_tied_prediction():
    assert MODULE.safe_spearman(pd.Series([1, 2, 3]), pd.Series([1, 1, 1])) == 0.0


def test_panel_sensitivity_reports_full_and_leave_one_drug_panels():
    rows = []
    for model, utilities in {"M1": [1, 2, 3], "M2": [3, 2, 1]}.items():
        for drug, utility, score in zip(["a", "b", "c"], utilities, [1, 2, 3]):
            rows.append(
                {
                    "model_id": model,
                    "drug_normalized": drug,
                    "utility": utility,
                    "within_screen_drug_identity_score": score,
                }
            )
    result = MODULE.prism_panel_sensitivity(pd.DataFrame(rows))
    assert result.iloc[0]["omitted_drug"] == "none"
    assert len(result) == 4
    assert set(result["n_drugs"]) == {2, 3}
