import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "audit_drug_response_benchmark_literature",
    ROOT / "scripts/audit_drug_response_benchmark_literature.py",
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_term_family_detection_is_specific_and_case_insensitive():
    result = MODULE.detect_term_families(
        "We used a DRUG-ONLY BASELINE and performed cross-dataset evaluation."
    )
    assert result["drug_identity_baseline_term_detected"] is True
    assert result["cross_dataset_validation_term_detected"] is True
    assert result["whole_model_holdout_term_detected"] is False
