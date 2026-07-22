from __future__ import annotations

import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "audit_prism_external_validation", ROOT / "scripts/audit_prism_external_validation.py"
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_name_key_normalizes_cross_resource_names() -> None:
    assert MODULE.name_key("NCI-H1975") == MODULE.name_key("NCIH1975_LUNG")
    assert MODULE.name_key("KYSE-270") == MODULE.name_key("KYSE270_OESOPHAGUS")


def test_ambiguous_pc3_is_prespecified_exclusion() -> None:
    assert "PC3" in MODULE.EXCLUDED_NAME_KEYS
