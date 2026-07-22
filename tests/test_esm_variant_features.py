from __future__ import annotations

import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "build_esm_variant_features", ROOT / "scripts/build_esm_variant_features.py"
)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_substitution_reference_check() -> None:
    _, sequence = MODULE.read_fasta(ROOT / "data/public_sequences/EGFR_P00533_UniProt.fasta")
    assert MODULE.parse_substitution("G719S", sequence) == (719, "G", "S")


def test_complex_variant_is_not_silently_approximated() -> None:
    _, sequence = MODULE.read_fasta(ROOT / "data/public_sequences/EGFR_P00533_UniProt.fasta")
    mutant, status = MODULE.genotype_sequence(["E746_A750DELELREA"], sequence)
    assert mutant is None
    assert status.startswith("unsupported_non_substitution")


def test_compound_substitutions_are_order_invariant() -> None:
    _, sequence = MODULE.read_fasta(ROOT / "data/public_sequences/EGFR_P00533_UniProt.fasta")
    first, _ = MODULE.genotype_sequence(["L858R", "T790M"], sequence)
    second, _ = MODULE.genotype_sequence(["T790M", "L858R"], sequence)
    assert first == second
