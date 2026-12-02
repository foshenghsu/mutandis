"""The published constants, checked against their defining properties."""

from __future__ import annotations

import pytest

from mutandis.chemistry import (
    CHARGE,
    HYDROPATHY,
    MODIFIABLE,
    VOLUME,
    blosum62,
    describe_substitution,
)

STANDARD = "ARNDCQEGHILKMFPSTWYV"


def test_blosum62_is_complete_and_symmetric() -> None:
    for a in STANDARD:
        for b in STANDARD:
            assert blosum62(a, b) == blosum62(b, a), f"{a}{b} is asymmetric"


@pytest.mark.parametrize("aa, score", [("W", 11), ("C", 9), ("H", 8), ("A", 4)])
def test_blosum62_known_diagonal_values(aa: str, score: int) -> None:
    assert blosum62(aa, aa) == score


def test_blosum62_diagonal_is_never_beaten_off_diagonal() -> None:
    for a in STANDARD:
        self_score = blosum62(a, a)
        assert self_score is not None
        for b in STANDARD:
            if a != b:
                other = blosum62(a, b)
                assert other is not None and other < self_score


def test_blosum62_rejects_non_standard_residues() -> None:
    assert blosum62("A", "*") is None
    assert blosum62("X", "A") is None


def test_every_standard_residue_has_all_three_properties() -> None:
    for aa in STANDARD:
        assert aa in VOLUME and aa in HYDROPATHY and aa in CHARGE


def test_volumes_and_charges_are_right_way_round() -> None:
    assert VOLUME["G"] == min(VOLUME.values())
    assert VOLUME["W"] == max(VOLUME.values())
    assert CHARGE["D"] == CHARGE["E"] == -1
    assert CHARGE["K"] == CHARGE["R"] == 1
    # Histidine is deliberately 0 with a note, not +1: its pKa is near 6.
    assert CHARGE["H"] == 0


def test_stop_short_circuits_the_description() -> None:
    notes = describe_substitution("W", "*")
    assert len(notes) == 1 and "stop codon" in notes[0]


def test_charge_changes_are_described_in_the_right_direction() -> None:
    assert any("reverses the formal charge" in n for n in describe_substitution("D", "K"))
    assert any("introduces a positive charge" in n for n in describe_substitution("A", "K"))
    assert any("removes a formal charge" in n for n in describe_substitution("K", "A"))


def test_proline_and_glycine_get_their_backbone_notes() -> None:
    assert any("proline" in n for n in describe_substitution("A", "P"))
    assert any("glycine" in n for n in describe_substitution("A", "G"))
    assert any("removes a cysteine" in n for n in describe_substitution("C", "S"))


def test_a_conservative_swap_is_described_as_unremarkable() -> None:
    notes = describe_substitution("I", "L")
    assert notes == ["chemically conservative (BLOSUM62 +2)"]


def test_modifiable_residues_are_all_standard() -> None:
    assert set(MODIFIABLE) <= set(STANDARD)
