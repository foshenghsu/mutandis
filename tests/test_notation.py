"""Notation parsing and, more importantly, refusing to guess.

Most of these tests are about the failure cases. A tool that silently accepts a
position from the wrong isoform produces a report that is wrong in every section
while looking exactly like a right one, so the refusals matter more than the
successes.
"""

from __future__ import annotations

import pytest

from mutandis.notation import NotationError, SequenceMismatch, parse

# Human carbonic anhydrase 2, first 100 residues of P00918 (sequence version 2).
# His94 is one of the three zinc-coordinating histidines.
CA2 = (
    "MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDIDTHTAKYDPSLKPLSVSYDQATSLRIL"
    "NNGHAFNVEFDDSQDKAVLKGGPLDGTYRLIQFHFHWGSLDGQGSEHTVDKKKYAAELHL"
)


@pytest.mark.parametrize(
    "text",
    ["H94A", "p.H94A", "h94a", "His94Ala", "p.His94Ala", "p.(His94Ala)",
     "HIS94ALA", " H94A ", "p.(H94A)"],
)
def test_equivalent_notations_agree(text: str) -> None:
    sub = parse(text, CA2)
    assert (sub.wt, sub.pos, sub.mt) == ("H", 94, "A")
    assert str(sub) == "H94A"
    assert sub.hgvs() == "p.His94Ala"


def test_wild_type_is_verified_against_the_sequence() -> None:
    with pytest.raises(SequenceMismatch) as exc:
        parse("D94A", CA2)
    assert "position 94 is H" in str(exc.value)


def test_off_by_one_numbering_is_diagnosed_not_just_rejected() -> None:
    """The initiator methionine being counted or not is the commonest mismatch.

    Reporting "there is a mismatch" leaves the user guessing. Reporting the offset
    tells them which construct their numbering came from.
    """
    # Derived from the sequence rather than hard-coded, so the test cannot drift:
    # find adjacent residues that differ, then claim the first one is at the
    # second one's position. That is exactly a -1 numbering offset.
    index = next(i for i in range(len(CA2) - 1) if CA2[i] != CA2[i + 1])
    claimed_position = index + 2
    with pytest.raises(SequenceMismatch) as exc:
        parse(f"{CA2[index]}{claimed_position}A", CA2)
    assert "offset of -1" in str(exc.value)


def test_position_past_the_end_names_the_length() -> None:
    with pytest.raises(SequenceMismatch) as exc:
        parse("A5000G", CA2)
    assert "5000" in str(exc.value) and str(len(CA2)) in str(exc.value)


def test_missing_wild_type_needs_a_sequence() -> None:
    with pytest.raises(NotationError) as exc:
        parse("94A")
    assert "does not name the wild-type residue" in str(exc.value)


def test_missing_wild_type_is_filled_in_but_flagged() -> None:
    sub = parse("94A", CA2)
    assert (sub.wt, sub.pos, sub.mt) == ("H", 94, "A")
    assert sub.wt_from_sequence is True, "must record that nothing verified the numbering"


@pytest.mark.parametrize(
    "text, expected",
    [
        ("p.Lys23del", "indels"),
        ("K23fs", "indels"),
        ("c.76A>G", "nucleotide-level"),
        ("g.12345A>T", "nucleotide-level"),
        ("p.100_120del", "indels"),
    ],
)
def test_out_of_scope_notations_say_why(text: str, expected: str) -> None:
    with pytest.raises(NotationError) as exc:
        parse(text, CA2)
    assert expected in str(exc.value)


@pytest.mark.parametrize("text", ["", "   ", "nonsense", "H94", "94", "HH94AA", "Xyz94Ala"])
def test_unreadable_input_is_refused(text: str) -> None:
    with pytest.raises(NotationError):
        parse(text, CA2)


def test_nonsense_and_synonymous_are_recognised() -> None:
    stop = parse("W5*", CA2)
    assert stop.is_nonsense and stop.hgvs() == "p.Trp5Ter"
    assert parse("p.Trp5Ter", CA2).mt == "*"

    same = parse("H94H", CA2)
    assert same.is_synonymous and not same.is_nonsense


def test_substitution_is_hashable_and_frozen() -> None:
    """Assessments are cached and compared, so the key must be stable."""
    a, b = parse("H94A", CA2), parse("p.His94Ala", CA2)
    assert a == b and len({a, b}) == 1
    with pytest.raises(Exception):
        a.pos = 95  # type: ignore[misc]
