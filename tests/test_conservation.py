"""Conservation bookkeeping, tested without the network.

The alignment itself is Biopython's and is not re-tested here. What is tested is
everything built on top of it: the tallies, the entropy, the label thresholds, and
the judgement about when there is too little data to report.
"""

from __future__ import annotations

from collections import Counter

import pytest

from mutandis.conservation import Conservation, _organism_of, _parse_fasta


def _c(counts: dict[str, int], wild_type: str = "H", mutant: str = "A") -> Conservation:
    total = sum(counts.values())
    return Conservation(
        position=94,
        wild_type=wild_type,
        mutant=mutant,
        cluster="UniRef50_TEST",
        cluster_size=total,
        aligned=total,
        identical=counts.get(wild_type, 0),
        counts=Counter(counts),
    )


def test_an_invariant_position_has_zero_entropy_and_no_negative_zero() -> None:
    c = _c({"H": 92})
    assert c.fraction_identical == 1.0
    assert c.label == "invariant"
    assert c.entropy == 0.0
    # -0.0 would render as "-0.00 bits", which reads as a bug to a user.
    assert str(c.entropy)[0] != "-"


def test_an_even_split_has_one_bit_of_entropy() -> None:
    c = _c({"H": 50, "Y": 50})
    assert c.entropy == pytest.approx(1.0)
    assert c.label == "variable"


@pytest.mark.parametrize(
    "counts, expected",
    [
        ({"H": 100}, "invariant"),
        ({"H": 95, "Y": 5}, "highly conserved"),
        ({"H": 90, "Y": 10}, "highly conserved"),
        ({"H": 75, "Y": 25}, "conserved"),
        ({"H": 70, "Y": 30}, "conserved"),
        ({"H": 69, "Y": 31}, "variable"),
    ],
)
def test_labels_sit_on_the_stated_thresholds(counts: dict[str, int], expected: str) -> None:
    assert _c(counts).label == expected


def test_the_mutant_residue_is_counted_when_the_family_already_carries_it() -> None:
    """The most useful number in the module: the family already tolerates it."""
    c = _c({"H": 60, "A": 30, "Y": 10})
    assert c.mutant_seen == 30
    assert _c({"H": 90, "Y": 10}).mutant_seen == 0


def test_alternatives_exclude_the_wild_type_and_respect_the_cap() -> None:
    c = _c({"H": 50, "Y": 20, "N": 10, "Q": 5, "F": 3, "W": 2})
    assert c.alternatives(3) == [("Y", 20), ("N", 10), ("Q", 5)]
    assert all(residue != "H" for residue, _ in c.alternatives(10))


def test_too_few_homologues_is_not_reportable() -> None:
    assert not _c({"H": 29}).is_usable
    assert _c({"H": 30}).is_usable


def test_an_empty_tally_does_not_divide_by_zero() -> None:
    c = _c({})
    assert c.fraction_identical == 0.0
    assert c.entropy == 0.0


def test_fasta_parsing_handles_multiple_records_and_wrapped_lines() -> None:
    text = ">sp|P1|A_HUMAN desc\nMKH\nADC\n>tr|P2|B_ECOLI d\nMKY\n"
    assert _parse_fasta(text) == [
        ("sp|P1|A_HUMAN", "MKHADC"),
        ("tr|P2|B_ECOLI", "MKY"),
    ]


def test_organism_is_read_from_the_entry_name() -> None:
    assert _organism_of("sp|P00918|CAH2_HUMAN") == "HUMAN"
    assert _organism_of("tr|A0A1|CH60_ECOLI") == "ECOLI"
    assert _organism_of("something-with-no-underscore") == ""
