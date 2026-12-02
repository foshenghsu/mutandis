"""Primer design, and refusing to design against the wrong template.

The refusals carry the weight here. A primer designed against a template that is
not actually in the tube looks perfectly well-formed and simply fails at the bench,
costing an order and a week, so every test that checks a rejection is worth more
than one that checks a sequence.
"""

from __future__ import annotations

import pytest

from mutandis.primers import (
    TemplateError,
    choose_codon,
    design,
    locate_codon,
    read_fasta,
    reverse_complement,
    translate,
)

PROTEIN = "MKHADCSTYNQWGRVLIPFE"
# Back-translation of PROTEIN, with vector-like flanks so the coding region does
# not begin at base 1 and the frame has to be found.
CODING = (
    "ATGAAACACGCTGACTGCTCTACCTACAACCAGTGGGGTCGTGTTCTGATCCCGTTCGAA"
)
TEMPLATE = "GGATCCGAATTC" + CODING + "TAACTCGAGAAG"
FLANK = 12


def test_translate_and_reverse_complement_round_trip() -> None:
    assert translate(CODING) == PROTEIN
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement(reverse_complement(TEMPLATE)) == TEMPLATE


def test_read_fasta_accepts_header_and_bare_sequence() -> None:
    assert read_fasta(">x desc\nATGC\nGGTT\n") == "ATGCGGTT"
    assert read_fasta("ATGC\nGGTT") == "ATGCGGTT"
    assert read_fasta(">x\nAUGC\n") == "ATGC", "RNA input is normalised to DNA"


def test_read_fasta_stops_at_the_second_record() -> None:
    assert read_fasta(">a\nATGC\n>b\nTTTT\n") == "ATGC"


def test_read_fasta_rejects_a_protein_sequence() -> None:
    with pytest.raises(TemplateError) as exc:
        read_fasta(">p\nMKHADCSTYN\n")
    assert "not DNA" in str(exc.value)


def test_read_fasta_rejects_an_empty_file() -> None:
    with pytest.raises(TemplateError):
        read_fasta("   \n\n")


def test_locate_codon_finds_the_frame_through_the_flanks() -> None:
    """Position 3 is H, encoded by CAC at codon 3 of the coding region."""
    start, strand = locate_codon(TEMPLATE, PROTEIN, 3)
    assert strand == "+"
    assert start == FLANK + 2 * 3
    assert TEMPLATE[start : start + 3] == "CAC"


def test_locate_codon_handles_the_reverse_strand() -> None:
    """A construct cloned in the other orientation must still resolve.

    The returned index refers to the template as supplied, not to the reverse
    complement, so the caller never has to track which way round it was.
    """
    flipped = reverse_complement(TEMPLATE)
    start, strand = locate_codon(flipped, PROTEIN, 3)
    assert strand == "-"
    assert reverse_complement(flipped[start : start + 3]) == "CAC"


def test_locate_codon_rejects_a_template_for_another_protein() -> None:
    with pytest.raises(TemplateError) as exc:
        locate_codon(TEMPLATE, "WWWWWWWWWWWWWWWWWWWW", 3)
    assert "no reading frame" in str(exc.value)


def test_locate_codon_rejects_an_ambiguous_template() -> None:
    """A tandem repeat of the coding region gives two equally good answers."""
    with pytest.raises(TemplateError) as exc:
        locate_codon(CODING + CODING, PROTEIN, 3)
    assert "more than once" in str(exc.value)


def test_design_centres_the_mismatch_and_pairs_correctly() -> None:
    start, strand = locate_codon(TEMPLATE, PROTEIN, 3)
    primer = design(TEMPLATE, start, "GCT", strand)

    assert primer.reverse == reverse_complement(primer.forward)
    assert primer.old_codon == "CAC" and primer.new_codon == "GCT"
    assert 25 <= primer.length <= 45

    flank = (primer.length - 3) // 2
    assert primer.forward[flank : flank + 3] == "GCT", "the change must sit centred"


def test_design_reports_its_own_numbers_consistently() -> None:
    start, strand = locate_codon(TEMPLATE, PROTEIN, 3)
    primer = design(TEMPLATE, start, "GCT", strand)

    gc = primer.forward.count("G") + primer.forward.count("C")
    assert primer.gc_fraction == pytest.approx(gc / primer.length)

    # The Stratagene formula, recomputed independently of the property.
    expected = (
        81.5
        + 0.41 * primer.gc_fraction * 100
        - 675 / primer.length
        - primer.mismatch_fraction * 100
    )
    assert primer.tm == pytest.approx(expected)


def test_design_refuses_when_there_is_no_room_to_flank() -> None:
    with pytest.raises(TemplateError) as exc:
        design(CODING[:9], 0, "GCT")
    assert "flank" in str(exc.value) or "end of the template" in str(exc.value)


def test_low_gc_template_is_flagged_rather_than_silently_shipped() -> None:
    poor = "AT" * 60
    primer = design(poor, 30, "AAA")
    assert any("GC content" in w for w in primer.warnings)
    assert any("melting temperature" in w for w in primer.warnings)


def test_homopolymer_run_is_flagged() -> None:
    primer = design("GC" * 10 + "AAAAAAA" + "GC" * 15, 25, "TTT")
    assert any("identical bases" in w for w in primer.warnings)


def test_choose_codon_returns_a_codon_for_that_residue() -> None:
    from mutandis.codon import CODONS

    for residue in "ARNDCQEGHILKMFPSTWYV":
        assert choose_codon(residue, TEMPLATE) in CODONS[residue]


def test_choose_codon_refuses_an_unknown_residue() -> None:
    with pytest.raises(TemplateError):
        choose_codon("Z", TEMPLATE)
