"""The one model output in the tool, tested without the network.

Two things are worth more than the parsing here. The first is that no score the
tool has no licence to report is ever retrieved: the request must ask for
AlphaMissense alone, which is asserted on the URL. The second is that a
prediction cannot be mistaken for a measurement: it reaches the function axis
only where that axis would otherwise be declined, and it reaches the headline
only after everything retrieved and computed has been spent.

The response shape was read off the live ProtVar record for P04637 position 175
on 2026-12-03: a list of ``{"type": ..., ...}`` objects, where the AlphaMissense
entry carries ``amPathogenicity`` and ``amClass``.
"""

from __future__ import annotations

from typing import Any

import pytest

from mutandis.evidence import Tier
from mutandis.net import FetchError, Fetcher
from mutandis.notation import parse
from mutandis.pathogenicity import (
    BENIGN_BELOW,
    PATHOGENIC_ABOVE,
    Pathogenicity,
    assess_pathogenicity,
    build,
    label_for,
)

SEQ = "MA" + "A" * 198  # 200 residues; position 175 is an alanine


class _Fake:
    """Stands in for a Fetcher, and records what was asked for."""

    def __init__(self, payload: Any) -> None:
        self.payload = payload
        self.urls: list[str] = []
        self.used: set[str] = set()

    def json(self, url: str, source: str | None = None) -> Any:
        self.urls.append(url)
        if source:
            self.used.add(source)
        return self.payload


def _am(score: float, served: str) -> list[dict[str, Any]]:
    return [
        {"type": "CONSERV", "score": 0.9},
        {"type": "AM", "amPathogenicity": score, "amClass": served},
    ]


# --- the thresholds ---------------------------------------------------------

def test_the_published_thresholds_are_the_ones_applied() -> None:
    assert label_for(0.0) == "likely benign"
    assert label_for(BENIGN_BELOW - 0.001) == "likely benign"
    assert label_for(BENIGN_BELOW) == "ambiguous"
    assert label_for(PATHOGENIC_ABOVE) == "ambiguous"
    assert label_for(PATHOGENIC_ABOVE + 0.001) == "likely pathogenic"
    assert label_for(1.0) == "likely pathogenic"


# --- reading the response ---------------------------------------------------

def test_the_score_and_the_class_are_read_from_the_alphamissense_entry() -> None:
    found = build(_am(0.9857, "PATHOGENIC"), parse("R175H"))
    assert found.score == 0.9857
    assert found.label == "likely pathogenic"
    assert found.found and found.ran
    assert not found.disagreement


def test_a_class_that_contradicts_the_thresholds_is_reported_not_trusted() -> None:
    # Either the thresholds pinned here have gone stale or the service
    # relabelled something. The reader is told rather than handed one of them.
    found = build(_am(0.1, "PATHOGENIC"), parse("R175H"))
    assert found.score == 0.1
    assert found.label == "likely benign"
    assert "0.100" in found.disagreement
    assert "likely pathogenic" in found.disagreement


def test_a_response_with_no_alphamissense_entry_is_a_stated_gap() -> None:
    found = build([{"type": "EVE", "score": 0.5}], parse("R175H"))
    assert not found.found
    assert "no AlphaMissense score for R175H" in found.skipped


def test_a_response_that_is_not_a_list_is_refused() -> None:
    found = build({"type": "AM"}, parse("R175H"))
    assert not found.found
    assert "other than a list" in found.skipped


def test_a_missing_or_unusable_score_is_refused() -> None:
    for payload in ([{"type": "AM", "amClass": "BENIGN"}],
                    [{"type": "AM", "amPathogenicity": "0.5"}],
                    [{"type": "AM", "amPathogenicity": True}]):
        found = build(payload, parse("R175H"))
        assert not found.found, payload
        assert "no usable score" in found.skipped


# --- what is asked of the service -------------------------------------------

def test_only_the_licensed_score_is_requested() -> None:
    # The endpoint also serves EVE, ESM1b and popEVE, whose terms this tool
    # cannot pass on. Asking for them and discarding them would still retrieve
    # them, so the request names AlphaMissense.
    fetcher = _Fake(_am(0.5, "AMBIGUOUS"))
    assess_pathogenicity("P04637", 9606, parse("R175H"), fetcher)  # type: ignore[arg-type]
    assert fetcher.urls == [
        "https://www.ebi.ac.uk/ProtVar/api/score/P04637/175?mt=H&type=AM"
    ]


def test_alphamissense_is_cited_only_when_its_number_is_used() -> None:
    used = _Fake(_am(0.5, "AMBIGUOUS"))
    assess_pathogenicity("P04637", 9606, parse("R175H"), used)  # type: ignore[arg-type]
    assert used.used == {"protvar", "alphamissense"}

    empty = _Fake([])
    assess_pathogenicity("P04637", 9606, parse("R175H"), empty)  # type: ignore[arg-type]
    assert empty.used == {"protvar"}


def test_nothing_is_requested_for_a_change_alphamissense_does_not_score() -> None:
    for notation, reason in (("A175A", "leaves the protein sequence unchanged"),
                             ("A175*", "introduces a stop codon")):
        fetcher = _Fake(_am(0.9, "PATHOGENIC"))
        found = assess_pathogenicity(
            "P04637", 9606, parse(notation), fetcher  # type: ignore[arg-type]
        )
        assert fetcher.urls == [], notation
        assert reason in found.skipped


def test_nothing_is_requested_for_a_protein_outside_the_human_proteome() -> None:
    fetcher = _Fake(_am(0.9, "PATHOGENIC"))
    found = assess_pathogenicity(
        "P00698", 9031, parse("N55D"), fetcher  # type: ignore[arg-type]
    )
    assert fetcher.urls == []
    assert "cover the human proteome" in found.skipped
    assert "9031" in found.skipped


def test_an_unreachable_service_is_left_for_the_caller_to_state() -> None:
    # assess() is the layer that turns this into pathogenicity_note, by the rule
    # every other source follows: a retrieval failure degrades one section.
    class _Failing:
        used: set[str] = set()

        def json(self, url: str, source: str | None = None) -> Any:
            raise FetchError("ProtVar is unreachable")

    fetcher: Fetcher = _Failing()  # type: ignore[assignment]
    with pytest.raises(FetchError, match="unreachable"):
        assess_pathogenicity("P04637", 9606, parse("R175H"), fetcher)


# --- what the rest of the tool does with it ---------------------------------

def _protein(accession: str = "P00001") -> Any:
    from mutandis.uniprot import Protein

    return Protein(
        accession=accession,
        entry_name="TEST_HUMAN",
        protein_name="Test protein",
        gene="TEST",
        organism="Homo sapiens",
        taxon_id=9606,
        sequence=SEQ,
        sequence_version=1,
        sequence_crc64="0000000000000000",
        reviewed=True,
    )


def _assessment(
    found: Pathogenicity | None, accession: str = "P00001", **extra: Any
) -> Any:
    from mutandis.assess import Assessment

    protein = _protein(accession)
    return Assessment(
        protein=protein,
        substitution=parse("A175T"),
        canonical_key=protein.canonical_key,
        pathogenicity=found,
        **extra,
    )


def _disordered() -> Any:
    """A disorder record over this file's own sequence, covering position 175."""
    from mutandis.disorder import build as build_disorder

    raw = {
        "acc": "P00001",
        "sequence": SEQ,
        "curated-disorder-priority": {"regions": [[150, 200]]},
        "curated-lip-disprot": {"regions": [[170, 180]]},
    }
    return build_disorder(raw, SEQ, parse("A175T"))


def _found(score: float = 0.9857) -> Pathogenicity:
    return build(_am(score, "PATHOGENIC"), parse("A175T"))


def test_the_function_axis_answers_with_it_when_it_would_otherwise_decline() -> None:
    from mutandis.assess import _function_axis

    axis = _function_axis(_assessment(_found()))
    text = " ".join(axis.reasons + axis.caveats)
    assert axis.tier is Tier.PREDICTED
    assert "0.986" in text
    assert "likely pathogenic" in text
    assert "not approved for clinical use" in text


def test_the_function_axis_leaves_it_out_where_something_was_measured() -> None:
    from mutandis.assess import _function_axis
    from mutandis.uniprot import Feature

    site = Feature(
        type="Active site",
        start=175,
        end=175,
        description="Proton acceptor",
        eco=("ECO:0000269",),
        pubmed=("12345678",),
    )
    axis = _function_axis(_assessment(_found(), features_at=[site]))
    text = " ".join(axis.reasons + axis.caveats)
    assert axis.tier is Tier.EXPERIMENTAL
    assert "AlphaMissense" not in text


def test_the_headline_reaches_for_it_only_when_nothing_else_was_found() -> None:
    from mutandis.assess import _bottom_line

    line = _bottom_line(_assessment(_found()))
    assert "AlphaMissense scores this 0.986" in line
    assert "not approved for clinical use" in line

    nothing = _bottom_line(_assessment(None))
    assert "AlphaMissense" not in nothing
    assert "start of a literature search" in nothing


def test_the_section_states_the_thresholds_and_the_disclaimer() -> None:
    from mutandis.report import render

    text = render(_assessment(_found()))
    assert "## Calibrated prediction" in text
    assert f"Likely benign below {BENIGN_BELOW}" in text
    assert "not approved for clinical use" in text
    assert "ProtVar" in text


def test_the_section_says_why_there_is_no_score_when_there_is_none() -> None:
    from mutandis.report import render

    skipped = Pathogenicity(skipped="this entry is from taxon 9031")
    text = render(_assessment(skipped))
    assert "Not available: this entry is from taxon 9031." in text
    # And the limit listed at the end is the old one, not the new one.
    assert "**Pathogenicity.** No clinical interpretation is offered" in text


def test_the_score_is_marked_weak_where_the_position_is_disordered() -> None:
    from mutandis.report import render

    plain = render(_assessment(_found()))
    assert "Read this score weakly here" not in plain

    text = render(_assessment(_found(), disorder=_disordered()))
    assert "Read this score weakly here" in text
    assert "calibrated against ClinVar" in text


def test_a_benign_class_in_disorder_names_the_documented_failure() -> None:
    from mutandis.report import render

    text = render(_assessment(_found(0.047), disorder=_disordered()))
    assert "weak evidence of tolerance" in text
    assert "alpha-synuclein A53T" in text


def test_the_cautionary_example_is_not_offered_to_the_protein_it_is_about() -> None:
    from mutandis.pathogenicity import FALSE_NEGATIVE_ACCESSION
    from mutandis.report import render

    text = render(
        _assessment(
            _found(0.047),
            accession=FALSE_NEGATIVE_ACCESSION,
            disorder=_disordered(),
        )
    )
    assert "Read this score weakly here" in text
    assert "alpha-synuclein A53T" not in text
