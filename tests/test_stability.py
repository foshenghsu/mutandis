"""The retrieved ddG, tested without the network.

The number itself is ProtVar's and needs no testing here. What needs testing is
everything the tool wraps around it: that FoldX's published standard deviation,
and not a threshold of our own, decides whether anything is said; that no call is
made from a ddG over geometry the model does not pin down, or over a position
with no fold at all; and that a prediction computed on a different structure than
the one this report describes is flagged rather than smoothed over.

The response shape was read off the live ProtVar record for P04637 position 175
on 2026-12-03: a list of one object carrying ``foldxDdg``, ``plddt``,
``wildType``, ``mutatedType`` and ``numFragments``.
"""

from __future__ import annotations

from typing import Any

import pytest

from mutandis.evidence import Tier
from mutandis.net import FetchError, Fetcher
from mutandis.notation import parse
from mutandis.stability import (
    FOLDX_SD,
    MODEL_TOLERANCE,
    Stability,
    assess_stability,
    build,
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


def _record(ddg: float, plddt: float = 96.4, wt: str = "A") -> list[dict[str, Any]]:
    return [
        {
            "proteinAcc": "P00001",
            "position": 175,
            "afId": "F1",
            "afPos": 175,
            "wildType": wt,
            "mutatedType": "T",
            "foldxDdg": ddg,
            "plddt": plddt,
            "numFragments": 1,
            "variantKey": "P00001:175:T",
        }
    ]


# --- the published error is the only threshold -------------------------------

def test_a_number_inside_foldx_own_error_is_not_called_anything() -> None:
    for ddg in (0.0, 0.4, -0.4, FOLDX_SD, -FOLDX_SD):
        found = build(_record(ddg), parse("A175T"))
        assert found.inside_error, ddg
        assert found.direction == ""


def test_a_number_outside_it_is_called_and_its_magnitude_is_in_those_units() -> None:
    up = build(_record(FOLDX_SD * 4), parse("A175T"))
    assert not up.inside_error
    assert up.direction == "destabilising"
    assert up.multiples == pytest.approx(4.0)

    down = build(_record(-FOLDX_SD * 2), parse("A175T"))
    assert down.direction == "stabilising"
    assert down.multiples == pytest.approx(2.0)


# --- reading the response ---------------------------------------------------

def test_the_ddg_the_plddt_and_the_fragment_count_are_read() -> None:
    found = build(_record(11.3998, plddt=96.38), parse("A175T"))
    assert found.ddg == pytest.approx(11.3998)
    assert found.plddt == pytest.approx(96.38)
    assert found.fragments == 1
    assert found.found and found.ran


def test_an_empty_response_explains_the_trim_rather_than_reporting_a_failure() -> None:
    found = build([], parse("A175T"))
    assert not found.found
    assert "no FoldX prediction for A175T" in found.skipped
    assert "pLDDT fell below 50" in found.skipped


def test_a_response_that_is_not_a_list_is_refused() -> None:
    found = build({"foldxDdg": 1.0}, parse("A175T"))
    assert not found.found
    assert "other than a list" in found.skipped


def test_a_missing_or_unusable_ddg_is_refused() -> None:
    for payload in ([{"plddt": 90.0}], [{"foldxDdg": "1.0"}], [{"foldxDdg": True}]):
        found = build(payload, parse("A175T"))
        assert not found.found, payload
        assert "no usable ddG" in found.skipped


def test_a_prediction_for_a_different_wild_type_residue_is_refused() -> None:
    # The number would be real and about another substitution, which is worse
    # than no number at all.
    found = build(_record(11.4, wt="R"), parse("A175T"))
    assert not found.found
    assert "is for R, not A" in found.skipped


# --- the cross-check against the model this run fetched ---------------------

def test_a_ddg_computed_on_a_different_model_is_flagged() -> None:
    drifted = build(
        _record(5.0, plddt=96.0), parse("A175T"),
        model_plddt=96.0 - MODEL_TOLERANCE - 1,
    )
    assert drifted.found
    assert "The structures differ" in drifted.model_drift

    agreeing = build(_record(5.0, plddt=96.0), parse("A175T"), model_plddt=95.0)
    assert not agreeing.model_drift


# --- what is asked of the service -------------------------------------------

def test_the_request_names_the_position_and_the_mutant_residue() -> None:
    fetcher = _Fake(_record(5.0))
    assess_stability("P00001", 9606, parse("A175T"), fetcher)  # type: ignore[arg-type]
    assert fetcher.urls == [
        "https://www.ebi.ac.uk/ProtVar/api/prediction/foldx/P00001/175?variantAA=T"
    ]


def test_foldx_is_cited_only_when_its_number_is_used() -> None:
    used = _Fake(_record(5.0))
    assess_stability("P00001", 9606, parse("A175T"), used)  # type: ignore[arg-type]
    assert used.used == {"protvar", "foldx"}

    empty = _Fake([])
    assess_stability("P00001", 9606, parse("A175T"), empty)  # type: ignore[arg-type]
    assert empty.used == {"protvar"}


def test_nothing_is_requested_where_a_ddg_would_be_meaningless() -> None:
    for notation, reason in (
        ("A175A", "the residue does not change"),
        ("A175*", "removes the rest of the chain"),
    ):
        fetcher = _Fake(_record(5.0))
        found = assess_stability(
            "P00001", 9606, parse(notation), fetcher  # type: ignore[arg-type]
        )
        assert fetcher.urls == [], notation
        assert reason in found.skipped


def test_nothing_is_requested_outside_the_human_proteome() -> None:
    fetcher = _Fake(_record(5.0))
    found = assess_stability(
        "P00698", 9031, parse("A175T"), fetcher  # type: ignore[arg-type]
    )
    assert fetcher.urls == []
    assert "9031" in found.skipped


def test_an_unreachable_service_is_left_for_the_caller_to_state() -> None:
    class _Failing:
        used: set[str] = set()

        def json(self, url: str, source: str | None = None) -> Any:
            raise FetchError("ProtVar is unreachable")

    fetcher: Fetcher = _Failing()  # type: ignore[assignment]
    with pytest.raises(FetchError, match="unreachable"):
        assess_stability("P00001", 9606, parse("A175T"), fetcher)


# --- what the structural call does with it ----------------------------------

def _protein() -> Any:
    from mutandis.uniprot import Protein

    return Protein(
        accession="P00001",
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


def _assessment(found: Stability | None, plddt: float = 96.0, **extra: Any) -> Any:
    from mutandis.assess import Assessment, StructuralContext
    from mutandis.structure import Model

    protein = _protein()
    return Assessment(
        protein=protein,
        substitution=parse("A175T"),
        canonical_key=protein.canonical_key,
        stability=found,
        structure=StructuralContext(
            model=Model(
                source="AlphaFold DB", url="http://x", residues={}, mean_plddt=90.0
            ),
            plddt=plddt,
            burial=None,
            neighbours=None,
            nearest_site=None,
            secondary_structure=None,
        ),
        **extra,
    )


def _disordered() -> Any:
    from mutandis.disorder import build as build_disorder

    raw = {
        "acc": "P00001",
        "sequence": SEQ,
        "curated-disorder-priority": {"regions": [[150, 200]]},
    }
    return build_disorder(raw, SEQ, parse("A175T"))


def test_a_destabilising_ddg_makes_the_structural_call_disrupting() -> None:
    from mutandis.assess import _structure_axis

    axis = _structure_axis(_assessment(build(_record(11.4), parse("A175T"))))
    text = " ".join(axis.reasons)
    assert "Structural call: disrupting." in text
    assert "+11.4 kcal/mol" in text
    assert "14 times FoldX's own standard deviation" in text
    assert axis.tier is Tier.PREDICTED


def test_a_ddg_inside_the_error_does_not_make_the_call_disrupting() -> None:
    from mutandis.assess import _structure_axis

    axis = _structure_axis(_assessment(build(_record(-0.41), parse("A175T"))))
    text = " ".join(axis.reasons)
    assert "Structural call: probably neutral for the fold." in text
    assert "not distinguishable from no change" in text


def test_a_stabilising_ddg_is_not_read_as_permission() -> None:
    from mutandis.assess import _structure_axis

    axis = _structure_axis(_assessment(build(_record(-3.0), parse("A175T"))))
    text = " ".join(axis.reasons + axis.caveats)
    assert "predicted to be more stable rather than less" in text
    assert "rigidity costs function" in text


def test_no_call_is_made_from_a_ddg_over_a_disordered_position() -> None:
    from mutandis.assess import _structure_axis

    axis = _structure_axis(
        _assessment(build(_record(11.4), parse("A175T")), disorder=_disordered())
    )
    said = " ".join(axis.reasons)
    assert "Structural call: disrupting." not in said
    assert "no single fold whose free energy this could be" in " ".join(axis.caveats)


def test_no_call_is_made_from_a_ddg_over_geometry_the_model_does_not_pin_down() -> None:
    from mutandis.assess import _structure_axis

    axis = _structure_axis(
        _assessment(build(_record(11.4, plddt=42.0), parse("A175T")), plddt=42.0)
    )
    said = " ".join(axis.reasons)
    assert "Structural call: disrupting." not in said
    assert "a function of geometry" in " ".join(axis.caveats)


def test_the_axis_no_longer_claims_no_stability_prediction_was_available() -> None:
    from mutandis.assess import _structure_axis

    with_ddg = " ".join(
        _structure_axis(_assessment(build(_record(11.4), parse("A175T")))).caveats
    )
    assert "runs no force field of its own" in with_ddg

    without = " ".join(_structure_axis(_assessment(None)).caveats)
    assert "none was available here" in without


# --- what the report shows --------------------------------------------------

def test_the_ddg_is_printed_beside_the_plddt_that_qualifies_it() -> None:
    from mutandis.report import render

    text = render(_assessment(build(_record(11.4), parse("A175T"))))
    assert "FoldX ddG for this substitution: **+11.4 kcal/mol**" in text
    assert f"standard deviation against measured stability is {FOLDX_SD}" in text
    assert "1030 mutants" in text


def test_the_report_says_why_there_is_no_ddg_when_there_is_none() -> None:
    from mutandis.report import render

    text = render(_assessment(build([], parse("A175T"))))
    assert "No FoldX ddG: ProtVar holds no FoldX prediction" in text
    # And the limitation listed at the end is the old one.
    assert "**Stability in kcal/mol.** No ddG is reported" in text


def test_the_limitation_changes_once_a_ddg_is_reported() -> None:
    from mutandis.report import render

    text = render(_assessment(build(_record(11.4), parse("A175T"))))
    assert "**A ddG this tool computed.**" in text
    assert "ThermoMPNN and a measured melting temperature" in text


def test_a_model_disagreement_is_shown_in_the_report() -> None:
    from mutandis.report import render

    text = render(
        _assessment(
            build(_record(5.0, plddt=96.0), parse("A175T"), model_plddt=70.0),
            plddt=70.0,
        )
    )
    assert "**The models differ.**" in text


def test_a_rule_and_the_force_field_that_disagree_are_both_shown() -> None:
    # The volume rule calls a buried deletion disrupting; FoldX may not separate
    # it from no change. Dropping either one hides the most useful thing here.
    from mutandis.assess import _structure_axis

    a = _assessment(build(_record(0.71), parse("A175T")))
    a.substitution = parse("W175A")  # a 140 A3 deletion fires the volume rule
    a.structure.burial = "buried"
    a.structure.neighbours = 26
    axis = _structure_axis(a)
    assert "Structural call: disrupting." in " ".join(axis.reasons)
    caveats = " ".join(axis.caveats)
    assert "The rules above and the force field disagree" in caveats
    assert "does not separate it from no change" in caveats


def test_a_ddg_that_overrides_a_tolerant_rule_says_so() -> None:
    from mutandis.assess import _structure_axis

    a = _assessment(build(_record(6.0), parse("A175T")))
    a.structure.burial = "exposed"
    a.structure.neighbours = 4
    axis = _structure_axis(a)
    assert "Structural call: disrupting." in " ".join(axis.reasons)
    assert "solvent-exposed" in " ".join(axis.caveats)
