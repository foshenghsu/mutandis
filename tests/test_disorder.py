"""Reading MobiDB, tested without the network.

The parsing is checked against a record shaped like the real one: MobiDB returns
one flat dictionary whose keys name the annotation and its source, each holding
``{"regions": [[start, end], ...]}``. The keys used here were read off the live
record for P04637 on 2026-12-03, and the ones that matter are asserted by name,
because a silent rename upstream would otherwise turn every disordered position
into "not disordered" without failing anything.

The charge and proline arithmetic is checked by hand-countable sequences rather
than by real ones, so a wrong answer points at the counting rather than at the
protein.
"""

from __future__ import annotations

from typing import Any

import pytest

from mutandis.disorder import (
    FLAVOURS,
    Disorder,
    Region,
    assess_disorder,
    build,
    chemistry_of,
)
from mutandis.net import FetchError, Fetcher
from mutandis.notation import parse

#: 60 residues. Position 30 is a lysine, 31 a proline, 32 a glutamate.
SEQ = (
    "AAAAAAAAAA"  # 1-10
    "AAAAAAAAAA"  # 11-20
    "AAAAAAAAA"   # 21-29
    "KPE"         # 30-32
    "AAAAAAA"     # 33-39
    "DDDDKKKKRR"  # 40-49
    "PPPPPAAAAA"  # 50-59
    "A"           # 60
)


def _record(**blocks: Any) -> dict[str, Any]:
    out: dict[str, Any] = {"acc": "P00001", "sequence": SEQ}
    out.update(blocks)
    return out


def _regions(*pairs: tuple[int, int]) -> dict[str, Any]:
    return {"regions": [[a, b] for a, b in pairs]}


def test_the_sequence_fixture_is_the_length_the_tests_assume() -> None:
    assert len(SEQ) == 60
    assert SEQ[29] == "K" and SEQ[30] == "P" and SEQ[31] == "E"


# --- what counts as disordered ---------------------------------------------

def test_a_curated_region_beats_a_prediction_as_the_basis() -> None:
    raw = _record(**{
        "curated-disorder-priority": _regions((20, 40)),
        "prediction-disorder-mobidb_lite": _regions((18, 45)),
    })
    d = build(raw, SEQ, parse("K30A"))
    assert d.in_disorder
    assert d.basis == "curated"
    assert d.region == Region(20, 40)


def test_a_prediction_alone_is_reported_as_predicted() -> None:
    raw = _record(**{"prediction-disorder-mobidb_lite": _regions((18, 45))})
    d = build(raw, SEQ, parse("K30A"))
    assert d.basis == "predicted"
    assert d.region == Region(18, 45)


def test_a_region_that_misses_the_position_is_not_reported() -> None:
    raw = _record(**{"curated-disorder-priority": _regions((1, 10), (50, 60))})
    d = build(raw, SEQ, parse("K30A"))
    assert not d.in_disorder
    assert d.basis == ""
    assert d.region is None


def test_an_ordered_position_gets_no_region_chemistry() -> None:
    """The same arithmetic over a folded position would be true and irrelevant."""
    raw = _record(**{"curated-disorder-priority": _regions((50, 60))})
    assert build(raw, SEQ, parse("K30A")).chemistry is None


def test_an_empty_record_is_not_a_crash() -> None:
    d = build(_record(), SEQ, parse("K30A"))
    assert d.ran
    assert not d.in_disorder
    assert d.binding == ()
    assert d.flavours == ()


# --- binding elements -------------------------------------------------------

def test_every_curating_resource_is_named_beside_its_region() -> None:
    raw = _record(**{
        "curated-disorder-priority": _regions((20, 40)),
        "curated-lip-disprot": _regions((25, 35)),
        "curated-lip-dibs": _regions((25, 35)),
        "curated-lip-elm": _regions((28, 33)),
    })
    d = build(raw, SEQ, parse("K30A"))
    by_region = {b.region: b for b in d.binding}
    assert by_region[Region(25, 35)].curated_by == ("DIBS", "DisProt")
    assert by_region[Region(28, 33)].curated_by == ("ELM",)


def test_a_non_commercial_resource_is_flagged_and_the_others_are_not() -> None:
    raw = _record(**{
        "curated-disorder-priority": _regions((20, 40)),
        "curated-lip-elm": _regions((28, 33)),
        "curated-lip-disprot": _regions((25, 35)),
    })
    d = build(raw, SEQ, parse("K30A"))
    flagged = {b.region: b.restricted_sources for b in d.binding}
    assert flagged[Region(28, 33)] == ("ELM",)
    assert flagged[Region(25, 35)] == ()


def test_mobidbs_merged_rollup_is_ignored_because_it_drops_attribution() -> None:
    """``-merge`` and ``-priority`` would give a region with no resource to cite."""
    raw = _record(**{
        "curated-disorder-priority": _regions((20, 40)),
        "curated-lip-merge": _regions((22, 38)),
        "curated-lip-priority": _regions((22, 38)),
    })
    assert build(raw, SEQ, parse("K30A")).binding == ()


def test_a_prediction_is_used_only_when_no_curator_drew_the_element() -> None:
    curated_too = _record(**{
        "curated-disorder-priority": _regions((20, 40)),
        "curated-lip-disprot": _regions((25, 35)),
        "prediction-lip-anchor": _regions((26, 34)),
    })
    d = build(curated_too, SEQ, parse("K30A"))
    assert [b.region for b in d.binding] == [Region(25, 35)]

    prediction_only = _record(**{
        "curated-disorder-priority": _regions((20, 40)),
        "prediction-lip-anchor": _regions((26, 34)),
    })
    d = build(prediction_only, SEQ, parse("K30A"))
    assert [b.region for b in d.binding] == [Region(26, 34)]
    assert d.binding[0].is_curated is False
    assert d.binding[0].predicted_by == "ANCHOR"
    assert d.curated_binding == ()


# --- binding mode -----------------------------------------------------------

def test_folding_on_binding_is_read_and_reported() -> None:
    raw = _record(**{
        "curated-disorder-priority": _regions((20, 40)),
        "derived-binding_mode_disorder_to_order-priority": _regions((28, 36)),
    })
    assert build(raw, SEQ, parse("K30A")).mode == "folds on binding"


def test_staying_disordered_while_bound_is_read_and_reported() -> None:
    raw = _record(**{
        "curated-disorder-priority": _regions((20, 40)),
        "derived-binding_mode_disorder_to_disorder-priority": _regions((28, 36)),
    })
    assert build(raw, SEQ, parse("K30A")).mode == "stays disordered while bound"


def test_an_unknown_binding_mode_is_an_empty_string_not_a_guess() -> None:
    raw = _record(**{"curated-disorder-priority": _regions((20, 40))})
    assert build(raw, SEQ, parse("K30A")).mode == ""


# --- flavours ---------------------------------------------------------------

def test_a_flavour_carries_both_its_name_and_why_it_matters() -> None:
    raw = _record(**{
        "prediction-disorder-mobidb_lite": _regions((20, 60)),
        "prediction-proline_rich-mobidb_lite_sub": _regions((45, 58)),
    })
    d = build(raw, SEQ, parse("P50A"))
    assert len(d.flavours) == 1
    assert d.flavours[0].kind == "proline-rich"
    assert "proline" in d.flavours[0].because
    assert d.flavours[0].region == Region(45, 58)


@pytest.mark.parametrize("key", sorted(FLAVOURS))
def test_every_flavour_key_is_read_from_the_record(key: str) -> None:
    raw = _record(**{
        "prediction-disorder-mobidb_lite": _regions((20, 60)),
        key: _regions((28, 36)),
    })
    d = build(raw, SEQ, parse("K30A"))
    assert [f.kind for f in d.flavours] == [FLAVOURS[key][0]]


# --- the arithmetic ---------------------------------------------------------

def test_the_counts_are_taken_over_the_annotated_region_not_a_window() -> None:
    region = Region(40, 49)  # DDDDKKKKRR
    chem = chemistry_of(SEQ, parse("D40A"), region)
    assert chem is not None
    assert chem.window == region
    assert chem.length == 10
    assert (chem.negative_before, chem.positive_before) == (4, 6)
    assert (chem.negative_after, chem.positive_after) == (3, 6)
    assert chem.net_before == 2
    assert chem.net_after == 3


def test_a_charge_reversal_is_named_as_one() -> None:
    chem = chemistry_of(SEQ, parse("K30E"), Region(20, 40))
    assert chem is not None
    assert chem.is_charge_reversal
    assert chem.charge_moved

    chem = chemistry_of(SEQ, parse("K30A"), Region(20, 40))
    assert chem is not None
    assert not chem.is_charge_reversal
    assert chem.charge_moved


def test_losing_a_proline_moves_the_proline_count_and_nothing_else() -> None:
    chem = chemistry_of(SEQ, parse("P50A"), Region(45, 59))
    assert chem is not None
    assert chem.proline_before - chem.proline_after == 1
    assert chem.net_before == chem.net_after
    assert not chem.charge_moved


def test_histidine_is_counted_as_neutral_in_both_directions() -> None:
    """It titrates near 7, so counting it either way would overstate the certainty."""
    chem = chemistry_of(SEQ, parse("K30H"), Region(20, 40))
    assert chem is not None
    assert chem.positive_after == chem.positive_before - 1
    assert chem.negative_after == chem.negative_before


def test_the_window_falls_back_to_a_fixed_span_and_is_clipped_to_the_sequence() -> None:
    chem = chemistry_of(SEQ, parse("A2G"), None)
    assert chem is not None
    assert chem.window == Region(1, 17)

    chem = chemistry_of(SEQ, parse("A59G"), None)
    assert chem is not None
    assert chem.window == Region(44, 60)


def test_a_nonsense_change_gets_no_arithmetic() -> None:
    assert chemistry_of(SEQ, parse("K30*"), Region(20, 40)) is None


def test_a_position_outside_the_region_gets_no_arithmetic() -> None:
    assert chemistry_of(SEQ, parse("K30A"), Region(40, 49)) is None


# --- retrieval --------------------------------------------------------------

class _Failing:
    """Stands in for a Fetcher that cannot reach MobiDB."""

    used: set[str] = set()

    def json(self, url: str, source: str = "") -> Any:
        raise FetchError("502 from mobidb.org")


def test_an_unreachable_source_becomes_a_stated_gap_not_an_exception() -> None:
    fetcher: Fetcher = _Failing()  # type: ignore[assignment]
    d = assess_disorder("P00001", SEQ, parse("K30A"), fetcher)
    assert isinstance(d, Disorder)
    assert not d.ran
    assert "MobiDB could not be read" in d.skipped
    assert "502" in d.skipped
    assert not d.in_disorder


def test_a_record_that_is_not_a_dictionary_is_refused() -> None:
    class _Odd:
        used: set[str] = set()

        def json(self, url: str, source: str = "") -> Any:
            return ["not", "a", "record"]

    fetcher: Fetcher = _Odd()  # type: ignore[assignment]
    d = assess_disorder("P00001", SEQ, parse("K30A"), fetcher)
    assert not d.ran
    assert "no record" in d.skipped


# --- what the rest of the tool does with it ---------------------------------
#
# These are the two promises the feature makes: a low pLDDT stops being read as
# "probably tolerated", and the conservation section stops being read as
# permission. Both are sentences in the output, so both are asserted on the text.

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


def _assessment(disorder: Disorder, plddt: float = 38.0) -> Any:
    from mutandis.assess import Assessment, StructuralContext
    from mutandis.structure import Model

    protein = _protein()
    return Assessment(
        protein=protein,
        substitution=parse("K30A"),
        canonical_key=protein.canonical_key,
        disorder=disorder,
        structure=StructuralContext(
            model=Model(source="AlphaFold DB", url="http://x", residues={}, mean_plddt=70.0),
            plddt=plddt,
            burial="exposed",
            neighbours=4,
            nearest_site=None,
            secondary_structure=None,
        ),
    )


def _disordered() -> Disorder:
    raw = _record(**{
        "curated-disorder-priority": _regions((20, 40)),
        "curated-lip-disprot": _regions((25, 35)),
        "derived-binding_mode_disorder_to_order-priority": _regions((25, 35)),
        "prediction-polyampholyte-mobidb_lite_sub": _regions((20, 40)),
    })
    return build(raw, SEQ, parse("K30A"))


def test_a_low_plddt_in_disorder_is_not_reported_as_probably_tolerated() -> None:
    from mutandis.assess import _structure_axis

    axis = _structure_axis(_assessment(_disordered()))
    text = " ".join(axis.reasons + axis.caveats)
    assert "often tolerated" not in text
    assert "curated disorder" in text or "curated disordered region" in text
    assert "no local fold for this substitution to disrupt" in text


def test_a_low_plddt_with_no_disorder_evidence_keeps_the_old_wording() -> None:
    from mutandis.assess import _structure_axis

    nothing = build(_record(), SEQ, parse("K30A"))
    axis = _structure_axis(_assessment(nothing))
    text = " ".join(axis.reasons + axis.caveats)
    assert "probably flexible region" in text
    assert "the disorder sources did not confirm" in text


def test_a_curated_binding_element_is_evidence_on_the_interaction_axis() -> None:
    from mutandis.assess import _interaction_axis
    from mutandis.evidence import Tier

    axis = _interaction_axis(_assessment(_disordered()))
    text = " ".join(axis.reasons + axis.caveats)
    assert axis.tier is Tier.EXPERIMENTAL
    assert "curated by DisProt" in text
    assert "folds when it binds" in text


def test_the_conservation_section_warns_that_entropy_is_weak_in_disorder() -> None:
    from collections import Counter

    from mutandis.conservation import Conservation
    from mutandis.report import render

    a = _assessment(_disordered())
    a.conservation = Conservation(
        position=30,
        wild_type="K",
        mutant="A",
        cluster="UniRef50_TEST",
        cluster_size=100,
        aligned=100,
        identical=20,
        counts=Counter({"K": 20, "A": 20, "R": 20, "E": 20, "Q": 20}),
    )
    text = render(a)
    assert "Read this section weakly here" in text
    assert "disordered regions evolve faster than folded ones" in text


def test_the_section_says_so_plainly_when_the_position_is_not_disordered() -> None:
    from mutandis.report import render

    text = render(_assessment(build(_record(), SEQ, parse("K30A"))))
    assert "Neither curated disorder nor MobiDB-lite's prediction covers position" in text
    assert "Read this section weakly here" not in text


def test_a_change_that_touches_the_regions_chemistry_is_said_to_do_so() -> None:
    from mutandis.report import render

    text = render(_assessment(_disordered()))
    assert "The change lands on what the region is built from" in text
    assert "ELM" not in text  # no ELM region here, so no licence warning


def test_phase_separation_is_listed_as_not_assessed() -> None:
    from mutandis.report import render

    text = render(_assessment(_disordered()))
    assert "**Phase separation.**" in text


# --- the same answer wherever the fold evidence comes from ------------------
#
# A position can be disordered and the tool can reach it by three different
# routes: a low pLDDT, no model at all, or a confident model over a region an
# experiment calls disordered. All three have to end in the same place, because
# the biology does not change with the state of the structure database.

def test_a_missing_model_in_disorder_still_answers_the_structural_question() -> None:
    from mutandis.assess import _structure_axis
    from mutandis.evidence import Tier

    r = _assessment(_disordered())
    r.structure = None
    r.structure_note = "no AlphaFold model exists for this accession"
    axis = _structure_axis(r)
    text = " ".join(axis.reasons + axis.caveats)
    assert "curated disordered region" in text
    assert "no local fold for this substitution to disrupt" in text
    assert axis.tier is Tier.EXPERIMENTAL


def test_a_confident_model_over_curated_disorder_is_read_as_one_conformation() -> None:
    from mutandis.assess import _structure_axis
    from mutandis.evidence import Tier

    axis = _structure_axis(_assessment(_disordered(), plddt=92.0))
    text = " ".join(axis.reasons + axis.caveats)
    assert "one conformation of an ensemble" in text
    # The call still rests on the model, so the tier must not be promoted.
    assert axis.tier is Tier.PREDICTED


def test_the_headline_in_disorder_does_not_offer_the_fold_as_reassurance() -> None:
    from mutandis.assess import _bottom_line

    line = _bottom_line(_assessment(_disordered()))
    assert "usually tolerated" not in line
    assert "DisProt" in line
    assert "not the same as tolerated" in line
