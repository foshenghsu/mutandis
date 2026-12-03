"""Tests for the watch.

Almost all of these are about what does *not* fire. A monitor's value is destroyed
by noise long before it is destroyed by a missed event: once a nightly mail has
three paragraphs nobody reads, the one night it says the sequence changed is the
night it gets filtered. So the rules about what counts as news are pinned harder
here than the rules about what counts as a change.

Retrieval is not tested against the live services. What is tested is every line
that decides whether something reaches a human.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from mutandis import monitor
from mutandis.evidence import Tier
from mutandis.monitor import (
    HISTORY,
    Change,
    CheckResult,
    Severity,
    Snapshot,
    State,
    StateError,
    Watch,
    compare,
    notice_from_record,
    render,
)
from mutandis.uniprot import Feature, Mutagenesis, Protein, Variant


def _snap(**kwargs: object) -> Snapshot:
    base: dict[str, object] = dict(
        taken="2026-01-01T00:00:00+00:00",
        canonical_key="P00918.2:AAAAAAAAAAAAAAAA",
        sequence_version=2,
        length=260,
        residue="H",
        entry_version=280,
        annotation_date="2026-11-04",
        flags={"structure": True, "conservation": True, "literature": False},
        tiers={"function": "experimental", "structure": "predicted"},
        bottom_line="One of 3 residues contacting Zn(2+).",
        records={"mutagenesis:94-94:H>A": "H94A - reduced activity [PMID:1]"},
        pmids=["1"],
        flagged={},
        partial=False,
    )
    base.update(kwargs)
    return Snapshot(**base)  # type: ignore[arg-type]


def _kinds(changes: list[Change]) -> list[str]:
    return [c.kind for c in changes]


# --- silence ---------------------------------------------------------------


def test_nothing_changed_is_no_changes() -> None:
    assert compare(_snap(), _snap()) == []


def test_a_reworded_annotation_is_not_an_event() -> None:
    """The single most important test in the file.

    UniProt curators rewrite descriptions constantly. If a reworded sentence fired
    an event, the watch would cry wolf every release and be worthless by the third.
    Record identity is built from positions and residues only, which is what makes
    this pass.
    """
    old = _snap(records={"mutagenesis:94-94:H>A": "H94A - reduced activity"})
    new = _snap(records={"mutagenesis:94-94:H>A": "H94A - strongly reduced activity"})
    assert compare(old, new) == []


def test_a_reworded_bottom_line_is_not_an_event() -> None:
    old = _snap(bottom_line="Expect loss of zinc binding.")
    new = _snap(bottom_line="Expect the zinc site to be lost.")
    assert compare(old, new) == []


def test_a_new_snapshot_timestamp_is_not_an_event() -> None:
    assert compare(_snap(), _snap(taken="2026-06-01T00:00:00+00:00")) == []


def test_an_entry_revision_alone_never_reaches_a_human() -> None:
    """An entry version moves for a cross-reference as readily as an annotation."""
    changes = compare(_snap(entry_version=279), _snap(entry_version=280))
    assert _kinds(changes) == ["entry"]
    assert changes[0].severity is Severity.NOTE
    result = CheckResult(watch=Watch("P00918", "H94A", "now"), changes=changes)
    assert not result.fired
    assert render([result], State(path=Path("x.json"))) == ""


def test_an_unknown_entry_version_on_either_side_fires_nothing() -> None:
    assert compare(_snap(entry_version=0), _snap(entry_version=280)) == []
    assert compare(_snap(entry_version=280), _snap(entry_version=0)) == []


# --- the sequence: the one that matters ------------------------------------


def test_a_sequence_version_bump_demands_action() -> None:
    old = _snap(canonical_key="P00918.1:OLD", sequence_version=1)
    changes = compare(old, _snap())
    assert _kinds(changes) == ["sequence"]
    assert changes[0].severity is Severity.ACT


def test_a_changed_residue_at_the_position_is_named_in_the_message() -> None:
    """A reader who already ordered primers needs the two letters, not a warning."""
    old = _snap(canonical_key="P00918.1:OLD", sequence_version=1, residue="C")
    changes = compare(old, _snap(residue="H"))
    assert "now holds H where it held C" in changes[0].detail
    assert "primers already ordered" in changes[0].detail


def test_a_checksum_change_without_a_version_bump_is_reported_separately() -> None:
    """Different sequence, same version number. Nothing else in the tool would
    notice, and it cannot be explained away, so it is reported on its own terms."""
    changes = compare(_snap(canonical_key="P00918.2:OLD"), _snap())
    assert _kinds(changes) == ["checksum"]
    assert changes[0].severity is Severity.ACT


def test_a_renumbering_stops_tier_and_record_comparison() -> None:
    """After the sequence moves, "the function tier fell" is meaningless: the
    position is a different residue. Only identity is compared."""
    old = _snap(canonical_key="P00918.1:OLD", sequence_version=1)
    new = _snap(tiers={}, records={}, partial=True)
    assert _kinds(compare(old, new)) == ["sequence"]


def test_a_sequence_change_is_reported_once() -> None:
    moved = _snap(partial=True, tiers={}, records={})
    assert compare(moved, moved) == []


# --- retractions -----------------------------------------------------------


def test_a_retraction_demands_action() -> None:
    changes = compare(_snap(), _snap(flagged={"1": "retracted"}))
    assert _kinds(changes) == ["notice"]
    assert changes[0].severity is Severity.ACT
    assert "PMID:1 has been retracted" == changes[0].headline


def test_an_expression_of_concern_is_worth_reading_not_acting_on() -> None:
    changes = compare(_snap(), _snap(flagged={"1": "concern"}))
    assert changes[0].severity is Severity.READ


def test_a_notice_already_known_is_not_repeated() -> None:
    both = {"1": "retracted"}
    assert compare(_snap(flagged=both), _snap(flagged=both)) == []


def test_a_retraction_on_top_of_a_known_concern_is_reported() -> None:
    changes = compare(_snap(flagged={"1": "concern"}), _snap(flagged={"1": "retracted"}))
    assert _kinds(changes) == ["notice"]
    assert changes[0].severity is Severity.ACT


def test_a_notice_is_reported_even_after_a_renumbering() -> None:
    """A partial snapshot stops tier and record comparison, not this one."""
    old = _snap(partial=True, tiers={}, records={})
    new = _snap(partial=True, tiers={}, records={}, flagged={"1": "retracted"})
    assert _kinds(compare(old, new)) == ["notice"]


@pytest.mark.parametrize(
    "record,expected",
    [
        ({"pubTypeList": {"pubType": ["Retracted Publication", "Journal Article"]}}, "retracted"),
        ({"commentCorrectionList": {"commentCorrection": [{"type": "Retraction in"}]}}, "retracted"),
        (
            {"commentCorrectionList": {"commentCorrection": [{"type": "Expression of concern in"}]}},
            "concern",
        ),
        ({"commentCorrectionList": {"commentCorrection": [{"type": "Erratum in"}]}}, "corrected"),
        ({"commentCorrectionList": {"commentCorrection": [{"type": "Comment in"}]}}, ""),
        ({"pubTypeList": {"pubType": ["Journal Article"]}}, ""),
        ({}, ""),
    ],
)
def test_the_notice_signals_europe_pmc_actually_sends(
    record: dict[str, object], expected: str
) -> None:
    """Shapes taken from live Europe PMC records.

    Note the asymmetry: a retraction appears in the publication types, an
    expression of concern does not appear there at all, so the correction list has
    to be read for both.
    """
    assert notice_from_record(record) == expected


def test_a_retraction_wins_over_a_lesser_notice_on_the_same_paper() -> None:
    raw = {
        "commentCorrectionList": {
            "commentCorrection": [{"type": "Erratum in"}, {"type": "Retraction in"}]
        }
    }
    assert notice_from_record(raw) == "retracted"


# --- tiers -----------------------------------------------------------------


def test_better_evidence_is_reported_as_the_good_case() -> None:
    old = _snap(tiers={"function": "inferred"})
    new = _snap(tiers={"function": "direct"})
    changes = compare(old, new)
    assert _kinds(changes) == ["tier_up"]
    assert changes[0].severity is Severity.READ
    assert "Better evidence" in changes[0].headline


def test_lost_evidence_says_the_old_report_overstated_the_axis() -> None:
    old = _snap(tiers={"function": "direct"})
    new = _snap(tiers={"function": "inferred"})
    changes = compare(old, new)
    assert _kinds(changes) == ["tier_down"]
    assert "overstates" in changes[0].detail


def test_a_tier_a_model_produced_is_never_compared() -> None:
    """``REPORTED`` only ever comes from a model reading a paper. The monitor does
    not re-run that step, so a difference here would be its own absence rather
    than a fact about the world."""
    old = _snap(tiers={"function": Tier.REPORTED.value})
    new = _snap(tiers={"function": Tier.NONE.value})
    assert compare(old, new) == []


def test_an_axis_that_vanished_is_not_invented_as_a_change() -> None:
    assert compare(_snap(tiers={"function": "direct"}), _snap(tiers={})) == []


def test_an_unreadable_tier_name_is_ignored_rather_than_guessed() -> None:
    old = _snap(tiers={"function": "direct"})
    new = _snap(tiers={"function": "something-new"})
    assert compare(old, new) == []


def test_the_axis_is_named_in_words_a_reader_knows() -> None:
    old = _snap(tiers={"ptm": "inferred"})
    new = _snap(tiers={"ptm": "direct"})
    assert "post-translational modification" in compare(old, new)[0].headline


# --- records ---------------------------------------------------------------


def test_a_new_record_at_the_position_is_reported_with_its_label() -> None:
    new = _snap(
        records={
            "mutagenesis:94-94:H>A": "H94A - reduced activity [PMID:1]",
            "variant:94:H>Y": "H94Y - in OPTB3 [PMID:2]",
        }
    )
    changes = compare(_snap(), new)
    assert _kinds(changes) == ["record"]
    assert "H94Y" in changes[0].detail


def test_a_withdrawn_record_is_reported() -> None:
    changes = compare(_snap(), _snap(records={}))
    assert _kinds(changes) == ["record_gone"]


def test_record_keys_are_built_from_identity_not_prose() -> None:
    keys = monitor._record_keys(_protein(), 94)
    assert set(keys) == {
        "mutagenesis:94-94:H>A/C",
        "variant:94:H>Y",
        "feature:Binding site:94-94:ChEBI:CHEBI:29105",
    }
    assert "reduced" in keys["mutagenesis:94-94:H>A/C"]


def test_record_keys_do_not_depend_on_the_order_of_the_alternatives() -> None:
    one = monitor._record_keys(_protein(alternatives=("A", "C")), 94)
    other = monitor._record_keys(_protein(alternatives=("C", "A")), 94)
    assert set(one) == set(other)


def test_a_record_elsewhere_in_the_protein_is_not_watched() -> None:
    assert monitor._record_keys(_protein(), 200) == {}


# --- ordering and rendering ------------------------------------------------


def test_what_demands_action_is_printed_first() -> None:
    old = _snap(
        canonical_key="P00918.1:OLD",
        sequence_version=1,
        entry_version=279,
        tiers={"function": "direct"},
    )
    new = _snap(tiers={"function": "inferred"}, flagged={"1": "retracted"})
    severities = [c.severity for c in compare(old, new)]
    assert severities == sorted(severities, key=lambda s: s.rank)
    assert severities[0] is Severity.ACT


def test_render_is_empty_when_nothing_earned_attention() -> None:
    """Load-bearing: a scheduled run that prints nothing sends no mail."""
    quiet = CheckResult(watch=Watch("P00918", "H94A", "now"))
    assert render([quiet], State(path=Path("x.json"))) == ""


def test_render_names_the_mutation_and_what_the_report_used_to_say() -> None:
    watch = Watch("P00918", "H94A", "now", history=[_snap(), _snap()])
    result = CheckResult(
        watch=watch,
        protein_name="Carbonic anhydrase 2",
        changes=compare(_snap(), _snap(flagged={"1": "retracted"})),
    )
    text = render([result], State(path=Path("x.json")))
    assert "P00918 H94A — Carbonic anhydrase 2" in text
    assert "The report said: One of 3 residues" in text
    assert "mutandis P00918 H94A" in text


def test_a_watch_that_could_not_be_checked_is_never_silent() -> None:
    """The one failure mode that would make the whole idea dishonest."""
    broken = CheckResult(watch=Watch("P00918", "H94A", "now"), error="could not be checked: no network")
    assert broken.fired
    text = render([broken], State(path=Path("x.json")))
    assert "could not be checked" in text
    assert "worse than no watch" in text


def test_unchanged_watches_are_listed_once_at_the_end_not_given_sections() -> None:
    loud = CheckResult(
        watch=Watch("P04637", "R175H", "now"),
        changes=compare(_snap(), _snap(flagged={"1": "retracted"})),
    )
    quiet = CheckResult(watch=Watch("P00918", "H94A", "now"))
    text = render([loud, quiet], State(path=Path("x.json")))
    assert len([l for l in text.splitlines() if l.startswith("## ")]) == 1
    assert "1 other watch with nothing worth reporting: P00918 H94A." in text


# --- the state file --------------------------------------------------------


def test_a_watch_survives_a_round_trip_through_disk(tmp_path: Path) -> None:
    state = State(path=tmp_path / "deep" / "watch.json")
    watch = state.add("P00918", "H94A")
    watch.record(_snap())
    watch.stale = True
    state.save()

    again = State.load(state.path)
    assert list(again.watches) == ["P00918/H94A"]
    restored = again.watches["P00918/H94A"]
    assert restored.stale
    assert restored.latest == _snap()


def test_the_state_file_is_readable_json(tmp_path: Path) -> None:
    """Somebody will want to read this in a text editor at 2am."""
    state = State(path=tmp_path / "watch.json")
    state.add("P00918", "H94A").record(_snap())
    state.save()
    raw = json.loads(state.path.read_text())
    assert raw["version"] == monitor.STATE_VERSION
    assert raw["watches"][0]["mutation"] == "H94A"


def test_adding_the_same_mutation_twice_keeps_one_history() -> None:
    state = State(path=Path("x.json"))
    state.add("P00918", "H94A").record(_snap())
    state.add("P00918", "H94A").record(_snap(entry_version=281))
    assert len(state.watches) == 1
    assert len(state.watches["P00918/H94A"].history) == 2


def test_the_history_is_capped_so_a_nightly_run_cannot_grow_without_bound() -> None:
    watch = Watch("P00918", "H94A", "now")
    for n in range(HISTORY + 10):
        watch.record(_snap(entry_version=n))
    assert len(watch.history) == HISTORY
    assert watch.history[-1].entry_version == HISTORY + 9


def test_a_missing_state_file_is_an_empty_watch_list(tmp_path: Path) -> None:
    assert State.load(tmp_path / "nothing.json").watches == {}


def test_an_unreadable_state_file_stops_the_run(tmp_path: Path) -> None:
    """Starting a fresh history instead would report nothing, for ever, quietly."""
    path = tmp_path / "watch.json"
    path.write_text("{not json")
    with pytest.raises(StateError):
        State.load(path)


def test_a_newer_state_format_is_refused_rather_than_misread(tmp_path: Path) -> None:
    path = tmp_path / "watch.json"
    path.write_text(json.dumps({"version": monitor.STATE_VERSION + 1, "watches": []}))
    with pytest.raises(StateError):
        State.load(path)


def test_forgetting_a_watch_that_was_never_added_says_so() -> None:
    state = State(path=Path("x.json"))
    assert not state.forget("P00918", "H94A")
    state.add("P00918", "H94A")
    assert state.forget("P00918", "H94A")


def test_the_watch_list_is_not_kept_in_the_cache() -> None:
    """--clear-cache must not be able to erase a baseline: losing one turns the
    next check into a first run, which reports nothing."""
    from mutandis.net import default_cache_dir

    assert default_cache_dir() not in monitor.default_state_path().parents


# --- what the retraction check runs against --------------------------------


def test_the_papers_watched_are_the_ones_behind_this_position() -> None:
    from mutandis.assess import Assessment
    from mutandis.notation import Substitution

    protein = _protein()
    result = Assessment(
        protein=protein,
        substitution=Substitution(wt="H", pos=94, mt="A"),
        canonical_key=protein.canonical_key,
        direct=list(protein.mutagenesis),
        variant_here=list(protein.variants),
        features_at=list(protein.features),
    )
    assert monitor._pmids(result) == ["1", "2", "3"]


def test_a_claim_a_model_extracted_is_still_watched_for_retraction() -> None:
    """The monitor never re-runs the model. It does keep checking the papers the
    model quoted, because that part is deterministic and it is the part that would
    quietly invalidate the report."""
    from mutandis.assess import Assessment
    from mutandis.literature import Claim, Literature
    from mutandis.notation import Substitution

    protein = _protein()
    claim = Claim(
        pmid="99",
        axis="function",
        scope="this_substitution",
        finding="Activity fell",
        quote="x" * 40,
        depth="abstract",
    )
    result = Assessment(
        protein=protein,
        substitution=Substitution(wt="H", pos=94, mt="A"),
        canonical_key=protein.canonical_key,
        literature=Literature(model="m", claims=[claim]),
    )
    assert monitor._pmids(result) == ["99"]


def _protein(alternatives: tuple[str, ...] = ("A", "C")) -> Protein:
    return Protein(
        accession="P00918",
        entry_name="CAH2_HUMAN",
        protein_name="Carbonic anhydrase 2",
        gene="CA2",
        organism="Homo sapiens",
        taxon_id=9606,
        sequence="M" + "A" * 300,
        sequence_version=2,
        sequence_crc64="0" * 16,
        reviewed=True,
        features=[
            Feature(
                type="Binding site",
                start=94,
                end=94,
                description="",
                eco=("ECO:0007744",),
                pubmed=("3",),
                ligand="Zn(2+)",
                ligand_id="ChEBI:CHEBI:29105",
            )
        ],
        mutagenesis=[
            Mutagenesis(
                start=94,
                end=94,
                original="H",
                alternatives=alternatives,
                description="Strongly reduced activity",
                eco=("ECO:0000269",),
                pubmed=("1",),
            )
        ],
        variants=[
            Variant(
                position=94,
                original="H",
                alternatives=("Y",),
                description="in OPTB3",
                eco=("ECO:0000269",),
                pubmed=("2",),
                dbsnp=(),
            )
        ],
    )
