"""Tests for the literature step.

Almost all of these are about what gets thrown away. The feature's value rests
entirely on a claim being impossible to report without a quote that is really in
the text, so that is what is pinned hardest here. The extraction request itself is
not tested against the live API: it costs money and it is not deterministic. What is
tested is every line of code that decides whether a reply is allowed to become a
claim, which is where a regression would actually do harm.
"""

from __future__ import annotations

import pytest

from mutandis import literature
from mutandis.assess import _LIT_AXIS, _merge_literature, Assessment
from mutandis.evidence import AxisConfidence, Tier
from mutandis.literature import Claim, Literature, Paper, quote_is_present
from mutandis.notation import Substitution
from mutandis.uniprot import Protein


def _paper(text: str = "", **kwargs: object) -> Paper:
    base = dict(
        pmid="12345678", pmcid="", title="A title", journal="J", year="2020",
        abstract=text or "x" * 300, open_access=False, full_text="",
    )
    base.update(kwargs)
    return Paper(**base)  # type: ignore[arg-type]


def _protein(name: str = "Carbonic anhydrase 2", gene: str = "CA2") -> Protein:
    return Protein(
        accession="P00918", entry_name="CAH2_HUMAN", protein_name=name, gene=gene,
        organism="Homo sapiens", taxon_id=9606, sequence="M" + "A" * 300,
        sequence_version=2, sequence_crc64="0" * 16, reviewed=True,
    )


# --- the quote check -------------------------------------------------------


def test_a_quote_that_is_in_the_text_passes() -> None:
    text = "We found that the H94A substitution abolished zinc binding entirely."
    assert quote_is_present("the H94A substitution abolished zinc binding", text)


def test_a_reworded_quote_fails() -> None:
    """The single most important test in the file.

    A paraphrase is exactly what a plausible-sounding fabrication looks like, and
    it is the failure the whole design exists to prevent.
    """
    text = "We found that the H94A substitution abolished zinc binding entirely."
    assert not quote_is_present("H94A completely abolished the binding of zinc", text)


def test_an_invented_number_inside_a_real_sentence_fails() -> None:
    text = "Activity fell by 40-fold relative to the wild-type enzyme in our assay."
    assert not quote_is_present(
        "Activity fell by 400-fold relative to the wild-type enzyme", text
    )


def test_a_quote_shorter_than_the_floor_fails() -> None:
    """Short strings match by accident, so they are not evidence of anything."""
    text = "The mutant was inactive in every assay we attempted here, repeatedly."
    assert "inactive" in text
    assert not quote_is_present("inactive", text)


def test_whitespace_and_line_breaks_are_forgiven() -> None:
    text = "The  mutant\n  was inactive in every assay we attempted, repeatedly."
    assert quote_is_present(
        "The mutant was inactive in every assay we attempted, repeatedly.", text
    )


def test_unicode_dashes_and_curly_quotes_are_forgiven() -> None:
    text = "Activity dropped 40–fold in the “mutant” enzyme we purified."
    assert quote_is_present(
        'Activity dropped 40-fold in the "mutant" enzyme we purified.', text
    )


def test_case_is_forgiven_because_recasing_is_not_fabrication() -> None:
    text = "The H94A mutant retained no measurable catalytic activity at all."
    assert quote_is_present(
        "the h94a mutant retained no measurable catalytic activity", text
    )


def test_a_quote_from_outside_the_retrieved_text_fails() -> None:
    """An abstract-only paper cannot yield a quote from its results section."""
    paper = _paper(text="Short abstract about carbonic anhydrase. " + "y" * 300)
    assert not quote_is_present(
        "In the results we show that H94A abolishes zinc binding completely.",
        paper.text,
    )


# --- turning a reply into claims -------------------------------------------


def test_a_claim_without_a_findable_quote_is_discarded_not_downgraded() -> None:
    paper = _paper(text="The H94A mutant was inactive in every assay. " + "z" * 300)
    raw = [{
        "axis": "function", "scope": "this_substitution",
        "finding": "H94A abolishes catalysis",
        "quote": "H94A abolished catalysis in all of our experiments, completely",
    }]
    claims, notes = literature._accept(raw, paper)
    assert claims == []
    assert notes and "not in the retrieved" in notes[0]


def test_a_claim_with_an_axis_outside_the_vocabulary_is_discarded() -> None:
    paper = _paper(text="The H94A mutant was inactive in every assay. " + "z" * 300)
    raw = [{
        "axis": "pathogenicity", "scope": "this_substitution",
        "finding": "it is pathogenic",
        "quote": "The H94A mutant was inactive in every assay.",
    }]
    claims, notes = literature._accept(raw, paper)
    assert claims == []
    assert notes and "malformed" in notes[0]


def test_a_claim_with_an_invented_scope_is_discarded() -> None:
    """The model must not be able to widen its own vocabulary."""
    paper = _paper(text="The H94A mutant was inactive in every assay. " + "z" * 300)
    raw = [{
        "axis": "function", "scope": "definitely_this_one",
        "finding": "it is inactive",
        "quote": "The H94A mutant was inactive in every assay.",
    }]
    claims, _ = literature._accept(raw, paper)
    assert claims == []


def test_a_good_claim_survives_and_keeps_its_quote_verbatim() -> None:
    paper = _paper(text="The H94A mutant was inactive in every assay. " + "z" * 300)
    raw = [{
        "axis": "function", "scope": "this_substitution",
        "finding": "H94A is inactive",
        "quote": "The H94A mutant was inactive in every assay.",
    }]
    claims, notes = literature._accept(raw, paper)
    assert notes == []
    assert len(claims) == 1
    assert claims[0].quote == "The H94A mutant was inactive in every assay."
    assert claims[0].pmid == "12345678"


# --- tiers -----------------------------------------------------------------


def test_reported_ranks_below_a_curator_and_above_a_population_record() -> None:
    assert Tier.DIRECT.rank < Tier.REPORTED.rank < Tier.OBSERVED.rank


def test_only_a_claim_about_this_substitution_earns_a_tier() -> None:
    def claim(scope: str) -> Claim:
        return Claim(pmid="1", axis="function", scope=scope, finding="f",
                     quote="q" * 40, depth="abstract")

    assert claim("this_substitution").tier is Tier.REPORTED
    assert claim("this_residue").tier is Tier.NONE
    assert claim("this_region").tier is Tier.NONE


# --- merging into the axes -------------------------------------------------


def _assessment(tier: Tier, claims: list[Claim]) -> Assessment:
    protein = _protein()
    sub = Substitution(wt="A", pos=94, mt="T")
    a = Assessment(protein=protein, substitution=sub, canonical_key="k")
    a.axes["function"] = AxisConfidence(axis="function", tier=tier)
    a.literature = Literature(model="m", claims=claims, considered=1)
    return a


def _claim(axis: str = "function", scope: str = "this_substitution") -> Claim:
    return Claim(pmid="1", axis=axis, scope=scope, finding="something was measured",
                 quote="q" * 40, depth="full text")


def test_a_reported_claim_raises_an_axis_that_had_nothing() -> None:
    a = _assessment(Tier.NONE, [_claim()])
    _merge_literature(a)
    assert a.axes["function"].tier is Tier.REPORTED
    assert any("not from a curator" in r for r in a.axes["function"].reasons)


def test_a_reported_claim_never_overrides_a_curator() -> None:
    a = _assessment(Tier.DIRECT, [_claim()])
    _merge_literature(a)
    assert a.axes["function"].tier is Tier.DIRECT


def test_reported_outranks_a_population_record_but_never_a_curator() -> None:
    """The merge may only raise an axis, and only as far as the tier order allows."""
    a = _assessment(Tier.OBSERVED, [_claim()])
    _merge_literature(a)
    assert a.axes["function"].tier is Tier.REPORTED  # REPORTED outranks OBSERVED
    a = _assessment(Tier.DIRECT, [_claim()])
    _merge_literature(a)
    assert a.axes["function"].tier is Tier.DIRECT


def test_a_residue_claim_is_shown_but_does_not_move_the_tier() -> None:
    a = _assessment(Tier.PREDICTED, [_claim(scope="this_residue")])
    _merge_literature(a)
    assert a.axes["function"].tier is Tier.PREDICTED
    assert any("not from a curator" in r for r in a.axes["function"].reasons)


def test_a_clinical_claim_never_enters_any_axis() -> None:
    """Dressing a population observation up as a mechanism is the trap here."""
    assert "clinical" not in _LIT_AXIS
    a = _assessment(Tier.NONE, [_claim(axis="clinical")])
    _merge_literature(a)
    assert a.axes["function"].tier is Tier.NONE
    assert a.axes["function"].reasons == []


def test_a_skipped_literature_step_changes_nothing() -> None:
    a = _assessment(Tier.PREDICTED, [_claim()])
    assert a.literature is not None
    a.literature.skipped = "no credentials"
    _merge_literature(a)
    assert a.axes["function"].tier is Tier.PREDICTED
    assert a.axes["function"].reasons == []


# --- queries ---------------------------------------------------------------


def test_short_gene_symbols_are_dropped_from_the_search() -> None:
    """``CA2`` matches calcium-channel prose, and a wrong paper is worse than none."""
    names = literature.search_names(_protein())
    assert "CA2" not in names
    assert "Carbonic anhydrase 2" in names


def test_the_numeral_stripped_stem_is_searched_too() -> None:
    """UniProt writes "Carbonic anhydrase 2"; the literature writes "II"."""
    assert "Carbonic anhydrase" in literature.search_names(_protein())


def test_a_protein_with_no_usable_name_yields_no_queries() -> None:
    protein = _protein(name="X", gene="Y")
    assert literature.search_names(protein) == []
    assert literature.build_queries(protein, Substitution(wt="A", pos=94, mt="T")) == []


def test_queries_run_from_most_precise_to_least() -> None:
    sub = Substitution(wt="H", pos=94, mt="A")
    queries = literature.build_queries(_protein(), sub)
    assert len(queries) == 3
    titled, anywhere, loose = (q for _, q in queries)
    assert "TITLE:" in titled and "ABSTRACT:" in titled
    assert "TITLE:" not in anywhere and '"H94A"' in anywhere
    assert '"H94A"' not in loose and '"H94"' in loose


def test_both_one_letter_and_three_letter_notations_are_searched() -> None:
    sub = Substitution(wt="H", pos=94, mt="A")
    _, anywhere = literature.build_queries(_protein(), sub)[1]
    assert '"H94A"' in anywhere and '"His94Ala"' in anywhere


# --- retrieval plumbing ----------------------------------------------------


def test_markup_is_stripped_after_entities_are_unescaped() -> None:
    """Stripping first leaves a real tag behind, which is the bug this pins shut."""
    assert literature._clean("p53&lt;sup&gt;R175H&lt;/sup&gt; mutant") == "p53R175H mutant"
    assert literature._clean("<i>C. elegans</i> model") == "C. elegans model"


def test_a_record_with_no_usable_abstract_is_not_read() -> None:
    assert literature._parse_result({"pmid": "1", "abstractText": "Too short."}) is None
    assert literature._parse_result({"abstractText": "x" * 300}) is None


def test_a_paper_reports_which_depth_was_read() -> None:
    assert _paper().depth == "abstract"
    assert _paper(full_text="y" * 500).depth == "full text"


def test_full_text_is_never_fetched_for_a_paper_outside_the_open_access_subset() -> None:
    """NOTICE.md standing rule 3, enforced rather than trusted."""

    class Boom:
        offline = False

        def text(self, *args: object, **kwargs: object) -> str:
            raise AssertionError("fetched full text for a closed-access paper")

    paper = _paper(open_access=False, pmcid="PMC1")
    assert literature._full_text(Boom(), paper) == ""  # type: ignore[arg-type]


def test_the_text_sent_to_the_model_is_capped() -> None:
    paper = _paper(full_text="z" * (literature.TEXT_BUDGET + 5000))
    assert len(paper.text) == literature.TEXT_BUDGET


@pytest.mark.parametrize("axis", literature.AXES)
def test_every_axis_in_the_vocabulary_has_a_report_section(axis: str) -> None:
    from mutandis.report import _LIT_SECTIONS

    assert axis in {key for key, _ in _LIT_SECTIONS}


# --- preprints, which used to be retrieved and silently dropped ------------
#
# Europe PMC indexes bioRxiv and medRxiv, and those records carry neither a PMID
# nor a PMCID. The parser required one and so threw them away: on a live query
# for TDP-43 A315T, five of fifty records went that way, four of them preprints.
# They are kept now, and the whole point is that they are kept *labelled*, so
# these tests follow the label from the parser to the headline.

def _ppr(**kwargs: object) -> dict[str, object]:
    base: dict[str, object] = {
        "source": "PPR",
        "id": "PPR1313162",
        "title": "A Human Neuronal Cell Model of Endogenous TDP-43 A315T",
        "abstractText": "x" * 300,
        "pubYear": "2026",
        "doi": "10.1101/2026.01.01.000000",
        "license": "cc by",
    }
    base.update(kwargs)
    return base


def test_a_preprint_record_is_kept_and_marked() -> None:
    paper = literature._parse_result(_ppr())
    assert paper is not None
    assert paper.preprint
    assert paper.ident == "PPR1313162"
    assert paper.doi == "10.1101/2026.01.01.000000"
    assert paper.url == "https://europepmc.org/article/PPR/PPR1313162"


def test_a_record_with_no_usable_identifier_is_still_refused() -> None:
    # The old rule stays for everything that is not a preprint: an agricultural
    # or patent record with no PMID and no PMCID has nothing stable to cite.
    assert literature._parse_result(_ppr(source="AGR")) is None
    assert literature._parse_result(_ppr(id="")) is None


def test_the_article_licence_is_read_rather_than_assumed() -> None:
    nd = literature._parse_result(_ppr(license="CC BY-NC-ND"))
    assert nd is not None
    assert nd.license == "cc by-nc-nd"

    quiet = literature._parse_result(_ppr(license=None))
    assert quiet is not None
    assert quiet.license == ""


def test_a_published_record_keeps_its_old_shape() -> None:
    paper = literature._parse_result(
        {"pmid": "12345678", "source": "MED", "id": "12345678",
         "abstractText": "x" * 300, "license": "cc by"}
    )
    assert paper is not None
    assert not paper.preprint
    assert paper.url == "https://europepmc.org/article/MED/12345678"


def test_how_a_claim_names_its_source() -> None:
    assert _claim().cite == "PMID:1"
    bare = Claim(pmid="", axis="function", scope="this_substitution",
                 finding="f", quote="q" * 40, depth="abstract",
                 preprint=True, doi="10.1101/x")
    assert bare.cite == "doi:10.1101/x, preprint"
    nothing = Claim(pmid="", axis="function", scope="this_substitution",
                    finding="f", quote="q" * 40, depth="abstract", preprint=True)
    assert nothing.cite == "no stable identifier, preprint"


def test_a_preprint_claim_earns_its_own_tier_not_the_refereed_one() -> None:
    refereed = _claim()
    assert refereed.tier is Tier.REPORTED

    unrefereed = Claim(pmid="", axis="function", scope="this_substitution",
                       finding="f", quote="q" * 40, depth="abstract",
                       preprint=True, doi="10.1101/x")
    assert unrefereed.tier is Tier.PREPRINT
    # Below a refereed paper, above a population observation.
    assert Tier.REPORTED.rank < Tier.PREPRINT.rank < Tier.OBSERVED.rank

    # And it is still nothing at all when it is not about this substitution.
    off = Claim(pmid="", axis="function", scope="this_residue", finding="f",
                quote="q" * 40, depth="abstract", preprint=True)
    assert off.tier is Tier.NONE


def test_a_preprint_claim_raises_an_empty_axis_only_to_preprint() -> None:
    unrefereed = Claim(pmid="", axis="function", scope="this_substitution",
                       finding="something was measured", quote="q" * 40,
                       depth="abstract", preprint=True, doi="10.1101/x")
    a = _assessment(Tier.NONE, [unrefereed])
    _merge_literature(a)
    axis = a.axes["function"]
    assert axis.tier is Tier.PREPRINT
    assert any("nobody has refereed" in r for r in axis.reasons)


def test_a_refereed_claim_is_offered_to_the_headline_first() -> None:
    unrefereed = Claim(pmid="", axis="function", scope="this_substitution",
                       finding="the preprint finding", quote="q" * 40,
                       depth="abstract", preprint=True, doi="10.1101/x")
    lit = Literature(model="m", claims=[unrefereed, _claim()], considered=2)
    assert lit.on_substitution()[0].pmid == "1"
    assert lit.tier is Tier.REPORTED

    alone = Literature(model="m", claims=[unrefereed], considered=1)
    assert alone.tier is Tier.PREPRINT


def test_the_headline_says_when_the_only_account_is_a_preprint() -> None:
    from mutandis.assess import _bottom_line

    unrefereed = Claim(pmid="", axis="function", scope="this_substitution",
                       finding="the mutant lost activity", quote="q" * 40,
                       depth="abstract", preprint=True, doi="10.1101/x")
    a = _assessment(Tier.NONE, [unrefereed])
    line = _bottom_line(a)
    assert "Reported in a preprint" in line
    assert "Nobody has refereed that paper" in line
    assert "doi:10.1101/x, preprint" in line


def test_the_report_marks_preprints_counts_them_and_names_a_nd_licence() -> None:
    from mutandis.report import render

    unrefereed = Claim(pmid="", axis="function", scope="this_substitution",
                       finding="the mutant lost activity", quote="q" * 40,
                       depth="abstract", preprint=True, doi="10.1101/x",
                       license="cc by-nc-nd", url="http://x")
    a = _assessment(Tier.NONE, [unrefereed])
    _merge_literature(a)
    text = render(a)
    assert "**Preprint, not peer-reviewed.**" in text
    assert "1 claim below was taken from a preprint" in text
    assert "outside the retraction notices this tool watches" in text
    assert "no-derivatives licence (cc by-nc-nd)" in text
    assert "licence cc by-nc-nd" in text


def test_a_plain_report_says_none_of_that() -> None:
    from mutandis.report import render

    a = _assessment(Tier.NONE, [_claim()])
    _merge_literature(a)
    text = render(a)
    assert "Preprint" not in text
    assert "no-derivatives" not in text


def test_a_paper_keeps_its_identity_through_the_full_text_step() -> None:
    # This step rebuilt each paper from a hand-written list of fields, which fell
    # behind the dataclass and dropped the source, the identifier and the licence
    # on every paper that passed through it.
    from dataclasses import fields, replace

    paper = _paper(
        pmid="", pmcid="PMC1", ident="PPR1", source="PPR",
        license="cc by-nc-nd", doi="10.1101/x",
    )
    carried = replace(paper, full_text="y" * 100)
    for f in fields(Paper):
        if f.name == "full_text":
            continue
        assert getattr(carried, f.name) == getattr(paper, f.name), f.name
    assert carried.preprint and carried.license == "cc by-nc-nd"
