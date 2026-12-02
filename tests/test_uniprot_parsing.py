"""Feature parsing, driven by the cases the coverage test actually turned up.

The fixtures here are trimmed from real UniProt JSON: the APP conditional
mutagenesis record, a MAPT-style record with no PubMed citation, a multi-residue
combined mutant, and the TP53 R175H variant. Each one encodes a way the data can
mislead a naive reader.
"""

from __future__ import annotations

from typing import Any

from mutandis.evidence import Tier
from mutandis.uniprot import _build

BASE: dict[str, Any] = {
    "primaryAccession": "P00000",
    "uniProtkbId": "TEST_HUMAN",
    "entryType": "UniProtKB reviewed (Swiss-Prot)",
    "entryAudit": {"sequenceVersion": 3},
    "organism": {"scientificName": "Homo sapiens", "taxonId": 9606},
    "proteinDescription": {
        "recommendedName": {
            "fullName": {"value": "Test protein"},
            "ecNumbers": [{"value": "1.2.3.4"}],
        }
    },
    "genes": [{"geneName": {"value": "TEST"}}],
    "sequence": {"value": "MKHADCSTYN", "crc64": "ABCDEF0123456789"},
}


def _entry(*features: dict[str, Any]) -> Any:
    payload = dict(BASE)
    payload["features"] = list(features)
    return _build(payload)


def _mutagen(
    pos: int,
    original: str,
    alts: list[str],
    description: str,
    pubmed: list[str] | None = None,
    end: int | None = None,
) -> dict[str, Any]:
    return {
        "type": "Mutagenesis",
        "location": {
            "start": {"value": pos, "modifier": "EXACT"},
            "end": {"value": end or pos, "modifier": "EXACT"},
        },
        "description": description,
        "alternativeSequence": {"originalSequence": original, "alternativeSequences": alts},
        "evidences": [
            {"evidenceCode": "ECO:0000269", "source": "PubMed", "id": p}
            for p in (pubmed or [])
        ] or [{"evidenceCode": "ECO:0000269"}],
    }


def test_identity_and_canonical_key() -> None:
    p = _entry()
    assert p.gene == "TEST" and p.ec_numbers == ["1.2.3.4"] and p.reviewed
    assert p.sequence_version == 3, "the version lives in entryAudit, not sequence"
    assert p.canonical_key == "P00000.3:ABCDEF0123456789"


def test_a_plain_record_matches_its_substitution() -> None:
    p = _entry(_mutagen(3, "H", ["A"], "Loss of activity.", ["111"]))
    (record,) = p.mutagenesis
    assert record.matches(3, "A")
    assert not record.matches(3, "C"), "must not match a substitution it does not describe"
    assert not record.matches(4, "A")
    assert record.tier is Tier.EXPERIMENTAL
    assert record.direction == "abolishes or inactivates"


def test_a_conditional_record_is_not_evidence_about_one_substitution() -> None:
    """APP and MAPT both carry these. Reading one as a single-mutant effect is wrong."""
    p = _entry(
        _mutagen(3, "H", ["A"], "No effect on cleavage; when associated with D-5.", ["222"])
    )
    (record,) = p.mutagenesis
    assert record.is_conditional
    assert record.matches(3, "A"), "it still concerns this position"


def test_an_uncited_record_is_graded_down() -> None:
    """14 of MAPT's 14 mutagenesis records carry no PubMed id."""
    raw = _mutagen(3, "H", ["A"], "Reduced binding.")
    p = _entry(raw)
    (record,) = p.mutagenesis
    assert not record.has_citation
    assert record.tier is Tier.INFERRED, "an uncheckable annotation is not top-tier"


def test_a_multi_residue_record_is_not_a_single_substitution() -> None:
    p = _entry(_mutagen(3, "HAD", ["AAA"], "Abolishes binding.", ["333"], end=5))
    (record,) = p.mutagenesis
    assert not record.is_single
    assert not record.matches(3, "A"), "a combined mutant must not match one change"
    assert p.mutagenesis_at(4) == [record], "but it still covers the positions it spans"


def test_direction_reading_is_coarse_and_honest() -> None:
    cases = {
        "Abolishes catalytic activity.": "abolishes or inactivates",
        "Reduces activity 10-fold.": "reduces",
        "No effect on binding.": "no measurable effect",
        "Increases thermostability.": "increases or gains activity",
        "Changes the oligomeric state.": "unclear from the annotation",
    }
    for description, expected in cases.items():
        p = _entry(_mutagen(3, "H", ["A"], description, ["444"]))
        assert p.mutagenesis[0].direction == expected, description


def test_no_effect_wins_over_a_bare_reduction_word() -> None:
    """"No significant reduction" must not be read as "reduces"."""
    p = _entry(_mutagen(3, "H", ["A"], "No significant reduction in activity.", ["555"]))
    assert p.mutagenesis[0].direction == "no measurable effect"


def test_natural_variants_are_separated_from_mutagenesis() -> None:
    p = _entry(
        {
            "type": "Natural variant",
            "location": {"start": {"value": 3, "modifier": "EXACT"},
                         "end": {"value": 3, "modifier": "EXACT"}},
            "description": "in LFS; reduces interaction with ZNF385A; dbSNP:rs28934578",
            "alternativeSequence": {"originalSequence": "H", "alternativeSequences": ["Y"]},
            "featureCrossReferences": [{"database": "dbSNP", "id": "rs28934578"}],
            "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "666"}],
        }
    )
    assert p.mutagenesis == []
    (variant,) = p.variants
    assert variant.matches(3, "Y") and variant.dbsnp == ("rs28934578",)
    assert variant.mentions_interaction
    # A population observation is never graded as a measured molecular effect.
    assert variant.tier is Tier.OBSERVED


def test_an_uncited_variant_drops_below_observed() -> None:
    p = _entry(
        {
            "type": "Natural variant",
            "location": {"start": {"value": 3, "modifier": "EXACT"},
                         "end": {"value": 3, "modifier": "EXACT"}},
            "description": "in a sporadic cancer; somatic mutation",
            "alternativeSequence": {"originalSequence": "H", "alternativeSequences": ["Q"]},
        }
    )
    assert p.variants[0].tier is Tier.INFERRED


def test_fuzzy_locations_are_dropped_rather_than_placed() -> None:
    p = _entry(
        {
            "type": "Domain",
            "location": {"start": {"value": None, "modifier": "UNKNOWN"},
                         "end": {"value": 9, "modifier": "EXACT"}},
            "description": "Unknown start",
        }
    )
    assert p.features == [], "a feature with no start must not be given a position"


def test_binding_site_keeps_its_ligand_identity() -> None:
    """ProtVar drops the ChEBI id here; knowing it is zinc rather than 'a ligand' matters."""
    p = _entry(
        {
            "type": "Binding site",
            "location": {"start": {"value": 3, "modifier": "EXACT"},
                         "end": {"value": 3, "modifier": "EXACT"}},
            "description": "",
            "ligand": {"name": "Zn(2+)", "id": "ChEBI:CHEBI:29105"},
            "evidences": [{"evidenceCode": "ECO:0007744", "source": "PDB", "id": "1CA2"}],
        }
    )
    (feature,) = p.functional_sites()
    assert feature.ligand == "Zn(2+)" and feature.ligand_id == "ChEBI:CHEBI:29105"
    assert feature.tier is Tier.STRUCTURAL
    assert "Zn(2+)" in feature.label() and "CHEBI:29105" in feature.label()
