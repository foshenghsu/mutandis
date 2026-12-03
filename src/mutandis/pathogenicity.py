"""A calibrated prediction, retrieved rather than invented.

Everything else in this tool either retrieves what a person recorded or computes
a number from published constants. This module is the exception: AlphaMissense is
a model, and what it returns is a probability it was fitted to produce. It earns
a place because it is calibrated, its class thresholds are published, and it
covers every missense change in the human proteome, which no rule in this tool
can do. It is kept in its own module and its own section so that a prediction can
never lift the tier of something that was measured.

The score is read from ProtVar, EMBL-EBI's missense variation service. The same
endpoint returns EVE, ESM1b and popEVE. Only AlphaMissense is read, because its
predictions state a licence this tool can pass on to the person running it
(CC BY 4.0) and publish the thresholds behind their classes. The others do not
all state terms, and a score whose terms are unknown is worse than no score.

Two limits travel with every number. The first is DeepMind's own: AlphaMissense
has not been validated for, and is not approved for, any clinical use. The second
is the one this tool is placed to catch, because it already knows whether the
position is disordered. AlphaMissense takes its structural context from AlphaFold
and was calibrated against ClinVar, so a mechanism that runs through aggregation
or through a disordered binding element is not what the score was fitted to.
Alpha-synuclein A53T, the first Parkinson's mutation mapped, scores 0.047 and
classes as benign. The report says so where the position is disordered rather
than leaving the reader to know it.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from mutandis.net import Fetcher
from mutandis.notation import Substitution

__all__ = [
    "BENIGN_BELOW",
    "FALSE_NEGATIVE",
    "FALSE_NEGATIVE_ACCESSION",
    "PATHOGENIC_ABOVE",
    "Pathogenicity",
    "assess_pathogenicity",
    "build",
    "fetch_score",
    "label_for",
]

#: ProtVar serves the released AlphaMissense predictions per position, so no bulk
#: download and no model run is needed. One request answers one substitution.
PROTVAR_API = "https://www.ebi.ac.uk/ProtVar/api/score"

#: The released predictions cover the human proteome. Asking for anything else
#: returns an empty list, which would read as "no score" rather than "wrong
#: organism", so the organism is checked before the request is made.
HUMAN_TAXON = 9606

#: Published class boundaries. Below the first the variant is called likely
#: benign, above the second likely pathogenic, and between them the class is
#: ambiguous. They are held here because the tool checks the class ProtVar
#: returns against them rather than trusting the label.
BENIGN_BELOW = 0.34
PATHOGENIC_ABOVE = 0.564

#: One documented false negative, to anchor the limit in the report rather than
#: asserting it. Held with its accession so the report does not offer a protein
#: its own substitution as the cautionary example.
FALSE_NEGATIVE_ACCESSION = "P37840"
FALSE_NEGATIVE = (
    "the first Parkinson's mutation mapped, alpha-synuclein A53T, scores 0.047 "
    "and classes as benign"
)

_LABELS = {
    "BENIGN": "likely benign",
    "PATHOGENIC": "likely pathogenic",
    "AMBIGUOUS": "ambiguous",
}


def label_for(score: float) -> str:
    """The class the published thresholds give for a score."""
    if score < BENIGN_BELOW:
        return _LABELS["BENIGN"]
    if score > PATHOGENIC_ABOVE:
        return _LABELS["PATHOGENIC"]
    return _LABELS["AMBIGUOUS"]


@dataclass(frozen=True, slots=True)
class Pathogenicity:
    """One AlphaMissense score for one substitution."""

    score: float | None = None
    label: str = ""
    #: Set when ProtVar's own class disagrees with the published thresholds. The
    #: score and the threshold-derived label are reported, and this says so.
    disagreement: str = ""
    skipped: str = ""

    @property
    def ran(self) -> bool:
        return not self.skipped

    @property
    def found(self) -> bool:
        return self.score is not None


def fetch_score(accession: str, pos: int, mt: str, fetcher: Fetcher) -> Any:
    """One request for one position and one mutant residue.

    ``type=AM`` keeps the other predictors out of the response, so a score this
    tool has no licence to report is never retrieved in the first place.
    """
    url = f"{PROTVAR_API}/{accession}/{pos}?mt={mt}&type=AM"
    return fetcher.json(url, source="protvar")


def build(raw: Any, sub: Substitution) -> Pathogenicity:
    """Read the AlphaMissense entry out of a ProtVar score response."""
    if not isinstance(raw, list):
        return Pathogenicity(
            skipped="ProtVar returned something other than a list of scores"
        )

    entry = next(
        (
            item
            for item in raw
            if isinstance(item, dict) and item.get("type") == "AM"
        ),
        None,
    )
    if entry is None:
        return Pathogenicity(
            skipped=(
                f"ProtVar holds no AlphaMissense score for {sub.wt}{sub.pos}{sub.mt}"
            )
        )

    value = entry.get("amPathogenicity")
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return Pathogenicity(
            skipped="the AlphaMissense entry carried no usable score"
        )

    score = float(value)
    from_thresholds = label_for(score)
    served = _LABELS.get(str(entry.get("amClass", "")).upper(), "")
    disagreement = ""
    if served and served != from_thresholds:
        # Either the thresholds pinned here are stale or the service relabelled
        # something. Both are worth seeing, so the score is kept and the
        # threshold-derived class is the one reported.
        disagreement = (
            f"ProtVar returned the class {served} for a score of {score:.3f}, "
            f"which the published thresholds ({BENIGN_BELOW} and "
            f"{PATHOGENIC_ABOVE}) call {from_thresholds}"
        )
    return Pathogenicity(
        score=score, label=from_thresholds, disagreement=disagreement
    )


def assess_pathogenicity(
    accession: str, taxon_id: int, sub: Substitution, fetcher: Fetcher
) -> Pathogenicity:
    """The calibrated score for this substitution, or a stated reason there is none."""
    if sub.is_synonymous:
        return Pathogenicity(
            skipped=(
                "AlphaMissense scores missense changes, and this one leaves the "
                "protein sequence unchanged"
            )
        )
    if sub.is_nonsense:
        return Pathogenicity(
            skipped=(
                "AlphaMissense scores missense changes, and this one introduces a "
                "stop codon"
            )
        )
    if taxon_id != HUMAN_TAXON:
        return Pathogenicity(
            skipped=(
                "the released AlphaMissense predictions cover the human proteome, "
                f"and this entry is from taxon {taxon_id}"
            )
        )

    found = build(fetch_score(accession, sub.pos, sub.mt, fetcher), sub)
    if found.found:
        # Cited only when its number is actually reported.
        fetcher.used.add("alphamissense")
    return found
