"""A retrieved stability number, and the published error bar that decides what it means.

The report used to say that a ddG in kcal/mol belongs to ThermoMPNN or FoldX and
stop there. ProtVar removes the reason to stop. EMBL-EBI ran FoldX v5.0's
BuildModel command over every possible substitution at every position of every
human AlphaFold model and serves the result per position, so the number is
retrieved rather than computed here and no copy of FoldX is involved in running
this tool. They cut the structures first, removing regions whose mean pLDDT fell
below 50 over a ten-residue window, which is why some positions have no number
at all.

What makes the number usable is that FoldX's own accuracy is published. Across
1030 mutants the force field correlates 0.83 with measured stability at a
standard deviation of 0.81 kcal/mol, and that figure is the only threshold held
here: a ddG inside it is not distinguishable from no change, and the report says
so rather than calling a 0.4 kcal/mol shift mildly destabilising. Anything
larger is stated in multiples of the same figure, which leaves the confidence
visible instead of hiding it in a cutoff somebody invented.

Two things disqualify the number even when the service returns one. A position
whose pLDDT is below 70 has no dependable local geometry, and a ddG is a
function of geometry, so it inherits that. And a position the disorder sources
place in a disordered region has no single fold whose free energy could change.
In both cases the number is printed and no structural call is made from it.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from mutandis.net import Fetcher
from mutandis.notation import Substitution

# One definition of what "human" means, shared with the other ProtVar-backed
# module rather than written twice and left to drift.
from mutandis.pathogenicity import HUMAN_TAXON

__all__ = [
    "FOLDX_SD",
    "MODEL_TOLERANCE",
    "Stability",
    "TRIM_PLDDT",
    "assess_stability",
    "build",
    "fetch_ddg",
]

FOLDX_API = "https://www.ebi.ac.uk/ProtVar/api/prediction/foldx"

#: FoldX's published standard deviation against measured stability, in kcal/mol
#: (Guerois, Nielsen & Serrano 2002, over 1030 mutants). Used as the threshold
#: for saying anything at all, so that the tool's one stability call rests on the
#: force field's own stated accuracy rather than on a convention of its own.
FOLDX_SD = 0.81

#: ProtVar cut every region whose mean pLDDT fell below this over a ten-residue
#: window before running FoldX, so an absent number is often that rather than a
#: failure. Quoted when explaining a gap.
TRIM_PLDDT = 50.0

#: ProtVar precomputed its ddG values once, and AlphaFold DB has moved on since.
#: Where its pLDDT for the position and the fetched model's disagree by more than
#: this, the number was computed on a different structure than the one the report
#: describes, and that is said rather than smoothed over.
MODEL_TOLERANCE = 5.0


@dataclass(frozen=True, slots=True)
class Stability:
    """One FoldX ddG for one substitution, with what qualifies it."""

    ddg: float | None = None
    #: pLDDT at the position as ProtVar reports it, kept for the cross-check
    #: against the model this run actually fetched.
    plddt: float | None = None
    fragments: int = 0
    #: Set when ProtVar's pLDDT and the fetched model's disagree beyond the
    #: tolerance above.
    model_drift: str = ""
    skipped: str = ""

    @property
    def ran(self) -> bool:
        return not self.skipped

    @property
    def found(self) -> bool:
        return self.ddg is not None

    @property
    def inside_error(self) -> bool:
        """True when the number is smaller than FoldX's own standard deviation."""
        return self.ddg is not None and abs(self.ddg) <= FOLDX_SD

    @property
    def multiples(self) -> float:
        """How many standard deviations the number is, for stating magnitude."""
        return 0.0 if self.ddg is None else abs(self.ddg) / FOLDX_SD

    @property
    def direction(self) -> str:
        """``destabilising``, ``stabilising``, or empty inside the error."""
        if self.ddg is None or self.inside_error:
            return ""
        return "destabilising" if self.ddg > 0 else "stabilising"


def fetch_ddg(accession: str, pos: int, mt: str, fetcher: Fetcher) -> Any:
    """One request for one position and one mutant residue."""
    url = f"{FOLDX_API}/{accession}/{pos}?variantAA={mt}"
    return fetcher.json(url, source="protvar")


def build(raw: Any, sub: Substitution, model_plddt: float | None = None) -> Stability:
    """Read the ddG out of a ProtVar FoldX response, and check it against our model."""
    if not isinstance(raw, list):
        return Stability(
            skipped="ProtVar returned something other than a list of predictions"
        )
    entry = next((item for item in raw if isinstance(item, dict)), None)
    if entry is None:
        return Stability(
            skipped=(
                f"ProtVar holds no FoldX prediction for {sub.wt}{sub.pos}{sub.mt}. "
                f"Regions whose mean pLDDT fell below {TRIM_PLDDT:.0f} over a "
                "ten-residue window were cut before the calculation, so a "
                "disordered position often has none"
            )
        )

    value = entry.get("foldxDdg")
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return Stability(skipped="the FoldX entry carried no usable ddG")

    wt = str(entry.get("wildType", "") or "")
    if wt and wt != sub.wt:
        # The position was mapped to a different residue than the sequence this
        # run is working from, which makes the number about another substitution.
        return Stability(
            skipped=(
                f"ProtVar's prediction at position {sub.pos} is for {wt}, not "
                f"{sub.wt}, so it is not this substitution"
            )
        )

    served = entry.get("plddt")
    plddt = float(served) if isinstance(served, (int, float)) else None
    drift = ""
    if (
        plddt is not None
        and model_plddt is not None
        and abs(plddt - model_plddt) > MODEL_TOLERANCE
    ):
        drift = (
            f"ProtVar computed this on a model with pLDDT {plddt:.0f} at the "
            f"position, and the model fetched for this report has {model_plddt:.0f}. "
            "The structures differ, so the number describes a slightly different "
            "one than the geometry above"
        )

    fragments = entry.get("numFragments")
    return Stability(
        ddg=float(value),
        plddt=plddt,
        fragments=int(fragments) if isinstance(fragments, int) else 0,
        model_drift=drift,
    )


def assess_stability(
    accession: str,
    taxon_id: int,
    sub: Substitution,
    fetcher: Fetcher,
    model_plddt: float | None = None,
) -> Stability:
    """The retrieved ddG for this substitution, or a stated reason there is none."""
    if sub.is_synonymous:
        return Stability(
            skipped=(
                "the residue does not change, so there is no stability change to "
                "predict"
            )
        )
    if sub.is_nonsense:
        return Stability(
            skipped=(
                "FoldX substitutes one residue for another, and a stop codon "
                "removes the rest of the chain instead"
            )
        )
    if taxon_id != HUMAN_TAXON:
        return Stability(
            skipped=(
                "ProtVar precomputed FoldX over the human AlphaFold models, and "
                f"this entry is from taxon {taxon_id}"
            )
        )

    found = build(fetch_ddg(accession, sub.pos, sub.mt, fetcher), sub, model_plddt)
    if found.found:
        # Cited only when its number is actually reported.
        fetcher.used.add("foldx")
    return found
