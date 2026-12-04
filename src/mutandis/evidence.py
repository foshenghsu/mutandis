"""Evidence tiers and per-axis confidence.

Everything this tool reports comes from evidence of very different quality: a
measured enzyme activity for the exact substitution, a curator's inference from a
homologue, a rule-based annotation nobody has looked at, and a model's log-odds.
Reporting one number over all of that hides the thing the user most needs to know,
so the design keeps the tier of the *best* supporting evidence visible next to every
claim, and never lets a weaker tier be averaged up by a stronger one on a different
axis.

Tiers come from UniProt's ECO evidence codes where the claim rests on an annotation,
which makes the grading reproducible rather than a judgement call.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field
from enum import Enum

__all__ = ["Tier", "tier_for_eco", "best_tier", "AxisConfidence", "describe_tier"]


class Tier(str, Enum):
    """Quality of the best evidence behind a claim, strongest first."""

    DIRECT = "direct"          # measured for this exact substitution, by a curator
    REPORTED = "reported"      # measured for this exact substitution, per a paper read by a model
    PREPRINT = "preprint"      # the same, from a paper nobody has refereed
    OBSERVED = "observed"      # seen in a population as this exact substitution
    EXPERIMENTAL = "experimental"  # measured for this protein, not this substitution
    STRUCTURAL = "structural"  # from an experimental structure
    INFERRED = "inferred"      # curator inference, or transfer from a homologue
    PREDICTED = "predicted"    # a model or a rule, with nothing measured behind it
    NONE = "none"              # nothing found

    @property
    def rank(self) -> int:
        order = [
            Tier.DIRECT, Tier.REPORTED, Tier.PREPRINT, Tier.OBSERVED, Tier.EXPERIMENTAL,
            Tier.STRUCTURAL, Tier.INFERRED, Tier.PREDICTED, Tier.NONE,
        ]
        return order.index(self)


_ECO_TIERS: dict[str, Tier] = {
    # Experimental evidence used in manual assertion.
    "ECO:0000269": Tier.EXPERIMENTAL,
    "ECO:0000314": Tier.EXPERIMENTAL,
    "ECO:0000315": Tier.EXPERIMENTAL,
    # Combinatorial evidence drawing on an experimental structure.
    "ECO:0007744": Tier.STRUCTURAL,
    "ECO:0007829": Tier.STRUCTURAL,
    "ECO:0000353": Tier.EXPERIMENTAL,
    # Curator inference, and transfer by sequence or structural similarity.
    "ECO:0000305": Tier.INFERRED,
    "ECO:0000250": Tier.INFERRED,
    "ECO:0000266": Tier.INFERRED,
    "ECO:0000312": Tier.INFERRED,
    # Rule-based and automatic assertions: nothing was measured or inspected.
    "ECO:0000255": Tier.PREDICTED,
    "ECO:0000256": Tier.PREDICTED,
    "ECO:0000259": Tier.PREDICTED,
    "ECO:0000213": Tier.PREDICTED,
    "ECO:0000313": Tier.PREDICTED,
    "ECO:0000322": Tier.PREDICTED,
    "ECO:0000323": Tier.PREDICTED,
}

_TIER_NOTES: dict[Tier, str] = {
    Tier.DIRECT: (
        "measured for this exact substitution in this protein. Treat as data, "
        "not prediction, but read the paper for the assay and the conditions"
    ),
    Tier.REPORTED: (
        "a paper says this exact substitution was made and measured. The sentence "
        "is quoted verbatim and the PMID is given, but a language model picked it "
        "out, not a curator. Read the quoted sentence before you rely on it"
    ),
    Tier.PREPRINT: (
        "a preprint says this exact substitution was made and measured. The "
        "sentence is quoted verbatim and the preprint is identified, but nobody "
        "has refereed it and a language model picked the sentence out. Ranked "
        "below a refereed paper for that reason and above nothing at all, because "
        "for some mutants it is the only published account there is"
    ),
    Tier.OBSERVED: (
        "this exact substitution is recorded in a population, often with a "
        "disease association. Strong evidence that the residue matters, and no "
        "evidence at all about the molecular mechanism"
    ),
    Tier.EXPERIMENTAL: (
        "experimentally established for this protein, but not for this "
        "substitution. The annotation is sound; the effect of changing it is not"
    ),
    Tier.STRUCTURAL: (
        "from an experimental structure. Reliable for geometry, silent on "
        "whether the change matters to function"
    ),
    Tier.INFERRED: (
        "a curator's inference, or carried across from a homologue. Correct more "
        "often than not, and the usual source of a confidently wrong answer"
    ),
    Tier.PREDICTED: (
        "produced by a rule or a model with nothing measured behind it. Useful "
        "for ranking candidates, not for concluding anything about one of them"
    ),
    Tier.NONE: "nothing was found. This is an absence of evidence, not evidence of absence",
}


def describe_tier(tier: Tier) -> str:
    return _TIER_NOTES[tier]


def tier_for_eco(code: str) -> Tier:
    """Grade one ECO code. Unknown codes are treated as predicted, never better."""
    return _ECO_TIERS.get(code.strip().upper(), Tier.PREDICTED)


def best_tier(codes: Iterable[str] | str | None) -> Tier:
    """The strongest tier among a set of ECO codes, or ``NONE`` for an empty set."""
    if not codes:
        return Tier.NONE
    items = [codes] if isinstance(codes, str) else list(codes)
    tiers = [tier_for_eco(c) for c in items]
    return min(tiers, key=lambda t: t.rank) if tiers else Tier.NONE


@dataclass(slots=True)
class AxisConfidence:
    """Confidence in one axis of the assessment, with its reasons attached.

    There is deliberately no overall score. The four questions the tool answers are
    supported by different evidence, and a single number would let a well-supported
    structural call carry an unsupported claim about protein-protein interactions.
    """

    axis: str
    tier: Tier
    reasons: list[str] = field(default_factory=list)
    caveats: list[str] = field(default_factory=list)

    @property
    def is_reportable(self) -> bool:
        """Whether there is enough behind this axis to say anything at all.

        A ``PREDICTED`` tier is reportable, with its caveat. ``NONE`` is not: the
        tool declines the axis instead of filling it with a number that would read
        as a finding.
        """
        return self.tier is not Tier.NONE

    def add(self, reason: str) -> None:
        self.reasons.append(reason)

    def warn(self, caveat: str) -> None:
        self.caveats.append(caveat)
