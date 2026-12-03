"""What is known about a residue that sits in a disordered region.

The rest of this package is at its weakest here, and in the direction that
misleads. Conservation reports high entropy for a disordered position, which reads
as "the family tolerates changes here" when it often means only "this region
evolves quickly". Structure declines outright, because pLDDT below 70 makes the
local geometry unusable. So without this module the tool is quietest about roughly
a third of the human proteome.

Three things are asked here, and they are deliberately different from each other:

1. **Is the residue inside the part of the disorder that binds something, and to
   whom?** Curated linear interacting peptides from MobiDB, which merges DisProt,
   ELM, DIBS, IDEAL, MFIB, LMPID and MoMAP. Each region keeps the name of the
   resource that curated it, because they are not on the same licence: ELM is
   non-commercial and the rest are not, and a reader deciding whether they may use
   a claim needs to know which one it came from.

2. **Does the substitution move the chemistry the region runs on?** MobiDB says
   what kind of region it is - charge-driven, proline-driven, net-positive. The
   arithmetic that says whether this particular swap moves it is computed here from
   the sequence, and printed, because a rule a reader cannot see is a rule they
   cannot disagree with.

3. **Does it make or break a switch?** A modification site inside disorder is
   regulatory rather than structural, and UniProt names the enzyme. That part is
   read from records the package already retrieves, not from here.

The binding mode decides how to read the first answer. A region that folds when it
binds behaves locally like a domain, where a particular residue can matter. A region
that stays disordered while bound is the opposite, and a single substitution there
is far more likely to be absorbed.

What this module will not do: score pathogenicity, estimate a free-energy change, or
claim anything about phase separation. General variant-effect predictors are known
to lose sensitivity in disorder and the methods that beat them are preprints;
competing with them is not the job, and a number invented here would be worse than
the silence it replaced.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from mutandis.net import Fetcher, FetchError
from mutandis.notation import Substitution

__all__ = [
    "MOBIDB_API",
    "Region",
    "BindingElement",
    "Flavour",
    "Chemistry",
    "Disorder",
    "fetch_disorder",
    "assess_disorder",
    "build",
    "chemistry_of",
    "FLAVOURS",
]

MOBIDB_API = "https://mobidb.org/api/download"

#: Residues carrying a formal charge at physiological pH. Histidine is left out: it
#: titrates near 7 and counting it either way would make the charge arithmetic look
#: more certain than it is.
_POSITIVE = frozenset("KR")
_NEGATIVE = frozenset("DE")
_AROMATIC = frozenset("FWY")

#: How far either side of the residue to measure when it is disordered but inside no
#: annotated region. Short enough to stay local, long enough that one substitution
#: does not dominate the fractions.
_WINDOW = 15

#: MobiDB's sub-feature keys, and what each one means for a substitution. The text is
#: what gets printed, so it says what the chemistry depends on rather than naming the
#: biophysical class and leaving the reader to look it up.
FLAVOURS: dict[str, tuple[str, str]] = {
    "prediction-polyampholyte-mobidb_lite_sub": (
        "polyampholyte",
        "its behaviour depends on how positive and negative charges are mixed along "
        "the sequence, so changing a charged residue changes the thing it runs on",
    ),
    "prediction-positive_polyelectrolyte-mobidb_lite_sub": (
        "net positive",
        "it carries a strong net positive charge, which is usually how it finds a "
        "nucleic acid or an acidic partner",
    ),
    "prediction-negative_polyelectrolyte-mobidb_lite_sub": (
        "net negative",
        "it carries a strong net negative charge",
    ),
    "prediction-proline_rich-mobidb_lite_sub": (
        "proline-rich",
        "proline content is what keeps it extended, and prolines are also what SH3 "
        "and WW domains read",
    ),
    "prediction-extended-mobidb_lite_sub": (
        "extended",
        "it is predicted to stay extended rather than collapse",
    ),
    "prediction-low_complexity-seg": (
        "low complexity",
        "it is built from few residue types, so identity at one position carries "
        "little information",
    ),
}

#: Curated binding-region keys worth reading, mapped to the resource that curated
#: them. MobiDB's own "-merge" and "-priority" roll-ups are skipped on purpose: they
#: drop the attribution, and attribution is what decides whether a commercial user
#: may rely on the region.
_CURATED_LIP = {
    "curated-lip-disprot": "DisProt",
    "curated-lip-elm": "ELM",
    "curated-lip-dibs": "DIBS",
    "curated-lip-ideal": "IDEAL",
    "curated-lip-mfib": "MFIB",
    "curated-lip-lmpid": "LMPID",
    "curated-lip-momap": "MoMAP",
}

#: Resources among the above whose terms are non-commercial. Named in the report
#: beside any region that came from them.
_NON_COMMERCIAL = frozenset({"ELM"})


@dataclass(frozen=True, slots=True)
class Region:
    start: int
    end: int

    def covers(self, pos: int) -> bool:
        return self.start <= pos <= self.end

    def __str__(self) -> str:
        return f"{self.start}-{self.end}"

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True, slots=True)
class BindingElement:
    """A stretch of disorder that binds something."""

    region: Region
    #: The curating resources, or empty when only a predictor says so.
    curated_by: tuple[str, ...]
    predicted_by: str = ""

    @property
    def is_curated(self) -> bool:
        return bool(self.curated_by)

    @property
    def restricted_sources(self) -> tuple[str, ...]:
        return tuple(s for s in self.curated_by if s in _NON_COMMERCIAL)


@dataclass(frozen=True, slots=True)
class Flavour:
    kind: str
    because: str
    region: Region


@dataclass(frozen=True, slots=True)
class Chemistry:
    """What the substitution does to the bulk chemistry of the region it sits in.

    Every number here is counted from the sequence, over ``window``. The point is
    not the size of the change - one residue in forty is always a small fraction -
    but whether the residue that changed is one of the few carrying the property the
    region depends on.
    """

    window: Region
    positive_before: int
    positive_after: int
    negative_before: int
    negative_after: int
    proline_before: int
    proline_after: int
    aromatic_before: int
    aromatic_after: int

    @property
    def length(self) -> int:
        return self.window.length

    @property
    def net_before(self) -> int:
        return self.positive_before - self.negative_before

    @property
    def net_after(self) -> int:
        return self.positive_after - self.negative_after

    @property
    def charged_before(self) -> int:
        return self.positive_before + self.negative_before

    @property
    def charged_after(self) -> int:
        return self.positive_after + self.negative_after

    @property
    def ncpr_before(self) -> float:
        return self.net_before / self.length

    @property
    def ncpr_after(self) -> float:
        return self.net_after / self.length

    @property
    def charge_moved(self) -> bool:
        return self.net_before != self.net_after

    @property
    def is_charge_reversal(self) -> bool:
        """A charge replaced by the opposite charge, the largest single-residue move."""
        return (
            self.positive_before > self.positive_after
            and self.negative_after > self.negative_before
        ) or (
            self.negative_before > self.negative_after
            and self.positive_after > self.positive_before
        )


@dataclass(slots=True)
class Disorder:
    """Everything the disorder sources say about one position."""

    curated: tuple[Region, ...] = ()
    predicted: tuple[Region, ...] = ()
    binding: tuple[BindingElement, ...] = ()
    folds_on_binding: tuple[Region, ...] = ()
    stays_disordered: tuple[Region, ...] = ()
    flavours: tuple[Flavour, ...] = ()
    chemistry: Chemistry | None = None
    skipped: str = ""
    sources_read: tuple[str, ...] = field(default_factory=tuple)

    @property
    def ran(self) -> bool:
        return not self.skipped

    @property
    def curated_here(self) -> Region | None:
        return next((r for r in self.curated), None)

    @property
    def predicted_here(self) -> Region | None:
        return next((r for r in self.predicted), None)

    @property
    def in_disorder(self) -> bool:
        return bool(self.curated or self.predicted)

    @property
    def basis(self) -> str:
        """``curated``, ``predicted`` or ``""``: how we know it is disordered."""
        if self.curated:
            return "curated"
        if self.predicted:
            return "predicted"
        return ""

    @property
    def region(self) -> Region | None:
        """The region to talk about: the curated one when there is one."""
        return self.curated_here or self.predicted_here

    @property
    def curated_binding(self) -> tuple[BindingElement, ...]:
        return tuple(b for b in self.binding if b.is_curated)

    @property
    def mode(self) -> str:
        """How the region behaves when bound, where that is known."""
        if self.folds_on_binding:
            return "folds on binding"
        if self.stays_disordered:
            return "stays disordered while bound"
        return ""


def fetch_disorder(accession: str, fetcher: Fetcher) -> dict[str, Any]:
    """One request. MobiDB returns every annotation it holds for the accession."""
    url = f"{MOBIDB_API}?acc={accession}&format=json"
    raw = fetcher.json(url, source="mobidb")
    if not isinstance(raw, dict):
        raise FetchError(f"MobiDB returned no record for {accession}")
    return raw


def _regions(raw: dict[str, Any], key: str) -> list[Region]:
    """Read one annotation's regions.

    MobiDB gives ``{"regions": [[start, end], ...]}``, and some entries carry a third
    element describing the region, which is ignored here.
    """
    block = raw.get(key)
    if not isinstance(block, dict):
        return []
    out: list[Region] = []
    for item in block.get("regions", []):
        if isinstance(item, list) and len(item) >= 2:
            try:
                out.append(Region(int(item[0]), int(item[1])))
            except (TypeError, ValueError):
                continue
    return out


def _covering(raw: dict[str, Any], key: str, pos: int) -> tuple[Region, ...]:
    return tuple(r for r in _regions(raw, key) if r.covers(pos))


def chemistry_of(sequence: str, sub: Substitution, region: Region | None) -> Chemistry | None:
    """Count the properties of the region, with and without the substitution.

    The window is the annotated region when there is one, because that is the unit
    the annotation is about. Otherwise it is a fixed span either side of the residue,
    which keeps the statement local without pretending to a boundary nobody drew.
    """
    if sub.mt == "*" or not sequence:
        return None
    if region is not None:
        start, end = region.start, region.end
    else:
        start, end = sub.pos - _WINDOW, sub.pos + _WINDOW
    start = max(1, start)
    end = min(len(sequence), end)
    if end < start or not (start <= sub.pos <= end):
        return None

    before = sequence[start - 1 : end]
    offset = sub.pos - start
    after = before[:offset] + sub.mt + before[offset + 1 :]

    def count(text: str, group: frozenset[str]) -> int:
        return sum(1 for c in text if c in group)

    return Chemistry(
        window=Region(start, end),
        positive_before=count(before, _POSITIVE),
        positive_after=count(after, _POSITIVE),
        negative_before=count(before, _NEGATIVE),
        negative_after=count(after, _NEGATIVE),
        proline_before=before.count("P"),
        proline_after=after.count("P"),
        aromatic_before=count(before, _AROMATIC),
        aromatic_after=count(after, _AROMATIC),
    )


def build(raw: dict[str, Any], sequence: str, sub: Substitution) -> Disorder:
    """Turn one MobiDB record into what can be said about this position.

    Everything is filtered to regions covering the residue. A region elsewhere in the
    protein is someone else's problem, and listing it would pad the report with
    annotations that do not bear on the substitution being assessed.
    """
    pos = sub.pos
    curated = _covering(raw, "curated-disorder-priority", pos)
    predicted = _covering(raw, "prediction-disorder-mobidb_lite", pos)

    by_region: dict[Region, list[str]] = {}
    for key, resource in _CURATED_LIP.items():
        for region in _regions(raw, key):
            if region.covers(pos):
                by_region.setdefault(region, []).append(resource)
    binding = [
        BindingElement(region=region, curated_by=tuple(sorted(names)))
        for region, names in sorted(by_region.items(), key=lambda kv: kv[0].start)
    ]
    if not binding:
        binding = [
            BindingElement(region=region, curated_by=(), predicted_by="ANCHOR")
            for region in _covering(raw, "prediction-lip-anchor", pos)
        ]

    flavours = [
        Flavour(kind=name, because=why, region=region)
        for key, (name, why) in FLAVOURS.items()
        for region in _covering(raw, key, pos)
    ]

    # Chemistry is only reported for a position that is actually disordered. The
    # same arithmetic over an ordered position would be true and irrelevant: there
    # the fold, not the bulk composition, is what the residue answers to.
    region_for_chemistry = (curated or predicted or (None,))[0]
    in_disorder = bool(curated or predicted)
    return Disorder(
        curated=curated,
        predicted=predicted,
        binding=tuple(binding),
        folds_on_binding=_covering(
            raw, "derived-binding_mode_disorder_to_order-priority", pos
        ),
        stays_disordered=_covering(
            raw, "derived-binding_mode_disorder_to_disorder-priority", pos
        ),
        flavours=tuple(flavours),
        chemistry=(
            chemistry_of(sequence, sub, region_for_chemistry) if in_disorder else None
        ),
        sources_read=("MobiDB",),
    )


def assess_disorder(
    accession: str, sequence: str, sub: Substitution, fetcher: Fetcher
) -> Disorder:
    """Retrieve and interpret, turning an unreachable source into a stated gap."""
    try:
        raw = fetch_disorder(accession, fetcher)
    except FetchError as exc:
        return Disorder(skipped=f"MobiDB could not be read: {exc}")
    return build(raw, sequence, sub)
