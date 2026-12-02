"""UniProtKB retrieval and feature extraction.

UniProt is the spine of the tool: it supplies the canonical sequence that every
position is verified against, the functional annotations that say whether a residue
matters, and the ``MUTAGEN`` records that are the single best source of evidence
when they happen to exist.

The parsing here is shaped by a coverage test over thirteen proteins (SCOPING.md
section 14), which found three things worth encoding rather than assuming:

* Coverage is idiosyncratic, not systematic. Three bacterial type III secretion
  proteins and FUS have no ``MUTAGEN`` features at all. So the field is a shortcut
  when it is there, never a gate, and the literature path always runs.
* A ``MUTAGEN`` description may be conditional. MAPT and APP carry records whose
  effect holds only "when associated with" a second change. Reading one of those as
  the effect of a single substitution is simply wrong, so they are separated out.
* 14 of MAPT's 14 records carry no PubMed id. An annotation with no citation cannot
  be checked, so it is graded down and marked.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any

from mutandis.evidence import Tier, best_tier
from mutandis.net import Fetcher, NotFound

__all__ = [
    "Protein",
    "Feature",
    "Mutagenesis",
    "Variant",
    "InteractionRegion",
    "INTERACTION_FEATURE_TYPES",
    "NARROW_REGION",
    "fetch_protein",
    "ACCESSION_RE",
]

REST = "https://rest.uniprot.org/uniprotkb"

#: UniProt accession syntax, from https://www.uniprot.org/help/accession_numbers
ACCESSION_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})"
    r"(?:-\d+)?$"
)

#: Feature types that say something about whether a residue matters to function.
#: Ordered roughly by how directly they bear on it.
FUNCTIONAL_TYPES = (
    "Active site",
    "Binding site",
    "Site",
    "Modified residue",
    "Glycosylation",
    "Disulfide bond",
    "Cross-link",
    "Lipidation",
)

STRUCTURAL_TYPES = ("Beta strand", "Helix", "Turn")

REGION_TYPES = (
    "Domain",
    "Region",
    "Motif",
    "Repeat",
    "Zinc finger",
    "DNA binding",
    "Coiled coil",
    "Compositional bias",
    "Transmembrane",
    "Signal",
    "Propeptide",
    "Transit peptide",
)

#: Phrases UniProt curators use when an effect holds only alongside another change.
#: A record matching one of these is not evidence about a single substitution.
_CONDITIONAL = re.compile(
    r"when associated with|in association with|in combination with|"
    r"in the presence of|together with|and in | double mutant| triple mutant",
    re.I,
)

#: Feature types that can carry an interaction annotation on the protein itself.
#: Mutagenesis and Natural variant are deliberately absent: those describe what
#: happens when a residue is changed, not which part of the surface is involved,
#: and scanning them for interaction prose produces false positives. Carbonic
#: anhydrase is the case that proves it — every apparent hit there is a mutagenesis
#: record matching "when associated with", which refers to a second mutation.
INTERACTION_FEATURE_TYPES = (
    "Region",
    "Motif",
    "Site",
    "Binding site",
    "Coiled coil",
    "Cross-link",
    "DNA binding",
    "Zinc finger",
    "Domain",
    "Repeat",
)

#: Types that imply partner involvement whatever the description says. A coiled
#: coil mediates an interaction by definition, and a cross-link is a covalent bond
#: to something.
_INHERENTLY_INTERACTING = ("Coiled coil", "Cross-link")

#: Prose that names a partner. Stricter than the effect-detecting pattern below:
#: it must look like an annotation about what this region binds.
_INTERACTION_REGION = re.compile(
    r"interact\w*\s+with|binding\s+to|binds\s+to|required\s+for\s+(?:the\s+)?"
    r"(?:interaction|binding|association)|homodimer|heterodimer|"
    r"\bdimeri[sz]ation|oligomeri[sz]ation|tetrameri[sz]ation|"
    r"complex\s+(?:formation|with)|subunit\s+interaction",
    re.I,
)

#: The partner name itself, where the curator wrote one in a recognisable form.
#: Gene symbols and protein names only; anything else is left unparsed so the
#: description stands on its own.
_PARTNER = re.compile(
    r"(?:interaction|interacts|binding|binds|complex)\s+(?:with|to)\s+"
    r"(?:the\s+)?([A-Za-z0-9][A-Za-z0-9_./-]{1,24})",
    re.I,
)

#: Cross-link descriptions name the partner differently: "interchain with G-Cter in
#: SUMO2" rather than "interaction with SUMO2".
_PARTNER_INTERCHAIN = re.compile(r"interchain with [^)]*?\bin ([A-Za-z0-9][A-Za-z0-9_.-]{1,24})", re.I)

#: An annotated region this wide is a mapped requirement, not an interface. The
#: cut-off is a convention, stated wherever it is used.
NARROW_REGION = 30

#: Prose that indicates an effect on a binding partner rather than on the fold or
#: the active site. Matched against curator descriptions only, never against
#: anything this tool generates.
_INTERACTION_PROSE = re.compile(
    r"interact|binding to|complex with|dimeri[sz]|oligomeri[sz]|"
    r"association with|recruit|heterodimer|homodimer",
    re.I,
)

_ABOLISH = re.compile(r"abolish|abrogat|eliminat|loss of|loses|no longer|inactiv|"
                      r"complete(?:ly)? (?:loss|los)|prevents", re.I)
_REDUCE = re.compile(r"reduc|decreas|impair|diminish|lower|partial|weaken|"
                     r"\b\d+(?:\.\d+)?-fold (?:reduction|decrease|lower)", re.I)
_INCREASE = re.compile(r"increas|enhanc|gain of|higher|activat|stimulat|"
                       r"constitutively active", re.I)
#: Negations are tested before the direction words, because a negated reduction is
#: not a reduction. Getting this the wrong way round reports the opposite of what
#: the curator wrote, which is the worst failure mode in the module.
_NO_EFFECT = re.compile(
    r"\bno (?:significant |detectable |measurable |appreciable |marked )?"
    r"(?:effect|change|difference|reduction|decrease|increase|loss|"
    r"impairment|alteration|influence)|"
    r"does not (?:affect|alter|change|reduce|increase|abolish|impair)|"
    r"unaffected|without (?:any )?effect",
    re.I,
)


@dataclass(frozen=True, slots=True)
class Feature:
    """One UniProt sequence feature, flattened."""

    type: str
    start: int
    end: int
    description: str
    eco: tuple[str, ...]
    pubmed: tuple[str, ...]
    ligand: str = ""
    ligand_id: str = ""

    @property
    def tier(self) -> Tier:
        return best_tier(self.eco)

    @property
    def is_single_residue(self) -> bool:
        return self.start == self.end

    def covers(self, pos: int) -> bool:
        return self.start <= pos <= self.end

    def label(self) -> str:
        where = f"{self.start}" if self.is_single_residue else f"{self.start}-{self.end}"
        bits = [f"{self.type} {where}"]
        if self.ligand:
            bits.append(f"ligand {self.ligand}" + (f" ({self.ligand_id})" if self.ligand_id else ""))
        if self.description:
            bits.append(self.description)
        return "; ".join(bits)


@dataclass(frozen=True, slots=True)
class InteractionRegion:
    """A stretch of this protein annotated as involved in binding something.

    The distinction that matters most here is width. UniProt's "Interaction with
    HIPK1" on residues 100-370 of TP53 comes from truncation and deletion
    experiments: it says the protein needs that stretch to bind HIPK1, not that
    every residue in it touches HIPK1. A thirty-residue region is plausibly an
    interface; a 270-residue one is a mapped requirement. :attr:`is_narrow` makes
    the difference explicit so the report never implies the stronger reading.
    """

    type: str
    start: int
    end: int
    description: str
    partner: str
    eco: tuple[str, ...]
    pubmed: tuple[str, ...]

    @property
    def width(self) -> int:
        return self.end - self.start + 1

    @property
    def is_narrow(self) -> bool:
        """Narrow enough that the residues in it may genuinely form the contact."""
        return self.width <= NARROW_REGION

    @property
    def tier(self) -> Tier:
        return best_tier(self.eco)

    def covers(self, pos: int) -> bool:
        return self.start <= pos <= self.end

    def span(self) -> str:
        return str(self.start) if self.start == self.end else f"{self.start}-{self.end}"

    def label(self) -> str:
        bits = [f"{self.type} {self.span()}"]
        if self.description:
            bits.append(self.description)
        return "; ".join(bits)


@dataclass(frozen=True, slots=True)
class Variant:
    """A ``Natural variant`` record: a substitution observed in a population.

    Kept separate from :class:`Mutagenesis` because the two answer different
    questions. A mutagenesis record says what happened when someone made the
    change on purpose and assayed it. A variant record says the change exists in
    people, and sometimes that it co-segregates with a disease. Disease
    association is not a measured molecular effect, and conflating the two would
    let a genetic observation masquerade as an enzymology result.
    """

    position: int
    original: str
    alternatives: tuple[str, ...]
    description: str
    eco: tuple[str, ...]
    pubmed: tuple[str, ...]
    dbsnp: tuple[str, ...]

    @property
    def tier(self) -> Tier:
        """A cited variant is ``OBSERVED``; an uncited one is ``INFERRED``.

        It is never ``EXPERIMENTAL``, whatever ECO codes the record carries. The
        experiments behind a variant record established that people carry the
        change, not what the change does to the protein.
        """
        if not self.pubmed:
            return Tier.INFERRED
        return Tier.OBSERVED

    @property
    def mentions_interaction(self) -> bool:
        """Whether the curator's note says something about a binding partner.

        This is the one case where a variant record speaks directly to the
        interaction axis, and it is worth catching: UniProt descriptions such as
        "reduces interaction with ZNF385A" are measured molecular effects that no
        interface predictor would have to guess at.
        """
        return bool(_INTERACTION_PROSE.search(self.description))

    def matches(self, pos: int, mt: str) -> bool:
        return self.position == pos and mt in self.alternatives

    def label(self) -> str:
        alt = "/".join(self.alternatives) or "?"
        refs = [f"PMID:{p}" for p in self.pubmed] + list(self.dbsnp)
        suffix = f" [{', '.join(refs)}]" if refs else ""
        return f"{self.original or '?'}{self.position}{alt} - {self.description}{suffix}"


@dataclass(frozen=True, slots=True)
class Mutagenesis:
    """A ``MUTAGEN`` record, with the things that make it usable or not.

    ``applies_to`` is the set of positions the record changes. A record covering
    more than one position describes a combined mutant, so it is not evidence about
    any single substitution in it.
    """

    start: int
    end: int
    original: str
    alternatives: tuple[str, ...]
    description: str
    eco: tuple[str, ...]
    pubmed: tuple[str, ...]

    @property
    def is_single(self) -> bool:
        return self.start == self.end and len(self.original) <= 1

    @property
    def is_conditional(self) -> bool:
        return bool(_CONDITIONAL.search(self.description))

    @property
    def has_citation(self) -> bool:
        return bool(self.pubmed)

    @property
    def tier(self) -> Tier:
        tier = best_tier(self.eco)
        # An annotation nobody can check should not sit at the top tier, however it
        # is coded. MAPT's records are the case that forced this.
        if tier is Tier.EXPERIMENTAL and not self.has_citation:
            return Tier.INFERRED
        return tier

    @property
    def mentions_interaction(self) -> bool:
        return bool(_INTERACTION_PROSE.search(self.description))

    @property
    def direction(self) -> str:
        """A coarse reading of the curator's prose.

        Deliberately coarse. The description is free text written for a human, and
        anything finer than these five buckets would be over-reading it. The prose
        itself is always shown alongside, so the reader can disagree.
        """
        text = self.description
        if _NO_EFFECT.search(text):
            return "no measurable effect"
        if _ABOLISH.search(text):
            return "abolishes or inactivates"
        if _INCREASE.search(text) and not _REDUCE.search(text):
            return "increases or gains activity"
        if _REDUCE.search(text):
            return "reduces"
        return "unclear from the annotation"

    def matches(self, pos: int, mt: str) -> bool:
        """True when this record is about exactly this substitution."""
        return self.is_single and self.start == pos and mt in self.alternatives

    def label(self) -> str:
        where = f"{self.start}" if self.start == self.end else f"{self.start}-{self.end}"
        alt = "/".join(self.alternatives) or "?"
        cite = ", ".join(f"PMID:{p}" for p in self.pubmed) or "no citation"
        return f"{self.original or '?'}{where}{alt} - {self.description} [{cite}]"


@dataclass(slots=True)
class Protein:
    accession: str
    entry_name: str
    protein_name: str
    gene: str
    organism: str
    taxon_id: int
    sequence: str
    sequence_version: int
    sequence_crc64: str
    reviewed: bool
    features: list[Feature] = field(default_factory=list)
    mutagenesis: list[Mutagenesis] = field(default_factory=list)
    variants: list[Variant] = field(default_factory=list)
    ec_numbers: list[str] = field(default_factory=list)
    subunit: str = ""
    subunit_pubmed: tuple[str, ...] = ()

    @property
    def canonical_key(self) -> str:
        """A key that pins the exact sequence a result was computed against.

        Accession alone is not enough: UniProt revises sequences, and a position
        that meant one residue last year can mean another now. The CRC64 checksum
        makes a stale report detectable instead of quietly wrong.
        """
        return f"{self.accession}.{self.sequence_version}:{self.sequence_crc64}"

    def at(self, pos: int, types: tuple[str, ...] | None = None) -> list[Feature]:
        return [
            f for f in self.features
            if f.covers(pos) and (types is None or f.type in types)
        ]

    def functional_sites(self) -> list[Feature]:
        """Single-residue functional sites, used as the reference set for distance."""
        return [
            f for f in self.features
            if f.type in ("Active site", "Binding site") and f.is_single_residue
        ]

    def site_groups(self) -> dict[str, list[Feature]]:
        """Functional sites grouped by what they act on.

        A catalytic zinc held by three histidines is annotated as three separate
        ``Binding site`` features. Read one at a time they look like three
        unrelated facts; grouped, they say the thing that matters, which is that
        the residue is one of several holding the same ligand. Grouping is the
        cheapest synthesis in the whole tool and it changes how a report reads.
        """
        groups: dict[str, list[Feature]] = {}
        for f in self.features:
            if f.type not in ("Active site", "Binding site"):
                continue
            key = f.ligand_id or f.ligand or f.description or f.type
            groups.setdefault(key, []).append(f)
        return groups

    def site_group_for(self, pos: int) -> tuple[str, list[Feature]] | None:
        """The group of co-acting sites this position belongs to, if any."""
        for key, members in self.site_groups().items():
            if any(f.covers(pos) for f in members):
                return key, members
        return None

    def mutagenesis_at(self, pos: int) -> list[Mutagenesis]:
        return [m for m in self.mutagenesis if m.start <= pos <= m.end]

    def interaction_regions(self) -> list[InteractionRegion]:
        """Every annotated part of this protein involved in binding a partner.

        Narrowest first, because a narrow region is the more informative one and
        the reader should meet it before a domain-sized requirement.
        """
        found: list[InteractionRegion] = []
        for f in self.features:
            if f.type not in INTERACTION_FEATURE_TYPES:
                continue
            inherent = f.type in _INHERENTLY_INTERACTING
            # A binding site with no ligand named is a contact with something that
            # is not a small molecule, which in practice means a protein.
            protein_binding_site = f.type == "Binding site" and not f.ligand
            if not (
                inherent
                or protein_binding_site
                or _INTERACTION_REGION.search(f.description)
            ):
                continue
            match = _PARTNER.search(f.description) or _PARTNER_INTERCHAIN.search(
                f.description
            )
            found.append(
                InteractionRegion(
                    type=f.type,
                    start=f.start,
                    end=f.end,
                    description=f.description,
                    partner=match.group(1) if match else "",
                    eco=f.eco,
                    pubmed=f.pubmed,
                )
            )
        return sorted(found, key=lambda r: (r.width, r.start))

    def variants_at(self, pos: int) -> list[Variant]:
        return [v for v in self.variants if v.position == pos]


def _evidences(raw: dict[str, Any]) -> tuple[tuple[str, ...], tuple[str, ...]]:
    eco: list[str] = []
    pubmed: list[str] = []
    for ev in raw.get("evidences") or ():
        if code := ev.get("evidenceCode"):
            eco.append(code)
        if ev.get("source") in ("PubMed", "Pubmed") and ev.get("id"):
            pubmed.append(str(ev["id"]))
    return tuple(eco), tuple(dict.fromkeys(pubmed))


def _position(location: dict[str, Any], which: str) -> int | None:
    value = (location.get(which) or {}).get("value")
    return int(value) if isinstance(value, int) else None


def _parse_feature(raw: dict[str, Any]) -> Feature | None:
    location = raw.get("location") or {}
    start = _position(location, "start")
    end = _position(location, "end")
    if start is None or end is None:
        # Fuzzy or unknown endpoints. Keeping these would put a feature at a
        # position it may not occupy, so they are dropped.
        return None
    eco, pubmed = _evidences(raw)
    ligand = raw.get("ligand") or {}
    return Feature(
        type=str(raw.get("type", "")),
        start=start,
        end=end,
        description=str(raw.get("description") or ""),
        eco=eco,
        pubmed=pubmed,
        ligand=str(ligand.get("name") or ""),
        ligand_id=str(ligand.get("id") or ""),
    )


def _parse_mutagenesis(raw: dict[str, Any]) -> Mutagenesis | None:
    location = raw.get("location") or {}
    start = _position(location, "start")
    end = _position(location, "end")
    if start is None or end is None:
        return None
    eco, pubmed = _evidences(raw)
    alt = raw.get("alternativeSequence") or {}
    alternatives = tuple(
        str(a) for a in (alt.get("alternativeSequences") or ()) if a
    )
    return Mutagenesis(
        start=start,
        end=end,
        original=str(alt.get("originalSequence") or ""),
        alternatives=alternatives,
        description=str(raw.get("description") or ""),
        eco=eco,
        pubmed=pubmed,
    )


def _parse_variant(raw: dict[str, Any]) -> Variant | None:
    location = raw.get("location") or {}
    start = _position(location, "start")
    end = _position(location, "end")
    if start is None or start != end:
        # Multi-residue natural variants are not single substitutions.
        return None
    eco, pubmed = _evidences(raw)
    alt = raw.get("alternativeSequence") or {}
    dbsnp = tuple(
        str(x.get("id"))
        for x in (raw.get("featureCrossReferences") or ())
        if x.get("database") == "dbSNP" and x.get("id")
    )
    return Variant(
        position=start,
        original=str(alt.get("originalSequence") or ""),
        alternatives=tuple(
            str(a) for a in (alt.get("alternativeSequences") or ()) if a
        ),
        description=str(raw.get("description") or ""),
        eco=eco,
        pubmed=pubmed,
        dbsnp=dbsnp,
    )


def fetch_protein(accession_or_name: str, fetcher: Fetcher) -> Protein:
    """Retrieve one UniProtKB entry.

    Accepts an accession (``P00918``), an entry name (``CAH2_HUMAN``), or a gene
    name with an organism (``CA2 human``). A gene-name search that is ambiguous
    raises rather than picking one, because picking the wrong isoform silently
    shifts every position.
    """
    query = accession_or_name.strip()

    if ACCESSION_RE.match(query.upper()):
        url = f"{REST}/{query.upper()}.json"
        try:
            return _build(fetcher.json(url, source="uniprot"))
        except NotFound:
            raise NotFound(
                f"UniProt has no entry {query!r}. Check the accession, or give a "
                "gene name and organism instead"
            ) from None

    return _search(query, fetcher)


def _search(query: str, fetcher: Fetcher) -> Protein:
    from urllib.parse import quote

    # Reviewed entries only: an unreviewed entry's annotations are rule-based, and
    # the whole point of the tool is to distinguish those from measured ones.
    url = (
        f"{REST}/search?query={quote(query)}+AND+reviewed:true"
        "&fields=accession,id,protein_name&size=10&format=json"
    )
    payload = fetcher.json(url, source="uniprot")
    results = payload.get("results") or []

    if not results:
        raise NotFound(
            f"no reviewed UniProt entry matches {query!r}. Try the accession, or "
            "'GENE organism' (for example 'CA2 human')"
        )
    if len(results) > 1:
        options = ", ".join(
            f"{r.get('primaryAccession')} ({r.get('uniProtkbId')})" for r in results[:8]
        )
        raise FetchAmbiguous(
            f"{query!r} matches {len(results)} reviewed entries: {options}. "
            "Give one accession, so the numbering is unambiguous"
        )

    accession = results[0]["primaryAccession"]
    return _build(fetcher.json(f"{REST}/{accession}.json", source="uniprot"))


class FetchAmbiguous(NotFound):
    """The query matched more than one entry, so the caller must choose."""


def _build(payload: dict[str, Any]) -> Protein:
    sequence = payload.get("sequence") or {}
    organism = payload.get("organism") or {}
    desc = payload.get("proteinDescription") or {}
    recommended = desc.get("recommendedName") or {}
    full_name = recommended.get("fullName") or {}
    submitted = desc.get("submissionNames") or []
    protein_name = str(
        full_name.get("value")
        or ((submitted[0].get("fullName") or {}).get("value") if submitted else "")
        or payload.get("uniProtkbId", "")
    )

    genes = payload.get("genes") or []
    gene = str((genes[0].get("geneName") or {}).get("value") or "") if genes else ""

    features: list[Feature] = []
    mutagenesis: list[Mutagenesis] = []
    variants: list[Variant] = []
    for raw in payload.get("features") or ():
        kind = raw.get("type")
        if kind == "Mutagenesis":
            if (m := _parse_mutagenesis(raw)) is not None:
                mutagenesis.append(m)
        elif kind == "Natural variant":
            if (v := _parse_variant(raw)) is not None:
                variants.append(v)
        elif (f := _parse_feature(raw)) is not None:
            features.append(f)

    subunit = ""
    subunit_pubmed: tuple[str, ...] = ()
    for comment in payload.get("comments") or ():
        if comment.get("commentType") != "SUBUNIT":
            continue
        texts = comment.get("texts") or []
        if not texts:
            continue
        subunit = str(texts[0].get("value") or "")
        subunit_pubmed = tuple(
            str(ev["id"])
            for ev in (texts[0].get("evidences") or ())
            if ev.get("source") in ("PubMed", "Pubmed") and ev.get("id")
        )
        break

    ec: list[str] = []
    for entry in recommended.get("ecNumbers") or ():
        if value := entry.get("value"):
            ec.append(str(value))

    return Protein(
        accession=str(payload.get("primaryAccession", "")),
        entry_name=str(payload.get("uniProtkbId", "")),
        protein_name=protein_name,
        gene=gene,
        organism=str(organism.get("scientificName") or ""),
        taxon_id=int(organism.get("taxonId") or 0),
        sequence=str(sequence.get("value") or ""),
        sequence_version=int(
            (payload.get("entryAudit") or {}).get("sequenceVersion")
            or sequence.get("version")
            or 0
        ),
        sequence_crc64=str(sequence.get("crc64") or ""),
        reviewed=payload.get("entryType", "").startswith("UniProtKB reviewed"),
        features=features,
        mutagenesis=mutagenesis,
        variants=variants,
        ec_numbers=ec,
        subunit=subunit,
        subunit_pubmed=subunit_pubmed,
    )
