"""Assembling an assessment from retrieved evidence.

This module answers four questions about one substitution, and it answers each one
separately, because the evidence behind them is of different quality and merging
them would hide that:

1. Does it change function, and in which direction?
2. What is the structural effect: disrupting, silencing, or neutral?
3. Does it affect protein-protein interactions?
4. Does it affect post-translational modification?

Two rules govern the whole module. First, every statement carries the tier of the
best evidence behind it, and an axis with no evidence is declined rather than
filled. Second, nothing here produces a number that an established predictor should
produce: there is no invented pathogenicity score and no invented ddG. What it does
produce is retrieved evidence, published constants, and geometry computed from
coordinates, each of which can be checked by hand.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from mutandis import chemistry
from mutandis.conservation import Conservation
from mutandis.conservation import compute as compute_conservation
from mutandis.disorder import BindingElement, Disorder, assess_disorder
from mutandis.evidence import AxisConfidence, Tier
from mutandis.literature import DEFAULT_MODEL, MAX_PAPERS, Literature, assemble
from mutandis.net import Fetcher, NotFound
from mutandis.notation import Substitution
from mutandis.pathogenicity import Pathogenicity, assess_pathogenicity
from mutandis.primers import (
    Primer,
    TemplateError,
    choose_codon,
    design,
    locate_codon,
)
from mutandis.stability import FOLDX_SD, Stability, assess_stability
from mutandis.structure import Model, fetch_alphafold
from mutandis.uniprot import (
    FUNCTIONAL_TYPES,
    REGION_TYPES,
    STRUCTURAL_TYPES,
    NARROW_REGION,
    Feature,
    InteractionRegion,
    Mutagenesis,
    Protein,
    Variant,
)

__all__ = ["Assessment", "StructuralContext", "assess"]

#: Secondary-structure elements where a proline is badly tolerated, because the
#: backbone amide it lacks is hydrogen-bonded in both.
_REGULAR_SS = ("Beta strand", "Helix")

#: Within this distance of an annotated catalytic or ligand-binding residue, a
#: substitution is treated as plausibly affecting the site. 5 A is roughly a
#: first-shell contact; 8 A reaches the second shell.
_FIRST_SHELL = 5.0
_SECOND_SHELL = 8.0

#: The usual threshold below which AlphaFold's local geometry is not usable.
#: Held here because the retrieved ddG is a function of that geometry and has to
#: be gated on the same number.
USABLE_PLDDT = 70.0


@dataclass(slots=True)
class StructuralContext:
    """What the model says about the mutated position."""

    model: Model
    plddt: float
    burial: str | None
    neighbours: int | None
    nearest_site: tuple[Feature, float] | None
    secondary_structure: str | None
    #: Set when the mutated position is itself an annotated functional site. Kept
    #: separate from ``nearest_site`` because "0 A from the site" is a nonsense
    #: reading of "is the site".
    at_annotated_site: Feature | None = None

    def source_line(self) -> str:
        """One line naming the model and how good it is overall."""
        return (
            f"{self.model.source}, mean pLDDT {self.model.mean_plddt:.1f} "
            f"over {len(self.model.residues)} residues ({self.model.url})"
        )

    @property
    def model_is_reliable(self) -> bool:
        """pLDDT 70 is the usual threshold below which local geometry is not usable."""
        return self.plddt >= USABLE_PLDDT


@dataclass(slots=True)
class Assessment:
    protein: Protein
    substitution: Substitution
    canonical_key: str
    chemistry_notes: list[str] = field(default_factory=list)
    features_at: list[Feature] = field(default_factory=list)
    regions: list[Feature] = field(default_factory=list)
    direct: list[Mutagenesis] = field(default_factory=list)
    conditional: list[Mutagenesis] = field(default_factory=list)
    same_position: list[Mutagenesis] = field(default_factory=list)
    variant_here: list[Variant] = field(default_factory=list)
    variants_nearby: list[Variant] = field(default_factory=list)
    structure: StructuralContext | None = None
    structure_note: str = ""
    #: The group of functional sites this residue co-acts with, if any: the key
    #: is the ligand or site description, the value every residue in the group.
    site_group: tuple[str, list[Feature]] | None = None
    #: One sentence naming the most constraining thing found. Not a score.
    bottom_line: str = ""
    conservation: Conservation | None = None
    conservation_note: str = ""
    primer: Primer | None = None
    primer_note: str = ""
    #: Every annotated interaction region on this protein, narrowest first.
    interaction_regions: list[InteractionRegion] = field(default_factory=list)
    #: Those that cover the mutated position.
    interaction_here: list[InteractionRegion] = field(default_factory=list)
    #: Closest narrow interaction region in 3D, when a model is available.
    nearest_interaction: tuple[InteractionRegion, float] | None = None
    #: What the disorder sources say about the position: whether it is in a
    #: disordered region, what that region binds, and what chemistry it runs on.
    disorder: Disorder | None = None
    disorder_note: str = ""
    #: A calibrated third-party prediction for this exact substitution. The only
    #: model output in the report, kept in its own field and its own section so
    #: that it cannot raise the tier of anything that was measured.
    pathogenicity: Pathogenicity | None = None
    pathogenicity_note: str = ""
    #: The retrieved FoldX ddG, on the same terms: printed always, acted on only
    #: where the geometry it was computed from is dependable.
    stability: Stability | None = None
    stability_note: str = ""
    #: Claims extracted from papers by a language model, each carrying a quote
    #: that was checked against the retrieved text. ``None`` when not asked for.
    literature: Literature | None = None
    axes: dict[str, AxisConfidence] = field(default_factory=dict)
    sources: set[str] = field(default_factory=set)

    @property
    def declined(self) -> list[AxisConfidence]:
        return [a for a in self.axes.values() if not a.is_reportable]

    @property
    def reportable(self) -> list[AxisConfidence]:
        return [a for a in self.axes.values() if a.is_reportable]


def assess(
    protein: Protein,
    sub: Substitution,
    fetcher: Fetcher,
    use_structure: bool = True,
    use_conservation: bool = True,
    use_disorder: bool = True,
    use_pathogenicity: bool = True,
    use_stability: bool = True,
    template: str | None = None,
    use_literature: bool = False,
    literature_model: str = DEFAULT_MODEL,
    literature_papers: int = MAX_PAPERS,
    literature_key: str | None = None,
) -> Assessment:
    """Build an assessment. Retrieval failures degrade an axis, never the whole run."""
    result = Assessment(
        protein=protein,
        substitution=sub,
        canonical_key=protein.canonical_key,
        chemistry_notes=chemistry.describe_substitution(sub.wt, sub.mt),
        sources=set(fetcher.used),
    )

    result.features_at = protein.at(sub.pos, FUNCTIONAL_TYPES)
    result.regions = [
        f for f in protein.at(sub.pos, REGION_TYPES + STRUCTURAL_TYPES)
    ]

    for record in protein.mutagenesis_at(sub.pos):
        if record.matches(sub.pos, sub.mt):
            (result.conditional if record.is_conditional else result.direct).append(record)
        else:
            result.same_position.append(record)

    for variant in protein.variants_at(sub.pos):
        if variant.matches(sub.pos, sub.mt):
            result.variant_here.append(variant)
        else:
            result.variants_nearby.append(variant)

    if not use_structure:
        result.structure_note = (
            "skipped at your request (--no-structure). Burial, geometry and "
            "distance to functional sites were not computed"
        )
    if use_structure:
        try:
            result.structure = _structural_context(protein, sub, fetcher)
        except NotFound as exc:
            result.structure_note = str(exc)
        except Exception as exc:  # retrieval problems must not lose the rest
            result.structure_note = f"structure could not be retrieved: {exc}"

    if not use_disorder:
        result.disorder_note = (
            "skipped at your request (--no-disorder). Whether the position lies in "
            "a disordered region, and what that region binds, were not looked up"
        )
    else:
        try:
            result.disorder = assess_disorder(
                protein.accession, protein.sequence, sub, fetcher
            )
        except Exception as exc:  # the same rule as every other source
            result.disorder_note = f"disorder could not be assessed: {exc}"

    if not use_pathogenicity:
        result.pathogenicity_note = (
            "skipped at your request (--no-pathogenicity). No calibrated "
            "prediction was retrieved"
        )
    else:
        try:
            result.pathogenicity = assess_pathogenicity(
                protein.accession, protein.taxon_id, sub, fetcher
            )
        except Exception as exc:
            result.pathogenicity_note = (
                f"the calibrated prediction could not be retrieved: {exc}"
            )

    if not use_stability:
        result.stability_note = (
            "skipped at your request (--no-stability). No ddG was retrieved"
        )
    else:
        try:
            result.stability = assess_stability(
                protein.accession,
                protein.taxon_id,
                sub,
                fetcher,
                model_plddt=result.structure.plddt if result.structure else None,
            )
        except Exception as exc:
            result.stability_note = f"the ddG could not be retrieved: {exc}"

    result.site_group = protein.site_group_for(sub.pos)
    result.interaction_regions = protein.interaction_regions()
    result.interaction_here = [
        r for r in result.interaction_regions if r.covers(sub.pos)
    ]

    if not use_conservation:
        result.conservation_note = (
            "skipped at your request (--no-conservation). Evolutionary constraint "
            "was not computed"
        )
    else:
        try:
            found = compute_conservation(
                protein.accession, protein.sequence, sub.pos, sub.mt, fetcher
            )
            if found.is_usable:
                result.conservation = found
            else:
                result.conservation_note = (
                    f"only {found.aligned} homologues aligned at this position in "
                    f"{found.cluster}, too few for the frequencies to mean anything. "
                    "Not reported"
                )
        except NotFound as exc:
            result.conservation_note = str(exc)
        except Exception as exc:
            result.conservation_note = f"conservation could not be computed: {exc}"

    if result.structure is not None:
        result.nearest_interaction = _nearest_interaction(result)

    if use_literature:
        try:
            result.literature = assemble(
                fetcher, protein, sub,
                model=literature_model, limit=literature_papers,
                api_key=literature_key,
            )
        except Exception as exc:  # a failed read must not lose the rest of the report
            result.literature = Literature(
                model=literature_model,
                skipped=f"the literature step failed: {exc}",
            )

    result.axes["function"] = _function_axis(result)
    result.axes["structure"] = _structure_axis(result)
    result.axes["interactions"] = _interaction_axis(result)
    result.axes["ptm"] = _ptm_axis(result)
    _merge_literature(result)
    if template:
        try:
            codon_start, strand = locate_codon(template, protein.sequence, sub.pos)
            new_codon = choose_codon(sub.mt, template)
            result.primer = design(template, codon_start, new_codon, strand)
        except TemplateError as exc:
            result.primer_note = str(exc)
    else:
        result.primer_note = (
            "no template was given. Primers are designed against the DNA actually "
            "in your tube, not against the native gene, so pass --template with "
            "your construct's sequence"
        )

    result.bottom_line = _bottom_line(result)
    result.sources = set(fetcher.used)
    return result


def _site_positions(members: list[Feature]) -> str:
    """The residue numbers in a site group, written the way a paper would."""
    parts: list[str] = []
    for f in sorted(members, key=lambda f: f.start):
        parts.append(str(f.start) if f.is_single_residue else f"{f.start}-{f.end}")
    return ", ".join(parts)


def _bottom_line(r: Assessment) -> str:
    """The single most constraining thing found, in one sentence.

    This is not a score and not a verdict. It names the strongest piece of
    evidence and stops, because the reader needs to know which fact to weigh
    first and the four axes alone do not tell them. Where nothing was found it
    says so plainly rather than reaching for the weakest available signal.
    """
    sub = r.substitution

    if r.direct:
        record = r.direct[0]
        return (
            f"Measured. {record.description.rstrip('.')} "
            f"({', '.join('PMID:' + p for p in record.pubmed) or 'no citation'})."
        )

    if (lit := r.literature) is not None and (reported := lit.on_substitution()):
        claim = reported[0]
        if claim.preprint:
            return (
                f"Reported in a preprint. It says: {claim.finding.rstrip('.')} "
                f"({claim.cite}). Nobody has refereed that paper, and a language "
                "model found the sentence in it, so read the quote under "
                "\"Reported in the literature\" before relying on it."
            )
        return (
            f"Reported, not curated. A paper says: {claim.finding.rstrip('.')} "
            f"({claim.cite}). A language model found that sentence, so read the "
            "quote under \"Reported in the literature\" before relying on it."
        )

    if r.variant_here:
        return (
            "Recorded in people. The record says the residue matters; it does not "
            "say by what mechanism."
        )

    if sub.is_nonsense:
        remaining = len(r.protein.sequence) - sub.pos
        return f"Truncation. {remaining} residues are lost, including everything downstream."

    if sub.is_synonymous:
        return "No protein-level change. Any effect would be at the DNA or mRNA level."

    catalytic = [f for f in r.features_at if f.type == "Active site"]
    if catalytic:
        return (
            "Annotated catalytic residue. Substituting one almost always removes "
            "activity, which makes this a dependable way to inactivate the enzyme "
            "and a poor way to tune it."
        )

    if r.site_group is not None:
        key, members = r.site_group
        ligand = next((f.ligand for f in members if f.ligand), "") or key
        if len(members) > 1:
            return (
                f"One of {len(members)} residues contacting {ligand} "
                f"(positions {_site_positions(members)}). Expect loss of binding, "
                "and read the other members before assuming this one is the "
                "sensitive one."
            )
        return (
            f"The only annotated residue contacting {ligand} in this entry. "
            "Expect loss of binding."
        )

    if r.same_position:
        record = r.same_position[0]
        return (
            f"Not this substitution, but others here were measured to "
            f"{record.direction}. The position matters; this replacement is untested."
        )

    if (dis := r.disorder) is not None and dis.in_disorder:
        where = f" ({dis.region})" if dis.region is not None else ""
        if binding := _disorder_binding(r):
            element = binding[0]
            who = ", ".join(element.curated_by) or element.predicted_by
            return (
                f"No position-specific evidence, but the position is in a "
                f"{dis.basis} disordered region{where}, inside a binding element "
                f"of it ({element.region}, {who}). There is no fold to disrupt, "
                "which is not the same as tolerated: a residue in a disordered "
                "interface can matter a great deal."
            )
        return (
            f"No position-specific evidence. The position is in a {dis.basis} "
            f"disordered region{where}, so the fold is not what decides this "
            "substitution. Weigh what the region binds and its bulk chemistry, "
            "and read the entropy weakly."
        )

    if (c := r.conservation) is not None and c.label in ("invariant", "highly conserved"):
        extra = (
            f" {c.mutant_seen} homologues already carry {c.mutant}, so the family "
            "tolerates it somewhere."
            if c.mutant_seen
            else f" No homologue carries {c.mutant} here."
        )
        return (
            f"No direct evidence, but the position is {c.label} across "
            f"{c.aligned} homologues ({c.fraction_identical:.0%} carry "
            f"{c.wild_type}).{extra}"
        )

    if (st := r.structure) is not None:
        if st.burial == "exposed" and not st.model_is_reliable:
            return (
                "No position-specific evidence. The residue is solvent-exposed in a "
                "low-confidence, probably flexible region, where substitutions are "
                "usually tolerated."
            )
        if st.nearest_site is not None and st.nearest_site[1] <= _SECOND_SHELL:
            feature, distance = st.nearest_site
            return (
                f"No position-specific evidence, but the side chain reaches within "
                f"{distance:.1f} A of {feature.label()}, so it is worth checking "
                "before assuming it is neutral."
            )

    if (c := r.conservation) is not None:
        return (
            f"No direct evidence. The position is {c.label} across {c.aligned} "
            f"homologues ({c.fraction_identical:.0%} carry {c.wild_type}), which is "
            "the only constraint the tool could find."
        )

    if (path := r.pathogenicity) is not None and path.found:
        return (
            f"No position-specific evidence. The only answer available is a "
            f"calibrated prediction: AlphaMissense scores this {path.score:.3f}, "
            f"which the published thresholds call {path.label}. That is a model's "
            "probability, and it is not approved for clinical use."
        )

    return (
        "No position-specific evidence was found. Treat this report as the start of "
        "a literature search, not as an answer."
    )


def _structural_context(
    protein: Protein, sub: Substitution, fetcher: Fetcher
) -> StructuralContext:
    model = fetch_alphafold(protein.accession, fetcher)
    residue = model.get(sub.pos)
    if residue is None:
        raise NotFound(
            f"the AlphaFold model does not cover position {sub.pos}"
        )

    sites = protein.functional_sites()
    here = next((f for f in sites if f.start == sub.pos), None)
    nearest: tuple[Feature, float] | None = None
    if sites:
        found = model.nearest(sub.pos, [f.start for f in sites])
        if found is not None:
            target, distance = found
            feature = next(f for f in sites if f.start == target)
            nearest = (feature, distance)

    ss = next((f.type for f in protein.at(sub.pos, STRUCTURAL_TYPES)), None)
    burial = model.burial(sub.pos)

    return StructuralContext(
        model=model,
        plddt=residue.plddt,
        burial=burial[0] if burial else None,
        neighbours=burial[1] if burial else None,
        nearest_site=nearest,
        secondary_structure=ss,
        at_annotated_site=here,
    )


def _nearest_interaction(r: Assessment) -> tuple[InteractionRegion, float] | None:
    """Distance to the closest narrow interaction region, in angstroms.

    Only narrow regions are measured. The distance to a 270-residue "required for
    interaction" region is close to meaningless — most of the protein is within a
    few angstroms of something that large — and computing it would invite the
    reader to treat it as an interface distance.
    """
    model = r.structure.model if r.structure else None
    if model is None:
        return None
    best: tuple[InteractionRegion, float] | None = None
    for region in r.interaction_regions:
        if not region.is_narrow or region.covers(r.substitution.pos):
            continue
        found = model.nearest(
            r.substitution.pos, list(range(region.start, region.end + 1))
        )
        if found is None:
            continue
        if best is None or found[1] < best[1]:
            best = (region, found[1])
    return best


def _function_axis(r: Assessment) -> AxisConfidence:
    """Function: measured evidence first, annotation second, chemistry never alone."""
    axis = AxisConfidence(axis="function", tier=Tier.NONE)
    sub = r.substitution

    if r.direct:
        axis.tier = max((m.tier for m in r.direct), key=lambda t: -t.rank)
        for m in r.direct:
            axis.add(
                f"UniProt records this exact substitution: {m.direction} - "
                f"\"{m.description}\""
                + (f" ({', '.join('PMID:' + p for p in m.pubmed)})" if m.pubmed else "")
            )
            if not m.has_citation:
                axis.warn(
                    "that annotation carries no PubMed citation, so the assay and "
                    "the magnitude cannot be checked. Graded down accordingly"
                )
        axis.warn(
            "a measured effect is specific to the assay and the construct used. "
            "Read the source before treating it as the effect in your system"
        )
        return axis

    if r.conditional:
        axis.tier = Tier.INFERRED
        for m in r.conditional:
            axis.add(
                f"UniProt records this substitution only alongside another change: "
                f"\"{m.description}\". That is evidence about a combined mutant, "
                "not about this substitution on its own"
            )
        axis.warn(
            "do not read a conditional annotation as the effect of the single "
            "substitution: the recorded phenotype needed the second change"
        )
        return axis

    if r.variant_here:
        axis.tier = max((v.tier for v in r.variant_here), key=lambda t: -t.rank)
        for v in r.variant_here:
            cites = ", ".join(f"PMID:{p}" for p in v.pubmed)
            axis.add(
                f"UniProt records this exact substitution as a natural variant: "
                f"\"{v.description}\""
                + (f" ({cites})" if cites else " (no citation on the record)")
            )
        axis.warn(
            "a variant record says the change is seen in a population, and often "
            "that it tracks with a disease. That is a genetic observation, not a "
            "measured molecular effect: it says the change matters, not how"
        )
        if not any(v.pubmed for v in r.variant_here):
            axis.warn(
                "no publication is cited on the record, so the observation cannot "
                "be traced. Graded as inferred"
            )

    if sub.is_nonsense and axis.tier is Tier.NONE:
        axis.tier = Tier.INFERRED
        fraction = sub.pos / len(r.protein.sequence)
        axis.add(
            f"a stop at {sub.pos} truncates {len(r.protein.sequence) - sub.pos} of "
            f"{len(r.protein.sequence)} residues ({fraction:.0%} through the chain)"
        )
        axis.warn(
            "truncation is usually loss of function, but the transcript may also be "
            "degraded by nonsense-mediated decay, which this tool does not model"
        )
        return axis

    if sub.is_synonymous:
        axis.tier = Tier.INFERRED
        axis.add("no change at the protein level")
        axis.warn(
            "a synonymous protein change is not necessarily a silent DNA change: "
            "splicing, mRNA structure and codon usage can all be affected. See the "
            "construct section"
        )
        return axis

    catalytic = [f for f in r.features_at if f.type == "Active site"]
    binding = [f for f in r.features_at if f.type == "Binding site"]

    if catalytic:
        axis.tier = max((f.tier for f in catalytic), key=lambda t: -t.rank)
        for f in catalytic:
            axis.add(f"the position is an annotated catalytic residue: {f.label()}")
        axis.warn(
            "substituting an annotated catalytic residue almost always removes "
            "activity, which makes this a reliable way to disrupt function and a "
            "poor way to modulate it"
        )
    elif binding:
        axis.tier = max((f.tier for f in binding), key=lambda t: -t.rank)
        for f in binding:
            axis.add(f"the position contacts a ligand: {f.label()}")

    if r.variants_nearby and axis.tier.rank > Tier.INFERRED.rank:
        axis.tier = Tier.INFERRED
        shown = ", ".join(v.label() for v in r.variants_nearby[:3])
        axis.add(
            f"other substitutions at this position occur as natural variants: {shown}"
            + (f" (and {len(r.variants_nearby) - 3} more)"
               if len(r.variants_nearby) > 3 else "")
        )

    if (c := r.conservation) is not None:
        if axis.tier is Tier.NONE:
            axis.tier = Tier.PREDICTED
        axis.add(
            f"across {c.aligned} homologues in {c.cluster}, spanning {c.organisms} "
            f"organisms, the position is **{c.label}**: {c.identical} of "
            f"{c.aligned} carry {c.wild_type} "
            f"({c.fraction_identical:.0%}, Shannon entropy {c.entropy:.2f} bits)"
        )
        if c.mutant_seen:
            axis.add(
                f"{c.mutant_seen} of those homologues already carry {c.mutant} here, "
                "the residue being substituted in. A change the family already "
                "tolerates is unlikely to be structurally fatal"
            )
        elif alts := c.alternatives(3):
            shown = ", ".join(f"{res} in {n}" for res, n in alts)
            axis.add(
                f"no homologue carries {c.mutant} at this position. What is seen "
                f"instead of {c.wild_type}: {shown}"
            )
        axis.warn(
            "conservation here is a star alignment anchored on the query, not a "
            "curated multiple alignment, and it measures which organisms have been "
            "sequenced as much as it measures constraint. A residue can look "
            "invariant because the cluster is one genus sampled many times"
        )

    if (path := r.pathogenicity) is not None and path.found and axis.tier is Tier.NONE:
        # Only where the axis would otherwise be declined. Beside a measured
        # effect a model's probability adds nothing the section does not say.
        axis.tier = Tier.PREDICTED
        axis.add(
            f"AlphaMissense scores this substitution {path.score:.3f} and the "
            f"published thresholds call that **{path.label}**"
        )
        axis.warn(
            "that is a calibrated prediction and the only answer on this axis. It "
            "is not approved for clinical use, and it was fitted to variants whose "
            "mechanism runs through a fold: see Calibrated prediction"
        )

    if r.site_group is not None and len(r.site_group[1]) > 1:
        key, members = r.site_group
        ligand = next((f.ligand for f in members if f.ligand), "") or key
        axis.add(
            f"the residue is one of {len(members)} contacting {ligand}, at "
            f"positions {_site_positions(members)}. The others are candidates for "
            "the same experiment, and may be more or less tolerant than this one"
        )

    if r.same_position:
        if axis.tier.rank > Tier.EXPERIMENTAL.rank:
            axis.tier = Tier.EXPERIMENTAL
        shown = ", ".join(m.label() for m in r.same_position[:4])
        axis.add(
            f"other substitutions at this position have been measured: {shown}"
            + (f" (and {len(r.same_position) - 4} more)" if len(r.same_position) > 4 else "")
        )
        axis.warn(
            "evidence that the position matters is not evidence that this "
            "particular replacement behaves like the one that was measured"
        )

    if st := r.structure:
        if st.at_annotated_site is None and st.nearest_site and st.nearest_site[1] <= _SECOND_SHELL:
            feature, distance = st.nearest_site
            if axis.tier is Tier.NONE:
                axis.tier = Tier.PREDICTED
            shell = "first" if distance <= _FIRST_SHELL else "second"
            axis.add(
                f"the side chain comes within {distance:.1f} A of {feature.label()}, "
                f"putting it in the {shell} shell of that site"
            )
            if not st.model_is_reliable:
                axis.warn(
                    f"that distance comes from a model region with pLDDT "
                    f"{st.plddt:.0f}, below the usual 70 cut-off, so treat the "
                    "geometry as indicative only"
                )

    if axis.tier is Tier.NONE and r.regions:
        axis.tier = Tier.PREDICTED
        axis.add(
            "no evidence specific to this position. It falls in "
            + "; ".join(f.label() for f in r.regions[:3])
        )
        axis.warn(
            "a domain assignment says where the residue is, not whether changing "
            "it matters. This is the weakest kind of support in the report"
        )

    return axis


def _structure_axis(r: Assessment) -> AxisConfidence:
    """Structure: disrupting, silencing or neutral, from explicit rules.

    The three-way call is made from stated rules over measured constants and model
    geometry, and each rule that fired is shown. It is not a stability prediction:
    a ddG belongs to ThermoMPNN or FoldX, and until one of those is wired in the
    tool says so rather than implying a number.
    """
    axis = AxisConfidence(axis="structure", tier=Tier.NONE)
    sub = r.substitution
    st = r.structure

    if sub.is_synonymous:
        axis.tier = Tier.INFERRED
        axis.add("no residue change, so no direct structural effect")
        return axis

    if sub.is_nonsense:
        axis.tier = Tier.INFERRED
        axis.add("truncation removes all downstream structure; fold disrupting by construction")
        return axis

    disrupting: list[str] = []
    neutralish: list[str] = []

    if disulfide := [f for f in r.features_at if f.type == "Disulfide bond"]:
        disrupting.append(
            "removes a cysteine in an annotated disulfide: " + disulfide[0].label()
        )
        if axis.tier.rank > disulfide[0].tier.rank:
            axis.tier = disulfide[0].tier

    if st is None:
        axis.warn(
            r.structure_note
            or "no structural model was available, so burial, geometry and distance "
            "to functional sites could not be computed"
        )
        # A missing model is not the same gap at every position. Where the
        # disorder sources place the position in a disordered region, there was
        # no single fold for the model to get right, so the answer is the same
        # one a low pLDDT would have given.
        dis = r.disorder
        if dis is not None and dis.in_disorder:
            where = f" ({dis.region})" if dis.region is not None else ""
            found = Tier.EXPERIMENTAL if dis.basis == "curated" else Tier.PREDICTED
            if axis.tier.rank > found.rank:
                axis.tier = found
            neutralish.append(
                f"no model was available, but MobiDB records a {dis.basis} "
                f"disordered region here{where}, so there is no local fold for "
                "this substitution to disrupt. That is not the same as tolerated: "
                "see Disordered-region context"
            )
        if not disrupting:
            # Secondary structure from UniProt still allows the proline rule.
            if sub.mt == "P" and (ss := next(
                (f.type for f in r.regions if f.type in _REGULAR_SS), None
            )):
                disrupting.append(
                    f"introduces a proline into an annotated {ss.lower()}, where the "
                    "backbone amide it lacks is hydrogen-bonded"
                )
                axis.tier = Tier.STRUCTURAL
    else:
        if not st.model_is_reliable:
            dis = r.disorder
            if dis is not None and dis.in_disorder:
                # The low score is the answer, not a failure to get one. Saying
                # "often tolerated" here would be the tool's worst sentence: a
                # residue in a disordered binding element can matter a great deal
                # without any fold to disrupt.
                where = f" ({dis.region})" if dis.region is not None else ""
                axis.warn(
                    f"pLDDT at this position is {st.plddt:.0f}, and MobiDB records "
                    f"a {dis.basis} disordered region here{where}. The low score is "
                    "the disorder itself, not a poor model, so there is no local "
                    "fold for this substitution to disrupt. That is not the same as "
                    "tolerated: see Disordered-region context"
                )
                axis.tier = (
                    Tier.EXPERIMENTAL if dis.basis == "curated" else Tier.PREDICTED
                )
                neutralish.append(
                    f"the position is in a {dis.basis} disordered region{where}, so "
                    "the fold is not what decides this substitution"
                )
            else:
                axis.warn(
                    f"pLDDT at this position is {st.plddt:.0f}. Below 70 the local "
                    "geometry is not reliable, and the region may be genuinely "
                    "disordered"
                    + (
                        ", which the disorder sources did not confirm"
                        if dis is not None and dis.ran
                        else ""
                    )
                )
                axis.tier = Tier.PREDICTED
                neutralish.append(
                    "the position sits in a low-confidence, probably flexible region"
                )
        else:
            axis.tier = Tier.PREDICTED
            dis = r.disorder
            if dis is not None and dis.in_disorder:
                # The model can be confident at a position experiments record as
                # disordered, and often is where the region folds on binding. The
                # geometry below is then one conformation, not the fold, and the
                # tier stays PREDICTED because the call still rests on the model.
                where = f" ({dis.region})" if dis.region is not None else ""
                axis.warn(
                    f"the model is confident here (pLDDT {st.plddt:.0f}), but "
                    f"MobiDB records a {dis.basis} disordered region at this "
                    f"position{where}. Read the geometry as one conformation of an "
                    "ensemble rather than as a fold this substitution has to fit: "
                    "see Disordered-region context"
                )

        if st.secondary_structure in _REGULAR_SS and sub.mt == "P":
            disrupting.append(
                f"introduces a proline into a {st.secondary_structure.lower()}"
            )
            axis.tier = Tier.STRUCTURAL

        if st.burial == "buried":
            if chemistry.CHARGE.get(sub.mt, 0) != 0 and chemistry.CHARGE.get(sub.wt, 0) == 0:
                disrupting.append(
                    f"buries a formal charge: the position has {st.neighbours} heavy-atom "
                    "neighbours within 8 A, and a charged side chain there must pay a "
                    "desolvation penalty"
                )
            delta = chemistry.VOLUME.get(sub.mt, 0) - chemistry.VOLUME.get(sub.wt, 0)
            if delta >= 40:
                disrupting.append(
                    f"adds {delta:.0f} A3 of side-chain volume at a buried position, "
                    "where there may be no room for it"
                )
            elif delta <= -40:
                disrupting.append(
                    f"removes {abs(delta):.0f} A3 from a buried position, which tends "
                    "to leave a cavity and destabilise the fold"
                )
        elif st.burial == "exposed":
            neutralish.append(
                f"the position is solvent-exposed ({st.neighbours} neighbours within "
                "8 A), where most substitutions are structurally tolerated"
            )

    if (sd := r.stability) is not None and sd.found and sd.ddg is not None:
        # The number is always shown. Whether it decides anything depends on the
        # geometry it came from, which is why it is read last: pLDDT from this
        # run's model where there is one, ProtVar's own otherwise.
        plddt = st.plddt if st is not None else sd.plddt
        no_geometry = plddt is not None and plddt < USABLE_PLDDT
        no_fold = (dis := r.disorder) is not None and dis.in_disorder
        number = (
            f"FoldX puts the stability change at {sd.ddg:+.1f} kcal/mol "
            f"(retrieved from ProtVar, not computed here)"
        )
        if axis.tier.rank > Tier.PREDICTED.rank:
            axis.tier = Tier.PREDICTED

        if no_fold or no_geometry:
            why = (
                "the position is in a disordered region, so there is no single "
                "fold whose free energy this could be"
                if no_fold
                else f"pLDDT at the position is {plddt:.0f}, and a ddG is a "
                "function of geometry that this model does not pin down"
            )
            axis.warn(f"{number}, and no call is made from it: {why}")
        elif sd.inside_error:
            inside = (
                f"{number}, which is inside FoldX's own standard deviation of "
                f"{FOLDX_SD} kcal/mol, so it is not distinguishable from no change"
            )
            if disrupting:
                # A rule and the force field contradict each other. Dropping the
                # weaker-looking one would hide the most useful thing here.
                axis.warn(
                    f"{inside}. The rules above and the force field disagree: the "
                    "rules call this disrupting and the ddG does not separate it "
                    "from no change. Neither is a measurement"
                )
            else:
                neutralish.append(inside)
        elif sd.direction == "destabilising":
            disrupting.append(
                f"{number}, {sd.multiples:.0f} times FoldX's own standard "
                f"deviation of {FOLDX_SD} kcal/mol"
            )
            if neutralish:
                axis.warn(
                    "the rules above and the force field disagree: "
                    + neutralish[0]
                    + ", while the ddG puts it well outside FoldX's own error"
                )
        else:
            neutralish.append(
                f"{number}, {sd.multiples:.0f} times FoldX's own standard "
                f"deviation of {FOLDX_SD} kcal/mol, so the fold is predicted to "
                "be more stable rather than less"
            )
            axis.warn(
                "a substitution predicted to stabilise the fold is not thereby "
                "tolerated: rigidity costs function in enzymes and in anything "
                "that has to change shape to work"
            )
        if sd.model_drift:
            axis.warn(sd.model_drift)

    for reason in disrupting:
        axis.add(reason)
    if not disrupting:
        for reason in neutralish:
            axis.add(reason)

    if axis.tier is not Tier.NONE:
        verdict = (
            "disrupting" if disrupting
            else "probably neutral for the fold" if neutralish
            else "no rule fired either way"
        )
        axis.reasons.insert(0, f"Structural call: {verdict}.")
        if not disrupting and not neutralish and st is not None:
            # Saying only "no rule fired" withholds what was actually measured,
            # which the reader can weigh themselves.
            measured = [f"pLDDT {st.plddt:.0f}"]
            if st.burial:
                measured.append(f"{st.burial} ({st.neighbours} neighbours within 8 A)")
            if st.secondary_structure:
                measured.append(st.secondary_structure.lower())
            axis.add(
                "no rule in this version applies to the substitution, but the "
                "position measures: " + "; ".join(measured)
            )
        has_ddg = (sd := r.stability) is not None and sd.found
        axis.warn(
            "the rules above run over published constants and model geometry. The "
            "ddG beside them is FoldX's, retrieved from ProtVar and reported with "
            "the force field's own error, and this tool runs no force field of its "
            "own"
            if has_ddg
            else "this is a rule-based call over published constants and model "
            "geometry, not a stability prediction. A ddG in kcal/mol is FoldX's or "
            "ThermoMPNN's, and none was available here"
        )

    return axis


def _interaction_axis(r: Assessment) -> AxisConfidence:
    """Interactions: honest about the gap between an interactome and an interface.

    Knowing a protein has partners says nothing about whether this residue is in the
    interface with any of them. Without a co-complex structure the tool cannot tell,
    so it says what it knows and declines what it does not.
    """
    axis = AxisConfidence(axis="interactions", tier=Tier.NONE)

    # Both record types answer this question, so annotate the join explicitly
    # rather than letting it widen to object.
    statements: list[Mutagenesis | Variant] = [*r.direct, *r.variant_here]
    spoken = [rec for rec in statements if rec.mentions_interaction]
    for rec in spoken:
        axis.tier = rec.tier if axis.tier is Tier.NONE else min(
            (axis.tier, rec.tier), key=lambda t: t.rank
        )
        axis.add(
            "the record for this exact substitution names an interaction effect: "
            f"\"{rec.description}\""
        )
    if spoken:
        axis.warn(
            "that is a measured effect on the named partner only. It says nothing "
            "about the protein's other partners, and no interface geometry was "
            "computed to check whether the residue contacts them"
        )

    narrow_here = [r_ for r_ in r.interaction_here if r_.is_narrow]
    wide_here = [r_ for r_ in r.interaction_here if not r_.is_narrow]

    for region in narrow_here:
        axis.tier = region.tier if axis.tier is Tier.NONE else min(
            (axis.tier, region.tier), key=lambda t: t.rank
        )
        named = f" with {region.partner}" if region.partner else ""
        axis.add(
            f"the position sits inside a {region.width}-residue interaction region"
            f"{named}: {region.label()}"
        )

    for region in wide_here:
        if axis.tier.rank > Tier.INFERRED.rank:
            axis.tier = Tier.INFERRED
        named = f" {region.partner}" if region.partner else " a partner"
        axis.add(
            f"the position falls in residues {region.span()}, which the entry "
            f"records as required for binding{named}. That region is "
            f"{region.width} residues wide, so it maps a requirement rather than "
            "an interface"
        )

    if wide_here and not narrow_here:
        axis.warn(
            f"a region wider than {NARROW_REGION} residues usually comes from "
            "truncation or deletion experiments. It says the protein needs that "
            "stretch to bind, not that this residue touches the partner"
        )

    for element in _disorder_binding(r):
        curated = element.is_curated
        tier = Tier.EXPERIMENTAL if curated else Tier.PREDICTED
        axis.tier = tier if axis.tier is Tier.NONE else min(
            (axis.tier, tier), key=lambda t: t.rank
        )
        who = (
            ", ".join(element.curated_by) if curated
            else f"{element.predicted_by}, a predictor"
        )
        axis.add(
            f"the position sits inside a {element.region.length}-residue binding "
            f"element in disorder, residues {element.region}, curated by {who}"
            if curated else
            f"the position sits inside a {element.region.length}-residue stretch of "
            f"disorder that {who} predicts to be a binding element, residues "
            f"{element.region}"
        )
        if restricted := element.restricted_sources:
            axis.warn(
                f"that region comes from {', '.join(restricted)}, whose terms are "
                "non-commercial"
            )

    if (dis := r.disorder) is not None and dis.curated_binding:
        if dis.mode == "folds on binding":
            axis.warn(
                "the region folds when it binds, so a single residue in it can "
                "carry the contact. That is the case where a substitution in "
                "disorder is most likely to matter"
            )
        elif dis.mode == "stays disordered while bound":
            axis.warn(
                "the region stays disordered while bound, so the contact is spread "
                "over many residues and a single substitution is more likely to be "
                "absorbed"
            )
        else:
            axis.warn(
                "a curated binding element locates the position in an interface, "
                "but nothing records whether the region folds when it binds, which "
                "is what decides how much one residue in it can matter"
            )

    if (found := r.nearest_interaction) is not None and found[1] <= 10.0:
        region, distance = found
        if axis.tier is Tier.NONE:
            axis.tier = Tier.PREDICTED
        named = f" ({region.partner})" if region.partner else ""
        axis.add(
            f"not in an interaction region, but {distance:.1f} A from one: "
            f"{region.label()}{named}"
        )

    if axis.tier is Tier.NONE:
        if r.interaction_regions:
            axis.warn(
                f"this protein has {len(r.interaction_regions)} annotated "
                "interaction regions, listed later in the report, and this position "
                "is in none of them. That is weak evidence of non-involvement: the "
                "map covers what has been studied"
            )
        elif r.protein.subunit:
            axis.warn(
                "the entry describes partners for this protein but maps none of "
                "them to a region, so there is nothing to place this residue "
                "against. The partner description is quoted later in the report"
            )
        else:
            axis.warn(
                "no annotation refers to a protein partner anywhere in this entry, "
                "and this version does not retrieve co-complex structures, so "
                "whether the residue lies in an interface is unknown"
            )
    elif not spoken:
        axis.warn(
            "an interface annotation says the residue participates in a contact; "
            "the energetic cost of changing it needs SKEMPI-calibrated prediction, "
            "which this version does not run"
        )

    return axis


def _disorder_binding(r: Assessment) -> list[BindingElement]:
    """Binding elements in disorder that cover the position, narrowest first.

    Curated ones are preferred outright: when a resource has read a paper about
    this region, a predictor's opinion about the same residue adds nothing.
    """
    if (dis := r.disorder) is None or not dis.binding:
        return []
    found = list(dis.curated_binding) or list(dis.binding)
    return sorted(found, key=lambda b: b.region.length)


def _ptm_axis(r: Assessment) -> AxisConfidence:
    """Post-translational modification: the one axis where a clean negative exists."""
    axis = AxisConfidence(axis="ptm", tier=Tier.NONE)
    sub = r.substitution

    modified = [
        f for f in r.features_at
        if f.type in ("Modified residue", "Glycosylation", "Lipidation", "Cross-link")
    ]

    for f in modified:
        axis.tier = f.tier if axis.tier is Tier.NONE else min(
            (axis.tier, f.tier), key=lambda t: t.rank
        )
        axis.add(f"the position carries an annotated modification: {f.label()}")
        if sub.mt != sub.wt:
            axis.add(
                f"replacing {sub.wt} with {sub.mt} removes the modifiable side chain, "
                "so the modification cannot occur"
            )

    established = [
        f for f in r.features_at if f.type in ("Active site", "Binding site")
    ]
    if not modified and established:
        axis.warn(
            "this position has an established role as "
            f"{established[0].type.lower()} {established[0].start}, and UniProt "
            "records no modification on it. Listing the modifications its residue "
            "type can carry in general would be noise, so nothing is reported here"
        )
        return axis

    if not modified and sub.wt in chemistry.MODIFIABLE and not sub.is_synonymous:
        types = ", ".join(chemistry.MODIFIABLE[sub.wt])
        axis.tier = Tier.PREDICTED
        axis.add(
            f"{sub.wt} can carry {types}, but UniProt records no modification at "
            f"position {sub.pos} in this protein"
        )
        axis.warn(
            "absence of an annotation is weak evidence: UniProt records modifications "
            "that have been observed, and coverage is patchy. A site-level predictor "
            "would be needed to say more, and none is run here"
        )

    if not axis.reasons and sub.mt in chemistry.MODIFIABLE and not sub.is_synonymous:
        axis.tier = Tier.PREDICTED
        axis.add(
            f"the substitution introduces {sub.mt}, which can carry "
            f"{', '.join(chemistry.MODIFIABLE[sub.mt])}. Whether it actually becomes "
            "modified depends on the surrounding motif and the enzymes present"
        )
        axis.warn(
            "a new modifiable residue is a hypothesis, not a finding. Treat it as "
            "something to check, not something the tool has established"
        )

    return axis


#: Literature axes to assessment axes. ``clinical`` maps to nothing on purpose: that
#: a variant appears in patients is the business of UniProt's population records, and
#: routing it into the function axis would dress an observation up as a mechanism.
_LIT_AXIS = {
    "function": "function",
    "structure": "structure",
    "interaction": "interactions",
    "modification": "ptm",
}


def _merge_literature(r: Assessment) -> None:
    """Fold extracted claims into the axes, after the curated evidence is settled.

    Runs as a post-pass rather than inside each axis builder so that the curated
    reasoning is never interleaved with the extracted kind, and so that deleting the
    literature module leaves the axes exactly as they were.

    A claim only raises an axis to :attr:`Tier.REPORTED`, and only when it concerns
    this exact substitution and the axis is currently weaker than that. It never
    lowers an axis, and it never overrides a curator.
    """
    lit = r.literature
    if lit is None or not lit.ran:
        return
    for claim in lit.claims:
        name = _LIT_AXIS.get(claim.axis)
        if name is None or name not in r.axes:
            continue
        axis = r.axes[name]
        axis.add(
            (
                "Extracted from a preprint nobody has refereed: "
                if claim.preprint
                else "Extracted from a paper, not from a curator: "
            )
            + f"{claim.finding.rstrip('.')} ({claim.cite}, {claim.scope_phrase})"
        )
        if claim.tier in (Tier.REPORTED, Tier.PREPRINT) and claim.tier.rank < axis.tier.rank:
            axis.tier = claim.tier
            axis.warn(
                "this axis rests on a sentence a language model picked out of a "
                "paper. The sentence is quoted in full and was checked against the "
                "retrieved text, but nobody has curated it. Read it before you act"
            )
