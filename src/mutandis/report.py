"""Rendering an assessment as markdown.

The report is ordered the way a bench scientist reads: what was asked, what is
known for certain, what is inferred, and then explicitly what could not be
assessed. The last section is not an apology. It is the part that stops the report
being used as though it answered more than it did.

Nothing here computes anything. Every number in the output came from
:mod:`mutandis.assess`, which in turn got it from a retrieved record, a published
constant or model coordinates.
"""

from __future__ import annotations

from datetime import datetime, timezone

from mutandis import __version__, codon
from mutandis.assess import Assessment
from mutandis.evidence import Tier, describe_tier
from mutandis.literature import Literature
from mutandis.pathogenicity import (
    BENIGN_BELOW,
    FALSE_NEGATIVE,
    FALSE_NEGATIVE_ACCESSION,
    PATHOGENIC_ABOVE,
)
from mutandis.stability import FOLDX_SD
from mutandis.sources import citation_for
from mutandis.uniprot import NARROW_REGION, InteractionRegion

__all__ = ["render"]

_AXIS_TITLES = {
    "function": "1. Effect on function",
    "structure": "2. Structural effect",
    "interactions": "3. Effect on protein-protein interactions",
    "ptm": "4. Effect on post-translational modification",
}

_TIER_BADGE = {
    Tier.DIRECT: "measured for this substitution",
    Tier.REPORTED: "reported in a paper, machine-extracted",
    Tier.PREPRINT: "reported in a preprint, machine-extracted",
    Tier.OBSERVED: "observed in a population",
    Tier.EXPERIMENTAL: "experimental, this protein",
    Tier.STRUCTURAL: "from structure",
    Tier.INFERRED: "inferred",
    Tier.PREDICTED: "rule or model only",
    Tier.NONE: "no evidence",
}


def render(a: Assessment) -> str:
    out: list[str] = []
    w = out.append
    p, sub = a.protein, a.substitution

    name = f"{p.gene} " if p.gene else ""
    w(f"# {name}{sub} - {p.protein_name}")
    w("")
    w(f"**{p.organism}** | UniProt [{p.accession}]"
      f"(https://www.uniprot.org/uniprotkb/{p.accession}) ({p.entry_name})"
      + (f" | EC {', '.join(p.ec_numbers)}" if p.ec_numbers else ""))
    w("")
    w(f"`{sub.hgvs()}` - {sub.wt}{sub.pos} to {sub.mt} in a "
      f"{len(p.sequence)}-residue chain.")
    w("")

    if sub.wt_from_sequence:
        w("> **The wild-type residue was taken from the sequence, not supplied.** "
          "Nothing checked that your numbering matches this entry's. If the position "
          "came from a construct or a paper, state the wild-type residue so it can "
          "be verified.")
        w("")

    w(_headline(a))
    w("")
    if a.bottom_line:
        w(f"**Bottom line.** {a.bottom_line}")
        w("")

    w("## What this rests on")
    w("")
    w(_evidence_table(a))
    w("")

    for key in ("function", "structure", "interactions", "ptm"):
        axis = a.axes.get(key)
        if axis is None:
            continue
        w(f"## {_AXIS_TITLES[key]}")
        w("")
        if not axis.is_reportable:
            w("**Not assessed.** There was no evidence to work from.")
            w("")
            for caveat in axis.caveats:
                w(f"- {caveat}")
            w("")
            continue
        w(f"**Evidence tier: {axis.tier.value}** - {describe_tier(axis.tier)}.")
        w("")
        for reason in axis.reasons:
            w(f"- {reason}")
        w("")
        if axis.caveats:
            w("Read with:")
            w("")
            for caveat in axis.caveats:
                w(f"- {caveat}")
            w("")

    if a.literature is not None:
        for line in _literature_section(a):
            w(line)
        w("")

    for line in _pathogenicity_section(a):
        w(line)
    w("")

    w("## Chemistry of the substitution")
    w("")
    if a.chemistry_notes:
        for note in a.chemistry_notes:
            w(f"- {note}")
    else:
        w("- Nothing notable: the two residues are chemically similar in volume, "
          "charge and hydropathy.")
    w("")
    w("These are published constants (BLOSUM62; Zamyatnin volumes; Kyte-Doolittle "
      "hydropathy), not predictions. They describe the swap, not whether this "
      "protein tolerates it.")
    w("")

    w("## Interaction surface of this protein")
    w("")
    for line in _interaction_section(a):
        w(line)
    w("")

    if (c := a.conservation) is not None:
        w("## Evolutionary constraint")
        w("")
        w(f"- Position {c.position} is **{c.label}**: {c.identical} of {c.aligned} "
          f"homologues carry {c.wild_type} ({c.fraction_identical:.0%})")
        w(f"- Shannon entropy at this position: **{c.entropy:.2f} bits** "
          "(0 = every homologue identical, 4.32 = twenty residues equally likely)")
        w(f"- Cluster: {c.cluster}, {c.cluster_size} members, {c.aligned} aligned "
          f"here, {c.gaps} gapped, spanning {c.organisms} organisms")
        if c.mutant_seen:
            w(f"- **{c.mutant_seen} homologues already carry {c.mutant} here.** The "
              "family tolerates this residue at this position somewhere in its range")
        else:
            w(f"- No homologue carries {c.mutant} at this position")
        if alts := c.alternatives(5):
            w("- Seen instead: " + ", ".join(f"{res} in {n}" for res, n in alts))
        w("")
        w("Thresholds for the label are a stated convention, not a prediction: "
          f"invariant at 100%, highly conserved at {int(100 * 0.9)}%, conserved at "
          f"{int(100 * 0.7)}%, variable below that.")
        w("")
        w("This is a star alignment anchored on this protein, not a curated "
          "multiple alignment, and it reflects which organisms have been "
          "sequenced. Treat a small or narrow cluster with suspicion.")
        w("")
        if (dis := a.disorder) is not None and dis.in_disorder:
            w(f"**Read this section weakly here.** The position is in a {dis.basis} "
              "disordered region, and disordered regions evolve faster than folded "
              "ones. High entropy here is partly that, not evidence that the family "
              "tolerates changes at this position. What is conserved in such a "
              "region is often the bulk chemistry rather than the residue.")
            w("")
    elif a.conservation_note:
        w("## Evolutionary constraint")
        w("")
        w(f"Not available: {a.conservation_note}")
        w("")

    if a.structure is not None:
        st = a.structure
        w("## Structural context")
        w("")
        w(f"- Model: {st.source_line()}")
        w(f"- pLDDT at position {sub.pos}: **{st.plddt:.1f}** "
          f"({'usable' if st.model_is_reliable else 'below the 70 cut-off'})")
        for line in _stability_lines(a):
            w(line)
        if st.burial:
            w(f"- Burial: **{st.burial}** ({st.neighbours} heavy-atom neighbours "
              "within 8 A of the side chain)")
        if st.secondary_structure:
            w(f"- UniProt secondary structure here: {st.secondary_structure}")
        if st.at_annotated_site is not None:
            w(f"- This position **is** an annotated functional site: "
              f"{st.at_annotated_site.label()}")
        if st.nearest_site:
            feature, distance = st.nearest_site
            label = "Next nearest" if st.at_annotated_site else "Nearest"
            w(f"- {label} annotated functional site: **{distance:.1f} A** to "
              f"{feature.label()}")
        elif st.at_annotated_site is None:
            w("- No annotated catalytic or ligand-binding residue to measure against "
              "in this entry.")
        w("")
        w("Distances are between nearest heavy atoms, not alpha carbons, so a long "
          "side chain reaching into a site is counted as close. Burial is a "
          "neighbour count, a coarse stand-in for solvent accessibility.")
        w("")
        for line in _stability_note(a):
            w(line)
    elif a.structure_note:
        w("## Structural context")
        w("")
        w(f"Not available: {a.structure_note}")
        w("")
        # The ddG is precomputed on ProtVar's own copy of the model, so it can
        # survive a failure to fetch one here.
        for line in _stability_lines(a):
            w(line)
        if a.stability is not None and a.stability.found:
            w("")
            for line in _stability_note(a):
                w(line)

    for line in _disorder_section(a):
        w(line)

    w("## Building it")
    w("")
    if (pr := a.primer) is not None:
        w(f"Site-directed mutagenesis primers, QuikChange style, "
          f"{pr.old_codon} to {pr.new_codon} at template base "
          f"{pr.codon_start + 1}"
          + (" (coding sequence runs on the reverse strand)" if pr.strand == "-" else "")
          + ":")
        w("")
        w("```")
        w(f"forward  5'-{pr.forward}-3'")
        w(f"reverse  5'-{pr.reverse}-3'")
        w("```")
        w("")
        w(f"- Length **{pr.length} nt**, GC **{pr.gc_fraction:.0%}**, "
          f"Tm **{pr.tm:.1f} C**")
        w("- Tm is the Stratagene QuikChange formula, which the protocol's 78 C "
          "guideline is calibrated against. It will not match an oligo vendor's "
          "nearest-neighbour value.")
        if pr.warnings:
            w("")
            w("Check before ordering:")
            w("")
            for warning in pr.warnings:
                w(f"- {warning}")
        w("")
        w("Verify the construct by sequencing. The tool confirmed the template "
          "encodes this protein at this position, and nothing more.")
        w("")
    elif a.primer_note:
        w(f"No primers: {a.primer_note}")
        w("")

    target = codon.codons_for(sub.mt)
    if target:
        w(f"Codons for {sub.mt}: {', '.join(f'`{c}`' for c in target)}.")
        w("")
        w("Which one to use depends on your **expression host**, not on this "
          "protein's own organism, so pick it from the host's usage table "
          "(CoCoPUTs). Kazusa, still the most-cited source, has been frozen since "
          "GenBank release 160.0 of 15 June 2007.")
    else:
        w(f"No codon assignment for {sub.mt!r}.")
    w("")
    if sub.is_synonymous:
        w("This substitution does not change the protein, so the question is "
          "entirely about the DNA: splicing, mRNA secondary structure and "
          "translation speed. This tool does not predict any of those, and the "
          "published work does not support a per-variant number for them.")
        w("")

    w("## Not assessed")
    w("")
    for line in _not_assessed(a):
        w(f"- {line}")
    w("")

    w("## Sources")
    w("")
    for cite in citation_for(a.sources):
        w(f"- {cite}")
    w("")
    w("## Reproducibility")
    w("")
    w(f"- Sequence pinned as `{a.canonical_key}` (accession, sequence version, "
      "CRC64 checksum). A report generated against a different sequence version is "
      "not comparable with this one.")
    if (lit := a.literature) is not None and lit.ran:
        w(f"- Literature claims extracted by `{lit.model}`. Extraction is cached on "
          "the paper, the residue, the model and a hash of the text that was read, "
          "so the same report regenerates the same claims. A different model, or a "
          "paper that gains a full text, will give different ones.")
    w(f"- mutandis {__version__}, generated "
      f"{datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}.")
    w("- Data licences differ from this tool's licence. See NOTICE.md.")
    w("")
    return "\n".join(out)


#: Width of the text track. 60 columns fits a terminal and a markdown code block
#: without wrapping at any sensible window size.
_TRACK = 60


def _track(length: int, regions: list[InteractionRegion], position: int) -> list[str]:
    """A one-line map of the chain with the interaction regions marked.

    Each column stands for a stretch of residues, so the track shows where things
    are relative to one another and is not a residue-level diagram. The mutated
    position always wins its column, because losing it would be the one failure
    that matters.
    """
    if length < 1:
        return []
    per_column = length / _TRACK
    cells = ["."] * _TRACK

    def column_of(residue: int) -> int:
        return min(_TRACK - 1, int((residue - 1) / per_column))

    for region in regions:
        mark = "#" if region.is_narrow else "="
        for col in range(column_of(region.start), column_of(region.end) + 1):
            # A narrow region must not be overwritten by a wide one laid on top.
            if cells[col] != "#":
                cells[col] = mark

    cells[column_of(position)] = "X"
    ruler = f"1{' ' * (_TRACK - 2 - len(str(length)))}{length}"
    return ["```", "".join(cells), ruler, "```"]


def _interaction_section(a: Assessment) -> list[str]:
    """Where on this protein the interaction annotations fall.

    Answers one question: is the mutated residue in, or near, a part of this
    protein that is known to bind something. It does not say what happens to the
    partner, because that needs a co-complex structure this version does not fetch.
    """
    out: list[str] = []
    regions = a.interaction_regions
    sub = a.substitution

    if not regions:
        if a.protein.subunit:
            out.append(
                "**No interaction region is mapped on this protein**, although the "
                "entry does describe partners. Nothing can be said about whether "
                f"position {sub.pos} is involved in any of them."
            )
            out.append("")
            out.append(_subunit_quote(a))
        else:
            out.append(
                "No part of this protein is annotated as binding a protein partner, "
                "and no partners are described in the entry. That is an absence of "
                "annotation, not evidence the protein has none."
            )
        return out

    narrow = [r for r in regions if r.is_narrow]
    out.append(
        f"{len(regions)} regions of this protein are annotated as involved in "
        f"binding something; {len(narrow)} of them are {NARROW_REGION} residues or "
        "fewer."
    )
    out.append("")
    out.extend(_track(len(a.protein.sequence), regions, sub.pos))
    out.append("")
    out.append(
        f"`X` is position {sub.pos}. `#` marks a narrow region, `=` a wide one, "
        "`.` unannotated. Each column covers several residues, so read it for "
        "position relative to the regions, not for boundaries."
    )
    out.append("")

    out.append("| Residues | Width | Partner | Reading | Evidence | Here? |")
    out.append("|---|---|---|---|---|---|")
    # Regions covering the position come first, so truncating the table can never
    # hide a hit. Within each group the narrowest, most informative go first.
    ordered = [r for r in regions if r.covers(sub.pos)] + [
        r for r in regions if not r.covers(sub.pos)
    ]
    shown = 0
    for region in ordered:
        if shown >= 20:
            break
        shown += 1
        reading = "plausible contact" if region.is_narrow else "mapped requirement"
        here = "**yes**" if region.covers(sub.pos) else ""
        partner = region.partner or "not named"
        out.append(
            f"| {region.span()} | {region.width} | {partner} | {reading} | "
            f"{region.tier.value} | {here} |"
        )
    if len(regions) > shown:
        out.append(f"| ... | | {len(regions) - shown} more | | | |")
    out.append("")

    if a.interaction_here:
        widths = ", ".join(f"{r.span()} ({r.width} residues)" for r in a.interaction_here)
        out.append(f"**Position {sub.pos} falls in: {widths}.**")
    elif (found := a.nearest_interaction) is not None:
        region, distance = found
        out.append(
            f"**Position {sub.pos} is not in any annotated region.** The nearest "
            f"narrow one is {region.span()}, {distance:.1f} A away between nearest "
            "heavy atoms."
        )
    else:
        out.append(
            f"**Position {sub.pos} is not in any annotated interaction region**, and "
            "no narrow region was close enough in the model to measure usefully."
        )
    out.append("")
    out.append(
        f"A region wider than {NARROW_REGION} residues is read as a mapped "
        "requirement rather than an interface: such annotations usually come from "
        "truncation or deletion experiments, which show the protein needs that "
        "stretch to bind without showing which residues make the contact. Treat a "
        "hit in a wide one as a reason to look, not as a finding."
    )
    if a.protein.subunit:
        out.append("")
        out.append(_subunit_quote(a))
    return out


def _subunit_quote(a: Assessment) -> str:
    text = a.protein.subunit
    if len(text) > 600:
        text = text[:600].rsplit(". ", 1)[0] + ". [...]"
    cites = ", ".join(f"PMID:{p}" for p in a.protein.subunit_pubmed[:6])
    suffix = f" ({cites})" if cites else ""
    return f"UniProt's own description of this protein's partners:\n\n> {text}{suffix}"


def _headline(a: Assessment) -> str:
    func = a.axes.get("function")
    if func is None or not func.is_reportable:
        return ("**No position-specific evidence was found.** The report below says "
                "what little can be said from chemistry and geometry. Treat it as a "
                "starting point for a literature search, not as an answer.")
    if func.tier is Tier.DIRECT:
        return ("**This substitution has been made and measured.** The result is in "
                "section 1. Everything else in this report is secondary to it.")
    if func.tier is Tier.REPORTED:
        return ("**A paper says this substitution has been made and measured, but no "
                "curator has recorded it.** The sentence a language model found is "
                "quoted in full under \"Reported in the literature\". Read it before "
                "you rely on it: that step was not done by a person.")
    if func.tier is Tier.OBSERVED:
        return ("**This exact substitution is recorded in people.** That is strong "
                "evidence the residue matters and no evidence about how. Section 1 "
                "gives the curator's own words; the mechanism is still open.")
    if func.tier in (Tier.EXPERIMENTAL, Tier.STRUCTURAL):
        return ("**The position is experimentally characterised, but this exact "
                "substitution is not.** Section 1 says what is known about the "
                "position; the step from there to this replacement is inference.")
    return ("**Nothing has been measured here.** What follows is annotation, "
            "published chemical constants and model geometry. No part of it is a "
            "substitute for making the mutant.")


def _evidence_table(a: Assessment) -> str:
    rows = ["| Question | Evidence tier | Basis |", "|---|---|---|"]
    for key in ("function", "structure", "interactions", "ptm"):
        axis = a.axes.get(key)
        if axis is None:
            continue
        label = _AXIS_TITLES[key].split(". ", 1)[1]
        badge = _TIER_BADGE[axis.tier]
        basis = (
            axis.reasons[0][:110].rstrip() + ("..." if len(axis.reasons[0]) > 110 else "")
            if axis.reasons else "declined"
        )
        rows.append(f"| {label} | {badge} | {basis} |")
    rows.append("")
    rows.append("There is no single overall score. The four rows rest on different "
                "evidence, and one number over them would let a well-supported "
                "structural call carry an unsupported claim about interactions.")
    return "\n".join(rows)


def _not_assessed(a: Assessment) -> list[str]:
    lines = [
        (
            "**A ddG this tool computed.** The one reported is FoldX's, retrieved "
            "from ProtVar's precomputation. No force field runs here, and no "
            "second opinion is sought: ThermoMPNN and a measured melting "
            "temperature are both still worth having."
            if (s := a.stability) is not None and s.found
            else "**Stability in kcal/mol.** No ddG is reported for this "
            "substitution. That number is FoldX's or ThermoMPNN's, and inventing "
            "one would be worse than omitting it."
        ),
        "**Deep mutational scanning.** No DMS-calibrated fitness estimate is "
        "computed. Conservation is reported instead, which is a weaker and "
        "differently biased signal.",
        (
            "**A clinical interpretation.** AlphaMissense's class is reported above "
            "and is not one. A clinical call needs ClinVar, the ACMG criteria and a "
            "person; AlphaMissense itself is not approved for clinical use."
            if (p := a.pathogenicity) is not None and p.found
            else "**Pathogenicity.** No clinical interpretation is offered, and no "
            "calibrated score was available here. For human variants use ClinVar "
            "and the ACMG criteria."
        ),
        "**Interface energetics.** The interaction section says whether the residue "
        "is in or near an annotated region, not what changing it costs the partner: "
        "that needs co-complex structures and SKEMPI-calibrated prediction.",
        "**Splicing and mRNA effects.** Not modelled, including for synonymous changes.",
    ]
    if a.literature is None:
        lines.append(
            "**The literature.** No publication search was run (pass --literature). "
            "UniProt's mutagenesis records exist for some proteins and not others: "
            "in a thirteen-protein test, four had none at all, so their absence "
            "here means nothing."
        )
    elif not a.literature.ran:
        lines.append(
            f"**The literature.** The search was asked for but did not run: "
            f"{a.literature.skipped}."
        )
    else:
        lines.append(
            "**The rest of the literature.** Only the papers listed above were "
            "read, ranked by a keyword search. A paper that discusses this residue "
            "without naming it the way the query expected was not seen."
        )
    if a.structure is None:
        lines.append(
            "**All structural geometry**, because no model was available for this entry."
        )
    lines.append(
        "**Phase separation.** Whether a change alters a protein's tendency to form "
        "condensates is not estimated, even where the position is disordered: the "
        "curated evidence is sparse and the sequence rules are still argued over."
    )
    if a.disorder is not None and not a.disorder.ran:
        lines.append(f"**Disorder.** {a.disorder.skipped}.")
    elif a.disorder is None and a.disorder_note:
        lines.append(f"**Disorder.** {a.disorder_note}.")
    return lines


def _stability_lines(a: Assessment) -> list[str]:
    """The retrieved ddG as a bullet, beside the pLDDT that qualifies it."""
    sd = a.stability
    if sd is None:
        return [f"- No FoldX ddG: {a.stability_note}."] if a.stability_note else []
    if not sd.found:
        return [f"- No FoldX ddG: {sd.skipped}."] if sd.skipped else []
    if sd.ddg is None:  # pragma: no cover - found implies a number
        return []

    reading = (
        f"inside FoldX's own standard deviation of {FOLDX_SD} kcal/mol, so not "
        "distinguishable from no change"
        if sd.inside_error
        else f"{sd.direction}, {sd.multiples:.0f} times FoldX's own standard "
        f"deviation of {FOLDX_SD} kcal/mol"
    )
    out = [f"- FoldX ddG for this substitution: **{sd.ddg:+.1f} kcal/mol** ({reading})"]
    if sd.model_drift:
        out.append(f"- **The models differ.** {sd.model_drift}.")
    return out


def _stability_note(a: Assessment) -> list[str]:
    """Where the ddG came from, and what its error means. Printed once."""
    sd = a.stability
    if sd is None or not sd.found:
        return []
    return [
        "The ddG is FoldX v5.0's, precomputed by ProtVar over the human AlphaFold "
        "models and retrieved here; this tool runs no force field of its own. "
        f"FoldX's published standard deviation against measured stability is "
        f"{FOLDX_SD} kcal/mol across 1030 mutants, which is the only threshold "
        "applied to it: a smaller number is reported as no change rather than as a "
        "small one.",
        "",
    ]


def _pathogenicity_section(a: Assessment) -> list[str]:
    """The calibrated score, the thresholds behind its class, and where it does not apply."""
    out = ["## Calibrated prediction", ""]
    path = a.pathogenicity

    if path is None:
        out.append(
            "Not available: "
            + (a.pathogenicity_note or "no calibrated prediction was retrieved")
            + "."
        )
        return out
    if not path.found:
        out.append(f"Not available: {path.skipped}.")
        return out

    out.append(
        f"**AlphaMissense scores this substitution {path.score:.3f}, which the "
        f"published thresholds call {path.label}.** Likely benign below "
        f"{BENIGN_BELOW}, likely pathogenic above {PATHOGENIC_ABOVE}, ambiguous "
        "between. The score reads as a probability: 0.8 means roughly eight in ten "
        "variants scoring that high are pathogenic."
    )
    out.append("")
    if path.disagreement:
        out.append(f"**The service and the thresholds disagree.** {path.disagreement}.")
        out.append("")
    out.append(
        "Retrieved per position from ProtVar (EMBL-EBI); no model was run here. "
        "It is one of the two predictions this report retrieves rather than "
        "computes, the other being the FoldX ddG under Structural context. "
        "DeepMind's own terms: AlphaMissense has not been validated for, and is "
        "not approved for, any clinical use."
    )

    dis = a.disorder
    if dis is not None and dis.in_disorder:
        out.append("")
        out.append(
            f"**Read this score weakly here.** The position is in a {dis.basis} "
            "disordered region. AlphaMissense takes its structural context from "
            "AlphaFold, which has no dependable fold to give at such a position, "
            "and it was calibrated against ClinVar, where a mechanism that runs "
            "through aggregation or through a disordered binding element is "
            "under-represented. Weigh it against what the region binds and what "
            "the position does, above, rather than on its own."
        )
        if (
            path.label == "likely benign"
            and a.protein.accession != FALSE_NEGATIVE_ACCESSION
        ):
            out.append("")
            out.append(
                "**A benign class in disorder is weak evidence of tolerance.** The "
                f"documented failure: {FALSE_NEGATIVE}."
            )
    return out


#: Which axis a literature claim is filed under, in report order.
_LIT_SECTIONS = (
    ("function", "Function"),
    ("structure", "Structure"),
    ("interaction", "Protein-protein interactions"),
    ("modification", "Post-translational modification"),
    ("clinical", "Clinical and population reports"),
)


def _plural(n: int, noun: str) -> str:
    """"1 paper" or "4 papers". The verb belongs to the sentence, not here."""
    return f"1 {noun}" if n == 1 else f"{n} {noun}s"


def _was(n: int) -> str:
    return "was" if n == 1 else "were"


def _literature_section(a: Assessment) -> list[str]:
    """What papers say, with the sentence that says it.

    The quote is the point of this section, so it is rendered as a block quote and
    the model's one-line reading sits above it rather than replacing it. A reader who
    trusts nothing else here can still read the sentences and judge for themselves,
    which is the only form in which machine extraction belongs in a report like this.
    """
    lit = a.literature
    out: list[str] = ["## Reported in the literature", ""]
    if lit is None:
        return out

    if not lit.ran:
        out.append(f"Not available: {lit.skipped}.")
        return out

    if not lit.claims:
        out.append(
            f"`{lit.model}` read {_plural(lit.considered, 'paper')} and found "
            f"nothing it could "
            f"quote about {a.substitution.wt}{a.substitution.pos}. "
            + (f"{_plural(lit.discarded, 'candidate claim')} "
               f"{_was(lit.discarded)} discarded for want of a quote that matched "
               "the retrieved text. " if lit.discarded else "")
            + "An empty result here is common and means only that the keyword search "
            "and the extractor between them found nothing, not that nothing is "
            "published."
        )
        out.append("")
        out.extend(_literature_queries(lit))
        return out

    full, abstracts = lit.full_text_read, lit.considered - lit.full_text_read
    depths = ", ".join(
        part for part in (
            f"{full} as full text" if full else "",
            f"{abstracts} as abstracts" if abstracts else "",
        ) if part
    )
    out.append(
        f"> **Machine-extracted. The quotes are the evidence.** `{lit.model}` read "
        f"{_plural(lit.considered, 'paper')} ({depths}) and "
        f"{_plural(len(lit.claims), 'claim')} survived. Every one carries a sentence "
        f"that was checked, character for character, against the text actually "
        f"retrieved; "
        + (f"{_plural(lit.discarded, 'claim')} {_was(lit.discarded)} discarded "
           "because the quote could not be found. "
           if lit.discarded else "none were discarded. ")
        + "No curator has seen any of this. The one-line reading is the model's "
        "paraphrase; the block quote is the paper."
    )
    out.append("")
    if preprints := lit.preprint_claims:
        out.append(
            f"**{_plural(len(preprints), 'claim')} below {_was(len(preprints))} "
            "taken from a preprint**, which Europe PMC indexes alongside published "
            "articles. A preprint is real work that nobody has refereed, so it is "
            "shown, marked, and never allowed to displace a refereed paper in the "
            "bottom line. It is also outside the retraction notices this tool "
            "watches, which cover published articles."
        )
        out.append("")
    if nd := lit.restrictive_licences:
        out.append(
            f"**One or more papers here carry a no-derivatives licence "
            f"({', '.join(nd)}).** The quotes are quotations and the paraphrase "
            "beside them is the model's. Whether a paraphrase of a no-derivatives "
            "article is a derivative is not settled, and this tool does not decide "
            "it: the licence is printed so a commercial reader can make their own "
            "call. See NOTICE.md."
        )
        out.append("")

    for axis, title in _LIT_SECTIONS:
        claims = lit.for_axis(axis)
        if not claims:
            continue
        out.append(f"### {title}")
        out.append("")
        for claim in sorted(claims, key=lambda c: c.scope != "this_substitution"):
            marks = [f"read as {claim.depth}"]
            if claim.license:
                marks.append(f"licence {claim.license}")
            out.append(
                f"- **{claim.scope_phrase}.**"
                + (" **Preprint, not peer-reviewed.**" if claim.preprint else "")
                + f" {claim.finding} "
                + f"([{claim.cite}]({claim.url}), {', '.join(marks)})"
            )
            out.append("")
            out.append(f"  > {claim.quote}")
            out.append("")

    if lit.discard_notes:
        out.append("What was thrown away:")
        out.append("")
        for note in lit.discard_notes[:10]:
            out.append(f"- {note}")
        out.append("")
        out.append(
            "A discarded claim is deleted, not downgraded. If the model cannot point "
            "at the sentence, there is nothing to weigh."
        )
        out.append("")

    out.extend(_literature_queries(lit))
    return out


def _literature_queries(lit: Literature) -> list[str]:
    """What was searched, so a reader can judge the papers that came back."""
    runs = lit.queries
    if not runs:
        return []
    out = ["What was searched, in falling order of precision:", ""]
    out.append("| Query | Papers in Europe PMC | Read here |")
    out.append("|---|---|---|")
    for run in runs:
        out.append(f"| {run.label} | {run.hits} | {run.contributed} |")
    out.append("")
    out.append(
        "Abstracts are read for everything and full text only for the open-access "
        "subset, through the Europe PMC API. See NOTICE.md, standing rule 3."
    )
    return out


def _disorder_section(a: Assessment) -> list[str]:
    """What a disordered position can still be told about.

    This section exists because the two sections above it go quiet in exactly the
    same place. Conservation reads high entropy as tolerance, structure declines
    below pLDDT 70, and both are at their least useful for the roughly one residue
    in three that sits in disorder. What replaces them is not a score. It is the
    binding elements a curator has drawn over the region, whether the region folds
    when it binds, and the arithmetic of what the substitution does to the bulk
    chemistry the region runs on.
    """
    dis = a.disorder
    sub = a.substitution
    out: list[str] = []
    w = out.append

    if dis is None:
        if a.disorder_note:
            w("## Disordered-region context")
            w("")
            w(f"Not available: {a.disorder_note}")
            w("")
        return out

    w("## Disordered-region context")
    w("")

    if not dis.ran:
        w(f"Not available: {dis.skipped}")
        w("")
        return out

    if not dis.in_disorder:
        w(f"Neither curated disorder nor MobiDB-lite's prediction covers position "
          f"{sub.pos}, so the structural section above is the one to use.")
        w("")
        return out

    region = dis.region
    where = f"residues {region}, {region.length} long" if region is not None else "here"
    if dis.basis == "curated":
        w(f"**Position {sub.pos} is in curated disorder** ({where}): a curator "
          "recorded the region from an experiment on this protein, so this is not "
          "a prediction.")
    else:
        w(f"**Position {sub.pos} is in predicted disorder** ({where}), from "
          "MobiDB-lite, a consensus of several disorder predictors. No curator has "
          "recorded the region, so treat the boundaries loosely.")
    w("")

    if dis.mode:
        if dis.mode == "folds on binding":
            w("- **The region folds when it binds.** It behaves locally like a "
              "domain while bound, which is the case where one residue can carry "
              "the contact by itself.")
        else:
            w("- **The region stays disordered while bound.** The contact is spread "
              "along the chain, so a single substitution is more likely to be "
              "absorbed.")
    else:
        w("- Nothing records whether the region folds when it binds, which is the "
          "fact that would decide how much one residue in it can matter.")

    if dis.binding:
        w("")
        w("### What the region binds")
        w("")
        w("| Residues | Width | Covers this position | Source |")
        w("|---|---|---|---|")
        for element in sorted(dis.binding, key=lambda b: b.region.length):
            source = (
                ", ".join(element.curated_by) if element.is_curated
                else f"{element.predicted_by} (prediction)"
            )
            if element.restricted_sources:
                source += " - non-commercial terms"
            covers = "yes" if element.region.covers(sub.pos) else "no"
            w(f"| {element.region} | {element.region.length} | {covers} | {source} |")
        w("")
        if dis.curated_binding:
            w("A linear interacting peptide is the short stretch of a disordered "
              "region that does the binding. Each one here was drawn by a curator "
              "from a published experiment, and the resource that drew it is "
              "named.")
            if restricted := sorted(
                {s for b in dis.binding for s in b.restricted_sources}
            ):
                w("")
                w(f"**{', '.join(restricted)} is non-commercial.** Check its terms "
                  "before relying on the row it contributed in commercial work. "
                  "Every other row above is CC BY.")
        else:
            w("No curator has drawn a binding element over this position. The rows "
              "above are ANCHOR's prediction, which is a statement about the "
              "sequence.")
        w("")
    else:
        w("- No binding element is drawn over this position, curated or "
          "predicted: the region is disordered, but nothing records it binding "
          "anything here.")
        w("")

    if dis.flavours:
        w("### What the chemistry depends on")
        w("")
        for flavour in dis.flavours:
            w(f"- **{flavour.kind}** ({flavour.region}): {flavour.because}")
        w("")
        w("These classes come from MobiDB-lite's sub-features, which are computed "
          "from composition. They say what the region is built from, not what it "
          "does.")
        w("")

    if (chem := dis.chemistry) is not None:
        w("### What this substitution moves")
        w("")
        w(f"Counted over {chem.window} ({chem.length} residues), before and after "
          f"{sub.wt}{sub.pos}{sub.mt}:")
        w("")
        w("| Property | Before | After |")
        w("|---|---|---|")
        w(f"| Positive (K, R) | {chem.positive_before} | {chem.positive_after} |")
        w(f"| Negative (D, E) | {chem.negative_before} | {chem.negative_after} |")
        w(f"| Net charge | {chem.net_before:+d} | {chem.net_after:+d} |")
        w(f"| Net charge per residue | {chem.ncpr_before:+.3f} | "
          f"{chem.ncpr_after:+.3f} |")
        w(f"| Proline | {chem.proline_before} | {chem.proline_after} |")
        w(f"| Aromatic (F, W, Y) | {chem.aromatic_before} | {chem.aromatic_after} |")
        w("")
        if chem.is_charge_reversal:
            w("**This is a charge reversal**: one charge is replaced by the "
              "opposite charge, which is the largest move a single residue can "
              "make to the numbers above.")
        elif chem.charge_moved:
            w(f"The net charge of the region moves by "
              f"{chem.net_after - chem.net_before:+d}.")
        elif chem.proline_before != chem.proline_after:
            w(f"The charge is unchanged, but the proline count moves by "
              f"{chem.proline_after - chem.proline_before:+d}.")
        elif chem.aromatic_before != chem.aromatic_after:
            w(f"Charge and proline are unchanged; the aromatic count moves by "
              f"{chem.aromatic_after - chem.aromatic_before:+d}.")
        else:
            w("None of these counts changes, so the substitution does not move the "
              "bulk chemistry of the region.")
        w("")
        if verdict := _chemistry_against_flavours(a):
            for line in verdict:
                w(line)
            w("")
        w("Histidine is counted as neutral throughout, because it titrates near pH "
          "7 and counting it either way would make these numbers look more certain "
          "than they are.")
        w("")

    return out


def _chemistry_against_flavours(a: Assessment) -> list[str]:
    """Read the arithmetic against what the region is built from.

    The two facts are only worth printing together. A region that MobiDB calls
    proline-rich and a substitution that removes a proline are each unremarkable
    alone; together they say the change lands on the property the region runs on.
    This is the one inference in the section, and it is stated as a match between
    two retrieved facts rather than as a score.
    """
    dis = a.disorder
    if dis is None or (chem := dis.chemistry) is None or not dis.flavours:
        return []
    kinds = {f.kind for f in dis.flavours}
    hits: list[str] = []

    if "proline-rich" in kinds and chem.proline_after < chem.proline_before:
        hits.append(
            "it removes a proline from a region MobiDB calls proline-rich, where "
            "proline content is what keeps the chain extended and what SH3 and WW "
            "domains read"
        )
    elif "proline-rich" in kinds and chem.proline_after > chem.proline_before:
        hits.append(
            "it adds a proline to a region that is already proline-rich, which "
            "makes the chain more extended rather than less"
        )

    if "polyampholyte" in kinds and chem.charged_before != chem.charged_after:
        hits.append(
            "it changes whether this residue is charged, in a region whose "
            "behaviour depends on how positive and negative charges are mixed "
            "along the sequence"
        )
    if "net positive" in kinds and chem.net_after < chem.net_before:
        hits.append(
            "it takes positive charge out of a region that works by being net "
            "positive, which is usually how such a region finds a nucleic acid or "
            "an acidic partner"
        )
    if "net negative" in kinds and chem.net_after > chem.net_before:
        hits.append(
            "it takes negative charge out of a region that works by being net "
            "negative"
        )

    if not hits:
        return [
            "**The change does not land on what the region is built from**, so on "
            "this evidence it is a poor candidate for a loss of the region's bulk "
            "behaviour. It can still break a specific contact, which is what the "
            "binding elements are for."
        ]
    return [
        "**The change lands on what the region is built from**, in that "
        + "; and ".join(hits)
        + ". That is a match between two retrieved facts, not a prediction of the "
        "size of the effect."
    ]
