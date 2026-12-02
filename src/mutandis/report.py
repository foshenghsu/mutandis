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
      "hydropathy), not predictions. They describe the swap, and on their own they "
      "say nothing about whether this protein tolerates it.")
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
        w("This is a star alignment anchored on this protein, not a curated multiple "
          "alignment, and it reflects which organisms have been sequenced. Treat a "
          "small or taxonomically narrow cluster with suspicion.")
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
          "neighbour count, which is a coarse stand-in for a real "
          "solvent-accessibility calculation.")
        w("")
    elif a.structure_note:
        w("## Structural context")
        w("")
        w(f"Not available: {a.structure_note}")
        w("")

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
          "protein's own organism. Pick it from the host's usage table (CoCoPUTs). "
          "Kazusa is still the most-cited source and has been frozen since GenBank "
          "release 160.0 of 15 June 2007, so do not take frequencies from it.")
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
        "position relative to the regions, not for residue boundaries."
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
            f"narrow one is {region.span()}, {distance:.1f} A away measured between "
            "nearest heavy atoms."
        )
    else:
        out.append(
            f"**Position {sub.pos} is not in any annotated interaction region**, and "
            "no narrow region was close enough in the model to measure usefully."
        )
    out.append("")
    out.append(
        f"A region wider than {NARROW_REGION} residues is read as a mapped "
        "requirement rather than an interface. Those annotations usually come from "
        "truncation or deletion experiments, which show the protein needs that "
        "stretch to bind without showing which residues make the contact. Treat a "
        "hit in a wide region as a reason to look, not as a finding."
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
    rows.append("There is no single overall score, and that is deliberate. The four "
                "rows rest on different evidence, and one number over them would let "
                "a well-supported structural call carry an unsupported claim about "
                "interactions.")
    return "\n".join(rows)


def _not_assessed(a: Assessment) -> list[str]:
    lines = [
        "**Stability in kcal/mol.** No ddG is reported. That number belongs to "
        "ThermoMPNN or FoldX, and inventing one would be worse than omitting it.",
        "**Deep mutational scanning.** No DMS-calibrated fitness estimate is "
        "computed. Conservation across homologues is reported instead, which is a "
        "weaker and differently biased signal.",
        "**Pathogenicity.** No clinical interpretation is offered. For human "
        "variants use ClinVar and a calibrated predictor; ProtVar already assembles "
        "both.",
        "**Interface energetics.** The interaction section says whether the residue "
        "is in or near an annotated region. It does not say what changing it costs "
        "the partner: that needs co-complex structures and SKEMPI-calibrated "
        "prediction, neither of which this version runs.",
        "**Splicing and mRNA effects.** Not modelled, including for synonymous changes.",
    ]
    if a.literature is None:
        lines.append(
            "**The literature.** No publication search was run (pass --literature). "
            "UniProt's mutagenesis records are a shortcut that exists for some "
            "proteins and not others: in a thirteen-protein test, four had none at "
            "all, so their absence here means nothing."
        )
    elif not a.literature.ran:
        lines.append(
            f"**The literature.** The search was asked for but did not run: "
            f"{a.literature.skipped}."
        )
    else:
        lines.append(
            "**The rest of the literature.** Only the papers listed above were read, "
            "ranked by a keyword search. A paper that discusses this residue without "
            "naming it in the way the query expected was not seen."
        )
    if a.structure is None:
        lines.append(
            "**All structural geometry**, because no model was available for this entry."
        )
    return lines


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

    for axis, title in _LIT_SECTIONS:
        claims = lit.for_axis(axis)
        if not claims:
            continue
        out.append(f"### {title}")
        out.append("")
        for claim in sorted(claims, key=lambda c: c.scope != "this_substitution"):
            out.append(
                f"- **{claim.scope_phrase}.** {claim.finding} "
                f"([PMID:{claim.pmid}]({claim.url}), read as {claim.depth})"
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
