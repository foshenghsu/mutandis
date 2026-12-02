"""Site-directed mutagenesis primer design against the user's own template.

**Why this takes a template file rather than fetching the gene.** A primer has to
anneal to the DNA actually in the tube. Most lab constructs are codon-optimised
synthetic genes, or a native gene in a particular vector, and neither matches the
genomic coding sequence a database would hand back. Designing against the native
CDS and presenting it as ready to order would produce primers that silently fail,
which is worse than producing none. So the template is supplied, and the tool
verifies that it really encodes this protein at this position before designing
anything.

The design is QuikChange-style: one complementary primer pair, the mismatch centred,
both strands carrying the change. Melting temperature uses the Stratagene formula
that the protocol itself specifies, which is not the formula a modern oligo
calculator uses — it is reported as what it is, because the protocol's >=78 C
threshold is calibrated against it and mixing the two gives a meaningless target.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from mutandis.codon import CODONS

__all__ = ["Primer", "TemplateError", "locate_codon", "design", "translate", "read_fasta"]

_COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")

#: Codon to residue, inverted from the genetic code in :mod:`mutandis.codon`.
_CODON_TO_AA: dict[str, str] = {
    codon: aa for aa, codons in CODONS.items() for codon in codons
}

#: The QuikChange protocol's own constraints.
MIN_LENGTH = 25
MAX_LENGTH = 45
TARGET_TM = 78.0
#: Residues either side of the mutation used to confirm the template encodes this
#: protein. Long enough to be unique in a plasmid, short enough to survive a tag or
#: a nearby silent difference.
ANCHOR = 10


class TemplateError(ValueError):
    """The template does not encode this protein at this position."""


def read_fasta(text: str) -> str:
    """The first sequence in a FASTA file, or the whole text if it has no header."""
    lines = [l.strip() for l in text.splitlines() if l.strip()]
    if not lines:
        raise TemplateError("the template file is empty")
    if lines[0].startswith(">"):
        out: list[str] = []
        for line in lines[1:]:
            if line.startswith(">"):
                break
            out.append(line)
        sequence = "".join(out)
    else:
        sequence = "".join(lines)
    sequence = "".join(c for c in sequence.upper() if not c.isspace())
    bad = set(sequence) - set("ACGTUN")
    if bad:
        raise TemplateError(
            f"the template contains characters that are not DNA: {sorted(bad)}. "
            "Give a nucleotide sequence, not a protein sequence"
        )
    return sequence.replace("U", "T")


def reverse_complement(dna: str) -> str:
    return dna.translate(_COMPLEMENT)[::-1]


def translate(dna: str) -> str:
    """Translate in frame from the first base. Unknown codons become 'X'."""
    return "".join(
        _CODON_TO_AA.get(dna[i : i + 3], "X") for i in range(0, len(dna) - 2, 3)
    )


@dataclass(slots=True)
class Primer:
    """One designed pair, with the numbers needed to judge it."""

    forward: str
    reverse: str
    codon_start: int
    old_codon: str
    new_codon: str
    strand: str
    warnings: list[str] = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.forward)

    @property
    def gc_fraction(self) -> float:
        return (self.forward.count("G") + self.forward.count("C")) / len(self.forward)

    @property
    def mismatch_fraction(self) -> float:
        return sum(
            1 for a, b in zip(self.old_codon, self.new_codon) if a != b
        ) / len(self.forward)

    @property
    def tm(self) -> float:
        """Stratagene's QuikChange formula, in degrees Celsius.

        Tm = 81.5 + 0.41(%GC) - 675/N - %mismatch. This is the formula the protocol
        specifies and the one its >=78 C guideline refers to. It is not a
        nearest-neighbour calculation and will not match an oligo vendor's quoted Tm.
        """
        return (
            81.5
            + 0.41 * (self.gc_fraction * 100)
            - 675 / len(self.forward)
            - self.mismatch_fraction * 100
        )


def locate_codon(template: str, protein: str, position: int) -> tuple[int, str]:
    """Find the codon encoding ``position``, searching all frames and both strands.

    Returns the 0-based index of the codon's first base in ``template`` as given,
    together with the strand the coding sequence runs on. Matching uses a window of
    the protein sequence around the position rather than the whole protein, so a
    construct carrying a tag, a truncation or a nearby silent change still resolves.

    Raises :class:`TemplateError` when no frame encodes this protein here, or when
    the codon found does not encode the expected residue.
    """
    start = max(0, position - 1 - ANCHOR)
    end = min(len(protein), position - 1 + ANCHOR + 1)
    window = protein[start:end]
    offset_in_window = (position - 1) - start

    if len(window) < 5:
        raise TemplateError(
            "the protein is too short to anchor the template search reliably"
        )

    for strand, dna in (("+", template), ("-", reverse_complement(template))):
        for frame in (0, 1, 2):
            peptide = translate(dna[frame:])
            index = peptide.find(window)
            if index < 0:
                continue
            if peptide.find(window, index + 1) >= 0:
                raise TemplateError(
                    f"the sequence around position {position} occurs more than once "
                    "in the template, so the target codon is ambiguous. Trim the "
                    "template to the single coding region"
                )
            residue_index = index + offset_in_window
            codon_start_on_strand = frame + residue_index * 3
            codon = dna[codon_start_on_strand : codon_start_on_strand + 3]
            if _CODON_TO_AA.get(codon) != protein[position - 1]:
                raise TemplateError(
                    f"the template codon {codon!r} encodes "
                    f"{_CODON_TO_AA.get(codon, '?')}, not {protein[position - 1]} as "
                    f"expected at position {position}"
                )
            if strand == "-":
                # Report the index in the template as the user supplied it.
                codon_start = len(template) - codon_start_on_strand - 3
                return codon_start, strand
            return codon_start_on_strand, strand

    raise TemplateError(
        f"no reading frame of the template encodes this protein around position "
        f"{position}. Check the template is the coding sequence for this protein, "
        "and that your numbering matches the UniProt entry"
    )


def choose_codon(residue: str, template: str) -> str:
    """Pick a codon for the new residue.

    The rule, stated so it can be overridden: among the codons for the residue,
    prefer the one whose GC content is closest to the template's own, since a
    codon wildly out of step with the construct tends to sit badly with the
    surrounding primer GC. Ties break towards more changed bases, because a
    multi-base change is harder to revert and easier to confirm by sequencing.

    This is a reasonable default, not codon optimisation. For expression work pick
    the codon from the host's usage table instead and pass it explicitly.
    """
    options = CODONS.get(residue.upper(), ())
    if not options:
        raise TemplateError(f"no codon is defined for residue {residue!r}")
    template_gc = (
        (template.count("G") + template.count("C")) / len(template) if template else 0.5
    )
    return min(
        options,
        key=lambda c: (
            abs(((c.count("G") + c.count("C")) / 3) - template_gc),
            -sum(1 for b in c if b in "GC"),
        ),
    )


def design(
    template: str,
    codon_start: int,
    new_codon: str,
    strand: str = "+",
    min_length: int = MIN_LENGTH,
    max_length: int = MAX_LENGTH,
    target_tm: float = TARGET_TM,
) -> Primer:
    """Build a complementary primer pair with the mutation centred.

    Lengths are grown symmetrically from the codon until the melting temperature
    reaches ``target_tm`` or ``max_length`` is hit, which is how the QuikChange
    protocol describes the process.
    """
    old_codon = template[codon_start : codon_start + 3]
    if len(old_codon) != 3:
        raise TemplateError("the target codon runs off the end of the template")
    if strand == "-":
        new_codon_on_template = reverse_complement(new_codon)
    else:
        new_codon_on_template = new_codon

    mutated = (
        template[:codon_start] + new_codon_on_template + template[codon_start + 3 :]
    )

    best: Primer | None = None
    for flank in range((min_length - 3) // 2, (max_length - 3) // 2 + 1):
        start = codon_start - flank
        stop = codon_start + 3 + flank
        if start < 0 or stop > len(mutated):
            break
        forward = mutated[start:stop]
        candidate = Primer(
            forward=forward,
            reverse=reverse_complement(forward),
            codon_start=codon_start,
            old_codon=old_codon,
            new_codon=new_codon_on_template,
            strand=strand,
        )
        best = candidate
        if candidate.tm >= target_tm:
            break

    if best is None:
        raise TemplateError(
            "the target codon is too close to the end of the template to flank. "
            "Supply more sequence either side of the mutation site"
        )

    best.warnings = _check(best, target_tm)
    return best


def _check(primer: Primer, target_tm: float) -> list[str]:
    """Flag the things that make a QuikChange primer fail, with the threshold named."""
    out: list[str] = []
    if primer.tm < target_tm:
        out.append(
            f"melting temperature is {primer.tm:.1f} C, below the protocol's "
            f"{target_tm:.0f} C guideline, and the primer is already at the "
            f"{primer.length} nt limit. Consider a different codon, or a protocol "
            "that does not require this Tm"
        )
    if primer.gc_fraction < 0.40:
        out.append(
            f"GC content is {primer.gc_fraction:.0%}; the protocol asks for at "
            "least 40%"
        )
    if primer.forward[-1] not in "GC" or primer.forward[0] not in "GC":
        out.append(
            "the protocol prefers primers that begin and end on G or C; this one "
            f"runs {primer.forward[0]}...{primer.forward[-1]}"
        )
    runs = _longest_run(primer.forward)
    if runs >= 5:
        out.append(f"contains a run of {runs} identical bases, which can misprime")
    return out


def _longest_run(dna: str) -> int:
    best = run = 1
    for a, b in zip(dna, dna[1:]):
        run = run + 1 if a == b else 1
        best = max(best, run)
    return best
