"""Evolutionary constraint at one position, computed from homologues.

This is the module that makes the tool useful outside the human variant databases.
For a bacterial enzyme with no mutagenesis records and no natural variants, how
conserved a residue is across homologues is the only evidence that exists, and
without it the tool can only repeat the annotation back.

**What this does, stated precisely, because the method matters more than the
number.** It takes the UniRef50 cluster the protein belongs to, retrieves the
members' sequences, aligns each one to the query protein pairwise, and reads off
which residue sits opposite the position of interest. Frequencies are tallied over
those pairwise alignments.

**That is a star alignment anchored on the query, not a multiple sequence
alignment.** A real MSA aligns every sequence to every other and would give
slightly different columns. The star approximation is standard, it is much cheaper,
and it is reliable for the thing being asked here — what is opposite *this* residue
— because the query is one of the two sequences in every alignment. It is not
reliable for anything requiring consistent columns across the whole family.

**The deeper caveat is sampling.** Conservation computed this way measures which
organisms have been sequenced and deposited, not evolutionary constraint directly. A
residue can look invariant because the cluster is forty strains of one genus. The
report states the cluster size and the taxonomic spread so the reader can judge.
"""

from __future__ import annotations

import math
import re
from collections import Counter
from dataclasses import dataclass, field

from mutandis.net import Fetcher, FetchError, NotFound

__all__ = ["Conservation", "compute", "CLUSTER_SEARCH"]

REST = "https://rest.uniprot.org"
CLUSTER_SEARCH = f"{REST}/uniref/search"

#: UniRef50 groups sequences at 50% identity, which is wide enough to span orders
#: and narrow enough that the alignments are trustworthy. UniRef90 is too close to
#: show constraint; a full homology search is a different and much heavier tool.
IDENTITY = "0.5"

#: Hard cap on sequences aligned. Beyond a couple of hundred the frequencies stop
#: moving and the run time stops being interactive.
MAX_HOMOLOGUES = 200

#: A member whose length is wildly different from the query is usually a fragment
#: or a fusion, and aligning it adds noise rather than signal.
MIN_LENGTH_RATIO = 0.6
MAX_LENGTH_RATIO = 1.6

#: Thresholds for the coarse label. Stated here, and quoted in the report, so the
#: label is a convention the reader can disagree with rather than a hidden rule.
INVARIANT_AT = 1.0
HIGHLY_CONSERVED_AT = 0.9
CONSERVED_AT = 0.7

_ENTRY_NAME = re.compile(r"^[A-Z0-9]+_[A-Z0-9]+$")


@dataclass(slots=True)
class Conservation:
    """What the homologues carry at one position."""

    position: int
    wild_type: str
    mutant: str
    cluster: str
    cluster_size: int
    aligned: int
    identical: int
    counts: Counter[str] = field(default_factory=Counter)
    organisms: int = 0
    gaps: int = 0

    @property
    def fraction_identical(self) -> float:
        return self.identical / self.aligned if self.aligned else 0.0

    @property
    def entropy(self) -> float:
        """Shannon entropy in bits over the residues actually observed.

        0 means every homologue carries the same residue. Around 4.3 bits is the
        maximum for twenty equally likely residues.
        """
        total = sum(self.counts.values())
        if not total:
            return 0.0
        value = -sum(
            (n / total) * math.log2(n / total) for n in self.counts.values() if n
        )
        # A single observed residue gives -0.0, which prints as "-0.00 bits".
        return 0.0 if value == 0 else value

    @property
    def mutant_seen(self) -> int:
        """How many homologues already carry the residue being substituted in.

        This is the most directly useful number in the module. If a third of the
        family already has the residue you are introducing, the substitution is
        very unlikely to be structurally fatal, whatever the rules say.
        """
        return self.counts.get(self.mutant, 0)

    @property
    def label(self) -> str:
        f = self.fraction_identical
        if f >= INVARIANT_AT:
            return "invariant"
        if f >= HIGHLY_CONSERVED_AT:
            return "highly conserved"
        if f >= CONSERVED_AT:
            return "conserved"
        return "variable"

    @property
    def is_usable(self) -> bool:
        """Below about thirty aligned sequences the frequencies are not worth quoting."""
        return self.aligned >= 30

    def alternatives(self, top: int = 5) -> list[tuple[str, int]]:
        return [
            (residue, n)
            for residue, n in self.counts.most_common(top + 1)
            if residue != self.wild_type
        ][:top]


def _cluster_id(accession: str, fetcher: Fetcher) -> tuple[str, int]:
    from urllib.parse import quote

    query = quote(f"(uniprot_id:{accession}) AND (identity:{IDENTITY})")
    payload = fetcher.json(
        f"{CLUSTER_SEARCH}?query={query}&size=1&fields=id,count", source="uniprot"
    )
    results = payload.get("results") or []
    if not results:
        raise NotFound(
            f"{accession} is not in any UniRef{int(float(IDENTITY) * 100)} cluster, "
            "so conservation cannot be computed"
        )
    entry = results[0]
    return str(entry["id"]), int(entry.get("memberCount") or 0)


def _member_names(cluster: str, fetcher: Fetcher, limit: int) -> list[str]:
    text = fetcher.text(
        f"{REST}/uniref/{cluster}/members?format=list&size={limit}",
        source="uniprot",
    )
    return [
        line.strip()
        for line in text.splitlines()
        if _ENTRY_NAME.match(line.strip())
    ]


def _fetch_sequences(names: list[str], fetcher: Fetcher) -> list[tuple[str, str]]:
    """Retrieve sequences for entry names, in chunks, as (name, sequence) pairs."""
    from urllib.parse import quote

    out: list[tuple[str, str]] = []
    chunk_size = 60
    for start in range(0, len(names), chunk_size):
        chunk = names[start : start + chunk_size]
        query = quote(" OR ".join(f"id:{n}" for n in chunk))
        try:
            fasta = fetcher.text(
                f"{REST}/uniprotkb/stream?query={query}&format=fasta",
                source="uniprot",
            )
        except FetchError:
            continue
        out.extend(_parse_fasta(fasta))
    return out


def _parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = ""
    parts: list[str] = []
    for line in text.splitlines():
        if line.startswith(">"):
            if name:
                records.append((name, "".join(parts)))
            name = line[1:].split()[0] if len(line) > 1 else "?"
            parts = []
        elif line.strip():
            parts.append(line.strip())
    if name:
        records.append((name, "".join(parts)))
    return records


def _organism_of(header: str) -> str:
    """The organism token from a UniProt FASTA id, e.g. sp|P00918|CAH2_HUMAN."""
    tail = header.rsplit("|", 1)[-1]
    return tail.split("_")[-1] if "_" in tail else ""


def compute(
    accession: str,
    sequence: str,
    position: int,
    mutant: str,
    fetcher: Fetcher,
    max_homologues: int = MAX_HOMOLOGUES,
) -> Conservation:
    """Tally what homologues carry at ``position``.

    Raises :class:`NotFound` when there is no cluster, and
    :class:`~mutandis.net.FetchError` when Biopython is missing, so the caller can
    degrade the conservation axis without losing the rest of the report.
    """
    try:
        from Bio.Align import PairwiseAligner, substitution_matrices
    except ImportError as exc:  # pragma: no cover - dependency is declared
        raise FetchError(
            "conservation needs biopython: pip install biopython"
        ) from exc

    cluster, cluster_size = _cluster_id(accession.split("-")[0], fetcher)
    names = _member_names(cluster, fetcher, max_homologues)
    records = _fetch_sequences(names, fetcher)

    query_length = len(sequence)
    usable = [
        (name, seq)
        for name, seq in records
        if seq
        and seq != sequence
        and MIN_LENGTH_RATIO <= len(seq) / query_length <= MAX_LENGTH_RATIO
    ]

    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.mode = "global"
    # Terminal gaps are free: a homologue with a longer N-terminal extension should
    # not be penalised for it, and penalising it distorts the alignment interior.
    # end_gap_score sets both ends on both sequences and is stable across the
    # Biopython versions that renamed the per-sequence attributes.
    aligner.end_gap_score = 0.0

    result = Conservation(
        position=position,
        wild_type=sequence[position - 1],
        mutant=mutant,
        cluster=cluster,
        cluster_size=cluster_size,
        aligned=0,
        identical=0,
    )
    organisms: set[str] = set()
    index = position - 1

    for name, homologue in usable:
        try:
            alignment = aligner.align(sequence, homologue)[0]
        except (ValueError, IndexError):
            continue
        residue = _residue_opposite(alignment, index, homologue)
        organisms.add(_organism_of(name))
        if residue is None:
            result.gaps += 1
            continue
        result.aligned += 1
        result.counts[residue] += 1
        if residue == result.wild_type:
            result.identical += 1

    result.organisms = len({o for o in organisms if o})
    return result


def _residue_opposite(alignment: object, index: int, homologue: str) -> str | None:
    """The homologue residue aligned to query index ``index``, or None for a gap.

    ``alignment.aligned`` gives matched blocks as paired coordinate ranges. Walking
    them is exact: no re-derivation of the alignment strings, so no off-by-one from
    counting gap characters.
    """
    blocks = getattr(alignment, "aligned", None)
    if blocks is None or len(blocks) < 2:
        return None
    for (q_start, q_end), (t_start, t_end) in zip(blocks[0], blocks[1]):
        if q_start <= index < q_end:
            offset = index - q_start
            target = t_start + offset
            if 0 <= target < len(homologue):
                residue = homologue[target]
                return residue if residue.isalpha() else None
            return None
    return None
