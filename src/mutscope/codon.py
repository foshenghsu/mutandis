"""The standard genetic code, for the construct side of the tool.

Codon usage is treated as two separate jobs, and only the first is done here.

The first job is construct design: when you have decided on a substitution, which
codon should the primer carry? That needs the expression host's usage table, not the
source organism's, and it is a real question with a real answer.

The second job is predicting the effect of a synonymous change on the protein's own
expression. That is much harder and is not attempted: the literature on codon usage
and translation efficiency does not support a per-variant number, and producing one
would be exactly the kind of invented figure this tool is built to avoid.

Note on sources: Kazusa, still the most-cited codon usage database, has been frozen
since GenBank release 160.0 of 15 June 2007. Use CoCoPUTs instead for any frequency
claim. This module holds only the code itself, which does not change.
"""

from __future__ import annotations

__all__ = ["CODONS", "codons_for", "STOP_CODONS"]

CODONS: dict[str, tuple[str, ...]] = {
    "A": ("GCT", "GCC", "GCA", "GCG"),
    "R": ("CGT", "CGC", "CGA", "CGG", "AGA", "AGG"),
    "N": ("AAT", "AAC"),
    "D": ("GAT", "GAC"),
    "C": ("TGT", "TGC"),
    "Q": ("CAA", "CAG"),
    "E": ("GAA", "GAG"),
    "G": ("GGT", "GGC", "GGA", "GGG"),
    "H": ("CAT", "CAC"),
    "I": ("ATT", "ATC", "ATA"),
    "L": ("TTA", "TTG", "CTT", "CTC", "CTA", "CTG"),
    "K": ("AAA", "AAG"),
    "M": ("ATG",),
    "F": ("TTT", "TTC"),
    "P": ("CCT", "CCC", "CCA", "CCG"),
    "S": ("TCT", "TCC", "TCA", "TCG", "AGT", "AGC"),
    "T": ("ACT", "ACC", "ACA", "ACG"),
    "W": ("TGG",),
    "Y": ("TAT", "TAC"),
    "V": ("GTT", "GTC", "GTA", "GTG"),
    "*": ("TAA", "TAG", "TGA"),
}

STOP_CODONS = CODONS["*"]


def codons_for(residue: str) -> tuple[str, ...]:
    return CODONS.get(residue.upper(), ())
