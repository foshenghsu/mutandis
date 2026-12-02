"""Amino acid properties and the BLOSUM62 matrix.

These are published constants, not predictions, so they are held in the repository
rather than fetched. Each carries its source. They are used for the chemical
description of a substitution, which is context for the reader, never a score: a
conservative BLOSUM swap at a catalytic residue is still fatal, and a radical swap
on a disordered surface loop is often silent.
"""

from __future__ import annotations

__all__ = [
    "VOLUME",
    "HYDROPATHY",
    "CHARGE",
    "blosum62",
    "describe_substitution",
    "MODIFIABLE",
]

#: Residue volumes in cubic angstroms. Zamyatnin AA, Annu Rev Biophys Bioeng
#: 1984;13:145-165.
VOLUME: dict[str, float] = {
    "A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5,
    "Q": 143.8, "E": 138.4, "G": 60.1, "H": 153.2, "I": 166.7,
    "L": 166.7, "K": 168.6, "M": 162.9, "F": 189.9, "P": 112.7,
    "S": 89.0, "T": 116.1, "W": 227.8, "Y": 193.6, "V": 140.0,
}

#: Kyte-Doolittle hydropathy. Kyte J, Doolittle RF, J Mol Biol 1982;157:105-132.
HYDROPATHY: dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

#: Formal charge at pH 7. Histidine is 0 here with a note, because its pKa near 6
#: means its state depends on the local environment.
CHARGE: dict[str, int] = {
    "D": -1, "E": -1, "K": 1, "R": 1,
    **{aa: 0 for aa in "ACFGHILMNPQSTVWY"},
}

#: Residues that carry common post-translational modifications, with the
#: modification types UniProt records on them. Used to spot a substitution that
#: removes or creates a modifiable residue.
MODIFIABLE: dict[str, tuple[str, ...]] = {
    "S": ("phosphorylation", "O-glycosylation"),
    "T": ("phosphorylation", "O-glycosylation"),
    "Y": ("phosphorylation", "sulfation", "nitration"),
    "K": ("acetylation", "methylation", "ubiquitination", "SUMOylation", "hydroxylation"),
    "R": ("methylation", "citrullination"),
    "N": ("N-glycosylation", "deamidation"),
    "C": ("palmitoylation", "prenylation", "S-nitrosylation", "disulfide bond"),
    "H": ("phosphorylation",),
    "P": ("hydroxylation",),
    "G": ("myristoylation",),
}

_ORDER = "ARNDCQEGHILKMFPSTWYV"

_BLOSUM62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""

_BLOSUM62: dict[tuple[str, str], int] = {}
for _row, _line in zip(_ORDER, _BLOSUM62_ROWS.strip().splitlines()):
    for _col, _value in zip(_ORDER, _line.split()):
        _BLOSUM62[(_row, _col)] = int(_value)


def blosum62(a: str, b: str) -> int | None:
    """BLOSUM62 score for a substitution, or ``None`` outside the standard 20.

    Henikoff S, Henikoff JG. PNAS 1992;89:10915-10919.
    """
    return _BLOSUM62.get((a.upper(), b.upper()))


def describe_substitution(wt: str, mt: str) -> list[str]:
    """Plain statements about what the swap changes chemically.

    Only differences large enough to matter are mentioned, so an empty list means
    the substitution is chemically unremarkable, which is itself informative.
    """
    notes: list[str] = []

    if mt == "*":
        return ["introduces a stop codon, truncating the protein at this position"]

    score = blosum62(wt, mt)
    if score is not None:
        if score >= 1:
            notes.append(f"chemically conservative (BLOSUM62 {score:+d})")
        elif score <= -3:
            notes.append(f"chemically radical (BLOSUM62 {score:+d})")
        else:
            notes.append(f"chemically moderate (BLOSUM62 {score:+d})")

    if wt in VOLUME and mt in VOLUME:
        delta = VOLUME[mt] - VOLUME[wt]
        if abs(delta) >= 40:
            direction = "larger" if delta > 0 else "smaller"
            notes.append(f"side chain {abs(delta):.0f} A3 {direction}")

    wt_charge, mt_charge = CHARGE.get(wt, 0), CHARGE.get(mt, 0)
    if wt_charge != mt_charge:
        if wt_charge and mt_charge:
            notes.append("reverses the formal charge")
        elif mt_charge:
            notes.append(f"introduces a {'positive' if mt_charge > 0 else 'negative'} charge")
        else:
            notes.append("removes a formal charge")
    if "H" in (wt, mt) and wt != mt:
        notes.append("histidine is involved, whose charge depends on the local pKa")

    if wt in HYDROPATHY and mt in HYDROPATHY:
        delta = HYDROPATHY[mt] - HYDROPATHY[wt]
        if abs(delta) >= 4:
            direction = "more hydrophobic" if delta > 0 else "more polar"
            notes.append(f"markedly {direction} (Kyte-Doolittle {delta:+.1f})")

    if mt == "P":
        notes.append("proline cannot donate a backbone amide hydrogen bond and "
                     "restricts backbone geometry, so it is poorly tolerated in "
                     "helices and strands")
    if wt == "P":
        notes.append("removes a proline, relaxing a backbone constraint that may be structural")
    if mt == "G":
        notes.append("glycine adds backbone flexibility and removes the side chain entirely")
    if wt == "G":
        notes.append("replaces a glycine, which often occupies positions where no side chain fits")
    if wt == "C":
        notes.append("removes a cysteine, which may be in a disulfide or a metal site")

    return notes
