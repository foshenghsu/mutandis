"""Parsing and validating single-residue substitution notation.

The tool accepts the notations people actually type and write in papers, not just
formal HGVS. Everything is normalised to a :class:`Substitution`, which is then
checked against the real sequence before any prediction runs. A mutation that
cannot be verified against a sequence is refused rather than guessed at, because a
silent off-by-one in numbering invalidates every downstream number.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

__all__ = [
    "Substitution",
    "NotationError",
    "SequenceMismatch",
    "parse",
    "THREE_TO_ONE",
]

THREE_TO_ONE: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # Stop, in each of the spellings UniProt, HGVS and papers use.
    "TER": "*", "STOP": "*", "XAA": "X",
    # Selenocysteine and pyrrolysine appear in real sequences.
    "SEC": "U", "PYL": "O",
}

ONE_LETTER = set(THREE_TO_ONE.values())

#: Notations this tool deliberately does not handle. Matching one of these gives a
#: specific refusal rather than a generic parse failure, because the user is asking
#: for something real that is simply out of scope.
_OUT_OF_SCOPE = (
    (re.compile(r"del|dup|ins|fs|ext", re.I),
     "indels, duplications, frameshifts and extensions are out of scope: "
     "this tool models single-residue substitutions only"),
    (re.compile(r"^\s*[cgmnr]\.", re.I),
     "this looks like a nucleotide-level HGVS description. Give the protein-level "
     "change (for example p.Asp156Ala or D156A), or map it first"),
    (re.compile(r"\d+\s*[-_]\s*\d+"),
     "a residue range is out of scope: give one position"),
)

_THREE = "|".join(sorted(THREE_TO_ONE, key=len, reverse=True))
_ONE = "".join(sorted(ONE_LETTER - {"*"}))

_PATTERNS = (
    # p.Asp156Ala / Asp156Ala / p.(Asp156Ala)
    re.compile(rf"^(?P<wt>{_THREE})(?P<pos>\d+)(?P<mt>{_THREE}|\*)$", re.I),
    # D156A / p.D156A / p.(D156A)
    re.compile(rf"^(?P<wt>[{_ONE}])(?P<pos>\d+)(?P<mt>[{_ONE}]|\*)$", re.I),
)

#: Loose forms that are missing the wild-type residue. These parse, but the
#: wild-type is filled in from the sequence rather than checked against it, so the
#: result is marked as unverified in the report.
_PATTERNS_NO_WT = (
    re.compile(rf"^(?P<pos>\d+)(?P<mt>{_THREE}|\*)$", re.I),
    re.compile(rf"^(?P<pos>\d+)(?P<mt>[{_ONE}]|\*)$", re.I),
)


class NotationError(ValueError):
    """The input is not a single-residue substitution this tool can read."""


class SequenceMismatch(ValueError):
    """The wild-type residue given does not match the sequence at that position.

    This is nearly always a numbering problem: a different isoform, a construct
    numbered from the mature protein rather than the precursor, or a paper using
    its own convention. It is raised rather than warned about because every
    structural and evolutionary number downstream would be computed at the wrong
    residue.
    """


@dataclass(frozen=True, slots=True)
class Substitution:
    """One residue substitution, normalised.

    ``wt`` is the single-letter wild-type residue, ``pos`` is 1-based in the
    sequence it was verified against, ``mt`` is the single-letter replacement
    (``*`` for a stop). ``wt_from_sequence`` records that the wild-type was taken
    from the sequence instead of supplied, so nothing checked the numbering.
    """

    wt: str
    pos: int
    mt: str
    wt_from_sequence: bool = False

    def __str__(self) -> str:
        return f"{self.wt}{self.pos}{self.mt}"

    @property
    def is_synonymous(self) -> bool:
        """True when the substitution does not change the residue.

        At the protein level this is a no-op, but the DNA change behind it may not
        be: see the codon-usage and splicing parts of the report.
        """
        return self.wt == self.mt

    @property
    def is_nonsense(self) -> bool:
        return self.mt == "*"

    def hgvs(self) -> str:
        """The formal HGVS protein form, for citing in a methods section."""
        one_to_three = {v: k.capitalize() for k, v in THREE_TO_ONE.items()}
        wt = one_to_three.get(self.wt, self.wt)
        mt = "Ter" if self.mt == "*" else one_to_three.get(self.mt, self.mt)
        return f"p.{wt}{self.pos}{mt}"


def _normalise(raw: str) -> str:
    text = raw.strip().replace(" ", "")
    text = re.sub(r"^p\.", "", text, flags=re.I)
    if text.startswith("(") and text.endswith(")"):
        text = text[1:-1]
    return text


def parse(raw: str, sequence: str | None = None) -> Substitution:
    """Read a substitution from text, verifying it against ``sequence`` if given.

    Accepts ``D156A``, ``p.D156A``, ``Asp156Ala``, ``p.Asp156Ala``, ``p.(Asp156Ala)``
    and the lower-case versions of each, plus ``156A``-style input with no
    wild-type residue when a sequence is available to fill it in.

    Raises :class:`NotationError` for anything else and :class:`SequenceMismatch`
    when the stated wild-type residue is not what the sequence holds.
    """
    if not raw or not raw.strip():
        raise NotationError("no mutation given")

    text = _normalise(raw)

    for pattern, reason in _OUT_OF_SCOPE:
        if pattern.search(text):
            raise NotationError(f"{raw!r}: {reason}")

    for pattern in _PATTERNS:
        if (m := pattern.match(text)) is not None:
            wt = _one_letter(m.group("wt"))
            mt = _one_letter(m.group("mt"))
            pos = int(m.group("pos"))
            sub = Substitution(wt=wt, pos=pos, mt=mt)
            if sequence is not None:
                _verify(sub, sequence)
            return sub

    for pattern in _PATTERNS_NO_WT:
        if (m := pattern.match(text)) is not None:
            pos = int(m.group("pos"))
            mt = _one_letter(m.group("mt"))
            if sequence is None:
                raise NotationError(
                    f"{raw!r} does not name the wild-type residue, so there is "
                    "nothing to check the numbering against. Write it as, for "
                    f"example, D{pos}{mt}"
                )
            _check_in_range(pos, sequence)
            return Substitution(
                wt=sequence[pos - 1], pos=pos, mt=mt, wt_from_sequence=True
            )

    raise NotationError(
        f"{raw!r} is not a substitution this tool can read. Use a form like "
        "D156A, p.Asp156Ala or p.(Asp156Ala)"
    )


def _one_letter(token: str) -> str:
    if token == "*":
        return "*"
    if len(token) == 1:
        return token.upper()
    return THREE_TO_ONE[token.upper()]


def _check_in_range(pos: int, sequence: str) -> None:
    if pos < 1:
        raise SequenceMismatch(f"position {pos} is not a residue number")
    if pos > len(sequence):
        raise SequenceMismatch(
            f"position {pos} is past the end of a {len(sequence)}-residue "
            "sequence. Check you have the isoform the numbering refers to"
        )


def _verify(sub: Substitution, sequence: str) -> None:
    _check_in_range(sub.pos, sequence)
    actual = sequence[sub.pos - 1]
    if actual == sub.wt:
        return

    hint = ""
    # The two numbering errors that account for most mismatches in practice: the
    # initiator methionine counted or not, and a signal peptide trimmed or not.
    for shift, label in ((1, "+1"), (-1, "-1")):
        idx = sub.pos - 1 + shift
        if 0 <= idx < len(sequence) and sequence[idx] == sub.wt:
            hint = (
                f" {sub.wt} is at position {idx + 1}, an offset of {label}, "
                "which usually means the numbering comes from a different "
                "construct or a trimmed precursor"
            )
            break
    else:
        matches = [i + 1 for i, aa in enumerate(sequence) if aa == sub.wt]
        if 1 <= len(matches) <= 6:
            hint = f" {sub.wt} occurs at {matches} in this sequence"

    raise SequenceMismatch(
        f"{sub} does not match the sequence: position {sub.pos} is {actual}, "
        f"not {sub.wt}.{hint}"
    )
