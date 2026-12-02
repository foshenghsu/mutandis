"""Structural context from an AlphaFold model.

This module computes two things the user cannot easily get from a database lookup:
how much the model should be trusted at the mutated residue, and how far that
residue sits from the nearest annotated functional site. Distance is measured
between nearest heavy atoms rather than between alpha carbons, because a long side
chain can reach into an active site from a backbone position that looks remote.

Two deliberate restraints:

* pLDDT is reported and used to gate, never averaged into anything. Below 70 the
  local geometry is unreliable, so a distance computed there is reported with that
  attached rather than silently used.
* Burial is estimated from heavy-atom neighbour counts, not from a real
  solvent-accessibility calculation. The number is coarse and labelled as coarse.
  A proper DSSP-based value is a later addition, not something to fake now.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from mutscope.net import Fetcher, NotFound

__all__ = ["Residue", "Model", "fetch_alphafold", "AF_API"]

AF_API = "https://alphafold.ebi.ac.uk/api/prediction"

#: Side-chain heavy atoms per residue, used to tell backbone from side chain.
_BACKBONE = {"N", "CA", "C", "O", "OXT"}

#: Neighbour counts above and below which burial is called with any confidence.
#: Calibrated loosely against the usual 25% relative-accessibility cut; treated as
#: a three-way split rather than a number, because that is all it supports.
_BURIED_AT = 20
_EXPOSED_AT = 11


@dataclass(slots=True)
class Residue:
    number: int
    name: str
    plddt: float
    atoms: list[tuple[str, float, float, float]] = field(default_factory=list)

    def side_chain(self) -> list[tuple[str, float, float, float]]:
        side = [a for a in self.atoms if a[0] not in _BACKBONE]
        # Glycine and alanine have little or no side chain; fall back to CB then CA
        # so a distance can still be computed.
        return side or [a for a in self.atoms if a[0] in ("CB", "CA")]

    def min_distance_to(self, other: "Residue") -> float:
        best = math.inf
        for _, ax, ay, az in self.atoms:
            for _, bx, by, bz in other.atoms:
                d = math.dist((ax, ay, az), (bx, by, bz))
                if d < best:
                    best = d
        return best


@dataclass(slots=True)
class Model:
    """A parsed structure model, keyed by residue number."""

    source: str
    url: str
    residues: dict[int, Residue]
    mean_plddt: float

    def get(self, pos: int) -> Residue | None:
        return self.residues.get(pos)

    def neighbour_count(self, pos: int, radius: float = 8.0) -> int | None:
        """Heavy atoms of other residues within ``radius`` of this side chain.

        A coarse stand-in for burial. Returns ``None`` when the residue is absent.
        """
        residue = self.residues.get(pos)
        if residue is None:
            return None
        probe = residue.side_chain()
        if not probe:
            return None
        count = 0
        for number, other in self.residues.items():
            if number == pos:
                continue
            for _, bx, by, bz in other.atoms:
                if any(
                    math.dist((ax, ay, az), (bx, by, bz)) <= radius
                    for _, ax, ay, az in probe
                ):
                    count += 1
                    break
        return count

    def burial(self, pos: int) -> tuple[str, int] | None:
        """A three-way burial call with the neighbour count it rests on."""
        count = self.neighbour_count(pos)
        if count is None:
            return None
        if count >= _BURIED_AT:
            return "buried", count
        if count <= _EXPOSED_AT:
            return "exposed", count
        return "partly buried", count

    def nearest(
        self, pos: int, targets: list[int]
    ) -> tuple[int, float] | None:
        """The closest *other* residue in ``targets``, by nearest heavy atoms.

        ``pos`` itself is never returned. A residue that is its own nearest site
        would give a meaningless 0.0 A reading, and the caller needs to say "this
        position is the site" rather than "it is 0 A from the site".
        """
        residue = self.residues.get(pos)
        if residue is None:
            return None
        best: tuple[int, float] | None = None
        for target in targets:
            if target == pos:
                continue
            other = self.residues.get(target)
            if other is None:
                continue
            d = residue.min_distance_to(other)
            if best is None or d < best[1]:
                best = (target, d)
        return best


def fetch_alphafold(accession: str, fetcher: Fetcher) -> Model:
    """Retrieve and parse the AlphaFold DB model for one accession.

    Raises :class:`NotFound` when there is no model, which is a real answer for
    many proteins rather than a failure: the report then says the structural axis
    could not be assessed instead of inventing one.
    """
    base = accession.split("-")[0].upper()
    try:
        entries = fetcher.json(f"{AF_API}/{base}", source="alphafold")
    except NotFound:
        raise NotFound(
            f"AlphaFold DB holds no model for {base}. Structural questions cannot "
            "be answered without one; supply a PDB entry instead"
        ) from None

    if not entries:
        raise NotFound(f"AlphaFold DB returned no model for {base}")

    entry = entries[0]
    pdb_url = entry.get("pdbUrl")
    if not pdb_url:
        raise NotFound(f"AlphaFold entry for {base} carries no PDB coordinates")

    text = fetcher.text(pdb_url, source="alphafold")
    residues = _parse_pdb(text)
    if not residues:
        raise NotFound(f"could not read coordinates from {pdb_url}")

    mean = sum(r.plddt for r in residues.values()) / len(residues)
    return Model(source="AlphaFold DB", url=pdb_url, residues=residues, mean_plddt=mean)


def _parse_pdb(text: str) -> dict[int, Residue]:
    """Read ATOM records. In AlphaFold models the B-factor column holds pLDDT.

    Only chain A is read: AlphaFold DB models are single-chain, and taking atoms
    from an unexpected chain would corrupt the distance calculations.
    """
    residues: dict[int, Residue] = {}
    for line in text.splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[21] not in (" ", "A"):
            continue
        element = line[76:78].strip()
        if element == "H":
            continue
        try:
            number = int(line[22:26])
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            plddt = float(line[60:66])
        except ValueError:
            continue
        name = line[12:16].strip()
        residue = residues.get(number)
        if residue is None:
            residue = Residue(number=number, name=line[17:20].strip(), plddt=plddt)
            residues[number] = residue
        residue.atoms.append((name, x, y, z))
    return residues
