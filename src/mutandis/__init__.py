"""mutandis: assess a single point mutation in any protein.

The package is deliberately split so that the parts which compute numbers have no
dependency on any language model. :mod:`mutandis.notation`, :mod:`mutandis.uniprot`,
:mod:`mutandis.structure` and :mod:`mutandis.evidence` are a plain library: given a
protein and a substitution they retrieve evidence, compute geometry, and grade what
they found. Narration lives outside them.

That boundary is the one design decision in the project that is hard to reverse, so
it is enforced by layout rather than by convention. See SCOPING.md section 7.
"""

from __future__ import annotations

__version__ = "0.1.0"

from mutandis.evidence import AxisConfidence, Tier
from mutandis.notation import NotationError, SequenceMismatch, Substitution, parse

__all__ = [
    "__version__",
    "parse",
    "Substitution",
    "NotationError",
    "SequenceMismatch",
    "Tier",
    "AxisConfidence",
]
