"""Watching an assessment for the changes that would change your mind.

A report is a photograph of the evidence on the day it was written. The evidence
moves: UniProt revises sequences and annotations every eight weeks, papers are
retracted, and a curator eventually reads the paper that settles the question. None
of that reaches you. You keep the report, and it keeps looking right.

This module records what the evidence looked like when the report was written, and
later tells you what moved. It is built around one rule: **report only what would
change a decision.** A tool that mails you every annotation edit gets filtered into
a folder nobody reads, and then it is worse than nothing, because you believe you
are being watched over.

So the four things that fire are:

1. **The sequence changed.** Position 94 is no longer the residue you named. Every
   primer, construct and conclusion downstream is misnumbered. This is the silent
   catastrophe, and I know of nothing else that warns about it.
2. **A paper you relied on was retracted**, or had an expression of concern
   published against it.
3. **The evidence tier moved.** An axis that rested on a curator's inference now
   rests on a measurement, or the record it rested on is gone.
4. **A new record appeared at the exact position**: a mutagenesis experiment, a
   population variant, or a functional-site annotation.

Everything else is a line under "For the record" and never a reason to interrupt
anyone. In particular, a reworded annotation is not an event: record identity is
built from positions and residues, never from the curator's prose.

Three deliberate limits.

The monitor never calls a language model. A watch runs unattended, and a step that
costs money and gives a different answer each time has no business running
unattended. Claims extracted by a model in the original report are still checked
for retraction, because that part is deterministic and it is the part that matters.

It re-runs the assessment with the same flags the baseline used, so a report taken
with ``--no-structure`` is never compared against one with a structure. That single
rule removes the whole class of false alarms where the tool reports its own
configuration back to you as a discovery.

And it compares only what it can recompute. An axis whose baseline tier came from a
model is left out of the tier comparison and said so, rather than being silently
downgraded on the next run.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path
from typing import Any
from urllib.parse import quote

from mutandis.assess import Assessment, assess
from mutandis.evidence import Tier
from mutandis.net import Fetcher, FetchError
from mutandis.notation import SequenceMismatch, parse
from mutandis.uniprot import Protein, fetch_protein

__all__ = [
    "Change",
    "CheckResult",
    "Severity",
    "Snapshot",
    "State",
    "StateError",
    "Watch",
    "EXIT_CHANGED",
    "EXIT_QUIET",
    "HISTORY",
    "baseline",
    "check",
    "compare",
    "default_state_path",
    "notice_from_record",
    "notices",
    "render",
    "snapshot",
]

#: Bumped only if the file layout changes in a way an older reader would misread.
STATE_VERSION = 1

UNIPROT = "https://rest.uniprot.org/uniprotkb"
EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"

#: PMIDs per Europe PMC request. The query is one URL, so this bounds its length.
PMID_BATCH = 25

#: Snapshots kept per watch. The history is the audit trail: it is how you answer
#: "what did the evidence say when I ordered those primers?". It is not large.
HISTORY = 24

#: ``--check`` exits 0 when nothing moved and this when something did, so a cron
#: line can be ``mutandis --check || notify`` without parsing the output.
EXIT_QUIET = 0
EXIT_CHANGED = 10

_AXIS_NAMES = {
    "function": "function",
    "structure": "structure",
    "interactions": "protein interactions",
    "ptm": "post-translational modification",
}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def default_state_path() -> Path:
    """Where the watch list lives.

    Not in the cache directory, deliberately. ``--clear-cache`` empties that, and
    losing the baseline would silently turn the next check into a first run, which
    reports nothing. A watch list is a record, not a cache.
    """
    base = os.environ.get("XDG_STATE_HOME") or Path.home() / ".local" / "state"
    return Path(base) / "mutandis" / "watch.json"


# ---------------------------------------------------------------------------
# What a change is
# ---------------------------------------------------------------------------


class Severity(str, Enum):
    """How much of the reader's attention a change has earned."""

    ACT = "act"      # the report is wrong now: stop before your next experiment
    READ = "read"    # the evidence moved in a way that could change the plan
    NOTE = "note"    # the record moved and nothing you relied on did

    @property
    def rank(self) -> int:
        return [Severity.ACT, Severity.READ, Severity.NOTE].index(self)

    @property
    def heading(self) -> str:
        return {
            Severity.ACT: "Act on this",
            Severity.READ: "Read this",
            Severity.NOTE: "For the record",
        }[self]


@dataclass(frozen=True, slots=True)
class Change:
    """One thing that moved, in the words the reader needs."""

    kind: str
    severity: Severity
    headline: str
    detail: str = ""
    was: str = ""
    now: str = ""


# ---------------------------------------------------------------------------
# What is remembered
# ---------------------------------------------------------------------------


@dataclass(slots=True)
class Snapshot:
    """The facts whose movement is worth reporting, and nothing else.

    Deliberately not the report text. Prose is rewritten constantly, and diffing it
    would bury the two or three changes a year that matter.
    """

    taken: str
    canonical_key: str
    sequence_version: int
    length: int
    residue: str
    entry_version: int = 0
    annotation_date: str = ""
    flags: dict[str, bool] = field(default_factory=dict)
    tiers: dict[str, str] = field(default_factory=dict)
    bottom_line: str = ""
    #: Record identity -> the label to print. The key holds positions and residues
    #: only, so a curator rewording a description is not a new record.
    records: dict[str, str] = field(default_factory=dict)
    pmids: list[str] = field(default_factory=list)
    #: PMID -> "retracted" | "concern" | "corrected", for those already known.
    flagged: dict[str, str] = field(default_factory=dict)
    #: Set when the assessment could not be rebuilt, after a renumbering. Identity
    #: is still tracked; tiers and records are not compared against it.
    partial: bool = False

    def to_dict(self) -> dict[str, Any]:
        return {
            "taken": self.taken,
            "canonical_key": self.canonical_key,
            "sequence_version": self.sequence_version,
            "length": self.length,
            "residue": self.residue,
            "entry_version": self.entry_version,
            "annotation_date": self.annotation_date,
            "flags": dict(self.flags),
            "tiers": dict(self.tiers),
            "bottom_line": self.bottom_line,
            "records": dict(self.records),
            "pmids": list(self.pmids),
            "flagged": dict(self.flagged),
            "partial": self.partial,
        }

    @classmethod
    def from_dict(cls, raw: dict[str, Any]) -> Snapshot:
        return cls(
            taken=str(raw.get("taken") or ""),
            canonical_key=str(raw.get("canonical_key") or ""),
            sequence_version=int(raw.get("sequence_version") or 0),
            length=int(raw.get("length") or 0),
            residue=str(raw.get("residue") or ""),
            entry_version=int(raw.get("entry_version") or 0),
            annotation_date=str(raw.get("annotation_date") or ""),
            flags={str(k): bool(v) for k, v in (raw.get("flags") or {}).items()},
            tiers={str(k): str(v) for k, v in (raw.get("tiers") or {}).items()},
            bottom_line=str(raw.get("bottom_line") or ""),
            records={str(k): str(v) for k, v in (raw.get("records") or {}).items()},
            pmids=[str(p) for p in (raw.get("pmids") or [])],
            flagged={str(k): str(v) for k, v in (raw.get("flagged") or {}).items()},
            partial=bool(raw.get("partial")),
        )


def _record_keys(protein: Protein, pos: int) -> dict[str, str]:
    """Every curated record covering ``pos``, keyed by identity rather than prose."""
    out: dict[str, str] = {}
    for record in protein.mutagenesis_at(pos):
        alt = "/".join(sorted(record.alternatives))
        key = f"mutagenesis:{record.start}-{record.end}:{record.original}>{alt}"
        out[key] = record.label()
    for variant in protein.variants_at(pos):
        alt = "/".join(sorted(variant.alternatives))
        key = f"variant:{variant.position}:{variant.original}>{alt}"
        out[key] = variant.label()
    for feature in protein.at(pos):
        key = f"feature:{feature.type}:{feature.start}-{feature.end}"
        if feature.ligand_id:
            key = f"{key}:{feature.ligand_id}"
        out[key] = feature.label()
    return out


def _pmids(result: Assessment) -> list[str]:
    """Every paper the assessment at this position rests on.

    These are what the retraction check runs against. Papers behind annotations
    elsewhere in the entry are left out: a retraction somewhere in the protein's
    literature is not news about this substitution.
    """
    found: set[str] = set()
    for record in result.direct + result.conditional + result.same_position:
        found.update(record.pubmed)
    for variant in result.variant_here + result.variants_nearby:
        found.update(variant.pubmed)
    for feature in result.features_at:
        found.update(feature.pubmed)
    if result.literature is not None:
        for claim in result.literature.claims:
            if claim.pmid:
                found.add(claim.pmid)
    return sorted(p for p in found if p.strip())


def snapshot(
    result: Assessment,
    *,
    flags: dict[str, bool],
    flagged: dict[str, str] | None = None,
    entry_version: int = 0,
    annotation_date: str = "",
    taken: str | None = None,
) -> Snapshot:
    """Reduce a full assessment to the handful of facts worth watching."""
    protein = result.protein
    pos = result.substitution.pos
    return Snapshot(
        taken=taken or _now(),
        canonical_key=result.canonical_key,
        sequence_version=protein.sequence_version,
        length=len(protein.sequence),
        residue=result.substitution.wt,
        entry_version=entry_version,
        annotation_date=annotation_date,
        flags=dict(flags),
        tiers={name: axis.tier.value for name, axis in result.axes.items()},
        bottom_line=result.bottom_line,
        records=_record_keys(protein, pos),
        pmids=_pmids(result),
        flagged=dict(flagged or {}),
    )


# ---------------------------------------------------------------------------
# The watch list
# ---------------------------------------------------------------------------


@dataclass(slots=True)
class Watch:
    protein: str
    mutation: str
    added: str
    checked: str = ""
    history: list[Snapshot] = field(default_factory=list)
    #: Set once the sequence has moved under this watch. Cleared by re-baselining.
    stale: bool = False

    @property
    def key(self) -> str:
        return f"{self.protein}/{self.mutation}"

    @property
    def latest(self) -> Snapshot | None:
        return self.history[-1] if self.history else None

    def record(self, snap: Snapshot) -> None:
        self.history.append(snap)
        del self.history[:-HISTORY]

    def to_dict(self) -> dict[str, Any]:
        return {
            "protein": self.protein,
            "mutation": self.mutation,
            "added": self.added,
            "checked": self.checked,
            "stale": self.stale,
            "history": [s.to_dict() for s in self.history],
        }

    @classmethod
    def from_dict(cls, raw: dict[str, Any]) -> Watch:
        return cls(
            protein=str(raw.get("protein") or ""),
            mutation=str(raw.get("mutation") or ""),
            added=str(raw.get("added") or ""),
            checked=str(raw.get("checked") or ""),
            stale=bool(raw.get("stale")),
            history=[
                Snapshot.from_dict(s)
                for s in (raw.get("history") or [])
                if isinstance(s, dict)
            ],
        )


@dataclass(slots=True)
class State:
    """The watch list on disk: plain JSON, so it can be read and diffed by hand."""

    path: Path
    watches: dict[str, Watch] = field(default_factory=dict)

    @classmethod
    def load(cls, path: Path) -> State:
        if not path.exists():
            return cls(path=path)
        try:
            raw = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            raise StateError(f"could not read the watch list at {path}: {exc}") from exc
        if not isinstance(raw, dict):
            raise StateError(f"{path} is not a mutandis watch list")
        version = int(raw.get("version") or 0)
        if version > STATE_VERSION:
            raise StateError(
                f"{path} was written by a newer mutandis (format {version}, this "
                f"one reads {STATE_VERSION}). Upgrade, or point --state elsewhere"
            )
        watches: dict[str, Watch] = {}
        for item in raw.get("watches") or []:
            if not isinstance(item, dict):
                continue
            watch = Watch.from_dict(item)
            if watch.protein and watch.mutation:
                watches[watch.key] = watch
        return cls(path=path, watches=watches)

    def save(self) -> None:
        """Write via a temporary file, so an interrupted cron run cannot truncate it."""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "version": STATE_VERSION,
            "watches": [w.to_dict() for w in self.watches.values()],
        }
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(payload, indent=1, sort_keys=False) + "\n")
        tmp.replace(self.path)

    def add(self, protein: str, mutation: str) -> Watch:
        key = f"{protein}/{mutation}"
        watch = self.watches.get(key)
        if watch is None:
            watch = Watch(protein=protein, mutation=mutation, added=_now())
            self.watches[key] = watch
        return watch

    def forget(self, protein: str, mutation: str) -> bool:
        return self.watches.pop(f"{protein}/{mutation}", None) is not None


class StateError(RuntimeError):
    """The watch list could not be read, which must stop the run rather than
    silently start a new history."""


# ---------------------------------------------------------------------------
# Retrieval the monitor does for itself
# ---------------------------------------------------------------------------


def _entry_audit(fetcher: Fetcher, accession: str) -> tuple[int, str]:
    """UniProt's entry version and last annotation date: one small request.

    Neither can tell you whether anything you care about changed. They are here so
    that a quiet check can say "UniProt revised this entry and nothing you depend
    on moved", which is a different and more useful statement than silence.
    """
    url = f"{UNIPROT}/{accession}?fields=accession,version,date_modified&format=json"
    fetcher.forget(url)
    try:
        payload = fetcher.json(url, source="uniprot")
    except FetchError:
        return 0, ""
    if not isinstance(payload, dict):
        return 0, ""
    audit = payload.get("entryAudit")
    if not isinstance(audit, dict):
        return 0, ""
    return (
        int(audit.get("entryVersion") or 0),
        str(audit.get("lastAnnotationUpdateDate") or ""),
    )


#: Europe PMC writes these on the original paper, not only on the notice. Verified
#: against live records; the pubType list carries "Retracted Publication" for a
#: retraction but nothing for an expression of concern, so the correction list is
#: the signal that has to be read.
_NOTICE_TYPES = {
    "retraction in": "retracted",
    "expression of concern in": "concern",
    "erratum in": "corrected",
    "correction in": "corrected",
}

_NOTICE_WORDS = {
    "retracted": "has been retracted",
    "concern": "has an expression of concern published against it",
    "corrected": "has a correction or erratum published against it",
}


def notice_from_record(raw: dict[str, Any]) -> str:
    """Grade one Europe PMC record: ``""`` when nothing is wrong with it."""
    types = (raw.get("pubTypeList") or {}).get("pubType") or []
    if isinstance(types, list) and any(
        str(t).strip().casefold() == "retracted publication" for t in types
    ):
        return "retracted"
    found = ""
    corrections = (raw.get("commentCorrectionList") or {}).get("commentCorrection") or []
    if isinstance(corrections, list):
        for item in corrections:
            if not isinstance(item, dict):
                continue
            kind = _NOTICE_TYPES.get(str(item.get("type") or "").strip().casefold(), "")
            if kind == "retracted":
                return "retracted"
            if kind and not found:
                found = kind
    return found


def notices(fetcher: Fetcher, pmids: list[str]) -> dict[str, str]:
    """Which of these papers carry a retraction, concern or correction notice.

    A paper that cannot be looked up is left out rather than reported as clean: a
    failed request is not a clean bill of health.
    """
    out: dict[str, str] = {}
    wanted = [p for p in pmids if p.strip()]
    for start in range(0, len(wanted), PMID_BATCH):
        batch = wanted[start : start + PMID_BATCH]
        terms = " OR ".join(f"EXT_ID:{p}" for p in batch)
        url = (
            f"{EUROPE_PMC}/search?query={quote(f'(SRC:MED AND ({terms}))', safe='')}"
            f"&format=json&resultType=core&pageSize={len(batch)}"
        )
        fetcher.forget(url)
        try:
            payload = fetcher.json(url, source="europepmc")
        except FetchError:
            continue
        if not isinstance(payload, dict):
            continue
        for raw in (payload.get("resultList") or {}).get("result") or []:
            if not isinstance(raw, dict):
                continue
            pmid = str(raw.get("pmid") or "")
            kind = notice_from_record(raw)
            if pmid and kind:
                out[pmid] = kind
    return out


# ---------------------------------------------------------------------------
# Comparison: pure, and the part worth testing
# ---------------------------------------------------------------------------


def compare(old: Snapshot, new: Snapshot) -> list[Change]:
    """What moved between two snapshots, in order of how much it matters.

    No network, no model, no clock. Every rule about what counts as news lives
    here, so it can be read in one place and tested without retrieval.
    """
    changes: list[Change] = []

    if old.canonical_key != new.canonical_key:
        if old.sequence_version != new.sequence_version or old.residue != new.residue:
            detail = (
                "UniProt revised the canonical sequence. Residue numbering may have "
                "shifted, so the position in your report, your primers and your "
                "construct may no longer be the residue you meant. Re-run the "
                "assessment before your next experiment."
            )
            if old.residue and new.residue and old.residue != new.residue:
                detail = (
                    f"UniProt revised the canonical sequence, and the position now "
                    f"holds {new.residue} where it held {old.residue}. Everything "
                    "downstream of the old numbering is wrong, including primers "
                    "already ordered."
                )
            changes.append(
                Change(
                    kind="sequence",
                    severity=Severity.ACT,
                    headline="The sequence changed",
                    detail=detail,
                    was=f"{old.canonical_key} ({old.length} residues)",
                    now=f"{new.canonical_key} ({new.length} residues)",
                )
            )
        else:
            changes.append(
                Change(
                    kind="checksum",
                    severity=Severity.ACT,
                    headline="The sequence checksum changed without a version bump",
                    detail=(
                        "The sequence this assessment was computed against is not "
                        "the one UniProt serves now, and the version number did not "
                        "move. Re-run the assessment and compare by hand."
                    ),
                    was=old.canonical_key,
                    now=new.canonical_key,
                )
            )

    for pmid, kind in sorted(new.flagged.items()):
        if old.flagged.get(pmid) == kind:
            continue  # already reported once; saying it again is noise
        changes.append(
            Change(
                kind="notice",
                severity=Severity.ACT if kind == "retracted" else Severity.READ,
                headline=f"PMID:{pmid} {_NOTICE_WORDS[kind]}",
                detail=(
                    "This paper is part of the evidence behind the assessment. "
                    "Check what rested on it: https://europepmc.org/article/MED/"
                    f"{pmid}"
                ),
            )
        )

    if not old.partial and not new.partial:
        changes.extend(_tier_changes(old, new))
        changes.extend(_record_changes(old, new))

    if old.entry_version and new.entry_version and old.entry_version != new.entry_version:
        changes.append(
            Change(
                kind="entry",
                severity=Severity.NOTE,
                headline="UniProt revised the entry",
                detail=(
                    "Nothing above came from this. Entry versions move for "
                    "cross-references and taxonomy as readily as for annotations."
                ),
                was=f"version {old.entry_version}",
                now=f"version {new.entry_version}"
                + (f", annotated {new.annotation_date}" if new.annotation_date else ""),
            )
        )

    changes.sort(key=lambda c: c.severity.rank)
    return changes


def _tier_changes(old: Snapshot, new: Snapshot) -> list[Change]:
    changes: list[Change] = []
    for axis, was in sorted(old.tiers.items()):
        now = new.tiers.get(axis)
        if now is None or now == was:
            continue
        if was == Tier.REPORTED.value:
            # The baseline tier came from a model reading a paper. The monitor does
            # not re-run that, so a difference here would be its own absence.
            continue
        try:
            before, after = Tier(was), Tier(now)
        except ValueError:
            continue
        name = _AXIS_NAMES.get(axis, axis)
        if after.rank < before.rank:
            changes.append(
                Change(
                    kind="tier_up",
                    severity=Severity.READ,
                    headline=f"Better evidence now supports {name}",
                    detail=(
                        "An axis that rested on weaker evidence now rests on "
                        "stronger. This is the good case: read the new record."
                    ),
                    was=was,
                    now=now,
                )
            )
        else:
            changes.append(
                Change(
                    kind="tier_down",
                    severity=Severity.READ,
                    headline=f"The evidence behind {name} is weaker than it was",
                    detail=(
                        "A record the assessment relied on is no longer there, or "
                        "has been regraded. The earlier report overstates this axis."
                    ),
                    was=was,
                    now=now,
                )
            )
    return changes


def _record_changes(old: Snapshot, new: Snapshot) -> list[Change]:
    changes: list[Change] = []
    for key in sorted(set(new.records) - set(old.records)):
        changes.append(
            Change(
                kind="record",
                severity=Severity.READ,
                headline="A new record at this exact position",
                detail=new.records[key],
            )
        )
    for key in sorted(set(old.records) - set(new.records)):
        changes.append(
            Change(
                kind="record_gone",
                severity=Severity.READ,
                headline="A record at this position was withdrawn",
                detail=old.records[key],
            )
        )
    return changes


# ---------------------------------------------------------------------------
# Running a check
# ---------------------------------------------------------------------------


@dataclass(slots=True)
class CheckResult:
    watch: Watch
    protein_name: str = ""
    changes: list[Change] = field(default_factory=list)
    error: str = ""
    snapshot: Snapshot | None = None

    @property
    def fired(self) -> bool:
        """Whether a human should be shown this.

        An error counts: a watch that has silently stopped working is the one
        failure mode that would make the whole idea dishonest.
        """
        return bool(self.error) or any(
            c.severity is not Severity.NOTE for c in self.changes
        )

    @property
    def quiet_note(self) -> str:
        return "; ".join(c.headline for c in self.changes)


def _rebuild(
    watch: Watch,
    base: Snapshot,
    fetcher: Fetcher,
) -> tuple[Protein, Snapshot | None, str]:
    """Refetch the protein and rebuild the snapshot the way the baseline was built.

    Returns the protein, the new snapshot (``None`` after a renumbering), and the
    accession of the entry, so the caller can report identity even when the
    assessment itself can no longer be built.
    """
    # The watch key is always an accession, so the one URL that has to be fresh is
    # known before it is fetched. Everything else is read from the cache.
    fetcher.forget(f"{UNIPROT}/{watch.protein.upper()}.json")
    protein = fetch_protein(watch.protein, fetcher)
    entry_version, annotation_date = _entry_audit(fetcher, protein.accession)

    try:
        sub = parse(watch.mutation, protein.sequence)
    except SequenceMismatch:
        return protein, None, f"{entry_version}|{annotation_date}"

    result = assess(
        protein,
        sub,
        fetcher,
        use_structure=base.flags.get("structure", True),
        use_conservation=base.flags.get("conservation", True),
        use_disorder=base.flags.get("disorder", True),
        use_pathogenicity=base.flags.get("pathogenicity", True),
        use_stability=base.flags.get("stability", True),
        use_literature=False,
    )
    found = notices(fetcher, sorted(set(_pmids(result)) | set(base.pmids)))
    return (
        protein,
        snapshot(
            result,
            flags=base.flags,
            flagged=found,
            entry_version=entry_version,
            annotation_date=annotation_date,
        ),
        f"{entry_version}|{annotation_date}",
    )


def check(watch: Watch, fetcher: Fetcher) -> CheckResult:
    """Check one watch. A failure is reported, never swallowed and never guessed at."""
    base = watch.latest
    if base is None:
        return CheckResult(
            watch=watch,
            error=(
                "no baseline was recorded. Run the assessment again with --watch "
                "to establish one"
            ),
        )

    try:
        protein, new, audit = _rebuild(watch, base, fetcher)
    except Exception as exc:  # a broken watch must be visible, not silent
        return CheckResult(watch=watch, error=f"could not be checked: {exc}")

    watch.checked = _now()

    if new is None:
        entry_version, _, annotation_date = audit.partition("|")
        stub = Snapshot(
            taken=_now(),
            canonical_key=protein.canonical_key,
            sequence_version=protein.sequence_version,
            length=len(protein.sequence),
            residue=_residue_at(protein.sequence, _position_of(watch.mutation)),
            entry_version=int(entry_version or 0),
            annotation_date=annotation_date,
            flags=dict(base.flags),
            flagged=dict(base.flagged),
            partial=True,
        )
        changes = compare(base, stub)
        if not changes:
            # The sequence already moved on an earlier run and was recorded then.
            # Saying it again every night is exactly the noise this tool avoids.
            return CheckResult(watch=watch, protein_name=protein.protein_name)
        watch.stale = True
        watch.record(stub)
        return CheckResult(
            watch=watch,
            protein_name=protein.protein_name,
            changes=changes,
            snapshot=stub,
        )

    changes = compare(base, new)
    if changes:
        watch.stale = False
        watch.record(new)
    return CheckResult(
        watch=watch,
        protein_name=protein.protein_name,
        changes=changes,
        snapshot=new,
    )


def _position_of(mutation: str) -> int | None:
    digits = "".join(c for c in mutation if c.isdigit())
    return int(digits) if digits else None


def _residue_at(sequence: str, pos: int | None) -> str:
    """The residue the new sequence holds at the old position, if it has one.

    After a renumbering this is the whole message: "94 was His, it is now Arg".
    An empty string means the sequence is now shorter than the position, which is
    the same catastrophe stated differently.
    """
    if pos is None or not 0 < pos <= len(sequence):
        return ""
    return sequence[pos - 1]


def baseline(
    state: State,
    result: Assessment,
    *,
    flags: dict[str, bool],
    fetcher: Fetcher,
) -> tuple[Watch, dict[str, str]]:
    """Record what the evidence looks like now, and say if it is already damaged.

    The retraction check runs here too. A paper that was retracted before you ever
    read the report is the most useful thing a watch can tell you, and waiting
    until the next scheduled run to say it would be perverse.
    """
    watch = state.add(result.protein.accession, str(result.substitution))
    entry_version, annotation_date = _entry_audit(fetcher, result.protein.accession)
    found = notices(fetcher, _pmids(result))
    watch.stale = False
    watch.checked = _now()
    watch.record(
        snapshot(
            result,
            flags=flags,
            flagged=found,
            entry_version=entry_version,
            annotation_date=annotation_date,
        )
    )
    return watch, found


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------


def render(results: list[CheckResult], state: State) -> str:
    """Markdown for the changes worth showing, or ``""`` when there are none.

    An empty string is the normal outcome and is load-bearing: a scheduled run that
    prints nothing sends no mail, and a watch that interrupts you only when
    something happened is the only kind worth having.
    """
    worth = [r for r in results if r.fired]
    if not worth:
        return ""

    lines = [f"# mutandis watch: {_headline(worth, results)}", ""]
    lines.append(f"Checked {_now()} against {state.path}.")
    lines.append("")

    for result in worth:
        watch = result.watch
        title = f"## {watch.protein} {watch.mutation}"
        if result.protein_name:
            title = f"{title} — {result.protein_name}"
        lines.append(title)
        lines.append("")

        if result.error:
            lines.append(f"**This watch {result.error}.**")
            lines.append("")
            lines.append(
                "Until that is fixed, this mutation is not being watched. A watch "
                "that fails quietly is worse than no watch."
            )
            lines.append("")
            continue

        base = watch.history[-2] if len(watch.history) > 1 else None
        if base is not None and base.bottom_line:
            lines.append(f"The report said: {base.bottom_line}")
            lines.append("")

        for severity in (Severity.ACT, Severity.READ, Severity.NOTE):
            group = [c for c in result.changes if c.severity is severity]
            if not group:
                continue
            lines.append(f"### {severity.heading}")
            lines.append("")
            for change in group:
                lines.append(f"**{change.headline}.** {change.detail}".rstrip())
                if change.was or change.now:
                    lines.append("")
                    lines.append(f"- was: {change.was or 'nothing'}")
                    lines.append(f"- now: {change.now or 'nothing'}")
                lines.append("")

        lines.append(
            f"Re-run: `mutandis {watch.protein} {watch.mutation}`. The baseline has "
            "been moved to what is true now, so this will not be reported again."
        )
        lines.append("")

    quiet = [r for r in results if not r.fired]
    if quiet:
        lines.append("---")
        lines.append("")
        # Not "unchanged": one of these may have had a note-level change recorded.
        # Saying so would be a small lie in the one place a reader skims.
        lines.append(
            f"{len(quiet)} other {_plural(len(quiet), 'watch', 'watches')} with "
            "nothing worth reporting: "
            + ", ".join(f"{r.watch.protein} {r.watch.mutation}" for r in quiet)
            + "."
        )
        lines.append("")

    return "\n".join(lines).rstrip() + "\n"


def _headline(worth: list[CheckResult], results: list[CheckResult]) -> str:
    acted = sum(
        1 for r in worth if any(c.severity is Severity.ACT for c in r.changes)
    )
    broken = sum(1 for r in worth if r.error)
    bits = []
    if acted:
        bits.append(f"{acted} needing attention")
    if broken:
        bits.append(f"{broken} that could not be checked")
    tail = f" ({', '.join(bits)})" if bits else ""
    return (
        f"{len(worth)} of {len(results)} "
        f"{_plural(len(results), 'watch', 'watches')} changed{tail}"
    )


def _plural(n: int, one: str, many: str) -> str:
    return one if n == 1 else many
