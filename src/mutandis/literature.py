"""Cited extraction of what papers actually say about one residue.

This is the only module in the package that talks to a language model, and it is
deliberately a leaf: it imports the core and nothing in the core imports it. Delete
this file and ``mutandis`` still runs, with no API key and no network call to
Anthropic. That is the point. The deterministic assessment is the product; this adds
a layer of cited quotation on top of it.

Why it exists
-------------
UniProt is excellent and incomplete. A curator reads a fraction of what is published,
and the fraction is smallest for exactly the proteins that have no model-organism
community behind them. For GroEL D87 the curated record says little, while the
primary literature says a great deal. The gap is not a database failure; it is the
cost of curation. A model can read the papers the curator did not get to.

What keeps it honest
--------------------
Four rules, enforced here in code rather than asked for in a prompt:

1. **No claim survives without a verbatim quote that is present in the retrieved
   text.** The quote is checked as a substring of the exact string sent to the model,
   after whitespace normalisation and nothing else. A claim whose quote cannot be
   found is discarded, not downgraded, and the discard is counted in the report.
2. **The model never grades its own evidence.** It picks an axis and a scope from
   fixed vocabularies. The tier is assigned here: :attr:`Tier.REPORTED`, which ranks
   below UniProt's ``DIRECT`` because a curator reading a paper is more reliable than
   an extractor reading one.
3. **One paper per request.** The model is never asked to summarise across papers,
   rank them, or reach a verdict. Synthesis across sources stays in ``assess.py``,
   where it is deterministic and inspectable.
4. **Licensing is enforced, not assumed.** Abstracts for everything; full text only
   for the open-access subset, only through the Europe PMC API, never by scraping.
   See NOTICE.md, standing rule 3.

Extraction is cached on disk keyed on the paper, the residue, the model and a hash of
the text that was read, so a report regenerates to the same claims.
"""

from __future__ import annotations

import hashlib
import html
import json
import re
import xml.etree.ElementTree as ET
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

from .evidence import Tier
from .net import Fetcher, FetchError
from .notation import Substitution
from .uniprot import Protein

__all__ = [
    "Paper",
    "QueryRun",
    "Claim",
    "Literature",
    "LiteratureUnavailable",
    "AXES",
    "SCOPES",
    "DEFAULT_MODEL",
    "search",
    "extract",
    "quote_is_present",
    "search_names",
    "build_queries",
]

EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"

#: Sonnet is the default because Opus declines this task on some disease papers. Asked
#: to extract from TP53 papers with the schema attached, ``claude-opus-5-5`` returns a
#: refusal and no content at all, which would make a real run look like an empty one;
#: the same papers answer normally without the schema, and Sonnet answers them with it.
#: Checked against live requests on 2026-12-02. ``--literature-model`` takes anything,
#: Opus included, and the report always names which model ran.
DEFAULT_MODEL = "claude-sonnet-5-5"

#: Papers read per assessment. Each is one request, so this is the cost dial.
MAX_PAPERS = 8

#: A quote shorter than this is not evidence of anything, and short strings pass a
#: substring check by accident.
MIN_QUOTE = 30

#: Characters of one paper sent to the model. Full texts run to 80,000 characters and
#: the residue is usually discussed in the results and the captions.
TEXT_BUDGET = 60_000

#: What a claim can be about. The model picks from this list and cannot extend it, so
#: an extracted claim always lands on an axis the report already reasons about.
AXES = ("function", "structure", "interaction", "modification", "clinical")

#: How close the claim is to the substitution being assessed. Only
#: ``this_substitution`` earns a tier; the rest are shown and attributed but do not
#: move the evidence grade, because "this residue matters" is not "this change does".
SCOPES = ("this_substitution", "this_residue", "this_region")

_WS = re.compile(r"\s+")
_DASHES = str.maketrans({"‐": "-", "‑": "-", "‒": "-", "–": "-",
                         "—": "-", "−": "-", "‘": "'", "’": "'",
                         "“": '"', "”": '"', " ": " "})

_THREE = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val",
}


class LiteratureUnavailable(RuntimeError):
    """The step cannot run: no SDK, no key, or offline. Never a failed extraction."""


# ---------------------------------------------------------------------------
# Retrieval
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class QueryRun:
    """One search that was run, and what it contributed.

    All three are reported rather than just the one that completed the set, because
    which query found a paper is how a reader judges it: a hit from the title-and-
    abstract query is about the mutant, and a hit from the residue-only query may
    be about a different protein that happens to have a residue of that name.
    """

    label: str
    query: str
    hits: int
    contributed: int


@dataclass(frozen=True, slots=True)
class Paper:
    """One Europe PMC record, with as much text as its licence allows us to read."""

    pmid: str
    pmcid: str
    title: str
    journal: str
    year: str
    abstract: str
    open_access: bool
    full_text: str = ""
    #: Europe PMC's own identifier and the index it came from: MED for PubMed,
    #: PMC for PubMed Central, PPR for a bioRxiv or medRxiv preprint. Kept
    #: because a preprint has neither a PMID nor a PMCID to cite.
    ident: str = ""
    source: str = ""
    #: The article's own licence as Europe PMC states it, lower-cased: "cc by",
    #: "cc by-nc-nd", and so on. Empty where the record does not say. Reported
    #: per paper, because this is the one licence in the tool that varies from
    #: one retrieved item to the next.
    license: str = ""
    doi: str = ""

    @property
    def preprint(self) -> bool:
        """True for a bioRxiv or medRxiv record: real, and not refereed."""
        return self.source.upper() == "PPR"

    @property
    def text(self) -> str:
        """Exactly what the model is given, and what quotes are checked against."""
        if self.full_text:
            return self.full_text[:TEXT_BUDGET]
        return self.abstract

    @property
    def depth(self) -> str:
        return "full text" if self.full_text else "abstract"

    @property
    def citation(self) -> str:
        bits = [b for b in (self.journal, self.year) if b]
        return f"{self.title} ({', '.join(bits)})" if bits else self.title

    @property
    def url(self) -> str:
        if self.pmid:
            return f"https://europepmc.org/article/MED/{self.pmid}"
        if self.pmcid:
            return f"https://europepmc.org/article/PMC/{self.pmcid}"
        return f"https://europepmc.org/article/{self.source}/{self.ident}"


def search_names(protein: Protein) -> list[str]:
    """Phrases that identify this protein in a paper.

    Two- and three-character symbols are dropped. ``CA2`` matches calcium-channel
    prose and ``p53`` matches everything, and a wrong paper costs a request and
    invites a plausible-looking claim about the wrong molecule. The numeral-stripped
    stem is included because UniProt writes "Carbonic anhydrase 2" where the
    literature writes "carbonic anhydrase II". The UniProt entry prefix is not used:
    nobody writes a paper about CH60.
    """
    names: list[str] = []
    for raw in (protein.protein_name, protein.gene):
        name = raw.strip()
        if len(name) < 4:
            continue
        if name not in names:
            names.append(name)
        stem = re.sub(r"[\s-]*(?:\d+|I{1,3}|IV|V)$", "", name).strip()
        if len(stem) >= 8 and stem not in names:
            names.append(stem)
    return names


def _notations(sub: Substitution) -> tuple[list[str], list[str]]:
    """Quoted search terms for the exact substitution, and for the residue alone."""
    wt3, mt3 = _THREE.get(sub.wt, ""), _THREE.get(sub.mt, "")
    exact = [f"{sub.wt}{sub.pos}{sub.mt}"]
    if wt3 and mt3:
        exact.append(f"{wt3}{sub.pos}{mt3}")
    residue = [f"{sub.wt}{sub.pos}"]
    if wt3:
        residue.append(f"{wt3}{sub.pos}")
    return exact, residue


def build_queries(protein: Protein, sub: Substitution) -> list[tuple[str, str]]:
    """Queries in falling precision, each labelled for the report.

    Run in order and stopped as soon as enough papers are in hand. The first form
    requires the substitution in the title or abstract, which is close to a guarantee
    that the paper is about the mutant; it returns nothing for the older enzymology
    literature, where mutants live in the results section. The last form asks only
    about the residue and is a top-up, not a primary source.
    """
    names = search_names(protein)
    if not names:
        return []
    who = " OR ".join(f'"{n}"' for n in names)
    exact, residue = _notations(sub)
    titled = " OR ".join(f'TITLE:"{t}" OR ABSTRACT:"{t}"' for t in exact)
    anywhere = " OR ".join(f'"{t}"' for t in exact)
    loose = " OR ".join(f'"{t}"' for t in residue)
    return [
        ("the substitution named in the title or abstract", f"({titled}) AND ({who})"),
        ("the substitution named anywhere in the paper", f"({anywhere}) AND ({who})"),
        ("the residue named anywhere in the paper", f"({loose}) AND ({who})"),
    ]


def _clean(raw: str) -> str:
    """Strip the markup Europe PMC embeds in titles and abstracts.

    Entities are unescaped first and tags stripped second. The other order looks
    equivalent and is not: ``&lt;sup&gt;`` becomes a real tag on unescaping, so
    stripping first leaves ``<sup>`` sitting in the output.
    """
    text = html.unescape(raw or "")
    text = re.sub(r"<[^>]+>", "", text)
    return _WS.sub(" ", text).strip()


def _parse_result(raw: dict[str, Any]) -> Paper | None:
    pmid = str(raw.get("pmid") or "")
    pmcid = str(raw.get("pmcid") or "")
    source = str(raw.get("source") or "").upper()
    ident = str(raw.get("id") or "")
    if not pmid and not pmcid:
        # Europe PMC indexes bioRxiv and medRxiv, and those records carry
        # neither a PMID nor a PMCID. They used to be dropped here, which lost
        # real work silently; they are kept now and labelled as preprints
        # everywhere they appear. Anything else without one of the two ids is
        # still refused, because there would be nothing stable to cite.
        if source != "PPR" or not ident:
            return None
    abstract = _clean(str(raw.get("abstractText") or ""))
    if len(abstract) < 200:
        return None  # nothing to read, and no full text will be fetched for it
    journal = ""
    info = raw.get("journalInfo")
    if isinstance(info, dict):
        journal = str((info.get("journal") or {}).get("title") or "")
    return Paper(
        pmid=pmid,
        pmcid=pmcid,
        title=_clean(str(raw.get("title") or "")),
        journal=journal,
        year=str(raw.get("pubYear") or ""),
        abstract=abstract,
        open_access=str(raw.get("isOpenAccess") or "").upper() == "Y",
        ident=ident,
        source=source,
        license=str(raw.get("license") or "").strip().lower(),
        doi=str(raw.get("doi") or ""),
    )


def _full_text(fetcher: Fetcher, paper: Paper) -> str:
    """JATS body text for an open-access paper, or an empty string.

    Reference lists are dropped: a quote from a reference title is not evidence, and
    they are a large share of the characters. Figure and table text is kept, because
    for a point mutation that is often where the measurement is.
    """
    if not paper.open_access or not paper.pmcid:
        return ""
    try:
        raw = fetcher.text(f"{EUROPE_PMC}/{paper.pmcid}/fullTextXML", source="europepmc")
    except FetchError:
        return ""
    try:
        root = ET.fromstring(raw)
    except ET.ParseError:
        return ""
    body = root.find("body")
    if body is None:
        return ""
    for parent in body.iter():
        for child in list(parent):
            if child.tag in ("ref-list", "xref"):
                parent.remove(child)
    chunks = [_WS.sub(" ", t).strip() for t in body.itertext()]
    return _WS.sub(" ", " ".join(c for c in chunks if c)).strip()


def search(
    fetcher: Fetcher,
    protein: Protein,
    sub: Substitution,
    limit: int = MAX_PAPERS,
) -> tuple[list[Paper], list[QueryRun]]:
    """Papers to read, and an account of every search that was run to find them."""
    papers: list[Paper] = []
    seen: set[str] = set()
    runs: list[QueryRun] = []
    for query_label, query in build_queries(protein, sub):
        url = (
            f"{EUROPE_PMC}/search?query={_quote(query)}"
            f"&format=json&resultType=core&pageSize={limit * 2}"
        )
        try:
            payload = fetcher.json(url, source="europepmc")
        except FetchError:
            continue
        if not isinstance(payload, dict):
            continue
        before = len(papers)
        results = (payload.get("resultList") or {}).get("result") or []
        for raw in results:
            if not isinstance(raw, dict):
                continue
            paper = _parse_result(raw)
            if paper is None:
                continue
            key = paper.pmid or paper.pmcid
            if key in seen:
                continue
            seen.add(key)
            papers.append(paper)
            if len(papers) >= limit:
                break
        runs.append(QueryRun(
            label=query_label,
            query=query,
            hits=int(payload.get("hitCount") or 0),
            contributed=len(papers) - before,
        ))
        if len(papers) >= limit:
            break
    read = []
    for paper in papers:
        text = _full_text(fetcher, paper)
        read.append(replace(paper, full_text=text))
    return read, runs


def _quote(value: str) -> str:
    from urllib.parse import quote

    return quote(value, safe="")


# ---------------------------------------------------------------------------
# Claims
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class Claim:
    """One sentence from one paper, with the sentence itself attached."""

    pmid: str
    axis: str
    scope: str
    finding: str
    quote: str
    depth: str
    title: str = ""
    url: str = ""
    #: Carried from the paper, so that every place a claim is printed can say
    #: that nobody has refereed it.
    preprint: bool = False
    doi: str = ""
    license: str = ""

    @property
    def cite(self) -> str:
        """How to name the source in one short string, preprints included."""
        if self.pmid:
            base = f"PMID:{self.pmid}"
        elif self.doi:
            base = f"doi:{self.doi}"
        else:
            base = "no stable identifier"
        return f"{base}, preprint" if self.preprint else base

    @property
    def tier(self) -> Tier:
        """``REPORTED`` only for the exact substitution; otherwise no grade.

        A paper showing that D87 is the catalytic aspartate is useful and is shown,
        but it is not evidence about what D87A does. Letting it set a tier would be
        the single easiest way to make this tool confidently wrong.
        """
        if self.scope != "this_substitution":
            return Tier.NONE
        return Tier.PREPRINT if self.preprint else Tier.REPORTED

    @property
    def scope_phrase(self) -> str:
        return {
            "this_substitution": "this exact substitution",
            "this_residue": "this residue, not this substitution",
            "this_region": "the surrounding region",
        }[self.scope]


@dataclass(slots=True)
class Literature:
    """The outcome of the literature step, including the ways it fell short."""

    model: str = ""
    queries: list[QueryRun] = field(default_factory=list)
    considered: int = 0
    full_text_read: int = 0
    claims: list[Claim] = field(default_factory=list)
    discarded: int = 0
    discard_notes: list[str] = field(default_factory=list)
    skipped: str = ""

    @property
    def ran(self) -> bool:
        return not self.skipped

    def for_axis(self, axis: str) -> list[Claim]:
        return [c for c in self.claims if c.axis == axis]

    def on_substitution(self) -> list[Claim]:
        """Claims about the exact substitution, refereed ones first.

        The order matters because the first of these becomes the report's
        headline. A preprint can hold the only published account of a mutant and
        is worth showing; it should not displace a refereed one.
        """
        found = [c for c in self.claims if c.scope == "this_substitution"]
        return sorted(found, key=lambda c: c.preprint)

    @property
    def preprint_claims(self) -> list[Claim]:
        return [c for c in self.claims if c.preprint]

    @property
    def restrictive_licences(self) -> list[str]:
        """Licences among the claims that forbid derivatives, worst case first."""
        seen = {c.license for c in self.claims if "nd" in c.license.split("-")}
        return sorted(seen)

    @property
    def tier(self) -> Tier:
        """The best tier any claim here earns, which a preprint alone cannot top."""
        found = self.on_substitution()
        return min((c.tier for c in found), key=lambda t: t.rank) if found else Tier.NONE


def normalise(text: str) -> str:
    """Whitespace and punctuation shape only. Words are never touched."""
    return _WS.sub(" ", text.translate(_DASHES)).strip().casefold()


def quote_is_present(quote: str, text: str) -> bool:
    """Is this quote really in the text?

    The check is a substring test after normalising whitespace, a handful of unicode
    dashes and quotation marks, and case. Nothing else is forgiven: a reworded
    sentence, a merged pair of sentences and an invented number all fail, which is the
    whole purpose. Case is forgiven because re-casing a sentence is a transcription
    slip, not a fabrication.
    """
    if len(quote.strip()) < MIN_QUOTE:
        return False
    return normalise(quote) in normalise(text)


# ---------------------------------------------------------------------------
# Extraction
# ---------------------------------------------------------------------------

_SYSTEM = """\
You read one scientific paper and report only what it says about one specific amino \
acid residue in one specific protein. You are a transcription instrument, not a \
reviewer.

Rules, in order of importance:

1. Every claim must carry a quote copied character for character from the text you \
were given. Copy it; do not retype it from memory and do not tidy it. If you cannot \
find a sentence that states the claim, do not make the claim.
2. Report only what the paper states. Never infer, never combine two sentences into \
one finding, never bring in knowledge from outside the text you were given.
3. If the paper does not discuss this residue, return an empty list. That is a \
useful and common answer. A paper that lists the mutation in a table of variants \
without studying it has told you nothing: return nothing.
4. Check that the paper is about the protein named above. Searching for a residue \
finds papers about a residue of the same name in an unrelated protein, and a \
confident claim about the wrong molecule is the worst thing you can return. If the \
protein under study is a different one, return an empty list.
5. Use "this_substitution" as the scope only when the paper states that this exact \
substitution was made or observed. If the paper discusses the residue but a \
different replacement, or the residue without any replacement, the scope is \
"this_residue".
6. Do not assess strength of evidence, do not rank papers, do not reach a verdict, \
and do not say whether the mutation is a good idea. Something else does that.

The "finding" field is one plain sentence saying what the paper found. The "quote" \
field is the evidence for it, verbatim.\
"""

_SCHEMA: dict[str, Any] = {
    "type": "object",
    "properties": {
        "claims": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "axis": {"type": "string", "enum": list(AXES)},
                    "scope": {"type": "string", "enum": list(SCOPES)},
                    "finding": {"type": "string"},
                    "quote": {"type": "string"},
                },
                "required": ["axis", "scope", "finding", "quote"],
                "additionalProperties": False,
            },
        }
    },
    "required": ["claims"],
    "additionalProperties": False,
}


def _prompt(paper: Paper, protein: Protein, sub: Substitution) -> str:
    wt3 = _THREE.get(sub.wt, sub.wt)
    mt3 = _THREE.get(sub.mt, sub.mt)
    return (
        f"Protein: {protein.protein_name} ({protein.gene}, {protein.organism}, "
        f"UniProt {protein.accession}).\n"
        f"Residue: {sub.wt}{sub.pos} ({wt3} at position {sub.pos}).\n"
        f"Substitution being assessed: {sub.wt}{sub.pos}{sub.mt} "
        f"({wt3}{sub.pos}{mt3}).\n"
        f"Numbering follows the UniProt canonical sequence.\n\n"
        f"What does this paper say about that residue? You are reading its "
        f"{paper.depth}.\n\n"
        f"--- {paper.title} (PMID {paper.pmid}) ---\n{paper.text}"
    )


def _cache_path(
    cache_dir: Path, paper: Paper, protein: Protein, sub: Substitution, model: str
) -> Path:
    key = "\u0000".join(
        [model, protein.canonical_key, str(sub), paper.pmid or paper.pmcid,
         paper.depth, hashlib.sha256(paper.text.encode()).hexdigest()]
    )
    digest = hashlib.sha256(key.encode()).hexdigest()[:24]
    return cache_dir / "literature" / f"{digest}.json"


def _accept(
    raw: Iterable[Any], paper: Paper
) -> tuple[list[Claim], list[str]]:
    """Turn the model's output into claims, dropping every one that fails a check."""
    claims: list[Claim] = []
    notes: list[str] = []
    for item in raw:
        if not isinstance(item, dict):
            continue
        axis = str(item.get("axis") or "")
        scope = str(item.get("scope") or "")
        finding = _WS.sub(" ", str(item.get("finding") or "")).strip()
        quote = _WS.sub(" ", str(item.get("quote") or "")).strip()
        if axis not in AXES or scope not in SCOPES or not finding:
            notes.append(f"PMID {paper.pmid}: a claim came back malformed")
            continue
        if not quote_is_present(quote, paper.text):
            notes.append(
                f"PMID {paper.pmid}: discarded a {axis} claim whose quote is not in "
                f"the retrieved {paper.depth}"
            )
            continue
        claims.append(
            Claim(pmid=paper.pmid, axis=axis, scope=scope, finding=finding,
                  quote=quote, depth=paper.depth, title=paper.title, url=paper.url,
                  preprint=paper.preprint, doi=paper.doi, license=paper.license)
        )
    return claims, notes


def extract(
    papers: Sequence[Paper],
    protein: Protein,
    sub: Substitution,
    model: str = DEFAULT_MODEL,
    cache_dir: Path | None = None,
    api_key: str | None = None,
) -> tuple[list[Claim], int, list[str], int]:
    """Read each paper once.

    Returns the surviving claims, how many were discarded, the notes explaining why,
    and how many papers the model actually answered on. The last of those matters:
    a run where every request failed must not be reported as a run that found
    nothing, because those read identically in a report and mean opposite things.
    """
    try:
        import anthropic
    except ImportError as exc:  # pragma: no cover - depends on the install
        raise LiteratureUnavailable(
            "the anthropic package is not installed: pip install 'mutandis[literature]'"
        ) from exc

    try:
        client = anthropic.Anthropic(api_key=api_key) if api_key else anthropic.Anthropic()
    except Exception as exc:
        raise LiteratureUnavailable(
            "no Anthropic credentials found: set ANTHROPIC_API_KEY"
        ) from exc

    claims: list[Claim] = []
    notes: list[str] = []
    discarded = 0
    answered = 0
    for paper in papers:
        payload: Any = None
        path = _cache_path(cache_dir, paper, protein, sub, model) if cache_dir else None
        if path is not None and path.exists():
            try:
                payload = json.loads(path.read_text())
            except (OSError, json.JSONDecodeError):
                payload = None
        if payload is None:
            try:
                response = client.messages.create(
                    model=model,
                    max_tokens=8000,
                    system=[{"type": "text", "text": _SYSTEM,
                             "cache_control": {"type": "ephemeral"}}],
                    messages=[{"role": "user", "content": _prompt(paper, protein, sub)}],
                    output_config={"format": {"type": "json_schema", "schema": _SCHEMA}},
                )
            except Exception as exc:
                notes.append(f"PMID {paper.pmid}: the request failed ({exc})")
                continue
            if response.stop_reason in ("refusal", "max_tokens"):
                notes.append(
                    f"PMID {paper.pmid}: no claims taken, the reply stopped on "
                    f"{response.stop_reason}"
                )
                continue
            text = next((b.text for b in response.content if b.type == "text"), "")
            try:
                payload = json.loads(text)
            except json.JSONDecodeError:
                notes.append(f"PMID {paper.pmid}: the reply was not valid JSON")
                continue
            if path is not None:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(json.dumps(payload))
        raw = payload.get("claims") if isinstance(payload, dict) else None
        if not isinstance(raw, list):
            continue
        answered += 1
        kept, dropped = _accept(raw, paper)
        claims.extend(kept)
        notes.extend(dropped)
        discarded += len(raw) - len(kept)
    return claims, discarded, notes, answered


def assemble(
    fetcher: Fetcher,
    protein: Protein,
    sub: Substitution,
    model: str = DEFAULT_MODEL,
    limit: int = MAX_PAPERS,
    api_key: str | None = None,
) -> Literature:
    """Search, read and extract. The one call ``assess`` makes."""
    if fetcher.offline:
        return Literature(skipped="the run is offline, so no papers were retrieved")
    papers, runs = search(fetcher, protein, sub, limit=limit)
    if not papers:
        return Literature(
            model=model, queries=runs,
            skipped="no paper in Europe PMC names this protein and this residue",
        )
    try:
        claims, discarded, notes, answered = extract(
            papers, protein, sub, model=model,
            cache_dir=fetcher.cache_dir, api_key=api_key,
        )
    except LiteratureUnavailable as exc:
        return Literature(model=model, queries=runs,
                          considered=len(papers), skipped=str(exc))
    if answered == 0:
        # Every request failed. Reporting this as "found nothing" would be a false
        # negative dressed as a finding, which is the one thing this tool must not do.
        reason = notes[0] if notes else "no paper could be read"
        return Literature(
            model=model, queries=runs, considered=len(papers),
            skipped=f"every request to the model failed - {reason}",
        )
    return Literature(
        model=model,
        queries=runs,
        considered=answered,
        full_text_read=sum(1 for p in papers if p.full_text),
        claims=claims,
        discarded=discarded,
        discard_notes=notes,
    )
