"""Command-line entry point.

The CLI is deliberately thin. It resolves input, runs the assessment, and writes
markdown. All the judgement lives in :mod:`mutandis.assess`, so the same
assessment can be driven from a notebook, a script or an agent without going
through argument parsing.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from mutandis import __version__, notation
from mutandis.assess import assess
from mutandis.literature import DEFAULT_MODEL, MAX_PAPERS
from mutandis.monitor import (
    EXIT_CHANGED,
    EXIT_QUIET,
    State,
    StateError,
    baseline,
    check,
    default_state_path,
)
from mutandis.monitor import render as render_changes
from mutandis.net import Fetcher, FetchError, NotFound, default_cache_dir
from mutandis.primers import TemplateError, read_fasta
from mutandis.report import render
from mutandis.sources import EXCLUDED, SOURCES, restricted_sources
from mutandis.uniprot import fetch_protein

__all__ = ["main", "build_parser"]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="mutandis",
        description=(
            "Assess a single point mutation in a protein: what is known about the "
            "position, what the substitution changes chemically and structurally, "
            "and what cannot be assessed."
        ),
        epilog=(
            "Examples:\n"
            "  mutandis P00918 H94A\n"
            "  mutandis CAH2_HUMAN p.His94Ala\n"
            "  mutandis P04637 R175H --out tp53_r175h.md\n\n"
            "Data licences differ from this tool's MIT licence. See NOTICE.md."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "protein",
        nargs="?",
        help="UniProt accession (P00918), entry name (CAH2_HUMAN), "
        "or a gene name with an organism ('CA2 human')",
    )
    parser.add_argument(
        "mutation",
        nargs="?",
        help="the substitution: D156A, p.Asp156Ala, p.(Asp156Ala)",
    )
    parser.add_argument("-o", "--out", type=Path, help="write the report to a file")
    parser.add_argument(
        "--template",
        type=Path,
        help="FASTA (or bare sequence) file holding your construct's DNA. "
        "Needed for primer design, which must match the template in your tube "
        "rather than the native gene",
    )
    parser.add_argument(
        "--no-conservation",
        action="store_true",
        help="skip the homologue alignment (the slowest step, a few seconds)",
    )
    parser.add_argument(
        "--no-disorder",
        action="store_true",
        help="skip the disorder lookup (one request to MobiDB). Without it a "
        "position in a disordered region gets no binding elements and no region "
        "chemistry, and a low pLDDT is reported as a gap again",
    )
    parser.add_argument(
        "--no-pathogenicity",
        action="store_true",
        help="skip the calibrated prediction (one request to ProtVar for the "
        "AlphaMissense score). Without it the report carries no model output at all",
    )
    parser.add_argument(
        "--no-stability",
        action="store_true",
        help="skip the ddG lookup (one request to ProtVar for FoldX's precomputed "
        "stability change). Without it the structural call rests on the rules alone",
    )
    parser.add_argument(
        "--no-structure",
        action="store_true",
        help="skip the AlphaFold model (faster, and the only network call of any size)",
    )
    parser.add_argument(
        "--literature",
        action="store_true",
        help="read papers from Europe PMC and extract cited claims with a language "
        "model. Off by default: it needs ANTHROPIC_API_KEY and it costs money per "
        "run. Every claim it reports carries a verbatim quote, and the rest of the "
        "report is unaffected by it",
    )
    parser.add_argument(
        "--literature-model",
        default=DEFAULT_MODEL,
        metavar="ID",
        help=f"model used to read the papers (default: {DEFAULT_MODEL}). A cheaper "
        "model is a reasonable choice for a wide first pass; the report always "
        "names which one ran",
    )
    parser.add_argument(
        "--papers",
        type=int,
        default=MAX_PAPERS,
        metavar="N",
        help=f"papers to read when --literature is on (default: {MAX_PAPERS}). "
        "One request each, so this is the cost dial",
    )
    watch = parser.add_argument_group(
        "watching",
        "A report is a photograph of the evidence. These keep a record of what it "
        "showed, and tell you when something changed that would change your mind.",
    )
    watch.add_argument(
        "--watch",
        action="store_true",
        help="record this assessment as a baseline, then report it as usual. "
        "Later --check runs compare against it",
    )
    watch.add_argument(
        "--forget",
        action="store_true",
        help="stop watching this protein and mutation, and discard its history",
    )
    watch.add_argument(
        "--check",
        action="store_true",
        help="check every watched mutation and print only what changed. Prints "
        f"nothing and exits {EXIT_QUIET} when nothing did, and exits "
        f"{EXIT_CHANGED} when something did, so a cron line needs no parsing. "
        "Never calls a language model",
    )
    watch.add_argument(
        "--watching",
        action="store_true",
        help="list what is being watched, and when each was last checked",
    )
    watch.add_argument(
        "--state",
        type=Path,
        default=None,
        metavar="PATH",
        help=f"the watch list (default: {default_state_path()}). Plain JSON, kept "
        "outside the cache so --clear-cache cannot erase a baseline",
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="use only what is already cached, for reproducing an earlier report",
    )
    parser.add_argument(
        "--cache-dir", type=Path, default=None, help=f"default: {default_cache_dir()}"
    )
    parser.add_argument("--clear-cache", action="store_true", help="empty the cache and exit")
    parser.add_argument(
        "--sources", action="store_true", help="list every data source and its licence, then exit"
    )
    parser.add_argument("--version", action="version", version=f"mutandis {__version__}")
    return parser


def _print_sources() -> None:
    print("Sources used by default (open for any use, commercial included):\n")
    for source in SOURCES.values():
        if source.restricted:
            continue
        print(f"  {source.name}\n    {source.licence}\n    {source.url}")
        if source.note:
            print(f"    note: {source.note}")
    print("\nRestricted sources (not contacted unless explicitly enabled; free for")
    print("non-commercial research only, and not integrated in this version):\n")
    for source in restricted_sources():
        print(f"  {source.name}\n    {source.licence}\n    {source.url}")
    print("\nDeliberately excluded:\n")
    for key, reason in EXCLUDED.items():
        print(f"  {key}\n    {reason}\n")
    print("Full detail, including the standing rules on training and "
          "redistribution, is in NOTICE.md.")


def _list_watches(state: State) -> None:
    if not state.watches:
        print(
            "Nothing is being watched. Add one by running an assessment with "
            "--watch, for example: mutandis P00918 H94A --watch"
        )
        return
    print(f"{len(state.watches)} watched in {state.path}:\n")
    for watch in state.watches.values():
        snap = watch.latest
        line = f"  {watch.protein} {watch.mutation}"
        if snap is not None:
            line += f"  {snap.canonical_key}"
        print(line)
        print(f"    added {watch.added or 'unknown'}, last checked "
              f"{watch.checked or 'never'}, {len(watch.history)} "
              f"snapshot{'' if len(watch.history) == 1 else 's'}")
        if watch.stale:
            print("    STALE: the sequence moved and the mutation can no longer be "
                  "placed. Re-run the assessment with --watch to re-baseline")


def _run_check(state: State, cache_dir: Path | None) -> int:
    """Check every watch against what the sources serve now.

    The cache is kept, and the monitor drops only the two responses that have to be
    fresh: the UniProt entry and the retraction search. A monitor that re-downloaded
    every structure would be slow, and would spend EBI's capacity to learn nothing.
    """
    if not state.watches:
        print(
            "mutandis: nothing is being watched. Run an assessment with --watch "
            "first",
            file=sys.stderr,
        )
        return EXIT_QUIET

    fetcher = Fetcher(cache_dir=cache_dir)
    results = [check(watch, fetcher) for watch in state.watches.values()]
    state.save()

    text = render_changes(results, state)
    if not text:
        # Silence is the normal outcome, and it is what keeps a scheduled run from
        # mailing anybody. An interactive user gets a line; a pipe gets nothing.
        if sys.stdout.isatty():
            print(f"nothing changed in {len(results)} watched "
                  f"{'mutation' if len(results) == 1 else 'mutations'}")
        return EXIT_QUIET

    print(text, end="")
    return EXIT_CHANGED


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.sources:
        _print_sources()
        return 0

    state: State | None = None
    if args.watch or args.forget or args.check or args.watching:
        try:
            state = State.load(args.state or default_state_path())
        except StateError as exc:
            print(f"mutandis: {exc}", file=sys.stderr)
            return 1

    if args.watching and state is not None:
        _list_watches(state)
        return 0

    if args.check and state is not None:
        return _run_check(state, args.cache_dir)

    fetcher = Fetcher(cache_dir=args.cache_dir, offline=args.offline)

    if args.clear_cache:
        print(f"removed {fetcher.clear()} cached files from {fetcher.cache_dir}")
        return 0

    if not args.protein or not args.mutation:
        parser.print_usage(sys.stderr)
        print("\nmutandis: give a protein and a mutation, for example: "
              "mutandis P00918 H94A", file=sys.stderr)
        return 2

    try:
        protein = fetch_protein(args.protein, fetcher)
    except NotFound as exc:
        print(f"mutandis: {exc}", file=sys.stderr)
        return 1
    except FetchError as exc:
        print(f"mutandis: {exc}", file=sys.stderr)
        return 3

    if not protein.sequence:
        print(f"mutandis: {protein.accession} carries no sequence", file=sys.stderr)
        return 1

    try:
        sub = notation.parse(args.mutation, protein.sequence)
    except notation.SequenceMismatch as exc:
        print(f"mutandis: {exc}", file=sys.stderr)
        print(
            f"\n  {protein.accession} ({protein.entry_name}), sequence version "
            f"{protein.sequence_version}, {len(protein.sequence)} residues.\n"
            "  If your numbering comes from a different isoform, give that "
            "accession directly (for example P00918-2).",
            file=sys.stderr,
        )
        return 1
    except notation.NotationError as exc:
        print(f"mutandis: {exc}", file=sys.stderr)
        return 2

    if args.forget and state is not None:
        if state.forget(protein.accession, str(sub)):
            state.save()
            print(f"no longer watching {protein.accession} {sub}")
            return 0
        print(
            f"mutandis: {protein.accession} {sub} was not being watched",
            file=sys.stderr,
        )
        return 1

    template: str | None = None
    if args.template:
        try:
            template = read_fasta(args.template.read_text())
        except OSError as exc:
            print(f"mutandis: could not read the template: {exc}", file=sys.stderr)
            return 1
        except TemplateError as exc:
            print(f"mutandis: {exc}", file=sys.stderr)
            return 2

    try:
        result = assess(
            protein,
            sub,
            fetcher,
            use_structure=not args.no_structure,
            use_conservation=not args.no_conservation,
            use_disorder=not args.no_disorder,
            use_pathogenicity=not args.no_pathogenicity,
            use_stability=not args.no_stability,
            template=template,
            use_literature=args.literature,
            literature_model=args.literature_model,
            literature_papers=args.papers,
        )
    except FetchError as exc:
        print(f"mutandis: {exc}", file=sys.stderr)
        return 3

    text = render(result)

    if args.watch and state is not None:
        try:
            watched, flagged = baseline(
                state,
                result,
                flags={
                    "structure": not args.no_structure,
                    "conservation": not args.no_conservation,
                    "disorder": not args.no_disorder,
                    "pathogenicity": not args.no_pathogenicity,
                    "stability": not args.no_stability,
                    "literature": args.literature,
                },
                fetcher=fetcher,
            )
        except FetchError as exc:
            print(f"mutandis: baseline not recorded: {exc}", file=sys.stderr)
        else:
            state.save()
            print(
                f"watching {watched.protein} {watched.mutation}; baseline recorded "
                f"in {state.path}",
                file=sys.stderr,
            )
            for pmid, kind in sorted(flagged.items()):
                print(
                    f"mutandis: PMID:{pmid}, part of the evidence behind this "
                    f"assessment, is flagged in Europe PMC as {kind}. Check what "
                    "rested on it before you rely on this report.",
                    file=sys.stderr,
                )

    if args.out:
        args.out.write_text(text)
        print(f"wrote {args.out}")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
