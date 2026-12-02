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


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.sources:
        _print_sources()
        return 0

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
            template=template,
            use_literature=args.literature,
            literature_model=args.literature_model,
            literature_papers=args.papers,
        )
    except FetchError as exc:
        print(f"mutandis: {exc}", file=sys.stderr)
        return 3

    text = render(result)

    if args.out:
        args.out.write_text(text)
        print(f"wrote {args.out}")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
