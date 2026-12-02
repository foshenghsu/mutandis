"""Command-line entry point.

The CLI is deliberately thin. It resolves input, runs the assessment, and writes
markdown. All the judgement lives in :mod:`mutscope.assess`, so the same
assessment can be driven from a notebook, a script or an agent without going
through argument parsing.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from mutscope import __version__, notation
from mutscope.assess import assess
from mutscope.net import Fetcher, FetchError, NotFound, default_cache_dir
from mutscope.report import render
from mutscope.sources import EXCLUDED, SOURCES, restricted_sources
from mutscope.uniprot import fetch_protein

__all__ = ["main", "build_parser"]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="mutscope",
        description=(
            "Assess a single point mutation in a protein: what is known about the "
            "position, what the substitution changes chemically and structurally, "
            "and what cannot be assessed."
        ),
        epilog=(
            "Examples:\n"
            "  mutscope P00918 H94A\n"
            "  mutscope CAH2_HUMAN p.His94Ala\n"
            "  mutscope P04637 R175H --out tp53_r175h.md\n\n"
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
        "--no-structure",
        action="store_true",
        help="skip the AlphaFold model (faster, and the only network call of any size)",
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
    parser.add_argument("--version", action="version", version=f"mutscope {__version__}")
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
        print("\nmutscope: give a protein and a mutation, for example: "
              "mutscope P00918 H94A", file=sys.stderr)
        return 2

    try:
        protein = fetch_protein(args.protein, fetcher)
    except NotFound as exc:
        print(f"mutscope: {exc}", file=sys.stderr)
        return 1
    except FetchError as exc:
        print(f"mutscope: {exc}", file=sys.stderr)
        return 3

    if not protein.sequence:
        print(f"mutscope: {protein.accession} carries no sequence", file=sys.stderr)
        return 1

    try:
        sub = notation.parse(args.mutation, protein.sequence)
    except notation.SequenceMismatch as exc:
        print(f"mutscope: {exc}", file=sys.stderr)
        print(
            f"\n  {protein.accession} ({protein.entry_name}), sequence version "
            f"{protein.sequence_version}, {len(protein.sequence)} residues.\n"
            "  If your numbering comes from a different isoform, give that "
            "accession directly (for example P00918-2).",
            file=sys.stderr,
        )
        return 1
    except notation.NotationError as exc:
        print(f"mutscope: {exc}", file=sys.stderr)
        return 2

    try:
        result = assess(protein, sub, fetcher, use_structure=not args.no_structure)
    except FetchError as exc:
        print(f"mutscope: {exc}", file=sys.stderr)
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
