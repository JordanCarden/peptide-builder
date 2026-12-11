"""Command-line interface for ``python -m peptide_builder``."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .core import (
    ELASTIC_NETWORK_CHOICES,
    POSITION_RESTRAINT_CHOICES,
    TERMINUS_CHOICES,
    build_peptide,
)
from .errors import BuilderError


def _program_name() -> str:
    if Path(sys.argv[0]).stem == "peptide-builder":
        return "peptide-builder"
    return "python -m peptide_builder"


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=_program_name(),
        description=(
            "Convert a peptide sequence into molecule-level Martini 3 ITP and GRO files "
            "using martinize2."
        ),
    )
    parser.add_argument(
        "--sequence",
        required=True,
        help=(
            "peptide, N to C terminus: one-letter (KLVFF) or hyphenated three-letter "
            "(Lys-Leu-Val-Phe-Phe, D-Ala allowed); a trailing -NH2 sets an amidated "
            "(neutral) C terminus"
        ),
    )
    parser.add_argument("--name", required=True, help="GROMACS molecule and output basename")
    parser.add_argument("--output-dir", required=True, type=Path, help="output directory")
    parser.add_argument(
        "--ss",
        default="C",
        metavar="DSSP",
        help=(
            "secondary structure: one DSSP letter for the whole peptide or one per "
            "residue (H helix, E strand, C coil, ...); default C. Also sets the "
            "starting backbone geometry"
        ),
    )
    parser.add_argument(
        "--n-terminus",
        choices=TERMINUS_CHOICES,
        default=None,
        help="N-terminal state; default charged",
    )
    parser.add_argument(
        "--c-terminus",
        choices=TERMINUS_CHOICES,
        default=None,
        help="C-terminal state; default charged, or neutral when the sequence ends in -NH2",
    )
    parser.add_argument(
        "--position-restraints",
        choices=POSITION_RESTRAINT_CHOICES,
        default="backbone",
        help="beads restrained in the ITP's #ifdef POSRES block; default backbone",
    )
    parser.add_argument(
        "--elastic-network",
        choices=ELASTIC_NETWORK_CHOICES,
        default="off",
        help="add martinize2's default elastic network to hold the starting shape; default off",
    )
    parser.add_argument(
        "--force", action="store_true", help="replace existing NAME.itp and NAME.gro"
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="show martinize2's own messages"
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        result = build_peptide(
            args.sequence,
            args.name,
            args.output_dir,
            secondary_structure=args.ss,
            n_terminus=args.n_terminus,
            c_terminus=args.c_terminus,
            position_restraints=args.position_restraints,
            elastic_network=args.elastic_network,
            force=args.force,
            verbose=args.verbose,
        )
    except BuilderError as exc:
        print(f"peptide-builder: error: {exc}", file=sys.stderr)
        return 2

    for warning in result.warnings:
        print(f"WARNING: {warning}", file=sys.stderr)
    print(f"Wrote {result.itp_path}")
    print(f"Wrote {result.gro_path}")
    print(
        f"{result.sequence}: {len(result.sequence)} residues, {result.bead_count} beads, "
        f"net charge {result.net_charge:+g}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
