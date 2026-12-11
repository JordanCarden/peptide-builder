"""Build Martini 3 peptide ITP/GRO files from a sequence.

Pipeline: sequence -> idealized all-atom PDB (PeptideBuilder) -> martinize2
(Martini 3.0.0.1) -> ``NAME.itp`` + ``NAME.gro`` in nm. Temporary files are
deleted; only the two molecule files are written to the output directory.
"""

from __future__ import annotations

import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union

from . import __version__
from .errors import BuilderError
from .sequence import ParsedSequence, parse_sequence

FORCE_FIELD = "martini3001"
INTERNAL_NAME = "PEP"
BOX_PADDING_NM = 1.0

NAME_PATTERN = re.compile(r"^[A-Za-z][A-Za-z0-9._+-]*$")
SS_CODES = frozenset("HGIEBTSC")
HELIX_CODES = frozenset("HGI")
STRAND_CODES = frozenset("EB")
HELIX_PHI_PSI = (-57.0, -47.0)
STRAND_PHI_PSI = (-120.0, 130.0)

TERMINUS_CHOICES = ("charged", "neutral")
N_TERMINUS_MODIFICATION = {"charged": "N-ter", "neutral": "NH2-ter"}
C_TERMINUS_MODIFICATION = {"charged": "C-ter", "neutral": "COOH-ter"}
POSITION_RESTRAINT_CHOICES = ("backbone", "all", "none")
ELASTIC_NETWORK_CHOICES = ("off", "on")


@dataclass
class BuildResult:
    itp_path: Path
    gro_path: Path
    sequence: str
    secondary_structure: str
    bead_count: int
    net_charge: float
    warnings: list[str] = field(default_factory=list)


def build_peptide(
    sequence: Union[str, ParsedSequence],
    name: str,
    output_dir: Union[str, Path],
    *,
    secondary_structure: str = "C",
    n_terminus: Optional[str] = None,
    c_terminus: Optional[str] = None,
    position_restraints: str = "backbone",
    elastic_network: str = "off",
    force: bool = False,
    verbose: bool = False,
) -> BuildResult:
    """Write ``NAME.itp`` and ``NAME.gro`` for ``sequence`` into ``output_dir``.

    ``n_terminus``/``c_terminus`` default to ``"charged"``, except that a
    sequence ending in ``-NH2`` defaults the C terminus to ``"neutral"``.
    """
    parsed = sequence if isinstance(sequence, ParsedSequence) else parse_sequence(sequence)
    _validate_name(name)
    ss = _expand_secondary_structure(secondary_structure, len(parsed))
    n_terminus = _check_choice("n_terminus", n_terminus or "charged", TERMINUS_CHOICES)
    if parsed.amidated:
        if c_terminus == "charged":
            raise BuilderError(
                "The sequence ends in -NH2 (amidated), which conflicts with a charged "
                "C terminus. Drop -NH2 or use the neutral C terminus."
            )
        c_terminus = "neutral"
    c_terminus = _check_choice("c_terminus", c_terminus or "charged", TERMINUS_CHOICES)
    _check_choice("position_restraints", position_restraints, POSITION_RESTRAINT_CHOICES)
    _check_choice("elastic_network", elastic_network, ELASTIC_NETWORK_CHOICES)

    warnings = _collect_warnings(parsed, ss, elastic_network)

    output_dir = Path(output_dir)
    itp_out = output_dir / f"{name}.itp"
    gro_out = output_dir / f"{name}.gro"
    if not force:
        existing = [str(path) for path in (itp_out, gro_out) if path.exists()]
        if existing:
            raise BuilderError(
                "Refusing to replace existing file(s): "
                + ", ".join(existing)
                + ". Pass --force to replace them."
            )

    martinize2 = find_martinize2()
    command_args = [
        "-ff",
        FORCE_FIELD,
        "-ss",
        ss,
        "-p",
        position_restraints,
        "-nter",
        N_TERMINUS_MODIFICATION[n_terminus],
        "-cter",
        C_TERMINUS_MODIFICATION[c_terminus],
        "-name",
        INTERNAL_NAME,
    ]
    if elastic_network == "on":
        command_args.append("-elastic")

    with tempfile.TemporaryDirectory(prefix="peptide_builder_") as tmp:
        tmp_dir = Path(tmp)
        aa_pdb = tmp_dir / "peptide_aa.pdb"
        cg_pdb = tmp_dir / "peptide_cg.pdb"
        top_path = tmp_dir / "peptide.top"

        build_all_atom_pdb(parsed.one_letter, ss, aa_pdb)

        command = [martinize2, "-f", aa_pdb.name, "-x", cg_pdb.name, "-o", top_path.name]
        command += command_args
        completed = subprocess.run(command, cwd=tmp_dir, text=True, capture_output=True)
        if verbose:
            for stream in (completed.stdout, completed.stderr):
                if stream.strip():
                    print(stream.rstrip(), file=sys.stderr)
        if completed.returncode != 0:
            detail = (completed.stderr or completed.stdout or "").strip()[-2000:]
            raise BuilderError(f"martinize2 failed:\n{detail}")

        martinize_itp = _find_martinize_itp(top_path)
        # martinize2 records its own absolute path; keep shared files machine-neutral.
        itp_body = martinize_itp.read_text().replace(martinize2, "martinize2")
        itp_body = _rename_moleculetype(itp_body, name)
        atom_charges = _itp_atom_charges(itp_body)
        gro_text, bead_count = cg_pdb_to_gro(
            cg_pdb.read_text(), title=f"{name} Martini 3 peptide {parsed.one_letter}"
        )

    if bead_count != len(atom_charges):
        raise BuilderError(
            f"Bead count mismatch: GRO has {bead_count} beads but the ITP has "
            f"{len(atom_charges)} atoms."
        )

    net_charge = round(sum(atom_charges), 4)
    header = _provenance_header(
        parsed=parsed,
        name=name,
        ss=ss,
        n_terminus=n_terminus,
        c_terminus=c_terminus,
        martinize_args=command_args,
        net_charge=net_charge,
        warnings=warnings,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    _atomic_write(itp_out, header + itp_body)
    _atomic_write(gro_out, gro_text)

    return BuildResult(
        itp_path=itp_out,
        gro_path=gro_out,
        sequence=parsed.one_letter,
        secondary_structure=ss,
        bead_count=bead_count,
        net_charge=net_charge,
        warnings=warnings,
    )


def find_martinize2() -> str:
    """Locate martinize2: $PEPTIDE_BUILDER_MARTINIZE2, next to Python, then PATH."""
    override = os.environ.get("PEPTIDE_BUILDER_MARTINIZE2")
    if override:
        if Path(override).is_file() and os.access(override, os.X_OK):
            return override
        raise BuilderError(f"PEPTIDE_BUILDER_MARTINIZE2={override!r} is not an executable file.")
    sibling = Path(sys.executable).with_name("martinize2")
    if sibling.is_file() and os.access(sibling, os.X_OK):
        return str(sibling)
    on_path = shutil.which("martinize2")
    if on_path:
        return on_path
    raise BuilderError(
        "martinize2 was not found. Install it with `pip install vermouth` in this "
        "environment, or set PEPTIDE_BUILDER_MARTINIZE2 to its path."
    )


def build_all_atom_pdb(one_letter: str, ss: str, output_path: Path) -> None:
    """Write an idealized heavy-atom PDB whose backbone follows ``ss``.

    Helix codes (H/G/I) use phi/psi = -57/-47 and strand codes (E/B) use
    -120/130. Every other residue keeps PeptideBuilder's extended default, so
    an all-coil peptide is identical to ``make_extended_structure``.
    """
    from Bio.PDB import PDBIO
    from PeptideBuilder import Geometry, PeptideBuilder

    first = Geometry.geometry(one_letter[0])
    structure = PeptideBuilder.initialize_res(first)
    for index in range(1, len(one_letter)):
        geo = Geometry.geometry(one_letter[index])
        phi = _phi_psi(ss[index])
        psi_previous = _phi_psi(ss[index - 1])
        if phi is not None:
            geo.phi = phi[0]
        if psi_previous is not None:
            geo.psi_im1 = psi_previous[1]
        PeptideBuilder.add_residue(structure, geo)

    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(output_path))


def cg_pdb_to_gro(pdb_text: str, title: str) -> tuple[str, int]:
    """Convert a coarse-grained PDB (Å) to GRO (nm) inside a padded box."""
    rows = []
    for line in pdb_text.splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        atom_name = line[12:16].strip()
        residue_name = line[17:21].strip()
        try:
            residue_id = int(line[22:26])
        except ValueError as exc:
            raise BuilderError(f"Unreadable residue number in CG PDB line: {line!r}") from exc
        xyz_nm = tuple(float(line[start : start + 8]) / 10.0 for start in (30, 38, 46))
        rows.append((residue_id, residue_name, atom_name, xyz_nm))
    if not rows:
        raise BuilderError("martinize2 produced an empty coarse-grained structure.")

    lows = [min(row[3][axis] for row in rows) for axis in range(3)]
    highs = [max(row[3][axis] for row in rows) for axis in range(3)]
    shift = [BOX_PADDING_NM - low for low in lows]
    box = [high - low + 2 * BOX_PADDING_NM for low, high in zip(lows, highs)]

    lines = [title[:80], f"{len(rows):5d}"]
    for atom_index, (residue_id, residue_name, atom_name, xyz) in enumerate(rows, start=1):
        x, y, z = (xyz[axis] + shift[axis] for axis in range(3))
        lines.append(
            f"{residue_id % 100000:5d}{residue_name[:5]:<5s}{atom_name[:5]:>5s}"
            f"{atom_index % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}"
        )
    lines.append(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}")
    return "\n".join(lines) + "\n", len(rows)


def _phi_psi(code: str) -> Optional[tuple[float, float]]:
    if code in HELIX_CODES:
        return HELIX_PHI_PSI
    if code in STRAND_CODES:
        return STRAND_PHI_PSI
    return None


def _validate_name(name: str) -> None:
    if not name or not NAME_PATTERN.match(name):
        raise BuilderError(
            f"Invalid molecule name {name!r}: it must start with a letter and contain "
            "only letters, digits, '.', '_', '+' or '-'."
        )


def _check_choice(label: str, value: str, choices: tuple[str, ...]) -> str:
    if value not in choices:
        raise BuilderError(f"{label} must be one of {', '.join(choices)}; got {value!r}.")
    return value


def _expand_secondary_structure(ss: str, length: int) -> str:
    ss = (ss or "").strip().upper()
    if not ss:
        raise BuilderError("Secondary structure is empty.")
    invalid = sorted(set(ss) - SS_CODES)
    if invalid:
        raise BuilderError(
            "Unsupported secondary-structure code(s): "
            + ", ".join(invalid)
            + ". Use DSSP letters H, G, I, E, B, T, S or C."
        )
    if len(ss) == 1:
        return ss * length
    if len(ss) != length:
        raise BuilderError(
            f"Secondary structure has {len(ss)} letters but the peptide has {length} "
            "residues. Give one letter for the whole peptide or one per residue."
        )
    return ss


def _collect_warnings(parsed: ParsedSequence, ss: str, elastic_network: str) -> list[str]:
    warnings = []
    if parsed.d_positions:
        positions = ", ".join(str(position) for position in parsed.d_positions)
        warnings.append(
            f"D-residues at position(s) {positions}: Martini 3 does not represent "
            "chirality, so they are built and mapped as their L forms."
        )
    if elastic_network == "on" and not (set(ss) & (HELIX_CODES | STRAND_CODES)):
        warnings.append(
            "An elastic network on an all-coil peptide locks it in the idealized "
            "extended starting shape."
        )
    return warnings


def _find_martinize_itp(top_path: Path) -> Path:
    if top_path.exists():
        for line in top_path.read_text().splitlines():
            stripped = line.strip()
            if not stripped.startswith("#include"):
                continue
            parts = stripped.split('"')
            if len(parts) < 2 or not parts[1].endswith(".itp") or parts[1] == "martini.itp":
                continue
            candidate = top_path.parent / parts[1]
            if candidate.exists():
                return candidate
    candidates = sorted(top_path.parent.glob("*.itp"))
    if len(candidates) == 1:
        return candidates[0]
    raise BuilderError("Could not find the molecule ITP written by martinize2.")


def _rename_moleculetype(itp_text: str, name: str) -> str:
    lines = itp_text.splitlines()
    in_section = False
    for index, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("["):
            in_section = stripped.replace(" ", "") == "[moleculetype]"
            continue
        if in_section and stripped and not stripped.startswith(";"):
            fields = stripped.split()
            lines[index] = f"{name} {' '.join(fields[1:])}".rstrip()
            return "\n".join(lines) + "\n"
    raise BuilderError("The martinize2 ITP has no [ moleculetype ] entry.")


def _itp_atom_charges(itp_text: str) -> list[float]:
    charges = []
    section = None
    for line in itp_text.splitlines():
        stripped = line.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("["):
            section = stripped.strip("[] ").lower()
            continue
        if section == "atoms" and not stripped.startswith("#"):
            fields = stripped.split()
            charges.append(float(fields[6]) if len(fields) > 6 else 0.0)
    return charges


def _martinize2_version() -> str:
    try:
        from importlib.metadata import version

        return version("vermouth")
    except Exception:
        return "unknown"


def _provenance_header(
    *,
    parsed: ParsedSequence,
    name: str,
    ss: str,
    n_terminus: str,
    c_terminus: str,
    martinize_args: list[str],
    net_charge: float,
    warnings: list[str],
) -> str:
    lines = [
        f"; Generated by peptide-builder {__version__}",
        f"; Molecule: {name}",
        f"; Sequence (N->C): {parsed.one_letter} ({len(parsed)} residues)",
        f"; Secondary structure: {ss}",
        f"; N terminus: {n_terminus}; C terminus: {c_terminus}"
        + (" (input ended in -NH2)" if parsed.amidated else ""),
        f"; Net charge: {net_charge:+g}",
        "; Starting structure: idealized PeptideBuilder backbone (not a predicted fold)",
        f"; Converter: martinize2 (vermouth {_martinize2_version()}) "
        + shlex.join(martinize_args),
    ]
    lines += [f"; WARNING: {warning}" for warning in warnings]
    return "\n".join(lines) + "\n;\n"


def _atomic_write(path: Path, text: str) -> None:
    temporary = path.with_name(f".{path.name}.tmp")
    temporary.write_text(text)
    temporary.replace(path)
