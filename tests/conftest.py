import math

import pytest

from peptide_builder.core import find_martinize2
from peptide_builder.errors import BuilderError


def _has_martinize2() -> bool:
    try:
        find_martinize2()
    except BuilderError:
        return False
    return True


requires_martinize2 = pytest.mark.skipif(
    not _has_martinize2(), reason="martinize2 (pip install vermouth) is not available"
)


def read_gro(path):
    """Return (atoms, box) where atoms are (resid, resname, atomname, xyz) in nm."""
    lines = path.read_text().splitlines()
    count = int(lines[1])
    atoms = []
    for line in lines[2 : 2 + count]:
        atoms.append(
            (
                int(line[0:5]),
                line[5:10].strip(),
                line[10:15].strip(),
                tuple(float(line[start : start + 8]) for start in (20, 28, 36)),
            )
        )
    box = tuple(float(value) for value in lines[2 + count].split())
    return atoms, box


def backbone_xyz(atoms):
    return [xyz for _, _, name, xyz in atoms if name == "BB"]


def read_itp_atoms(path):
    """Return [(atomtype, resname, atomname, charge)] from the [ atoms ] section."""
    rows = []
    section = None
    for line in path.read_text().splitlines():
        stripped = line.split(";", 1)[0].strip()
        if not stripped or stripped.startswith("#"):
            continue
        if stripped.startswith("["):
            section = stripped.strip("[] ").lower()
            continue
        if section == "atoms":
            fields = stripped.split()
            rows.append((fields[1], fields[3], fields[4], float(fields[6])))
    return rows


def distance(a, b):
    return math.dist(a, b)
