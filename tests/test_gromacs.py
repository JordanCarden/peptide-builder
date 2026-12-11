"""GROMACS smoke tests: grompp, minimization and a short MD run in vacuum.

Requires ``gmx`` (or $GMX) and a directory holding ``martini_v3.0.0.itp`` in
$PEPTIDE_BUILDER_MARTINI_DIR. These prove the files are usable by GROMACS, not
that any peptide model is physically validated.
"""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from peptide_builder import build_peptide

from conftest import requires_martinize2

GMX = os.environ.get("GMX") or shutil.which("gmx")
MARTINI_DIR = os.environ.get("PEPTIDE_BUILDER_MARTINI_DIR")

pytestmark = [
    pytest.mark.integration,
    requires_martinize2,
    pytest.mark.skipif(not GMX, reason="gmx not found; set GMX"),
    pytest.mark.skipif(
        not MARTINI_DIR or not (Path(MARTINI_DIR) / "martini_v3.0.0.itp").exists(),
        reason="set PEPTIDE_BUILDER_MARTINI_DIR to a folder with martini_v3.0.0.itp",
    ),
]

COMMON_MDP = """\
cutoff-scheme   = Verlet
nstlist         = 20
pbc             = xyz
coulombtype     = reaction-field
rcoulomb        = 1.1
epsilon_r       = 15
epsilon_rf      = 0
vdw_type        = cutoff
vdw-modifier    = Potential-shift-verlet
rvdw            = 1.1
"""

EM_MDP = COMMON_MDP + """\
integrator      = steep
nsteps          = 2000
emtol           = 100
"""

MD_MDP = COMMON_MDP + """\
integrator      = md
dt              = 0.02
nsteps          = 1000
tcoupl          = v-rescale
tc-grps         = System
tau_t           = 1.0
ref_t           = 300
gen_vel         = yes
gen_temp        = 300
gen_seed        = 2026
constraints     = none
"""


def _gmx(args, cwd):
    completed = subprocess.run(
        [GMX, "-quiet", *args], cwd=cwd, text=True, capture_output=True
    )
    output = completed.stdout + completed.stderr
    assert completed.returncode == 0, output[-3000:]
    assert not re.search(r"\bnan\b|\bWARNING\b", output, flags=re.IGNORECASE), output[-3000:]
    return output


@pytest.mark.parametrize(
    "sequence, options",
    [
        ("KLVFFAE", {}),
        ("Lys-Leu-Val-Phe-Phe-NH2", {"n_terminus": "neutral"}),
        ("AEAAAKEAAAKA", {"secondary_structure": "H", "elastic_network": "on"}),
        ("GSWQCYEHKW", {"secondary_structure": "CCEEEEEECC"}),
    ],
)
def test_minimize_and_run(tmp_path, sequence, options):
    result = build_peptide(sequence, "PEP", tmp_path, **options)
    shutil.copy(Path(MARTINI_DIR) / "martini_v3.0.0.itp", tmp_path)
    (tmp_path / "topol.top").write_text(
        '#include "martini_v3.0.0.itp"\n'
        f'#include "{result.itp_path.name}"\n\n'
        "[ system ]\npeptide in vacuum\n\n"
        "[ molecules ]\nPEP 1\n"
    )
    (tmp_path / "em.mdp").write_text(EM_MDP)
    (tmp_path / "md.mdp").write_text(MD_MDP)

    _gmx(["grompp", "-f", "em.mdp", "-c", "PEP.gro", "-p", "topol.top", "-o", "em.tpr"], tmp_path)
    _gmx(["mdrun", "-deffnm", "em", "-nt", "1"], tmp_path)
    _gmx(["grompp", "-f", "md.mdp", "-c", "em.gro", "-p", "topol.top", "-o", "md.tpr"], tmp_path)
    _gmx(["mdrun", "-deffnm", "md", "-nt", "1"], tmp_path)
    assert (tmp_path / "md.gro").exists()
