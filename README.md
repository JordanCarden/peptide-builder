# Peptide Builder — Martini 3 peptides

`peptide_builder` converts a peptide sequence into exactly two molecule-level
GROMACS files:

- `NAME.itp` — molecule topology (Martini 3.0.0.1, via martinize2)
- `NAME.gro` — coarse-grained coordinates in nm, in a box with 1 nm padding

It is the peptide counterpart of `nucleic-builder` and follows the same
interface: `--sequence`, `--name`, `--output-dir`, `--force`, `--verbose`.

## Install

Python 3.9 or newer. In a fresh environment:

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[test]'
```

This installs `martinize2` (from `vermouth`), `PeptideBuilder` and Biopython.
The console command is `peptide-builder`; `python -m peptide_builder` is
equivalent. GROMACS is not needed to generate files.

## Quick start

```bash
python -m peptide_builder --sequence KLVFF --name PEP --output-dir output
```

```text
Wrote output/PEP.itp
Wrote output/PEP.gro
KLVFF: 5 residues, 15 beads, net charge +1
```

More examples:

```bash
# Three-letter input with an amidated C terminus
python -m peptide_builder --sequence Lys-Leu-Val-Phe-Phe-NH2 --name ABETA --output-dir output

# Helical peptide held by an elastic network
python -m peptide_builder --sequence AEAAAKEAAAKA --ss H --elastic-network on --name HLX --output-dir output

# Per-residue secondary structure (one DSSP letter per residue)
python -m peptide_builder --sequence GSWQCYEHKW --ss CCEEEEEECC --name HAIR --output-dir output
```

The command refuses to replace an existing `NAME.itp` or `NAME.gro`; pass
`--force` to replace them. Temporary all-atom and CG PDBs are deleted.

## Options

| Option | Default | Meaning |
|---|---|---|
| `--sequence` | required | N→C peptide. One-letter (`KLVFF`) or hyphenated three-letter (`Lys-Leu-Val`). `D-Ala` style D-residues and a trailing `-NH2` are accepted. |
| `--name` | required | Output basename and ITP `[ moleculetype ]` name. Starts with a letter; letters, digits, `.`, `_`, `+`, `-`. |
| `--output-dir` | required | Where the two files go. |
| `--ss` | `C` | Secondary structure: one DSSP letter for the whole peptide or one per residue (`H`, `G`, `I`, `E`, `B`, `T`, `S`, `C`). Sets both martinize2's bonded terms and the starting backbone (helix φ/ψ = −57/−47, strand −120/130, otherwise extended). |
| `--n-terminus` | `charged` | `charged` (Q5, +1) or `neutral` (P6, 0). |
| `--c-terminus` | `charged` | `charged` (Q5, −1) or `neutral` (P6, 0). A sequence ending in `-NH2` defaults to `neutral`. |
| `--position-restraints` | `backbone` | Beads in the ITP's `#ifdef POSRES` block: `backbone`, `all` or `none`. |
| `--elastic-network` | `off` | `on` adds martinize2's default elastic network, which holds the starting shape. |
| `--force` | off | Replace existing output files. |
| `-v`, `--verbose` | off | Show martinize2's own messages. |

From Python:

```python
from peptide_builder import build_peptide

result = build_peptide("KLVFF", "PEP", "output", secondary_structure="C")
print(result.itp_path, result.gro_path, result.net_charge)
```

## Use the files in GROMACS

The ITP holds one molecule type. Download the Martini 3 force-field files from
[cgmartini.nl](https://cgmartini.nl) and include them first:

```gromacs
#include "martini_v3.0.0.itp"
#include "martini_v3.0.0_ions_v1.itp"
#include "martini_v3.0.0_solvents_v1.itp"
#include "PEP.itp"

[ system ]
Peptide system

[ molecules ]
PEP  1
```

Define `-DPOSRES` in your mdp to switch on the position restraints.

## What it does and does not do

- The default (`--ss C`, charged termini, backbone restraints) starts from
  PeptideBuilder's standard extended chain and uses martinize2's standard
  settings. GRO coordinates are converted from the CG PDB's Å to nm.
- The starting structure is an idealized backbone, not a predicted fold.
- Martini 3 has no chirality: D-residues are built and mapped as their L forms,
  and the tool prints a warning.
- Martini 3.0.0.1 in martinize2 has no dedicated amide or acetyl terminal bead;
  "neutral" uses the uncharged P6 bead, which is also used for amidated C termini.
- Non-standard residues (Aib, Nal, Orn, lipidated Lys, ...) are rejected because
  martinize2 has no Martini 3 mapping for them.
- Only one chain per molecule; no cyclic peptides or disulfides between chains.

## Tests

```bash
python -m pytest -v
```

The GROMACS smoke tests (grompp, minimization and 1,000 MD steps in vacuum for
coil, amidated, helix + elastic network, and mixed coil/strand peptides) run when
`gmx` is available and Martini 3 files are provided:

```bash
PEPTIDE_BUILDER_MARTINI_DIR=/path/to/martini3 GMX=/path/to/gmx python -m pytest -v
```

They show the files run in GROMACS, not that a peptide model is physically
validated.

## Citation

Please cite Martini 3 and martinize2 (the ITP header lists both):

- P. C. T. Souza et al., *Nature Methods* 18, 382–388 (2021),
  https://doi.org/10.1038/s41592-021-01098-3
- P. C. Kroon et al., *eLife* (2024), https://doi.org/10.7554/eLife.90627
