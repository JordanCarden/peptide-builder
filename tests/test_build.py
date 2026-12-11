import pytest
from Bio.PDB import PDBIO
from PeptideBuilder import PeptideBuilder

from peptide_builder import BuilderError, build_peptide
from peptide_builder.__main__ import main
from peptide_builder.core import build_all_atom_pdb

from conftest import backbone_xyz, distance, read_gro, read_itp_atoms, requires_martinize2


def test_all_coil_geometry_matches_make_extended_structure(tmp_path):
    """An all-coil peptide uses PeptideBuilder's standard extended chain unchanged."""
    ours = tmp_path / "ours.pdb"
    reference = tmp_path / "reference.pdb"
    build_all_atom_pdb("KLVFFAE", "CCCCCCC", ours)
    writer = PDBIO()
    writer.set_structure(PeptideBuilder.make_extended_structure("KLVFFAE"))
    writer.save(str(reference))
    assert ours.read_text() == reference.read_text()


@requires_martinize2
def test_default_build_writes_two_consistent_files(tmp_path):
    result = build_peptide("KLVFF", "KLVFF", tmp_path)

    assert sorted(path.name for path in tmp_path.iterdir()) == ["KLVFF.gro", "KLVFF.itp"]
    atoms, box = read_gro(result.gro_path)
    itp_atoms = read_itp_atoms(result.itp_path)
    assert len(atoms) == len(itp_atoms) == result.bead_count == 15
    assert [a[2] for a in atoms] == [a[2] for a in itp_atoms]
    assert result.net_charge == pytest.approx(1.0)

    # Coordinates are in nm: neighbouring backbone beads sit ~0.35 nm apart.
    backbone = backbone_xyz(atoms)
    for first, second in zip(backbone, backbone[1:]):
        assert 0.28 < distance(first, second) < 0.42

    # Molecule sits inside its box with padding.
    for axis in range(3):
        values = [xyz[axis] for *_, xyz in atoms]
        assert min(values) == pytest.approx(1.0, abs=1e-3)
        assert max(values) == pytest.approx(box[axis] - 1.0, abs=1e-3)

    itp = result.itp_path.read_text()
    assert "[ moleculetype ]\nKLVFF 1" in itp
    assert "This file was generated using the following command:\n; martinize2 -f" in itp


@requires_martinize2
def test_terminus_options_change_terminal_beads(tmp_path):
    charged = read_itp_atoms(build_peptide("GG", "CHG", tmp_path).itp_path)
    assert (charged[0][0], charged[0][3]) == ("Q5", 1.0)
    assert (charged[-1][0], charged[-1][3]) == ("Q5", -1.0)

    neutral = build_peptide(
        "GG", "NEU", tmp_path, n_terminus="neutral", c_terminus="neutral"
    )
    atoms = read_itp_atoms(neutral.itp_path)
    assert (atoms[0][0], atoms[0][3]) == ("P6", 0.0)
    assert (atoms[-1][0], atoms[-1][3]) == ("P6", 0.0)
    assert neutral.net_charge == 0


@requires_martinize2
def test_amidated_sequence_neutralizes_c_terminus(tmp_path):
    result = build_peptide("KLVFF-NH2", "AMD", tmp_path)
    assert result.net_charge == pytest.approx(2.0)
    assert "C terminus: neutral (input ended in -NH2)" in result.itp_path.read_text()
    with pytest.raises(BuilderError, match="conflicts"):
        build_peptide("KLVFF-NH2", "BAD", tmp_path, c_terminus="charged")


@requires_martinize2
def test_helix_builds_compact_backbone(tmp_path):
    coil = backbone_xyz(read_gro(build_peptide("A" * 12, "COIL", tmp_path).gro_path)[0])
    helix_result = build_peptide("A" * 12, "HELIX", tmp_path, secondary_structure="H")
    helix = backbone_xyz(read_gro(helix_result.gro_path)[0])
    assert helix_result.secondary_structure == "H" * 12
    # i -> i+3 spacing: ~0.5 nm in an alpha helix, ~1 nm when extended.
    assert all(distance(helix[i], helix[i + 3]) < 0.7 for i in range(len(helix) - 3))
    assert all(distance(coil[i], coil[i + 3]) > 0.9 for i in range(len(coil) - 3))


@requires_martinize2
def test_per_residue_secondary_structure(tmp_path):
    result = build_peptide("KLVFFAE", "MIX", tmp_path, secondary_structure="CHHHHHC")
    assert result.secondary_structure == "CHHHHHC"
    assert "Secondary structure: CHHHHHC" in result.itp_path.read_text()


@requires_martinize2
def test_d_residue_warning(tmp_path):
    result = build_peptide("Tyr-D-Ala-Gly-Phe", "DALA", tmp_path)
    assert result.sequence == "YAGF"
    assert any("chirality" in warning for warning in result.warnings)
    assert "; WARNING: D-residues at position(s) 2" in result.itp_path.read_text()


@requires_martinize2
def test_refuses_to_overwrite_without_force(tmp_path):
    build_peptide("KLVFF", "PEP", tmp_path)
    with pytest.raises(BuilderError, match="--force"):
        build_peptide("GG", "PEP", tmp_path)
    result = build_peptide("GG", "PEP", tmp_path, force=True)
    assert result.bead_count == 2


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"name": "1bad"}, "Invalid molecule name"),
        ({"name": "has space"}, "Invalid molecule name"),
        ({"secondary_structure": "HHH"}, "3 letters but the peptide has 5"),
        ({"secondary_structure": "X"}, "Unsupported secondary-structure"),
        ({"position_restraints": "sidechain"}, "position_restraints"),
    ],
)
def test_rejects_bad_options_before_running(tmp_path, kwargs, message):
    options = {"name": "PEP", **kwargs}
    name = options.pop("name")
    with pytest.raises(BuilderError, match=message):
        build_peptide("KLVFF", name, tmp_path, **options)
    assert not any(tmp_path.iterdir())


@requires_martinize2
def test_cli_success_and_error(tmp_path, capsys):
    code = main(["--sequence", "KLVFF", "--name", "CLI", "--output-dir", str(tmp_path)])
    assert code == 0
    assert "KLVFF: 5 residues, 15 beads, net charge +1" in capsys.readouterr().out

    code = main(["--sequence", "KLVFF", "--name", "CLI", "--output-dir", str(tmp_path)])
    assert code == 2
    assert "peptide-builder: error: Refusing to replace" in capsys.readouterr().err
