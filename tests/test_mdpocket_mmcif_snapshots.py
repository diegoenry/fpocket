"""mdpocket read every snapshot of its list with the fixed-column PDB reader:
an mmCIF snapshot gave no pocket and atoms with meaningless coordinates,
with exit status 0."""
import os
import shutil
import subprocess

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MDPOCKET = os.path.join(REPO, "bin", "mdpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


def run_mdpocket(tmp_path, snapshot, *args):
    """Run mdpocket on a list of one snapshot."""
    (tmp_path / "list.txt").write_text(snapshot + "\n")
    result = subprocess.run([MDPOCKET, "--pdb_list", "list.txt", *args], cwd=str(tmp_path),
                            capture_output=True, timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    return result


def atom_lines(path):
    return [line.rstrip("\n") for line in open(path) if line.startswith("ATOM")]


def xyz(line):
    """The coordinates of a PDB line, read from their columns."""
    return float(line[30:38]), float(line[38:46]), float(line[46:54])


def run_both_formats(tmp_path, *args):
    """1UYD.pdb and 1UYD.cif hold the same structure: run mdpocket on each,
    with the output prefix pdb or cif."""
    for fmt in ("pdb", "cif"):
        shutil.copy(os.path.join(SAMPLE, "1UYD." + fmt), tmp_path)
        run_mdpocket(tmp_path, "1UYD." + fmt, "--output_prefix", fmt, *args)


def test_mmcif_snapshot_gives_the_grids_and_atoms_of_the_pdb_file(tmp_path):
    run_both_formats(tmp_path)
    for name in ("freq_iso_0_5.pdb", "dens_iso_8.pdb"):
        points = [xyz(l) for l in atom_lines(tmp_path / ("cif_" + name))]
        assert len(points) > 10
        assert points == [xyz(l) for l in atom_lines(tmp_path / ("pdb_" + name))]

    # the atoms of the first snapshot, with the pocket density as B-factor
    expected = atom_lines(tmp_path / "pdb_all_atom_pdensities.pdb")
    assert xyz(expected[0]) == (6.484, 28.442, 39.441)
    assert [l[30:66] for l in atom_lines(tmp_path / "cif_all_atom_pdensities.pdb")] == [l[30:66] for l in expected]

    # the same atoms for each snapshot with --output_all_snapshots
    run_mdpocket(tmp_path, "1UYD.cif", "--output_prefix", "cif", "--output_all_snapshots")
    assert [l[30:66] for l in atom_lines(tmp_path / "1UYD_out.pdb")] == [l[30:66] for l in expected]


def test_mmcif_snapshot_in_pocket_characterization(tmp_path):
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), tmp_path)
    run_mdpocket(tmp_path, "1UYD.pdb")
    run_both_formats(tmp_path, "--selected_pocket", "mdpout_dens_iso_8.pdb")
    for name in ("mdpocket.pdb", "mdpocket_atoms.pdb"):
        expected = [xyz(l) for l in atom_lines(tmp_path / ("pdb_" + name))]
        assert len(expected) > 10
        assert [xyz(l) for l in atom_lines(tmp_path / ("cif_" + name))] == expected
