"""mdpocket looked up the atoms of the selected pocket by PDB serial number
(the atoms of another chain were written when the numbers repeat) and shifted
the columns of the iso-contour files from point 100000 on."""
import math
import os
import shutil
import subprocess

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MDPOCKET = os.path.join(REPO, "bin", "mdpocket")
SNAPSHOT = os.path.join(REPO, "data", "sample", "mdpocket", "2yex.pdb")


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


def test_pocket_atoms_when_serial_numbers_repeat(tmp_path):
    """Two copies of the protein 100 A apart, chains A and B, each with the
    serial numbers of the sample file: a pocket selected on chain B has the
    atoms of chain B."""
    chain_a = atom_lines(SNAPSHOT)
    chain_b = [l[:21] + "B" + l[22:30] + "%8.3f" % (xyz(l)[0] + 100) + l[38:] for l in chain_a]
    (tmp_path / "two.pdb").write_text("\n".join(chain_a + ["TER"] + chain_b + ["END"]) + "\n")
    x = [xyz(l)[0] for l in chain_a + chain_b]
    middle = (min(x) + max(x)) / 2

    run_mdpocket(tmp_path, "two.pdb")
    selected = [l for l in atom_lines(tmp_path / "mdpout_dens_iso_8.pdb") if xyz(l)[0] > middle]
    assert len(selected) > 10
    (tmp_path / "pocket.pdb").write_text("\n".join(selected) + "\n")
    run_mdpocket(tmp_path, "two.pdb", "--selected_pocket", "pocket.pdb")

    written = atom_lines(tmp_path / "mdpout_mdpocket_atoms.pdb")
    assert len(written) > 10
    assert {l[21] for l in written} == {"B"}
    # the atoms of the pocket are those within 4 A of a selected grid point
    points = [xyz(l) for l in selected]
    for l in written:
        assert min(math.dist(xyz(l), p) for p in points) < 4.01, l


def test_iso_points_from_100000_keep_the_pdb_columns(tmp_path):
    """Alpha spheres of up to 20 A (-M), kept whatever the size of their
    pocket (-i 1), mark more than 100000 points of the frequency grid."""
    shutil.copy(SNAPSHOT, tmp_path)
    run_mdpocket(tmp_path, "2yex.pdb", "-M", "20", "-i", "1")
    points = atom_lines(tmp_path / "mdpout_freq_iso_0_5.pdb")
    assert len(points) > 150000
    for line in points:
        # a PDB reader takes the coordinates from columns 31-54
        written = tuple(float(v) for v in line.split()[5:8])
        assert len(line) == 66 and xyz(line) == written, line
