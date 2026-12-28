"""mdpocket did not check that its input files could be read and its output
files opened: it crashed, or went on and exited with status 0."""
import os
import shutil
import struct
import subprocess
import threading

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MDPOCKET = os.path.join(REPO, "bin", "mdpocket")
SNAPSHOT = os.path.join(REPO, "data", "sample", "mdpocket", "2yex.pdb")
N_FRAMES = 2
TRAJECTORY = ["--trajectory_file", "traj.dcd", "--trajectory_format", "dcd", "-f", "top.pdb"]
SELECTED = ["--selected_pocket", "pocket.pdb"]


def write_inputs(tmp_path):
    """2yex.pdb: a snapshot. empty.pdb: a snapshot without any atom.
    pocket.pdb: a selected zone, the positions of the atoms of the ligand YEX.
    top.pdb and traj.dcd (CHARMM format, no unit cell): the protein atoms of
    2yex and N_FRAMES frames of them."""
    shutil.copy(SNAPSHOT, tmp_path)
    (tmp_path / "empty.pdb").write_text("REMARK   a snapshot without atoms\nEND\n")
    lines = open(SNAPSHOT).readlines()
    ligand = [l for l in lines if l.startswith("HETATM") and l[17:20] == "YEX"]
    assert len(ligand) == 20
    (tmp_path / "pocket.pdb").write_text("".join(
        "ATOM  %5d  C   PTH     1    %s  0.00  0.00\n" % (i + 1, l[30:54]) for i, l in enumerate(ligand)))
    atoms = [l for l in lines if l.startswith("ATOM") and l[16] == " "]
    (tmp_path / "top.pdb").write_text("".join(atoms) + "END\n")
    xyz = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in atoms]
    n = len(xyz)
    icntrl = [0] * 20
    icntrl[0], icntrl[1], icntrl[2], icntrl[3], icntrl[19] = N_FRAMES, 1, 1, N_FRAMES, 24
    header = (b"CORD" + struct.pack("<9i", *icntrl[:9]) + struct.pack("<f", 1.0)
              + struct.pack("<10i", *icntrl[10:]))
    with open(tmp_path / "traj.dcd", "wb") as f:
        f.write(struct.pack("<i", 84) + header + struct.pack("<i", 84))
        f.write(struct.pack("<ii", 84, 1) + b"crafted".ljust(80) + struct.pack("<i", 84))
        f.write(struct.pack("<iii", 4, n, 4))
        for frame in range(N_FRAMES):
            for axis in range(3):
                values = [atom[axis] for atom in xyz]
                f.write(struct.pack("<i", 4 * n) + struct.pack("<%df" % n, *values)
                        + struct.pack("<i", 4 * n))
    return xyz


def run_mdpocket(tmp_path, *args):
    result = subprocess.run([MDPOCKET, *args], cwd=str(tmp_path), capture_output=True, timeout=600)
    return result, result.stderr.decode(errors="replace")


def assert_clean_failure(result, stderr, message):
    """Exit status 1 with an error message: no signal, no sanitizer report."""
    assert message in stderr, "exit status %d, stderr: %s" % (result.returncode, stderr[-2000:])
    assert "runtime error" not in stderr and "Sanitizer" not in stderr, stderr[-2000:]
    assert result.returncode == 1


def grid_values(path):
    values = []
    with open(path) as f:
        for line in f:
            if line[0].isdigit():
                values += [float(v) for v in line.split()]
    return values


def models(path):
    """The MODEL and ENDMDL records of a PDB file."""
    return [line.split() for line in open(path) if line.startswith(("MODEL", "ENDMDL"))]


# A structure file that cannot be read

@pytest.mark.parametrize("characterize", [False, True])
def test_missing_topology_pdb_is_an_error(tmp_path, characterize):
    write_inputs(tmp_path)
    args = TRAJECTORY[:-1] + ["nonexistent.pdb"] + (SELECTED if characterize else [])
    result, stderr = run_mdpocket(tmp_path, *args)
    assert_clean_failure(result, stderr, "! File nonexistent.pdb does not exist")


@pytest.mark.parametrize("characterize", [False, True])
def test_unreadable_first_snapshot_is_an_error(tmp_path, characterize):
    """The first snapshot gives the atoms of the density output, and the
    atoms of the selected pocket."""
    write_inputs(tmp_path)
    (tmp_path / "list.txt").write_text("empty.pdb\n2yex.pdb\n")
    result, stderr = run_mdpocket(tmp_path, "--pdb_list", "list.txt", *(SELECTED if characterize else []))
    assert "! File 'empty.pdb' contains no atoms" in stderr
    assert_clean_failure(result, stderr, "! mdpocket cannot go on without the first snapshot")


def test_unreadable_later_snapshot_is_skipped_and_not_counted(tmp_path):
    write_inputs(tmp_path)
    (tmp_path / "list.txt").write_text("2yex.pdb\nempty.pdb\n2yex.pdb\n")
    result, stderr = run_mdpocket(tmp_path, "--pdb_list", "list.txt")
    assert "! PDB reading failed on snapshot 2" in stderr
    assert "runtime error" not in stderr and "Sanitizer" not in stderr, stderr[-2000:]
    # The two snapshots that were read are the same structure: a grid point
    # is in a pocket in both or in none. Counting the empty one gave 2/3.
    assert set(grid_values(tmp_path / "mdpout_freq_grid.dx")) == {0.0, 1.0}
    assert result.returncode == 1


def test_unreadable_later_snapshot_is_skipped_by_output_all_snapshots(tmp_path):
    write_inputs(tmp_path)
    (tmp_path / "list.txt").write_text("2yex.pdb\nempty.pdb\n")
    result, stderr = run_mdpocket(tmp_path, "--pdb_list", "list.txt", "--output_all_snapshots")
    assert_clean_failure(result, stderr, "! PDB reading failed on snapshot 2")
    assert (tmp_path / "2yex_out.pdb").read_text().count("\nATOM") > 1000
    assert not (tmp_path / "empty_out.pdb").exists()


def test_unreadable_later_snapshot_is_skipped_by_the_characterization(tmp_path):
    write_inputs(tmp_path)
    (tmp_path / "list.txt").write_text("2yex.pdb\nempty.pdb\n2yex.pdb\n")
    result, stderr = run_mdpocket(tmp_path, "--pdb_list", "list.txt", *SELECTED)
    assert_clean_failure(result, stderr, "! PDB reading failed on snapshot 2")
    # Snapshots 1 and 3 (models 0 and 2) are there, snapshot 2 is in no file.
    table = [line.split() for line in (tmp_path / "mdpout_descriptors.txt").read_text().splitlines()]
    assert [row[0] for row in table] == ["snapshot", "1", "3"]
    assert all(int(row[table[0].index("nb_AS")]) > 0 for row in table[1:])
    assert models(tmp_path / "mdpout_mdpocket.pdb") == [["MODEL", "0"], ["ENDMDL"], ["MODEL", "2"], ["ENDMDL"]]
    assert models(tmp_path / "mdpout_mdpocket_atoms.pdb") == [["MODEL", "0"], ["ENDMDL"], ["MODEL", "2"], ["ENDMDL"]]


# A trajectory that cannot be read

@pytest.mark.parametrize("args", [[], SELECTED, SELECTED + ["-x"]])
def test_trajectory_without_a_readable_frame_is_an_error(tmp_path, args):
    """An Amber crd file has no atom count: here it holds the coordinates of
    half of the atoms only, which is not even one frame."""
    xyz = write_inputs(tmp_path)
    values = [c for atom in xyz[:len(xyz) // 2] for c in atom]
    with open(tmp_path / "short.crd", "w") as f:
        f.write("crafted\n")
        for i in range(0, len(values), 10):
            f.write("".join("%8.3f" % v for v in values[i:i + 10]) + "\n")
    result, stderr = run_mdpocket(tmp_path, "--trajectory_file", "short.crd", "--trajectory_format", "crd",
                                  "-f", "top.pdb", *args)
    assert_clean_failure(result, stderr, "! No frame could be read from the trajectory file 'short.crd'")


@pytest.mark.parametrize("characterize", [False, True])
def test_trajectory_that_cannot_be_opened_is_an_error(tmp_path, characterize):
    write_inputs(tmp_path)
    result, stderr = run_mdpocket(tmp_path, "--trajectory_file", "nonexistent.dcd", "--trajectory_format", "dcd",
                                  "-f", "top.pdb", *(SELECTED if characterize else []))
    assert_clean_failure(result, stderr, "could not open file 'nonexistent.dcd'")


# An output file that cannot be opened

@pytest.mark.parametrize("args, name", [
    (["--output_prefix", "nodir/x"], "nodir/x_freq.dx"),
    (["--output_prefix", "nodir/x", *SELECTED], "nodir/x_descriptors.txt"),
    ([], "time.txt"),
    (["--output_all_snapshots"], "2yex_out.pdb"),
])
def test_output_file_that_cannot_be_opened_is_an_error(tmp_path, args, name):
    """The directory nodir does not exist, and there is a directory in the
    place of the two files that mdpocket writes in the working directory
    whatever the prefix is."""
    write_inputs(tmp_path)
    (tmp_path / "list.txt").write_text("2yex.pdb\n")
    if "/" not in name:
        (tmp_path / name).mkdir()
    result, stderr = run_mdpocket(tmp_path, "--pdb_list", "list.txt", *args)
    assert_clean_failure(result, stderr, "! Output file '%s' could not be opened" % name)
    assert stderr.count("could not be opened") == 1


# Energy grids (-x) without a topology

STDERR_LIMIT = 1 << 20


def test_energy_grids_are_not_calculated_without_a_topology(tmp_path):
    """The energies need the atom parameters of --topology_file. Without it
    mdpocket wrote "no well depth parameter found" for each atom at each grid
    point, gigabytes of it. At most STDERR_LIMIT bytes are read here."""
    write_inputs(tmp_path)
    process = subprocess.Popen([MDPOCKET, *TRAJECTORY, *SELECTED, "-x"], cwd=str(tmp_path),
                               stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    timer = threading.Timer(300, process.kill)
    timer.start()
    try:
        stderr = process.stderr.read(STDERR_LIMIT)
        if len(stderr) == STDERR_LIMIT:
            process.kill()
        returncode = process.wait()
    finally:
        timer.cancel()
        process.stderr.close()
    stderr = stderr.decode(errors="replace")
    flooded = "no well depth parameter found" in stderr
    assert not flooded, "%d bytes read on stderr, starting with: %s" % (len(stderr), stderr[:200])
    assert "the energy grids (-x) are not calculated" in stderr
    assert returncode == 0, stderr[-2000:]
    # As in fpocket, the rest of the run is not affected.
    assert len((tmp_path / "mdpout_descriptors.txt").read_text().splitlines()) == 1 + N_FRAMES
    assert not (tmp_path / "mdpout_vdw_grid.dx").exists()
