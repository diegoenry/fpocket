"""fpocket built a grid of 5 A cells over the box of all the atoms of every
structure, although only the energy grids (-x with a topology) read it. One
atom 500 A away from the others made a run need 126 MB instead of 11, and a
list of structures (-F) kept the grid of every structure in memory. A
coordinate "nan" or "inf" in an mmCIF file was used as an index of that grid:
fpocket ended on a qhull error with exit status 0, or crashed. For the energy
grids, the grid had no size limit (1 GB for an atom 1150 A away, a crash for a
coordinate "1e30") and was not freed."""
import os
import shutil
import subprocess

import pytest

from test_issue_229 import write_prmtop

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")

REFUSAL_TIMEOUT = 20

memory_is_measured = pytest.mark.skipif(
    "ASAN_OPTIONS" in os.environ,
    reason="AddressSanitizer has its own memory (shadow, quarantine of freed blocks): "
           "the peak memory of the process does not show what fpocket allocates")


def run(tmp_path, *args, timeout=REFUSAL_TIMEOUT):
    """Run fpocket in tmp_path. A structure is refused at once: a run that
    does not finish (in the grid, without the check) fails the test."""
    try:
        return subprocess.run([FPOCKET] + list(args), cwd=str(tmp_path),
                              capture_output=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        pytest.fail("fpocket %s was still running after %d s" % (" ".join(args), timeout))


def run_energy_grids(tmp_path, name, timeout=REFUSAL_TIMEOUT):
    """Run fpocket -x on tmp_path/name, with a topology written for its atoms.
    -i 80 keeps the largest pockets only: the energy grids are slow."""
    with open(tmp_path / name) as f:
        natoms = sum(1 for line in f if line.startswith(("ATOM", "HETATM")))
    write_prmtop(str(tmp_path / "top.prmtop"), natoms)
    return run(tmp_path, "-f", name, "-x", "-y", "top.prmtop", "-i", "80", timeout=timeout)


def assert_refused(result, message):
    stderr = result.stderr.decode(errors="replace")
    assert result.returncode == 1, stderr[-3000:]
    assert message in stderr, stderr[-3000:]
    assert "Sanitizer" not in stderr and "runtime error" not in stderr, stderr[-3000:]
    assert "qhull" not in stderr.lower(), stderr[-3000:]


def write_pdb_with_atom_at(tmp_path, name, x, y, z):
    """Copy 1UYD.pdb to tmp_path/name with one more atom, at (x, y, z)."""
    with open(os.path.join(SAMPLE, "1UYD.pdb")) as f:
        lines = f.readlines()
    last = max(i for i, line in enumerate(lines) if line.startswith("ATOM"))
    lines.insert(last + 1, "ATOM   9999  CA  GLY A 999    %8.3f%8.3f%8.3f  1.00 20.00           C  \n"
                 % (x, y, z))
    (tmp_path / name).write_text("".join(lines))


def write_cif_with_cartn_x(tmp_path, name, value):
    """Copy 1UYD.cif to tmp_path/name with value as the x coordinate of its
    first atom."""
    columns, replaced = [], False
    with open(os.path.join(SAMPLE, "1UYD.cif")) as src, open(tmp_path / name, "w") as dst:
        for line in src:
            if line.startswith("_atom_site."):
                columns.append(line.strip().split(".")[1])
            elif line.startswith("ATOM") and not replaced:
                fields = line.split()
                fields[columns.index("Cartn_x")] = value
                line = " ".join(fields) + "\n"
                replaced = True
            dst.write(line)
    assert replaced


def n_pockets(out_dir):
    return sum(1 for name in os.listdir(out_dir / "pockets") if name.endswith("_atm.pdb"))


def peak_memory(tmp_path, *args):
    """Run fpocket in tmp_path: it must succeed. Returns the maximum resident
    set size of that process (kilobytes on Linux, bytes on macOS)."""
    process = subprocess.Popen([FPOCKET] + list(args), cwd=str(tmp_path),
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    _, status, usage = os.wait4(process.pid, 0)
    process.returncode = os.waitstatus_to_exitcode(status)
    assert process.returncode == 0
    return usage.ru_maxrss


@memory_is_measured
def test_atom_far_away_does_not_cost_memory(tmp_path):
    # With the grid, the box of this structure (135 cells on each side) took
    # 11 times the memory of 1UYD alone. Without it: the same memory.
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), str(tmp_path))
    write_pdb_with_atom_at(tmp_path, "far.pdb", 500.0, 500.0, 500.0)
    alone = peak_memory(tmp_path, "-f", "1UYD.pdb")
    far = peak_memory(tmp_path, "-f", "far.pdb")
    assert n_pockets(tmp_path / "far_out") > 1
    assert far < 2 * alone, (
        "one atom 500 A away made fpocket need %.1f times the memory" % (far / alone))


@memory_is_measured
def test_memory_does_not_grow_with_each_structure_of_a_list(tmp_path):
    # With one grid kept per structure, a list of 12 structures took 4 times
    # the memory of a list of one. Without: 1.4 times (freed memory stays in
    # the process).
    peak = {}
    for n in (1, 12):
        names = ["copy%02d_of_%d.pdb" % (i, n) for i in range(n)]
        for name in names:
            shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), str(tmp_path / name))
        (tmp_path / ("list%d.txt" % n)).write_text("\n".join(names) + "\n")
        peak[n] = peak_memory(tmp_path, "-F", "list%d.txt" % n)
        assert n_pockets(tmp_path / (names[-1][:-4] + "_out")) > 1
    assert peak[12] < 2.5 * peak[1], (
        "a list of 12 structures needed %.1f times the memory of a list of one" % (peak[12] / peak[1]))


@pytest.mark.parametrize("value", ["nan", "inf", "-inf"])
def test_coordinate_that_is_not_a_finite_number_is_refused(tmp_path, value):
    write_cif_with_cartn_x(tmp_path, "bad.cif", value)
    result = run(tmp_path, "-f", "bad.cif")
    assert_refused(result, "not a finite number")
    assert not (tmp_path / "bad_out").exists()


def test_rest_of_a_list_is_processed_after_a_refused_structure(tmp_path):
    write_cif_with_cartn_x(tmp_path, "bad.cif", "nan")
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), str(tmp_path))
    (tmp_path / "list.txt").write_text("bad.cif\n1UYD.pdb\n")
    result = run(tmp_path, "-F", "list.txt")
    assert_refused(result, "not a finite number")
    assert not (tmp_path / "bad_out").exists()
    assert n_pockets(tmp_path / "1UYD_out") > 1


def test_energy_grids_refuse_a_box_too_large_for_the_atom_grid(tmp_path):
    # a box of about 1160 A on each side: 18 million cells, the limit is 16.8
    write_pdb_with_atom_at(tmp_path, "far.pdb", 1150.0, 1150.0, 1150.0)
    result = run_energy_grids(tmp_path, "far.pdb")
    assert_refused(result, "too large for the atom grid")
    assert not (tmp_path / "far_out").exists()


def test_energy_grids_refuse_a_huge_coordinate_in_mmcif(tmp_path):
    write_cif_with_cartn_x(tmp_path, "huge.cif", "1e30")
    result = run_energy_grids(tmp_path, "huge.cif")
    assert_refused(result, "too large for the atom grid")
    assert not (tmp_path / "huge_out").exists()


def test_energy_grids_are_written_with_an_atom_far_away_on_one_axis(tmp_path):
    # a long and thin box, 2 million cells: it is not refused
    write_pdb_with_atom_at(tmp_path, "far.pdb", 5000.0, 15.0, 20.0)
    result = run_energy_grids(tmp_path, "far.pdb", timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    # the van der Waals grid of pocket 1 is made from the atoms that the grid
    # of atoms gives around each of its points
    values = []
    with open(tmp_path / "far_out" / "pockets" / "pocket_1_vdw.dx") as f:
        for line in f:
            try:
                values += [float(v) for v in line.split()]
            except ValueError:
                pass  # header and footer lines
    assert any(v != 0.0 for v in values)
    assert (tmp_path / "far_out" / "pockets" / "pocket_1_elec.dx").stat().st_size > 0
