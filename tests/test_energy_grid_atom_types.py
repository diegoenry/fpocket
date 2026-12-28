"""The table of force field atom types was read with one row too few. For the
energy grids (-x), a carbon type that has no row of its own (CA, ...) and
"C*" itself got the parameters of nitrogen, and a nitrogen type that has no
row of its own (NA, ...) got those of the lone pair: no van der Waals term.

The atoms around a grid point were collected from cells of the atom grid
that were visited up to 9 times or not at all: the energy of an atom 3 A
away was added up to 9 times, or left out."""
import math
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


def write_prmtop(path, atom_types):
    """A minimal Amber topology (no bonds) that the molfile parm7 plugin reads:
    one atom for each type of the list, all with the same charge. No topology
    file exists in the repository."""
    def section(name, fmt, values, per_line, conv):
        out = ["%%FLAG %-74s" % name, "%%FORMAT(%s)" % fmt]
        for i in range(0, len(values), per_line):
            out.append("".join(conv(v) for v in values[i:i + per_line]))
        return out

    def integer(v):
        return "%8d" % v

    def real(v):
        return "%16.8E" % v

    def label(v):
        return "%-4s" % v

    natoms = len(atom_types)
    pointers = [0] * 31
    pointers[0] = natoms   # NATOM
    pointers[1] = 1        # NTYPES
    pointers[11] = 1       # NRES
    pointers[18] = 1       # NATYP
    pointers[28] = natoms  # NMXRS
    lines = ["%VERSION  VERSION_STAMP = V0001.000  DATE = 01/01/00  00:00:00",
             "%%FLAG %-74s" % "TITLE", "%FORMAT(20a4)", "minimal topology"]
    lines += section("POINTERS", "10I8", pointers, 10, integer)
    lines += section("ATOM_NAME", "20a4", ["C%d" % (i % 100) for i in range(natoms)], 20, label)
    lines += section("CHARGE", "5E16.8", [-0.5 * 18.2223] * natoms, 5, real)
    lines += section("ATOMIC_NUMBER", "10I8", [6] * natoms, 10, integer)
    lines += section("MASS", "5E16.8", [12.01] * natoms, 5, real)
    lines += section("ATOM_TYPE_INDEX", "10I8", [1] * natoms, 10, integer)
    lines += section("NUMBER_EXCLUDED_ATOMS", "10I8", [1] * natoms, 10, integer)
    lines += section("NONBONDED_PARM_INDEX", "10I8", [1], 10, integer)
    lines += section("RESIDUE_LABEL", "20a4", ["MOL"], 20, label)
    lines += section("RESIDUE_POINTER", "10I8", [1], 10, integer)
    lines += section("AMBER_ATOM_TYPE", "20a4", atom_types, 20, label)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


@pytest.fixture(scope="module")
def vdw_grid(tmp_path_factory):
    """A function that gives the values of the van der Waals grid of the
    largest pocket of 1UYD, for a topology in which every atom has the given
    type. fpocket is run once for each type."""
    pdb = os.path.join(SAMPLE, "1UYD.pdb")
    natoms = sum(1 for line in open(pdb) if line.startswith(("ATOM", "HETATM")))
    grids = {}

    def grid(atom_type):
        if atom_type not in grids:
            work = tmp_path_factory.mktemp("grid")
            shutil.copy(pdb, str(work))
            write_prmtop(str(work / "top.prmtop"), [atom_type] * natoms)
            # -i 80: the largest pocket only, the grids are slow to compute
            result = subprocess.run([FPOCKET, "-f", "1UYD.pdb", "-x", "-y", "top.prmtop", "-i", "80"],
                                    cwd=str(work), capture_output=True, timeout=600)
            assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
            with open(str(work / "1UYD_out" / "pockets" / "pocket_1_vdw.dx")) as f:
                grids[atom_type] = f.read().split("data follows")[1].split()
        return grids[atom_type]

    return grid


def differences(grid, other):
    assert len(grid) == len(other) > 0
    return sum(1 for value, other_value in zip(grid, other) if value != other_value)


def assert_same_parameters(vdw_grid, atom_type, reference):
    """The grid of a topology of atom_type atoms is the grid of a topology of
    reference atoms: the table gives the rows "C" and "C*" one radius and
    well depth (1.908, 0.086), and the rows "N" and "N*" another (1.824, 0.17)."""
    assert differences(vdw_grid("C"), vdw_grid("N")) > 0, (
        "the atom type does not change the grid: nothing is compared")
    wrong = differences(vdw_grid(atom_type), vdw_grid(reference))
    assert wrong == 0, (
        "%d of the %d grid points differ between a topology of %s atoms and one of %s atoms"
        % (wrong, len(vdw_grid(reference)), atom_type, reference))


@pytest.mark.parametrize("atom_type", ["CA", "C*"])
def test_carbon_type_gets_the_carbon_parameters(vdw_grid, atom_type):
    assert_same_parameters(vdw_grid, atom_type, "C")


def test_nitrogen_type_without_a_row_gets_the_nitrogen_parameters(vdw_grid):
    assert_same_parameters(vdw_grid, "NA", "N")


def test_atom_near_a_grid_point_is_counted_once(tmp_path):
    """Only one atom of the topology has a van der Waals term: CB of PHE 138,
    which lines the largest pocket of 1UYD, has type C. Every other atom is a
    lone pair (LP, well depth 0), which adds nothing beyond its clash
    distance. Between 3 and 4 A of that atom the grid then holds the energy
    of the probe with that atom alone, computed here from the distance with
    the formula of set_energies_to_grid_point."""
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), str(tmp_path))
    atoms = [line for line in open(os.path.join(SAMPLE, "1UYD.pdb"))
             if line.startswith(("ATOM", "HETATM"))]
    (carbon,) = [i for i, line in enumerate(atoms) if line[12:26] == " CB  PHE A 138"]
    position = [float(atoms[carbon][column:column + 8]) for column in (30, 38, 46)]
    write_prmtop(str(tmp_path / "top.prmtop"),
                 ["C" if i == carbon else "LP" for i in range(len(atoms))])
    result = subprocess.run([FPOCKET, "-f", "1UYD.pdb", "-x", "-y", "top.prmtop", "-i", "80"],
                            cwd=str(tmp_path), capture_output=True, timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]

    with open(str(tmp_path / "1UYD_out" / "pockets" / "pocket_1_vdw.dx")) as f:
        header, data = f.read().split("data follows")
    header = header.split("\n")
    nx, ny, nz = [int(v) for v in header[1].split()[-3:]]
    origin = [float(v) for v in header[2].split()[1:]]
    step = float(header[3].split()[1])
    values = [float(v) for v in data.split()]
    assert len(values) == nx * ny * nz

    # Lennard-Jones energy of the probe (a carbon: radius 1.908, well depth
    # 0.086) with an atom of type C (the same), Boltzmann weighted at 310 K
    sigma = math.sqrt((1.908 + 1.4) * 1.908)
    epsilon = math.sqrt(0.086 * 0.086)
    kt = 0.0019872041 * 310

    def energy(d):
        lj = 4.0 * epsilon * ((sigma / d) ** 12 - (sigma / d) ** 6)
        return lj * math.exp(-lj / kt)

    checked, missed, repeated, worst = 0, 0, 0, None
    for n, value in enumerate(values):  # x is the outer loop of the file, z the inner one
        point = [origin[0] + step * (n // (ny * nz)),
                 origin[1] + step * (n // nz % ny),
                 origin[2] + step * (n % nz)]
        d = math.dist(point, position)
        # Between 3 and 4 A the energy goes from -0.088 to -0.020: far above
        # the rounding of the file (3 decimals for the values, 2 for the
        # origin). A value above 50 is a clash: another atom is within 1.4 A.
        if 3.0 <= d <= 4.0 and value < 50.0:
            checked += 1
            expected = -0.001 + energy(d)  # the grid starts at -0.001
            if abs(value - expected) > 0.005:
                if abs(value + 0.001) <= 0.005:
                    missed += 1
                else:
                    repeated += 1
                if worst is None or abs(value - expected) > abs(worst[1] - worst[2]):
                    worst = (d, value, expected)
    assert checked > 0, "no grid point between 3 and 4 A of the atom"
    assert missed + repeated == 0, (
        "of the %d grid points between 3 and 4 A of the atom, %d do not hold its energy at all "
        "and %d hold another value, for example %.3f instead of %.3f at %.2f A"
        % (checked, missed, repeated, worst[1], worst[2], worst[0]))
