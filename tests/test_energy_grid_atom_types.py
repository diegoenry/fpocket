"""The table of force field atom types was read with one row too few. For the
energy grids (-x), a carbon type that has no row of its own (CA, ...) and
"C*" itself got the parameters of nitrogen, and a nitrogen type that has no
row of its own (NA, ...) got those of the lone pair: no van der Waals term."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


def write_prmtop(path, natoms, atom_type):
    """A minimal Amber topology (no bonds) that the molfile parm7 plugin reads:
    natoms atoms of one type, all with the same charge. No topology file
    exists in the repository."""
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
    lines += section("AMBER_ATOM_TYPE", "20a4", [atom_type] * natoms, 20, label)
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
            write_prmtop(str(work / "top.prmtop"), natoms, atom_type)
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
