"""fpocket takes the chain of every atom of an mmCIF file from
_atom_site.auth_asym_id. Without that column the molfile plugin wrote past the
end of its atom array, and fpocket wrote atoms with an empty chain. Such a
file is now refused before the plugin reads it."""
import os
import subprocess

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")

HEADER = 1 + 21  # "loop_" and the 21 "_atom_site." lines of 1UYD.cif

ANISOTROP = """loop_
_atom_site_anisotrop.id
_atom_site_anisotrop.type_symbol
_atom_site_anisotrop.U[1][1]
1 N 0.5
#
"""


def split_1uyd():
    """1UYD.cif in three parts: the lines before the atom table, the table
    (HEADER lines, then one line per atom) and the lines after it."""
    with open(os.path.join(SAMPLE, "1UYD.cif")) as f:
        lines = f.readlines()
    start = lines.index("_atom_site.group_PDB \n") - 1
    assert lines[start] == "loop_\n"
    end = max(i for i, line in enumerate(lines) if line.startswith(("ATOM", "HETATM"))) + 1
    return lines[:start], lines[start:end], lines[end:]


def without(table, *dropped):
    """The atom table without the given columns: neither their header line
    nor their value in the atom lines."""
    columns, out = [], []
    for line in table:
        if line.startswith("_atom_site."):
            columns.append(line.split(".")[1].strip())
            if columns[-1] in dropped:
                continue
        elif line.startswith(("ATOM", "HETATM")):
            values = line.split()
            assert len(values) == len(columns) == HEADER - 1
            line = " ".join(v for c, v in zip(columns, values) if c not in dropped) + "\n"
        out.append(line)
    assert set(dropped) <= set(columns)
    return out


def run(tmp_path, name, lines):
    with open(tmp_path / name, "w") as f:
        f.writelines(lines)
    result = subprocess.run([FPOCKET, "-f", name], cwd=str(tmp_path),
                            capture_output=True, timeout=600)
    return (result.returncode, result.stdout.decode(errors="replace"),
            result.stderr.decode(errors="replace"))


def assert_refused(tmp_path, lines):
    status, out, err = run(tmp_path, "cut.cif", lines)
    assert status == 1, "exit status %d\n%s%s" % (status, out[-1000:], err[-3000:])
    assert any("cut.cif" in line and "_atom_site.auth_asym_id" in line
               for line in err.splitlines()), err[-3000:]
    # refused before the molfile plugin read the file
    assert "pdbxplugin" not in out + err
    assert not os.path.exists(tmp_path / "cut_out")


def alpha_spheres(tmp_path, name, lines):
    """Run fpocket; number of alpha spheres of each pocket, from _info.txt."""
    status, out, err = run(tmp_path, name, lines)
    assert status == 0, "exit status %d\n%s%s" % (status, out[-1000:], err[-3000:])
    code = os.path.splitext(name)[0]
    with open(tmp_path / (code + "_out") / (code + "_info.txt")) as f:
        return [int(line.split(":")[1]) for line in f if "Number of Alpha Spheres" in line]


def assert_read_as_the_whole_file(tmp_path, lines):
    head, table, tail = split_1uyd()
    expected = alpha_spheres(tmp_path, "whole.cif", head + table + tail)
    assert len(expected) > 1
    assert alpha_spheres(tmp_path, "changed.cif", lines) == expected


def test_file_without_auth_asym_id_is_refused(tmp_path):
    head, table, tail = split_1uyd()
    assert_refused(tmp_path, head + without(table, "auth_asym_id") + tail)


def test_the_first_atom_table_is_the_one_checked(tmp_path):
    """The plugin reads the first atom table of a file: here 40 atoms without
    auth_asym_id, ahead of the whole table."""
    head, table, tail = split_1uyd()
    first = without(table[:HEADER + 40], "auth_asym_id")
    assert_refused(tmp_path, head + first + ["#\n"] + table + tail)


def test_a_later_atom_table_is_not_checked(tmp_path):
    head, table, tail = split_1uyd()
    second = without(table[:HEADER + 40], "auth_asym_id")
    assert_read_as_the_whole_file(tmp_path, head + table + ["#\n"] + second + tail)


def test_file_without_auth_seq_id_is_still_read(tmp_path):
    """As the files written by the molfile plugin (data/sample/1UYD_wrote.cif):
    every residue number is then 0, but pockets are found."""
    head, table, tail = split_1uyd()
    spheres = alpha_spheres(tmp_path, "cut.cif", head + without(table, "auth_seq_id") + tail)
    assert len(spheres) > 1


def test_optional_auth_columns_may_be_missing(tmp_path):
    """fpocket does not use auth_comp_id and auth_atom_id."""
    head, table, tail = split_1uyd()
    assert_read_as_the_whole_file(
        tmp_path, head + without(table, "auth_comp_id", "auth_atom_id") + tail)


def test_anisotrop_table_is_not_taken_for_the_atom_table(tmp_path):
    """_atom_site_anisotrop is another category: it has no auth_asym_id."""
    head, table, tail = split_1uyd()
    assert_read_as_the_whole_file(tmp_path, head + [ANISOTROP] + table + tail)


def test_file_without_atom_table_keeps_its_message(tmp_path):
    head, table, tail = split_1uyd()
    status, out, err = run(tmp_path, "none.cif", head + tail)
    assert status == 1, "exit status %d\n%s%s" % (status, out[-1000:], err[-3000:])
    assert "! Structure reading failed or file is empty!" in err
    assert "auth_" not in err
