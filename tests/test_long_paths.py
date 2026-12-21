"""fpocket built the names of its output files in buffers of 250 and 350
characters: it stopped before its results were complete when the path of the
input file had about 240 characters in the mmCIF write mode, or about 340 in
the PDB one (also for the energy grids of -x). It kept the path itself in 500
characters, although it accepts 1999. And it copied the values of -f and -y
before any check of their length.

dpocket, tpocket and mdpocket read their list files 209 characters at a
time: a longer row was taken for two rows, and its end for another file."""
import os
import shutil
import subprocess

import pytest

from test_issue_229 import write_prmtop

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
DPOCKET = os.path.join(REPO, "bin", "dpocket")
TPOCKET = os.path.join(REPO, "bin", "tpocket")
MDPOCKET = os.path.join(REPO, "bin", "mdpocket")
SAMPLE = os.path.join(REPO, "data", "sample")
SNAPSHOT = os.path.join(SAMPLE, "mdpocket", "2yex.pdb")


def long_directory(tmp_path, name, path_length):
    """A new directory below tmp_path such that <directory>/<name> is a path of
    path_length characters, made of components of 200 characters at most."""
    padding = path_length - len(str(tmp_path)) - len("/" + name)
    if padding < 2:
        pytest.skip("the temporary directory has a path of %d characters already"
                    % len(str(tmp_path)))
    directory = str(tmp_path)
    while padding > 202:
        directory = os.path.join(directory, "d" * 200)
        padding -= 201
    directory = os.path.join(directory, "d" * (padding - 1))
    os.makedirs(directory)
    assert len(os.path.join(directory, name)) == path_length
    return directory


def short_directory(tmp_path):
    os.mkdir(os.path.join(str(tmp_path), "short"))
    return os.path.join(str(tmp_path), "short")


def fpocket(directory, sample, *args, name=None):
    """Run fpocket on a copy of data/sample/<sample> in directory, given with
    its whole path. Returns what it printed and the files of the output
    directory it wrote next to the copy, as {relative name: content}."""
    structure = os.path.join(directory, name or sample)
    shutil.copy(os.path.join(SAMPLE, sample), structure)
    result = subprocess.run([FPOCKET, "-f", structure, *args], capture_output=True, timeout=600)
    assert result.returncode == 0, "exit status %d for a path of %d characters\n%s" % (
        result.returncode, len(structure), result.stderr.decode(errors="replace")[-2000:])
    out_dir = os.path.splitext(structure)[0] + "_out"
    assert os.path.isdir(out_dir), "no output directory next to the input file"
    files = {}
    for dirpath, _, filenames in os.walk(out_dir):
        for filename in filenames:
            with open(os.path.join(dirpath, filename), "rb") as f:
                files[os.path.relpath(os.path.join(dirpath, filename), out_dir)] = f.read()
    return result.stdout, files


def assert_same_results(run, expected):
    """Same output and same files as the run on a short path. Only _info.json
    may differ: it holds the path of the input file."""
    (stdout, files), (expected_stdout, expected_files) = run, expected
    assert sorted(files) == sorted(expected_files)
    assert [f for f in sorted(files)
            if files[f] != expected_files[f] and not f.endswith("_info.json")] == []
    assert stdout == expected_stdout


# The write mode and the kind of run, with one of the files that only it
# writes. 450 characters: more than the buffers of the output names (250 in
# writepocket.c, 350 in fpout.c).
@pytest.mark.parametrize("sample, args, written", [
    ("1UYD.pdb", [], "1UYD_info.txt"),
    ("1UYD.pdb", ["-w", "b"], os.path.join("pockets", "pocket1_atm.cif")),
    ("1UYD.cif", [], "1UYD_out.cif"),
    ("1UYD.pdb", ["-d"], "pocket1_env_atm.pdb"),
    ("1UYD.pdb", ["-d", "-w", "b"], "pocket1_env_atm.cif"),
])
def test_path_of_450_characters_gives_the_results_of_a_short_path(tmp_path, sample, args, written):
    expected = fpocket(short_directory(tmp_path), sample, *args)
    assert written in expected[1]
    run = fpocket(long_directory(tmp_path, sample, 450), sample, *args)
    assert_same_results(run, expected)


def test_energy_grids_of_a_path_of_450_characters_are_those_of_a_short_path(tmp_path):
    """-x built the names of the grid files in buffers of 350 characters."""
    with open(os.path.join(SAMPLE, "1UYD.pdb")) as f:
        natoms = sum(1 for line in f if line.startswith(("ATOM", "HETATM")))
    grids = []
    for directory in (short_directory(tmp_path), long_directory(tmp_path, "1UYD.pdb", 450)):
        topology = os.path.join(directory, "top.prmtop")
        write_prmtop(topology, natoms)
        # -i 80: the two largest pockets only, the grids are slow to compute
        _, files = fpocket(directory, "1UYD.pdb", "-x", "-y", topology, "-i", "80")
        grids.append({f: files[f] for f in files if f.endswith(".dx")})
    assert os.path.join("pockets", "pocket_1_elec.dx") in grids[0]
    assert os.path.join("pockets", "pocket_1_vdw.dx") in grids[0]
    assert grids[1] == grids[0]


# The structure being read kept the path of its file in 500 characters
# (s_pdb in rpdb.h), in the PDB reader and in the mmCIF one.
@pytest.mark.parametrize("sample", ["1UYD.pdb", "1UYD.cif"])
def test_path_of_700_characters_gives_the_results_of_a_short_path(tmp_path, sample):
    expected = fpocket(short_directory(tmp_path), sample)
    run = fpocket(long_directory(tmp_path, sample, 700), sample)
    assert_same_results(run, expected)


def test_file_name_of_150_characters_gives_the_results_of_a_short_name(tmp_path):
    """The name is there twice in <name>_out/<name>_pockets.pqr."""
    name = "n" * 150
    _, expected = fpocket(short_directory(tmp_path), "1UYD.pdb", "-w", "b")
    _, files = fpocket(str(tmp_path), "1UYD.pdb", "-w", "b", name=name + ".pdb")
    assert sorted(f.replace(name, "1UYD") for f in files) == sorted(expected)
    assert files[name + "_info.txt"] == expected["1UYD_info.txt"]


# The longest name accepted has 1999 characters (M_MAX_PDB_NAME_LEN - 1).
@pytest.mark.parametrize("option, message", [
    ("-f", "! Invalid length for the pdb file name"),
    ("-y", "! Invalid length for the topology file name"),
])
def test_file_name_too_long_for_fpocket_is_refused(tmp_path, option, message):
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), str(tmp_path))
    for length, refused in [(2000, True), (20000, True), (1999, False)]:
        value = "a" * length
        args = ["-f", value] if option == "-f" else ["-f", "1UYD.pdb", "-y", value]
        result = subprocess.run([FPOCKET, *args], cwd=str(tmp_path), capture_output=True, timeout=600)
        stderr = result.stderr.decode(errors="replace")
        # 1999 characters: no such file, which is another error
        assert result.returncode == 1, (length, result.returncode, stderr[-2000:])
        assert stderr.count(message) == refused, (length, stderr[-2000:])
        assert not (refused and (tmp_path / "1UYD_out").exists())


def run_on_list(directory, program, option, rows, *args):
    """Run dpocket, tpocket or mdpocket in directory, on a list file of the
    given rows."""
    with open(os.path.join(str(directory), "list.txt"), "w") as f:
        f.write("".join("\t".join(row) + "\n" for row in rows))
    result = subprocess.run([program, option, "list.txt", *args], cwd=str(directory),
                            capture_output=True, timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-2000:]
    return result


def table(path):
    """The rows of an output table of dpocket or tpocket, without its header."""
    assert path.exists(), "%s was not written" % path.name
    return [line.split() for line in path.read_text().splitlines()[1:]]


def copy_in(directory, sample=os.path.join(SAMPLE, "1UYD.pdb"), name=None):
    """The path of a copy of a sample structure in directory."""
    return shutil.copy(sample, os.path.join(str(directory), name or os.path.basename(sample)))


def short_and_long(tmp_path, sample):
    """Twice (path of a copy of the sample, new directory to run in): for a
    short path, then for one of 600 characters. That is also more than what
    fpocket itself accepted, which dpocket needs to write the fpocket results
    next to the structure."""
    name = os.path.basename(sample)
    for run, directory in [("run_short", short_directory(tmp_path)),
                           ("run_long", long_directory(tmp_path, name, 600))]:
        (tmp_path / run).mkdir()
        yield copy_in(directory, sample), tmp_path / run


def test_dpocket_reads_a_row_of_600_characters(tmp_path):
    tables = []
    for structure, run in short_and_long(tmp_path, os.path.join(SAMPLE, "1UYD.pdb")):
        run_on_list(run, DPOCKET, "-f", [(structure, "PU8")])
        assert [row[:2] for row in table(run / "dpout_explicitp.txt")] == [[structure, "PU8"]]
        assert os.path.isfile(os.path.join(os.path.dirname(structure), "1UYD_out", "1UYD_info.txt"))
        # the descriptors of the pockets, without the name of the file
        tables.append([[row[1:] for row in table(run / f)] for f in
                       ("dpout_explicitp.txt", "dpout_fpocketp.txt", "dpout_fpocketnp.txt")])
    assert tables[1] == tables[0]


def test_tpocket_reads_a_row_of_two_paths_of_600_characters(tmp_path):
    tables = []
    for structure, run in short_and_long(tmp_path, os.path.join(SAMPLE, "1UYD.pdb")):
        result = run_on_list(run, TPOCKET, "-L", [(structure, structure, "PU8")])
        assert b"bad format" not in result.stderr
        tables.append(table(run / "stats_p.txt"))
        # one set, in which fpocket found pockets
        assert len(tables[-1]) == 1 and int(tables[-1][0][3]) > 0
    assert tables[1] == tables[0]


def test_mdpocket_reads_a_row_of_600_characters(tmp_path):
    outputs = []
    for snapshot, run in short_and_long(tmp_path, SNAPSHOT):
        # --output_all_snapshots: one more file, named after the snapshot
        result = run_on_list(run, MDPOCKET, "--pdb_list", [(snapshot,)], "--output_all_snapshots")
        assert b"Identified 1 snapshots to analyze" in result.stdout
        assert b"doesn't exists" not in result.stdout
        outputs.append({f: (run / f).read_bytes() for f in os.listdir(run)
                        if f.startswith("mdpout_") or f == "2yex_out.pdb"})
        assert "2yex_out.pdb" in outputs[-1] and "mdpout_freq_grid.dx" in outputs[-1]
    assert outputs[1] == outputs[0]


# A row that cannot be taken: a file name of 2000 characters or more (rows of
# 2520 and 2529 characters), or a row that does not fit in the buffer of the
# reader (the others; the buffer of mdpocket has 2000 characters). It ends,
# after a multiple of 209 characters, with what a valid row is made of: read
# 209 characters at a time, its end was taken for a row and 1UYD.pdb was
# analysed.
@pytest.mark.parametrize("program, option, end_of_row, valid_row, row_length", [
    (DPOCKET, "-f", ("1UYD.pdb", "PU8"), ("other.pdb", "PU8"), 2520),
    (DPOCKET, "-f", ("1UYD.pdb", "PU8"), ("other.pdb", "PU8"), 5028),
    (TPOCKET, "-L", ("1UYD.pdb", "1UYD.pdb", "PU8"), ("other.pdb", "other.pdb", "PU8"), 2529),
    (TPOCKET, "-L", ("1UYD.pdb", "1UYD.pdb", "PU8"), ("other.pdb", "other.pdb", "PU8"), 5037),
    (MDPOCKET, "--pdb_list", ("1UYD.pdb",), ("other.pdb",), 2098),
], ids=["dpocket-2520", "dpocket-5028", "tpocket-2529", "tpocket-5037", "mdpocket-2098"])
def test_row_too_long_is_skipped_whole(tmp_path, program, option, end_of_row, valid_row, row_length):
    end = "\t".join(end_of_row)
    assert (row_length - len(end)) % 209 == 0
    copy_in(tmp_path)
    copy_in(tmp_path, name="other.pdb")
    result = run_on_list(tmp_path, program, option,
                         [("x" * (row_length - len(end)) + end,), valid_row])
    if program == DPOCKET:
        assert [row[0] for row in table(tmp_path / "dpout_explicitp.txt")] == ["other.pdb"]
    elif program == TPOCKET:
        assert [row[1] for row in table(tmp_path / "stats_p.txt")] == ["other.pdb"]
    else:
        assert b"Identified 1 snapshots to analyze" in result.stdout
        assert b"1UYD.pdb" not in result.stdout and b" - other.pdb:" in result.stdout
    # reported once
    assert result.stderr.count(b"! Skipping") == 1 and b"longer than" in result.stderr
