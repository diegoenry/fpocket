"""fpocket built the names of its output files in buffers of 250 and 350
characters: it stopped before its results were complete when the path of the
input file had about 240 characters in the mmCIF write mode, or about 340 in
the PDB one. It kept the path itself in 500 characters, although it accepts
1999. And it copied the values of -f and -y before any check of their
length."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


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
