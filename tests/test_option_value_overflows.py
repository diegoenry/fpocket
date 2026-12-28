"""mdpocket copied the values of its options into fixed buffers without
checking their length: a value that did not fit was written past the end of
the buffer, silently for a few characters and with a crash for many. dpocket
checked the length of its -o prefix, but not the suffix that it appends."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MDPOCKET = os.path.join(REPO, "bin", "mdpocket")
DPOCKET = os.path.join(REPO, "bin", "dpocket")
SNAPSHOT = os.path.join(REPO, "data", "sample", "mdpocket", "2yex.pdb")

LIST = ("--pdb_list", "list.txt")
# The longest of the file names that mdpocket builds from --output_prefix.
MDPOCKET_SUFFIX = "_all_atom_pdensities.pdb"

# Option, size of its buffer, the other arguments of the run, and what
# mdpocket does with the longest value that fits (size - 1 characters, the
# last byte is the end of the string): exit status and message on stderr,
# empty when the run succeeds.
BOUNDARIES = [
    ("trajectory_file", 300, ("-f", "2yex.pdb", "--trajectory_format", "foo"),
     1, "! Unknown or unsupported trajectory format 'foo'"),
    ("trajectory_format", 10, ("-f", "2yex.pdb", "--trajectory_file", "traj.x"),
     1, "! Unknown or unsupported trajectory format '%s'"),
    ("topology_file", 300, LIST, 0, ""),
    ("topology_format", 10, LIST, 0, ""),
    ("selected_pocket", 2000, LIST, 1, "! The selected pocket file '%s'"),
]


def mdpocket(tmp_path, *args):
    if not (tmp_path / "list.txt").exists():
        shutil.copy(SNAPSHOT, tmp_path)
        (tmp_path / "list.txt").write_text("2yex.pdb\n")
    result = subprocess.run([MDPOCKET, *args], cwd=str(tmp_path),
                            capture_output=True, timeout=120)
    return result, result.stderr.decode(errors="replace")


def assert_refused(result, stderr, option):
    """Exit status 1 and one line that names the option: no signal, no
    sanitizer report."""
    assert result.returncode == 1, "exit status %d\n%s" % (result.returncode, stderr[-300:])
    assert "runtime error" not in stderr and "Sanitizer" not in stderr, stderr[-2000:]
    too_long = [line for line in stderr.splitlines() if "too long" in line]
    assert len(too_long) == 1 and "--" + option in too_long[0], stderr[-300:]


@pytest.mark.parametrize("option,size,others,status,message", BOUNDARIES,
                         ids=[case[0] for case in BOUNDARIES])
def test_mdpocket_refuses_a_value_from_the_first_length_that_does_not_fit(
        tmp_path, option, size, others, status, message):
    fits = "x" * (size - 1)
    result, stderr = mdpocket(tmp_path, *others, "--" + option, fits)
    assert "too long" not in stderr
    assert message.replace("%s", fits) in stderr
    assert result.returncode == status

    result, stderr = mdpocket(tmp_path, *others, "--" + option, fits + "x")
    assert_refused(result, stderr, option)


def test_mdpocket_output_prefix_must_fit_with_its_longest_suffix(tmp_path):
    """The prefix is in a directory because one name cannot have more than
    255 characters."""
    directory = "d" * 200
    (tmp_path / directory).mkdir()
    names = sorted("o" * 74 + suffix for suffix in (
        "_freq.dx", "_dens.dx", "_freq_iso_0_5.pdb", "_dens_iso_8.pdb", MDPOCKET_SUFFIX))
    # 299 characters and the end of the string: the 300 bytes of the buffer
    assert len(directory + "/" + "o" * 74 + MDPOCKET_SUFFIX) == 299

    result, stderr = mdpocket(tmp_path, *LIST, "-o", directory + "/" + "o" * 74)
    assert result.returncode == 0, stderr[-300:]
    assert sorted(os.listdir(tmp_path / directory)) == names

    result, stderr = mdpocket(tmp_path, *LIST, "-o", directory + "/" + "o" * 75)
    assert_refused(result, stderr, "output_prefix")
    assert sorted(os.listdir(tmp_path / directory)) == names


@pytest.mark.parametrize("option", [case[0] for case in BOUNDARIES] + ["output_prefix"])
def test_mdpocket_refuses_a_very_long_value(tmp_path, option):
    result, stderr = mdpocket(tmp_path, *LIST, "--" + option, "x" * 5000)
    assert_refused(result, stderr, option)
    # and mdpocket did not go on with the default value
    assert not (tmp_path / "mdpout_dens_grid.dx").exists()


def test_dpocket_output_prefix_must_fit_with_its_suffix(tmp_path):
    """The prefix has no '.': dpocket cuts it at the last one."""
    shutil.copy(os.path.join(REPO, "data", "sample", "1UYD.pdb"), tmp_path)
    (tmp_path / "one.txt").write_text("1UYD.pdb\tPU8\n")
    directory = "d" * 200
    (tmp_path / directory).mkdir()
    names = sorted("o" * 90 + suffix for suffix in ("_exp.txt", "_fp.txt", "_fpn.txt"))
    defaults = ("dpout_explicitp.txt", "dpout_fpocketp.txt", "dpout_fpocketnp.txt")
    # 299 characters and the end of the string: the 300 bytes of the buffer
    assert len(directory + "/" + "o" * 90 + "_exp.txt") == 299

    result = subprocess.run([DPOCKET, "-f", "one.txt", "-o", directory + "/" + "o" * 90],
                            cwd=str(tmp_path), capture_output=True, timeout=120)
    assert result.returncode == 0
    assert b"too long" not in result.stdout
    assert sorted(os.listdir(tmp_path / directory)) == names
    assert not [name for name in defaults if (tmp_path / name).exists()]

    # One more character: the default names, as for any prefix that is too long.
    result = subprocess.run([DPOCKET, "-f", "one.txt", "-o", directory + "/" + "o" * 91],
                            cwd=str(tmp_path), capture_output=True, timeout=120)
    assert result.returncode == 0
    assert b"! Output file name is too long" in result.stdout
    assert sorted(os.listdir(tmp_path / directory)) == names
    assert [name for name in defaults if (tmp_path / name).exists()] == list(defaults)
