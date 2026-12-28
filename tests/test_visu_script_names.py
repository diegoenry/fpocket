"""The VMD and PyMOL scripts written next to the results had the file name in
them unquoted: with a space in the name they did not open the results, with a
';' or a '`' they ran a part of the name as a command. And a path of about 240
characters or more overflowed the buffers that hold the script names.

Neither VMD nor PyMOL is available to the tests: the launchers are run with
stand-in vmd and pymol programs that record their arguments, the .pml with a
stand-in for the pymol module (as in test_issue_219.py), the .tcl with tclsh
where there is one."""
import os
import shutil
import subprocess
import types

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")
TCLSH = shutil.which("tclsh")

# Names that are one word only when quoted: a space, a command for the shell,
# and characters that sh, Tcl or PyMOL read as something else than a name.
QUOTED_NAMES = ["my prot", "x`touch PWNED`", "1abc (1),[b]=c&d#e*"]

# Names that the quotes of one of the scripts cannot carry: ' in sh, { } and \
# in Tcl, " and \ in the Python string of the .pml, a newline in all of them.
# vmd and pymol read a leading - as an option. And PyMOL itself, whatever the
# quotes, expands $NAME and a leading ~ in the name of a file, cuts the name of
# its script at ';' (and runs what follows) and drops a leading space from it.
UNQUOTABLE_NAMES = ["a'b", "a{b", "a}b", "a\\b", 'a"b', "a\nb", "-ab", "a$b", "~ab",
                    "x;touch PWNED;", " ab"]

# Stand-ins for the VMD commands of a .tcl script: mol records its arguments.
TCL_DRIVER = """\
set record [open [lindex $argv 1] w]
proc mol {args} { puts $::record [join $args "\\x1f"]; return 0 }
proc display {args} {}
source [lindex $argv 0]
close $record
"""


def fpocket_on_copy(tmp_path, name, *args):
    """Run fpocket on a copy of 1UYD.pdb called <name>.pdb."""
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), tmp_path / (name + ".pdb"))
    return subprocess.run([FPOCKET, "-f", str(tmp_path / (name + ".pdb")), *args],
                          capture_output=True, timeout=600)


@pytest.fixture(scope="module", params=QUOTED_NAMES)
def quoted(request, tmp_path_factory):
    """(name, output directory) of a run that writes the eight scripts."""
    tmp_path = tmp_path_factory.mktemp("names")
    result = fpocket_on_copy(tmp_path, request.param, "-w", "b")
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    return request.param, tmp_path / (request.param + "_out")


def run_launcher(out_dir, script, tmp_path):
    """Run a launcher with stand-in vmd and pymol programs first on PATH.
    Returns the exit status and the arguments the stand-in was called with."""
    record = tmp_path / "argv.txt"
    if record.exists():
        record.unlink()
    for program in ("vmd", "pymol"):
        (tmp_path / program).write_text('#!/bin/sh\nprintf "%s\\n" "$@" > "$ARGV_RECORD"\n')
        (tmp_path / program).chmod(0o755)
    env = dict(os.environ, ARGV_RECORD=str(record),
               PATH=str(tmp_path) + os.pathsep + os.environ["PATH"])
    result = subprocess.run(["bash", script], cwd=str(out_dir), env=env,
                            capture_output=True, timeout=60)
    return result.returncode, record.read_text().splitlines() if record.exists() else None


def test_launchers_pass_each_file_name_as_one_argument(quoted, tmp_path):
    name, out_dir = quoted
    expected = {name + "_VMD.sh": [name + "_out.pdb", "-e", name + ".tcl"],
                name + "_cif_VMD.sh": [name + "_out.cif", "-e", name + "_cif.tcl"],
                name + "_PYMOL.sh": [name + ".pml"],
                name + "_cif_PYMOL.sh": [name + "_cif.pml"]}
    for script, arguments in expected.items():
        status, argv = run_launcher(out_dir, script, tmp_path)
        assert not (out_dir / "PWNED").exists(), script + " ran a command found in the file name"
        assert argv == arguments, script
        assert status == 0, script


def mol_calls(out_dir, script, tmp_path):
    """Arguments of every mol command a .tcl script runs, with tclsh."""
    (tmp_path / "driver.tcl").write_text(TCL_DRIVER)
    result = subprocess.run([TCLSH, str(tmp_path / "driver.tcl"), script, str(tmp_path / "mol.txt")],
                            cwd=str(out_dir), capture_output=True, timeout=60)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    return [line.split("\x1f") for line in (tmp_path / "mol.txt").read_text().splitlines()]


def test_tcl_scripts_give_each_file_name_as_one_word(quoted, tmp_path):
    name, out_dir = quoted
    for script, structure, file_type in ((name + ".tcl", name + "_out.pdb", "pdb"),
                                         (name + "_cif.tcl", name + "_out.cif", "pdbx")):
        text = (out_dir / script).read_text()
        assert "[mol new {%s} type %s]\n" % (structure, file_type) in text, script
        assert "[mol new {%s_pockets.pqr} type pqr]\n" % name in text, script
        if TCLSH:
            calls = mol_calls(out_dir, script, tmp_path)
            assert ["new", structure, "type", file_type] in calls, script
            assert ["new", name + "_pockets.pqr", "type", "pqr"] in calls, script


class RecordingCmd:
    """Stand-in for pymol.cmd: records the files loaded, ignores the rest."""

    def __init__(self):
        self.loaded = []

    def load(self, *args):
        self.loaded.append(args)

    def __getattr__(self, name):
        return lambda *args: None


def files_loaded(pml):
    """Execute the Python lines of a .pml script, as test_issue_219.py does.
    A line that starts with 'load ' is a PyMOL command, not Python: skipped."""
    cmd = RecordingCmd()
    scope = {"cmd": cmd, "stored": types.SimpleNamespace()}
    for line in open(pml):
        line = line.strip()
        if not line or line.startswith(("#", "from pymol", "load ", "hide ")):
            continue
        exec(line, scope)
    return cmd.loaded


def test_pymol_scripts_load_the_file_name_as_one_string(quoted):
    name, out_dir = quoted
    for script, structure in ((name + ".pml", name + "_out.pdb"),
                              (name + "_cif.pml", name + "_out.cif")):
        assert files_loaded(out_dir / script) == [(structure,)], script
        # PyMOL cuts a line at ';' before it runs it, which the stand-in does
        # not do; it does not cut inside a double-quoted string.
        assert 'cmd.load("%s")\n' % structure in (out_dir / script).read_text(), script


@pytest.mark.parametrize("name", UNQUOTABLE_NAMES)
def test_no_script_for_a_name_that_cannot_be_quoted(tmp_path, name):
    result = fpocket_on_copy(tmp_path, name, "-w", "b")
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    out_dir = tmp_path / (name + "_out")
    for suffix in ("_out.pdb", "_out.cif", "_info.txt", "_pockets.pqr"):
        assert os.path.getsize(out_dir / (name + suffix)) > 0, suffix
    assert os.listdir(out_dir / "pockets")
    scripts = [f for f in os.listdir(out_dir) if f.endswith((".sh", ".tcl", ".pml"))]
    assert scripts == [], "scripts written with a name that they cannot quote"
    assert result.stderr.decode(errors="replace").count("scripts not written") == 1


def scripts_written(directory, name, *args):
    """Run fpocket on <directory>/<name>.pdb; the scripts it wrote, by file name."""
    directory.mkdir()
    result = fpocket_on_copy(directory, name, *args)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    out_dir = directory / (name + "_out")
    return {f: (out_dir / f).read_text() for f in os.listdir(out_dir)
            if f.endswith((".sh", ".tcl", ".pml"))}


# write_visu.c held the script names, <path without .pdb>_out/<name>_VMD.sh and
# the like, in 250 characters. In the mmCIF mode the pocket files have a limit
# of 250 characters of their own (writepocket.c): that case has a longer name
# in a shorter path, so that only its two launchers are longer than that.
@pytest.mark.parametrize("name, args, path_length", [
    ("1UYD", [], 290),
    ("a_twenty_letter_name", ["-w", "m"], 220)])
def test_scripts_written_for_a_long_path(tmp_path, name, args, path_length):
    """The scripts do not hold the directory: they are those of a short path."""
    padding = path_length - len(str(tmp_path)) - len("/") - len("/" + name + ".pdb")
    if padding < 1:
        pytest.skip("the temporary directory has a path of %d characters already"
                    % len(str(tmp_path)))
    long_directory = tmp_path / ("d" * padding)
    assert len(str(long_directory / (name + ".pdb"))) == path_length
    expected = scripts_written(tmp_path / "short", name, *args)
    assert len(expected) == 4
    assert scripts_written(long_directory, name, *args) == expected
