"""fpocket did not report some failures, or stopped where it should go on:
a file of a -F list that cannot be read ended the whole run, a failed
Voronoi tessellation (qhull) gave exit status 0 like "no pockets found", and
so did the refused combination of -r and -P."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


def fpocket(tmp_path, *args):
    return subprocess.run([FPOCKET, *args], cwd=str(tmp_path), capture_output=True, timeout=600)


@pytest.mark.parametrize("unreadable", ["empty.pdb", "empty.cif", "missing.pdb"])
def test_a_list_goes_on_after_a_file_that_cannot_be_read(tmp_path, unreadable):
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), tmp_path / "first.pdb")
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), tmp_path / "last.pdb")
    if unreadable.startswith("empty"):
        (tmp_path / unreadable).write_text("")
    (tmp_path / "list.txt").write_text("first.pdb\n%s\nlast.pdb\n" % unreadable)

    result = fpocket(tmp_path, "-F", "list.txt")

    # the structures before and after the unreadable one are both processed
    assert os.path.isfile(tmp_path / "first_out" / "first_info.txt")
    assert os.path.isfile(tmp_path / "last_out" / "last_info.txt"), (
        "the structure listed after %s was not processed" % unreadable)
    # and the run still says that something went wrong
    assert result.returncode == 1
    assert b"! Structure reading failed!" in result.stderr
