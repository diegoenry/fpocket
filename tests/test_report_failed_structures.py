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


def test_a_failed_tessellation_is_an_error(tmp_path):
    """100 atoms in one plane: qhull cannot build a 3D tessellation."""
    with open(os.path.join(SAMPLE, "1UYD.pdb")) as f:
        atoms = [line for line in f if line.startswith("ATOM")][:100]
    flat = [line[:30] + "%8.3f%8.3f%8.3f" % (1.5 * (i % 10), 1.5 * (i // 10), 0.0) + line[54:]
            for i, line in enumerate(atoms)]
    (tmp_path / "flat.pdb").write_text("".join(flat))

    result = fpocket(tmp_path, "-f", "flat.pdb")

    assert result.returncode == 1, "exit status %d for a structure qhull cannot handle" % result.returncode
    assert b"! The Voronoi tessellation failed" in result.stderr
    assert not os.path.exists(tmp_path / "flat_out")


def test_explicit_ligand_with_explicit_pocket_is_an_error(tmp_path):
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), tmp_path)

    result = fpocket(tmp_path, "-f", "1UYD.pdb", "-r", "1224:PU8:A", "-P", "138::A.139::A")

    assert result.returncode == 1
    assert b"explicit ligand (-r)" in result.stderr
    assert not os.path.exists(tmp_path / "1UYD_out")
