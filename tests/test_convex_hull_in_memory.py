"""The convex hull of each cluster of alpha spheres went through two scratch
files, created, reopened and removed for every cluster."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")
REFERENCE = os.path.join(REPO, "tests", "reference_output")


def hull_volumes(folder):
    """{file name: convex hull volume} of the pocket<n>_atm.pdb files."""
    found = {}
    for name in sorted(os.listdir(folder)):
        if name.endswith("_atm.pdb"):
            with open(os.path.join(folder, name)) as f:
                found[name] = [float(l.split(":")[1]) for l in f if "convex hull" in l]
    return found


def test_no_scratch_file_for_the_hulls(tmp_path):
    """The scratch folder is listed all along the run."""
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    shutil.copy(os.path.join(SAMPLE, "3LKF.pdb"), tmp_path)
    process = subprocess.Popen([FPOCKET, "-f", "3LKF.pdb"], cwd=str(tmp_path),
                               env=dict(os.environ, TMPDIR=str(scratch)),
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    seen = set()
    while process.poll() is None:
        seen.update(os.listdir(scratch))
    assert process.returncode == 0
    assert [name for name in seen if "qhull" in name] == []


def test_hull_volumes_are_those_of_the_reference(tmp_path):
    shutil.copy(os.path.join(SAMPLE, "3LKF.pdb"), tmp_path)
    result = subprocess.run([FPOCKET, "-f", "3LKF.pdb"], cwd=str(tmp_path),
                            capture_output=True, timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-2000:]
    got = hull_volumes(tmp_path / "3LKF_out" / "pockets")
    want = hull_volumes(os.path.join(REFERENCE, "3LKF_out", "pockets"))
    assert got.keys() == want.keys() and len(want) > 1
    for name in want:
        assert got[name] == pytest.approx(want[name], rel=1e-4)
        assert got[name][0] > 0
