"""The volumes of every cluster of alpha spheres were calculated, also of those
too small to be kept as a pocket (-i): about nine in ten, dropped right after."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


def run(folder, *options, timeout=600):
    folder.mkdir()
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), folder)
    return subprocess.run([FPOCKET, "-f", "1UYD.pdb", *options], cwd=str(folder),
                          capture_output=True, timeout=timeout)


def pockets(folder):
    """One {label: value} dict per pocket of _info.txt, with its convex hull
    volume, which only the pocket files have."""
    found = []
    out = folder / "1UYD_out"
    for line in (out / "1UYD_info.txt").read_text().splitlines():
        if line.startswith("Pocket"):
            found.append({})
            atoms = (out / "pockets" / ("pocket%d_atm.pdb" % len(found))).read_text()
            hull = [l for l in atoms.splitlines() if "convex hull" in l]
            found[-1]["hull"] = float(hull[0].split(":")[1])
        elif ":" in line:
            label, value = line.rsplit(":", 1)
            found[-1][label.strip()] = float(value)
    return found


def test_no_volume_for_clusters_too_small_to_be_kept(tmp_path):
    """No cluster has 60000 spheres. With this many Monte Carlo iterations
    (-v) the volume of a single one takes many minutes."""
    try:
        result = run(tmp_path / "none", "-i", "60000", "-v", "100000000", timeout=30)
    except subprocess.TimeoutExpired:
        pytest.fail("the volumes of dropped clusters are calculated")
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-2000:]
    assert b"No Pockets Found" in result.stderr


def test_smallest_pocket_kept_has_its_volumes(tmp_path):
    """-i set to the size of a pocket keeps this pocket, with every value."""
    assert run(tmp_path / "all").returncode == 0
    every = pockets(tmp_path / "all")
    size = sorted(p["Number of Alpha Spheres"] for p in every)[len(every) // 2]
    expected = [p for p in every if p["Number of Alpha Spheres"] >= size]
    assert 0 < len(expected) < len(every)

    assert run(tmp_path / "some", "-i", "%d" % size).returncode == 0
    kept = pockets(tmp_path / "some")
    assert len(kept) == len(expected)
    for got, want in zip(kept, expected):
        assert got["Volume"] == pytest.approx(want["Volume"], rel=0.1)  # a Monte Carlo estimate
        assert got["Volume"] > 0 and got["hull"] > 0
        assert {k: v for k, v in got.items() if k != "Volume"} == \
               {k: v for k, v in want.items() if k != "Volume"}
