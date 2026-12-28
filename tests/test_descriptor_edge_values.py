"""Three inputs made fpocket write descriptor values that cannot be right:
-v 0 gave a volume of "nan" for every pocket, alpha spheres smaller than
1.6 A (-M 1.5) gave negative volumes, and a structure whose B-factors are
all equal got its raw B-factor as "Flexibility" instead of a value
between 0 and 1."""
import os
import shutil
import subprocess

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


def fpocket(tmp_path, name, *args):
    return subprocess.run([FPOCKET, "-f", name, *args], cwd=str(tmp_path),
                          capture_output=True, timeout=600)


def info_values(tmp_path, code, label):
    """The values written for `label` in <code>_info.txt, one per pocket."""
    values = []
    with open(tmp_path / (code + "_out") / (code + "_info.txt")) as f:
        for line in f:
            if line.strip().startswith(label):
                values.append(float(line.split(":")[1]))
    return values


def test_zero_monte_carlo_iterations_are_refused(tmp_path):
    """The volume is the share of -v random points that fall in the pocket:
    it cannot be computed from no point at all."""
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), tmp_path)

    result = fpocket(tmp_path, "1UYD.pdb", "-v", "0")

    assert result.returncode == 1
    assert b"! Invalid value (0)" in result.stderr
    assert not os.path.exists(tmp_path / "1UYD_out")


def test_alpha_spheres_under_1_6_angstrom_give_no_negative_volume(tmp_path):
    """The volume counts each alpha sphere with its radius minus 1.6 A: a
    smaller sphere has nothing left, it must not count with a negative
    radius."""
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), tmp_path)

    result = fpocket(tmp_path, "1UYD.pdb", "-m", "0", "-M", "1.5", "-i", "1")

    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    volumes = info_values(tmp_path, "1UYD", "Volume :")
    assert len(volumes) > 10
    negative = [v for v in volumes if v < 0.0]
    assert not negative, "%d of %d pockets have a negative volume, lowest %.3f" % (
        len(negative), len(volumes), min(negative))


def test_equal_b_factors_give_a_normalised_flexibility(tmp_path):
    with open(os.path.join(SAMPLE, "1UYD.pdb")) as src, open(tmp_path / "constb.pdb", "w") as dst:
        for line in src:
            if line.startswith(("ATOM", "HETATM")):
                line = line[:60] + " 30.00" + line[66:]
            dst.write(line)

    result = fpocket(tmp_path, "constb.pdb")

    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    flexibility = info_values(tmp_path, "constb", "Flexibility")
    assert len(flexibility) > 1
    # no pocket is more flexible than another one
    assert flexibility == [0.0] * len(flexibility)
