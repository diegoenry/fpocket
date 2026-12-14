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
