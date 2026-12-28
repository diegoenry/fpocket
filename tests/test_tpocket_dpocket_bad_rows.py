"""Bad rows in the lists of dpocket and tpocket. tpocket crashed on a holo file
without protein atoms. Each skipped row left two or three files open, so that
after enough of them the valid rows could not be opened any more. tpocket wrote
"nan" statistics when a ratio or a mean had nothing to average."""
import os
import re
import resource
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DPOCKET = os.path.join(REPO, "bin", "dpocket")
TPOCKET = os.path.join(REPO, "bin", "tpocket")
SAMPLE = os.path.join(REPO, "data", "sample")

GOOD_D = ("1UYD.pdb", "PU8")               # dpocket row: complex, ligand
GOOD_T = ("1UYD.pdb", "1UYD.pdb", "PU8")   # tpocket row: apo, holo, ligand


def write_inputs(tmp_path):
    """1UYD.pdb (a protein and its ligand PU8) and the files made from it."""
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), tmp_path)
    with open(os.path.join(SAMPLE, "1UYD.pdb")) as f:
        lines = f.readlines()
    protein = [l for l in lines if l.startswith("ATOM")]
    ligand = [l for l in lines if l.startswith("HETATM") and l[17:20] == "PU8"]
    # the ligand alone: no protein atom
    (tmp_path / "onlylig.pdb").write_text("".join(ligand))
    # too few atoms for a pocket search
    (tmp_path / "three.pdb").write_text("".join(protein[:3] + ligand))
    (tmp_path / "empty.pdb").write_text("")
    # the ligand 500 A away from the protein: no pocket is near it
    moved = [l[:30] + "%8.3f" % (float(l[30:38]) + 500.0) + l[38:] for l in ligand]
    (tmp_path / "far.pdb").write_text("".join(protein + moved))


def run(tmp_path, program, flag, rows, max_open_files=None):
    """Run dpocket or tpocket on the rows of a list, optionally with a lower
    limit of open files (for this run only)."""
    def lower_the_limit():
        hard = resource.getrlimit(resource.RLIMIT_NOFILE)[1]
        resource.setrlimit(resource.RLIMIT_NOFILE, (max_open_files, hard))
    write_inputs(tmp_path)
    (tmp_path / "list.txt").write_text("".join("\t".join(r) + "\n" for r in rows))
    result = subprocess.run([program, flag, "list.txt"], cwd=str(tmp_path),
                            capture_output=True, timeout=600,
                            preexec_fn=lower_the_limit if max_open_files else None)
    # a bad row is skipped: the exit status stays 0
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-2000:]
    return result


def table(path):
    """The rows of an output table of dpocket or tpocket, as {column: value}."""
    assert path.exists(), "%s was not written" % path.name
    lines = [line.split() for line in path.read_text().splitlines()]
    return [dict(zip(lines[0], row)) for row in lines[1:]]


# ----- a holo file without protein atoms -----

def test_tpocket_skips_a_holo_file_without_protein_atoms(tmp_path):
    # was a segmentation fault: no statistics at all, the valid row was lost
    result = run(tmp_path, TPOCKET, "-L", [GOOD_T, ("1UYD.pdb", "onlylig.pdb", "PU8")])
    assert b"loading failed for onlylig.pdb" in result.stderr
    good, bad = table(tmp_path / "stats_p.txt")
    assert (good["COMPLEXE"], good["LIG"]) == ("1UYD.pdb", "PU8")
    assert int(good["NB_PCK"]) > 0
    assert (bad["COMPLEXE"], bad["NB_PCK"]) == ("onlylig.pdb", "-1")


# ----- files left open by the skipped rows -----

# The limit of open files of these runs. One valid row needs 12 open files in
# dpocket and 10 in tpocket (the three standard streams, the output files, the
# structure opened two or three times, the scratch files of the Voronoi
# tessellation): 40 is three times that. There are as many skipped rows as the
# limit, so that one file left open by each of them leaves none for the valid
# row that follows.
MAX_OPEN_FILES = 40
BAD_ROWS = 40


@pytest.mark.parametrize("bad_row", [
    pytest.param(("1UYD.pdb", "XXX"), id="ligand_not_in_the_file"),
    pytest.param(("three.pdb", "PU8"), id="no_pocket_found"),
    pytest.param(("empty.pdb", "PU8"), id="file_without_atoms"),
])
def test_dpocket_keeps_no_file_open_for_a_skipped_row(tmp_path, bad_row):
    result = run(tmp_path, DPOCKET, "-f", [bad_row] * BAD_ROWS + [GOOD_D], MAX_OPEN_FILES)
    rows = table(tmp_path / "dpout_explicitp.txt")
    assert [(r["pdb"], r["lig"]) for r in rows] == [GOOD_D], (
        "the valid row after %d skipped rows is not in the output:\n%s"
        % (BAD_ROWS, result.stderr.decode(errors="replace")[-300:]))


@pytest.mark.parametrize("bad_row", [
    pytest.param(("1UYD.pdb", "1UYD.pdb", "XXX"), id="ligand_not_in_the_holo_file"),
    pytest.param(("three.pdb", "1UYD.pdb", "PU8"), id="no_pocket_found_in_the_apo_file"),
    pytest.param(("empty.pdb", "1UYD.pdb", "PU8"), id="apo_file_without_atoms"),
])
def test_tpocket_keeps_no_file_open_for_a_skipped_row(tmp_path, bad_row):
    result = run(tmp_path, TPOCKET, "-L", [bad_row] * BAD_ROWS + [GOOD_T], MAX_OPEN_FILES)
    rows = table(tmp_path / "stats_p.txt")
    assert len(rows) == BAD_ROWS + 1
    assert all(r["NB_PCK"] == "-1" for r in rows[:-1])
    assert rows[-1]["LIG"] == "PU8" and int(rows[-1]["NB_PCK"]) > 0, (
        "the valid row after %d skipped rows failed:\n%s"
        % (BAD_ROWS, result.stderr.decode(errors="replace")[-300:]))


# ----- statistics over zero sets -----

def general_statistics(tmp_path):
    """The text of stats_g.txt, checked for "nan" and "inf" like stats_p.txt."""
    for name in ("stats_p.txt", "stats_g.txt"):
        assert (tmp_path / name).exists(), "%s was not written" % name
        text = (tmp_path / name).read_text()
        bad = [l for l in text.splitlines() if re.search(r"\b(nan|inf)\b", l, re.I)]
        assert not bad, "%d lines of %s have nan or inf, the first is %r" % (len(bad), name, bad[0])
    return text


def test_tpocket_statistics_have_no_nan_when_no_set_succeeds(tmp_path):
    run(tmp_path, TPOCKET, "-L", [("1UYD.pdb", "1UYD.pdb", "XXX")])
    general = general_statistics(tmp_path)
    # a ratio and a mean over zero sets are written as 0
    assert re.search(r"Rank <= +1 +:\s*(\S+)", general).group(1) == "0.00"
    assert re.search(r"Mean distance +: +(\S+)", general).group(1) == "0.00"


def test_tpocket_means_have_no_nan_when_no_set_meets_a_criterion(tmp_path):
    run(tmp_path, TPOCKET, "-L", [("1UYD.pdb", "far.pdb", "PU8")])
    (row,) = table(tmp_path / "stats_p.txt")
    # the set succeeds, but none of its pockets is found for any criterion
    assert int(row["NB_PCK"]) > 0
    assert [row["POS%d" % c] for c in range(1, 7)] == ["0"] * 6
    general = general_statistics(tmp_path)
    assert re.search(r"Mean distance +: +(\S+)", general).group(1) == "0.00"
