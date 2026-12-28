"""Bad rows in the lists of dpocket and tpocket. tpocket crashed on a holo file
without protein atoms."""
import os
import shutil
import subprocess

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TPOCKET = os.path.join(REPO, "bin", "tpocket")
SAMPLE = os.path.join(REPO, "data", "sample")

GOOD_T = ("1UYD.pdb", "1UYD.pdb", "PU8")   # tpocket row: apo, holo, ligand


def write_inputs(tmp_path):
    """1UYD.pdb (a protein and its ligand PU8) and the files made from it."""
    shutil.copy(os.path.join(SAMPLE, "1UYD.pdb"), tmp_path)
    with open(os.path.join(SAMPLE, "1UYD.pdb")) as f:
        lines = f.readlines()
    ligand = [l for l in lines if l.startswith("HETATM") and l[17:20] == "PU8"]
    # the ligand alone: no protein atom
    (tmp_path / "onlylig.pdb").write_text("".join(ligand))


def run(tmp_path, program, flag, rows):
    """Run dpocket or tpocket on the rows of a list."""
    write_inputs(tmp_path)
    (tmp_path / "list.txt").write_text("".join("\t".join(r) + "\n" for r in rows))
    result = subprocess.run([program, flag, "list.txt"], cwd=str(tmp_path),
                            capture_output=True, timeout=600)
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
