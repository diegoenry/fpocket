"""dpocket and tpocket count the molecules of the ligand by chain name and
residue number, in three places that did not agree. dpocket compared a chain
name of two or more characters through a buffer without terminator, so every
atom was a new molecule and crit4 (the share of the atoms of a ligand molecule
that lie next to the pocket) was read from slots that were never filled. All
three places looked at two characters of the name at most, so ligands of the
chains AAA and AAB were one molecule."""
import math
import os
import subprocess

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DPOCKET = os.path.join(REPO, "bin", "dpocket")
TPOCKET = os.path.join(REPO, "bin", "tpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


def write_cif(tmp_path, sample, name, chains):
    """Copy data/sample/<sample> to tmp_path/name, with its chains (auth_asym_id)
    renamed as in chains."""
    columns = []
    with open(os.path.join(SAMPLE, sample)) as src, open(tmp_path / name, "w") as dst:
        for line in src:
            if line.startswith("_atom_site."):
                columns.append(line.strip().split(".")[1])
            elif line.startswith(("ATOM", "HETATM")):
                values = line.split()
                chain = columns.index("auth_asym_id")
                values[chain] = chains.get(values[chain], values[chain])
                line = " ".join(values) + "\n"
            dst.write(line)


def table(path):
    lines = [line.split() for line in open(path).read().splitlines()]
    return [dict(zip(lines[0], row)) for row in lines[1:]]


def dpocket(tmp_path, ligand, names):
    """Run dpocket on the files. Returns for each file its rows of the three
    outputs as (output, {column: value}), without the column of the file name."""
    (tmp_path / "list.txt").write_text("".join("%s\t%s\n" % (n, ligand) for n in names))
    result = subprocess.run([DPOCKET, "-f", "list.txt"], cwd=str(tmp_path),
                            capture_output=True, timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-2000:]
    rows = {name: [] for name in names}
    for output in ("dpout_explicitp.txt", "dpout_fpocketp.txt", "dpout_fpocketnp.txt"):
        for row in table(tmp_path / output):
            rows[row.pop("pdb")].append((output, row))
    return rows


def assert_same_rows(rows, reference):
    assert [output for output, _ in rows] == [output for output, _ in reference]
    for n, ((output, row), (_, expected)) in enumerate(zip(rows, reference)):
        assert row == expected, "%s, row %d of this structure" % (output, n + 1)


def test_two_letter_chain_gives_the_same_descriptors(tmp_path):
    # 1UYD has one chain, A, with one PU8: its name does not change the pockets.
    write_cif(tmp_path, "1UYD.cif", "a.cif", {})
    write_cif(tmp_path, "1UYD.cif", "aa.cif", {"A": "AA"})
    write_cif(tmp_path, "1UYD.cif", "aaa.cif", {"A": "AAA"})
    rows = dpocket(tmp_path, "PU8", ["a.cif", "aa.cif", "aaa.cif"])
    assert {output for output, _ in rows["a.cif"]} == {
        "dpout_explicitp.txt", "dpout_fpocketp.txt", "dpout_fpocketnp.txt"}
    assert_same_rows(rows["aa.cif"], rows["a.cif"])
    assert_same_rows(rows["aaa.cif"], rows["a.cif"])


def test_no_infinite_or_nan_values(tmp_path):
    write_cif(tmp_path, "1UYD.cif", "aa.cif", {"A": "AA"})
    rows = dpocket(tmp_path, "PU8", ["aa.cif"])["aa.cif"]
    assert rows
    for n, (output, row) in enumerate(rows):
        assert row.pop("lig") == "PU8"
        not_finite = {c: v for c, v in row.items() if not math.isfinite(float(v))}
        assert not not_finite, "%s, row %d of this structure" % (output, n + 1)


def write_two_ligands(tmp_path):
    """7z9t has one 87B 401 on each of its chains AAA and BBB, each in the
    site of its own chain. a_b.cif: the chains are called A and B, which was
    always handled; aaa_aab.cif: their names start with the same two letters."""
    write_cif(tmp_path, "7z9t.cif", "a_b.cif", {"AAA": "A", "BBB": "B"})
    write_cif(tmp_path, "7z9t.cif", "aaa_aab.cif", {"BBB": "AAB"})
    return ["a_b.cif", "aaa_aab.cif"]


def test_dpocket_counts_two_ligands_on_chains_with_the_same_first_letters(tmp_path):
    rows = dpocket(tmp_path, "87B", write_two_ligands(tmp_path))
    # A pocket holds one of the two ligands: more than half of the ligand
    # atoms are next to it only if each ligand is counted on its own.
    assert max(float(row["crit4"]) for output, row in rows["a_b.cif"]
               if output == "dpout_fpocketp.txt") > 0.5
    assert_same_rows(rows["aaa_aab.cif"], rows["a_b.cif"])


def test_tpocket_counts_two_ligands_on_chains_with_the_same_first_letters(tmp_path):
    names = write_two_ligands(tmp_path)
    (tmp_path / "list.txt").write_text("".join("%s\t%s\t87B\n" % (n, n) for n in names))
    result = subprocess.run([TPOCKET, "-L", "list.txt"], cwd=str(tmp_path),
                            capture_output=True, timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-2000:]
    reference, renamed = table(tmp_path / "stats_p.txt")
    assert (reference.pop("COMPLEXE"), reference.pop("APO")) == ("a_b.cif", "a_b.cif")
    assert (renamed.pop("COMPLEXE"), renamed.pop("APO")) == ("aaa_aab.cif", "aaa_aab.cif")
    # criterion 4: a pocket next to more than half of the atoms of a ligand
    assert reference["POS4"] != "0"
    assert renamed == reference
