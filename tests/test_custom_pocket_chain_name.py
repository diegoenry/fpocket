"""-P compared only the first character of the chain name: a residue list
given for chain AAA also selected the same residue numbers of a chain ABB,
and the explicit pocket then spanned both chains."""
import os
import subprocess

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")

# Residues of 7z9t chain AAA within 5 A of its ligand 87B 401. Chain BBB is
# the second copy of the protein: it has the same residue numbers and its
# own copy of the site.
SITE = [30, 38, 51, 52, 53, 75, 84, 86, 104, 105, 106, 107, 108, 109, 110,
        111, 112, 157, 167, 168]
SPEC = ".".join("%d::AAA" % r for r in SITE)


def write_7z9t(tmp_path, name, second_chain):
    """Copy 7z9t.cif to tmp_path/name, with its chain BBB called second_chain."""
    with open(os.path.join(SAMPLE, "7z9t.cif")) as src, open(tmp_path / name, "w") as dst:
        for line in src:
            if line.startswith(("ATOM", "HETATM")):
                line = line.replace(" BBB ", " %s " % second_chain)
            dst.write(line)


def explicit_pocket(tmp_path, name):
    """Run fpocket -P on the AAA site. Returns the number of alpha spheres of
    the pocket and the chain name of each of its atoms."""
    result = subprocess.run([FPOCKET, "-f", name, "-P", SPEC], cwd=str(tmp_path),
                            capture_output=True, timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    out = tmp_path / (os.path.splitext(name)[0] + "_out")
    with open(out / (os.path.splitext(name)[0] + "_info.txt")) as f:
        spheres = [int(line.split(":")[1]) for line in f if "Number of Alpha Spheres" in line]
    assert len(spheres) == 1, "one explicit pocket is expected, got %s" % spheres
    columns, chains = [], []
    with open(out / "pockets" / "pocket1_atm.cif") as f:
        for line in f:
            if line.startswith("_atom_site."):
                columns.append(line.strip().split(".")[1])
            elif line.startswith(("ATOM", "HETATM")):
                chains.append(line.split()[columns.index("auth_asym_id")])
    return spheres[0], chains


def test_residues_of_a_chain_with_the_same_first_letter_are_not_selected(tmp_path):
    write_7z9t(tmp_path, "aaa_abb.cif", "ABB")
    _, chains = explicit_pocket(tmp_path, "aaa_abb.cif")
    assert chains, "the pocket has no atoms"
    assert set(chains) == {"AAA"}, (
        "%d of the %d pocket atoms belong to chain ABB, which is not in the -P list"
        % (chains.count("ABB"), len(chains)))


def test_the_name_of_the_other_chain_does_not_change_the_pocket(tmp_path):
    write_7z9t(tmp_path, "aaa_bbb.cif", "BBB")
    write_7z9t(tmp_path, "aaa_abb.cif", "ABB")
    assert explicit_pocket(tmp_path, "aaa_abb.cif") == explicit_pocket(tmp_path, "aaa_bbb.cif")


def test_a_list_that_matches_no_residue_is_an_error(tmp_path):
    """The chains of 7z9t are AAA and BBB: there is no chain A. Without
    this error the run ended with no pocket and exit status 0."""
    write_7z9t(tmp_path, "aaa_bbb.cif", "BBB")
    one_letter = ".".join("%d::A" % r for r in SITE)

    result = subprocess.run([FPOCKET, "-f", "aaa_bbb.cif", "-P", one_letter], cwd=str(tmp_path),
                            capture_output=True, timeout=600)

    assert result.returncode == 1
    assert b"given with -P" in result.stderr
    assert not os.path.exists(tmp_path / "aaa_bbb_out")
