"""_info.json gives the atoms of each pocket ("atom_ids"), so that one file
holds the descriptors and the atoms: the numbers of the atoms written to
pockets/pocket<n>_atm, in the same order."""
import json
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FPOCKET = os.path.join(REPO, "bin", "fpocket")
SAMPLE = os.path.join(REPO, "data", "sample")


def run(tmp_path, *args):
    result = subprocess.run([FPOCKET, *args], cwd=str(tmp_path), capture_output=True, timeout=600)
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-2000:]


def atom_ids(path):
    """The atom numbers of a pocket<n>_atm file, PDB or mmCIF."""
    lines = [l for l in path.read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    if path.suffix == ".pdb":
        return [int(l[6:11]) for l in lines]
    return [int(l.split()[1]) for l in lines]


@pytest.mark.parametrize("name", ["1UYD.pdb", "1UYD.cif"])
def test_atoms_are_those_of_the_pocket_files(tmp_path, name):
    shutil.copy(os.path.join(SAMPLE, name), tmp_path)
    run(tmp_path, "-f", name)
    out = tmp_path / "1UYD_out"
    pockets = json.loads((out / "1UYD_info.json").read_text())["pockets"]
    assert len(pockets) > 1
    for pocket in pockets:
        written = atom_ids(out / "pockets" / ("pocket%d_atm%s" % (pocket["pocket"], name[-4:])))
        assert pocket["atom_ids"] == written
        assert len(set(written)) == len(written) > 0


def test_numbers_are_those_of_the_input_file(tmp_path):
    """The serials of a PDB file are kept, whatever they start from."""
    atoms = {}
    with open(os.path.join(SAMPLE, "1UYD.pdb")) as src, open(tmp_path / "moved.pdb", "w") as dst:
        for line in src:
            if line.startswith(("ATOM", "HETATM")):
                serial = int(line[6:11]) + 40000
                line = line[:6] + "%5d" % serial + line[11:]
                atoms[serial] = line[30:54]
            dst.write(line)
    run(tmp_path, "-f", "moved.pdb")
    out = tmp_path / "moved_out"
    pocket = json.loads((out / "moved_info.json").read_text())["pockets"][0]
    written = [l for l in (out / "pockets" / "pocket1_atm.pdb").read_text().splitlines()
               if l.startswith(("ATOM", "HETATM"))]
    assert [atoms[i] for i in pocket["atom_ids"]] == [l[30:54] for l in written]
