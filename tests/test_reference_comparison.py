"""The comparison with the reference outputs skipped every line containing
"olume". Only three of these lines hold the Monte Carlo volume, which depends
on the random numbers of the C library; the others (the volume score, the
convex hull volume) are computed without random numbers, and a wrong value
in them went unnoticed."""
import pytest

from fpocket_testlib import differing_lines


def differences(tmp_path, produced, reference):
    (tmp_path / "produced.txt").write_text(produced)
    (tmp_path / "reference.txt").write_text(reference)
    return differing_lines(str(tmp_path / "produced.txt"), str(tmp_path / "reference.txt"))


@pytest.mark.parametrize("produced,reference", [
    # <name>_info.txt
    ("\tVolume score: \t 7.879\n", "\tVolume score: \t 3.939\n"),
    # header of pockets/pocketN_vert.pqr
    ("HEADER 8  - Volume Score                      : 7.8788\n",
     "HEADER 8  - Volume Score                      : 3.9394\n"),
    # header of pockets/pocketN_atm.pdb
    ("HEADER 8  - Amino Acid based volume Score     : 7.8788\n",
     "HEADER 8  - Amino Acid based volume Score     : 3.9394\n"),
    ("HEADER 10 - Pocket volume (convex hull)       : 99.0000\n",
     "HEADER 10 - Pocket volume (convex hull)       : 46.7180\n"),
])
def test_a_wrong_value_computed_without_random_numbers_is_seen(tmp_path, produced, reference):
    assert differences(tmp_path, produced, reference) == 1


@pytest.mark.parametrize("produced,reference", [
    ("\tVolume : \t1404.651\n", "\tVolume : \t1433.418\n"),
    ("HEADER 9  - Real volume (approximation)       : 1404.6510\n",
     "HEADER 9  - Real volume (approximation)       : 1433.4180\n"),
    ("HEADER 9  - Pocket volume (Monte Carlo)       : 1404.6510\n",
     "HEADER 9  - Pocket volume (Monte Carlo)       : 1433.4180\n"),
    ("9  - Pocket volume (Monte Carlo)       : 1404.6510\n",
     "9  - Pocket volume (Monte Carlo)       : 1433.4180\n"),
])
def test_the_monte_carlo_volume_is_not_compared(tmp_path, produced, reference):
    assert differences(tmp_path, produced, reference) == 0
