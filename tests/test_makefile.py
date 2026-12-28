"""The makefile rebuilt nothing after a header had changed, `make clean`
failed on a tree that had never been built, `make install` stopped half-way
when the library folder did not exist and installed Makefile.am as a man
page, and `make uninstall` deleted the binaries of the build tree."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

pytestmark = pytest.mark.skipif(shutil.which("make") is None, reason="make is not available")

PROGRAMS = ["fpocket", "tpocket", "dpocket", "mdpocket"]


@pytest.fixture
def tree(tmp_path):
    """A copy of the files the makefile works on, never built."""
    root = tmp_path / "tree"
    root.mkdir()
    shutil.copy(os.path.join(REPO, "makefile"), root)
    for folder in ("src", "headers", "man"):
        shutil.copytree(os.path.join(REPO, folder), root / folder,
                        ignore=shutil.ignore_patterns("*.o", "*.a", "*.d"))
    for folder in ("obj", "bin"):
        (root / folder).mkdir()
    return root


def make(tree, *args):
    return subprocess.run(["make", *args], cwd=str(tree), capture_output=True, timeout=600)


def test_an_object_is_rebuilt_when_a_header_it_includes_changes(tree):
    result = make(tree, "obj/utils.o")
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
    # -q: exit status 0 if the target is up to date, 1 if it must be rebuilt
    assert make(tree, "-q", "obj/utils.o").returncode == 0

    later = os.path.getmtime(tree / "obj" / "utils.o") + 10
    os.utime(tree / "headers" / "utils.h", (later, later))

    assert make(tree, "-q", "obj/utils.o").returncode == 1, (
        "src/utils.c includes headers/utils.h, but obj/utils.o is not rebuilt when it changes")


def test_clean_succeeds_on_a_tree_that_was_never_built(tree):
    result = make(tree, "clean")
    assert result.returncode == 0, result.stderr.decode(errors="replace")[-3000:]
