"""The atoms around a cluster of alpha spheres were searched by measuring the
distance of every atom of the structure to every sphere, for every cluster.

The tests compile a small program with src/asa.c."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

pytestmark = pytest.mark.skipif(shutil.which("cc") is None, reason="no C compiler named cc")

PROGRAM = r"""
#include "asa.h"

/* asa.c refers to it, the function tested does not use it */
int in_tab(int *tab, int size, int val) { (void)tab ; (void)size ; (void)val ; return 0 ; }

static float uniform(float min, float max) { return min + (max - min) * (rand() / (float) RAND_MAX) ; }

static s_pdb pdb ;

/* The atoms found are those a plain search finds, in the same order */
static int same_as_plain_search(float shift)
{
    enum { NATOMS = 4000, NVERT = 30 } ;
    static s_atm atoms[NATOMS] ;
    static s_atm *atoms_p[NATOMS] ;
    s_vvertice verts[NVERT], *verts_p[NVERT] ;
    int i, z, n, expected = 0 ;

    for(i = 0 ; i < NATOMS ; i++) {
        atoms[i].x = shift + uniform(-20, 20) ;
        atoms[i].y = shift + uniform(-20, 20) ;
        atoms[i].z = -shift + uniform(-20, 20) ;
        strcpy(atoms[i].symbol, i % 10 ? "C" : "H") ;
        atoms_p[i] = atoms + i ;
    }
    for(z = 0 ; z < NVERT ; z++) {
        verts[z].x = shift + uniform(-4, 4) ;
        verts[z].y = shift + uniform(-4, 4) ;
        verts[z].z = -shift + uniform(-4, 4) ;
        verts[z].ray = uniform(3, 6) ;
        verts_p[z] = verts + z ;
    }
    pdb.latoms = atoms ; pdb.latoms_p = atoms_p ; pdb.natoms = NATOMS ;

    int *found = get_surrounding_atoms_idx(verts_p, NVERT, &pdb, &n) ;
    for(i = 0 ; i < NATOMS ; i++) {
        if(atoms[i].symbol[0] == 'H') continue ;
        for(z = 0 ; z < NVERT ; z++) {
            float r = verts[z].ray + M_PADDING ;
            if(ddist(atoms[i].x, atoms[i].y, atoms[i].z, verts[z].x, verts[z].y, verts[z].z) < r * r) break ;
        }
        if(z == NVERT) continue ;
        if(expected >= n || found[expected] != i) { printf("atom %d is missing\n", i) ; return 1 ; }
        expected++ ;
    }
    if(expected != n) { printf("%d atoms found, %d expected\n", n, expected) ; return 1 ; }
    if(n < 100 || n > NATOMS / 2) { printf("%d atoms: not a useful case\n", n) ; return 1 ; }
    free(found) ;
    return 0 ;
}

/* 3 million atoms, all far away, and 20000 spheres */
static int far_atoms(void)
{
    enum { NATOMS = 3000000, NVERT = 20000 } ;
    static s_atm far ;
    s_atm **atoms_p = malloc(NATOMS * sizeof(s_atm *)) ;
    s_vvertice *verts = calloc(NVERT, sizeof(s_vvertice)), **verts_p = malloc(NVERT * sizeof(s_vvertice *)) ;
    int i, n ;
    far.x = 500 ;
    strcpy(far.symbol, "C") ;
    for(i = 0 ; i < NATOMS ; i++) atoms_p[i] = &far ;
    for(i = 0 ; i < NVERT ; i++) { verts[i].x = uniform(-20, 20) ; verts[i].ray = 4 ; verts_p[i] = verts + i ; }
    pdb.latoms_p = atoms_p ; pdb.natoms = NATOMS ;
    get_surrounding_atoms_idx(verts_p, NVERT, &pdb, &n) ;
    return n != 0 ;
}

int main(int argc, char **argv)
{
    int i ;
    (void)argv ;
    if(argc > 1) return far_atoms() ;
    for(i = 0 ; i < 20 ; i++) if(same_as_plain_search(i % 2 ? 0 : 9000)) return 1 ;
    return 0 ;
}
"""


@pytest.fixture(scope="module")
def program(tmp_path_factory):
    folder = tmp_path_factory.mktemp("surface_atoms")
    (folder / "check.c").write_text(PROGRAM)
    sources = [os.path.join(REPO, "src", name) for name in ("asa.c", "calc.c", "memhandler.c")]
    subprocess.run(["cc", "-O2", "-w", "-ffp-contract=off", "-I", os.path.join(REPO, "headers"),
                    "-I", os.path.join(REPO, "plugins", "include"),
                    "-I", os.path.join(REPO, "plugins", "LINUXAMD64", "molfile"),  # only declarations: any platform will do
                    "-o", "check", "check.c", *sources, "-lm"],
                   cwd=str(folder), check=True, timeout=120)
    return str(folder / "check")


def test_same_atoms_as_a_plain_search(program):
    result = subprocess.run([program], capture_output=True, timeout=60)
    assert result.returncode == 0, result.stdout.decode()


def test_far_atoms_are_passed_over_quickly(program):
    """Well under a second, against a minute or more when each atom is measured
    to each sphere. The limit only has to tell these two apart."""
    try:
        result = subprocess.run([program, "far"], capture_output=True, timeout=20)
    except subprocess.TimeoutExpired:
        pytest.fail("the distances of far atoms to all the spheres are calculated")
    assert result.returncode == 0
