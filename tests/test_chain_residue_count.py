"""The residues of a chain were counted, over all the atoms of the structure,
again for every cluster of alpha spheres that touches the chain.

The tests compile a small program with src/descriptors.c."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

pytestmark = pytest.mark.skipif(shutil.which("cc") is None, reason="no C compiler named cc")

PROGRAM = r"""
#include "descriptors.h"

/* What descriptors.c refers to, and these tests do not reach */
void set_ASA(s_desc *d, s_pdb *p, s_vvertice **v, int n) { (void)d ; (void)p ; (void)v ; (void)n ; }
float get_verts_volume_ptr(s_vvertice **v, int n, int i, float c) { (void)v ; (void)n ; (void)i ; (void)c ; return 0 ; }
float get_convex_hull_volume(s_vvertice **v, int n) { (void)v ; (void)n ; return 0 ; }
int element_in_std_res(char *name) { (void)name ; return 1 ; }
int element_in_nucl_acid(char *name) { (void)name ; return 0 ; }
int element_in_kept_res(char *name) { (void)name ; return 0 ; }

#define CHECK(cond) if(!(cond)) { printf("line %d: %s\n", __LINE__, #cond) ; return 1 ; }

/* A structure of nchains chains of nres residues, 5 atoms each */
static s_pdb *structure(int nchains, int nres)
{
    int i ;
    s_pdb *pdb = calloc(1, sizeof(s_pdb)) ;
    pdb->natoms = nchains * nres * 5 ;
    pdb->latoms = calloc(pdb->natoms, sizeof(s_atm)) ;
    for(i = 0 ; i < pdb->natoms ; i++) {
        s_atm *a = pdb->latoms + i ;
        snprintf(a->chain, sizeof(a->chain), "chain%d", i / (nres * 5)) ;
        strcpy(a->type, "ATOM") ;
        strcpy(a->res_name, "ALA") ;
        a->res_id = i / 5 ;
    }
    return pdb ;
}

/* The descriptors of a pocket between two chains */
static s_desc describe(s_pdb *pdb, int chain1, int chain2, int nres)
{
    s_desc desc ;
    s_atm *atoms[2] = { pdb->latoms + chain1 * nres * 5, pdb->latoms + chain2 * nres * 5 } ;
    memset(&desc, 0, sizeof(desc)) ;
    set_descriptors(atoms, 2, NULL, 0, &desc, 0, pdb, 0) ;
    return desc ;
}

static int counts(void)
{
    s_pdb *small = structure(3, 7), *large = structure(40, 11) ;
    s_desc d ;
    int i ;

    /* one chain longer than the others */
    strcpy(small->latoms[2 * 7 * 5].chain, "chain1") ;

    for(i = 0 ; i < 3 ; i++) {
        d = describe(small, 0, 1, 7) ;
        CHECK(d.numResChain1 == 7 && d.numResChain2 == 8) ;
        CHECK(!strcmp(d.nameChain1, "chain0") && !strcmp(d.nameChain2, "chain1")) ;
        /* the same chain names in another structure */
        d = describe(large, 1, 0, 11) ;
        CHECK(d.numResChain1 == 11 && d.numResChain2 == 11) ;
        d = describe(small, 1, 1, 7) ;
        CHECK(d.numResChain1 == 8 && d.numResChain2 == 8) ;
    }
    for(i = 0 ; i < 40 ; i++) {
        d = describe(large, i, 39 - i, 11) ;
        CHECK(d.numResChain1 == 11 && d.numResChain2 == 11) ;
    }
    return 0 ;
}

/* 500000 clusters on a chain of 100000 atoms */
static int many_clusters(void)
{
    s_pdb *pdb = structure(1, 20000) ;
    int i ;
    for(i = 0 ; i < 500000 ; i++) CHECK(describe(pdb, 0, 0, 20000).numResChain1 == 20000) ;
    return 0 ;
}

int main(int argc, char **argv)
{
    (void)argv ;
    return argc > 1 ? many_clusters() : counts() ;
}
"""


@pytest.fixture(scope="module")
def program(tmp_path_factory):
    folder = tmp_path_factory.mktemp("chain_residues")
    (folder / "check.c").write_text(PROGRAM)
    sources = [os.path.join(REPO, "src", name)
               for name in ("descriptors.c", "aa.c", "calc.c", "memhandler.c")]
    subprocess.run(["cc", "-O2", "-w", "-I", os.path.join(REPO, "headers"),
                    "-I", os.path.join(REPO, "plugins", "include"),
                    "-I", os.path.join(REPO, "plugins", "LINUXAMD64", "molfile"),  # only declarations: any platform will do
                    "-o", "check", "check.c", *sources, "-lm"],
                   cwd=str(folder), check=True, timeout=120)
    return str(folder / "check")


def test_counts_per_chain_and_structure(program):
    result = subprocess.run([program], capture_output=True, timeout=60)
    assert result.returncode == 0, result.stdout.decode()


def test_a_chain_is_counted_once(program):
    """Well under a second, against a minute or more when every cluster reads
    all the atoms. The limit only has to tell these two apart."""
    try:
        result = subprocess.run([program, "many"], capture_output=True, timeout=20)
    except subprocess.TimeoutExpired:
        pytest.fail("the residues are counted again for every cluster")
    assert result.returncode == 0, result.stdout.decode()
