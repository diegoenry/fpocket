"""Each my_free() searched the list of every block allocated so far, so the
time to release memory grew with the square of the number of blocks: on a
structure of 100000 atoms, about a fifth of the run.

The tests compile a small program with src/memhandler.c alone."""
import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

pytestmark = pytest.mark.skipif(shutil.which("cc") is None, reason="no C compiler named cc")

PROGRAM = r"""
#include "memhandler.h"

int get_number_of_objects_in_memory(void) ;

#define CHECK(cond) if(!(cond)) { printf("line %d: %s\n", __LINE__, #cond) ; return 1 ; }

static int count(void) { return get_number_of_objects_in_memory() ; }

/* The blocks are released in the order they were allocated in, or the reverse */
static int many(int n, int reverse)
{
    void **blocks = malloc(n * sizeof(void *)) ;
    int i ;
    for(i = 0 ; i < n ; i++) blocks[i] = my_malloc(16) ;
    CHECK(count() == n) ;
    for(i = 0 ; i < n ; i++) my_free(blocks[reverse ? n - 1 - i : i]) ;
    CHECK(count() == 0) ;
    free(blocks) ;
    return 0 ;
}

static int bookkeeping(void)
{
    enum { N = 5000 } ;
    int *blocks[N] ;
    int i ;

    CHECK(count() == 0) ;
    my_free(NULL) ;
    for(i = 0 ; i < N ; i++) {
        blocks[i] = i % 2 ? my_malloc(sizeof(int)) : my_calloc(1, sizeof(int)) ;
        *blocks[i] = i ;
    }
    CHECK(count() == N) ;

    /* a block that moves is still counted once, and keeps its content */
    for(i = 0 ; i < N ; i += 5) {
        blocks[i] = my_realloc(blocks[i], 4096) ;
        CHECK(*blocks[i] == i) ;
    }
    CHECK(count() == N) ;

    for(i = 0 ; i < N ; i += 3) my_free(blocks[i]) ;
    CHECK(count() == N - (N + 2) / 3) ;
    for(i = 0 ; i < N ; i++) if(i % 3) CHECK(*blocks[i] == i) ;

    /* a block of plain malloc is released, and changes nothing else */
    int before = count() ;
    my_free(malloc(8)) ;
    CHECK(count() == before) ;

    /* everything left is released, and the handler can be used again */
    free_all() ;
    CHECK(count() == 0) ;
    free_all() ;
    my_free(my_malloc(8)) ;
    CHECK(count() == 0) ;
    return 0 ;
}

int main(int argc, char **argv)
{
    if(argc > 1) return many(atoi(argv[1]), 0) || many(atoi(argv[1]), 1) ;
    return bookkeeping() ;
}
"""


@pytest.fixture(scope="module")
def program(tmp_path_factory):
    folder = tmp_path_factory.mktemp("memory_release")
    (folder / "check.c").write_text(PROGRAM)
    subprocess.run(["cc", "-O2", "-I", os.path.join(REPO, "headers"), "-o", "check", "check.c",
                    os.path.join(REPO, "src", "memhandler.c")],
                   cwd=str(folder), check=True, timeout=120)
    return str(folder / "check")


def test_blocks_are_tracked_until_released(program):
    result = subprocess.run([program], capture_output=True, timeout=60)
    assert result.returncode == 0, result.stdout.decode()


def test_many_blocks_are_released_quickly(program):
    """300000 blocks: well under a second, against minutes when each release
    searches them all. The limit only has to tell these two apart."""
    try:
        result = subprocess.run([program, "300000"], capture_output=True, timeout=20)
    except subprocess.TimeoutExpired:
        pytest.fail("releasing 300000 blocks takes more than 20 s")
    assert result.returncode == 0, result.stdout.decode()
