/* Disk topology from indices alone: torn and pinched fans, an annulus, a Mobius strip, a closed sphere
   and a torus with one triangle removed. Exhaust allocation failures while a previous disk is live. */
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

static size_t requests, refuse_at, live;
static void *test_malloc(size_t n)
{
    if (++requests == refuse_at) return NULL;
    void *p = malloc(n);
    if (p) live++;
    return p;
}
static void *test_calloc(size_t n, size_t width)
{
    if (++requests == refuse_at) return NULL;
    void *p = calloc(n, width);
    if (p) live++;
    return p;
}
static void test_free(void *p)
{
    if (p) live--;
    free(p);
}
#define malloc test_malloc
#define calloc test_calloc
#define free test_free
#include "../include/mk_flat_topo.h"
#undef malloc
#undef calloc
#undef free
#include "t.h"

static int same_state(const mk_flat_topo_ *a, const mk_flat_topo_ *b)
{
    return a->tri == b->tri && a->twin == b->twin && a->order == b->order &&
           a->boundary == b->boundary && a->nb == b->nb;
}

static int refused(mk_flat_topo_ *s, int nv, int nf, const int *tri, int reason)
{
    const mk_flat_topo_ saved = *s;
    const size_t before = live;
    return mk_flat_topology_(nv, nf, tri, s) == reason && same_state(s, &saved) && live == before;
}

static void disk(void)
{
    const int tri[] = {4,0,1, 4,2,3, 4,2,1, 4,0,3};
    const int consistent[] = {4,0,1, 4,2,3, 4,1,2, 4,3,0};
    const int boundary[] = {0,1,2,3}, reversed[] = {0,3,2,1};
    mk_flat_topo_ s = {0};
    int rc = mk_flat_topology_(5, 4, tri, &s);
    int pairs = rc == MK_FLAT_OK;
    for (int h = 0; pairs && h < 12; h++) {
        const int q = s.twin[h];
        const int a = s.tri[h], b = s.tri[3 * (h / 3) + (h % 3 + 1) % 3];
        if (q < 0) pairs &= a < 4 && b < 4;
        else pairs &= q < 12 && s.twin[q] == h && s.tri[q] == b &&
                      s.tri[3 * (q / 3) + (q % 3 + 1) % 3] == a;
    }
    CHECK(pairs && !memcmp(s.tri, consistent, sizeof consistent),
          "mixed windings are repaired and each interior halfedge points to its reverse");
    CHECK(rc == MK_FLAT_OK && s.order[0] == 0 && s.order[3] == 1 &&
          ((s.order[1] == 2 && s.order[2] == 3) || (s.order[1] == 3 && s.order[2] == 2)),
          "faces visit both neighbors of the first before the opposite face");
    int rims = rc == MK_FLAT_OK && s.nb == 4 && !memcmp(s.boundary, boundary, sizeof boundary);
    int back[12];
    for (int f = 0; f < 4; f++) {
        back[3 * f] = tri[3 * f];
        back[3 * f + 1] = tri[3 * f + 2];
        back[3 * f + 2] = tri[3 * f + 1];
    }
    rc = mk_flat_topology_(5, 4, back, &s);
    CHECK(rims && rc == MK_FLAT_OK && s.nb == 4 && !memcmp(s.boundary, reversed, sizeof reversed),
          "the rim starts at its smallest index and reverses when the face winding reverses");
    mk_flat_topo_free_(&s);
}

static void band(int *tri, int n, int twist)
{
    for (int i = 0; i < n; i++) {
        const int a = 2 * i, b = a + 1, next = 2 * ((i + 1) % n);
        const int c = next + (twist && i == n - 1), d = next + !(twist && i == n - 1);
        const int pair[6] = {a,c,d, a,d,b};
        memcpy(tri + 6 * i, pair, sizeof pair);
    }
}

static int pinched(int tri[108])
{
    int n = 0;
    for (int y = 0; y < 3; y++) {
        for (int x = 0; x < 6; x++) {
            const int a = 7 * y + x;
            const int pair[6] = {a,a+1,a+8, a,a+8,a+7};
            for (int k = 0; k < 6; k++) {
                const int v = pair[k];
                tri[n++] = v == 19 ? 8 : v - (v > 19);
            }
        }
    }
    return n / 3;
}

static int punctured_torus(int tri[93])
{
    int n = 0;
    for (int y = 0; y < 4; y++) {
        for (int x = 0; x < 4; x++) {
            const int a = 4 * y + x, b = 4 * y + (x+1)%4;
            const int c = 4 * ((y+1)%4) + x, d = 4 * ((y+1)%4) + (x+1)%4;
            const int pair[6] = {a,b,d, a,d,c};
            for (int k = (x == 0 && y == 0 ? 3 : 0); k < 6; k++) tri[n++] = pair[k];
        }
    }
    return n / 3;
}

static void refusals(void)
{
    const int one[] = {0,1,2}, repeated[] = {0,1,1}, low[] = {-1,1,2}, past[] = {3,1,2};
    const int quad[] = {0,1,2, 0,2,3};
    const int crowded[] = {0,1,2, 1,0,3, 0,1,4}, duplicate[] = {0,1,2, 1,2,0};
    const int bow[] = {0,1,2, 0,3,4}, apart[] = {0,1,2, 3,4,5};
    const int sphere[] = {0,2,1, 0,1,3, 1,2,3, 2,0,3};
    int pin[108], strip[30], torus[93];
    mk_flat_topo_ s = {0};
    const int made = mk_flat_topology_(3, 1, one, &s) == MK_FLAT_OK;
    CHECK(made && refused(&s, 3, 1, NULL, MK_FLAT_ARGUMENT) && refused(&s, 2, 1, one, MK_FLAT_ARGUMENT) &&
          refused(&s, 3, 0, one, MK_FLAT_ARGUMENT) && refused(&s, 3, INT_MAX / 3 + 1, one, MK_FLAT_RANGE) &&
          mk_flat_topology_(3, 1, one, NULL) == MK_FLAT_ARGUMENT && refused(&s, 3, 1, low, MK_FLAT_ARGUMENT) &&
          refused(&s, 3, 1, past, MK_FLAT_ARGUMENT) && refused(&s, 3, 1, repeated, MK_FLAT_DEGENERATE),
          "invalid counts, storage, indices and repeated corners preserve the previous topology");
    CHECK(refused(&s, 5, 2, quad, MK_FLAT_ARGUMENT), "an isolated input vertex is refused");
    CHECK(refused(&s, 5, 3, crowded, MK_FLAT_NONMANIFOLD), "three faces at one edge are nonmanifold");
    CHECK(refused(&s, 3, 2, duplicate, MK_FLAT_NONMANIFOLD), "a repeated triangle is refused in cyclic order");
    const int np = pinched(pin);
    CHECK(refused(&s, 5, 2, bow, MK_FLAT_NONMANIFOLD) && refused(&s, 27, np, pin, MK_FLAT_NONMANIFOLD),
          "both a boundary bow tie and two interior fans at one vertex are nonmanifold");
    CHECK(refused(&s, 6, 2, apart, MK_FLAT_DISCONNECTED), "two separate disks are disconnected");
    band(strip, 5, 1);
    CHECK(refused(&s, 10, 10, strip, MK_FLAT_NONORIENTABLE), "a Mobius strip has inconsistent orientation");
    CHECK(refused(&s, 4, 4, sphere, MK_FLAT_CLOSED) && strstr(mk_flat_reason(MK_FLAT_CLOSED), "closed"),
          "a tetrahedral sphere is closed");
    band(strip, 5, 0);
    CHECK(refused(&s, 10, 10, strip, MK_FLAT_BOUNDARY) && strstr(mk_flat_reason(MK_FLAT_BOUNDARY), "several"),
          "an annulus has two boundary loops");
    const int nt = punctured_torus(torus);
    CHECK(refused(&s, 16, nt, torus, MK_FLAT_GENUS) && strstr(mk_flat_reason(MK_FLAT_GENUS), "handle"),
          "a torus with one triangle removed has one rim and a handle");
    mk_flat_topo_free_(&s);
}

static void allocs(void)
{
    const int tri[] = {0,1,2};
    mk_flat_topo_ s = {0};
    requests = 0;
    int ok = mk_flat_topology_(3, 1, tri, &s) == MK_FLAT_OK;
    const size_t n = requests;
    for (size_t at = 1; at <= n; at++) {
        requests = 0;
        refuse_at = at;
        ok &= refused(&s, 3, 1, tri, MK_FLAT_MEMORY);
    }
    refuse_at = 0;
    ok &= mk_flat_topology_(3, 1, tri, &s) == MK_FLAT_OK;
    mk_flat_topo_free_(&s);
    mk_flat_topo_free_(&s);
    CHECK(ok && n > 0 && live == 0 && !s.nb && !s.tri && !s.twin && !s.order && !s.boundary,
          "every allocation can fail with the previous disk intact and all storage released");
}

int main(void)
{
    disk();
    refusals();
    allocs();
    return wrong;
}
