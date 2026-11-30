/* mk_geod: edge graphs of triangles, tetrahedra and edge lists (each edge once, sorted, both ways the same length,
   whatever the cell order); Dijkstra on known graphs, a grid's ties (the smallest index), labels, starts, repeated
   sources, a limit, zero lengths, the floating-point fixed point against Bellman-Ford bit for bit, the sources in
   another order; fast marching exact for a plane wave on an acute lattice, within first-order error of the true
   distance from a point on a plane, a sphere and a cylinder and below Dijkstra's everywhere; the refusals; limited
   searches on one workspace against Dijkstra with the same limit on a lattice, a sphere, a cylinder and tetrahedra
   (the same vertices, the same bits, in settle order, the workspace clean after every call), starts, limits 0, at a
   distance and none, a part never reached, repeated sources, a search from every vertex of a cylinder, the settle
   order through zero lengths against one written out here on random graphs, threads with a workspace each, every
   refusal and the workspace after it, and the time against Dijkstra (printed, not checked) */
#include "../include/mk_geod.h"
#include "t.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* a triangular lattice in the plane, every angle 60 degrees: nx x ny vertices, row j at y = j sqrt 3 / 2 shifted by
   1/2 on odd rows; edge length h */
static int lattice(int nx, int ny, double h, double *V, int *T)
{
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            double *p = V + 3 * (j * nx + i);
            p[0] = h * (i + 0.5 * (j & 1)), p[1] = h * j * sqrt(3) / 2, p[2] = 0;
        }
    int nt = 0;
    for (int j = 0; j + 1 < ny; j++)
        for (int i = 0; i + 1 < nx; i++) {
            const int a = j * nx + i, b = a + 1, c = a + nx, d = c + 1;
            if (j & 1) { int *t = T + 3 * nt; t[0] = a, t[1] = d, t[2] = c, nt++; t = T + 3 * nt; t[0] = a, t[1] = b, t[2] = d, nt++; }
            else { int *t = T + 3 * nt; t[0] = a, t[1] = b, t[2] = c, nt++; t = T + 3 * nt; t[0] = b, t[1] = d, t[2] = c, nt++; }
        }
    return nt;
}
/* an icosphere of radius 1: the icosahedron's faces split in four `level` times, new points pushed out */
static int ico_mid(double *V, int *nv, int (*cache)[3], int *nc, int a, int b)
{
    const int lo = a < b ? a : b, hi = a < b ? b : a;
    for (int i = 0; i < *nc; i++)
        if (cache[i][0] == lo && cache[i][1] == hi) return cache[i][2];
    double *p = V + 3 * *nv, s = 0;
    for (int k = 0; k < 3; k++) p[k] = V[3 * a + k] + V[3 * b + k], s += p[k] * p[k];
    for (int k = 0; k < 3; k++) p[k] /= sqrt(s);
    cache[*nc][0] = lo, cache[*nc][1] = hi, cache[*nc][2] = *nv;
    ++*nc;
    return (*nv)++;
}
static int icosphere(int level, double *V, int *T, int *ntp)
{
    const double g = (1 + sqrt(5)) / 2, base[12][3] = {{-1, g, 0}, {1, g, 0}, {-1, -g, 0}, {1, -g, 0}, {0, -1, g}, {0, 1, g}, {0, -1, -g}, {0, 1, -g}, {g, 0, -1}, {g, 0, 1}, {-g, 0, -1}, {-g, 0, 1}};
    static const int f0[20][3] = {{0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8}, {3, 8, 9}, {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}};
    int nv = 12, nt = 20;
    for (int i = 0; i < 12; i++) {
        const double s = sqrt(base[i][0] * base[i][0] + base[i][1] * base[i][1] + base[i][2] * base[i][2]);
        for (int k = 0; k < 3; k++) V[3 * i + k] = base[i][k] / s;
    }
    memcpy(T, f0, sizeof f0);
    int *T2 = malloc(sizeof *T2 * 3 * 20 * (1 << (2 * level))), (*cache)[3] = malloc(sizeof *cache * 30 * (1 << (2 * level)));
    for (int l = 0; l < level; l++) {
        int nc = 0, n2 = 0;
        for (int t = 0; t < nt; t++) {
            const int a = T[3 * t], b = T[3 * t + 1], c = T[3 * t + 2];
            const int ab = ico_mid(V, &nv, cache, &nc, a, b), bc = ico_mid(V, &nv, cache, &nc, b, c), ca = ico_mid(V, &nv, cache, &nc, c, a);
            const int q[4][3] = {{a, ab, ca}, {b, bc, ab}, {c, ca, bc}, {ab, bc, ca}};
            memcpy(T2 + 3 * n2, q, sizeof q), n2 += 4;
        }
        memcpy(T, T2, sizeof *T * 3 * n2), nt = n2;
    }
    free(T2), free(cache);
    *ntp = nt;
    return nv;
}
/* a cylinder of radius R round z, nt around and nz rows, odd rows turned half a step: near-equilateral triangles */
static int cylinder(int na, int nz, double R, double *V, int *T, int *ntp)
{
    const double da = 2 * T_PI / na, dz = R * da * sqrt(3) / 2;
    for (int j = 0; j < nz; j++)
        for (int i = 0; i < na; i++) {
            const double a = da * (i + 0.5 * (j & 1));
            double *p = V + 3 * (j * na + i);
            p[0] = R * cos(a), p[1] = R * sin(a), p[2] = dz * j;
        }
    int nt = 0;
    for (int j = 0; j + 1 < nz; j++)
        for (int i = 0; i < na; i++) {
            const int a = j * na + i, b = j * na + (i + 1) % na, c = a + na, d = b + na;
            if (j & 1) { int *t = T + 3 * nt; t[0] = a, t[1] = d, t[2] = c, nt++; t = T + 3 * nt; t[0] = a, t[1] = b, t[2] = d, nt++; }
            else { int *t = T + 3 * nt; t[0] = a, t[1] = b, t[2] = c, nt++; t = T + 3 * nt; t[0] = b, t[1] = d, t[2] = c, nt++; }
        }
    *ntp = nt;
    return na * nz;
}
/* the graph's own fixed point: dist[w] <= dist[u] + len for every edge, equality along pred, pred walks reach a source */
static int fixed_point(const mk_csr *G, const double *d, const int *pred, int n)
{
    for (int u = 0; u < n; u++)
        for (int e = G->rowptr[u]; e < G->rowptr[u + 1]; e++)
            if (d[u] < INFINITY && !(d[G->col[e]] <= d[u] + G->val[e])) return 1;
    for (int v = 0; v < n; v++) {
        if (pred[v] < 0) continue;
        int ok = 0;
        for (int e = G->rowptr[pred[v]]; e < G->rowptr[pred[v] + 1]; e++)
            ok |= G->col[e] == v && d[pred[v]] + G->val[e] == d[v];
        if (!ok) return 2;
        int w = v, steps = 0;
        while (pred[w] >= 0 && steps <= n) w = pred[w], steps++;
        if (steps > n) return 3;
    }
    return 0;
}

/* tetrahedra filling a box of nx x ny x nz vertices of spacing h, six to a cell (round its main diagonal) */
static int tetbox(int nx, int ny, int nz, double h, double *V, int *T)
{
    for (int k = 0; k < nz; k++)
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) {
                double *p = V + 3 * ((k * ny + j) * nx + i);
                p[0] = h * i, p[1] = h * j, p[2] = h * k;
            }
    static const int path[6][3] = {{1, 2, 4}, {1, 4, 2}, {2, 1, 4}, {2, 4, 1}, {4, 1, 2}, {4, 2, 1}};
    int nt = 0;
    for (int k = 0; k + 1 < nz; k++)
        for (int j = 0; j + 1 < ny; j++)
            for (int i = 0; i + 1 < nx; i++)
                for (int q = 0; q < 6; q++) {
                    int c = 0, *t = T + 4 * nt++; /* corner bits: 1 x, 2 y, 4 z; each tetrahedron walks 0 to 7 */
                    t[0] = (k * ny + j) * nx + i;
                    for (int s = 0; s < 3; s++) {
                        c |= path[q][s];
                        t[s + 1] = ((k + !!(c & 4)) * ny + j + !!(c & 2)) * nx + i + !!(c & 1);
                    }
                }
    return nt;
}
/* every distance +INFINITY and every heap place -1 */
static int ws_clean(const mk_dijkstra_ws *W)
{
    for (int v = 0; v < W->n; v++)
        if (!(W->dist[v] == INFINITY) || W->pos[v] != -1) return 0;
    return 1;
}
/* mk_dijkstra_near against mk_dijkstra with the same arguments: the same count, each vertex once, each distance the
   same bits, and with ordered set the (distance, index) order; mark (zero, n) is left zero. 0 when all hold */
static int near_vs(const mk_csr *G, mk_dijkstra_ws *W, int ns, const int *src, const double *d0, double dmax, int ordered, int *v, double *d, double *dk, char *mark)
{
    const int r = mk_dijkstra(G, ns, src, d0, dmax, dk, NULL, NULL), m = mk_dijkstra_near(G, W, ns, src, d0, dmax, v, d);
    if (r < 0 || m != r) return 1;
    int bad = 0, j = 0;
    for (; j < m && !bad; j++) {
        const int x = v[j];
        if (x < 0 || x >= G->n || mark[x]) { bad = 2; break; }
        mark[x] = 1;
        if (memcmp(&d[j], &dk[x], sizeof d[j])) bad = 3;
        if (ordered && j && !(d[j - 1] < d[j] || (d[j - 1] == d[j] && v[j - 1] < x))) bad = 4;
    }
    for (int i = 0; i < j; i++)
        if (v[i] >= 0 && v[i] < G->n) mark[v[i]] = 0;
    return bad;
}
/* the settle order written out: each step the vertex of least (distance, index) not yet settled among those offered a
   distance, its out-edges then offering theirs (kept when strictly less); stops past dmax. The count, rv and rd */
static int ref_near(const mk_csr *G, int ns, const int *src, const double *d0, double dmax, int *rv, double *rd, double *dist, char *done)
{
    const int n = G->n;
    for (int v = 0; v < n; v++) dist[v] = INFINITY, done[v] = 0;
    for (int i = 0; i < ns; i++) {
        const double s = d0 ? d0[i] : 0;
        if (s < dist[src[i]]) dist[src[i]] = s;
    }
    int m = 0;
    for (;;) {
        int u = -1;
        for (int v = 0; v < n; v++)
            if (!done[v] && dist[v] < INFINITY && (u < 0 || dist[v] < dist[u])) u = v;
        if (u < 0 || dist[u] > dmax) break;
        done[u] = 1, rv[m] = u, rd[m] = dist[u], m++;
        for (int e = G->rowptr[u]; e < G->rowptr[u + 1]; e++)
            if (dist[u] + G->val[e] < dist[G->col[e]]) dist[G->col[e]] = dist[u] + G->val[e];
    }
    return m;
}
#ifdef _OPENMP
static uint64_t fnv(uint64_t h, const void *p, size_t n)
{
    for (size_t i = 0; i < n; i++) h = (h ^ ((const unsigned char *)p)[i]) * 1099511628211ULL;
    return h;
}
#endif
static double now_us(void)
{
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return 1e6 * (double)ts.tv_sec + 1e-3 * (double)ts.tv_nsec;
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
/* f run in a child process: a crash or a sanitizer's stop there fails the row, not the test */
static int kid_ok_(int (*f)(void))
{
    fflush(NULL);
    const pid_t pid = fork();
    if (pid == 0) _Exit(f() ? 0 : 1);
    if (pid < 0) return 0;
    int s = 0;
    return waitpid(pid, &s, 0) == pid && WIFEXITED(s) && WEXITSTATUS(s) == 0;
}

static int malformed_graph(void)
{
    int rp[] = {0, 1}, col = 0, src = 0;
    double val = 0, d = 37;
    mk_csr G = {1, rp, NULL, &val};
    if (mk_dijkstra(&G, 1, &src, NULL, INFINITY, &d, NULL, NULL) != -1 || d != 37) return 0;
    G.col = &col, G.val = NULL;
    return mk_dijkstra(&G, 1, &src, NULL, INFINITY, &d, NULL, NULL) == -1 && d == 37;
}
static void range_rows(void)
{
    CHECK(kid_ok_(malformed_graph), "mk_dijkstra on a graph with an edge but no col, then no val: -1 both times, dist untouched");
    int ok = 1;
    const double sizes[] = {0x1p-600, 0x1p600, 1e-200, 1e200};
    for (int i = 0; i < 4; ++i) {
        const double s = sizes[i], V[] = {0, 0, 0, s, 0, 0};
        const int C[] = {0, 1};
        mk_csr G = {0};
        const int r = mk_edge_graph(&G, 2, V, 2, 1, C);
        ok &= r == 0 && G.val && G.val[0] == s && G.val[1] == s;
        mk_csr_free(&G);
    }
    CHECK(ok, "mk_edge_graph's lengths 2^-600, 2^600, 1e-200 and 1e200 exactly (their squares past the range)");
    ok = 1;
    const double scales[] = {0x1p400, 0x1p-400, 1};
    double ratio[3];
    for (int i = 0; i < 3; ++i) {
        const double s = scales[i], V[] = {-s, 0, 0, s, 0, 0, 0, s, 0};
        const int T[] = {0, 1, 2}, src[] = {0, 1};
        double d[3];
        const int r = mk_fastmarch(3, V, 1, T, 2, src, NULL, INFINITY, d);
        ratio[i] = d[2] / s;
        ok &= r == 3 && fabs(ratio[i] - 1) < 8 * DBL_EPSILON;
    }
    CHECK(ok, "mk_fastmarch, a plane wave from two sources over one triangle at scales 2^400, 2^-400 and 1: the far corner at %.17g, %.17g, %.17g of the scale (1)", ratio[0], ratio[1], ratio[2]);
}
int main(void)
{
    /* 1. edge graphs */
    {
        const double V[12] = {0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 3};
        const int tet4[12] = {0, 1, 2, 0, 3, 1, 0, 2, 3, 1, 3, 2}, tet[4] = {0, 1, 2, 3};
        mk_csr G, H;
        int r = mk_edge_graph(&G, 4, V, 3, 4, tet4), r2 = mk_edge_graph(&H, 4, V, 4, 1, tet);
        int ok = r == 0 && r2 == 0 && G.n == 4 && G.rowptr[4] == 12 && H.rowptr[4] == 12;
        for (int v = 0; ok && v < 4; v++)
            for (int e = G.rowptr[v]; e < G.rowptr[v + 1]; e++) {
                const int w = G.col[e];
                double l = 0;
                for (int k = 0; k < 3; k++) l += (V[3 * v + k] - V[3 * w + k]) * (V[3 * v + k] - V[3 * w + k]);
                ok &= w != v && (e == G.rowptr[v] || G.col[e - 1] < w) && G.val[e] == sqrt(l) && H.col[e] == w && H.val[e] == G.val[e];
            }
        CHECK(ok && G.val[G.rowptr[1] + 2] == sqrt(10) && G.val[G.rowptr[2] + 2] == sqrt(13), "edge graph: a tetrahedron's 4 faces and the tetrahedron itself: 6 edges, 12 entries, sorted, Euclidean lengths (|13| sqrt 10)");
        mk_csr_free(&G), mk_csr_free(&H);
        /* an edge list with a repeat, a reversed repeat and a loop; a vertex in no cell */
        const int E[10] = {0, 1, 1, 0, 2, 2, 1, 2, 0, 1};
        r = mk_edge_graph(&G, 4, V, 2, 5, E);
        CHECK(r == 0 && G.rowptr[4] == 4 && G.rowptr[3] == 4 && G.rowptr[4] - G.rowptr[3] == 0 && G.col[0] == 1 && G.col[1] == 0 && G.col[2] == 2 && G.col[3] == 1,
              "edge graph: an edge list's repeats and loop dropped, an isolated vertex's row empty (%d entries)", G.rowptr[4]);
        mk_csr_free(&G);
        /* a lattice's triangles in another order: the same graph, bit for bit */
        static double L[3 * 400];
        static int T[6 * 400], T2[6 * 400];
        const int nt = lattice(20, 20, 0.1, L, T);
        for (int t = 0; t < nt; t++) {
            const int s = (t * 389) % nt;
            for (int j = 0; j < 3; j++) T2[3 * t + j] = T[3 * s + (j + t) % 3];
        }
        r = mk_edge_graph(&G, 400, L, 3, nt, T), r2 = mk_edge_graph(&H, 400, L, 3, nt, T2);
        int same = r == 0 && r2 == 0 && G.rowptr[400] == H.rowptr[400] && !memcmp(G.rowptr, H.rowptr, sizeof *G.rowptr * 401) && !memcmp(G.col, H.col, sizeof *G.col * G.rowptr[400]) && !memcmp(G.val, H.val, sizeof *G.val * G.rowptr[400]);
        /* the lattice has 3 nx ny - 2 nx - 2 ny + 1 edges */
        CHECK(same && G.rowptr[400] == 2 * (3 * 400 - 40 - 40 + 1), "edge graph: a 20 x 20 lattice's %d triangles in another order and turned: the same graph bit for bit (%d entries)", nt, G.rowptr[400]);
        mk_csr_free(&G), mk_csr_free(&H);
        const int bad[3] = {0, 1, 4};
        double Vn[12];
        memcpy(Vn, V, sizeof Vn), Vn[4] = NAN;
        CHECK(mk_edge_graph(&G, 4, V, 1, 1, tet) == -1 && mk_edge_graph(&G, 4, V, 5, 1, tet) == -1 && mk_edge_graph(&G, -1, V, 3, 1, tet) == -1 && mk_edge_graph(&G, 4, V, 3, 1, bad) == -1 &&
                  mk_edge_graph(&G, 4, Vn, 3, 1, tet) == -1 && mk_edge_graph(&G, 4, V, 3, -1, tet) == -1 && G.n == 0 && G.rowptr == NULL,
              "edge graph refused: k 1 and 5, a negative count, an index out of range, a NaN coordinate; the graph left empty");
        CHECK(mk_edge_graph(&G, 0, NULL, 3, 0, NULL) == 0 && G.n == 0, "edge graph: no vertices, no cells");
        mk_csr_free(&G);
    }
    /* 2. Dijkstra */
    {
        /* four vertices in a ring: 0-1 1, 1-2 1, 2-3 0.5, 3-0 3 */
        int rp[5] = {0, 2, 4, 6, 8}, cl[8] = {1, 3, 0, 2, 1, 3, 0, 2};
        double vl[8] = {1, 3, 1, 1, 1, 0.5, 3, 0.5}, d[4];
        int pr[4], lb[4], src0 = 0;
        mk_csr G = {4, rp, cl, vl};
        int r = mk_dijkstra(&G, 1, &src0, NULL, INFINITY, d, pr, lb);
        CHECK(r == 4 && d[0] == 0 && d[1] == 1 && d[2] == 2 && d[3] == 2.5 && pr[0] == -1 && pr[1] == 0 && pr[2] == 1 && pr[3] == 2 && lb[3] == 0,
              "a ring of four: distances 0 1 2 2.5, each reached through the one before");
        vl[0] = vl[2] = 4;
        r = mk_dijkstra(&G, 1, &src0, NULL, INFINITY, d, pr, NULL);
        CHECK(r == 4 && d[3] == 3 && pr[3] == 0, "the ring with its first edge 4 long: vertex 3 at 3, straight from the source");
        /* ties: vertex 1 at 3 both through 3 (at 1, settled first) and through 2 (at 2): the smaller index, 2; and the
           label with it when the two ways start at different sources */
        {
            /* edges (both ways): 0-3 1, 3-1 2, 0-2 2, 2-1 1 */
            int trow[8] = {0, 3, 3, 1, 0, 2, 2, 1}, tcol[8] = {3, 0, 1, 3, 2, 0, 1, 2};
            double tval[8] = {1, 1, 2, 2, 2, 2, 1, 1};
            mk_csr T;
            mk_csr_from_triplets(&T, 4, 8, trow, tcol, tval);
            double dd[4];
            int pp[4];
            r = mk_dijkstra(&T, 1, &src0, NULL, INFINITY, dd, pp, NULL);
            CHECK(r == 4 && dd[1] == 3 && pp[1] == 2 && pp[3] == 0 && pp[2] == 0, "a tie: vertex 1 at 3 through 3 (settled first) and through 2: the smaller index, 2 (got %d)", pp[1]);
            mk_csr_free(&T);
            /* two sources: 5 (place 0) reaches 1 through 3, 4 (place 1) through 2, both at 3: 1 takes 2 and source 1 */
            int urow[8] = {5, 3, 3, 1, 4, 2, 2, 1}, ucol[8] = {3, 5, 1, 3, 2, 4, 1, 2};
            mk_csr U;
            mk_csr_from_triplets(&U, 6, 8, urow, ucol, tval);
            double du[6];
            int pu[6], lu[6], s2[2] = {5, 4};
            r = mk_dijkstra(&U, 2, s2, NULL, INFINITY, du, pu, lu);
            CHECK(r == 5 && du[1] == 3 && pu[1] == 2 && lu[1] == 1 && lu[3] == 0 && lu[2] == 1 && du[0] == INFINITY && pu[0] == -1 && lu[0] == -1,
                  "two sources tied at a vertex: it takes the smaller index and that one's source (pred %d, label %d); vertex 0 unreached", pu[1], lu[1]);
            mk_csr_free(&U);
        }
        /* a 30 x 30 lattice: the graph's fixed point, against Bellman-Ford bit for bit */
        static double L[3 * 900];
        static int T[6 * 900];
        const int nt = lattice(30, 30, 0.1, L, T);
        mk_csr E;
        mk_edge_graph(&E, 900, L, 3, nt, T);
        static double dl[900], bf[900];
        static int pl[900], ll[900];
        int s3[3] = {17, 455, 812};
        double st3[3] = {0, 0.05, 0.3};
        r = mk_dijkstra(&E, 3, s3, st3, INFINITY, dl, pl, ll);
        for (int v = 0; v < 900; v++) bf[v] = INFINITY;
        for (int i = 0; i < 3; i++) bf[s3[i]] = fmin(bf[s3[i]], st3[i]);
        for (int pass = 0, changed = 1; changed && pass < 1000; pass++) {
            changed = 0;
            for (int u = 0; u < 900; u++)
                for (int e = E.rowptr[u]; e < E.rowptr[u + 1]; e++)
                    if (bf[u] + E.val[e] < bf[E.col[e]]) bf[E.col[e]] = bf[u] + E.val[e], changed = 1;
        }
        int labok = 1;
        for (int v = 0; v < 900; v++) labok &= ll[v] >= 0 && ll[v] < 3 && (pl[v] < 0 ? s3[ll[v]] == v : ll[v] == ll[pl[v]]);
        CHECK(r == 900 && !memcmp(dl, bf, sizeof dl) && fixed_point(&E, dl, pl, 900) == 0 && labok, "a 30 x 30 lattice from 3 sources with starts: Bellman-Ford's distances bit for bit, the fixed point, every label its predecessor's");
        /* the sources in another order: the same distances and paths; labels follow the places */
        int s3b[3] = {812, 17, 455}, perm[3] = {1, 2, 0};
        double st3b[3] = {0.3, 0, 0.05};
        static double d2[900];
        static int p2[900], l2[900];
        mk_dijkstra(&E, 3, s3b, st3b, INFINITY, d2, p2, l2);
        int same = !memcmp(dl, d2, sizeof dl) && !memcmp(pl, p2, sizeof pl);
        for (int v = 0; v < 900; v++) same &= perm[ll[v]] == l2[v];
        CHECK(same, "the sources in another order: the same distances and predecessors, the labels their new places");
        /* a limit: what is within 0.45 exactly as before, the rest unreached */
        static double d3[900];
        static int p3[900], l3[900];
        r = mk_dijkstra(&E, 3, s3, st3, 0.45, d3, p3, l3);
        int within = 0, cut = 1;
        for (int v = 0; v < 900; v++) {
            if (dl[v] <= 0.45) within++, cut &= d3[v] == dl[v] && p3[v] == pl[v] && l3[v] == ll[v];
            else cut &= d3[v] == INFINITY && p3[v] == -1 && l3[v] == -1;
        }
        CHECK(r == within && cut && within > 30 && within < 900, "a limit of 0.45: the %d vertices within it as without, the others unreached", within);
        /* a source listed twice: the smaller start, of equal ones the first place */
        int s4[3] = {100, 100, 200};
        double st4[3] = {0.5, 0.5, 0.1};
        mk_dijkstra(&E, 3, s4, st4, INFINITY, d3, p3, l3);
        CHECK(l3[100] == 0 && d3[100] == 0.5 && p3[100] == -1, "a source listed twice with equal starts: its first place (%d)", l3[100]);
        st4[1] = 0.25;
        mk_dijkstra(&E, 3, s4, st4, INFINITY, d3, p3, l3);
        CHECK(l3[100] == 1 && d3[100] == 0.25, "a source listed twice: the smaller start (%d, %g)", l3[100], d3[100]);
        /* refusals */
        double keep = E.val[5];
        E.val[5] = -1e-300;
        const int n1 = mk_dijkstra(&E, 1, s3, NULL, INFINITY, d3, NULL, NULL);
        E.val[5] = NAN;
        const int n2 = mk_dijkstra(&E, 1, s3, NULL, INFINITY, d3, NULL, NULL);
        E.val[5] = INFINITY;
        const int n3 = mk_dijkstra(&E, 1, s3, NULL, INFINITY, d3, NULL, NULL);
        E.val[5] = keep;
        int sbad = 900;
        double nanst = NAN;
        d3[0] = 7;
        CHECK(n1 == -1 && n2 == -1 && n3 == -1 && mk_dijkstra(&E, 1, &sbad, NULL, INFINITY, d3, NULL, NULL) == -1 && mk_dijkstra(&E, 1, s3, &nanst, INFINITY, d3, NULL, NULL) == -1 &&
                  mk_dijkstra(&E, 1, s3, NULL, NAN, d3, NULL, NULL) == -1 && mk_dijkstra(&E, -1, s3, NULL, INFINITY, d3, NULL, NULL) == -1 && d3[0] == 7,
              "refused: a negative, a NaN and an infinite length, a source out of range, a NaN start, a NaN limit, a negative count; dist untouched");
        CHECK(mk_dijkstra(&E, 0, NULL, NULL, INFINITY, d3, NULL, NULL) == 0 && d3[0] == INFINITY && d3[899] == INFINITY, "no sources: nothing reached");
        mk_csr_free(&E);
        /* zero lengths: a vertex and its copy, the paths still trees */
        const double Z[15] = {0, 0, 0, 1, 0, 0, 1, 0, 0, 2, 0, 0, 1, 1, 0};
        const int ZT[9] = {0, 1, 4, 2, 3, 4, 1, 2, 4};
        mk_edge_graph(&E, 5, Z, 3, 3, ZT);
        double dz[5];
        int pz[5], z0 = 0;
        r = mk_dijkstra(&E, 1, &z0, NULL, INFINITY, dz, pz, NULL);
        CHECK(r == 5 && dz[1] == 1 && dz[2] == 1 && pz[2] == 1 && pz[1] == 0 && dz[3] == 2 && fixed_point(&E, dz, pz, 5) == 0, "a zero-length edge: both ends at 1, the higher through the lower, the paths a tree");
        mk_csr_free(&E);
    }
    /* 3. fast marching */
    {
        enum { NX = 61, NY = 61 };
        static double L[3 * NX * NY], df[NX * NY], dj[NX * NY];
        static int T[6 * NX * NY], src[NX];
        const int nt = lattice(NX, NY, 0.05, L, T), nv = NX * NY;
        /* a plane wave: the first row as sources, the distance its y */
        for (int i = 0; i < NX; i++) src[i] = i;
        int r = mk_fastmarch(nv, L, nt, T, NX, src, NULL, INFINITY, df);
        mk_csr G;
        mk_edge_graph(&G, nv, L, 3, nt, T);
        mk_dijkstra(&G, NX, src, NULL, INFINITY, dj, NULL, NULL);
        double ef = 0, ej = 0;
        for (int v = 0; v < nv; v++) /* (the middle columns: the lattice's jagged sides delay the wave near them, as the true distance inside them does, and fast marching spreads that inward a little each row) */
            if (L[3 * v] >= 1.35 && L[3 * v] <= 1.65) ef = fmax(ef, fabs(df[v] - L[3 * v + 1])), ej = fmax(ej, fabs(dj[v] - L[3 * v + 1]) / fmax(L[3 * v + 1], 1e-300));
        CHECK(r == nv && ef <= 64 * 0x1p-52 * L[3 * (nv - 1) + 1], "fast marching: a plane wave on a %d-vertex lattice of 60-degree triangles exact to %.2g (Dijkstra %.1f %% long)", nv, ef, 100 * ej);
        /* a point source in the middle: the true distance its Euclidean one; fast marching first order, Dijkstra not */
        const int mid = (NY / 2) * NX + NX / 2;
        mk_fastmarch(nv, L, nt, T, 1, &mid, NULL, INFINITY, df);
        mk_dijkstra(&G, 1, &mid, NULL, INFINITY, dj, NULL, NULL);
        double mf = 0, mj = 0, sf = 0, sj = 0, below = 0;
        int cnt = 0;
        for (int v = 0; v < nv; v++) {
            const double t = hypot(L[3 * v] - L[3 * mid], L[3 * v + 1] - L[3 * mid + 1]);
            below += df[v] > dj[v];
            if (t < 5 * 0.05) continue;
            const double rf = (df[v] - t) / t, rj = (dj[v] - t) / t;
            mf = fmax(mf, fabs(rf)), mj = fmax(mj, fabs(rj)), sf += fabs(rf), sj += fabs(rj), cnt++;
        }
        CHECK(mf < 0.06 && sf / cnt < 0.02 && mj > 0.1 && sf < sj / 4 && below == 0, "fast marching from a point on the lattice: beyond 5 edges max %.2f %% mean %.2f %% off the plane distance (Dijkstra max %.1f %% mean %.1f %%), never above Dijkstra", 100 * mf, 100 * sf / cnt, 100 * mj, 100 * sj / cnt);
        mk_csr_free(&G);
        /* a sphere: the true distance the great circle's */
        int nts;
        double *S = malloc(sizeof *S * 3 * 12 * 1024 + 3000);
        int *ST = malloc(sizeof *ST * 3 * 20 * 1024);
        const int nvs = icosphere(5, S, ST, &nts);
        double *ds = malloc(sizeof *ds * nvs), *dk = malloc(sizeof *dk * nvs);
        const int s0 = 0;
        r = mk_fastmarch(nvs, S, nts, ST, 1, &s0, NULL, INFINITY, ds);
        mk_edge_graph(&G, nvs, S, 3, nts, ST);
        mk_dijkstra(&G, 1, &s0, NULL, INFINITY, dk, NULL, NULL);
        mf = mj = sf = sj = 0, cnt = 0;
        for (int v = 0; v < nvs; v++) {
            const double *p = S + 3 * v, *q = S;
            const double cx = p[1] * q[2] - p[2] * q[1], cy = p[2] * q[0] - p[0] * q[2], cz = p[0] * q[1] - p[1] * q[0];
            const double t = atan2(sqrt(cx * cx + cy * cy + cz * cz), p[0] * q[0] + p[1] * q[1] + p[2] * q[2]);
            if (t < 0.1 || t > T_PI - 0.1) continue;
            const double rf = (ds[v] - t) / t, rj = (dk[v] - t) / t;
            mf = fmax(mf, fabs(rf)), mj = fmax(mj, fabs(rj)), sf += fabs(rf), sj += fabs(rj), cnt++;
        }
        CHECK(r == nvs && mf < 0.12 && sf / cnt < 0.02 && sf < sj / 4, "fast marching on a sphere of %d vertices: max %.2f %% mean %.2f %% off the great circle (Dijkstra max %.1f %% mean %.1f %%)", nvs, 100 * mf, 100 * sf / cnt, 100 * mj, 100 * sj / cnt);
        mk_csr_free(&G);
        free(S), free(ST), free(ds), free(dk);
        /* a cylinder: the true distance the unrolled plane's */
        enum { NA = 96, NZ = 60 };
        static double C[3 * NA * NZ], dc[NA * NZ], dcj[NA * NZ];
        static int CT[6 * NA * NZ];
        int ntc;
        const int nvc = cylinder(NA, NZ, 1, C, CT, &ntc), c0 = (NZ / 2) * NA;
        mk_fastmarch(nvc, C, ntc, CT, 1, &c0, NULL, INFINITY, dc);
        mk_edge_graph(&G, nvc, C, 3, ntc, CT);
        mk_dijkstra(&G, 1, &c0, NULL, INFINITY, dcj, NULL, NULL);
        mf = mj = sf = sj = 0, cnt = 0;
        for (int v = 0; v < nvc; v++) {
            const double a = atan2(C[3 * v + 1], C[3 * v]), a0 = atan2(C[3 * c0 + 1], C[3 * c0]);
            double da = fabs(a - a0);
            if (da > T_PI) da = 2 * T_PI - da;
            const double t = hypot(da, C[3 * v + 2] - C[3 * c0 + 2]);
            if (t < 0.3 || da > T_PI - 0.3) continue; /* (away from the source and from the line opposite, where the ways meet) */
            const double rf = (dc[v] - t) / t, rj = (dcj[v] - t) / t;
            mf = fmax(mf, fabs(rf)), mj = fmax(mj, fabs(rj)), sf += fabs(rf), sj += fabs(rj), cnt++;
        }
        CHECK(mf < 0.06 && sf / cnt < 0.02 && sf < sj / 4, "fast marching on a cylinder of %d vertices: max %.2f %% mean %.2f %% off the unrolled distance (Dijkstra max %.1f %% mean %.1f %%)", nvc, 100 * mf, 100 * sf / cnt, 100 * mj, 100 * sj / cnt);
        mk_csr_free(&G);
        /* a limit and starts */
        int s2[2] = {0, nv - 1};
        double st[2] = {0.2, 0};
        static double dl[NX * NY], dn[NX * NY];
        mk_fastmarch(nv, L, nt, T, 2, s2, st, INFINITY, dn);
        r = mk_fastmarch(nv, L, nt, T, 2, s2, st, 1.0, dl);
        int within = 0, cut = 1;
        for (int v = 0; v < nv; v++) {
            if (dn[v] <= 1.0) within++, cut &= dl[v] == dn[v];
            else cut &= dl[v] == INFINITY;
        }
        CHECK(r == within && cut && dn[0] == 0.2 && dn[nv - 1] == 0 && within > 100, "fast marching with starts 0.2 and 0 and a limit of 1: the %d vertices within it as without, the rest unreached", within);
        /* refusals */
        const int tb[3] = {0, 1, nv};
        double keep = L[7];
        L[7] = NAN;
        const int q1 = mk_fastmarch(nv, L, nt, T, 1, s2, NULL, INFINITY, dl);
        L[7] = keep;
        int sb = nv;
        CHECK(q1 == -1 && mk_fastmarch(nv, L, 1, tb, 1, s2, NULL, INFINITY, dl) == -1 && mk_fastmarch(nv, L, nt, T, 1, &sb, NULL, INFINITY, dl) == -1 && mk_fastmarch(nv, L, nt, T, 1, s2, NULL, NAN, dl) == -1 &&
                  mk_fastmarch(-1, L, nt, T, 1, s2, NULL, INFINITY, dl) == -1 && mk_fastmarch(nv, L, nt, T, 1, s2, (double[1]){INFINITY}, INFINITY, dl) == -1,
              "fast marching refused: a NaN coordinate, a corner out of range, a source out of range, a NaN limit, a negative count, an infinite start");
        /* a mesh with a repeated corner and an isolated vertex */
        const double Q[15] = {0, 0, 0, 1, 0, 0, 0.5, 0.8, 0, 2, 0, 0, 5, 5, 5};
        const int QT[9] = {0, 1, 2, 1, 1, 3, 2, 1, 3};
        double dq[5];
        const int q0 = 0;
        r = mk_fastmarch(5, Q, 3, QT, 1, &q0, NULL, INFINITY, dq);
        CHECK(r == 4 && dq[1] == 1 && dq[3] == 2 && dq[4] == INFINITY, "fast marching: a triangle with a repeated corner adds its edge; an isolated vertex unreached");
    }
    /* 4. many limited searches on one workspace */
    {
        enum { NB = 20 * 20 * 20 }; /* room for the largest graph of this section but the timed tube */
        static int vv[96000], tsrc[NB];
        static double dd[96000], dk[96000], dist[NB];
        static char mark[96000], done[NB];
        mk_dijkstra_ws W;
        /* a lattice: one source from every vertex at three limits, then three sources with starts */
        static double L[3 * 900];
        static int T[6 * 900];
        const int nt = lattice(30, 30, 0.1, L, T);
        mk_csr E;
        mk_edge_graph(&E, 900, L, 3, nt, T);
        int r = mk_dijkstra_ws_init(&W, 900), bad = 0, cleanall = 1, calls = 0;
        const double lim[3] = {0.25, 0.8, INFINITY};
        for (int q = 0; q < 3; q++)
            for (int s = 0; s < 900; s += q == 2 ? 5 : 1, calls++) bad += near_vs(&E, &W, 1, &s, NULL, lim[q], 1, vv, dd, dk, mark) != 0, cleanall &= ws_clean(&W);
        CHECK(r == 0 && bad == 0 && cleanall, "near: a 30 x 30 lattice, a search from every vertex within 0.25 and 0.8 and from every fifth with no limit (%d calls on one workspace): mk_dijkstra's vertices and distances bit for bit, in (distance, index) order, the workspace clean after each (%d differ)", calls, bad);
        int s3[3] = {17, 455, 812};
        double st3[3] = {0, 0.05, 0.3};
        bad = near_vs(&E, &W, 3, s3, st3, 0.45, 1, vv, dd, dk, mark) + near_vs(&E, &W, 3, s3, st3, INFINITY, 1, vv, dd, dk, mark);
        CHECK(bad == 0 && ws_clean(&W), "near: the lattice from 3 sources with starts 0, 0.05 and 0.3, within 0.45 and with no limit: mk_dijkstra's bit for bit");
        /* starts beyond the limit, negative and repeated: a source started past dmax is not reached; of a source listed
           twice the smaller start */
        int s5[5] = {100, 200, 300, 300, 400};
        double st5[5] = {0.5, -0.2, 0.3, 0.1, 0.05};
        bad = near_vs(&E, &W, 5, s5, st5, 0.4, 1, vv, dd, dk, mark);
        int m = mk_dijkstra_near(&E, &W, 5, s5, st5, 0.4, vv, dd), has100 = 0, at300 = -1, at200 = -1;
        for (int j = 0; j < m; j++) has100 |= vv[j] == 100, at300 = vv[j] == 300 ? j : at300, at200 = vv[j] == 200 ? j : at200;
        CHECK(bad == 0 && m > 0 && !has100 && at200 == 0 && at300 >= 0 && dd[at300] == 0.1 && ws_clean(&W),
              "near: starts 0.5 (past the limit 0.4), -0.2, 0.3 and 0.1 on one vertex, 0.05: mk_dijkstra's bit for bit; the first past the limit never reached, the negative start first, the repeated source at its smaller start; the workspace clean (%d reached)", m);
        CHECK(near_vs(&E, &W, 5, s5, NULL, 0.4, 1, vv, dd, dk, mark) == 0 && mk_dijkstra_near(&E, &W, 0, NULL, NULL, 1, vv, dd) == 0 && ws_clean(&W), "near: the same sources without starts (all at 0); no sources: nothing reached");
        mk_csr_free(&E);
        /* a limit equal to a distance keeps that vertex; a limit of 0 keeps the sources at 0 and what is 0 from them;
           a part of the graph never reached */
        {
            int rp[7] = {0, 2, 4, 6, 8, 9, 10}, cl[10] = {1, 3, 0, 2, 1, 3, 0, 2, 5, 4};
            double vl[10] = {1, 3, 1, 1, 1, 0.5, 3, 0.5, 2, 2};
            mk_csr G = {6, rp, cl, vl};
            mk_dijkstra_ws W6;
            mk_dijkstra_ws_init(&W6, 6);
            int s0 = 0;
            m = mk_dijkstra_near(&G, &W6, 1, &s0, NULL, 2, vv, dd);
            const int ok2 = m == 3 && vv[0] == 0 && vv[1] == 1 && vv[2] == 2 && dd[2] == 2 && ws_clean(&W6);
            m = mk_dijkstra_near(&G, &W6, 1, &s0, NULL, INFINITY, vv, dd);
            CHECK(ok2 && m == 4 && vv[3] == 3 && dd[3] == 2.5 && ws_clean(&W6), "near: a ring of four (0 1 2 2.5) and a pair apart: a limit of 2 keeps vertex 2 at exactly 2; no limit reaches the ring's 4, never the pair");
            vl[0] = vl[2] = 0;
            int s1 = 1;
            m = mk_dijkstra_near(&G, &W6, 1, &s1, NULL, 0, vv, dd);
            CHECK(m == 2 && vv[0] == 1 && vv[1] == 0 && dd[0] == 0 && dd[1] == 0 && ws_clean(&W6), "near: a limit of 0 from vertex 1 with a zero length to 0: both reached at 0, 1 first (0 is offered its 0 when 1 settles) (%d reached)", m);
            /* through a zero length a vertex can settle after a larger index at its distance: 0 -> 2 (1), 2 -> 1 (0) */
            int rz[4] = {0, 1, 1, 2}, cz[2] = {2, 1};
            double vz[2] = {1, 0};
            mk_csr Z = {3, rz, cz, vz};
            mk_dijkstra_ws W3;
            mk_dijkstra_ws_init(&W3, 3);
            m = mk_dijkstra_near(&Z, &W3, 1, &s0, NULL, INFINITY, vv, dd);
            CHECK(m == 3 && vv[0] == 0 && vv[1] == 2 && vv[2] == 1 && dd[1] == 1 && dd[2] == 1 && ws_clean(&W3), "near: the order they settle: 1 is offered 1 by 2 only after 2 settles at 1, so 0 2 1");
            mk_dijkstra_ws_free(&W3), mk_dijkstra_ws_free(&W6);
        }
        mk_dijkstra_ws_free(&W);
        /* a sphere, a cylinder (a search from every one of its vertices), tetrahedra */
        {
            int nts;
            double *S = malloc(sizeof *S * 3 * 2562);
            int *ST = malloc(sizeof *ST * 3 * 20 * 256);
            const int nvs = icosphere(4, S, ST, &nts);
            mk_csr Gs;
            mk_edge_graph(&Gs, nvs, S, 3, nts, ST);
            r = mk_dijkstra_ws_init(&W, nvs), bad = 0, cleanall = 1, calls = 0;
            long reached = 0;
            for (int s = 0; s < nvs; s += 3, calls++) {
                bad += near_vs(&Gs, &W, 1, &s, NULL, 0.4, 1, vv, dd, dk, mark) != 0, cleanall &= ws_clean(&W);
                reached += mk_dijkstra_near(&Gs, &W, 1, &s, NULL, 0.4, vv, NULL);
            }
            int s4[4] = {0, 7, 900, 2561};
            double st4[4] = {0.1, 0, 0.6, 0.2};
            bad += near_vs(&Gs, &W, 4, s4, st4, 1.2, 1, vv, dd, dk, mark) != 0;
            CHECK(r == 0 && bad == 0 && cleanall, "near: a sphere of %d vertices, %d searches within 0.4 (%.1f reached each) and 4 sources with starts within 1.2: mk_dijkstra's bit for bit, in order (%d differ)", nvs, calls, (double)reached / calls, bad);
            mk_dijkstra_ws_free(&W), mk_csr_free(&Gs), free(S), free(ST);
            enum { NA = 48, NZ = 40 };
            static double C[3 * NA * NZ];
            static int CT[6 * NA * NZ];
            int ntc;
            const int nvc = cylinder(NA, NZ, 1, C, CT, &ntc);
            mk_csr Gc;
            mk_edge_graph(&Gc, nvc, C, 3, ntc, CT);
            r = mk_dijkstra_ws_init(&W, nvc), bad = 0, cleanall = 1, reached = 0;
            for (int s = 0; s < nvc; s++) {
                bad += near_vs(&Gc, &W, 1, &s, NULL, 0.5, 1, vv, dd, dk, mark) != 0;
                if (s % 97 == 0) cleanall &= ws_clean(&W);
            }
            for (int s = 0; s < nvc; s++) reached += mk_dijkstra_near(&Gc, &W, 1, &s, NULL, 0.5, vv, dd);
            cleanall &= ws_clean(&W);
            CHECK(r == 0 && bad == 0 && cleanall, "near: a cylinder of %d vertices, a search within 0.5 from every vertex twice over on one workspace (%.1f reached each): mk_dijkstra's bit for bit, in order, the workspace clean (%d differ)", nvc, (double)reached / nvc, bad);
#ifdef _OPENMP
            /* threads, a workspace each, the graph shared: the same results as one thread */
            {
                uint64_t *h1 = malloc(sizeof *h1 * nvc), *h4 = malloc(sizeof *h4 * nvc);
                for (int s = 0; s < nvc; s++) {
                    const int k = mk_dijkstra_near(&Gc, &W, 1, &s, NULL, 0.5, vv, dd);
                    h1[s] = fnv(fnv(fnv(14695981039346656037ULL, &k, sizeof k), vv, sizeof *vv * (k > 0 ? k : 0)), dd, sizeof *dd * (k > 0 ? k : 0));
                }
                int fails = 0;
#pragma omp parallel num_threads(4) reduction(+ : fails)
                {
                    mk_dijkstra_ws Wt;
                    int *vt = malloc(sizeof *vt * nvc);
                    double *dt = malloc(sizeof *dt * nvc);
                    fails += mk_dijkstra_ws_init(&Wt, nvc) != 0 || !vt || !dt;
#pragma omp for schedule(dynamic, 16)
                    for (int s = 0; s < nvc; s++) {
                        const int k = mk_dijkstra_near(&Gc, &Wt, 1, &s, NULL, 0.5, vt, dt);
                        h4[s] = fnv(fnv(fnv(14695981039346656037ULL, &k, sizeof k), vt, sizeof *vt * (k > 0 ? k : 0)), dt, sizeof *dt * (k > 0 ? k : 0));
                    }
                    fails += !ws_clean(&Wt);
                    mk_dijkstra_ws_free(&Wt), free(vt), free(dt);
                }
                CHECK(fails == 0 && !memcmp(h1, h4, sizeof *h1 * nvc), "near with -fopenmp: the cylinder's %d searches on 4 threads, a workspace each and the graph shared: the same counts, vertices and bits as on one", nvc);
                free(h1), free(h4);
            }
#endif
            mk_dijkstra_ws_free(&W), mk_csr_free(&Gc);
            static double B[3 * NB];
            static int BT[4 * 6 * NB];
            const int ntb = tetbox(20, 20, 20, 0.05, B, BT);
            mk_csr Gb;
            mk_edge_graph(&Gb, NB, B, 4, ntb, BT);
            r = mk_dijkstra_ws_init(&W, NB), bad = 0, cleanall = 1, reached = 0, calls = 0;
            for (int s = 0; s < NB; s += 31, calls++) {
                bad += near_vs(&Gb, &W, 1, &s, NULL, 0.2, 1, vv, dd, dk, mark) != 0, cleanall &= ws_clean(&W);
                reached += mk_dijkstra_near(&Gb, &W, 1, &s, NULL, 0.2, vv, NULL);
            }
            CHECK(r == 0 && bad == 0 && cleanall, "near: %d tetrahedra on a 20^3 box, %d searches within 0.2 (%.1f reached each): mk_dijkstra's bit for bit, in order (%d differ)", ntb, calls, (double)reached / calls, bad);
            mk_dijkstra_ws_free(&W), mk_csr_free(&Gb);
        }
        /* random graphs, one way and two, lengths of whole quarters with zeros (ties everywhere): the order they
           settle and their distances against ref_near's, and mk_dijkstra's distances */
        {
            int rows[NB], cols[NB];
            double vals[NB], rd[NB];
            int rv[NB], graphs = 0;
            bad = 0, cleanall = 1;
            for (int g = 0; g < 3000; g++) {
                const int n = 2 + g % 29, ne = (int)((0.5 * (t_rand() + 1)) * 4 * n);
                for (int e = 0; e < ne; e++) {
                    rows[e] = (int)((0.5 * (t_rand() + 1)) * n) % n, cols[e] = (int)((0.5 * (t_rand() + 1)) * n) % n;
                    vals[e] = 0.25 * (int)((0.5 * (t_rand() + 1)) * 6); /* 0 to 1.25: a sixth of them 0 */
                }
                mk_csr G;
                if (mk_csr_from_triplets(&G, n, ne, rows, cols, vals)) continue; /* (repeated pairs summed) */
                mk_dijkstra_ws_init(&W, n);
                const int ns = 1 + g % 3;
                double st[3];
                for (int i = 0; i < ns; i++) tsrc[i] = (int)((0.5 * (t_rand() + 1)) * n) % n, st[i] = 0.25 * (int)((0.5 * (t_rand() + 1)) * 4);
                const double dm = g % 4 == 0 ? INFINITY : 0.25 * (g % 9);
                const int k = ref_near(&G, ns, tsrc, st, dm, rv, rd, dist, done);
                m = mk_dijkstra_near(&G, &W, ns, tsrc, st, dm, vv, dd);
                int b = m != k;
                for (int j = 0; !b && j < m; j++) b |= vv[j] != rv[j] || memcmp(&dd[j], &rd[j], sizeof dd[j]);
                b |= near_vs(&G, &W, ns, tsrc, st, dm, 0, vv, dd, dk, mark) != 0;
                bad += b, cleanall &= ws_clean(&W), graphs++;
                mk_dijkstra_ws_free(&W), mk_csr_free(&G);
            }
            CHECK(bad == 0 && cleanall && graphs > 2900, "near: %d random graphs of 2 to 30 vertices, lengths in quarters with zeros, 1 to 3 sources with starts, limits 0 to 2 and none: the settle order and distances of one written out here, mk_dijkstra's distances (%d differ)", graphs, bad);
        }
        /* refusals, before the search: v and d untouched, the workspace clean */
        {
            static double L2[3 * 900];
            static int T2[6 * 900];
            const int nt2 = lattice(30, 30, 0.1, L2, T2);
            mk_csr G;
            mk_edge_graph(&G, 900, L2, 3, nt2, T2);
            mk_dijkstra_ws W1, W2, Wm;
            mk_dijkstra_ws_init(&W, 900), mk_dijkstra_ws_init(&W1, 901), mk_dijkstra_ws_init(&W2, 899);
            int s = 5, sb = 900, sn = -1;
            double nanv = NAN, infv = INFINITY;
            vv[0] = 7, dd[0] = 7;
            const int nw = mk_dijkstra_near(&G, &W1, 1, &s, NULL, 1, vv, dd), nw2 = mk_dijkstra_near(&G, &W2, 1, &s, NULL, 1, vv, dd);
            CHECK(nw == -1 && nw2 == -1 && vv[0] == 7 && dd[0] == 7 && ws_clean(&W1) && ws_clean(&W2), "near refused: a workspace made for 901 vertices and one for 899 on a graph of 900; v and d untouched");
            const int q[10] = {mk_dijkstra_near(NULL, &W, 1, &s, NULL, 1, vv, dd), mk_dijkstra_near(&G, NULL, 1, &s, NULL, 1, vv, dd), mk_dijkstra_near(&G, &W, -1, &s, NULL, 1, vv, dd),
                               mk_dijkstra_near(&G, &W, 1, NULL, NULL, 1, vv, dd), mk_dijkstra_near(&G, &W, 1, &sb, NULL, 1, vv, dd), mk_dijkstra_near(&G, &W, 1, &sn, NULL, 1, vv, dd),
                               mk_dijkstra_near(&G, &W, 1, &s, &nanv, 1, vv, dd), mk_dijkstra_near(&G, &W, 1, &s, &infv, 1, vv, dd), mk_dijkstra_near(&G, &W, 1, &s, NULL, NAN, vv, dd),
                               mk_dijkstra_near(&G, &W, 1, &s, NULL, 1, NULL, dd)};
            int all = 1;
            for (int i = 0; i < 10; i++) all &= q[i] == -1;
            G.rowptr[0] = 1;
            all &= mk_dijkstra_near(&G, &W, 1, &s, NULL, 1, vv, dd) == -1;
            G.rowptr[0] = 0;
            CHECK(all && vv[0] == 7 && dd[0] == 7 && ws_clean(&W), "near refused: no graph, no workspace, a negative count, no sources, a source past the end and before it, a NaN and an infinite start, a NaN limit, no v, a first row not at 0; v and d untouched");
            /* met while searching: a negative, a NaN and an infinite length, a column past the end and before it, a row
               that runs backwards and one past the last entry; each refused, the workspace clean after */
            const int e0 = G.rowptr[s] + 1, c0 = G.col[e0];
            const double l0 = G.val[e0];
            int got[7];
            G.val[e0] = -1e-300, got[0] = mk_dijkstra_near(&G, &W, 1, &s, NULL, 1, vv, dd);
            const int c1 = ws_clean(&W);
            G.val[e0] = NAN, got[1] = mk_dijkstra_near(&G, &W, 1, &s, NULL, 1, vv, dd);
            const int c2 = ws_clean(&W);
            G.val[e0] = INFINITY, got[2] = mk_dijkstra_near(&G, &W, 1, &s, NULL, INFINITY, vv, dd);
            const int c3 = ws_clean(&W);
            G.val[e0] = l0, G.col[e0] = 900, got[3] = mk_dijkstra_near(&G, &W, 1, &s, NULL, 1, vv, dd);
            const int c4 = ws_clean(&W);
            G.col[e0] = -1, got[4] = mk_dijkstra_near(&G, &W, 1, &s, NULL, 1, vv, dd);
            const int c5 = ws_clean(&W);
            G.col[e0] = c0;
            /* the far vertex's row (settled a step or more in) backwards: its start moved past its end */
            const int far = G.col[G.rowptr[s]], keep = G.rowptr[far];
            G.rowptr[far] = G.rowptr[far + 1] + 1, got[5] = mk_dijkstra_near(&G, &W, 1, &s, NULL, 1, vv, dd);
            const int c6 = ws_clean(&W);
            G.rowptr[far] = keep;
            CHECK(got[0] == -1 && c1, "near refused: a negative length (-1e-300) met in the source's row; the workspace clean");
            CHECK(got[1] == -1 && c2, "near refused: a NaN length met; the workspace clean");
            CHECK(got[2] == -1 && c3 && got[3] == -1 && c4 && got[4] == -1 && c5, "near refused: an infinite length, a column past the end and one before it, each met; the workspace clean");
            CHECK(got[5] == -1 && c6, "near refused: a row met that runs backwards; the workspace clean");
            /* a row past the last entry, inside arrays longer than the graph says (so a reader that misses it stays in
               memory): the last row's end raised past rowptr[n] */
            {
                int rq[4] = {0, 1, 2, 2}, cq[4] = {1, 2, 0, 0};
                double vq[4] = {1, 1, 1, 1};
                mk_csr Q = {3, rq, cq, vq};
                mk_dijkstra_ws W3;
                mk_dijkstra_ws_init(&W3, 3);
                int z = 0;
                const int ok0 = mk_dijkstra_near(&Q, &W3, 1, &z, NULL, INFINITY, vv, dd) == 3;
                rq[2] = 4, rq[3] = 3; /* row 1 now [1, 4): past the 3 entries rowptr[3] gives */
                const int g7 = mk_dijkstra_near(&Q, &W3, 1, &z, NULL, INFINITY, vv, dd);
                CHECK(ok0 && g7 == -1 && ws_clean(&W3), "near refused: a row met that runs past the graph's last entry; the workspace clean");
                mk_dijkstra_ws_free(&W3);
            }
            /* a bad length the search never reads is not looked at: a NaN past the limit */
            {
                const int ef = G.rowptr[899];
                const double lk = G.val[ef];
                G.val[ef] = NAN;
                int s0 = 0;
                const int k1 = mk_dijkstra_near(&G, &W, 1, &s0, NULL, 0.35, vv, dd), k0 = mk_dijkstra(&G, 1, &s0, NULL, 0.35, dk, NULL, NULL);
                G.val[ef] = lk;
                const int k2 = mk_dijkstra(&G, 1, &s0, NULL, 0.35, dk, NULL, NULL);
                int same = k1 == k2;
                for (int j = 0; same && j < k1; j++) same = !memcmp(&dd[j], &dk[vv[j]], sizeof dd[j]);
                CHECK(k0 == -1 && k1 > 0 && same && ws_clean(&W), "near: a NaN length in a row past the limit is never read: %d reached as without it (mk_dijkstra refuses the whole graph)", k1);
            }
            Wm.n = 5, Wm.dist = NULL, Wm.pos = Wm.heap = NULL;
            const int i1 = mk_dijkstra_ws_init(&Wm, -1), i2 = mk_dijkstra_ws_init(NULL, 4), e1 = Wm.n == 0 && Wm.dist == NULL;
            mk_dijkstra_ws_free(&Wm), mk_dijkstra_ws_free(&Wm), mk_dijkstra_ws_free(NULL);
            mk_dijkstra_ws E0;
            const int i3 = mk_dijkstra_ws_init(&E0, 0);
            mk_csr G0 = {0, NULL, NULL, NULL};
            CHECK(i1 == -1 && i2 == -1 && e1 && i3 == 0 && mk_dijkstra_near(&G0, &E0, 0, NULL, NULL, 1, NULL, NULL) == 0 && mk_dijkstra_near(&G0, &E0, 1, &s, NULL, 1, vv, dd) == -1,
                  "near: a workspace refused for a negative count and none, left empty, freed twice; an empty graph's call with no sources 0, with one -1");
            mk_dijkstra_ws_free(&E0), mk_dijkstra_ws_free(&W), mk_dijkstra_ws_free(&W1), mk_dijkstra_ws_free(&W2), mk_csr_free(&G);
        }
        /* the time against mk_dijkstra with the same limit: a tube of 96,000 vertices, searches within 0.5 */
        {
            const int na = 64, nz = 1500, n = na * nz;
            double *C = malloc(sizeof *C * 3 * n);
            int *CT = malloc(sizeof *CT * 6 * n), ntc;
            cylinder(na, nz, 1, C, CT, &ntc);
            mk_csr G;
            mk_edge_graph(&G, n, C, 3, ntc, CT);
            mk_dijkstra_ws_init(&W, n);
            double tn = 0, tk = 0;
            long reached = 0;
            int ns = 0;
            bad = 0;
            for (int s = 0; s < n; s += 997, ns++) {
                double t0 = now_us();
                m = mk_dijkstra_near(&G, &W, 1, &s, NULL, 0.5, vv, dd);
                tn += now_us() - t0, t0 = now_us();
                const int k = mk_dijkstra(&G, 1, &s, NULL, 0.5, dk, NULL, NULL);
                tk += now_us() - t0;
                bad += m != k;
                for (int j = 0; j < m && j < k; j++) bad += memcmp(&dd[j], &dk[vv[j]], sizeof dd[j]) != 0;
                reached += m;
            }
            CHECK(bad == 0 && ws_clean(&W), "near: %d searches within 0.5 on a tube of %d vertices (%.1f reached each): %.2f us a search against mk_dijkstra's %.0f us (%.0fx; the time not checked)", ns, n, (double)reached / ns, tn / ns, tk / ns, tk / tn);
            mk_dijkstra_ws_free(&W), mk_csr_free(&G), free(C), free(CT);
        }
    }
    range_rows();
    return wrong;
}
