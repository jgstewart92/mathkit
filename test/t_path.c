/* mk_path.h: the least costs against Dijkstra written out here (every cell scanned for the least, integer costs of
   2^-24 summed exactly), with walls only, with corners cut, with cost factors, with a walker's radius and the soft
   cost, each path checked step by step (walked cells, the corner rule, its cost again); the clearance and the factors
   against brute force; a door narrower than the walker refused and passed by a smaller one, a blocked door, a squeeze
   between two walls, corridors one cell wide; the tie rule worked by hand and the same path at any order of the
   neighbours; the waypoints' segments against an exact test of every cell they meet, their length and cost against
   the path's, their cost against sampling; the middle of a corridor under the soft cost; a start and a goal in the
   margin, and a narrow door the backing out must not pass; the back-out along every branch of equal d2: a goal whose
   two branches tie and its mirror image, a start freed by a diagonal branch where the orthogonal one ends in a local
   maximum, a cone of branches along a long wall, a start in a narrow door reaching both rooms, a corridor with no
   rising way out; every grid of at most 12 cells against its mirror image; random grids and rooms with an end in the
   margin against the back-out written out here, a heap Dijkstra over its cells, and their mirror images; the
   refusals; the bytes recorded for this version; the time on 1024 x 1024 grids, checked against a heap Dijkstra
   written out here; and the time of the back-out there. */
#include "../include/mk_path.h"
#include "t.h"
#include <stdint.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static double now_ms(void)
{
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return 1e3 * (double)ts.tv_sec + 1e-6 * (double)ts.tv_nsec;
}
static double u01(void) { return 0.5 * (t_rand() + 1); }

/* a half-step's cost in units of 2^-24: half the step's length times the cell's factor, rounded */
static long long half(double f, int diag) { return (long long)floor((diag ? sqrt(2.0) / 2 : 0.5) * f * 16777216.0 + 0.5); }

/* a grid and what the test knows of it: walls, the brute-force squared distances, the walked cells, the factors */
typedef struct {
    int nx, ny;
    unsigned char *wall, *ok;
    long long *d2; /* -1: no wall in the grid */
    double *fac, *cost;
    double r, band, soft;
    int cut;
} grid;

static void grid_alloc(grid *G, int nx, int ny)
{
    memset(G, 0, sizeof *G);
    G->nx = nx, G->ny = ny;
    const size_t N = (size_t)nx * ny;
    G->wall = calloc(N, 1), G->ok = calloc(N, 1), G->d2 = malloc(N * sizeof *G->d2), G->fac = malloc(N * sizeof *G->fac);
}
static void grid_free(grid *G) { free(G->wall), free(G->ok), free(G->d2), free(G->fac), free(G->cost); }

/* the brute-force clearance, walked cells and factors for radius r, soft band (in radii) and soft cost (the header's
   rules as its top comment states them) */
static void grid_know(grid *G, double r, double band, double soft, int cut)
{
    const int nx = G->nx, ny = G->ny;
    G->r = r, G->band = band, G->soft = soft, G->cut = cut;
    for (int y = 0; y < ny; y++)
        for (int x = 0; x < nx; x++) {
            const int c = y * nx + x;
            long long best = -1;
            for (int q = 0; q < nx * ny; q++)
                if (G->wall[q]) {
                    const long long dx = q % nx - x, dy = q / nx - y, d = dx * dx + dy * dy;
                    if (best < 0 || d < best) best = d;
                }
            G->d2[c] = best;
            if (G->wall[c]) {
                G->ok[c] = 0, G->fac[c] = 1;
                continue;
            }
            const double cl = best < 0 ? 1e300 : sqrt((double)best) - 0.5;
            G->ok[c] = cl >= r;
            double f = G->cost ? G->cost[c] : 1;
            if (r > 0 && band > 0 && soft > 0) {
                double s = 1 - (cl - r) / (band * r);
                s = s > 1 ? 1 : s < 0 ? 0 : s;
                f *= 1 + soft * s;
            }
            G->fac[c] = f;
        }
}

static void opts_of(const grid *G, mk_path_opts *o)
{
    mk_path_defaults(o);
    o->radius = G->r, o->soft_band = G->band, o->soft_cost = G->soft, o->cut_corners = G->cut;
}

static int corner_ok(const grid *G, int x, int y, int dx, int dy)
{
    if (!dx || !dy) return 1;
    const int a = !G->wall[y * G->nx + x + dx], b = !G->wall[(y + dy) * G->nx + x];
    return G->cut ? a || b : a && b;
}

/* Dijkstra over the walked cells from s: the least cost to t in units of 2^-24, -1 with no path */
static long long dijkstra(const grid *G, int s, int t)
{
    const int nx = G->nx, ny = G->ny, N = nx * ny;
    long long *d = malloc(sizeof(long long) * (size_t)N);
    unsigned char *done = calloc((size_t)N, 1);
    for (int i = 0; i < N; i++) d[i] = -1;
    d[s] = 0;
    for (;;) {
        int u = -1;
        for (int i = 0; i < N; i++)
            if (!done[i] && d[i] >= 0 && (u < 0 || d[i] < d[u])) u = i;
        if (u < 0 || u == t) break;
        done[u] = 1;
        const int ux = u % nx, uy = u / nx;
        for (int dy = -1; dy <= 1; dy++)
            for (int dx = -1; dx <= 1; dx++) {
                const int x = ux + dx, y = uy + dy;
                if ((!dx && !dy) || x < 0 || y < 0 || x >= nx || y >= ny) continue;
                const int v = y * nx + x;
                if (!G->ok[v] || done[v] || !corner_ok(G, ux, uy, dx, dy)) continue;
                const long long w = d[u] + half(G->fac[u], dx && dy) + half(G->fac[v], dx && dy);
                if (d[v] < 0 || w < d[v]) d[v] = w;
            }
    }
    const long long r = d[t];
    free(d), free(done);
    return r;
}

/* the path checked step by step: from s to t, each step to a neighbour, each cell walked (or in allowed), each diagonal
   step past the walls under the corner rule; its cost summed again here (units 2^-24) into *cost; 0 if any fails */
static int path_ok(const grid *G, const mk_path *p, int s, int t, const unsigned char *allowed, long long *cost)
{
    const int nx = G->nx;
    if (p->n < 1 || !p->cell || p->cell[0] != s || p->cell[p->n - 1] != t) return 0;
    long long sum = 0;
    for (int i = 0; i < p->n; i++) {
        const int c = p->cell[i];
        if (c < 0 || c >= nx * G->ny || !(G->ok[c] || (allowed && allowed[c]))) return 0;
        if (!i) continue;
        const int b = p->cell[i - 1], dx = c % nx - b % nx, dy = c / nx - b / nx;
        if (abs(dx) > 1 || abs(dy) > 1 || (!dx && !dy) || !corner_ok(G, b % nx, b / nx, dx, dy)) return 0;
        sum += half(G->fac[b], dx && dy) + half(G->fac[c], dx && dy);
    }
    *cost = sum;
    return 1;
}

/* the path's cost unrounded: each step's length times the mean of its cells' factors */
static double ucost(const grid *G, const mk_path *p)
{
    double sum = 0;
    for (int i = 1; i < p->n; i++) {
        const int a = p->cell[i - 1], b = p->cell[i], diag = a % G->nx != b % G->nx && a / G->nx != b / G->nx;
        sum += (diag ? sqrt(2.0) : 1.0) * (G->fac[a] + G->fac[b]) * 0.5;
    }
    return sum;
}

/* does the closed segment from (ax, ay) to (bx, by), two cell centres, meet cell (cx, cy)'s closed square: 0 no, 1 only
   at a corner point, 2 for a length. Exact: every coordinate doubled into an integer. */
static int meets(int ax, int ay, int bx, int by, int cx, int cy)
{
    const long long X0 = 2LL * ax, Y0 = 2LL * ay, X1 = 2LL * bx, Y1 = 2LL * by, sx[2] = {2LL * cx - 1, 2LL * cx + 1}, sy[2] = {2LL * cy - 1, 2LL * cy + 1};
    const long long lx = X0 < X1 ? X0 : X1, hx = X0 < X1 ? X1 : X0, ly = Y0 < Y1 ? Y0 : Y1, hy = Y0 < Y1 ? Y1 : Y0;
    if (hx < sx[0] || lx > sx[1] || hy < sy[0] || ly > sy[1]) return 0;
    int pos = 0, neg = 0;
    long long zx = 0, zy = 0, zero = 0;
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            const long long cr = (X1 - X0) * (sy[j] - Y0) - (Y1 - Y0) * (sx[i] - X0);
            pos += cr > 0, neg += cr < 0;
            if (!cr) zero++, zx = sx[i], zy = sy[j];
        }
    if (pos && neg) return 2; /* the line crosses the square's inside, and the segment's box meets it (Helly in one dimension) */
    if (zero && zx >= lx && zx <= hx && zy >= ly && zy <= hy) return 1;
    return 0;
}

/* every segment of the waypoints: each cell it crosses walked (or allowed), each cell it touches at a corner point not
   a wall (both, without corner cutting); the waypoints cells of the path in order, the start first, the goal last */
static int segs_ok(const grid *G, const mk_path *p, const unsigned char *allowed)
{
    const int nx = G->nx, ny = G->ny;
    if (p->nw < 1 || !p->w || p->w[0] != p->cell[0] % nx || p->w[1] != p->cell[0] / nx) return 0;
    if (p->w[2 * p->nw - 2] != p->cell[p->n - 1] % nx || p->w[2 * p->nw - 1] != p->cell[p->n - 1] / nx) return 0;
    int at = 0;
    for (int k = 0; k < p->nw; k++) {
        const int c = (int)p->w[2 * k + 1] * nx + (int)p->w[2 * k];
        while (at < p->n && p->cell[at] != c) at++;
        if (at == p->n) return 0;
    }
    for (int k = 1; k < p->nw; k++) {
        const int ax = (int)p->w[2 * k - 2], ay = (int)p->w[2 * k - 1], bx = (int)p->w[2 * k], by = (int)p->w[2 * k + 1];
        for (int y = (ay < by ? ay : by) - 1; y <= (ay < by ? by : ay) + 1; y++)
            for (int x = (ax < bx ? ax : bx) - 1; x <= (ax < bx ? bx : ax) + 1; x++) {
                if (x < 0 || y < 0 || x >= nx || y >= ny) continue;
                const int m = meets(ax, ay, bx, by, x, y), c = y * nx + x;
                if (m == 2 && !(G->ok[c] || (allowed && allowed[c]))) return 0;
                if (m == 1 && G->wall[c] && !G->cut) return 0;
            }
    }
    return 1;
}

/* the waypoints' cost by sampling each segment at 64 points a cell of length */
static double sampled_cost(const grid *G, const mk_path *p)
{
    double total = 0;
    for (int k = 1; k < p->nw; k++) {
        const double ax = p->w[2 * k - 2], ay = p->w[2 * k - 1], bx = p->w[2 * k], by = p->w[2 * k + 1], len = hypot(bx - ax, by - ay);
        const int ns = (int)(64 * len) + 1;
        double sum = 0;
        for (int i = 0; i < ns; i++) {
            const double u = (i + 0.5) / ns;
            const int x = (int)floor(ax + u * (bx - ax) + 0.5), y = (int)floor(ay + u * (by - ay) + 0.5);
            sum += G->fac[y * G->nx + x];
        }
        total += sum / ns * len;
    }
    return total;
}

/* a random grid: walls with probability pw, a border left open */
static void grid_random(grid *G, int nx, int ny, double pw, int with_cost)
{
    grid_alloc(G, nx, ny);
    for (int c = 0; c < nx * ny; c++) G->wall[c] = u01() < pw;
    if (with_cost) {
        G->cost = malloc(sizeof(double) * (size_t)(nx * ny));
        for (int c = 0; c < nx * ny; c++) G->cost[c] = 1 + 3 * u01();
    }
}

/* a random walked cell, -1 when none in 1000 tries */
static int pick(const grid *G)
{
    for (int i = 0; i < 1000; i++) {
        const int c = (int)(u01() * G->nx * G->ny);
        if (G->ok[c]) return c;
    }
    return -1;
}

/* many queries on one grid against Dijkstra: status, exact cost, the path step by step, the waypoints; counts kept */
typedef struct { int q, found, none, bad_status, bad_cost, bad_path, bad_segs, bad_len, bad_wcost, bad_sample; } tally;
static void queries(const grid *G, int nq, tally *T)
{
    mk_path_opts o;
    opts_of(G, &o);
    mk_path_map m;
    if (mk_path_map_init(&m, G->wall, G->cost, G->nx, G->ny, &o)) {
        T->bad_status += nq;
        return;
    }
    for (int i = 0; i < nq; i++) {
        const int s = pick(G), t = pick(G);
        if (s < 0 || t < 0) continue;
        T->q++;
        const long long want = dijkstra(G, s, t);
        mk_path p;
        const int r = mk_path_find(&m, s % G->nx, s / G->nx, t % G->nx, t / G->nx, &p);
        if (want < 0) {
            T->none++;
            if (r != MK_PATH_NONE || p.n) T->bad_status++;
            mk_path_free(&p);
            continue;
        }
        T->found++;
        long long got;
        if (r != 0) T->bad_status++;
        else if (!path_ok(G, &p, s, t, NULL, &got)) T->bad_path++;
        else {
            if (got != want || p.cost * 16777216.0 != (double)want) T->bad_cost++;
            if (!segs_ok(G, &p, NULL)) T->bad_segs++;
            if (!(p.wlength <= p.length * (1 + 1e-12))) T->bad_len++;
            const double uc = ucost(G, &p);
            if (!(p.wcost <= uc * (1 + 1e-9)) || !(fabs(p.cost - uc) <= 6e-8 * uc)) T->bad_wcost++;
            const double sc = sampled_cost(G, &p);
            if (!(fabs(sc - p.wcost) <= 2e-2 * p.wcost + 1e-9)) T->bad_sample++;
        }
        mk_path_free(&p);
    }
    mk_path_map_free(&m);
}
static void tally_rows(const char *name, const tally *T)
{
    CHECK(T->q > 0 && T->found > 0 && !T->bad_status, "%s: %d queries (%d paths, %d none), each status Dijkstra's", name, T->q, T->found, T->none);
    CHECK(T->found > 0 && !T->bad_path, "%s: every path from start to goal by walked steps, corners as the rule says (%d bad)", name, T->bad_path);
    CHECK(T->found > 0 && !T->bad_cost, "%s: every cost Dijkstra's exactly, and the reported cost the path's own (%d differ)", name, T->bad_cost);
    CHECK(T->found > 0 && !T->bad_segs, "%s: every waypoint segment on walked cells by an exact test of each cell it meets (%d bad)", name, T->bad_segs);
    CHECK(T->found > 0 && !T->bad_len && !T->bad_wcost, "%s: the waypoints never longer than the path (%d) nor dearer than it unrounded, its rounded cost within 6e-8 of that (%d)", name, T->bad_len, T->bad_wcost);
    CHECK(T->found > 0 && !T->bad_sample, "%s: the waypoints' cost within 2%% of sampling at 64 points a cell (%d off)", name, T->bad_sample);
}

/* a 64-bit FNV-1a over a path's cells and waypoints */
static uint64_t fnv(uint64_t h, const mk_path *p)
{
    const long long v[2] = {p->n, p->nw};
    const unsigned char *b = (const unsigned char *)v;
    for (size_t i = 0; i < sizeof v; i++) h = (h ^ b[i]) * 1099511628211ULL;
    for (int i = 0; i < p->n; i++)
        for (int k = 0; k < 4; k++) h = (h ^ (unsigned)((p->cell[i] >> (8 * k)) & 255)) * 1099511628211ULL;
    for (int i = 0; i < 2 * p->nw; i++) h = (h ^ (unsigned)(int)p->w[i]) * 1099511628211ULL;
    return h;
}

/* a perfect maze: passages on odd coordinates of an n x n grid of walls, carved by a depth-first walk */
static void maze(unsigned char *wall, int n)
{
    memset(wall, 1, (size_t)n * n);
    const int m = (n - 1) / 2;
    int *stack = malloc(sizeof(int) * (size_t)m * m), top = 0;
    unsigned char *seen = calloc((size_t)m * m, 1);
    stack[top++] = 0, seen[0] = 1, wall[1 * n + 1] = 0;
    while (top) {
        const int c = stack[top - 1], cx = c % m, cy = c / m;
        int nb[4], nn = 0;
        const int ddx[4] = {1, -1, 0, 0}, ddy[4] = {0, 0, 1, -1};
        for (int k = 0; k < 4; k++) {
            const int x = cx + ddx[k], y = cy + ddy[k];
            if (x >= 0 && y >= 0 && x < m && y < m && !seen[y * m + x]) nb[nn++] = k;
        }
        if (!nn) {
            top--;
            continue;
        }
        const int k = nb[(int)(u01() * nn) % nn], x = cx + ddx[k], y = cy + ddy[k];
        seen[y * m + x] = 1, stack[top++] = y * m + x;
        wall[(2 * cy + 1 + ddy[k]) * n + 2 * cx + 1 + ddx[k]] = 0, wall[(2 * y + 1) * n + 2 * x + 1] = 0;
    }
    free(stack), free(seen);
}

/* a heap Dijkstra over a map's walked cells (its walls, corner rule and factors), for the big grids: the least cost, -1 none */
typedef struct { long long d; int c; } hent;
static long long dijkstra_heap(const mk_path_map *m, int s, int t)
{
    const int nx = m->nx, ny = m->ny, N = nx * ny;
    long long *d = malloc(sizeof(long long) * (size_t)N);
    long cap = N;
    hent *h = malloc(sizeof(hent) * (size_t)cap);
    unsigned char *done = calloc((size_t)N, 1);
    long nh = 0;
    for (int i = 0; i < N; i++) d[i] = -1;
    d[s] = 0, h[nh++] = (hent){0, s};
    while (nh) {
        const hent top = h[0];
        h[0] = h[--nh];
        for (long i = 0;;) {
            long l = 2 * i + 1, k = i;
            if (l < nh && h[l].d < h[k].d) k = l;
            if (l + 1 < nh && h[l + 1].d < h[k].d) k = l + 1;
            if (k == i) break;
            const hent tmp = h[i];
            h[i] = h[k], h[k] = tmp, i = k;
        }
        const int u = top.c;
        if (done[u] || top.d != d[u]) continue;
        done[u] = 1;
        if (u == t) break;
        const int ux = u % nx, uy = u / nx;
        for (int dy = -1; dy <= 1; dy++)
            for (int dx = -1; dx <= 1; dx++) {
                const int x = ux + dx, y = uy + dy;
                if ((!dx && !dy) || x < 0 || y < 0 || x >= nx || y >= ny) continue;
                const int v = y * nx + x;
                if (m->walk[v] != 1 || done[v]) continue;
                if (dx && dy && (!m->walk[uy * nx + x] || !m->walk[y * nx + ux])) continue;
                const double fu = m->fac ? m->fac[u] : 1, fv = m->fac ? m->fac[v] : 1;
                const long long w = d[u] + half(fu, dx && dy) + half(fv, dx && dy);
                if (d[v] < 0 || w < d[v]) {
                    d[v] = w;
                    if (nh == cap) h = realloc(h, sizeof(hent) * (size_t)(cap *= 2));
                    long i = nh++;
                    h[i] = (hent){w, v};
                    while (i && h[(i - 1) / 2].d > h[i].d) {
                        const hent tmp = h[i];
                        h[i] = h[(i - 1) / 2], h[(i - 1) / 2] = tmp, i = (i - 1) / 2;
                    }
                }
            }
    }
    const long long r = done[t] ? d[t] : -1;
    free(d), free(h), free(done);
    return r;
}

/* a wall along row wy of an nx x ny grid with a door of w cells from x = x0 */
static void door_grid(grid *G, int nx, int ny, int wy, int x0, int w)
{
    grid_alloc(G, nx, ny);
    for (int x = 0; x < nx; x++) G->wall[wy * nx + x] = !(x >= x0 && x < x0 + w);
}

static int find_on(const grid *G, int sx, int sy, int gx, int gy, mk_path *p)
{
    mk_path_opts o;
    opts_of(G, &o);
    mk_path_map m;
    if (mk_path_map_init(&m, G->wall, G->cost, G->nx, G->ny, &o)) return -9;
    const int r = mk_path_find(&m, sx, sy, gx, gy, p);
    mk_path_map_free(&m);
    return r;
}

/* may a back-out step from c to its neighbour q: q not a wall, of greater d2, past the corner rule (any: every such
   step; else only to the greatest d2 among them, best) */
static int rises(const grid *G, int c, int q)
{
    const int nx = G->nx;
    return !G->wall[q] && G->d2[q] > G->d2[c] && corner_ok(G, c % nx, c / nx, q % nx - c % nx, q / nx - c / nx);
}
/* the cells a start or goal in the margin backs out along, as the top comment states them: from each cell to every
   neighbour of the greatest d2 above its own (walls and refused diagonal steps out), each branch until a kept cell;
   any 1: to every neighbour of greater d2 instead (every rising way). Into walked (1 a cell); the margin cells walked,
   *out 1 when a branch reaches a kept cell */
static int backout(const grid *G, int c0, unsigned char *walked, int any, int *out)
{
    const int nx = G->nx, ny = G->ny;
    if (out) *out = 0;
    if (G->wall[c0] || G->ok[c0]) return 0;
    int *st = malloc(sizeof(int) * (size_t)(nx * ny)), n = 0, cnt = 0;
    if (!walked[c0]) walked[c0] = 1, cnt = 1;
    st[n++] = c0;
    while (n) {
        const int c = st[--n], cx = c % nx, cy = c / nx;
        long long best = -2;
        for (int k = 0; k < 9; k++) {
            const int x = cx + k % 3 - 1, y = cy + k / 3 - 1, q = y * nx + x;
            if (k != 4 && x >= 0 && y >= 0 && x < nx && y < ny && rises(G, c, q) && G->d2[q] > best) best = G->d2[q];
        }
        for (int k = 0; k < 9; k++) {
            const int x = cx + k % 3 - 1, y = cy + k / 3 - 1, q = y * nx + x;
            if (k == 4 || x < 0 || y < 0 || x >= nx || y >= ny || !rises(G, c, q) || (!any && G->d2[q] != best)) continue;
            if (G->ok[q]) {
                if (out) *out = 1;
                continue;
            }
            if (!walked[q]) walked[q] = 1, cnt++, st[n++] = q;
        }
    }
    free(st);
    return cnt;
}

/* the least cost from s to t over the kept cells and those of walked: a heap Dijkstra on the grid's own factors and
   corner rule, units of 2^-24; -1 with no path */
static long long dijkstra_walked(const grid *G, int s, int t, const unsigned char *walked)
{
    const int nx = G->nx, ny = G->ny, N = nx * ny;
    long long *d = malloc(sizeof(long long) * (size_t)N);
    hent *h = malloc(sizeof(hent) * (size_t)(8 * N + 1));
    unsigned char *done = calloc((size_t)N, 1);
    long nh = 0;
    for (int i = 0; i < N; i++) d[i] = -1;
    d[s] = 0, h[nh++] = (hent){0, s};
    while (nh) {
        const hent top = h[0];
        h[0] = h[--nh];
        for (long i = 0;;) {
            long l = 2 * i + 1, k = i;
            if (l < nh && h[l].d < h[k].d) k = l;
            if (l + 1 < nh && h[l + 1].d < h[k].d) k = l + 1;
            if (k == i) break;
            const hent tmp = h[i];
            h[i] = h[k], h[k] = tmp, i = k;
        }
        const int u = top.c;
        if (done[u] || top.d != d[u]) continue;
        done[u] = 1;
        if (u == t) break;
        for (int dy = -1; dy <= 1; dy++)
            for (int dx = -1; dx <= 1; dx++) {
                const int x = u % nx + dx, y = u / nx + dy;
                if ((!dx && !dy) || x < 0 || y < 0 || x >= nx || y >= ny) continue;
                const int v = y * nx + x;
                if (!(G->ok[v] || walked[v]) || done[v] || !corner_ok(G, u % nx, u / nx, dx, dy)) continue;
                const long long w = d[u] + half(G->fac[u], dx && dy) + half(G->fac[v], dx && dy);
                if (d[v] < 0 || w < d[v]) {
                    d[v] = w;
                    long i = nh++;
                    h[i] = (hent){w, v};
                    while (i && h[(i - 1) / 2].d > h[i].d) {
                        const hent tmp = h[i];
                        h[i] = h[(i - 1) / 2], h[(i - 1) / 2] = tmp, i = (i - 1) / 2;
                    }
                }
            }
    }
    const long long r = done[t] ? d[t] : -1;
    free(d), free(h), free(done);
    return r;
}

/* the mirror image of A (x and y swapped), its walls and costs, known for the same options */
static void grid_mirror(const grid *A, grid *B)
{
    grid_alloc(B, A->ny, A->nx);
    if (A->cost) B->cost = malloc(sizeof(double) * (size_t)(A->nx * A->ny));
    for (int y = 0; y < A->ny; y++)
        for (int x = 0; x < A->nx; x++) {
            B->wall[x * A->ny + y] = A->wall[y * A->nx + x];
            if (A->cost) B->cost[x * A->ny + y] = A->cost[y * A->nx + x];
        }
    grid_know(B, A->r, A->band, A->soft, A->cut);
}

/* the back-out on a map, as the top comment states it, written out for the big grids (the map's d2, walk and corner
   rule): from c0, every neighbour of the greatest d2 above the cell's own, each branch until a kept cell; the cells
   into mark (1) and list, their count */
static int backout_map(const mk_path_map *m, int c0, unsigned char *mark, int *list)
{
    const int nx = m->nx, ny = m->ny;
    int cnt = 0;
    mark[c0] = 1, list[cnt++] = c0;
    for (int i = 0; i < cnt; i++) {
        const int c = list[i], cx = c % nx, cy = c / nx;
        float best = m->d2[c];
        for (int pass = 0; pass < 2; pass++)
            for (int j = 0; j < 9; j++) {
                const int x = cx + j % 3 - 1, y = cy + j / 3 - 1;
                if (j == 4 || x < 0 || y < 0 || x >= nx || y >= ny) continue;
                const int q = y * nx + x, a = m->walk[cy * nx + x] != 0, b = m->walk[y * nx + cx] != 0;
                if (!m->walk[q] || !(m->d2[q] > m->d2[c]) || (x != cx && y != cy && !(m->o.cut_corners ? a || b : a && b))) continue;
                if (!pass) best = m->d2[q] > best ? m->d2[q] : best;
                else if (m->d2[q] == best && m->walk[q] == 2 && !mark[q]) mark[q] = 1, list[cnt++] = q;
            }
    }
    return cnt;
}

/* a random cell of class want (1 kept, 2 in the margin), -1 when none in 1000 tries */
static int pick_class(const grid *G, int want)
{
    for (int i = 0; i < 1000; i++) {
        const int c = (int)(u01() * G->nx * G->ny);
        if (!G->wall[c] && (G->ok[c] ? 1 : 2) == want) return c;
    }
    return -1;
}

/* rooms: walls along every row and column that is a multiple of sp, each wall between two crossings with a door of w
   cells at a random place */
static void rooms(grid *G, int nx, int ny, int sp, int w)
{
    grid_alloc(G, nx, ny);
    for (int y = 0; y < ny; y++)
        for (int x = 0; x < nx; x++) G->wall[y * nx + x] = (x % sp == 0) || (y % sp == 0);
    for (int y = 0; y < ny; y += sp)
        for (int x0 = 0; x0 + 1 < nx; x0 += sp) {
            const int len = (x0 + sp < nx ? sp : nx - x0) - 1, at = x0 + 1 + (int)(u01() * (len - w + 1 > 0 ? len - w + 1 : 1));
            for (int x = at; x < at + w && x < nx && x < x0 + sp; x++) G->wall[y * nx + x] = 0;
        }
    for (int x = 0; x < nx; x += sp)
        for (int y0 = 0; y0 + 1 < ny; y0 += sp) {
            const int len = (y0 + sp < ny ? sp : ny - y0) - 1, at = y0 + 1 + (int)(u01() * (len - w + 1 > 0 ? len - w + 1 : 1));
            for (int y = at; y < at + w && y < ny && y < y0 + sp; y++) G->wall[y * nx + x] = 0;
        }
}

int main(void)
{
    const long long U = 16777216, D = 2 * half(1, 1);
    { /* the tie rule by hand: on an empty 3 x 2 grid from (0, 0) to (2, 1), (1, 0) and (1, 1) tie on f, (1, 1) is deeper */
        grid G;
        grid_alloc(&G, 3, 2), grid_know(&G, 0, 1, 1, 0);
        mk_path p;
        const int r = find_on(&G, 0, 0, 2, 1, &p);
        CHECK(r == 0 && p.n == 3 && p.cell[0] == 0 && p.cell[1] == 4 && p.cell[2] == 5 && p.cost * 16777216.0 == (double)(U + D),
              "empty 3 x 2, (0, 0) to (2, 1): through (1, 1), the deeper of the two that tie on f; cost 1 + 1.4142135382 exactly");
        CHECK(r == 0 && p.nw == 2 && p.w[2] == 2 && p.w[3] == 1 && fabs(p.wlength - sqrt(5.0)) < 1e-15, "  its waypoints: the start and the goal, sqrt 5 apart");
        mk_path_free(&p);
        CHECK(D == 23726566 && fabs((double)D / 16777216.0 - sqrt(2.0)) < 2.5e-8, "the diagonal step 23726566 units of 2^-24, sqrt 2 within 2.5e-8");
        const int r2 = find_on(&G, 1, 1, 1, 1, &p);
        CHECK(r2 == 0 && p.n == 1 && p.cost == 0 && p.nw == 1 && p.cell[0] == 4, "the start equal to the goal: one cell, cost 0, one waypoint");
        mk_path_free(&p);
        grid_free(&G);
    }
    { /* corridors one cell wide, both ways round */
        grid A, B;
        grid_alloc(&A, 1, 40), grid_know(&A, 0, 1, 1, 0);
        grid_alloc(&B, 40, 1), grid_know(&B, 0, 1, 1, 0);
        mk_path p, q;
        const int ra = find_on(&A, 0, 0, 0, 39, &p), rb = find_on(&B, 39, 0, 0, 0, &q);
        CHECK(ra == 0 && p.n == 40 && p.cost == 39 && p.length == 39 && p.nw == 2 && p.wlength == 39, "1 x 40: 40 cells, cost and length 39, two waypoints");
        CHECK(rb == 0 && q.n == 40 && q.cost == 39 && q.cell[0] == 39 && q.cell[39] == 0 && q.nw == 2, "40 x 1, end to start: the same");
        mk_path_free(&p), mk_path_free(&q);
        A.wall[20] = 1, grid_know(&A, 0, 1, 1, 0);
        CHECK(find_on(&A, 0, 0, 0, 39, &p) == MK_PATH_NONE && !p.n && !p.cell && !p.w, "1 x 40 with a wall across: MK_PATH_NONE, no path held");
        grid_free(&A), grid_free(&B);
    }
    { /* a diagonal squeeze between two walls, and a corner past one */
        grid G;
        grid_alloc(&G, 2, 2), G.wall[1] = G.wall[2] = 1, grid_know(&G, 0, 1, 1, 0);
        mk_path p;
        CHECK(find_on(&G, 0, 0, 1, 1, &p) == MK_PATH_NONE, "2 x 2, walls at (1, 0) and (0, 1): no step between them");
        grid_know(&G, 0, 1, 1, 1);
        CHECK(find_on(&G, 0, 0, 1, 1, &p) == MK_PATH_NONE, "  nor with corners cut");
        grid_free(&G);
        grid_alloc(&G, 3, 3), G.wall[1] = 1, grid_know(&G, 0, 1, 1, 0);
        const int r0 = find_on(&G, 0, 0, 1, 1, &p);
        CHECK(r0 == 0 && p.n == 3 && p.cell[1] == 3 && p.cost == 2, "3 x 3, a wall at (1, 0): (0, 0) to (1, 1) round by (0, 1), cost 2");
        mk_path_free(&p);
        grid_know(&G, 0, 1, 1, 1);
        const int r1 = find_on(&G, 0, 0, 1, 1, &p);
        CHECK(r1 == 0 && p.n == 2 && p.cost * 16777216.0 == (double)D, "  with corners cut: the diagonal step past it, cost 1.4142135382");
        mk_path_free(&p);
        grid_free(&G);
    }
    { /* a door: a wall along y = 10 of a 30 x 21 grid with 5 free cells, x = 12 to 16; the walker at (15, 3) for (15, 17) */
        grid G;
        door_grid(&G, 30, 21, 10, 12, 5);
        mk_path p;
        grid_know(&G, 2.6, 1, 1, 0);
        const int r26 = find_on(&G, 15, 3, 15, 17, &p);
        CHECK(r26 == MK_PATH_NONE, "a door of 5 cells, radius 2.6 (5.2 across): refused (%d)", r26);
        mk_path_free(&p);
        grid_know(&G, 2.4, 1, 1, 0);
        const int r24 = find_on(&G, 15, 3, 15, 17, &p);
        int through = 0;
        for (int i = 0; r24 == 0 && i < p.n; i++) through |= p.cell[i] == 10 * 30 + 14;
        long long c;
        CHECK(r24 == 0 && through && path_ok(&G, &p, 3 * 30 + 15, 17 * 30 + 15, NULL, &c), "  radius 2.4 (4.8 across): through the door's middle cell (14, 10)");
        CHECK(r24 == 0 && segs_ok(&G, &p, NULL) && fabs(mk_path_clearance(&(mk_path_map){0}, 0, 0) + 1) == 0, "  its waypoints on walked cells; an empty map's clearance -1");
        mk_path_free(&p);
        grid_know(&G, 0, 1, 1, 0);
        CHECK(find_on(&G, 15, 3, 15, 17, &p) == 0, "  radius 0: through");
        mk_path_free(&p);
        for (int x = 12; x < 17; x++) G.wall[10 * 30 + x] = 1;
        grid_know(&G, 0, 1, 1, 0);
        CHECK(find_on(&G, 15, 3, 15, 17, &p) == MK_PATH_NONE, "  the door blocked: MK_PATH_NONE at radius 0");
        grid_free(&G);
    }
    { /* the margin: a start and a goal nearer the wall than the walker's radius back out by steepest ascent; a narrow door's
         mouth does not let the backing out through */
        grid G;
        grid_alloc(&G, 30, 30);
        for (int x = 0; x < 30; x++) G.wall[10 * 30 + x] = 1;
        grid_know(&G, 3, 1, 1, 0);
        mk_path p;
        const int rs = find_on(&G, 15, 11, 15, 25, &p);
        int up = rs == 0;
        for (int i = 1; up && i < p.n && !G.ok[p.cell[i - 1]]; i++) up = G.d2[p.cell[i]] > G.d2[p.cell[i - 1]];
        CHECK(rs == 0 && up && p.cell[0] == 11 * 30 + 15 && p.cell[p.n - 1] == 25 * 30 + 15, "a start in the margin (clearance 0.5, radius 3): out away from the wall, then on");
        mk_path_free(&p);
        const int rg = find_on(&G, 15, 25, 15, 11, &p);
        int down = rg == 0, i0 = 0;
        while (down && i0 < p.n && G.ok[p.cell[i0]]) i0++;
        for (int i = i0 + 1; down && i < p.n; i++) down = G.d2[p.cell[i]] < G.d2[p.cell[i - 1]];
        CHECK(rg == 0 && down && i0 < p.n && p.cell[p.n - 1] == 11 * 30 + 15, "a goal in the margin: reached toward the wall at the end");
        mk_path_free(&p);
        grid_free(&G);
        door_grid(&G, 30, 21, 10, 12, 5), grid_know(&G, 2.6, 1, 1, 0);
        const int rl = find_on(&G, 12, 9, 15, 17, &p);
        CHECK(rl == MK_PATH_NONE, "a start in the margin by a door's jamb, the door too narrow (radius 2.6): no way through (%d)", rl);
        mk_path_free(&p);
        grid_free(&G);
        grid_alloc(&G, 30, 9); /* a corridor 7 cells wide: its middle row clearance 3.5 */
        for (int x = 0; x < 30; x++) G.wall[x] = G.wall[8 * 30 + x] = 1;
        grid_know(&G, 3.6, 1, 1, 0);
        CHECK(find_on(&G, 2, 2, 27, 4, &p) == MK_PATH_NONE, "a start in a corridor narrower than the walker: no way out");
        grid_free(&G);
        grid_alloc(&G, 5, 3); /* a corridor 1 cell wide, radius 1: each cell its own branches, a local maximum */
        for (int x = 0; x < 5; x++) G.wall[x] = G.wall[2 * 5 + x] = 1;
        grid_know(&G, 1, 1, 1, 0);
        const int rn = find_on(&G, 0, 1, 1, 1, &p);
        CHECK(rn == 0 && p.n == 2, "  in a corridor 1 cell wide at radius 1, the next cell: the two ends' branches meet, a path of 2 cells");
        mk_path_free(&p);
        CHECK(find_on(&G, 0, 1, 2, 1, &p) == MK_PATH_NONE, "  two cells along: the branches do not meet, no way out");
        grid_free(&G);
    }
    { /* the back-out along every branch of equal d2 */
        grid A, B;
        mk_path p, q;
        /* walls at (0, 0), (2, 2), (1, 3) and (2, 3) of a 3 x 4 grid, radius 1: the goal (0, 1) has two branches of equal
           d2, to (1, 1), which leads out, and to (0, 2), a local maximum; in the mirror image their index order swaps */
        grid_alloc(&A, 3, 4), A.wall[0] = A.wall[2 * 3 + 2] = A.wall[3 * 3 + 1] = A.wall[3 * 3 + 2] = 1, grid_know(&A, 1, 0, 0, 0);
        grid_mirror(&A, &B);
        const int ra = find_on(&A, 2, 1, 0, 1, &p), rb = find_on(&B, 1, 2, 1, 0, &q);
        CHECK(ra == 0 && rb == 0 && p.cost == 2 && q.cost == 2 && p.n == 3 && q.n == 3,
              "3 x 4, radius 1, (2, 1) to a goal (0, 1) in the margin whose two branches tie: a path, cost 2; its mirror image (4 x 3, (1, 2) to (1, 0)) the same (%d, %d)", ra, rb);
        mk_path_free(&p), mk_path_free(&q);
        grid_free(&A), grid_free(&B);
        /* walls at (0, 1), (3, 1) and (0, 2) of a 4 x 4 grid, radius 1: from the start (1, 1) three steps tie at d2 2, the
           orthogonal one to (1, 0), a local maximum, and two diagonal ones; the one to (2, 2) leads out */
        grid_alloc(&A, 4, 4), A.wall[4] = A.wall[7] = A.wall[8] = 1, grid_know(&A, 1, 0, 0, 0);
        unsigned char w[16] = {0};
        int out = 0;
        const int nb = backout(&A, 5, w, 0, &out);
        const int rf = find_on(&A, 1, 1, 2, 3, &p);
        CHECK(rf == 0 && p.cost * 16777216.0 == (double)(U + D) && p.n == 3 && p.cell[1] == 10 && out && nb == 4 && w[1] && w[2] && w[10],
              "4 x 4, radius 1, a start (1, 1) whose orthogonal step of the greatest d2 ends in a local maximum: out by a diagonal one of equal d2 to (2, 2), cost 1 + 1.4142135382 (%d)", rf);
        mk_path_free(&p);
        grid_free(&A);
        /* a long wall along y = 10 of a 30 x 30 grid, radius 5, no soft cost: from (15, 11) each step up ties three ways,
           so every cell of a cone of 25 is walked and the walker leaves diagonally toward a goal off to the side */
        grid_alloc(&A, 30, 30);
        for (int x = 0; x < 30; x++) A.wall[10 * 30 + x] = 1;
        grid_know(&A, 5, 1, 0, 0);
        unsigned char *wc = calloc(900, 1);
        const int ncone = backout(&A, 11 * 30 + 15, wc, 0, &out);
        free(wc);
        const int rc = find_on(&A, 15, 11, 28, 25, &p);
        CHECK(rc == 0 && ncone == 25 && p.cost * 16777216.0 == (double)(U + 13 * D),
              "a long wall, radius 5, (15, 11) to (28, 25): a cone of 25 cells walked, so out diagonally, cost 1 + 13 diagonal steps (one branch straight out: 9 + 9)");
        mk_path_free(&p);
        grid_free(&A);
        /* a door too narrow for the walker: a start in the door itself, on the wall's line, branches into both rooms; one by
           a jamb on a room's side still does not pass (the row above) */
        door_grid(&A, 30, 21, 10, 12, 5), grid_know(&A, 2.6, 1, 1, 0);
        const int rd1 = find_on(&A, 12, 10, 15, 17, &p);
        mk_path_free(&p);
        const int rd2 = find_on(&A, 12, 10, 15, 3, &p);
        mk_path_free(&p);
        const int rd3 = find_on(&A, 15, 3, 12, 10, &p);
        mk_path_free(&p);
        const int rd4 = find_on(&A, 15, 17, 12, 10, &p);
        mk_path_free(&p);
        CHECK(rd1 == 0 && rd2 == 0 && rd3 == 0 && rd4 == 0,
              "a door of 5 cells at radius 2.6, a start (12, 10) in it by a jamb: out into either room, and reached as a goal from either (%d %d %d %d)", rd1, rd2, rd3, rd4);
        grid_free(&A);
        /* a corridor 7 cells wide at radius 3.6: no rising way out at all, though the branches now walk a cone */
        grid_alloc(&A, 30, 9);
        for (int x = 0; x < 30; x++) A.wall[x] = A.wall[8 * 30 + x] = 1;
        grid_know(&A, 3.6, 1, 1, 0);
        unsigned char *wt = calloc(270, 1);
        int o1 = 1, o2 = 1;
        const int n1 = backout(&A, 2 * 30 + 2, wt, 0, &o1);
        memset(wt, 0, 270);
        backout(&A, 2 * 30 + 2, wt, 1, &o2);
        free(wt);
        CHECK(n1 == 9 && !o1 && !o2 && find_on(&A, 2, 2, 27, 2, &p) == MK_PATH_NONE && find_on(&A, 27, 2, 2, 2, &p) == MK_PATH_NONE && !p.n,
              "  a corridor narrower than the walker, (2, 2) to (27, 2): its branches 9 cells, no rising way out at all: MK_PATH_NONE either way");
        grid_free(&A);
    }
    { /* the mirror image, exhaustively: every wall pattern of every grid of at most 12 cells (nx <= ny: the others are
         their mirror images), radii 1 to 2.5, corners cut and not, every ordered pair of free cells with an end in the
         margin, each search's return and cost against its mirror image's */
        long nq = 0, nmaps = 0, bad = 0;
#ifdef _OPENMP
        const int nt0 = omp_get_max_threads();
        omp_set_num_threads(1); /* some 290,000 maps of a few cells: a team of one each (the same bytes at any count, mk_par.h) */
#endif
        for (int nx = 1; nx <= 12; nx++)
            for (int ny = nx; nx * ny <= 12; ny++) {
                const int N = nx * ny;
                static unsigned char w[12], wt[12]; /* static: gcc 16 at -O3 -march=x86-64-v3 took the = {0} ones for uninitialized */
                for (long pat = 0; pat < 1L << N; pat++) {
                    for (int c = 0; c < N; c++) w[c] = (unsigned char)((pat >> c) & 1), wt[(c % nx) * ny + c / nx] = w[c];
                    for (int ir = 0; ir < 4; ir++)
                        for (int cut = 0; cut < 2; cut++) {
                            mk_path_opts o;
                            mk_path_defaults(&o);
                            o.radius = 1 + 0.5 * ir, o.soft_cost = 0, o.cut_corners = cut;
                            mk_path_map a, b;
                            if (mk_path_map_init(&a, w, NULL, nx, ny, &o)) {
                                bad++;
                                continue;
                            }
                            if (mk_path_map_init(&b, wt, NULL, ny, nx, &o)) {
                                bad++, mk_path_map_free(&a);
                                continue;
                            }
                            int any = 0;
                            for (int c = 0; c < N; c++) any |= a.walk[c] == 2;
                            nmaps += any;
                            for (int s = 0; any && s < N; s++)
                                for (int t = 0; t < N; t++) {
                                    if (!a.walk[s] || !a.walk[t] || (a.walk[s] == 1 && a.walk[t] == 1)) continue;
                                    mk_path ps, pt;
                                    const int r1 = mk_path_find(&a, s % nx, s / nx, t % nx, t / nx, &ps), r2 = mk_path_find(&b, s / nx, s % nx, t / nx, t % nx, &pt);
                                    nq++, bad += r1 != r2 || ps.cost != pt.cost;
                                    mk_path_free(&ps), mk_path_free(&pt);
                                }
                            mk_path_map_free(&a), mk_path_map_free(&b);
                        }
                }
            }
#ifdef _OPENMP
        omp_set_num_threads(nt0);
#endif
        CHECK(!bad && nq == 4823132, "every grid of at most 12 cells, radii 1 to 2.5, corners cut and not: %ld searches with an end in the margin on %ld maps, each the same return and cost as its mirror image (%ld differ)", nq, nmaps, bad);
    }
    { /* random grids with an end in the margin, against the back-out written out here and a Dijkstra over its cells; their
         mirror images */
        t_state = 31337ULL;
        static const struct { int kind, nx, ny; double pw, r, band, soft; int cost, cut; } K[] = {
            {0, 31, 23, 0.03, 1.3, 1, 1, 0, 0}, {0, 23, 31, 0.05, 2.2, 1, 0, 0, 0}, {0, 31, 23, 0.10, 0.9, 1, 1, 0, 1},
            {0, 37, 19, 0.04, 2.7, 1, 1, 1, 0}, {0, 29, 29, 0.02, 3.3, 2, 3, 0, 1}, {1, 33, 33, 0, 1.6, 1, 1, 0, 0},
            {1, 41, 25, 0, 2.4, 1, 0, 1, 1}, {1, 25, 41, 0, 3.1, 1, 1, 0, 0},
        };
        long nq = 0, found = 0, freed = 0, cheaper = 0, bst = 0, bcost = 0, bpath = 0, bsegs = 0, bmir = 0, nmir = 0;
        for (size_t k = 0; k < sizeof K / sizeof *K; k++)
            for (int rep = 0; rep < 3; rep++) {
                grid G, M;
                if (K[k].kind) rooms(&G, K[k].nx, K[k].ny, 8, 2 + rep);
                else grid_random(&G, K[k].nx, K[k].ny, K[k].pw, 0);
                if (K[k].cost) {
                    G.cost = malloc(sizeof(double) * (size_t)(K[k].nx * K[k].ny));
                    for (int c = 0; c < K[k].nx * K[k].ny; c++) G.cost[c] = 1 + 3 * u01();
                }
                grid_know(&G, K[k].r, K[k].band, K[k].soft, K[k].cut);
                grid_mirror(&G, &M);
                mk_path_opts o, om;
                opts_of(&G, &o), opts_of(&M, &om);
                mk_path_map m, mm;
                if (mk_path_map_init(&m, G.wall, G.cost, G.nx, G.ny, &o)) bst++;
                else if (mk_path_map_init(&mm, M.wall, M.cost, M.nx, M.ny, &om)) bst++, mk_path_map_free(&m);
                else {
                    unsigned char *w = malloc((size_t)(G.nx * G.ny)), *w1 = malloc((size_t)(G.nx * G.ny));
                    for (int i = 0; i < 30; i++) {
                        const int s = pick_class(&G, i % 3 == 1 ? 1 : 2), t = pick_class(&G, i % 3 == 0 ? 1 : 2);
                        if (s < 0 || t < 0) continue;
                        nq++;
                        memset(w, 0, (size_t)(G.nx * G.ny)), memset(w1, 0, (size_t)(G.nx * G.ny));
                        backout(&G, s, w, 0, NULL), backout(&G, t, w, 0, NULL);
                        const long long want = dijkstra_walked(&G, s, t, w);
                        /* one chain of steepest ascent, of equal d2 an orthogonal step first, then the lowest index (the cells
                           a single branch walks: never fewer paths, never a lower cost than every branch) */
                        for (int e = 0; e < 2; e++)
                            for (int c = e ? t : s; !G.wall[c] && !G.ok[c];) {
                                w1[c] = 1;
                                int b = -1;
                                for (int j = 0; j < 9; j++) {
                                    const int x = c % G.nx + j % 3 - 1, y = c / G.nx + j / 3 - 1, qq = y * G.nx + x;
                                    if (j == 4 || x < 0 || y < 0 || x >= G.nx || y >= G.ny || !rises(&G, c, qq)) continue;
                                    const int oq = x == c % G.nx || y == c / G.nx, ob = b >= 0 && (b % G.nx == c % G.nx || b / G.nx == c / G.nx);
                                    if (b < 0 || G.d2[qq] > G.d2[b] || (G.d2[qq] == G.d2[b] && ((oq && !ob) || (oq == ob && qq < b)))) b = qq;
                                }
                                if (b < 0 || G.ok[b]) break;
                                c = b;
                            }
                        const long long one = dijkstra_walked(&G, s, t, w1);
                        freed += want >= 0 && one < 0, cheaper += want >= 0 && one >= 0 && want < one;
                        mk_path p, pm;
                        const int r = mk_path_find(&m, s % G.nx, s / G.nx, t % G.nx, t / G.nx, &p);
                        const int rm = mk_path_find(&mm, s / G.nx, s % G.nx, t / G.nx, t % G.nx, &pm);
                        nmir++, bmir += rm != r || pm.cost != p.cost;
                        if (want < 0) bst += r != MK_PATH_NONE || p.n;
                        else if (r != 0) bst++;
                        else {
                            found++;
                            long long got;
                            if (!path_ok(&G, &p, s, t, w, &got)) bpath++;
                            else if (got != want || p.cost * 16777216.0 != (double)want) bcost++;
                            if (!segs_ok(&G, &p, w)) bsegs++;
                        }
                        mk_path_free(&p), mk_path_free(&pm);
                    }
                    free(w), free(w1);
                    mk_path_map_free(&m), mk_path_map_free(&mm);
                }
                grid_free(&G), grid_free(&M);
            }
        CHECK(nq > 500 && found > 200 && !bst, "random grids and rooms, radii 0.9 to 3.3, an end in the margin: %ld searches (%ld paths), each status that of a Dijkstra over the kept cells and every branch written out here", nq, found);
        CHECK(found > 200 && !bpath && !bcost && !bsegs, "  every path on those cells, its cost the Dijkstra's exactly, its waypoints on walked cells (%ld, %ld, %ld bad)", bpath, bcost, bsegs);
        CHECK(freed > 0 && cheaper > 0, "  the grids exercise the branches: against one chain of steepest ascent (of equal d2 an orthogonal step first, then the lowest index), %ld found only along another branch, %ld cheaper", freed, cheaper);
        CHECK(!bmir && nmir == nq, "  each the same return and cost as its mirror image (%ld searches)", nmir);
    }
    { /* the line of sight at a wall's corner point and at a cell entered across the minor axis */
        grid G;
        grid_alloc(&G, 7, 7), G.wall[2 * 7 + 3] = 1, grid_know(&G, 0, 1, 1, 0);
        mk_path p;
        const int r = find_on(&G, 2, 0, 4, 2, &p);
        CHECK(r == 0 && p.cost * 16777216.0 == (double)(2 * U + D) && segs_ok(&G, &p, NULL) && p.nw == 3, "a wall at (3, 2), (2, 0) to (4, 2): the segment through its corner refused, 3 waypoints");
        mk_path_free(&p);
        grid_free(&G);
        grid_alloc(&G, 5, 2), G.wall[1 * 5 + 2] = 1, grid_know(&G, 0, 1, 1, 0);
        const int r2 = find_on(&G, 0, 0, 4, 1, &p);
        CHECK(r2 == 0 && segs_ok(&G, &p, NULL) && p.nw == 3, "a wall at (2, 1), (0, 0) to (4, 1): the segment across it refused, 3 waypoints");
        mk_path_free(&p);
        grid_free(&G);
    }
    { /* the soft cost: a corridor 11 cells wide, the walker of radius 2 from near one wall to near the same wall far along */
        grid G;
        grid_alloc(&G, 60, 13);
        for (int x = 0; x < 60; x++) G.wall[x] = G.wall[12 * 60 + x] = 1;
        mk_path a, b;
        grid_know(&G, 2, 1, 1, 0);
        const int ra = find_on(&G, 2, 3, 57, 3, &a);
        grid_know(&G, 2, 1, 0, 0);
        const int rb = find_on(&G, 2, 3, 57, 3, &b);
        int ya = 0, yb = 0;
        for (int i = 0; ra == 0 && i < a.n; i++) ya = a.cell[i] / 60 > ya ? a.cell[i] / 60 : ya;
        for (int i = 0; rb == 0 && i < b.n; i++) yb = b.cell[i] / 60 > yb ? b.cell[i] / 60 : yb;
        CHECK(ra == 0 && rb == 0 && ya >= 5 && yb == 3, "corridor, radius 2: with the soft cost the path goes to the middle (row %d), without it keeps row 3 (row %d)", ya, yb);
        grid_know(&G, 2, 1, 1, 0);
        CHECK(ra == 0 && a.wcost <= ucost(&G, &a) * (1 + 1e-9) && a.nw >= 4 && segs_ok(&G, &a, NULL), "  its waypoints no dearer than the path (%.4f, %.4f), %d of them", a.wcost, a.cost, a.nw);
        mk_path_free(&a), mk_path_free(&b);
        grid_free(&G);
    }
    { /* random grids against Dijkstra */
        t_state = 88172645463325252ULL;
        static const struct { int nx, ny; double pw, r, band, soft; int cost, cut; const char *name; } K[] = {
            {31, 23, 0.10, 0, 1, 1, 0, 0, "walls 10%"},
            {31, 23, 0.25, 0, 1, 1, 0, 0, "walls 25%"},
            {23, 31, 0.40, 0, 1, 1, 0, 0, "walls 40%"},
            {31, 23, 0.25, 0, 1, 1, 0, 1, "walls 25%, corners cut"},
            {31, 23, 0.20, 0, 1, 1, 1, 0, "walls 20%, factors 1 to 4"},
            {37, 19, 0.03, 1.3, 1, 1, 0, 0, "walls 3%, radius 1.3, soft"},
            {19, 37, 0.02, 2.2, 1, 1, 0, 0, "walls 2%, radius 2.2, soft"},
            {37, 19, 0.03, 0.7, 2, 3, 1, 0, "walls 3%, radius 0.7, band 2, soft 3, factors"},
            {37, 19, 0.04, 1.5, 1, 0, 0, 1, "walls 4%, radius 1.5, no soft, corners cut"},
        };
        for (size_t k = 0; k < sizeof K / sizeof *K; k++) {
            tally T = {0};
            for (int rep = 0; rep < 3; rep++) {
                grid G;
                grid_random(&G, K[k].nx, K[k].ny, K[k].pw, K[k].cost);
                grid_know(&G, K[k].r, K[k].band, K[k].soft, K[k].cut);
                queries(&G, 30, &T);
                grid_free(&G);
            }
            tally_rows(K[k].name, &T);
        }
    }
    { /* the clearance and the map's walked cells against brute force on a grid wider than tall */
        t_state = 1234567ULL;
        grid G;
        grid_random(&G, 41, 17, 0.05, 0), grid_know(&G, 1.7, 1, 1, 0);
        mk_path_opts o;
        opts_of(&G, &o);
        mk_path_map m;
        int bad = mk_path_map_init(&m, G.wall, NULL, 41, 17, &o) != 0;
        for (int c = 0; !bad && c < 41 * 17; c++) {
            const double cl = mk_path_clearance(&m, c % 41, c / 41), want = G.wall[c] ? 0 : sqrt((double)G.d2[c]) - 0.5;
            bad = cl != want || (m.walk[c] == 1) != G.ok[c] || (m.walk[c] == 2) != (!G.wall[c] && !G.ok[c]) || (m.fac ? m.fac[c] : 1) != G.fac[c];
        }
        CHECK(!bad, "41 x 17: each cell's clearance, walked or margin, and factor against brute force (bit for bit)");
        CHECK(mk_path_clearance(&m, -1, 0) == -1 && mk_path_clearance(&m, 41, 0) == -1 && mk_path_clearance(&m, 0, 17) == -1, "  the clearance outside the grid -1");
        mk_path_map_free(&m);
        grid_free(&G);
    }
    { /* the same path at any order of the neighbours: 24 orders on three grids, 20 queries each */
        t_state = 99991ULL;
        int same = 1, ties = 0, nq = 0;
        for (int gi = 0; gi < 3; gi++) {
            grid G;
            grid_random(&G, 29, 29, gi == 0 ? 0.0 : gi == 1 ? 0.15 : 0.03, 0), grid_know(&G, gi == 2 ? 1.2 : 0, 1, 1, 0);
            mk_path_opts o;
            opts_of(&G, &o);
            mk_path_map m;
            if (mk_path_map_init(&m, G.wall, NULL, 29, 29, &o)) same = 0;
            for (int i = 0; same && i < 20; i++) {
                const int s = pick(&G), t = pick(&G);
                mk_path p0;
                const int r0 = mk_path_find(&m, s % 29, s / 29, t % 29, t / 29, &p0);
                nq++;
                for (int k = 0; k < 24; k++) {
                    int perm[8] = {0, 1, 2, 3, 4, 5, 6, 7};
                    for (int j = 7; j > 0; j--) {
                        const int z = (int)(u01() * (j + 1)) % (j + 1), tmp = perm[j];
                        perm[j] = perm[z], perm[z] = tmp;
                    }
                    mk_path p1;
                    const int r1 = mk_path_find_(&m, s % 29, s / 29, t % 29, t / 29, &p1, perm);
                    if (r1 != r0 || p1.n != p0.n || p1.nw != p0.nw || p1.cost != p0.cost || (p0.n && memcmp(p0.cell, p1.cell, sizeof(int) * (size_t)p0.n)) ||
                        (p0.nw && memcmp(p0.w, p1.w, sizeof(double) * 2 * (size_t)p0.nw)))
                        same = 0;
                    mk_path_free(&p1);
                }
                if (r0 == 0 && p0.n > 2) ties += p0.n; /* (an open grid's paths have many of equal cost) */
                mk_path_free(&p0);
            }
            mk_path_map_free(&m);
            grid_free(&G);
        }
        CHECK(same && nq == 60 && ties > 0, "the same cells, cost and waypoints at 24 orders of the neighbours, %d queries on 3 grids", nq);
    }
    { /* the bytes recorded for this version: cells and waypoints of 60 paths on three fixed grids */
        t_state = 424242ULL;
        uint64_t h = 1469598103934665603ULL;
        for (int gi = 0; gi < 3; gi++) {
            grid G;
            grid_random(&G, 33, 27, 0.05 + 0.1 * gi, gi == 1), grid_know(&G, gi == 2 ? 1.4 : 0, 1, 1, gi == 1);
            mk_path_opts o;
            opts_of(&G, &o);
            mk_path_map m;
            if (!mk_path_map_init(&m, G.wall, G.cost, 33, 27, &o)) {
                for (int i = 0; i < 20; i++) {
                    const int s = pick(&G), t = pick(&G);
                    mk_path p;
                    if (!mk_path_find(&m, s % 33, s / 33, t % 33, t / 33, &p)) h = fnv(h, &p);
                    mk_path_free(&p);
                }
                mk_path_map_free(&m);
            }
            grid_free(&G);
        }
        const uint64_t want = 0x2d47186aeeb0f20cULL;
        CHECK(h == want, "60 paths on three fixed grids: the bytes recorded for this version (hash %016llx, recorded %016llx)", (unsigned long long)h, (unsigned long long)want);
    }
    { /* refusals */
        unsigned char w[12] = {0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0};
        double cost[12];
        for (int i = 0; i < 12; i++) cost[i] = 1;
        mk_path_opts o;
        mk_path_defaults(&o);
        mk_path_map m;
        int bad = 0;
        bad |= mk_path_map_init(NULL, w, NULL, 4, 3, &o) != -1;
        bad |= mk_path_map_init(&m, NULL, NULL, 4, 3, &o) != -1 || m.walk;
        bad |= mk_path_map_init(&m, w, NULL, 0, 3, &o) != -1 || mk_path_map_init(&m, w, NULL, 4, -1, &o) != -1;
        bad |= mk_path_map_init(&m, w, NULL, (1 << 30) + 1, 1, &o) != -1 || mk_path_map_init(&m, w, NULL, 1 << 16, 1 << 16, &o) != -1;
        cost[0] = NAN;
        bad |= mk_path_map_init(&m, w, cost, 4, 3, &o) != -1;
        cost[0] = 0.5;
        bad |= mk_path_map_init(&m, w, cost, 4, 3, &o) != -1;
        cost[0] = INFINITY;
        bad |= mk_path_map_init(&m, w, cost, 4, 3, &o) != -1;
        cost[0] = 1, cost[5] = -7; /* a wall's cost is not read */
        bad |= mk_path_map_init(&m, w, cost, 4, 3, &o) != 0;
        mk_path_map_free(&m);
        CHECK(!bad, "mk_path_map_init: NULL map or walls, sides 0, -1, past 2^30 or over INT_MAX cells, a cost NaN, 0.5 or inf refused; a wall's cost not read");
        bad = 0;
        o.radius = -1, bad |= mk_path_map_init(&m, w, NULL, 4, 3, &o) != -1;
        o.radius = NAN, bad |= mk_path_map_init(&m, w, NULL, 4, 3, &o) != -1;
        mk_path_defaults(&o), o.soft_band = -1, bad |= mk_path_map_init(&m, w, NULL, 4, 3, &o) != -1;
        mk_path_defaults(&o), o.soft_cost = INFINITY, bad |= mk_path_map_init(&m, w, NULL, 4, 3, &o) != -1;
        mk_path_defaults(&o), o.cut_corners = 2, bad |= mk_path_map_init(&m, w, NULL, 4, 3, &o) != -1 || m.walk || m.d2 || m.fac;
        CHECK(!bad, "  a radius -1 or NaN, a soft band -1, a soft cost inf, cut_corners 2 refused, the map left empty");
        unsigned char big[40 * 25] = {0};
        double bc[40 * 25];
        for (int i = 0; i < 40 * 25; i++) bc[i] = 1e9;
        mk_path_defaults(&o);
        CHECK(mk_path_map_init(&m, big, bc, 40, 25, &o) == -1, "  factors whose sum could pass the exact range (1000 cells of 1e9) refused");
        for (int i = 0; i < 40 * 25; i++) bc[i] = 1e8;
        const int rbig = mk_path_map_init(&m, big, bc, 40, 25, &o);
        mk_path pb;
        const int rpb = rbig ? -9 : mk_path_find(&m, 0, 0, 39, 24, &pb);
        const long long wbig = 30 * half(1e8, 0) + 48 * half(1e8, 1);
        CHECK(rbig == 0 && rpb == 0 && pb.cost == (double)wbig / 16777216.0 && wbig < (1LL << 62),
              "  1000 cells of 1e8 taken: corner to corner, 15 steps and 24 diagonal ones, the sum of their halves exactly, under 2^62 units");
        if (!rpb) mk_path_free(&pb);
        mk_path_map_free(&m);
        mk_path_defaults(&o);
        mk_path_map_init(&m, w, NULL, 4, 3, &o);
        mk_path p;
        bad = mk_path_find(&m, 0, 0, 3, 2, NULL) != -1 || mk_path_find(NULL, 0, 0, 3, 2, &p) != -1 || mk_path_find(&(mk_path_map){0}, 0, 0, 3, 2, &p) != -1;
        CHECK(!bad && !p.n && !p.cell, "mk_path_find: a NULL result, a NULL map or an empty one -1");
        bad = 0;
        bad |= mk_path_find(&m, -1, 0, 3, 2, &p) != MK_PATH_START || mk_path_find(&m, 4, 0, 3, 2, &p) != MK_PATH_START || mk_path_find(&m, 0, 3, 3, 2, &p) != MK_PATH_START;
        bad |= mk_path_find(&m, 1, 1, 3, 2, &p) != MK_PATH_START;
        CHECK(!bad && !p.n, "  a start at x -1, x 4 or y 3 of a 4 x 3 grid, or on a wall: MK_PATH_START");
        bad = mk_path_find(&m, 0, 0, 3, -1, &p) != MK_PATH_GOAL || mk_path_find(&m, 0, 0, 4, 2, &p) != MK_PATH_GOAL || mk_path_find(&m, 0, 0, 2, 1, &p) != MK_PATH_GOAL;
        CHECK(!bad && !p.n, "  a goal outside or on a wall: MK_PATH_GOAL");
        const int r = mk_path_find(&m, 0, 0, 3, 2, &p);
        CHECK(r == 0 && p.n == 6 && p.cost == 5, "  round the two walls, (0, 0) to (3, 2): no diagonal step past them, 6 cells, cost 5");
        mk_path_free(&p), mk_path_free(&p), mk_path_map_free(&m), mk_path_map_free(&m);
        CHECK(1, "mk_path_free and mk_path_map_free twice: no fault");
    }
    { /* time on 1024 x 1024: a perfect maze, walls at 30%, rooms with doors for a walker of radius 7 with the soft cost */
        const int n = 1024;
        unsigned char *wall = malloc((size_t)n * n);
        t_state = 777ULL;
        for (int kind = 0; kind < 3; kind++) {
            mk_path_opts o;
            mk_path_defaults(&o);
            int sx = kind == 1 ? 3 : 1, sy = kind == 1 ? 3 : 1, gx = n - 3 - 2 * (kind == 1), gy = n - 3 - 2 * (kind == 1);
            const char *name = kind == 0 ? "maze" : kind == 1 ? "walls 25%" : "rooms, radius 7, soft";
            if (kind == 0) { /* the maze is drawn on 1023 x 1023 in the first rows and columns; the last row and column walls */
                unsigned char *tmp = malloc((size_t)n * n);
                maze(tmp, n - 1);
                memset(wall, 1, (size_t)n * n);
                for (int y = 0; y < n - 1; y++) memcpy(wall + (size_t)y * n, tmp + (size_t)y * (n - 1), (size_t)(n - 1));
                free(tmp);
                gx = n - 3, gy = n - 3;
            } else if (kind == 1) {
                for (long c = 0; c < (long)n * n; c++) wall[c] = u01() < 0.25;
                for (int dy = -2; dy <= 2; dy++)
                    for (int dx = -2; dx <= 2; dx++) wall[(long)(sy + dy) * n + sx + dx] = wall[(long)(gy + dy) * n + gx + dx] = 0;
            } else {
                memset(wall, 0, (size_t)n * n);
                for (int k = 64; k < n; k += 64)
                    for (int i = 0; i < n; i++) {
                        const int door = (i % 64) >= 24 && (i % 64) < 40;
                        if (!door) wall[(long)k * n + i] = wall[(long)i * n + k] = 1;
                    }
                o.radius = 7, sx = 20, sy = 20, gx = n - 20, gy = n - 20;
            }
            const double t0 = now_ms();
            mk_path_map m;
            const int rm = mk_path_map_init(&m, wall, NULL, n, n, &o);
            const double t1 = now_ms();
            mk_path p;
            const int rf = rm ? -1 : mk_path_find(&m, sx, sy, gx, gy, &p);
            const double t2 = now_ms();
            const long long want = rm ? -2 : dijkstra_heap(&m, (int)((long)sy * n + sx), (int)((long)gy * n + gx));
            CHECK(rm == 0 && (want < 0 ? rf == MK_PATH_NONE : rf == 0 && p.cost * 16777216.0 == (double)want),
                  "1024 x 1024 %s: map %.1f ms, search %.1f ms on one core, %ld cells expanded, %d on the path, %d waypoints; cost a heap Dijkstra's",
                  name, t1 - t0, t2 - t1, rf == 0 ? p.expanded : 0L, rf == 0 ? p.n : 0, rf == 0 ? p.nw : 0);
            if (rf == 0) mk_path_free(&p);
            if (!rm) mk_path_map_free(&m);
        }
        free(wall);
    }
    { /* time of the back-out on the 1024 x 1024 rooms above, radius 7: 2000 margin cells, each backed out alone (its
         cells cleared after it, outside the timing), each its cells against the rule written out on the map here;
         then a search from one of them; the times printed, not checked */
        const int n = 1024, N = n * n;
        unsigned char *wall = calloc((size_t)N, 1), *st = calloc((size_t)N, 1);
        int *stack = malloc(sizeof(int) * (size_t)N), *todo = malloc(sizeof(int) * (size_t)N), *list = malloc(sizeof(int) * (size_t)N);
        unsigned char *mark = calloc((size_t)N, 1);
        for (int k = 64; k < n; k += 64)
            for (int i = 0; i < n; i++)
                if (!((i % 64) >= 24 && (i % 64) < 40)) wall[(long)k * n + i] = wall[(long)i * n + k] = 1;
        mk_path_opts o;
        mk_path_defaults(&o);
        o.radius = 7;
        mk_path_map m;
        const int rm = mk_path_map_init(&m, wall, NULL, n, n, &o);
        t_state = 4242ULL;
        double tb = 0;
        long walked = 0, most = 0;
        int nb = 0, out = -1, same = 1;
        for (int i = 0; !rm && nb < 2000 && i < 1000000; i++) {
            const int c = (int)(u01() * N);
            if (m.walk[c] != 2) continue;
            nb++;
            const double t0 = now_ms();
            mk_path_chain_(&m, st, c, stack);
            tb += now_ms() - t0;
            const int nl = backout_map(&m, c, mark, list);
            for (int j = 0; j < nl; j++) same &= (st[list[j]] & MK_PATH_CHAIN_) != 0, mark[list[j]] = 0;
            long k = 1;
            int nt = 0, kept = 0;
            st[c] = 0, todo[nt++] = c;
            while (nt) {
                const int u = todo[--nt];
                for (int j = 0; j < 9; j++) {
                    const int x = u % n + j % 3 - 1, y = u / n + j / 3 - 1;
                    if (j == 4 || x < 0 || y < 0 || x >= n || y >= n) continue;
                    const int q = y * n + x;
                    kept |= m.walk[q] == 1;
                    if (st[q]) st[q] = 0, todo[nt++] = q, k++;
                }
            }
            same &= k == nl;
            walked += k, most = k > most ? k : most;
            if (out < 0 && kept && c % n > 100 && c / n > 100) out = c;
        }
        int clean = 1;
        for (int c = 0; c < N; c++) clean &= !st[c];
        mk_path p;
        const double t0 = now_ms();
        const int rf = rm || out < 0 ? -1 : mk_path_find(&m, out % n, out / n, n - 20, n - 20, &p);
        const double t1 = now_ms();
        CHECK(!rm && nb == 2000 && clean && same && rf == 0,
              "1024 x 1024 rooms, radius 7: 2000 margin cells backed out in %.2f ms (%.2f us each, %.1f cells walked each, at most %ld), each the cells of the rule written out here; a search from (%d, %d) %.1f ms, %ld cells expanded",
              tb, 1e3 * tb / (nb ? nb : 1), (double)walked / (nb ? nb : 1), most, out % n, out / n, t1 - t0, rf == 0 ? p.expanded : 0L);
        if (rf == 0) mk_path_free(&p);
        if (!rm) mk_path_map_free(&m);
        free(wall), free(st), free(stack), free(todo), free(list), free(mark);
    }
    {
        /* a soft band so narrow that radius times it is 0: no soft cost, every factor 1 */
        unsigned char b[9] = {0};
        b[4] = 1;
        mk_path_opts o;
        mk_path_defaults(&o);
        o.radius = 0.5, o.soft_band = 0x1p-1074, o.soft_cost = 1;
        mk_path_map m;
        const int rm = mk_path_map_init(&m, b, NULL, 3, 3, &o);
        int one = rm == 0;
        for (int c = 0; one && c < 9; c++) one = !m.fac || m.fac[c] == 1;
        mk_path p;
        const int rf = one ? mk_path_find(&m, 0, 0, 2, 0, &p) : -1;
        CHECK(one && rf == 0 && p.cost == 2, "a soft band of 2^-1074 radii, so radius times it is 0: every factor 1, and (0, 0) to (2, 0) costs 2");
        if (rf == 0) mk_path_free(&p);
        if (!rm) mk_path_map_free(&m);
    }
    return wrong;
}
