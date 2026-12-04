/* mathkit: shortest paths for a walker on a 2-D occupancy grid: 8-connected A* with the octile heuristic, a margin of
   clearance from the walls taken from mk_edt.h's distance transform, an optional soft cost near the walls, and the path
   pulled by line of sight into waypoints a walker can follow. Header only, C23.

   mk_path_defaults   the options: a point walker (radius 0), the soft band one radius wide with an extra cost of 1 at
                      its inner edge (both MADE UP), no corner cutting.
   mk_path_map_init   a map from a grid of walls (blocked: nonzero for a wall) and optional cost factors (cost: NULL for 1
                      everywhere, else one per cell, at least 1 and finite; a wall's is not read), for a walker of the
                      options' radius: each cell's distance to the walls, the cells the walker may stand on, their cost.
                      Build it once per grid and walker; the searches only read it, so threads may share one.
   mk_path_find       the least-cost path between two cells of a map, and its waypoints.
   mk_path_clearance  a cell's clearance on a map.
   mk_path_free, mk_path_map_free.

   The grid: nx x ny cells, x fastest in memory: cell (x, y) is index y nx + x, the kit's own order (mk_edt.h's grids are
   z fastest: this grid is its mk_edt3_f32(D, 1, ny, nx), the same memory). Coordinates are in cells: cell (x, y) has its
   centre at (x, y) and covers [x - 1/2, x + 1/2] x [y - 1/2, y + 1/2]. A grid with y fastest goes in with nx and ny
   swapped and every x and y swapped (its costs too): a search there gives the same return and cost, its path the
   mirror image, though among paths of equal cost the tie rule may choose another. This holds for ends in the margin
   too (below), whenever r (1 + soft_band) is under 4095 cells (d2 is exact under 2^24; past it the two images may
   round it apart). The grid's edge is not a wall (no clearance is kept from it; block a border to make one), and paths
   stay inside it.

   Clearance. A free cell's clearance is sqrt(d2) - 1/2, d2 mk_edt3_f32's squared distance from its centre to the
   nearest wall cell's centre: the distance to the side of that wall cell, exact where the side faces the cell squarely
   (a wall along the grid), and up to (sqrt 2 - 1) / 2 = 0.21 cells more than the distance to a wall cell's corner. With
   no wall in the grid it is about 1e10. A walker of radius r stands on the cells of clearance r or more (kept); a free
   cell of clearance under r is in the margin and not walked. So a door of w free cells between two wall cells passes
   the walker only when some cell centre in it keeps r from both sides: never when w < 2 r, always when w >= 2 r + 1.

   Cost. A cell's factor is the caller's cost (1 without one) times 1 + soft_cost s, where s falls linearly from 1 at
   clearance r to 0 at clearance r + soft_band r (1 in the margin, 0 past the band; with r 0 or soft_band 0 or soft_cost
   0, s is 0): the walker pays to pass near a wall, so in a corridor narrower than 2 (r + soft_band r) it walks the
   middle. A step's cost is its length (1, or sqrt 2 diagonally) times the mean of its two cells' factors: half the
   step in each cell, each half rounded to a multiple of 2^-24 (an integer count of them), so a path's cost is an exact
   integer sum, equal paths tie exactly, and no floating-point rounding or order decides the result. On factors of 1 an
   orthogonal step costs 1 and a diagonal one 1.4142135382 (sqrt 2 to 2.4e-8). The heuristic is the octile distance in
   the same units, (max - min) + D min of |dx| and |dy|, D the diagonal step's rounded cost: the cost of a path on an
   empty grid of factors 1. Every factor of at least 1 gives every step at least that step's cost there, so h never
   exceeds the cost to the goal (admissible), and between neighbours h falls by no more than the step's cost
   (consistent): each cell is expanded once, and the goal's first expansion ends with a least-cost path.

   Steps: to the 8 neighbours on the grid. A diagonal step is refused when either of the two cells beside it is a wall
   (no corner cutting: the step's line would touch the wall's corner); with cut_corners 1 only when both are (never
   between two walls). Cells in the margin are not walls for this rule.

   Ties: the open cell expanded next is the one of least f = g + h; of equal f, the one of greatest g (nearest the goal
   by h); of those, the lowest index. No two open cells tie on all three, so the cells are expanded in one order
   whatever the heap holds or the order in which neighbours were pushed, and a cell keeps the first parent that gave its
   least g. The path and its waypoints are the same bytes on every run and machine (wlength alone goes through the C
   library's hypot).

   A start or a goal in the margin: from it the walker backs out along every branch of steepest ascent of d2, each step
   to every neighbour of the greatest d2 above its own (walls and refused diagonal steps excluded; neighbours of equal
   d2 all taken, orthogonal or diagonal), each branch until a kept cell. The cells of every branch are walked in this
   search only (the goal's toward the goal), so the search leaves by whichever exit costs least, and which cells they
   are depends on d2, r and the walls, not on the cells' order in memory: the mirror image walks the mirror's cells.
   Branches that all end in local maxima of d2 inside the margin (a corridor narrower than 2 r) leave no way out to the
   kept cells, even where a rise that is not the steepest would lead out, and the search returns MK_PATH_NONE unless
   the two ends' branches meet (a path on their cells alone).

   Waypoints. From each waypoint the path is followed while the straight segment from the waypoint to the next cell
   crosses only walked cells (each cell the segment passes through for a length; a cell it only touches at a corner
   point is held to the corner rule above) and costs no more than the path between them (its length in each cell times
   the cell's factor, against the path's own steps unrounded, within 1e-9 of them); the last cell that passed becomes
   the next waypoint. So each segment replaces a run of the path that is never shorter and never cheaper: the
   waypoints' length is at most the path's, and their cost at most the path's cost unrounded (to 1e-9; the rounded cost
   is within 6e-8 of that, half a unit on a half-step of at least 2^23). The waypoints are cells of the path, at their
   centres, the start first and the goal last. A walker on them is never off a walked cell, so on kept cells its centre
   keeps at least r less a cell's half-diagonal and the 0.21 above from every wall cell, r - 0.92 cells: pass r + 1 for
   a strict r.

   Returns: mk_path_map_init 0, or -1 for a bad argument (a NULL array, a side under 1 or over 2^30, over INT_MAX cells,
   a cost not finite or under 1, an option negative or not finite, cut_corners not 0 or 1, costs whose sum could pass
   the exact range: their total times 1.5 2^24 over 2^62) or no memory, with the map empty. mk_path_find 0 with a path;
   MK_PATH_NONE no path joins the two cells; MK_PATH_START the start outside the grid or on a wall; MK_PATH_GOAL the
   goal; -1 a bad argument (a NULL out or map) or no memory. On any return but 0 the result holds no path (n 0, NULL
   arrays). The start equal to the goal gives a path of one cell, cost 0. Free a result with mk_path_free and a map
   with mk_path_map_free, both safe after a failed call.

   Memory and time: a map takes 5 bytes a cell, 13 with factors; a search 25 bytes a cell, allocated and freed in the
   call, and expands at most every cell, each once (binary heap with decrease-key: O(N log N)); a back-out visits each
   margin cell at most once. Single-threaded but for mk_edt3_f32's lines in mk_path_map_init (mk_par.h: the same bytes
   at any thread count). */
#ifndef MK_PATH_H
#define MK_PATH_H
#include "mk_edt.h"
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

enum { MK_PATH_OK = 0, MK_PATH_NONE = 1, MK_PATH_START = 2, MK_PATH_GOAL = 3 };

typedef struct {
    double radius;    /* the walker's radius, cells: a free cell of clearance under it is not walked */
    double soft_band; /* the soft band's width past the radius, in radii */
    double soft_cost; /* the extra factor at clearance radius, falling linearly to 0 across the band */
    int cut_corners;  /* 1: a diagonal step refused only between two walls; 0: past either */
} mk_path_opts;

/* radius 0; soft_band 1 and soft_cost 1, both MADE UP (the walker pays up to twice for a step within one more radius of
   a wall); cut_corners 0 */
static inline void mk_path_defaults(mk_path_opts *o)
{
    memset(o, 0, sizeof *o);
    o->soft_band = 1, o->soft_cost = 1;
}

typedef struct {
    int nx, ny;
    mk_path_opts o;
    unsigned char *walk; /* per cell: 1 kept (walked), 2 in the margin, 0 a wall */
    float *d2;           /* per cell: the squared distance to the nearest wall cell's centre, cells^2 (0 on a wall) */
    double *fac;         /* per cell: its cost factor; NULL when every factor is 1 */
} mk_path_map;

typedef struct {
    int n;          /* cells on the path, the start and the goal included; 0 with none */
    int *cell;      /* the path's cells, the start first: index y nx + x */
    double cost;    /* its cost (exact: an integer of 2^-24) */
    double length;  /* its length in cells (orthogonal steps + sqrt 2 diagonal ones) */
    int nw;         /* waypoints, the start and the goal included */
    double *w;      /* waypoint k at (w[2 k], w[2 k + 1]), in cells: a cell's centre at its integer coordinates */
    double wlength; /* the waypoints' length */
    double wcost;   /* the waypoints' cost: each segment's length in each cell times the cell's factor */
    long expanded;  /* cells the search expanded */
} mk_path;

static inline void mk_path_free(mk_path *p)
{
    if (!p) return;
    free(p->cell), free(p->w);
    memset(p, 0, sizeof *p);
}

static inline void mk_path_map_free(mk_path_map *m)
{
    if (!m) return;
    free(m->walk), free(m->d2), free(m->fac);
    memset(m, 0, sizeof *m);
}

/* the 8 steps: the orthogonal ones first */
static const int mk_path_dx_[8] = {1, -1, 0, 0, 1, -1, 1, -1}, mk_path_dy_[8] = {0, 0, 1, -1, 1, 1, -1, -1};
#define MK_PATH_U_ 16777216.0 /* 2^24: the units of a cell's step */

/* a half-step's cost in units of 2^-24, v >= 0 the half-step's length times the cell's factor */
static inline long long mk_path_q_(double v) { return (long long)(v * MK_PATH_U_ + 0.5); }
#if defined(MK_MUTATE) && MK_MUTATE == 805
#define MK_PATH_HALFD_ 0.7071 /* planted fault: the diagonal half-step's length cut to four places */
#else
#define MK_PATH_HALFD_ 0.70710678118654752440
#endif

/* the map */
static inline int mk_path_map_init(mk_path_map *m, const unsigned char *blocked, const double *cost, int nx, int ny, const mk_path_opts *opt)
{
    if (!m) return -1;
    memset(m, 0, sizeof *m);
    mk_path_opts o;
    if (opt) o = *opt;
    else mk_path_defaults(&o);
    if (!blocked || nx < 1 || ny < 1 || nx > (1 << 30) || ny > (1 << 30) || (long)nx * ny > INT_MAX) return -1;
    if (!(o.radius >= 0 && isfinite(o.radius)) || !(o.soft_band >= 0 && isfinite(o.soft_band)) || !(o.soft_cost >= 0 && isfinite(o.soft_cost)) ||
        (o.cut_corners != 0 && o.cut_corners != 1))
        return -1;
    const long N = (long)nx * ny;
    if (cost)
        for (long c = 0; c < N; c++)
            if (!blocked[c] && !(cost[c] >= 1 && isfinite(cost[c]))) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 807
    o.radius = 0; /* planted fault: the walker's radius ignored */
#endif
    const double band = o.soft_band * o.radius; /* 0 when the product underflows: then no soft cost, as for soft_band 0 */
    const int soft = band > 0 && o.soft_cost > 0;
    m->walk = malloc((size_t)N), m->d2 = malloc(sizeof(float) * (size_t)N);
    if (cost || soft) m->fac = malloc(sizeof(double) * (size_t)N);
    if (!m->walk || !m->d2 || ((cost || soft) && !m->fac)) {
        mk_path_map_free(m);
        return -1;
    }
    for (long c = 0; c < N; c++) m->d2[c] = blocked[c] ? 0.0f : MK_EDT_FAR;
#if defined(MK_MUTATE) && MK_MUTATE == 819
    if (mk_edt3_f32(m->d2, 1, nx, ny)) { /* planted fault: the grid's sides swapped for the transform */
#else
    if (mk_edt3_f32(m->d2, 1, ny, nx)) {
#endif
        mk_path_map_free(m);
        return -1;
    }
    double total = 0;
    for (long c = 0; c < N; c++) {
        if (blocked[c]) {
            m->walk[c] = 0;
            if (m->fac) m->fac[c] = 1;
            continue;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 806
        const double cl = sqrt((double)m->d2[c]); /* planted fault: the clearance to the wall cell's centre */
#else
        const double cl = sqrt((double)m->d2[c]) - 0.5;
#endif
        m->walk[c] = cl >= o.radius ? 1 : 2;
        if (!m->fac) continue;
        double f = cost ? cost[c] : 1;
        if (soft) {
#if defined(MK_MUTATE) && MK_MUTATE == 809
            double s = 1 - cl / band; /* planted fault: the band measured from the wall, not from the radius */
#else
            double s = 1 - (cl - o.radius) / band;
#endif
            s = s > 1 ? 1 : s < 0 ? 0 : s;
#if !(defined(MK_MUTATE) && MK_MUTATE == 808) /* planted fault: no soft cost */
            f *= 1 + o.soft_cost * s;
#endif
        }
        m->fac[c] = f, total += f;
    }
    if (total * MK_PATH_U_ * 1.5 > 0x1p62) { /* a simple path's cost is under its cells' factors times sqrt 2, in units */
        mk_path_map_free(m);
        return -1;
    }
    m->nx = nx, m->ny = ny, m->o = o;
    return 0;
}

/* a cell's clearance in cells (about 1e10 with no wall in the grid); 0 on a wall; -1 outside the grid or an empty map */
static inline double mk_path_clearance(const mk_path_map *m, int x, int y)
{
    if (!m || !m->walk || x < 0 || y < 0 || x >= m->nx || y >= m->ny) return -1;
    const long c = (long)y * m->nx + x;
    return m->walk[c] ? sqrt((double)m->d2[c]) - 0.5 : 0;
}

/* a search's state per cell: bits 0-2 the step that reached it, then open, closed, and walked in this search (a chain) */
enum { MK_PATH_OPEN_ = 8, MK_PATH_SHUT_ = 16, MK_PATH_CHAIN_ = 32 };
static inline int mk_path_walked_(const mk_path_map *m, const unsigned char *st, long c) { return m->walk[c] == 1 || (m->walk[c] == 2 && (st[c] & MK_PATH_CHAIN_)); }

/* may the step k from cell (x, y) be taken past the cells beside it (diagonal steps only) */
static inline int mk_path_corner_(const mk_path_map *m, int x, int y, int k)
{
#if defined(MK_MUTATE) && MK_MUTATE == 801
    return 1 + 0 * (m->nx + x + y + k); /* planted fault: corners cut */
#else
    if (k < 4) return 1;
    const int a = m->walk[(long)y * m->nx + x + mk_path_dx_[k]] != 0, b = m->walk[(long)(y + mk_path_dy_[k]) * m->nx + x] != 0;
    return m->o.cut_corners ? a || b : a && b;
#endif
}

/* the branches a start or goal in the margin backs out along (the top comment): each of their cells marked walked in
   this search; stack: scratch of the map's cells, each pushed once */
static inline void mk_path_chain_(const mk_path_map *m, unsigned char *st, int c0, int *stack)
{
#if defined(MK_MUTATE) && MK_MUTATE == 817
    return; /* planted fault: no chain */
#endif
    if (m->walk[c0] != 2 || (st[c0] & MK_PATH_CHAIN_)) return; /* a cell walked already has its branches walked */
    const int nx = m->nx, ny = m->ny;
    int n = 0;
#if defined(MK_MUTATE) && (MK_MUTATE == 863 || MK_MUTATE == 866)
    int pushed = 0; /* planted faults 863: an end whose branches all leave at once left unwalked; 866: a back-out cut off past 8 cells */
#endif
    st[c0] |= MK_PATH_CHAIN_, stack[n++] = c0;
    while (n) {
        const int c = stack[--n], cx = c % nx, cy = c / nx;
        int up[8], nu = 0;
        float best = m->d2[c];
        for (int k = 0; k < 8; k++) {
            const int x = cx + mk_path_dx_[k], y = cy + mk_path_dy_[k];
            if (x < 0 || y < 0 || x >= nx || y >= ny) continue;
            const int q = y * nx + x;
#if defined(MK_MUTATE) && MK_MUTATE == 862
            if (!m->walk[q] || !(m->d2[q] >= m->d2[c]) || !mk_path_corner_(m, cx, cy, k)) continue; /* planted fault: steps to an equal d2 */
#else
            if (!m->walk[q] || !(m->d2[q] > m->d2[c]) || !mk_path_corner_(m, cx, cy, k)) continue;
#endif
            up[nu++] = q;
#if defined(MK_MUTATE) && MK_MUTATE == 867
            if (m->walk[q] == 2 && m->d2[q] > best) best = m->d2[q]; /* planted fault: the greatest d2 among margin cells only */
#else
            if (m->d2[q] > best) best = m->d2[q];
#endif
        }
#if defined(MK_MUTATE) && (MK_MUTATE == 860 || MK_MUTATE == 861 || MK_MUTATE == 865)
#define MK_PATH_ORTHO_(q) ((q) % nx == cx || (q) / nx == cy)
#endif
#if defined(MK_MUTATE) && (MK_MUTATE == 860 || MK_MUTATE == 865)
        /* planted fault 860: one branch, of equal d2 an orthogonal step first, then the lowest index; 865: so past c0 */
        if (MK_MUTATE == 860 || c != c0) {
            int b = -1;
            for (int i = 0; i < nu; i++)
                if (m->d2[up[i]] == best && (b < 0 || (MK_PATH_ORTHO_(up[i]) && !MK_PATH_ORTHO_(up[b])) || (MK_PATH_ORTHO_(up[i]) == MK_PATH_ORTHO_(up[b]) && up[i] < up[b]))) b = i;
            if (b >= 0) up[0] = up[b], nu = 1;
        }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 861
        int orth = 0; /* planted fault: of equal d2 the orthogonal steps only, when there are any */
        for (int i = 0; i < nu; i++) orth |= m->d2[up[i]] == best && MK_PATH_ORTHO_(up[i]);
#endif
        for (int i = 0; i < nu; i++) {
            const int q = up[i];
#if defined(MK_MUTATE) && MK_MUTATE == 818
            if (m->walk[q] != 2 || (st[q] & MK_PATH_CHAIN_)) continue; /* planted fault: every margin cell reached by ascent, not the steepest */
#elif defined(MK_MUTATE) && MK_MUTATE == 868
            if (!(m->d2[q] >= best - 1) || m->walk[q] != 2 || (st[q] & MK_PATH_CHAIN_)) continue; /* planted fault: d2 within 1 of the greatest */
#elif defined(MK_MUTATE) && MK_MUTATE == 869
            if (m->d2[q] == best && m->walk[q] == 1) return; /* planted fault: the walk ends at the first kept cell reached */
            if (m->d2[q] != best || (st[q] & MK_PATH_CHAIN_)) continue;
#else
            if (m->d2[q] != best || m->walk[q] != 2 || (st[q] & MK_PATH_CHAIN_)) continue; /* a kept cell ends its branch */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 861
            if (orth && !MK_PATH_ORTHO_(q)) continue;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 866
            if (pushed >= 8) continue;
#endif
            st[q] |= MK_PATH_CHAIN_, stack[n++] = q;
#if defined(MK_MUTATE) && (MK_MUTATE == 863 || MK_MUTATE == 866)
            pushed++;
#endif
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 863
    if (!pushed) st[c0] &= (unsigned char)~MK_PATH_CHAIN_;
#endif
#if defined(MK_MUTATE) && (MK_MUTATE == 860 || MK_MUTATE == 861 || MK_MUTATE == 865)
#undef MK_PATH_ORTHO_
#endif
}

/* is open cell a expanded before open cell b: least f, then greatest g, then lowest index */
static inline int mk_path_before_(long long fa, long long ga, int a, long long fb, long long gb, int b)
{
#if defined(MK_MUTATE) && MK_MUTATE == 802
    (void)ga, (void)gb, (void)a, (void)b;
    return fa < fb; /* planted fault: of equal f, whichever the heap holds first */
#elif defined(MK_MUTATE) && MK_MUTATE == 803
    return fa != fb ? fa < fb : ga != gb ? ga < gb : a < b; /* planted fault: of equal f, the least g */
#else
    return fa != fb ? fa < fb : ga != gb ? ga > gb : a < b;
#endif
}

/* the open set: a binary heap of cells hc with their f in hf; pos[c] a cell's slot */
static inline void mk_path_up_(int *hc, long long *hf, int *pos, const long long *g, int i)
{
    const int c = hc[i];
    const long long f = hf[i];
    while (i > 0) {
        const int p = (i - 1) / 2;
        if (!mk_path_before_(f, g[c], c, hf[p], g[hc[p]], hc[p])) break;
        hc[i] = hc[p], hf[i] = hf[p], pos[hc[i]] = i, i = p;
    }
    hc[i] = c, hf[i] = f, pos[c] = i;
}
static inline void mk_path_down_(int *hc, long long *hf, int *pos, const long long *g, int n, int i)
{
    const int c = hc[i];
    const long long f = hf[i];
    for (;;) {
        int k = 2 * i + 1;
        if (k >= n) break;
        if (k + 1 < n && mk_path_before_(hf[k + 1], g[hc[k + 1]], hc[k + 1], hf[k], g[hc[k]], hc[k])) k++;
        if (!mk_path_before_(hf[k], g[hc[k]], hc[k], f, g[c], c)) break;
        hc[i] = hc[k], hf[i] = hf[k], pos[hc[i]] = i, i = k;
    }
    hc[i] = c, hf[i] = f, pos[c] = i;
}

/* the segment from cell c0's centre to cell c1's: 1 when it crosses only walked cells, a corner point under the corner
   rule; *cost its length in each cell times the cell's factor (its length with no factors) */
static inline int mk_path_los_(const mk_path_map *m, const unsigned char *st, int c0, int c1, double *cost)
{
    const int nx = m->nx;
    int x = c0 % nx, y = c0 / nx;
    const int dx = c1 % nx - x, dy = c1 / nx - y, sx = dx > 0 ? 1 : -1, sy = dy > 0 ? 1 : -1;
    const long long ax = dx < 0 ? -(long long)dx : dx, ay = dy < 0 ? -(long long)dy : dy;
    long long kx = 0, ky = 0;
    double tp = 0, sum = 0;
    if (cost) *cost = (double)INFINITY;
    while (kx < ax || ky < ay) {
        /* the next grid line crossed: x's at t = (2 kx + 1) / (2 ax), y's at (2 ky + 1) / (2 ay); both at once is a corner */
        const long long cmp = kx == ax ? 1 : ky == ay ? -1 : (2 * kx + 1) * ay - (2 * ky + 1) * ax;
        const double t = cmp <= 0 ? (double)(2 * kx + 1) / (double)(2 * ax) : (double)(2 * ky + 1) / (double)(2 * ay);
        if (m->fac) sum += m->fac[(long)y * nx + x] * (t - tp);
        int minor = 0;
        if (cmp == 0) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 810) /* planted fault: the cells beside a corner point not looked at */
            const int a = m->walk[(long)y * nx + x + sx] != 0, b = m->walk[(long)(y + sy) * nx + x] != 0;
            if (m->o.cut_corners ? !(a || b) : !(a && b)) return 0;
#endif
            x += sx, y += sy, kx++, ky++;
        } else if (cmp < 0) x += sx, kx++, minor = ax < ay;
        else y += sy, ky++, minor = ay < ax;
#if defined(MK_MUTATE) && MK_MUTATE == 811
        if (minor) { tp = t; continue; } /* planted fault: a cell entered by a step of the minor axis not looked at (Bresenham's cells) */
#endif
        (void)minor;
        if (!mk_path_walked_(m, st, (long)y * nx + x)) return 0;
        tp = t;
    }
    if (cost) {
        const double len = sqrt((double)(ax * ax + ay * ay));
        *cost = m->fac ? (sum + m->fac[c1] * (1 - tp)) * len : len;
    }
    return 1;
}

/* the cost of one step of the path between cells a and b (neighbours), unrounded */
static inline double mk_path_step_(const mk_path_map *m, int a, int b)
{
    const double len = a % m->nx != b % m->nx && a / m->nx != b / m->nx ? sqrt(2.0) : 1.0;
    return m->fac ? len * (m->fac[a] + m->fac[b]) * 0.5 : len;
}

/* mk_path_find with the neighbours taken in the order perm (a permutation of 0 to 7; NULL: 0 to 7) */
static inline int mk_path_find_(const mk_path_map *m, int sx, int sy, int gx, int gy, mk_path *out, const int *perm)
{
    if (!out) return -1;
    memset(out, 0, sizeof *out);
    if (!m || !m->walk || !m->d2 || m->nx < 1 || m->ny < 1) return -1;
    const int nx = m->nx, ny = m->ny;
#if defined(MK_MUTATE) && MK_MUTATE == 815
    if (sx < 0 || sy < 0 || sx > nx || sy >= ny || !m->walk[(long)sy * nx + sx]) return MK_PATH_START; /* planted fault: x = nx let in */
#else
    if (sx < 0 || sy < 0 || sx >= nx || sy >= ny || !m->walk[(long)sy * nx + sx]) return MK_PATH_START;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 814
    if (gx < 0 || gy < 0 || gx >= nx || gy >= ny) return MK_PATH_GOAL;
    if (!m->walk[(long)gy * nx + gx]) return MK_PATH_NONE; /* planted fault: a goal on a wall read as no path */
#else
    if (gx < 0 || gy < 0 || gx >= nx || gy >= ny || !m->walk[(long)gy * nx + gx]) return MK_PATH_GOAL;
#endif
    const long N = (long)nx * ny;
    const int s = sy * nx + sx, t = gy * nx + gx;
    unsigned char *st = calloc((size_t)N, 1);
    long long *g = malloc(sizeof(long long) * (size_t)N), *hf = malloc(sizeof(long long) * (size_t)N);
    int *pos = malloc(sizeof(int) * (size_t)N), *hc = malloc(sizeof(int) * (size_t)N);
    int rc = -1;
    if (!st || !g || !hf || !pos || !hc) goto done;
#if defined(MK_MUTATE) && MK_MUTATE == 864
    mk_path_chain_(m, st, s, hc); /* planted fault: the goal's branches not walked */
#else
    mk_path_chain_(m, st, s, hc), mk_path_chain_(m, st, t, hc);
#endif
    const long long U = (long long)MK_PATH_U_, HO = mk_path_q_(0.5), HD = mk_path_q_(MK_PATH_HALFD_), D = 2 * HD;
    int hn = 0, found = 0;
    long expanded = 0;
#define MK_PATH_H_(c) ((long long)(abs((c) % nx - gx) > abs((c) / nx - gy) ? abs((c) % nx - gx) - abs((c) / nx - gy) : abs((c) / nx - gy) - abs((c) % nx - gx)) * U + \
                       (long long)(abs((c) % nx - gx) < abs((c) / nx - gy) ? abs((c) % nx - gx) : abs((c) / nx - gy)) * D)
    g[s] = 0, st[s] |= MK_PATH_OPEN_, hc[0] = s, hf[0] = MK_PATH_H_(s), pos[s] = 0, hn = 1;
    while (hn) {
        const int c = hc[0];
        if (--hn) hc[0] = hc[hn], hf[0] = hf[hn], pos[hc[0]] = 0, mk_path_down_(hc, hf, pos, g, hn, 0);
        st[c] = (unsigned char)((st[c] & ~MK_PATH_OPEN_) | MK_PATH_SHUT_), expanded++;
        if (c == t) {
            found = 1;
            break;
        }
        const int cx = c % nx, cy = c / nx;
        const long long co = m->fac ? mk_path_q_(0.5 * m->fac[c]) : HO, cd = m->fac ? mk_path_q_(MK_PATH_HALFD_ * m->fac[c]) : HD;
        for (int i = 0; i < 8; i++) {
            const int k = perm ? perm[i] : i, x = cx + mk_path_dx_[k], y = cy + mk_path_dy_[k];
            if (x < 0 || y < 0 || x >= nx || y >= ny) continue;
            const int q = y * nx + x;
            if ((st[q] & MK_PATH_SHUT_) || !mk_path_walked_(m, st, q) || !mk_path_corner_(m, cx, cy, k)) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 804
            const long long step = k < 4 ? 2 * (m->fac ? mk_path_q_(0.5 * m->fac[q]) : HO) : 2 * (m->fac ? mk_path_q_(MK_PATH_HALFD_ * m->fac[q]) : HD); /* planted fault: the cell entered only */
            (void)co, (void)cd;
#else
            const long long step = k < 4 ? co + (m->fac ? mk_path_q_(0.5 * m->fac[q]) : HO) : cd + (m->fac ? mk_path_q_(MK_PATH_HALFD_ * m->fac[q]) : HD);
#endif
            const long long ng = g[c] + step;
#if defined(MK_MUTATE) && MK_MUTATE == 800
            const long long hq = 2 * MK_PATH_H_(q); /* planted fault: the heuristic doubled */
#else
            const long long hq = MK_PATH_H_(q);
#endif
            if (st[q] & MK_PATH_OPEN_) {
                if (ng >= g[q]) continue;
                g[q] = ng, st[q] = (unsigned char)((st[q] & ~7) | k), hf[pos[q]] = ng + hq;
#if !(defined(MK_MUTATE) && MK_MUTATE == 816) /* planted fault: a lowered cell left where it was in the heap */
                mk_path_up_(hc, hf, pos, g, pos[q]);
#endif
            } else {
                g[q] = ng, st[q] = (unsigned char)((st[q] & ~7) | k | MK_PATH_OPEN_);
                hc[hn] = q, hf[hn] = ng + hq, pos[q] = hn, mk_path_up_(hc, hf, pos, g, hn), hn++;
            }
        }
    }
#undef MK_PATH_H_
    out->expanded = expanded;
    if (!found) {
        rc = MK_PATH_NONE;
        goto done;
    }
    int n = 1;
    for (int c = t; c != s; c -= mk_path_dy_[st[c] & 7] * nx + mk_path_dx_[st[c] & 7]) n++;
    out->cell = malloc(sizeof(int) * (size_t)n);
    if (!out->cell) goto done;
    long nd = 0;
    {
        int i = n - 1;
        for (int c = t;; c -= mk_path_dy_[st[c] & 7] * nx + mk_path_dx_[st[c] & 7]) {
#if defined(MK_MUTATE) && MK_MUTATE == 813
            out->cell[n - 1 - i] = c, i--; /* planted fault: the goal first */
#else
            out->cell[i--] = c;
#endif
            if (c == s) break;
            nd += (st[c] & 7) >= 4;
        }
    }
    out->n = n, out->cost = (double)g[t] / MK_PATH_U_, out->length = (double)(n - 1 - nd) + (double)nd * sqrt(2.0);
    /* the waypoints: pos holds the path's indices of them */
    int nw = 0;
    pos[nw++] = 0;
    if (n > 1) {
        int a = 0, k = 1;
        double run = mk_path_step_(m, out->cell[0], out->cell[1]);
        while (k < n - 1) {
            const double rj = run + mk_path_step_(m, out->cell[k], out->cell[k + 1]);
            double sc;
            const int see = mk_path_los_(m, st, out->cell[a], out->cell[k + 1], &sc);
#if defined(MK_MUTATE) && MK_MUTATE == 812
            if (see) { /* planted fault: a segment taken however much it costs */
#else
            if (see && (!m->fac || sc <= rj * (1 + 1e-9))) {
#endif
                k++, run = rj;
                continue;
            }
            pos[nw++] = k, a = k, k = a + 1, run = mk_path_step_(m, out->cell[a], out->cell[k]);
        }
        pos[nw++] = n - 1;
    }
    out->w = malloc(sizeof(double) * 2 * (size_t)nw);
    if (!out->w) goto done;
    out->nw = nw;
    for (int i = 0; i < nw; i++) {
        const int c = out->cell[pos[i]];
        out->w[2 * i] = c % nx, out->w[2 * i + 1] = c / nx;
        if (i) {
            double sc;
            mk_path_los_(m, st, out->cell[pos[i - 1]], c, &sc);
            out->wlength += hypot(out->w[2 * i] - out->w[2 * i - 2], out->w[2 * i + 1] - out->w[2 * i - 1]), out->wcost += sc;
        }
    }
    rc = 0;
done:
    if (rc) {
        const long e = out->expanded;
        mk_path_free(out);
        out->expanded = e;
    }
    free(st), free(g), free(hf), free(pos), free(hc);
    return rc;
}

/* the least-cost path from cell (sx, sy) to cell (gx, gy) of map m, and its waypoints, into out (the top comment) */
static inline int mk_path_find(const mk_path_map *m, int sx, int sy, int gx, int gy, mk_path *out) { return mk_path_find_(m, sx, sy, gx, gy, out, NULL); }
#endif
