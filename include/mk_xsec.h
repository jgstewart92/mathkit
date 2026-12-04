/* mathkit: the static capacitance and inductance of a straight transmission line of any cross-section, each between
   two bounds. Conductors and dielectrics are closed contours in the plane. The conductors are perfect, the dielectrics
   lossless and nonmagnetic. The plane is open: it goes on to infinity with opts.eps_bg. A shield is a conductor with a
   hole, and nothing outside it costs anything.
     mk_xsec_solve    contours -> C and C0 (F/m), the capacitance matrices with and without the dielectrics, as bounds
     mk_xsec_reduce   chosen signals; the other conductors grounded or floating -> C (F/m) and L (H/m)
     mk_xsec_line     one signal: impedance, delay, effective permittivity
     mk_xsec_pair     two signals: the differential and the common mode, the odd and even impedance
   Bounds. v' C v, twice the energy of the potentials v, is the least of the integral of eps |grad u|^2 over fields u with
   those potentials (Dirichlet), and the greatest of 2 v'q minus the integral of |D|^2 / eps over divergence-free D with charges
   q (Thomson). Any continuous u gives a matrix above C and any D = curl psi one below it, in the sense of quadratic
   forms, so every mode, every reduced matrix and every impedance is bracketed too, whatever the mesh and wherever the
   linear solver stopped. Both fields are linear on one mesh of triangles. psi has a jump of q_j along a path from
   conductor surface j to another, which is a jump along crossed edges here: no cut in the mesh. The energies, the
   bounds and the weights are exact but for rounding (about 1e-12). The bracket is for the polygons given: a circle
   drawn as a regular n-gon is another shape (README).
   Grading. The squared difference of the two fields, integrated over a triangle, summed over the mesh is exactly the
   distance between the bounds (Prager and Synge). The triangles that hold most of it are bisected at the longest edge
   of their neighbourhood, with Delaunay flips (Rivara), until the bracket is as narrow as opts.tol: no hand-set
   grading at corners, gaps or thin layers. The distance falls as one over the number of triangles, corners or not.
   Infinity. A twelve-sided polygon about the drawing is glued to a second copy of its inside, the image of its outside
   under x -> x / g(x)^2, g(x) = 1 on the polygon and proportional to distance along every ray. In a sector of the polygon
   with the normal of its side as second axis and m = x1 / x2, the energy density eps |grad u|^2 becomes
   eps ((1 + 4 m^2) u1^2 + 4 m u1 u2 + u2^2), of determinant 1, for psi too. Infinity is an ordinary node, so there is no
   far wall and no truncation. The total charge is zero, as a line's is.
   The drawing. Vertices closer than opts.snap times the drawing's diagonal become one; a vertex within half of that of
   an edge splits it: bodies that tile with gaps or overlaps of rounding size share their edges. The bounds are the
   moved points' then, so a point moved by more than opts.tol of its body's size is refused (MK_XSEC_SNAP). The size is
   twice the area of the body's smallest loop over the loop's length: a wire's radius, a strip's thickness. Where bodies cover each
   other the higher priority stands. The faces are triangulated by mk_poly2_triangulate.
   Serial but for the linear solver's threads (mk_par.h). Header only, C23. */
#ifndef MK_XSEC_H
#define MK_XSEC_H
#include "mk_amg.h"
#include "mk_fem.h"
#include "mk_hull2.h"
#include "mk_linalg.h"
#include "mk_poly2_mesh.h"
#include "mk_quad.h"
#include "mk_sparse.h"
#include "mk_tline.h"
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* One body: loops of points, inside where an odd number of them go round (an outline and its holes, in any order and
   sense). Loop l is xy[2 i] .. for i from end[l - 1] (0) to end[l] - 1, and its last point repeats its first. */
typedef struct {
    const double *xy;
    const int *end;
    int loops;
    int net;      /* the conductor it is part of, 0 .. n - 1, or -1: a dielectric. Bodies of one net are at one potential */
    double eps;   /* relative permittivity of a dielectric; not read for a conductor */
    int priority; /* where bodies cover each other the highest stands; equal ones must be the same material */
} mk_xsec_body;

typedef struct {
    double eps_bg; /* relative permittivity where no body is (1) */
    double tol;    /* (upper - lower) / lower of every quadratic form of C and of C0 (1e-3); an impedance's follows */
    double snap;   /* of the drawing's diagonal (1e-7) */
    int max_nodes; /* stop there, with the bounds reached (400000) */
} mk_xsec_opts;
static inline mk_xsec_opts mk_xsec_defaults(void) { return (mk_xsec_opts){1, 1e-3, 1e-7, 400000}; }

enum {
    MK_XSEC_OK = 0,
    MK_XSEC_WIDE = 1,     /* max_nodes reached: the bounds hold, wider than tol */
    MK_XSEC_ARG = -1,     /* an argument: sizes, options, a coordinate not finite, nets not 0 .. n - 1, fewer than 2 or more than 4096 (or as many pieces of conductor) */
    MK_XSEC_EPS = -2,     /* a permittivity that is not positive and finite */
    MK_XSEC_OPEN = -3,    /* a loop whose last point is not its first, or of fewer than three sides */
    MK_XSEC_EMPTY = -4,   /* a body without area, or a net wholly under other bodies */
    MK_XSEC_CROSS = -5,   /* contours that cross, or one that crosses itself */
    MK_XSEC_OVERLAP = -6, /* two materials of one priority at one place */
    MK_XSEC_TOUCH = -7,   /* two nets touch */
    MK_XSEC_MEM = -8,     /* no memory */
    MK_XSEC_SOLVE = -9,   /* the arithmetic failed: triangles too thin to have an area, a solver breakdown */
    MK_XSEC_SNAP = -10    /* snap moved a body's points by more than tol of its size: a smaller snap, or draw what nearly meets as one */
};

/* n nets. Every matrix is n x n: the charge on i (C/m) at 1 V on j, all the others at 0, with rows that sum to 0, so any
   net is the reference: leave out its row and column. lo and hi bound the quadratic forms, not the entries. */
typedef struct {
    int n;
    double *c, *c_lo, *c_hi;    /* with the dielectrics; c is the mean of the bounds */
    double *c0, *c0_lo, *c0_hi; /* in vacuum */
    double err, err0;           /* greatest (hi - lo) / lo of C's quadratic forms, and of C0's */
    int nodes, triangles, steps;
    double eps;                 /* the permittivity, when there is one wherever there is field: C = eps C0; else 0 */
} mk_xsec;
static inline void mk_xsec_free(mk_xsec *x) { if (x) { free(x->c); *x = (mk_xsec){0}; } }

/* ---- the drawing: points on an integer grid, stored in doubles ---- */
#define MK_XS_GRID_ 0x1p44
enum { MK_XS_SIDES_ = 12, MK_XS_NETS_ = 4096 }; /* nets, and separate pieces of conductor: their matrices are dense */
typedef struct { int a, b, body; } mk_xs_edge_; /* a < b; body -1: the polygon about the drawing */
typedef struct {
    double *p;       /* 2 a point */
    int np;
    mk_xs_edge_ *e;  /* sorted; an edge once for each body it bounds */
    int ne;
    int far0;        /* the first of the polygon's points */
    double scale;    /* grid units per unit of length */
    double *size, *moved; /* of each body, in grid units: its smallest loop's, and the farthest a point was moved */
} mk_xs_draw_;
static inline void mk_xs_draw_free_(mk_xs_draw_ *d) { free(d->p), free(d->e), free(d->size); *d = (mk_xs_draw_){0}; }
static inline void *mk_xs_new_(size_t n, size_t s) { return n && s > SIZE_MAX / 2 / n ? NULL : calloc(n ? n : 1, s); }

typedef struct { double x, y; int i; } mk_xs_pt_;
static inline int mk_xs_pt_cmp_(const void *u, const void *v)
{
    const mk_xs_pt_ *a = u, *b = v;
    if (a->x != b->x) return a->x < b->x ? -1 : 1;
    if (a->y != b->y) return a->y < b->y ? -1 : 1;
    return (a->i > b->i) - (a->i < b->i);
}
static inline int mk_xs_edge_cmp_(const void *u, const void *v)
{
    const mk_xs_edge_ *a = u, *b = v;
    if (a->a != b->a) return a->a < b->a ? -1 : 1;
    if (a->b != b->b) return a->b < b->b ? -1 : 1;
    return (a->body > b->body) - (a->body < b->body);
}
static inline mk_xs_edge_ mk_xs_edge_of_(int a, int b, int body) { return a < b ? (mk_xs_edge_){a, b, body} : (mk_xs_edge_){b, a, body}; }

/* bodies' points to the grid, points within tol of one another made one, the polygon about them */
static inline int mk_xs_draw_points_(mk_xs_draw_ *d, int nb, const mk_xsec_body *B, double snap, double *tol, int *bad)
{
    double lo[2] = {HUGE_VAL, HUGE_VAL}, hi[2] = {-HUGE_VAL, -HUGE_VAL};
    long total = 0;
    for (int b = 0; b < nb; b++) {
        *bad = b;
        if (B[b].loops < 1 || !B[b].xy || !B[b].end) return MK_XSEC_ARG;
        for (int l = 0, i0 = 0; l < B[b].loops; i0 = B[b].end[l++]) {
            const int i1 = B[b].end[l];
            if (i1 < i0) return MK_XSEC_ARG;
            for (int i = i0; i < i1; i++)
                for (int a = 0; a < 2; a++) {
                    const double x = B[b].xy[2L * i + a];
                    if (!(fabs(x) <= 1e150)) return MK_XSEC_ARG;
                    lo[a] = fmin(lo[a], x), hi[a] = fmax(hi[a], x);
                }
            if (i1 - i0 < 4) return MK_XSEC_OPEN;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3230)
            if (B[b].xy[2L * i0] != B[b].xy[2L * i1 - 2] || B[b].xy[2L * i0 + 1] != B[b].xy[2L * i1 - 1]) return MK_XSEC_OPEN;
#endif
            total += i1 - i0 - 1;
        }
    }
    *bad = -1;
    if (total > INT_MAX / 64) return MK_XSEC_ARG;
    const double c[2] = {.5 * lo[0] + .5 * hi[0], .5 * lo[1] + .5 * hi[1]}, half = .5 * fmax(hi[0] - lo[0], hi[1] - lo[1]);
    if (!(half > 1e-150)) { *bad = 0; return MK_XSEC_EMPTY; }
    int ex;
    (void)frexp(half, &ex);
    d->scale = scalbn(MK_XS_GRID_, -ex); /* the drawing within +-2^44 */
    const int n = (int)total;
    d->p = mk_xs_new_(2 * ((size_t)n + MK_XS_SIDES_), sizeof *d->p);
    d->e = mk_xs_new_((size_t)n + MK_XS_SIDES_, sizeof *d->e);
    d->size = mk_xs_new_(2 * (size_t)nb, sizeof *d->size);
    mk_xs_pt_ *o = mk_xs_new_((size_t)n, sizeof *o);
    int *rep = mk_xs_new_((size_t)n, sizeof *rep);
    if (!d->p || !d->e || !d->size || !o || !rep) { free(o), free(rep); return MK_XSEC_MEM; }
    double r2 = 0;
    for (int b = 0, k = 0; b < nb; b++)
        for (int l = 0, i0 = 0; l < B[b].loops; i0 = B[b].end[l++]) {
            const int first = k, m = B[b].end[l] - i0 - 1;
            for (int i = 0; i < m; i++, k++) {
                const double *q = B[b].xy + 2L * (i0 + i), x = rint((q[0] - c[0]) * d->scale), y = rint((q[1] - c[1]) * d->scale);
                o[k] = (mk_xs_pt_){x, y, k};
                d->p[2 * k] = x, d->p[2 * k + 1] = y;
                r2 = fmax(r2, x * x + y * y);
                d->e[d->ne++] = (mk_xs_edge_){k, i + 1 < m ? k + 1 : first, b};
            }
        }
    *tol = fmax(2, snap * hypot(hi[0] - lo[0], hi[1] - lo[1]) * d->scale); /* at least the grid's own rounding */
    qsort(o, (size_t)n, sizeof *o, mk_xs_pt_cmp_);
    for (int i = 0; i < n; i++) {
        int r = o[i].i;
        for (int j = i - 1; j >= 0 && o[i].x - o[j].x <= *tol; j--)
            if (rep[o[j].i] == o[j].i && hypot(o[i].x - o[j].x, o[i].y - o[j].y) <= *tol) { r = o[j].i; break; }
        rep[o[i].i] = r;
    }
    d->moved = d->size + nb;
    for (int b = 0, k = 0; b < nb; b++) {
        d->size[b] = HUGE_VAL;
        for (int l = 0, i0 = 0; l < B[b].loops; i0 = B[b].end[l++]) {
            double area = 0, len = 0, v[2] = {0, 0}, v0[2] = {0, 0};
            for (int i = i0; i < B[b].end[l]; i++) {
                const double p[2] = {(B[b].xy[2L * i] - c[0]) * d->scale, (B[b].xy[2L * i + 1] - c[1]) * d->scale};
                if (i == i0) memcpy(v0, p, sizeof p);
                else area += (v[0] - v0[0]) * (p[1] - v0[1]) - (v[1] - v0[1]) * (p[0] - v0[0]), len += hypot(p[0] - v[0], p[1] - v[1]);
                memcpy(v, p, sizeof p);
                if (i + 1 < B[b].end[l]) d->moved[b] = fmax(d->moved[b], hypot(d->p[2 * rep[k]] - p[0], d->p[2 * rep[k] + 1] - p[1])), k++;
            }
            if (area != 0) d->size[b] = fmin(d->size[b], fabs(area) / len);
        }
    }
    int m = 0;
    for (int i = 0; i < d->ne; i++) {
        const int a = rep[d->e[i].a], b = rep[d->e[i].b];
        if (a != b) d->e[m++] = mk_xs_edge_of_(a, b, d->e[i].body);
    }
    d->ne = m, d->np = n, d->far0 = n;
    for (int k = 0; k < MK_XS_SIDES_; k++) { /* 1.5 times the farthest point's distance (MADE UP) */
        const double t = 2 * MK_TLINE_PI_ * k / MK_XS_SIDES_, r = 1.5 * sqrt(r2);
        d->p[2 * d->np] = rint(r * cos(t)), d->p[2 * d->np + 1] = rint(r * sin(t)), d->np++;
        d->e[d->ne++] = mk_xs_edge_of_(n + k, n + (k + 1) % MK_XS_SIDES_, -1);
    }
    free(o), free(rep);
    return 0;
}

/* each edge split at the points within half of tol of it, until none is; then each body's edges once, those it has twice
   gone. Points are more than tol apart, so a side is always shorter than the edge it comes from: this ends. */
static inline int mk_xs_draw_split_(mk_xs_draw_ *d, double tol)
{
    tol *= .5;
    int rc = MK_XSEC_MEM, cap = d->ne, no = 0;
    char *used = mk_xs_new_((size_t)d->np, 1);
    mk_xs_pt_ *o = mk_xs_new_((size_t)d->np, sizeof *o), *on = mk_xs_new_((size_t)d->np, sizeof *on);
    if (!used || !o || !on) goto done;
    for (int i = 0; i < d->ne; i++) used[d->e[i].a] = used[d->e[i].b] = 1;
    for (int i = 0; i < d->np; i++) if (used[i]) o[no++] = (mk_xs_pt_){d->p[2 * i], d->p[2 * i + 1], i};
    qsort(o, (size_t)no, sizeof *o, mk_xs_pt_cmp_);
    for (int i = 0; i < d->ne; i++) /* an edge appended, or cut short here, is looked at again: i stays until it is whole */
        for (;;) {
            const mk_xs_edge_ e = d->e[i];
            const double ax = d->p[2 * e.a], ay = d->p[2 * e.a + 1], dx = d->p[2 * e.b] - ax, dy = d->p[2 * e.b + 1] - ay, len = hypot(dx, dy);
            const double x0 = fmin(ax, ax + dx) - tol, x1 = fmax(ax, ax + dx) + tol, y0 = fmin(ay, ay + dy) - tol, y1 = fmax(ay, ay + dy) + tol;
            int l = 0, h = no, m = 0;
            while (l < h) { const int q = l + (h - l) / 2; if (o[q].x < x0) l = q + 1; else h = q; }
            for (; l < no && o[l].x <= x1; l++) {
                if (o[l].y < y0 || o[l].y > y1 || o[l].i == e.a || o[l].i == e.b) continue;
                const double px = o[l].x - ax, py = o[l].y - ay, t = (px * dx + py * dy) / len;
                if (!(t > 0 && t < len && fabs(dx * py - dy * px) <= tol * len)) continue;
                on[m++] = (mk_xs_pt_){t, 0, o[l].i};
                if (e.body >= 0) d->moved[e.body] = fmax(d->moved[e.body], fabs(dx * py - dy * px) / len);
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3232
            m = 0;
#endif
            if (!m) break;
            qsort(on, (size_t)m, sizeof *on, mk_xs_pt_cmp_);
            if (d->ne + m > cap) {
                if (d->ne > INT_MAX / 128 - m) { rc = MK_XSEC_ARG; goto done; }
                cap = 2 * (d->ne + m);
                mk_xs_edge_ *g = realloc(d->e, (size_t)cap * sizeof *g);
                if (!g) goto done;
                d->e = g;
            }
            d->e[i] = mk_xs_edge_of_(e.a, on[0].i, e.body);
            for (int k = 0; k < m; k++) d->e[d->ne++] = mk_xs_edge_of_(on[k].i, k + 1 < m ? on[k + 1].i : e.b, e.body);
        }
    qsort(d->e, (size_t)d->ne, sizeof *d->e, mk_xs_edge_cmp_);
    int m = 0;
    for (int i = 0; i < d->ne;) {
        int j = i + 1;
        while (j < d->ne && !mk_xs_edge_cmp_(d->e + i, d->e + j)) j++;
        if ((j - i) & 1) d->e[m++] = d->e[i];
        i = j;
    }
    d->ne = m;
    rc = 0;
done:
    free(used), free(o), free(on);
    return rc;
}

typedef struct { double x0, x1, y0, y1; int a, b, body; } mk_xs_box_;
static inline int mk_xs_box_cmp_(const void *u, const void *v)
{
    const mk_xs_box_ *a = u, *b = v;
    if (a->x0 != b->x0) return a->x0 < b->x0 ? -1 : 1;
    return a->a != b->a ? (a->a > b->a) - (a->a < b->a) : (a->b > b->b) - (a->b < b->b);
}
static inline int mk_xs_draw_cross_(const mk_xs_draw_ *d, int *bad)
{
    mk_xs_box_ *q = mk_xs_new_((size_t)d->ne, sizeof *q);
    if (!q) return MK_XSEC_MEM;
    int n = 0, rc = 0;
    for (int i = 0; i < d->ne; i++) {
        if (i && d->e[i].a == d->e[i - 1].a && d->e[i].b == d->e[i - 1].b) continue;
        const double *a = d->p + 2 * d->e[i].a, *b = d->p + 2 * d->e[i].b;
        q[n++] = (mk_xs_box_){fmin(a[0], b[0]), fmax(a[0], b[0]), fmin(a[1], b[1]), fmax(a[1], b[1]), d->e[i].a, d->e[i].b, d->e[i].body};
    }
    qsort(q, (size_t)n, sizeof *q, mk_xs_box_cmp_);
    for (int i = 0; i < n && !rc; i++)
        for (int j = i + 1; j < n && q[j].x0 <= q[i].x1; j++) {
            if (q[j].y0 > q[i].y1 || q[j].y1 < q[i].y0 || q[i].a == q[j].a || q[i].a == q[j].b || q[i].b == q[j].a || q[i].b == q[j].b) continue;
            const double *a = d->p + 2 * q[i].a, *b = d->p + 2 * q[i].b, *e = d->p + 2 * q[j].a, *f = d->p + 2 * q[j].b;
#if defined(MK_MUTATE) && MK_MUTATE == 3233
            if (mk_orient2(a, b, e) * mk_orient2(a, b, f) < -1 && mk_orient2(e, f, a) < -1) { /* never */
#else
            if (mk_orient2(a, b, e) * mk_orient2(a, b, f) <= 0 && mk_orient2(e, f, a) * mk_orient2(e, f, b) <= 0) {
#endif
                *bad = q[j].body > q[i].body ? q[j].body : q[i].body, rc = MK_XSEC_CROSS;
                break;
            }
        }
    free(q);
    return rc;
}

/* ---- the mesh: triangles wound one way on a closed surface, a disk and the mirrored image of its outside ---- */
typedef struct {
    double *x;                /* 2 a node */
    int *piece;               /* the connected piece of conductor a node is on, or -1 */
    int n, ncap;
    int (*v)[3], (*adj)[3];   /* adj[t][k], across the edge from v[k] to v[k + 1]: 3 u + l, or -1 - the piece there */
    double *eps;
    int *side, *comp, *ver;   /* the polygon's side of a triangle outside it, or -1; the connected region; changes made */
    int nt, tcap;
    double far[MK_XS_SIDES_][2]; /* the sides' unit normals */
    double gx[6], gw[6];         /* Gauss's points and weights on [-1, 1] */
    int *loop;                /* 2 each: the region and the piece, sorted; a region's first is its base */
    int nl, npiece, *net;     /* a piece's net */
} mk_xs_mesh_;
static inline void mk_xs_mesh_free_(mk_xs_mesh_ *m)
{
    free(m->x), free(m->piece), free(m->v), free(m->adj), free(m->eps), free(m->side), free(m->comp), free(m->ver), free(m->loop), free(m->net);
    *m = (mk_xs_mesh_){0};
}
static inline int mk_xs_grow_(void *pp, size_t n, size_t s) /* the pointer at pp reallocated */
{
    void *old, *q;
    memcpy(&old, pp, sizeof old);
    q = realloc(old, n * s);
    if (!q) return -1;
    memcpy(pp, &q, sizeof q);
    return 0;
}
static inline int mk_xs_room_(mk_xs_mesh_ *m, int nodes, int tris)
{
    if (m->n + nodes > m->ncap) {
        const size_t c = 2 * ((size_t)m->n + (size_t)nodes);
        if (c > INT_MAX / 8 || mk_xs_grow_(&m->x, c, 2 * sizeof *m->x) || mk_xs_grow_(&m->piece, c, sizeof *m->piece)) return -1;
        m->ncap = (int)c;
    }
    if (m->nt + tris > m->tcap) {
        const size_t c = 2 * ((size_t)m->nt + (size_t)tris);
        if (c > INT_MAX / 8 || mk_xs_grow_(&m->v, c, sizeof *m->v) || mk_xs_grow_(&m->adj, c, sizeof *m->adj) ||
            mk_xs_grow_(&m->eps, c, sizeof *m->eps) ||
            mk_xs_grow_(&m->side, c, sizeof *m->side) || mk_xs_grow_(&m->comp, c, sizeof *m->comp) || mk_xs_grow_(&m->ver, c, sizeof *m->ver)) return -1;
        m->tcap = (int)c;
    }
    return 0;
}
static inline int mk_xs_root_(int *u, int i)
{
    while (u[i] != i) i = u[i] = u[u[i]];
    return i;
}
static inline void mk_xs_join_(int *u, int a, int b)
{
    a = mk_xs_root_(u, a), b = mk_xs_root_(u, b);
    if (a < b) u[b] = a; else u[a] = b;
}

/* the body that stands at q: -1 none; -2 two materials, *bad one of them */
static inline int mk_xs_owner_(const mk_xs_draw_ *d, int nb, const mk_xsec_body *B, const double *q, char *in, int *bad)
{
    memset(in, 0, (size_t)nb);
    for (int i = 0; i < d->ne; i++) {
        if (d->e[i].body < 0) continue;
        const double *a = d->p + 2 * d->e[i].a, *b = d->p + 2 * d->e[i].b;
        if ((a[1] > q[1]) == (b[1] > q[1])) continue;
        if (mk_orient2(a, b, q) * (b[1] > a[1] ? 1 : -1) > 0) in[d->e[i].body] ^= 1; /* q left of a rising edge */
    }
    int o = -1;
#if defined(MK_MUTATE) && MK_MUTATE == 3231
    for (int b = 0; b < nb; b++) if (in[b] && (o < 0 || B[b].priority < B[o].priority)) o = b;
#else
    for (int b = 0; b < nb; b++) if (in[b] && (o < 0 || B[b].priority > B[o].priority)) o = b;
#endif
    for (int b = 0; b < nb; b++) {
        if (!in[b] || b == o || B[b].priority != B[o].priority) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 3234
        if (B[b].net < -1) { /* never */
#else
        if (B[b].net != B[o].net || (B[b].net < 0 && B[b].eps != B[o].eps)) {
#endif
            *bad = b > o ? b : o;
            return -2;
        }
    }
    return o;
}

typedef struct { int v[3], body; } mk_xs_tri_;
typedef struct { mk_xs_tri_ *t; int n, cap; } mk_xs_tris_;

/* one face: its outline h[0] and holes h[1 ..], each a half-edge of the traced cycles; its triangles and its body */
static inline int mk_xs_face_(const mk_xs_draw_ *d, int nb, const mk_xsec_body *B, const int *cyc, int nc, const int *next, const int *org,
                              const mk_xs_pt_ *key, int nk, char *in, mk_xs_tris_ *T, int *bad)
{
    size_t n = 0;
    for (int c = 0; c < nc; c++) { int h = cyc[c]; do n++, h = next[h]; while (h != cyc[c]); }
    mk_poly2_i *p = mk_xs_new_(n, sizeof *p);
    size_t *end = mk_xs_new_((size_t)nc, sizeof *end);
    mk_poly2_mesh out = {0};
    int rc = MK_XSEC_MEM;
    if (!p || !end) goto done;
    n = 0;
    for (int c = 0; c < nc; c++) {
        int h = cyc[c];
        do p[n++] = (mk_poly2_i){(int64_t)d->p[2 * org[h]], (int64_t)d->p[2 * org[h] + 1]}, h = next[h]; while (h != cyc[c]);
        end[c] = n;
    }
    if (mk_poly2_triangulate((mk_poly2_set){p, n, end, (size_t)nc}, 0, &out) || out.nt > INT_MAX / 8) { rc = MK_XSEC_SOLVE; goto done; }
    if (T->n + (int)out.nt > T->cap) {
        T->cap = 2 * (T->n + (int)out.nt);
        if (mk_xs_grow_(&T->t, (size_t)T->cap, sizeof *T->t)) goto done;
    }
    double best = 0, q[2] = {0, 0};
    const int t0 = T->n;
    for (size_t t = 0; t < out.nt; t++) {
        double c[3][2];
        mk_xs_tri_ *r = T->t + T->n++;
        for (int k = 0; k < 3; k++) {
            mk_xs_pt_ s = {mk_poly2_coord(out.p[out.tri[t][k]], 0), mk_poly2_coord(out.p[out.tri[t][k]], 1), -1};
            c[k][0] = s.x, c[k][1] = s.y;
            int l = 0, h = nk;
            while (l < h) { const int m = l + (h - l) / 2; if (key[m].x < s.x || (key[m].x == s.x && key[m].y < s.y)) l = m + 1; else h = m; }
            if (l == nk || key[l].x != s.x || key[l].y != s.y) { rc = MK_XSEC_SOLVE; goto done; }
            r->v[k] = key[l].i;
        }
        const double area = (c[1][0] - c[0][0]) * (c[2][1] - c[0][1]) - (c[1][1] - c[0][1]) * (c[2][0] - c[0][0]);
        if (area > best) best = area, q[0] = (c[0][0] + c[1][0] + c[2][0]) / 3, q[1] = (c[0][1] + c[1][1] + c[2][1]) / 3;
    }
    const int own = mk_xs_owner_(d, nb, B, q, in, bad);
    if (own == -2) { rc = MK_XSEC_OVERLAP; goto done; }
    for (int t = t0; t < T->n; t++) T->t[t].body = own;
    rc = 0;
done:
    free(p), free(end);
    mk_poly2_mesh_free(&out);
    return rc;
}

static inline int mk_xs_ahead_(const double *o, const double *a, const double *b) /* the turn from the x axis to a is the smaller */
{
    const int ha = a[1] < o[1] || (a[1] == o[1] && a[0] < o[0]), hb = b[1] < o[1] || (b[1] == o[1] && b[0] < o[0]);
    return ha != hb ? ha < hb : mk_orient2(o, a, b) > 0;
}

/* the faces between the edges, each triangulated */
static inline int mk_xs_faces_(const mk_xs_draw_ *d, int nb, const mk_xsec_body *B, mk_xs_tris_ *T, int *bad)
{
    int rc = MK_XSEC_MEM, m = 0, nk = 0, nc = 0;
    const size_t nh = 2 * (size_t)d->ne, np = (size_t)d->np;
    int *org = mk_xs_new_(nh, sizeof *org), *next = mk_xs_new_(nh, sizeof *next), *start = mk_xs_new_(np + 1, sizeof *start);
    int *at = mk_xs_new_(nh, sizeof *at), *cyc = mk_xs_new_(nh, sizeof *cyc), *of = mk_xs_new_(nh, sizeof *of);
    int *comp = mk_xs_new_(np, sizeof *comp), *in = mk_xs_new_(nh, sizeof *in);
#if defined(MK_MUTATE) && MK_MUTATE == 3360
    int *list = mk_xs_new_(nh, sizeof *list);
#else
    int *list = mk_xs_new_(nh > np ? nh : np, sizeof *list); /* by point, then by cycle: a body's loops that share edges leave more points than half-edges */
#endif
    double *area = mk_xs_new_(nh, sizeof *area);
    char *cover = mk_xs_new_((size_t)nb, 1);
    mk_xs_pt_ *key = mk_xs_new_(np, sizeof *key);
    if (!org || !next || !start || !at || !cyc || !of || !comp || !in || !list || !area || !cover || !key) goto done;
    for (size_t i = 0; i < np; i++) comp[i] = (int)i;
    for (int i = 0; i < d->ne; i++)
        if (!i || d->e[i].a != d->e[i - 1].a || d->e[i].b != d->e[i - 1].b) {
            org[2 * m] = d->e[i].a, org[2 * m + 1] = d->e[i].b, m++;
            mk_xs_join_(comp, d->e[i].a, d->e[i].b);
        }
    for (int h = 0; h < 2 * m; h++) start[org[h] + 1]++;
    for (size_t i = 0; i < np; i++) { if (start[i + 1]) key[nk++] = (mk_xs_pt_){d->p[2 * i], d->p[2 * i + 1], (int)i}; start[i + 1] += start[i]; }
    qsort(key, (size_t)nk, sizeof *key, mk_xs_pt_cmp_);
    for (int h = 0; h < 2 * m; h++) { /* half-edges by angle round each point; list counts those placed */
        const double *o = d->p + 2 * org[h], *a = d->p + 2 * org[h ^ 1];
        int k = start[org[h]] + list[org[h]]++;
        for (; k > start[org[h]] && mk_xs_ahead_(o, a, d->p + 2 * org[at[k - 1] ^ 1]); k--) at[k] = at[k - 1];
        at[k] = h;
    }
    for (size_t i = 0; i < np; i++) for (int k = start[i]; k < start[i + 1]; k++) next[at[k] ^ 1] = at[k == start[i] ? start[i + 1] - 1 : k - 1];
    for (int h = 0; h < 2 * m; h++) of[h] = -1;
    for (int h = 0; h < 2 * m; h++) {
        if (of[h] >= 0) continue;
        const double *o = d->p + 2 * org[h];
        double s = 0;
        int g = h;
        do {
            const double *a = d->p + 2 * org[g], *b = d->p + 2 * org[g ^ 1];
            s += (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
            of[g] = nc, g = next[g];
        } while (g != h);
        area[nc] = s, cyc[nc] = h, in[nc++] = -1;
    }
    for (int c = 0; c < nc; c++) { /* a clockwise cycle is the rim of a part of the drawing: a hole of the smallest face about it */
        if (area[c] > 0) continue;
        const double *q = d->p + 2 * org[cyc[c]];
        for (int f = 0; f < nc; f++) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3257)
            if (in[c] >= 0 && area[f] >= area[in[c]]) continue;
#endif
            if (!(area[f] > 0) || mk_xs_root_(comp, org[cyc[f]]) == mk_xs_root_(comp, org[cyc[c]])) continue;
            int inside = 0, g = cyc[f];
            do {
                const double *a = d->p + 2 * org[g], *b = d->p + 2 * org[g ^ 1];
                if ((a[1] > q[1]) != (b[1] > q[1]) && mk_orient2(a, b, q) * (b[1] > a[1] ? 1 : -1) > 0) inside ^= 1;
                g = next[g];
            } while (g != cyc[f]);
            if (inside) in[c] = f;
        }
    }
    for (int f = 0; f < nc; f++) {
        if (!(area[f] > 0)) continue;
        int k = 0;
        list[k++] = cyc[f];
        for (int c = 0; c < nc; c++) if (in[c] == f) list[k++] = cyc[c];
        if ((rc = mk_xs_face_(d, nb, B, list, k, next, org, key, nk, cover, T, bad))) goto done;
    }
    rc = 0;
done:
    free(org), free(next), free(start), free(at), free(cyc), free(of), free(comp), free(in), free(list), free(area), free(cover), free(key);
    return rc;
}

typedef struct { int a, b, h; } mk_xs_side_;
static inline int mk_xs_side_cmp_(const void *u, const void *v)
{
    const mk_xs_side_ *a = u, *b = v;
    return a->a != b->a ? (a->a > b->a) - (a->a < b->a) : a->b != b->b ? (a->b > b->b) - (a->b < b->b) : (a->h > b->h) - (a->h < b->h);
}

/* from the faces' triangles: conductors taken out and their pieces named, the outside glued on, regions without field
   dropped, the surfaces listed */
static inline int mk_xs_mesh_make_(mk_xs_mesh_ *m, const mk_xs_draw_ *d, const mk_xs_tris_ *T, int nb, const mk_xsec_body *B,
                                   int nnet, double eps_bg, int *bad)
{
    int rc = MK_XSEC_MEM, nd = 0, ns = 0;
    const size_t np = (size_t)d->np, nt = (size_t)T->n + MK_XS_SIDES_;
    int *u = mk_xs_new_(np, sizeof *u), *net = mk_xs_new_(np, sizeof *net), *stack = mk_xs_new_(nt, sizeof *stack);
    int *keep = mk_xs_new_(nt, sizeof *keep), *seen = mk_xs_new_((size_t)nnet, sizeof *seen);
    mk_xs_side_ *s = mk_xs_new_(3 * nt, sizeof *s);
    if (!u || !net || !stack || !keep || !seen || !s || mk_xs_room_(m, d->np + 1, T->n + MK_XS_SIDES_)) goto done;
    if (mk_gauss_legendre(6, m->gx, m->gw)) { rc = MK_XSEC_SOLVE; goto done; }
    for (int i = 0; i < d->np; i++) u[i] = i, net[i] = -1;
    for (int t = 0; t < T->n; t++)
        if (T->t[t].body >= 0 && B[T->t[t].body].net >= 0)
            for (int k = 1; k < 3; k++) mk_xs_join_(u, T->t[t].v[0], T->t[t].v[k]);
    for (int t = 0; t < T->n; t++) { /* triangles that share a point are one piece */
        const int b = T->t[t].body, g = b >= 0 ? B[b].net : -1;
        if (g < 0) continue;
        const int r = mk_xs_root_(u, T->t[t].v[0]);
#if !(defined(MK_MUTATE) && MK_MUTATE == 3235)
        if (net[r] >= 0 && net[r] != g) { *bad = b, rc = MK_XSEC_TOUCH; goto done; }
#endif
        net[r] = g, seen[g] = 1;
    }
    for (int b = 0; b < nb; b++) if (B[b].net >= 0 && !seen[B[b].net]) { *bad = b, rc = MK_XSEC_EMPTY; goto done; }
    for (int i = 0; i < d->np; i++) {
        m->x[2 * i] = d->p[2 * i], m->x[2 * i + 1] = d->p[2 * i + 1];
        const int r = mk_xs_root_(u, i);
        if (r == i && net[i] >= 0) m->piece[i] = m->npiece++; /* a root is the lowest of its piece */
        else m->piece[i] = net[r] >= 0 ? m->piece[r] : -1;
    }
    if (m->npiece > MK_XS_NETS_) { rc = MK_XSEC_ARG; goto done; }
    if (!(m->net = mk_xs_new_((size_t)m->npiece, sizeof *m->net))) goto done;
    for (int i = 0; i < d->np; i++) if (net[i] >= 0 && m->piece[i] >= 0 && u[i] == i) m->net[m->piece[i]] = net[i];
    m->n = d->np + 1;
    m->x[2 * d->np] = m->x[2 * d->np + 1] = 0, m->piece[d->np] = -1; /* infinity */
    for (int t = 0; t < T->n; t++) {
        const int b = T->t[t].body;
        if (b >= 0 && B[b].net >= 0) continue;
        memcpy(m->v[m->nt], T->t[t].v, sizeof m->v[0]);
        m->eps[m->nt] = b >= 0 ? B[b].eps : eps_bg, m->side[m->nt++] = -1;
    }
    for (int k = 0; k < MK_XS_SIDES_; k++) {
        const int a = d->far0 + k, b = d->far0 + (k + 1) % MK_XS_SIDES_;
        const double nx = d->p[2 * b + 1] - d->p[2 * a + 1], ny = d->p[2 * a] - d->p[2 * b], l = hypot(nx, ny);
        m->far[k][0] = nx / l, m->far[k][1] = ny / l;
        m->v[m->nt][0] = b, m->v[m->nt][1] = a, m->v[m->nt][2] = d->np;
        m->eps[m->nt] = eps_bg, m->side[m->nt++] = k;
    }
    for (int t = 0; t < m->nt; t++)
        for (int k = 0; k < 3; k++) {
            const int a = m->v[t][k], b = m->v[t][(k + 1) % 3];
            s[ns++] = (mk_xs_side_){a < b ? a : b, a < b ? b : a, 3 * t + k};
            m->adj[t][k] = INT_MIN, m->comp[t] = -1, m->ver[t] = 0;
        }
    qsort(s, (size_t)ns, sizeof *s, mk_xs_side_cmp_);
    for (int i = 0; i < ns; i++) {
        const int t = s[i].h / 3, k = s[i].h % 3;
        if (i + 1 < ns && s[i].a == s[i + 1].a && s[i].b == s[i + 1].b) {
            const int h = s[i + 1].h;
            if (m->v[t][k] != m->v[h / 3][(h % 3 + 1) % 3]) { rc = MK_XSEC_SOLVE; goto done; } /* not the other way round there */
            m->adj[t][k] = h, m->adj[h / 3][h % 3] = s[i].h, i++;
        } else {
            if (m->piece[s[i].a] < 0 || m->piece[s[i].a] != m->piece[s[i].b]) { rc = MK_XSEC_SOLVE; goto done; }
            m->adj[t][k] = -1 - m->piece[s[i].a];
        }
    }
    /* the regions, each with the pieces on its rim; one net alone holds no field */
    int (*l)[2] = NULL, nl = 0, lcap = 0, nr = 0;
    for (int t0 = 0; t0 < m->nt; t0++) {
        if (m->comp[t0] >= 0) continue;
        const int first = nl, c = nd++;
        int top = 0, fields = 0;
        stack[top++] = t0, m->comp[t0] = c;
        while (top) {
            const int t = stack[--top];
            for (int k = 0; k < 3; k++) {
                const int a = m->adj[t][k];
                if (a >= 0) { if (m->comp[a / 3] < 0) m->comp[a / 3] = c, stack[top++] = a / 3; continue; }
                int i = first;
                while (i < nl && l[i][1] != -1 - a) i++;
                if (i < nl) continue;
                if (nl == lcap && (lcap = 2 * lcap + 16, mk_xs_grow_(&l, (size_t)lcap, sizeof *l))) { free(l); goto done; }
                l[nl][0] = nr, l[nl++][1] = -1 - a;
                fields |= m->net[-1 - a] != m->net[l[first][1]];
            }
        }
        keep[c] = fields ? nr++ : -1;
        if (!fields) nl = first;
    }
    m->loop = (int *)l, m->nl = nl;
    int q = 0;
    for (int t = 0; t < m->nt; t++) stack[t] = keep[m->comp[t]] >= 0 ? q++ : -1; /* new places: regions are closed under adj */
    for (int t = 0; t < m->nt; t++) {
        const int r = stack[t];
        if (r < 0) continue;
        for (int k = 0; k < 3; k++) {
            const int h = m->adj[t][k];
            m->v[r][k] = m->v[t][k], m->adj[r][k] = h >= 0 ? 3 * stack[h / 3] + h % 3 : h;
        }
        m->eps[r] = m->eps[t], m->side[r] = m->side[t], m->comp[r] = keep[m->comp[t]];
    }
    m->nt = q;
    rc = q && nl ? 0 : MK_XSEC_SOLVE;
done:
    free(u), free(net), free(stack), free(keep), free(seen), free(s);
    return rc;
}

/* ---- refinement ---- */
static inline double mk_xs_len2_(const mk_xs_mesh_ *m, int t, int k)
{
    const double *a = m->x + 2 * m->v[t][k], *b = m->x + 2 * m->v[t][(k + 1) % 3], dx = b[0] - a[0], dy = b[1] - a[1];
    return dx * dx + dy * dy;
}
static inline int mk_xs_longest_(const mk_xs_mesh_ *m, int t)
{
    const double l[3] = {mk_xs_len2_(m, t, 0), mk_xs_len2_(m, t, 1), mk_xs_len2_(m, t, 2)};
    const int k = l[1] > l[0];
    return l[2] > l[k] ? 2 : k;
}
static inline void mk_xs_link_(mk_xs_mesh_ *m, int t, int k, int a)
{
    m->adj[t][k] = a;
    if (a >= 0) m->adj[a / 3][a % 3] = 3 * t + k;
}
/* d inside the circle through a, b, c, clear of rounding; s their sense */
static inline int mk_xs_incircle_(const double *a, const double *b, const double *c, const double *d, int s)
{
    const double ax = a[0] - d[0], ay = a[1] - d[1], bx = b[0] - d[0], by = b[1] - d[1], cx = c[0] - d[0], cy = c[1] - d[1];
    const double al = ax * ax + ay * ay, bl = bx * bx + by * by, cl = cx * cx + cy * cy;
    const double det = al * (bx * cy - by * cx) + bl * (cx * ay - cy * ax) + cl * (ax * by - ay * bx);
    const double size = al * (fabs(bx * cy) + fabs(by * cx)) + bl * (fabs(cx * ay) + fabs(cy * ax)) + cl * (fabs(ax * by) + fabs(ay * bx));
    return s * det > 0x1p-49 * size; /* Shewchuk's bound on the error is 10 eps of it, eps = 2^-53 */
}
/* flip the edge (t, k) if its circle test asks for it: 1 when done. The edges opposite the new point keep the numbers
   (t, 0) and (u, 0): t = c a d, u = d b c, c the corner of t off the edge */
static inline int mk_xs_flip_(mk_xs_mesh_ *m, int t, int k)
{
    const int h = m->adj[t][k];
    if (h < 0) return 0;
    const int u = h / 3, l = h % 3;
    if (m->eps[t] != m->eps[u] || m->side[t] != m->side[u]) return 0;
    const int a = m->v[t][k], b = m->v[t][(k + 1) % 3], c = m->v[t][(k + 2) % 3], d = m->v[u][(l + 2) % 3], s = m->side[t] < 0 ? 1 : -1;
    const double *x = m->x;
    if (!mk_xs_incircle_(x + 2 * a, x + 2 * b, x + 2 * c, x + 2 * d, s)) return 0;
    if (s * mk_orient2(x + 2 * c, x + 2 * a, x + 2 * d) <= 0 || s * mk_orient2(x + 2 * d, x + 2 * b, x + 2 * c) <= 0) return 0;
    const int ca = m->adj[t][(k + 2) % 3], bc = m->adj[t][(k + 1) % 3], ad = m->adj[u][(l + 1) % 3], db = m->adj[u][(l + 2) % 3];
    m->v[t][0] = c, m->v[t][1] = a, m->v[t][2] = d, m->v[u][0] = d, m->v[u][1] = b, m->v[u][2] = c;
    mk_xs_link_(m, t, 0, ca), mk_xs_link_(m, t, 1, ad), mk_xs_link_(m, u, 0, db), mk_xs_link_(m, u, 1, bc), mk_xs_link_(m, t, 2, 3 * u + 2);
    m->ver[t]++, m->ver[u]++;
    return 1;
}
/* the circle test on the edge opposite the point p in t, and on those a flip uncovers */
static inline void mk_xs_legal_(mk_xs_mesh_ *m, int t, int p)
{
    int k = m->v[t][0] == p ? 1 : m->v[t][1] == p ? 2 : 0;
    const int h = m->adj[t][k];
    if (mk_xs_flip_(m, t, k)) mk_xs_legal_(m, t, p), mk_xs_legal_(m, h / 3, p);
}
/* a node in the middle of the edge (t, k) */
static inline int mk_xs_split_(mk_xs_mesh_ *m, int t, int k)
{
    if (mk_xs_room_(m, 1, 2)) return -1;
    const int h = m->adj[t][k], a = m->v[t][k], b = m->v[t][(k + 1) % 3], c = m->v[t][(k + 2) % 3], p = m->n++, t1 = m->nt++;
    const int bc = m->adj[t][(k + 1) % 3], ca = m->adj[t][(k + 2) % 3];
    for (int i = 0; i < 2; i++) m->x[2 * p + i] = .5 * (m->x[2 * a + i] + m->x[2 * b + i]);
#if defined(MK_MUTATE) && MK_MUTATE == 3246
    m->piece[p] = -1;
#else
    m->piece[p] = h < 0 ? -1 - h : -1;
#endif
    m->v[t][0] = a, m->v[t][1] = p, m->v[t][2] = c, m->v[t1][0] = p, m->v[t1][1] = b, m->v[t1][2] = c;
    m->eps[t1] = m->eps[t], m->side[t1] = m->side[t], m->comp[t1] = m->comp[t], m->ver[t1] = 0, m->ver[t]++;
    mk_xs_link_(m, t, 1, 3 * t1 + 2), mk_xs_link_(m, t, 2, ca), mk_xs_link_(m, t1, 1, bc);
    if (h < 0) m->adj[t][0] = m->adj[t1][0] = h;
    else {
        const int u = h / 3, l = h % 3, d = m->v[u][(l + 2) % 3], u1 = m->nt++, ad = m->adj[u][(l + 1) % 3], db = m->adj[u][(l + 2) % 3];
        m->v[u][0] = b, m->v[u][1] = p, m->v[u][2] = d, m->v[u1][0] = p, m->v[u1][1] = a, m->v[u1][2] = d;
#if defined(MK_MUTATE) && MK_MUTATE == 3244
        m->eps[u1] = m->eps[t];
#else
        m->eps[u1] = m->eps[u];
#endif
        m->side[u1] = m->side[u], m->comp[u1] = m->comp[u], m->ver[u1] = 0, m->ver[u]++;
        mk_xs_link_(m, u, 1, 3 * u1 + 2), mk_xs_link_(m, u, 2, db), mk_xs_link_(m, u1, 1, ad);
        mk_xs_link_(m, t, 0, 3 * u1), mk_xs_link_(m, t1, 0, 3 * u);
        mk_xs_legal_(m, u, p), mk_xs_legal_(m, u1, p);
    }
    mk_xs_legal_(m, t, p), mk_xs_legal_(m, t1, p);
    return 0;
}
/* bisect the last edge of the path of ever longer edges from t, until t itself has changed */
static inline int mk_xs_refine_(mk_xs_mesh_ *m, int t)
{
    const int ver = m->ver[t];
    for (int i = 0; i < 1000 && m->ver[t] == ver; i++) { /* a bound that no path comes near */
        int q = t, k = mk_xs_longest_(m, q);
        for (;;) {
            const int h = m->adj[q][k];
            if (h < 0) break;
            const int j = mk_xs_longest_(m, h / 3);
            if (!(mk_xs_len2_(m, h / 3, j) > mk_xs_len2_(m, q, k))) break;
            q = h / 3, k = j;
        }
        if (mk_xs_split_(m, q, k)) return -1;
    }
    return 0;
}

/* ---- the two fields ---- */
/* w[k] of the energy eps sum_k w[k] (u[k + 1] - u[k])^2 of a linear function on the triangle: half cotangents; outside
   the polygon with the mean of the mapped tensor */
static inline int mk_xs_weights_(const mk_xs_mesh_ *m, int t, double *w)
{
    const double *p[3] = {m->x + 2 * m->v[t][0], m->x + 2 * m->v[t][1], m->x + 2 * m->v[t][2]};
    const mk_v3 e[2] = {mk_v3_make(p[1][0] - p[0][0], p[1][1] - p[0][1], 0), mk_v3_make(p[2][0] - p[0][0], p[2][1] - p[0][1], 0)};
    double area, q[3], D[3];
#if defined(MK_MUTATE) && MK_MUTATE == 3245
    const int s = m->side[t] < 0 ? -1 : (m->side[t] + 1) % MK_XS_SIDES_;
#else
    const int s = m->side[t];
#endif
    if (s >= 0) {
        /* m and m^2 over the triangle: Gauss's six points each way, from the corner nearest infinity, where m jumps */
        const double nx = m->far[s][0], ny = m->far[s][1];
        int o = 0;
        for (int k = 1; k < 3; k++) if (p[k][0] * p[k][0] + p[k][1] * p[k][1] < p[o][0] * p[o][0] + p[o][1] * p[o][1]) o = k;
        const double *a = p[o], *b = p[(o + 1) % 3], *c = p[(o + 2) % 3];
        double m1 = 0, m2 = 0;
        for (int i = 0; i < 6; i++)
            for (int j = 0; j < 6; j++) {
                const double r = .5 + .5 * m->gx[i], z = .5 + .5 * m->gx[j], bx = b[0] + z * (c[0] - b[0]), by = b[1] + z * (c[1] - b[1]);
                const double x = a[0] + r * (bx - a[0]), y = a[1] + r * (by - a[1]);
                const double g = (ny * x - nx * y) / (nx * x + ny * y), f = .5 * m->gw[i] * m->gw[j] * r;
                m1 += f * g, m2 += f * g * g;
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3236
        const double T[3] = {1 + 0 * m2, 0 * m1, 1}, l = mk_v3_len(e[0]); /* the inverse taken as conformal */
#else
        const double T[3] = {1 + 4 * m2, 2 * m1, 1}, l = mk_v3_len(e[0]); /* in the axes (ny, -nx), (nx, ny) */
#endif
        const double ux = e[0].x / l, uy = e[0].y / l, f0 = ny * ux - nx * uy, f1 = nx * ux + ny * uy;
        const double g0 = ny * uy + nx * ux, g1 = nx * uy - ny * ux; /* the triangle's second axis, (uy, -ux): it is wound clockwise here */
        D[0] = T[0] * f0 * f0 + 2 * T[1] * f0 * f1 + T[2] * f1 * f1;
        D[1] = T[0] * f0 * g0 + T[1] * (f0 * g1 + f1 * g0) + T[2] * f1 * g1;
        D[2] = T[0] * g0 * g0 + 2 * T[1] * g0 * g1 + T[2] * g1 * g1;
    }
    if (mk_fem_tri_(e, 0, s >= 0 ? D : NULL, NULL, &area, q)) return -1;
    w[0] = q[0], w[1] = q[2], w[2] = q[1];
    return 0;
}

/* The matrix of sum over triangles and edges of g w (difference)^2 on the unknowns id[3 t + k] >= 0 of the corners, and
   nr right-hand sides from rhs(t, w g, r, b): known corner values and jumps, moved across. */
typedef struct {
    const mk_xs_mesh_ *m;
    const double *w;   /* 3 nt, times the material */
    const int *id;     /* unknown of a corner, or -1: known */
    int n;             /* unknowns */
    mk_csr A;
} mk_xs_sys_;
static inline int mk_xs_assemble_(mk_xs_sys_ *S)
{
    const mk_xs_mesh_ *m = S->m;
    const size_t n = (size_t)S->n;
    int *rp = mk_xs_new_(n + 1, sizeof *rp), *pos = mk_xs_new_(n, sizeof *pos), *col = NULL;
    double *val = NULL;
    if (!rp || !pos) goto fail;
    for (size_t i = 0; i < n; i++) rp[i + 1] = 1;
#define MK_XS_EDGES_(...) /* each edge once, i and j its unknowns */ \
    for (int t = 0; t < m->nt; t++) for (int k = 0; k < 3; k++) { \
        const int h_ = m->adj[t][k], i = S->id[3 * t + k], j = S->id[3 * t + (k + 1) % 3]; \
        if ((h_ >= 0 && h_ < 3 * t + k) || (i < 0 && j < 0)) continue; \
        __VA_ARGS__ }
    MK_XS_EDGES_( if (i >= 0 && j >= 0) rp[i + 1]++, rp[j + 1]++; )
    for (size_t i = 0; i < n; i++) { if (rp[i] > INT_MAX - rp[i + 1]) goto fail; rp[i + 1] += rp[i]; }
    col = mk_xs_new_((size_t)rp[n], sizeof *col), val = mk_xs_new_((size_t)rp[n], sizeof *val);
    if (!col || !val) goto fail;
    for (size_t i = 0; i < n; i++) col[rp[i]] = (int)i, pos[i] = rp[i] + 1; /* the diagonal first, sorted in below */
    MK_XS_EDGES_(
        const double g = S->w[3 * t + k] + (h_ >= 0 ? S->w[h_] : 0);
        if (i >= 0) val[rp[i]] += g;
        if (j >= 0) val[rp[j]] += g;
        if (i >= 0 && j >= 0) col[pos[i]] = j, val[pos[i]++] = -g, col[pos[j]] = i, val[pos[j]++] = -g;
    )
#undef MK_XS_EDGES_
    for (size_t i = 0; i < n; i++)
        for (int a = rp[i] + 1; a < rp[i + 1]; a++) {
            const int c = col[a]; const double v = val[a];
            int b = a;
            for (; b > rp[i] && col[b - 1] > c; b--) col[b] = col[b - 1], val[b] = val[b - 1];
            col[b] = c, val[b] = v;
        }
    free(pos);
    S->A = (mk_csr){S->n, rp, col, val};
    return 0;
fail:
    free(rp), free(pos), free(col), free(val);
    return -1;
}

#if defined(MK_MUTATE) && MK_MUTATE == 3362
#define MK_XS_RTOL_ 1e-6
#else
#define MK_XS_RTOL_ 1e-10
#endif
/* The smoother's range up to D^-1 A's Gershgorin bound on every level. The power iterations' estimate can end under a top mode of a few nodes, among
   media a thousand apart more than elsewhere: the cycle is then not positive definite and the conjugate gradients break down. */
static inline void mk_xs_amg_widen_(mk_amg *G)
{
    for (int l = 0; l < G->nl; l++) {
        const mk_csr *const A = mk_amg_op_(G, l);
        double top = 0;
        for (int i = 0; i < A->n; i++) {
            double s = 0;
            for (int k = A->rowptr[i]; k < A->rowptr[i + 1]; k++) s += fabs(A->val[k]);
            top = fmax(top, s * G->L[l].dinv[i]);
        }
        G->L[l].lmax = fmax(G->L[l].lmax, top / G->o.cheb.boost);
    }
}
/* nr solutions x[n r ..] of the systems with right-hand sides b: to rtol in the residual. The energies are bounds with any solution and
   stationary at the exact one, but a residual of 1e-6 left an energy error of 0.1 in gaps of 1e-4 of the drawing, which no refinement
   takes away. maxit reached is no failure: the bounds hold. */
static inline int mk_xs_solve_(const mk_csr *A, int nr, const double *b, double *x, double rtol, int *its)
{
    mk_amg G;
    mk_amg_opts o = mk_amg_defaults();
    o.coarse = 300, o.dense_max = 1500, o.theta = .08; /* thin layers make thin triangles: couplings under theta are not aggregated over */
    if (mk_amg_build(&G, A, NULL, A->n, NULL, 0, NULL, &o)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 3361
    int rc = 0, wide = 1; /* a breakdown not met */
#else
    int rc = 0, wide = 0;
#endif
    for (int r = 0; r < nr && !rc; r++) {
        int it = 0;
        double rr;
        const size_t at = (size_t)r * (size_t)A->n;
        rc = mk_cg_pc(A, b + at, x + at, mk_amg_pc, &G, rtol, 500, &it, &rr) < 0 ? -1 : 0;
        *its += it;
        if (rc && !wide) wide = 1, rc = 0, mk_xs_amg_widen_(&G), memset(x + at, 0, (size_t)A->n * sizeof *x), r--; /* once, from the start */
    }
    mk_amg_free(&G);
    return rc;
}

/* ---- one medium on one mesh: the bounds, and the share of the distance between them that each triangle holds ---- */
typedef struct {
    int n;                 /* nets - 1: the last is at 0 */
    double *hi, *lo;       /* n x n */
    double err;
    int its;
} mk_xs_bounds_;

/* from every region's base surface the triangles' way there: the edge to leave by. The way keeps to the best media, one of a lower
   permittivity is entered when no other is left: where the flux goes round a poor one, a jump in there has to be taken back by
   psi, and 1 / eps times the error of that would stay */
static inline int mk_xs_paths_(const mk_xs_mesh_ *m, int vacuum, int *way, int *from)
{
    int *queue = mk_xs_new_((size_t)m->nt, sizeof *queue), top = 0;
    if (!queue) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 3262
    vacuum = 1; /* the shortest way */
#endif
    double level = 0;
    for (int t = 0; t < m->nt; t++) way[t] = -1, level = fmax(level, vacuum ? 1 : m->eps[t]);
    for (int l = 0; l < m->nl; l++) from[l] = -1;
    for (;;) {
        for (int t = 0; t < m->nt; t++)
            for (int k = 0; k < 3 && way[t] < 0 && (vacuum || m->eps[t] >= level); k++)
                if (m->adj[t][k] < 0)
                    for (int l = 0; l < m->nl; l++)
                        if (m->loop[2 * l] == m->comp[t]) { if (m->loop[2 * l + 1] == -1 - m->adj[t][k]) way[t] = k, queue[top++] = t; break; }
        for (int i = 0; i < top; i++)
            for (int k = 0; k < 3; k++) {
                const int t = queue[i], h = m->adj[t][k];
                if (h >= 0) { if (way[h / 3] < 0 && (vacuum || m->eps[h / 3] >= level)) way[h / 3] = h % 3, queue[top++] = h / 3; continue; }
                for (int l = 0; l < m->nl; l++) if (m->loop[2 * l] == m->comp[t] && m->loop[2 * l + 1] == -1 - h && from[l] < 0) from[l] = 3 * t + k;
            }
        double next = 0;
        for (int t = 0; t < m->nt && top < m->nt; t++) if (way[t] < 0 && m->eps[t] < level) next = fmax(next, m->eps[t]);
        if (!(next > 0)) break;
        level = next;
    }
    free(queue);
    return top == m->nt ? 0 : -1;
}

static inline int mk_xs_bounds_make_(const mk_xs_mesh_ *m, int nnet, int vacuum, const double *w0, double *eta, double rtol, mk_xs_bounds_ *R)
{
    const int n = nnet - 1, nt = m->nt, nl = m->nl;
    int rc = -1, ng = 0, np = 0, nq = 0;
    const size_t c3 = 3 * (size_t)nt;
    mk_xs_sys_ P = {.m = m}, Q = {.m = m};
    int *id = mk_xs_new_(c3, sizeof *id), *num = mk_xs_new_((size_t)m->n, sizeof *num), *uf = mk_xs_new_(c3, sizeof *uf);
    int *iq = mk_xs_new_(c3, sizeof *iq), *way = mk_xs_new_((size_t)nt, sizeof *way), *from = mk_xs_new_((size_t)nl, sizeof *from);
    int *gen = mk_xs_new_((size_t)nl, sizeof *gen), *base = mk_xs_new_((size_t)nl, sizeof *base);
    mk_xs_side_ *cross = NULL; /* a triangle on a way, the generator, the side it comes in by */
    size_t nx = 0, px = 0;
    double *w = mk_xs_new_(c3, sizeof *w), *D = NULL, *bp = NULL, *xp = NULL, *bq = NULL, *xq = NULL;
    double *W = NULL, *X = NULL, *N = NULL, *V = NULL, *S = NULL, *H = NULL, *um = NULL, *qm = NULL, *jm = NULL;
    if (!id || !num || !uf || !iq || !way || !from || !gen || !base || !w) goto done;
    /* potentials: an unknown a node off the conductors */
    for (int i = 0; i < m->n; i++) num[i] = -1;
    for (int t = 0; t < nt; t++)
        for (int k = 0; k < 3; k++) {
            const int v = m->v[t][k];
            if (m->piece[v] < 0 && num[v] < 0) num[v] = np++;
            id[3 * t + k] = num[v];
        }
    for (int t = 0; t < nt; t++) for (int k = 0; k < 3; k++) w[3 * t + k] = w0[3 * t + k] * (vacuum ? 1 : m->eps[t]);
    P.w = w, P.id = id, P.n = np;
    bp = mk_xs_new_((size_t)np * (size_t)n, sizeof *bp), xp = mk_xs_new_((size_t)np * (size_t)n, sizeof *xp);
    if (!bp || !xp) goto done;
#define MK_XS_NET_(t, k) m->net[m->piece[m->v[t][k]]]
    for (int t = 0; t < nt; t++)
        for (int k = 0; k < 3; k++) {
            const int i = 3 * t + k, j = 3 * t + (k + 1) % 3;
            if ((id[i] < 0) == (id[j] < 0)) continue;
            const int g = id[i] < 0 ? MK_XS_NET_(t, k) : MK_XS_NET_(t, (k + 1) % 3);
            if (g < n) bp[(size_t)g * (size_t)np + (size_t)(id[i] < 0 ? id[j] : id[i])] += w[i];
        }
    if (np && (mk_xs_assemble_(&P) || mk_xs_solve_(&P.A, n, bp, xp, rtol, &R->its))) goto done;
#define MK_XS_U_(r, t, k) (id[3 * (t) + (k)] >= 0 ? xp[(size_t)(r) * (size_t)np + (size_t)id[3 * (t) + (k)]] : MK_XS_NET_(t, k) == (r))
    memset(R->hi, 0, (size_t)n * (size_t)n * sizeof *R->hi);
    for (int t = 0; t < nt; t++)
        for (int k = 0; k < 3; k++)
            for (int a = 0; a < n; a++) {
                const double da = w[3 * t + k] * (MK_XS_U_(a, t, (k + 1) % 3) - MK_XS_U_(a, t, k));
                if (da != 0) for (int b = 0; b <= a; b++) R->hi[a * n + b] += da * (MK_XS_U_(b, t, (k + 1) % 3) - MK_XS_U_(b, t, k));
            }
    for (int a = 0; a < n; a++) for (int b = 0; b < a; b++) R->hi[b * n + a] = R->hi[a * n + b];
    /* the flux function: an unknown for each fan of triangles about a node, one of each region at 0 */
    for (size_t i = 0; i < c3; i++) uf[i] = (int)i;
#if defined(MK_MUTATE) && MK_MUTATE == 3239
    for (int i = 0; i < m->n; i++) num[i] = -1; /* one a node: no flux between two strands that touch there */
    for (size_t i = 0; i < c3; i++) { int *q = num + m->v[i / 3][i % 3]; if (*q < 0) *q = (int)i; else mk_xs_join_(uf, *q, (int)i); }
#endif
    for (int t = 0; t < nt; t++) for (int k = 0; k < 3; k++) {
        const int h = m->adj[t][k];
        if (h > 3 * t + k) mk_xs_join_(uf, 3 * t + k, h / 3 * 3 + (h % 3 + 1) % 3), mk_xs_join_(uf, 3 * t + (k + 1) % 3, h);
    }
    for (int l = 0; l < nl; l++) base[l] = 1; /* a region's unknown at 0 not yet chosen */
    for (size_t i = 0; i < c3; i++) {
        const int r = mk_xs_root_(uf, (int)i);
        if (r != (int)i) { iq[i] = iq[r]; continue; }
        if (base[m->comp[i / 3]]) base[m->comp[i / 3]] = 0, iq[i] = -1;
        else iq[i] = nq++;
    }
    if (mk_xs_paths_(m, vacuum, way, from)) goto done;
    for (int l = 0; l < nl; l++) gen[l] = l && m->loop[2 * l] == m->loop[2 * l - 2] ? ng++ : -1;
#if defined(MK_MUTATE) && MK_MUTATE == 3240
    for (int t = 0; t < nt; t++) for (int k = 0; k < 3; k++) w[3 * t + k] = w0[3 * t + k] / (vacuum ? 1 : m->eps[t] * m->eps[t]);
#else
    for (int t = 0; t < nt; t++) for (int k = 0; k < 3; k++) w[3 * t + k] = w0[3 * t + k] / (vacuum ? 1 : m->eps[t]);
#endif
    Q.w = w, Q.id = iq, Q.n = nq;
    bq = mk_xs_new_((size_t)nq * (size_t)ng, sizeof *bq), xq = mk_xs_new_((size_t)nq * (size_t)ng, sizeof *xq);
    W = mk_xs_new_((size_t)ng * (size_t)ng, sizeof *W), X = mk_xs_new_((size_t)ng * (size_t)n, sizeof *X);
    N = mk_xs_new_((size_t)ng * (size_t)n, sizeof *N);
    if (!bq || !xq || !W || !X || !N) goto done;
    for (int l = 0; l < nl; l++) { /* a unit of flux from surface l to the base: the jump enters each triangle of the way and leaves it */
        if (gen[l] < 0) continue;
        double *b = bq + (size_t)gen[l] * (size_t)nq;
        for (int h = from[l]; h >= 0;) {
            const int t = h / 3, e[2] = {h % 3, way[t]};
            for (int s = 0; s < 2; s++) { /* w ((x[j] - x[i]) + z)^2 */
                const int k = e[s], i = iq[3 * t + k], j = iq[3 * t + (k + 1) % 3];
                const double z = (s ? -1 : 1) * w[3 * t + k];
                if (i >= 0) b[i] += z;
                if (j >= 0) b[j] -= z;
            }
            h = m->adj[t][way[t]], nx++;
        }
    }
    if (!(cross = mk_xs_new_(nx, sizeof *cross))) goto done;
    nx = 0;
    if (nq && (mk_xs_assemble_(&Q) || mk_xs_solve_(&Q.A, ng, bq, xq, rtol, &R->its))) goto done;
#define MK_XS_Q_(g, t, k) (iq[3 * (t) + (k)] >= 0 ? xq[(size_t)(g) * (size_t)nq + (size_t)iq[3 * (t) + (k)]] : 0)
    /* the energies: sum w (dx_a + z_a)(dx_b + z_b), the jumps z added first */
    for (int l = 0; l < nl; l++)
        if (gen[l] >= 0) for (int h = from[l]; h >= 0; h = m->adj[h / 3][way[h / 3]]) cross[nx++] = (mk_xs_side_){h / 3, gen[l], h % 3};
    qsort(cross, nx, sizeof *cross, mk_xs_side_cmp_);
    D = mk_xs_new_(3 * (size_t)ng, sizeof *D);
    if (!D) goto done;
    for (int t = 0; t < nt; t++) {
        for (int g = 0; g < ng; g++) for (int k = 0; k < 3; k++) D[3 * g + k] = MK_XS_Q_(g, t, (k + 1) % 3) - MK_XS_Q_(g, t, k);
#if defined(MK_MUTATE) && MK_MUTATE == 3241
        const double part = px < nx && cross[px].a == t ? .5 : 1; /* half the energy of the triangles on a way */
#else
        const double part = 1;
#endif
        for (; px < nx && cross[px].a == t; px++) /* in over one side and out over another, or both over one, when it begins there */
            D[3 * cross[px].b + cross[px].h] += 1, D[3 * cross[px].b + way[t]] -= 1;
        for (int a = 0; a < ng; a++)
            for (int k = 0; k < 3; k++) {
                const double da = part * w[3 * t + k] * D[3 * a + k];
                for (int b = 0; b <= a; b++) W[a * ng + b] += da * D[3 * b + k];
            }
    }
    if (mk_chol(W, ng)) goto done;
    /* lower bound: N W^-1 N', N the charges that a unit from each surface puts on the nets. X = W^-1 N', one row a generator */
    S = mk_xs_new_((size_t)(ng > n ? ng : n) * (size_t)(ng > n ? ng : n), sizeof *S), V = mk_xs_new_((size_t)n * (size_t)n, sizeof *V);
    if (!S || !V) goto done;
    for (int l = 0, b0 = 0; l < nl; l++) {
        if (gen[l] < 0) { b0 = l; continue; }
        const int i = m->net[m->loop[2 * l + 1]], j = m->net[m->loop[2 * b0 + 1]];
        if (i < n) X[gen[l] * n + i] += 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3242
        if (j < n) X[gen[l] * n + j] -= 0;
#else
        if (j < n) X[gen[l] * n + j] -= 1;
#endif
        from[gen[l]] = from[l]; /* by generator from here on: gen[l] <= l */
    }
    memcpy(N, X, (size_t)ng * (size_t)n * sizeof *N);
    for (int c = 0; c < n; c++) {
        for (int g = 0; g < ng; g++) S[g] = X[g * n + c];
        if (mk_chol_solve(W, ng, S)) goto done;
        for (int g = 0; g < ng; g++) X[g * n + c] = S[g];
    }
    for (int a = 0; a < n; a++)
        for (int b = 0; b <= a; b++) {
            double s = 0;
            for (int g = 0; g < ng; g++) s += N[g * n + a] * X[g * n + b];
            R->lo[a * n + b] = R->lo[b * n + a] = s;
        }
    /* modes V with V' lo V = 1: the greatest eigenvalue of V' hi V is 1 + err, and each triangle's share the sum over them */
    memcpy(V, R->lo, (size_t)n * (size_t)n * sizeof *V);
    if (mk_chol(V, n)) goto done;
    memset(S, 0, (size_t)n * (size_t)n * sizeof *S);
    for (int c = 0; c < n; c++) /* S = L^-T */
        for (int i = c; i >= 0; i--) {
            double s = i == c;
            for (int k = i + 1; k <= c; k++) s -= V[k * n + i] * S[k * n + c];
            S[i * n + c] = s / V[i * n + i];
        }
    um = mk_xs_new_((size_t)np, sizeof *um), qm = mk_xs_new_((size_t)nq, sizeof *qm), jm = mk_xs_new_(c3, sizeof *jm);
    if (!um || !qm || !jm) goto done;
    for (int c = 0; c < n; c++) {
        memset(um, 0, (size_t)np * sizeof *um);
        for (int r = 0; r < n; r++) for (int i = 0; i < np; i++) um[i] += xp[(size_t)r * (size_t)np + (size_t)i] * S[r * n + c];
        memset(qm, 0, (size_t)nq * sizeof *qm), memset(jm, 0, c3 * sizeof *jm);
        for (int g = 0; g < ng; g++) {
            double q = 0;
            for (int r = 0; r < n; r++) q += X[g * n + r] * S[r * n + c];
            for (int i = 0; i < nq; i++) qm[i] += q * xq[(size_t)g * (size_t)nq + (size_t)i];
            for (int h = from[g]; h >= 0; h = m->adj[h / 3][way[h / 3]]) jm[h] += q, jm[h / 3 * 3 + way[h / 3]] -= q;
        }
        for (int t = 0; t < nt; t++) {
            const double e = vacuum ? 1 : m->eps[t];
            double du[3], dq[3], s = 0;
            for (int k = 0; k < 3; k++) {
                const int i = 3 * t + k, j = 3 * t + (k + 1) % 3;
                const int ni = id[i] >= 0 ? 0 : MK_XS_NET_(t, k), nj = id[j] >= 0 ? 0 : MK_XS_NET_(t, (k + 1) % 3);
                du[k] = (id[j] >= 0 ? um[id[j]] : nj < n ? S[nj * n + c] : 0) - (id[i] >= 0 ? um[id[i]] : ni < n ? S[ni * n + c] : 0);
                dq[k] = (iq[j] >= 0 ? qm[iq[j]] : 0) - (iq[i] >= 0 ? qm[iq[i]] : 0) + jm[i];
                s += w0[i] * (e * du[k] * du[k] + dq[k] * dq[k] / e);
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3243
            eta[t] += s;
#else
            eta[t] += s - (du[2] * dq[0] - du[0] * dq[2]);
#endif
        }
    }
    H = mk_xs_new_(2 * (size_t)n * (size_t)n + (size_t)n, sizeof *H); /* V' hi V, its vectors, its values */
    if (!H) goto done;
    for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++)
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) H[a * n + b] += S[i * n + a] * R->hi[i * n + j] * S[j * n + b];
#if !(defined(MK_MUTATE) && MK_MUTATE == 3363)
    for (int a = 0; a < n; a++) for (int b = 0; b < a; b++) H[a * n + b] = H[b * n + a] = .5 * (H[a * n + b] + H[b * n + a]); /* a net coupled 1e6 times closer than another: the rounding is not symmetric */
#endif
    if (mk_sym_jacobi(H, n, H + n * n, H + 2 * n * n) < 0) goto done;
#if defined(MK_MUTATE) && MK_MUTATE == 3255
    R->err = H[2 * n * n] - 1; /* the best of the forms */
#else
    R->err = H[2 * n * n + n - 1] - 1;
#endif
    if (!(isfinite(R->err) && R->err > -1e-9)) goto done; /* a lower bound above the upper one: the arithmetic, not the mesh */
    rc = 0;
done:
    mk_csr_free(&P.A), mk_csr_free(&Q.A);
    free(id), free(num), free(uf), free(iq), free(way), free(from), free(gen), free(base), free(w), free(cross), free(D), free(bp), free(xp);
    free(bq), free(xq), free(W), free(X), free(N), free(V), free(S), free(H), free(um), free(qm), free(jm);
    return rc;
}

typedef struct { double e; int t, ver; } mk_xs_mark_;
static inline int mk_xs_mark_cmp_(const void *u, const void *v)
{
    const mk_xs_mark_ *a = u, *b = v;
    return a->e != b->e ? (a->e < b->e) - (a->e > b->e) : (a->t > b->t) - (a->t < b->t);
}

/* The bounds of C and C0 of the line whose bodies are given, for nets 0 .. n - 1 (n >= 2). opts NULL: the defaults. *bad
   (optional) is the body at fault or -1. 0, or a code above; with MK_XSEC_OK and MK_XSEC_WIDE *x is set, to be freed by
   mk_xsec_free; with the others it is empty. Units of length are the caller's: C is per metre of line in any. */
static inline int mk_xsec_solve(mk_xsec *x, int nb, const mk_xsec_body *B, const mk_xsec_opts *opts, int *bad)
{
    int b0, nnet = 0, rc;
    if (!bad) bad = &b0;
    *bad = -1;
    if (!x) return MK_XSEC_ARG;
    *x = (mk_xsec){0};
    const mk_xsec_opts o = opts ? *opts : mk_xsec_defaults();
    if (nb < 1 || nb > INT_MAX / 4 || !B || !(o.tol > 0) || !isfinite(o.tol)) return MK_XSEC_ARG;
    if (!(o.snap >= 0 && o.snap <= 1e-2) || o.max_nodes < 1) return MK_XSEC_ARG;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3237)
    if (!(o.eps_bg > 0) || !isfinite(o.eps_bg)) return MK_XSEC_EPS;
#endif
    for (int b = 0; b < nb; b++) {
        *bad = b;
        if (B[b].net < -1 || B[b].net >= nb) return MK_XSEC_ARG;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3238)
        if (B[b].net < 0 && (!(B[b].eps > 0) || !isfinite(B[b].eps))) return MK_XSEC_EPS;
#endif
        if (B[b].net >= nnet) nnet = B[b].net + 1;
    }
    *bad = -1;
    if (nnet < 2) return MK_XSEC_ARG;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3264)
    if (nnet > MK_XS_NETS_) return MK_XSEC_ARG;
#endif
    for (int g = 0; g < nnet; g++) { int b = 0; while (b < nb && B[b].net != g) b++; if (b == nb) return MK_XSEC_ARG; }
    const int n = nnet - 1;
    mk_xs_draw_ d = {0};
    mk_xs_tris_ T = {0};
    mk_xs_mesh_ m = {0};
    double *w = NULL, *eta = NULL, *M = NULL, snap;
    mk_xs_mark_ *q = NULL;
    if ((rc = mk_xs_draw_points_(&d, nb, B, o.snap, &snap, bad)) || (rc = mk_xs_draw_split_(&d, snap))) goto done;
    for (int b = 0, i; b < nb; b++) {
        for (i = 0; i < d.ne && d.e[i].body != b; i++) {}
        if (i == d.ne) { *bad = b, rc = MK_XSEC_EMPTY; goto done; }
#if !(defined(MK_MUTATE) && MK_MUTATE == 3263)
        if (d.moved[b] > o.tol * d.size[b]) { *bad = b, rc = MK_XSEC_SNAP; goto done; }
#endif
    }
    if ((rc = mk_xs_draw_cross_(&d, bad)) || (rc = mk_xs_faces_(&d, nb, B, &T, bad))) goto done;
    if ((rc = mk_xs_mesh_make_(&m, &d, &T, nb, B, nnet, o.eps_bg, bad))) goto done;
    x->eps = m.eps[0];
#if !(defined(MK_MUTATE) && MK_MUTATE == 3256)
    for (int t = 1; t < m.nt; t++) if (m.eps[t] != x->eps) x->eps = 0;
#endif
    rc = MK_XSEC_MEM;
    x->c = mk_xs_new_(6 * (size_t)nnet * (size_t)nnet, sizeof *x->c), M = mk_xs_new_(4 * (size_t)n * (size_t)n, sizeof *M);
    if (!x->c || !M) goto done;
    mk_xs_bounds_ R[2] = {{n, M, M + n * n, 0, 0}, {n, M + 2 * n * n, M + 3 * n * n, 0, 0}}; /* in vacuum, with the dielectrics */
    for (;;) {
        const size_t nt = (size_t)m.nt;
        rc = MK_XSEC_MEM;
        if (mk_xs_grow_(&w, 3 * nt, sizeof *w) || mk_xs_grow_(&eta, nt, sizeof *eta) || mk_xs_grow_(&q, nt, sizeof *q)) goto done;
        rc = MK_XSEC_SOLVE;
        for (int t = 0; t < m.nt; t++) { eta[t] = 0; if (mk_xs_weights_(&m, t, w + 3L * t)) goto done; }
        if (mk_xs_bounds_make_(&m, nnet, 1, w, eta, MK_XS_RTOL_, R) || (x->eps == 0 && mk_xs_bounds_make_(&m, nnet, 0, w, eta, MK_XS_RTOL_, R + 1))) goto done;
        x->steps++;
        x->err0 = R[0].err, x->err = x->eps == 0 ? R[1].err : R[0].err;
        rc = MK_XSEC_OK;
        if (x->err0 <= o.tol && x->err <= o.tol) break;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3247)
        rc = MK_XSEC_WIDE;
#endif
        if (m.n >= o.max_nodes) break;
        double sum = 0, part = 0; /* those with four fifths of the distance (MADE UP; a half to 0.95 costs the same) */
        for (int t = 0; t < m.nt; t++) sum += fmax(eta[t], 0), q[t] = (mk_xs_mark_){eta[t], t, m.ver[t]};
        qsort(q, (size_t)m.nt, sizeof *q, mk_xs_mark_cmp_);
        for (size_t i = 0; i < nt && part < .8 * sum; part += fmax(q[i++].e, 0))
            if (m.ver[q[i].t] == q[i].ver && m.n < o.max_nodes && mk_xs_refine_(&m, q[i].t)) { rc = MK_XSEC_MEM; goto done; }
    }
    x->n = nnet, x->nodes = m.n, x->triangles = m.nt;
    double **A[6] = {&x->c, &x->c_lo, &x->c_hi, &x->c0, &x->c0_lo, &x->c0_hi};
    const double e0 = 1 / (MK_TLINE_ETA_ * MK_TLINE_C_);
    for (int k = 1; k < 6; k++) *A[k] = x->c + (size_t)k * (size_t)nnet * (size_t)nnet;
    for (int k = 0; k < 2; k++) { /* the last net's row and column from the sums */
        const int s = k ? 0 : x->eps == 0; /* k 0: C, 1: C0 */
        const double f = k || x->eps == 0 ? e0 : e0 * x->eps;
        for (int h = 0; h < 2; h++) {
            const double *from = h ? R[s].hi : R[s].lo;
            double *to = *A[3 * k + 1 + h];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) {
                    const double v = f * from[i * n + j];
#if defined(MK_MUTATE) && MK_MUTATE == 3258
                    to[i * nnet + j] = v;
#else
                    to[i * nnet + j] = v, to[i * nnet + n] -= v, to[n * nnet + j] -= v, to[n * nnet + n] += v;
#endif
                }
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3254
        for (int i = 0; i < nnet * nnet; i++) (*A[3 * k])[i] = (*A[3 * k + 2])[i];
#else
        for (int i = 0; i < nnet * nnet; i++) (*A[3 * k])[i] = .5 * (*A[3 * k + 1])[i] + .5 * (*A[3 * k + 2])[i];
#endif
    }
done:
#if !(defined(MK_MUTATE) && MK_MUTATE == 3259)
    if (rc < 0) mk_xsec_free(x);
#endif
    mk_xs_draw_free_(&d), mk_xs_mesh_free_(&m);
    free(T.t), free(w), free(eta), free(M), free(q);
    return rc;
}

/* ---- lines ---- */
static inline int mk_xs_inverse_(const double *A, int n, double *inverse, double *L)
{
    memcpy(L, A, (size_t)n * (size_t)n * sizeof *L);
    if (mk_chol(L, n)) return -1;
    for (int c = 0; c < n; c++) { /* the inverse is symmetric: column c in row c */
        for (int i = 0; i < n; i++) inverse[c * n + i] = i == c;
        if (mk_chol_solve(L, n, inverse + c * n)) return -1;
    }
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) inverse[i * n + j] = inverse[j * n + i] = .5 * (inverse[i * n + j] + inverse[j * n + i]);
    return 0;
}

/* The line of ns signal nets sig[]. A net with flt[net] != 0 floats: no net charge and no net current, as a screen or a
   pair left open at both ends (flt NULL: none). All others are the ground, the return conductor; there must be one. C[3
   ns ns] (F/m) and L[3 ns ns] (H/m): the value, the lower bound and the upper one, each ns x ns. L is the external
   inductance of perfect conductors, mu0 eps0 times the inverse of C in vacuum. 0, or -1 (an argument, no memory). */
static inline int mk_xsec_reduce(const mk_xsec *x, int ns, const int *sig, const int *flt, double *C, double *L)
{
    if (!x || !x->c || ns < 1 || ns >= x->n || !sig || !C || !L) return -1;
    const int n = x->n;
    int rc = -1, m = ns;
    int *at = malloc((size_t)n * sizeof *at);
    double *K = malloc(4 * (size_t)n * (size_t)n * sizeof *K);
    if (!at || !K) goto done;
    double *inverse = K + n * n, *F = inverse + n * n, *S = F + n * n;
    for (int i = 0; i < ns; i++) {
        if (sig[i] < 0 || sig[i] >= n || (flt && flt[sig[i]])) goto done;
        for (int j = 0; j < i; j++) if (sig[j] == sig[i]) goto done;
        at[i] = sig[i];
    }
    for (int i = 0; flt && i < n; i++) if (flt[i]) at[m++] = i;
    if (m >= n) goto done;
#if defined(MK_MUTATE) && MK_MUTATE == 3249
    m = ns;
#endif
    const double mu_eps = 1 / (MK_TLINE_C_ * MK_TLINE_C_);
    for (int k = 0; k < 6; k++) { /* C, its bounds; C0, its bounds, whose inverses bound L the other way round */
#if defined(MK_MUTATE) && MK_MUTATE == 3248
        const double *A = (double *const[]){x->c, x->c_lo, x->c_hi, x->c0, x->c0_lo, x->c0_hi}[k];
#elif defined(MK_MUTATE) && MK_MUTATE == 3250
        const double *A = (double *const[]){x->c, x->c_lo, x->c_hi, x->c, x->c_hi, x->c_lo}[k];
#else
        const double *A = (double *const[]){x->c, x->c_lo, x->c_hi, x->c0, x->c0_hi, x->c0_lo}[k];
#endif
        double *out = (k < 3 ? C : L) + (size_t)(k % 3) * (size_t)ns * (size_t)ns;
        for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) K[i * m + j] = A[at[i] * n + at[j]];
        if (k < 3 && m == ns) { memcpy(out, K, (size_t)ns * (size_t)ns * sizeof *K); continue; }
        if (mk_xs_inverse_(K, m, inverse, F)) goto done;
        for (int i = 0; i < ns; i++) for (int j = 0; j < ns; j++) S[i * ns + j] = (k < 3 ? 1 : mu_eps) * inverse[i * m + j];
        if (k >= 3) memcpy(out, S, (size_t)ns * (size_t)ns * sizeof *S);
        else if (mk_xs_inverse_(S, ns, out, F)) goto done;
    }
    rc = 0;
done:
    free(at), free(K);
    return rc;
}

typedef struct { double v, lo, hi; } mk_xsec_val;
typedef struct {
    mk_xsec_val z;       /* characteristic impedance, ohm */
    mk_xsec_val delay;   /* s/m */
    mk_xsec_val eps_eff; /* (delay times the speed of light)^2 */
    mk_xsec_val c, l;    /* F/m, H/m */
} mk_xsec_mode;

static inline mk_xsec_mode mk_xs_mode_(const mk_xsec *x, mk_xsec_val c, mk_xsec_val l)
{
    mk_xsec_mode m = {.c = c, .l = l};
    m.z = (mk_xsec_val){sqrt(l.v / c.v), sqrt(l.lo / c.hi), sqrt(l.hi / c.lo)};
    m.delay = (mk_xsec_val){sqrt(l.v) * sqrt(c.v), sqrt(l.lo) * sqrt(c.lo), sqrt(l.hi) * sqrt(c.hi)};
    if (x->eps > 0) m.delay.v = m.delay.lo = m.delay.hi = sqrt(x->eps) / MK_TLINE_C_; /* one medium: every wave's */
    m.eps_eff = (mk_xsec_val){m.delay.v * MK_TLINE_C_, m.delay.lo * MK_TLINE_C_, m.delay.hi * MK_TLINE_C_};
    m.eps_eff = (mk_xsec_val){m.eps_eff.v * m.eps_eff.v, m.eps_eff.lo * m.eps_eff.lo, m.eps_eff.hi * m.eps_eff.hi};
    return m;
}

/* One signal conductor against the ground. 0 or -1, as mk_xsec_reduce. */
static inline int mk_xsec_line(const mk_xsec *x, int sig, const int *flt, mk_xsec_mode *m)
{
    double C[3], L[3];
    if (!m || mk_xsec_reduce(x, 1, &sig, flt, C, L)) return -1;
    *m = mk_xs_mode_(x, (mk_xsec_val){C[0], C[1], C[2]}, (mk_xsec_val){L[0], L[1], L[2]});
    return 0;
}

/* Two signal conductors a and b. Differential: +-V/2 on them, the current I out on a and back on b, z = V/I. Common: V on
   both, the currents added. The odd impedance is half the differential one, the even twice the common one: each one's
   own, in a pair alike on both sides. Where the two differ, the modes couple: skew = (Caa - Cbb)/(Caa + Cbb), and z and
   delay are each mode's alone. With no ground (a and b, and what floats) only the differential mode exists: common and
   even are NaN. 0 or -1, as mk_xsec_reduce. */
typedef struct { mk_xsec_mode diff, common; mk_xsec_val odd, even; double skew; } mk_xsec_modes;
static inline int mk_xsec_pair(const mk_xsec *x, int a, int b, const int *flt, mk_xsec_modes *p)
{
    if (!p || !x || !x->c || a < 0 || b < 0 || a >= x->n || b >= x->n || a == b) return -1;
    int ground = 0;
    for (int i = 0; i < x->n; i++) ground += i != a && i != b && !(flt && flt[i]);
    const double nan_ = (double)NAN;
    const mk_xsec_val none = {nan_, nan_, nan_};
    if (!ground) {
        if (flt && flt[b]) return -1;
        *p = (mk_xsec_modes){.common = {none, none, none, none, none}, .even = none};
        if (mk_xsec_line(x, a, flt, &p->diff)) return -1;
    } else {
        double C[12], L[12];
        if (mk_xsec_reduce(x, 2, (int[]){a, b}, flt, C, L)) return -1;
        mk_xsec_val v[4];
        for (int k = 0; k < 3; k++) {
            const double *c = C + 4 * k, *l = L + 4 * k;
            double q[4] = {(c[0] + c[3] - c[1] - c[2]) / 4, l[0] + l[3] - l[1] - l[2], c[0] + c[3] + c[1] + c[2], (l[0] + l[3] + l[1] + l[2]) / 4};
#if defined(MK_MUTATE) && MK_MUTATE == 3251
            q[0] *= 2;
#endif
            for (int i = 0; i < 4; i++) *(k == 0 ? &v[i].v : k == 1 ? &v[i].lo : &v[i].hi) = q[i];
        }
        p->diff = mk_xs_mode_(x, v[0], v[1]), p->common = mk_xs_mode_(x, v[2], v[3]);
#if defined(MK_MUTATE) && MK_MUTATE == 3252
        p->even = p->common.z;
#else
        p->even = (mk_xsec_val){2 * p->common.z.v, 2 * p->common.z.lo, 2 * p->common.z.hi};
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3253
        p->skew = 0;
#else
        p->skew = (C[0] - C[3]) / (C[0] + C[3]);
#endif
    }
    p->odd = (mk_xsec_val){.5 * p->diff.z.v, .5 * p->diff.z.lo, .5 * p->diff.z.hi};
    return 0;
}

#endif
