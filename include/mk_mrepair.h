/* Repair an owned, indexed triangle surface, or take three independent corners per triangle.
   The stage calls below use the same algorithms as mk_mrepair. Distances are in the
   caller's units. A refusal leaves the mesh, its buffers and the report untouched. */
#ifndef MK_MREPAIR_H
#define MK_MREPAIR_H
#include "mk_fdtd_auto_geom.h"
#include "mk_refit.h"
#include "mk_rng.h"
#include <stdbool.h>

enum { MK_MREPAIR_INVALID = -1, MK_MREPAIR_MEMORY = -2, MK_MREPAIR_TOPOLOGY = 1,
       MK_MREPAIR_HOLE, MK_MREPAIR_CROSSING, MK_MREPAIR_RANGE };

typedef struct {
    double weld;         /* inclusive Euclidean radius; zero joins equal coordinates */
    double field_h;      /* positive spacing for a rebuild; zero chooses from its extent */
    int allow_field;     /* zero requires a certified exact construction */
    int max_loop;        /* largest boundary admitted to the cubic triangulation */
    size_t max_nodes;    /* largest local grid admitted to a repair */
} mk_mrepair_opts;
typedef struct {
    int welded, degenerate, duplicate, unused;
    int split_edges, split_vertices, seam_edges, flipped, holes, fill_faces;
    long crossings;
    int exact_regions, field_regions;
    double weld_move, field_move, field_spacing;
} mk_mrepair_report;

static inline mk_mrepair_opts mk_mrepair_defaults(void)
{
    /* MADE UP work budgets: 256 vertices per rim and 1,000,000 nodes per grid. */
    return (mk_mrepair_opts){0, 0, 1, 256, 1000000};
}

static inline int mk_mr_args_(const mk_gmesh *m, const mk_mrepair_opts *o)
{
    if (!m || !o || !isfinite(o->weld) || o->weld < 0 || !isfinite(o->field_h) ||
        o->field_h < 0 || (o->allow_field != 0 && o->allow_field != 1) ||
        o->max_loop < 3 || !o->max_nodes) return MK_MREPAIR_INVALID;
    if (m->nv < 1 || m->nt < 1 || !m->V || !m->T) return MK_MREPAIR_INVALID;
    /* The topology and BVH store corner and node indices in int. */
    if (m->nt > (INT_MAX-1)/3 || m->nv > (INT_MAX-1)/3 ||
        (size_t)m->nv > SIZE_MAX/(3*sizeof(double)) ||
        (size_t)m->nt > SIZE_MAX/(3*sizeof(int))) return MK_MREPAIR_RANGE;
    for (size_t i = 0; i < 3*(size_t)m->nv; i++)
        if (!isfinite(m->V[i])) return MK_MREPAIR_INVALID;
    for (size_t i = 0; i < 3*(size_t)m->nt; i++)
        if (m->T[i] < 0 || m->T[i] >= m->nv) return MK_MREPAIR_INVALID;
    return 0;
}

static inline int mk_mr_copy_(const mk_gmesh *src, mk_gmesh *dst)
{
    size_t vb = 3*(size_t)src->nv*sizeof(double), tb = 3*(size_t)src->nt*sizeof(int);
    dst->V = malloc(vb);
    dst->T = malloc(tb);
    if (!dst->V || !dst->T) return MK_MREPAIR_MEMORY;
    if (src->keep) {
        unsigned char *marks = malloc((size_t)src->nv);
        if (!marks) return MK_MREPAIR_MEMORY;
        memcpy(marks, src->keep, (size_t)src->nv);
        dst->keep = marks;
    }
    dst->nv = src->nv; dst->nt = src->nt;
    memcpy(dst->V, src->V, vb);
    memcpy(dst->T, src->T, tb);
    return 0;
}

static inline int mk_mr_same_(const mk_gmesh *a, const mk_gmesh *b)
{
    return a->nv == b->nv && a->nt == b->nt && !!a->keep == !!b->keep &&
           !memcmp(a->V, b->V, 3*(size_t)a->nv*sizeof(double)) &&
           !memcmp(a->T, b->T, 3*(size_t)a->nt*sizeof(int)) &&
           (!a->keep || !memcmp(a->keep, b->keep, (size_t)a->nv));
}

static inline uint64_t mk_mr_coord_bits_(double x)
{
    if (x == 0) return 0;        /* -0 and +0 occupy the same position */
    uint64_t bits;
    memcpy(&bits, &x, sizeof bits);
    return bits;
}

typedef struct { uint64_t cell; int radius; } mk_mr_axis_;

static inline mk_mr_axis_ mk_mr_axis_key_(double x, int exponent, bool exact)
{
    if (!exact) {
        long double q = ldexpl((long double)x, -exponent);
        if (fabsl(q) < 0x1p54L) return (mk_mr_axis_){(uint64_t)(int64_t)floorl(q), 1};
        /* Here even the adjacent binary64 toward zero is more than one cell away.
           Equal coordinates still meet without narrowing an unbounded quotient. */
    }
    return (mk_mr_axis_){mk_mr_coord_bits_(x), 0};
}

static inline size_t mk_mr_bucket_(uint64_t x, uint64_t y, uint64_t z, size_t mask)
{
    return (size_t)mk_mix64(x * UINT64_C(0x9e3779b97f4a7c15) ^ y * UINT64_C(0xc2b2ae3d27d4eb4f)
                            ^ z * UINT64_C(0x165667b19e3779f9)) & mask;
}

/* Exact fallback for a comparison at the radius, or a face beyond mk_geom's
   orientation exponent range. Each product is two signed 53-bit integers times
   a power of two. A gap of more than 110 bits separates a nonzero higher sum
   from all ten lower products together. Each connected group therefore needs
   at most 9*110+106+4 bits in mathkit's 1536-bit integer. */
static inline int mk_mr_product_sign_(const double *a, const double *b, const int *powers, int n)
{
    struct term { int64_t a, b; int e; } terms[10];
    int used = 0;
    for (int i = 0; i < n; ++i) {
        if (a[i] == 0 || b[i] == 0) continue;
        int ea, eb;
        int64_t ma = (int64_t)ldexp(frexp(a[i], &ea), 53);
        int64_t mb = (int64_t)ldexp(frexp(b[i], &eb), 53);
        struct term t = {ma, mb, ea + eb - 106 + (powers ? powers[i] : 0)};
        int j = used++;
        while (j && terms[j-1].e < t.e) { terms[j] = terms[j-1]; --j; }
        terms[j] = t;
    }
    for (int first = 0; first < used;) {
        int end = first + 1;
        while (end < used && terms[end-1].e - terms[end].e <= 110) ++end;
        mk_poly2_z sum = {0};
        for (int j = first; j < end; ++j) {
            int shift = terms[j].e - terms[end-1].e;
            mk_poly2_z scale = {.n = shift/32 + 1};
            scale.d[shift/32] = UINT32_C(1) << (shift%32);
            mk_poly2_z product = mk_p2_mul(mk_p2_i(terms[j].a), mk_p2_i(terms[j].b));
            sum = mk_p2_add(sum, mk_p2_mul(product, scale));
        }
        if (sum.n) return sum.n > 0 ? 1 : -1;
        first = end;
    }
    return 0;
}

static inline bool mk_mr_near_(const double *a, const double *b, double radius)
{
    long double eps = (long double)radius;
    long double dx = fabsl((long double)a[0] - (long double)b[0]), dy = fabsl((long double)a[1] - (long double)b[1]);
    long double dz = fabsl((long double)a[2] - (long double)b[2]);
    if (dx > eps || dy > eps || dz > eps) return false;
#if LDBL_MAX_EXP <= 2*DBL_MAX_EXP+3 || LDBL_MIN_EXP >= 2*(DBL_MIN_EXP-DBL_MANT_DIG)
    dx /= eps; dy /= eps; dz /= eps; eps = 1;
#endif
    long double d2 = dx*dx + dy*dy + dz*dz, r2 = eps*eps;
    if (d2 < r2 * (1 - 16*LDBL_EPSILON)) return true;
    if (d2 > r2 * (1 + 16*LDBL_EPSILON)) return false;
    double x[10], y[10];
    const int powers[10] = {0,0,1, 0,0,1, 0,0,1, 0};
    for (int k = 0; k < 3; ++k) {
        x[3*k] = y[3*k] = a[k];
        x[3*k+1] = y[3*k+1] = b[k];
        x[3*k+2] = -a[k]; y[3*k+2] = b[k];
    }
    x[9] = -radius; y[9] = radius;
    return mk_mr_product_sign_(x, y, powers, 10) <= 0;
}

static inline bool mk_mr_large_exponent_(double x)
{
    return x != 0 && (fabs(x) < 0x1p-480 || fabs(x) > 0x1p500);
}

static inline bool mk_mr_flat_(const double *a, const double *b, const double *c, bool wide)
{
    if (wide) for (int i = 0; i < 3; ++i) {
        if (!mk_mr_large_exponent_(a[i]) && !mk_mr_large_exponent_(b[i]) && !mk_mr_large_exponent_(c[i])) continue;
        for (int k = 0; k < 3; ++k) {
            int j = (k+1)%3;
            double x[] = {a[k], -a[j], b[k], -b[j], c[k], -c[j]};
            double y[] = {b[j], b[k], c[j], c[k], a[j], a[k]};
            if (mk_mr_product_sign_(x, y, NULL, 6)) return false;
        }
        return true;
    }
    return mk_tri_flat_(a, b, c);
}

static inline void mk_mr_components_(const mk_gmesh *g, double eps, int *parent, int *next, int *head, size_t mask)
{
    int exponent = 0;
    if (eps > 0 && frexp(eps, &exponent) == 0.5) --exponent;
    for (int i = 0; i < g->nv; ++i) {
        const double *p = g->V + (size_t)i * 3;
        mk_mr_axis_ axis[3];
        for (int k = 0; k < 3; ++k) axis[k] = mk_mr_axis_key_(p[k], exponent, eps == 0);
        size_t center = mk_mr_bucket_(axis[0].cell, axis[1].cell, axis[2].cell, mask);
        int same = -1;
        for (int link = head[center]; link; link = next[link-1]) {
            int j = link - 1;
            const double *q = g->V + (size_t)j * 3;
            if (p[0] == q[0] && p[1] == q[1] && p[2] == q[2]) { same = j; break; }
        }
        if (same >= 0) { parent[i] = mk_fdtd_auto_root_(parent, same); continue; }
        int root = parent[i] = i;
        if (eps > 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3460
            axis[0].radius = axis[1].radius = axis[2].radius = 0; /* miss adjacent cells */
#endif
            for (int x = -axis[0].radius; x <= axis[0].radius; ++x)
                for (int y = -axis[1].radius; y <= axis[1].radius; ++y)
                    for (int z = -axis[2].radius; z <= axis[2].radius; ++z) {
                        size_t h = mk_mr_bucket_(axis[0].cell+x, axis[1].cell+y, axis[2].cell+z, mask);
                        for (int link = head[h]; link; link = next[link-1]) {
                            int j = link - 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3461
                            int candidate = mk_fdtd_auto_root_(parent, j); /* miss chains through a merged vertex */
#else
                            int candidate = j;
#endif
                            if (!mk_mr_near_(p, g->V + (size_t)candidate * 3, eps)) continue;
                            int other = mk_fdtd_auto_root_(parent, j);
                            if (other < root) { parent[root] = other; root = other; }
                            else parent[other] = root;
                        }
                    }
        }
        next[i] = head[center];
        head[center] = i + 1;
    }
}

static inline int mk_mr_weld_(mk_gmesh *m, double eps, mk_mrepair_report *r)
{
    size_t cap = 16;
    while (cap < 2*(size_t)m->nv) {
        if (cap > SIZE_MAX/(2*sizeof(int))) return MK_MREPAIR_RANGE;
        cap *= 2;
    }
    int *head = calloc(cap, sizeof *head);
    int *next = malloc((size_t)m->nv*sizeof *next), *map = malloc((size_t)m->nv*sizeof *map);
    if (!head || !next || !map) { free(head); free(next); free(map); return MK_MREPAIR_MEMORY; }
    mk_mr_components_(m, eps, map, next, head, cap-1);
    free(head); free(next);
    for (int i = 0; i < m->nv; i++) {
        int root = map[i] = mk_fdtd_auto_root_(map, i);
        if (root == i) continue;
        const double *p = m->V + 3*(size_t)i, *q = m->V + 3*(size_t)root;
        const double d = hypot(hypot(p[0]-q[0], p[1]-q[1]), p[2]-q[2]);
        if (!isfinite(d)) { free(map); return MK_MREPAIR_RANGE; }
#if defined(MK_MUTATE) && MK_MUTATE == 3466
        r->weld_move = fmax(r->weld_move, fmin(eps, d)); /* a chain's endpoints can move farther */
#else
        r->weld_move = fmax(r->weld_move, d);
#endif
    }
    int n = 0;
    for (int i = 0; i < m->nv; i++) {
        if (map[i] != i) { map[i] = map[map[i]]; continue; }
        if (i != n) {
            memcpy(m->V + 3*(size_t)n, m->V + 3*(size_t)i, 3*sizeof(double));
#if !defined(MK_MUTATE) || MK_MUTATE != 3465
            if (m->keep) m->keep[n] = m->keep[i];
#endif
        }
        map[i] = n++;
    }
    if (n != m->nv) {
        for (size_t i = 0; i < 3*(size_t)m->nt; i++) m->T[i] = map[m->T[i]];
        r->welded = m->nv - n;
        m->nv = n;
    }
    free(map);
    return 0;
}

typedef struct { int v[3], face; } mk_mr_face_;
static inline int mk_mr_facecmp_(const void *x, const void *y)
{
    const mk_mr_face_ *a = x, *b = y;
    for (int k = 0; k < 3; k++)
        if (a->v[k] != b->v[k]) return a->v[k] < b->v[k] ? -1 : 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3464
    return b->face - a->face; /* keep the last copy, potentially reversed */
#else
    return a->face - b->face;
#endif
}

static inline int mk_mr_clean_(mk_gmesh *m, mk_mrepair_report *r)
{
    if ((size_t)m->nt > SIZE_MAX/sizeof(mk_mr_face_)) return MK_MREPAIR_RANGE;
    mk_mr_face_ *keys = malloc((size_t)m->nt*sizeof *keys);
    unsigned char *drop = calloc((size_t)m->nt, 1);
    int *used = calloc((size_t)m->nv, sizeof *used);
    if (!keys || !drop || !used) { free(keys); free(drop); free(used); return MK_MREPAIR_MEMORY; }
    int nk = 0, wide = 0;
    for (size_t k = 0; k < 3*(size_t)m->nv; k++)
        if (mk_mr_large_exponent_(m->V[k])) { wide = 1; break; }
    for (int f = 0; f < m->nt; f++) {
        const int *t = m->T + 3*(size_t)f;
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0] ||
#if defined(MK_MUTATE) && MK_MUTATE == 3462
            (wide < 0)) { /* three distinct collinear vertices kept */
#else
            mk_mr_flat_(m->V+3*(size_t)t[0], m->V+3*(size_t)t[1], m->V+3*(size_t)t[2], wide != 0)) {
#endif
            drop[f] = 1; r->degenerate++; continue;
        }
        mk_mr_face_ *key = keys + nk++;
        memcpy(key->v, t, sizeof key->v);
        key->face = f;
#if !defined(MK_MUTATE) || MK_MUTATE != 3463
        for (int k = 1; k < 3; k++)
            for (int j = k; j > 0 && key->v[j-1] > key->v[j]; j--) {
                int tmp = key->v[j-1]; key->v[j-1] = key->v[j]; key->v[j] = tmp;
            }
#endif
    }
    qsort(keys, (size_t)nk, sizeof *keys, mk_mr_facecmp_);
    for (int i = 1; i < nk; i++)
        if (!memcmp(keys[i-1].v, keys[i].v, sizeof keys[i].v)) {
            drop[keys[i].face] = 1; r->duplicate++;
        }
    int nf = 0;
    for (int f = 0; f < m->nt; f++) {
        if (drop[f]) continue;
        int *t = m->T + 3*(size_t)f;
        for (int k = 0; k < 3; k++) used[t[k]] = 1;
        if (nf != f) memcpy(m->T+3*(size_t)nf, t, 3*sizeof(int));
        nf++;
    }
    m->nt = nf;
    int nv = 0;
    for (int i = 0; i < m->nv; i++) {
#if !defined(MK_MUTATE) || MK_MUTATE != 3467
        if (!used[i]) continue;
#endif
        if (i != nv) {
            memcpy(m->V+3*(size_t)nv, m->V+3*(size_t)i, 3*sizeof(double));
            if (m->keep) m->keep[nv] = m->keep[i];
        }
        used[i] = nv++;
    }
    r->unused = m->nv - nv;
    m->nv = nv;
    if (r->unused)
        for (size_t i = 0; i < 3*(size_t)nf; i++) m->T[i] = used[m->T[i]];
    free(keys); free(drop); free(used);
    return nf ? 0 : MK_MREPAIR_TOPOLOGY;
}

/* Sorted undirected edge uses. The payload names the start corner in the face array,
   so an edge with equal directions retains the evidence needed to repair it. */
static inline int mk_mrt_next_(int h) { return h % 3 == 2 ? h - 2 : h + 1; }
static inline int64_t mk_mrt_key_(int a, int b, int nv)
{
    return a < b ? (int64_t)a * nv + b : (int64_t)b * nv + a;
}
static inline int mk_mrt_edges_(const mk_gmesh *m, mk_cut_he_ **out)
{
    *out = NULL;
    if (m->nt < 1 || m->nv < 3) return MK_MREPAIR_TOPOLOGY;
    if (m->nt > INT_MAX / 3 || (size_t)m->nt > SIZE_MAX / (3 * sizeof **out)) return MK_MREPAIR_RANGE;
    const int n = 3 * m->nt;
    mk_cut_he_ *e = malloc((size_t)n * sizeof *e);
    if (!e) return MK_MREPAIR_MEMORY;
    for (int h = 0; h < n; h++) {
        const int a = m->T[h], b = m->T[mk_mrt_next_(h)];
        if (a < 0 || a >= m->nv || b < 0 || b >= m->nv || a == b) {
            free(e);
            return MK_MREPAIR_TOPOLOGY;
        }
        e[h] = (mk_cut_he_){mk_mrt_key_(a, b, m->nv), h};
    }
    qsort(e, (size_t)n, sizeof *e, mk_cut_hecmp_);
    *out = e;
    return 0;
}
static inline int mk_mrt_end_(const mk_cut_he_ *e, int first, int n)
{
    int j = first + 1;
    while (j < n && e[j].key == e[first].key) j++;
    return j;
}

static inline void mk_mrt_join_pair_(const int *tri, int *p, int a, int b)
{
    const int an = mk_mrt_next_(a), bn = mk_mrt_next_(b), same = tri[a] == tri[b];
    p[mk_graft_find_(p,a)] = mk_graft_find_(p,same ? b : bn);
    p[mk_graft_find_(p,an)] = mk_graft_find_(p,same ? bn : b);
}

/* At each vertex, join face corners across ordinary two-use edges. A caller
   with identified sheets may also name a mutual pair of halfedges at an
   overloaded edge. A missing pair (-1, or NULL for all) cuts the edge. With
   all overloaded edges cut, the free ends of each corner fan number at most
   two, so assigning a vertex per fan splits both pinches and overloaded edges. */
static inline int mk_mrt_split_pairs_(mk_gmesh *m, mk_mrepair_report *r,
                                     const mk_cut_he_ *e, const int *mate)
{
    int rc = 0;
    const int nc = 3 * m->nt, nv = m->nv;
    int *p = malloc((size_t)nc * sizeof *p), *id = malloc((size_t)nc * sizeof *id);
    unsigned char *seen = calloc((size_t)nv, 1);
    if (!p || !id || !seen) { rc = MK_MREPAIR_MEMORY; goto done; }
    for (int i = 0; i < nc; i++) p[i] = i, id[i] = -1;
    for (int i = 0, j; i < nc; i = j) {
        j = mk_mrt_end_(e, i, nc);
        if (j - i > 2) {
#if defined(MK_MUTATE) && MK_MUTATE == 3471
            rc = MK_MREPAIR_TOPOLOGY; goto done; /* leave an overloaded edge unsplit */
#else
            r->split_edges++;
#endif
            if (mate) for (int k = i; k < j; k++) {
                const int a = e[k].t, b = mate[a];
                if (b == -1) continue;
                if (b < 0 || b >= nc || b == a || mate[b] != a ||
                    mk_mrt_key_(m->T[b],m->T[mk_mrt_next_(b)],nv) != e[i].key) {
                    rc = MK_MREPAIR_TOPOLOGY; goto done;
                }
                if (a < b) mk_mrt_join_pair_(m->T,p,a,b);
            }
        } else if (j-i == 2) mk_mrt_join_pair_(m->T,p,e[i].t,e[i+1].t);
    }
    int nnew = nv;
    for (int h = 0; h < nc; h++) {
        const int root = mk_graft_find_(p, h), v = m->T[h];
        if (id[root] >= 0) continue;
        if (!seen[v]) { id[root] = v; seen[v] = 1; }
        else {
#if defined(MK_MUTATE) && MK_MUTATE == 3470
            id[root] = v; /* retain a pinch between disjoint fans */
#else
            if (nnew == INT_MAX) { rc = MK_MREPAIR_RANGE; goto done; }
            id[root] = nnew++;
#endif
        }
    }
    if (nnew > nv) {
        if ((size_t)nnew > SIZE_MAX / (3 * sizeof *m->V)) { rc = MK_MREPAIR_RANGE; goto done; }
        double *vnew = realloc(m->V, 3 * (size_t)nnew * sizeof *vnew);
        if (!vnew) { rc = MK_MREPAIR_MEMORY; goto done; }
        m->V = vnew;
        if (m->keep) {
            unsigned char *keep = realloc(m->keep, (size_t)nnew);
            if (!keep) { rc = MK_MREPAIR_MEMORY; goto done; }
            m->keep = keep;
        }
        for (int h = 0; h < nc; h++) {
            const int old = m->T[h], copy = id[mk_graft_find_(p, h)];
            if (copy == old) continue;
            memcpy(m->V + 3*(size_t)copy, m->V + 3*(size_t)old, 3 * sizeof *m->V);
            if (m->keep) m->keep[copy] = m->keep[old];
            m->T[h] = copy;
        }
        r->split_vertices += nnew - nv;
        m->nv = nnew;
    }
done:
    free(p); free(id); free(seen);
    return rc;
}

static inline long double mk_mrt_area2_(const double *a, const double *b, const double *c, long double normal[3])
{
    long double u[3], v[3];
    mk_seg_diff3_(b, a, u); mk_seg_diff3_(c, a, v);
    mk_seg_cross_(u, NULL, v, NULL, normal);
    return hypotl(hypotl(normal[0], normal[1]), normal[2]);
}

/* Across an exposed face the winding jumps by one. Its own solid angle tends
   to opposite half turns from the two sides; the other faces give their common
   average, +1/2 outward or -1/2 inward, right on the face. Omit the widest face
   from this one query. Three times (corner minus its centroid), in a shared
   power-of-two unit, avoids subtracting a rounded world-coordinate centroid. */
static inline int mk_mrt_inward_(const mk_gmesh *m, const int *faces, int nf,
                                const signed char *flip, int *inward)
{
    if (nf < 4) return MK_MREPAIR_TOPOLOGY;
    if ((size_t)nf > SIZE_MAX / (9 * sizeof(double))) return MK_MREPAIR_RANGE;
    long double largest = 0, normal[3];
    int hold = 0;
    for (int i = 0; i < nf; i++) {
        const int *t = m->T + 3 * (size_t)faces[i];
        const long double area = mk_mrt_area2_(m->V + 3*(size_t)t[0], m->V + 3*(size_t)t[1],
                                               m->V + 3*(size_t)t[2], normal);
        if (area > largest) largest = area, hold = i;
    }
    if (!(largest > 0) || !isfinite(largest)) return MK_MREPAIR_RANGE;
    const int *f = m->T + 3*(size_t)faces[hold];
    const double *a = m->V + 3*(size_t)f[0], *b = m->V + 3*(size_t)f[1], *c = m->V + 3*(size_t)f[2];
    long double delta[3], radius = 0;
    for (int k = 0; k < 3; k++) delta[k] = ((long double)b[k] - (long double)a[k]) + ((long double)c[k] - (long double)a[k]);
    for (int i = 0; i < nf; i++) {
        const int *t = m->T + 3*(size_t)faces[i];
        for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++)
            radius = fmaxl(radius, fabsl((long double)m->V[3*(size_t)t[j]+k] - (long double)a[k]));
    }
    if (!(radius > 0) || !isfinite(radius)) return MK_MREPAIR_RANGE;
    const int shift = -ilogbl(radius);
    const int n = nf-1;
    double *v = malloc(9*(size_t)n*sizeof *v);
    int *t = malloc(3*(size_t)n*sizeof *t);
    mk_bvh tree = {0};
    mk_wind wind = {0};
    int rc = MK_MREPAIR_MEMORY;
    if (!v || !t) goto done;
    for (int i = 0, h = 0; i < nf; i++) if (i != hold) {
        const int face = faces[i], *tri = m->T + 3*(size_t)face;
        for (int j = 0; j < 3; j++, h++) {
            const int corner = tri[flip[face] && j ? 3-j : j];
            for (int k = 0; k < 3; k++) {
                const long double x = (long double)m->V[3*(size_t)corner+k] - (long double)a[k];
                v[3*(size_t)h+k] = (double)scalbnl(3*x - delta[k], shift);
            }
            t[h] = h;
        }
    }
    if (mk_bvh_build(&tree, v, t, n) || mk_wind_build(&wind, &tree)) goto done;
    {
        const double p[3] = {0,0,0};
        const double w = mk_wind_at(&wind, p, HUGE_VAL, NULL);
        /* Closer to zero than to either boundary value (+/- 1/2) is indeterminate. */
        if (!isfinite(w) || fabs(w) < 0.25) { rc = MK_MREPAIR_TOPOLOGY; goto done; }
        *inward = w < 0;
        rc = 0;
    }
done:
    mk_wind_free(&wind); mk_bvh_free(&tree); free(v); free(t);
    return rc;
}

static inline int mk_mr_orient_(mk_gmesh *m, mk_mrepair_report *r, int outward)
{
    mk_cut_he_ *e;
    int rc = mk_mrt_edges_(m, &e);
    if (rc) return rc;
    const int nc = 3*m->nt;
    int *other = malloc((size_t)nc * sizeof *other), *q = malloc((size_t)m->nt * sizeof *q);
    signed char *flip = malloc((size_t)m->nt);
    if (!other || !q || !flip) { rc = MK_MREPAIR_MEMORY; goto done; }
    for (int i = 0; i < nc; i++) other[i] = -1;
    for (int i = 0; i < m->nt; i++) flip[i] = -1;
    for (int i = 0, j; i < nc; i = j) {
        j = mk_mrt_end_(e, i, nc);
        if (j-i > 2 || (outward == 1 && j-i == 1)) { rc = MK_MREPAIR_TOPOLOGY; goto done; }
        if (j-i == 2) other[e[i].t] = e[i+1].t, other[e[i+1].t] = e[i].t;
    }
    for (int seed = 0; seed < m->nt; seed++) if (flip[seed] < 0) {
        int count = 1, changed = 0, closed = 1;
        q[0] = seed; flip[seed] = 0;
        for (int i = 0; i < count; i++) {
            const int t = q[i];
            changed += flip[t];
            for (int j = 0; j < 3; j++) {
                const int h = 3*t+j, u = other[h];
                if (u < 0) { closed = 0; continue; }
#if defined(MK_MUTATE) && MK_MUTATE == 3472
                const int want = flip[t]; /* ignore equal directions along an edge */
#else
                const int want = flip[t] ^ (m->T[h] == m->T[u]);
#endif
                const int face = u/3;
                if (flip[face] < 0) { flip[face] = (signed char)want; q[count++] = face; }
                else if (flip[face] != want) { rc = MK_MREPAIR_TOPOLOGY; goto done; }
            }
        }
        int reverse = changed > count-changed;
        if (outward && closed) {
            rc = mk_mrt_inward_(m, q, count, flip, &reverse);
            if (rc) goto done;
#if defined(MK_MUTATE) && MK_MUTATE == 3473
            reverse = 0; /* retain a globally inward orientation */
#endif
        }
        for (int i = 0; i < count; i++) if (flip[q[i]] ^ reverse) {
            int *t = m->T + 3*(size_t)q[i], x = t[1];
            if (r->flipped == INT_MAX) { rc = MK_MREPAIR_RANGE; goto done; }
            t[1] = t[2]; t[2] = x; r->flipped++;
        }
    }
done:
    free(e); free(other); free(flip); free(q);
    return rc;
}

static inline const mk_cut_he_ *mk_mrt_has_(const mk_cut_he_ *e, int ne, int a, int b, int nv)
{
    const mk_cut_he_ key = {mk_mrt_key_(a, b, nv), 0};
    return bsearch(&key, e, (size_t)ne, sizeof *e, mk_cut_hecmp_);
}
static inline int mk_mrt_rim_edge_(int i, int j, int n)
{
    const int d = i < j ? j-i : i-j;
    return d == 1 || d == n-1;
}

/* For a planar loop, drop the coordinate normal to its widest projection. The
   section checker rejects a crossing or touching rim and scales the projection
   into the orientation predicate's range. Mirror clockwise coordinates so the
   planar triangulator can return indices in the original walk order. */
static inline int mk_mrt_plane_(const mk_gmesh *m, const int *rim, int n, double (**out)[2])
{
    *out = NULL;
    const double *a = m->V+3*(size_t)rim[0], *b = m->V+3*(size_t)rim[1], *c = NULL;
    long double normal[3];
    for (int i = 2; i < n; i++) {
        const double *p = m->V+3*(size_t)rim[i];
        if (mk_mrt_area2_(a, b, p, normal) > 0) { c = p; break; }
    }
    if (!c) return MK_MREPAIR_HOLE;
    for (int i = 2; i < n; i++)
        if (mk_fdtd_auto_side3_(a, b, c, m->V+3*(size_t)rim[i]) != 0) return 0;
    int axis = 0;
    for (int k = 1; k < 3; k++) if (fabsl(normal[k]) > fabsl(normal[axis])) axis = k;
    double (*p)[2] = malloc((size_t)n * sizeof *p);
    if (!p) return MK_MREPAIR_MEMORY;
    int lo = 0;
    for (int i = 0; i < n; i++) {
        const double *v = m->V+3*(size_t)rim[i];
        p[i][0] = v[(axis+1)%3]; p[i][1] = v[(axis+2)%3];
        if (p[i][0] < p[lo][0] || (p[i][0] == p[lo][0] && p[i][1] < p[lo][1])) lo = i;
    }
    int off[2] = {0,n}, pick;
    mk_cut_lps_ loop = {0};
    loop.nl = 1; loop.ntri = n; loop.off = off; loop.pt = p;
    const int valid = mk_cut_section_(&loop, &pick);
    free(loop.owner);
    if (valid) { free(p); return valid < 0 ? MK_MREPAIR_MEMORY : MK_MREPAIR_HOLE; }
    const int dir = mk_orient2(p[lo ? lo-1 : n-1], p[lo], p[lo+1 < n ? lo+1 : 0]);
    if (!dir) { free(p); return MK_MREPAIR_HOLE; }
    if (dir < 0) for (int i = 0; i < n; i++) p[i][1] = -p[i][1];
    *out = p;
    return 0;
}

/* Liepa, Filling Holes in Meshes (2003), pp. 201-202. W(i,j) is the least
   sum of triangle areas over a disk spanning rim i..j. Only the two smaller
   intervals and the triangle (i,k,j) contribute to one choice of k. An old
   diagonal already has two users: adding a patch there would pinch the edge.
   A planar simple polygon has the same area for every valid triangulation. */
static inline int mk_mrt_cap_(const mk_gmesh *m, const mk_cut_he_ *e, int ne,
                             const int *rim, int n, int (*patch)[3])
{
#if !(defined(MK_MUTATE) && MK_MUTATE == 3479)
    if (n == 3) {
        const mk_cut_he_ *h = mk_mrt_has_(e, ne, rim[0], rim[1], m->nv);
        if (!h || m->T[mk_mrt_next_(mk_mrt_next_(h->t))] == rim[2]) return MK_MREPAIR_HOLE;
    }
#endif
    double (*p)[2] = NULL;
    int rc = mk_mrt_plane_(m, rim, n, &p);
    if (rc) return rc;
    if (p) {
        const int err = mk_cut_ears_(n, (const double (*)[2])p, patch);
        if (err < 0) { free(p); return MK_MREPAIR_MEMORY; }
        if (!err) {
            int legal = 1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3478)
            for (int i = 0; legal && i < n-2; i++) for (int k = 0; k < 3; k++) {
                const int x = patch[i][k], y = patch[i][(k+1)%3];
                if (!mk_mrt_rim_edge_(x,y,n) && mk_mrt_has_(e,ne,rim[x],rim[y],m->nv)) legal = 0;
            }
#endif
            if (legal) { free(p); return 0; }
        }
    }
    typedef struct { long double area; int mid; } cell;
    if ((size_t)n > SIZE_MAX / (size_t)n / sizeof(cell)) { free(p); return MK_MREPAIR_RANGE; }
    cell *tab = malloc((size_t)n * (size_t)n * sizeof *tab);
    int (*stack)[2] = malloc((size_t)n * sizeof *stack);
    if (!tab || !stack) { rc = MK_MREPAIR_MEMORY; goto done; }
    for (int d = 1; d < n; d++) for (int i = 0; i < n-d; i++) {
        const int j = i+d;
        cell *c = tab + (size_t)i * n + j;
        c->area = d == 1 ? 0 : -1; c->mid = -1;
        if (d == 1) continue;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3478)
        if (d != n-1 && mk_mrt_has_(e, ne, rim[i], rim[j], m->nv)) continue;
#endif
        for (int k = i+1; k < j; k++) {
            const long double left = tab[(size_t)i*n+k].area, right = tab[(size_t)k*n+j].area;
            if (left < 0 || right < 0 || (p && mk_orient2(p[i],p[k],p[j]) <= 0)) continue;
            long double normal[3];
            const long double area = mk_mrt_area2_(m->V+3*(size_t)rim[i], m->V+3*(size_t)rim[k],
                                                  m->V+3*(size_t)rim[j], normal);
            const long double total = left + right + area;
            if (!(area > 0) || !isfinite(total)) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 3476
            if (c->mid < 0 || total > c->area) { /* maximize patch area */
#else
            if (c->mid < 0 || total < c->area) {
#endif
                c->area = total; c->mid = k;
            }
        }
    }
    if (tab[n-1].mid < 0) { rc = MK_MREPAIR_HOLE; goto done; }
    int count = 0, sp = 1;
    stack[0][0] = 0; stack[0][1] = n-1;
    while (sp) {
        --sp;
        const int i = stack[sp][0], j = stack[sp][1], k = tab[(size_t)i*n+j].mid;
        patch[count][0] = i; patch[count][1] = k; patch[count++][2] = j;
        if (j-k > 1) { stack[sp][0] = k; stack[sp++][1] = j; }
        if (k-i > 1) { stack[sp][0] = i; stack[sp++][1] = k; }
    }
done:
    free(tab); free(stack); free(p);
    return rc;
}

static inline int mk_mr_fill_(mk_gmesh *m, const mk_mrepair_opts *o, mk_mrepair_report *r)
{
    mk_cut_he_ *e;
    int rc = mk_mrt_edges_(m, &e);
    if (rc) return rc;
    const int nc = 3*m->nt;
    int *next = malloc((size_t)m->nv * sizeof *next), *rim = NULL, *end = NULL;
    int (*patch)[3] = NULL;
    if (!next) { rc = MK_MREPAIR_MEMORY; goto done; }
    for (int v = 0; v < m->nv; v++) next[v] = -1;
    int boundary = 0;
    for (int i = 0, j; i < nc; i = j) {
        j = mk_mrt_end_(e, i, nc);
        const int h = e[i].t, a = m->T[h], b = m->T[mk_mrt_next_(h)];
        if (j-i == 1) {
            if (next[b] != -1) { rc = MK_MREPAIR_TOPOLOGY; goto done; }
            next[b] = a; boundary++;
        } else if (j-i != 2 || a == m->T[e[i+1].t]) { rc = MK_MREPAIR_TOPOLOGY; goto done; }
    }
    if (!boundary) goto done;
    rim = malloc((size_t)boundary * sizeof *rim);
    end = malloc(((size_t)boundary/3+1) * sizeof *end);
    if (!rim || !end) { rc = MK_MREPAIR_MEMORY; goto done; }
    int nloop = 0, used = 0, longest = 0;
    end[0] = 0;
    for (int v = 0; v < m->nv; v++) if (next[v] >= 0) {
        int k = v;
        do {
            if (next[k] < 0 || used >= boundary) { rc = MK_MREPAIR_TOPOLOGY; goto done; }
            rim[used++] = k;
            const int w = next[k]; next[k] = -2; k = w;
        } while (k != v);
        const int len = used - end[nloop];
        if (len < 3) { rc = MK_MREPAIR_HOLE; goto done; }
#if defined(MK_MUTATE) && MK_MUTATE == 3477
        (void)o; /* ignore the caller's limit on a loop */
#else
        if (len > o->max_loop) { rc = MK_MREPAIR_HOLE; goto done; }
#endif
        if (len > longest) longest = len;
        end[++nloop] = used;
    }
    const int added = used - 2*nloop;
    if (added > INT_MAX/3 - m->nt || (size_t)(m->nt+added) > SIZE_MAX/(3*sizeof *m->T)) {
        rc = MK_MREPAIR_RANGE; goto done;
    }
    patch = malloc((size_t)(longest-2)*sizeof *patch);
    if (!patch) { rc = MK_MREPAIR_MEMORY; goto done; }
    int *newt = realloc(m->T, 3*(size_t)(m->nt+added)*sizeof *newt);
    if (!newt) { rc = MK_MREPAIR_MEMORY; goto done; }
    m->T = newt;
    for (int l = 0; l < nloop; l++) {
        const int n = end[l+1]-end[l], *loop = rim+end[l];
#if defined(MK_MUTATE) && MK_MUTATE == 3474
        if (l == 0) continue; /* leave one boundary open */
#endif
        rc = mk_mrt_cap_(m, e, nc, loop, n, patch);
        if (rc) goto done;
        for (int i = 0; i < n-2; i++) {
            int *face = m->T + 3*(size_t)m->nt++;
            face[0] = loop[patch[i][0]];
#if defined(MK_MUTATE) && MK_MUTATE == 3475
            face[1] = loop[patch[i][2]]; face[2] = loop[patch[i][1]]; /* reverse the cap */
#else
            face[1] = loop[patch[i][1]]; face[2] = loop[patch[i][2]];
#endif
        }
        r->holes++; r->fill_faces += n-2;
    }
done:
    free(e); free(next); free(rim); free(end); free(patch);
    return rc;
}

/* All vertices are used after cleanup. The roots are vertex indices; a split
   manifold component is connected through both its vertices and its faces. */
static inline int mk_mrt_components_(const mk_gmesh *m, int *parent)
{
    int count = m->nv;
    for (int v = 0; v < m->nv; v++) parent[v] = v;
    for (int t = 0; t < m->nt; t++) {
        const int *tri = m->T+3*(size_t)t;
        const int first = mk_graft_find_(parent,tri[0]);
        for (int j = 1; j < 3; j++) {
            const int root = mk_graft_find_(parent,tri[j]);
            if (root != first) { parent[root] = first; count--; }
        }
    }
    for (int v = 0; v < m->nv; v++) parent[v] = mk_graft_find_(parent,v);
    return count;
}
static inline int mk_mrt_box_in_(const mk_aabb *inner, const mk_aabb *outer)
{
    for (int k = 0; k < 3; k++)
        if (inner->lo[k] < outer->lo[k] || inner->hi[k] > outer->hi[k]) return 0;
    return 1;
}

/* The crossing audit precedes containment. A connected shell has the same
   inside/outside answer everywhere away from contacts with the other shell.
   Most pairs need only one vertex. Inscribed polyhedra can have every corner
   on the other surface. Then seek a representable point strictly inside a
   face; test its incidence before trusting its rounded coordinates. */
static inline int mk_mrt_witness_(const double *v, const int *tri, int nt,
                                 const mk_bvh *outer, double p[3])
{
    for (int h = 0; h < 3*nt; h++) {
        const double *x = v+3*(size_t)tri[h];
        if (!mk_fdtd_auto_on_(outer,x)) { memcpy(p,x,3*sizeof *p); return 1; }
    }
    for (int t = 0; t < nt; t++) {
        const double *f[3];
        for (int j = 0; j < 3; j++) f[j] = v+3*(size_t)tri[3*t+j];
        int axis;
        const int dir = mk_fdtd_auto_flatten_(f[0],f[1],f[2],&axis);
        if (!dir) continue;
        for (int q = 0; q < 3; q++) {
            for (int k = 0; k < 3; k++) {
                const long double a = (long double)f[q][k], b = (long double)f[(q+1)%3][k],
                                  c = (long double)f[(q+2)%3][k];
                p[k] = (double)((0.5L*a+0.25L*b)+0.25L*c);
            }
            if (mk_fdtd_auto_side3_(f[0],f[1],f[2],p) != 0) continue;
            int inside = 1;
            for (int j = 0; j < 3; j++)
                inside &= dir*mk_fdtd_auto_left_(f[j],f[(j+1)%3],p,axis) > 0;
            if (inside && !mk_fdtd_auto_on_(outer,p)) return 1;
        }
    }
    return 0;
}

/* The positively wound shells of a solid alternate their material side at
   each enclosing wall. A tube's bore, or the empty space in a concave box,
   lies outside despite bounding-box containment. Count actual enclosures. */
static inline int mk_mr_material_(mk_gmesh *m, mk_mrepair_report *r)
{
    int rc = 0, *parent = malloc((size_t)m->nv * sizeof *parent), *id = NULL, *tri = NULL;
    typedef struct { mk_aabb box; int start, count, write, odd; } shell;
    shell *group = NULL;
    mk_bvh tree = {0};
    mk_wind wind = {0};
    if (!parent) return MK_MREPAIR_MEMORY;
    const int ns = mk_mrt_components_(m,parent);
    /* The crossing operation can itself produce inner walls, already facing
       the void. Establish the same positive starting sense on any new mesh. */
    if (r->field_regions || r->exact_regions) {
        rc = mk_mr_orient_(m,r,1);
        if (rc) goto done;
    }
    if (ns == 1) goto done;
    id = malloc((size_t)m->nv*sizeof *id);
    group = calloc((size_t)ns,sizeof *group);
    if (!id || !group) { rc = MK_MREPAIR_MEMORY; goto done; }
    for (int v = 0; v < m->nv; v++) id[v] = -1;
    int ng = 0;
    for (int v = 0; v < m->nv; v++) {
        const int root = parent[v];
        if (id[root] < 0) { id[root] = ng; mk_aabb_empty(&group[ng++].box); }
        parent[v] = id[root];
        mk_aabb_add(&group[parent[v]].box, m->V+3*(size_t)v);
    }
    for (int t = 0; t < m->nt; t++) group[parent[m->T[3*t]]].count++;
    int offset = 0;
    for (int g = 0; g < ns; g++) {
        group[g].write = group[g].start = offset;
        offset += group[g].count;
    }
    for (int g = 0; g < ns; g++) {
        for (int i = 0; i < ns; i++) if (i != g && mk_mrt_box_in_(&group[i].box,&group[g].box)) {
            if (!tri) {
                tri = malloc(3*(size_t)m->nt*sizeof *tri);
                if (!tri) { rc = MK_MREPAIR_MEMORY; goto done; }
                for (int t = 0; t < m->nt; t++) {
                    const int *f = m->T+3*(size_t)t;
                    memcpy(tri+3*(size_t)group[parent[f[0]]].write++,f,3*sizeof *f);
                }
            }
            if (!tree.nt) {
                if (mk_bvh_build(&tree,m->V,tri+3*(size_t)group[g].start,group[g].count)) {
                    rc = MK_MREPAIR_MEMORY; goto done;
                }
                /* Moments need more exponent range than a direct solid-angle
                   sum. When they cannot be built, the exact sum still serves. */
                (void)mk_wind_build(&wind,&tree);
            }
            double p[3];
            if (!mk_mrt_witness_(m->V,tri+3*(size_t)group[i].start,group[i].count,&tree,p)) {
                rc = MK_MREPAIR_TOPOLOGY; goto done;
            }
            if (wind.c) group[i].odd ^= mk_wind_inside(&wind,p);
            else {
                const double w = mk_winding_number(tree.V,tree.T,tree.nt,p);
                if (!isfinite(w)) { rc = MK_MREPAIR_RANGE; goto done; }
                group[i].odd ^= fabs(w) > 0.5;
            }
        }
        mk_wind_free(&wind); mk_bvh_free(&tree);
    }
    for (int t = 0; t < m->nt; t++) {
        int *f = m->T+3*(size_t)t;
        if (group[parent[f[0]]].odd) {
            if (r->flipped == INT_MAX) { rc = MK_MREPAIR_RANGE; goto done; }
            const int b = f[1]; f[1] = f[2]; f[2] = b; r->flipped++;
        }
    }
done:
    mk_wind_free(&wind); mk_bvh_free(&tree);
    free(group); free(tri); free(id); free(parent);
    return rc;
}
/* A triangle in an axis plane has an exact side test from one comparison. At other
   planes the filtered triple-product predicate uses the integer arithmetic in mk_poly2.
   Its width limit is checked once, including the product for its projected signs. */
typedef struct { int low[3], high[3]; } mk_mr_xspan_;
static inline int mk_mr_xwiden_(mk_mr_xspan_ *span, const double p[3])
{
    int bits = 4, lo = 0, hi = 0, used = 0;
    for (int a = 0; a < 3; ++a) {
        double x = fabs(p[a]);
        if (x) {
            if (!(x >= 0x1p-480 && x <= 0x1p500)) return MK_MREPAIR_RANGE;
            int e = mk_cut_lowbit_(x), h = ilogb(x);
            if (e < span->low[a]) span->low[a] = e;
            if (h > span->high[a]) span->high[a] = h;
        }
        if (span->low[a] != INT_MAX) {
            if (span->high[a]-span->low[a] > 1022) return MK_MREPAIR_RANGE;
            bits += span->high[a]-span->low[a]+2;
            lo += span->low[a]; hi += span->high[a]; ++used;
        }
    }
    if (used == 3 && (hi+7 >= LDBL_MAX_EXP || lo < LDBL_MIN_EXP-LDBL_MANT_DIG)) return MK_MREPAIR_RANGE;
    return bits <= 32*MK_P2_DIGITS ? 0 : MK_MREPAIR_RANGE;
}
static inline int mk_mr_xrange_(const mk_gmesh *m)
{
    mk_mr_xspan_ span = {{INT_MAX,INT_MAX,INT_MAX},{INT_MIN,INT_MIN,INT_MIN}};
    for (int i = 0; i < m->nv; ++i)
        if (mk_mr_xwiden_(&span,m->V+3*(size_t)i)) return MK_MREPAIR_RANGE;
    return 0;
}

static inline int mk_mr_xaxis_(const double *const v[3])
{
    for (int a = 0; a < 3; ++a)
        if (v[0][a] == v[1][a] && v[0][a] == v[2][a]) return a;
    return -1;
}

static inline void mk_mr_xsides_(const double *const f[3], const double *const p[3], int axis, int s[3])
{
    if (axis >= 0) {
        const int turn = mk_fdtd_auto_left_(f[0], f[1], f[2], axis);
        for (int k = 0; k < 3; ++k) s[k] = turn * ((p[k][axis] > f[0][axis]) - (p[k][axis] < f[0][axis]));
    } else for (int k = 0; k < 3; ++k) {
        s[k] = (p[k] == f[0] || p[k] == f[1] || p[k] == f[2]) ? 0 :
            mk_fdtd_auto_sign3_(f[0], f[1], f[2], p[k]);
    }
}

static inline int mk_mr_xcoplanar_(const double *const a[3], const double *const b[3], int d)
{
    double p[2][3][2];
    for (int h = 0; h < 2; ++h) {
        const double *const *v = h ? b : a;
        int step = mk_fdtd_auto_left_(v[0], v[1], v[2], d) > 0 ? 1 : 2;
        for (int k = 0; k < 3; ++k) {
            p[h][k][0] = v[(step*k)%3][(d+1)%3]; p[h][k][1] = v[(step*k)%3][(d+2)%3];
        }
    }
    return !mk_fdtd_auto_separated_(p[0],p[1]) && !mk_fdtd_auto_separated_(p[1],p[0]);
}

/* An edge in the plane of a noncoplanar face. The open face meets the edge over a positive
   length iff no face edge separates them and the face straddles the edge's line. */
static inline int mk_mr_xedge_(const double *p, const double *q, const double *const f[3], int d)
{
    int plus = 0, minus = 0, turn = mk_fdtd_auto_left_(f[0],f[1],f[2],d);
    for (int k = 0; k < 3; ++k) {
        const double *u = f[k], *v = f[(k+1)%3];
        if (turn * mk_fdtd_auto_left_(u,v,p,d) <= 0 && turn * mk_fdtd_auto_left_(u,v,q,d) <= 0) return 0;
        int side = mk_fdtd_auto_left_(p,q,u,d);
        plus |= side > 0; minus |= side < 0;
    }
    return plus && minus;
}

static inline int mk_mr_xpair_(const double *const a[3], const double *const b[3])
{
    int axis[2] = {mk_mr_xaxis_(a),mk_mr_xaxis_(b)};
    /* On these extreme planes both faces have just an edge or a corner, so their
       relative interiors cannot pass one another or overlap in area. */
    for (int d = 0; d < 3; ++d) {
        double a0 = fmin(a[0][d], fmin(a[1][d],a[2][d])), a1 = fmax(a[0][d], fmax(a[1][d],a[2][d]));
        double b0 = fmin(b[0][d], fmin(b[1][d],b[2][d])), b1 = fmax(b[0][d], fmax(b[1][d],b[2][d]));
        if (a1 < b0 || b1 < a0 || ((a1 == b0 || b1 == a0) && a0 < a1 && b0 < b1)) return 0;
    }
    int s[3], r[3];
    mk_mr_xsides_(b, a, axis[1], s);
    if (s[0] && s[0] == s[1] && s[1] == s[2]) return 0;
    if (!s[0] && !s[1] && !s[2]) {
#if defined(MK_MUTATE) && MK_MUTATE == 3481
        return 0; /* all coplanar intersections treated as shared boundaries */
#endif
        int d = axis[0];
        if (d < 0) (void)mk_fdtd_auto_flatten_(a[0],a[1],a[2],&d);
        return mk_mr_xcoplanar_(a,b,d);
    }
    mk_mr_xsides_(a, b, axis[0], r);
    if (r[0] && r[0] == r[1] && r[1] == r[2]) return 0;

    /* Only cuts through both relative interiors use the interval-overlap predicate. */
    if ((s[0]*s[1] < 0 || s[1]*s[2] < 0 || s[2]*s[0] < 0) &&
        (r[0]*r[1] < 0 || r[1]*r[2] < 0 || r[2]*r[0] < 0))
        return mk_fdtd_auto_pierce_(a,b,s,r);
    for (int h = 0; h < 2; ++h) {
        const int *side = h ? r : s;
        const double *const *e = h ? b : a, *const *f = h ? a : b;
        for (int k = 0; k < 3; ++k) if (!side[k] && !side[(k+1)%3]) {
            int d = axis[!h];
            if (d < 0) (void)mk_fdtd_auto_flatten_(f[0],f[1],f[2],&d);
            if (mk_mr_xedge_(e[k],e[(k+1)%3],f,d)) return 1;
        }
    }
    return 0;
}

/* Four incident face rays around one line: coincident (-1), tangent (0), crossing (1). */
static inline int mk_mr_xrays_(const double *p, const double *q, const double *a[2], const double *b[2])
{
    for (int v = 0; v < 2; ++v) for (int w = 0; w < 2; ++w)
        if (mk_fdtd_auto_turn_(p,q,a[v],b[w]) == 0) return -1;
    return mk_fdtd_auto_in_arc_(p,q,b[0],a) != mk_fdtd_auto_in_arc_(p,q,b[1],a);
}

/* When both sheets meet along existing edges, no face interior need be pierced.
   In a cross-section normal to their common line the four incident face rays
   alternate precisely for a crossing. Tangent or exterior shared edges stay put. */
static inline int mk_mr_xseam_(const mk_gmesh *m, int t, int u, int **nbr, int *crosses)
{
    const int *f = m->T+3*(size_t)t, *g = m->T+3*(size_t)u;
    int common = 0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) common += f[i] == g[j];
    if (common >= 2) return 0; /* their own shared manifold edge */
    for (int i = 0; i < 3; ++i) {
        const double *p = m->V+3*(size_t)f[i], *q = m->V+3*(size_t)f[(i+1)%3];
        int axis = 0;
        while (axis < 2 && p[axis] == q[axis]) ++axis;
        for (int j = 0; j < 3; ++j) {
            const double *a = m->V+3*(size_t)g[j], *b = m->V+3*(size_t)g[(j+1)%3];
            if (!(fmax(fmin(p[axis],q[axis]),fmin(a[axis],b[axis])) <
                  fmin(fmax(p[axis],q[axis]),fmax(a[axis],b[axis])))) continue;
            int apart = 0;
            for (int d = 0; d < 3; ++d)
                apart |= fmax(fmin(p[d],q[d]),fmin(a[d],b[d])) > fmin(fmax(p[d],q[d]),fmax(a[d],b[d]));
            if (apart || !mk_tri_flat_(p,q,a) || !mk_tri_flat_(p,q,b)) continue;
            if (!*nbr) {
                *nbr = malloc(3*(size_t)m->nt*sizeof **nbr);
                if (!*nbr) return MK_MREPAIR_MEMORY;
                int rc = mk_cut_nbrs_(m->T,m->nt,m->nv,*nbr);
                if (rc) return rc == 1 ? MK_MREPAIR_MEMORY : MK_MREPAIR_TOPOLOGY;
            }
            mk_fdtd_auto_hull_ h = {0};
            h.v = m->V; h.t = m->T; h.nb = *nbr; h.out = 1;
            const double *fa[2], *fb[2];
            mk_fdtd_auto_wedge_(&h,t,i,0,fa); mk_fdtd_auto_wedge_(&h,u,j,0,fb);
            if (mk_mr_xrays_(p,q,fa,fb) > 0) {
                *crosses = 1; return 0;
            }
        }
    }
    return 0;
}

/* parent starts with the connected sheets united by vertex number. A crossing joins their
   sets and marks a vertex. With NULL arrays this only counts pairs. */
static inline int mk_mr_scan_(const mk_gmesh *m, int *parent, unsigned char *hit, long *pairs)
{
    *pairs = 0;
    int rc = mk_mr_xrange_(m);
    if (rc) return rc;
    mk_bvh tree = {0};
    if (mk_bvh_build(&tree,m->V,m->T,m->nt)) return MK_MREPAIR_MEMORY;
    int *buf = malloc((size_t)m->nt*sizeof *buf), *nbr = NULL;
    if (!buf) { mk_bvh_free(&tree); return MK_MREPAIR_MEMORY; }
    for (int t = 0; t < m->nt; ++t) {
        mk_aabb box;
        mk_tri_box_(m->V,m->T,t,&box);
        int n = mk_bvh_box(&tree,&box,buf,m->nt);
        const int *u = m->T+3*(size_t)t;
        const double *a[3] = {m->V+3*(size_t)u[0],m->V+3*(size_t)u[1],m->V+3*(size_t)u[2]};
        for (int j = 0; j < n; ++j) if (buf[j] > t) {
            const int *v = m->T+3*(size_t)buf[j];
            const double *b[3] = {m->V+3*(size_t)v[0],m->V+3*(size_t)v[1],m->V+3*(size_t)v[2]};
            int crosses = mk_mr_xpair_(a,b);
#if !defined(MK_MUTATE) || MK_MUTATE != 3484 /* interleaved sheets meeting along existing edges go unseen */
            if (!crosses) rc = mk_mr_xseam_(m,t,buf[j],&nbr,&crosses);
#endif
            if (rc) goto end;
            if (crosses) {
                if (*pairs == LONG_MAX) { rc = MK_MREPAIR_RANGE; goto end; }
                ++*pairs;
                if (parent) {
                    parent[mk_graft_find_(parent,v[0])] = mk_graft_find_(parent,u[0]); hit[u[0]] = 1;
                }
            }
        }
    }
end:
    free(nbr); free(buf); mk_bvh_free(&tree);
    return rc;
}

static inline int mk_mr_xcmp_(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x>y)-(x<y);
}
static inline int mk_mr_xindex_(const double *p, int n, double x)
{
    int lo = 0, hi = n-1;
    while (lo < hi) { int mid = lo+(hi-lo)/2; if (p[mid] < x) lo = mid+1; else hi = mid; }
    return lo;
}

/* Test the point (y+e,z+e^2) in an open arrangement cell for e positive and
   infinitesimal. At a zero determinant the first nonzero coefficient decides.
   This casts one unambiguous ray even through coincident face diagonals. */
static inline int mk_mr_xray_(const double p[2], const double q[2], const double yz[2])
{
    int s = mk_orient2(p,q,yz);
    if (s) return s;
    s = (p[1]>q[1])-(p[1]<q[1]);
    return s ? s : (q[0]>p[0])-(q[0]<p[0]);
}

/* In an orthogonal arrangement the projected half-open triangle test serves two
   purposes. On x faces it adds signed ray events. Given occupied cells instead,
   a face on any axis between two occupied cells proves a buried interface. */
static inline int mk_mr_xfaces_(const mk_gmesh *m, double *const axis[3], const int n[3],
                                 const size_t stride[3], int *delta, const unsigned char *inside)
{
    for (int t = 0; t < m->nt; ++t) {
        const int *f = m->T+3*(size_t)t;
        const double *p[3] = {m->V+3*(size_t)f[0],m->V+3*(size_t)f[1],m->V+3*(size_t)f[2]};
        int a = mk_mr_xaxis_(p);
        if (!inside && a != 0) continue;
        int u = (a+1)%3, v = (a+2)%3, level = mk_mr_xindex_(axis[a],n[a],p[0][a]);
        if (inside && (!level || level == n[a]-1)) continue;
        double face[3][2];
        for (int k = 0; k < 3; ++k) { face[k][0] = p[k][u]; face[k][1] = p[k][v]; }
        int turn = mk_orient2(face[0],face[1],face[2]), lo[2], hi[2];
        for (int k = 0; k < 2; ++k) {
            int d = k ? v : u;
            lo[k] = mk_mr_xindex_(axis[d],n[d],fmin(face[0][k],fmin(face[1][k],face[2][k])));
            hi[k] = mk_mr_xindex_(axis[d],n[d],fmax(face[0][k],fmax(face[1][k],face[2][k])));
        }
        for (int k = lo[1]; k < hi[1]; ++k) for (int j = lo[0]; j < hi[0]; ++j) {
            size_t s = (size_t)level*stride[a]+(size_t)j*stride[u]+(size_t)k*stride[v];
            if (inside && (!inside[s] || !inside[s-stride[a]])) continue;
            const double xy[2] = {axis[u][j],axis[v][k]};
            if (turn*mk_mr_xray_(face[0],face[1],xy) <= 0 || turn*mk_mr_xray_(face[1],face[2],xy) <= 0 ||
                turn*mk_mr_xray_(face[2],face[0],xy) <= 0) continue;
            if (inside) return 1;
            delta[s] -= turn;
        }
    }
    return 0;
}

/* Exact union in an arrangement of coordinate planes: the winding in a Cartesian
   cell is the accumulated signed intersections along its row. Emit the rectangles
   separating occupied and empty cells, all their corners original coordinate values. */
static inline int mk_mr_xortho_(const mk_gmesh *m, size_t max_nodes, mk_gmesh *out, int chain)
{
    for (int t = 0; t < m->nt; ++t) {
        const int *f = m->T+3*(size_t)t;
        const double *v[3] = {m->V+3*(size_t)f[0],m->V+3*(size_t)f[1],m->V+3*(size_t)f[2]};
        if (mk_mr_xaxis_(v) < 0) return MK_MREPAIR_CROSSING;
    }
    int rc = MK_MREPAIR_MEMORY, n[3] = {0};
    double *axis[3] = {0};
    int *delta = NULL, *map = NULL;
    unsigned char *in = NULL;
    mk_gcut_ c = {0};
    size_t nodes = 1, stride[3] = {0};
    for (int a = 0; a < 3; ++a) {
        axis[a] = malloc((size_t)m->nv*sizeof(double));
        if (!axis[a]) goto end;
        for (int v = 0; v < m->nv; ++v) axis[a][v] = m->V[3*(size_t)v+a];
        qsort(axis[a], (size_t)m->nv, sizeof(double), mk_mr_xcmp_);
        for (int v = 0; v < m->nv; ++v)
            if (!n[a] || axis[a][v] != axis[a][n[a]-1]) axis[a][n[a]++] = axis[a][v];
        if (n[a] < 2) { rc = MK_MREPAIR_CROSSING; goto end; }
        if (nodes > max_nodes/(size_t)n[a] || nodes > (size_t)INT_MAX/(size_t)n[a]) { rc = MK_MREPAIR_RANGE; goto end; }
        stride[a] = nodes; nodes *= (size_t)n[a];
    }
    delta = calloc(nodes,sizeof *delta); in = calloc(nodes,sizeof *in); map = malloc(nodes*sizeof *map);
    if (!delta || !map || !in) goto end;
    for (size_t i = 0; i < nodes; ++i) map[i] = -1;
    (void)mk_mr_xfaces_(m,axis,n,stride,delta,NULL);
    int negative = 0, multiple = 0;
    for (int k = 0; k < n[2]-1; ++k) for (int j = 0; j < n[1]-1; ++j) {
        int winding = 0;
        for (int i = 0; i < n[0]; ++i) {
            size_t s = (size_t)i+(size_t)j*stride[1]+(size_t)k*stride[2];
            winding += delta[s];
            negative |= winding < 0; multiple |= winding > 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3480
            in[s] = (unsigned char)(winding % 2 != 0); /* the common interior is cut out of a union */
#else
            in[s] = (unsigned char)(winding != 0);
#endif
        }
        if (winding) { rc = MK_MREPAIR_CROSSING; goto end; }
    }
    if (chain) {
#if defined(MK_MUTATE) && MK_MUTATE == 3486
        int material = multiple; /* coincident buried walls are sent through duplicate-face deletion */
#elif defined(MK_MUTATE) && MK_MUTATE == 3487
        int material = !multiple && mk_mr_xfaces_(m,axis,n,stride,NULL,in); /* crossing seams split before their winding is read */
#else
        int material = multiple || mk_mr_xfaces_(m,axis,n,stride,NULL,in);
#endif
        if (negative || !material) { rc = MK_MREPAIR_CROSSING; goto end; }
    }
    for (int k = 0; k < n[2]-1; ++k) for (int j = 0; j < n[1]-1; ++j) for (int i = 0; i < n[0]-1; ++i) {
        int ijk[3] = {i,j,k};
        size_t s = (size_t)i+(size_t)j*stride[1]+(size_t)k*stride[2];
        if (!in[s]) continue;
        for (int a = 0; a < 3; ++a) for (int hi = 0; hi < 2; ++hi) {
            if (hi ? in[s+stride[a]] : (ijk[a] && in[s-stride[a]])) continue;
            int u = (a+1)%3, v = (a+2)%3, q[4];
            for (int b = 0; b < 4; ++b) {
                int p[3] = {i,j,k};
                p[a] += hi; p[u] += b == 1 || b == 2; p[v] += b >= 2;
                size_t at = (size_t)p[0]+(size_t)p[1]*stride[1]+(size_t)p[2]*stride[2];
                if (map[at] < 0) {
                    double point[3] = {axis[0][p[0]],axis[1][p[1]],axis[2][p[2]]};
                    map[at] = mk_gcut_v_(&c,point);
                }
                q[b] = map[at];
            }
            mk_gcut_t_(&c,q[0],q[hi ? 1 : 2],q[hi ? 2 : 1]); mk_gcut_t_(&c,q[0],q[hi ? 2 : 3],q[hi ? 3 : 2]);
            if (c.oom) goto end;
        }
    }
    if (!c.nt) { rc = MK_MREPAIR_CROSSING; goto end; }
    out->V = c.V; out->T = c.T; out->nv = c.nv; out->nt = c.nt; c.V = NULL; c.T = NULL;
    if (m->keep) {
        out->keep = calloc((size_t)out->nv,1);
        if (!out->keep) goto end;
        for (int v = 0; v < m->nv; ++v) {
            size_t at = 0;
            for (int a = 0; a < 3; ++a) at += stride[a]*(size_t)mk_mr_xindex_(axis[a],n[a],m->V[3*(size_t)v+a]);
            if (map[at] >= 0) out->keep[map[at]] |= m->keep[v];
        }
    }
    rc = mk_mtet_regular_(out,NULL,NULL);
    rc = rc < 0 ? MK_MREPAIR_MEMORY : rc ? MK_MREPAIR_CROSSING : 0;
end:
    for (int a = 0; a < 3; ++a) free(axis[a]);
    free(delta); free(map); free(in); mk_gcut_free_(&c);
    if (rc) mk_gmesh_free(out);
    return rc;
}

typedef struct { double (*p)[3]; int n, outside; } mk_mr_xpoly_;

/* Clip a convex cell in a triangle's plane. All output vertices must be binary64
   points on both the exact original edge line and the exact cutting plane. A
   rounded candidate which cannot be certified selects the field path. */
static inline int mk_mr_xsplit_(mk_mr_xpoly_ *cell, mk_mr_xpoly_ *other,
                                 const double *const plane[3], mk_mr_xspan_ *span)
{
    int plus = 0, minus = 0;
    for (int i = 0; i < cell->n; ++i) {
        int s = mk_fdtd_auto_sign3_(plane[0],plane[1],plane[2],cell->p[i]);
        plus |= s > 0; minus |= s < 0;
    }
    if (!plus && !minus) return MK_MREPAIR_CROSSING; /* coincident supporting planes */
    if (!plus || !minus) { cell->outside |= plus; return 0; }
    if (cell->n == INT_MAX) return MK_MREPAIR_RANGE;
    mk_mr_xpoly_ part[2] = {{0}};
    int rc = MK_MREPAIR_MEMORY;
    for (int h = 0; h < 2; ++h) {
        part[h].p = malloc(((size_t)cell->n+1)*sizeof *part[h].p);
        if (!part[h].p) goto end;
        part[h].outside = cell->outside || h;
    }
    for (int i = 0; i < cell->n; ++i) {
        const double *a = cell->p[i], *b = cell->p[(i+1)%cell->n];
        long double da = mk_fdtd_auto_side3_(plane[0],plane[1],plane[2],a);
        long double db = mk_fdtd_auto_side3_(plane[0],plane[1],plane[2],b);
        if (da <= 0) memcpy(part[0].p[part[0].n++],a,3*sizeof(double));
        if (da >= 0) memcpy(part[1].p[part[1].n++],a,3*sizeof(double));
        if ((da < 0 && db > 0) || (da > 0 && db < 0)) {
            double q[3];
            const double *near = fabsl(da) <= fabsl(db) ? a : b, *far = near == a ? b : a;
            long double fraction = (near == a ? da : db)/(near == a ? da-db : db-da);
            for (int d = 0; d < 3; ++d)
                q[d] = (double)((long double)near[d]+fraction*((long double)far[d]-(long double)near[d]));
            rc = MK_MREPAIR_CROSSING;
            if (mk_mr_xwiden_(span,q)) goto end;
#if !defined(MK_MUTATE) || MK_MUTATE != 3485 /* a rounded cut is reported as an exact one */
            if (!mk_tri_flat_(a,b,q) || mk_fdtd_auto_sign3_(plane[0],plane[1],plane[2],q)) goto end;
#endif
            for (int h = 0; h < 2; ++h) memcpy(part[h].p[part[h].n++],q,sizeof q);
        }
    }
    free(cell->p); *cell = part[0]; *other = part[1]; return 0;
end:
    free(part[0].p); free(part[1].p); return rc;
}

/* Subdivide a face by all planes of the other solid, including outside cells:
   this puts the same vertices on both sides of every retained edge. */
static inline int mk_mr_xfacet_(const mk_gmesh *m, const unsigned char *side, int t, size_t budget,
                                 mk_mr_xspan_ *span, mk_gcut_ *soup)
{
    const int *f = m->T+3*(size_t)t;
    const double *a = m->V+3*(size_t)f[0], *b = m->V+3*(size_t)f[1], *c = m->V+3*(size_t)f[2];
    int drop = 0, turn = mk_fdtd_auto_flatten_(a,b,c,&drop);
    mk_mr_xpoly_ *cell = calloc(1,sizeof *cell);
    if (!cell) return MK_MREPAIR_MEMORY;
    int rc = MK_MREPAIR_MEMORY, count = 1, cap = 1;
    cell[0].p = malloc(3*sizeof *cell[0].p);
    if (!cell[0].p) goto end;
    cell[0].n = 3;
    memcpy(cell[0].p[0],a,3*sizeof(double)); memcpy(cell[0].p[1],b,3*sizeof(double)); memcpy(cell[0].p[2],c,3*sizeof(double));
    for (int p = 0; p < m->nt; ++p) if (side[f[0]] != side[m->T[3*(size_t)p]]) {
        const int *g = m->T+3*(size_t)p;
        const double *plane[3] = {m->V+3*(size_t)g[0],m->V+3*(size_t)g[1],m->V+3*(size_t)g[2]};
        int before = count;
        for (int j = 0; j < before; ++j) {
            mk_mr_xpoly_ other = {0};
            rc = mk_mr_xsplit_(cell+j,&other,plane,span);
            if (rc) goto end;
            if (!other.p) continue;
            if ((size_t)count >= budget || count == INT_MAX) { free(other.p); rc = MK_MREPAIR_RANGE; goto end; }
            if (cap == count) {
                int room = cap <= INT_MAX/2 ? 2*cap : INT_MAX;
                mk_mr_xpoly_ *q = realloc(cell,(size_t)room*sizeof *q);
                if (!q) { free(other.p); rc = MK_MREPAIR_MEMORY; goto end; }
                cell = q; cap = room;
            }
            cell[count++] = other;
        }
    }
    for (int j = 0; j < count; ++j) if (cell[j].outside) {
        int n = cell[j].n;
        if (n < 3) continue;
        if ((size_t)n > budget-(size_t)soup->nv || n > (INT_MAX-1)/3-soup->nv) { rc = MK_MREPAIR_RANGE; goto end; }
        double (*xy)[2] = malloc((size_t)n*sizeof *xy);
        int (*tri)[3] = malloc((size_t)(n-2)*sizeof *tri);
        if (!xy || !tri) { free(xy); free(tri); rc = MK_MREPAIR_MEMORY; goto end; }
        for (int k = 0; k < n; ++k) {
            xy[k][0] = cell[j].p[k][(drop+(turn>0 ? 1 : 2))%3];
            xy[k][1] = cell[j].p[k][(drop+(turn>0 ? 2 : 1))%3];
        }
        int ear = mk_cut_ears_(n,(const double (*)[2])xy,tri);
        if (!ear) {
            int base = soup->nv;
            for (int k = 0; k < n; ++k) mk_gcut_v_(soup,cell[j].p[k]);
            for (int k = 0; k < n-2; ++k) {
                if (mk_orient2(xy[tri[k][0]],xy[tri[k][1]],xy[tri[k][2]]) <= 0) { ear = 1; break; }
                mk_gcut_t_(soup,base+tri[k][0],base+tri[k][1],base+tri[k][2]);
            }
        }
        free(xy); free(tri);
        if (soup->oom || ear < 0) { rc = MK_MREPAIR_MEMORY; goto end; }
        if (ear) { rc = MK_MREPAIR_CROSSING; goto end; }
    }
    rc = 0;
end:
    for (int j = 0; j < count; ++j) free(cell[j].p);
    free(cell); return rc;
}

/* A second exact construction works on two convex, outward triangle-faced polyhedra.
   Each supporting plane must contain just its facet; extra diagonals in a flat
   facet would need additional matching cuts on the other shell. */
static inline int mk_mr_xconvex_(const mk_gmesh *m, size_t budget, mk_gmesh *out)
{
    if ((size_t)m->nt > budget/(size_t)m->nv) return MK_MREPAIR_RANGE;
    int *parent = malloc((size_t)m->nv*sizeof *parent);
    unsigned char *side = malloc((size_t)m->nv);
    mk_gcut_ soup = {0};
    mk_mr_xspan_ span = {{INT_MAX,INT_MAX,INT_MAX},{INT_MIN,INT_MIN,INT_MIN}};
    int rc = MK_MREPAIR_MEMORY;
    if (!parent || !side) goto end;
    for (int v = 0; v < m->nv; ++v)
        if (mk_mr_xwiden_(&span,m->V+3*(size_t)v)) { rc = MK_MREPAIR_RANGE; goto end; }
    if (mk_mrt_components_(m,parent) != 2) { rc = MK_MREPAIR_CROSSING; goto end; }
    rc = MK_MREPAIR_CROSSING;
    for (int v = 0; v < m->nv; ++v) side[v] = (unsigned char)(parent[v] != parent[0]);
    for (int t = 0; t < m->nt; ++t) {
        const int *f = m->T+3*(size_t)t;
        for (int v = 0; v < m->nv; ++v) if (side[v] == side[f[0]] && v != f[0] && v != f[1] && v != f[2]) {
            if (mk_fdtd_auto_sign3_(m->V+3*(size_t)f[0],m->V+3*(size_t)f[1],m->V+3*(size_t)f[2],m->V+3*(size_t)v) >= 0) goto end;
        }
    }
    for (int t = 0; t < m->nt; ++t) {
        rc = mk_mr_xfacet_(m,side,t,budget,&span,&soup);
        if (rc) goto end;
    }
    if (!soup.nt) { rc = MK_MREPAIR_CROSSING; goto end; }
    out->V = soup.V; out->T = soup.T; out->nv = soup.nv; out->nt = soup.nt; soup.V = NULL; soup.T = NULL;
    mk_mrepair_report clean = {0};
    rc = mk_mr_weld_(out,0,&clean);
    if (!rc) rc = mk_mr_clean_(out,&clean);
    if (rc) goto end;
    rc = mk_mtet_regular_(out,NULL,NULL);
    if (rc) { rc = rc < 0 ? MK_MREPAIR_MEMORY : MK_MREPAIR_CROSSING; goto end; }
    if (m->keep) {
        out->keep = calloc((size_t)out->nv,1);
        if (!out->keep) { rc = MK_MREPAIR_MEMORY; goto end; }
        for (int v = 0; v < out->nv; ++v) for (int i = 0; i < m->nv; ++i) {
            const double *p = out->V+3*(size_t)v, *q = m->V+3*(size_t)i;
            if (p[0] == q[0] && p[1] == q[1] && p[2] == q[2]) out->keep[v] |= m->keep[i];
        }
    }
    rc = 0;
end:
    free(parent); free(side); mk_gcut_free_(&soup);
    if (rc) mk_gmesh_free(out);
    return rc;
}

static inline int mk_mr_xdistance_(const mk_bvh *tree, const mk_gmesh *m, double *largest)
{
    double *d = malloc((size_t)m->nv*sizeof *d);
    if (!d) return MK_MREPAIR_MEMORY;
    mk_bvh_nearest_many(tree,m->V,m->nv,DBL_MAX,d,NULL,NULL);
    int rc = 0;
    for (int v = 0; v < m->nv; ++v) {
        if (!(d[v] >= 0 && d[v] < DBL_MAX)) { rc = MK_MREPAIR_RANGE; break; }
        *largest = fmax(*largest,sqrt(d[v]));
    }
    free(d); return rc;
}

static inline int mk_mr_xfield_(const mk_gmesh *m, const mk_mrepair_opts *o, mk_mrepair_report *r, mk_gmesh *out)
{
    if (!o->allow_field) return MK_MREPAIR_CROSSING;
    mk_bvh tree = {0}, result = {0};
    mk_wind wind = {0};
    float *field = NULL;
    int rc = MK_MREPAIR_MEMORY;
    if (mk_bvh_build(&tree,m->V,m->T,m->nt)) goto end;
    const mk_aabb *box = &tree.node[0].box;
    double extent = 0, lo[3];
    for (int a = 0; a < 3; ++a) extent = fmax(extent,box->hi[a]-box->lo[a]);
    /* 16 cells on the long axis and a 1.5-cell collar are MADE UP defaults. */
    const double h = o->field_h > 0 ? o->field_h : extent/16;
    int n[3]; size_t nodes = 1;
    rc = MK_MREPAIR_RANGE;
    if (!(h > 0 && isfinite(h))) goto end;
    for (int a = 0; a < 3; ++a) {
        double cells = ceil((box->hi[a]-box->lo[a])/h);
        if (!(cells >= 0 && cells <= INT_MAX-4)) goto end;
        n[a] = (int)cells+4; lo[a] = box->lo[a]-1.5*h;
        double far = lo[a]+(n[a]-1)*h;
        if (!isfinite(lo[a]) || !isfinite(far) || !(lo[a]+0.1*h>lo[a] && far-0.1*h<far)) goto end;
        if (nodes > o->max_nodes/(size_t)n[a] || nodes > (size_t)INT_MAX/(size_t)n[a]) goto end;
        nodes *= (size_t)n[a];
    }
    if (mk_wind_build(&wind,&tree)) goto end;
    rc = MK_MREPAIR_MEMORY;
    field = malloc(nodes*sizeof *field);
    if (!field) goto end;
    for (int k = 0; k < n[2]; ++k) for (int j = 0; j < n[1]; ++j) for (int i = 0; i < n[0]; ++i) {
        double p[3] = {lo[0]+i*h,lo[1]+j*h,lo[2]+k*h}, q[3]; int tri;
        double d2 = mk_bvh_nearest(&tree,p,DBL_MAX,&tri,q);
        if (tri < 0 || !(d2 >= 0 && d2 < DBL_MAX)) { rc = MK_MREPAIR_RANGE; goto end; }
        /* Distances in cell widths keep the sign even at a buried source facet.
           The value beyond the diagonal cannot enter a cell's linear crossing. */
        double d = fmax((double)FLT_MIN,fmin(2.0,sqrt(d2)/h));
        size_t s = ((size_t)k*(size_t)n[1]+(size_t)j)*(size_t)n[0]+(size_t)i;
        field[s] = (float)(mk_wind_inside(&wind,p) ? -d : d);
    }
    if (mk_mtet(field,n,lo,h,out)) goto end;
    if (!out->nt) { rc = MK_MREPAIR_CROSSING; goto end; }
    int regular = mk_mtet_regular_(out,NULL,NULL);
    if (regular) { rc = regular < 0 ? MK_MREPAIR_MEMORY : MK_MREPAIR_CROSSING; goto end; }
    if (m->keep) {
        out->keep = calloc((size_t)out->nv,1);
        if (!out->keep) goto end;
    }
    if (mk_bvh_build(&result,out->V,out->T,out->nt)) goto end;
    rc = mk_mr_xdistance_(&tree,out,&r->field_move);
#if !defined(MK_MUTATE) || MK_MUTATE != 3482 /* the source vertices lost in a union are missed */
    if (!rc) rc = mk_mr_xdistance_(&result,m,&r->field_move);
#endif
    if (!rc) r->field_spacing = fmax(r->field_spacing,h);
end:
    free(field); mk_wind_free(&wind); mk_bvh_free(&tree); mk_bvh_free(&result);
    if (rc) mk_gmesh_free(out);
    return rc;
}

static inline int mk_mr_xalloc_(mk_gmesh *m, int keep)
{
    if (m->nv) {
        m->V = malloc(3*(size_t)m->nv*sizeof *m->V);
        if (keep) m->keep = malloc((size_t)m->nv);
    }
    if (m->nt) m->T = malloc(3*(size_t)m->nt*sizeof *m->T);
    return (m->nv && (!m->V || (keep && !m->keep))) || (m->nt && !m->T) ? MK_MREPAIR_MEMORY : 0;
}

/* Group zero is retained directly from the input, also preserving the order of
   independently numbered components whose proposed repair was declined. */
static inline int mk_mr_xparts_(const mk_gmesh *m, const int *group, int ng, int *map, mk_gmesh *part)
{
    for (int v = 0; v < m->nv; ++v) if (group[v]) map[v] = part[group[v]].nv++;
    for (int t = 0; t < m->nt; ++t) {
        int g = group[m->T[3*(size_t)t]];
        if (g) ++part[g].nt;
    }
    for (int g = 1; g <= ng; ++g) {
        int rc = mk_mr_xalloc_(part+g,m->keep != NULL);
        if (rc) return rc;
        part[g].nt = 0;
    }
    for (int v = 0; v < m->nv; ++v) if (group[v]) {
        mk_gmesh *p = part+group[v];
        memcpy(p->V+3*(size_t)map[v],m->V+3*(size_t)v,3*sizeof(double));
        if (m->keep) p->keep[map[v]] = m->keep[v];
    }
    for (int t = 0; t < m->nt; ++t) {
        const int *f = m->T+3*(size_t)t;
        if (!group[f[0]]) continue;
        mk_gmesh *p = part+group[f[0]];
        for (int k = 0; k < 3; ++k) p->T[3*(size_t)p->nt+k] = map[f[k]];
        ++p->nt;
    }
    return 0;
}

static inline int mk_mr_xjoin_(const mk_gmesh *m, const int *group, int ng, int *map,
                                const mk_gmesh *part, mk_gmesh *joined)
{
    for (int v = 0; v < m->nv; ++v) if (!group[v]) map[v] = joined->nv++;
    for (int t = 0; t < m->nt; ++t) joined->nt += !group[m->T[3*(size_t)t]];
    int nv = joined->nv, nt = 0;
    for (int g = 1; g <= ng; ++g) {
        if (part[g].nv > (INT_MAX-1)/3-joined->nv || part[g].nt > (INT_MAX-1)/3-joined->nt) return MK_MREPAIR_RANGE;
        joined->nv += part[g].nv; joined->nt += part[g].nt;
    }
    int rc = mk_mr_xalloc_(joined,m->keep != NULL);
    if (rc) return rc;
    for (int v = 0; v < m->nv; ++v) if (!group[v]) {
        memcpy(joined->V+3*(size_t)map[v],m->V+3*(size_t)v,3*sizeof(double));
        if (m->keep) joined->keep[map[v]] = m->keep[v];
    }
    for (int t = 0; t < m->nt; ++t) {
        const int *f = m->T+3*(size_t)t;
        if (group[f[0]]) continue;
        for (int k = 0; k < 3; ++k) joined->T[3*(size_t)nt+k] = map[f[k]];
        ++nt;
    }
    for (int g = 1; g <= ng; ++g) {
        const mk_gmesh *p = part+g;
        if (!p->nv) continue;
        memcpy(joined->V+3*(size_t)nv,p->V,3*(size_t)p->nv*sizeof *p->V);
        if (joined->keep) memcpy(joined->keep+nv,p->keep,(size_t)p->nv);
        for (size_t k = 0; k < 3*(size_t)p->nt; ++k) joined->T[3*(size_t)nt+k] = nv+p->T[k];
        nv += p->nv; nt += p->nt;
    }
    return 0;
}

static inline void mk_mr_xfree_parts_(mk_gmesh *part, int ng)
{
    if (!part) return;
    for (int g = 1; g <= ng; ++g) mk_gmesh_free(part+g);
    free(part);
}

static inline int mk_mr_cross_(mk_gmesh *m, const mk_mrepair_opts *o, mk_mrepair_report *r)
{
    int rc = MK_MREPAIR_MEMORY, ng = 0;
    int *parent = malloc((size_t)m->nv*sizeof *parent), *group = calloc((size_t)m->nv,sizeof *group);
    unsigned char *hit = calloc((size_t)m->nv,1);
    mk_gmesh *part = NULL, joined = {0};
    long pairs = 0;
    if (!parent || !hit || !group) goto end;
    (void)mk_mrt_components_(m,parent);
    rc = mk_mr_scan_(m,parent,hit,&pairs);
    if (rc || !pairs) goto end;
    r->crossings = pairs;
    /* Group zero holds every unaffected component, in original relative order. */
    for (int v = 0; v < m->nv; ++v) if (hit[v]) {
        int root = mk_graft_find_(parent,v);
        if (!group[root]) group[root] = ++ng;
    }
    for (int v = 0; v < m->nv; ++v) group[v] = group[mk_graft_find_(parent,v)];
    part = calloc((size_t)ng+1,sizeof *part);
    if (!part) { rc = MK_MREPAIR_MEMORY; goto end; }
    rc = mk_mr_xparts_(m,group,ng,parent,part);
    if (rc) goto end;
    for (int g = 1; g <= ng; ++g) {
        mk_gmesh result = {0};
        rc = mk_mr_xortho_(part+g,o->max_nodes,&result,0);
#if !defined(MK_MUTATE) || MK_MUTATE != 3483 /* representable oblique cuts always take the field */
        if (rc == MK_MREPAIR_CROSSING) rc = mk_mr_xconvex_(part+g,o->max_nodes,&result);
#endif
        if (!rc) ++r->exact_regions;
        else if ((rc == MK_MREPAIR_CROSSING || rc == MK_MREPAIR_RANGE) && o->allow_field) {
            rc = mk_mr_xfield_(part+g,o,r,&result);
            if (!rc) ++r->field_regions;
        }
        if (rc) { mk_gmesh_free(&result); goto end; }
        mk_gmesh_free(part+g); part[g] = result;
    }
    rc = mk_mr_xjoin_(m,group,ng,parent,part,&joined);
    if (rc) goto end;
    /* A field result may have reached a previously clear sheet. Audit the whole result. */
    rc = mk_mr_scan_(&joined,NULL,NULL,&pairs);
    if (!rc && pairs) rc = MK_MREPAIR_CROSSING;
    if (!rc) { mk_gmesh_free(m); *m = joined; memset(&joined,0,sizeof joined); }
end:
    mk_mr_xfree_parts_(part,ng); free(group); free(hit); free(parent); mk_gmesh_free(&joined);
    return rc;
}
/* Two incident faces can be traced back to one sheet along ordinary two-use
   edges, even if welding erased a whole row of edge indices. Pair the two
   uses only when precisely two such sheets meet with four distinct rays
   that do not alternate around the edge. Their old triangles then suffice. */
static inline int mk_mr_xmates_(const mk_gmesh *m, const mk_cut_he_ *e, int **out, int *paired)
{
    *out = NULL; *paired = 0;
    int nh = 3*m->nt, found = 0;
    for (int i = 0, j; i < nh; i = j) {
        j = mk_mrt_end_(e,i,nh);
        if (j-i == 4) { found = 1; break; }
    }
    if (!found || mk_mr_xrange_(m)) return 0;
    int *patch = malloc((size_t)m->nt*sizeof *patch), *mate = NULL;
    if (!patch) return MK_MREPAIR_MEMORY;
    for (int t = 0; t < m->nt; ++t) patch[t] = t;
    for (int i = 0, j; i < nh; i = j) {
        j = mk_mrt_end_(e,i,nh);
        if (j-i == 2) patch[mk_graft_find_(patch,e[i].t/3)] = mk_graft_find_(patch,e[i+1].t/3);
    }
    for (int i = 0, j; i < nh; i = j) {
        j = mk_mrt_end_(e,i,nh);
        if (j-i != 4) continue;
        int group[2] = {-1,-1}, count[2] = {0}, use[2][2], valid = 1;
        for (int k = i; k < j; ++k) {
            int h = e[k].t, root = mk_graft_find_(patch,h/3);
            if (group[0] < 0) group[0] = root;
            int sheet = root != group[0];
            if (group[sheet] < 0) group[sheet] = root;
            if (group[sheet] != root || count[sheet] == 2) { valid = 0; break; }
            use[sheet][count[sheet]++] = h;
        }
        if (!valid || count[0] != 2 || count[1] != 2) continue;
        int h0 = use[0][0];
        const double *p = m->V+3*(size_t)m->T[h0], *q = m->V+3*(size_t)m->T[mk_mrt_next_(h0)];
        const double *rays[2][2];
        for (int a = 0; a < 2; ++a) {
            if (m->T[use[a][0]] == m->T[use[a][1]]) { valid = 0; break; } /* inconsistent directions */
            for (int b = 0; b < 2; ++b) {
                int h = mk_mrt_next_(mk_mrt_next_(use[a][b]));
                rays[a][b] = m->V+3*(size_t)m->T[h];
                if (mk_tri_flat_(p,q,rays[a][b])) { valid = 0; break; }
            }
            if (!valid || mk_fdtd_auto_turn_(p,q,rays[a][0],rays[a][1]) == 0) { valid = 0; break; }
        }
        if (!valid || mk_mr_xrays_(p,q,rays[0],rays[1]) != 0) continue;
        if (!mate) {
            mate = malloc((size_t)nh*sizeof *mate);
            if (!mate) { free(patch); return MK_MREPAIR_MEMORY; }
            for (int h = 0; h < nh; ++h) mate[h] = -1;
        }
        for (int a = 0; a < 2; ++a) {
            mate[use[a][0]] = use[a][1]; mate[use[a][1]] = use[a][0];
        }
        ++*paired;
    }
    free(patch); *out = mate; return 0;
}

static inline int mk_mr_split_tangent_(mk_gmesh *m, mk_mrepair_report *r)
{
    mk_cut_he_ *e;
    int rc = mk_mrt_edges_(m,&e);
    if (rc) return rc;
    int *mate = NULL, paired;
    rc = mk_mr_xmates_(m,e,&mate,&paired);
    if (!rc) {
#if defined(MK_MUTATE) && MK_MUTATE == 3488
        rc = mk_mrt_split_pairs_(m,r,e,NULL); /* lose a sheet across a chain of tangent edges */
#else
        rc = mk_mrt_split_pairs_(m,r,e,mate);
#endif
    }
    free(e); free(mate); return rc;
}

/* Before cleaning a welded soup, opposite copies of a buried face and all sheets
   using a crossing edge still carry the initial boundary as an oriented chain.
   Rebuild only a balanced orthogonal component with a proven interior overlap or
   buried interface. A lone duplicate, open piece or tangent fan goes on to cleanup. */
static inline int mk_mr_soup_ortho_(mk_gmesh *m, const mk_mrepair_opts *o, mk_mrepair_report *r)
{
    int *parent = malloc((size_t)m->nv*sizeof *parent), *group = calloc((size_t)m->nv,sizeof *group);
    mk_gmesh *part = NULL, joined = {0};
    int ng = 0, rc = MK_MREPAIR_MEMORY, changed = 0;
    if (!parent || !group) goto end;
    (void)mk_mrt_components_(m,parent);
    for (int t = 0; t < m->nt; ++t) {
        const int *f = m->T+3*(size_t)t;
        int g = parent[f[0]];
        if (group[g] < 0) continue;
        const double *p[3] = {m->V+3*(size_t)f[0],m->V+3*(size_t)f[1],m->V+3*(size_t)f[2]};
        group[g] = (f[0] != f[1] && f[1] != f[2] && f[2] != f[0] && mk_mr_xaxis_(p) >= 0) ? 1 : -1;
    }
    for (int v = 0; v < m->nv; ++v) if (parent[v] == v) group[v] = group[v] > 0 ? ++ng : 0;
    if (!ng) { rc = 0; goto end; }
    for (int v = 0; v < m->nv; ++v) group[v] = group[parent[v]];
    part = calloc((size_t)ng+1,sizeof *part);
    if (!part) goto end;
    rc = mk_mr_xparts_(m,group,ng,parent,part);
    if (rc) goto end;
    for (int g = 1; g <= ng; ++g) {
        mk_gmesh *p = part+g, result = {0};
        mk_cut_he_ *e = NULL;
        rc = mk_mrt_edges_(p,&e);
        if (rc) goto end;
        int over = 0, balanced = 1, nh = 3*p->nt;
        for (int i = 0, j; i < nh && balanced; i = j) {
            j = mk_mrt_end_(e,i,nh);
            if ((j-i)%2) { balanced = 0; continue; }
            int signed_uses = 0;
            for (int k = i; k < j; ++k) {
                const int h = e[k].t;
                signed_uses += p->T[h] < p->T[mk_mrt_next_(h)] ? 1 : -1;
            }
            balanced = signed_uses == 0; over += j-i > 2;
        }
        if (over && balanced) {
            int *mate = NULL, paired;
            rc = mk_mr_xmates_(p,e,&mate,&paired);
            free(mate);
            if (rc) { free(e); goto end; }
            if (paired == over) over = 0; /* ordinary splitting preserves these tangent sheets */
        }
        free(e);
        if (over && balanced) {
            rc = mk_mr_xrange_(p);
            if (rc) goto end;
            for (int t = 0; t < p->nt && balanced; ++t) {
                const int *f = p->T+3*(size_t)t;
                balanced = !mk_tri_flat_(p->V+3*(size_t)f[0],p->V+3*(size_t)f[1],p->V+3*(size_t)f[2]);
            }
        }
        if (over && balanced) {
            rc = mk_mr_xortho_(p,o->max_nodes,&result,1);
            if (!rc) {
                mk_gmesh_free(p); *p = result;
                ++r->exact_regions; r->seam_edges += over; ++changed; continue;
            }
            if (rc != MK_MREPAIR_CROSSING) goto end;
        }
        mk_gmesh_free(p); rc = 0;
    }
    if (changed) {
        for (int v = 0; v < m->nv; ++v) if (!part[group[v]].nv) group[v] = 0;
        rc = mk_mr_xjoin_(m,group,ng,parent,part,&joined);
        if (!rc) { mk_gmesh_free(m); *m = joined; memset(&joined,0,sizeof joined); }
    }
end:
    mk_mr_xfree_parts_(part,ng); free(parent); free(group); mk_gmesh_free(&joined); return rc;
}
enum { MK_MR_WELD_=1, MK_MR_CLEAN_=2, MK_MR_SPLIT_=4, MK_MR_ORIENT_=8,
       MK_MR_FILL_=16, MK_MR_CROSS_=32, MK_MR_ALL_=63 };

static inline int mk_mr_regular_(const mk_gmesh *m)
{
    int rc = mk_mtet_regular_(m, NULL, NULL);
    return rc < 0 ? MK_MREPAIR_MEMORY : rc ? MK_MREPAIR_TOPOLOGY : 0;
}

static inline int mk_mr_steps_(mk_gmesh *m, const mk_mrepair_opts *o, mk_mrepair_report *r, int stages)
{
    int rc;
    if ((stages & (MK_MR_FILL_ | MK_MR_CROSS_)) && (rc = mk_mr_xrange_(m))) return rc;
    if (stages == MK_MR_ALL_ && o->weld == 0) {
        /* An already indexed closed surface may meet another at the same point
           or face. Its distinct fans must reach the geometric intersection test
           intact; welding first would erase which shell owns a coincident face. */
        rc = mk_mr_regular_(m);
        if (rc == MK_MREPAIR_MEMORY) return rc;
        if (!rc) stages = MK_MR_CROSS_;
    }
    if ((stages & MK_MR_WELD_) && (rc = mk_mr_weld_(m, o->weld, r))) return rc;
    if (stages == MK_MR_ALL_ && (rc = mk_mr_soup_ortho_(m, o, r))) return rc;
    if (stages != MK_MR_WELD_) {
        if ((rc = mk_mr_clean_(m, r))) return rc;
        /* Standalone topology operations require a face for each distinct, non-flat triangle. */
        if (!(stages & MK_MR_CLEAN_) && (r->degenerate || r->duplicate || r->unused))
            return MK_MREPAIR_TOPOLOGY;
    }
    if ((stages & MK_MR_SPLIT_) && (rc = mk_mr_split_tangent_(m, r))) return rc;
    if (stages & MK_MR_FILL_) {
        if ((rc = mk_mr_orient_(m, r, 0))) return rc;
        if ((rc = mk_mr_fill_(m, o, r))) return rc;
    }
    if (stages & (MK_MR_ORIENT_ | MK_MR_CROSS_)) {
        long open = mk_refit_open_edges(m->T, m->nt);
        if (open < 0) return MK_MREPAIR_MEMORY;
        if (open && (stages & MK_MR_CROSS_)) return MK_MREPAIR_TOPOLOGY;
        if ((rc = mk_mr_orient_(m, r, open ? 2 : 1))) return rc;
    }
    if (stages & MK_MR_CROSS_) {
        if ((rc = mk_mr_regular_(m))) return rc;
        if ((rc = mk_mr_cross_(m, o, r))) return rc;
        if ((r->field_regions || r->exact_regions) && (rc = mk_mr_regular_(m))) return rc;
#if !defined(MK_MUTATE) || MK_MUTATE != 3490
        if ((rc = mk_mr_material_(m, r))) return rc;
#endif
    }
    return 0;
}

static inline int mk_mr_run_(mk_gmesh *m, const mk_mrepair_opts *opts, mk_mrepair_report *report, int stages)
{
    const mk_mrepair_opts defaults = mk_mrepair_defaults();
    if (!opts) opts = &defaults;
    int rc = mk_mr_args_(m, opts);
    if (rc) return rc;
    mk_gmesh work = {0};
    mk_mrepair_report r;
    memset(&r, 0, sizeof r);
    rc = mk_mr_copy_(m, &work);
    if (!rc) rc = mk_mr_steps_(&work, opts, &r, stages);
    if (!rc) {
#if defined(MK_MUTATE) && MK_MUTATE == 3468
        if (1) { /* replace buffers even when all bytes match */
#else
        if (!mk_mr_same_(m, &work)) {
#endif
            mk_gmesh old = *m; *m = work; work = old;
        } else r.flipped = 0;
        if (report) memcpy(report, &r, sizeof r);
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3469
    else if (report) memcpy(report, &r, sizeof r); /* publish an uncommitted step */
#endif
    mk_gmesh_free(&work);
    return rc;
}

/* m owns its V, T and optional keep arrays (mk_gmesh_free). NULL opts means defaults,
   NULL report discards the counts. Return 0 on success or a named status above. */
static inline int mk_mrepair(mk_gmesh *m, const mk_mrepair_opts *opts, mk_mrepair_report *report)
{
    return mk_mr_run_(m, opts, report, MK_MR_ALL_);
}

/* Weld only: keep the lowest original index in each connected distance component,
   with its coordinate and keep byte. Even a long chain has a measured endpoint move. */
static inline int mk_mrepair_weld(mk_gmesh *m, const mk_mrepair_opts *opts, mk_mrepair_report *report)
{
    return mk_mr_run_(m, opts, report, MK_MR_WELD_);
}

/* Remove collinear and repeated-index faces, then later copies in either winding,
   then unused vertices. Surviving vertex and face order is stable. */
static inline int mk_mrepair_clean(mk_gmesh *m, const mk_mrepair_opts *opts, mk_mrepair_report *report)
{
    return mk_mr_run_(m, opts, report, MK_MR_CLEAN_);
}

/* The following stages expect clean faces and no unused vertices. Split touches
   only indices, copying coordinates and marks when a vertex needs another fan. */
static inline int mk_mrepair_split(mk_gmesh *m, const mk_mrepair_opts *opts, mk_mrepair_report *report)
{
    return mk_mr_run_(m, opts, report, MK_MR_SPLIT_);
}

/* Orient consistently. On a closed mesh also orient each component outward. */
static inline int mk_mrepair_orient(mk_gmesh *m, const mk_mrepair_opts *opts, mk_mrepair_report *report)
{
    return mk_mr_run_(m, opts, report, MK_MR_ORIENT_);
}

/* Orient locally, then triangulate each simple boundary with its existing vertices. */
static inline int mk_mrepair_fill(mk_gmesh *m, const mk_mrepair_opts *opts, mk_mrepair_report *report)
{
    return mk_mr_run_(m, opts, report, MK_MR_FILL_);
}

/* Orient a closed two-manifold outward, then repair its crossing components. */
static inline int mk_mrepair_crossings(mk_gmesh *m, const mk_mrepair_opts *opts, mk_mrepair_report *report)
{
    return mk_mr_run_(m, opts, report, MK_MR_CROSS_);
}

/* xyz[9*nt] is borrowed. out is zero-initialized or owns a prior mesh. */
static inline int mk_mrepair_soup(const double *xyz, int nt, const mk_mrepair_opts *opts,
                                  mk_gmesh *out, mk_mrepair_report *report)
{
    if (!xyz || !out || nt <= 0) return MK_MREPAIR_INVALID;
    if (nt > (INT_MAX-1)/9 || (size_t)nt > SIZE_MAX/(9*sizeof(double))) return MK_MREPAIR_RANGE;
    mk_gmesh mesh = {NULL, NULL, 3*nt, nt, NULL};
    mesh.V = malloc(9*(size_t)nt*sizeof(double));
    mesh.T = malloc(3*(size_t)nt*sizeof(int));
    int rc = MK_MREPAIR_MEMORY;
    if (mesh.V && mesh.T) {
        memcpy(mesh.V, xyz, 9*(size_t)nt*sizeof(double));
        for (int i = 0; i < 3*nt; i++) mesh.T[i] = i;
        const mk_mrepair_opts defaults = mk_mrepair_defaults();
        if (!opts) opts = &defaults;
        mk_mrepair_report r;
        memset(&r, 0, sizeof r);
        rc = mk_mr_args_(&mesh, opts);
        if (!rc) rc = mk_mr_steps_(&mesh, opts, &r, MK_MR_ALL_);
        if (!rc) {
            mk_gmesh old = *out; *out = mesh; mesh = old;
            if (report) memcpy(report, &r, sizeof r);
        }
    }
    mk_gmesh_free(&mesh);
    return rc;
}
#endif
