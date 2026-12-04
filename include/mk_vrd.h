/* mathkit: reaction-diffusion inside a closed volume of positive tetrahedra, with exchange across its membranes.
   One scalar u per region r (a concentration, or a temperature) obeys
       cap_r du/dt = div(D_r grad u) + s_r(u),   s_r(u) = s0_r - k1_r u - vmax_r u+ / (km_r + u+),   u+ = max(u, 0),
   cap the capacity per volume (1 for a concentration, rho c for heat), D a constant symmetric tensor per region
   (diffusivity, or conductivity for heat), s the source per volume (s0 < 0 is zero-order consumption, k1 first order,
   vmax and km Michaelis-Menten uptake). Heat is the same equation: u = T, cap = rho c, D = k, s0 = q.
   The outer surface (faces used by one tetrahedron) exchanges with an outside value: outward flux P_r (u - uout),
   P_r per region of the face's tetrahedron (a permeability, or a heat transfer coefficient). Where two regions meet,
   u and the normal flux are continuous by default; perm[a nreg + b] finite makes that interface a membrane with flux
   perm (u_a - u_b) from a to b, through a second unknown per vertex on it (regions joined by infinite perms share one).
   Galerkin P1 weak form (Long Chen, Programming of Finite Element Methods in MATLAB, sections 3 and 4):
       M du/dt = -A u + uout(t) w + F(u),  A = sum_r (K_r + k1_r M1_r) + sum P_r S_r + sum perm J_ab,
   K_r the stiffness with D_r, M = sum cap_r M1_r the consistent capacity mass (M1_r unweighted), S_r the triangle mass
   of region r's outer faces, J_ab the membrane coupling [S, -S; -S, S] on its two copies, w_i = sum P_r int N_i dS.
   F is s0 and the Michaelis-Menten uptake by lumped (vertex) quadrature, second order for P1. The matrices come from
   mk_fem.h (tetrahedra and triangles; a membrane with an edge on four of its faces face by face); a non-isotropic D enters through the affine map y = (lmax/L)^(1/2) Q^T x of
   D = Q L Q^T: K(D) = lmax prod(L/lmax)^(1/2) K_I(y), exact for P1, so D must then be positive definite.
   Calls: mk_vrd_init builds the system; mk_vrd_steady (Newton, mk_amg-preconditioned CG), mk_vrd_modes (the smallest
   decay rates of A + F'(u) against M by mk_speig: the slowest time constant is 1/lambda_1), mk_vrd_run (mk_sbdf's
   SBDF1-2 steps: A implicit, F and uout explicit; mass solves by Jacobi CG), mk_vrd_tau_run (the time constant of a
   run's approach to its steady volume mean, by inverting the second-order step's amplification exactly for a linear
   system); mk_vrd_mean, mk_vrd_flux, mk_vrd_pair_flux and mk_vrd_source give the volume mean, the outward flux, a
   membrane's flux and the total source. At a steady state flux = source (to the solver's residual).
   Meshes: any positive tetrahedra, e.g. mk_tet_stuff_bounded for the outer surface and mk_tet_cleave per inner part
   (mk_tet_materials' outer surface does not converge: not for the membrane).
   Unknowns: the mesh vertices first, membrane copies after, vert[i] naming each one's vertex. Units are the caller's,
   consistent (SI: m, s, mol/m^3 or K). Threads: the kit's sparse products, CG and AMG (mk_par.h), the same bytes at any
   thread count; the rest is serial. Header only, C23 and C11. */
#ifndef MK_VRD_H
#define MK_VRD_H
#include "mk_amg.h"
#include "mk_fem.h"
#include "mk_linalg.h"
#include "mk_sbdf.h"
#include "mk_speig.h"
#include <stdint.h>

typedef struct {
    double cap;        /* capacity per volume, > 0 */
    double d[6];       /* D00 D01 D02 D11 D12 D22, >= 0 when isotropic, else positive definite */
    double s0, k1, vmax, km; /* source per volume s0 - k1 u - vmax u+/(km + u+); k1, vmax >= 0, km > 0 if vmax > 0 */
} mk_vrd_region;

typedef struct {
    int n, nv, nreg, npair, nmem;
    long nt;
    int *vert, *tet;   /* vert[n]: each unknown's mesh vertex; tet[4 nt]: each tetrahedron's unknowns */
    unsigned char *reg;
    mk_csr a, m;       /* A and M above, full sorted symmetric patterns */
    double *lump;      /* lump[r n + i]: region r's volume at unknown i (row sums of M1_r) */
    double *w;         /* w[n]: outer exchange weights, sum P_r int N_i dS */
    double *vol, area; /* vol[nreg] region volumes; area of the outer surface */
    mk_vrd_region *rp;
    int *pair;         /* pair[2 p]: the regions a < b of membrane p */
    double *pperm;     /* its permeability */
    int *mem;          /* mem[3 e]: unknown on a's side, on b's side, membrane index */
    double *memw;      /* perm times the interface area at that vertex */
} mk_vrd;

enum { MK_VRD_MAXREG = 64 };

static inline void mk_vrd_free(mk_vrd *v)
{
    if (!v) return;
    mk_csr_free(&v->a);
    mk_csr_free(&v->m);
    free(v->vert); free(v->tet); free(v->reg); free(v->lump); free(v->w); free(v->vol); free(v->rp);
    free(v->pair); free(v->pperm); free(v->mem); free(v->memw);
    *v = (mk_vrd){0};
}

typedef struct { long n, cap; int *i, *j; double *x; } mk_vrd_trip_;
static inline int mk_vrd_push_(mk_vrd_trip_ *t, int i, int j, double x)
{
    if (t->n == t->cap) {
        long c = t->cap ? 2 * t->cap : 1024;
        int *ni = realloc(t->i, (size_t)c * sizeof *ni);
        if (!ni) return -1;
        t->i = ni;
        int *nj = realloc(t->j, (size_t)c * sizeof *nj);
        if (!nj) return -1;
        t->j = nj;
        double *nx = realloc(t->x, (size_t)c * sizeof *nx);
        if (!nx) return -1;
        t->x = nx;
        t->cap = c;
    }
    t->i[t->n] = i, t->j[t->n] = j, t->x[t->n++] = x;
    return 0;
}
static inline void mk_vrd_trip_free_(mk_vrd_trip_ *t) { free(t->i); free(t->j); free(t->x); *t = (mk_vrd_trip_){0}; }

typedef struct { int v[3]; int k; long t; } mk_vrd_face_;
static inline int mk_vrd_face_cmp_(const void *p, const void *q)
{
    const mk_vrd_face_ *a = p, *b = q;
#if defined(MK_MUTATE) && MK_MUTATE == 4059
    for (int i = 0; i < 2; i++) if (a->v[i] != b->v[i]) return a->v[i] < b->v[i] ? -1 : 1; /* planted fault */
#else
    for (int i = 0; i < 3; i++) if (a->v[i] != b->v[i]) return a->v[i] < b->v[i] ? -1 : 1;
#endif
    return a->t != b->t ? (a->t < b->t ? -1 : 1) : (a->k > b->k) - (a->k < b->k);
}
/* outward faces of a positive tetrahedron, the face opposite local vertex k */
static const int mk_vrd_fv_[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};

static inline int mk_vrd_bits_(uint64_t x) { int c = 0; while (x) x &= x - 1, c++; return c; }
static inline int mk_vrd_low_(uint64_t x) { int c = 0; while (!(x & 1)) x >>= 1, c++; return c; }

/* the unknown of vertex p in class c: the vertex itself for its lowest class, else its copies in class order */
static inline int mk_vrd_copy_(const uint64_t *mask, const int *extra, int nv, int p, int c)
{
    const uint64_t m = mask[p];
    if (c == mk_vrd_low_(m)) return p;
    return nv + extra[p] + mk_vrd_bits_(m & ((UINT64_C(1) << c) - 1)) - 1;
}

static inline int mk_vrd_region_ok_(const mk_vrd_region *r)
{
    const double *d = r->d;
    for (int i = 0; i < 6; i++) if (!isfinite(d[i])) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 4052
    if (!(r->cap > 0) || !isfinite(r->cap) || !isfinite(r->s0) || !isfinite(r->k1)) return 0; /* planted fault: k1 < 0 */
#else
    if (!(r->cap > 0) || !isfinite(r->cap) || !isfinite(r->s0) || !(r->k1 >= 0) || !isfinite(r->k1)) return 0;
#endif
    if (!(r->vmax >= 0) || !isfinite(r->vmax) || (r->vmax > 0 && (!(r->km > 0) || !isfinite(r->km)))) return 0;
    if (d[1] == 0 && d[2] == 0 && d[4] == 0 && d[0] == d[3] && d[0] == d[5]) return d[0] >= 0;
    return 1; /* positive definiteness is decided by the eigenvalues in the assembly */
}

/* Add region r's stiffness, mass and first-order terms; its lump into v->lump. */
static inline int mk_vrd_region_(mk_vrd *v, int r, const double *xyz, mk_vrd_trip_ *ta, mk_vrd_trip_ *tm, int *bad)
{
    const int n = v->n;
    const mk_vrd_region *p = v->rp + r;
    long ne = 0;
    for (long e = 0; e < v->nt; e++) ne += v->reg[e] == r;
    if (!ne) return 0;
    if (ne > INT_MAX / 4) return -1;
    int *cell = malloc((size_t)ne * 4 * sizeof *cell), *where = malloc((size_t)ne * sizeof *where);
    double *y = NULL;
    mk_fem f = {0};
    int rc = -1;
    if (!cell || !where) goto done;
    ne = 0;
    for (long e = 0; e < v->nt; e++)
        if (v->reg[e] == r) { memcpy(cell + 4 * ne, v->tet + 4 * e, 4 * sizeof *cell); where[ne++] = (int)e; }
    int b = -1;
    if (mk_fem_init(&f, n, 4, (int)ne, cell, &b) || mk_fem_assemble(&f, xyz, NULL, NULL, &b)) {
        if (bad && b >= 0) *bad = where[b];
        goto done;
    }
    const double *d = p->d;
#if defined(MK_MUTATE) && MK_MUTATE == 4058
    const int iso = d[1] == 0 && d[2] == 0 && d[4] == 0; /* planted fault: a diagonal tensor taken as isotropic */
#else
    const int iso = d[1] == 0 && d[2] == 0 && d[4] == 0 && d[0] == d[3] && d[0] == d[5];
#endif
    double kscale = d[0];
    const int nz = f.L.rowptr[n];
    double *lv = NULL;
    for (int i = 0; i < n; i++) {
        const double l = f.lump[i];
        v->lump[(size_t)r * n + i] = l;
        v->vol[r] += l;
        if (l == 0) continue;
        for (int q = f.L.rowptr[i]; q < f.L.rowptr[i + 1]; q++) {
#if defined(MK_MUTATE) && MK_MUTATE == 4042
            const double c = 1; /* planted fault: capacity left out of the mass */
#else
            const double c = p->cap;
#endif
            if (mk_vrd_push_(tm, i, f.L.col[q], c * f.M.val[q])) goto done;
#if defined(MK_MUTATE) && MK_MUTATE == 4047
            const double k1m = 0; /* planted fault: first-order loss left out */
#else
            const double k1m = p->k1 * f.M.val[q];
#endif
            if (k1m != 0 && mk_vrd_push_(ta, i, f.L.col[q], k1m)) goto done;
        }
    }
    if (iso) {
        lv = f.L.val;
    } else { /* the affine map that makes D the identity */
        double a[9] = {d[0], d[1], d[2], d[1], d[3], d[4], d[2], d[4], d[5]}, q[9], l[3];
        if (mk_sym_jacobi(a, 3, q, l) < 0) goto done;
        const double lmax = fmax(l[0], fmax(l[1], l[2]));
        if (!(fmin(l[0], fmin(l[1], l[2])) > 0) || !isfinite(lmax)) { if (bad) *bad = -2; goto done; }
        const double det = q[0] * (q[4] * q[8] - q[5] * q[7]) - q[1] * (q[3] * q[8] - q[5] * q[6]) +
                           q[2] * (q[3] * q[7] - q[4] * q[6]);
        if (det < 0) for (int i = 0; i < 3; i++) q[3 * i] = -q[3 * i]; /* a rotation keeps tetrahedra positive */
        double s[3], g = lmax;
        for (int k = 0; k < 3; k++) {
            s[k] = sqrt(lmax / l[k]);
#if defined(MK_MUTATE) && MK_MUTATE == 4043
            (void)0; /* planted fault: the map's volume factor forgotten */
#else
            g *= sqrt(l[k] / lmax);
#endif
        }
        kscale = g;
        y = malloc((size_t)n * 3 * sizeof *y);
        if (!y) goto done;
        for (int i = 0; i < n; i++)
            for (int k = 0; k < 3; k++)
                y[3 * i + k] = s[k] * (q[k] * xyz[3 * i] + q[3 + k] * xyz[3 * i + 1] + q[6 + k] * xyz[3 * i + 2]);
        if (mk_fem_assemble(&f, y, NULL, NULL, &b)) { if (bad && b >= 0) *bad = where[b]; goto done; }
        lv = f.L.val;
    }
    if (kscale != 0)
        for (int i = 0; i < n; i++) {
            if (v->lump[(size_t)r * n + i] == 0) continue;
            for (int q = f.L.rowptr[i]; q < f.L.rowptr[i + 1]; q++)
                if (mk_vrd_push_(ta, i, f.L.col[q], -kscale * lv[q])) goto done;
        }
    (void)nz;
    rc = 0;
done:
    mk_fem_free(&f);
    free(cell); free(where); free(y);
    return rc;
}

/* Triangle mass of a face list on the unknowns: S scaled by s into ta (rows of a; columns mapped by map when not NULL,
   with the four membrane blocks), lumps into lump. */
static inline int mk_vrd_faces_(int n, int nf, const int *tri, const double *xyz, double s, const int *map,
                                mk_vrd_trip_ *ta, double *lump)
{
    if (!nf) return 0;
    mk_fem f = {0};
    int rc = -1;
    if (mk_fem_init(&f, n, 3, nf, tri, NULL)) { /* a membrane with an edge on four faces (regions 0 1 0 1 around it) */
        if (!map) return -1;
        for (int e = 0; e < nf; e++) {
            const int *q = tri + 3 * e;
            double a[3], b[3], m = 0;
            for (int k = 0; k < 3; k++) {
                a[k] = xyz[3 * q[1] + k] - xyz[3 * q[0] + k], b[k] = xyz[3 * q[2] + k] - xyz[3 * q[0] + k];
                m = fmax(m, fmax(fabs(a[k]), fabs(b[k])));
            }
            if (!(m > 0) || !isfinite(m)) return -1;
            for (int k = 0; k < 3; k++) a[k] /= m, b[k] /= m;
            const double cx = a[1] * b[2] - a[2] * b[1], cy = a[2] * b[0] - a[0] * b[2], cz = a[0] * b[1] - a[1] * b[0];
            const double ar = 0.5 * sqrt(cx * cx + cy * cy + cz * cz) * m * m;
            if (!(ar > 0) || !isfinite(ar)) return -1;
            for (int i = 0; i < 3; i++) {
                lump[q[i]] += ar / 3;
                for (int jj = 0; jj < 3; jj++) {
                    const double x = s * ar * (i == jj ? 2 : 1) / 12;
                    if (mk_vrd_push_(ta, q[i], q[jj], x)) return -1;
                    if (map && (mk_vrd_push_(ta, map[q[i]], map[q[jj]], x) || mk_vrd_push_(ta, q[i], map[q[jj]], -x) ||
                                mk_vrd_push_(ta, map[q[i]], q[jj], -x))) return -1;
                }
            }
        }
        return 0;
    }
    if (mk_fem_assemble(&f, xyz, NULL, NULL, NULL)) goto done;
    for (int i = 0; i < n; i++) {
        if (f.lump[i] == 0) continue;
        lump[i] += f.lump[i];
        for (int q = f.M.rowptr[i]; q < f.M.rowptr[i + 1]; q++) {
            const int j = f.M.col[q];
#if defined(MK_MUTATE) && MK_MUTATE == 4041
            const double x = 0.75 * s * f.M.val[q]; /* planted fault: a quarter of the exchange lost */
#else
            const double x = s * f.M.val[q];
#endif
            if (mk_vrd_push_(ta, i, j, x)) goto done;
            if (map) {
#if defined(MK_MUTATE) && MK_MUTATE == 4045
                const double y = x; /* planted fault: the membrane's cross terms with the wrong sign */
#else
                const double y = -x;
#endif
                if (mk_vrd_push_(ta, map[i], map[j], x) || mk_vrd_push_(ta, i, map[j], y) ||
                    mk_vrd_push_(ta, map[i], j, y)) goto done;
            }
        }
    }
    rc = 0;
done:
    mk_fem_free(&f);
    return rc;
}

/* nv vertices x[3 nv]; nt positive tetrahedra t[4 nt]; reg[nt] each one's region below nreg (NULL: all 0); rp[nreg];
   pout[nreg] the outer surface's exchange by region (NULL: none, an insulated surface); perm[nreg nreg] symmetric,
   >= 0, INFINITY for continuity (NULL: all continuous), the diagonal unread. Every vertex must be used, every face
   shared by at most two tetrahedra, and a finite perm cannot join two regions an infinite chain of perms joins
   (regions without tetrahedra count: give them perm 0).
   Returns 0, or -1 with v empty (bad argument, refused mesh or parameters, no memory); optional bad gets the first
   refused tetrahedron, -2 for a region parameter or perm, -3 for a vertex, or -1. */
static inline int mk_vrd_init(mk_vrd *v, int nv, const double *x, long nt, const int *t, const unsigned char *reg,
                              int nreg, const mk_vrd_region *rp, const double *pout, const double *perm, int *bad)
{
    if (bad) *bad = -1;
    if (!v) return -1;
    *v = (mk_vrd){0};
    if (nv < 1 || nt < 1 || !x || !t || nreg < 1 || nreg > MK_VRD_MAXREG || !rp || nt > INT_MAX / 4) return -1;
    for (long i = 0; i < 3L * nv; i++) if (!isfinite(x[i])) return -1;
    for (long e = 0; e < nt; e++) {
        if (reg && reg[e] >= nreg) { if (bad) *bad = (int)e; return -1; }
        for (int k = 0; k < 4; k++) if (t[4 * e + k] < 0 || t[4 * e + k] >= nv) { if (bad) *bad = (int)e; return -1; }
    }
    int cls[MK_VRD_MAXREG];
    for (int r = 0; r < nreg; r++) {
        if (!mk_vrd_region_ok_(rp + r) || (pout && (!(pout[r] >= 0) || !isfinite(pout[r])))) { if (bad) *bad = -2; return -1; }
        cls[r] = r;
    }
    if (perm) { /* classes: regions joined by continuity */
        for (int a = 0; a < nreg; a++)
            for (int b = 0; b < nreg; b++) {
                const double p = perm[a * nreg + b];
                if (a == b) continue;
#if !(defined(MK_MUTATE) && MK_MUTATE == 4053) /* planted fault: an asymmetric perm accepted */
                if (!(p >= 0) || p != perm[b * nreg + a]) { if (bad) *bad = -2; return -1; }
#endif
                if (isinf(p)) {
                    int ca = cls[a], cb = cls[b], lo = ca < cb ? ca : cb, hi = ca < cb ? cb : ca;
                    for (int r = 0; r < nreg; r++) if (cls[r] == hi) cls[r] = lo;
                }
            }
        for (int a = 0; a < nreg; a++)
            for (int b = 0; b < nreg; b++)
                if (a != b && isfinite(perm[a * nreg + b]) && cls[a] == cls[b]) { if (bad) *bad = -2; return -1; }
    } else for (int r = 0; r < nreg; r++) cls[r] = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 4046
    for (int r = 0; r < nreg; r++) cls[r] = 0; /* planted fault: no membrane copies (each membrane continuous) */
#endif

    int rc = -1;
    uint64_t *mask = calloc((size_t)nv, sizeof *mask);
    int *extra = malloc((size_t)nv * sizeof *extra), *tri = NULL, *map = NULL;
    mk_vrd_face_ *face = malloc((size_t)nt * 4 * sizeof *face);
    double *xyz = NULL;
    mk_vrd_trip_ ta = {0}, tm = {0};
    if (!mask || !extra || !face) goto fail;
    for (long e = 0; e < nt; e++)
        for (int k = 0; k < 4; k++) mask[t[4 * e + k]] |= UINT64_C(1) << cls[reg ? reg[e] : 0];
    long n = nv;
    for (int p = 0; p < nv; p++) {
        if (!mask[p]) { if (bad) *bad = -3; goto fail; }
        extra[p] = (int)(n - nv);
        n += mk_vrd_bits_(mask[p]) - 1;
        if (n > INT_MAX / 4) goto fail;
    }
    v->n = (int)n, v->nv = nv, v->nreg = nreg, v->nt = nt;
    v->vert = malloc((size_t)n * sizeof *v->vert);
    v->tet = malloc((size_t)nt * 4 * sizeof *v->tet);
    v->reg = malloc((size_t)nt);
    v->lump = calloc((size_t)n * nreg, sizeof *v->lump);
    v->w = calloc((size_t)n, sizeof *v->w);
    v->vol = calloc((size_t)nreg, sizeof *v->vol);
    v->rp = malloc((size_t)nreg * sizeof *v->rp);
    xyz = malloc((size_t)n * 3 * sizeof *xyz);
    if (!v->vert || !v->tet || !v->reg || !v->lump || !v->w || !v->vol || !v->rp || !xyz) goto fail;
    memcpy(v->rp, rp, (size_t)nreg * sizeof *rp);
    for (int p = 0; p < nv; p++) {
        v->vert[p] = p;
        for (int c = 0; c < nreg; c++)
            if ((mask[p] >> c & 1) && c != mk_vrd_low_(mask[p])) v->vert[mk_vrd_copy_(mask, extra, nv, p, c)] = p;
    }
    for (int i = 0; i < v->n; i++) memcpy(xyz + 3 * i, x + 3 * (size_t)v->vert[i], 3 * sizeof *xyz);
    for (long e = 0; e < nt; e++) {
        const int r = reg ? reg[e] : 0;
        v->reg[e] = (unsigned char)r;
        for (int k = 0; k < 4; k++) v->tet[4 * e + k] = mk_vrd_copy_(mask, extra, nv, t[4 * e + k], cls[r]);
    }
    for (int r = 0; r < nreg; r++) if (mk_vrd_region_(v, r, xyz, &ta, &tm, bad)) goto fail;

    /* faces: sorted vertex triples, each with its tetrahedron */
    for (long e = 0; e < nt; e++)
        for (int k = 0; k < 4; k++) {
            mk_vrd_face_ *f = face + 4 * e + k;
            for (int j = 0; j < 3; j++) f->v[j] = t[4 * e + mk_vrd_fv_[k][j]];
            for (int a = 1; a < 3; a++)
                for (int b = a; b > 0 && f->v[b] < f->v[b - 1]; b--) { int s = f->v[b]; f->v[b] = f->v[b - 1]; f->v[b - 1] = s; }
            f->k = k, f->t = e;
        }
    qsort(face, (size_t)nt * 4, sizeof *face, mk_vrd_face_cmp_);
    const long nf = 4 * nt;
    tri = malloc((size_t)nf * 3 * sizeof *tri);
    map = malloc((size_t)n * sizeof *map);
    if (!tri || !map) goto fail;
    for (long i = 0; i + 2 < nf; i++)
        if (!memcmp(face[i].v, face[i + 2].v, sizeof face[i].v)) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 4051) /* planted fault: a face of three tetrahedra accepted */
            if (bad) *bad = (int)face[i + 2].t;
            goto fail;
#endif
        }
    double *area = calloc((size_t)n, sizeof *area);
    if (!area) goto fail;
    for (int r = 0; r < nreg; r++) { /* the outer surface, region by region */
        int m = 0;
        for (long i = 0; i < nf; i++) {
            const int prev = i > 0 && !memcmp(face[i].v, face[i - 1].v, sizeof face[i].v);
            const int next = i + 1 < nf && !memcmp(face[i].v, face[i + 1].v, sizeof face[i].v);
            if (prev || next || v->reg[face[i].t] != r) continue;
            for (int j = 0; j < 3; j++) tri[3 * m + j] = v->tet[4 * face[i].t + mk_vrd_fv_[face[i].k][j]];
            m++;
        }
        memset(area, 0, (size_t)n * sizeof *area);
        if (mk_vrd_faces_(v->n, m, tri, xyz, pout ? pout[r] : 0, NULL, &ta, area)) { free(area); goto fail; }
        for (int i = 0; i < v->n; i++) v->area += area[i], v->w[i] += (pout ? pout[r] : 0) * area[i];
    }
    for (int a = 0; perm && a < nreg; a++) /* membranes, oriented out of the lower region */
        for (int b = a + 1; b < nreg; b++) {
            const double p = perm[a * nreg + b];
            if (!isfinite(p)) continue;
            int m = 0, any = 0;
            for (long i = 0; i + 1 < nf; i++) {
                if (memcmp(face[i].v, face[i + 1].v, sizeof face[i].v)) continue;
                const long e0 = face[i].t, e1 = face[i + 1].t;
                const int r0 = v->reg[e0], r1 = v->reg[e1];
                if (!((r0 == a && r1 == b) || (r0 == b && r1 == a))) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 4050
                const mk_vrd_face_ *fa = r0 == a ? face + i + 1 : face + i; /* planted fault: the other side's face */
#else
                const mk_vrd_face_ *fa = r0 == a ? face + i : face + i + 1;
#endif
                for (int j = 0; j < 3; j++) {
                    const int q = mk_vrd_fv_[fa->k][j];
                    const int pv = t[4 * fa->t + q];
                    tri[3 * m + j] = v->tet[4 * fa->t + q];
                    map[tri[3 * m + j]] = mk_vrd_copy_(mask, extra, nv, pv, cls[b]);
                }
                m++, any = 1;
            }
            if (!any) continue;
            const int np = v->npair;
            int *pr = realloc(v->pair, (size_t)(np + 1) * 2 * sizeof *pr);
            if (!pr) { free(area); goto fail; }
            v->pair = pr;
            double *pp = realloc(v->pperm, (size_t)(np + 1) * sizeof *pp);
            if (!pp) { free(area); goto fail; }
            v->pperm = pp;
            v->pair[2 * np] = a, v->pair[2 * np + 1] = b, v->pperm[np] = p, v->npair = np + 1;
            memset(area, 0, (size_t)n * sizeof *area);
            if (mk_vrd_faces_(v->n, m, tri, xyz, p, map, &ta, area)) { free(area); goto fail; }
            for (int i = 0; i < v->n; i++) {
                if (area[i] == 0) continue;
                const int e = v->nmem;
                int *me = realloc(v->mem, (size_t)(e + 1) * 3 * sizeof *me);
                if (!me) { free(area); goto fail; }
                v->mem = me;
                double *mw = realloc(v->memw, (size_t)(e + 1) * sizeof *mw);
                if (!mw) { free(area); goto fail; }
                v->memw = mw;
                v->mem[3 * e] = i, v->mem[3 * e + 1] = map[i], v->mem[3 * e + 2] = np, v->memw[e] = p * area[i];
                v->nmem = e + 1;
            }
        }
    free(area);
    for (int i = 0; i < v->n; i++) if (mk_vrd_push_(&ta, i, i, 0)) goto fail; /* every diagonal in A's pattern */
    if (mk_csr_from_triplets(&v->a, v->n, ta.n, ta.i, ta.j, ta.x) ||
        mk_csr_from_triplets(&v->m, v->n, tm.n, tm.i, tm.j, tm.x)) goto fail;
    rc = 0;
fail:
    mk_vrd_trip_free_(&ta); mk_vrd_trip_free_(&tm);
    free(mask); free(extra); free(face); free(tri); free(map); free(xyz);
    if (rc) mk_vrd_free(v);
    return rc;
}

/* The nonlinear source at unknown i (s0 and Michaelis-Menten; k1 is in A) and, in *dfdu, its derivative. */
static inline double mk_vrd_f_(const mk_vrd *v, int i, double u, double *dfdu)
{
    double f = 0, g = 0;
    const double up = u > 0 ? u : 0;
    for (int r = 0; r < v->nreg; r++) {
        const double l = v->lump[(size_t)r * v->n + i];
        if (l == 0) continue;
        const mk_vrd_region *p = v->rp + r;
        f += l * p->s0;
        if (p->vmax > 0) {
            const double den = p->km + up;
            f -= l * p->vmax * up / den;
            if (u > 0) g -= l * p->vmax * p->km / (den * den);
        }
    }
    if (dfdu) *dfdu = g;
    return f;
}

/* Volume mean of u over region r, or over all regions for r < 0. */
static inline double mk_vrd_mean(const mk_vrd *v, const double *u, int r)
{
    double s = 0, vol = 0;
    for (int q = r < 0 ? 0 : r; q < (r < 0 ? v->nreg : r + 1); q++) {
        vol += v->vol[q];
        for (int i = 0; i < v->n; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 4055
            s += (v->lump[(size_t)q * v->n + i] != 0) * u[i] * v->vol[q] / v->n; /* planted fault: unweighted mean */
#else
            s += v->lump[(size_t)q * v->n + i] * u[i];
#endif
        }
    }
    return s / vol;
}
/* Outward flux through the outer surface, sum over it of P (u - uout) dS. */
static inline double mk_vrd_flux(const mk_vrd *v, const double *u, double uout)
{
    double s = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 4048
    for (int i = 0; i < v->n; i++) s += v->w[i] * (u[i] - uout) * (i % 7 ? 1 : 1.001); /* planted fault: weights */
#else
    for (int i = 0; i < v->n; i++) s += v->w[i] * (u[i] - uout);
#endif
    return s;
}
/* Flux through membrane p from its region pair[2p] to pair[2p+1]. */
static inline double mk_vrd_pair_flux(const mk_vrd *v, const double *u, int p)
{
    double s = 0;
    for (int e = 0; e < v->nmem; e++)
        if (v->mem[3 * e + 2] == p) s += v->memw[e] * (u[v->mem[3 * e]] - u[v->mem[3 * e + 1]]);
    return s;
}
/* Total source, the integral of s(u) (lumped quadrature for s0 and Michaelis-Menten, M1 for k1). */
static inline double mk_vrd_source(const mk_vrd *v, const double *u)
{
    double s = 0;
    for (int i = 0; i < v->n; i++) {
        s += mk_vrd_f_(v, i, u[i], NULL);
        for (int r = 0; r < v->nreg; r++) s -= v->rp[r].k1 * v->lump[(size_t)r * v->n + i] * u[i];
    }
    return s;
}

/* A copy of A plus the diagonal -F'(u) (u NULL: A), sharing A's pattern; val owned. */
static inline int mk_vrd_jac_(const mk_vrd *v, const double *u, mk_csr *j)
{
    const int n = v->n, nz = v->a.rowptr[n];
    *j = (mk_csr){n, v->a.rowptr, v->a.col, malloc((size_t)(nz ? nz : 1) * sizeof(double))};
    if (!j->val) return -1;
    memcpy(j->val, v->a.val, (size_t)nz * sizeof(double));
    if (!u) return 0;
    for (int i = 0; i < n; i++) {
        double g;
        mk_vrd_f_(v, i, u[i], &g);
        for (int q = v->a.rowptr[i]; q < v->a.rowptr[i + 1]; q++)
#if defined(MK_MUTATE) && MK_MUTATE == 4044
            if (v->a.col[q] == i) j->val[q] += g; /* planted fault: the uptake's derivative with the wrong sign */
#else
            if (v->a.col[q] == i) j->val[q] -= g;
#endif
    }
    return 0;
}

/* Steady state for a constant outside value: Newton on A u - uout w - F(u) = 0 from the guess in u, each step by CG
   with an AMG V-cycle of the first Jacobian, to relative residual 1e-11, and halved until the residual's 2-norm falls
   (the full step can cycle across the uptake's kink at u = 0). Stops when the largest full step is under tol times
   the largest |u| (tol > 0, e.g. 1e-12); with no source and uout w = 0 the answer u = 0 is set with no step. 0 converged, 1 not within maxit steps (u holds the last iterate), -1
   bad argument, no memory, failed linear solve or a nonfinite iterate. A singular A (no exchange, no first-order
   loss) has no unique steady state unless the uptake makes the Jacobian definite. */
static inline int mk_vrd_steady(const mk_vrd *v, double uout, double *u, double tol, int maxit, int *iters)
{
    if (iters) *iters = 0;
    if (!v || !v->a.rowptr || !u || !isfinite(uout) || !(tol > 0) || maxit < 1) return -1;
    const int n = v->n;
    double *r = malloc((size_t)n * 4 * sizeof *r), *d = r ? r + n : NULL, *ut = r ? r + 2 * (size_t)n : NULL,
           *rt = r ? r + 3 * (size_t)n : NULL;
    mk_csr j = {0}, j0 = {0};
    mk_amg g = {0};
    int rc = -1, built = 0;
    if (!r) goto done;
    double z = 0; /* zero data: the relative stop below cannot be met as u tends to 0 */
    for (int i = 0; i < n; i++) z = fmax(z, fabs(uout * v->w[i] + mk_vrd_f_(v, i, 0, NULL)));
    if (z == 0) {
        for (int i = 0; i < n; i++) u[i] = 0;
        rc = 0;
        goto done;
    }
    if (mk_vrd_jac_(v, u, &j0) || mk_amg_build(&g, &j0, NULL, n, NULL, 1, NULL, NULL)) goto done;
    built = 1;
    for (int it = 1; it <= maxit; it++) {
        if (iters) *iters = it;
        free(j.val);
        j = (mk_csr){0};
        if (mk_vrd_jac_(v, u, &j)) goto done;
        mk_csr_matvec(&v->a, u, r);
        double rmax = 0;
        for (int i = 0; i < n; i++) {
            r[i] = uout * v->w[i] + mk_vrd_f_(v, i, u[i], NULL) - r[i];
            d[i] = 0;
            rmax = fmax(rmax, fabs(r[i]));
        }
        if (!isfinite(rmax)) goto done;
        if (rmax == 0) { rc = 0; goto done; }
        int k;
        double rel;
        if (mk_cg_pc(&j, r, d, mk_amg_pc, &g, 1e-11, 10 * n + 100, &k, &rel) < 0) goto done;
        double dmax = 0, umax = 0, r0 = 0;
        for (int i = 0; i < n; i++) {
            dmax = fmax(dmax, fabs(d[i]));
            umax = fmax(umax, fabs(u[i] + d[i]));
            r0 += r[i] * r[i];
        }
        if (!isfinite(umax)) goto done;
        double al = 1;
        if (dmax > tol * umax)
            for (int ls = 0; ls < 40; ls++, al *= 0.5) {
                double r1 = 0;
                for (int i = 0; i < n; i++) ut[i] = u[i] + al * d[i];
                mk_csr_matvec(&v->a, ut, rt);
                for (int i = 0; i < n; i++) {
                    const double q = uout * v->w[i] + mk_vrd_f_(v, i, ut[i], NULL) - rt[i];
                    r1 += q * q;
                }
                if (r1 <= (1 - 1e-4 * al) * r0) break;
            }
        for (int i = 0; i < n; i++) u[i] += al * d[i];
        if (dmax <= tol * umax) { rc = 0; goto done; }
    }
    rc = 1;
done:
    if (built) mk_amg_free(&g);
    free(j.val); free(j0.val); free(r);
    return rc;
}

/* The k smallest decay rates lambda (ascending, 1/time) of (A - F'(ulin)) z = lambda M z, ulin NULL for A alone,
   by mk_speig with an AMG V-cycle of that operator; z in vec[n k] (M-orthonormal; NULL to drop them). tol bounds the
   relative residual (e.g. 1e-10). The slowest time constant is 1/lambda[0]. Returns mk_speig's status (0 converged, 1
   iteration limit) or -1. */
static inline int mk_vrd_modes(const mk_vrd *v, const double *ulin, int k, double *lambda, double *vec, double tol,
                               int *iters, double *resid)
{
    if (!v || !v->a.rowptr || k < 1 || k > v->n || !lambda) return -1;
    const int n = v->n, block = k + 3 < n ? k + 3 : n;
    mk_csr j = {0};
    mk_amg g = {0};
    double *z = vec ? vec : malloc((size_t)n * k * sizeof *z);
    int rc = -1;
#if defined(MK_MUTATE) && MK_MUTATE == 4057
    ulin = NULL; /* planted fault: the uptake's linearization dropped */
#endif
    if (!z || mk_vrd_jac_(v, ulin, &j)) goto done;
    if (mk_amg_build(&g, &j, NULL, n, NULL, 1, NULL, NULL)) goto done;
    rc = mk_speig(&j, &v->m, k, block, 1, mk_amg_pc, &g, tol, 4000, lambda, z, iters, resid);
    mk_amg_free(&g);
done:
    free(j.val);
    if (!vec) free(z);
    return rc;
}

typedef double (*mk_vrd_outside)(double t, void *ctx);
typedef struct {
    const mk_vrd *v;
    mk_vrd_outside uout;
    void *uctx;
    double u0, g1, g2;
    mk_csr s1, s2;
    mk_amg a1, a2;
    double *y, *r, *d, *mr;
    int fail;
} mk_vrd_run_;

static inline double mk_vrd_uout_(const mk_vrd_run_ *c, double t)
{
#if defined(MK_MUTATE) && MK_MUTATE == 4056
    t = 0; /* planted fault: the outside value frozen at time zero */
#endif
    return c->uout ? c->uout(t, c->uctx) : c->u0;
}

/* explicit part: M^-1 (uout(t) w + F(u)), the mass solve from the last answer */
static inline void mk_vrd_rhs_(double t, const double *u, double *out, void *ctx)
{
    mk_vrd_run_ *c = ctx;
    const mk_vrd *v = c->v;
    const int n = v->n;
    const double uo = mk_vrd_uout_(c, t);
    if (!isfinite(uo)) { /* refuse the step: uo * w would be NaN at every unknown */
        c->fail = 1;
        for (int i = 0; i < n; i++) out[i] = (double)NAN;
        return;
    }
    mk_csr_matvec(&v->m, c->y, c->r);
    double rmax = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 4049
    for (int i = 0; i < n; i++) out[i] = uo * v->w[i] + mk_vrd_f_(v, i, u[i], NULL); /* planted fault: no mass solve */
    return;
#endif
    for (int i = 0; i < n; i++) {
        c->r[i] = uo * v->w[i] + mk_vrd_f_(v, i, u[i], NULL) - c->r[i];
        c->d[i] = 0;
        rmax = fmax(rmax, fabs(c->r[i]));
    }
    if (rmax > 0) {
        int k;
        double rel;
        if (mk_cg(&v->m, c->r, c->d, MK_PC_JACOBI, 1e-12, 10 * n + 100, &k, &rel) < 0) c->fail = 1;
        for (int i = 0; i < n; i++) c->y[i] += c->d[i];
    }
    for (int i = 0; i < n; i++) out[i] = c->fail ? (double)NAN : c->y[i];
}

/* (M + gamma A) x = M rhs, solved for the change from x's starting value */
static inline int mk_vrd_solve_(double t, double gamma, const double *rhs, double *x, void *ctx)
{
    (void)t;
    mk_vrd_run_ *c = ctx;
    const int n = c->v->n;
    const mk_csr *s = gamma == c->g1 ? &c->s1 : gamma == c->g2 ? &c->s2 : NULL;
    mk_amg *g = gamma == c->g1 ? &c->a1 : &c->a2;
    if (!s) return -1;
    mk_csr_matvec(&c->v->m, rhs, c->mr);
    mk_csr_matvec(s, x, c->r);
    double rmax = 0;
    for (int i = 0; i < n; i++) c->r[i] = c->mr[i] - c->r[i], c->d[i] = 0, rmax = fmax(rmax, fabs(c->r[i]));
    if (rmax == 0) return 0;
    int k;
    double rel;
    const int rc = mk_cg_pc(s, c->r, c->d, mk_amg_pc, g, 1e-10, 10 * n + 100, &k, &rel);
    if (rc) return rc;
    for (int i = 0; i < n; i++) x[i] += c->d[i];
    return 0;
}

static inline int mk_vrd_shift_(const mk_vrd *v, double gamma, mk_csr *s)
{
    const long na = v->a.rowptr[v->n], nm = v->m.rowptr[v->n], nz = na + nm;
    int *ij = malloc((size_t)nz * 2 * sizeof *ij);
    double *x = malloc((size_t)nz * sizeof *x);
    int rc = -1;
    if (!ij || !x) goto done;
    long q = 0;
    for (int i = 0; i < v->n; i++) {
        for (int p = v->a.rowptr[i]; p < v->a.rowptr[i + 1]; p++) ij[q] = i, ij[nz + q] = v->a.col[p], x[q++] = gamma * v->a.val[p];
        for (int p = v->m.rowptr[i]; p < v->m.rowptr[i + 1]; p++) ij[q] = i, ij[nz + q] = v->m.col[p], x[q++] = v->m.val[p];
    }
    rc = mk_csr_from_triplets(s, v->n, nz, ij, ij + nz, x);
done:
    free(ij); free(x);
    return rc;
}

/* nsteps steps of size h from t0 (order 2: SBDF1 then SBDF2) on u[n]; uout(t, ctx) the outside value, or NULL for
   the constant uout0. Optional mean[nsteps + 1] and flux[nsteps + 1] get the volume mean and the outward flux at each
   time, the start included. 0, or -1 for a bad argument, no memory, or a refused step (a nonfinite outside value or a
   failed solve; u then holds the last accepted state and the series stop there). */
static inline int mk_vrd_run(const mk_vrd *v, mk_vrd_outside uout, void *ctx, double uout0, double t0, double h,
                             int nsteps, double *u, double *mean, double *flux)
{
    if (!v || !v->a.rowptr || !u || nsteps < 0 || !(h > 0) || !isfinite(h) || !isfinite(t0) || (!uout && !isfinite(uout0)))
        return -1;
    const int n = v->n;
    mk_vrd_run_ c = {.v = v, .uout = uout, .uctx = ctx, .u0 = uout0, .g1 = h, .g2 = (2.0 / 3.0) * h};
    const size_t nw = mk_sbdf_work(n, 2);
    double *mem = calloc((size_t)n * 4 + nw, sizeof *mem);
    int rc = -1, b1 = 0, b2 = 0;
    if (!mem) return -1;
    c.y = mem, c.r = mem + n, c.d = mem + 2 * (size_t)n, c.mr = mem + 3 * (size_t)n;
    if (mk_vrd_shift_(v, c.g1, &c.s1) || mk_vrd_shift_(v, c.g2, &c.s2)) goto done;
    if (mk_amg_build(&c.a1, &c.s1, NULL, n, NULL, 1, NULL, NULL)) goto done;
    b1 = 1;
    if (mk_amg_build(&c.a2, &c.s2, NULL, n, NULL, 1, NULL, NULL)) goto done;
    b2 = 1;
    mk_sbdf_state s;
    if (mk_sbdf_init(&s, n, 2, t0, h, mem + 4 * (size_t)n, nw)) goto done;
    if (mean) mean[0] = mk_vrd_mean(v, u, -1);
    if (flux) flux[0] = mk_vrd_flux(v, u, mk_vrd_uout_(&c, t0));
    for (int k = 1; k <= nsteps; k++) {
        if (mk_sbdf_step(&s, mk_vrd_rhs_, mk_vrd_solve_, &c, u) || c.fail) goto done;
        if (mean) mean[k] = mk_vrd_mean(v, u, -1);
        if (flux) flux[k] = mk_vrd_flux(v, u, mk_vrd_uout_(&c, s.t));
    }
    rc = 0;
done:
    if (b1) mk_amg_free(&c.a1);
    if (b2) mk_amg_free(&c.a2);
    mk_csr_free(&c.s1); mk_csr_free(&c.s2);
    free(mem);
    return rc;
}

/* The slowest time constant from a run's approach to its steady mean: e_k = mean[k] - mean_ss, rho = e_(k+1)/e_k, and
   the rate of the linear system whose SBDF2 step gives rho, lambda h = 2/rho - 1/(2 rho^2) - 3/2 (exact for a linear
   system; the explicit uptake adds O(h^2)). Over the steps from k = 2 where |e| has fallen from 1e-2 to 1e-6 of its
   largest, *tau is the last 1/lambda and *spread the largest difference from it over the window's second half (the
   faster modes' and the rounding's share). 0, 1 for fewer than 4 usable steps (run longer), or -1. */
static inline int mk_vrd_tau_run(const double *mean, int nsteps, double h, double mean_ss, double *tau, double *spread)
{
    if (!mean || nsteps < 3 || !(h > 0) || !tau || !spread) return -1;
    double emax = 0;
    for (int k = 0; k <= nsteps; k++) emax = fmax(emax, fabs(mean[k] - mean_ss));
    if (!(emax > 0) || !isfinite(emax)) return -1;
    int first = -1, last = -1;
    for (int k = 2; k < nsteps; k++) {
        const double e0 = mean[k] - mean_ss, e1 = mean[k + 1] - mean_ss;
        if (fabs(e0) > 1e-2 * emax) continue;
        if (fabs(e1) < 1e-6 * emax || (e0 > 0) != (e1 > 0)) break;
        if (first < 0) first = k;
        last = k;
    }
    if (first < 0 || last - first < 3) return 1;
    double t_end = 0, sp = 0;
    for (int k = last; k >= first + (last - first) / 2; k--) {
        const double rho = (mean[k + 1] - mean_ss) / (mean[k] - mean_ss);
#if defined(MK_MUTATE) && MK_MUTATE == 4054
        const double lh = 1 / rho - 1; /* planted fault: implicit Euler's inversion */
#else
        const double lh = 2 / rho - 1 / (2 * rho * rho) - 1.5;
#endif
        const double tk = h / lh;
        if (k == last) t_end = tk;
        sp = fmax(sp, fabs(tk - t_end));
    }
    *tau = t_end, *spread = sp;
    return isfinite(t_end) && t_end > 0 ? 0 : -1;
}
#endif
