/* mathkit: the generalized winding number of a triangle mesh through mk_geom's tree, fast (Barill, Dickson, Schmidt,
   Levin and Jacobson 2018). Header only, C23.
   w(p) = (1 / 4 pi) times the sum of the triangles' solid angles at p (Van Oosterom and Strackee 1983; Jacobson, Kavan
   and Sorkine-Hornung 2013): 1 inside a closed outward surface, -1 inside an inward one, 0 outside, 2 where two closed
   surfaces overlap, and between those values near the holes of an open or broken mesh, so |w| > 1/2 is an inside test
   that needs no closed mesh.
   mk_wind_build gives each node of the tree (mk_bvh) the moments of its triangles about their centroid c (each
   triangle's centroid weighted by its area): the area vector N (the integral of the unit normal n over the area) and
   the integrals of d n and d d n, d = x - c, exact over every triangle (its centroid and second moment), kept as the
   symmetric traceless parts the kernel sees; also the node's area and a radius r, every point of its triangles within r
   of c. 24 doubles a node, built in O(nodes) from the children's moments. mk_wind_at walks the tree from the root: a
   node whose c is farther than beta r from p adds the second-order Taylor expansion of the solid-angle kernel about c,
   and a leaf nearer than that the exact solid angle of each of its triangles. beta, at least 1, is the accuracy: on
   the tests beta 2 (the paper's) leaves an error of at most about 6e-3 and 1e-3 on average, and each doubling of beta
   cuts it about 20 times; beta INFINITY is the exact sum, mk_winding_number bit for bit (on the scaled mesh and point,
   for a mesh taken scaled, below).
   With err not NULL, *err bounds the error of the expansions: a node at distance s from p adds its area times
   q^3 ((4 - 3 q) / (1 - q)^2 + 1 / (2 (1 - q))) / (4 pi s^2), q = r / s: the terms past the second order of the
   kernel's Legendre expansion, 1 / |x - y| = sum over m of |y|^m P_m(cos g) / |x|^(m+1) (g the angle between x and y),
   each with |grad (|y|^m P_m(cos g))| at most (m + 1/2) |y|^(m-1) (by Legendre's equation, P_m^2 + (1 - t^2) P_m'^2 /
   (m (m + 1)) grows with |t|, to 1 at t = +-1).
   The bound holds for any mesh in exact arithmetic (rounding, about 1e-16 a term, is not in it); it is the worst case
   over the node's area, so it lies above the error met (300 to 700 times at beta 2 on the tests' closed and open
   meshes, more on soups).
   mk_wind_inside decides |w| > 1/2 by that bound: from beta 3 (MK_WIND_BETA_FIRST), while w +- err holds 1/2 or -1/2
   it evaluates again with beta doubled, up to MK_WIND_BETA_MAX, and then exactly (at once when a walk has added a
   quarter as many terms as there are triangles), so its answer is the exact sum's except where that is within rounding
   of a half. mk_bvh_first_hit_many is a batch of mk_geom's first hits.
   The tree and its mesh are borrowed and must outlive the mk_wind unchanged. Coordinates must be finite and so must the
   moments, which grow as the fourth power of a node's size: mk_wind_build refuses a mesh more than about 1e76 across,
   any moment times the kernel's factors (up to 45) not 8 times under DBL_MAX (a triangle 2.5e77 across is refused).
   A mesh less than 2^-200 across (its root box's longest side) is taken times the power of 2 that makes it 1 to 2
   across (scale in the mk_wind; 1 for any other mesh), and so is each query's point, since its moments, solid angles
   and bound would underflow (unscaled, a square 2^-270 across would get a bound of 0 under an error of 1e-3, and a cube
   2^-370 across would read outside everywhere): the answers are those of the scaled mesh at the scaled point. So the
   meshes taken run from the smallest to about 1e76 across. In the scaled mesh a node of radius under 2^-240 is never
   expanded, its triangles summed exactly, so a small part beside a large one keeps the bound. A mesh scaled by a power
   of 2 gives the same bits, the tree being the same (tested at 2^-30, 2^30 and 2^-370). The exact terms use the same displacement scaling as
   mk_winding_number, which scales only when all three displacements are past 2^300 or under 2^-300; the terms square
   distances, so at points within about 2^-511 of one corner of a triangle (in a mesh 1 across) they underflow: there the
   sum is not to rounding and the bound does not cover it (the unit cube at 2^-540 (0.3, 0.2, 0.5): 2.34 for 1). A triangle of zero area adds 0, as in mk_winding_number.
   A query adds its terms in the tree's depth-first order, so its bits depend only on the tree and p. The batches run
   on OpenMP threads when the caller builds with -fopenmp (mk_par.h), each answer the single call's bit for bit.
   Stable: calls and results do not change between releases. */
#ifndef MK_WIND_H
#define MK_WIND_H
#include "mk_geom.h"
#include "mk_par.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* mk_wind_inside's first beta (on the tests, 3 decides every point of closed meshes, 2 under a tenth of them) and its
   last before the exact sum (MADE UP: chosen, not measured) */
#define MK_WIND_BETA_FIRST 3.0
#define MK_WIND_BETA_MAX 64.0
enum { MK_WIND_NODE = 24 };   /* doubles a node */

typedef struct {
    const mk_bvh *B; /* the tree, borrowed */
    double *c;       /* MK_WIND_NODE doubles a node, in the tree's node order (malloc'd: mk_wind_free) */
    double scale;    /* the power of 2 the mesh and each query's point are taken times: 1 unless the mesh is under
                        2^-200 across */
} mk_wind;
/* A node's doubles: 0-2 c, 3 r, 4 the area, 5-7 N, 8-13 the first moment's part (xx yy zz xy xz yz), 14-23 the second
   moment's (xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz), with the kernel's factors and multiplicities folded in; lengths
   are the scaled mesh's. */

static inline void mk_wind_free(mk_wind *W)
{
    free(W->c);
    W->c = NULL, W->B = NULL, W->scale = 1;
}

/* the solid angle of triangle abc at p (Van Oosterom and Strackee 1983), each term as mk_winding_number forms it, 0 for
   a triangle of zero area as there */
static inline double mk_wind_tri_(const double *a, const double *b, const double *c, const double *p)
{
    double A[3], Bv[3], C[3];
#if defined(MK_MUTATE) && MK_MUTATE == 1171
    for (int k = 0; k < 3; k++) A[k] = a[k] - p[k], Bv[k] = b[k] - p[k], C[k] = c[k] - p[k];
#else
    mk_solid_angle_vectors_(a, b, c, p, A, Bv, C);
#endif
    const double la = sqrt(A[0] * A[0] + A[1] * A[1] + A[2] * A[2]), lb = sqrt(Bv[0] * Bv[0] + Bv[1] * Bv[1] + Bv[2] * Bv[2]), lc = sqrt(C[0] * C[0] + C[1] * C[1] + C[2] * C[2]);
    const double num = A[0] * (Bv[1] * C[2] - Bv[2] * C[1]) - A[1] * (Bv[0] * C[2] - Bv[2] * C[0]) + A[2] * (Bv[0] * C[1] - Bv[1] * C[0]);
    const double den = la * lb * lc + (A[0] * Bv[0] + A[1] * Bv[1] + A[2] * Bv[2]) * lc + (Bv[0] * C[0] + Bv[1] * C[1] + Bv[2] * C[2]) * la + (C[0] * A[0] + C[1] * A[1] + C[2] * A[2]) * lb;
#if !(defined(MK_MUTATE) && MK_MUTATE == 995) /* 995: the leaves' zero-area triangles summed as any other */
    if (fabs(num) <= 0x1p-48 * (la * lb * lc) + 0x1p-1000 && mk_tri_flat_(a, b, c)) return 0;
#endif
    return 2 * atan2(num, den);
}
/* triangle t's corners times the mesh's scale */
static inline void mk_wind_corners_(const mk_bvh *B, int t, double sc, double *a, double *b, double *c)
{
    const double *x = mk_bvh_v_(B, t, 0), *y = mk_bvh_v_(B, t, 1), *z = mk_bvh_v_(B, t, 2);
    for (int k = 0; k < 3; k++) a[k] = sc * x[k], b[k] = sc * y[k], c[k] = sc * z[k];
}
/* a query's point times the mesh's scale; a coordinate that this takes past the doubles' range is DBL_MAX (the point
   is then more than 2^1000 times the mesh's size away, where every node is far and adds 0, as a far point does
   unscaled) */
static inline void mk_wind_pt_(const mk_wind *W, const double *p, double *q)
{
    for (int k = 0; k < 3; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 993
        q[k] = p[k], (void)W; /* 993: the point not scaled with the mesh */
#else
        q[k] = W->scale * p[k];
#endif
        if (isinf(q[k]) && isfinite(p[k])) q[k] = copysign(DBL_MAX, p[k]);
    }
}
/* the exact sum at q (a scaled point): mk_winding_number on the mesh, or on the scaled mesh in the same order */
static inline double mk_wind_exact_(const mk_wind *W, const double *q)
{
    const mk_bvh *B = W->B;
    if (W->scale == 1) return mk_winding_number(B->V, B->T, B->nt, q);
    double s = 0;
    for (int t = 0; t < B->nt; t++) {
        double a[3], b[3], c[3];
#if defined(MK_MUTATE) && MK_MUTATE == 994
        mk_wind_corners_(B, t, 1, a, b, c); /* planted fault 994: the corners unscaled against a scaled point */
#else
        mk_wind_corners_(B, t, W->scale, a, b, c);
#endif
        s += mk_wind_tri_(a, b, c, q);
    }
    return s / (4 * 3.14159265358979323846);
}

/* the 10 index triples of a symmetric 3-tensor and the 6 pairs of a symmetric 3 x 3, in the order kept */
static const unsigned char mk_wind_i3_[10][3] = {{0, 0, 0}, {0, 0, 1}, {0, 0, 2}, {0, 1, 1}, {0, 1, 2}, {0, 2, 2}, {1, 1, 1}, {1, 1, 2}, {1, 2, 2}, {2, 2, 2}};
static const unsigned char mk_wind_i2_[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
/* S += the symmetric part of e N^T */
static inline void mk_wind_addS_(double *S, const double *e, const double *N)
{
    for (int m = 0; m < 6; m++) {
        const int a = mk_wind_i2_[m][0], b = mk_wind_i2_[m][1];
        S[m] += 0.5 * (e[a] * N[b] + e[b] * N[a]);
    }
}
/* H += the symmetric part of X (x) N, X a symmetric 3 x 3 in full */
static inline void mk_wind_addH_(double *H, const double *X, const double *N)
{
    for (int m = 0; m < 10; m++) {
        const int a = mk_wind_i3_[m][0], b = mk_wind_i3_[m][1], c = mk_wind_i3_[m][2];
        H[m] += (X[3 * a + b] * N[c] + X[3 * b + c] * N[a] + X[3 * c + a] * N[b]) / 3;
    }
}
/* H += twice the symmetric part of dl (x) S, S kept as 6 */
static inline void mk_wind_addDS_(double *H, const double *dl, const double *S)
{
    double X[9];
    for (int m = 0; m < 6; m++) X[3 * mk_wind_i2_[m][0] + mk_wind_i2_[m][1]] = X[3 * mk_wind_i2_[m][1] + mk_wind_i2_[m][0]] = S[m];
    for (int m = 0; m < 10; m++) {
        const int a = mk_wind_i3_[m][0], b = mk_wind_i3_[m][1], c = mk_wind_i3_[m][2];
        H[m] += 2 * (dl[a] * X[3 * b + c] + dl[b] * X[3 * c + a] + dl[c] * X[3 * a + b]) / 3;
    }
}
/* triangle t's area vector (half the cross product of two edges), centroid and area, its corners times sc */
static inline void mk_wind_tri_mom_(const mk_bvh *B, int t, double sc, double *Nt, double *ct, double *at)
{
    double a[3], b[3], c[3];
    mk_wind_corners_(B, t, sc, a, b, c);
    const double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
    Nt[0] = 0.5 * (u[1] * v[2] - u[2] * v[1]), Nt[1] = 0.5 * (u[2] * v[0] - u[0] * v[2]), Nt[2] = 0.5 * (u[0] * v[1] - u[1] * v[0]);
    *at = sqrt(Nt[0] * Nt[0] + Nt[1] * Nt[1] + Nt[2] * Nt[2]);
    for (int q = 0; q < 3; q++) ct[q] = (a[q] + b[q] + c[q]) / 3;
}
/* a leaf's moments into o (zeroed): two passes over its triangles, the centroid first; corners times sc */
static inline void mk_wind_leaf_(const mk_bvh *B, const mk_bvh_node *nd, double sc, double *o)
{
    double A = 0, cen[3] = {0, 0, 0}, r2 = 0;
    for (int i = nd->first; i < nd->first + nd->count; i++) {
        double Nt[3], ct[3], at;
        mk_wind_tri_mom_(B, B->tri[i], sc, Nt, ct, &at);
        for (int q = 0; q < 3; q++) o[5 + q] += Nt[q], cen[q] += at * ct[q];
        A += at;
    }
    for (int q = 0; q < 3; q++) cen[q] = A > 0 ? cen[q] / A : 0.5 * (sc * nd->box.lo[q] + sc * nd->box.hi[q]);
    for (int i = nd->first; i < nd->first + nd->count; i++) {
        const int t = B->tri[i];
        double Nt[3], ct[3], at, e[3], X[9], x[3][3];
        mk_wind_tri_mom_(B, t, sc, Nt, ct, &at);
        mk_wind_corners_(B, t, sc, x[0], x[1], x[2]);
        for (int q = 0; q < 3; q++) e[q] = ct[q] - cen[q];
        for (int j = 0; j < 3; j++)
            r2 = fmax(r2, (x[j][0] - cen[0]) * (x[j][0] - cen[0]) + (x[j][1] - cen[1]) * (x[j][1] - cen[1]) + (x[j][2] - cen[2]) * (x[j][2] - cen[2]));
        mk_wind_addS_(o + 8, e, Nt);
        for (int p = 0; p < 3; p++) /* the triangle's second moment about cen over its area: e e^T + its covariance */
            for (int q = 0; q < 3; q++) {
                double cv = 0;
                for (int j = 0; j < 3; j++) cv += (x[j][p] - ct[p]) * (x[j][q] - ct[q]);
#if defined(MK_MUTATE) && MK_MUTATE == 895
                X[3 * p + q] = e[p] * e[q] + 0 * cv; /* 895: each triangle a point at its centroid */
#else
                X[3 * p + q] = e[p] * e[q] + cv / 12;
#endif
            }
        mk_wind_addH_(o + 14, X, Nt);
    }
    for (int q = 0; q < 3; q++) o[q] = cen[q];
    o[3] = sqrt(r2), o[4] = A;
}
/* an inner node's moments into o (zeroed): its children's, moved to its own centroid; its box times sc */
static inline void mk_wind_inner_(const mk_bvh_node *nd, const double *L, const double *R, double sc, double *o)
{
    const double A = L[4] + R[4];
    double cen[3], rc = 0, rb = 0;
    for (int q = 0; q < 3; q++) cen[q] = A > 0 ? (L[4] * L[q] + R[4] * R[q]) / A : 0.5 * (sc * nd->box.lo[q] + sc * nd->box.hi[q]);
    for (int s = 0; s < 2; s++) {
        const double *ch = s ? R : L;
        double dl[3], X[9];
        for (int q = 0; q < 3; q++) dl[q] = ch[q] - cen[q], o[5 + q] += ch[5 + q];
#if defined(MK_MUTATE) && MK_MUTATE == 892
        rc = fmax(rc, ch[3]); /* 892: the children's spheres taken as if centred on the parent's centroid */
#else
        rc = fmax(rc, sqrt(dl[0] * dl[0] + dl[1] * dl[1] + dl[2] * dl[2]) + ch[3]);
#endif
        for (int m = 0; m < 16; m++) o[8 + m] += ch[8 + m];
#if !(defined(MK_MUTATE) && MK_MUTATE == 893) /* 893: the first moment not moved */
        mk_wind_addS_(o + 8, dl, ch + 5);
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 894) /* 894: the second moment moved without the first's part */
        mk_wind_addDS_(o + 14, dl, ch + 8);
#endif
        for (int p = 0; p < 3; p++)
            for (int q = 0; q < 3; q++) X[3 * p + q] = dl[p] * dl[q];
        mk_wind_addH_(o + 14, X, ch + 5);
    }
    for (int q = 0; q < 3; q++) {
        const double e = fmax(cen[q] - sc * nd->box.lo[q], sc * nd->box.hi[q] - cen[q]);
        rb += e * e;
    }
    for (int q = 0; q < 3; q++) o[q] = cen[q];
    o[3] = fmin(rc, sqrt(rb)), o[4] = A; /* both bound the node's points: the children's spheres, the box's far corner */
}
/* the kernel sees only the traceless parts: they replace the moments, with the terms' factors and multiplicities */
static inline void mk_wind_fold_(double *o)
{
    double *S = o + 8, *H = o + 14;
#if defined(MK_MUTATE) && MK_MUTATE == 891
    const double tr = 0, t0 = 0, t1 = 0, t2 = 0; /* 891: the traces kept */
#else
    const double tr = (S[0] + S[1] + S[2]) / 3, t0 = H[0] + H[3] + H[5], t1 = H[1] + H[6] + H[8], t2 = H[2] + H[7] + H[9];
#endif
    S[0] = -3 * (S[0] - tr), S[1] = -3 * (S[1] - tr), S[2] = -3 * (S[2] - tr), S[3] *= -6, S[4] *= -6, S[5] *= -6;
    const double Hp[10] = {H[0] - 0.6 * t0, H[1] - t1 / 5, H[2] - t2 / 5, H[3] - t0 / 5, H[4], H[5] - t0 / 5, H[6] - 0.6 * t1, H[7] - t2 / 5, H[8] - t1 / 5, H[9] - 0.6 * t2};
    static const double mult[10] = {1, 3, 3, 3, 6, 3, 1, 3, 3, 1};
    for (int m = 0; m < 10; m++) H[m] = 7.5 * mult[m] * Hp[m];
}

/* Builds the moments of every node of B, of the mesh times W->scale: 1, or for a mesh under 2^-200 across the power of
   2 that makes its root box's longest side 1 to 2 (to 2^1023 at most). Returns 0, or -1 (B NULL, a coordinate not
   finite or whose moments overflow, the kernel's factors included, no memory) with W empty, which the queries read as
   no mesh. A tree with no triangle gives an empty W and 0. */
static inline int mk_wind_build(mk_wind *W, const mk_bvh *B)
{
    W->B = NULL, W->c = NULL, W->scale = 1;
    if (!B) return -1;
    W->B = B;
    if (!B->nt) return 0;
    const int nn = B->nnode;
    double e = 0, sc = 1; /* the longest side; a NaN or infinite one leaves the scale 1, and the moments refuse it */
    for (int q = 0; q < 3; q++) e = fmax(e, B->node[0].box.hi[q] - B->node[0].box.lo[q]);
#if !(defined(MK_MUTATE) && MK_MUTATE == 992) /* 992: no mesh scaled */
    if (e > 0 && e < 0x1p-200) sc = ldexp(1, -ilogb(e) < 1023 ? -ilogb(e) : 1023);
#endif
    double *c = malloc(sizeof(double) * MK_WIND_NODE * (size_t)nn);
    if (!c) { W->B = NULL; return -1; }
    int bad = 0;
    for (int k = nn - 1; k >= 0; k--) { /* a node's children come after it in B->node */
        const mk_bvh_node *nd = &B->node[k];
        double *o = c + MK_WIND_NODE * (size_t)k;
        memset(o, 0, sizeof(double) * MK_WIND_NODE);
        if (nd->count) mk_wind_leaf_(B, nd, sc, o);
        else mk_wind_inner_(nd, c + MK_WIND_NODE * (size_t)nd->first, c + MK_WIND_NODE * (size_t)(nd->first + 1), sc, o);
        for (int m = 0; m < MK_WIND_NODE; m++) bad |= !isfinite(o[m]);
    }
    if (bad) { free(c), W->B = NULL; return -1; }
    for (int k = 0; k < nn; k++) mk_wind_fold_(c + MK_WIND_NODE * (size_t)k);
    /* the folded moments too: the kernel's factors (up to 45) can take a finite moment past DBL_MAX, and the walk adds
       up to 5 of them, so each must stay 8 times under it */
#if !(defined(MK_MUTATE) && MK_MUTATE == 998) /* 998: the folded moments not checked */
    for (size_t m = 0; m < MK_WIND_NODE * (size_t)nn; m++) bad |= !isfinite(8 * c[m]);
#endif
    if (bad) { free(c), W->B = NULL; return -1; }
    W->c = c, W->scale = sc;
    return 0;
}

/* a far node's expansion at p in solid angle, (x, y, z) = c - p, r2 its square; *bnd its error bound when bnd is not
   NULL. Evaluated on the unit vector, so a far p cannot overflow. */
static inline double mk_wind_far_(const double *o, double x, double y, double z, double r2, double *bnd)
{
    const double s = sqrt(r2), i1 = 1 / s, ux = x * i1, uy = y * i1, uz = z * i1, *h = o + 14;
    const double xx = ux * ux, yy = uy * uy, zz = uz * uz, xy = ux * uy, xz = ux * uz, yz = uy * uz;
    const double cb = ux * (h[0] * xx + h[1] * xy + h[2] * xz + h[3] * yy + h[4] * yz + h[5] * zz) + uy * (h[6] * yy + h[7] * yz + h[8] * zz) + h[9] * zz * uz;
#if defined(MK_MUTATE) && MK_MUTATE == 890
    const double q = i1 * cb; /* 890: the first-order term left out */
#else
    const double q = o[8] * xx + o[9] * yy + o[10] * zz + o[11] * xy + o[12] * xz + o[13] * yz + i1 * cb;
#endif
    if (bnd) { /* area q^3 ((4 - 3 q) / (1 - q)^2 + 1 / (2 (1 - q))) / s^2, q = r / s: the remainder's Legendre terms */
        const double qr = o[3] * i1, u = 1 - qr;
#if defined(MK_MUTATE) && MK_MUTATE == 896
        *bnd = o[4] * qr * qr * qr * ((4 - 3 * qr) / (u * u) + 0.5 / u) * i1; /* 896: a length short */
#else
        /* q rounded to 1 (beta 1, p on the sphere): no bound; no area: no error */
        *bnd = !(o[4] > 0) ? 0 : qr < 1 ? o[4] * qr * qr * qr * ((4 - 3 * qr) / (u * u) + 0.5 / u) * (i1 * i1) : (double)INFINITY;
#endif
    }
    return (o[5] * ux + o[6] * uy + o[7] * uz + i1 * q) * i1 * i1;
}

/* the walk of mk_wind_at for a W with triangles and beta >= 1 at p, a point times the scale: *err as there (when err is
   not NULL), *terms the expansions and solid angles it added */
static inline double mk_wind_walk_(const mk_wind *W, const double *p, double beta, double *err, long *terms)
{
    const mk_bvh *B = W->B;
    const double b2 = beta * beta;
    int st[MK_BVH_STACK], sp = 0;
    long nterm = 0;
    double s = 0, e = 0;
    st[sp++] = 0;
    while (sp) {
        const int k = st[--sp];
        const double *o = W->c + MK_WIND_NODE * (size_t)k;
        const double x = o[0] - p[0], y = o[1] - p[1], z = o[2] - p[2], r2 = x * x + y * y + z * z;
        /* far; r 0 (a point): always, and its N is 0; r under 2^-240 never: a part that small beside the rest of the
           (scaled) mesh has areas and moments that underflow, so its triangles are summed exactly */
#if defined(MK_MUTATE) && MK_MUTATE == 996
        if (r2 > b2 * (o[3] * o[3])) { /* 996: a node of any size taken by its expansion */
#else
        if (r2 > b2 * (o[3] * o[3]) && !(o[3] > 0 && o[3] < 0x1p-240)) {
#endif
            double bk = 0;
            s += mk_wind_far_(o, x, y, z, r2, err ? &bk : NULL);
            e += bk, nterm++;
            continue;
        }
        const mk_bvh_node *nd = &B->node[k];
        if (nd->count) {
#if defined(MK_MUTATE) && MK_MUTATE == 897
            for (int i = nd->first; i < nd->first + nd->count - (nd->count > 1); i++) { /* 897: a leaf's last triangle left out */
#else
            for (int i = nd->first; i < nd->first + nd->count; i++) {
#endif
                double a[3], b[3], c[3];
                mk_wind_corners_(B, B->tri[i], W->scale, a, b, c);
                s += mk_wind_tri_(a, b, c, p);
            }
            nterm += nd->count;
        } else if (sp + 2 <= MK_BVH_STACK) st[sp++] = nd->first + 1, st[sp++] = nd->first;
    }
    if (err) *err = e / (4 * 3.14159265358979323846);
    *terms = nterm;
    return s / (4 * 3.14159265358979323846);
}
/* The winding number of W's mesh at p, every node farther than beta r taken by its expansion: beta >= 1, INFINITY for
   the exact sum. With err not NULL, *err bounds the expansions' error (above). NaN (and *err NaN) for beta below 1 or
   NaN; 0 (and *err 0) for an empty W. */
static inline double mk_wind_at(const mk_wind *W, const double *p, double beta, double *err)
{
    if (!(beta >= 1)) {
        if (err) *err = (double)NAN;
        return (double)NAN;
    }
    if (err) *err = 0;
    if (!W->c || !W->B || !W->B->nt) return 0;
    double q[3];
    mk_wind_pt_(W, p, q);
    if (isinf(beta)) return mk_wind_exact_(W, q); /* no walk costs less */
    long terms;
    return mk_wind_walk_(W, q, beta, err, &terms);
}

/* 1 if |w(p)| > 1/2 as the exact sum decides it, else 0 (and 0 for an empty W): w at MK_WIND_BETA_FIRST, then at twice
   that, and so on while w +- err holds 1/2 or -1/2, up to MK_WIND_BETA_MAX, then the exact sum; also the exact sum as
   soon as a walk adds a quarter as many terms as the mesh has triangles (the next would cost about as much) */
static inline int mk_wind_inside(const mk_wind *W, const double *p)
{
    if (!W->c || !W->B || !W->B->nt) return 0;
    double q[3];
    mk_wind_pt_(W, p, q);
    for (double b = MK_WIND_BETA_FIRST; b <= MK_WIND_BETA_MAX; b *= 2) {
        double e;
        long terms;
        const double w = fabs(mk_wind_walk_(W, q, b, &e, &terms));
#if defined(MK_MUTATE) && MK_MUTATE == 899
        return w > 0.5; /* 899: the first estimate decides */
#endif
        if (w - e > 0.5) return 1;
        if (w + e < 0.5) return 0;
        if (4 * terms >= W->B->nt) break;
    }
    return fabs(mk_wind_exact_(W, q)) > 0.5;
}

/* the serial forms on points [i0, i1) */
static inline void mk_wind_blk_(const mk_wind *W, const double *P, double beta, double *w, double *err, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double e;
        w[i] = mk_wind_at(W, P + 3 * i, beta, err ? &e : NULL);
        if (err) err[i] = e;
    }
}
static inline void mk_wind_inside_blk_(const mk_wind *W, const double *P, int *in, long i0, long i1)
{
    for (long i = i0; i < i1; i++) in[i] = mk_wind_inside(W, P + 3 * i);
}
/* for n points P[3 n]: w[i] = mk_wind_at(W, P + 3 i, beta, ...) and, when err is not NULL, err[i] its bound */
static inline void mk_wind_many(const mk_wind *W, const double *P, long n, double beta, double *w, double *err)
{
#if defined(MK_MUTATE) && MK_MUTATE == 898
    /* 898: points cut by the thread count, each piece's last point left out */
    MK_PAR_CUT_(n, i0, i1, mk_wind_blk_(W, P, beta, w, err, i0, i1));
#else
    const long nb = n > 0 ? (n + MK_GEOM_QBLK - 1) / MK_GEOM_QBLK : 0;
    MK_OMP_(omp parallel for schedule(dynamic, 1) if(nb > 1))
    for (long b = 0; b < nb; b++) mk_wind_blk_(W, P, beta, w, err, b * MK_GEOM_QBLK, (b + 1) * MK_GEOM_QBLK < n ? (b + 1) * MK_GEOM_QBLK : n);
#endif
}
/* in[i] = mk_wind_inside(W, P + 3 i) */
static inline void mk_wind_inside_many(const mk_wind *W, const double *P, long n, int *in)
{
    const long nb = n > 0 ? (n + MK_GEOM_QBLK - 1) / MK_GEOM_QBLK : 0;
    MK_OMP_(omp parallel for schedule(dynamic, 1) if(nb > 1))
    for (long b = 0; b < nb; b++) mk_wind_inside_blk_(W, P, in, b * MK_GEOM_QBLK, (b + 1) * MK_GEOM_QBLK < n ? (b + 1) * MK_GEOM_QBLK : n);
}

/* A batch of mk_geom's first hits, beside the other batches of tree queries */
static inline void mk_bvh_first_hit_blk_(const mk_bvh *B, const double *O, const double *D, double tmin, double tmax, int *tri, double *t, double *bary, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double th, b3[3];
        const int k = mk_bvh_first_hit(B, O + 3 * i, D + 3 * i, tmin, tmax, &th, b3);
        if (tri) tri[i] = k;
        if (k >= 0) {
            if (t) t[i] = th;
            if (bary) bary[3 * i] = b3[0], bary[3 * i + 1] = b3[1], bary[3 * i + 2] = b3[2];
        }
    }
}
/* for n rays O[3 i] + s D[3 i], s in (tmin, tmax): tri[i] = mk_bvh_first_hit(B, O + 3 i, D + 3 i, tmin, tmax, &t[i],
   bary + 3 i), with t[i] and bary[3 i] left as they were where there is no hit, as the single call leaves them; any of
   tri, t, bary may be NULL */
static inline void mk_bvh_first_hit_many(const mk_bvh *B, const double *O, const double *D, long n, double tmin, double tmax, int *tri, double *t, double *bary)
{
#if defined(MK_MUTATE) && MK_MUTATE == 898
    MK_PAR_CUT_(n, i0, i1, mk_bvh_first_hit_blk_(B, O, D, tmin, tmax, tri, t, bary, i0, i1)); /* 898, as in mk_wind_many */
#else
    const long nb = n > 0 ? (n + MK_GEOM_QBLK - 1) / MK_GEOM_QBLK : 0;
    MK_OMP_(omp parallel for schedule(dynamic, 1) if(nb > 1))
    for (long b = 0; b < nb; b++) mk_bvh_first_hit_blk_(B, O, D, tmin, tmax, tri, t, bary, b * MK_GEOM_QBLK, (b + 1) * MK_GEOM_QBLK < n ? (b + 1) * MK_GEOM_QBLK : n);
#endif
}
#endif
