/* mathkit: rigid and similarity registration of 3-D point sets. Header only, C23.
   - mk_reg_horn: the rotation R, translation t and, with MK_REG_SCALE, one scale s that carry paired points x_i onto
     y_i best in weighted least squares, min sum w_i |s R x_i + t - y_i|^2. The rotation is Horn's (1987) unit
     quaternion, the top eigenvector of a symmetric 4 x 4 made from the weighted cross-covariance of the centred sets,
     found by mk_sym_jacobi; without a scale this is Kabsch's problem, and the scale is Umeyama's (1991),
     s = sum w (y - cy).R (x - cx) / sum w |x - cx|^2, the least-squares one (so s = 0 when every y is one point). The
     result is always a rotation, never a reflection: for a set whose mirror image fits better it is the best rotation.
     Where the data leave the rotation free (all points on one line: a turn about the line; one point, or every y at
     one point: any turn), the 4 x 4's top eigenvalue is shared, and of the rotations that fit equally well the one
     nearest the identity is taken (the identity's projection on that eigenspace; where it has none, the largest
     projection of another axis quaternion), and mk_reg_info says how many degrees of freedom were left.
   - mk_icp: iterative closest points (Besl and McKay 1992). Each round moves the source points by the current
     transform, pairs each with its closest point on a triangle mesh (mk_geom's tree, mk_bvh_nearest_many), leaves out
     pairs maxd or more apart and, on request, the farthest share of the rest (trimming, Chetverikov et al. 2002), fits
     the step from the moved points to their partners by mk_reg_horn and composes it onto the transform (so a turn the
     pairs leave free stays as the guess had it). It stops when the RMS of the kept pairs changes by no more than rtol of
     itself, falls to rounding (2^-46 of the target's largest coordinate), or after maxit fits. A point cloud is a target
     too: a mesh whose triangle k is (k, k, k). With MK_ICP_PLANE each round instead solves the linearised
     point-to-plane problem (Chen and Medioni 1992) on the kept pairs, each pair's plane its triangle's, turning about
     the pairs' centre (rigid only; pairs on triangles without area are left out, so a point cloud gives MK_ICP_FEW).
     Point to point is a local method and slides slowly along a smooth surface; point to plane takes a few fits there.
   Points are flat arrays, point i at P[3 i + k]. Units are the caller's. Each call is serial except the closest-point
   queries, which run on OpenMP threads when the caller builds with -fopenmp and give the same bits at any thread count,
   so every result does. Returns 0 (mk_icp: its status, 0 to 2) or -1 for a bad argument, a non-finite coordinate or
   weight, no memory, or an eigen solve that did not converge. */
#ifndef MK_REG_H
#define MK_REG_H
#include "mk_geom.h"
#include "mk_linalg.h"
#include "mk_rng.h"
#include "mk_stats.h"
#include "mk_vec.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* a similarity p' = s R(r) p + t (s 1: a rigid motion); r is a unit quaternion (w, x, y, z) */
typedef struct { mk_quat r; mk_v3 t; double s; } mk_sim;
static inline mk_sim mk_sim_identity(void) { return (mk_sim){{1, 0, 0, 0}, {0, 0, 0}, 1}; }
static inline mk_v3 mk_sim_apply(mk_sim a, mk_v3 p) { return mk_v3_add(mk_v3_scale(mk_q_rotate(a.r, p), a.s), a.t); }
/* a after b; the product quaternion normalized */
static inline mk_sim mk_sim_compose(mk_sim a, mk_sim b)
{
    return (mk_sim){mk_q_norm(mk_q_mul(a.r, b.r)), mk_v3_add(mk_v3_scale(mk_q_rotate(a.r, b.t), a.s), a.t), a.s * b.s};
}
/* the inverse; s 0 has none (its scale and translation come back infinite or NaN) */
static inline mk_sim mk_sim_inv(mk_sim a)
{
    const mk_quat c = mk_q_conj(a.r);
    return (mk_sim){c, mk_v3_scale(mk_q_rotate(c, a.t), -1 / a.s), 1 / a.s};
}

enum { MK_REG_SCALE = 1, MK_ICP_PLANE = 2 };
/* eigenvalues of the 4 x 4 within this share of its largest |eigenvalue| of its top one count as tied with it, and the
   rotation is then free. The gap is about (h / L)^2 for points within h of a line of length L, and the turn about the
   line comes out to about 2^-53 / gap rad, so a tie at 1e-12 (h / L about 1e-6) is where that turn stops meaning
   anything. MADE UP. */
#define MK_REG_TIE 1e-12
/* where the rotation is free, the identity's projection on the tied eigenspace is taken while its length is over
   MK_REG_NEAR (the smallest turn that fits is then under pi - 2 MK_REG_NEAR rad); under it the turn is a half turn to
   within that, and the largest projection of (0, 1, 0, 0), (0, 0, 1, 0) or (0, 0, 0, 1) is taken instead. MADE UP. */
#define MK_REG_NEAR 1e-8

typedef struct {
    double rms; /* sqrt(sum w |s R x + t - y|^2 / sum w) */
    double gap; /* the 4 x 4's top two eigenvalues' difference over its largest |eigenvalue|: how firmly the data fix
                   the rotation (0 where they leave it free) */
    int free;   /* degrees of rotational freedom the data leave: 0, 1 (a turn about one line), 2 (a half turn about any of
                   a family of axes, as for a cube's corners fitted to their point reflection) or 3 (any turn) */
} mk_reg_info;

/* The best similarity T (rigid unless flags has MK_REG_SCALE) taking X[3 n] onto Y[3 n], weights w[n] (NULL: all 1;
   each finite and >= 0, some > 0). info may be NULL. 0, or -1 (T untouched) for n < 1, unknown flags, a coordinate or
   weight not finite, a negative weight, weights all 0, or a positive weight lost when scaled by the largest. */
static inline int mk_reg_horn(const double *X, const double *Y, const double *w, long n, int flags, mk_sim *T, mk_reg_info *info)
{
    if (!X || !Y || !T || n < 1 || (flags & ~MK_REG_SCALE)) return -1;
    double wmax = 0, xm = 0, ym = 0;
    for (long i = 0; i < n; i++) {
        for (int k = 0; k < 3; k++)
            if (!isfinite(X[3 * i + k]) || !isfinite(Y[3 * i + k])) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 537) /* planted fault: a negative weight taken */
        if (w && !(w[i] >= 0 && isfinite(w[i]))) return -1;
#else
        if (w && !isfinite(w[i])) return -1;
#endif
        if (w) wmax = fmax(wmax, fabs(w[i]));
        if (w && w[i] == 0) continue; /* a point of weight 0 takes no part, its size included */
        for (int k = 0; k < 3; k++) xm = fmax(xm, fabs(X[3 * i + k])), ym = fmax(ym, fabs(Y[3 * i + k]));
    }
    if (w && !(wmax > 0)) return -1;
    /* every value scaled by a power of two (exact) so that sums of products can neither overflow nor underflow:
       weights to under 2, coordinates to under 2, the centred sets to under 2 again */
    const int ew = w ? ilogb(wmax) : 0, ex = xm > 0 ? ilogb(xm) : 0, ey = ym > 0 ? ilogb(ym) : 0;
#define MK_REG_W_(i) (w ? ldexp(w[i], -ew) : 1.0)
#if defined(MK_MUTATE) && MK_MUTATE == 1083
    ; /* planted fault 1083: a weight lost in the scaling taken as 0 */
#else
    if (w) for (long i = 0; i < n; i++) if (w[i] > 0 && MK_REG_W_(i) == 0) return -1;
#endif
    /* the centroids as the first point of weight > 0 plus the weighted mean of the differences from it: a set whose points
       all coincide then has its centroid exactly there, and its centred values exactly 0 (a plain weighted mean can be
       an ulp off, and those ulps, scaled up, gave a turn and free 1 where the data leave every turn free) */
    long i0 = 0;
    while (w && w[i0] == 0) i0++;
    double x0[3], y0[3];
#if defined(MK_MUTATE) && MK_MUTATE == 740
    for (int k = 0; k < 3; k++) x0[k] = 0, y0[k] = 0; /* planted fault: the plain weighted mean */
#else
    for (int k = 0; k < 3; k++) x0[k] = ldexp(X[3 * i0 + k], -ex), y0[k] = ldexp(Y[3 * i0 + k], -ey);
#endif
    mk_sum sw = {0, 0}, sx[3] = {{0, 0}, {0, 0}, {0, 0}}, sy[3] = {{0, 0}, {0, 0}, {0, 0}};
    for (long i = 0; i < n; i++) {
        if (w && w[i] == 0) continue;
        const double wi = MK_REG_W_(i);
        mk_sum_add(&sw, wi);
        for (int k = 0; k < 3; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 534
            mk_sum_add(&sx[k], ldexp(X[3 * i + k], -ex) - x0[k]), mk_sum_add(&sy[k], ldexp(Y[3 * i + k], -ey) - y0[k]); /* planted fault: centroids unweighted */
#else
            mk_sum_add(&sx[k], wi * (ldexp(X[3 * i + k], -ex) - x0[k])), mk_sum_add(&sy[k], wi * (ldexp(Y[3 * i + k], -ey) - y0[k]));
#endif
        }
    }
    const double W = mk_sum_value(&sw);
    double cx[3], cy[3], am = 0, bm = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 534
    for (int k = 0; k < 3; k++) cx[k] = x0[k] + mk_sum_value(&sx[k]) / (double)n, cy[k] = y0[k] + mk_sum_value(&sy[k]) / (double)n;
#else
    for (int k = 0; k < 3; k++) cx[k] = x0[k] + mk_sum_value(&sx[k]) / W, cy[k] = y0[k] + mk_sum_value(&sy[k]) / W;
#endif
    for (long i = 0; i < n; i++)
        if (!w || w[i] > 0)
            for (int k = 0; k < 3; k++) am = fmax(am, fabs(ldexp(X[3 * i + k], -ex) - cx[k])), bm = fmax(bm, fabs(ldexp(Y[3 * i + k], -ey) - cy[k]));
#if defined(MK_MUTATE) && MK_MUTATE == 536
    const int ea = -ex, eb = -ey; /* planted fault: the sets unscaled */
#else
    const int ea = am > 0 ? ilogb(am) : 0, eb = bm > 0 ? ilogb(bm) : 0;
#endif
    /* S[j][k] = sum w a_j b_k, a = x - cx and b = y - cy in their scaled units; sxx = sum w |a|^2 */
    double S[3][3] = {{0}}, sxx = 0;
    for (long i = 0; i < n; i++) {
        if (w && w[i] == 0) continue;
        const double wi = MK_REG_W_(i);
        double a[3], b[3];
        for (int k = 0; k < 3; k++) a[k] = ldexp(ldexp(X[3 * i + k], -ex) - cx[k], -ea), b[k] = ldexp(ldexp(Y[3 * i + k], -ey) - cy[k], -eb);
        for (int j = 0; j < 3; j++) {
            sxx += wi * a[j] * a[j];
            for (int k = 0; k < 3; k++) S[j][k] += wi * a[j] * b[k];
        }
    }
    double N[16] = {S[0][0] + S[1][1] + S[2][2], S[1][2] - S[2][1], S[2][0] - S[0][2], S[0][1] - S[1][0],
                    S[1][2] - S[2][1], S[0][0] - S[1][1] - S[2][2], S[0][1] + S[1][0], S[2][0] + S[0][2],
                    S[2][0] - S[0][2], S[0][1] + S[1][0], -S[0][0] + S[1][1] - S[2][2], S[1][2] + S[2][1],
                    S[0][1] - S[1][0], S[2][0] + S[0][2], S[1][2] + S[2][1], -S[0][0] - S[1][1] + S[2][2]};
#if defined(MK_MUTATE) && MK_MUTATE == 530
    N[1] = N[4] = S[2][1] - S[1][2]; /* planted fault: one cross term's sign */
#endif
    double V[16], val[4], N0[16];
    memcpy(N0, N, sizeof N0);
    if (mk_sym_jacobi(N, 4, V, val) < 0) return -1;
    /* the top eigenvalue and those tied with it (values ascending, vectors in columns) */
    const double L = fmax(fabs(val[0]), fabs(val[3]));
    int dim = 1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 535) /* planted fault: no ties, the last column whatever the data */
    if (!(L > 0)) dim = 4;
    else
        while (dim < 4 && val[3] - val[3 - dim] <= MK_REG_TIE * L) dim++;
#endif
    double q[4];
#if defined(MK_MUTATE) && MK_MUTATE == 531
    for (int i = 0; i < 4; i++) q[i] = V[i * 4 + 2]; /* planted fault: the second eigenvector */
#else
    for (int i = 0; i < 4; i++) q[i] = V[i * 4 + 3];
#endif
    if (dim > 1) { /* the identity's projection on the eigenspace; under MK_REG_NEAR long, the largest other e_m's */
        int bm4 = 0;
        double best = -1, p0 = 0;
        for (int m = 0; m < 4; m++) {
            double p2 = 0;
            for (int c = 4 - dim; c < 4; c++) p2 += V[m * 4 + c] * V[m * 4 + c];
            if (m == 0) p0 = p2;
            if (p2 > best) best = p2, bm4 = m;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 547
        (void)p0; /* planted fault: the largest projection, not the identity's */
#else
        if (p0 > MK_REG_NEAR * MK_REG_NEAR) bm4 = 0;
#endif
        for (int i = 0; i < 4; i++) {
            q[i] = 0;
            for (int c = 4 - dim; c < 4; c++) q[i] += V[bm4 * 4 + c] * V[i * 4 + c];
        }
    }
    /* one step of first-order perturbation against the original 4 x 4: Jacobi stops at an off-diagonal norm of 1e-13
       of the whole, which leaves the vector up to 1e-13 / gap off; the step leaves the square of that */
    if (dim < 4) {
        double Nq[4], lam = 0, qq = 0;
        for (int i = 0; i < 4; i++) {
            Nq[i] = 0;
            for (int j = 0; j < 4; j++) Nq[i] += N0[i * 4 + j] * q[j];
            lam += q[i] * Nq[i], qq += q[i] * q[i];
        }
        lam /= qq;
        double dq[4] = {0, 0, 0, 0};
#if !(defined(MK_MUTATE) && MK_MUTATE == 546) /* planted fault: no correction */
        for (int c = 0; c < 4 - dim; c++) {
            double vNq = 0;
            for (int i = 0; i < 4; i++) vNq += V[i * 4 + c] * Nq[i];
            const double f = vNq / (lam - val[c]);
            for (int i = 0; i < 4; i++) dq[i] += f * V[i * 4 + c];
        }
#else
        (void)lam;
#endif
        for (int i = 0; i < 4; i++) q[i] += dq[i];
    }
    mk_quat r = mk_q_norm((mk_quat){q[0], q[1], q[2], q[3]});
#if !(defined(MK_MUTATE) && MK_MUTATE == 538) /* planted fault: the sign left as the solve gave it */
    if (r.w < 0 || (r.w == 0 && (r.x < 0 || (r.x == 0 && (r.y < 0 || (r.y == 0 && r.z < 0)))))) r = (mk_quat){-r.w, -r.x, -r.y, -r.z};
#endif
    double R[3][3];
    mk_q_to_mat(r, R);
    /* the scale: sum w b.R a = sum_jk R[j][k] S[k][j] in the scaled units */
    double s = 1;
    if (flags & MK_REG_SCALE) {
        double num = 0;
        for (int j = 0; j < 3; j++)
            for (int k = 0; k < 3; k++) num += R[j][k] * S[k][j];
#if defined(MK_MUTATE) && MK_MUTATE == 533
        double syy = 0; /* planted fault: Horn's symmetric scale, sqrt(sum |b|^2 / sum |a|^2) */
        for (long i = 0; i < n; i++)
            for (int k = 0; k < 3; k++) { const double b = ldexp(ldexp(Y[3 * i + k], -ey) - cy[k], -eb); syy += MK_REG_W_(i) * b * b; }
        num = sqrt(syy * sxx);
#endif
        if (sxx > 0) s = ldexp(num / sxx, (ey + eb) - (ex + ea));
        if (num > 0 && sxx > 0 && !(s > 0)) return -1; /* a scale under the least double */
    }
    const mk_v3 Cx = {ldexp(cx[0], ex), ldexp(cx[1], ex), ldexp(cx[2], ex)}, Cy = {ldexp(cy[0], ey), ldexp(cy[1], ey), ldexp(cy[2], ey)};
#if defined(MK_MUTATE) && MK_MUTATE == 532
    const mk_v3 t = mk_v3_sub(Cy, mk_v3_scale(Cx, s)); /* planted fault: the centroid not turned */
#else
    const mk_v3 t = mk_v3_sub(Cy, mk_v3_scale(mk_q_rotate(r, Cx), s));
#endif
    if (!(isfinite(s) && isfinite(t.x) && isfinite(t.y) && isfinite(t.z))) return -1;
    if (info) {
        /* the residual of the centred sets, s R a - b, in units of 2^E, the larger of the two terms' scales */
        const int es = s > 0 ? ilogb(s) : 0, E = ey + eb > es + ex + ea ? ey + eb : es + ex + ea;
        const double f = ldexp(s, ex - E);
        double ss = 0;
        for (long i = 0; i < n; i++) {
            if (w && w[i] == 0) continue;
            double a[3], b[3];
            for (int k = 0; k < 3; k++) a[k] = ldexp(X[3 * i + k], -ex) - cx[k], b[k] = ldexp(ldexp(Y[3 * i + k], -ey) - cy[k], ey - E);
            const mk_v3 ra = mk_q_rotate(r, (mk_v3){a[0], a[1], a[2]});
            const double e0 = ra.x * f - b[0], e1 = ra.y * f - b[1], e2 = ra.z * f - b[2];
#if defined(MK_MUTATE) && MK_MUTATE == 539
            ss += e0 * e0 + e1 * e1 + e2 * e2; /* planted fault: the RMS unweighted */
#else
            ss += MK_REG_W_(i) * (e0 * e0 + e1 * e1 + e2 * e2);
#endif
        }
#if defined(MK_MUTATE) && MK_MUTATE == 539
        info->rms = ldexp(sqrt(ss / (double)n), E);
#else
        info->rms = ldexp(sqrt(ss / W), E);
#endif
        info->gap = dim == 1 ? (val[3] - val[2]) / L : 0;
        info->free = dim - 1;
    }
#undef MK_REG_W_
    T->r = r, T->t = t, T->s = s;
    return 0;
}

typedef struct {
    int maxit;   /* fits at most: 100 (MADE UP) */
    double rtol; /* stop when the kept pairs' RMS after a fit is within rtol of the last fit's: 1e-6 (MADE UP) */
    double trim; /* the share of the pairs left out each round, the farthest, 0 <= trim < 1: 0 */
    double maxd; /* pairs maxd or more apart are left out (maxd is squared: under about 1e-154 none is kept): INFINITY */
    int flags;   /* MK_REG_SCALE: fit a scale too (else the guess's scale is held); MK_ICP_PLANE: point to plane */
} mk_icp_opts;
static inline mk_icp_opts mk_icp_defaults(void) { return (mk_icp_opts){100, 1e-6, 0, INFINITY, 0}; }
enum { MK_ICP_CONVERGED = 0, MK_ICP_MAXIT = 1, MK_ICP_FEW = 2 };
typedef struct {
    int status;  /* MK_ICP_CONVERGED, MK_ICP_MAXIT, or MK_ICP_FEW: under 3 pairs left (T is the last fit's, or the guess) */
    int iters;   /* fits made */
    long pairs;  /* pairs in the last fit */
    double rms0; /* the first round's kept pairs, before its fit (their closest-point distances, in point to plane too) */
    double rms;  /* the last fit's kept pairs, after it (point to plane: their distances along the planes' normals) */
} mk_icp_report;

#if defined(__GNUC__)
#define MK_REG_NOINLINE_ __attribute__((noinline)) /* GNU syntax: inlined into mk_icp, gcc's -Wmaybe-uninitialized misreads the query's untouched q */
#else
#define MK_REG_NOINLINE_
#endif
MK_REG_NOINLINE_ static void mk_reg_nearest_(const mk_bvh *B, const double *Q, long n, double maxd2, double *d2, int *tri, double *C)
{
    mk_bvh_nearest_many(B, Q, n, maxd2, d2, tri, C);
}
#undef MK_REG_NOINLINE_
/* the unit normal of triangle t of the tree's mesh, (0, 0, 0) for one without area */
static inline mk_v3 mk_reg_normal_(const mk_bvh *B, int t)
{
    const double *a = B->V + 3 * (size_t)B->T[3 * (size_t)t], *b = B->V + 3 * (size_t)B->T[3 * (size_t)t + 1], *c = B->V + 3 * (size_t)B->T[3 * (size_t)t + 2];
    return mk_v3_norm(mk_v3_cross((mk_v3){b[0] - a[0], b[1] - a[1], b[2] - a[2]}, (mk_v3){c[0] - a[0], c[1] - a[1], c[2] - a[2]}));
}
/* Moves the n points P (weights w, NULL: all 1; a point of weight 0 takes no part) onto the mesh in B from the guess
   *T, which comes back as the result. o NULL: mk_icp_defaults(). rep may be NULL. Returns the status, or -1 (T
   untouched) for a bad argument (no tree or an empty one, n < 1, a coordinate or weight not finite, a guess not finite
   or of scale not above 0, maxit < 1, rtol < 0 or NaN, trim outside [0, 1), maxd NaN or not above 0, unknown flags, or
   MK_ICP_PLANE with MK_REG_SCALE), no memory, or a fit that failed. */
static inline int mk_icp(const mk_bvh *B, const double *P, const double *w, long n, const mk_icp_opts *o, mk_sim *T, mk_icp_report *rep)
{
    const mk_icp_opts d = mk_icp_defaults();
    if (!o) o = &d;
    if (!B || B->nt < 1 || !P || !T || n < 1 || o->maxit < 1 || !(o->rtol >= 0) || !(o->trim >= 0 && o->trim < 1) || !(o->maxd > 0) ||
        (o->flags & ~(MK_REG_SCALE | MK_ICP_PLANE)) || (o->flags & MK_REG_SCALE && o->flags & MK_ICP_PLANE))
        return -1;
    const double qm = fmax(fmax(fabs(T->r.w), fabs(T->r.x)), fmax(fabs(T->r.y), fabs(T->r.z)));
    if (!(T->s > 0 && isfinite(T->s) && isfinite(T->t.x) && isfinite(T->t.y) && isfinite(T->t.z) && isfinite(T->r.w) && isfinite(T->r.x) && isfinite(T->r.y) &&
          isfinite(T->r.z) && qm > 0)) return -1;
    for (long i = 0; i < 3 * n; i++) if (!isfinite(P[i])) return -1;
    double wmax = 0;
    if (w)
        for (long i = 0; i < n; i++) {
            if (!(w[i] >= 0 && isfinite(w[i]))) return -1;
            wmax = fmax(wmax, w[i]);
        }
    const int ewt = wmax > 0 ? ilogb(wmax) : 0; /* weights scaled by a power of two (exact) to under 2 */
#define MK_ICP_W_(i) (w ? ldexp(w[(i)], -ewt) : 1.0)
    double *Q = malloc(sizeof(double) * 3 * (size_t)n), *C = malloc(sizeof(double) * 3 * (size_t)n);
    double *d2 = malloc(sizeof(double) * (size_t)n), *buf = malloc(sizeof(double) * (size_t)n), *wk = malloc(sizeof(double) * (size_t)n);
    int *tri = malloc(sizeof(int) * (size_t)n);
    long *idx = malloc(sizeof(long) * (size_t)n);
    if (!Q || !C || !d2 || !buf || !wk || !tri || !idx) {
        free(Q), free(C), free(d2), free(buf), free(wk), free(tri), free(idx);
        return -1;
    }
    const int plane = (o->flags & MK_ICP_PLANE) != 0, scale = (o->flags & MK_REG_SCALE) != 0;
    mk_sim cur = *T;
    cur.r = mk_q_norm(cur.r);
    const double maxd2 = o->maxd * o->maxd;
    double floor_ = 0; /* an RMS within rounding of 0: 2^-46 (64 ulps) of the largest coordinate of the target */
    for (int k = 0; k < 3; k++) floor_ = fmax(floor_, fmax(fabs(B->node[0].box.lo[k]), fabs(B->node[0].box.hi[k])));
    floor_ = ldexp(floor_, -46);
    mk_icp_report rp = {MK_ICP_MAXIT, 0, 0, NAN, NAN};
    double prev = NAN;
    int ret = 0;
    for (int it = 0; it < o->maxit; it++) {
        for (long i = 0; i < n; i++) {
            const mk_v3 q = mk_sim_apply(cur, (mk_v3){P[3 * i], P[3 * i + 1], P[3 * i + 2]});
            Q[3 * i] = q.x, Q[3 * i + 1] = q.y, Q[3 * i + 2] = q.z;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 544
        (void)maxd2, mk_reg_nearest_(B, Q, n, INFINITY, d2, tri, C); /* planted fault: maxd not applied */
#else
        mk_reg_nearest_(B, Q, n, maxd2, d2, tri, C);
#endif
        /* the candidate pairs, in point order; point to plane takes only triangles with a normal */
        long m = 0;
        for (long i = 0; i < n; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 545
            if (tri[i] < 0) continue; /* planted fault: weight-0 points paired */
#else
            if (tri[i] < 0 || (w && !(w[i] > 0))) continue;
#endif
            if (plane) {
                const mk_v3 nv = mk_reg_normal_(B, tri[i]);
                if (nv.x == 0 && nv.y == 0 && nv.z == 0) continue;
            }
            idx[m++] = i;
        }
        if (m < 3) { rp.status = MK_ICP_FEW; break; }
        /* trimming: the k nearest (of equal distances, the lower point index) */
        long k = m - (long)(o->trim * (double)m);
        if (k < 3) k = 3;
        if (k < m) {
            for (long j = 0; j < m; j++) buf[j] = d2[idx[j]];
            const double thr = mk_select(buf, m, k - 1);
            long c = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 540
            for (long j = 0; j < m; j++) if (d2[idx[j]] > thr) idx[c++] = idx[j]; /* planted fault: the farthest kept */
            for (long j = 0; j < m && c < k; j++) if (d2[idx[j]] <= thr) idx[c++] = idx[j];
#else
            long below = 0;
            for (long j = 0; j < m; j++) below += d2[idx[j]] < thr;
#if defined(MK_MUTATE) && MK_MUTATE == 541
            long room = m + 0 * below; /* planted fault: every pair at the threshold kept */
#else
            long room = k - below; /* pairs at the threshold still to take */
#endif
            for (long j = 0; j < m; j++) {
                const double dj = d2[idx[j]];
                if (dj < thr || (dj == thr && room > 0)) {
                    if (dj == thr) room--;
                    idx[c++] = idx[j];
                }
            }
#endif
            m = c;
        }
        /* gathered in place: Q the moved source (its d2 already read), C the partners; X in Q from P */
        double e2 = 0, W = 0;
        for (long j = 0; j < m; j++) {
            const long i = idx[j];
            const double wi = MK_ICP_W_(i);
            e2 += wi * d2[i], W += wi;
        }
        if (it == 0) rp.rms0 = sqrt(e2 / W);
        double e;
        if (!plane) {
            /* the step from the moved points to their partners, then composed: a turn the pairs leave free (a source
               on a line) stays as the guess had it */
            for (long j = 0; j < m; j++) {
                const long i = idx[j];
                for (int c = 0; c < 3; c++) Q[3 * j + c] = Q[3 * i + c], C[3 * j + c] = C[3 * i + c];
                wk[j] = MK_ICP_W_(i);
            }
            mk_sim step;
            mk_reg_info inf;
            if (mk_reg_horn(Q, C, wk, m, scale ? MK_REG_SCALE : 0, &step, &inf)) { ret = -1; break; }
#if defined(MK_MUTATE) && MK_MUTATE == 543
            cur = step; /* planted fault: the step taken for the whole transform */
#else
            cur = mk_sim_compose(step, cur);
#endif
            e = inf.rms;
        } else {
            /* point to plane about the pairs' centre cq: q' = R(w) (q - cq) + cq + tau, linearised in w and tau */
            double cq[3] = {0, 0, 0};
            for (long j = 0; j < m; j++) {
                const long i = idx[j];
                const double wi = MK_ICP_W_(i);
                for (int c = 0; c < 3; c++) cq[c] += wi * Q[3 * i + c];
            }
            for (int c = 0; c < 3; c++) cq[c] /= W;
            /* the turn's columns in units of the pairs' spread (a power of two), so the rotation and the translation
               columns are alike in size whatever the caller's units */
            double dm = 0;
            for (long j = 0; j < m; j++)
                for (int c = 0; c < 3; c++) dm = fmax(dm, fabs(Q[3 * idx[j] + c] - cq[c]));
            const int ed = dm > 0 ? ilogb(dm) : 0;
            double A[36] = {0}, b[6] = {0}, x[6];
            for (long j = 0; j < m; j++) {
                const long i = idx[j];
                const double wi = MK_ICP_W_(i);
                const mk_v3 nv = mk_reg_normal_(B, tri[i]);
                const mk_v3 dq = {ldexp(Q[3 * i] - cq[0], -ed), ldexp(Q[3 * i + 1] - cq[1], -ed), ldexp(Q[3 * i + 2] - cq[2], -ed)};
                const mk_v3 u = mk_v3_cross(dq, nv);
                const double row[6] = {u.x, u.y, u.z, nv.x, nv.y, nv.z};
                const double r = (Q[3 * i] - C[3 * i]) * nv.x + (Q[3 * i + 1] - C[3 * i + 1]) * nv.y + (Q[3 * i + 2] - C[3 * i + 2]) * nv.z;
                for (int a = 0; a < 6; a++) {
                    b[a] -= wi * r * row[a];
                    for (int c = 0; c < 6; c++) A[a * 6 + c] += wi * row[a] * row[c];
                }
                buf[j] = nv.x, wk[j] = nv.y, d2[i] = nv.z; /* the normal kept: x, y in buf and wk, z in d2 */
            }
            if (mk_lstsq(A, 6, 6, b, x) < 0) { ret = -1; break; }
#if defined(MK_MUTATE) && MK_MUTATE == 548
            const mk_quat dr = mk_q_from_rotvec((mk_v3){-ldexp(x[0], -ed), -ldexp(x[1], -ed), -ldexp(x[2], -ed)}); /* planted fault: the turn's sign */
#else
            const mk_quat dr = mk_q_from_rotvec((mk_v3){ldexp(x[0], -ed), ldexp(x[1], -ed), ldexp(x[2], -ed)});
#endif
            const mk_v3 c3 = {cq[0], cq[1], cq[2]};
#if defined(MK_MUTATE) && MK_MUTATE == 549
            (void)c3;
            const mk_sim step = {dr, (mk_v3){x[3], x[4], x[5]}, 1}; /* planted fault: turned about the origin */
#else
            const mk_sim step = {dr, mk_v3_add(mk_v3_sub(c3, mk_q_rotate(dr, c3)), (mk_v3){x[3], x[4], x[5]}), 1};
#endif
            cur = mk_sim_compose(step, cur);
            double ss = 0;
            for (long j = 0; j < m; j++) {
                const long i = idx[j];
                const double wi = MK_ICP_W_(i);
                const mk_v3 q = mk_sim_apply(cur, (mk_v3){P[3 * i], P[3 * i + 1], P[3 * i + 2]});
                const double r = (q.x - C[3 * i]) * buf[j] + (q.y - C[3 * i + 1]) * wk[j] + (q.z - C[3 * i + 2]) * d2[i];
                ss += wi * r * r;
            }
            e = sqrt(ss / W);
            if (!isfinite(e)) { ret = -1; break; }
        }
        rp.iters = it + 1, rp.pairs = m, rp.rms = e;
#if defined(MK_MUTATE) && MK_MUTATE == 542
        (void)prev; /* planted fault: no stop rule */
#else
        if (e <= floor_ || (it > 0 && fabs(prev - e) <= o->rtol * prev)) { rp.status = MK_ICP_CONVERGED; break; }
        prev = e;
#endif
    }
    free(Q), free(C), free(d2), free(buf), free(wk), free(tri), free(idx);
    if (ret < 0) return -1;
    *T = cur;
    if (rep) *rep = rp;
    return rp.status;
}
#undef MK_ICP_W_
#endif
