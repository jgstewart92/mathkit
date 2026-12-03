/* mathkit: geometry on triangle meshes, double precision. Header only, C23.
   - Closest point on a triangle (mk_closest_pt_tri; Ericson, Real-Time Collision Detection, 2005, Voronoi regions).
   - Watertight ray-triangle intersection (mk_ray_tri; Woop, Benthin and Wald 2013): no ray slips between two triangles
     that share an edge, wherever the ray's sheared frame resolves them.
   - Axis-aligned boxes, and a triangle bounding-volume tree (binned SAH build) with first-hit, any-hit, hit-count, box,
     nearest-point and point-in-mesh queries; the generalized winding number as a cross-check.
   - Crossings: an edge strictly through a triangle (mk_seg_tri_strict), two faces crossing (mk_tri_cross), and a mesh's
     crossing face pairs found through the tree, all of them or those of marked faces (mk_bvh_crossings).
   - Batches of points (mk_bvh_nearest_many, mk_bvh_inside_many, mk_winding_number_many) run on OpenMP threads when the
     caller builds with -fopenmp; each answer equals the single call's, bit for bit.
   Meshes are flat arrays: vertex v is V[3 v + k], triangle t's corners are T[3 t + j]. Ties go to the lowest triangle
   index, so results do not depend on the tree's layout. Queries only read the tree, so threads may share one. Stable:
   public calls keep their intended contracts; documented fault corrections may change results. */
#ifndef MK_GEOM_H
#define MK_GEOM_H
#include "mk_hull2.h"
#include "mk_par.h"
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
_Static_assert(sizeof(long) == 8, "mk_geom.h needs LP64: it counts triangle pairs in a long");

/* Edge fallback for mk_closest_pt_tri on a sliver, a repeated corner, or a weight below 0 or NaN: each edge's closest
   point replaces q when nearer (in exact arithmetic it never is; after rounding it may be). A q with a negative or NaN
   weight is dropped, so the nearest edge point wins. Kept out of line because it is rare: inlined, it pushes
   mk_closest_pt_tri past gcc's inline limit, which slowed mk_sdf_mesh by 30 to 47 % at -O3 on an x86-64 desktop. */
#if defined(__GNUC__)
#define MK_COLD_ __attribute__((noinline, cold)) /* GNU syntax, not a C23 [[...]] attribute */
#else
#define MK_COLD_
#endif
MK_COLD_ static double mk_closest_edges_(const double *p, const double *a, const double *b, const double *c, double d, double *w, double *q)
{
    int bad = !(w[0] >= 0 && w[1] >= 0 && w[2] >= 0);
    const double *P[3] = {a, b, c};
    for (int e = 0; e < 3; e++) {
        const double *u = P[e], *v = P[(e + 1) % 3];
        double l = 0, s = 0;
        for (int k = 0; k < 3; k++) l += (v[k] - u[k]) * (v[k] - u[k]), s += (v[k] - u[k]) * (p[k] - u[k]);
        double t = l > 0 ? fmin(1, fmax(0, s / l)) : 0;
#if defined(MK_MUTATE) && MK_MUTATE == 1007
        if (0) { /* planted fault 1007: the edge parameter never taken wider */
#else
        if (!isfinite(l) || !isfinite(s) || l < 0x1p-1022) {
#endif
            long double ll = 0, ss = 0;
            for (int k = 0; k < 3; k++) {
                const long double e = (long double)v[k] - (long double)u[k];
                ll += e * e, ss += e * ((long double)p[k] - (long double)u[k]);
            }
            t = ll > 0 ? (double)fminl(1, fmaxl(0, ss / ll)) : 0;
        }
        double we[3] = {0, 0, 0}, qe[3], de = 0;
        we[e] = 1 - t, we[(e + 1) % 3] = t;
        for (int k = 0; k < 3; k++) qe[k] = we[0] * a[k] + we[1] * b[k] + we[2] * c[k], de += (qe[k] - p[k]) * (qe[k] - p[k]);
        int closer = de < d;
        if (de == d && (de == 0 || !isfinite(de))) {
            long double de_wide = 0, d_wide = 0;
            for (int k = 0; k < 3; k++) {
                const long double x = (long double)qe[k] - (long double)p[k], y = (long double)q[k] - (long double)p[k];
                de_wide += x * x, d_wide += y * y;
            }
            closer = de_wide < d_wide;
        }
        if (bad || closer) {
            bad = 0, d = de;
            for (int k = 0; k < 3; k++) w[k] = we[k], q[k] = qe[k];
        }
    }
    return d;
}
/* The closest point q on triangle abc to p and its barycentric weights w (q = w0 a + w1 b + w2 c). Returns the squared
   distance. Slivers and repeated corners fall back to the edges. */
static inline double mk_closest_pt_tri(const double *p, const double *a, const double *b, const double *c, double *w, double *q)
{
    double ab[3], ac[3], ap[3], bp[3], cp[3];
    for (int k = 0; k < 3; k++) ab[k] = b[k] - a[k], ac[k] = c[k] - a[k], ap[k] = p[k] - a[k], bp[k] = p[k] - b[k], cp[k] = p[k] - c[k];
    double big = 0;
    for (int k = 0; k < 3; k++) big = fmax(big, fmax(fabs(ab[k]), fmax(fabs(ac[k]), fabs(ap[k]))));
#if defined(MK_MUTATE) && MK_MUTATE == 1060
    if (0) { /* planted fault 1060: never scaled */
#else
    if (big > 0x1p200 || (big > 0 && big < 0x1p-200)) {
#endif
        int e = ilogb(big);
        for (int k = 0; k < 3; k++) {
            ab[k] = scalbn(ab[k], -e), ac[k] = scalbn(ac[k], -e), ap[k] = scalbn(ap[k], -e);
            bp[k] = scalbn(bp[k], -e), cp[k] = scalbn(cp[k], -e);
        }
    }
#define MK_DOT3_(u, v) (u[0] * v[0] + u[1] * v[1] + u[2] * v[2])
    double d1 = MK_DOT3_(ab, ap), d2 = MK_DOT3_(ac, ap), d3 = MK_DOT3_(ab, bp), d4 = MK_DOT3_(ac, bp), d5 = MK_DOT3_(ab, cp), d6 = MK_DOT3_(ac, cp);
#undef MK_DOT3_
    double vc = d1 * d4 - d3 * d2, vb = d5 * d2 - d1 * d6, va = d3 * d6 - d5 * d4;
    int face = 0;
    if (d1 <= 0 && d2 <= 0) w[0] = 1, w[1] = w[2] = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 91
    else if (d3 >= 0 && d4 >= d3) w[1] = 1, w[0] = w[2] = 0;
#else
    else if (d3 >= 0 && d4 <= d3) w[1] = 1, w[0] = w[2] = 0;
#endif
    else if (vc <= 0 && d1 >= 0 && d3 <= 0) { double v = d1 / (d1 - d3); w[0] = 1 - v, w[1] = v, w[2] = 0, face = 1; }
    else if (d6 >= 0 && d5 <= d6) w[2] = 1, w[0] = w[1] = 0;
    else if (vb <= 0 && d2 >= 0 && d6 <= 0) { double v = d2 / (d2 - d6); w[0] = 1 - v, w[2] = v, w[1] = 0, face = 1; }
    else if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { double v = (d4 - d3) / ((d4 - d3) + (d5 - d6)); w[1] = 1 - v, w[2] = v, w[0] = 0, face = 1; }
    else { double den = 1 / (va + vb + vc), v = vb * den, ww = vc * den; w[0] = 1 - v - ww, w[1] = v, w[2] = ww, face = 1; }
    double d = 0;
    for (int k = 0; k < 3; k++) q[k] = w[0] * a[k] + w[1] * b[k] + w[2] * c[k], d += (q[k] - p[k]) * (q[k] - p[k]);
    if (face) { /* an edge or face region: try the edges too, but only on a sliver (va + vb + vc is |ab x ac|^2, here
                   under 2^-20 |ab|^2 |ac|^2), a repeated corner, or a weight below 0 or NaN; elsewhere the edges win by
                   an ulp at most */
        const double lab = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2], lac = ac[0] * ac[0] + ac[1] * ac[1] + ac[2] * ac[2];
        if (!(w[0] >= 0 && w[1] >= 0 && w[2] >= 0) || !(va + vb + vc > 0x1p-20 * lab * lac)) d = mk_closest_edges_(p, a, b, c, d, w, q);
    }
    return d;
}

/* In this bounded window, Dekker's split gives the exact product residual
   without an extended-precision library fma. The caller checks finite range,
   exact endpoint differences and round-to-nearest before entering it. */
#if FLT_RADIX == 2 && DBL_MANT_DIG == 53 && LDBL_MANT_DIG == 64 && LDBL_MAX_EXP >= 16384
#define MK_SEG_LOCAL_ 1
static inline long double mk_seg_product_tail_(long double a, long double b, long double p)
{
    const long double split = 0x1.00000001p32L;
    long double ca = split * a, cb = split * b;
    long double ah = ca - (ca - a), al = a - ah, bh = cb - (cb - b), bl = b - bh;
    return al * bl - (((p - ah * bh) - al * bh) - ah * bl);
}
#else
#define MK_SEG_LOCAL_ 0
#endif
/* Difference of products for an almost parallel pair. Kahan's two residuals recover the
   cancellation between rounded products; the wider exponent holds fourth powers of binary64. */
static inline long double mk_seg_det_core_(long double a, long double b, long double c, long double d, int local)
{
    (void)local;
    long double ab = a * b, cd = c * d, det = ab - cd;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2673) /* planted fault 2673: rounded products cancel */
    if (cd != 0 && fabsl(det) < 0.25L * fabsl(cd)) {
#if MK_SEG_LOCAL_
        /* ab - cd is exact here by Sterbenz's lemma. */
        if (local) return (det + mk_seg_product_tail_(a, b, ab)) - mk_seg_product_tail_(c, d, cd);
#endif
        return fmal(a, b, -cd) + fmal(-c, d, cd);
    }
#endif
    return det;
}
static inline long double mk_seg_det_(long double a, long double b, long double c, long double d)
{
    return mk_seg_det_core_(a, b, c, d, 0);
}
/* Exact endpoint difference as its leading part and, only when needed, its lost tail.
   A short offset beside a long segment can disappear even in a wide floating type. */
static inline const long double *mk_seg_sub_(const long double *a, const long double *b, long double *hi, long double *lo)
{
    int tail = 0;
    for (int k = 0; k < 3; ++k) {
        hi[k] = a[k] - b[k];
        lo[k] = fabsl(a[k]) >= fabsl(b[k]) ? (a[k] - hi[k]) - b[k] : a[k] - (b[k] + hi[k]);
        if (lo[k] != 0) tail = 1;
    }
    return tail ? lo : NULL;
}
static inline void mk_seg_cross_(const long double *a, const long double *at,
                                 const long double *b, const long double *bt, long double *c)
{
    for (int i = 0; i < 3; ++i) {
        int j = (i + 1) % 3, k = (i + 2) % 3;
        c[i] = mk_seg_det_(a[j], b[k], a[k], b[j]);
        if (at) c[i] += mk_seg_det_(at[j], b[k], at[k], b[j]);
        if (bt) c[i] += mk_seg_det_(a[j], bt[k], a[k], bt[j]);
        if (at && bt) c[i] += mk_seg_det_(at[j], bt[k], at[k], bt[j]);
    }
}
static inline long double mk_seg_dot_core_(const long double *a, const long double *b, int local)
{
    (void)local;
    long double x = a[0] * b[0], y = a[1] * b[1], z = a[2] * b[2];
    long double xy = x + y, sum = xy + z;
    if (fabsl(sum) < 0.25L * (fabsl(x) + fabsl(y) + fabsl(z))) {
        long double e = fabsl(x) >= fabsl(y) ? (x - xy) + y : (y - xy) + x;
        e += fabsl(xy) >= fabsl(z) ? (xy - sum) + z : (z - sum) + xy;
#if MK_SEG_LOCAL_
        if (local) {
            sum += e + mk_seg_product_tail_(a[0], b[0], x) + mk_seg_product_tail_(a[1], b[1], y) +
                   mk_seg_product_tail_(a[2], b[2], z);
            return sum;
        }
#endif
        sum += e + fmal(a[0], b[0], -x) + fmal(a[1], b[1], -y) + fmal(a[2], b[2], -z);
    }
    return sum;
}
static inline long double mk_seg_dot_(const long double *a, const long double *b)
{
    return mk_seg_dot_core_(a, b, 0);
}
/* f is the fraction measured from the nearer endpoint (end = 0 or 1). Near the far
   endpoint, taking its own numerator preserves a tiny 1-s or 1-t that subtraction loses. */
typedef struct { long double f; int end; } mk_seg_par_;
static inline mk_seg_par_ mk_seg_project_(const long double x[3], const long double a[3], const long double b[3],
                                          const long double *dir, const long double *tail, const long double *normal, int sign, long double den)
{
    mk_seg_par_ p = {0, 0};
    if (den == 0) return p;
    for (int end = 0; end < 2; ++end) {
        long double w[3], lo[3], n[3];
        const long double *wt = mk_seg_sub_(end ? b : x, end ? x : a, w, lo);
        long double num;
        if (normal) {
            mk_seg_cross_(w, wt, dir, tail, n);
            num = sign * mk_seg_dot_(n, normal);
        } else {
            num = mk_seg_dot_(w, dir);
            if (wt) num += mk_seg_dot_(wt, dir);
            if (tail) num += mk_seg_dot_(w, tail);
        }
        if (end || num <= 0.5L * den) {
            p.end = end;
#if defined(MK_MUTATE) && MK_MUTATE == 2672
            p.f = fabsl(num / den); /* planted fault 2672: reflect points outside an endpoint */
#else
            p.f = fminl(1, fmaxl(0, num / den));
#endif
            break;
        }
    }
    return p;
}
/* If both rounded interpolation sums erase the same coordinate, take one residual
   step on the two lines. Keeping the tails of Q-P captures sub-ulp changes of s,t
   that can move the witnesses by a representable amount on very long segments. */
static inline void mk_seg_refine_(const long double *a, const long double *c,
                                  const long double *u, const long double *ut, const long double *v, const long double *vt,
                                  long double s, long double t, const long double *n, long double nn, long double *ds, long double *dt)
{
    long double w[3], wl[3], r[3], cr[3], weights[3] = {1, t, -s};
    const long double *wt = mk_seg_sub_(c, a, w, wl);
    for (int k = 0; k < 3; ++k) {
        long double hi[3] = {w[k], v[k], u[k]};
        r[k] = mk_seg_dot_(hi, weights);
        if (wt || vt || ut) {
            long double lo[3] = {wt ? wt[k] : 0, vt ? vt[k] : 0, ut ? ut[k] : 0};
            r[k] += mk_seg_dot_(lo, weights);
        }
    }
    mk_seg_cross_(r, NULL, v, vt, cr);
    *ds = mk_seg_dot_(cr, n) / nn;
    mk_seg_cross_(r, NULL, u, ut, cr);
    *dt = mk_seg_dot_(cr, n) / nn;
}
/* Complete calculation, including residuals of endpoint differences and witness coordinates. */
static inline double mk_closest_seg_seg_ref_(const double *a, const double *b, const double *c, const double *d,
                                        double *s, double *t, double *p, double *q)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2662
    if (!a || !b || !c || !d) return 0; /* planted fault 2662: accept a missing endpoint */
#else
    if (!a || !b || !c || !d) return (double)NAN;
#endif
    const double *in[4] = {a, b, c, d};
    long double x[4][3], u[3], v[3], w[3], n[3], gap[3];
    int shift = 0;
    for (int j = 0; j < 4; ++j) for (int k = 0; k < 3; ++k) {
        if (!isfinite(in[j][k])) {
#if defined(MK_MUTATE) && MK_MUTATE == 2663
            return 0; /* planted fault 2663: a nonfinite point has zero distance */
#elif defined(MK_MUTATE) && MK_MUTATE == 2664
            if (s) *s = 0; /* planted fault 2664: write on refusal */
#endif
            return (double)NAN;
        }
        x[j][k] = (long double)in[j][k];
    }
#if LDBL_MAX_EXP < 8 * (DBL_MAX_EXP + DBL_MANT_DIG + 2)
    /* Bring the largest coordinate to [1,2). Keep four products of differences and
       cancellation down to double's last coordinate bit within long double's exponent. */
    int high = DBL_MIN_EXP - DBL_MANT_DIG, low = DBL_MAX_EXP;
    for (int j = 0; j < 4; ++j) for (int k = 0; k < 3; ++k) if (in[j][k] != 0) {
        int e = ilogb(in[j][k]);
        if (e > high) high = e;
        if (e < low) low = e;
    }
    if (high - low > -LDBL_MIN_EXP / 4 - 2 * DBL_MANT_DIG - 8) return (double)NAN;
    shift = high;
    for (int j = 0; j < 4; ++j) for (int k = 0; k < 3; ++k) x[j][k] = scalbnl(x[j][k], -shift);
#endif
    long double ul[3], vl[3], wl[3];
    const long double *ut = mk_seg_sub_(x[1], x[0], u, ul);
    const long double *vt = mk_seg_sub_(x[3], x[2], v, vl);
    const long double *wt = mk_seg_sub_(x[2], x[0], w, wl);
    mk_seg_cross_(u, ut, v, vt, n);
    long double nn = mk_seg_dot_(n, n), uu = mk_seg_dot_(u, u), vv = mk_seg_dot_(v, v);
#if defined(MK_MUTATE) && MK_MUTATE == 2674
    if (nn > (long double)DBL_MAX) nn = 0; /* planted fault 2674: discard a determinant beyond double range */
#elif defined(MK_MUTATE) && MK_MUTATE == 2681
    if (nn < 1e-30L) nn = 0; /* planted fault 2681: a fixed parallel threshold */
#endif
    mk_seg_par_ sp = {0, 0}, tp = {0, 0};
    if (nn > 0) {
        sp = mk_seg_project_(x[2], x[0], x[1], v, vt, n, 1, nn);
#if defined(MK_MUTATE) && MK_MUTATE == 2665
        sp.end = !sp.end; /* planted fault 2665: reverse the first line parameter */
#elif defined(MK_MUTATE) && MK_MUTATE == 2667
        sp.f = 0; /* planted fault 2667: endpoints only on the first line */
#endif
    }
    if (sp.f > 0) {
        tp = mk_seg_project_(x[0], x[2], x[3], u, ut, n, -1, nn);
#if defined(MK_MUTATE) && MK_MUTATE == 2666
        tp.end = !tp.end; /* planted fault 2666: reverse the second line parameter */
#endif
    } else {
        tp = mk_seg_project_(x[sp.end], x[2], x[3], v, vt, NULL, 1, vv);
#if defined(MK_MUTATE) && MK_MUTATE == 2671
        if (uu == 0) tp.f = 0; /* planted fault 2671: snap a point projection to an endpoint */
#endif
    }
    if (tp.f == 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 2668
        (void)uu; /* planted fault 2668: keep the line parameter after clamping t */
#elif defined(MK_MUTATE) && MK_MUTATE == 2669
        sp = mk_seg_project_(x[3 - tp.end], x[0], x[1], u, ut, NULL, 1, uu); /* the other endpoint */
#else
        sp = mk_seg_project_(x[2 + tp.end], x[0], x[1], u, ut, NULL, 1, uu);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2670
        if (vv == 0) sp.f = 0; /* planted fault 2670: drop projection when cd is a point */
#endif
    }
    /* Work with the perpendicular connector before rounding either point. A large common
       translation may give the same rounded points even when the true distance is positive. */
    if (sp.f > 0 && tp.f > 0) {
        long double h = (mk_seg_dot_(w, n) + (wt ? mk_seg_dot_(wt, n) : 0)) / nn;
        for (int k = 0; k < 3; ++k) gap[k] = h * n[k];
    } else if (sp.f > 0 || tp.f > 0) {
        const long double *dir = sp.f > 0 ? u : v;
        long double len2 = sp.f > 0 ? uu : vv, h[3];
        const long double *tail = sp.f > 0 ? ut : vt;
        wt = mk_seg_sub_(x[2 + tp.end], x[sp.end], w, wl);
        mk_seg_cross_(dir, tail, w, wt, h);
        mk_seg_cross_(h, NULL, dir, tail, gap);
        for (int k = 0; k < 3; ++k) gap[k] /= len2;
    } else {
        for (int k = 0; k < 3; ++k) gap[k] = x[2 + tp.end][k] - x[sp.end][k];
    }
    double pp[3], qq[3];
    int need_points = p || q;
#if defined(MK_MUTATE) && MK_MUTATE == 2677
    need_points = 1;
#endif
    if (need_points) for (int k = 0; k < 3; ++k) {
        long double ap = x[sp.end][k], aq = x[2 + tp.end][k];
        long double dp = (sp.end ? -sp.f : sp.f) * u[k], dq = (tp.end ? -tp.f : tp.f) * v[k];
        long double pk = ap + dp, qk = aq + dq;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2680) /* planted fault 2680: lose the crossing in endpoint cancellation */
        long double ep = dp == 0 ? 0 : fabsl(ap) + fabsl(dp), eq = dq == 0 ? 0 : fabsl(aq) + fabsl(dq);
        if (sp.f > 0 && tp.f > 0 && ep > 0 && eq > 0 &&
            fabsl(pk) < 0x1p-10L * ep && fabsl(qk) < 0x1p-10L * eq) {
            long double ds, dt, fs = sp.end ? -sp.f : sp.f, ft = tp.end ? -tp.f : tp.f;
            mk_seg_refine_(x[sp.end], x[2 + tp.end], u, ut, v, vt, fs, ft, n, nn, &ds, &dt);
            pk = fmal(fs, u[k], ap) + (ut ? fs * ut[k] : 0) + ds * u[k];
            qk = fmal(ft, v[k], aq) + (vt ? ft * vt[k] : 0) + dt * v[k];
        } else if (ep > eq + fabsl(qk) + fabsl(gap[k])) pk = qk - gap[k];
        else if (eq > ep + fabsl(pk) + fabsl(gap[k])) qk = pk + gap[k];
#endif
        /* Keep the rounded witnesses on the coordinate intervals, including at DBL_MAX. */
        pk = fminl(fmaxl(x[0][k], x[1][k]), fmaxl(fminl(x[0][k], x[1][k]), pk));
        qk = fminl(fmaxl(x[2][k], x[3][k]), fmaxl(fminl(x[2][k], x[3][k]), qk));
        pp[k] = (double)scalbnl(pk, shift);
        qq[k] = (double)scalbnl(qk, shift);
    }
    if (s) *s = (double)(sp.end ? 1 - sp.f : sp.f);
    if (t) *t = (double)(tp.end ? 1 - tp.f : tp.f);
#if defined(MK_MUTATE) && MK_MUTATE == 2675
    if (s) *s = (double)sp.f; /* planted fault 2675: return distance from the wrong endpoint */
#endif
    if (p) memcpy(p, pp, sizeof pp);
    if (q) memcpy(q, qq, sizeof qq);
#if defined(MK_MUTATE) && MK_MUTATE == 2676
    if (q) q[2] = pp[2]; /* planted fault 2676: copy the other point's z */
#endif
    long double d2 = scalbnl(mk_seg_dot_(gap, gap), 2 * shift);
#if defined(MK_MUTATE) && MK_MUTATE == 2677
    d2 = 0; /* planted fault 2677: use the independently rounded output points */
    for (int k = 0; k < 3; ++k) { long double e = (long double)pp[k] - (long double)qq[k]; d2 += e * e; }
#elif defined(MK_MUTATE) && MK_MUTATE == 2678
    d2 = sqrtl(d2); /* planted fault 2678: length in place of squared length */
#elif defined(MK_MUTATE) && MK_MUTATE == 2679
    if (d2 > (long double)DBL_MAX) return DBL_MAX; /* planted fault 2679: finite overflow */
#endif
    return d2 > (long double)DBL_MAX ? (double)INFINITY : (double)d2;
}

/* Strictly classify a projected numerator as below the segment, in its
   first or second half, or above it. Leave ambiguous signs and ties to the
   complete solver, including its rule for overlapping segments. */
static inline int mk_seg_region_(double n, double den, double err)
{
    if (n < -err) return 0;
    if (n > den + err) return 3;
    if (n > err && n < 0.5 * den - err) return 1;
    if (n > 0.5 * den + err && n < den - err) return 2;
    return -1;
}

static inline void mk_seg_diff3_(const double *a, const double *b, long double *w)
{
    for (int k = 0; k < 3; ++k) w[k] = (long double)a[k] - (long double)b[k];
}

static inline void mk_seg_cross3_(const long double *u, const long double *v, long double *w)
{
    w[0] = mk_seg_det_core_(u[1], v[2], u[2], v[1], 1);
    w[1] = mk_seg_det_core_(u[2], v[0], u[0], v[2], 1);
    w[2] = mk_seg_det_core_(u[0], v[1], u[1], v[0], 1);
}

/* Closest points p on ab and q on cd, parameters s and t in [0,1], squared distance.
   The four outputs are independently optional. Use distinct storage for the outputs.
   A point segment has parameter zero; parallel overlaps use the first feasible s.
   A null endpoint or nonfinite coordinate returns NaN without writing outputs. On targets
   with narrow long double exponents, input exponents spanning more than the limit below
   are also refused. A squared distance above DBL_MAX returns +infinity; it may round to
   zero below the subnormal range. Points and parameters are rounded independently.
   Ericson, Real-Time Collision Detection (2005), sec. 5.1.9, pp. 148–151. Minimize
   |a + s u - c - t v|² on the unit square: inside it the connector is parallel to
   n = u x v. Thus s = ((c-a) x v).n / |n|²; t follows by exchanging the lines.
   Clamping onto an edge leaves the projection of the fixed endpoint on the other line. */
static inline double mk_closest_seg_seg(const double *a, const double *b, const double *c, const double *d,
                                        double *s, double *t, double *p, double *q)
{
    if (p || q || !a || !b || !c || !d || fegetround() != FE_TONEAREST) goto reference;
    const double *in[4] = {a, b, c, d};
    double u[3], v[3], r[3];
    for (int k = 0; k < 3; ++k) {
        double lo = 0x1p201, hi = 0;
        for (int j = 0; j < 4; ++j) {
            double x = fabs(in[j][k]);
            if (!isfinite(x)) goto reference;
            if (x > hi) hi = x;
            if (x > 0 && x < lo) lo = x;
        }
        /* A ten-exponent span needs at most 64 bits for a difference, including
           opposite signs. The absolute window keeps intermediate products normal. */
#if MK_SEG_LOCAL_
        if (lo < 0x1p-200 || hi >= 0x1p201 || hi > 1024 * lo) goto reference;
#else
        /* A corner has no projected parameter. Keep its coordinates in a window
           accepted by the reference even on binary64 long double. */
        if (lo < 0x1p-8 || hi >= 0x1p9) goto reference;
#endif
        u[k] = b[k] - a[k];
        v[k] = d[k] - c[k];
        r[k] = a[k] - c[k];
    }
#define MK_SEG_SUM3_(a,b) ((a)[0]*(b)[0] + (a)[1]*(b)[1] + (a)[2]*(b)[2])
    double uu = MK_SEG_SUM3_(u,u), vv = MK_SEG_SUM3_(v,v), uv = MK_SEG_SUM3_(u,v);
    double ur = MK_SEG_SUM3_(u,r), vr = MK_SEG_SUM3_(v,r), rr = MK_SEG_SUM3_(r,r);
    double scale = uu + vv + rr;
    if (!(scale > 0x1p-180 && scale < 0x1p180)) goto reference;
    double err = 64 * DBL_EPSILON * scale, err4 = 4 * err * scale;
    double den = uu * vv - uv * uv;
    if (!(den > err4)) goto reference;

    /* The signs are those of the reference cross-product equations expanded in
       dots. Each dot has magnitude at most scale. err covers a dot and a sum;
       err4 covers a difference of two products and comparison with den. */
    int sr = mk_seg_region_(uv * vr - ur * vv, den, err4);
    if (sr < 0) goto reference;
    int tr = (sr == 0 || sr == 3) ? mk_seg_region_(sr == 0 ? vr : vr + uv, vv, err)
                                   : mk_seg_region_(uu * vr - uv * ur, den, err4);
    if (tr < 0) goto reference;
    if (tr == 0 || tr == 3) sr = mk_seg_region_(tr == 0 ? -ur : uv - ur, uu, err);
    if (sr < 0) goto reference;

    int se = sr >= 2, te = tr >= 2, sfree = sr == 1 || sr == 2, tfree = tr == 1 || tr == 2;
    long double gap[3], sf = 0, tf = 0;
    double result;
    mk_seg_diff3_(te ? d : c, se ? b : a, gap);
#if MK_SEG_LOCAL_
    if (sfree && tfree) {
        long double U[3], V[3], n[3], w[3], h[3];
        mk_seg_diff3_(b, a, U);
        mk_seg_diff3_(d, c, V);
        mk_seg_cross3_(U, V, n);
        long double nn = MK_SEG_SUM3_(n,n);
        if (s) {
            mk_seg_diff3_(se ? b : c, se ? c : a, w);
            mk_seg_cross3_(w, V, h);
            sf = mk_seg_dot_core_(h, n, 1) / nn;
        }
        if (t) {
            mk_seg_diff3_(te ? d : a, te ? a : c, w);
            mk_seg_cross3_(w, U, h);
            tf = -mk_seg_dot_core_(h, n, 1) / nn;
        }
        mk_seg_diff3_(c, a, w);
        long double z = mk_seg_dot_core_(w, n, 1) / nn;
        for (int k = 0; k < 3; ++k) gap[k] = z * n[k];
    } else if (sfree || tfree) {
        long double dir[3], w[3], h[3];
        int forward = sfree ? !se : te;
        mk_seg_diff3_(sfree ? b : d, sfree ? a : c, dir);
        for (int k = 0; k < 3; ++k) w[k] = forward ? gap[k] : -gap[k];
        long double n2 = MK_SEG_SUM3_(dir,dir), proj = mk_seg_dot_core_(w, dir, 1), f = proj / n2;
        if (sfree) sf = f;
        else tf = f;
        /* |w|² - proj*f and the reference double cross give the same exact
           squared distance. Bound their combined absolute rounding error before
           accepting a binary64 result. Otherwise evaluate the original expression. */
        long double w2 = MK_SEG_SUM3_(w,w), ds = w2 - proj * f, bound = 64 * LDBL_EPSILON * w2;
        double low = (double)(ds - bound), high = (double)(ds + bound);
        if (low == high) {
            result = low;
            goto outputs;
        }
        mk_seg_cross3_(dir, gap, h);
        mk_seg_cross3_(h, dir, gap);
        for (int k = 0; k < 3; ++k) gap[k] /= n2;
    }
#else
    if (sfree || tfree) goto reference;
#endif
    result = (double)MK_SEG_SUM3_(gap,gap);
#undef MK_SEG_SUM3_
#if MK_SEG_LOCAL_
outputs:
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2830
    result = 0; /* planted fault 2830: report contact on a separated fast-path pair */
#endif
    if (s) *s = (double)(se ? 1 - sf : sf);
    if (t) *t = (double)(te ? 1 - tf : tf);
    return result;
reference:
    return mk_closest_seg_seg_ref_(a, b, c, d, s, t, p, q);
}
#undef MK_SEG_LOCAL_

/* A ray o + t d prepared for the watertight test: the axis of the largest direction component becomes z, then a shear.
   d need not be unit length. A zero d gives NaN shears, and then first-hit, any-hit and hit-count queries find
   nothing. */
typedef struct { double o[3], d[3], inv[3], Sx, Sy, Sz; int kx, ky, kz; } mk_ray;
static inline mk_ray mk_ray_make(const double *o, const double *d)
{
    mk_ray r;
    for (int k = 0; k < 3; k++) r.o[k] = o[k], r.d[k] = d[k], r.inv[k] = 1 / d[k];
    int kz = fabs(d[0]) > fabs(d[1]) ? (fabs(d[0]) > fabs(d[2]) ? 0 : 2) : (fabs(d[1]) > fabs(d[2]) ? 1 : 2);
    int kx = (kz + 1) % 3, ky = (kx + 1) % 3;
    if (d[kz] < 0) { int t = kx; kx = ky, ky = t; }
    r.kx = kx, r.ky = ky, r.kz = kz, r.Sx = d[kx] / d[kz], r.Sy = d[ky] / d[kz], r.Sz = 1 / d[kz];
    return r;
}
/* a * b - c * d with relative error at most 2u (Kahan's method with fma; u the unit roundoff): its sign and its zero
   are exact */
static inline double mk_dop_(double a, double b, double c, double d)
{
    double w = c * d, e = fma(-c, d, w), f = fma(a, b, -w);
    return f + e;
}
/* mk_ray_tri, and with out not NULL the hit's facing: 1 where the ray leaves through the face (runs along (b - a) x
   (c - a)), -1 where it enters. The sheared frame keeps orientation, and there det = U + V + W is minus that normal's
   component along the ray. */
static inline int mk_ray_tri_s_(const mk_ray *r, const double *a, const double *b, const double *c, double tmin, double tmax, double *t, double *bary, int *out)
{
    double A[3], B[3], C[3];
    for (int k = 0; k < 3; k++) A[k] = a[k] - r->o[k], B[k] = b[k] - r->o[k], C[k] = c[k] - r->o[k];
    double Ax = A[r->kx] - r->Sx * A[r->kz], Ay = A[r->ky] - r->Sy * A[r->kz];
    double Bx = B[r->kx] - r->Sx * B[r->kz], By = B[r->ky] - r->Sy * B[r->kz];
    double Cx = C[r->kx] - r->Sx * C[r->kz], Cy = C[r->ky] - r->Sy * C[r->kz];
    double U = mk_dop_(Cx, By, Cy, Bx), V = mk_dop_(Ax, Cy, Ay, Cx), W = mk_dop_(Bx, Ay, By, Ax);
#if defined(MK_MUTATE) && MK_MUTATE == 92
    if (U < 0 || V < 0 || W < 0) return 0;
#else
    if ((U < 0 || V < 0 || W < 0) && (U > 0 || V > 0 || W > 0)) return 0;
#endif
    double det = U + V + W;
    if (det == 0) return 0;
    const double su = U * r->Sz, sv = V * r->Sz, sw = W * r->Sz;
    const double tu = su * A[r->kz], tv = sv * B[r->kz], tw = sw * C[r->kz];
    double T = tu + tv + tw, tt = T / det;
    /* A product can underflow before its height is applied even when the other terms keep T nonzero. */
#if defined(MK_MUTATE) && MK_MUTATE == 1061
    if (0) /* planted fault 1061: T past the range kept */
#else
    if (!isfinite(T) ||
#if defined(MK_MUTATE) && MK_MUTATE == 1008 /* planted fault 1008: a product's underflow not seen */
        su != su || sv != sv || sw != sw)
#else
        (U != 0 && A[r->kz] != 0 && (fabs(su) < 0x1p-1022 || fabs(tu) < 0x1p-1022)) ||
        (V != 0 && B[r->kz] != 0 && (fabs(sv) < 0x1p-1022 || fabs(tv) < 0x1p-1022)) ||
        (W != 0 && C[r->kz] != 0 && (fabs(sw) < 0x1p-1022 || fabs(tw) < 0x1p-1022)))
#endif
#endif
        tt = (double)(((long double)U * (long double)A[r->kz] + (long double)V * (long double)B[r->kz] + (long double)W * (long double)C[r->kz]) / (long double)det / (long double)r->d[r->kz]);
    if (!(tt > tmin && tt < tmax)) return 0;
    *t = tt;
    if (bary) bary[0] = U / det, bary[1] = V / det, bary[2] = W / det;
#if defined(MK_MUTATE) && MK_MUTATE == 214
    if (out) *out = det > 0 ? 1 : -1; /* 214: the facing reversed */
#else
    if (out) *out = det < 0 ? 1 : -1;
#endif
    return 1;
}
/* Hit of r with triangle abc at a parameter t in (tmin, tmax): returns 1 with *t and bary[3] (weights of a, b, c; bary
   may be NULL), else 0. Both faces count. */
static inline int mk_ray_tri(const mk_ray *r, const double *a, const double *b, const double *c, double tmin, double tmax, double *t, double *bary)
{
    return mk_ray_tri_s_(r, a, b, c, tmin, tmax, t, bary, NULL);
}

typedef struct { double lo[3], hi[3]; } mk_aabb;
static inline void mk_aabb_empty(mk_aabb *b) { for (int k = 0; k < 3; k++) b->lo[k] = (double)INFINITY, b->hi[k] = (double)-INFINITY; }
static inline void mk_aabb_add(mk_aabb *b, const double *p) { for (int k = 0; k < 3; k++) b->lo[k] = fmin(b->lo[k], p[k]), b->hi[k] = fmax(b->hi[k], p[k]); }
static inline void mk_aabb_join(mk_aabb *b, const mk_aabb *c) { for (int k = 0; k < 3; k++) b->lo[k] = fmin(b->lo[k], c->lo[k]), b->hi[k] = fmax(b->hi[k], c->hi[k]); }
static inline double mk_aabb_area(const mk_aabb *b)
{
    double x = b->hi[0] - b->lo[0], y = b->hi[1] - b->lo[1], z = b->hi[2] - b->lo[2];
    return x < 0 ? 0 : 2 * (x * y + y * z + z * x);
}
/* squared distance from p to the box (0 inside) */
static inline double mk_aabb_dist2(const mk_aabb *b, const double *p)
{
    double d = 0;
    for (int k = 0; k < 3; k++) {
        double e = p[k] < b->lo[k] ? b->lo[k] - p[k] : p[k] > b->hi[k] ? p[k] - b->hi[k] : 0;
        d += e * e;
    }
    return d;
}
/* Slab test of r against box b over [tmin, tmax]: 1 if they meet, with *tenter the entry parameter. The box is padded
   by 1e-12 times the largest magnitude among its coordinates, the ray origin's and 1, so a hit on a face is not lost to
   rounding. */
static inline int mk_aabb_ray(const mk_aabb *b, const mk_ray *r, double tmin, double tmax, double *tenter)
{
    double t0 = tmin, t1 = tmax, m = 1;
#if defined(MK_MUTATE) && MK_MUTATE == 235
    for (int k = 0; k < 3; k++) m = fmax(m, fmax(fabs(b->lo[k]), fabs(b->hi[k]))); /* 235: the box alone sets the pad */
#else
    /* the ray origin counts too: (lo - o) rounds on its scale */
    for (int k = 0; k < 3; k++) m = fmax(m, fmax(fmax(fabs(b->lo[k]), fabs(b->hi[k])), fabs(r->o[k])));
#endif
    for (int k = 0; k < 3; k++) {
        double pad = 1e-12 * m;
        double a = (b->lo[k] - pad - r->o[k]) * r->inv[k], c = (b->hi[k] + pad - r->o[k]) * r->inv[k];
        t0 = fmax(t0, fmin(a, c)), t1 = fmin(t1, fmax(a, c));
    }
    *tenter = t0;
    return t0 <= t1;
}

/* a tree node: with count > 0 a leaf of tri[first .. first+count), else an inner node with children first, first + 1 */
typedef struct { mk_aabb box; int first, count; } mk_bvh_node;
typedef struct { const double *V; const int *T; int nt, nnode; int *tri; mk_bvh_node *node; } mk_bvh;

static inline void mk_tri_box_(const double *V, const int *T, int t, mk_aabb *b)
{
    mk_aabb_empty(b);
    for (int j = 0; j < 3; j++) mk_aabb_add(b, V + 3 * (size_t)T[3 * (size_t)t + j]);
}
#define MK_BVH_SAH_DEPTH 200
static inline void mk_bvh_split_(mk_bvh *B, const double *cen, int node, int first, int count, int depth)
{
    enum { NB = 16, LEAF = 4 };
    mk_bvh_node *nd = &B->node[node];
    mk_aabb_empty(&nd->box);
    mk_aabb cb;
    mk_aabb_empty(&cb);
    for (int i = first; i < first + count; i++) {
        mk_aabb tb;
        mk_tri_box_(B->V, B->T, B->tri[i], &tb), mk_aabb_join(&nd->box, &tb), mk_aabb_add(&cb, cen + 3 * (size_t)B->tri[i]);
    }
    nd->first = first, nd->count = count;
    if (count <= LEAF) return;
    int ax = 0;
    for (int k = 1; k < 3; k++) if (cb.hi[k] - cb.lo[k] > cb.hi[ax] - cb.lo[ax]) ax = k;
    double ext = cb.hi[ax] - cb.lo[ax];
    int mid = first + count / 2;
    if (depth >= MK_BVH_SAH_DEPTH) ext = 0;
    if (ext > 0) {
        mk_aabb bb[NB];
        int bn[NB] = {0};
        for (int i = 0; i < NB; i++) mk_aabb_empty(&bb[i]);
        for (int i = first; i < first + count; i++) {
            int t = B->tri[i];
            double f = NB * (cen[3 * (size_t)t + ax] - cb.lo[ax]) / ext;
            int k = f >= NB ? NB - 1 : f > 0 ? (int)f : 0;
            mk_aabb tb;
            mk_tri_box_(B->V, B->T, t, &tb), mk_aabb_join(&bb[k], &tb), bn[k]++;
        }
        double best = (double)INFINITY;
        int bs = -1;
        for (int s = 1; s < NB; s++) {
            mk_aabb l, r;
            int nl = 0, nr = 0;
            mk_aabb_empty(&l), mk_aabb_empty(&r);
            for (int i = 0; i < s; i++) mk_aabb_join(&l, &bb[i]), nl += bn[i];
            for (int i = s; i < NB; i++) mk_aabb_join(&r, &bb[i]), nr += bn[i];
            if (!nl || !nr) continue;
            double c = nl * mk_aabb_area(&l) + nr * mk_aabb_area(&r);
            if (c < best) best = c, bs = s;
        }
        if (bs < 0) ext = 0;
        else {
            if (best >= count * mk_aabb_area(&nd->box) && count <= 16) return; /* a split costs more than a leaf */
            int i = first, j = first + count - 1;
            while (i <= j) {
                int t = B->tri[i];
                double f = NB * (cen[3 * (size_t)t + ax] - cb.lo[ax]) / ext;
                int k = f >= NB ? NB - 1 : f > 0 ? (int)f : 0;
                if (k < bs) i++;
                else { B->tri[i] = B->tri[j], B->tri[j] = t, j--; }
            }
            mid = i;
        }
    }
    if (ext <= 0) mid = first + count / 2; /* centroids coincide: split by count */
    int c = B->nnode;
    B->nnode += 2;
    nd = &B->node[node];
    nd->first = c, nd->count = 0;
    mk_bvh_split_(B, cen, c, first, mid - first, depth + 1);
    mk_bvh_split_(B, cen, c + 1, mid, first + count - mid, depth + 1);
}
static inline void mk_bvh_free(mk_bvh *B)
{
    free(B->tri), free(B->node);
    B->tri = NULL, B->node = NULL, B->nnode = 0, B->nt = 0; /* nt too: later queries see no tree */
}
/* Builds the tree over nt triangles. It keeps pointers to V and T, which must outlive it; free it with mk_bvh_free.
   Returns 0, or -1 (nt out of range, or out of memory) with an empty tree that queries treat as no mesh. */
static inline int mk_bvh_build(mk_bvh *B, const double *V, const int *T, int nt)
{
    B->V = V, B->T = T, B->nt = nt, B->nnode = 1, B->tri = NULL, B->node = NULL;
    if (nt < 0 || nt > (__INT_MAX__ - 1) / 2) { B->nt = 0, B->nnode = 0; return -1; }
    B->tri = malloc(sizeof(int) * (size_t)(nt ? nt : 1));
    B->node = malloc(sizeof(mk_bvh_node) * (2 * (size_t)nt + 1));
    double *cen = malloc(sizeof(double) * 3 * (size_t)(nt ? nt : 1));
    if (!B->tri || !B->node || !cen) { free(cen), mk_bvh_free(B); return -1; }
    for (int t = 0; t < nt; t++) {
        B->tri[t] = t;
        for (int k = 0; k < 3; k++)
            cen[3 * (size_t)t + k] = (V[3 * (size_t)T[3 * (size_t)t] + k] + V[3 * (size_t)T[3 * (size_t)t + 1] + k] + V[3 * (size_t)T[3 * (size_t)t + 2] + k]) / 3;
    }
    if (nt) mk_bvh_split_(B, cen, 0, 0, nt, 0);
    else mk_aabb_empty(&B->node[0].box), B->node[0].first = 0, B->node[0].count = 0;
    free(cen);
    return 0;
}
/* A traversal holds at most a node's depth + 2 entries. Past depth MK_BVH_SAH_DEPTH the build splits by count, so no
   node is deeper than 200 + 28 for nt < 2^30: the stack never fills, and its guard never drops a child. */
#define MK_BVH_STACK 256
static inline const double *mk_bvh_v_(const mk_bvh *B, int t, int j) { return B->V + 3 * (size_t)B->T[3 * (size_t)t + j]; }

/* Updates every box after V moves in place. The tree must come from mk_bvh_build; T and all indices stay unchanged.
   The box of a leaf is the union of its triangles; an inner box is the union of its children. Children were allocated
   after their parent, so one reverse pass suffices. O(nt + nnode) time, O(1) space, no allocation. Returns 0 also
   for a successfully built empty mesh. Returns -1 before writing any box for a null or unbuilt tree, missing storage
   or a nonfinite coordinate used by a triangle. Repair or restore V before querying after such a refusal.
   Readers may share the finished tree; refit requires exclusive access while its bounds change. */
static inline int mk_bvh_refit(mk_bvh *B)
{
    if (!B || !B->node || !B->tri || B->nt < 0 || B->nnode <= 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 2682
        if (!B) return 0; /* a null handle treated as an empty mesh */
#elif defined(MK_MUTATE) && MK_MUTATE == 2683
        if (B && !B->nt) return 0; /* a freed tree treated as built */
#endif
        return -1;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2684
    if (!B->nt) return -1;
#else
    if (!B->nt) return 0;
#endif
    if (!B->V || !B->T) {
#if defined(MK_MUTATE) && MK_MUTATE == 2685
        return 0; /* missing mesh storage treated as unchanged geometry */
#else
        return -1;
#endif
    }
    /* Check all coordinates before modifying the first leaf. fmin and fmax alone could hide a NaN. */
    for (int t = 0; t < B->nt; t++) {
#if defined(MK_MUTATE) && MK_MUTATE == 2688
        if (t == B->nt - 1) break;
#endif
        for (int j = 0; j < 3; j++) {
            const double *v = mk_bvh_v_(B, t, j);
            for (int a = 0; a < 3; a++) {
#if defined(MK_MUTATE) && MK_MUTATE == 2686
                if (isnan(v[a])) continue;
#elif defined(MK_MUTATE) && MK_MUTATE == 2687
                if (isinf(v[a])) continue;
#elif defined(MK_MUTATE) && MK_MUTATE == 2689
                if (a == 2) continue;
#endif
                if (!isfinite(v[a])) {
#if defined(MK_MUTATE) && MK_MUTATE == 2690
                    mk_aabb_empty(&B->node[0].box); /* discard the last valid root on refusal */
#endif
                    return -1;
                }
            }
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2691
    for (int n = 0; n < B->nnode; n++) { /* parents see stale children */
#else
    for (int n = B->nnode - 1; n >= 0; n--) {
#endif
        mk_bvh_node *nd = &B->node[n];
#if defined(MK_MUTATE) && MK_MUTATE == 2692
        if (n == 0) continue;
#endif
        if (nd->count) {
#if !defined(MK_MUTATE) || MK_MUTATE != 2693
            mk_aabb_empty(&nd->box); /* a moving leaf can shrink */
#endif
            for (int i = nd->first; i < nd->first + nd->count; i++) {
                mk_aabb tb;
#if defined(MK_MUTATE) && MK_MUTATE == 2694
                if (nd->count > 1 && i == nd->first + nd->count - 1) continue;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2695
                mk_tri_box_(B->V, B->T, i, &tb); /* omit the permutation */
#elif defined(MK_MUTATE) && MK_MUTATE == 2698
                mk_aabb_empty(&tb);
                for (int j = 0; j < 2; j++) mk_aabb_add(&tb, mk_bvh_v_(B, B->tri[i], j));
#else
                mk_tri_box_(B->V, B->T, B->tri[i], &tb);
#endif
                mk_aabb_join(&nd->box, &tb);
            }
        } else {
#if defined(MK_MUTATE) && MK_MUTATE == 2697
            nd->box = B->node[nd->first + 1].box; /* omit the first child */
#else
            nd->box = B->node[nd->first].box;
#endif
#if !defined(MK_MUTATE) || MK_MUTATE != 2696
            mk_aabb_join(&nd->box, &B->node[nd->first + 1].box);
#endif
        }
    }
    return 0;
}

/* The nearest hit of the ray o + t d with t in (tmin, tmax): returns its triangle, or -1 if none, with *t and bary (may
   be NULL) */
static inline int mk_bvh_first_hit(const mk_bvh *B, const double *o, const double *d, double tmin, double tmax, double *t, double *bary)
{
    mk_ray r = mk_ray_make(o, d);
    int st[MK_BVH_STACK], sp = 0, best = -1;
    double bt = tmax, bb[3] = {0, 0, 0};
    if (!B->nt) return -1;
    st[sp++] = 0;
    while (sp) {
        const mk_bvh_node *nd = &B->node[st[--sp]];
        double te;
        if (!mk_aabb_ray(&nd->box, &r, tmin, bt, &te)) continue;
        if (nd->count) {
            for (int i = nd->first; i < nd->first + nd->count; i++) {
                int tr = B->tri[i];
                double th, b3[3];
                /* (tmin, bt]: a hit at exactly bt counts so the lower index wins a tie */
                if (mk_ray_tri(&r, mk_bvh_v_(B, tr, 0), mk_bvh_v_(B, tr, 1), mk_bvh_v_(B, tr, 2), tmin, best < 0 ? tmax : nextafter(bt, (double)INFINITY), &th, b3) &&
                    (th < bt || (th == bt && (best < 0 || tr < best))))
                    bt = th, best = tr, bb[0] = b3[0], bb[1] = b3[1], bb[2] = b3[2];
            }
        } else if (sp + 2 <= MK_BVH_STACK) {
            double t0, t1;
            int h0 = mk_aabb_ray(&B->node[nd->first].box, &r, tmin, bt, &t0), h1 = mk_aabb_ray(&B->node[nd->first + 1].box, &r, tmin, bt, &t1);
            if (h0 && h1) { /* nearer child on top */
                if (t0 <= t1) st[sp++] = nd->first + 1, st[sp++] = nd->first;
                else st[sp++] = nd->first, st[sp++] = nd->first + 1;
            } else if (h0) st[sp++] = nd->first;
            else if (h1) st[sp++] = nd->first + 1;
        }
    }
    if (best >= 0) { *t = bt; if (bary) bary[0] = bb[0], bary[1] = bb[1], bary[2] = bb[2]; }
    return best;
}
/* 1 if the ray o + t d hits anything with t in (tmin, tmax), else 0 (shadow rays) */
static inline int mk_bvh_any_hit(const mk_bvh *B, const double *o, const double *d, double tmin, double tmax)
{
    mk_ray r = mk_ray_make(o, d);
    int st[MK_BVH_STACK], sp = 0;
    if (!B->nt) return 0;
    st[sp++] = 0;
    while (sp) {
        const mk_bvh_node *nd = &B->node[st[--sp]];
        double te, th;
        if (!mk_aabb_ray(&nd->box, &r, tmin, tmax, &te)) continue;
        if (nd->count) {
            for (int i = nd->first; i < nd->first + nd->count; i++) {
                int tr = B->tri[i];
                if (mk_ray_tri(&r, mk_bvh_v_(B, tr, 0), mk_bvh_v_(B, tr, 1), mk_bvh_v_(B, tr, 2), tmin, tmax, &th, NULL)) return 1;
            }
        } else if (sp + 2 <= MK_BVH_STACK) st[sp++] = nd->first, st[sp++] = nd->first + 1;
    }
    return 0;
}
/* The number of hits with t > 0; *edge = 1 when one of them has a zero weight (on an edge or a vertex). With wind not
   NULL, *wind = the hits' facings summed (mk_ray_tri_s_): on a closed mesh (every edge run as often one way as the
   other) and a ray with no edge hit, that is the mesh's winding number at o, exactly, unless a hit's t is within
   rounding of 0. */
static inline int mk_bvh_count_wind_(const mk_bvh *B, const double *o, const double *d, int *edge, int *wind)
{
    mk_ray r = mk_ray_make(o, d);
    int st[MK_BVH_STACK], sp = 0, n = 0, w = 0;
    *edge = 0;
    if (wind) *wind = 0;
    if (!B->nt) return 0;
    st[sp++] = 0;
    while (sp) {
        const mk_bvh_node *nd = &B->node[st[--sp]];
        double te, th, b3[3];
        if (!mk_aabb_ray(&nd->box, &r, 0, (double)INFINITY, &te)) continue;
        if (nd->count) {
            for (int i = nd->first; i < nd->first + nd->count; i++) {
                int tr = B->tri[i], ex;
                if (mk_ray_tri_s_(&r, mk_bvh_v_(B, tr, 0), mk_bvh_v_(B, tr, 1), mk_bvh_v_(B, tr, 2), 0, (double)INFINITY, &th, b3, &ex)) {
                    n++, w += ex;
                    if (b3[0] == 0 || b3[1] == 0 || b3[2] == 0) *edge = 1;
                }
            }
        } else if (sp + 2 <= MK_BVH_STACK) st[sp++] = nd->first, st[sp++] = nd->first + 1;
    }
    if (wind) *wind = w;
    return n;
}
/* The number of hits of the ray o + t d with t > 0 */
static inline int mk_bvh_count_hits(const mk_bvh *B, const double *o, const double *d)
{
    int edge;
    return mk_bvh_count_wind_(B, o, d, &edge, NULL);
}
/* The triangles whose bounding boxes meet box q (closed: a shared face or corner counts): returns their count and puts
   the first cap of them in out[] (out may be NULL with cap 0, to count only) */
static inline int mk_bvh_box(const mk_bvh *B, const mk_aabb *q, int *out, int cap)
{
    int st[MK_BVH_STACK], sp = 0, n = 0;
    if (B->nt) st[sp++] = 0;
    while (sp) {
        const mk_bvh_node *nd = &B->node[st[--sp]];
        int meet = 1;
        for (int k = 0; k < 3; k++) meet &= nd->box.lo[k] <= q->hi[k] && q->lo[k] <= nd->box.hi[k];
        if (!meet) continue;
        if (nd->count) {
            for (int i = nd->first; i < nd->first + nd->count; i++) {
                mk_aabb tb;
                mk_tri_box_(B->V, B->T, B->tri[i], &tb);
                int m = 1;
                for (int k = 0; k < 3; k++) m &= tb.lo[k] <= q->hi[k] && q->lo[k] <= tb.hi[k];
#if defined(MK_MUTATE) && MK_MUTATE == 95
                m &= tb.hi[0] > q->lo[0]; /* 95: a box that only touches is lost */
#endif
                if (m) {
                    if (n < cap) out[n] = B->tri[i];
                    n++;
                }
            }
        } else if (sp + 2 <= MK_BVH_STACK) st[sp++] = nd->first, st[sp++] = nd->first + 1;
    }
    return n;
}
/* 1 if segment pq passes strictly through triangle abc's interior (Moller and Trumbore 1997, every weight and t
   strictly inside). |det| must exceed 1e-15 |pq| |ab| |ac|, so a segment nearly parallel to the plane does not
   count. */
static inline int mk_seg_tri_strict(const double *p, const double *q, const double *a, const double *b, const double *c)
{
    double d[3], e1[3], e2[3], s[3];
    for (int k = 0; k < 3; k++) d[k] = q[k] - p[k], e1[k] = b[k] - a[k], e2[k] = c[k] - a[k], s[k] = p[k] - a[k];
    double big = 0;
    for (int k = 0; k < 3; k++) big = fmax(big, fmax(fabs(d[k]), fmax(fabs(e1[k]), fmax(fabs(e2[k]), fabs(s[k])))));
#if defined(MK_MUTATE) && MK_MUTATE == 1062
    if (0) { /* planted fault 1062: never scaled */
#else
    if (big > 0x1p300 || (big > 0 && big < 0x1p-300)) {
#endif
        int e = ilogb(big);
        for (int k = 0; k < 3; k++) d[k] = scalbn(d[k], -e), e1[k] = scalbn(e1[k], -e), e2[k] = scalbn(e2[k], -e), s[k] = scalbn(s[k], -e);
    }
    const double h[3] = {d[1] * e2[2] - d[2] * e2[1], d[2] * e2[0] - d[0] * e2[2], d[0] * e2[1] - d[1] * e2[0]};
    const double det = e1[0] * h[0] + e1[1] * h[1] + e1[2] * h[2];
    if (!(fabs(det) > 1e-15 * sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) * sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]) *
                          sqrt(e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2])))
        return 0;
    const double f = 1 / det, u = f * (s[0] * h[0] + s[1] * h[1] + s[2] * h[2]);
    if (u <= 0 || u >= 1) return 0;
    const double qq[3] = {s[1] * e1[2] - s[2] * e1[1], s[2] * e1[0] - s[0] * e1[2], s[0] * e1[1] - s[1] * e1[0]};
    const double v = f * (d[0] * qq[0] + d[1] * qq[1] + d[2] * qq[2]);
    if (v <= 0 || u + v >= 1) return 0;
    const double t = f * (e2[0] * qq[0] + e2[1] * qq[1] + e2[2] * qq[2]);
    return t > 0 && t < 1;
}
/* 1 if faces X and Y (corner indices into V) cross: they share no corner, and an edge of one goes strictly through the
   other */
static inline int mk_tri_cross(const double *V, const int *X, const int *Y)
{
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            if (X[i] == Y[j]) return 0;
    for (int k = 0; k < 3; k++)
        if (mk_seg_tri_strict(V + 3 * (size_t)X[k], V + 3 * (size_t)X[(k + 1) % 3], V + 3 * (size_t)Y[0], V + 3 * (size_t)Y[1], V + 3 * (size_t)Y[2]) ||
            mk_seg_tri_strict(V + 3 * (size_t)Y[k], V + 3 * (size_t)Y[(k + 1) % 3], V + 3 * (size_t)X[0], V + 3 * (size_t)X[1], V + 3 * (size_t)X[2]))
            return 1;
    return 0;
}
/* The number of crossing face pairs (mk_tri_cross) in B's mesh, each counted once. With mark (a byte per face) not
   NULL, only the pairs with at least one marked face: a local count, e.g. near a seam or a changed region. Candidates
   come from the tree's box query. Returns -1 when out of memory. */
static inline long mk_bvh_crossings(const mk_bvh *B, const unsigned char *mark)
{
    int cap = 64, *buf = malloc(sizeof *buf * (size_t)cap);
    long np = 0;
    if (!buf) return -1;
    for (int t = 0; t < B->nt; t++) {
        if (mark && !mark[t]) continue;
        mk_aabb bx;
        mk_tri_box_(B->V, B->T, t, &bx);
        int n = mk_bvh_box(B, &bx, buf, cap);
        if (n > cap) {
            int *b2 = realloc(buf, sizeof *b2 * (size_t)n);
            if (!b2) { free(buf); return -1; }
            buf = b2, cap = n, n = mk_bvh_box(B, &bx, buf, cap);
        }
        for (int i = 0; i < n; i++) {
            const int u = buf[i];
#if defined(MK_MUTATE) && MK_MUTATE == 206
            if (u <= t) continue; /* 206: a marked face's pairs with a lower-indexed unmarked face are lost */
#else
            if (u == t || (u < t && (!mark || mark[u]))) continue; /* counted from u */
#endif
            np += mk_tri_cross(B->V, B->T + 3 * (size_t)t, B->T + 3 * (size_t)u);
        }
    }
    free(buf);
    return np;
}
/* bd widened by the rounding a triangle's computed squared distance may carry (e = 16 u of the largest coordinate in
   play: the root box's and p's, which bound every node's), so ties are not pruned. e is set once a query; the bound
   changes only with bd. */
static inline double mk_near_slack_(double bd, double e) { return bd + 2 * sqrt(bd) * e + e * e; }
/* The closest point q on the mesh to p, closer than sqrt(maxd2): returns its squared distance and *tri, or maxd2 and
   *tri = -1 (q untouched) if there is none. Ties go to the lower triangle index. mk_bvh_nearest_lab takes only the
   triangles t with lab[t] >= 0 and lab[t] != skip (lab NULL: all of them). */
static inline double mk_bvh_nearest_lab(const mk_bvh *B, const double *p, double maxd2, const int *lab, int skip, int *tri, double *q)
{
    int st[MK_BVH_STACK], sp = 0, best = -1;
    double bd = maxd2, e = 0, bs;
    if (B->nt) {
        double x = 0;
        for (int k = 0; k < 3; k++) x = fmax(x, fmax(fabs(p[k]), fmax(fabs(B->node[0].box.lo[k]), fabs(B->node[0].box.hi[k]))));
        e = 0x1p-49 * x, st[sp++] = 0;
    }
    bs = mk_near_slack_(bd, e);
    while (sp) {
        const mk_bvh_node *nd = &B->node[st[--sp]];
#if defined(MK_MUTATE) && MK_MUTATE == 93
        if ((void)bs, mk_aabb_dist2(&nd->box, p) > 0.25 * bd) continue;
#else
        if (mk_aabb_dist2(&nd->box, p) > bs) continue;
#endif
        if (nd->count) {
            for (int i = nd->first; i < nd->first + nd->count; i++) {
                int tr = B->tri[i];
                if (lab && (lab[tr] < 0 || lab[tr] == skip)) continue;
                double w[3], c[3], d2 = mk_closest_pt_tri(p, mk_bvh_v_(B, tr, 0), mk_bvh_v_(B, tr, 1), mk_bvh_v_(B, tr, 2), w, c);
                if (d2 < bd || (d2 == bd && best >= 0 && tr < best)) bd = d2, bs = mk_near_slack_(bd, e), best = tr, q[0] = c[0], q[1] = c[1], q[2] = c[2];
            }
        } else if (sp + 2 <= MK_BVH_STACK) {
            double d0 = mk_aabb_dist2(&B->node[nd->first].box, p), d1 = mk_aabb_dist2(&B->node[nd->first + 1].box, p);
            if (d0 <= d1) st[sp++] = nd->first + 1, st[sp++] = nd->first; /* nearer child on top */
            else st[sp++] = nd->first, st[sp++] = nd->first + 1;
        }
    }
    *tri = best;
    return bd;
}
static inline double mk_bvh_nearest(const mk_bvh *B, const double *p, double maxd2, int *tri, double *q)
{
    return mk_bvh_nearest_lab(B, p, maxd2, NULL, 0, tri, q);
}
static inline double mk_winding_number(const double *V, const int *T, int nt, const double *p);
/* 1 if p is inside the closed mesh, else 0: ray parity along three fixed, unaligned directions. A ray with a hit on an
   edge or a vertex may count one crossing twice, so it does not vote; the clean rays decide when they agree, otherwise
   the winding number does (|w| > 0.5, so either orientation of the mesh works). */
static inline int mk_bvh_inside(const mk_bvh *B, const double *p)
{
    static const double dirs[3][3] = {{0.5773502691896258, 0.5773502691896258, 0.5773502691896258},
                                      {-0.3015113445777636, 0.9045340337332909, 0.3015113445777636},
                                      {0.2672612419124244, -0.5345224838248488, 0.8017837257372732}};
    int in = 0, out = 0;
    for (int k = 0; k < 3; k++) {
        int edge, c = mk_bvh_count_wind_(B, p, dirs[k], &edge, NULL);
        if (!edge) in += c & 1, out += !(c & 1);
    }
    if (in && !out) return 1;
    if (out && !in) return 0;
    return fabs(mk_winding_number(B->V, B->T, B->nt, p)) > 0.5; /* either orientation, like the parity and mk_sdf */
}
/* 1 when triangle abc has zero area exactly (its corners on one line, two or three of them at one place included),
   else 0: the orientations of its corners in the three coordinate planes all 0 (mk_orient2: exact where every
   coordinate is 0 or of magnitude 2^-480 to 2^500; outside that a triangle whose products of coordinates underflow may
   be taken as flat). Out of line: rare, and inlined it slowed mk_winding_number by a tenth. */
MK_COLD_ static int mk_tri_flat_(const double *a, const double *b, const double *c)
{
    if (mk_orient2(a, b, c) || mk_orient2(a + 1, b + 1, c + 1)) return 0;
    const double a2[2] = {a[2], a[0]}, b2[2] = {b[2], b[0]}, c2[2] = {c[2], c[0]};
    return !mk_orient2(a2, b2, c2);
}
/* Displacements for a solid angle. A common power of two cancels in atan2. */
static inline void mk_solid_angle_vectors_(const double *a, const double *b, const double *c, const double *p,
                                           double A[3], double Bv[3], double C[3])
{
    for (int k = 0; k < 3; k++) A[k] = a[k] - p[k], Bv[k] = b[k] - p[k], C[k] = c[k] - p[k];
    double big = 0;
    for (int k = 0; k < 3; k++) big = fmax(big, fmax(fabs(A[k]), fmax(fabs(Bv[k]), fabs(C[k]))));
#if defined(MK_MUTATE) && MK_MUTATE == 1062
    if (0) { /* planted fault 1062: never scaled */
#else
    if (big > 0x1p300 || (big > 0 && big < 0x1p-300)) {
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 1124) /* scale only after subtraction */
        if (isinf(big)) { /* Opposite finite coordinates overflowed when subtracted. */
            for (int k = 0; k < 3; k++) {
                const double pk = 0x1p-1023 * p[k];
                A[k] = 0x1p-1023 * a[k] - pk, Bv[k] = 0x1p-1023 * b[k] - pk, C[k] = 0x1p-1023 * c[k] - pk;
            }
        } else
#endif
        {
            const int e = ilogb(big);
            for (int k = 0; k < 3; k++) A[k] = scalbn(A[k], -e), Bv[k] = scalbn(Bv[k], -e), C[k] = scalbn(C[k], -e);
        }
    }
}

/* The generalized winding number of the mesh at p (the sum of solid angles, Van Oosterom and Strackee 1983): 1 inside a
   closed outward surface (-1 for an inward one), 0 outside, fractional for an open one. A triangle of zero area (its
   corners on one line, exactly) adds 0, where its formula would give rounding alone, up to half a turn near its line;
   every other triangle adds its formula's value. O(triangles), no tree needed. */
static inline double mk_winding_number(const double *V, const int *T, int nt, const double *p)
{
    double s = 0;
    for (int t = 0; t < nt; t++) {
        const double *a = V + 3 * (size_t)T[3 * (size_t)t], *b = V + 3 * (size_t)T[3 * (size_t)t + 1], *c = V + 3 * (size_t)T[3 * (size_t)t + 2];
        double A[3], Bv[3], C[3];
        mk_solid_angle_vectors_(a, b, c, p, A, Bv, C);
        double la = sqrt(A[0] * A[0] + A[1] * A[1] + A[2] * A[2]), lb = sqrt(Bv[0] * Bv[0] + Bv[1] * Bv[1] + Bv[2] * Bv[2]), lc = sqrt(C[0] * C[0] + C[1] * C[1] + C[2] * C[2]);
        double num = A[0] * (Bv[1] * C[2] - Bv[2] * C[1]) - A[1] * (Bv[0] * C[2] - Bv[2] * C[0]) + A[2] * (Bv[0] * C[1] - Bv[1] * C[0]);
        double den = la * lb * lc + (A[0] * Bv[0] + A[1] * Bv[1] + A[2] * Bv[2]) * lc + (Bv[0] * C[0] + Bv[1] * C[1] + Bv[2] * C[2]) * la + (C[0] * A[0] + C[1] * A[1] + C[2] * A[2]) * lb;
        /* a flat triangle's num is rounding alone, at most about 10 2^-53 la lb lc (and underflow's, below 2^-1000):
           only a num that small is asked whether its triangle is flat */
#if defined(MK_MUTATE) && MK_MUTATE == 991
        (void)mk_tri_flat_; /* 991: zero-area triangles summed as any other */
#else
        if (fabs(num) <= 0x1p-48 * (la * lb * lc) + 0x1p-1000 && mk_tri_flat_(a, b, c)) continue;
#endif
        s += 2 * atan2(num, den);
    }
#if defined(MK_MUTATE) && MK_MUTATE == 94
    return -s / (4 * 3.14159265358979323846);
#else
    return s / (4 * 3.14159265358979323846);
#endif
}

/* Many queries at once, on OpenMP threads when the caller builds with -fopenmp (mk_par.h): blocks of MK_GEOM_QBLK
   points handed out as threads come free. Each answer is the one the single call gives for that point, bit for bit. */
enum { MK_GEOM_QBLK = 64 };
/* the serial forms on points [i0, i1) */
static inline void mk_bvh_nearest_blk_(const mk_bvh *B, const double *P, double maxd2, double *d2, int *tri, double *q, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double c[3];
        int t;
        const double d = mk_bvh_nearest(B, P + 3 * i, maxd2, &t, c);
        if (d2) d2[i] = d;
        if (tri) tri[i] = t;
        if (q && t >= 0) q[3 * i] = c[0], q[3 * i + 1] = c[1], q[3 * i + 2] = c[2];
    }
}
static inline void mk_bvh_inside_blk_(const mk_bvh *B, const double *P, int *in, long i0, long i1)
{
    for (long i = i0; i < i1; i++) in[i] = mk_bvh_inside(B, P + 3 * i);
}
static inline void mk_winding_blk_(const double *V, const int *T, int nt, const double *P, double *w, long i0, long i1)
{
    for (long i = i0; i < i1; i++) w[i] = mk_winding_number(V, T, nt, P + 3 * i);
}
/* for n points P[3 n]: d2[i] and tri[i] as mk_bvh_nearest gives them for P + 3 i, and q[3 i] the point when tri[i] >= 0
   (left as it was otherwise, as the single call leaves it); any of d2, tri, q may be NULL */
static inline void mk_bvh_nearest_many(const mk_bvh *B, const double *P, long n, double maxd2, double *d2, int *tri, double *q)
{
#if defined(MK_MUTATE) && MK_MUTATE == 97
    /* 97: points cut by the thread count, each piece's last point left out */
    MK_PAR_CUT_(n, i0, i1, mk_bvh_nearest_blk_(B, P, maxd2, d2, tri, q, i0, i1));
#else
    const long nb = n > 0 ? (n + MK_GEOM_QBLK - 1) / MK_GEOM_QBLK : 0;
    MK_OMP_(omp parallel for schedule(dynamic, 1) if(nb > 1))
    for (long b = 0; b < nb; b++) mk_bvh_nearest_blk_(B, P, maxd2, d2, tri, q, b * MK_GEOM_QBLK, (b + 1) * MK_GEOM_QBLK < n ? (b + 1) * MK_GEOM_QBLK : n);
#endif
}
/* in[i] = mk_bvh_inside(B, P + 3 i) */
static inline void mk_bvh_inside_many(const mk_bvh *B, const double *P, long n, int *in)
{
#if defined(MK_MUTATE) && MK_MUTATE == 98
    /* 98: points cut by the thread count, each piece's last point left out */
    MK_PAR_CUT_(n, i0, i1, mk_bvh_inside_blk_(B, P, in, i0, i1));
#else
    const long nb = n > 0 ? (n + MK_GEOM_QBLK - 1) / MK_GEOM_QBLK : 0;
    MK_OMP_(omp parallel for schedule(dynamic, 1) if(nb > 1))
    for (long b = 0; b < nb; b++) mk_bvh_inside_blk_(B, P, in, b * MK_GEOM_QBLK, (b + 1) * MK_GEOM_QBLK < n ? (b + 1) * MK_GEOM_QBLK : n);
#endif
}
/* w[i] = mk_winding_number(V, T, nt, P + 3 i); O(triangles) each, so each point is its own block */
static inline void mk_winding_number_many(const double *V, const int *T, int nt, const double *P, long n, double *w)
{
#if defined(MK_MUTATE) && MK_MUTATE == 96
    /* 96: each point's sum split over the threads by OpenMP's reduction(+:), so its order follows the thread count */
    for (long i = 0; i < n; i++) {
        const double *p = P + 3 * i;
        double s = 0;
        MK_OMP_(omp parallel for schedule(static) reduction(+:s))
        for (int t = 0; t < nt; t++) {
            double A[3], Bv[3], C[3];
            for (int k = 0; k < 3; k++) A[k] = V[3 * (size_t)T[3 * (size_t)t] + k] - p[k], Bv[k] = V[3 * (size_t)T[3 * (size_t)t + 1] + k] - p[k], C[k] = V[3 * (size_t)T[3 * (size_t)t + 2] + k] - p[k];
            double la = sqrt(A[0] * A[0] + A[1] * A[1] + A[2] * A[2]), lb = sqrt(Bv[0] * Bv[0] + Bv[1] * Bv[1] + Bv[2] * Bv[2]), lc = sqrt(C[0] * C[0] + C[1] * C[1] + C[2] * C[2]);
            double num = A[0] * (Bv[1] * C[2] - Bv[2] * C[1]) - A[1] * (Bv[0] * C[2] - Bv[2] * C[0]) + A[2] * (Bv[0] * C[1] - Bv[1] * C[0]);
            double den = la * lb * lc + (A[0] * Bv[0] + A[1] * Bv[1] + A[2] * Bv[2]) * lc + (Bv[0] * C[0] + Bv[1] * C[1] + Bv[2] * C[2]) * la + (C[0] * A[0] + C[1] * A[1] + C[2] * A[2]) * lb;
            s += 2 * atan2(num, den);
        }
        w[i] = s / (4 * 3.14159265358979323846);
    }
#else
    MK_OMP_(omp parallel for schedule(dynamic, 1) if(n > 1))
    for (long i = 0; i < n; i++) mk_winding_blk_(V, T, nt, P, w, i, i + 1);
#endif
}
#endif
