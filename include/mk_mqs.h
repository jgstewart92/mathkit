/* mathkit: magnetoquasistatics of thin wires. Where the wavelength is long against the whole setup (a few metres at
   3 MHz, where the wavelength is 100 m), the magnetic field follows the currents without delay: it is the Biot-Savart
   field of the currents, and two circuits couple through their mutual inductance by Neumann's formula
   M = mu0 / (4 pi) oint oint dl1 . dl2 / R. Here:
   - the complete elliptic integrals K(m) and E(m), m = k^2 < 1, by the arithmetic-geometric mean (DLMF 19.8.1, 19.8.5,
     19.8.6);
   - closed forms: the field of a circular ring at any point (elliptic integrals; on the axis mu0 I a^2 / (2 (a^2 + z^2)
     ^(3/2))) and Maxwell's mutual inductance of two coaxial rings;
   - the field of a straight filament segment (closed form) and of a point magnetic dipole;
   - the partial mutual inductance of two straight filaments, or of two round wires with the thin-wire kernel
     1 / sqrt(R^2 + ra rb) (consistent with the self term below): the inner Neumann integral in closed form
     (int dl / R = ln((R1 + R2 + L) / (R1 + R2 - L)), R1 + R2 - L summed from two cancellation-free parts), the outer
     one adaptive (mk_quad_adapt, so touching segments' log end singularity is taken); 0 for perpendicular ones;
   - the partial self-inductance of a straight round wire whose current runs on its surface (the high-frequency, skin
     limit): two parallel filaments of length l at the circle's geometric mean distance r from each other,
     mu0 / (2 pi) (l asinh(l / r) - sqrt(l^2 + r^2) + r), which is int_0^l int_0^l ds dt / sqrt((s - t)^2 + r^2) in
     closed form; its error against the exact tube is of order (r / l)^2;
   - a network of straight branches with mesh currents (a partial element equivalent circuit, Ruehli 1974): branch
     resistance plus j omega times partial inductance, driven by source filaments of given currents, optionally above
     or below one perfectly conducting plane z = z0 (each segment's image: the mirrored segment carrying -I);
   - the quasistatic field of an infinite line current parallel to a layered conducting ground (each layer's
     conductivity, relative permeability and thickness; the reflection coefficient by the transverse-electric
     recursion, the Sommerfeld-Carson integral over the spectral variable), with an optional thin conducting sheet
     (a water film) between the source and the observer, its multiple reflections with the ground included.
   Displacement current is left out everywhere (that is what quasistatic means): the ground recursion uses
   u = sqrt(lambda^2 + j omega mu sigma). SI units; mu0 = 4 pi 1e-7 H/m (measured since 2019, and within 1e-9 of it).
   Header only, C23. */
#ifndef MK_MQS_H
#define MK_MQS_H
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "mk_quad.h"
#include "mk_zlin.h"

#define MK_MQS_PI 3.14159265358979323846
#define MK_MQS_MU0 (4e-7 * MK_MQS_PI)

/* mk_ellipke with mc = 1 - m given apart, for an m within rounding of 1 */
static inline int mk_mqs_ellipke_(double m, double mc, double *K, double *E)
{
    if (K) *K = (double)NAN;
    if (E) *E = (double)NAN;
    if (!isfinite(m) || !(mc > 0)) return -1;
    double a = 1.0, b = sqrt(mc);
#if defined(MK_MUTATE) && MK_MUTATE == 2869
    double w = 1.0, sum = w * m;
#else
    double w = 0.5, sum = w * m; /* 2^(n-1) c_n^2 with c_0^2 = m */
#endif
    for (int it = 0; it < 64; it++) {
        double an = 0.5 * (a + b), bn = sqrt(a * b), cn = 0.5 * (a - b);
        /* once a and b agree to rounding, a - b is rounding, and w doubling each pass would build it up (8e-14 in E
           at m = 1/2 with a 1e-17 stop): stop first; the true c_n there is below 1e-15 a and its term below 1e-28 */
#if defined(MK_MUTATE) && MK_MUTATE == 2870
        if (it == 2) break;
#endif
        if (fabs(cn) <= 1e-15 * a) break;
        a = an, b = bn, w *= 2.0;
        sum += w * cn * cn;
    }
    double k = MK_MQS_PI / (2.0 * a);
    if (K) *K = k;
    if (E) *E = k * (1.0 - sum);
    return 0;
}

/* K(m) and E(m) for m = k^2 < 1 (m may be negative); 0, or -1 for m >= 1 or not finite (both NaN). Quadratic
   convergence: at most 7 means for m <= 1 - 1e-15. Near m = 1 E's relative rounding error grows like K / E eps. */
static inline int mk_ellipke(double m, double *K, double *E) { return mk_mqs_ellipke_(m, 1.0 - m, K, E); }

/* 1 - m of two rings (or a ring and a point) of radii a and b, d apart along the axis, whose m = 4 a b / dp: for a near
   pair from its own sum of squares, where 1 - m has lost digits (all of them within 1e-8 radii) */
static inline double mk_mqs_near_(double m, double dm, double dp)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2896
    (void)dm, (void)dp;
    return 1.0 - m; /* planted fault: only the difference */
#else
    return 1.0 - m < 0x1p-10 ? dm / dp : 1.0 - m;
#endif
}

/* The field of a ring of radius a > 0 carrying cur (counterclockwise seen from +z), centred on the origin in the plane
   z = 0, at cylindrical (rho >= 0, z): *brho and *bz in T. 0, or -1 on the wire or for bad input (both NaN). */
static inline int mk_mqs_ring_b(double a, double cur, double rho, double z, double *brho, double *bz)
{
    *brho = (double)NAN, *bz = (double)NAN;
    double dm = (a - rho) * (a - rho) + z * z, dp = (a + rho) * (a + rho) + z * z;
    if (!(a > 0) || !(rho >= 0) || !isfinite(z) || !isfinite(cur) || !(dm > 0)) return -1;
    double K, E, c = MK_MQS_MU0 * cur / (2.0 * MK_MQS_PI * sqrt(dp));
    const double m = 4.0 * a * rho / dp, mc = mk_mqs_near_(m, dm, dp);
    if (mk_mqs_ellipke_(m, mc, &K, &E)) return -1;
    double in = mc < 0x1p-10 ? (a - rho) * (a + rho) - z * z : a * a - rho * rho - z * z;
#if defined(MK_MUTATE) && MK_MUTATE == 2897
    in = a * a - rho * rho - z * z; /* planted fault: beside the wire a small difference of squares */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2871
    *bz = c * (K - in / dm * E);
#else
    *bz = c * (K + in / dm * E);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2890
    if (rho < 1e-6 * a) { /* 2890: the bracket used where it has lost four digits */
#else
    if (rho < 1e-4 * a) { /* the bracket cancels like rho^2: its first term instead (error of order (rho / a)^2) */
#endif
        double s = a * a + z * z;
        *brho = 3.0 * MK_MQS_MU0 * cur * a * a * z * rho / (4.0 * s * s * sqrt(s));
    } else {
#if defined(MK_MUTATE) && MK_MUTATE == 2872
        *brho = c / rho * (-K + (a * a + rho * rho + z * z) / dm * E);
#else
        *brho = c * z / rho * (-K + (a * a + rho * rho + z * z) / dm * E);
#endif
    }
    return 0;
}

/* Maxwell's mutual inductance of two coaxial rings of radii a, b > 0 whose planes are d apart, in H; NaN for bad input
   or touching rings. The bracket cancels like k^3 / 16 pi: the relative rounding error is about 1e-16 / k^3, k^2 =
   4 a b / ((a + b)^2 + d^2) (1e-13 at k^2 = 0.01). */
static inline double mk_mqs_coax_mutual(double a, double b, double d)
{
    double dp = (a + b) * (a + b) + d * d, m = 4.0 * a * b / dp, K, E;
    if (!(a > 0) || !(b > 0) || !isfinite(d) ||
        mk_mqs_ellipke_(m, mk_mqs_near_(m, (a - b) * (a - b) + d * d, dp), &K, &E)) return (double)NAN;
    double k = sqrt(m);
#if defined(MK_MUTATE) && MK_MUTATE == 2873
    return MK_MQS_MU0 * sqrt(a * b) * ((2.0 / k + k) * K - 2.0 / k * E);
#else
    return MK_MQS_MU0 * sqrt(a * b) * ((2.0 / k - k) * K - 2.0 / k * E);
#endif
}

/* The field at p of a straight filament from a to b carrying cur from a to b, added to B[3]. 0; 1 for p on the
   segment's line within its span (nothing added); -1 for a zero-length segment or a non-finite input. */
static inline int mk_mqs_seg_b(const double a[3], const double b[3], double cur, const double p[3], double B[3])
{
    double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, r1[3] = {p[0] - a[0], p[1] - a[1], p[2] - a[2]};
    double r2[3] = {p[0] - b[0], p[1] - b[1], p[2] - b[2]};
    double len = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
    if (!(len > 0) || !isfinite(len) || !isfinite(cur) || !isfinite(r1[0] + r1[1] + r1[2])) return -1;
    u[0] /= len, u[1] /= len, u[2] /= len;
#if defined(MK_MUTATE) && MK_MUTATE == 2874
    double c[3] = {r1[1] * u[2] - r1[2] * u[1], r1[2] * u[0] - r1[0] * u[2], r1[0] * u[1] - r1[1] * u[0]};
#else
    double c[3] = {u[1] * r1[2] - u[2] * r1[1], u[2] * r1[0] - u[0] * r1[2], u[0] * r1[1] - u[1] * r1[0]};
#endif
    double rho2 = c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
    double n1 = sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]), n2 = sqrt(r2[0] * r2[0] + r2[1] * r2[1] + r2[2] * r2[2]);
    double t1 = u[0] * r1[0] + u[1] * r1[1] + u[2] * r1[2];
    if (rho2 <= 1e-30 * len * len) return (t1 >= 0 && t1 <= len) ? 1 : 0; /* on the line: no field off the span */
#if defined(MK_MUTATE) && MK_MUTATE == 2875
    double t2 = u[0] * r1[0] + u[1] * r1[1] + u[2] * r1[2]; n2 = n1;
#else
    double t2 = u[0] * r2[0] + u[1] * r2[1] + u[2] * r2[2];
#endif
    /* (t1 / n1 - t2 / n2) / rho2. Past an end the two terms nearly agree for a p beside the line, so there the same
       without the subtraction (n^2 = t^2 + rho2): len (t1 + t2) / (n1 n2 (t1 n2 + t2 n1)) */
#if defined(MK_MUTATE) && MK_MUTATE == 2889
    double g = (t1 / n1 - t2 / n2) / rho2;
#else
    double g = t1 * t2 > 0 ? len * (t1 + t2) / (n1 * n2 * (t1 * n2 + t2 * n1)) : (t1 / n1 - t2 / n2) / rho2;
#endif
    double f = MK_MQS_MU0 * cur / (4.0 * MK_MQS_PI) * g;
    B[0] += f * c[0], B[1] += f * c[1], B[2] += f * c[2];
    return 0;
}

/* The field at p of a point magnetic dipole of moment m (A m^2) at r0, added to B[3]; -1 at the dipole itself. */
static inline int mk_mqs_dipole_b(const double m[3], const double r0[3], const double p[3], double B[3])
{
    double r[3] = {p[0] - r0[0], p[1] - r0[1], p[2] - r0[2]};
    double d2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    if (!(d2 > 0) || !isfinite(d2)) return -1;
    double d = sqrt(d2), md = (m[0] * r[0] + m[1] * r[1] + m[2] * r[2]) / d2, f = MK_MQS_MU0 / (4.0 * MK_MQS_PI * d2 * d);
#if defined(MK_MUTATE) && MK_MUTATE == 2876
    for (int i = 0; i < 3; i++) B[i] += f * (2.0 * r[i] * md - m[i]);
#else
    for (int i = 0; i < 3; i++) B[i] += f * (3.0 * r[i] * md - m[i]);
#endif
    return 0;
}

/* int over segment b0-b1 of dl / |x - y|, the inner Neumann integral: ln((R1 + R2 + L) / (R1 + R2 - L)); R1 + R2 - L
   from (R1 - t) + (R2 - (L - t)), each in its cancellation-free form. +inf on the segment. */
static inline double mk_mqs_seg_potential_(const double x[3], const double b0[3], const double u[3], double len, double eps2)
{
    double r[3] = {x[0] - b0[0], x[1] - b0[1], x[2] - b0[2]};
    double t = u[0] * r[0] + u[1] * r[1] + u[2] * r[2];
    double c0 = u[1] * r[2] - u[2] * r[1], c1 = u[2] * r[0] - u[0] * r[2], c2 = u[0] * r[1] - u[1] * r[0];
    double rho2 = c0 * c0 + c1 * c1 + c2 * c2 + eps2, s = len - t; /* 1 / sqrt(R^2 + eps2): the wire kernel */
    double r1 = sqrt(t * t + rho2), r2 = sqrt(s * s + rho2);
#if defined(MK_MUTATE) && MK_MUTATE == 2878
    double d1 = t > 0 ? rho2 / (r1 + r2 + len) : r1 - t;
#else
    double d1 = t > 0 ? rho2 / (r1 + t) : r1 - t;
#endif
    double d2 = s > 0 ? rho2 / (r2 + s) : r2 - s, den = d1 + d2;
    if (!(den > 0)) return (double)INFINITY;
    return log((r1 + r2 + len) / den);
}

typedef struct { const double *a0, *ua, *b0, *ub; double lb, eps2; } mk_mqs_nctx_;
static inline double mk_mqs_nf_(double s, void *v)
{
    const mk_mqs_nctx_ *c = v;
    double x[3] = {c->a0[0] + s * c->ua[0], c->a0[1] + s * c->ua[1], c->a0[2] + s * c->ua[2]};
    return mk_mqs_seg_potential_(x, c->b0, c->ub, c->lb, c->eps2);
}

static inline double mk_mqs_mutual_(const double a0[3], const double a1[3], const double b0[3], const double b1[3], double eps2)
{
    double ua[3] = {a1[0] - a0[0], a1[1] - a0[1], a1[2] - a0[2]}, ub[3] = {b1[0] - b0[0], b1[1] - b0[1], b1[2] - b0[2]};
    double la = sqrt(ua[0] * ua[0] + ua[1] * ua[1] + ua[2] * ua[2]), lb = sqrt(ub[0] * ub[0] + ub[1] * ub[1] + ub[2] * ub[2]);
    if (!isfinite(la) || !isfinite(lb) || !(eps2 >= 0)) return (double)NAN;
    if (!(la > 0) || !(lb > 0)) return 0.0;
    for (int i = 0; i < 3; i++) ua[i] /= la, ub[i] /= lb;
#if defined(MK_MUTATE) && MK_MUTATE == 2877
    double dot = fabs(ua[0] * ub[0] + ua[1] * ub[1] + ua[2] * ub[2]);
#else
    double dot = ua[0] * ub[0] + ua[1] * ub[1] + ua[2] * ub[2];
#endif
    if (fabs(dot) < 1e-15) return 0.0;
    mk_mqs_nctx_ c = {a0, ua, b0, ub, lb, eps2}; /* the outer integral over the shorter segment */
    double lo = la;
    if (la > lb) c = (mk_mqs_nctx_){b0, ub, a0, ua, la, eps2}, lo = lb;
    double err = 0;
    int st = 0;
    double v = mk_quad_adapt(mk_mqs_nf_, &c, 0.0, lo, 0.0, 1e-11, 400, &err, &st);
    if (st != 0 || !isfinite(v)) { /* a crossing on one of the rule's points: split where the two lines pass closest */
        const double n2 = 1.0 - dot * dot, e[3] = {c.b0[0] - c.a0[0], c.b0[1] - c.a0[1], c.b0[2] - c.a0[2]};
        const double ea = e[0] * c.ua[0] + e[1] * c.ua[1] + e[2] * c.ua[2], eb = e[0] * c.ub[0] + e[1] * c.ub[1] + e[2] * c.ub[2];
        const double at = (ea - dot * eb) / n2; /* n2 = 0 for parallel ones: no such point */
        if (!(n2 > 0) || !(at > 0 && at < lo)) return (double)NAN;
        v = mk_quad_adapt(mk_mqs_nf_, &c, 0.0, at, 0.0, 1e-11, 400, &err, &st);
        if (st == 0) v += mk_quad_adapt(mk_mqs_nf_, &c, at, lo, 0.0, 1e-11, 400, &err, &st);
#if defined(MK_MUTATE) && MK_MUTATE == 2898
        st = 1; /* planted fault: one attempt */
#endif
        if (st != 0 || !isfinite(v)) return (double)NAN;
    }
    return MK_MQS_MU0 / (4.0 * MK_MQS_PI) * dot * v;
}

/* Partial mutual inductance of the straight filaments a0-a1 and b0-b1 (each oriented from its first point), in H:
   mu0 / (4 pi) (ua . ub) int_a int_b ds dt / R. 0 for perpendicular or zero-length ones; NaN if the adaptive outer
   integral misses its tolerance (relative 1e-11 in 400 intervals) or for collinear segments that overlap (the integral
   diverges; that of two segments crossing at an angle is finite and comes back). An overlap under about 1e-11 of the
   length is below the integral's tolerance: those come back as touching end to end. */
static inline double mk_mqs_seg_mutual(const double a0[3], const double a1[3], const double b0[3], const double b1[3])
{
    return mk_mqs_mutual_(a0, a1, b0, b1, 0.0);
}

/* The same for two round wires of radii ra, rb >= 0 whose currents run on their surfaces, with the thin-wire kernel
   1 / sqrt(R^2 + ra rb): a wire with itself gives exactly mk_mqs_par_mutual(l, r), touching pieces of one straight
   wire add up to the whole (the plain filament kernel overstates each touching pair by about mu0 / (2 pi) r / 2), and
   wires d apart differ from filaments by order ra rb / d^2. */
static inline double mk_mqs_wire_mutual(const double a0[3], const double a1[3], double ra, const double b0[3], const double b1[3], double rb)
{
    if (!(ra >= 0) || !(rb >= 0)) return (double)NAN;
    return mk_mqs_mutual_(a0, a1, b0, b1, ra * rb);
}

/* Two parallel filaments of equal length l > 0, side by side at distance d > 0 (ends aligned): mu0 / (2 pi) (l asinh
   (l / d) - sqrt(l^2 + d^2) + d), in H. With d = r it is the partial self-inductance of a round wire of radius r whose
   current runs on its surface (geometric mean distance of a circle from itself: r). NaN for bad input. */
static inline double mk_mqs_par_mutual(double l, double d)
{
    if (!(l > 0) || !(d > 0) || !isfinite(l) || !isfinite(d)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 2879
    return MK_MQS_MU0 / (2.0 * MK_MQS_PI) * (l * asinh(l / d) - sqrt(l * l + d * d));
#else
    return MK_MQS_MU0 / (2.0 * MK_MQS_PI) * (l * asinh(l / d) - sqrt(l * l + d * d) + d);
#endif
}

/* A straight branch: endpoints, wire radius (m, for its self term only) and resistance per metre (ohm/m). */
typedef struct { double a[3], b[3], radius, rpm; } mk_mqs_branch;

static inline void mk_mqs_mirror_(const double p[3], double z0, double q[3]) { q[0] = p[0], q[1] = p[1], q[2] = 2.0 * z0 - p[2]; }

/* mutual of segment i with segment j, less that with j's image in the plane z = *zp (when zp): a mirrored segment with
   its current reversed */
static inline double mk_mqs_pm_(const double a0[3], const double a1[3], const double b0[3], const double b1[3], double eps2, const double *zp)
{
    double m = mk_mqs_mutual_(a0, a1, b0, b1, eps2);
    if (zp) {
        double c0[3], c1[3];
        mk_mqs_mirror_(b0, *zp, c0), mk_mqs_mirror_(b1, *zp, c1);
#if defined(MK_MUTATE) && MK_MUTATE == 2881
        m += mk_mqs_mutual_(a0, a1, c0, c1, eps2);
#else
        m -= mk_mqs_mutual_(a0, a1, c0, c1, eps2);
#endif
    }
    return m;
}

/* 1 when no mesh is a sum of others (or of none: a branch there and back): the rank of the mesh list's matrix of +-1, by elimination
   with the largest pivot; 0 when one is, -1 for no memory */
static inline int mk_mqs_independent_(int nb, int nm, const int *mstart, const int *mbr)
{
    if (nm > nb) return 0;
    double *a = calloc((size_t)nm * (size_t)nb, sizeof *a);
    if (!a) return -1;
    for (int m = 0; m < nm; m++)
        for (int p = mstart[m]; p < mstart[m + 1]; p++) a[(size_t)m * nb + abs(mbr[p]) - 1] += mbr[p] > 0 ? 1.0 : -1.0;
    int ok = 1;
    for (int m = 0; m < nm && ok; m++) { /* row m's largest entry clears its column in the rows below */
        double *r = a + (size_t)m * nb, big = 0;
        int c = 0;
        for (int j = 0; j < nb; j++) if (fabs(r[j]) > big) big = fabs(r[j]), c = j;
        if (!(big > 1e-9)) { ok = 0; break; }
        for (int k = m + 1; k < nm; k++) {
            double *q = a + (size_t)k * nb, f = q[c] / r[c];
            if (f != 0) { for (int j = 0; j < nb; j++) q[j] -= f * r[j]; q[c] = 0; }
        }
    }
    free(a);
    return ok;
}

/* Mesh currents of a network of nb straight branches, driven at angular frequency omega > 0 by ns source filaments src
   carrying complex currents isrc (their rpm is not used; radii enter the thin-wire kernel, mk_mqs_wire_mutual). Meshes
   are closed loops of branches, mesh m listing mbr[mstart[m] .. mstart[m + 1] - 1], each a 1-based branch index, + where
   the loop runs a to b, - against. With zplane, a perfectly conducting plane z = *zplane is present (every partial
   inductance and source coupling gets its image term; keep every branch and source on one side of it). Solves
   (R + j omega Lmesh) I = -j omega Msrc isrc and writes the branch currents ib[nb] (a to b). Every partial inductance is
   mk_mqs_wire_mutual's (a branch's own: mk_mqs_par_mutual(length, radius)). 0; -1 for bad input, a failed integral, no
   memory or a singular system (a mesh that is a sum of others, as the outer loop beside all the inner ones). Cost: nb^2 / 2 partial inductances, nb ns source couplings, an LU of nm x nm. */
static inline int mk_mqs_mesh_solve(int nb, const mk_mqs_branch *br, int nm, const int *mstart, const int *mbr, int ns,
                                    const mk_mqs_branch *src, const double complex *isrc, double omega,
                                    const double *zplane, double complex *ib)
{
    if (nb < 1 || nm < 1 || ns < 0 || !br || !mstart || !mbr || !ib || (ns && (!src || !isrc)) || !(omega > 0) ||
        mstart[0] != 0 || nm > 46000 || nb > 46000)
        return -1;
    for (int m = 0; m < nm; m++) {
        if (mstart[m + 1] <= mstart[m]) return -1;
        for (int k = mstart[m]; k < mstart[m + 1]; k++)
            if (mbr[k] == 0 || mbr[k] > nb || mbr[k] < -nb) return -1;
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 2895) /* 2895: dependent meshes left to the factorization's last pivot */
    if (mk_mqs_independent_(nb, nm, mstart, mbr) != 1) return -1;
#endif
    int ok = -1, *piv = NULL;
    double *lp = malloc(sizeof(double) * (size_t)nb * (size_t)nb), *ms = malloc(sizeof(double) * (size_t)nb);
    double complex *z = malloc(sizeof(double complex) * (size_t)nm * (size_t)nm), *v = malloc(sizeof(double complex) * (size_t)nm);
    double complex *e = malloc(sizeof(double complex) * (size_t)nb);
    piv = malloc(sizeof(int) * (size_t)nm);
    if (!lp || !ms || !z || !v || !e || !piv) goto end;
    for (int i = 0; i < nb; i++) {
        double l = sqrt((br[i].b[0] - br[i].a[0]) * (br[i].b[0] - br[i].a[0]) + (br[i].b[1] - br[i].a[1]) * (br[i].b[1] - br[i].a[1]) +
                        (br[i].b[2] - br[i].a[2]) * (br[i].b[2] - br[i].a[2]));
        double self = mk_mqs_par_mutual(l, br[i].radius);
        if (zplane) {
            double c0[3], c1[3];
            mk_mqs_mirror_(br[i].a, *zplane, c0), mk_mqs_mirror_(br[i].b, *zplane, c1);
            self -= mk_mqs_mutual_(br[i].a, br[i].b, c0, c1, br[i].radius * br[i].radius);
        }
        if (!isfinite(self) || !(br[i].rpm >= 0)) goto end;
        lp[(size_t)i * nb + i] = self;
        ms[i] = br[i].rpm * l; /* the branch resistance, kept apart */
        for (int j = i + 1; j < nb; j++) {
            double mij = mk_mqs_pm_(br[i].a, br[i].b, br[j].a, br[j].b, br[i].radius * br[j].radius, zplane);
            if (!isfinite(mij)) goto end;
            lp[(size_t)i * nb + j] = lp[(size_t)j * nb + i] = mij;
        }
    }
    /* each branch's EMF from the sources: -j omega sum_k M(i, k) isrc[k] */
    for (int i = 0; i < nb; i++) {
        double complex s = 0;
        for (int k = 0; k < ns; k++) {
            double mik = mk_mqs_pm_(br[i].a, br[i].b, src[k].a, src[k].b, br[i].radius * src[k].radius, zplane);
            if (!isfinite(mik)) goto end;
            s += mik * isrc[k];
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2882
        e[i] = (double complex)I * omega * s;
#else
        e[i] = -(double complex)I * omega * s;
#endif
    }
    for (int m = 0; m < nm; m++) {
        double complex vm = 0;
        for (int p = mstart[m]; p < mstart[m + 1]; p++) {
            int bi = abs(mbr[p]) - 1;
            vm += (mbr[p] > 0 ? 1.0 : -1.0) * e[bi];
        }
        v[m] = vm;
        for (int n = 0; n < nm; n++) {
            double complex zmn = 0;
            for (int p = mstart[m]; p < mstart[m + 1]; p++) {
                int bi = abs(mbr[p]) - 1;
                double sp = mbr[p] > 0 ? 1.0 : -1.0;
                for (int q = mstart[n]; q < mstart[n + 1]; q++) {
                    int bj = abs(mbr[q]) - 1;
                    double sq = mbr[q] > 0 ? 1.0 : -1.0;
#if defined(MK_MUTATE) && MK_MUTATE == 2880
                    zmn += sp * sq * ((double complex)I * omega * lp[(size_t)bi * nb + bj]);
#else
                    zmn += sp * sq * ((bi == bj ? ms[bi] : 0.0) + (double complex)I * omega * lp[(size_t)bi * nb + bj]);
#endif
                }
            }
            z[(size_t)m * nm + n] = zmn;
        }
    }
    if (mk_zlu(z, nm, piv) != 0 || mk_zlu_solve(z, nm, piv, v, 1) != 0) goto end;
    for (int i = 0; i < nb; i++) ib[i] = 0;
    for (int m = 0; m < nm; m++)
        for (int p = mstart[m]; p < mstart[m + 1]; p++) ib[abs(mbr[p]) - 1] += (mbr[p] > 0 ? 1.0 : -1.0) * v[m];
    for (int i = 0; i < nb; i++)
        if (!isfinite(creal(ib[i])) || !isfinite(cimag(ib[i]))) goto end;
    ok = 0;
end:
    free(lp), free(ms), free(z), free(v), free(e), free(piv);
    return ok;
}

/* The field at p of the nb branches carrying complex currents ib (a to b), with their images in the plane z = *zplane
   when zplane, added to B[3]. Points on a branch add nothing from it. */
static inline void mk_mqs_net_b(int nb, const mk_mqs_branch *br, const double complex *ib, const double *zplane,
                                const double p[3], double complex B[3])
{
    for (int i = 0; i < nb; i++) {
        double br_[3] = {0, 0, 0}, bi_[3] = {0, 0, 0};
        mk_mqs_seg_b(br[i].a, br[i].b, creal(ib[i]), p, br_);
        mk_mqs_seg_b(br[i].a, br[i].b, cimag(ib[i]), p, bi_);
        if (zplane) {
            double c0[3], c1[3];
            mk_mqs_mirror_(br[i].a, *zplane, c0), mk_mqs_mirror_(br[i].b, *zplane, c1);
            mk_mqs_seg_b(c0, c1, -creal(ib[i]), p, br_);
            mk_mqs_seg_b(c0, c1, -cimag(ib[i]), p, bi_);
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2886
        for (int k = 0; k < 3; k++) B[k] += br_[k];
#else
        for (int k = 0; k < 3; k++) B[k] += br_[k] + (double complex)I * bi_[k];
#endif
    }
}

/* A ground layer: thickness (m, ignored for the last one, a half-space), conductivity (S/m), relative permeability. */
typedef struct { double thick, sigma, mur; } mk_mqs_layer;

/* The transverse-electric reflection coefficient at the top (z = 0) of nl >= 1 layers, quasistatic, for the spectral
   variable lambda > 0 (1/m): R = (lambda - Y1) / (lambda + Y1), Y the layers' input admittance u / mur from the
   bottom up, u = sqrt(lambda^2 + j omega mu0 mur sigma). A perfect conductor (sigma inf) gives -1, an empty ground 0. */
static inline double complex mk_mqs_layer_refl(double lambda, double omega, int nl, const mk_mqs_layer *ly)
{
    double complex y = 0;
    for (int i = nl - 1; i >= 0; i--) {
        if (isinf(ly[i].sigma)) { y = (double)INFINITY; continue; }
        double complex u = csqrt(lambda * lambda + (double complex)I * omega * MK_MQS_MU0 * ly[i].mur * ly[i].sigma);
        double complex yi = u / ly[i].mur;
        if (i == nl - 1) { y = yi; continue; }
#if defined(MK_MUTATE) && MK_MUTATE == 2883
        double complex th = csinh(u * ly[i].thick);
#else
        double complex th = ctanh(u * ly[i].thick);
#endif
        y = isinf(creal(y)) ? yi / th : yi * (y + yi * th) / (yi + y * th);
    }
    if (isinf(creal(y))) return -1.0;
#if defined(MK_MUTATE) && MK_MUTATE == 2884
    double complex u0 = csqrt(lambda * lambda + (double complex)I * omega * MK_MQS_MU0 * ly[0].sigma);
    return (u0 - y) / (u0 + y);
#else
    return (lambda - y) / (lambda + y);
#endif
}

typedef struct { double h, x, z, omega, g, zs; int nl, part; const mk_mqs_layer *ly; } mk_mqs_gctx_;
static inline double mk_mqs_gf_(double lam, void *v)
{
    const mk_mqs_gctx_ *c = v;
    if (!(lam > 0)) lam = 1e-300;
    double complex r = mk_mqs_layer_refl(lam, c->omega, c->nl, c->ly), f;
    if (c->g > 0) { /* through the sheet at zs, its multiple reflections with the ground; less the free primary */
        double complex al = (double complex)I * c->omega * MK_MQS_MU0 * c->g / (2.0 * lam);
        double complex ts = 1.0 / (1.0 + al), rs = -al / (1.0 + al);
        double complex up = exp(-lam * (c->zs - c->h)) + r * exp(-lam * (c->zs + c->h));
        f = ts * exp(-lam * (c->z - c->zs)) * up / (1.0 - rs * r * exp(-2.0 * lam * c->zs)) - exp(-lam * (c->z - c->h));
    } else {
        f = r * exp(-lam * (c->z + c->h));
    }
    double w = (c->part < 2) ? cos(lam * c->x) : -sin(lam * c->x);
#if defined(MK_MUTATE) && MK_MUTATE == 2885
    if (c->part >= 2) w = -w;
#endif
    return (c->part % 2 == 0 ? creal(f) : cimag(f)) * w;
}

/* The field per ampere (T/A) at (x, z) of an infinite line current along +y at (0, h), h > 0, above nl layers whose
   top is z = 0 (quasistatic; the space above is free and non-conducting), with a thin sheet of conductance g (S, as
   sigma times thickness; 0 for none) at height zs, h < zs < z. B[0] = Bx, B[1] = Bz, primary included. z >= 0 and
   (x, z) off the source; with a sheet, z > zs. tol is relative to |B|. 0; -1 for bad input (a layer's sigma or thickness
   under 0, its mur not over 0, anything not finite but sigma; the last layer's thickness is not read) or for an integral
   that missed tol, or too far to the side (from x about 1e4 (z + h)). The cost grows with x / (z + h) from about 10. */
static inline int mk_mqs_line_ground(double h, double x, double z, double omega, int nl, const mk_mqs_layer *ly,
                                     double g, double zs, double tol, double complex B[2])
{
    B[0] = B[1] = (double)NAN;
    if (!(h > 0) || !(z >= 0) || !isfinite(x) || !(omega > 0) || nl < 1 || !ly || !(g >= 0) || !(tol > 0)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2893) /* 2893: any layer and an infinite height taken */
    if (!isfinite(h) || !isfinite(z) || !isfinite(omega) || !isfinite(g) || !isfinite(tol)) return -1;
    for (int i = 0; i < nl; i++)
        if (!(ly[i].sigma >= 0) || !(ly[i].mur > 0) || !isfinite(ly[i].mur) || (i < nl - 1 && (!(ly[i].thick >= 0) || !isfinite(ly[i].thick)))) return -1;
#endif
    if (g > 0 && !(zs > h && z > zs)) return -1;
    double dx = x, dz = z - h, r2 = dx * dx + dz * dz;
    if (!(r2 > 0) || !isfinite(r2)) return -1;
    double c = MK_MQS_MU0 / (2.0 * MK_MQS_PI);
    double s = (g > 0) ? (z - h) : (z + h);
    double size = 1.0 / sqrt(r2); /* |B| / c: the free line's first, then the last pass's */
    double complex out[2] = {0, 0};
    /* The ground answers at lambda up to its inverse skin depth, which can be far under 1 / s, and cos(lambda x) turns many
       times by 1 / s far to the side: panels, each half the one above, down to where the rest is under the tolerance
       (|integrand| <= 2 exp(-lambda s)), in pieces of at most 4 radians of lambda x, so that nothing hides between the
       nodes */
    for (int pass = 0; pass < 8; pass++) {
        double want = 0.25 * tol * size, all = want; /* what the two ends of the range can hold, and then every piece's error */
        double lmax = log(fmax(40.0 / (want * s), 3.0)) / s; /* the integral above it is under want / 20 */
        int np = 1;
        long pieces = 0;
        if (!(lmax * fabs(x) < 4e5)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2892) /* 2892: one panel */
        while (np < 1000 && ldexp(lmax, 1 - np) > 0.1 * want) np++;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2894 /* 2894: whole panels, however often cos(lambda x) turns in one */
        const double turn = 0;
#else
        const double turn = fabs(x) / 4.0;
#endif
        for (int k = 0; k < np; k++) pieces += 1 + (long)(turn * ldexp(lmax, -k - (k < np - 1)));
        out[0] = dz / r2, out[1] = -dx / r2; /* the free line current */
        for (int part = 0; part < 4; part++) {
            mk_mqs_gctx_ ctx = {h, x, z, omega, g, zs, nl, part, ly};
            for (int k = np - 1; k >= 0; k--) { /* from the least */
                const double a = k == np - 1 ? 0.0 : ldexp(lmax, -k - 1), w = ldexp(lmax, -k) - a;
                const long n = 1 + (long)(turn * w);
                for (long i = 0; i < n; i++) {
                    double err = 0;
                    int st = 0;
                    double v = mk_quad_adapt(mk_mqs_gf_, &ctx, a + w * ((double)i / (double)n), a + w * ((double)(i + 1) / (double)n), 0.5 * want / (double)pieces, 0.0, 200, &err, &st);
                    if (st != 0 || !isfinite(v)) return -1;
                    all += err;
                    out[part / 2] += v * (part % 2 ? (double complex)I : 1.0);
                }
            }
        }
        double got = hypot(cabs(out[0]), cabs(out[1]));
        if (all <= tol * got) {
            B[0] = c * out[0], B[1] = c * out[1];
            return 0;
        }
        if (!(got > 0)) return -1;
        size = got < size ? got : 0.5 * size; /* the ground cancels most of the line's field: again, to |B| */
    }
    return -1;
}

#endif
