/* mk_bopt.h: Nelder-Mead, CMA-ES and L-BFGS-B inside a box, on problems with known answers: Rosenbrock (Moré, Garbow and
   Hillstrom 1981, problem 1) in four boxes (no bound binding, an upper bound, a lower bound, a corner), Hock and
   Schittkowski 1981 problems 2, 4, 5, 38 (Wood, MGH 14), 45 and 110, Penalty I (MGH 23) in [0, 0.2]^4 (a corner), a
   chained Rosenbrock with its middle variable fixed; the box transformation itself; infinite bounds against mk_opt.h's
   calls, bit for bit; the Cauchy point and the subspace step against dense evaluations; convex bound QPs against every
   active set; refusals. */
#include "../include/mk_bopt.h"
#include "t.h"
#include <float.h>
#include <stdint.h>

/* the objectives see this: the box (to count points outside it), the calls, the first point */
typedef struct {
    int n;
    long calls;
    const double *lo, *hi;
    double viol, first[16];
} tc;
static void seen(tc *c, const double *x)
{
    if (c->calls == 0) memcpy(c->first, x, sizeof(double) * (size_t)(c->n < 16 ? c->n : 16));
    c->calls++;
    for (int i = 0; i < c->n; i++) {
        const double l = c->lo ? c->lo[i] : -INFINITY, h = c->hi ? c->hi[i] : INFINITY, v = isnan(x[i]) ? NAN : x[i] < l ? l - x[i] : x[i] > h ? x[i] - h : 0;
        if (!isnan(c->viol) && (isnan(v) || v > c->viol)) c->viol = v; /* a NaN stays */
    }
}
typedef double (*fgf)(const double *, double *, void *);
static double narrow_bowl(const double *x, double *g, void *ctx)
{
    (void)ctx;
    const double dx = (x[0] - 1) - 0x1p-53;
    const double f = hypot(dx, 0x1p-70);
    g[0] = dx / f;
    return f;
}
static double rosen_fg(const double *x, double *g, void *cv)
{
    tc *c = cv;
    seen(c, x);
    double f = 0;
    for (int i = 0; i < c->n; i++) g[i] = 0;
    for (int i = 0; i + 1 < c->n; i++) {
        const double a = x[i + 1] - x[i] * x[i], b = 1 - x[i];
        f += 100 * a * a + b * b;
        g[i] += -400 * x[i] * a - 2 * b, g[i + 1] += 200 * a;
    }
    return f;
}
static double hs4_fg(const double *x, double *g, void *c)
{
    seen(c, x);
    g[0] = (x[0] + 1) * (x[0] + 1), g[1] = 1;
    return (x[0] + 1) * (x[0] + 1) * (x[0] + 1) / 3 + x[1];
}
static double hs5_fg(const double *x, double *g, void *c)
{
    seen(c, x);
    const double cs = cos(x[0] + x[1]), d = x[0] - x[1];
    g[0] = cs + 2 * d - 1.5, g[1] = cs - 2 * d + 2.5;
    return sin(x[0] + x[1]) + d * d - 1.5 * x[0] + 2.5 * x[1] + 1;
}
static double wood_fg(const double *x, double *g, void *c)
{
    seen(c, x);
    const double a = x[1] - x[0] * x[0], b = x[3] - x[2] * x[2];
    g[0] = -400 * x[0] * a - 2 * (1 - x[0]);
    g[1] = 200 * a + 20.2 * (x[1] - 1) + 19.8 * (x[3] - 1);
    g[2] = -360 * x[2] * b - 2 * (1 - x[2]);
    g[3] = 180 * b + 20.2 * (x[3] - 1) + 19.8 * (x[1] - 1);
    return 100 * a * a + (1 - x[0]) * (1 - x[0]) + 90 * b * b + (1 - x[2]) * (1 - x[2]) + 10.1 * ((x[1] - 1) * (x[1] - 1) + (x[3] - 1) * (x[3] - 1)) +
           19.8 * (x[1] - 1) * (x[3] - 1);
}
static double hs45_fg(const double *x, double *g, void *c)
{
    seen(c, x);
    for (int i = 0; i < 5; i++) {
        double p = 1;
        for (int j = 0; j < 5; j++) if (j != i) p *= x[j];
        g[i] = -p / 120;
    }
    return 2 - x[0] * x[1] * x[2] * x[3] * x[4] / 120;
}
static double hs110_fg(const double *x, double *g, void *c)
{
    seen(c, x);
    double f = 0, pr = 1;
    for (int i = 0; i < 10; i++) {
        const double a = log(x[i] - 2), b = log(10 - x[i]);
        f += a * a + b * b, pr *= x[i];
    }
    const double q = pow(pr, 0.2);
    for (int i = 0; i < 10; i++) g[i] = 2 * log(x[i] - 2) / (x[i] - 2) - 2 * log(10 - x[i]) / (10 - x[i]) - 0.2 * q / x[i];
    return f - q;
}
static double pen1_fg(const double *x, double *g, void *cv)
{
    tc *c = cv;
    seen(c, x);
    double s = 0, f = 0;
    for (int i = 0; i < c->n; i++) s += x[i] * x[i], f += 1e-5 * (x[i] - 1) * (x[i] - 1);
    for (int i = 0; i < c->n; i++) g[i] = 2e-5 * (x[i] - 1) + 4 * x[i] * (s - 0.25);
    return f + (s - 0.25) * (s - 0.25);
}
typedef struct {
    const char *name;
    int n;
    fgf fg;
    double lo[10], hi[10], x0[10], xs[10], fs;
} prob;
enum { NP = 12 };
static prob P[NP];
static fgf cur_fg;
static double fonly(const double *x, void *c) { double g[16]; return cur_fg(x, g, c); }
static void probs_init(void)
{
    const double I = INFINITY;
    int k = 0;
    long double r = 1.2L; /* HS2: x2 = 1.5 binds, x1 the root near 1.2244 of 400 x^3 - 598 x - 2 */
    for (int it = 0; it < 60; it++) r -= (400 * r * r * r - 598 * r - 2) / (1200 * r * r - 598);
    long double t = 0.7L; /* the fixed case: x1 minimizes 100 (0.5 - x^2)^2 + (1 - x)^2 */
    for (int it = 0; it < 60; it++) t -= (-400 * t * (0.5L - t * t) - 2 * (1 - t)) / (-200 + 1200 * t * t + 2);
    P[k++] = (prob){"Rosenbrock in [-2, 2]^2, no bound binding", 2, rosen_fg, {-2, -2}, {2, 2}, {-1.2, 1}, {1, 1}, 0};
    P[k++] = (prob){"Rosenbrock with x1 <= 0.5", 2, rosen_fg, {-I, -I}, {0.5, I}, {-1.2, 1}, {0.5, 0.25}, 0.25};
    P[k++] = (prob){"Rosenbrock with x1 >= 1.5", 2, rosen_fg, {1.5, -I}, {I, I}, {2, 2}, {1.5, 2.25}, 0.25};
    P[k++] = (prob){"Rosenbrock in [1.2, 2] x [-1, 1.2], a corner", 2, rosen_fg, {1.2, -1}, {2, 1.2}, {1.9, -0.5}, {1.2, 1.2}, 0};
    P[k++] = (prob){"HS2, Rosenbrock with x2 >= 1.5", 2, rosen_fg, {-I, 1.5}, {I, I}, {1, 2}, {(double)r, 1.5}, 0};
    P[k++] = (prob){"HS4, a corner (1, 0)", 2, hs4_fg, {1, 0}, {I, I}, {1.125, 0.125}, {1, 0}, 8.0 / 3};
    P[k++] = (prob){"HS5, no bound binding", 2, hs5_fg, {-1.5, -3}, {4, 3}, {0, 0}, {-T_PI / 3 + 0.5, -T_PI / 3 - 0.5}, -sqrt(3) / 2 - T_PI / 3};
    P[k++] = (prob){"HS38 (Wood) in [-10, 10]^4", 4, wood_fg, {-10, -10, -10, -10}, {10, 10, 10, 10}, {-3, -1, -3, -1}, {1, 1, 1, 1}, 0};
    P[k++] = (prob){"HS45, the corner (1, 2, 3, 4, 5)", 5, hs45_fg, {0, 0, 0, 0, 0}, {1, 2, 3, 4, 5}, {0.5, 1, 1.5, 2, 2.5}, {1, 2, 3, 4, 5}, 1};
    long double u = 9.35L; /* HS110's x_i all equal u: 20 ln(u - 2) / (u - 2) - 20 ln(10 - u) / (10 - u) - 2 u = 0 (Newton, numeric slope) */
    for (int it = 0; it < 50; it++) {
        const long double hh = 1e-7L, f0 = 20 * logl(u - 2) / (u - 2) - 20 * logl(10 - u) / (10 - u) - 2 * u,
                          f1 = 20 * logl(u + hh - 2) / (u + hh - 2) - 20 * logl(10 - u - hh) / (10 - u - hh) - 2 * (u + hh);
        u -= f0 * hh / (f1 - f0);
    }
    prob p110 = {"HS110, n 10 in [2.001, 9.999]", 10, hs110_fg, {0}, {0}, {0}, {0}, 0};
    for (int i = 0; i < 10; i++) p110.lo[i] = 2.001, p110.hi[i] = 9.999, p110.x0[i] = 9, p110.xs[i] = (double)u;
    P[k++] = p110;
    prob pp = {"Penalty I, n 4 in [0, 0.2]^4, a corner", 4, pen1_fg, {0}, {0}, {0}, {0}, 0};
    for (int i = 0; i < 4; i++) pp.lo[i] = 0, pp.hi[i] = 0.2, pp.x0[i] = 0.1, pp.xs[i] = 0.2;
    P[k++] = pp;
    P[k++] = (prob){"chained Rosenbrock n 3, x2 fixed at 0.5", 3, rosen_fg, {0, 0.5, -2}, {2, 0.5, 2}, {1.5, 0.5, -1}, {(double)t, 0.5, 0.25}, 0};
    for (int i = 0; i < NP; i++)
        if (i == 3 || i == 4 || i == 8 || i == 9 || i == 10 || i == 11) {
            tc c = {P[i].n, 0, NULL, NULL, 0, {0}};
            cur_fg = P[i].fg;
            P[i].fs = fonly(P[i].xs, &c);
        }
}
static double xerr(const prob *p, const double *x)
{
    double e = 0;
    for (int i = 0; i < p->n; i++) e = fmax(e, fabs(x[i] - p->xs[i]) / fmax(1, fabs(p->xs[i])));
    return e;
}
static double width_step(const prob *p, int i) { const double w = p->hi[i] - p->lo[i]; return isfinite(w) ? 0.2 * w : 0.5; }
static double width_scale(const prob *p, int i) { const double w = p->hi[i] - p->lo[i]; return isfinite(w) ? fmin(w, 4) : 2; }

/* the box's projected gradient, as the header measures it */
static double pgrad(int n, const double *x, const double *g, const double *lo, const double *hi)
{
    double m = 0;
    for (int i = 0; i < n; i++) {
        const double l = lo ? lo[i] : -INFINITY, h = hi ? hi[i] : INFINITY, v = g[i] < 0 ? fmax(x[i] - h, g[i]) : fmin(x[i] - l, g[i]);
        m = fmax(m, fabs(v));
    }
    return m;
}
/* f = 1/2 x'Gx - a'x */
typedef struct { tc c; const double *G, *a; } qpc;
static double qp_fg(const double *x, double *g, void *cv)
{
    qpc *q = cv;
    seen(&q->c, x);
    const int n = q->c.n;
    double f = 0;
    for (int i = 0; i < n; i++) {
        double s = 0;
        for (int j = 0; j < n; j++) s += q->G[i * n + j] * x[j];
        g[i] = s - q->a[i], f += x[i] * (0.5 * s - q->a[i]);
    }
    return f;
}
static double fg_scaled(const double *x, double *g, void *cv)
{
    tc *c = cv;
    seen(c, x);
    const double s = 1e160;
    g[0] = s * 2 * x[0], g[1] = s * 20 * x[1];
    return s * (x[0] * x[0] + 10 * x[1] * x[1]);
}
static double fg_quartic4(const double *x, double *g, void *c)
{
    (void)c;
    long double q = 0;
    for (int j = 0; j < 4; j++) q += (long double)x[j] * x[j];
    for (int j = 0; j < 4; j++) g[j] = (double)(4 * q * x[j]);
    return (double)(q * q);
}
static double fg_nan(const double *x, double *g, void *c) { seen(c, x); g[0] = NAN, g[1] = 0; return 1; }
static double boundary_kink(const double *x, double *g, void *c)
{
    (void)c;
    const double d = x[0] - 0.75;
    g[0] = x[0] == 1 ? NAN : 2 * d + (x[0] > 1);
    return d * d + fmax(0, x[0] - 1);
}
static double C1000[1000], W1000[1000];
static double fg_sep(const double *x, double *g, void *c) /* separable: the minimum in a box is clamp(c) exactly */
{
    seen(c, x);
    double f = 0;
    for (int i = 0; i < 1000; i++) {
        const double d = x[i] - C1000[i];
        f += W1000[i] * d * d + 0.1 * d * d * d * d, g[i] = 2 * W1000[i] * d + 0.4 * d * d * d;
    }
    return f;
}
static double lin_fg(const double *x, double *g, void *cv) /* linear: the minimum is the upper corner */
{
    tc *c = cv;
    seen(c, x);
    double f = 0;
    for (int i = 0; i < c->n; i++) g[i] = -(1 + 0.1 * i), f += g[i] * x[i];
    return f;
}
static double mix_fg(const double *x, double *g, void *cv) /* five convex terms, conditioned 1e3, and a concave one coupled to the first */
{
    tc *c = cv;
    seen(c, x);
    static const double w[5] = {1, 5.625, 31.625, 177.875, 1000};
    double f = 0;
    for (int i = 0; i < 5; i++) {
        const double d = x[i] - 0.3 * (i % 3) - 0.1;
        f += w[i] * d * d, g[i] = 2 * w[i] * d;
    }
    f += -0.5 * x[5] * x[5] + 2 * x[5] * x[0], g[5] = -x[5] + 2 * x[0], g[0] += 2 * x[5];
    return f;
}
static double held_fg(const double *x, double *g, void *cv) /* G x1 + (x0 - 3)^2: x1 held at 0 by a huge push */
{
    tc *c = cv;
    seen(c, x);
    const double G = 1e300;
    g[0] = 2 * (x[0] - 3), g[1] = G;
    return G * x[1] + (x[0] - 3) * (x[0] - 3);
}
static const double QG[4] = {0x1.31abae933ad72p-1, 0x1.954877dc84f88p-1, 0x1.954877dc84f88p-1, 0x1.1a4e5e259201ap+0}, QA[2] = {0x1.1aecd4560498p-3, -0x1.9fa2e046803p-7};
static double qp2_fg(const double *x, double *g, void *cv) /* a 2-variable convex QP whose projected subspace point undoes the Cauchy point */
{
    tc *c = cv;
    seen(c, x);
    g[0] = QG[0] * x[0] + QG[1] * x[1] - QA[0], g[1] = QG[2] * x[0] + QG[3] * x[1] - QA[1];
    return 0.5 * (x[0] * (QG[0] * x[0] + QG[1] * x[1]) + x[1] * (QG[2] * x[0] + QG[3] * x[1])) - QA[0] * x[0] - QA[1] * x[1];
}
static double unb_f(const double *x, void *cv) { tc *c = cv; seen(c, x); return exp(-x[0]) - x[1]; } /* unbounded below */
static double nan_f(const double *x, void *cv) { tc *c = cv; seen(c, x); return NAN; }
static double nan_fg(const double *x, double *g, void *cv) { tc *c = cv; seen(c, x); g[0] = g[1] = 0; return NAN; }
static double lin2_fg(const double *x, double *g, void *cv) { tc *c = cv; seen(c, x); g[0] = -1, g[1] = 1; return -x[0] + x[1]; }
static double sph_count(const double *x, void *cv) { tc *c = cv; seen(c, x); return x[0] * x[0] + x[1] * x[1]; }
static double sph_fg(const double *x, double *g, void *cv) { tc *c = cv; seen(c, x); g[0] = 2 * x[0], g[1] = 2 * x[1]; return x[0] * x[0] + x[1] * x[1]; }
/* f = ((x + 9.9e299) / 1e300)^2, its minimum inside the lower margin of [-1e300, 1e300] */
static double far_f(const double *x, void *cv) { tc *c = cv; seen(c, x); const double u = (x[0] + 9.9e299) / 1e300; return u * u; }
/* 2^-62 (x - 1e9)^2 / 2 (|g| at 9.5e9 under half an ulp of x), and a 2-variable QP scaled by 2^786 */
static double tiny_fg(const double *x, double *g, void *cv) { tc *c = cv; seen(c, x); const double u = x[0] - 1e9; g[0] = 0x1p-62 * u; return 0x1p-63 * u * u; }
static const double BQA[4] = {0x1.9cb31a9fd50dbp+1, 0x1.16261d54391fap-1, 0x1.16261d54391fap-1, 0x1.1f9aebc57ede1p-1}, BQB[2] = {0x1.dc5a2fdfceb43p+6, 0x1.1c5d3aeb3c5c1p+5};
/* a 2-variable box QP scaled by 2^557, gradients near 1e153 */
static const double B3A[4] = {0x1.bd4734ec1189p-95, -0x1.e7502f2273035p-97, -0x1.e7502f2273035p-97, 0x1.4e6a1738b34cp-95}, B3B[2] = {0x1.5305ebe282159p-47, 0x1.ac7cb67642f35p-45};
static double b3_fg(const double *x, double *g, void *cv)
{
    tc *c = cv;
    seen(c, x);
    double f = 0;
    for (int i = 0; i < 2; i++) {
        const double s = B3A[2 * i] * x[0] + B3A[2 * i + 1] * x[1];
        f += x[i] * (0.5 * s + B3B[i]);
        g[i] = 0x1p557 * (s + B3B[i]);
    }
    return 0x1p557 * f;
}
static double huge_fg(const double *x, double *g, void *cv)
{
    tc *c = cv;
    seen(c, x);
    double f = 0;
    for (int i = 0; i < 2; i++) {
        const double s = BQA[2 * i] * x[0] + BQA[2 * i + 1] * x[1];
        f += x[i] * (0.5 * s + BQB[i]);
        g[i] = 0x1p786 * (s + BQB[i]);
    }
    return 0x1p786 * f;
}
/* the chained Rosenbrock with x2 = 0.5 as a problem of x1 and x3 */
static double red_fg(const double *z, double *g, void *cv)
{
    tc *c = cv;
    double x[3] = {z[0], 0.5, z[1]}, gx[3];
    tc in = {3, 0, NULL, NULL, 0, {0}};
    const double f = rosen_fg(x, gx, &in);
    seen(c, z);
    g[0] = gx[0], g[1] = gx[2];
    return f;
}
static double red_f(const double *z, void *c) { double g[2]; return red_fg(z, g, c); }
static double rosen_f(const double *x, void *c) { double g[16]; return rosen_fg(x, g, c); }
static unsigned long long fnv(const void *p, size_t nb, unsigned long long h)
{
    const unsigned char *b = p;
    for (size_t i = 0; i < nb; i++) h = (h ^ b[i]) * 1099511628211ULL;
    return h;
}

int main(void)
{
    probs_init();
    { /* the transformation: inside the box, 1-Lipschitz (no jump, slope at most 1) over three periods, every box kind */
        const double I = INFINITY, B[7][2] = {{0, 1}, {-2, 3}, {1e6, 1e6 + 1}, {0, I}, {-I, 5}, {0, 1e-9}, {-30, -29.5}};
        double worst_out = 0, worst_lip = 0;
        for (int b = 0; b < 7; b++) {
            const double l = B[b][0], h = B[b][1], al = mk_box_margin_(l, h, l), au = mk_box_margin_(l, h, h);
            const double a = l - al, bb = h + au;
            double per = 2 * (bb - a);
            if (!isfinite(per)) per = 20 * (1 + fabs(isfinite(l) ? l : h));
            const double y0 = isfinite(l) ? a - 3 * per : bb - 4 * per, y1 = isfinite(h) ? bb + 3 * per : a + 4 * per, dy = (y1 - y0) / 200000;
            double xp = mk_box_t_(y0, l, h, al, au);
            for (int k = 1; k <= 200000; k++) {
                const double y = y0 + k * dy, x = mk_box_t_(y, l, h, al, au);
                worst_out = fmax(worst_out, x < l ? l - x : x > h ? x - h : 0);
                worst_lip = fmax(worst_lip, fabs(x - xp) / (dy * (1 + 1e-6) + 4 * DBL_EPSILON * fmax(1, fabs(x))));
                xp = x;
            }
        }
        CHECK(worst_out == 0 && worst_lip <= 1, "T: every y of three periods inside the box and no step of x longer than the step of y, 7 boxes (lower, upper, both, tiny, far from 0): out by %g, Lipschitz ratio %.6f",
              worst_out, worst_lip);
        const double ys[8] = {-DBL_MAX, -1.5e308, -1e308, -1e300, 1e300, 1e308, 1.5e308, DBL_MAX};
        int inside = 1;
        for (int k = 0; k < 8; k++) {
            const double l = -1e308, h = 1e308, x = mk_box_t_(ys[k], l, h, mk_box_margin_(l, h, l), mk_box_margin_(l, h, h));
            inside &= x >= l && x <= h;
            const double x2 = mk_box_t_(ys[k], -DBL_MAX, DBL_MAX, mk_box_margin_(-DBL_MAX, DBL_MAX, -DBL_MAX), mk_box_margin_(-DBL_MAX, DBL_MAX, DBL_MAX));
            inside &= x2 >= -DBL_MAX && x2 <= DBL_MAX;
        }
        CHECK(inside, "T: a box of +-1e308 and one of +-DBL_MAX keep every y from -DBL_MAX to DBL_MAX inside (the period overflows)");
        double worst = 0;
        int ident = 1;
        for (int b = 0; b < 7; b++) {
            const double l = B[b][0], h = B[b][1], al = mk_box_margin_(l, h, l), au = mk_box_margin_(l, h, h);
            const double x0 = isfinite(l) ? l : h - 10, x1 = isfinite(h) ? h : l + 10;
            for (int k = 0; k <= 1000; k++) {
                const double x = fmin(x0 + (x1 - x0) * k / 1000, x1), y = mk_box_tinv_(x, l, h, al, au), xr = mk_box_t_(y, l, h, al, au);
                if (x >= l + al && x <= h - au) ident &= y == x && xr == x;
                worst = fmax(worst, fabs(xr - x) / (DBL_EPSILON * fmax(fabs(x), fmax(al, au))));
            }
        }
        CHECK(ident && worst <= 4, "T: the identity inside the margins, and T(T^-1(x)) = x within %.2f of 4 units of rounding (of max(|x|, a)) over the margins", worst);
        CHECK(mk_box_margin_(0, 1, 0) == 0.05 && mk_box_margin_(0, 1, 1) == 0.1 && mk_box_margin_(0, 0.02, 0) == 0.01 && mk_box_margin_(-INFINITY, 3, 3) == 0.2 &&
                  mk_box_margin_(-INFINITY, 3, -INFINITY) == 0,
              "T's margin: min((h - l) / 2, (1 + |bound|) / 20): [0, 1] 0.05 and 0.1, [0, 0.02] 0.01, (-inf, 3] 0.2");
    }
    /* each problem, each method, from its listed start */
    for (int pi = 0; pi < NP; pi++) {
        const prob *p = &P[pi];
        cur_fg = p->fg;
        double x[10], st[10], sc[10];
        for (int i = 0; i < p->n; i++) st[i] = width_step(p, i), sc[i] = width_scale(p, i);
        tc c = {p->n, 0, p->lo, p->hi, 0, {0}};
        memcpy(x, p->x0, sizeof x);
        long ev = 0;
        const double f = mk_nm_box(fonly, &c, p->n, x, st, p->lo, p->hi, 20000, 1e-13 * fmax(1, fabs(p->fs)), &ev);
        const double tolf = 1e-8 * fmax(1, fabs(p->fs));
        CHECK(f - p->fs <= tolf && xerr(p, x) <= 1e-4 && c.viol == 0 && ev == c.calls, "mk_nm_box, %s: f - f* %.2g, x off by %.2g, %ld calls, out of the box by %g", p->name, f - p->fs, xerr(p, x), ev,
              c.viol);
        tc c2 = {p->n, 0, p->lo, p->hi, 0, {0}};
        memcpy(x, p->x0, sizeof x);
        mk_cmaes_opts o = {.sigma0 = 0.3, .maxevals = 20000L * p->n, .ftarget = p->fs + 1e-10 * fmax(1, fabs(p->fs)), .seed = 1, .scale = sc};
        const double f2 = mk_cmaes_box(fonly, &c2, p->n, x, p->lo, p->hi, &o);
        CHECK(o.status == 0 && f2 - p->fs <= tolf && xerr(p, x) <= 1e-3 && c2.viol == 0 && o.evals == c2.calls, "mk_cmaes_box, %s: f - f* %.2g, x off by %.2g, %ld calls, status %d, out of the box by %g", p->name,
              f2 - p->fs, xerr(p, x), o.evals, o.status, c2.viol);
        tc c3 = {p->n, 0, p->lo, p->hi, 0, {0}};
        memcpy(x, p->x0, sizeof x);
        mk_lbfgs_opts lo = {0};
        const double f3 = mk_lbfgsb(p->fg, &c3, p->n, x, p->lo, p->hi, &lo);
        double g[10];
        tc cg = {p->n, 0, NULL, NULL, 0, {0}};
        p->fg(x, g, &cg);
        const double pg = pgrad(p->n, x, g, p->lo, p->hi);
        CHECK((lo.status == 0 || lo.status == 1) && f3 - p->fs <= tolf && xerr(p, x) <= 1e-6 && c3.viol == 0 && lo.evals == c3.calls && (lo.status == 1 || pg <= 1e-10),
              "mk_lbfgsb, %s: f - f* %.2g, x off by %.2g, projected gradient %.2g, %d iterations, %ld calls, status %d, out of the box by %g", p->name, f3 - p->fs, xerr(p, x), pg, lo.iters_used,
              lo.evals, lo.status, c3.viol);
    }
    { /* a minimum on a corner: the bounds' own values, bit for bit */
        const int cs[3] = {3, 8, 10};
        int exact = 1;
        double near = 0;
        for (int k = 0; k < 3; k++) {
            const prob *p = &P[cs[k]];
            cur_fg = p->fg;
            double x[10], y[10], z[10], st[10], sc[10];
            for (int i = 0; i < p->n; i++) st[i] = width_step(p, i), sc[i] = width_scale(p, i);
            memcpy(x, p->x0, sizeof x), memcpy(y, p->x0, sizeof y), memcpy(z, p->x0, sizeof z);
            tc c = {p->n, 0, NULL, NULL, 0, {0}};
            mk_nm_box(fonly, &c, p->n, x, st, p->lo, p->hi, 20000, 1e-13, NULL);
            mk_cmaes_opts o = {.sigma0 = 0.3, .maxevals = 20000L * p->n, .xtol = 1e-8, .seed = 2, .scale = sc};
            mk_cmaes_box(fonly, &c, p->n, y, p->lo, p->hi, &o);
            mk_lbfgsb(p->fg, &c, p->n, z, p->lo, p->hi, NULL);
            for (int i = 0; i < p->n; i++) {
                exact &= z[i] == p->xs[i];
                near = fmax(near, fmax(fabs(x[i] - p->xs[i]), fabs(y[i] - p->xs[i])) / fmax(1, fabs(p->xs[i])));
            }
        }
        CHECK(exact && near <= 1e-12, "a minimum on a corner (Rosenbrock's, HS45's, Penalty I's): L-BFGS-B ends on the bounds' values exactly, Nelder-Mead (tol 1e-13) and CMA-ES (xtol 1e-8) within %.2g of them",
              near);
    }
    { /* CMA-ES's step size at a corner: without a target it shrinks to xtol as at an interior minimum */
        int ok = 1;
        long evs[2] = {0, 0};
        const int cs[2] = {5, 10};
        for (int k = 0; k < 2; k++) {
            const prob *p = &P[cs[k]];
            cur_fg = p->fg;
            double x[10], sc[10];
            for (int i = 0; i < p->n; i++) sc[i] = width_scale(p, i);
            memcpy(x, p->x0, sizeof x);
            tc c = {p->n, 0, NULL, NULL, 0, {0}};
            mk_cmaes_opts o = {.sigma0 = 0.3, .maxevals = 20000L * p->n, .xtol = 1e-8, .seed = 3, .scale = sc};
            const double f = mk_cmaes_box(fonly, &c, p->n, x, p->lo, p->hi, &o);
            evs[k] = o.evals;
            ok &= o.status == 1 && o.evals < 2500 * p->n && f - p->fs <= 1e-12;
        }
        CHECK(ok, "mk_cmaes_box's step size at a corner, no target, xtol 1e-8: HS4 and Penalty I end on xtol (status 1) in %ld and %ld calls, f within 1e-12", evs[0], evs[1]);
    }
    { /* a fixed variable: the same bytes as the problem without it */
        const prob *p = &P[11];
        const double st[3] = {0.4, 9, 0.8}, sc[3] = {2, 7, 4}, st2[2] = {0.4, 0.8}, sc2[2] = {2, 4}, rl[2] = {0, -2}, rh[2] = {2, 2};
        double x[3], z[2] = {p->x0[0], p->x0[2]};
        long e1, e2;
        cur_fg = p->fg;
        tc c = {3, 0, NULL, NULL, 0, {0}}, cr = {2, 0, NULL, NULL, 0, {0}};
        memcpy(x, p->x0, sizeof x);
        const double f1 = mk_nm_box(fonly, &c, 3, x, st, p->lo, p->hi, 5000, 1e-14, &e1), f2 = mk_nm_box(red_f, &cr, 2, z, st2, rl, rh, 5000, 1e-14, &e2);
        CHECK(f1 == f2 && e1 == e2 && x[0] == z[0] && x[2] == z[1] && x[1] == 0.5, "mk_nm_box, x2 fixed at 0.5: the same bytes as the two-variable problem (%ld calls, x2 %g)", e1, x[1]);
        memcpy(x, p->x0, sizeof x), z[0] = p->x0[0], z[1] = p->x0[2];
        mk_cmaes_opts o = {.sigma0 = 0.3, .maxevals = 8000, .ftarget = 1e-12, .seed = 4, .scale = sc}, o2 = {.sigma0 = 0.3, .maxevals = 8000, .ftarget = 1e-12, .seed = 4, .scale = sc2};
        const double g1 = mk_cmaes_box(fonly, &c, 3, x, p->lo, p->hi, &o), g2 = mk_cmaes_box(red_f, &cr, 2, z, rl, rh, &o2);
        CHECK(g1 == g2 && o.evals == o2.evals && o.status == o2.status && x[0] == z[0] && x[2] == z[1] && x[1] == 0.5,
              "mk_cmaes_box, x2 fixed at 0.5 (its scale 7 unread): the same bytes as the two-variable problem (%ld calls, status %d)", o.evals, o.status);
        memcpy(x, p->x0, sizeof x), z[0] = p->x0[0], z[1] = p->x0[2];
        mk_lbfgs_opts a = {0}, b = {0};
        const double h1 = mk_lbfgsb(p->fg, &c, 3, x, p->lo, p->hi, &a), h2 = mk_lbfgsb(red_fg, &cr, 2, z, rl, rh, &b);
        CHECK(h1 == h2 && a.evals == b.evals && a.iters_used == b.iters_used && x[0] == z[0] && x[2] == z[1] && x[1] == 0.5,
              "mk_lbfgsb, x2 fixed at 0.5: the same bytes as the two-variable problem (%d iterations, %ld calls)", a.iters_used, a.evals);
    }
    { /* infinite bounds, and NULL: mk_opt.h's calls, bit for bit */
        const double I = INFINITY, ninf[10] = {-I, -I, -I, -I, -I, -I, -I, -I, -I, -I}, pinf[10] = {I, I, I, I, I, I, I, I, I, I};
        int same = 1;
        long nev = 0;
        for (int k = 0; k < 2; k++) {
            double p1[2] = {-1.2, 1}, p2[2] = {-1.2, 1}, st[2] = {0.5, 0.5};
            long e1, e2;
            tc c = {2, 0, NULL, NULL, 0, {0}};
            const double f1 = mk_nm(rosen_f, &c, 2, p1, st, 10000, 1e-20, &e1), f2 = mk_nm_box(rosen_f, &c, 2, p2, st, k ? ninf : NULL, k ? pinf : NULL, 10000, 1e-20, &e2);
            same &= f1 == f2 && e1 == e2 && !memcmp(p1, p2, sizeof p1), nev = e1;
        }
        CHECK(same, "mk_nm_box with infinite bounds and with NULL: mk_nm's bytes on Rosenbrock (%ld calls)", nev);
        same = 1;
        for (int k = 0; k < 2; k++) {
            double p1[2] = {-1.2, 1}, p2[2] = {-1.2, 1};
            tc c = {2, 0, NULL, NULL, 0, {0}};
            mk_cmaes_opts o1 = {.sigma0 = 0.5, .maxevals = 20000, .ftarget = 1e-14, .seed = 1}, o2 = o1;
            const double f1 = mk_cmaes(rosen_f, &c, 2, p1, &o1), f2 = mk_cmaes_box(rosen_f, &c, 2, p2, k ? ninf : NULL, k ? pinf : NULL, &o2);
            same &= f1 == f2 && o1.evals == o2.evals && o1.status == o2.status && !memcmp(p1, p2, sizeof p1), nev = o1.evals;
        }
        CHECK(same, "mk_cmaes_box with infinite bounds and with NULL: mk_cmaes's bytes on Rosenbrock (%ld calls)", nev);
        same = 1;
        for (int k = 0; k < 2; k++) {
            double a10[10], b10[10], a4[4] = {0.7, -1.3, 0.2, 2.1}, b4[4] = {0.7, -1.3, 0.2, 2.1}, as[2] = {1, 1}, bs[2] = {1, 1};
            for (int i = 0; i < 10; i++) a10[i] = b10[i] = i % 2 ? 1 : -1.2;
            tc c10 = {10, 0, NULL, NULL, 0, {0}}, c2 = {2, 0, NULL, NULL, 0, {0}};
            mk_lbfgs_opts o1 = {0}, o2 = {0}, q1 = {.gtol = 1e-300, .ftol = 1e-300, .iters = 3000}, q2 = q1, s1 = {0}, s2 = {0};
            const double f1 = mk_lbfgs(rosen_fg, &c10, 10, a10, &o1), f2 = mk_lbfgsb(rosen_fg, &c10, 10, b10, k ? ninf : NULL, k ? pinf : NULL, &o2);
            const double g1 = mk_lbfgs(fg_quartic4, NULL, 4, a4, &q1), g2 = mk_lbfgsb(fg_quartic4, NULL, 4, b4, k ? ninf : NULL, k ? pinf : NULL, &q2);
            const double h1 = mk_lbfgs(fg_scaled, &c2, 2, as, &s1), h2 = mk_lbfgsb(fg_scaled, &c2, 2, bs, k ? ninf : NULL, k ? pinf : NULL, &s2);
            same &= f1 == f2 && o1.evals == o2.evals && o1.iters_used == o2.iters_used && o1.status == o2.status && !memcmp(a10, b10, sizeof a10);
            same &= g1 == g2 && q1.evals == q2.evals && q1.status == q2.status && !memcmp(a4, b4, sizeof a4);
            same &= h1 == h2 && s1.evals == s2.evals && s1.status == s2.status && !memcmp(as, bs, sizeof as);
        }
        CHECK(same, "mk_lbfgsb with infinite bounds and with NULL: mk_lbfgs's bytes on the 10-D chained Rosenbrock, |x|^4 to 1e-300 and a bowl scaled by 1e160");
    }
    { /* bounds that never bind, and a search that stays a margin inside them: the unbounded bytes too */
        const double lo[2] = {-5, -5}, hi[2] = {5, 5}, lo2[2] = {-10, -10}, hi2[2] = {10, 10};
        double p1[2] = {-1.2, 1}, p2[2] = {-1.2, 1}, st[2] = {0.5, 0.5};
        long e1, e2;
        tc c = {2, 0, NULL, NULL, 0, {0}}, cb = {2, 0, lo, hi, 0, {0}};
        const double f1 = mk_nm(rosen_f, &c, 2, p1, st, 10000, 1e-20, &e1), f2 = mk_nm_box(rosen_f, &cb, 2, p2, st, lo, hi, 10000, 1e-20, &e2);
        double q1[2] = {-1.2, 1}, q2[2] = {-1.2, 1};
        mk_cmaes_opts o1 = {.sigma0 = 0.5, .maxevals = 20000, .ftarget = 1e-14, .seed = 1}, o2 = o1;
        const double g1 = mk_cmaes(rosen_f, &c, 2, q1, &o1), g2 = mk_cmaes_box(rosen_f, &cb, 2, q2, lo2, hi2, &o2);
        CHECK(f1 == f2 && e1 == e2 && !memcmp(p1, p2, sizeof p1) && g1 == g2 && o1.evals == o2.evals && !memcmp(q1, q2, sizeof q1),
              "Rosenbrock in [-5, 5]^2 (Nelder-Mead) and [-10, 10]^2 (CMA-ES), every point a margin inside: the unbounded bytes (%ld and %ld calls)", e1, o1.evals);
    }
    { /* refusals: nothing called, NaN, counts 0 */
        const double I = INFINITY, ok_lo[2] = {-1, -1}, ok_hi[2] = {1, 1};
        const double bad_lo[5][2] = {{2, -1}, {NAN, -1}, {-1, -1}, {I, -1}, {-1, -1}}, bad_hi[5][2] = {{1, 1}, {1, 1}, {1, NAN}, {I, 1}, {1, -I}};
        const char *what[5] = {"lo > hi", "a NaN lo", "a NaN hi", "lo +inf", "hi -inf"};
        for (int k = 0; k < 5; k++) {
            double x[2] = {0, 0}, st[2] = {0.1, 0.1};
            tc c = {2, 0, NULL, NULL, 0, {0}};
            long ev = 7;
            const double f1 = mk_nm_box(sph_count, &c, 2, x, st, bad_lo[k], bad_hi[k], 100, 1e-9, &ev);
            mk_cmaes_opts o = {.sigma0 = 0.3, .seed = 1, .evals = 7};
            const double f2 = mk_cmaes_box(sph_count, &c, 2, x, bad_lo[k], bad_hi[k], &o);
            mk_lbfgs_opts lo = {.evals = 7, .iters_used = 7};
            const double f3 = mk_lbfgsb(sph_fg, &c, 2, x, bad_lo[k], bad_hi[k], &lo);
            CHECK(isnan(f1) && ev == 0 && isnan(f2) && o.status == -1 && o.evals == 0 && isnan(f3) && lo.status == -1 && lo.evals == 0 && lo.iters_used == 0 && c.calls == 0 && x[0] == 0 && x[1] == 0,
                  "refused, %s: all three return NaN with their counts 0, nothing called, x untouched (%ld calls)", what[k], c.calls);
        }
        const double starts[2][2] = {{NAN, 0}, {0, I}};
        for (int k = 0; k < 2; k++) {
            double x[2] = {starts[k][0], starts[k][1]}, st[2] = {0.1, 0.1};
            tc c = {2, 0, NULL, NULL, 0, {0}};
            long ev = 7;
            const double f1 = mk_nm_box(sph_count, &c, 2, x, st, ok_lo, ok_hi, 100, 1e-9, &ev), f1n = mk_nm_box(sph_count, &c, 2, x, st, NULL, NULL, 100, 1e-9, &ev);
            mk_cmaes_opts o = {.sigma0 = 0.3, .seed = 1};
            const double f2 = mk_cmaes_box(sph_count, &c, 2, x, ok_lo, ok_hi, &o);
            mk_lbfgs_opts lo = {0};
            const double f3 = mk_lbfgsb(sph_fg, &c, 2, x, ok_lo, ok_hi, &lo);
            CHECK(isnan(f1) && isnan(f1n) && ev == 0 && isnan(f2) && o.status == -1 && isnan(f3) && lo.status == -1 && c.calls == 0, "refused, a start of %s: in a box and with no bounds, nothing called", k ? "INFINITY" : "NaN");
        }
        double x[2] = {0, 0}, st[2] = {0.1, 0.1};
        tc c = {2, 0, NULL, NULL, 0, {0}};
        long ev = 7, ev2 = 7;
        const double a = mk_nm_box(sph_count, &c, 0, x, st, NULL, NULL, 10, 1e-9, &ev), b = mk_nm_box(sph_count, &c, MK_NM_MAX + 1, x, st, NULL, NULL, 10, 1e-9, &ev2);
        mk_cmaes_opts o1 = {.sigma0 = 0.3, .lambda = 1, .seed = 1}, o2 = {.sigma0 = 0.3, .seed = 1};
        const double f1 = mk_cmaes_box(sph_count, &c, 2, x, ok_lo, ok_hi, &o1), f2 = mk_cmaes_box(sph_count, &c, MK_CMA_MAX + 1, x, NULL, NULL, &o2), f3 = mk_cmaes_box(sph_count, &c, 2, x, ok_lo, ok_hi, NULL);
        mk_lbfgs_opts q = {0}, q2 = {0};
        const double g1 = mk_lbfgsb(sph_fg, &c, 0, x, NULL, NULL, &q), g2 = mk_lbfgsb(sph_fg, &c, -5, x, NULL, NULL, &q2);
        CHECK(isnan(a) && isnan(b) && ev == 0 && ev2 == 0 && isnan(f1) && o1.status == -1 && o1.evals == 0 && isnan(f2) && o2.status == -1 && isnan(f3) && isnan(g1) && q.status == -1 && isnan(g2) && q2.status == -1 && c.calls == 0,
              "refused: Nelder-Mead n 0 and %d, CMA-ES lambda 1, n %d and no options, L-BFGS-B n 0 and -5; nothing called", MK_NM_MAX + 1, MK_CMA_MAX + 1);
    }
    { /* L-BFGS-B's memory over 46340 pairs is refused (its k x k factor); with no finite bound the call is mk_lbfgs's */
        const double lo[2] = {-1, -1}, hi[2] = {1, 1};
        double x[2] = {0.5, 0.5}, y[2] = {0.5, 0.5}, z[2] = {0.5, 0.5};
        tc c = {2, 0, NULL, NULL, 0, {0}};
        mk_lbfgs_opts o = {.m = 46341}, q = {.m = 46341}, r = {.m = 46341};
        const double f1 = mk_lbfgsb(sph_fg, &c, 2, x, lo, hi, &o);
        const long c1 = c.calls;
        const double f2 = mk_lbfgsb(sph_fg, &c, 2, y, NULL, NULL, &q), f3 = mk_lbfgs(sph_fg, &c, 2, z, &r);
        CHECK(isnan(f1) && o.status == -1 && o.evals == 0 && c1 == 0 && x[0] == 0.5 && f2 == f3 && q.status == r.status && q.evals == r.evals && y[0] == z[0] && y[1] == z[1],
              "mk_lbfgsb with m 46341: refused in a box (nothing called), and with no bounds mk_lbfgs's result (f %g, status %d)", f2, q.status);
    }
    { /* a start outside the box is clamped onto it: the first call sees the clamped point */
        const double lo[2] = {-2, -2}, hi[2] = {2, 2};
        double x1[2] = {5, -7}, x2[2] = {5, -7}, x3[2] = {5, -7}, st[2] = {0.5, 0.5};
        tc c1 = {2, 0, lo, hi, 0, {0}}, c2 = c1, c3 = c1;
        mk_nm_box(rosen_f, &c1, 2, x1, st, lo, hi, 5000, 1e-16, NULL);
        mk_cmaes_opts o = {.sigma0 = 0.5, .maxevals = 20000, .ftarget = 1e-14, .seed = 1};
        mk_cmaes_box(rosen_f, &c2, 2, x2, lo, hi, &o);
        mk_lbfgsb(rosen_fg, &c3, 2, x3, lo, hi, NULL);
        CHECK(c1.first[0] == 2 && c1.first[1] == -2 && c2.first[0] == 2 && c2.first[1] == -2 && c3.first[0] == 2 && c3.first[1] == -2 && c1.viol == 0 && c2.viol == 0 && c3.viol == 0 &&
                  fabs(x1[0] - 1) < 1e-5 && fabs(x2[0] - 1) < 1e-5 && fabs(x3[0] - 1) < 1e-8,
              "a start (5, -7) outside [-2, 2]^2: each call's first point is (2, -2), none outside, and each reaches (1, 1) (%.7f, %.7f, %.10f)", x1[0], x2[0], x3[0]);
    }
    { /* every variable fixed: one call */
        const double lo[2] = {0.25, -3}, hi[2] = {0.25, -3};
        double x1[2] = {9, 9}, x2[2] = {9, 9}, x3[2] = {9, 9}, st[2] = {1, 1};
        tc c = {2, 0, NULL, NULL, 0, {0}};
        long ev = 0;
        const double f1 = mk_nm_box(sph_count, &c, 2, x1, st, lo, hi, 100, 1e-9, &ev);
        mk_cmaes_opts o = {.sigma0 = 0.3, .seed = 1};
        const double f2 = mk_cmaes_box(sph_count, &c, 2, x2, lo, hi, &o);
        mk_lbfgs_opts q = {0};
        const double f3 = mk_lbfgsb(sph_fg, &c, 2, x3, lo, hi, &q);
        CHECK(f1 == 9.0625 && f2 == 9.0625 && f3 == 9.0625 && ev == 1 && o.evals == 1 && o.status == 1 && q.evals == 1 && q.status == 0 && q.iters_used == 0 && c.calls == 3 && x1[0] == 0.25 && x2[1] == -3 && x3[0] == 0.25,
              "every variable fixed: one call each, f(0.25, -3) = 9.0625 (CMA-ES status 1, L-BFGS-B status 0, 0 iterations)");
    }
    { /* L-BFGS-B's Cauchy point and subspace step against dense evaluations of the model B = theta I - W M W' */
        enum { N = 10, MM = 5 };
        static double w[4000], Bm[N * N];
        double worst_sec = 0, worst_cp = 0, worst_c = 0, worst_du = 0;
        int local = 1;
        for (int trial = 0; trial < 8; trial++) {
            double G[N * N], A[N * N];
            for (int i = 0; i < N * N; i++) A[i] = t_rand();
            for (int i = 0; i < N; i++)
                for (int j = 0; j < N; j++) {
                    double s = 0;
                    for (int k = 0; k < N; k++) s += A[i * N + k] * A[j * N + k];
                    G[i * N + j] = s + (i == j) * 0.5;
                }
            mk_lbb_mem_ q = {N, MM, 0, 0, w, w + MM * N, w + 2 * MM * N, w + 2 * MM * N + MM * MM, w + 2 * MM * N + 2 * MM * MM, 1};
            double sl[N] = {0}, yl[N] = {0};
            for (int pr = 0; pr < trial; pr++) { /* 0 to 7 pairs into a memory of 5: it wraps from the sixth */
                for (int i = 0; i < N; i++) sl[i] = t_rand();
                for (int i = 0; i < N; i++) {
                    double s = 0;
                    for (int j = 0; j < N; j++) s += G[i * N + j] * sl[j];
                    yl[i] = s;
                }
                mk_lbb_push_(&q, sl, yl);
            }
            const int k = q.k, k2 = 2 * k;
            double M[100], e[10], out[10], W[N * 10];
            for (int j = 0; j < k2; j++) {
                for (int i = 0; i < k2; i++) e[i] = i == j;
                mk_lbb_msolve_(&q, e, out);
                for (int i = 0; i < k2; i++) M[i * k2 + j] = out[i];
            }
            for (int i = 0; i < N; i++) mk_lbb_wrow_(&q, i, W + i * k2);
            for (int i = 0; i < N; i++)
                for (int j = 0; j < N; j++) {
                    double s = 0;
                    for (int a = 0; a < k2; a++) for (int b = 0; b < k2; b++) s += W[i * k2 + a] * M[a * k2 + b] * W[j * k2 + b];
                    Bm[i * N + j] = (i == j) * q.theta - s;
                }
            if (k) /* the newest pair's secant equation, B s = y */
                for (int i = 0; i < N; i++) {
                    double s = 0;
                    for (int j = 0; j < N; j++) s += Bm[i * N + j] * sl[j];
                    worst_sec = fmax(worst_sec, fabs(s - yl[i]) / (1 + fabs(yl[i])));
                }
            double x[N], g[N], l[N], h[N], xc[N], d[N], t[N], c[10], wk[600], xb[N], r[N], du[N], z[N];
            int act[N], hp[N];
            for (int i = 0; i < N; i++) l[i] = -1 + 0.5 * t_rand(), h[i] = 1 + 0.5 * t_rand(), x[i] = mk_box_clamp_(0.9 * t_rand(), l[i], h[i]), g[i] = 3 * t_rand();
            x[0] = l[0], g[0] = 1;   /* held at its lower bound */
            x[1] = h[1], g[1] = 0.5; /* at its upper bound, pushed inside */
            mk_lbb_cauchy_(&q, N, x, g, l, h, xc, d, act, c, t, hp, wk);
            /* the model along the path P(x - tau g), on a grid: xc must be its first local minimum (no grid point before it lower) */
            double tc_ = -1;
            for (int i = 0; i < N; i++) if (!act[i] && g[i] != 0 && xc[i] > l[i] && xc[i] < h[i]) { tc_ = (x[i] - xc[i]) / g[i]; break; }
            double mc = 0, mprev = INFINITY, mbefore = INFINITY;
            for (int i = 0; i < N; i++) { double s = 0; for (int j = 0; j < N; j++) s += Bm[i * N + j] * (xc[j] - x[j]); mc += (xc[i] - x[i]) * (g[i] + 0.5 * s); }
            for (int sgrid = 0; sgrid <= 4000 && tc_ >= 0; sgrid++) {
                const double tau = tc_ * sgrid / 4000;
                double m = 0;
                for (int i = 0; i < N; i++) z[i] = mk_box_clamp_(x[i] - tau * g[i], l[i], h[i]);
                for (int i = 0; i < N; i++) { double s = 0; for (int j = 0; j < N; j++) s += Bm[i * N + j] * (z[j] - x[j]); m += (z[i] - x[i]) * (g[i] + 0.5 * s); }
                if (sgrid < 4000) mbefore = fmin(mbefore, m);
                local &= !(m > mprev + 1e-12) || sgrid == 0; /* decreasing all the way to xc */
                mprev = m;
            }
            for (int s = -1; s <= 1; s += 2) { /* and lower than its neighbours a little either side */
                double m = 0;
                for (int i = 0; i < N; i++) z[i] = mk_box_clamp_(x[i] - (tc_ + s * 1e-5) * g[i], l[i], h[i]);
                for (int i = 0; i < N; i++) { double sm = 0; for (int j = 0; j < N; j++) sm += Bm[i * N + j] * (z[j] - x[j]); m += (z[i] - x[i]) * (g[i] + 0.5 * sm); }
                local &= tc_ >= 0 && m >= mc - 1e-12;
            }
            worst_cp = fmax(worst_cp, mc - fmin(mc, mbefore));
            for (int a = 0; a < k2; a++) { double s = 0; for (int i = 0; i < N; i++) s += W[i * k2 + a] * (xc[i] - x[i]); worst_c = fmax(worst_c, fabs(s - c[a])); }
            local &= act[0] == 1 && act[1] == 0;
            /* the subspace step against B_FF du = -(g + B (xc - x))_F, solved densely */
            mk_lbb_subspace_(&q, N, x, g, l, h, xc, act, c, xb, r, du, wk);
            int F[N], nf = 0;
            for (int i = 0; i < N; i++) if (!act[i]) F[nf++] = i;
            double BF[N * N], rf[N];
            for (int a = 0; a < nf; a++) {
                double s = g[F[a]];
                for (int j = 0; j < N; j++) s += Bm[F[a] * N + j] * (xc[j] - x[j]);
                rf[a] = -s;
                for (int b = 0; b < nf; b++) BF[a * nf + b] = Bm[F[a] * N + F[b]];
            }
            mk_chol(BF, nf), mk_chol_solve(BF, nf, rf);
            for (int a = 0; a < nf; a++) worst_du = fmax(worst_du, fabs(du[F[a]] - rf[a]) / fmax(1, fabs(rf[a])));
        }
        CHECK(worst_sec < 1e-12, "L-BFGS-B's compact model: B s = y for the newest pair, 0 to 7 pairs in a memory of 5 (it wraps), worst %.2g", worst_sec);
        CHECK(local && worst_cp <= 1e-12 && worst_c < 1e-12, "the generalized Cauchy point: the first minimum of the model along the projected path (no lower point before it on a 4000-point grid, %.2g; c = W'(xc - x) to %.2g), a variable held at its bound kept there",
              worst_cp, worst_c);
        CHECK(worst_du < 1e-12, "the subspace step: B_FF du = -r_F solved densely agrees to %.2g", worst_du);
    }
    { /* convex bound QPs n 6 against every one of the 3^6 active sets */
        enum { N = 6 };
        double worst = 0;
        int found = 1, st0 = 1;
        for (int trial = 0; trial < 4; trial++) {
            double G[N * N], A[N * N], a[N], lo[N], hi[N], xu[N], best[N] = {0};
            for (int i = 0; i < N * N; i++) A[i] = t_rand();
            for (int i = 0; i < N; i++)
                for (int j = 0; j < N; j++) {
                    double s = 0;
                    for (int k = 0; k < N; k++) s += A[i * N + k] * A[j * N + k];
                    G[i * N + j] = s + (i == j) * 0.2;
                }
            for (int i = 0; i < N; i++) xu[i] = 2 * t_rand(), lo[i] = -1, hi[i] = 1;
            for (int i = 0; i < N; i++) { double s = 0; for (int j = 0; j < N; j++) s += G[i * N + j] * xu[j]; a[i] = s; }
            int kkt = 0;
            for (int code = 0; code < 729; code++) { /* each variable free, at lo or at hi */
                int st[N], cc = code, F[N], nf = 0;
                double x[N], R[N * N], b[N];
                for (int i = 0; i < N; i++) st[i] = cc % 3, cc /= 3, x[i] = st[i] == 1 ? lo[i] : st[i] == 2 ? hi[i] : 0;
                for (int i = 0; i < N; i++) if (!st[i]) F[nf++] = i;
                for (int p = 0; p < nf; p++) {
                    double s = a[F[p]];
                    for (int j = 0; j < N; j++) if (st[j]) s -= G[F[p] * N + j] * x[j];
                    b[p] = s;
                    for (int q2 = 0; q2 < nf; q2++) R[p * nf + q2] = G[F[p] * N + F[q2]];
                }
                if (nf && (mk_chol(R, nf) || mk_chol_solve(R, nf, b))) continue;
                for (int p = 0; p < nf; p++) x[F[p]] = b[p];
                int ok = 1;
                for (int i = 0; i < N; i++) {
                    double gi = -a[i];
                    for (int j = 0; j < N; j++) gi += G[i * N + j] * x[j];
                    if (!st[i]) ok &= x[i] >= lo[i] && x[i] <= hi[i];
                    else ok &= st[i] == 1 ? gi >= 0 : gi <= 0;
                }
                if (ok) kkt++, memcpy(best, x, sizeof best);
            }
            found &= kkt == 1;
            double x[N] = {0};
            qpc q = {{N, 0, lo, hi, 0, {0}}, G, a};
            mk_lbfgs_opts o = {0};
            mk_lbfgsb(qp_fg, &q, N, x, lo, hi, &o);
            st0 &= (o.status == 0 || o.status == 1) && q.c.viol == 0;
            for (int i = 0; i < N; i++) worst = fmax(worst, fabs(x[i] - best[i]));
        }
        CHECK(found && st0 && worst < 1e-9, "mk_lbfgsb, 4 convex bound QPs n 6: the one KKT point of the 729 active sets, to %.2g, each with status 0 or 1 (f at its rounding)", worst);
    }
    { /* a variable held at its bound and coupled strongly to the free ones: its y_i kept out of the pairs */
        enum { N = 40, NA = 20 };
        static double G[N * N], a[N];
        double lo[N], hi[N], x[N] = {0}, Q[NA * NA];
        for (int i = 0; i < NA * NA; i++) Q[i] = t_rand();
        for (int c = 0; c < NA; c++) { /* an orthogonal Q by Gram-Schmidt: the free block's curvatures 1 to 100 */
            for (int p = 0; p < c; p++) {
                double d = 0;
                for (int r = 0; r < NA; r++) d += Q[r * NA + c] * Q[r * NA + p];
                for (int r = 0; r < NA; r++) Q[r * NA + c] -= d * Q[r * NA + p];
            }
            double nn = 0;
            for (int r = 0; r < NA; r++) nn += Q[r * NA + c] * Q[r * NA + c];
            for (int r = 0; r < NA; r++) Q[r * NA + c] /= sqrt(nn);
        }
        for (int i = 0; i < NA; i++)
            for (int j = 0; j < NA; j++) {
                double s = 0;
                for (int k = 0; k < NA; k++) s += Q[i * NA + k] * pow(100, k / (NA - 1.0)) * Q[j * NA + k];
                G[(NA + i) * N + NA + j] = s;
            }
        for (int i = 0; i < NA; i++) for (int j = NA; j < N; j++) G[i * N + j] = G[j * N + i] = 300 * t_rand() / sqrt(NA);
        for (int i = 0; i < NA; i++) G[i * N + i] = 1 + 2 * 300.0 * 300;
        for (int i = 0; i < N; i++) lo[i] = -1, hi[i] = 1, a[i] = i < NA ? (i % 2 ? 1 : -1) * 1e3 * (1 + 300.0 * 300) : t_rand();
        qpc q = {{N, 0, lo, hi, 0, {0}}, G, a};
        mk_lbfgs_opts o = {.gtol = 1e-8};
        mk_lbfgsb(qp_fg, &q, N, x, lo, hi, &o);
        int held = 1;
        for (int i = 0; i < NA; i++) held &= x[i] == (i % 2 ? hi[i] : lo[i]);
        CHECK(held && o.iters_used <= 15, "mk_lbfgsb, 20 variables held at bounds and coupled 300 x to 20 free ones: every one held, %d iterations (15 at most; 186 over ten such with their y_i kept)", o.iters_used);
    }
    { /* a bowl scaled by 1e160 in a box, a NaN gradient, and 1000 separable variables */
        const double lo[2] = {0.5, -1}, hi[2] = {2, 1};
        double x[2] = {1.5, 0.7};
        tc c = {2, 0, lo, hi, 0, {0}};
        mk_lbfgs_opts o = {0};
        mk_lbfgsb(fg_scaled, &c, 2, x, lo, hi, &o);
        /* status 1 allowed: at gradients of 1e161 the absolute gtol needs y = 0 exactly, and f is at its rounding long
           before; 1.15.2's status 0 here came through NaN directions (M v overflowing), each dropping the memory */
        CHECK((o.status == 0 || o.status == 1) && x[0] == 0.5 && fabs(x[1]) < 1e-12, "mk_lbfgsb, f = 1e160 (x^2 + 10 y^2) in [0.5, 2] x [-1, 1]: (0.5, %.2g), status %d, %d iterations", x[1], o.status, o.iters_used);
        double y[2] = {0.3, 0.1};
        tc c2 = {2, 0, NULL, NULL, 0, {0}};
        mk_lbfgs_opts q = {0};
        mk_lbfgsb(fg_nan, &c2, 2, y, lo, hi, &q);
        CHECK(q.status == -1 && q.evals == 1 && q.iters_used == 0 && c2.calls == 1, "mk_lbfgsb, a NaN gradient at the start: status -1 after the one call (%ld)", c2.calls);
        double bx = 0;
        const double bl = 0, bh = 1;
        mk_lbfgs_opts bo = {0};
        const double bf = mk_lbfgsb(boundary_kink, NULL, 1, &bx, &bl, &bh, &bo);
        CHECK(bo.status == 0 && fabs(bx - 0.75) < 1e-12 && bf < 1e-24,
              "mk_lbfgsb with a NaN trial slope at the bound: reaches the interior minimum at 0.75, x %.17g, f %.3g, status %d", bx, bf, bo.status);
        static double z[1000], l1[1000], h1[1000];
        int nb = 0;
        for (int i = 0; i < 1000; i++) C1000[i] = 2 * t_rand(), W1000[i] = 0.5 + 0.5 * (t_rand() + 1), l1[i] = -1, h1[i] = 1, z[i] = 0, nb += fabs(C1000[i]) > 1;
        tc c3 = {16, 0, NULL, NULL, 0, {0}}; /* the first 16 watched */
        mk_lbfgs_opts s = {0};
        const double fz = mk_lbfgsb(fg_sep, &c3, 1000, z, l1, h1, &s), res = sqrt(DBL_EPSILON * fabs(fz) / 0.5);
        double e = 0;
        int exact = 1;
        for (int i = 0; i < 1000; i++) {
            const double want = mk_box_clamp_(C1000[i], -1, 1);
            if (fabs(C1000[i]) > 1) exact &= z[i] == want;
            else e = fmax(e, fabs(z[i] - want));
        }
        CHECK((s.status == 0 || s.status == 1) && exact && e < res, "mk_lbfgsb, 1000 separable variables in [-1, 1]^1000, %d of them pushed past a bound: those at the bound exactly, the rest within %.2g (f's rounding resolves %.2g), %d iterations, status %d",
              nb, e, res, s.iters_used, s.status);
    }
    { /* a linear f in a box: the line search stops on the box's edge at once */
        int ok = 1;
        long calls[3];
        for (int k = 0, n = 2; k < 3; k++, n *= 3) {
            double lo[18], hi[18], x[18];
            for (int i = 0; i < n; i++) lo[i] = -1 - 0.1 * i, hi[i] = 1 + 0.05 * i, x[i] = 0.1 * i - 0.5;
            tc c = {n, 0, lo, hi, 0, {0}};
            mk_lbfgs_opts o = {0};
            mk_lbfgsb(lin_fg, &c, n, x, lo, hi, &o);
            for (int i = 0; i < n; i++) ok &= x[i] == hi[i];
            ok &= o.status == 0 && c.calls <= 6 && c.viol == 0, calls[k] = c.calls;
        }
        CHECK(ok, "mk_lbfgsb, a linear f in a box, n 2, 6, 18: the upper corner exactly, status 0, in %ld, %ld and %ld calls (6 at most)", calls[0], calls[1], calls[2]);
    }
    { /* HS110 from 12 starts in its box: its log barriers stay finite, no point outside */
        const prob *p = &P[9];
        int ok = 1;
        double viol = 0;
        for (int s = 0; s < 12; s++) {
            double x[10];
            for (int i = 0; i < 10; i++) x[i] = p->lo[i] + (p->hi[i] - p->lo[i]) * 0.5 * (1 + t_rand());
            tc c = {10, 0, p->lo, p->hi, 0, {0}};
            mk_lbfgs_opts o = {0};
            const double f = mk_lbfgsb(p->fg, &c, 10, x, p->lo, p->hi, &o);
            ok &= f - p->fs <= 1e-8 * fabs(p->fs) && xerr(p, x) <= 1e-6, viol = fmax(viol, c.viol);
        }
        CHECK(ok && viol == 0, "mk_lbfgsb, HS110 from 12 starts in its box: each at the answer, no point outside (by %g)", viol);
    }
    { /* a held variable's gradient 1e300 does not set the scale of the free ones' path */
        const double lo[2] = {-INFINITY, 0}, hi[2] = {INFINITY, 1};
        double x[2] = {0, 0};
        tc c = {2, 0, lo, hi, 0, {0}};
        mk_lbfgs_opts o = {0};
        const double f = mk_lbfgsb(held_fg, &c, 2, x, lo, hi, &o);
        CHECK(o.status == 0 && x[0] == 3 && x[1] == 0 && f == 0, "mk_lbfgsb, G x1 + (x0 - 3)^2 with x1 held at 0 by G = 1e300: (%g, %g), status %d", x[0], x[1], o.status);
    }
    { /* a projection that undoes the Cauchy point's progress (g.d at rounding) is cut back */
        const double lo[2] = {-0x1.4c43a1eb44e4cp+0, -0x1.38095b9a28e9bp+0}, hi[2] = {0x1.7d0c25f92014p-1, 0x1.a53d4847ae257p-1};
        const double xs[2] = {hi[0], (QA[1] - QG[2] * hi[0]) / QG[3]};
        double x[2] = {-0x1.a73724f9b621p+0, -0x1.1c9f9afd547bep+0};
        tc c = {2, 0, lo, hi, 0, {0}};
        mk_lbfgs_opts o = {.m = 4, .gtol = 1e-12};
        mk_lbfgsb(qp2_fg, &c, 2, x, lo, hi, &o);
        CHECK(o.status == 0 && x[0] == xs[0] && fabs(x[1] - xs[1]) < 1e-12, "mk_lbfgsb, a 2-variable convex bound QP where the projected subspace point is no better than the Cauchy point: the answer (%.12f, %.12f), status %d",
              x[0], x[1], o.status);
    }
    { /* two variables reaching their bounds at the same t: the Cauchy point the same whichever comes first */
        enum { N = 3, K = 3 };
        static const double S0[K][N] = {{-0x1.fd92d9fc14a5p-3, 0x1.d92e5d6d26b1p-2, 0x1.ee361e3ca05a4p-2}, {0x1.fcf6b61711a36p-1, -0x1.5d136fb941d7cp-2, 0x1.04e72633f7aap-5},
                                        {0x1.faf0f2479cb06p-1, 0x1.04d513534dd8ap-1, -0x1.48dbbaa134ecp-3}};
        static const double Y0[K][N] = {{-0x1.181c8616a5f2ap-5, 0x1.04f06db3a2ecap-3, 0x1.8d72c679f8588p-3}, {0x1.9f047ff1d91cdp-1, -0x1.949abcf732b69p-3, 0x1.d673ebac28b99p-2},
                                        {0x1.c4a2b4a8b2ce7p-1, 0x1.6d8f457f760dp-1, -0x1.d311a04555f7bp-3}};
        static const double X0[N] = {-0x1.cab5c972dd3cdp-3, -0x1.cab5c972dd3cdp-3, -0x1.8c7e5cb822cdp+0}, G0[N] = {0x1.61b45f9bd5d92p+0, 0x1.61b45f9bd5d92p+0, -0x1.1ee9c4f14f8d8p+1};
        static const double L0[N] = {-0x1.4164a977c9964p+0, -0x1.4164a977c9964p+0, -0x1.8c7e5cb822cdp+0}, H0[N] = {INFINITY, INFINITY, 0x1.53c60ba6e1475p+0};
        const int perm[2][N] = {{0, 1, 2}, {1, 0, 2}};
        double xc[2][N];
        for (int r = 0; r < 2; r++) {
            static double w[200];
            double S[N], Y[N], x[N], g[N], l[N], h[N], xo[N], d[N], c[2 * K], t[N], wk[200];
            int act[N], hp[N];
            mk_lbb_mem_ q = {N, K, 0, 0, w, w + K * N, w + 2 * K * N, w + 2 * K * N + K * K, w + 2 * K * N + 2 * K * K, 1};
            for (int p = 0; p < K; p++) {
                for (int i = 0; i < N; i++) S[i] = S0[p][perm[r][i]], Y[i] = Y0[p][perm[r][i]];
                mk_lbb_push_(&q, S, Y);
            }
            for (int i = 0; i < N; i++) x[i] = X0[perm[r][i]], g[i] = G0[perm[r][i]], l[i] = L0[perm[r][i]], h[i] = H0[perm[r][i]];
            mk_lbb_cauchy_(&q, N, x, g, l, h, xo, d, act, c, t, hp, wk);
            for (int i = 0; i < N; i++) xc[r][perm[r][i]] = xo[i];
        }
        CHECK(fabs(xc[0][2] - xc[1][2]) < 1e-12 && xc[0][0] == xc[1][0] && xc[0][1] == xc[1][1] && fabs(xc[0][2] - 0.463364912) < 1e-6,
              "the Cauchy point at a tied breakpoint: the same in both orders of the tied variables, x3 %.9f and %.9f (0.463364912, the first minimum along the path by a dense search)", xc[0][2], xc[1][2]);
    }
    { /* infinite bounds keep a NaN coordinate a NaN, as mk_nm sees it: f unbounded below overflows the simplex */
        const double I = INFINITY, lo[2] = {-I, -I}, hi[2] = {I, I};
        double p1[2] = {0.3, -0.2}, p2[2] = {0.3, -0.2}, st[2] = {0.5, 0.3};
        tc c1 = {2, 0, NULL, NULL, 0, {0}}, c2 = c1;
        long e1, e2;
        const double v1 = mk_nm(unb_f, &c1, 2, p1, st, 4000, 1e-12, &e1), v2 = mk_nm_box(unb_f, &c2, 2, p2, st, lo, hi, 4000, 1e-12, &e2);
        CHECK(!memcmp(&v1, &v2, sizeof v1) && e1 == e2 && !memcmp(p1, p2, sizeof p1), "mk_nm_box with infinite bounds on exp(-x0) - x1 (unbounded below; the simplex overflows to NaN): mk_nm's bytes (%ld calls)", e1);
    }
    {
        const double x = 0, d = 1, lo = 0, hi = 4;
        double g, xn, gn, fn;
        const double f = narrow_bowl(&x, &g, NULL);
        long ev = 0;
        int rc = mk_lbb_search_(narrow_bowl, NULL, 1, &x, f, g, &d, 2, hi, &lo, &hi, &xn, &gn, &fn, &ev);
        double xp = x;
        mk_lbfgs_opts o = {.iters = 1};
        const double fp = mk_lbfgsb(narrow_bowl, NULL, 1, &xp, &lo, &hi, &o);
        CHECK(rc == 1 && xn > lo && xn < hi && fn <= f + 1e-4 * xn * g && fabs(gn) > -0.9 * g &&
              xp > lo && xp < hi && fp <= f + 1e-4 * xp * g,
              "bounded line search with no representable Wolfe step: sufficient decrease only, rc %d (1), slope %.17g, accepted x %.17g", rc, gn, xp);
    }
    { /* the line search's step doubling past the largest double with no bound ahead: a held coordinate stays put */
        const double l[2] = {-INFINITY, 0.5}, h[2] = {INFINITY, 1}, x[2] = {0, 0.5}, d[2] = {1, 0};
        double xn[2], gn[2], fnew;
        long ev = 0;
        tc c = {2, 0, l, h, 0, {0}};
        mk_lbb_search_(lin2_fg, &c, 2, x, -0.5, -1, d, 0x1p1000, INFINITY, l, h, xn, gn, &fnew, &ev);
        CHECK(c.viol == 0 && c.calls == ev, "L-BFGS-B's line search from a step of 2^1000 along a direction with no bound: no point with a NaN or outside the box (%ld calls)", ev);
    }
    { /* every variable fixed and f NaN: status -1 */
        const double lo[2] = {1, 2}, hi[2] = {1, 2};
        double x[2] = {0, 0};
        tc c = {2, 0, NULL, NULL, 0, {0}};
        mk_lbfgs_opts o = {0};
        const double f = mk_lbfgsb(nan_fg, &c, 2, x, lo, hi, &o);
        long ev = 0;
        double st[2] = {1, 1}, y[2] = {0, 0};
        const double f2 = mk_nm_box(nan_f, &c, 2, y, st, lo, hi, 10, 1e-9, &ev);
        CHECK(isnan(f) && o.status == -1 && o.evals == 1 && isnan(f2) && ev == 1 && c.calls == 2, "every variable fixed and f NaN: L-BFGS-B status %d after one call, Nelder-Mead NaN after one call", o.status);
    }
    { /* the bytes this version gives on Rosenbrock in its four boxes, HS2, and a mixed-curvature problem (+, * and sqrt only:
         the same on every machine) */
        unsigned long long hsh = 1469598103934665603ULL;
        {
            double x[6], lo[6], hi[6];
            for (int i = 0; i < 6; i++) lo[i] = -1, hi[i] = 1, x[i] = 0.05 * i;
            tc c = {6, 0, lo, hi, 0, {0}};
            mk_lbfgs_opts o = {0};
            const double f = mk_lbfgsb(mix_fg, &c, 6, x, lo, hi, &o);
            hsh = fnv(x, sizeof x, hsh), hsh = fnv(&f, sizeof f, hsh), hsh = fnv(&o.iters_used, sizeof o.iters_used, hsh), hsh = fnv(&o.evals, sizeof o.evals, hsh);
        }
        for (int pi = 0; pi < 5; pi++) {
            const prob *p = &P[pi];
            double x[10], st[10];
            memcpy(x, p->x0, sizeof x);
            tc c = {p->n, 0, NULL, NULL, 0, {0}};
            mk_lbfgs_opts o = {0};
            const double f = mk_lbfgsb(p->fg, &c, p->n, x, p->lo, p->hi, &o);
            hsh = fnv(x, sizeof(double) * 2, hsh), hsh = fnv(&f, sizeof f, hsh), hsh = fnv(&o.iters_used, sizeof o.iters_used, hsh), hsh = fnv(&o.evals, sizeof o.evals, hsh);
            for (int i = 0; i < p->n; i++) st[i] = width_step(p, i);
            memcpy(x, p->x0, sizeof x);
            long ev = 0;
            cur_fg = p->fg;
            const double fn = mk_nm_box(fonly, &c, p->n, x, st, p->lo, p->hi, 20000, 1e-13, &ev);
            hsh = fnv(x, sizeof(double) * 2, hsh), hsh = fnv(&fn, sizeof fn, hsh), hsh = fnv(&ev, sizeof ev, hsh);
        }
        printf("info  the recorded bytes' hash: %016llx\n", hsh);
        CHECK(hsh == 0x986678bb0d5be55dULL, "the bytes recorded for this version: L-BFGS-B and Nelder-Mead on Rosenbrock in four boxes and HS2, L-BFGS-B on a problem of mixed curvature (hash %016llx)", hsh);
    }
    { /* a bound past 1.3e155, the transformation's square and root formed without overflow */
        const double l = -1e300, h = 1e300, al = mk_box_margin_(l, h, l), au = mk_box_margin_(l, h, h);
        double worst = 0;
        for (int k = 0; k <= 8; k++) { /* over the lower margin: T(y) = l + (y - (l - a))^2 / (4 a), from l - a to l + a */
            const double y = l - al + al * k / 4, u = (y - (l - al)) / (2 * al), xr = l + al * u * u, x = mk_box_t_(y, l, h, al, au);
            worst = fmax(worst, fabs(x - xr) / (4 * DBL_EPSILON * al));
            const double x2 = l + al * k / 8, y2 = mk_box_tinv_(x2, l, h, al, au), xb = mk_box_t_(y2, l, h, al, au);
            worst = fmax(worst, isfinite(y2) ? fabs(xb - x2) / (4 * DBL_EPSILON * al) : INFINITY);
        }
        double x = -9.9e299;
        const double st = 1e298;
        tc c = {1, 0, &l, &h, 0, {0}};
        long ev = 0;
        mk_nm_box(far_f, &c, 1, &x, &st, &l, &h, 500, 0, &ev);
        CHECK(worst <= 1 && c.first[0] == -9.9e299 && fabs(x + 9.9e299) <= 1e297,
              "T in [-1e300, 1e300] (a margin of 5e298): T over the lower margin and T(T^-1(x)) within %.2f of 4 units of the margin's rounding; mk_nm_box from -9.9e299 sees it first (%.6g) and ends at %.6g",
              worst, c.first[0], x);
    }
    { /* the empty model's theta rescaled when its step rounds to nothing or is far out of scale */
        const double lo = -1e9;
        double x = 9.5e9;
        tc c = {1, 0, &lo, NULL, 0, {0}};
        mk_lbfgs_opts o = {0};
        mk_lbfgsb(tiny_fg, &c, 1, &x, &lo, NULL, &o);
        CHECK(fabs(x - 1e9) <= 1e3 && o.status == 0 && c.viol == 0,
              "mk_lbfgsb from 9.5e9 on 2^-62 (x - 1e9)^2 / 2, |g| under half an ulp of x: reaches 1e9 (x %.10g, status %d, %d iterations, %ld calls)", x, o.status, o.iters_used, o.evals);
        const double l2[2] = {-0x1.fd2e89b65fd13p+4, -INFINITY}, h2[2] = {-0x1.f2e8515d46429p+4, INFINITY}, xs[2] = {-0x1.f636652b49a01p+4, -0x1.07615cbbb00bdp+5};
        double y[2] = {-0x1.fd2e89b65fd13p+4, -0x1.907201074ac62p+4};
        tc c2 = {2, 0, l2, h2, 0, {0}};
        mk_lbfgs_opts o2 = {0};
        mk_lbfgsb(huge_fg, &c2, 2, y, l2, h2, &o2);
        const double d = fmax(fabs(y[0] - xs[0]), fabs(y[1] - xs[1])) / (h2[0] - l2[0]);
        CHECK(d <= 1e-4 && c2.viol == 0, "mk_lbfgsb on a 2-variable box QP scaled by 2^786 (gradients 1e238, a restart after a memory drop): |x - x*| %.2g box widths (status %d, %d iterations, %ld calls)", d,
              o2.status, o2.iters_used, o2.evals);
    }
    { /* M v with s.y and v past 1e154, their product formed after the division */
        enum { N = 3, M = 4 };
        static double w[2 * M * N + 3 * M * M];
        mk_lbb_mem_ q = {N, M, 0, 0, w, w + M * N, w + 2 * M * N, w + 2 * M * N + M * M, w + 2 * M * N + 2 * M * M, 1};
        const double S[2][N] = {{1, 0.5, -0.25}, {-0.5, 1, 0.75}};
        for (int p = 0; p < 2; p++) {
            double y[N];
            for (int i = 0; i < N; i++) y[i] = 0x1p540 * S[p][i] * (1 + 0.1 * i);
            mk_lbb_push_(&q, S[p], y);
        }
        const double dv[N] = {0.3, -0.7, 0.2};
        double v[4], out[4];
        for (int j = 0; j < 2; j++) {
            const double *yj = mk_lbb_y_(&q, j), *sj = mk_lbb_s_(&q, j);
            v[j] = yj[0] * dv[0] + yj[1] * dv[1] + yj[2] * dv[2], v[2 + j] = q.theta * (sj[0] * dv[0] + sj[1] * dv[1] + sj[2] * dv[2]);
        }
        mk_lbb_msolve_(&q, v, out);
        /* [-D L'; L theta S'S] out = v, in long double */
        long double r = 0, sc = 0;
        for (int a = 0; a < 2; a++) {
            const double *sa = mk_lbb_s_(&q, a);
            long double t1 = -(long double)q.SY[a * M + a] * out[a], t2 = 0, n1 = fabsl(t1), n2 = 0;
            for (int b = 0; b < 2; b++) {
                const double *sb = mk_lbb_s_(&q, b);
                if (b > a) t1 += (long double)q.SY[b * M + a] * out[2 + b], n1 += fabsl((long double)q.SY[b * M + a] * out[2 + b]); /* L' */
                if (b < a) t2 += (long double)q.SY[a * M + b] * out[b], n2 += fabsl((long double)q.SY[a * M + b] * out[b]); /* L */
                const long double ss = (long double)sa[0] * sb[0] + (long double)sa[1] * sb[1] + (long double)sa[2] * sb[2];
                t2 += q.theta * ss * out[2 + b], n2 += fabsl(q.theta * ss * out[2 + b]);
            }
            r = fmaxl(r, fmaxl(fabsl(t1 - v[a]) / n1, fabsl(t2 - v[2 + a]) / n2)), sc = fmaxl(sc, fmaxl(n1, n2));
        }
        int fin = 1;
        for (int j = 0; j < 4; j++) fin &= isfinite(out[j]) != 0;
        CHECK(fin && r <= 1e-10, "M v with y = 2^540 s (s.y 1e162, v 1e162): finite, [-D L'; L theta S'S] (M v) = v within %.2Lg of its terms", fin ? r : (long double)INFINITY);
        const double lo[2] = {-0x1.8951443b771a6p+47, -0x1.2aa0997f40181p+42}, hi[2] = {INFINITY, -0x1.fd9ec2ec70ba8p+41}, xs[2] = {-0x1.88606d4fc101bp+47, -0x1.2aa0997f40181p+42};
        double x[2] = {-0x1.c951443b771a6p+47, 0x1.f80984f44e3d1p+47};
        tc c = {2, 0, lo, hi, 0, {0}};
        mk_lbfgs_opts o = {0};
        mk_lbfgsb(b3_fg, &c, 2, x, lo, hi, &o);
        const double d = fmax(fabs(x[0] - xs[0]), fabs(x[1] - xs[1]));
        CHECK(d <= 1e-6 * fabs(xs[0]) && (o.status == 0 || o.status == 1) && c.viol == 0,
              "mk_lbfgsb on a 2-variable box QP scaled by 2^557 (gradients 1e153): |x - x*| %.3g of |x*| %.3g (status %d, %d iterations, %ld calls)", d, fabs(xs[0]), o.status, o.iters_used, o.evals);
    }
    return wrong;
}

