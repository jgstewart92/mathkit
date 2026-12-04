/* Exact lines (coax, two wires in a round shield and in open air, two dielectric layers, a floating tube, strips between
   planes), each inside its bracket. A round conductor's value is bracketed by the polygons inside and outside its circle;
   where the polygon has an exact value of its own (regular, concentric) that is the reference. Then the matrices, several
   conductors, the drawing (tiles, snapping, priorities, places and sizes), the refusals, and memory that runs out. */
#include <stdlib.h>
static int fail_call = -1, alloc_calls;
static int refuse(void) { return fail_call >= 0 && alloc_calls++ == fail_call; }
static void *t_malloc_(size_t n) { return refuse() ? NULL : malloc(n); }
static int guarded, guards, over; /* with guarded set: 64 KiB of zeros behind every calloc, looked at when it is freed */
static struct { char *p; size_t n; } guard[4096];
static void *t_calloc_(size_t n, size_t s)
{
    if (refuse()) return NULL;
    if (!guarded || guards == 4096) return calloc(n, s);
    char *p = calloc(n * s + 65536, 1);
    if (p) guard[guards].p = p, guard[guards++].n = n * s;
    return p;
}
static void t_free_(void *p)
{
    for (int i = guards; p && i-- > 0;) if (guard[i].p == p) {
        for (int k = 0; k < 65536; k++) if (guard[i].p[guard[i].n + (size_t)k]) { over++; break; }
        guard[i] = guard[--guards];
        break;
    }
    free(p);
}
static void *t_realloc_(void *p, size_t n)
{
    for (int i = 0; i < guards; i++) if (p && guard[i].p == p) guard[i] = guard[--guards];
    return refuse() ? NULL : realloc(p, n);
}
/* the multigrid builds its rows by blocks on several threads, each block allocating its own buffers: one call at a time
   here, or two threads at once lose a guard or count another block's bytes as written past one */
#ifdef _OPENMP
#define T_ONE_(x) _Pragma("omp critical(t_alloc)") x
#else
#define T_ONE_(x) x
#endif
static void *t_malloc(size_t n) { void *r; T_ONE_(r = t_malloc_(n)); return r; }
static void *t_calloc(size_t n, size_t s) { void *r; T_ONE_(r = t_calloc_(n, s)); return r; }
static void *t_realloc(void *p, size_t n) { void *r; T_ONE_(r = t_realloc_(p, n)); return r; }
static void t_free(void *p) { T_ONE_(t_free_(p)); }
#include <stdio.h>
#include <string.h>
#include <math.h>
#define malloc t_malloc
#define calloc t_calloc
#define realloc t_realloc
#define free t_free
#include "../include/mk_xsec.h"
#undef malloc
#undef calloc
#undef realloc
#undef free
#include "t.h"

#define EPS0 (1 / (MK_TLINE_ETA_ * MK_TLINE_C_))
#define K60 (MK_TLINE_ETA_ / (2 * T_PI))

/* ---- scenes ---- */
enum { MAXP = 60000, MAXL = 400, MAXB = 100 };
static double P[2 * MAXP];
static int E[MAXL], np, nl, nb, b0;
static mk_xsec_body B[MAXB];
static void scene(void) { np = nl = nb = 0; }
static void body(int net, double eps, int priority)
{
    b0 = np;
    B[nb++] = (mk_xsec_body){P + 2 * np, E + nl, 0, net, eps, priority};
}
static void point(double x, double y) { P[2 * np] = x, P[2 * np + 1] = y, np++; }
static void close_loop(void) { const int f = B[nb-1].loops ? E[nl-1] + b0 : b0; point(P[2*f], P[2*f+1]); E[nl++] = np - b0; B[nb-1].loops++; }
static void ngon(double cx, double cy, double r, int n, double turn)
{
    for (int i = 0; i < n; i++) point(cx + r * cos(2 * T_PI * (i + turn) / n), cy + r * sin(2 * T_PI * (i + turn) / n));
    close_loop();
}
static void rect(double x0, double y0, double x1, double y1) { point(x0, y0), point(x1, y0), point(x1, y1), point(x0, y1), close_loop(); }
static void tube(int net, double r0, double r1, int n) { body(net, 1, 0), ngon(0, 0, r0, n, 0), ngon(0, 0, r1, n, 0); }
static int solve(mk_xsec *x, double tol, double bg, int *bad)
{
    mk_xsec_opts o = mk_xsec_defaults();
    o.tol = tol, o.eps_bg = bg, o.max_nodes = 30000;
    return mk_xsec_solve(x, nb, B, &o, bad);
}
static int in(double v, double lo, double hi) { return v >= lo * (1 - 1e-11) && v <= hi * (1 + 1e-11); }
static double half(mk_xsec_val z) { return .5 * (z.hi - z.lo) / z.v; }

/* the symmetric form v' A v of an n x n matrix */
static double form(const double *A, int n, const double *v)
{
    double s = 0;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) s += v[i] * A[i * n + j] * v[j];
    return s;
}

/* ---- exact values ---- */
/* A regular n-gon of circumradius R: the log capacity of its outside and the conformal radius of its inside about the
   centre, from its Schwarz-Christoffel maps. Two concentric ones a factor 3 apart see each other as circles of those
   radii but for (1/3)^n. */
static double cap_out(double R, int n) { return 2 * R * sin(T_PI / n) * exp(lgamma(1. / n) - lgamma(.5 + 1. / n) - (1 + 2. / n) * log(2) - .5 * log(T_PI)); }
static double cap_in(double R, int n) { return n * R * exp(lgamma(1 - 1. / n) - lgamma(1. / n) - lgamma(1 - 2. / n)); }

/* two wires of radius a at +-s in a round shield of radius R (0: none): unit line charges on circles inside the wires,
   each with its image in the shield, against the potentials of points on the wires. C11, C12 over 2 pi eps. */
static double green(double x, double y, double p, double q, double R)
{
    const double g = -log(hypot(x - p, y - q));
    if (R == 0) return g;
    const double r2 = p * p + q * q, r = sqrt(r2);
    return g + log(hypot(x - p * R * R / r2, y - q * R * R / r2) * r / R);
}
static int two_wires(double a, double s, double R, double *c11, double *c12)
{
    enum { M = 28, N = 2 * M };
    static double A[N * N], q[N];
    int piv[N];
    for (int i = 0; i < N; i++) {
        const double ci = i < M ? -s : s, t = 2 * T_PI * (i % M) / M;
        q[i] = i < M;
        for (int j = 0; j < N; j++) {
            const double cj = j < M ? -s : s, u = 2 * T_PI * (j % M) / M;
            A[i * N + j] = green(ci + a * cos(t), a * sin(t), cj + .35 * a * cos(u), .35 * a * sin(u), R);
        }
    }
    if (mk_lu(A, N, piv) || mk_lu_solve(A, N, piv, q)) return -1;
    *c11 = *c12 = 0;
    for (int i = 0; i < M; i++) *c11 += q[i], *c12 += q[M + i];
    return 0;
}

static void coax(void)
{
    for (int k = 0; k < 2; k++) {
        const int n = k ? 96 : 24;
        const double tol = k ? 2e-4 : 1e-3;
        scene(), body(0, 1, 0), ngon(.3, .2, 1, n, .3), body(1, 1, 0), ngon(.3, .2, 3, n, 0), ngon(.3, .2, 3.4, n, 0);
        mk_xsec x;
        mk_xsec_mode m = {0};
        const int rc = solve(&x, tol, 2.3, NULL);
        const double ln = log(cap_in(3, n) / cap_out(1, n)), z = K60 / sqrt(2.3) * ln, circle = mk_tline_coax(1, 3, 2.3);
        const int ok = !rc && !mk_xsec_line(&x, 0, NULL, &m);
        CHECK(ok && x.err <= tol && in(z, m.z.lo, m.z.hi) && fabs(m.z.v / z - 1) < .2 * tol,
              "coax of two %d-gons: exact %.6f ohm in [%.6f, %.6f], mean off by %.1e, half width %.1e, %d nodes", n, z, m.z.lo, m.z.hi, m.z.v / z - 1, half(m.z), x.nodes);
        CHECK(ok && fabs(m.delay.v * MK_TLINE_C_ / sqrt(2.3) - 1) < 1e-14 && fabs(m.eps_eff.v / 2.3 - 1) < 1e-14 && x.eps == 2.3 &&
              fabs(m.c.v * m.l.v * MK_TLINE_C_ * MK_TLINE_C_ / 2.3 - 1) < 1e-12 && in(2 * T_PI * EPS0 * 2.3 / ln, m.c.lo, m.c.hi), "  one medium: delay sqrt(eps)/c, C L = mu0 eps0 eps, C in its bracket");
        printf("      (the circles' %.6f: the polygons are %.1e off it, none of it the solver's)\n", circle, z / circle - 1);
        mk_xsec_free(&x);
    }
}

/* wires and shield drawn inside (0) and outside (1) their circles, so that the true line lies between the two */
static int wire_scene(double *lo, double *hi, double *mean, double R, int n, double bg, double tol, int *nodes)
{
    *lo = HUGE_VAL, *hi = 0, *mean = 0, *nodes = 0;
    for (int out = 0; out < 2; out++) {
        const double f = 1 / cos(T_PI / n), a = .5 * (out ? f : 1);
        mk_xsec x;
        mk_xsec_modes p;
        scene(), body(0, 1, 0), ngon(-1, 0, a, n, 0), body(1, 1, 0), ngon(1, 0, a, n, 0);
        if (R > 0) body(2, 1, 0), ngon(0, 0, R * (out ? 1 : f), n, 0), ngon(0, 0, R * 1.2, n, 0);
        if (solve(&x, tol, bg, NULL)) return -1;
        const int rc = mk_xsec_pair(&x, 0, 1, NULL, &p);
        *nodes += x.nodes;
        mk_xsec_free(&x);
        if (rc) return -1;
        *lo = fmin(*lo, p.diff.z.lo), *hi = fmax(*hi, p.diff.z.hi), *mean += .5 * p.diff.z.v;
    }
    return 0;
}
static void wires(void)
{
    double c11, c12, lo, hi, mean;
    int nodes;
    int ok = !two_wires(.5, 1, 2.5, &c11, &c12);
    const double z = K60 / 1.5 * 2 / (c11 - c12);
    ok &= !wire_scene(&lo, &hi, &mean, 2.5, 128, 2.25, 1e-3, &nodes);
    CHECK(ok && fabs(z - 84.129) < 1e-3 && in(z, lo, hi) && fabs(mean / z - 1) < 1e-4 && hi / lo < 1 + 2e-3,
          "two wires in a round shield: %.4f ohm in [%.4f, %.4f] of the 128-gons inside and outside, their mean off by %.1e, %d nodes", z, lo, hi, mean / z - 1, nodes);
    const double open = 2 * K60 * acosh(2);
    ok = !two_wires(.5, 1, 0, &c11, &c12) && !wire_scene(&lo, &hi, &mean, 0, 128, 1, 1e-3, &nodes);
    CHECK(ok && fabs(open - 157.9256) < 1e-4 && in(open, lo, hi) && fabs(mean / open - 1) < 1e-4 && hi / lo < 1 + 2e-3,
          "two wires in open air: %.4f ohm in [%.4f, %.4f], mean off by %.1e, no wall anywhere, %d nodes", open, lo, hi, mean / open - 1, nodes);
}

static void layers(void)
{
    const int n = 48;
    const double g = cap_in(4, n) / cap_out(1, n);
    for (int k = 0; k < 2; k++) { /* 4 inside radius 2, 2 outside; then the tube 1.8 .. 2.2 a metal one that floats */
        mk_xsec x;
        mk_xsec_mode m = {0};
        scene(), body(0, 1, 0), ngon(0, 0, 1, n, 0), tube(1, 4, 4.5, n);
        if (k) tube(2, 1.8, 2.2, n); else body(-1, 4, 0), ngon(0, 0, 2, n, 0), ngon(0, 0, 1, n, 0);
        const int flt[3] = {0, 0, 1}, ok = !solve(&x, 5e-4, 2, NULL) && !mk_xsec_line(&x, 0, flt, &m);
        if (!k) { /* the layers' edge is a 48-gon, not a circle of one radius: bracketed by its inscribed and circumscribed circles */
            const double r[2] = {2 * cos(T_PI / n), 2}, a = cap_out(1, n), b = a * g;
            const double c0 = 1 / (log(r[0] / a) / 4 + log(b / r[0]) / 2), c1 = 1 / (log(r[1] / a) / 4 + log(b / r[1]) / 2), u = 2 * T_PI * EPS0;
            CHECK(ok && x.eps == 0 && m.c.lo <= u * c1 && m.c.hi >= u * c0 && fabs(m.c.v / (u * .5 * (c0 + c1)) - 1) < 1e-3 && fabs(m.eps_eff.v / (.5 * (c0 + c1) * log(g)) - 1) < 1e-3 && in(log(g) / (2 * T_PI) / (EPS0 * MK_TLINE_C_ * MK_TLINE_C_), m.l.lo, m.l.hi),
                  "coax of two layers: C %.5e F/m in series %.5e to %.5e, eps_eff %.5f, L in its bracket, %d nodes", m.c.v, u * c0, u * c1, m.eps_eff.v, x.nodes);
        } else {
            const double ln = log(cap_in(1.8, n) / cap_out(1, n)) + log(cap_in(4, n) / cap_out(2.2, n)), z = K60 / sqrt(2) * ln;
            mk_xsec_mode h = {0};
            CHECK(ok && in(z, m.z.lo, m.z.hi), "a tube that floats: the two gaps in series, %.5f ohm in [%.5f, %.5f]", z, m.z.lo, m.z.hi);
            const double zh = K60 / sqrt(2) * log(cap_in(1.8, n) / cap_out(1, n));
            CHECK(ok && !mk_xsec_line(&x, 0, NULL, &h) && in(zh, h.z.lo, h.z.hi), "  the same tube grounded: the inner gap alone, %.5f ohm in [%.5f, %.5f]", zh, h.z.lo, h.z.hi);
            const double far = 1e-12 * fabs(x.c[0]);
            CHECK(ok && fabs(x.c[1]) < far && fabs(x.c_lo[1]) < far && fabs(x.c_hi[1]) < far, "  the core and the outer shield have nothing to do with each other past it");
        }
        mk_xsec_free(&x);
    }
}

static void strips(void)
{
    double last = 0;
    for (int k = 0; k < 2; k++) { /* planes 1 apart, eight times the strip's width */
        const double t = k ? 1e-5 : 1e-2;
        mk_xsec x;
        mk_xsec_mode m = {0};
        scene(), body(0, 1, 0), rect(-.5, -.5 * t, .5, .5 * t), body(1, 1, 0), rect(-4, .5, 4, .6), body(1, 1, 0), rect(-4, -.6, 4, -.5);
        const int ok = !solve(&x, 1e-3, 2.5, NULL) && !mk_xsec_line(&x, 0, NULL, &m);
        const double sheet = mk_tline_stripline_sheet(1, 1, 2.5), thick = mk_tline_stripline(1, 1, t, 2.5);
        if (k) CHECK(ok && m.z.lo < sheet && fabs(m.z.v / sheet - 1) < 2e-4 && m.z.v > last, "strip of 1e-5 between planes: %.4f ohm, a sheet's exact %.4f, %d nodes at its corners", m.z.v, sheet, x.nodes);
        else CHECK(ok && fabs(m.z.v / thick - 1) < 5e-3 && m.z.hi < sheet, "strip of 1e-2 between planes: %.4f ohm, Cohn's approximation %.4f, under the sheet's", m.z.v, thick);
        last = m.z.v;
        mk_xsec_free(&x);
    }
    {   /* two strips 1 wide, .5 apart, between planes 1 apart: with w = 1, s = .5 the plane x = 0 is an electric (odd) or a magnetic (even) wall, and
           tanh^2 or its inverse of the plane's coordinate maps each half onto a half plane: ke = tanh(pi w/2b) tanh(pi (w + s)/2b), ko with coth */
        const double t = 1e-5, a = tanh(T_PI / 2), b = tanh(T_PI * .75), ke = a * b, ko = a / b;
        const double e = .25 * MK_TLINE_ETA_ * mk_tline_agm_(sqrt(1 - ke * ke)) / mk_tline_agm_(ke) , o = .25 * MK_TLINE_ETA_ * mk_tline_agm_(sqrt(1 - ko * ko)) / mk_tline_agm_(ko);
        mk_xsec x;
        mk_xsec_modes p = {0};
        scene(), body(0, 1, 0), rect(-1.25, -.5 * t, -.25, .5 * t), body(1, 1, 0), rect(.25, -.5 * t, 1.25, .5 * t);
        body(2, 1, 0), rect(-5, .5, 5, .6), body(2, 1, 0), rect(-5, -.6, 5, -.5);
        const int ok = !solve(&x, 2e-3, 1, NULL) && !mk_xsec_pair(&x, 0, 1, NULL, &p);
        CHECK(ok && fabs(p.even.v / e - 1) < 3e-4 && fabs(p.odd.v / o - 1) < 3e-4 && fabs(p.skew) < 5e-4, "two strips between planes: even %.4f ohm (exact for sheets %.4f), odd %.4f (%.4f)", p.even.v, e, p.odd.v, o);
        mk_xsec_free(&x);
    }
    {   /* microstrip, a pair: the fits' own error is a per cent or so */
        const double er = 4.5;
        mk_xsec x;
        mk_xsec_modes p = {0};
        mk_tline_mode e = {0, 0}, o = {0, 0};
        scene(), body(0, 1, 0), rect(-1.5, 0, -.5, 1e-3), body(1, 1, 0), rect(.5, 0, 1.5, 1e-3), body(2, 1, 0), rect(-20, -1.2, 20, -1), body(-1, er, 0), rect(-20, -1, 20, 0);
        const int ok = !solve(&x, 1e-2, 1, NULL) && !mk_xsec_pair(&x, 0, 1, NULL, &p) && !mk_tline_coupled(1, 1, 1, er, mk_tline_microstrip(1, 1, er), &e, &o);
        CHECK(ok && fabs(p.even.v / e.z0 - 1) < .02 && fabs(p.odd.v / o.z0 - 1) < .02 && fabs(p.common.eps_eff.v / e.eps_eff - 1) < .02 && fabs(p.diff.eps_eff.v / o.eps_eff - 1) < .02,
              "two microstrips: even %.3f ohm (the fit %.3f), odd %.3f (%.3f), eps_eff %.3f (%.3f) and %.3f (%.3f)", p.even.v, e.z0, p.odd.v, o.z0, p.common.eps_eff.v, e.eps_eff, p.diff.eps_eff.v, o.eps_eff);
        mk_xsec_free(&x);
    }
}

/* ---- the matrices ---- */
static void four(int merge) /* three unlike wires, one in a dielectric coat, and a plate */
{
    scene(), body(0, 1, 0), ngon(-2, .3, .5, 24, 0), body(1, 1, 0), ngon(0, 0, .7, 24, 0), body(merge ? 1 : 2, 1, 0), rect(1.5, -.4, 2.1, .5);
    body(merge ? 2 : 3, 1, 0), rect(-4, -2, 4, -1.7), body(-1, 3, 0), ngon(-2, .3, .9, 24, .5), ngon(-2, .3, .5, 24, 0);
}
static void matrices(void)
{
    mk_xsec x, y;
    four(0);
    const int rc = solve(&x, 5e-3, 1.5, NULL);
    CHECK(!rc && x.n == 4 && x.eps == 0, "four conductors, two media");
    if (rc) return;
    double sum = 0, asym = 0, big = 0;
    int signs = 1, ordered = 1, forms = 1;
    const double *A[6] = {x.c, x.c_lo, x.c_hi, x.c0, x.c0_lo, x.c0_hi};
    for (int k = 0; k < 6; k++)
        for (int i = 0; i < 4; i++) {
            double s = 0;
            for (int j = 0; j < 4; j++) s += A[k][4*i+j], asym = fmax(asym, fabs(A[k][4*i+j] - A[k][4*j+i])), big = fmax(big, fabs(A[k][4*i+j])), signs &= i == j ? A[k][4*i+j] > 0 : A[k][4*i+j] < 0;
            sum = fmax(sum, fabs(s));
        }
    for (int r = 0; r < 200; r++) {
        double v[4];
        for (int i = 0; i < 4; i++) v[i] = t_rand();
        const double l = form(x.c_lo, 4, v), h = form(x.c_hi, 4, v), l0 = form(x.c0_lo, 4, v), h0 = form(x.c0_hi, 4, v), c = form(x.c, 4, v);
        ordered &= 0 < l && l < h && 0 < l0 && l0 < h0 && l0 <= l && h0 <= h && c > l && c < h;
        forms &= h <= l * (1 + x.err) * (1 + 1e-12) && h0 <= l0 * (1 + x.err0) * (1 + 1e-12);
    }
    CHECK(sum < 1e-12 * big && asym == 0 && signs, "every matrix symmetric, its rows sum to %.0e of it, mutual terms negative", sum / big);
    CHECK(ordered && forms && x.err <= 5e-3 && x.err0 <= 5e-3, "quadratic forms of 200 potentials: positive, lower under upper by at most err, vacuum under the media");
    {   /* the reference left to the caller: any ground gives the same pair when the rest floats */
        mk_xsec_modes p, q;
        const int f[4] = {0, 0, 1, 1};
        const int ok = !mk_xsec_pair(&x, 0, 1, f, &p) && !mk_xsec_pair(&x, 1, 0, f, &q);
        CHECK(ok && fabs(p.diff.z.v / q.diff.z.v - 1) < 1e-12 && isnan(p.common.z.v) && isnan(p.even.lo) && fabs(p.diff.c.v / q.diff.c.v - 1) < 1e-12, "a pair with no ground: %.5f ohm from either wire, no common mode", ok ? p.diff.z.v : 0);
    }
    {   /* skew, from the matrix; a pair over the plate with the third wire floating, then grounded */
        mk_xsec_modes p, q;
        double C[12], L[12];
        const int f[4] = {0, 0, 1, 0};
        const int ok = !mk_xsec_reduce(&x, 2, (int[]){0, 1}, f, C, L) && !mk_xsec_pair(&x, 0, 1, f, &p) && !mk_xsec_pair(&x, 0, 1, NULL, &q);
        const double *c = x.c, s00 = c[0] - c[2] * c[8] / c[10], s01 = c[1] - c[2] * c[9] / c[10], s11 = c[5] - c[6] * c[9] / c[10];
        CHECK(ok && fabs(C[0] / s00 - 1) < 1e-11 && fabs(C[1] / s01 - 1) < 1e-10 && fabs(C[3] / s11 - 1) < 1e-11 && fabs(p.skew - (s00 - s11) / (s00 + s11)) < 1e-11 && fabs(p.skew) > .01 && q.diff.z.v < p.diff.z.v,
              "a third wire that floats leaves the Schur complement: skew %.5f; grounding it lowers the pair's impedance", ok ? p.skew : 0);
    }
    {   /* L C of the uniform part: L is mu0 eps0 C0^-1 */
        double C[27], L[27], e = 0;
        const int ok = !mk_xsec_reduce(&x, 3, (int[]){0, 1, 2}, NULL, C, L);
        for (int i = 0; ok && i < 3; i++) for (int j = 0; j < 3; j++) {
            double s = 0;
            for (int k = 0; k < 3; k++) s += L[3*i+k] * x.c0[4*k+j];
            e = fmax(e, fabs(s * MK_TLINE_C_ * MK_TLINE_C_ - (i == j)));
        }
        double loose = 0;
        for (int r = 0; ok && r < 50; r++) { double v[3]; for (int i = 0; i < 3; i++) v[i] = t_rand(); loose = fmax(loose, fmax(form(L + 9, 3, v) - form(L, 3, v), form(L, 3, v) - form(L + 18, 3, v))); }
        CHECK(ok && e < 1e-12 && loose <= 0, "three lines over a plate: L C0 = mu0 eps0 to %.0e, L inside its bounds", e);
    }
    four(1); /* superposition: nets 1 and 2 at one potential, on another mesh */
    const int r2 = solve(&y, 5e-3, 1.5, NULL);
    int ok = !r2 && y.n == 3;
    for (int r = 0; ok && r < 100; r++) {
        double v[3], w[4];
        for (int i = 0; i < 3; i++) v[i] = t_rand();
        w[0] = v[0], w[1] = w[2] = v[1], w[3] = v[2];
        ok &= form(y.c_lo, 3, v) <= form(x.c_hi, 4, w) && form(x.c_lo, 4, w) <= form(y.c_hi, 3, v) && fabs(form(y.c, 3, v) / form(x.c, 4, w) - 1) < 3e-4 && fabs(form(y.c0, 3, v) / form(x.c0, 4, w) - 1) < 3e-4;
    }
    CHECK(ok, "two of them as one net: the sum of their rows and columns (superposition), on a mesh of its own");
    mk_xsec_free(&x);
    if (!r2) mk_xsec_free(&y);
}

static void drawing(void)
{
    /* one tiled cable: wire, coat, fill round it, shield; the fill's inner loop has other points than the coat's */
    double z[6] = {0}, lo[6] = {0}, hi[6] = {0};
    int rc[6], ok = 1;
    for (int k = 0; k < 6; k++) {
        const double s = k == 2 ? 1e-9 : k == 3 ? 1e40 : 1, gap = k == 1 ? 3e-8 : 0, ox = k == 4 ? 1e6 : 0, oy = k == 4 ? -3e6 : 0;
        mk_xsec x;
        mk_xsec_mode m = {0};
        scene(), body(0, 1, 0), ngon(ox + .4*s, oy, 1*s, 32, 0), body(-1, 2, 0), ngon(ox + .4*s, oy, 1.6*s, 32, 0), ngon(ox + .4*s, oy, (1 + gap)*s, 32, 0);
        body(-1, 4, 0), ngon(ox, oy, 3*s, 32, 0);
        if (k < 5) { /* every second side of the loop has its middle as a point too, off the coat's straight side by gap */
            for (int i = 0; i < 32; i++) {
                const double a = 2 * T_PI * i / 32, c = 2 * T_PI * (i + 1) / 32, r = (1.6 - gap) * s;
                point(ox + .4*s + r * cos(a), oy + r * sin(a));
                if (i % 2) point(ox + .4*s + .5 * r * (cos(a) + cos(c)), oy + .5 * r * (sin(a) + sin(c)));
            }
            close_loop();
        } else B[2].priority = -1; /* no hole: the coat and the wire stand over the fill */
        body(1, 1, 0), ngon(ox, oy, 3*s, 32, 0), ngon(ox, oy, 3.3*s, 32, 0);
        rc[k] = solve(&x, 2e-3, 1, NULL);
        if (rc[k]) { ok = 0; continue; }
        ok &= !mk_xsec_line(&x, 0, NULL, &m) && x.err <= 2e-3;
        z[k] = m.z.v, lo[k] = m.z.lo, hi[k] = m.z.hi;
        mk_xsec_free(&x);
    }
    CHECK(ok && fabs(z[1] / z[0] - 1) < 1e-4 && lo[1] <= hi[0] && lo[0] <= hi[1], "tiles that miss each other by 3e-8, with other points on a shared side: %.5f ohm, %.5f without", z[1], z[0]);
    CHECK(ok && fabs(z[2] / z[0] - 1) < 1e-4 && fabs(z[3] / z[0] - 1) < 1e-4 && fabs(z[4] / z[0] - 1) < 1e-4, "1e-9 and 1e40 times the size, and 3e6 from the origin: the same to %.0e", fmax(fabs(z[2] / z[0] - 1), fmax(fabs(z[3] / z[0] - 1), fabs(z[4] / z[0] - 1))));
    CHECK(ok && fabs(z[5] / z[0] - 1) < 1e-4, "a body under others by its priority, without their holes: %.5f", z[5]);
    {   /* an air body far off moves the polygon about the drawing, not the line; a wire pair in the open */
        double a[2] = {0, 0};
        ok = 1;
        for (int k = 0; k < 2; k++) {
            mk_xsec x;
            mk_xsec_modes p;
            scene(), body(0, 1, 0), ngon(-1, 0, .5, 24, 0), body(1, 1, 0), ngon(1, 0, .5, 24, 0);
            if (k) body(-1, 1, 0), rect(20, 5, 21, 6);
            if (solve(&x, 2e-3, 1, NULL)) { ok = 0; break; }
            ok &= !mk_xsec_pair(&x, 0, 1, NULL, &p);
            a[k] = p.diff.z.v;
            mk_xsec_free(&x);
        }
        CHECK(ok && fabs(a[1] / a[0] - 1) < 1e-4, "an open pair with the mapped outside from 3 and from 30: %.5f and %.5f ohm", a[0], a[1]);
    }
    {   /* strands that touch at points, one net: the flux between two of them is free */
        mk_xsec x, y;
        mk_xsec_mode m = {0}, q = {0};
        scene();
        for (int i = 0; i < 7; i++) body(0, 1, 0), ngon(i ? 2 * cos(T_PI * i / 3) : 0, i ? 2 * sin(T_PI * i / 3) : 0, 1, 12, 0);
        tube(1, 6, 7, 48);
        const int a = solve(&x, 2e-3, 1, NULL);
        scene(), body(0, 1, 0), ngon(0, 0, 2.5, 48, 0), tube(1, 6, 7, 48);
        const int b = solve(&y, 2e-3, 1, NULL);
        ok = !a && !b && !mk_xsec_line(&x, 0, NULL, &m) && !mk_xsec_line(&y, 0, NULL, &q);
        CHECK(ok && x.err <= 2e-3 && m.z.v < q.z.v && m.z.v > q.z.v - K60 * log(3 / 2.5), "seven 12-sided strands, corner to corner: %.4f ohm, between rods of 2.5 and 3 radii, width %.1e at %d nodes", m.z.v, x.err, x.nodes);
        if (!a) mk_xsec_free(&x);
        if (!b) mk_xsec_free(&y);
    }
    {   /* two separate bodies of one net in one space: the charge divides itself */
        mk_xsec x;
        mk_xsec_mode m = {0};
        double c11 = 0, c12 = 0;
        const double n = 64, f = sqrt(2 * T_PI / n / sin(2 * T_PI / n));
        scene(), body(0, 1, 0), ngon(-1, 0, .5 * f, 64, 0), body(0, 1, 0), ngon(1, 0, .5 * f, 64, 0), body(1, 1, 0), ngon(0, 0, 2.5 * f, 64, 0), ngon(0, 0, 3, 64, 0);
        ok = !solve(&x, 5e-4, 1, NULL) && !mk_xsec_line(&x, 0, NULL, &m) && !two_wires(.5, 1, 2.5, &c11, &c12);
        const double z = K60 / (2 * (c11 + c12));
        CHECK(ok && x.n == 2 && fabs(m.z.v / z - 1) < 1e-4, "two wires as one net in the shield: %.5f ohm, by charges %.5f", m.z.v, z);
        mk_xsec_free(&x);
    }
    {   /* the sheath's two sides and the space outside: nets joined by two spaces */
        mk_xsec x;
        mk_xsec_mode m = {0};
        scene(), tube(0, 1, 1.5, 24), body(1, 1, 0), ngon(0, 0, .4, 24, 0), body(1, 1, 0), ngon(0, 0, 3, 24, 0), ngon(0, 0, 3.5, 24, 0);
        ok = !solve(&x, 5e-4, 1, NULL) && !mk_xsec_line(&x, 0, NULL, &m);
        const double c = 2 * T_PI * EPS0 * (1 / log(cap_in(1, 24) / cap_out(.4, 24)) + 1 / log(cap_in(3, 24) / cap_out(1.5, 24)));
        CHECK(ok && in(c, m.c.lo, m.c.hi), "a tube between a core and a shield at one potential: both gaps in parallel, %.5e F/m in [%.5e, %.5e]", c, m.c.lo, m.c.hi);
        mk_xsec_free(&x);
    }
}

/* the estimate is the distance: each triangle's share, summed, against the matrices; and the order observed */
/* a wire in a shell of hardly any permittivity but for a window, in a shield: the flux goes round the shell, and the way
   its charge is counted along does not */
static void window(void)
{
    double lo[3] = {0}, hi[3] = {0}, err = 0;
    int ok = 1;
    for (int k = 0; k < 3; k++) {
        mk_xsec x;
        scene(), body(0, 1, 0), ngon(0, 0, 1, 48, 0), body(-1, k == 0 ? 1e-4 : k == 1 ? 1e-6 : 1e-20, 0);
        for (int i = 16; i <= 60; i++) point(cos(2 * T_PI * i / 48), sin(2 * T_PI * i / 48));
        for (int i = 60; i >= 16; i--) point(1.3 * cos(2 * T_PI * i / 48), 1.3 * sin(2 * T_PI * i / 48));
        close_loop(), tube(1, 3, 3.6, 48);
        const int rc = solve(&x, 1e-3, 1, NULL);
        if (rc < 0) { ok = 0; continue; }
        lo[k] = x.c_lo[0] / EPS0, hi[k] = x.c_hi[0] / EPS0, err = x.err;
        ok &= !rc && lo[k] <= hi[k];
        mk_xsec_free(&x);
    }
    /* C falls with eps, and by less than the shell's own C: eps times its sides over its thickness, about 25 eps */
    CHECK(ok && lo[2] <= hi[1] && lo[1] <= hi[0] && hi[2] >= lo[1] - 3e-5 && hi[1] >= lo[0] - 3e-3,
          "a wire behind a shell of permittivity 1e-4, 1e-6 and 1e-20 with a window: C / eps0 in [%.6f, %.6f], [%.6f, %.6f], [%.6f, %.6f], width %.1e", lo[0], hi[0], lo[1], hi[1], lo[2], hi[2], err);
}

static void estimate(void)
{
    double gap[5] = {0}, nodes[5] = {0}, share = 0, exact = 0;
    int ok = 1, held = 1, steps = 0;
    for (int k = 0; k < 5; k++) { /* a square in a square: corners of 270 degrees, where a uniform mesh gives N^-2/3 */
        mk_xsec x;
        scene(), body(0, 1, 0), rect(-1, -1, 1, 1), body(1, 1, 0), rect(-2, -2, 2, 2), rect(-2.5, -2.5, 2.5, 2.5);
        const int rc = solve(&x, 1e-1 * pow(10, -.6 * k), 1, NULL);
        if (rc) { ok = 0; break; }
        gap[k] = x.err, nodes[k] = x.nodes, steps = x.steps;
        if (k == 4) exact = x.c[0];
        mk_xsec_free(&x);
    }
    for (int k = 0; ok && k < 3; k++) {
        mk_xsec x;
        scene(), body(0, 1, 0), rect(-1, -1, 1, 1), body(1, 1, 0), rect(-2, -2, 2, 2), rect(-2.5, -2.5, 2.5, 2.5);
        if (solve(&x, 1e-1 * pow(10, -.6 * k), 1, NULL)) { ok = 0; break; }
        held &= x.c_lo[0] < exact && exact < x.c_hi[0];
        mk_xsec_free(&x);
    }
    const double order = ok ? log(gap[1] / gap[4]) / log(nodes[4] / nodes[1]) : 0;
    CHECK(ok && held && order > .85 && order < 1.3, "square in square: the width falls as N^-%.2f in spite of the corners (%.1e at %.0f nodes, %d steps); coarser brackets hold the finest's value", order, gap[4], nodes[4], steps);
    {   /* on one mesh, through the parts */
        mk_xs_draw_ d = {0};
        mk_xs_tris_ T = {0};
        mk_xs_mesh_ m = {0};
        double snap;
        int bad;
        four(0);
        ok = !mk_xs_draw_points_(&d, nb, B, 1e-7, &snap, &bad) && !mk_xs_draw_split_(&d, snap) && !mk_xs_draw_cross_(&d, &bad) && !mk_xs_faces_(&d, nb, B, &T, &bad) && !mk_xs_mesh_make_(&m, &d, &T, nb, B, 4, 1.5, &bad);
        for (int r = 0; ok && r < 2; r++) for (int t = 0, n = m.nt; ok && t < n; t++) ok &= !mk_xs_refine_(&m, t);
        double *w = calloc(3 * (size_t)m.nt, sizeof *w), *eta = calloc((size_t)m.nt, sizeof *eta), hi[9], lo[9], least = 0, area = 0, wrong_side = 0;
        for (int t = 0; ok && t < m.nt; t++) {
            ok &= !mk_xs_weights_(&m, t, w + 3 * t);
            const double *a = m.x + 2 * m.v[t][0], *b = m.x + 2 * m.v[t][1], *c = m.x + 2 * m.v[t][2], s = (b[0]-a[0]) * (c[1]-a[1]) - (b[1]-a[1]) * (c[0]-a[0]);
            area += m.side[t] < 0 ? .5 * s : 0, wrong_side += (m.side[t] < 0 ? s : -s) <= 0;
            for (int k = 0; k < 3; k++) { const int h = m.adj[t][k]; if (h >= 0) ok &= m.adj[h/3][h%3] == 3*t+k && m.v[t][k] == m.v[h/3][(h%3+1)%3] && m.v[t][(k+1)%3] == m.v[h/3][h%3]; }
        }
        mk_xs_bounds_ R = {3, hi, lo, 0, 0};
        ok = ok && !mk_xs_bounds_make_(&m, 4, 0, w, eta, 1e-9, &R);
        double trace = 0, F[9];
        memcpy(F, lo, sizeof F);
        ok = ok && !mk_chol(F, 3);
        for (int c = 0; ok && c < 3; c++) { double b[3] = {hi[c], hi[3+c], hi[6+c]}; mk_chol_solve(F, 3, b); trace += b[c] - 1; }
        for (int t = 0; t < m.nt; t++) share += eta[t], least = fmin(least, eta[t]);
        CHECK(ok && wrong_side == 0, "after refinement: neighbours agree both ways, %d triangles, none turned over", m.nt);
        CHECK(ok && fabs(share / trace - 1) < 1e-6 && least > -1e-12 * share, "each triangle's share is positive and their sum is the distance between the bounds: %.8e and %.8e", share, trace);
        double poly = 0, metal = 0; /* the disk less the conductors */
        for (int k = 0; k < MK_XS_SIDES_; k++) { const double *a = d.p + 2 * (d.far0 + k), *b = d.p + 2 * (d.far0 + (k + 1) % MK_XS_SIDES_); poly += .5 * (a[0] * b[1] - a[1] * b[0]); }
        metal = 12 * sin(T_PI / 12) * (.25 + .49) + .6 * .9 + 8 * .3;
        CHECK(ok && fabs((area + metal * d.scale * d.scale) / poly - 1) < 1e-12, "  and they cover the space between the conductors once");
        free(w), free(eta), free(T.t), mk_xs_mesh_free_(&m), mk_xs_draw_free_(&d);
    }
    {   /* the mapped tensor against quadrature of its definition on one side's whole sector: energy of u = x1' there */
        mk_xs_mesh_ m = {0};
        double xy[6] = {1, -.3, 1, .4, 0, 0}, w[3] = {0}, want = 0;
        int v[1][3] = {{1, 0, 2}}, side[1] = {0};
        m.x = xy, m.v = v, m.side = side, m.far[0][0] = 1, m.far[0][1] = 0;
        ok = !mk_gauss_legendre(6, m.gx, m.gw) && !mk_xs_weights_(&m, 0, w);
        for (int k = 0; k < 2; k++) { /* u = y, u = x: the density 1 + 4 m^2 and 1, over the area .35, m = y/x along the side */
            const double u[3] = {k ? 1 : .4, k ? 1 : -.3, 0}, e = w[0] * pow(u[1] - u[0], 2) + w[1] * pow(u[2] - u[1], 2) + w[2] * pow(u[0] - u[2], 2);
            want = .35 * (k ? 1 : 1 + 4 * (.4*.4*.4 + .3*.3*.3) / 3 / .7);
            ok &= fabs(e / want - 1) < 1e-12;
        }
        CHECK(ok, "the outside's tensor, integrated on a triangle at infinity");
    }
}

static void limits(void)
{
    mk_xsec x;
    mk_xsec_opts o = mk_xsec_defaults();
    scene(), body(0, 1, 0), ngon(-1, 0, .5, 24, 0), body(1, 1, 0), ngon(1, 0, .5, 24, 0);
    o.tol = 1e-9, o.max_nodes = 2000;
    int rc = mk_xsec_solve(&x, nb, B, &o, NULL);
    mk_xsec_modes p = {0};
    const int ok = rc == MK_XSEC_WIDE && !mk_xsec_pair(&x, 0, 1, NULL, &p);
    CHECK(ok && x.err > o.tol && x.nodes >= 2000 && x.nodes < 2100 && p.diff.z.hi > p.diff.z.lo * (1 + .5 * x.err) && p.diff.z.hi < p.diff.z.lo * (1 + 2 * x.err), "a width out of reach: MK_XSEC_WIDE at %d nodes with the width there, %.1e", x.nodes, x.err);
    if (rc >= 0) mk_xsec_free(&x);
    {   /* strong contrast, a thin gap */
        mk_xsec_mode m = {0};
        const double g = 1e-4, er = 1e4;
        scene(), body(0, 1, 0), rect(-1, 0, 1, 1), body(1, 1, 0), rect(-1, -1, 1, -g), body(-1, er, 0), rect(-1, -g, 1, 0);
        rc = solve(&x, 1e-3, 1, NULL);
        const double c = EPS0 * er * 2 / g;
        CHECK(!rc && !mk_xsec_line(&x, 0, NULL, &m) && m.c.lo > c && m.c.hi < c * 1.001, "a plate capacitor of 1e-4 gap and eps 1e4: %.6e F/m, its plates alone %.6e", m.c.v, c);
        if (rc >= 0) mk_xsec_free(&x);
    }
}

static void hard(void)
{
    mk_xsec x;
    mk_xsec_mode m[2] = {0};
    int rc[2];
    for (int k = 0; k < 2; k++) { /* a strip as one loop, then as 80 tiles of one body */
        scene(), body(0, 1, 0), rect(0, -1, 20, -.5), body(1, 1, 0);
        for (int i = 0; i < 80 && k; i++) rect(i / 4, .25 * (i % 4), i / 4 + 1, .25 * (i % 4) + .25);
        if (!k) rect(0, 0, 20, 1);
        guarded = k;
        rc[k] = solve(&x, 1e-3, 1, NULL);
        if (rc[k] >= 0) mk_xsec_line(&x, 1, NULL, m + k);
        mk_xsec_free(&x), guarded = 0;
    }
    CHECK(!rc[0] && !rc[1] && !over && !guards && m[1].z.lo < m[0].z.hi && m[0].z.lo < m[1].z.hi, "a strip of 80 tiles in one body: %.3f ohm, as one loop %.3f, nothing written past an array", m[1].z.v, m[0].z.v);
    {   /* a drawing on which the multigrid's smoother, its range from power iterations, is not positive definite from 1e3 up */
        static const double p0[] = {0.63, 6.74, 0, 6.74, 0, 9.05, 0.63, 9.05, 0.63, 6.74};
        static const int e0[] = {5};
        static const double p1[] = {0.63, 0, 0.22, 0, 0, 0, 0, 0.24, 0, 1.53, 0.63, 1.53, 0.63, 1.65, 0.63, 2.11, 0.19, 2.11, 0, 2.11, 0, 4.13, 0,
            6.12, 0, 6.38, 0, 6.74, 0.63, 6.74, 0.63, 9.05, 0.09, 9.05, 0, 9.05, 0, 9.64, 0, 10.59, 0.43, 10.59, 0.63, 10.59, 1.03, 10.59, 1.78,
            10.59, 2.96, 10.59, 3.6, 10.59, 3.6, 10.28, 3.6, 9.05, 3.6, 7.32, 3.6, 6.74, 3.6, 6.12, 3.6, 4.73, 3.6, 2.11, 3.6, 2.02, 3.6, 1.53, 3.6,
            0, 3.53, 0, 2.96, 0, 1.78, 0, 0.63, 0, 2.96, 6.74, 2.96, 6.12, 1.78, 6.12, 2.96, 6.74};
        static const int e1[] = {40, 44};
        static const double p2[] = {5.33, 10.59, 5.33, 9.05, 4.32, 9.05, 3.6, 9.05, 3.6, 10.59, 3.6, 13.66, 4.32, 13.66, 5.33, 13.66, 5.33, 10.59};
        static const int e2[] = {9};
        static const double p3[] = {0, 2.11, 0, 1.53, 0.36, 1.53, 0.63, 1.53, 0.63, 2.11, 0, 2.11, 2.96, 6.12, 2.96, 6.74, 1.78, 6.12, 2.96, 6.12,
            4.32, 6.12, 3.6, 2.11, 3.6, 6.12, 4.32, 6.12, 5.33, 2.11, 5.33, 6.12, 4.32, 6.12, 4.32, 2.11, 5.33, 2.11};
        static const int e3[] = {6, 10, 14, 19};
        int good = 1;
        double width = 0;
        for (double er = 10; er < 2e6; er *= 10) {
            const mk_xsec_body H[] = {{p0, e0, 1, 0, 1, 0}, {p1, e1, 2, -1, 1, 1}, {p2, e2, 1, -1, er, 1}, {p3, e3, 4, 1, 1, 2}};
            mk_xsec_opts o = mk_xsec_defaults();
            o.tol = 1e-2;
            good &= !mk_xsec_solve(&x, 4, H, &o, NULL), width = fmax(width, x.err);
            mk_xsec_free(&x);
        }
        CHECK(good && width <= 1e-2, "permittivities of 10 to 1e6 beside 1: each solved, width up to %.1e", width);
    }
    {   /* a bar in a tight shield, a film between, another conductor and a dielectric outside */
        int steps = 0, good = 1;
        for (double g = 1e-3; g > 5e-6; g /= 10) {
            const double h = 2.6, o = 2.8 * g, f = 1.9 * g;
            scene(), body(0, 1, 0), rect(0, 0, 1, h), body(1, 1, 0), rect(-g, -g, 1 + g, h + g), rect(-o, -o, 1 + o, h + o), body(-1, 3, -5), rect(-f, -f, 1 + f, h + f);
            body(2, 1, 0), rect(2, 0, 2.2, h), body(-1, 40, 0), rect(1.5, 0, 1.9, h);
            good &= !solve(&x, 1e-3, 1, NULL), steps = x.steps > steps ? x.steps : steps;
            const double c = 3 * EPS0 * (2 * (1 + h) / g + 4 * (1 - 2 / T_PI * log(2))); /* a square corner of the gap is 1 - (2 / pi) ln 2 squares */
            good = good && x.c_lo[0] < c * (1 + 1e-9) && x.c_hi[0] > c * (1 - 1e-9);
            mk_xsec_free(&x);
        }
        CHECK(good && steps < 35, "films of 1e-3 to 1e-5: the gap's own capacitance inside the bounds, %d refinements at most", steps);
    }
    {   /* two nets 1e6 times closer than a third */
        double c = 0;
        int good = 1;
        for (double g = 4e-6; g > 4e-7; g /= 2) {
            scene(), body(0, 1, 0), rect(0, 0, 1, .02), body(1, 1, 0), rect(0, -g - .02, 1, -g), body(2, 1, 0), rect(1.5, -.5, 1.6, .5);
            const int r = solve(&x, 1e-2, 1, NULL);
            good &= !r, c = r ? 0 : x.c[0] * g / EPS0;
            mk_xsec_free(&x);
        }
        CHECK(good && fabs(c - 1) < 1e-2, "two strips 5e-7 to 4e-6 apart and a third net: solved, C g / eps0 = %.4f for a width of 1", c);
    }
}

static int code(int want, int wantbad, double bg)
{
    mk_xsec x;
    int bad = -7;
    memset(&x, 1, sizeof x);
    const int rc = solve(&x, 1e-2, bg, &bad);
    const int ok = rc == want && bad == wantbad && (rc >= 0 || (!x.c && !x.n));
    if (!ok) printf("      code %d, body %d; wanted %d, %d\n", rc, bad, want, wantbad);
    if (rc >= 0) mk_xsec_free(&x);
    return ok;
}
static void coax_ok(void) { scene(), body(0, 1, 0), ngon(0, 0, 1, 12, 0), tube(1, 3, 4, 12); }
static void refusals(void)
{
    coax_ok();
    CHECK(code(0, -1, 1), "the line that the refusals start from");
    coax_ok(), P[2 * (np - 1)] += 1e-9;
    CHECK(code(MK_XSEC_OPEN, 1, 1), "a loop that does not close");
    coax_ok(), body(-1, 2, 0), point(5, 5), point(6, 5), point(5, 5), E[nl++] = 3, B[nb-1].loops = 1;
    CHECK(code(MK_XSEC_OPEN, 2, 1), "a loop of two points");
    coax_ok(), body(-1, 2, 0), point(1.2, 0), point(2, 1), point(2, 0), point(1.2, 1), close_loop();
    CHECK(code(MK_XSEC_CROSS, 2, 1), "a contour that crosses itself");
    coax_ok(), body(-1, 2, -1), rect(0, 1.5, 3.5, 2);
    CHECK(code(MK_XSEC_CROSS, 2, 1), "a contour across the shield's, whatever its priority");
    coax_ok(), body(-1, 2, 0), rect(1.2, 0, 2, .5), body(-1, 3, 0), rect(1.4, .1, 1.8, .4);
    CHECK(code(MK_XSEC_OVERLAP, 3, 1), "two dielectrics of one priority, one in the other");
    B[3].eps = 2;
    CHECK(code(0, -1, 1), "  the same material twice is no fault");
    coax_ok(), body(2, 1, 0), ngon(0, 0, .5, 12, 0);
    CHECK(code(MK_XSEC_OVERLAP, 2, 1), "a conductor inside another");
    coax_ok(), body(2, 1, 0), rect(1, 0, 2, .5);
    CHECK(code(MK_XSEC_TOUCH, 2, 1), "two nets that touch at a corner");
    B[2].net = 0;
    CHECK(code(0, -1, 1), "  one net may touch itself");
    coax_ok(), body(2, 1, -1), ngon(0, 0, .5, 12, 0);
    CHECK(code(MK_XSEC_EMPTY, 2, 1), "a net wholly under another body");
    coax_ok(), body(-1, 2, 0), point(1.5, 0), point(2, 0), point(1.7, 0), close_loop();
    CHECK(code(MK_XSEC_EMPTY, 2, 1), "a body without area");
    coax_ok(), body(-1, 2, 0), ngon(1.5, 0, 4e-7, 3, 0);
    CHECK(code(MK_XSEC_EMPTY, 2, 1), "a body smaller than snap");
    coax_ok(), body(-1, 2, 0), ngon(1.5, 0, 1.2e-6 / sqrt(3), 3, 0);
    CHECK(code(0, -1, 1), "  one just over it: its corners stay, its sides are not split at them for ever");
    int ok;
    {   /* a wire of 1e-6 of the shield: snap would make some of its 48 corners one, and the bounds another wire's */
        mk_xsec x;
        mk_xsec_opts o = mk_xsec_defaults();
        scene(), body(0, 1, 0), ngon(0, 0, 1e-6, 48, 0), tube(1, 1, 1.2, 48);
        const int first = code(MK_XSEC_SNAP, 0, 1);
        o.snap = 1e-10, o.max_nodes = 4000;
        const int rc = mk_xsec_solve(&x, nb, B, &o, NULL);
        const double c = 2 * T_PI * EPS0 / log(cap_in(1, 48) / cap_out(1e-6, 48));
        ok = rc >= 0 && in(c, x.c_lo[0], x.c_hi[0]);
        CHECK(first && ok, "a wire whose corners snap would make one; with a smaller snap %.5e F/m in [%.5e, %.5e]", c, rc < 0 ? 0 : x.c_lo[0], rc < 0 ? 0 : x.c_hi[0]);
        mk_xsec_free(&x);
        static mk_xsec_body many[4097];
        static double tri[8] = {0, 0, 1, 0, 0, 1, 0, 0};
        static int four_ = 4;
        for (int i = 0; i < 4097; i++) many[i] = (mk_xsec_body){tri, &four_, 1, i, 1, 0};
        int bad = 7;
        CHECK(mk_xsec_solve(&x, 4097, many, NULL, &bad) == MK_XSEC_ARG && bad == -1 && !x.c, "4097 nets: refused before their matrices");
    }
    const double e[4] = {0, -1, (double)NAN, HUGE_VAL};
    ok = 1;
    for (int i = 0; i < 4; i++) { coax_ok(), body(-1, e[i], 0), rect(1.2, 0, 2, .5); ok &= code(MK_XSEC_EPS, 2, 1); coax_ok(); ok &= code(MK_XSEC_EPS, -1, e[i]); }
    CHECK(ok, "permittivities 0, -1, NaN and infinity, a body's and the background's");
    ok = 1;
    for (int i = 2; i < 4; i++) { coax_ok(), P[2 * 14] = e[i]; ok &= code(MK_XSEC_ARG, 1, 1); }
    CHECK(ok, "a coordinate NaN or infinite");
    coax_ok(), B[0].net = 2, body(-1, 2, 0), rect(1.2, 0, 2, .5);
    ok = code(MK_XSEC_ARG, -1, 1);
    coax_ok(), B[0].net = 1, ok &= code(MK_XSEC_ARG, -1, 1), B[0].net = -2, ok &= code(MK_XSEC_ARG, 0, 1);
    CHECK(ok, "nets with one missing, one net, a net of -2");
    coax_ok();
    ok = 1;
    mk_xsec x;
    for (int i = 0; i < 7; i++) {
        mk_xsec_opts o = mk_xsec_defaults();
        if (i < 4) o.tol = e[i]; else if (i == 4) o.snap = -1; else if (i == 5) o.snap = (double)NAN; else o.max_nodes = 0;
        ok &= mk_xsec_solve(&x, nb, B, &o, NULL) == MK_XSEC_ARG && !x.c;
    }
    ok &= mk_xsec_solve(&x, 0, B, NULL, NULL) == MK_XSEC_ARG && mk_xsec_solve(&x, nb, NULL, NULL, NULL) == MK_XSEC_ARG && mk_xsec_solve(NULL, nb, B, NULL, NULL) == MK_XSEC_ARG;
    CHECK(ok, "options out of range, no bodies, no result");
    mk_xsec_modes p;
    mk_xsec_mode m;
    double C[12], L[12];
    coax_ok();
    ok = !solve(&x, 1e-2, 1, NULL);
    const int both[2] = {1, 1}, second[2] = {0, 1};
    ok = ok && mk_xsec_line(&x, 2, NULL, &m) && mk_xsec_line(&x, -1, NULL, &m) && mk_xsec_line(&x, 0, both, &m) && mk_xsec_line(&x, 0, second, &m) && mk_xsec_pair(&x, 0, 0, NULL, &p) &&
         mk_xsec_pair(&x, 0, 1, second, &p) && mk_xsec_reduce(&x, 2, (int[]){0, 1}, NULL, C, L) && mk_xsec_reduce(&x, 1, (int[]){0}, NULL, NULL, L) && !mk_xsec_pair(&x, 0, 1, NULL, &p);
    CHECK(ok, "signals that are no net, float, are the same or leave no ground");
    mk_xsec_free(&x), mk_xsec_free(&x), mk_xsec_free(NULL);
}

static void memory(void)
{
    int good = 1, n = 0, refused = 0;
    for (int at = 0; at < 100000; at += at < 60 ? 1 : 7) {
        mk_xsec x;
        coax_ok();
        fail_call = at, alloc_calls = 0;
        const int rc = solve(&x, 3e-1, 1, NULL);
        const int hit = alloc_calls > at;
        fail_call = -1;
        n++, refused += rc < 0;
        good &= rc >= 0 ? !hit || rc == 0 : (rc == MK_XSEC_MEM || rc == MK_XSEC_SOLVE) && !x.c;
        if (rc >= 0) mk_xsec_free(&x);
        if (!hit) break;
    }
    CHECK(good && refused > 50, "no memory at each of %d places: refused %d times, nothing kept", n, refused);
}

#ifdef T_TIME
#include <time.h>
#define RUN(f) do { const clock_t t = clock(); f(); printf("%-10s %.2f CPU-s\n", #f, (double)(clock() - t) / CLOCKS_PER_SEC); } while (0)
#else
#define RUN(f) f()
#endif
int main(void)
{
    RUN(coax);
    RUN(wires);
    RUN(layers);
    RUN(strips);
    RUN(matrices);
    RUN(drawing);
    RUN(window);
    RUN(estimate);
    RUN(limits);
    RUN(hard);
    RUN(refusals);
    RUN(memory);
    return wrong;
}
