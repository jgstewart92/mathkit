/* mk_red.h: the GPU kits' reduction tree on the CPU, its bytes against the tree written out here (a grid-stride loop per
   lane, Neumaier's sum, a pairwise tree of two-sums, as the cards run it), at lengths from 0 to 3,000,017; the group count;
   the sums against mk_sum and exact integer sums; the extrema; the mean and variance against mk_welford; an infinity and
   a NaN; the refusals. The same bytes at any thread count: t_par. The cards' own bytes are compared outside these tests. */
#include "../include/mk_red.h"
#include "t.h"
#include <limits.h>
#include <stdint.h>
#include <string.h>

/* the tree written out: each lane a grid-stride loop over x, lanes and then groups merged pairwise */
typedef struct { double s, c; } dd;
static void dd_add(dd *a, double x)
{
    const double t = a->s + x;
    if (fabs(a->s) >= fabs(x)) a->c = a->c + ((a->s - t) + x);
    else a->c = a->c + ((x - t) + a->s);
    a->s = t;
}
static dd dd_merge(dd a, dd b)
{
    const double s = a.s + b.s, bb = s - a.s, e = (a.s - (s - bb)) + (b.s - bb);
    return (dd){s, (a.c + b.c) + e};
}
static dd tree_dd(dd *h)
{
    for (int o = 128; o > 0; o >>= 1)
        for (int t = 0; t < o; t++) h[t] = dd_merge(h[t], h[t + o]);
    return h[0];
}
static int groups(long n)
{
    const long g = (n + 1023) / 1024;
    return g < 1 ? 1 : g > 256 ? 256 : (int)g;
}
static double ref_dot(const double *x, const double *y, const float *xf, const float *yf, long n)
{
    if (n <= 0) return 0;
    const int g = groups(n);
    dd part[256], h[256];
    for (int b = 0; b < g; b++) {
        for (int t = 0; t < 256; t++) {
            dd a = {0, 0};
            for (long i = (long)b * 256 + t; i < n; i += (long)g * 256) {
                const double xi = xf ? xf[i] : x[i];
                if (y || yf) {
                    const double yi = yf ? yf[i] : y[i], p = xi * yi;
                    dd_add(&a, p);
                    if (isfinite(p)) a.c = a.c + fma(xi, yi, -p);
                } else dd_add(&a, xi);
            }
            h[t] = a;
        }
        part[b] = tree_dd(h);
    }
    for (int t = 0; t < 256; t++) h[t] = t < g ? part[t] : (dd){0, 0};
    const dd v = tree_dd(h);
    return isfinite(v.s) ? v.s + v.c : v.s;
}
static double pick(int op, double a, double b)
{
    if (a != a || b != b) return a + b;
    return op == 1 ? fmin(a, b) : fmax(a, b);
}
static double ref_ext(int op, const double *x, long n)
{
    const double id = op == 1 ? INFINITY : op == 0 ? -INFINITY : 0;
    if (n <= 0) return id;
    const int g = groups(n);
    double part[256], h[256];
    for (int b = 0; b < g; b++) {
        for (int t = 0; t < 256; t++) {
            double a = id;
            for (long i = (long)b * 256 + t; i < n; i += (long)g * 256) a = pick(op, a, op == 2 ? fabs(x[i]) : x[i]);
            h[t] = a;
        }
        for (int o = 128; o > 0; o >>= 1)
            for (int t = 0; t < o; t++) h[t] = pick(op, h[t], h[t + o]);
        part[b] = h[0];
    }
    for (int t = 0; t < 256; t++) h[t] = t < g ? part[t] : id;
    for (int o = 128; o > 0; o >>= 1)
        for (int t = 0; t < o; t++) h[t] = pick(op, h[t], h[t + o]);
    return h[0];
}
typedef struct { double n, mean, m2, mn, mx; } wf;
static wf wf_merge(wf a, wf b)
{
    if (a.n == 0) return b;
    if (b.n == 0) return a;
    wf r;
    r.n = a.n + b.n;
    const double d = b.mean - a.mean;
    r.mean = a.mean + d * (b.n / r.n), r.m2 = a.m2 + b.m2 + d * d * (a.n * b.n / r.n), r.mn = fmin(a.mn, b.mn), r.mx = fmax(a.mx, b.mx);
    return r;
}
static wf ref_wf(const double *x, long n)
{
    const int g = groups(n);
    wf part[256], h[256];
    for (int b = 0; b < g; b++) {
        for (int t = 0; t < 256; t++) {
            wf a = {0, 0, 0, INFINITY, -INFINITY};
            for (long i = (long)b * 256 + t; i < n; i += (long)g * 256) {
                const double v = x[i], d = v - a.mean;
                a.n += 1, a.mean += d / a.n, a.m2 += d * (v - a.mean);
                if (v < a.mn) a.mn = v;
                if (v > a.mx) a.mx = v;
            }
            h[t] = a;
        }
        for (int o = 128; o > 0; o >>= 1)
            for (int t = 0; t < o; t++) h[t] = wf_merge(h[t], h[t + o]);
        part[b] = h[0];
    }
    for (int t = 0; t < 256; t++) h[t] = t < g ? part[t] : (wf){0, 0, 0, INFINITY, -INFINITY};
    for (int o = 128; o > 0; o >>= 1)
        for (int t = 0; t < o; t++) h[t] = wf_merge(h[t], h[t + o]);
    return h[0];
}
static int same(double a, double b) { return !memcmp(&a, &b, sizeof a); }

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    const double x[2] = {0x1p1023, -0x1p1023};
    mk_welford W;
    const int r = mk_red_welford(x, 2, &W);
    CHECK(r == 0 && W.mean == 0, "mk_red_welford of 2^1023 and -2^1023: mean %.17g (0)", W.mean);
    /* n zeros, the last of the other sign: min -0 and max +0 either way, as mk_red_min and mk_red_max order them */
    static double z[70001];
    const long ns[4] = {2, 257, 1025, 70001};
    int bad = 0;
    for (int q = 0; q < 4; q++)
        for (int s = 0; s < 2; s++) {
            for (long i = 0; i < ns[q]; i++) z[i] = s ? -0.0 : 0.0;
            z[ns[q] - 1] = s ? 0.0 : -0.0;
            mk_welford w;
            bad += mk_red_welford(z, ns[q], &w) != 0 || w.min != 0 || !signbit(w.min) || w.max != 0 || signbit(w.max);
        }
    CHECK(!bad, "mk_red_welford of n zeros (2 to 70,001), the last of the other sign: min -0 and max +0 (%d of 8 wrong)", bad);
}
int main(void)
{
    static const long ns[] = {0, 1, 255, 1000, 1025, 4097, 262145, 3000017};
    const long nmax = 3000017;
    double *x = malloc(sizeof(double) * nmax), *y = malloc(sizeof(double) * nmax);
    float *xf = malloc(sizeof(float) * nmax), *yf = malloc(sizeof(float) * nmax);
    mk_rng g;
    mk_rng_seed(&g, 7, 0);
    for (long i = 0; i < nmax; i++) { /* a wide range of magnitudes and signs, so the compensation matters */
        x[i] = mk_rng_gauss(&g) * exp2(40 * mk_rng_u53(&g) - 20), y[i] = mk_rng_gauss(&g);
        xf[i] = (float)x[i], yf[i] = (float)y[i];
    }
    for (size_t c = 0; c < sizeof ns / sizeof *ns; c++) {
        const long n = ns[c];
        CHECK(same(mk_red_sum(x, n), ref_dot(x, NULL, NULL, NULL, n)) && same(mk_red_sum_f32(xf, n), ref_dot(NULL, NULL, xf, NULL, n)) &&
                  same(mk_red_dot(x, y, n), ref_dot(x, y, NULL, NULL, n)) && same(mk_red_dot_f32(xf, yf, n), ref_dot(NULL, NULL, xf, yf, n)),
              "n %ld (%d groups): sum and dot, double and float, the tree's bytes (sum %.17g)", n, mk_red_blocks(n), mk_red_sum(x, n));
        CHECK(same(mk_red_max(x, n), ref_ext(0, x, n)) && same(mk_red_min(x, n), ref_ext(1, x, n)) && same(mk_red_maxabs(x, n), ref_ext(2, x, n)),
              "n %ld: max, min and maxabs the tree's bytes", n);
        mk_welford w;
        const int rw = mk_red_welford(x, n, &w);
        const wf r = n ? ref_wf(x, n) : (wf){0, 0, 0, INFINITY, -INFINITY};
        CHECK(rw == 0 && w.n == n && same(w.mean, r.mean) && same(w.m2, r.m2) && same(w.min, r.mn) && same(w.max, r.mx) && w.shift == 0 && same(w.smean, w.mean),
              "n %ld: mean, m2, min and max the tree's bytes", n);
        mk_sum ms = {0, 0};
        for (long i = 0; i < n; i++) mk_sum_add(&ms, x[i]);
        const double s = mk_red_sum(x, n), ks = mk_sum_value(&ms);
        CHECK(fabs(s - ks) <= 2 * 0x1p-52 * fabs(ks), "n %ld: the sum within 2 ulp of mk_sum's (%.3g ulp)", n, ks ? fabs(s - ks) / (0x1p-52 * fabs(ks)) : 0.0);
    }
    {
        static const struct { long n; int g; } gs[] = {{-5, 1}, {0, 1}, {1, 1}, {1024, 1}, {1025, 2}, {262144, 256}, {262145, 256}, {LONG_MAX, 256}};
        int ok = 1;
        for (size_t c = 0; c < sizeof gs / sizeof *gs; c++) ok &= mk_red_blocks(gs[c].n) == gs[c].g;
        CHECK(ok, "groups: n / 1024 rounded up, from 1 to 256, LONG_MAX included");
    }
    { /* heads that cancel (+-2^53 k in pairs a third apart), so the sum is what the tails carry: there the order of the
         merges shows in the last bits */
        const long n = 300000;
        double *u = malloc(sizeof(double) * n);
        for (long i = 0; i < n; i++) u[i] = i % 3 == 2 ? mk_rng_gauss(&g) : (i % 3 ? -1 : 1) * 0x1p53 * (1 + (double)(i / 3 % 997));
        CHECK(same(mk_red_sum(u, n), ref_dot(u, NULL, NULL, NULL, n)), "heads that cancel, the tails the sum: the tree's bytes (%a)", mk_red_sum(u, n));
        free(u);
    }
    { /* integers whose sum is exact: every order gives it */
        const long n = 200001;
        double *u = malloc(sizeof(double) * n);
        long long want = 0;
        for (long i = 0; i < n; i++) u[i] = (double)((long long)(mk_rng_u53(&g) * 2e6) - 1000000), want += (long long)u[i];
        CHECK(mk_red_sum(u, n) == (double)want, "200,001 integers: their exact sum %lld", want);
        free(u);
    }
    { /* the mean and variance against mk_welford (shifted, serial) */
        const long n = 100003;
        mk_welford a, b;
        mk_welford_init(&b);
        for (long i = 0; i < n; i++) y[i] = 1e6 + mk_rng_gauss(&g), mk_welford_add(&b, y[i]);
        mk_red_welford(y, n, &a);
        CHECK(fabs(a.mean - b.mean) <= 1e-15 * fabs(b.mean) && fabs(mk_welford_var(&a) - mk_welford_var(&b)) <= 1e-10 * mk_welford_var(&b) && a.min == b.min && a.max == b.max,
              "mean and variance of 100,003 values about 1e6: mk_welford's to 1e-15 and 1e-10 (variance %.12g, mk_welford %.12g)", mk_welford_var(&a), mk_welford_var(&b));
    }
    {
        double v[5] = {1, INFINITY, 2, 3, 4};
        const double s1 = mk_red_sum(v, 5);
        v[3] = NAN;
        CHECK(s1 == INFINITY && isnan(mk_red_sum(v, 5)) && isnan(mk_red_max(v, 5)) && isnan(mk_red_min(v, 5)) && isnan(mk_red_maxabs(v, 5)),
              "an infinity sums to infinity; a NaN gives NaN in the sum, max, min and maxabs");
        double w2[3] = {INFINITY, 1, -INFINITY};
        CHECK(isnan(mk_red_sum(w2, 3)), "opposite infinities sum to NaN");
        double z[2] = {0.0, -0.0};
        CHECK(signbit(mk_red_min(z, 2)) && !signbit(mk_red_max(z, 2)), "-0 below +0");
    }
    {
        mk_welford w;
        CHECK(mk_red_sum(x, 0) == 0 && mk_red_dot(x, y, -1) == 0 && mk_red_max(x, 0) == -INFINITY && mk_red_min(x, 0) == INFINITY && mk_red_maxabs(x, 0) == 0 &&
                  mk_red_welford(x, 0, &w) == 0 && w.n == 0 && w.min == INFINITY,
              "n 0: sum and dot 0, max -INFINITY, min INFINITY, maxabs 0, no count");
        CHECK(isnan(mk_red_sum(NULL, 3)) && isnan(mk_red_dot(x, NULL, 3)) && isnan(mk_red_dot_f32(NULL, yf, 3)) && isnan(mk_red_max(NULL, 3)) &&
                  mk_red_welford(NULL, 3, &w) == -1 && mk_red_welford(x, 3, NULL) == -1 && mk_red_sum(NULL, 0) == 0,
              "no array refused (NaN, or -1), none needed for n 0");
    }
    free(x), free(y), free(xf), free(yf);
    range_rows();
    return wrong;
}
