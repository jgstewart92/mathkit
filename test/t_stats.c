/* mk_stats.h: median and type 7 quantiles against sorted arrays and hand-computed values, Welford's mean and variance
   against a long-double two-pass computation, Chan's merge of pieces, and infinite, huge and subnormal values. */
#include <stdlib.h>
static int stats_alloc_fail = -1;
static void *stats_alloc(size_t n)
{
    if (stats_alloc_fail == 0) return NULL;
    if (stats_alloc_fail > 0) stats_alloc_fail--;
    return malloc(n);
}
#define malloc stats_alloc
#include "../include/mk_stats.h"
#undef malloc
#include "t.h"
#include <string.h>
#include "perm_samples.h"

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    mk_welford a, b;
    mk_welford_init(&a), mk_welford_add(&a, 0x1p1023), mk_welford_add(&a, -0x1p1023);
    CHECK(a.mean == 0 && a.min == -0x1p1023 && a.max == 0x1p1023 && isinf(a.m2), "mk_welford_add of 2^1023 and -2^1023: mean %.17g (0), the variance past the range (m2 %g)", a.mean, a.m2);
    mk_welford_init(&a), mk_welford_init(&b), mk_welford_add(&a, 0x1p1023), mk_welford_add(&b, -0x1p1023), mk_welford_merge(&a, &b);
    CHECK(a.mean == 0 && isinf(a.m2), "mk_welford_merge of 2^1023 and -2^1023: mean %.17g (0), m2 %g", a.mean, a.m2);
}

typedef struct {
    const double *x;
    const int *stratum;
    long calls, fail_at;
    int bad;
} perm_probe;
static double perm_checked(const double *x, const int *group, const int *stratum, long n, void *ctx)
{
    perm_probe *p = ctx;
    p->calls++;
    if (x != p->x || stratum != p->stratum || n != 4 || group[0] + group[1] != 1 || group[2] + group[3] != 1) p->bad++;
    if (p->calls == p->fail_at || p->bad) return NAN;
    return mk_perm_mean_diff(x, group, stratum, n, NULL);
}
static double perm_constant(const double *x, const int *group, const int *stratum, long n, void *ctx)
{
    (void)x, (void)group, (void)stratum, (void)n;
    return *(const double *)ctx;
}
static void perm_interval(long count, long B, double *lo, double *hi)
{
    const double z = 1.959963984540054, z2 = z * z, p = (double)count / B, d = 1 + z2 / B;
    const double center = (p + z2 / (2 * B)) / d, half = z * sqrt((p * (1 - p) + z2 / (4 * B)) / B) / d;
    *lo = center - half, *hi = center + half;
}
static void mad_rows(void)
{
    const double x[5] = {10, 11, 12, 13, 100}, keep[5] = {10, 11, 12, 13, 100}, even[4] = {0, 2, 4, 6};
    double w[5], empty = 0, nanv[2] = {1, NAN}, infv[2] = {1, INFINITY};
    CHECK(mk_mad(x, 5, w) == 1 && memcmp(x, keep, sizeof x) == 0, "MAD is median absolute deviation about the median: skew sample gives 1, source unchanged");
    CHECK(mk_mad(even, 4, w) == 2 && mk_mad(x, 1, w) == 0, "MAD of {0,2,4,6} is 2 and a singleton is 0");
    CHECK(isnan(mk_mad(NULL, 1, w)) && isnan(mk_mad(x, 1, NULL)) && isnan(mk_mad(x, 0, w)) && isnan(mk_mad(x, -1, w)) && isnan(mk_mad(&empty, 1, &empty)), "MAD refuses null, empty, negative count and aliased workspace");
    CHECK(isnan(mk_mad(nanv, 2, w)) && isnan(mk_mad(infv, 2, w)), "MAD refuses NaN and infinity in input");
    const double huge[3] = {-DBL_MAX, DBL_MAX, DBL_MAX}, tiny[3] = {0, DBL_TRUE_MIN, 2 * DBL_TRUE_MIN};
    CHECK(mk_mad(huge, 3, w) == 0 && mk_mad(tiny, 3, w) == DBL_TRUE_MIN, "MAD allows an overflowing outlier deviation and preserves subnormal spread");
}
static void perm_rows(void)
{
    const double x[4] = {0, 1, 0, 2};
    const int group[4] = {0, 1, 0, 1}, stratum[4] = {7, 7, -5, -5};
    mk_perm_out out = {17, 19, 23}, again;
    perm_probe probe = {x, stratum, 0, 0, 0};
    int rc = mk_perm_test(x, group, stratum, 4, perm_checked, &probe, 4096, 777, &out);
    CHECK(rc == 0 && probe.bad == 0 && probe.calls == 4097, "permutation preserves stratum counts and observation order; callback exactly B+1 times");
    CHECK(rc == 0 && out.statistic == -3 && fabs(out.p - 0.5) < 0.035, "two strata with two observations: exact two-sided tail 2/4, Monte Carlo %.9f", out.p);
    rc = mk_perm_test(x, group, stratum, 4, mk_perm_mean_diff, NULL, 4096, 777, &again);
    CHECK(rc == 0 && out.extreme == again.extreme && memcmp(&out.p, &again.p, sizeof out.p) == 0 && out.statistic == again.statistic, "same seed repeats statistic, tail count and p bits");
    CHECK(out.extreme == 2059 && out.p == 2060.0 / 4097, "seed 777, stream 0: the frozen shuffle sequence has 2059 extreme statistics of 4096");
    printf("BITS perm %a %a %ld\n", out.statistic, out.p, out.extreme);
    double c = 0;
    rc = mk_perm_test(x, group, stratum, 4, perm_constant, &c, 17, 2, &out);
    CHECK(rc == 0 && out.p == 1 && out.extreme == 17, "inclusive ties: constant statistic has p 1 and B extremes");
    probe = (perm_probe){x, stratum, 0, 0, 0};
    rc = mk_perm_test(x, group, stratum, 4, perm_checked, &probe, 1, 777, &out);
    CHECK(rc == 0 && out.p == (1.0 + out.extreme) / 2, "Monte Carlo p uses the plus-one correction, including B=1");

    out = (mk_perm_out){17, 19, 23};
    int bad = 0;
    bad += mk_perm_test(NULL, group, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, NULL, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, group, NULL, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, group, stratum, 4, NULL, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, group, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, NULL) != -1;
    bad += mk_perm_test(x, group, stratum, 0, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, group, stratum, 1, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, group, stratum, -1, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, group, stratum, LONG_MAX, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, group, stratum, 4, mk_perm_mean_diff, NULL, 0, 1, &out) != -1;
    bad += mk_perm_test(x, group, stratum, 4, mk_perm_mean_diff, NULL, -1, 1, &out) != -1;
    CHECK(bad == 0 && out.statistic == 17 && out.p == 19 && out.extreme == 23, "permutation refuses all null pointers, n<2, oversized n and B<1 without output changes (%d misses)", bad);
    const int invalid[4] = {0, 2, 0, 1}, absent[4] = {0, 0, 1, 1}, noone[4] = {0, 0, 0, 0}, missing[4] = {0, 0, 0, 1};
    const double notfinite[4] = {0, 1, NAN, 2}, infinite[4] = {0, 1, INFINITY, 2};
    bad = mk_perm_test(x, invalid, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, absent, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, noone, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(x, missing, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(notfinite, group, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    bad += mk_perm_test(infinite, group, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
    CHECK(bad == 0 && out.p == 19, "permutation refuses bad group labels, a missing group in any stratum, NaN and infinity (%d misses)", bad);
    bad = 0;
    for (int alloc = 0; alloc < 2; alloc++) {
        stats_alloc_fail = alloc;
        bad += mk_perm_test(x, group, stratum, 4, mk_perm_mean_diff, NULL, 2, 1, &out) != -1;
        stats_alloc_fail = -1;
    }
    CHECK(bad == 0 && out.p == 19, "permutation refuses either allocation failure and keeps output");
    for (long fail = 1; fail <= 3; fail++) {
        probe = (perm_probe){x, stratum, 0, fail, 0};
        rc = mk_perm_test(x, group, stratum, 4, perm_checked, &probe, 2, 1, &out);
        CHECK(rc == -1 && out.p == 19 && probe.calls == fail, "permutation rejects non-finite callback at call %ld and keeps output", fail);
    }
    c = INFINITY;
    CHECK(mk_perm_test(x, group, stratum, 4, perm_constant, &c, 2, 1, &out) == -1, "permutation rejects infinite observed statistic");
}
static void absdev_rows(void)
{
    const double x[8] = {0, 100, 10, 200, 2, 106, 14, 202}, want[8] = {1, 3, 2, 1, 1, 3, 2, 1};
    const int group[8] = {0, 0, 1, 1, 0, 0, 1, 1}, stratum[8] = {9, -2, 9, -2, 9, -2, 9, -2};
    double dev[8];
    int rc = mk_perm_absdev(x, group, stratum, 8, dev);
    CHECK(rc == 0 && memcmp(dev, want, sizeof want) == 0, "absolute residuals use each original group's mean in interleaved strata");
    CHECK(rc == 0 && mk_perm_mean_diff(dev, group, stratum, 8, NULL) == 1, "ready spread statistic sums stratum contrasts: (1-2)+(3-1)=1");
    int bad = 0;
    bad += mk_perm_absdev(NULL, group, stratum, 8, dev) != -1;
    bad += mk_perm_absdev(x, NULL, stratum, 8, dev) != -1;
    bad += mk_perm_absdev(x, group, NULL, 8, dev) != -1;
    bad += mk_perm_absdev(x, group, stratum, 8, NULL) != -1;
    bad += mk_perm_absdev(x, group, stratum, 1, dev) != -1;
    bad += mk_perm_absdev(x, group, stratum, -1, dev) != -1;
    bad += mk_perm_absdev(dev, group, stratum, 8, dev) != -1;
    CHECK(bad == 0, "absolute residuals refuse nulls, short counts and aliased output (%d misses)", bad);
    const double nonfinite[4] = {NAN, 1, 2, 3}, huge[4] = {DBL_MAX, DBL_MAX, 1, 2};
    const int g[4] = {0, 0, 1, 1}, s[4] = {0, 0, 0, 0}, absent[4] = {0, 0, 0, 0}, invalid[4] = {2, 0, 1, 1};
    bad = mk_perm_absdev(nonfinite, g, s, 4, dev) != -1;
    bad += mk_perm_absdev(huge, g, s, 4, dev) != -1;
    bad += mk_perm_absdev(x, absent, s, 4, dev) != -1;
    bad += mk_perm_absdev(x, invalid, s, 4, dev) != -1;
    CHECK(bad == 0, "absolute residuals refuse non-finite data, sum overflow, missing group and bad label (%d misses)", bad);
    const double far[6] = {-DBL_MAX, DBL_MAX, DBL_MAX, -1, 0, 1};
    const int far_g[6] = {0, 0, 0, 1, 1, 1}, far_s[6] = {0, 0, 0, 0, 0, 0};
    CHECK(mk_perm_absdev(far, far_g, far_s, 6, dev) == -1, "absolute residuals refuse an overflowing deviation even when the group sum is finite");
    bad = !isnan(mk_perm_mean_diff(NULL, g, s, 4, NULL));
    bad += !isnan(mk_perm_mean_diff(x, NULL, s, 4, NULL));
    bad += !isnan(mk_perm_mean_diff(x, g, NULL, 4, NULL));
    bad += !isnan(mk_perm_mean_diff(x, g, s, 1, NULL));
    bad += !isnan(mk_perm_mean_diff(nonfinite, g, s, 4, NULL));
    bad += !isnan(mk_perm_mean_diff(huge, g, s, 4, NULL));
    bad += !isnan(mk_perm_mean_diff(x, absent, s, 4, NULL));
    bad += !isnan(mk_perm_mean_diff(x, invalid, s, 4, NULL));
    CHECK(bad == 0, "mean contrast refuses nulls, short count, non-finite data/sum, missing group and bad label (%d misses)", bad);
    const double beyond[4] = {DBL_MAX, -DBL_MAX, DBL_MAX, -DBL_MAX};
    const int beyond_g[4] = {0, 1, 0, 1}, beyond_s[4] = {0, 0, 1, 1};
    CHECK(isnan(mk_perm_mean_diff(beyond, beyond_g, beyond_s, 4, NULL)), "mean contrast refuses an overflowing total even when each group sum is finite");
}
static void perm_sample_rows(void)
{
    double x[640], dev[640];
    int group[640], stratum[640];
    const long size[4] = {96, 352, 96, 96};
    for (int sample = 0; sample < 2; sample++) {
        const double *parts[4] = {sample ? perm_sample_4 : perm_sample_0, perm_sample_1,
                                 sample ? perm_sample_5 : perm_sample_2, perm_sample_3};
        long n = 0;
        for (int k = 0; k < 4; k++) for (long j = 0; j < size[k]; j++) x[n] = parts[k][j], group[n] = k % 2, stratum[n] = k / 2, n++;
        int rc = mk_perm_absdev(x, group, stratum, n, dev);
        mk_perm_out out = {0, 0, 0};
        if (!rc) rc = mk_perm_test(dev, group, stratum, n, mk_perm_mean_diff, NULL, 10000, 777, &out);
        double lo, hi, reflo, refhi;
        const long refcount = sample ? 7378 : 48;
        perm_interval(out.extreme, 10000, &lo, &hi), perm_interval(refcount, 10000, &reflo, &refhi);
        const double expected = sample ? -0.017909657144420277 : 0.14814545611078828;
        CHECK(rc == 0 && out.statistic == expected && lo <= refhi && reflo <= hi, "simulated sample %d: T %.17g, tail %ld/10000, corrected p %.9f; 95%% Wilson [%.6f,%.6f], reference [%.6f,%.6f] overlap", sample, out.statistic, out.extreme, out.p, lo, hi, reflo, refhi);
        printf("BITS sample%d %a %a %ld\n", sample, out.statistic, out.p, out.extreme);
    }
    for (int shrink = 0; shrink < 2; shrink++) {
        long n = 0;
        for (int st = 0; st < 2; st++) for (int g = 0; g < 2; g++) for (int i = 0; i < 96; i++) {
            x[n] = (st ? perm_sample_2[i] : perm_sample_0[i]) * (g && shrink ? 0.6 : 1);
            group[n] = g, stratum[n] = st, n++;
        }
        int rc = mk_perm_absdev(x, group, stratum, n, dev);
        mk_perm_out out = {0, 0, 0};
        if (!rc) rc = mk_perm_test(dev, group, stratum, n, mk_perm_mean_diff, NULL, 10000, 777, &out);
        CHECK(rc == 0 && out.extreme == (shrink ? 0 : 10000) && out.p == (shrink ? 1.0 / 10001 : 1), "spread control %s: T %.9f, tail %ld/10000, p %.9f", shrink ? "0.6x" : "identical", out.statistic, out.extreme, out.p);
        printf("BITS control%d %a %a %ld\n", shrink, out.statistic, out.p, out.extreme);
    }
}
int main(void)
{
    double a[7] = {9, 1, 8, 2, 7, 3, 5}, b[6] = {9, 1, 8, 2, 7, 3};
    CHECK(mk_median(a, 7) == 5, "median of 9 1 8 2 7 3 5 is 5");
    CHECK(mk_median(b, 6) == 5, "median of 9 1 8 2 7 3 is 5 (the two middle values averaged)");
    int bad = 0;
    for (int n = 1; n <= 60; n++)
        for (int rep = 0; rep < 20; rep++) {
            double x[60], s[60];
            for (int i = 0; i < n; i++) x[i] = s[i] = floor(t_rand() * 5); /* many ties */
            qsort(s, (size_t)n, sizeof *s, mk_cmp_double);
            double want = n % 2 ? s[n / 2] : 0.5 * (s[n / 2 - 1] + s[n / 2]);
            if (mk_median(x, n) != want) bad++;
        }
    CHECK(bad == 0, "median by selection equals the sorted median, 1200 arrays of 1..60 with ties (%d differ)", bad);
    double c[10];
    for (int i = 0; i < 10; i++) c[i] = 10 - i;
    double q25 = mk_quantile(c, 10, 0.25), q90 = mk_quantile(c, 10, 0.9), q0 = mk_quantile(c, 10, 0), q1 = mk_quantile(c, 10, 1);
    CHECK(fabs(q25 - 3.25) < 1e-15 && fabs(q90 - 9.1) < 1e-14 && q0 == 1 && q1 == 10, "quantiles of 1..10 (type 7): 0.25 %.15g, 0.9 %.15g, 0 %g, 1 %g (3.25, 9.1, 1, 10)", q25, q90, q0, q1);
    mk_welford w;
    mk_welford_init(&w);
    double d[8] = {2, 4, 4, 4, 5, 5, 7, 9};
    for (int i = 0; i < 8; i++) mk_welford_add(&w, d[i]);
    CHECK(w.mean == 5 && fabs(mk_welford_var(&w) - 32.0 / 7) < 1e-14 && w.min == 2 && w.max == 9, "Welford on 2 4 4 4 5 5 7 9: mean %g, variance %.15g (32/7), range %g..%g", w.mean, mk_welford_var(&w), w.min, w.max);
    mk_welford_init(&w);
    for (int i = 0; i < 1000; i++) mk_welford_add(&w, 1e9 + (i % 2 ? 1 : -1));
    CHECK(fabs(mk_welford_var(&w) - 1000.0 / 999) < 1e-9, "1e9 +- 1, 1000 values: variance %.12f (1.001001...), no cancellation", mk_welford_var(&w));
    CHECK(isnan(mk_median(a, 0)) && isnan(mk_quantile(a, 0, 0.5)), "an empty array gives NaN");
    for (int pass = 0; pass < 2; pass++) {
        double off = pass ? 1e9 : 1e6;
        long nn = 1000000;
        double *xx = malloc(sizeof(double) * (size_t)nn);
        long double sm = 0, sv = 0;
        for (long i = 0; i < nn; i++) xx[i] = off + 1.7 * t_rand(), sm += xx[i];
        long double lm = sm / nn;
        for (long i = 0; i < nn; i++) sv += (xx[i] - lm) * (xx[i] - lm);
        double rv = (double)(sv / (nn - 1));
        mk_welford one, parts, piece;
        mk_welford_init(&one), mk_welford_init(&parts);
        for (long i = 0; i < nn; i++) mk_welford_add(&one, xx[i]);
        long cut[8] = {0, 3, 1000, 1001, 250000, 600000, 999990, nn};
        for (int c = 7; c > 0; c--) { /* pieces merged in reverse order and uneven sizes */
            mk_welford_init(&piece);
            for (long i = cut[c - 1]; i < cut[c]; i++) mk_welford_add(&piece, xx[i]);
            mk_welford_merge(&parts, &piece);
        }
        double ev = fabs(mk_welford_var(&one) - rv) / rv, em = fabs(one.mean - (double)lm) / (double)lm;
        double pv = fabs(mk_welford_var(&parts) - rv) / rv, pm = fabs(parts.mean - (double)lm) / (double)lm;
        CHECK(ev < 1e-12 && em < 1e-15, "Welford near a mean of %.0e, 1e6 values: variance %.2g and mean %.2g relative to a long-double two-pass", off, ev, em);
        CHECK(pv < 1e-12 && pm < 1e-15 && parts.n == nn && parts.min == one.min && parts.max == one.max, "seven uneven pieces merged (Chan): variance %.2g, mean %.2g relative, count and range equal", pv, pm);
        free(xx);
    }
    { /* infinite values in a sorted array, and select with k = n */
        double a3[3] = {1, 2, INFINITY}, a2[2] = {-INFINITY, 1}, a5[5] = {4, 3, 2, 1, 99};
        CHECK(mk_quantile_sorted(a3, 3, 0.5) == 2, "quantile 0.5 of {1, 2, inf} is 2 (got %g)", mk_quantile_sorted(a3, 3, 0.5));
        CHECK(mk_quantile_sorted(a2, 2, 0) == -INFINITY, "quantile 0 of {-inf, 1} is -inf (got %g)", mk_quantile_sorted(a2, 2, 0));
        CHECK(isnan(mk_select(a5, 4, 4)), "select with k = n is refused (NaN), never a[n]");
    }
    { /* a quantile between neighbours whose difference overflows */
        const double big[2] = {-0x1.fffffffffffffp+1023, 0x1.fffffffffffffp+1023};
        const double q5 = mk_quantile_sorted(big, 2, 0.5), q25 = mk_quantile_sorted(big, 2, 0.25);
        CHECK(q5 == 0 && fabs(q25 + 0.5 * big[1]) <= 1e-15 * big[1], "quantiles of {-DBL_MAX, DBL_MAX}: 0.5 gives %g (0), 0.25 gives %.17g (-DBL_MAX / 2)", q5, q25);
    }
    { /* an even median of finite values near DBL_MAX stays finite, where 0.5 (lo + hi) overflows; two of the least
         subnormal average to themselves */
        double a[2] = {1e308, 1.7e308}, b[2] = {-1.7e308, -1e308}, c[4] = {0x1.fffffffffffffp1023, 0x1.fffffffffffffp1023, 1, 0x1.fffffffffffffp1023}, d[2] = {0x1p-1074, 0x1p-1074};
        const double ma = mk_median(a, 2), mb = mk_median(b, 2), mc = mk_median(c, 4), md = mk_median(d, 2);
        CHECK(ma == 1.35e308 && mb == -1.35e308 && mc == 0x1.fffffffffffffp1023 && md == 0x1p-1074, "medians {1e308, 1.7e308} %g, {-1.7e308, -1e308} %g, {DBL_MAX x 3, 1} %g; two of the least subnormal %g",
              ma, mb, mc, md);
    }
    range_rows();
    mad_rows();
    perm_rows();
    absdev_rows();
    perm_sample_rows();
    return wrong;
}
