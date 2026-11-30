/* mathkit: random variates on mk_rng's xoshiro256** streams: exponential, gamma, beta, Dirichlet, Poisson and binomial.
   Each method is exact: inversion or rejection whose acceptance test is the density itself, evaluated to about 1e-15,
   with no table, no state beyond the mk_rng and no global (libm's lgamma, which writes signgam, is not used). Header
   only, C23.

   mk_rvar_exp(g, rate)          -log(u) / rate, u = mk_rng_u01 (0, 1]: one word, the same bits as that expression.
   mk_rvar_gamma(g, shape, scale) Gamma(shape) times scale. shape >= 1: Marsaglia and Tsang (2000), d = shape - 1/3,
                                 c = 1 / sqrt(9 d): a try takes x = mk_rng_gauss (again while 1 + c x <= 0), then
                                 u = mk_rng_u01, and returns d (1 + c x)^3 if u < 1 - 0.0331 x^4 or log u < x^2 / 2 +
                                 d (1 - v + log v). shape < 1: Gamma(shape + 1) as above, then one more u01, times
                                 u^(1 / shape) (Marsaglia and Tsang's boost). About 2.0 to 2.1 words a draw from shape
                                 1 up, 3.0 to 3.1 under 1.
   mk_rvar_gamma_log(g, shape)   the log of a Gamma(shape, 1) draw, the same words as mk_rvar_gamma: for small shapes,
                                 whose draws fall under the smallest double (shape 0.001: about half of them), the log
                                 stays finite while its magnitude is representable; smaller shapes can give -inf.
   mk_rvar_beta(g, a, b)         X / (X + Y), X Gamma(a) drawn first, then Y Gamma(b); through their logs when a or b is
                                 under 1, so that two underflowed draws do not give 0 / 0.
   mk_rvar_dirichlet(g, alpha, k, x)
                                 k gamma draws in order, divided by their compensated sum (through logs when an alpha is
                                 under 1); x sums to 1 within about k ulps.
   mk_rvar_poisson(g, mean)      mean < 10: inversion, one word u = mk_rng_u53 [0, 1), the least k with u < F(k), F
                                 summed upwards from exp(-mean); a u beyond the last sum that still grows (probability
                                 under 1e-15) gives that k. mean >= 10: Hormann's PTRS (1993), a try takes two words,
                                 U = mk_rng_u01 - 1/2 then V = mk_rng_u01; 2.66 words a draw at mean 10, 2.25 from
                                 1000 up (acceptance 0.75 and 0.89).
   mk_rvar_binomial(g, n, p)     n min(p, 1 - p) < 10: inversion as above from (1 - p')^n with p' = min(p, 1 - p) (one
                                 word), else Hormann's BTRS (1993) on p' (two words a try, U then V as in PTRS: 2.68
                                 words a draw at n p' 10, 2.26 at 3e5), and n - k when p > 1/2. n 0, p 0 or p 1 take no
                                 word.

   The rejection tests use the log density in the form of Loader (2000): log k! - log(sqrt(2 pi k) (k / e)^k) from a
   table to 15 and five terms of Stirling's series above, and bd0(x, M) = x log(x / M) + M - x by its series near M, so
   no term of order mean log mean cancels: the tests keep about 1e-15 at any mean and n up to 2^53. Counts are returned
   as doubles holding integers (exact to 2^53).

   Words. Every draw takes its words from g in the order stated, through mk_rng_u01, mk_rng_u53 and mk_rng_gauss only
   (mk_rng_gauss keeps its second value in g, so a gaussian costs two words every other call), so a GPU kit with the
   same streams gives the same draws by consuming the same words in the same order. A bad parameter (not finite, not
   positive where it must be, p outside [0, 1], n outside 0..2^53) gives NaN, or -1 for mk_rvar_dirichlet, and takes no
   word. */
#ifndef MK_RVAR_H
#define MK_RVAR_H
#include "mk_rng.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

/* an exponential draw with the given rate (mean 1 / rate): one word */
static inline double mk_rvar_exp(mk_rng *g, double rate)
{
    if (!(rate > 0 && rate < (double)INFINITY)) return NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 581
    return -log(mk_rng_u01(g)) * rate; /* planted fault: the rate taken for the mean */
#else
    return -log(mk_rng_u01(g)) / rate;
#endif
}

/* Gamma(a, 1), a >= 1 and finite, by Marsaglia and Tsang */
static inline double mk_rvar_mt_(mk_rng *g, double a)
{
#if defined(MK_MUTATE) && MK_MUTATE == 582
    const double d = a - 1.0 / 2, c = 1 / sqrt(9 * d); /* planted fault: d = a - 1/2 */
#else
    const double d = a - 1.0 / 3, c = 1 / sqrt(9 * d);
#endif
    for (;;) {
        double x, v;
        do x = mk_rng_gauss(g), v = 1 + c * x;
        while (v <= 0);
        v = v * v * v;
        const double u = mk_rng_u01(g), x2 = x * x;
        if (u < 1 - 0.0331 * (x2 * x2)) return d * v; /* the squeeze: no log */
        if (log(u) < 0.5 * x2 + d * (1 - v + log(v))) return d * v;
    }
}
/* a Gamma(shape) draw times scale; shape and scale positive and finite */
static inline double mk_rvar_gamma(mk_rng *g, double shape, double scale)
{
    if (!(shape > 0 && shape < (double)INFINITY && scale > 0 && scale < (double)INFINITY)) return NAN;
    if (shape >= 1) return mk_rvar_mt_(g, shape) * scale;
    const double y = mk_rvar_mt_(g, shape + 1), u = mk_rng_u01(g);
#if defined(MK_MUTATE) && MK_MUTATE == 583
    return y * pow(u, shape) * scale; /* planted fault: u^shape for u^(1 / shape) */
#else
    const double p = pow(u, 1 / shape);
#if defined(MK_MUTATE) && MK_MUTATE == 1086
    if (0) /* planted fault 1086: u^(1 / shape) under the range */
#else
    if (p < DBL_MIN && scale > 1)
#endif
        return (double)expl(logl(y) + logl(scale) + logl(u) / shape);
    return y * p * scale;
#endif
}
/* the log of a Gamma(shape, 1) draw; the same words as mk_rvar_gamma(g, shape, 1) */
static inline double mk_rvar_gamma_log(mk_rng *g, double shape)
{
    if (!(shape > 0 && shape < (double)INFINITY)) return NAN;
    if (shape >= 1) return log(mk_rvar_mt_(g, shape));
    const double y = mk_rvar_mt_(g, shape + 1), u = mk_rng_u01(g);
#if defined(MK_MUTATE) && MK_MUTATE == 583
    return log(y) + log(u) * shape;
#else
    return log(y) + log(u) / shape;
#endif
}

/* Wider logs keep relative draws when a positive double shape has a log outside the double range. */
static inline long double mk_rvar_gamma_log_wide_(mk_rng *g, double shape)
{
    if (shape >= 1) return logl(mk_rvar_mt_(g, shape));
    const double y = mk_rvar_mt_(g, shape + 1), u = mk_rng_u01(g);
    return logl(y) + logl(u) / shape;
}

/* a Beta(a, b) draw, a and b positive and finite */
static inline double mk_rvar_beta(mk_rng *g, double a, double b)
{
    if (!(a > 0 && a < (double)INFINITY && b > 0 && b < (double)INFINITY)) return NAN;
    if (a >= 1 && b >= 1) {
        const double x = mk_rvar_mt_(g, a), y = mk_rvar_mt_(g, b);
#if defined(MK_MUTATE) && MK_MUTATE == 584
        return y / (x + y); /* planted fault: the other share */
#else
#if defined(MK_MUTATE) && MK_MUTATE == 1084
        return x / (x + y); /* planted fault 1084: X + Y past the range */
#else
        return isfinite(x + y) ? x / (x + y) : (x > y ? 1 / (1 + y / x) : (x / y) / (1 + x / y));
#endif
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 1085
    if (0) { /* planted fault 1085: logs past the range of double */
#else
    if (a < DBL_MIN || b < DBL_MIN) {
#endif
        const long double lx = mk_rvar_gamma_log_wide_(g, a), ly = mk_rvar_gamma_log_wide_(g, b), t = ly - lx;
        return t > 0 ? (double)(expl(-t) / (1 + expl(-t))) : (double)(1 / (1 + expl(t)));
    }
    const double lx = mk_rvar_gamma_log(g, a), ly = mk_rvar_gamma_log(g, b), t = ly - lx;
#if defined(MK_MUTATE) && MK_MUTATE == 584
    return t < 0 ? exp(t) / (1 + exp(t)) : 1 / (1 + exp(-t));
#else
    return t > 0 ? exp(-t) / (1 + exp(-t)) : 1 / (1 + exp(t)); /* 1 / (1 + Y / X) */
#endif
}

/* a Dirichlet(alpha[0..k-1]) draw into x[k], k >= 1, every alpha positive and finite. 0, or -1 for a bad argument (no
   word taken, x untouched) or no memory for the wider log path. */
static inline int mk_rvar_dirichlet(mk_rng *g, const double *alpha, int k, double *x)
{
    if (k < 1 || !alpha || !x) return -1;
    int small = 0, wide = 0;
    for (int i = 0; i < k; i++) {
        if (!(alpha[i] > 0 && alpha[i] < (double)INFINITY)) return -1;
        small |= alpha[i] < 1;
        wide |= alpha[i] < DBL_MIN;
    }
    mk_sum s = {0, 0};
    if (wide) {
        long double *l = malloc(sizeof *l * (size_t)k);
        if (!l) return -1;
        long double m = -INFINITY;
        for (int i = 0; i < k; i++) l[i] = mk_rvar_gamma_log_wide_(g, alpha[i]), m = fmaxl(m, l[i]);
        for (int i = 0; i < k; i++) x[i] = (double)expl(l[i] - m);
        free(l);
    } else if (!small) {
        for (int i = 0; i < k; i++) x[i] = mk_rvar_mt_(g, alpha[i]);
    } else {
        double m = -INFINITY;
        for (int i = 0; i < k; i++) x[i] = mk_rvar_gamma_log(g, alpha[i]), m = fmax(m, x[i]);
        for (int i = 0; i < k; i++) x[i] = exp(x[i] - m); /* the largest is 1 */
    }
#if defined(MK_MUTATE) && MK_MUTATE == 585
    for (int i = 0; i < k - 1; i++) mk_sum_add(&s, x[i]); /* planted fault: the last share left out of the sum */
    if (k == 1) mk_sum_add(&s, x[0]);
#else
    for (int i = 0; i < k; i++) mk_sum_add(&s, x[i]);
#endif
    double t = mk_sum_value(&s);
    if (!isfinite(t)) {
        double m = 0;
        for (int i = 0; i < k; i++) m = fmax(m, x[i]);
        s = (mk_sum){0, 0};
        for (int i = 0; i < k; i++) x[i] /= m, mk_sum_add(&s, x[i]);
        t = mk_sum_value(&s);
    }
    for (int i = 0; i < k; i++) x[i] /= t;
    return 0;
}

/* log k! - log(sqrt(2 pi k) (k / e)^k) for an integer k >= 0 (Loader 2000): 0 at 0, a table to 15, Stirling's series
   above (its next term is under 1e-16 at 16) */
static inline double mk_rvar_stirlerr_(double k)
{
    static const double t[16] = {0, 0.081061466795327261, 0.041340695955409297, 0.027677925684998338,
                                 0.020790672103765093, 0.016644691189821193, 0.013876128823070748, 0.01189670994589177,
                                 0.010411265261972096, 0.0092554621827127329, 0.0083305634333628708,
                                 0.0075736754879518406, 0.0069428401072095299, 0.0064089941880042071,
                                 0.0059513701127588475, 0.0055547335519628011};
    if (k <= 15) return t[(int)k];
    const double k2 = 1 / (k * k);
    return (1.0 / 12 - (1.0 / 360 - (1.0 / 1260 - (1.0 / 1680 - k2 / 1188) * k2) * k2) * k2) / k;
}
/* bd0(x, M) = x log(x / M) + M - x >= 0, x >= 0, M > 0, by its series where x is near M (Loader 2000) */
static inline double mk_rvar_bd0_(double x, double M)
{
    if (fabs(x - M) < 0.1 * (x + M)) {
        const double v = (x - M) / (x + M);
        double s = (x - M) * v, ej = 2 * x * v;
        const double v2 = v * v;
        for (int j = 1; j < 200; j++) {
            ej *= v2;
            const double s1 = s + ej / (2 * j + 1);
            if (s1 == s) return s1;
            s = s1;
        }
        return s;
    }
    return x * log(x / M) + M - x;
}
#define MK_RVAR_HL2PI 0.91893853320467278 /* log(2 pi) / 2 */
/* log P(X = k) for X Poisson(mean), k >= 0 an integer */
static inline double mk_rvar_lpois_(double k, double mean)
{
    if (k == 0) return -mean;
#if defined(MK_MUTATE) && MK_MUTATE == 587
    k += 1; /* planted fault: the density of k + 1 */
#endif
    return -mk_rvar_stirlerr_(k) - mk_rvar_bd0_(k, mean) - 0.5 * log(k) - MK_RVAR_HL2PI;
}
/* log P(X = k) for X Binomial(n, p), q = 1 - p, 0 <= k <= n integers, 0 < p < 1 */
static inline double mk_rvar_lbinom_(double k, double n, double p, double q)
{
    if (k == 0) return n * log1p(-p);
    if (k == n) return n * log(p);
    return mk_rvar_stirlerr_(n) - mk_rvar_stirlerr_(k) - mk_rvar_stirlerr_(n - k) - mk_rvar_bd0_(k, n * p) -
           mk_rvar_bd0_(n - k, n * q) - 0.5 * (2 * MK_RVAR_HL2PI + log(k) + log1p(-k / n));
}

/* inversion from P(0) = f, the next term from the last by a factor r(k) given as the step's numerator times c over k:
   for the Poisson, f exp(-mean), c mean, num(k) 1; for the binomial f q^n, c p / q, num(k) n - k + 1. One word. */
static inline double mk_rvar_invert_(mk_rng *g, double f, double c, double n)
{
    const double u = mk_rng_u53(g);
    double F = f, k = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 589
    if (n < 0) { /* planted fault: the Poisson by Knuth's product of uniforms, exact but a word for each step */
        double prod = u;
        while (prod >= f) prod *= mk_rng_u01(g), k++;
        return k;
    }
#endif
    while (u >= F) {
        k++;
        if (n >= 0 && k > n) return n; /* the binomial's last term: the sum is 1 up to rounding */
#if defined(MK_MUTATE) && MK_MUTATE == 586
        f *= c * (n < 0 ? 1 : n - k + 1) / (k + 1); /* planted fault: the factor of the next term */
#else
        f *= c * (n < 0 ? 1 : n - k + 1) / k;
#endif
        const double F1 = F + f;
        if (F1 == F) return k; /* the sum stopped growing: the rest is under its rounding */
        F = F1;
    }
    return k;
}

/* a Poisson(mean) draw (0 <= mean < 2^53; mean 0 gives 0 and takes one word) */
static inline double mk_rvar_poisson(mk_rng *g, double mean)
{
    if (!(mean >= 0 && mean < 0x1p53)) return NAN;
    if (mean < 10) return mk_rvar_invert_(g, exp(-mean), mean, -1);
    /* PTRS (Hormann 1993), with numpy's constants */
    const double slam = sqrt(mean), b = 0.931 + 2.53 * slam, a = -0.059 + 0.02483 * b;
    const double linva = log(1.1239 + 1.1328 / (b - 3.4)), vr = 0.9277 - 3.6224 / (b - 2);
    for (;;) {
        const double U = mk_rng_u01(g) - 0.5, V = mk_rng_u01(g), us = 0.5 - fabs(U);
        const double k = floor((2 * a / us + b) * U + mean + 0.43); /* a double: us 0 gives inf, rejected below */
        if (us >= 0.07 && V <= vr) return k;
        if (k < 0 || (us < 0.013 && V > us)) continue;
        if (log(V) + linva - log(a / (us * us) + b) <= mk_rvar_lpois_(k, mean)) return k;
    }
}

/* a Binomial(n, p) draw, 0 <= n <= 2^53, 0 <= p <= 1 */
static inline double mk_rvar_binomial(mk_rng *g, int64_t n, double p)
{
    if (n < 0 || n > ((int64_t)1 << 53) || !(p >= 0 && p <= 1)) return NAN;
    if (n == 0 || p == 0) return 0;
    if (p == 1) return (double)n;
    const double N = (double)n, pp = p > 0.5 ? 1 - p : p, q = 1 - pp; /* pp <= 1/2: 1 - p is exact there */
    double k;
    if (N * pp < 10)
        k = mk_rvar_invert_(g, exp(N * log1p(-pp)), pp / q, N);
    else {
        /* BTRS (Hormann 1993), the constants as published */
        const double spq = sqrt(N * pp * q), b = 1.15 + 2.53 * spq, a = -0.0873 + 0.0248 * b + 0.01 * pp;
        const double c = N * pp + 0.5, vr = 0.92 - 4.2 / b, lalpha = log((2.83 + 5.1 / b) * spq);
        const double m = floor((N + 1) * pp), lfm = mk_rvar_lbinom_(m, N, pp, q);
        for (;;) {
            const double U = mk_rng_u01(g) - 0.5, V = mk_rng_u01(g), us = 0.5 - fabs(U);
            k = floor((2 * a / us + b) * U + c);
            if (k < 0 || k > N) continue;
            if (us >= 0.07 && V <= vr) break;
            if (log(V) + lalpha - log(a / (us * us) + b) <= mk_rvar_lbinom_(k, N, pp, q) - lfm) break;
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 588
    return k; /* planted fault: no reflection for p > 1/2 */
#else
    return p > 0.5 ? N - k : k;
#endif
}
#endif
