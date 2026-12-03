/* mathkit: distribution functions. Doubles; each call has no state and calls no libm function that writes a global
   (libm's lgamma writes signgam), so threads may call them at once. The accuracies below are MEASURED against
   high-precision references (the tests); c is the result's own condition number |x f(x) / F| in its argument.
   mk_lgamma(x)                log Gamma(x), x > 0: Stirling's series from 10 up (Bernoulli numbers to B18), below it the
                               series of log Gamma(2 + e) in zeta(k) - 1 (|e| <= 1/2; DLMF 5.7.3), moved there by
                               Gamma(x + 1) = x Gamma(x). Within 4 eps from 1e-300 to 1e300, the zeros at 1 and 2
                               included (MEASURED 3.43 eps by fuzzing, just under 1.5).
   mk_gamma_p(a, x)            the regularized incomplete gamma P(a, x) = gamma(a, x) / Gamma(a), and Q = 1 - P:
   mk_gamma_q(a, x)            the series for x < a + 1, the continued fraction (DLMF 8.9.2, contracted; modified Lentz)
                               above it; the other one is 1 minus it. The factor x^a e^-x / Gamma(a) is pow(x, a) e^-x /
                               Gamma(a) for a < 10 and sqrt(a / 2 pi) exp(-a (t - 1 - log t) - S(a)), t = x / a, S
                               Stirling's error, from 10 up, so a large a costs no more digits than the problem's own
                               (the plain exp(a log x - x - log Gamma(a)) loses about |a log x| eps; far from x = a the
                               exponent is taken in long double). Within 10 (1 + c) eps (MEASURED 8.18 (1 + c), Q at a 1
                               just under the switch x = a + 1); for a < 1 round the switch at x = 1.5 (x 1 to 2.5),
                               16 (1 + c) (MEASURED 14.5 (1 + c)). Cost O(sqrt(a)) near x = a.
   mk_gamma_p_inv(a, p)        x with P(a, x) = p, and with Q(a, x) = q: the smaller tail solved, from a Wilson-Hilferty or
   mk_gamma_q_inv(a, q)        small-x start, a bracket found by doubling steps in log2 x, then mk_root.h's Brent.
   mk_norm_cdf(x)              Phi(x) = erfc(-x / sqrt 2) / 2, with the rounding of x / sqrt 2 put back below x = -1, where
                               it would cost up to x^2 / 2 eps. Within 2 eps. The upper tail is mk_norm_cdf(-x), exactly.
   mk_norm_quantile(p)         Phi^-1(p): Wichura's AS 241 (PPND16). Within 5 eps (MEASURED 4.1). An upper tail q is
                               -mk_norm_quantile(q), exactly (pass q, not 1 - q, when q is small).
   mk_chi2_cdf(x, k)           chi-square with k > 0 degrees of freedom (not only whole numbers): P(k/2, x/2), the upper
   mk_chi2_upper(x, k)         tail Q(k/2, x/2) (both within P's and Q's bound), and the quantiles of either tail (within
   mk_chi2_quantile(p, k)      8 eps for k 1 to 1e5, tails down to 1e-100; MEASURED 7.5).
   mk_chi2_quantile_upper(q, k)
   mk_t_cdf(t, nu)             Student's t with nu > 0 degrees of freedom: the tail is I_x(nu/2, 1/2) / 2, x = nu / (nu +
   mk_t_quantile(p, nu)        t^2), by the incomplete beta's continued fraction (DLMF 8.17.22) below x = (a + 1) / (a +
                               b + 2), else 1 - I_{1-x}(1/2, nu/2) with 1 - x formed as t^2 / (nu + t^2); nu INFINITY is
                               the normal. Within 8 (1 + c) + 24 eps to nu 100, up to 2.5 times that where the two
                               fractions meet (MEASURED 2.03 times at nu 19.2, t -1.65); past nu 100, where they meet (|t|
                               about 1.5 to 10), both cancel and lose up to about 4 (nu + t^2) / t^2 eps (MEASURED 3.3
                               times at nu 53,800; 2.5 at nu 1e6). The upper tail is mk_t_cdf(-t, nu) and
                               -mk_t_quantile(q, nu), exactly. The quantile solves the smaller tail by Brent from a
                               Cornish-Fisher or power-law start, and above a tail of 1/4 the part between it and 1/2
                               (within 25 eps for nu 1 to 100, MEASURED 22; under nu 1 and past 100 the cdf's loss over
                               c, 100 eps at nu 886; nu under 1 near p = 1/2 only to about 1e-5, MEASURED 3.7e-6 at nu
                               1.1e-9).
   Every call gives NaN for a NaN argument, a or k or nu not above 0, a or nu/2 past 2^40 (the series and fractions take
   O(sqrt(a)) steps; there is no uniform asymptotic expansion), x below 0 in mk_gamma_p and mk_gamma_q, or a probability
   outside [0, 1]. Probabilities 0 and 1 give the ends: 0 or INFINITY for x, -INFINITY or INFINITY for t and the normal;
   a quantile below the least double is 0. mk_chi2_cdf and mk_chi2_upper take x below 0 as 0. Header only, C23; uses
   mk_root.h. */
#ifndef MK_DIST_H
#define MK_DIST_H
#include "mk_root.h"
#include <float.h>
#include <math.h>

#define MK_DIST_AMAX 0x1p40 /* the largest a (and nu / 2) taken */

/* S(x) = log Gamma(x) - ((x - 1/2) log x - x + log(2 pi) / 2), x >= 10: B_2k / (2k (2k - 1) x^(2k - 1)), k = 1 .. 9 */
static inline double mk_stirlerr_(double x)
{
    const double y = 1 / (x * x);
#if defined(MK_MUTATE) && MK_MUTATE == 559
    return 1.0 / 12 / x; /* planted fault: the first term only */
#endif
    return (1.0 / 12 + y * (-1.0 / 360 + y * (1.0 / 1260 + y * (-1.0 / 1680 + y * (1.0 / 1188 + y * (-691.0 / 360360 +
            y * (1.0 / 156 + y * (-3617.0 / 122400 + y * (43867.0 / 244188))))))))) / x;
}

/* log Gamma(2 + e), |e| <= 1/2: e (1 - gamma) + sum_k (-1)^k (zeta(k) - 1) e^k / k, k = 2 .. 27 (DLMF 5.7.3 with
   log(1 + e) taken out); terms under 2e-18 past k 27 */
static inline double mk_lgamma2_(double e)
{
    static const double c[26] = {
        3.224670334241132182362e-01, -6.735230105319809513325e-02, 2.058080842778454787900e-02, -7.385551028673985266273e-03,
        2.890510330741523285753e-03, -1.192753911703260977114e-03, 5.096695247430424223357e-04, -2.231547584535793797614e-04,
        9.945751278180853371460e-05, -4.492623673813314170021e-05, 2.050721277567069155317e-05, -9.439488275268395903987e-06,
        4.374866789907487804182e-06, -2.039215753801366236782e-06, 9.551412130407419832857e-07, -4.492469198764566043294e-07,
        2.120718480555466586923e-07, -1.004322482396809960872e-07, 4.769810169363980565760e-08, -2.271109460894316491032e-08,
        1.083865921489695409107e-08, -5.183475041970046655121e-09, 2.483674543802478317185e-09, -1.192140140586091207443e-09,
        5.731367241678862013330e-10, -2.759522885124233145178e-10};
    double s = c[25];
    for (int k = 24; k >= 0; k--) s = s * e + c[k];
#if defined(MK_MUTATE) && MK_MUTATE == 558
    return e * (0.42278433509846713939 - e * s); /* planted fault: the zeta terms' signs flipped */
#endif
    return e * (0.42278433509846713939 + e * s); /* 1 - Euler's gamma */
}

static inline double mk_lgamma(double x);
static inline double mk_norm_quantile(double p);

/* log Gamma(1 + a) for 0 <= a, without forming 1 + a */
static inline double mk_lgamma1p_(double a)
{
    if (a < 0.5) return mk_lgamma2_(a) - log1p(a);
    if (a <= 1.5) return mk_lgamma2_(a - 1);
    return log(a) + mk_lgamma(a);
}

static inline double mk_lgamma(double x)
{
    if (isnan(x) || !(x > 0)) return (double)NAN;
    if (x == (double)INFINITY) return (double)INFINITY;
    if (x >= 10) return (x - 0.5) * log(x) - x + 0.91893853320467274178 + mk_stirlerr_(x);
    if (x < 0.5) return mk_lgamma2_(x) - log1p(x) - log(x);
    if (x < 1.5) return mk_lgamma2_(x - 1) - log1p(x - 1);
    double p = 1; /* x - j is exact: x and j share x's grid */
    while (x >= 2.5) x -= 1, p *= x;
    return log(p) + mk_lgamma2_(x - 2);
}

/* y - log(1 + y), y > -1, without the cancellation near 0: s = y / (2 + y), y - log1p(y) = s y - 2 (s^3 / 3 + s^5 / 5 +
   ...), |s| <= 1/3 for |y| <= 1/2 */
static inline double mk_log1pmx_(double y)
{
    if (fabs(y) > 0.5) return y - log1p(y);
    const double s = y / (2 + y), s2 = s * s;
    double t = 0, sk = 1;
    for (int k = 1; k < 40; k++) {
        sk *= s2;
        const double u = sk / (2 * k + 1);
        t += u;
        if (u < 0x1p-60 * t) break;
    }
    return s * y - 2 * s * t;
}

/* x^a e^-x / Gamma(a) for a >= 10, x > 0: t - 1 - log t, t = x / a, by the series in (x - a) / a near t = 1 and as
   written away from it (where (x - a) / a would carry x - a's rounding into log1p near y = -1) */
static inline double mk_gamma_pre_big_(double a, double x)
{
    const double y = (x - a) / a;
    if (fabs(y) <= 0.5) return sqrt(a / 6.28318530717958647693) * exp(-a * mk_log1pmx_(y) - mk_stirlerr_(a));
    /* away from t = 1, a (t - 1 - log t) reaches about 745 while the factor is still a normal double, and its rounding in
       double went whole into exp (P 347 eps off at a 10, x 4e-17): taken in long double, under 745 2^-64 with x86-64's
       64-bit significand */
    const long double t = (long double)x / (long double)a, D = (t - 1) - logl(t);
    return sqrt(a / 6.28318530717958647693) * (double)expl(-(long double)a * D - (long double)mk_stirlerr_(a));
}

/* P (lower 1) or Q (lower 0) */
static inline double mk_gamma_pq_(double a, double x, int lower)
{
    if (isnan(a) || isnan(x) || !(a > 0) || a > MK_DIST_AMAX || x < 0) return (double)NAN;
    if (x == 0) return lower ? 0 : 1;
    if (x == (double)INFINITY) return lower ? 1 : 0;
#if defined(MK_MUTATE) && MK_MUTATE == 560
    if (1) { /* planted fault: the series everywhere */
#else
    if (x < (a < 1 ? 1.5 : a + 1)) { /* the series: P = x^a e^-x / Gamma(a + 1) sum_n x^n / ((a + 1) .. (a + n)) */
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 560)
        if (a < 1 && !lower) { /* Q for a < 1, x < 1.5, where 1 - P would cancel: 1 - x^a / Gamma(a + 1) - a x^a /
                                  Gamma(a + 1) sum_n (-x)^n / (n! (a + n)), two positive parts below x = e^-gamma =
                                  0.56; above it they cancel, about 20 times at x 1.5 */
            const double u = a * log(x) - mk_lgamma1p_(a);
            double t = 1, s = 0;
            for (double n = 1; n < 100; n++) {
                t *= -x / n;
                const double v = t / (a + n);
                s += v;
                if (fabs(v) < 0x1p-54 * fabs(s)) break;
            }
            return -expm1(u) - a * exp(u) * s;
        }
#endif
        double term = 1, sum = 1;
        for (double n = 1;; n++) {
            term *= x / (a + n), sum += term;
#if defined(MK_MUTATE) && MK_MUTATE == 562
            if (term < 1e-8 * sum || !(sum < (double)INFINITY)) break; /* planted fault: stopped at 1e-8 */
#else
            if (term < 0x1p-54 * sum || !(sum < (double)INFINITY)) break;
#endif
        }
        double pre;
#if defined(MK_MUTATE) && MK_MUTATE == 561
        pre = exp(a * log(x) - x - mk_lgamma1p_(a)); /* planted fault: the plain factor at every a */
#else
        if (a >= 10) pre = mk_gamma_pre_big_(a, x) / a;
        else pre = pow(x, a) * exp(-x) * exp(-mk_lgamma1p_(a)); /* x < 11: each factor to an ulp or two */
#endif
        const double P = pre * sum;
        return lower ? (P < 1 ? P : 1) : 1 - P; /* P within an ulp or two of 1 (a tiny) can round past it */
    }
    /* Q = x^a e^-x / Gamma(a) / (x + 1 - a - 1 (1 - a) / (x + 3 - a - 2 (2 - a) / (x + 5 - a - ...))) */
    const double tiny = 0x1p-1000;
    double b = x + 1 - a, c = 1 / tiny, d = 1 / b, h = d;
    for (double i = 1; i < 1e9; i++) {
        const double an = -i * (i - a);
        b += 2;
        d = an * d + b;
        if (fabs(d) < tiny) d = tiny;
        c = b + an / c;
        if (fabs(c) < tiny) c = tiny;
        d = 1 / d;
        const double del = d * c;
        h *= del;
        if (fabs(del - 1) <= 0x1p-52) break; /* within an ulp of 1 */
    }
    double pre;
#if defined(MK_MUTATE) && MK_MUTATE == 561
    pre = exp(a * log(x) - x - mk_lgamma(a));
#else
    if (a >= 10) pre = mk_gamma_pre_big_(a, x);
    else pre = x < 700 ? pow(x, a) * exp(-x) * exp(-mk_lgamma(a)) : exp(a * log(x) - x - mk_lgamma(a));
#endif
    const double Q = pre * h;
    return lower ? 1 - Q : Q;
}
static inline double mk_gamma_p(double a, double x) { return mk_gamma_pq_(a, x, 1); }
static inline double mk_gamma_q(double a, double x) { return mk_gamma_pq_(a, x, 0); }

/* the quantile solve shared by the gamma and t inverses: g(x) = T(x) - t, T monotone, x > 0 */
typedef struct {
    double a, t;
    int which; /* 0: P(a, x), 1: Q(a, x), 2: Student's tail I_y(a, 1/2) / 2 at y = 2a / (2a + x^2), 3: P(0 < T < x) */
} mk_dist_q_;
static inline double mk_t_tail_(double s, double nu);
static inline double mk_t_mid_(double s, double nu);
static inline double mk_dist_qf_(double x, void *ctx)
{
    const mk_dist_q_ *q = ctx;
#if defined(MK_MUTATE) && MK_MUTATE == 569
    if (q->which < 2) return mk_gamma_pq_(q->a, x, 1) - q->t; /* planted fault: the lower tail for both */
#endif
    if (q->which < 2) return mk_gamma_pq_(q->a, x, q->which == 0) - q->t;
    if (q->which == 3) return mk_t_mid_(x, 2 * q->a) - q->t;
    return mk_t_tail_(x, 2 * q->a) - q->t;
}
static inline double mk_dist_qu_(double u, void *ctx) { return mk_dist_qf_(exp2(u), ctx); }

/* the root of g in x > 0 from the start x0, rising (g increasing) or falling */
static inline double mk_dist_solve_(mk_dist_q_ *q, double x0, int rising)
{
    if (!(x0 >= DBL_MIN)) x0 = DBL_MIN;
    if (x0 > DBL_MAX / 4) x0 = DBL_MAX / 4;
    const double u0 = log2(x0);
    x0 = exp2(u0); /* the point the bracket search starts from, so the direction is judged where it starts */
    const double g0 = mk_dist_qf_(x0, q);
    if (isnan(g0)) return (double)NAN;
    if (g0 == 0) return x0;
    const int up = (g0 < 0) == (rising != 0); /* the root above x0 */
    mk_root_opts o;
    mk_root_defaults(&o);
    o.maxit = 64; /* doublings in log2 x: from 1/2 to 2^63, far past the double range */
    mk_root_out r;
    const int e = mk_root_expand(mk_dist_qu_, q, u0, up ? u0 + 0.5 : u0 - 0.5, &o, &r);
    if (e != 0) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 748
    if (0) { /* planted fault: no narrowing in log2 x */
#else
    if (r.hi - r.lo > 1) { /* more than a factor 2 to cross: narrowed in log2 x first, or Brent in x runs out of steps
                              (a 5.5e-4: 200 steps over [2^-1024, 2^-512] ended at 4e-225 for 3e-253) */
#endif
        mk_root_opts ou;
        mk_root_defaults(&ou);
        ou.xtol = 1;
        if (mk_root_brent(mk_dist_qu_, q, r.lo, r.hi, &ou, &r) < 0) return (double)NAN;
    }
    double lo = exp2(r.lo), hi = exp2(r.hi);
    if (lo == hi) return lo;
    const int lo0 = lo == 0, hinf = hi == (double)INFINITY;
    if (lo0) lo = DBL_TRUE_MIN; /* the sign changed between 0 and a subnormal, or below the least double */
    if (hinf) hi = DBL_MAX;     /* between the largest double and infinity, or past it */
    mk_root_defaults(&o);
    o.rtol = 0x1p-60; /* to two adjacent doubles: Brent's own 2 tol = 4 eps was most of the quantiles' error */
    if (mk_root_brent(mk_dist_qf_, q, lo, hi, &o, &r) < 0) return lo0 ? 0 : hinf ? (double)INFINITY : (double)NAN;
    return r.x;
}

/* x with P(a, x) = t (upper 0) or Q(a, x) = t (upper 1) */
static inline double mk_gamma_inv_(double a, double t, int upper)
{
    if (isnan(a) || isnan(t) || !(a > 0) || a > MK_DIST_AMAX || t < 0 || t > 1) return (double)NAN;
    if (t > 0.5) t = 1 - t, upper = !upper; /* exact: t in [1/2, 1] */
    if (t == 0) return upper ? (double)INFINITY : 0;
    double z = mk_norm_quantile(t);
    if (upper) z = -z;
    const double w = 1 - 1 / (9 * a) + z / (3 * sqrt(a)); /* Wilson and Hilferty 1931 */
    double x0 = w > 0 ? a * w * w * w : 0;
    if (!upper) { /* P is under x^a / Gamma(a + 1), so the root is above that bound's */
        const double xs = exp((log(t) + mk_lgamma1p_(a)) / a);
        if (!(x0 > xs)) x0 = xs;
    } else if (!(x0 > 0)) x0 = a + 1;
    mk_dist_q_ q = {a, t, upper};
    return mk_dist_solve_(&q, x0, !upper);
}
static inline double mk_gamma_p_inv(double a, double p) { return mk_gamma_inv_(a, p, 0); }
static inline double mk_gamma_q_inv(double a, double q) { return mk_gamma_inv_(a, q, 1); }

/* Phi(x) */
static inline double mk_norm_cdf(double x)
{
    const double z = -x * 0.70710678118654757274; /* rounded 1/sqrt 2 */
    const double P = 0.5 * erfc(z);
#if !(defined(MK_MUTATE) && MK_MUTATE == 563) /* planted fault: the rounding of z left in */
    if (z > 0.70710678118654757274 && z < 27.3) {
        /* z's rounding dz = -x / sqrt 2 - z, from the split 1/sqrt 2 = hi + lo; erfc(z + dz) = erfc(z) e^(-dz (2 z +
           1 / z)) to O(dz / z^3) */
        const double dz = fma(-x, 0.70710678118654757274, -z) + -x * -4.833646656726456518594e-17;
        return P * (1 - dz * (2 * z + 1 / z));
    }
#endif
    return P;
}

/* Phi^-1(p): Wichura 1988, AS 241 PPND16 */
static inline double mk_norm_quantile(double p)
{
    if (isnan(p) || p < 0 || p > 1) return (double)NAN;
    if (p == 0) return (double)-INFINITY;
    if (p == 1) return (double)INFINITY;
    const double q = p - 0.5;
    if (fabs(q) <= 0.425) {
#if defined(MK_MUTATE) && MK_MUTATE == 564
        const double r = 0.18 - q * q; /* planted fault: 0.18 for 0.425^2 */
#else
        const double r = 0.180625 - q * q;
#endif
        return q * (((((((2.5090809287301226727e3 * r + 3.3430575583588128105e4) * r + 6.7265770927008700853e4) * r +
                        4.5921953931549871457e4) * r + 1.3731693765509461125e4) * r + 1.9715909503065514427e3) * r +
                     1.3314166789178437745e2) * r + 3.3871328727963666080e0) /
               (((((((5.2264952788528545610e3 * r + 2.8729085735721942674e4) * r + 3.9307895800092710610e4) * r +
                    2.1213794301586595867e4) * r + 5.3941960214247511077e3) * r + 6.8718700749205790830e2) * r +
                 4.2313330701600911252e1) * r + 1);
    }
    double r = sqrt(-log(q < 0 ? p : 1 - p)), x;
#if defined(MK_MUTATE) && MK_MUTATE == 565
    if (1) { /* planted fault: the middle form in the far tail too */
#else
    if (r <= 5) {
#endif
        r -= 1.6;
        x = (((((((7.74545014278341407640e-4 * r + 2.27238449892691845833e-2) * r + 2.41780725177450611770e-1) * r +
                 1.27045825245236838258e0) * r + 3.64784832476320460504e0) * r + 5.76949722146069140550e0) * r +
              4.63033784615654529590e0) * r + 1.42343711074968357734e0) /
            (((((((1.05075007164441684324e-9 * r + 5.47593808499534494600e-4) * r + 1.51986665636164571966e-2) * r +
                 1.48103976427480074590e-1) * r + 6.89767334985100004550e-1) * r + 1.67638483018380384940e0) * r +
              2.05319162663775882187e0) * r + 1);
    } else {
        r -= 5;
        x = (((((((2.01033439929228813265e-7 * r + 2.71155556874348757815e-5) * r + 1.24266094738807843860e-3) * r +
                 2.65321895265761230930e-2) * r + 2.96560571828504891230e-1) * r + 1.78482653991729133580e0) * r +
              5.46378491116411436990e0) * r + 6.65790464350110377720e0) /
            (((((((2.04426310338993978564e-15 * r + 1.42151175831644588870e-7) * r + 1.84631831751005468180e-5) * r +
                 7.86869131145613259100e-4) * r + 1.48753612908506148525e-2) * r + 1.36929880922735805310e-1) * r +
              5.99832206555887937690e-1) * r + 1);
    }
    return q < 0 ? -x : x;
}

/* k = DBL_TRUE_MIN: Q(k/2, x/2) = (k/2) E1(x/2) to double precision. Keep k whole until the last product. */
static inline double mk_chi2_tiny_q_(double x, double k)
{
    if (x <= 0) return 1;
    if (x >= 2) return 0;
    const double z = x * 0.5;
    double term = 1, sum = 0;
    for (int n = 1; n < 100; n++) {
        term *= -z / n;
        double v = term / n;
        sum += v;
        if (fabs(v) <= DBL_EPSILON * fabs(sum)) break;
    }
    return k * (0.5 * (-0.57721566490153286061 - log(x) + 0.69314718055994530942 - sum));
}
static inline double mk_chi2_cdf(double x, double k)
{
    if (isnan(x) || isnan(k)) return (double)NAN;
    if (k > 0 && 0.5 * k == 0) return x <= 0 ? 0 : 1;
#if defined(MK_MUTATE) && MK_MUTATE == 566
    return mk_gamma_p(0.5 * k, x < 0 ? 0 : x); /* planted fault: x not halved */
#endif
    return mk_gamma_p(0.5 * k, x < 0 ? 0 : 0.5 * x);
}
static inline double mk_chi2_upper(double x, double k)
{
    if (isnan(x)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 1051
    ; /* planted fault 1051: k / 2 rounded to 0 passed on */
#else
    if (k > 0 && 0.5 * k == 0) return mk_chi2_tiny_q_(x, k);
#endif
    return mk_gamma_q(0.5 * k, x < 0 ? 0 : 0.5 * x);
}
static inline double mk_chi2_quantile(double p, double k)
{
    if (k > 0 && 0.5 * k == 0) return p >= 0 && p <= 1 ? (p == 1 ? (double)INFINITY : 0) : (double)NAN;
    return 2 * mk_gamma_inv_(0.5 * k, p, 0);
}
static inline double mk_chi2_quantile_upper(double q, double k)
{
    if (k > 0 && 0.5 * k == 0) {
        if (!(q >= 0 && q <= 1)) return (double)NAN;
        if (q == 0) return (double)INFINITY;
        if (q > 1024 * k) return 0;
        return 2 * mk_gamma_inv_(DBL_MIN, (q / k) * (2 * DBL_MIN), 1);
    }
    return 2 * mk_gamma_inv_(0.5 * k, q, 1);
}

/* log B(a, b) without the cancellation of three large log Gammas: Stirling's form for the large ones */
static inline double mk_lbeta_(double a, double b)
{
    if (a < b) { const double t = a; a = b, b = t; } /* a >= b */
#if !(defined(MK_MUTATE) && MK_MUTATE == 568) /* planted fault: three log Gammas at every size */
    const double s = a + b;
    if (b >= 10)
        return 0.91893853320467274178 - 0.5 * log(s) + (a - 0.5) * log1p(-b / s) + (b - 0.5) * log(b / s) + mk_stirlerr_(a) +
               mk_stirlerr_(b) - mk_stirlerr_(s);
    if (a >= 10) return mk_lgamma(b) + (a - 0.5) * log1p(-b / s) - b * log(s) + b + mk_stirlerr_(a) - mk_stirlerr_(s);
#endif
    return mk_lgamma(a) + mk_lgamma(b) - mk_lgamma(a + b);
}

/* I_x(a, b) by the continued fraction (DLMF 8.17.22, modified Lentz), y = 1 - x given apart; for x < (a + 1) / (a + b
   + 2), where it converges fast */
static inline double mk_beta_cf_(double a, double b, double x, double y)
{
    const double lx = x < 0.5 ? log(x) : log1p(-y), ly = y < 0.5 ? log(y) : log1p(-x), lb = mk_lbeta_(a, b);
    /* x^a y^b / B: pow where the base is as given (exp(a log x) loses |a log x| eps), exp(a log1p) where it is 1 minus
       the other; the plain exp of the sum where a factor is past the normal range (-lb < 15 always) */
    const double fx = x < 0.5 ? pow(x, a) : exp(a * lx), fy = y < 0.5 ? pow(y, b) : exp(b * ly);
    /* the plain exp in long double: in double it lost |a log x| eps (the t tail 464 eps off at nu 15, t 1.1e21) */
    const long double lxl = x < 0.5 ? logl((long double)x) : log1pl(-(long double)y), lyl = y < 0.5 ? logl((long double)y) : log1pl(-(long double)x);
    const double pre = fx > 0x1p-1000 && fy > 0x1p-1000 ? fx * fy * exp(-lb) / a : (double)(expl((long double)a * lxl + (long double)b * lyl - (long double)lb) / (long double)a);
    if (pre == 0) return 0;
    const double tiny = 0x1p-1000;
    double c = 1, d = 1 - (a + b) * x / (a + 1);
    if (fabs(d) < tiny) d = tiny;
    d = 1 / d;
    double h = d;
    for (double m = 1; m < 1e9; m++) {
        double num = m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)); /* the even step */
        d = 1 + num * d, c = 1 + num / c;
        if (fabs(d) < tiny) d = tiny;
        if (fabs(c) < tiny) c = tiny;
        d = 1 / d, h *= d * c;
        num = -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1)); /* the odd step */
        d = 1 + num * d, c = 1 + num / c;
        if (fabs(d) < tiny) d = tiny;
        if (fabs(c) < tiny) c = tiny;
        d = 1 / d;
        const double del = d * c;
        h *= del;
        if (fabs(del - 1) <= 0x1p-52) break; /* within an ulp of 1 */
    }
    return pre * h;
}

/* P(T > s) for s >= 0 */
static inline double mk_t_tail_(double s, double nu)
{
    if (s == 0) return 0.5;
    if (s == (double)INFINITY) return 0;
    const double a = 0.5 * nu;
    if (s >= 0x1p500) /* nu <= 2^41: x = nu / s^2 and y = 1 to rounding, the fraction 1 */
        return 0.5 * pow(sqrt(nu) / s, nu) * exp(-mk_lbeta_(a, 0.5)) / a;
    const double s2 = s * s, n = nu + s2, x = nu / n, y = s2 / n; /* x = nu / (nu + s^2), y = 1 - x */
    /* each fraction where it converges fast; near the switch, for large nu, either loses up to about 1 / y eps */
    if (x < (a + 1) / (a + 2.5)) return 0.5 * mk_beta_cf_(a, 0.5, x, y);
    return 0.5 - 0.5 * mk_beta_cf_(0.5, a, y, x);
}

/* P(0 < T < s) for s >= 0, by the fraction that does not cancel near s = 0 */
static inline double mk_t_mid_(double s, double nu)
{
    if (s == 0) return 0;
    if (s >= 0x1p500) return 0.5 - mk_t_tail_(s, nu);
    const double a = 0.5 * nu, s2 = s * s, n = nu + s2, x = nu / n, y = s2 / n;
    if (x < (a + 1) / (a + 2.5)) return 0.5 - 0.5 * mk_beta_cf_(a, 0.5, x, y);
    return 0.5 * mk_beta_cf_(0.5, a, y, x);
}

static inline double mk_t_cdf(double t, double nu)
{
    if (isnan(t) || isnan(nu) || !(nu > 0) || (nu > 2 * MK_DIST_AMAX && nu != (double)INFINITY)) return (double)NAN;
    if (nu == (double)INFINITY) return mk_norm_cdf(t);
    const double s = fabs(t), tail = mk_t_tail_(s, nu);
#if defined(MK_MUTATE) && MK_MUTATE == 567
    return tail; /* planted fault: the lower tail on both sides */
#endif
    return t < 0 ? tail : 1 - tail;
}

static inline double mk_t_quantile(double p, double nu)
{
    if (isnan(p) || isnan(nu) || !(nu > 0) || (nu > 2 * MK_DIST_AMAX && nu != (double)INFINITY) || p < 0 || p > 1) return (double)NAN;
    if (nu == (double)INFINITY) return mk_norm_quantile(p);
    if (p == 0.5) return 0;
    const int hi = p > 0.5;
    const double t = hi ? 1 - p : p; /* the smaller tail, exact */
    if (t == 0) return hi ? (double)INFINITY : (double)-INFINITY;
    const double z = -mk_norm_quantile(t), z2 = z * z;
    /* Cornish-Fisher in 1 / nu (Abramowitz and Stegun 26.7.5, three terms), and the power law of the far tail */
    double s0 = z * (1 + (z2 + 1) / (4 * nu) + ((5 * z2 + 16) * z2 + 3) / (96 * nu * nu));
    const double sp = sqrt(nu) * exp(-(log(t) + log(nu) + mk_lbeta_(0.5 * nu, 0.5)) / nu);
    if (!(s0 > sp) && isfinite(sp)) s0 = sp;
    mk_dist_q_ q = {0.5 * nu, t, 2};
#if defined(MK_MUTATE) && MK_MUTATE == 749
    (void)0; /* planted fault: the tail solved near 1/2 as well */
#else
    if (t > 0.25) q.which = 3, q.t = 0.5 - t; /* near the middle the tail is 1/2 less a small part: solved on that part (exact),
                                               not on the tail (only within 2^-54 of 1/2: 428 eps at p 0.4999, nu 5) */
#endif
    const double s = mk_dist_solve_(&q, s0, q.which == 3);
    return hi ? s : -s;
}
#endif
