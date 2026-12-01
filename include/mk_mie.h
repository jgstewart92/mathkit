/* PEC sphere in free space, exp(+i omega t). Separating Maxwell's equations
   gives psi=x*j_n and xi=x*h_n^(2). Zero tangential E sets the electric and
   magnetic scattering coefficients to psi'/xi' and psi/xi in the angular
   sums (G. Mie, 1908, Ann. Phys., doi:10.1002/andp.19083300302, §§16,18).
   Past the turning point the regular radial solution is followed by its
   decreasing ratios; a geometric majorant bounds both angular-series tails.
   No heap allocation. All outputs of a failed call retain their values. */
#ifndef MK_MIE_H
#define MK_MIE_H
#include "mk_rng.h"
#include <complex.h>
#include <float.h>
#include <limits.h>
#include <math.h>

/* psi_n/psi_(n-1), n>x. The unknown last ratio lies in [0,1].
   Backward substitution is monotone on this interval. */
static inline double mk_mie_ratio_(int n, double x)
{
    for (int depth = 1; ; depth *= 2) {
        double lo = 0, hi = 1;
        for (int j = depth - 1; j >= 0; --j) {
            double d = 2.0 * ((double)n + j) + 1.0;
            lo = x / (d - x * lo);
            hi = x / (d - x * hi);
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2380
        return lo;
#endif
        if (hi - lo <= 2.0 * DBL_EPSILON * hi) return lo + 0.5 * (hi - lo);
        if (depth > INT_MAX / 2) return (double)NAN;
    }
}

/* For x<=1, the internal sums are divided by x^3. This retains the
   physical cross section even when a dimensionless dipole underflows. */
static inline int mk_mie_sum_(double x, double theta, double complex *s1, double complex *s2)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2391
    theta = fabs(theta);
#endif
    if (!(x >= 0 && x < INT_MAX - 1.0 && theta >= 0 && theta <= 0x1.921fb54442d18p+1))
        return -1;
    if (x == 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 2381
        return -1;
#else
        *s1 = *s2 = 0;
#endif
        return 0;
    }
    const double mu = cos(theta), sx = sin(x), cx = cos(x);
    const double scale = x <= 1 ? x * x * x : 1.0;
    double pprev = sx, qprev = cx, p, q, xp;
    if (x <= 1) {
        xp = sx / x;
        p = xp / (3.0 - x * mk_mie_ratio_(2, x));
        q = cx + x * sx;
        qprev *= x;
    } else {
        xp = x * pprev;
        p = sx / x - cx;
        q = cx / x + sx;
    }

    double pi_prev = 0, pi = 1, envelope = 0;
    mk_sum sum[4] = {{0, 0}};
    for (int n = 1; n < INT_MAX - 1; ++n) {
        const double order = n, weight = (2.0 * order + 1.0) / (order * (order + 1.0));
        double dp = xp - order * p, dq = x * qprev - order * q;
#if defined(MK_MUTATE) && MK_MUTATE == 2382
        dp = p;
#endif
        const double complex unit = (double complex)I;
        double complex an = dp / (scale * dp + unit * dq);
        double complex bn = p / (scale * p + unit * q);
#if defined(MK_MUTATE) && MK_MUTATE == 2383
        an = conj(an); bn = conj(bn);
#endif
        double tau = order * mu * pi - (order + 1.0) * pi_prev;
#if defined(MK_MUTATE) && MK_MUTATE == 2384
        tau = mu * pi;
#endif
        double complex one = weight * (an * pi + bn * tau);
        double complex two = weight * (an * tau + bn * pi);
        mk_sum_add(&sum[0], creal(one)); mk_sum_add(&sum[1], cimag(one));
        mk_sum_add(&sum[2], creal(two)); mk_sum_add(&sum[3], cimag(two));

        envelope += (2.0 * order + 1.0) * (cabs(an) + cabs(bn));
        if (order >= x && q > 0 && q >= qprev && qprev >= 0) {
            /* Future psi ratios <=x/(2n+3-x), inverse chi growth <=t.
               |pi_m|,|tau_m| <= 3m(m+1)/2. Sum (2m+1) times this tail. */
            double t = x / (2.0 * order + 1.0 - x);
            double g = t * (x / (2.0 * order + 3.0 - x)), rem = 1.0 - g;
            double tail = 1.5 * fabs(p / q) * (g + t * (x / (order + 1.0 - x)))
                        * ((2.0 * order + 3.0) / rem + 2.0 * g / (rem * rem));
#if defined(MK_MUTATE) && MK_MUTATE == 2385
            tail = 0;
#endif
            if (tail <= DBL_EPSILON * envelope) {
                *s1 = mk_sum_value(&sum[0]) + unit * mk_sum_value(&sum[1]);
                *s2 = mk_sum_value(&sum[2]) + unit * mk_sum_value(&sum[3]);
                return isfinite(creal(*s1)) && isfinite(cimag(*s1)) &&
                       isfinite(creal(*s2)) && isfinite(cimag(*s2)) ? 0 : -1;
            }
        }
        double factor = (2.0 * order + 1.0) / x;
        double pnext;
        if (order + 1.0 > x) pnext = p * mk_mie_ratio_(n + 1, x);
        else {
            pnext = factor * p - pprev;
#if defined(MK_MUTATE) && MK_MUTATE == 2386
            pnext += pprev;
#endif
        }
        double qnext = factor * q - qprev;
        /*
           P'_(n+1) = ((2n+1) mu P'_n - (n+1) P'_(n-1))/n.
           At either pole the exact derivative has magnitude (n+1)(n+2)/2.
        */
        double pi_next;
        if (fabs(mu) == 1.0) {
            pi_next = 0.5 * (order + 1.0) * (order + 2.0);
            if (mu < 0 && n % 2) pi_next = -pi_next;
        } else pi_next = ((2.0 * order + 1.0) * mu * pi - (order + 1.0) * pi_prev) / order;
#if defined(MK_MUTATE) && MK_MUTATE == 2387
        pi_next = fabs(pi_next);
#endif
        pi_prev = pi; pi = pi_next;
        xp = x * p;
        pprev = p; p = pnext; qprev = q; q = qnext;
    }
    return -1;
}

/* Dimensionless amplitudes at size parameter x=k*radius. The scattered
   electric field has factor exp(-ikr)/(ikr) times S1 (perpendicular to
   the scattering plane) or S2 (parallel). theta in [0, pi] from forward.
   Returns 0 on success or -1 for an invalid argument or unsupported size. */
static inline int mk_mie_pec_amplitude(double x, double theta, double complex *s1, double complex *s2)
{
    double complex a, b;
    if (!s1 || !s2 || s1 == s2 || mk_mie_sum_(x, theta, &a, &b)) return -1;
    if (x <= 1) {
#if defined(MK_MUTATE) && MK_MUTATE == 2388
        a *= x; b *= x;
#else
        a = ((a * x) * x) * x; b = ((b * x) * x) * x;
#endif
    }
    *s1 = a; *s2 = b;
    return 0;
}

/* Bistatic radar cross sections 4*pi*|S1,2/k|^2 in square metres. k in
   inverse metres, radius in metres; zero size has the static limit zero.
   Outputs must be distinct. Returns -1 also for an overflowing cross section. */
static inline int mk_mie_pec(double k, double radius, double theta, double *perp, double *parallel)
{
    double complex a, b;
    if (!perp || !parallel || perp == parallel || !(k >= 0 && radius >= 0) ||
        !isfinite(k) || !isfinite(radius)) return -1;
    double x = k * radius;
    if (mk_mie_sum_(x, theta, &a, &b)) return -1;
    double length = x <= 1 ? (radius * x) * x : radius / x;
#if defined(MK_MUTATE) && MK_MUTATE == 2392
    if (x <= 1) length = radius * x;
#endif
    double u = cabs(a) * length, v = cabs(b) * length;
    const double root4pi = 0x1.c5bf891b4ef6bp+1; /* correctly rounded sqrt(4*pi) */
#if defined(MK_MUTATE) && MK_MUTATE == 2389
    u *= 0.5 * root4pi; v *= 0.5 * root4pi;
#else
    u *= root4pi; v *= root4pi;
#endif
    u *= u; v *= v;
#if !defined(MK_MUTATE) || MK_MUTATE != 2390
    if (!isfinite(u) || !isfinite(v)) return -1;
#endif
    *perp = u; *parallel = v;
    return 0;
}
#endif
