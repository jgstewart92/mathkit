/* Three systematically refined calculations of one scalar. The spacings and values
   run finest to coarsest. mk_conv3 fits value(h) = limit + C h^order and reports
   the fine-grid absolute Grid Convergence Index: the band is value[0] +/- gci_abs.
   Roache (1994), pp. 407-409, uses a safety factor of 3. Eca and Hoekstra (2014),
   pp. 106, 108-109, discuss a factor of 1.25 for reliable smooth fits. Supply the
   factor explicitly. Three points cannot establish a dominant error term or
   quantify scatter. The band estimates discretization error conditional on that
   term. It has no assigned probability of covering the continuum value.

   MK_CONV_OK publishes all three fields. All other returns leave *out unchanged.
   INVALID: missing pointer, nonfinite input, spacings not positive and strictly
   increasing, or safety < 1. ROUNDING: either consecutive pair of values is
   identical or separated by a single representable step, or the fitted error of
   the fine value is under 16 steps of the finer two values (MADE UP bound):
   their own rounding then moves the fit by as much as the error. OSCILLATING: successive
   changes have opposite signs. DIVERGING: their magnitudes admit no positive
   power for these spacings. RANGE: a representable fit or band width could not
   be obtained. Header only, no allocation or mutable state. */
#ifndef MK_CONV_H
#define MK_CONV_H
#include "mk_root.h"

enum { MK_CONV_INVALID = -1, MK_CONV_OK = 0, MK_CONV_ROUNDING = 1,
       MK_CONV_OSCILLATING = 2, MK_CONV_DIVERGING = 3, MK_CONV_RANGE = 4 };

typedef struct {
    double order, extrapolated, gci_abs;
} mk_conv_out;

/* log((x/y) * 2^shift), including adjacent spacings and ratios beyond DBL_MAX. */
static inline long double mk_conv_logratio_(long double x, long double y, int shift)
{
    int ex, ey;
    const long double mx = frexpl(x, &ex), my = frexpl(y, &ey);
    const int e = ex - ey + shift;
    if (e >= -1 && e <= 1) return log1pl((ldexpl(mx, e) - my) / my);
    return e * logl(2.0L) + logl(mx / my);
}

/* Signed (b-a) in units of 2^e. Even opposite largest doubles can be subtracted. */
static inline long double mk_conv_change_(double a, double b, int *e)
{
    *e = ilogb(fmax(fabs(a), fabs(b)));
    return scalbnl((long double)b, -*e) - scalbnl((long double)a, -*e);
}

/* log(expm1(x)/x), continuous at zero. The next Taylor term below .01 is
   -x^8/9676800, less than 1.1e-23 in absolute value. */
static inline long double mk_conv_logmean_(long double x)
{
    if (fabsl(x) < 0.01L) {
        const long double x2 = x * x;
        return x / 2 + x2 * (1.0L/24 + x2 * (-1.0L/2880 + x2/181440));
    }
    if (x > 1) return x + log1pl(-expl(-x)) - logl(x);
    return logl(expm1l(x) / x);
}

typedef struct { long double a, b, gain; } mk_conv_equation_;

static inline double mk_conv_residual_(double p, void *ctx)
{
    const mk_conv_equation_ *q = (const mk_conv_equation_ *)ctx;
    const long double order = (long double)p;
    return (double)(mk_conv_logmean_(order*q->b) - mk_conv_logmean_(-order*q->a) - q->gain);
}

static inline int mk_conv3(const double h[3], const double value[3], double safety, mk_conv_out *out)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3177
    if (out) out->order = 0; /* planted fault: partial output on refusal */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3176
    const double minimum_safety = 0;
#else
    const double minimum_safety = 1;
#endif
    if (!h || !value || !out || !(safety >= minimum_safety) || !isfinite(safety) ||
        !(0 < h[0] && h[0] < h[1] && h[1] < h[2]) || !isfinite(h[2]) ||
        !isfinite(value[0]) || !isfinite(value[1]) || !isfinite(value[2])) return MK_CONV_INVALID;

    for (int i = 0; i < 2; ++i) {
#if defined(MK_MUTATE) && MK_MUTATE == 3175
        if (value[i] == value[i+1]) return MK_CONV_ROUNDING;
#else
        if (nextafter(value[i], value[i+1]) == value[i+1]) return MK_CONV_ROUNDING;
#endif
    }
    if ((value[1] > value[0]) != (value[2] > value[1])) {
#if defined(MK_MUTATE) && MK_MUTATE == 3173
        return MK_CONV_DIVERGING;
#else
        return MK_CONV_OSCILLATING;
#endif
    }

    int e21, e32;
    const long double d21 = mk_conv_change_(value[0], value[1], &e21);
    const long double d32 = mk_conv_change_(value[1], value[2], &e32);
    mk_conv_equation_ q;
#if defined(MK_MUTATE) && MK_MUTATE == 3178
    q.a = (long double)log(h[1]/h[0]); q.b = (long double)log(h[2]/h[1]); /* planted fault: overflowing ratios */
#else
    q.a = mk_conv_logratio_((long double)h[1], (long double)h[0], 0);
    q.b = mk_conv_logratio_((long double)h[2], (long double)h[1], 0);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3170
    q.b = q.a; /* planted fault: equal refinement ratios assumed */
#endif
    if (!isfinite(q.a) || !isfinite(q.b) || q.a <= 0 || q.b <= 0) return MK_CONV_RANGE;
    /* For p>0, |d32/d21| = expm1(p*b) / (1-exp(-p*a)), increasing from b/a.
       Taking out b/a before the log preserves small orders near this boundary. */
    q.gain = q.a == q.b ? mk_conv_logratio_(fabsl(d32), fabsl(d21), e32-e21)
                         : mk_conv_logratio_(fabsl(d32)*q.a, fabsl(d21)*q.b, e32-e21);
#if defined(MK_MUTATE) && MK_MUTATE == 3174
    if (mk_conv_logratio_(fabsl(d32), fabsl(d21), e32-e21) <= 0) return MK_CONV_DIVERGING;
#else
    if (q.gain <= 0) return MK_CONV_DIVERGING;
#endif
    double order;
    if (q.a == q.b) order = (double)(q.gain / q.a);
    else {
        /* log(expm1(t)/t) >= t/2 for t>0 by Jensen, and <= 0 for t<=0.
           Twice the resulting upper bound keeps the positive root inside the bracket. */
        const double upper = (double)(4*q.gain/q.b);
        mk_root_out root;
        if (mk_root_brent(mk_conv_residual_, &q, 0, upper, 0, &root)) return MK_CONV_RANGE;
        order = root.x;
    }
    if (!(order > 0)) return MK_CONV_RANGE;
    const long double z = (long double)order * q.a;
    int e;
    long double m;
    if (z <= 1) {
        m = d21 / frexpl(expm1l(z), &e);
        e = e21 - e;
    } else {
        /* exp(-z/4) stays representable whenever the final double width can be
           positive, even after multiplying by a largest-double safety factor. */
        const long double part = frexpl(expl(-z/4), &e);
        m = d21 * (part*part) * (part*part) / -expm1l(-z);
        e = e21 + 4*e;
    }
    const double largest = fmax(fabs(value[0]), fabs(value[1]));
    double steps = 16;
#if defined(MK_MUTATE) && MK_MUTATE == 3225
    steps = 0; /* planted fault: a fit of rounding reported as an error */
#endif
    if (fabsl(ldexpl(m, e)) < (long double)steps * ((long double)largest - (long double)nextafter(largest, 0)))
        return MK_CONV_ROUNDING;
    int ef;
    const long double sf = (long double)frexp(safety, &ef);
#if defined(MK_MUTATE) && MK_MUTATE == 3171
    const long double limit = (long double)value[0] + ldexpl(m, e);
#else
    const long double limit = (long double)value[0] - ldexpl(m, e);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3172
    const long double band = ldexpl(fabsl(m)*sf, e+ef) / (long double)safety; /* planted fault: uninflated estimate */
#else
    const long double band = ldexpl(fabsl(m)*sf, e+ef);
#endif
    if (!(fabsl(limit) <= (long double)DBL_MAX && band <= (long double)DBL_MAX && (double)band > 0)) {
#if defined(MK_MUTATE) && MK_MUTATE == 3179
        return MK_CONV_OK; /* planted fault: a result beyond the output range accepted */
#else
        return MK_CONV_RANGE;
#endif
    }
    const mk_conv_out result = {order, (double)limit, (double)band};
    *out = result;
    return MK_CONV_OK;
}
#endif
