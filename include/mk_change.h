/* mathkit: changes in level, slope and spread. A chart compares disjoint blocks of m >= 3 valid readings
   with a supplied healthy line and Gaussian marginal standard deviation. Times are seconds, strictly increasing.
   Set tau to zero for independent errors or to the positive time constant of a stationary Gaussian process with
   correlation exp(-|dt|/tau). Missing values (NaN) advance the clock without entering the block. Sampling and
   missingness must be independent of the noise. Estimates from calibration data give approximate probabilities.

   Within a block, whiten both the readings and the two design columns (1, time since block start). Two Givens
   rotations per reading project its standardized residual onto the constant column, the slope orthogonal to it,
   and the remaining m-2 dimensions. Under the healthy model these projections give independent standard normal,
   standard normal and chi-square(m-2) statistics. The spread test takes either tail. Multiplying each two-sided
   probability by three bounds the chance of any alarm as extreme at this block. The expected number of alarms
   per completed block is alpha (apart from floating-point tails): at B blocks/day expect B*alpha alarms/day.
   With correlated errors the first observation of each block uses its marginal law. Successive block results
   can then be dependent. Probabilities are per block, never a lifetime probability or the chance a sensor failed.

   mk_change_init returns 0 on success. Push returns the number of alarms in out[3], one per crossing test, at
   the last observation of a complete block. first and time delimit the evidence, not an inferred change instant.
   Both calls return -1 on invalid arguments or unrepresentable arithmetic, with state and output untouched.
   Keep state and outputs disjoint. No allocations or thread-dependent operations. */
#ifndef MK_CHANGE_H
#define MK_CHANGE_H
#include "mk_change_batch.h"
#include "mk_change_sensor.h"

typedef enum { MK_CHANGE_CHART_LEVEL, MK_CHANGE_CHART_SLOPE, MK_CHANGE_CHART_SPREAD } mk_change_chart_test;
typedef struct {
    int block;
    double origin, center, slope; /* healthy mean = center + slope * (time - origin) */
    double sigma, tau, alpha;    /* marginal standard deviation; correlation time; expected alarms per block */
} mk_change_params;
typedef struct {
    mk_change_chart_test test;
    int observations;
    double first, time, statistic, p; /* adjusted per-block probability bound, floored at 6*DBL_MIN */
} mk_change_alarm;
typedef struct {
    mk_change_params p;
    int count, seen;
    double clock, first, prev_t, prev_z;
    double r00, r01, r11, level, trend, residual_norm;
} mk_change_chart;

/* Gaussian marginal scale for a separate set of healthy residuals: MAD / Phi^-1(3/4).
   w holds 2*n scratch doubles disjoint from x. Skip NaNs. Zero means the scale is unresolved.
   No valid residual, infinity, invalid storage or unrepresentable scale returns NaN. */
static inline double mk_change_scale(const double *x, long n, double *w)
{
    if (!x || !w || x == w || n <= 0 || (uintmax_t)n > PTRDIFF_MAX / (2 * sizeof *w)) return (double)NAN;
    long m = 0;
    for (long i = 0; i < n; i++) {
        if (isinf(x[i])) return (double)NAN;
        if (!isnan(x[i])) w[m++] = x[i];
    }
    double mad = mk_mad(w, m, w + n);
#if defined(MK_MUTATE) && MK_MUTATE == 3180
    return mad; /* planted fault: raw MAD reported as Gaussian standard deviation */
#else
    double sigma = mad / mk_norm_quantile(0.75);
    return isfinite(sigma) ? sigma : (double)NAN;
#endif
}

static inline int mk_change_init(mk_change_chart *s, const mk_change_params *p)
{
    if (!s || !p || p->block < 3 || !isfinite(p->origin) || !isfinite(p->center) || !isfinite(p->slope) ||
        !(p->sigma > 0 && isfinite(p->sigma)) || !(p->tau >= 0 && isfinite(p->tau)) ||
        !(p->alpha > 0 && p->alpha < 1)) return -1;
    *s = (mk_change_chart){.p = *p};
    return 0;
}

static inline int mk_change_push(mk_change_chart *s, double time, double x, mk_change_alarm out[3])
{
    if (!s || !out || !isfinite(time) || isinf(x) || (s->seen && time <= s->clock)) {
#if defined(MK_MUTATE) && MK_MUTATE == 3181
        if (s) s->count = 0; /* planted fault: rejected row discards an open block */
#endif
        return -1;
    }
    mk_change_chart d = *s;
    d.seen = 1;
    d.clock = time;
    if (isnan(x)) {
#if defined(MK_MUTATE) && MK_MUTATE == 3182
        x = 0.0; /* planted fault: a missing measurement is a measured zero */
#else
        *s = d;
        return 0;
#endif
    }
    if (d.count == 0) {
        d.first = time;
        d.r00 = d.r01 = d.r11 = d.level = d.trend = d.residual_norm = 0;
    }
    long double residual = (long double)x - (long double)d.p.center;
    if (d.p.slope != 0) residual -= (long double)d.p.slope * ((long double)time - (long double)d.p.origin);
    const double z = (double)(residual / (long double)d.p.sigma);
    const long double offset = (long double)time - (long double)d.first;
    double a = 1, b = (double)offset, y = z;
    if (d.p.tau > 0 && d.count) {
        const long double lag = (long double)time - (long double)d.prev_t;
        const long double u = lag / (long double)d.p.tau;
        const long double rho = expl(-u), loss = -expm1l(-u);
        const long double sd = sqrtl(loss * (1 + rho));
        if (!(sd > 0)) return -1;
        a = (double)(loss / sd);
        b = (double)((loss * offset + rho * lag) / sd);
        const long double previous = (long double)d.prev_z;
        long double innovation = rho < 0.5L ? (long double)z - rho * previous : ((long double)z - previous) + loss * previous;
        y = (double)(innovation / sd);
#if defined(MK_MUTATE) && MK_MUTATE == 3183
        a = 1, b = (double)offset, y = z; /* planted fault: treat correlated samples as independent */
#endif
    }
    if (!isfinite(a) || !isfinite(b) || !isfinite(y) || !isfinite(z)) return -1;
    double c, sn;
    d.r00 = mk_svd_givens_(d.r00, a, &c, &sn);
    const double b1 = -sn * d.r01 + c * b, y1 = -sn * d.level + c * y;
    d.r01 = c * d.r01 + sn * b;
    d.level = c * d.level + sn * y;
    d.r11 = mk_svd_givens_(d.r11, b1, &c, &sn);
    const double rem = -sn * d.trend + c * y1;
    d.trend = c * d.trend + sn * y1;
    d.residual_norm = hypot(d.residual_norm, rem);
    if (!isfinite(d.r01) || !isfinite(d.r11) || !isfinite(d.level) || !isfinite(d.trend) ||
        !isfinite(d.residual_norm) || (d.count && d.r11 == 0)) return -1;
    d.prev_t = time;
    d.prev_z = z;
    if (++d.count < d.p.block) { *s = d; return 0; }

    const double ss = d.residual_norm * d.residual_norm, df = (double)(d.count - 2);
    if (!isfinite(ss)) return -1;
    double stat[3] = {d.level, d.trend, ss};
    double tail[3] = {mk_norm_cdf(-fabs(d.level)), mk_norm_cdf(-fabs(d.trend)),
                      fmin(mk_chi2_cdf(ss, df), mk_chi2_upper(ss, df))};
#if defined(MK_MUTATE) && MK_MUTATE == 3184
    tail[0] = mk_norm_cdf(-d.level); /* planted fault: misses a downward shift */
#elif defined(MK_MUTATE) && MK_MUTATE == 3185
    tail[1] = mk_norm_cdf(-d.trend); /* planted fault: misses a falling trend */
#elif defined(MK_MUTATE) && MK_MUTATE == 3186
    tail[2] = mk_chi2_upper(ss, df); /* planted fault: misses loss of spread */
#endif
    int n = 0;
    for (int k = 0; k < 3; k++) {
        double p = fmin(1.0, 6.0 * fmax(DBL_MIN, tail[k]));
#if defined(MK_MUTATE) && MK_MUTATE == 3187
        p /= 3; /* planted fault: compare unadjusted tails with a three-test budget */
#endif
        if (p <= d.p.alpha) out[n++] = (mk_change_alarm){(mk_change_chart_test)k, d.count, d.first, time, stat[k], p};
    }
    d.count = 0;
    *s = d;
    return n;
}

#endif
