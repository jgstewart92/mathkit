/* mathkit: statistics of pairs and of weighted data. Header only, C23.

   mk_cov, mk_pearson    the sample covariance (divisor n - 1) and Pearson's r of x[n] and y[n].
   mk_rank, mk_spearman  ranks 1..n with ties given their average rank, and Spearman's rho (Pearson's r of the ranks).
   mk_ols_line           the least-squares line y = a + b x, with weights or without: slope, intercept, their standard
                         errors and covariance, the residual sum of squares, R^2 and the centred sums.
   mk_ols                least squares on p regressors (the columns of X; a column of ones for an intercept): the
                         coefficients by mk_lstsq (Householder QR), each one's standard error and their covariance.
   mk_theil_sen          the median of the pairwise slopes (Theil 1950, Sen 1968), the intercept as the median of
                         y - b x, and Sen's interval from the slopes' order statistics.
   mk_theil_slope, mk_theil_slope_f32, mk_theil_work, mk_theil_defaults
                         Theil-Sen's slope alone on the caller's work array, allocating nothing, in double (on every
                         pair mk_theil_sen's slope bit for bit) and in float; over every pair or a fixed subset (a least
                         index separation, a stride, a cap on the count), the middle or the upper median.
   mk_wwelford_*         a running weighted mean and variance (West 1979) on data shifted by its first value, mergeable
                         (Chan, Golub and LeVeque 1983); with every weight 1 it is mk_welford bit for bit.
   mk_hist, mk_hist_edges, mk_hist_bin, mk_hist_edge
                         counts in bins of equal width or between given edges, with values below, above and NaN counted
                         apart.

   How the sums are made. The array calls take two passes: the means by Neumaier's compensated sum, then the centred sums
   of products, each again compensated, less the square of the centred values' own sum over n (the correction of Chan,
   Golub and LeVeque, which makes the centred sum exact about any centre in exact arithmetic). Before the sums each array is
   scaled by a power of two so that its largest magnitude lies in [1/2, 1): squares neither overflow nor underflow, and in
   the normal range the scaling changes no bit. A large offset therefore costs nothing but the offset's own rounding: on x
   = 1e8 + u (u uniform in [0, 1)), Pearson's r and the slope keep about 15 significant digits where the one-pass sums
   (n sxy - sx sy) keep none. A series whose values are all equal has no spread, exactly, whatever its mean's rounding.

   Arguments. Arrays are NaN-free and finite unless a call says otherwise; a non-finite value is refused. The calls that
   return a value give NaN for a bad argument, an n too small or a series without spread (Pearson's r of a constant is
   NaN, not 0); the others return 0, or -1 for a bad argument or no memory. None keeps state between calls or runs on
   threads. */
#ifndef MK_CORR_H
#define MK_CORR_H
#include "mk_linalg.h"
#include "mk_rng.h"
#include "mk_stats.h"
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* the power of two e with max |a[i]| in [1/2, 1) times 2^e (0 for an all-zero array); 0x7fff for a non-finite value.
   *same (may be NULL) is 1 when every a[i] equals a[0]. */
static inline int mk_corr_exp_(const double *a, long n, int *same)
{
    double m = 0;
    int eq = 1;
    for (long i = 0; i < n; i++) {
        if (!isfinite(a[i])) return 0x7fff;
        m = fmax(m, fabs(a[i])), eq &= a[i] == a[0];
    }
    if (same) *same = eq;
    int e = 0;
    if (m > 0) (void)frexp(m, &e);
    return e;
}

/* the same over the points of positive weight only (w NULL: every point, as mk_corr_exp_): a zero weight's value sets no
   scale and has no spread to give, though it must be finite. *same is 1 when those points share one value. */
static inline int mk_corr_wexp_(const double *a, const double *w, long n, int *same)
{
    double m = 0;
    int eq = 1;
    long i0 = -1;
    for (long i = 0; i < n; i++) {
        if (!isfinite(a[i])) return 0x7fff;
#if defined(MK_MUTATE) && MK_MUTATE == 745
        (void)w; /* planted fault: zero weights counted */
#else
        if (w && !(w[i] > 0)) continue;
#endif
        if (i0 < 0) i0 = i;
        m = fmax(m, fabs(a[i])), eq &= a[i] == a[i0];
    }
    if (same) *same = eq;
    int e = 0;
    if (m > 0) (void)frexp(m, &e);
    return e;
}

/* the factor 2^-e where it is a double (e >= -1023), else 0; v times it is ldexp(v, -e) bit for bit, a multiplication
   instead of a call */
static inline double mk_corr_f_(int e) { return e >= -1023 ? ldexp(1.0, -e) : 0; }
static inline double mk_corr_mul_(double v, double f, int e) { return f != 0 ? v * f : ldexp(v, -e); }

/* the weighted centred sums of x and y (y may be NULL), each array scaled by 2^-e: means mx, my; sxx, syy, sxy the sums
   of w (x - mx)^2 and so on, all in the scaled units; sw the scaled weights' sum, np the points of positive weight */
typedef struct { double sw, mx, my, sxx, syy, sxy; long np; int ex, ey, ew; } mk_corr_mom_;
static inline int mk_corr_moments_(const double *x, const double *y, const double *w, long n, mk_corr_mom_ *m)
{
    *m = (mk_corr_mom_){0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    if (n < 1 || !x) return -1;
    int cx0 = 0, cy0 = 0;
    m->ew = w ? mk_corr_exp_(w, n, NULL) : 0;
    if (m->ew == 0x7fff) return -1;
    m->ex = mk_corr_wexp_(x, w, n, &cx0), m->ey = y ? mk_corr_wexp_(y, w, n, &cy0) : 0; /* zero weights take no part */
    if (m->ex == 0x7fff || m->ey == 0x7fff) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 570
    m->ex = m->ey = m->ew = 0; /* planted fault: no scaling */
#endif
    const double fx = mk_corr_f_(m->ex), fy = mk_corr_f_(m->ey), fw = mk_corr_f_(m->ew);
    mk_sum s0 = {0, 0}, s1 = {0, 0}, s2 = {0, 0};
    for (long i = 0; i < n; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 1045
        ; /* planted fault 1045: the sign read after the scaling */
#else
        if (w && w[i] < 0) return -1;
#endif
        double wi = w ? mk_corr_mul_(w[i], fw, m->ew) : 1;
        if (!(wi >= 0)) return -1;
        if (!(wi > 0)) continue; /* its value, scaled by the others' power of two, could overflow: 0 times inf */
        m->np++;
        double xi = mk_corr_mul_(x[i], fx, m->ex), yi = y ? mk_corr_mul_(y[i], fy, m->ey) : 0;
        mk_sum_add(&s0, wi), mk_sum_add(&s1, wi * xi), mk_sum_add(&s2, wi * yi);
    }
    m->sw = mk_sum_value(&s0);
    if (!(m->sw > 0)) return -1;
    m->mx = mk_sum_value(&s1) / m->sw, m->my = mk_sum_value(&s2) / m->sw;
    mk_sum cx = {0, 0}, cy = {0, 0}, xx = {0, 0}, yy = {0, 0}, xy = {0, 0};
    for (long i = 0; i < n; i++) {
        double wi = w ? mk_corr_mul_(w[i], fw, m->ew) : 1;
        if (!(wi > 0)) continue;
        double dx = mk_corr_mul_(x[i], fx, m->ex) - m->mx, dy = y ? mk_corr_mul_(y[i], fy, m->ey) - m->my : 0;
        mk_sum_add(&cx, wi * dx), mk_sum_add(&cy, wi * dy);
        mk_sum_add(&xx, wi * dx * dx), mk_sum_add(&yy, wi * dy * dy), mk_sum_add(&xy, wi * dx * dy);
    }
    const double ux = mk_sum_value(&cx), uy = mk_sum_value(&cy);
    m->sxx = fmax(0, mk_sum_value(&xx) - ux * ux / m->sw);
    m->syy = fmax(0, mk_sum_value(&yy) - uy * uy / m->sw);
    m->sxy = mk_sum_value(&xy) - ux * uy / m->sw;
    if (cx0) m->sxx = m->sxy = 0; /* a constant has no spread, whatever its mean's rounding left */
    if (cy0) m->syy = m->sxy = 0;
    return 0;
}

/* the sample covariance of x[n] and y[n], divisor n - 1; NaN for n < 2 or a value not finite */
static inline double mk_cov(const double *x, const double *y, long n)
{
    mk_corr_mom_ m;
    if (n < 2 || !y || mk_corr_moments_(x, y, NULL, n, &m)) return (double)NAN;
    return ldexp(m.sxy / (double)(n - 1), m.ex + m.ey);
}

/* Pearson's r of x[n] and y[n], in [-1, 1]; NaN for n < 2, a value not finite, or x or y constant */
static inline double mk_pearson(const double *x, const double *y, long n)
{
    mk_corr_mom_ m;
    if (n < 2 || !y || mk_corr_moments_(x, y, NULL, n, &m) || !(m.sxx > 0) || !(m.syy > 0)) return (double)NAN;
    const double r = m.sxy / (sqrt(m.sxx) * sqrt(m.syy));
    return fmin(1, fmax(-1, r));
}

typedef struct { double v; long i; } mk_corr_vi_;
static inline int mk_corr_cmp_vi_(const void *p, const void *q)
{
    const mk_corr_vi_ *a = p, *b = q;
    if (a->v < b->v) return -1;
    if (a->v > b->v) return 1;
    return (a->i > b->i) - (a->i < b->i);
}
/* r[i] = the rank of x[i] among x[n], 1 for the smallest; equal values (-0 and +0 among them) share the mean of their
   ranks, so r holds integers and halves. Infinities rank as values. 0, or -1 for n < 1, a NaN, or no memory. */
static inline int mk_rank(const double *x, long n, double *r)
{
    if (n < 1 || !x || !r || (size_t)n > SIZE_MAX / sizeof(mk_corr_vi_)) return -1;
    for (long i = 0; i < n; i++)
        if (isnan(x[i])) return -1;
    mk_corr_vi_ *s = malloc((size_t)n * sizeof *s);
    if (!s) return -1;
    for (long i = 0; i < n; i++) s[i] = (mk_corr_vi_){x[i], i};
    qsort(s, (size_t)n, sizeof *s, mk_corr_cmp_vi_);
    for (long i = 0; i < n;) {
        long j = i + 1;
        while (j < n && s[j].v == s[i].v) j++;
#if defined(MK_MUTATE) && MK_MUTATE == 571
        const double rk = (double)i + 1; /* planted fault: a tie takes its first rank */
#else
        const double rk = 0.5 * ((double)i + 1 + (double)j); /* ranks i + 1 .. j */
#endif
        for (long k = i; k < j; k++) r[s[k].i] = rk;
        i = j;
    }
    free(s);
    return 0;
}

/* Spearman's rho: Pearson's r of the ranks of x[n] and of y[n] (ties averaged). Infinities are allowed. NaN for n < 2, a
   NaN in x or y, either constant, or no memory. */
static inline double mk_spearman(const double *x, const double *y, long n)
{
    if (n < 2 || !x || !y || (size_t)n > SIZE_MAX / (2 * sizeof(double))) return (double)NAN;
    double *r = malloc(2 * (size_t)n * sizeof *r);
    if (!r) return (double)NAN;
    double rho = (double)NAN;
    if (!mk_rank(x, n, r) && !mk_rank(y, n, r + n)) rho = mk_pearson(r, r + n, n);
    free(r);
    return rho;
}

/* the least-squares line y = intercept + slope x */
typedef struct {
    long n;            /* points with a positive weight */
    double sw;         /* the weights' sum (n without weights) */
    double xmean, ymean, sxx, syy, sxy; /* weighted means and centred sums: sxx = sum w (x - xmean)^2 */
    double slope, intercept;
    double se_slope, se_intercept, cov; /* standard errors and their covariance, s^2 = sse / (n - 2); NaN for n = 2 */
    double sse;        /* sum w (y - intercept - slope x)^2 */
    double r2;         /* 1 - sse / syy; NaN when y is constant */
} mk_linefit;

/* The weighted least-squares line through (x[i], y[i]), w[n] weights (NULL: all 1; zero weights allowed, negative ones
   not). The standard errors take the weights as relative, scaled by the residuals: s^2 = sse / (n - 2) with n the points
   of positive weight, se_slope = s / sqrt(sxx), se_intercept = s sqrt(1 / sw + xmean^2 / sxx), cov = -xmean s^2 / sxx
   (R's lm). With weights that are known inverse variances, 1 / sqrt(sxx) is the slope's error instead. 0, or -1 for fewer
   than 2 points of positive weight, x without spread, a value not finite or a NULL pointer (out untouched). */
static inline int mk_ols_line(const double *x, const double *y, const double *w, long n, mk_linefit *out)
{
    mk_corr_mom_ m;
    if (!out || !y || mk_corr_moments_(x, y, w, n, &m) || m.np < 2 || !(m.sxx > 0)) return -1;
    mk_linefit f;
    f.n = m.np;
    const int ex = m.ex, ey = m.ey, ew = m.ew;
    f.sw = ldexp(m.sw, ew);
    f.xmean = ldexp(m.mx, ex), f.ymean = ldexp(m.my, ey);
    f.sxx = ldexp(m.sxx, 2 * ex + ew), f.syy = ldexp(m.syy, 2 * ey + ew), f.sxy = ldexp(m.sxy, ex + ey + ew);
    const double bs = m.sxy / m.sxx; /* the slope in scaled units */
    f.slope = ldexp(bs, ey - ex);
    f.intercept = f.ymean - f.slope * f.xmean;
#if defined(MK_MUTATE) && MK_MUTATE == 1046
    ; /* planted fault 1046: an intercept past the range kept */
#else
    if (!isfinite(f.intercept) && isfinite(f.slope)) f.intercept = fma(-f.slope, f.xmean, f.ymean);
#endif
    /* the residuals about the fitted line, a third pass: sxy^2 / sxx cancels against syy on a close fit */
    mk_sum r1 = {0, 0}, r2 = {0, 0};
    const double fx = mk_corr_f_(ex), fy = mk_corr_f_(ey), fw = mk_corr_f_(ew);
    for (long i = 0; i < n; i++) {
        double wi = w ? mk_corr_mul_(w[i], fw, ew) : 1;
#if defined(MK_MUTATE) && MK_MUTATE == 575
        wi = 1; /* planted fault: the weights left out of the residuals */
#else
        if (!(wi > 0)) continue;
#endif
        double r = (mk_corr_mul_(y[i], fy, ey) - m.my) - bs * (mk_corr_mul_(x[i], fx, ex) - m.mx);
        mk_sum_add(&r1, wi * r), mk_sum_add(&r2, wi * r * r);
    }
    const double u = mk_sum_value(&r1), sse_s = fmax(0, mk_sum_value(&r2) - u * u / m.sw);
    f.sse = ldexp(sse_s, 2 * ey + ew);
    f.r2 = m.syy > 0 ? 1 - sse_s / m.syy : (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 574
    f.r2 = 1 - sse_s / (m.syy + m.my * m.my * m.sw); /* planted fault: the total sum of squares not centred */
#endif
    if (m.np > 2) {
#if defined(MK_MUTATE) && MK_MUTATE == 572
        const double s2 = sse_s / (double)(m.np - 1); /* planted fault: n - 1 degrees of freedom */
#else
        const double s2 = sse_s / (double)(m.np - 2); /* scaled units: 2^(2 ey + ew) */
#endif
        f.se_slope = ldexp(sqrt(s2 / m.sxx), ey - ex);
        /* s^2 / sw and s^2 xmean^2 / sxx in units of y^2: the weights' scale cancels */
#if defined(MK_MUTATE) && MK_MUTATE == 573
        f.se_intercept = ldexp(sqrt(s2 / m.sw), ey); /* planted fault: the term for the mean of x left out */
#else
        f.se_intercept = ldexp(sqrt(s2 / m.sw + s2 * (m.mx * m.mx) / m.sxx), ey);
#endif
        f.cov = -ldexp(m.mx * s2 / m.sxx, 2 * ey - ex);
    } else
        f.se_slope = f.se_intercept = f.cov = (double)NAN;
    *out = f;
    return 0;
}

/* Least squares y ~ X beta, X m x p row-major (X[i * p + j]), m > p, 1 <= p <= MK_LSTSQ_MAX: beta by mk_lstsq. With
   r_j the residual of column j on the other columns (column j itself for p = 1), s^2 = sse / (m - p):
     se[j] = s / |r_j|, the square root of s^2 times the j-th diagonal entry of (X^T X)^-1;
     cov[j p + k] = s^2 (r_j . r_k) / (|r_j|^2 |r_k|^2), the whole of s^2 (X^T X)^-1 (the rows of the pseudo-inverse are
     r_j / |r_j|^2), its diagonal se[j]^2;
   both found without forming X^T X, so its condition number is not squared. Each r_j is one more mk_lstsq of m x (p - 1),
   so a call costs p + 1 of them; cov needs m p more doubles. r2 = 1 - sse / sum (y - mean y)^2, the centred form, meant
   for a model with an intercept. se, cov and r2 may be NULL. 0, or -1 for a size out of range, a value not finite, a
   column within 1e-10 of its norm of the others' span (its coefficient is not determined; mk_lstsq's threshold), or no
   memory; beta, se, cov and r2 are written only on 0. */
static inline int mk_ols(const double *X, const double *y, int m, int p, double *beta, double *se, double *cov, double *r2)
{
    if (!X || !y || !beta || p < 1 || p > MK_LSTSQ_MAX || m <= p || m > INT_MAX / p) return -1;
    for (long i = 0; i < (long)m * p; i++)
        if (!isfinite(X[i])) return -1;
    for (int i = 0; i < m; i++)
        if (!isfinite(y[i])) return -1;
    const size_t mp = (size_t)m * p;
    double *a = malloc((mp + (size_t)m + (cov ? mp + (size_t)p * p : 0)) * sizeof *a);
    if (!a) return -1;
    double *b = a + mp, *u = cov ? b + m : NULL, *cv = cov ? u + mp : NULL; /* u: the rows r_j / |r_j|^2 */
    memcpy(a, X, mp * sizeof *a), memcpy(b, y, (size_t)m * sizeof *b);
    double bt[MK_LSTSQ_MAX], sev[MK_LSTSQ_MAX], rn = mk_lstsq(a, m, p, b, bt);
    int ok = rn >= 0;
    const double s2 = rn * rn / (double)(m - p);
    for (int j = 0; ok && j < p; j++) {
        double rj, cn = 0, cm = 0, t[MK_LSTSQ_MAX] = {0};
        for (int i = 0; i < m; i++) cm = fmax(cm, fabs(X[i * p + j]));
        for (int i = 0; i < m; i++) { double v = cm > 0 ? X[i * p + j] / cm : 0; cn += v * v; }
        cn = cm * sqrt(cn); /* |x_j| without overflow */
        if (p == 1) rj = cn;
        else {
            for (int i = 0; i < m; i++) {
                for (int k = 0, c = 0; k < p; k++)
                    if (k != j) a[i * (p - 1) + c++] = X[i * p + k];
                b[i] = X[i * p + j];
            }
            rj = mk_lstsq(a, m, p - 1, b, t);
        }
#if defined(MK_MUTATE) && MK_MUTATE == 576
        rj = cn; /* planted fault: the column's norm, not its distance from the others */
#endif
        if (!(rj > 1e-10 * cn)) { ok = 0; break; } /* mk_lstsq's own threshold: the column is in the others' span */
        sev[j] = sqrt(s2) / rj;
        if (u) {
            double *uj = u + (size_t)j * m, d = 0;
            for (int i = 0; i < m; i++) {
                double r = X[i * p + j];
                for (int k = 0, c = 0; k < p; k++)
                    if (k != j) r -= X[i * p + k] * t[c++];
                uj[i] = r;
            }
            for (int i = 0; i < m; i++) d += (uj[i] / rj) * (uj[i] / rj);
            for (int i = 0; i < m; i++) uj[i] = uj[i] / rj / (rj * d); /* r_j / |r_j|^2, |r_j|^2 = rj^2 d */
        }
    }
    if (ok && cv)
        for (int j = 0; j < p; j++) {
            cv[j * p + j] = sev[j] * sev[j];
            for (int k = 0; k < j; k++) {
                double s = 0;
                for (int i = 0; i < m; i++) s += u[(size_t)j * m + i] * u[(size_t)k * m + i];
                cv[j * p + k] = cv[k * p + j] = s2 * s;
            }
        }
    if (ok && r2) {
        mk_welford w;
        mk_welford_init(&w);
        for (int i = 0; i < m; i++) mk_welford_add(&w, y[i]);
        *r2 = w.m2 > 0 ? 1 - rn * rn / w.m2 : (double)NAN;
    }
    if (ok) {
        memcpy(beta, bt, (size_t)p * sizeof *beta);
        if (se) memcpy(se, sev, (size_t)p * sizeof *se);
        if (cov) memcpy(cov, cv, (size_t)p * p * sizeof *cov);
    }
    free(a);
    return ok ? 0 : -1;
}

/* Theil-Sen: the median of the slopes (y[j] - y[i]) / (x[j] - x[i]) over the pairs i < j with x[i] != x[j] (the mean of
   the two middle slopes for an even count), every pair taken, so the result is exact: the median of the slopes as
   computed. intercept = the median of y - slope x. With z > 0 (1.96 for 95 %), lo and hi are Sen's (1968) interval: the
   slopes of ranks round((N - C) / 2) and round((N + C) / 2) + 1 among the N, C = z sqrt(var S), var S = (n (n - 1) (2 n
   + 5) - sum t (t - 1) (2 t + 5)) / 18 over the groups of t equal x (ranks clamped to 1..N); z <= 0 leaves them NaN.
   Memory: N doubles, at most n (n - 1) / 2: n is at most MK_THEIL_MAXN (8,386,560 slopes, 64 MiB). 0, or -1 for n < 2 or
   over MK_THEIL_MAXN, a value not finite, all x equal, or no memory. */
#define MK_THEIL_MAXN 4096
typedef struct { long n, pairs; double slope, intercept, lo, hi; } mk_theilfit;
static inline int mk_theil_sen(const double *x, const double *y, long n, double z, mk_theilfit *out)
{
    if (!x || !y || !out || n < 2 || n > MK_THEIL_MAXN) return -1;
    const int ex = mk_corr_exp_(x, n, NULL), ey = mk_corr_exp_(y, n, NULL);
    if (ex == 0x7fff || ey == 0x7fff) return -1;
    const long np = n * (n - 1) / 2;
    double *s = malloc((size_t)(np > n ? np : n) * sizeof *s);
    if (!s) return -1;
    long N = 0;
    /* both scaled under 1, so no difference overflows; in the normal range the slopes are those of the unscaled data */
    const double fx = mk_corr_f_(ex), fy = mk_corr_f_(ey), fs = mk_corr_f_(ex - ey);
    for (long i = 0; i < n; i++) {
        const double xi = mk_corr_mul_(x[i], fx, ex), yi = mk_corr_mul_(y[i], fy, ey);
        for (long j = i + 1; j < n; j++) {
            const double dx = mk_corr_mul_(x[j], fx, ex) - xi;
            if (dx != 0) s[N++] = mk_corr_mul_((mk_corr_mul_(y[j], fy, ey) - yi) / dx, fs, ex - ey);
        }
    }
    if (N == 0) { free(s); return -1; }
    mk_theilfit f = {n, N, (double)NAN, (double)NAN, (double)NAN, (double)NAN};
#if defined(MK_MUTATE) && MK_MUTATE == 577
    f.slope = mk_select(s, N, N / 2); /* planted fault: the upper middle slope for an even count */
#else
    f.slope = mk_median(s, N);
#endif
    if (z > 0) {
        /* the groups of equal x, from a sorted copy */
        double vs = (double)n * (n - 1) * (2.0 * n + 5);
        double *t = malloc((size_t)n * sizeof *t);
        if (!t) { free(s); return -1; }
        memcpy(t, x, (size_t)n * sizeof *t);
        qsort(t, (size_t)n, sizeof *t, mk_cmp_double);
        for (long i = 0; i < n;) {
            long j = i + 1;
            while (j < n && t[j] == t[i]) j++;
#if !(defined(MK_MUTATE) && MK_MUTATE == 578) /* planted fault 578: the ties' correction left out */
            const double g = (double)(j - i);
            vs -= g * (g - 1) * (2 * g + 5);
#endif
            i = j;
        }
        free(t);
        const double C = z * sqrt(fmax(0, vs) / 18);
        /* 1-based ranks, clamped as doubles: past LONG_MAX (z infinite or huge) the cast would be undefined */
        const double dl = nearbyint((N - C) / 2), du = nearbyint((N + C) / 2) + 1;
        const long rl = !(dl >= 1) ? 1 : dl > N ? N : (long)dl, ru = !(du >= 1) ? 1 : du > N ? N : (long)du;
        f.lo = mk_select(s, N, rl - 1), f.hi = mk_select(s, N, ru - 1);
    }
    for (long i = 0; i < n; i++) s[i] = y[i] - f.slope * x[i];
    f.intercept = mk_median(s, n);
    free(s);
    *out = f;
    return 0;
}

/* Theil-Sen's slope alone, on the caller's work array: nothing is allocated, so a real-time loop may call it.
   mk_theil_slope works in double, each pair at its own scale: dx = x[j] - x[i] and the slope (y[j] - y[i]) / dx as
   computed, a difference past the largest double taken as twice the difference of the halves; mk_theil_slope_f32 in
   float with float's own arithmetic, nothing scaled. (mk_theil_sen scales x and y by the powers of two that put their
   largest values under 1: where that keeps every value, difference and slope normal its slopes are these bit for bit;
   a slope under 2^-1022 it rounds twice, the scaled quotient and then into the subnormals, so it can end a unit off
   this one; and past that range it loses bits, a difference of 2^-60 beside a y of 2^1020 entirely, which
   mk_theil_slope keeps.)
   The pairs (i, j), in this order: i = 0, 1, ..., and for each i, j = i + s, i + s + stride, ... while j < n, s the
   least separation sep (1 for a sep under 1: every pair). A pair is taken when |x[j] - x[i]| > dxmin (in the float form
   dxmin rounded to float); with maxpairs > 0 only the first maxpairs pairs taken count and the rest are not visited.
   Of the N slopes taken, MK_THEIL_MID gives the middle one, or for an even N the mean of the two middle ones as
   mk_median forms it (so with mk_theil_defaults(), every pair, mk_theil_slope's slope is mk_theil_sen's bit for bit,
   on data whose values, differences and slopes stay normal under mk_theil_sen's scaling);
   MK_THEIL_UPPER the one of rank N / 2 from 0 in ascending order, equal slopes kept in pair order: a stable sort's
   element N / 2, which only a zero's sign can tell from another order's. No intercept and no interval (a subset of
   the pairs has no Sen's interval). o NULL: mk_theil_defaults(). pairs (may be NULL) gets N.
   Work: mk_theil_work(n, o) elements, the subset's pairs or maxpairs if fewer, so maxpairs elements always suffice;
   work must not share elements with x or y. Cost: O(n) to check the values, the pairs visited, and Hoare's selection
   over the N slopes (mk_select's middle pivot): O(N) on average, O(N^2) for an order built against that pivot.
   MK_THEIL_MID adds N / 2 comparisons for an even N; MK_THEIL_UPPER, when the slope is zero, a pass over the N, and
   when the zeros taken have both signs a second walk over the pairs. No sort.
   0, or -1 (slope and pairs untouched) for a NULL x, y, work or slope, n under 2 or over 2^31, a stride under 1,
   maxpairs negative, dxmin negative or NaN, an unknown median, a sep that leaves no pair (sep >= n), nwork under
   mk_theil_work(n, o), a value not finite (in float also one of magnitude 2^127 or more, past which a difference could
   overflow), no pair taken, or a slope not finite (mk_theil_sen returns an infinite one). */
enum { MK_THEIL_MID = 0, MK_THEIL_UPPER = 1 };
typedef struct {
    long sep;      /* the least j - i of a pair (under 1: 1) */
    long stride;   /* j steps by this from i + sep; at least 1 */
    long maxpairs; /* only the first this many pairs taken count; 0 for all */
    double dxmin;  /* a pair is taken when |x[j] - x[i]| > dxmin (0: x[j] != x[i]); at least 0 */
    int median;    /* MK_THEIL_MID or MK_THEIL_UPPER */
} mk_theil_opts;
static inline mk_theil_opts mk_theil_defaults(void) { return (mk_theil_opts){1, 1, 0, 0, MK_THEIL_MID}; }

/* the elements the work array needs; 0 when the arguments leave no pair or are refused (n under 2 or over 2^31, a stride
   under 1, maxpairs negative, sep >= n) */
static inline long mk_theil_work(long n, const mk_theil_opts *o)
{
    const mk_theil_opts d = o ? *o : mk_theil_defaults();
    if (n < 2 || (long long)n > (1LL << 31) || d.stride < 1 || d.maxpairs < 0) return 0;
    const long long s = d.sep < 1 ? 1 : d.sep;
    if (s >= n) return 0;
    /* i = 0 .. K - 1, K = n - s, each with floor((K - 1 - i) / stride) + 1 pairs: K = q stride + r */
    const long long K = n - s, st = d.stride, q = K / st, r = K % st;
#if defined(MK_MUTATE) && MK_MUTATE == 966
    long long c = K + st * (q * (q - 1) / 2) + 0 * r; /* planted fault: the r counts of q left out */
#else
    long long c = K + st * (q * (q - 1) / 2) + r * q;
#endif
    if (d.maxpairs > 0 && c > d.maxpairs) c = d.maxpairs;
    return c > LONG_MAX ? 0 : (long)c;
}

/* the options as the two forms take them, d filled (sep at least 1, the stride at most n, so j + stride cannot
   overflow): the work's length, or 0 to refuse */
static inline long mk_theil_ok_(long n, const mk_theil_opts *o, mk_theil_opts *d, long nwork)
{
    *d = o ? *o : mk_theil_defaults();
    const long nw = mk_theil_work(n, d);
    if (nw < 1 || nwork < nw || !(d->dxmin >= 0) || (d->median != MK_THEIL_MID && d->median != MK_THEIL_UPPER)) return 0;
    if (d->sep < 1) d->sep = 1;
    if (d->stride > n) d->stride = n; /* one pair an i either way */
    return nw;
}

/* a difference b - a as computed, or (past the largest double) b / 2 - a / 2 with *h set: halving is exact for numbers
   that large, and the other one's share is under its rounding */
static inline double mk_theil_diff_(double a, double b, int *h)
{
    const double d = b - a;
    if (isfinite(d)) return *h = 0, d;
    return *h = 1, b * 0.5 - a * 0.5;
}
/* the taken pairs' slopes in order, at most cap, each pair at its own scale: dx = x[j] - x[i] against dxmin and the
   slope (y[j] - y[i]) / dx as computed, a difference past the largest double halved (no shared scale, so a small
   difference is never lost beside a large value: y scaled by its largest |y_i| lost 2^-60 beside 2^1020; where such a
   scale keeps every value normal, as mk_theil_sen's does on most data, the slopes are its bits). Each into w; with w
   NULL nothing is stored and the walk stops at the zr-th zero slope (from 0), put in *z. Returns the count walked. */
static inline long mk_theil_walk_(const double *x, const double *y, long n, long s, long st, double dm, double *w, long cap, long zr, double *z)
{
#if defined(MK_MUTATE) && MK_MUTATE == 961
    st = 1; /* planted fault: the stride ignored */
#endif
    long N = 0;
    for (long i = 0; i < n - s && N < cap; i++) {
        for (long j = i + s; j < n && N < cap; j += st) {
            int hx, hy;
#if defined(MK_MUTATE) && MK_MUTATE == 965
            const double dx = x[j] - x[i] + 0 * (hx = 0); /* planted fault: no guard, a difference past the largest double left infinite */
#else
            const double dx = mk_theil_diff_(x[i], x[j], &hx);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 964
            if (!(fabs(dx) >= dm && dx != 0)) continue; /* planted fault: a difference of exactly dxmin taken */
#else
            if (!(hx ? isfinite(dm) : fabs(dx) > dm)) continue; /* a halved dx is past every finite dxmin */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 988
            const double dy = (y[j] * 0x1p-1021 - y[i] * 0x1p-1021) * 0x1p1021 + 0 * (hy = 0); /* planted fault 988: the difference at the scale of the largest double, small ones lost */
#else
            const double dy = mk_theil_diff_(y[i], y[j], &hy);
#endif
            const double v = hx == hy ? dy / dx : hy ? dy / dx * 2 : dy / dx * 0.5;
            if (w) w[N] = v;
            N++;
            if (!w && v == 0 && zr-- == 0) { *z = v; return N; }
        }
    }
    return N;
}

static inline int mk_theil_slope(const double *x, const double *y, long n, const mk_theil_opts *o, double *work, long nwork, double *slope, long *pairs)
{
    mk_theil_opts d;
    const long nw = x && y && work && slope ? mk_theil_ok_(n, o, &d, nwork) : 0;
    if (!nw) return -1;
    for (long i = 0; i < n; i++)
        if (!isfinite(x[i]) || !isfinite(y[i])) return -1;
    const double dm = d.dxmin;
    const long N = mk_theil_walk_(x, y, n, d.sep, d.stride, dm, work, nw, -1, NULL);
    if (N == 0) return -1;
    double b;
    if (d.median == MK_THEIL_MID) b = mk_median(work, N);
    else {
        b = mk_select(work, N, N / 2);
        if (b == 0) { /* of the zeros, the stable order's: the (N / 2 - below)-th in pair order */
            long below = 0, nz = 0, neg = 0;
            for (long k = 0; k < N; k++) below += work[k] < 0, nz += work[k] == 0, neg += work[k] == 0 && signbit(work[k]);
            if (neg > 0 && neg < nz) (void)mk_theil_walk_(x, y, n, d.sep, d.stride, dm, NULL, N, N / 2 - below, &b);
        }
    }
    if (!isfinite(b)) return -1;
    *slope = b;
    if (pairs) *pairs = N;
    return 0;
}

/* mk_select in float: the k-th smallest (0-based) of a[n], a partly reordered */
static inline float mk_theil_selectf_(float *a, long n, long k)
{
    long lo = 0, hi = n - 1;
    while (lo < hi) {
        const float piv = a[lo + (hi - lo) / 2];
        long i = lo, j = hi;
        while (i <= j) {
            while (a[i] < piv) i++;
            while (a[j] > piv) j--;
            if (i <= j) { const float t = a[i]; a[i] = a[j], a[j] = t; i++, j--; }
        }
        if (k <= j) hi = j;
        else if (k >= i) lo = i;
        else break;
    }
    return a[k];
}

/* mk_theil_walk_ in float, as written: dx = x[j] - x[i], the slope (y[j] - y[i]) / dx */
static inline long mk_theil_walkf_(const float *x, const float *y, long n, long s, long st, float dm, float *w, long cap, long zr, float *z)
{
#if defined(MK_MUTATE) && MK_MUTATE == 960
    s = s > 1 ? s - 1 : s; /* planted fault: the least separation one short */
#endif
    long N = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 963
    long seen = 0; /* planted fault: the cap counts the pairs visited, not those taken */
#endif
    for (long i = 0; i < n - s && N < cap; i++)
        for (long j = i + s; j < n && N < cap; j += st) {
#if defined(MK_MUTATE) && MK_MUTATE == 963
            if (seen++ >= cap) return N;
#endif
            const float dx = x[j] - x[i];
            if (!(fabsf(dx) > dm)) continue;
            const float v = (y[j] - y[i]) / dx;
            if (w) w[N] = v;
            N++;
            if (!w && v == 0 && zr-- == 0) { *z = v; return N; }
        }
    return N;
}

static inline int mk_theil_slope_f32(const float *x, const float *y, long n, const mk_theil_opts *o, float *work, long nwork, float *slope, long *pairs)
{
    mk_theil_opts d;
    const long nw = x && y && work && slope ? mk_theil_ok_(n, o, &d, nwork) : 0;
    if (!nw) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 968) /* planted fault 968: the values not checked */
    for (long i = 0; i < n; i++)
        if (!(fabsf(x[i]) < 0x1p127f) || !(fabsf(y[i]) < 0x1p127f)) return -1; /* so no difference overflows */
#endif
    const float dm = d.dxmin < (double)FLT_MAX ? (float)d.dxmin : INFINITY;
    const long N = mk_theil_walkf_(x, y, n, d.sep, d.stride, dm, work, nw, -1, NULL);
    if (N == 0) return -1;
    float b;
    if (d.median == MK_THEIL_MID) { /* mk_median's form, in float */
        const float hi = mk_theil_selectf_(work, N, N / 2);
        if (N % 2) b = hi;
        else {
#if defined(MK_MUTATE) && MK_MUTATE == 969
            const float lo = work[N / 2 - 1]; /* planted fault: the lower half's largest not looked for */
#else
            float lo = work[0];
            for (long k = 1; k < N / 2; k++) if (work[k] > lo) lo = work[k];
#endif
            const float m = 0.5f * (lo + hi);
            b = isfinite(m) ? m : 0.5f * lo + 0.5f * hi;
        }
    } else {
#if defined(MK_MUTATE) && MK_MUTATE == 962
        const long k = (N - 1) / 2; /* planted fault: the lower middle for an even count */
#else
        const long k = N / 2;
#endif
        b = mk_theil_selectf_(work, N, k);
#if !(defined(MK_MUTATE) && MK_MUTATE == 967) /* planted fault 967: a zero's sign left to the selection */
        if (b == 0) {
            long below = 0, nz = 0, neg = 0;
            for (long q = 0; q < N; q++) below += work[q] < 0, nz += work[q] == 0, neg += work[q] == 0 && signbit(work[q]);
            if (neg > 0 && neg < nz) (void)mk_theil_walkf_(x, y, n, d.sep, d.stride, dm, NULL, N, k - below, &b);
        }
#endif
    }
    if (!isfinite(b)) return -1;
    *slope = b;
    if (pairs) *pairs = N;
    return 0;
}

/* A running weighted mean and variance (West 1979) on data shifted by the first value of positive weight, as mk_welford:
   with every weight 1 each field is mk_welford's bit for bit (add and merge). n counts the values of positive weight, sw
   and sw2 the weights' sum and the sum of their squares. wn2 also keeps sum (weight / sw)^2, so reliability variance
   survives overflow or underflow of sw2 while sw and m2 remain representable. */
typedef struct { long n; double sw, sw2, mean, m2, min, max, shift, smean, wn2; } mk_wwelford;
static inline void mk_wwelford_init(mk_wwelford *w) { *w = (mk_wwelford){0, 0, 0, 0, 0, (double)INFINITY, (double)-INFINITY, 0, 0, 0}; }
/* adds x with weight wt >= 0 (finite; 0 changes nothing). 0, or -1 for a negative or non-finite weight (w untouched). An
   infinite x makes the mean NaN from the next value on, as in mk_welford. */
static inline int mk_wwelford_add(mk_wwelford *w, double x, double wt)
{
    if (!(wt >= 0) || isinf(wt)) return -1;
    if (wt == 0) return 0;
    if (w->n == 0) w->shift = x;
    w->n++;
    const double oldsw = w->sw;
    w->sw += wt, w->sw2 += wt * wt;
    const double r0 = oldsw / w->sw, r1 = wt / w->sw;
    w->wn2 = w->wn2 * r0 * r0 + r1 * r1;
    double y = x - w->shift, d = y - w->smean;
#if defined(MK_MUTATE) && MK_MUTATE == 1048
    if (0) { /* planted fault 1048: a difference past the range taken as it is */
#else
    if (isfinite(x) && isfinite(w->mean) && (!isfinite(y) || !isfinite(d))) {
#endif
        const long double delta = (long double)x - (long double)w->mean;
        w->mean = (1 - r1) * w->mean + r1 * x;
        w->m2 = (double)((long double)w->m2 + (long double)wt * delta * ((long double)x - (long double)w->mean));
        w->shift = 0, w->smean = w->mean;
        w->min = fmin(w->min, x), w->max = fmax(w->max, x);
        return 0;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 579
    w->smean += d / (double)w->n; /* planted fault: the mean's step unweighted */
#else
    w->smean += isfinite(d * wt) ? d * wt / w->sw : d * (wt / w->sw);
#endif
    w->m2 += wt * d * (y - w->smean);
    w->mean = w->shift + w->smean;
    if (x < w->min) w->min = x;
    if (x > w->max) w->max = x;
    return 0;
}
/* a gets the statistics of a and b together (Chan, Golub and LeVeque's pairwise update, with weights) */
static inline void mk_wwelford_merge(mk_wwelford *a, const mk_wwelford *b)
{
    if (b->n == 0) return;
    if (a->n == 0) { *a = *b; return; }
    double sw = a->sw + b->sw, d = ((b->shift - a->shift) + b->smean) - a->smean;
    if (!isfinite(d) && isfinite(a->mean) && isfinite(b->mean)) {
        const double ra = a->sw / sw, rb = b->sw / sw;
        const long double delta = (long double)b->mean - (long double)a->mean;
        a->mean = a->mean * ra + b->mean * rb;
        a->m2 = (double)((long double)a->m2 + (long double)b->m2 + delta * delta * (long double)ra * (long double)b->sw);
        a->shift = 0, a->smean = a->mean;
        a->wn2 = a->wn2 * ra * ra + b->wn2 * rb * rb;
        a->n += b->n, a->sw = sw, a->sw2 += b->sw2;
        a->min = fmin(a->min, b->min), a->max = fmax(a->max, b->max);
        return;
    }
    a->smean += d * (b->sw / sw);
    const double cross = a->sw * b->sw;
    a->m2 += b->m2 + d * d * (isfinite(cross) && cross > 0 ? cross / sw : (a->sw / sw) * b->sw);
    const double ra = a->sw / sw, rb = b->sw / sw;
    a->wn2 = a->wn2 * ra * ra + b->wn2 * rb * rb;
    a->n += b->n, a->sw = sw, a->sw2 += b->sw2;
    a->mean = a->shift + a->smean;
    a->min = fmin(a->min, b->min), a->max = fmax(a->max, b->max);
}
/* the weighted variance: MK_WVAR_POP m2 / sw (the weights as shares; NaN without data), MK_WVAR_FREQ m2 / (sw - 1) (the
   weights as counts of repeated values; NaN for sw <= 1), MK_WVAR_REL m2 / (sw - sw2 / sw) (reliability weights, the
   unbiased form for weights of any scale; NaN for fewer than 2 values). Every weight 1: FREQ and REL are
   mk_welford_var. NaN for another kind. */
enum { MK_WVAR_POP, MK_WVAR_FREQ, MK_WVAR_REL };
static inline double mk_wwelford_var(const mk_wwelford *w, int kind)
{
    if (kind == MK_WVAR_POP) return w->n > 0 ? w->m2 / w->sw : (double)NAN;
    if (kind == MK_WVAR_FREQ) return w->sw > 1 ? w->m2 / (w->sw - 1) : (double)NAN;
    if (kind == MK_WVAR_REL) return w->n > 1 ?
#if defined(MK_MUTATE) && MK_MUTATE == 1047
        w->m2 / (w->sw - w->sw2 / w->sw) : (double)NAN; /* planted fault 1047: sw2 whatever its range */
#else
        (isfinite(w->sw2) && w->sw2 >= DBL_MIN ? w->m2 / (w->sw - w->sw2 / w->sw) : (w->m2 / w->sw) / (1 - w->wn2)) : (double)NAN;
#endif
    return (double)NAN;
}

/* Bins of equal width: the k-th edge of nb bins over [lo, hi], monotone in k, lo at 0 and hi at nb. Bin k holds edge(k)
   <= x < edge(k + 1); the last bin also holds hi. Bins narrower than the doubles' spacing there have equal edges and
   stay empty. */
static inline double mk_hist_edge(double lo, double hi, int nb, int k)
{
    if (k <= 0) return lo;
    if (k >= nb) return hi;
    return fmin(lo + (hi - lo) * ((double)k / nb), hi);
}
#define MK_HIST_NAN (-2)
/* the bin of x among nb over [lo, hi] (lo < hi, hi - lo finite, nb >= 1): 0..nb-1 by the edges above, exactly; -1 below
   lo (-inf too), nb above hi (+inf too), MK_HIST_NAN for a NaN */
static inline int mk_hist_bin(double lo, double hi, int nb, double x)
{
    if (isnan(x)) return MK_HIST_NAN;
    if (x < lo) return -1;
    if (x > hi) return nb;
    double t = (x - lo) / (hi - lo) * nb;
    int k = t < 0 ? 0 : t >= nb ? nb - 1 : (int)t;
#if !(defined(MK_MUTATE) && MK_MUTATE == 580) /* planted fault 580: the estimate not checked against the edges */
    while (k > 0 && x < mk_hist_edge(lo, hi, nb, k)) k--;
    while (k < nb - 1 && x >= mk_hist_edge(lo, hi, nb, k + 1)) k++;
#endif
    return k;
}
/* adds x[n]'s counts into count[nb] (not cleared: calls accumulate, so pieces merge by adding) and into tail[3]: below lo,
   above hi, NaN. 0, or -1 for a bad argument (nothing counted). */
static inline int mk_hist(const double *x, long n, double lo, double hi, int nb, long *count, long tail[3])
{
    if ((n > 0 && !x) || n < 0 || !count || !tail || nb < 1 || !(lo < hi) || !isfinite(hi - lo)) return -1;
    for (long i = 0; i < n; i++) {
        int k = mk_hist_bin(lo, hi, nb, x[i]);
        if (k >= 0 && k < nb) count[k]++;
        else tail[k == -1 ? 0 : k == nb ? 1 : 2]++;
    }
    return 0;
}
/* the same between given edges e[0] < e[1] < ... < e[nb] (infinite end edges allowed): bin k holds e[k] <= x < e[k + 1],
   the last bin also e[nb]; below e[0], above e[nb] and NaN go to tail. 0, or -1 for a bad argument (edges not strictly
   increasing, a NaN edge, nb < 1). */
static inline int mk_hist_edges(const double *x, long n, const double *e, int nb, long *count, long tail[3])
{
    if ((n > 0 && !x) || n < 0 || !e || !count || !tail || nb < 1) return -1;
    for (int k = 0; k < nb; k++)
        if (!(e[k] < e[k + 1])) return -1;
    for (long i = 0; i < n; i++) {
        const double v = x[i];
        if (isnan(v)) { tail[2]++; continue; }
        if (v < e[0]) { tail[0]++; continue; }
        if (v > e[nb]) { tail[1]++; continue; }
        int lo = 0, hi = nb - 1; /* the largest k <= nb - 1 with e[k] <= v */
        while (lo < hi) {
            int mid = lo + (hi - lo + 1) / 2;
            if (e[mid] <= v) lo = mid;
            else hi = mid - 1;
        }
        count[lo]++;
    }
    return 0;
}
#endif
