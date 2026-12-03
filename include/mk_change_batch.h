/* mathkit: exact batch segmentation. mk_change_segment minimizes the sum of segment costs plus one penalty per
   interior cut, using optimal partitioning (Jackson et al. 2005, eq. 6; Killick, Fearnhead and Eckley 2012,
   Algorithm 1, without pruning).
   Input times must be finite and strictly increasing. NaN values are missing. A cut names the original row
   and time of the first observation on its right. min_obs counts observations on each side, excluding NaNs.

   MK_CHANGE_BATCH_LEVEL fits a mean per segment, MK_CHANGE_BATCH_LINE a line at the supplied times (both intercept
   and slope may change). Cost is the residual sum of squares divided by the known common noise variance scale^2.
   MK_CHANGE_BATCH_SPREAD fits the variance about the caller's *known* common center, with scale the smallest
   admissible standard deviation. For r = sum(((y-center)/scale)^2) and k observations its cost is
   k log(v) + r/v, where v = max(1, r/k), twice the negative Gaussian log likelihood up to a common constant.
   center is ignored for the two other models. The penalty is in these dimensionless cost units.

   Each cut gives an upper bound p on a false alarm anywhere in this record under the single-segment model,
   conditional on the times and an observation mask independent of the noise. With independent Gaussian noise,
   the improvement D on splitting an interval at a *fixed* boundary has a chi-square tail with 1 (level) or
   2 (line) degrees of freedom. For spread, the two-sided tail is bounded by 2 exp(-D/2), from the two
   independent chi-square sums. Multiply by the number of admissible (start, cut, end) triples in the whole
   record, then cap at 1. This covers even data-selected neighboring segments, for one chosen model. A cut
   paid for by the penalty can still have p = 1. Estimating the level/line noise on the same record, correlated
   errors, choosing among models, or informative missingness changes the false-alarm interpretation.
   Tails smaller than DBL_MIN use that upper bound before multiplication.

   Returns the number of cuts and writes the objective. cuts = NULL, capacity = 0 asks for the count alone.
   A record with no observations has cost zero. Returns -1 with cuts and objective untouched for invalid input,
   insufficient output capacity, too few observations to form one segment, allocation failure or unrepresentable
   numerical work. All input and output arrays must be disjoint. min_obs >= 1 (>= 2 for a line), scale > 0,
   penalty >= 0. Equal costs prefer the earliest last cut, including no cut. O(n + m^2) time and O(m) temporary
   storage for m observed values among n rows. Serial arithmetic in every build. Header only, C23 (C11 also). */
#ifndef MK_CHANGE_BATCH_H
#define MK_CHANGE_BATCH_H
#include "mk_dist.h"
#include "mk_stats.h"
#include "mk_svd.h"
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef enum {
    MK_CHANGE_BATCH_LEVEL, MK_CHANGE_BATCH_SPREAD, MK_CHANGE_BATCH_LINE
} mk_change_batch_model;

typedef struct {
    long index;                   /* zero-based input row */
    double time, p;
    mk_change_batch_model model;
} mk_change_cut;

typedef struct {
    long row, prev;
    long double best, piece;
    double p;
} mk_change_partition_;

typedef struct {
    mk_welford x, y;
    mk_sum rss;
    long double energy, trend;
    double x0, y0, diag, rhs;
} mk_change_piece_;

static inline mk_change_piece_ mk_change_piece_init_(long double trend)
{
    mk_change_piece_ a = {.trend = trend};
    mk_welford_init(&a.x);
    mk_welford_init(&a.y);
    return a;
}

/* Cost of a piece as it grows by one observation. Project the centered line design by a Givens rotation per
   observation: residual squares only add, even on nearly straight pieces. trend is the slope from the record's first
   reading to its last, the same for every piece: taking it out leaves a line's residual unchanged and removes a steep
   common trend before rounding. (The slope of a piece's own first two points would not do: where they are close in
   time it is their noise over a small gap, and the rest of the piece is then a small difference of large numbers.) */
static inline long double mk_change_piece_add_(mk_change_piece_ *a, long k, mk_change_batch_model model,
                                               double t, double y, double center, double scale, long double tspan)
{
    if (model == MK_CHANGE_BATCH_SPREAD) {
        const long double d = ((long double)y - (long double)center) / (long double)scale;
        a->energy += d * d;
#if defined(MK_MUTATE) && MK_MUTATE == 3189
        return a->energy; /* planted fault: keep the noise variance fixed */
#else
        const long double v = a->energy / k;
        return v > 1 ? k * (1 + logl(v)) : a->energy;
#endif
    }
    if (k == 1) a->x0 = t, a->y0 = y;
    const long double dy = (long double)y - (long double)a->y0;
    if (model == MK_CHANGE_BATCH_LEVEL) {
        mk_welford_add(&a->y, (double)(dy / (long double)scale));
        return (long double)a->y.m2;
    }
    const long double dt = (long double)t - (long double)a->x0;
#if defined(MK_MUTATE) && MK_MUTATE == 3226
    if (k == 2) a->trend = dy / dt; /* planted fault: the trend of two neighboring readings */
#endif
    const double x = (double)(dt / tspan);
    const double z = (double)(fmal(-a->trend, dt, dy) / (long double)scale);
    if (!isfinite(z) || (k > 1 && !(x > 0))) return (long double)NAN;
    if (k > 1) {
        const double w = sqrt((double)(k - 1) / (double)k);
        const double u = w * (x - a->x.mean), v = w * (z - a->y.mean);
        double c, s;
        a->diag = mk_svd_givens_(a->diag, u, &c, &s);
        if (!(a->diag > 0)) return (long double)NAN;
        const double residual = c * v - s * a->rhs;
        mk_sum_add(&a->rss, residual * residual);
        a->rhs = c * a->rhs + s * v;
    }
    mk_welford_add(&a->x, x);
    mk_welford_add(&a->y, z);
    return (long double)mk_sum_value(&a->rss);
}

static inline long double mk_change_observe_(mk_change_piece_ *a, long start, long j, const mk_change_partition_ *d,
                                             mk_change_batch_model model, const double *t, const double *y,
                                             double center, double scale, long double tspan)
{
    const long row = d[j].row;
#if defined(MK_MUTATE) && MK_MUTATE == 3190
    const double x = (double)j; /* planted fault: fit against sample number */
    (void)t;
#else
    const double x = t[row];
#endif
    return mk_change_piece_add_(a, j - start + 1, model, x, y[row], center, scale, tspan);
}

static inline long mk_change_segment(mk_change_batch_model model, const double *t, const double *y, long n,
                                     long min_obs, double center, double scale, double penalty,
                                     mk_change_cut *cuts, long capacity, double *objective)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3193
    if (objective) *objective = 0; /* planted fault: publish a partial result on refusal */
#endif
    if (!objective || n < 0 || (n && (!t || !y)) || capacity < 0 || (capacity && !cuts) ||
        (model != MK_CHANGE_BATCH_LEVEL && model != MK_CHANGE_BATCH_SPREAD && model != MK_CHANGE_BATCH_LINE) ||
        min_obs < (model == MK_CHANGE_BATCH_LINE ? 2 : 1) || !(scale > 0 && isfinite(scale)) ||
        !(penalty >= 0 && isfinite(penalty)) || (model == MK_CHANGE_BATCH_SPREAD && !isfinite(center)) ||
        (uintmax_t)n > SIZE_MAX / sizeof(double)) return -1;
    long m = 0;
    for (long i = 0; i < n; ++i) {
        if (!isfinite(t[i]) || (i && !(t[i] > t[i-1])) || isinf(y[i])) return -1;
        m += !isnan(y[i]);
    }
    if (!m) { *objective = 0; return 0; }
    if (m < min_obs || (uintmax_t)m >= SIZE_MAX / sizeof(mk_change_partition_)) return -1;
    mk_change_partition_ *d = malloc(((size_t)m + 1) * sizeof(*d));
    if (!d) return -1;
    for (long i = 0, j = 0; i < n; ++i) if (!isnan(y[i])) d[j++].row = i;
    const long double tspan = m == 1 ? 1.0L : (long double)t[d[m-1].row] - (long double)t[d[0].row];
    long result = -1;
    if (model == MK_CHANGE_BATCH_LINE && !isfinite(tspan)) goto done;
    const long double trend = m == 1 ? 0.0L : ((long double)y[d[m-1].row] - (long double)y[d[0].row]) / tspan;
    d[0].best = 0;
    for (long end = 1; end <= m; ++end) d[end].best = (long double)INFINITY;
    for (long start = 0; start <= m - min_obs; ++start) {
        if (!isfinite(d[start].best)) continue;
        mk_change_piece_ a = mk_change_piece_init_(trend);
        long double prefix = d[start].best;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3188) /* planted fault: every cut is free */
        if (start) prefix += (long double)penalty;
#endif
        for (long j = start; j < m; ++j) {
            const long double piece = mk_change_observe_(&a, start, j, d, model, t, y, center, scale, tspan);
            if (!isfinite(piece)) goto done;
            if (j - start + 1 >= min_obs && prefix + piece < d[j+1].best) {
                d[j+1].best = prefix + piece;
                d[j+1].piece = piece;
                d[j+1].prev = start;
            }
        }
    }
    if (!isfinite(d[m].best) || d[m].best > (long double)DBL_MAX) goto done;
    long count = 0;
    for (long end = m; d[end].prev; end = d[end].prev) ++count;
    if (cuts && count > capacity) goto done;
    if (cuts && count) {
        const long double slack = (long double)m - 2.0L * min_obs;
        const long double triples = (slack + 1) * (slack + 2) * (slack + 3) / 6;
        for (long end = m; d[end].prev; end = d[end].prev) {
            const long mid = d[end].prev, left = d[mid].prev;
            mk_change_piece_ a = mk_change_piece_init_(trend);
            long double pooled = 0;
            for (long j = left; j < end; ++j)
                pooled = mk_change_observe_(&a, left, j, d, model, t, y, center, scale, tspan);
            const long double gain = fmaxl(0, (pooled - d[mid].piece) - d[end].piece);
            /* For a normal fixed-center variance ratio, the Chernoff bound in either direction is exp(-D/2).
               A common variance floor only reduces the likelihood gain. */
            const double q = mk_chi2_upper((double)gain, model == MK_CHANGE_BATCH_LEVEL ? 1 : 2);
            if (!isfinite(pooled) || !isfinite(q)) goto done;
            const long double tail = (model == MK_CHANGE_BATCH_SPREAD ? 2.0L : 1.0L) * (long double)fmax(DBL_MIN, q);
#if defined(MK_MUTATE) && MK_MUTATE == 3192
            (void)triples;
            d[mid].p = (double)fminl(1, tail); /* planted fault: report a pre-selected boundary's chance */
#else
            d[mid].p = (double)fminl(1, triples * tail);
#endif
        }
        long k = count;
        for (long end = m; d[end].prev; end = d[end].prev) {
            const long mid = d[end].prev;
            mk_change_cut *c = cuts + --k;
            memset(c, 0, sizeof(*c));
#if defined(MK_MUTATE) && MK_MUTATE == 3191
            c->index = mid; /* planted fault: present a compacted row number after missing samples */
#else
            c->index = d[mid].row;
#endif
            c->time = t[d[mid].row];
            c->p = d[mid].p;
            c->model = model;
        }
    }
    *objective = (double)d[m].best;
    result = count;
done:
    free(d);
    return result;
}

#endif
