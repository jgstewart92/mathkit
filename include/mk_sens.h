/* mathkit: variance-based sensitivity of a deterministic model with independent inputs. A randomized Sobol net in
   2d dimensions supplies two d-dimensional points A,B and one cross C per group: A with that group's coordinates
   from B. The caller evaluates all points, in any order, and returns the outputs in the original row order. Scrambles
   are independent replicates; points within a scramble are dependent. A second design screens inputs by moving one
   at a time along randomized Morris trajectories. Header only, C23. */
#ifndef MK_SENS_H
#define MK_SENS_H
#include "mk_dist.h"
#include "mk_sobol.h"
#include "mk_stats.h"
#include <limits.h>
#include <string.h>

enum { MK_SENS_OK, MK_SENS_INVALID, MK_SENS_NOMEM, MK_SENS_FAILED, MK_SENS_CONSTANT, MK_SENS_RANGE };
enum { MK_SENS_UNIFORM, MK_SENS_NORMAL, MK_SENS_GAMMA, MK_SENS_T };
typedef struct { int law; double a, b; } mk_sens_input;
typedef struct { int d, g, r; size_t n, rows; double *x; } mk_sens_design;
typedef struct { double first, total, first_lo, first_hi, total_lo, total_hi; } mk_sens_index;
typedef struct { int d, r, levels; size_t rows; double delta; double *x; int *step; } mk_morris_design;
typedef struct { double mu, mu_star, sigma; } mk_morris_effect;

/* Number of elements in a by b, or zero if their bytes would overflow. All public arrays have positive sizes. */
static inline size_t mk_sens_count_(size_t a, size_t b, size_t bytes)
{
    return b && a <= SIZE_MAX / bytes / b ? a * b : 0;
}

/* NULL gives independent unit uniforms. Otherwise a,b are the uniform's finite lower and upper ends (equal allowed),
   the normal's mean and positive standard deviation, or the gamma's positive shape and scale. Student's t takes its
   degrees of freedom in a; b is unused. mk_dist.h gives the supported shapes. */
static inline int mk_sens_inputs_(const mk_sens_input *inputs, int d)
{
    for (int j = 0; inputs && j < d; j++) {
        const mk_sens_input *s = inputs + j;
        switch (s->law) {
        case MK_SENS_UNIFORM: if (!(isfinite(s->a) && isfinite(s->b) && s->a <= s->b)) return 0; break;
        case MK_SENS_NORMAL:  if (!(isfinite(s->a) && isfinite(s->b) && s->b > 0)) return 0; break;
        case MK_SENS_GAMMA:   if (!(s->a > 0 && s->a <= MK_DIST_AMAX && isfinite(s->b) && s->b > 0)) return 0; break;
        case MK_SENS_T:       if (!(s->a > 0 && (s->a <= 2 * MK_DIST_AMAX || isinf(s->a)))) return 0; break;
        default: return 0;
        }
    }
    return 1;
}

static inline double mk_sens_map_(const mk_sens_input *inputs, int j, double u)
{
    if (!inputs) return u;
    const mk_sens_input *s = inputs + j;
    /* An exactly zero Sobol coordinate represents the first 53-bit cell; take its midpoint for an infinite lower end. */
    const double p = u == 0 ? 0x1p-54 : u;
    switch (s->law) {
    case MK_SENS_UNIFORM: return mk_lerp(s->a, s->b, u);
#if defined(MK_MUTATE) && MK_MUTATE == 3153
    case MK_SENS_NORMAL: return s->a + mk_norm_quantile(p); /* planted fault: lost scale */
#else
    case MK_SENS_NORMAL: return s->a + s->b * mk_norm_quantile(p);
#endif
    case MK_SENS_GAMMA: return s->b * mk_gamma_p_inv(s->a, u);
    default: return mk_t_quantile(p, s->a);
    }
}

static inline size_t mk_sens_rows_(int d, int g, int r, size_t n)
{
    if (d < 1 || d > MK_SOBOL_DIMS / 2 || g < 1 || g > d || r < 1 || n < 2 || (n & (n - 1))) return 0;
    size_t pairs = mk_sens_count_(n, (size_t)r, 1);
    if (pairs > (size_t)LONG_MAX / 2) return 0; /* the quantile length and Welford count are long */
    size_t rows = mk_sens_count_(pairs, (size_t)g + 2, sizeof(double));
    return mk_sens_count_(rows, (size_t)d, sizeof(double)) ? rows : 0;
}

/* Free a successful design before reusing its object. A refusal by make or analyze leaves every destination untouched.
   On success x[row*d+j] is the physical input. In repetition k and net point i, row (k*n+i)*(g+2) is A, the next B,
   then C for group 0 through g-1. The d group labels must cover [0,g); NULL means one group per input, g=d. */
static inline void mk_sens_free(mk_sens_design *s)
{
    if (s) { free(s->x); *s = (mk_sens_design){0}; }
}

static inline int mk_sens_make(mk_sens_design *out, int d, const mk_sens_input *inputs, int g, const int *group,
                               int r, size_t n, uint64_t seed)
{
    const size_t rows = mk_sens_rows_(d, g, r, n);
    if (!out || !rows || (!group && g != d) || !mk_sens_inputs_(inputs, d)) return MK_SENS_INVALID;
    if (group) {
        unsigned char seen[MK_SOBOL_DIMS / 2] = {0};
        for (int j = 0; j < d; j++) {
            if (group[j] < 0 || group[j] >= g) return MK_SENS_INVALID;
            seen[group[j]] = 1;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3163
        (void)seen; /* planted fault: allow an empty group */
#else
        for (int k = 0; k < g; k++) if (!seen[k]) return MK_SENS_INVALID;
#endif
    }
    double *x = malloc(rows * (size_t)d * sizeof *x);
    if (!x) return MK_SENS_NOMEM;
    int status = MK_SENS_OK;
    for (int rep = 0; rep < r && !status; rep++) {
        mk_sobol net;
        if (mk_sobol_init(&net, 2 * d, NULL, 0)) { status = MK_SENS_NOMEM; break; }
#if defined(MK_MUTATE) && MK_MUTATE == 3152
        mk_sobol_scramble(&net, mk_mix64(seed)); /* planted fault: repeat the first scramble */
#else
        mk_sobol_scramble(&net, mk_splitmix64(&seed));
#endif
        for (size_t i = 0; i < n && !status; i++) {
            double *a = x + ((size_t)rep * n + i) * ((size_t)g + 2) * (size_t)d, *b = a + d;
            mk_sobol_next(&net, a); /* fills A and B together */
            for (int j = 0; j < d; j++) {
#if defined(MK_MUTATE) && MK_MUTATE == 3151
                b[j] = a[j]; /* planted fault: identical base points */
#endif
                a[j] = mk_sens_map_(inputs, j, a[j]);
                b[j] = mk_sens_map_(inputs, j, b[j]);
                if (!isfinite(a[j]) || !isfinite(b[j])) { status = MK_SENS_RANGE; break; }
            }
            if (status) break;
            for (int k = 0; k < g; k++) {
                double *c = b + ((size_t)k + 1) * (size_t)d;
                for (int j = 0; j < d; j++) {
                    const int label = group ? group[j] : j;
#if defined(MK_MUTATE) && MK_MUTATE == 3150
                    c[j] = k == label ? a[j] : b[j]; /* planted fault: exchange the complement */
#else
                    c[j] = k == label ? b[j] : a[j];
#endif
                }
            }
        }
        mk_sobol_free(&net);
    }
    if (status) { free(x); return status; }
    *out = (mk_sens_design){d, g, r, n, rows, x};
    return MK_SENS_OK;
}

/* failed is NULL or one byte per model run (nonzero = failed). Check the flag before reading that row. Any nonfinite
   output is also a failed run. No rows are discarded: deleting one would break the paired design. */
static inline int mk_sens_values_(size_t rows, int m, const double *y, const unsigned char *failed)
{
    if (!y || m < 1 || !mk_sens_count_(rows, (size_t)m, sizeof *y)) return MK_SENS_INVALID;
    for (size_t i = 0; i < rows; i++) {
#if defined(MK_MUTATE) && MK_MUTATE == 3157
        (void)failed; /* planted fault: forget the model's failure flag */
#else
        if (failed && failed[i]) return MK_SENS_FAILED;
#endif
        for (int o = 0; o < m; o++) if (!isfinite(y[i * (size_t)m + o])) return MK_SENS_FAILED;
    }
    return MK_SENS_OK;
}

static inline int mk_sens_design_ok_(const mk_sens_design *s)
{
    return s && s->x && s->rows && s->rows == mk_sens_rows_(s->d, s->g, s->r, s->n);
}

/* Type-7 marginal output quantiles from the 2*r*n base values only. The crosses are deliberately dependent on the
   bases. y[row*m+o] holds output o, q[0..nq-1] the requested probabilities, out[o*nq+j] their quantiles.
   Validates the entire design, including crosses; a constant output has ordinary, equal quantiles. */
static inline int mk_sens_bands(const mk_sens_design *s, int m, const double *y, const unsigned char *failed,
                                int nq, const double *q, double *out)
{
    if (!mk_sens_design_ok_(s) || m < 1 || !out || !q || nq < 1 ||
        !mk_sens_count_((size_t)nq, (size_t)m, sizeof *out)) return MK_SENS_INVALID;
    for (int k = 0; k < nq; k++) if (!(q[k] >= 0 && q[k] <= 1)) return MK_SENS_INVALID;
    int status = mk_sens_values_(s->rows, m, y, failed);
    if (status) return status;
    const size_t n = s->n * (size_t)s->r;
    double *v = malloc(2 * n * sizeof *v);
    if (!v) return MK_SENS_NOMEM;
    for (int o = 0; o < m; o++) {
        for (size_t i = 0; i < n; i++) {
            const double *a = y + i * ((size_t)s->g + 2) * (size_t)m + o;
            v[2 * i] = *a;
#if defined(MK_MUTATE) && MK_MUTATE == 3159
            v[2 * i + 1] = *a; /* planted fault: A twice */
#else
            v[2 * i + 1] = a[m];
#endif
        }
        qsort(v, 2 * n, sizeof *v, mk_cmp_double);
        for (int k = 0; k < nq; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 3158
            double p = 1 - q[k]; /* planted fault: the other tail */
#else
            double p = q[k];
#endif
            out[(size_t)o * nq + k] = mk_quantile_sorted(v, (long)(2 * n), p);
        }
    }
    free(v);
    return MK_SENS_OK;
}

/* The base outputs differ by no more than rounding in the model itself: their indices would rank the rounding. */
static inline int mk_sens_flat_(double lo, double hi)
{
    double steps = 16; /* MADE UP: epsilons of the larger end */
#if defined(MK_MUTATE) && MK_MUTATE == 3227
    steps = 0; /* planted fault: only an exactly constant output */
#endif
    return hi - lo <= steps * DBL_EPSILON * fmax(fabs(lo), fabs(hi));
}

/* Map the pooled base range to [0,1] before forming products. The power of two keeps even opposite DBL_MAX ends
   or a wholly subnormal signal usable; the observed indices are invariant to a shift and a common scale. */
typedef struct { int exp, flat; double low, width; } mk_sens_scale_;
static inline mk_sens_scale_ mk_sens_scale_get_(const mk_sens_design *s, int m, const double *y)
{
    double lo = y[0], hi = y[0];
    const size_t stride = (size_t)s->g + 2;
    for (size_t i = 0; i < s->rows; i += stride) {
        double a = y[i * (size_t)m], b = y[(i + 1) * (size_t)m];
        lo = fmin(lo, fmin(a, b));
        hi = fmax(hi, fmax(a, b));
    }
    int e = 0;
    (void)frexp(fmax(fabs(hi), fabs(lo)), &e);
    double low = scalbn(lo, -e);
    return (mk_sens_scale_){e, mk_sens_flat_(lo, hi), low, scalbn(hi, -e) - low};
}

typedef struct { double mean, var, first, total, change; } mk_sens_block_;

/* Per-scramble sufficient statistics. Saltelli et al. (2010), Table 2(b,f): E[(B-mean)(C-A)] for first,
   E[(A-C)^2]/2 for total (Jansen 1999). Keep E[C-A] to apply each pooled sample's own center. */
static inline int mk_sens_blocks_(const mk_sens_design *s, int m, const double *y, int group,
                                 mk_sens_scale_ scale, mk_sens_block_ *blocks)
{
    const size_t stride = ((size_t)s->g + 2) * (size_t)m;
    for (int rep = 0; rep < s->r; rep++) {
        mk_sum first = {0}, total = {0}, change = {0};
        mk_welford v;
        mk_welford_init(&v);
        for (size_t i = 0; i < s->n; i++) {
            const double *row = y + ((size_t)rep * s->n + i) * stride;
            double a = (scalbn(row[0], -scale.exp) - scale.low) / scale.width;
            double b = (scalbn(row[m], -scale.exp) - scale.low) / scale.width;
            double c = (scalbn(row[((size_t)group + 2) * (size_t)m], -scale.exp) - scale.low) / scale.width;
            if (!isfinite(c)) return MK_SENS_RANGE;
            mk_welford_add(&v, a);
            mk_welford_add(&v, b);
            mk_sum_add(&first, b * (c - a));
            mk_sum_add(&total, 0.5 * (c - a) * (c - a));
            mk_sum_add(&change, c - a);
        }
        const double n = (double)s->n;
        blocks[rep] = (mk_sens_block_){v.mean, v.m2 / (2 * n), mk_sum_value(&first) / n,
                                      mk_sum_value(&total) / n, mk_sum_value(&change) / n};
    }
    return MK_SENS_OK;
}

static inline int mk_sens_pooled_(const mk_sens_block_ *blocks, int r, mk_rng *rng, double *first, double *total)
{
    mk_sum within = {0}, f = {0}, t = {0}, change = {0};
    mk_welford means;
    mk_welford_init(&means);
    for (int i = 0; i < r; i++) {
        const mk_sens_block_ *v = blocks + (rng ? (int)mk_rng_below(rng, (uint64_t)r) : i);
        mk_welford_add(&means, v->mean);
        mk_sum_add(&within, v->var);
        mk_sum_add(&f, v->first);
        mk_sum_add(&t, v->total);
        mk_sum_add(&change, v->change);
    }
    /* All blocks have equal size: the common divisor r cancels between numerator and variance. */
    const double den = mk_sum_value(&within) + means.m2;
    if (!(den > 0)) return MK_SENS_CONSTANT;
    *first = (mk_sum_value(&f) - means.mean * mk_sum_value(&change)) / den;
    *total = mk_sum_value(&t) / den;
#if defined(MK_MUTATE) && MK_MUTATE == 3154
    *first = 1 - *first; /* planted fault: first-order complement */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3155
    *total *= 2; /* planted fault: missing half in the total-effect numerator */
#endif
    return isfinite(*first) && isfinite(*total) ? MK_SENS_OK : MK_SENS_RANGE;
}

static inline int mk_sens_limits_(const mk_sens_block_ *blocks, int r, int boot, double level, uint64_t seed,
                                  double *v, mk_sens_index *out)
{
    mk_rng rng;
#if defined(MK_MUTATE) && MK_MUTATE == 3161
    seed = 0; /* planted fault: ignore the bootstrap seed */
#endif
    mk_rng_seed2(&rng, seed, 0);
    for (int i = 0; i < boot; i++) {
        int status = mk_sens_pooled_(blocks, r, &rng, v + i, v + (size_t)boot + i);
        if (status) return status;
    }
    qsort(v, (size_t)boot, sizeof *v, mk_cmp_double);
    qsort(v + boot, (size_t)boot, sizeof *v, mk_cmp_double);
#if defined(MK_MUTATE) && MK_MUTATE == 3162
    level = 0.5; /* planted fault: fixed confidence level */
#endif
    const double tail = 0.5 * (1 - level);
    out->first_lo = mk_quantile_sorted(v, boot, tail);
    out->first_hi = mk_quantile_sorted(v, boot, 1 - tail);
    out->total_lo = mk_quantile_sorted(v + boot, boot, tail);
    out->total_hi = mk_quantile_sorted(v + boot, boot, 1 - tail);
#if defined(MK_MUTATE) && MK_MUTATE == 3160
    out->first_lo = out->first_hi = out->first;
    out->total_lo = out->total_hi = out->total; /* planted fault: suppress sampling uncertainty */
#endif
    return MK_SENS_OK;
}

/* out[o*g+k] holds output o's indices for group k (never clipped). The denominator is the pooled population
   variance of A and B. boot=0 leaves the limits NaN and ignores level. Otherwise boot >= 2, r >= 2 and 0 < level < 1:
   the central percentile limits resample whole independent scrambles, maintaining each A,B,C pairing; they are
   approximate, marginal confidence intervals. The same bootstrap draws are used for every index and output.
   A base output that is constant, or varies by no more than 16 epsilons of its size (the model's own rounding), and a
   zero base variance in a bootstrap resample return CONSTANT for the whole call. An allocation,
   invalid argument, failed model row or unrepresentable result likewise refuses the whole call. Inputs and outputs
   must have the stated lengths and be disjoint. All reductions run in the original order. */
static inline int mk_sens_analyze(const mk_sens_design *s, int m, const double *y, const unsigned char *failed,
                                  int boot, double level, uint64_t seed, mk_sens_index *out)
{
    if (!mk_sens_design_ok_(s) || !out || m < 1 || boot < 0 || boot == 1 ||
        (boot && (!(level > 0 && level < 1) || s->r < 2 || !mk_sens_count_((size_t)boot, 2, sizeof(double)))))
        return MK_SENS_INVALID;
    size_t count = mk_sens_count_((size_t)m, (size_t)s->g, sizeof *out);
    if (!count) return MK_SENS_INVALID;
    int status = mk_sens_values_(s->rows, m, y, failed);
    if (status) return status;
    mk_sens_index *tmp = malloc(count * sizeof *tmp);
    mk_sens_block_ *blocks = malloc((size_t)s->r * sizeof *blocks);
    double *sample = boot ? malloc((size_t)boot * 2 * sizeof *sample) : NULL;
    if (!tmp || !blocks || (boot && !sample)) status = MK_SENS_NOMEM;
    for (int o = 0; o < m && !status; o++) {
#if defined(MK_MUTATE) && MK_MUTATE == 3156
        const double *col = y; /* planted fault: output column zero every time */
#else
        const double *col = y + o;
#endif
        mk_sens_scale_ scale = mk_sens_scale_get_(s, m, col);
        if (scale.flat) {
#if defined(MK_MUTATE) && MK_MUTATE == 3169
            for (int k = 0; k < s->g; k++) tmp[(size_t)o * s->g + k] = (mk_sens_index){0};
            continue; /* planted fault: report defined indices on a constant */
#else
            status = MK_SENS_CONSTANT;
            break;
#endif
        }
        for (int k = 0; k < s->g && !status; k++) {
            mk_sens_index *v = tmp + (size_t)o * s->g + k;
            v->first_lo = v->first_hi = v->total_lo = v->total_hi = (double)NAN;
            status = mk_sens_blocks_(s, m, col, k, scale, blocks);
            if (!status) status = mk_sens_pooled_(blocks, s->r, NULL, &v->first, &v->total);
            if (!status && boot) status = mk_sens_limits_(blocks, s->r, boot, level, seed, sample, v);
        }
    }
    if (!status) memcpy(out, tmp, count * sizeof *out);
    free(sample);
    free(blocks);
    free(tmp);
    return status;
}

static inline size_t mk_morris_rows_(int d, int r, int levels)
{
    if (d < 1 || d == INT_MAX || r < 2 || levels < 2 || levels % 2) return 0;
    size_t rows = mk_sens_count_((size_t)r, (size_t)d + 1, sizeof(double));
    return mk_sens_count_(rows, (size_t)d, sizeof(double)) ? rows : 0;
}

static inline void mk_morris_free(mk_morris_design *s)
{
    if (s) { free(s->step); free(s->x); *s = (mk_morris_design){0}; }
}

/* Morris (1991), section 3: each of r trajectories uses d+1 model runs. Start each coordinate in a uniformly chosen
   pair of levels, choose either direction with equal probability, then visit the inputs in a random permutation.
   With p even levels, the unit grid is k/(p-1), step (p/2)/(p-1). If any input has an infinite endpoint, place all
   levels at (k+1/2)/p instead, so the covered probabilities are [1/(2p),1-1/(2p)], step 1/2. This screens a
   restricted region and does not probe the tails. x has rows r*(d+1) by d. step[rep*d+i] is signed (input+1)
   for transition i to i+1. Free a successful design before reusing the destination. */
static inline int mk_morris_make(mk_morris_design *out, int d, const mk_sens_input *inputs,
                                 int r, int levels, uint64_t seed)
{
    const size_t rows = mk_morris_rows_(d, r, levels);
    if (!out || !rows || !mk_sens_inputs_(inputs, d)) return MK_SENS_INVALID;
    int interior = 0;
    for (int j = 0; inputs && j < d; j++) if (inputs[j].law != MK_SENS_UNIFORM) interior = 1;
    const int half = levels / 2;
    const double denominator = interior ? levels : levels - 1;
    double *x = malloc(rows * (size_t)d * sizeof *x), *other = malloc((size_t)d * sizeof *other);
    int *step = malloc((size_t)r * (size_t)d * sizeof *step);
    int status = x && other && step ? MK_SENS_OK : MK_SENS_NOMEM;
    mk_rng rng;
    mk_rng_seed2(&rng, seed, 0);
    for (int rep = 0; rep < r && !status; rep++) {
        double *point = x + (size_t)rep * ((size_t)d + 1) * (size_t)d;
        int *order = step + (size_t)rep * d;
        for (int j = 0; j < d; j++) {
            const int low = (int)mk_rng_below(&rng, (uint64_t)half);
            const int high = low + half, up = (int)mk_rng_below(&rng, 2);
            const double offset = interior ? 0.5 : 0.0;
            order[j] = up ? j + 1 : -(j + 1);
            point[j] = mk_sens_map_(inputs, j, ((up ? low : high) + offset) / denominator);
            other[j] = mk_sens_map_(inputs, j, ((up ? high : low) + offset) / denominator);
            if (!isfinite(point[j]) || !isfinite(other[j])) { status = MK_SENS_RANGE; break; }
        }
        if (status) break;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3165) /* planted fault: fixed order of moves */
        for (int j = d - 1; j > 0; j--) {
            int k = (int)mk_rng_below(&rng, (uint64_t)j + 1);
            int saved = order[j]; order[j] = order[k]; order[k] = saved;
        }
#endif
        for (int i = 0; i < d; i++) {
            double *next = point + d;
            int j = abs(order[i]) - 1;
            memcpy(next, point, (size_t)d * sizeof *next);
            next[j] = other[j];
            point = next;
        }
    }
    free(other);
    if (status) { free(x); free(step); return status; }
    *out = (mk_morris_design){d, r, levels, rows, half / denominator, x, step};
    return MK_SENS_OK;
}

/* Signed mean, mean absolute effect and sample standard deviation, in model output per unit input probability.
   out[o*d+j] refers to input j and output o. mu_star avoids cancellation when slopes have opposite signs.
   A large sigma can reflect nonlinearity or interactions. A constant output gives zero screening effects. */
static inline int mk_morris_analyze(const mk_morris_design *s, int m, const double *y, const unsigned char *failed,
                                   mk_morris_effect *out)
{
    if (!s || !s->x || !s->step || !s->rows || s->rows != mk_morris_rows_(s->d, s->r, s->levels) ||
        !(s->delta > 0 && s->delta <= 1) || !out || m < 1) return MK_SENS_INVALID;
    const size_t count = mk_sens_count_((size_t)s->d, (size_t)m, sizeof *out);
    if (!count) return MK_SENS_INVALID;
    int status = mk_sens_values_(s->rows, m, y, failed);
    if (status) return status;
    const size_t moves = (size_t)s->r * s->d;
    double *grad = malloc(moves * sizeof *grad);
    mk_morris_effect *tmp = malloc(count * sizeof *tmp);
    if (!grad || !tmp) status = MK_SENS_NOMEM;
    for (int o = 0; o < m && !status; o++) {
        for (size_t i = 0; i < moves; i++) grad[i] = (double)NAN;
        for (int rep = 0; rep < s->r && !status; rep++) {
            size_t row = (size_t)rep * ((size_t)s->d + 1);
            for (int i = 0; i < s->d; i++, row++) {
                int code = s->step[(size_t)rep * s->d + i];
                if (!code || code < -s->d || code > s->d) { status = MK_SENS_INVALID; break; }
                size_t at = (size_t)(abs(code) - 1) * s->r + rep;
                if (!isnan(grad[at])) { status = MK_SENS_INVALID; break; }
                double delta = code > 0 ? s->delta : -s->delta;
#if defined(MK_MUTATE) && MK_MUTATE == 3164
                delta *= 2; /* planted fault: twice the actual step */
#elif defined(MK_MUTATE) && MK_MUTATE == 3166
                delta = s->delta; /* planted fault: unsigned direction */
#endif
                grad[at] = (y[(row + 1) * (size_t)m + o] - y[row * (size_t)m + o]) / delta;
                if (!isfinite(grad[at])) { status = MK_SENS_RANGE; break; }
            }
        }
        for (int j = 0; j < s->d && !status; j++) {
            const double *v = grad + (size_t)j * s->r;
            mk_morris_effect *e = tmp + (size_t)o * s->d + j;
            double scale = 0;
            for (int i = 0; i < s->r; i++) scale = fmax(scale, fabs(v[i]));
            if (scale == 0) { *e = (mk_morris_effect){0}; continue; }
            mk_welford w;
            mk_welford_init(&w);
            mk_sum magnitude = {0};
            for (int i = 0; i < s->r; i++) {
                const double u = v[i] / scale;
                mk_welford_add(&w, u);
#if defined(MK_MUTATE) && MK_MUTATE == 3167
                mk_sum_add(&magnitude, u); /* planted fault: allow signs to cancel */
#else
                mk_sum_add(&magnitude, fabs(u));
#endif
            }
            e->mu = w.mean * scale;
            e->mu_star = (mk_sum_value(&magnitude) / s->r) * scale;
#if defined(MK_MUTATE) && MK_MUTATE == 3168
            e->sigma = sqrt(w.m2 / s->r) * scale; /* planted fault: population divisor */
#else
            e->sigma = mk_welford_sd(&w) * scale;
#endif
            if (!isfinite(e->mu) || !isfinite(e->mu_star) || !isfinite(e->sigma)) status = MK_SENS_RANGE;
        }
    }
    if (!status) memcpy(out, tmp, count * sizeof *out);
    free(tmp);
    free(grad);
    return status;
}
#endif
