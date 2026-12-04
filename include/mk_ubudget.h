/* mathkit: uncertainty of one scalar model. The linear budget uses a central Jacobian at the input
   estimates and the full input correlation matrix. Monte Carlo draws the physical inputs, evaluates the
   same model, and returns a probabilistically symmetric coverage interval (JCGM 100:2008, 101:2008).
   Header only. Link with -lm, compile with -ffp-contract=off. */
#ifndef MK_UBUDGET_H
#define MK_UBUDGET_H
#include "mk_jac.h"
#include "mk_linalg.h"
#include "mk_sens.h"
#include "mk_symeig.h"

enum { MK_UB_OK, MK_UB_INVALID, MK_UB_NOMEM, MK_UB_MODEL, MK_UB_RANGE, MK_UB_JOINT };
enum { MK_UB_NORMAL = MK_SENS_NORMAL, MK_UB_UNIFORM = MK_SENS_UNIFORM,
       MK_UB_TRIANGULAR = MK_SENS_T + 1, MK_UB_ARCSINE, MK_UB_CUSTOM };
enum { MK_UB_UNAVAILABLE = -1, MK_UB_AGREE, MK_UB_DISAGREE };

/* x is the expectation, u the standard deviation, dof >= 1 (possibly +infinity) the reliability
   of u. dof does not choose a sampling law. Names are borrowed; input indices distinguish equal names. */
typedef struct { const char *name; double x, u, dof; int law; } mk_ub_input;
typedef struct { const char *name; int input; double sensitivity, effect, variance; } mk_ub_row;
typedef struct { double estimate, u, dof, k, expanded, low, high, coverage; } mk_ub_gum;
typedef struct { double mean, u, low, high, coverage; } mk_ub_mc;
/* Optional draw of the entire physical vector from the caller's joint distribution; zero on success.
   Use the supplied random stream and supply the same means, standard deviations and correlations to GUM. */
typedef int (*mk_ub_draw)(mk_rng *rng, double *x, int n, void *ctx);

static inline int mk_ub_inputs_(int n, const mk_ub_input *in, const double *corr, double p)
{
    if (!in || n < 1 || (corr && n > 46340) || !(p > 0 && p < 1) ||
        !mk_sens_count_((size_t)n, 4, sizeof(double)) ||
        !mk_sens_count_((size_t)n, 1, sizeof(mk_ub_row))) return 0;
    for (int i = 0; i < n; ++i) {
        if (!in[i].name || !in[i].name[0] || !isfinite(in[i].x) || !isfinite(in[i].u) ||
            !(in[i].u >= 0) || !(in[i].dof >= 1)) return 0;
        switch (in[i].law) {
        case MK_UB_NORMAL: case MK_UB_UNIFORM: case MK_UB_TRIANGULAR:
        case MK_UB_ARCSINE: case MK_UB_CUSTOM: break;
        default: return 0;
        }
    }
    return 1;
}

/* Return a dense B with R = B B^T, or NULL for the identity. The same factor defines the
   propagated variance and the Gaussian draws. Try Cholesky first; a singular correlation
   matrix is legitimate. In the fallback, discard modes within the resolution of the factorization. */
static inline int mk_ub_factor_(int n, const double *r, double **factor)
{
    *factor = NULL;
    if (!r) return MK_UB_OK;
    if (n > 46340 || !mk_sens_count_((size_t)n, (size_t)n, sizeof *r)) return MK_UB_INVALID;
    int dependent = 0;
    for (int i = 0; i < n; ++i) {
        if (r[i*n+i] != 1) return MK_UB_INVALID;
        for (int j = 0; j < i; ++j) {
            const double v = r[i*n+j];
#if defined(MK_MUTATE) && MK_MUTATE == 3730
            if (!(fabs(v) <= 1)) return MK_UB_INVALID; /* planted fault: ignore the upper triangle */
#else
            if (!(fabs(v) <= 1) || v != r[j*n+i]) return MK_UB_INVALID;
#endif
            dependent |= v != 0;
        }
    }
    if (!dependent) return MK_UB_OK;
    const size_t bytes = (size_t)n * (size_t)n * sizeof *r;
    double *b = (double *)malloc(bytes);
    if (!b) return MK_UB_NOMEM;
    memcpy(b, r, bytes);
    if (!mk_chol(b, n)) {
        for (int i = 0; i < n; ++i)
            for (int j = i+1; j < n; ++j) b[i*n+j] = 0;
    } else {
        double *a = (double *)malloc(bytes);
        double *e = (double *)malloc((size_t)n * sizeof *e);
        int status = MK_UB_NOMEM;
        if (a && e) {
            memcpy(a, r, bytes);
            status = mk_sym_eig(a, n, b, e) < 0 ? MK_UB_RANGE : MK_UB_OK;
            /* MADE UP rounding allowance: eight times n eps times the largest eigenvalue. */
            const double tol = status ? 0 : 8 * n * DBL_EPSILON * e[n-1];
            if (!status && e[0] < -tol) status = MK_UB_INVALID;
#if defined(MK_MUTATE) && MK_MUTATE == 3731
            if (status == MK_UB_INVALID) status = MK_UB_OK; /* planted fault: project an indefinite matrix */
#endif
            if (!status)
                for (int j = 0; j < n; ++j) {
                    const double scale = e[j] > tol ? sqrt(e[j]) : 0;
                    for (int i = 0; i < n; ++i) b[i*n+j] *= scale;
                }
        }
        free(e);
        free(a);
        if (status) { free(b); return status; }
    }
    /* R_ij = ±1 requires two identical standardized variables up to sign. Retain that
       identity exactly, including when a decomposition perturbs a null direction. */
    for (int i = 1; i < n; ++i)
        for (int j = 0; j < i; ++j) {
            const double sign = r[i*n+j];
            if (fabs(sign) != 1) continue;
            for (int k = 0; k < n; ++k) {
                if (r[i*n+k] != sign*r[j*n+k]) { free(b); return MK_UB_INVALID; }
                b[i*n+k] = sign*b[j*n+k];
            }
            break;
        }
    *factor = b;
    return MK_UB_OK;
}

static inline int mk_ub_rank_(const void *a, const void *b)
{
    const mk_ub_row *x = (const mk_ub_row *)a, *y = (const mk_ub_row *)b;
    const double ax = fabs(x->variance), ay = fabs(y->variance);
#if defined(MK_MUTATE) && MK_MUTATE == 3723
    if (ax != ay) return ax < ay ? -1 : 1; /* planted fault: smallest first */
#else
    if (ax != ay) return ax > ay ? -1 : 1;
#endif
    return (x->input > y->input) - (x->input < y->input);
}

/* a_i = c_i u_i, v = B^T a, uc = ||v||. Split each covariance term in half between
   its two inputs: row i gets a_i (B v)_i, including its sign. Independent variances add in
   Welch-Satterthwaite. An estimated joint covariance from one set of repeated observations
   has one df for the projected quantity, supplied explicitly as joint_dof. */
static inline int mk_ub_linear_(int n, const mk_ub_input *in, const double *corr, const double *b,
                               double joint_dof, mk_ub_row *rows, long double *v, mk_ub_gum *g)
{
    long double scale = 0;
    int coupled = 0;
    for (int i = 0; i < n; ++i) {
        scale = fmaxl(scale, fabsl((long double)rows[i].effect));
        if (b && !coupled && rows[i].effect != 0)
            for (int j = 0; j < i; ++j)
                if (rows[j].effect != 0 && corr[i*n+j] != 0) { coupled = 1; break; }
    }
    /* An inactive variable cannot alter the df of a measured input. Even a rounding error
       from factoring their correlation can otherwise lower the integer used in the t interval. */
    if (!coupled) b = NULL;
    long double norm2 = 0, denom = 0;
    int missing_df = 0;
    for (int i = 0; i < n; ++i) {
        long double t = (long double)rows[i].effect;
        if (b) {
            t = 0;
            for (int j = 0; j < n; ++j) t += (long double)b[j*n+i] * (long double)rows[j].effect;
        }
        v[i] = scale ? t / scale : 0;
        norm2 += v[i] * v[i];
    }
    for (int i = 0; i < n; ++i) {
        const long double ai = scale ? (long double)rows[i].effect / scale : 0;
        long double t = v[i];
        if (b) {
            t = 0;
            for (int j = 0; j < n; ++j) {
                t += (long double)b[i*n+j] * v[j];
                if (j != i && ai != 0 && rows[j].effect != 0 && corr[i*n+j] != 0 &&
                    isfinite(in[i].dof)) missing_df = 1;
            }
        }
        const long double variance = (t * (long double)rows[i].effect) * scale;
        rows[i].variance = (double)variance;
#if defined(MK_MUTATE) && MK_MUTATE == 3722
        rows[i].variance = fabs(rows[i].variance); /* planted fault: cancellation credited as reinforcement */
#endif
        if (!isfinite(rows[i].variance) ||
            (rows[i].variance == 0 && rows[i].effect != 0 && (!b || t != 0))) return MK_UB_RANGE;
        const long double a2 = ai * ai;
#if defined(MK_MUTATE) && MK_MUTATE == 3724
        denom += a2 / (long double)in[i].dof; /* planted fault: second rather than fourth power */
#else
        denom += a2 * a2 / (long double)in[i].dof;
#endif
    }
    g->u = (double)(sqrtl(norm2) * scale);
    if (!isfinite(g->u)) return MK_UB_RANGE;
    g->dof = (double)INFINITY;
    if (norm2 != 0) {
        if (joint_dof != 0) g->dof = joint_dof;
        else if (missing_df) g->dof = (double)NAN;
        else if (denom > 0) g->dof = (double)((norm2 / denom) * norm2);
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3726
    if (isnan(g->dof)) g->dof = (double)INFINITY; /* planted fault: invent known covariance */
#endif
    if (isnan(g->dof)) {
        g->k = g->expanded = g->low = g->high = (double)NAN;
        return MK_UB_OK;
    }
    /* Truncation to the lower integer as in G.4.1 note 1 and H.1.6. Use the small tail
       directly so that a coverage immediately below 1 still has a finite normal quantile. */
    const double df = floor(g->dof);
#if defined(MK_MUTATE) && MK_MUTATE == 3725
    g->k = -mk_t_quantile((1 - g->coverage) / 2, (double)INFINITY); /* planted fault: all df infinite */
#else
    g->k = -mk_t_quantile((1 - g->coverage) / 2, df);
#endif
    (void)df;
    if (!(g->k > 0) || !isfinite(g->k)) return MK_UB_RANGE;
    g->expanded = g->k * g->u;
#if defined(MK_MUTATE) && MK_MUTATE == 3727
    g->expanded = g->u; /* planted fault: one standard uncertainty at every coverage */
#endif
    g->low = g->estimate - g->expanded;
    g->high = g->estimate + g->expanded;
    return isfinite(g->low) && isfinite(g->high) ? MK_UB_OK : MK_UB_RANGE;
}

/* corr is NULL (independent) or n*n row-major. joint_dof = 0 uses the individual df.
   If a finite-df active component correlates with another active component and joint_dof is
   unknown, u and the rows are returned; the df and coverage fields k,expanded,low,high are NaN.
   jac is passed to mk_jac_cen. rows[n] are ordered by decreasing absolute variance contribution,
   ties by input index. All destinations must be disjoint and are untouched on nonzero return. */
static inline int mk_ubudget_gum(mk_vecfn f, void *ctx, int n, const mk_ub_input *in,
                                const double *corr, double joint_dof, double coverage,
                                const mk_jac_opts *jac, mk_ub_gum *out, mk_ub_row *rows)
{
    if (!f || !out || !rows || (joint_dof != 0 && !(joint_dof >= 1)) ||
        !mk_ub_inputs_(n, in, corr, coverage)) return MK_UB_INVALID;
    double *factor;
    int status = mk_ub_factor_(n, corr, &factor);
    if (status) return status;
    double *x = (double *)malloc(((size_t)n * 3 + 2) * sizeof *x);
    long double *v = (long double *)malloc((size_t)n * sizeof *v);
    mk_ub_row *tmp = (mk_ub_row *)calloc((size_t)n, sizeof *tmp);
    mk_ub_gum g = {0};
    g.coverage = coverage;
    if (!x || !v || !tmp) status = MK_UB_NOMEM;
    if (!status) {
        for (int i = 0; i < n; ++i) x[i] = in[i].x;
        if (mk_jac_args_(1, n, x, jac, MK_JAC_REL_CEN) < 0) status = MK_UB_INVALID;
        else {
            f(x, &g.estimate, ctx);
            if (!isfinite(g.estimate) || mk_jac_cen(f, ctx, 1, n, x, x+n, jac, x+2*(size_t)n))
                status = MK_UB_MODEL;
        }
    }
    for (int i = 0; !status && i < n; ++i) {
        tmp[i].name = in[i].name;
        tmp[i].input = i;
#if defined(MK_MUTATE) && MK_MUTATE == 3720
        tmp[i].sensitivity = fabs(x[n+(size_t)i]); /* planted fault: derivative sign discarded */
#else
        tmp[i].sensitivity = x[n+(size_t)i];
#endif
        tmp[i].effect = tmp[i].sensitivity * in[i].u;
#if defined(MK_MUTATE) && MK_MUTATE == 3721
        tmp[i].effect = tmp[i].sensitivity; /* planted fault: ignore input uncertainty */
#endif
        if (!isfinite(tmp[i].effect) ||
            (tmp[i].effect == 0 && tmp[i].sensitivity != 0 && in[i].u != 0)) status = MK_UB_RANGE;
    }
    if (!status) status = mk_ub_linear_(n, in, corr, factor, joint_dof, tmp, v, &g);
    if (!status) {
        qsort(tmp, (size_t)n, sizeof *tmp, mk_ub_rank_);
        memcpy(rows, tmp, (size_t)n * sizeof *rows);
        *out = g;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3738
    else out->u = 0; /* planted fault: publish a partial linear budget on refusal */
#endif
    free(tmp);
    free(v);
    free(x);
    free(factor);
    return status;
}

/* Centered unit-variance marginal draws. Normal and rectangular inputs share the quantile
   maps used for sensitivity analysis; the triangular quantile and sinusoidal phase follow
   JCGM 101:2008 sections 6.4.5 and 6.4.6. */
static inline double mk_ub_unit_(int law, mk_rng *rng)
{
    const double p = mk_rng_u53(rng);
    if (law == MK_UB_TRIANGULAR) {
#if defined(MK_MUTATE) && MK_MUTATE == 3729
        return mk_lerp(-sqrt(6), sqrt(6), p); /* planted fault: a rectangle of the same width */
#else
        return sqrt(6) * (p < 0.5 ? sqrt(2*p)-1 : 1-sqrt(2*(1-p)));
#endif
    }
    if (law == MK_UB_ARCSINE) return -sqrt(2) * cos(MK_RNG_PI*p);
    const mk_sens_input s = law == MK_UB_NORMAL ? (mk_sens_input){MK_SENS_NORMAL, 0, 1} :
                                                 (mk_sens_input){MK_SENS_UNIFORM, -sqrt(3), sqrt(3)};
    return mk_sens_map_(&s, 0, p);
}

/* For nonzero correlation the built-in joint law is Gaussian on the correlated inputs.
   Other independent marginals can be included. Marginals and Pearson correlations alone
   do not specify a general joint distribution; the caller supplies its draw in that case. */
static inline int mk_ub_builtin_(int n, const mk_ub_input *in, const double *r)
{
    for (int i = 0; i < n; ++i) {
        if (in[i].u == 0) continue;
        if (in[i].law == MK_UB_CUSTOM) return MK_UB_JOINT;
        if (r && in[i].law != MK_UB_NORMAL)
            for (int j = 0; j < n; ++j)
                if (i != j && in[j].u != 0 && r[i*n+j] != 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3733
                    continue; /* planted fault: discard dependence of non-Gaussian marginals */
#else
                    return MK_UB_JOINT;
#endif
                }
    }
    return MK_UB_OK;
}

static inline int mk_ub_generate_(int n, const mk_ub_input *in, const double *b, mk_rng *rng,
                                  double *x, double *z)
{
    if (b)
        for (int i = 0; i < n; ++i) z[i] = mk_rng_gauss(rng);
    for (int i = 0; i < n; ++i) {
        if (in[i].u == 0) { x[i] = in[i].x; continue; }
        double dev;
        if (b && in[i].law == MK_UB_NORMAL) {
            mk_sum t = {0, 0};
            for (int j = 0; j < n; ++j) mk_sum_add(&t, b[i*n+j] * z[j]);
            dev = mk_sum_value(&t);
#if defined(MK_MUTATE) && MK_MUTATE == 3732
            dev = z[i]; /* planted fault: sample independent normals */
#endif
        } else dev = mk_ub_unit_(in[i].law, rng);
        x[i] = fma(in[i].u, dev, in[i].x);
        if (!isfinite(x[i])) return MK_UB_RANGE;
    }
    return MK_UB_OK;
}

/* Fixed number of independent trials. Select the two order statistics in JCGM 101, 7.7.2:
   q = round(p M), one-based r = ceil((M-q)/2), endpoints y[r],y[r+q]. Require 1 <= q < M.
   The seed fixes the serial draw order. A failed/nonfinite model or joint draw is refused
   in full. No output is published until both order statistics and moments exist. */
static inline int mk_ubudget_mc(mk_vecfn f, void *ctx, int n, const mk_ub_input *in,
                               const double *corr, mk_ub_draw draw, void *draw_ctx,
                               double coverage, size_t trials, uint64_t seed, mk_ub_mc *out)
{
    if (!f || !out || trials < 2 || trials > (size_t)LONG_MAX ||
        !mk_sens_count_(trials, 1, sizeof(double)) || !mk_ub_inputs_(n, in, corr, coverage)) return MK_UB_INVALID;
    const size_t q = (size_t)round(coverage * (double)trials);
    if (!q || q >= trials) return MK_UB_INVALID;
    double *factor;
    int status = mk_ub_factor_(n, corr, &factor);
    if (status) return status;
    if (!draw) status = mk_ub_builtin_(n, in, factor ? corr : NULL);
    if (status) { free(factor); return status; }

    double *x = (double *)malloc((size_t)n * 2 * sizeof *x);
    double *y = (double *)malloc(trials * sizeof *y);
    if (!x || !y) status = MK_UB_NOMEM;
    mk_rng rng;
#if defined(MK_MUTATE) && MK_MUTATE == 3728
    seed = 0; /* planted fault: ignore the seed */
#endif
    mk_rng_seed2(&rng, seed, 0);
    double maxabs = 0;
    for (size_t i = 0; !status && i < trials; ++i) {
        if (draw) {
            if (draw(&rng, x, n, draw_ctx)) status = MK_UB_MODEL;
            for (int j = 0; !status && j < n; ++j)
                if (!isfinite(x[j])) status = MK_UB_MODEL;
        } else status = mk_ub_generate_(n, in, factor, &rng, x, x+n);
        if (!status) {
            f(x, y+i, ctx);
            if (!isfinite(y[i])) {
#if defined(MK_MUTATE) && MK_MUTATE == 3734
                y[i] = 0; /* planted fault: replace a failed trial */
#else
                status = MK_UB_MODEL;
#endif
            }
            maxabs = fmax(maxabs, fabs(y[i]));
        }
    }
    if (!status) {
        /* Scale by an exact power of two before accumulating squared deviations. */
        const int e = maxabs ? ilogb(maxabs) : 0;
        mk_welford w;
        mk_welford_init(&w);
        for (size_t i = 0; i < trials; ++i) mk_welford_add(&w, scalbn(y[i], -e));
        const size_t lo = (trials-q-1)/2;
        mk_ub_mc m;
        m.mean = scalbn(w.mean, e);
#if defined(MK_MUTATE) && MK_MUTATE == 3736
        m.u = scalbn(sqrt(w.m2 / (double)trials), e); /* planted fault: population divisor */
#else
        m.u = scalbn(mk_welford_sd(&w), e);
#endif
        m.low = mk_select(y, (long)trials, (long)lo);
        m.high = mk_select(y, (long)trials, (long)(lo+q));
#if defined(MK_MUTATE) && MK_MUTATE == 3735
        m.low = mk_select(y, (long)trials, (long)(lo+1)); /* planted fault: one-based lower rank */
#endif
        m.coverage = coverage;
        if (isfinite(m.mean) && isfinite(m.u)) *out = m;
        else status = MK_UB_RANGE;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3739
    if (status) out->mean = 0; /* planted fault: publish a partial Monte Carlo result */
#endif
    free(y);
    free(x);
    free(factor);
    return status;
}

/* Both endpoints must agree within tol, an absolute tolerance in output units (JCGM 101,
   8.1). A difference can arise from curvature, distribution shape, uncertainty in u or
   finite sampling. This fixed-trial comparison does not certify Monte Carlo convergence. */
static inline int mk_ubudget_compare(const mk_ub_gum *g, const mk_ub_mc *m, double tol)
{
    if (!g || !m || !(tol >= 0) || !isfinite(tol) || !(g->coverage > 0 && g->coverage < 1) ||
        g->coverage != m->coverage || !isfinite(g->low) || !isfinite(g->high) ||
        !isfinite(m->low) || !isfinite(m->high) || g->low > g->high || m->low > m->high)
        return MK_UB_UNAVAILABLE;
    const double low = fabs(g->low-m->low), high = fabs(g->high-m->high);
#if defined(MK_MUTATE) && MK_MUTATE == 3737
    return low <= tol || high <= tol ? MK_UB_AGREE : MK_UB_DISAGREE; /* planted fault: either end */
#else
    return low <= tol && high <= tol ? MK_UB_AGREE : MK_UB_DISAGREE;
#endif
}
#endif
