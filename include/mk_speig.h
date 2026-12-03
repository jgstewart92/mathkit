/* mathkit: the smallest algebraic eigenpairs of a real symmetric sparse pencil L x = lambda M x.
   L may have either sign; for the longest diffusion wavelengths use the positive stiffness -Delta.
   M must be positive definite. Both matrices use full sorted CSR, with matching transpose entries.
   Knyazev (2001), Algorithm 5.1: Rayleigh-Ritz in the span of the current vectors, preconditioned
   residuals and previous search directions. Converged blocks become M-orthogonal constraints.
   Only the active block sets the size of the dense projected problem. */
#ifndef MK_SPEIG_H
#define MK_SPEIG_H
#include "mk_sparse.h"
#include "mk_rng.h"
#include "mk_symeig.h"
#include "mk_linalg.h"

static inline int mk_speig_matrix_(const mk_csr *a, int mass, double *norm, int *unit)
{
    int n = a->n;
    if (!a->rowptr || a->rowptr[0] != 0) return -1;
    for (int i = 0; i < n; ++i)
        if (a->rowptr[i + 1] < a->rowptr[i]) return -1;
    if (a->rowptr[n] && (!a->col || !a->val)) return -1;
    *unit = 1;
    *norm = 0;
    for (int i = 0; i < n; ++i) {
        int prev = -1;
        double diag = 0, sum = 0;
        for (int e = a->rowptr[i]; e < a->rowptr[i + 1]; ++e) {
            int j = a->col[e];
            double v = a->val[e];
#if defined(MK_MUTATE) && MK_MUTATE == 2772
            if (j < 0 || j < prev || j >= n || !isfinite(v)) return -1;
#else
            if (j <= prev || j >= n || !isfinite(v)) return -1;
#endif
            prev = j;
            if (j == i) diag = v;
            if (j != i && v != 0) *unit = 0;
            sum += fabs(v);
        }
        if (mass && !(diag > 0)) return -1;
        if (diag != 1) *unit = 0;
        if (!isfinite(sum)) return -1;
        *norm = fmax(*norm, sum);
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 2771)
    for (int i = 0; i < n; ++i)
        for (int e = a->rowptr[i]; e < a->rowptr[i + 1]; ++e) {
            int j = a->col[e];
            if (i == j || a->val[e] == 0) continue;
            int lo = a->rowptr[j], hi = a->rowptr[j + 1];
            while (lo < hi) {
                int mid = lo + (hi - lo) / 2;
                if (a->col[mid] < i) lo = mid + 1;
                else hi = mid;
            }
            if (lo == a->rowptr[j + 1] || a->col[lo] != i || a->val[e] != a->val[lo]) return -1;
        }
#endif
    return 0;
}

/* Apply the mass to v. An identity mass has exactly the same product without a copy. */
static inline const double *mk_speig_mass_(const mk_csr *m, int unit, const double *v, double *mv)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2761
    unit = 1;
#endif
    if (unit) return v;
    mk_csr_matvec(m, v, mv);
    return mv;
}

static inline void mk_speig_axpy_(int n, double a, const double *x, double *y)
{
    for (int i = 0; i < n; ++i) y[i] += a * x[i];
}

/* Classical Gram-Schmidt twice in the mass inner product. Collect all coefficients before
   changing v: for an identity mass the dual and primal vectors share the same storage.
   Return 1 for a unit vector, 0 for a dependent direction, -1 for a bad metric or arithmetic. */
static inline int mk_speig_orth_(const mk_csr *m, int unit, double *v, double *mv, const double *locks,
                                 int nl, const double *basis, int nb, double *coeff)
{
    int n = m->n;
#if defined(MK_MUTATE) && MK_MUTATE == 2765
    nl = 0;
#endif
    double peak = mk_absmax_blk_(v, 0, n);
    if (peak == 0) {
        for (int i = 0; i < n; ++i) if (!isfinite(v[i])) return -1;
        return 0;
    }
    if (!isfinite(peak)) return -1;
    for (int i = 0; i < n; ++i) v[i] /= peak;
    double first = 0;
    for (int pass = 0; pass < 3; ++pass) {
        const double *dual = mk_speig_mass_(m, unit, v, mv);
        double energy = mk_dot_(v, dual, n);
        if (!isfinite(energy)) return -1;
        if (pass == 0) {
            if (!(energy > 0)) return -1;
            first = energy;
        } else if (energy <= first * (64 * DBL_EPSILON) * (64 * DBL_EPSILON)) {
            return energy < -first * (64 * DBL_EPSILON) ? -1 : 0;
        }
        if (pass == 2 || (nl == 0 && nb == 0)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2766
            double inv = 1 / energy;
#else
            double inv = 1 / sqrt(energy);
#endif
            for (int i = 0; i < n; ++i) v[i] *= inv;
            return 1;
        }
        for (int j = 0; j < nl; ++j) coeff[j] = mk_dot_(locks + (size_t)j*n, dual, n);
        for (int j = 0; j < nb; ++j) coeff[nl+j] = mk_dot_(basis + (size_t)j*n, dual, n);
        for (int j = 0; j < nl; ++j) mk_speig_axpy_(n, -coeff[j], locks + (size_t)j*n, v);
        for (int j = 0; j < nb; ++j) mk_speig_axpy_(n, -coeff[nl+j], basis + (size_t)j*n, v);
    }
    return -1;
}

/* Use fresh sparse products both in the projection and in the stopping test. Keeping just
   the trial vectors, instead of also retaining L and M images of every locked vector,
   bounds memory when the requested number greatly exceeds the working block width. */
static inline int mk_speig_ritz_(const mk_csr *l, double *s, int d, int b, double *h, double *c,
                                 double *theta, double *next, double *p, double *w)
{
    int n = l->n;
    for (int j = 0; j < d; ++j) {
        mk_csr_matvec(l, s + (size_t)j*n, w);
        for (int i = 0; i <= j; ++i) h[i*d+j] = mk_dot_(s + (size_t)i*n, w, n);
    }
    if (mk_sym_eig(h, d, c, theta) < 0) return -1;
    for (int j = 0; j < b; ++j) {
#if defined(MK_MUTATE) && MK_MUTATE == 2760
        int col = d - 1 - j;
#else
        int col = j;
#endif
        double *pj = p + (size_t)j*n, *xj = next + (size_t)j*n;
        memset(pj, 0, (size_t)n * sizeof *pj);
        for (int i = b; i < d; ++i) mk_speig_axpy_(n, c[i*d+col], s + (size_t)i*n, pj);
#if defined(MK_MUTATE) && MK_MUTATE == 2767
        memset(xj, 0, (size_t)n * sizeof *xj);
#else
        memcpy(xj, pj, (size_t)n * sizeof *xj);
#endif
        for (int i = 0; i < b; ++i) mk_speig_axpy_(n, c[i*d+col], s + (size_t)i*n, xj);
    }
    memcpy(s, next, (size_t)b * n * sizeof *s);
    return 0;
}

static inline int mk_speig_resid_(const mk_csr *l, const mk_csr *m, int unit, double ln, double mn,
                                  const double *x, double *ax, double *mx, double *value, double *error)
{
    int n = l->n;
    mk_csr_matvec(l, x, ax);
    const double *dual = mk_speig_mass_(m, unit, x, mx);
    double den = mk_dot_(x, dual, n);
    if (!(den > 0) || !isfinite(den)) return -1;
    *value = mk_dot_(x, ax, n) / den;
#if defined(MK_MUTATE) && MK_MUTATE == 2774
    *value = fabs(*value);
#endif
    if (!isfinite(*value)) return -1;
    mk_speig_axpy_(n, -*value, dual, ax);
    double scale = ln + fabs(*value)*mn;
    if (!isfinite(scale)) return -1;
    double r = mk_norm_(ax, n), xn = mk_norm_(x, n);
#if defined(MK_MUTATE) && MK_MUTATE == 2775
    *error = (r / xn) / scale;
#else
    *error = scale > 0 ? (r / xn) / scale : r;
#endif
    return isfinite(*error) ? 0 : -1;
}

/* A trial space spanning all coordinates needs only one Rayleigh-Ritz extraction.
   Cholesky M=F F^T reduces its pencil to F^-1 L F^-T; back-substitution restores x. */
static inline int mk_speig_full_(const mk_csr *l, const mk_csr *m, int unit, int k, double ln, double mn,
                                 double tol, double *values, double *vectors, double *worst)
{
    int n = l->n, status = -1;
    size_t square = (size_t)n*n;
    double *mem = calloc(3*square + 3*(size_t)n, sizeof *mem);
    if (!mem) return -1;
    double *f = mem, *h = f+square, *v = h+square, *theta = v+square, *ax = theta+n, *mx = ax+n;
    for (int i = 0; i < n; ++i) {
        for (int e = l->rowptr[i]; e < l->rowptr[i+1]; ++e) h[i*n+l->col[e]] = l->val[e];
        for (int e = m->rowptr[i]; e < m->rowptr[i+1]; ++e) f[i*n+m->col[e]] = m->val[e];
    }
    if (mk_chol(f, n)) goto finish;
    for (int i = 0; i < n; ++i) {
        for (int p = 0; p < i; ++p)
            mk_speig_axpy_(n, -f[i*n+p], h+p*n, h+i*n);
        for (int j = 0; j < n; ++j) h[i*n+j] /= f[i*n+i];
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double sum = h[i*n+j];
            for (int p = 0; p < j; ++p) sum -= h[i*n+p]*f[j*n+p];
#if defined(MK_MUTATE) && MK_MUTATE == 2768
            h[i*n+j] = sum;
#else
            h[i*n+j] = sum / f[j*n+j];
#endif
        }
    if (mk_sym_eig(h, n, v, theta) < 0) goto finish;
    *worst = 0;
    for (int j = 0; j < k; ++j) {
        double *x = vectors + (size_t)j*n;
        for (int i = n-1; i >= 0; --i) {
            double sum = v[i*n+j];
            for (int p = i+1; p < n; ++p) sum -= f[p*n+i]*x[p];
#if defined(MK_MUTATE) && MK_MUTATE == 2769
            x[i] = sum;
#else
            x[i] = sum / f[i*n+i];
#endif
        }
        double error;
        if (mk_speig_resid_(l, m, unit, ln, mn, x, ax, mx, values+j, &error)) goto finish;
        *worst = fmax(*worst, error);
    }
    status = *worst <= tol ? 0 : 1;
finish:
    free(mem);
    return status;
}

/* Return 0 with k ascending values and k consecutive, length-n M-orthonormal vectors.
   block (1..n) controls workspace; a width larger than k gives guard vectors. seed starts
   each new block using mk_rng. pc may be NULL (identity) or a positive definite inverse
   preconditioner such as mk_amg_pc on a regularized stiffness. A singular L needs no shift.
   tol > 0 bounds ||Lx-lambda Mx||2 / ((||L||inf+|lambda| ||M||inf)||x||2); a zero
   pencil has zero residual. maxit >= 0 counts block updates across the call. Optional
   iters and residual give the updates and largest returned error (active error on limit).
   Return 1 on an iteration limit or stalled trial space, -1 on invalid arguments, a
   detected bad metric, callback failure, unavailable memory or nonfinite arithmetic.
   Only status 0 defines all k pairs. SPD of M outside the visited space is a precondition.
   mk_speig_start reads the first nguess columns of vectors as prior low modes, in order,
   to continue a previous solve. Independent finite starts must collectively overlap the
   wanted eigenspace. A trial subspace entirely in another invariant subspace can return
   those modes instead. Remaining columns start from the seed. A complete coordinate
   trial space (block == n) needs no starting vectors.
   All output storage must be disjoint from the inputs and each other. */
static inline int mk_speig_start(const mk_csr *l, const mk_csr *m, int k, int block, uint64_t seed, int nguess,
                           mk_op_fn *pc, void *ctx, double tol, int maxit, double *values,
                           double *vectors, int *iters, double *residual)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2773
    tol = fabs(tol);
#endif
    if (!l || !m || l->n != m->n || k < 1 || nguess < 0 || nguess > k || block < 1 || k > l->n || block > l->n ||
        !(tol > 0) || !isfinite(tol) || maxit < 0 || !values || !vectors) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2778
    if (block < k) return -1;
#endif
    int n = l->n, updates = 0, unit, dummy;
    long lim = 3L * block;
    int maxdim = lim < n ? (int)lim : n;
    if (maxdim > 46340 || (size_t)k > SIZE_MAX / sizeof(double) / (size_t)n) return -1;
    uintptr_t a = (uintptr_t)values, bptr = (uintptr_t)vectors;
    if (a <= bptr ? bptr-a < (size_t)k*sizeof(double) : a-bptr < (size_t)n*k*sizeof(double)) return -1;
    double ln, mn, worst = 0, locked_error = 0;
    if (mk_speig_matrix_(l, 0, &ln, &dummy) || mk_speig_matrix_(m, 1, &mn, &unit)) return -1;
    int status = -1;
    if (block == n) {
        status = mk_speig_full_(l, m, unit, k, ln, mn, tol, values, vectors, &worst);
    } else {
        size_t square = (size_t)maxdim*maxdim, bw = (size_t)block*n;
        double *mem = calloc(((size_t)maxdim+2)*n + 2*bw + 2*square + 3*(size_t)maxdim + k, sizeof *mem);
        if (!mem) return -1;
        double *s = mem, *next = s+(size_t)maxdim*n, *p = next+bw, *ax = p+bw, *mx = ax+n;
        double *h = mx+n, *c = h+square, *theta = c+square, *lambda = theta+maxdim, *coeff = lambda+maxdim;
        mk_rng rng;
#if defined(MK_MUTATE) && MK_MUTATE == 2764
        seed = 1;
#endif
        mk_rng_seed(&rng, seed, 0);
        for (int held = 0; held < k;) {
            int width = block < n-held ? block : n-held;
            int want = width < k-held ? width : k-held;
            double goal = tol;
            if (held+want < k) goal = fmin(tol, fmax(8*DBL_EPSILON, tol/(4*sqrt((double)k))));
            for (int j = 0; j < width; ++j) {
                double *x = s + (size_t)j*n;
                if (held+j < nguess) memcpy(x, vectors+(size_t)(held+j)*n, (size_t)n*sizeof *x);
                else for (int i = 0; i < n; ++i) x[i] = 2*mk_rng_u53(&rng) - 1;
                if (mk_speig_orth_(m, unit, x, mx, vectors, held, s, j, coeff) != 1) goto clean;
            }
            if (mk_speig_ritz_(l, s, width, width, h, c, theta, next, p, ax)) goto clean;
            for (;;) {
                int d = width;
                worst = 0;
                for (int j = 0; j < width; ++j) {
                    double *x = s + (size_t)j*n, error;
                    if (mk_speig_resid_(l, m, unit, ln, mn, x, ax, mx, lambda+j, &error)) goto clean;
                    if (j < want) worst = fmax(worst, error);
                    if (error <= goal || updates == maxit || d == n-held) continue;
                    double *w = s + (size_t)d*n;
                    if (pc) {
                        if (pc(ctx, ax, w)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2763
                            status = 1;
#endif
                            goto clean;
                        }
                    } else memcpy(w, ax, (size_t)n*sizeof *w);
                    int added = mk_speig_orth_(m, unit, w, mx, vectors, held, s, d, coeff);
                    if (added < 0) goto clean;
                    d += added;
                }
                if (worst <= goal) break;
                if (updates == maxit) {
#if defined(MK_MUTATE) && MK_MUTATE == 2762
                    status = 0;
#else
                    status = 1;
#endif
                    goto clean;
                }
                for (int j = 0; j < width && d < n-held; ++j) {
                    double *q = s + (size_t)d*n;
                    memcpy(q, p + (size_t)j*n, (size_t)n*sizeof *q);
                    int added = mk_speig_orth_(m, unit, q, mx, vectors, held, s, d, coeff);
                    if (added < 0) goto clean;
                    d += added;
                }
                if (d == width) { status = 1; goto clean; }
                if (mk_speig_ritz_(l, s, d, width, h, c, theta, next, p, ax)) goto clean;
                ++updates;
                for (int j = 0; j < width; ++j)
                    if (mk_speig_orth_(m, unit, s+(size_t)j*n, mx, vectors, held, s, j, coeff) != 1) goto clean;
            }
            memcpy(vectors+(size_t)held*n, s, (size_t)want*n*sizeof *s);
            memcpy(values+held, lambda, (size_t)want*sizeof *lambda);
            held += want;
            locked_error = fmax(locked_error, worst);
        }
        worst = locked_error;
        status = 0;
clean:
        free(mem);
    }
    if (status == 0) {
        for (int i = 0; i < k; ++i) {
            int best = i;
            for (int j = i+1; j < k; ++j) if (values[j] < values[best]) best = j;
            if (best == i) continue;
            double tmp = values[i]; values[i] = values[best]; values[best] = tmp;
            for (int j = 0; j < n; ++j) {
                double *u = vectors + (size_t)i*n, *v = vectors + (size_t)best*n;
                tmp = u[j]; u[j] = v[j]; v[j] = tmp;
            }
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2776
        if (k > 1) values[1] = values[0];
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2779
    if (iters) *iters = 0;
#else
    if (iters) *iters = updates;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2770
    if (residual) *residual = 0;
#else
    if (residual) *residual = worst;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2777
    if (status == 0 && k > 1 && fabs(values[1]-values[0]) <= tol*ln) return -1;
#endif
    return status;
}
/* Start all trial vectors from seed. */
static inline int mk_speig(const mk_csr *l, const mk_csr *m, int k, int block, uint64_t seed,
                           mk_op_fn *pc, void *ctx, double tol, int maxit, double *values,
                           double *vectors, int *iters, double *residual)
{
    return mk_speig_start(l, m, k, block, seed, 0, pc, ctx, tol, maxit, values, vectors, iters, residual);
}
#endif
