/* mathkit: restarted GMRES and the Chebyshev smoother.

   mk_gmres_op    GMRES(m), right-preconditioned and restarted (Saad and Schultz 1986), on a caller's operator A and
                  preconditioner M (mk_op_fn callbacks, mk_sparse.h): matrix-free, as a Jacobian-free Newton-Krylov solve
                  uses it. Each cycle orthogonalizes by modified Gram-Schmidt and solves its least-squares problem by
                  Givens rotations; x += M V y ends the cycle, and the next starts from the true residual b - A x.
   mk_gmres       the same on an mk_csr matrix with mk_sparse.h's preconditioners (MK_PC_NONE, _JACOBI, _BJACOBI3, _IC0).
   mk_cheb_*      a Chebyshev polynomial in D^-1 A (D = diag A) over [hi / ratio, hi], hi = boost lmax, lmax the largest
                  eigenvalue of D^-1 A estimated by power iterations from a fixed start in which every mode is present (each
                  index hashed into [0.5, 1.5)), and boost lifts it. The estimate can end on either side of lmax (D^-1 A
                  is not symmetric when the diagonal varies: 1.4 % above it for [[1, 0.1], [0.1, 100.75]]), and far under
                  it when the top mode is faint in the start (a 2 x 2 piece on two indices whose start values are 1e-3
                  apart, n 2000: 1.53 for 1.99 at 30 iterations, 1.99 at 300); hi then stops under the spectrum. A smoother
                  (from zero or from x), and from zero a fixed linear operator, so a preconditioner (mk_cheb_pc), symmetric
                  positive definite for a symmetric positive-definite A whose spectrum lies under hi (indefinite on the
                  modes above it at even degrees; more power_its, a larger boost, or C->lmax set after mk_cheb_init, as to
                  D^-1 A's Gershgorin bound, keep it there). mk_amg.h smooths with it.

   GMRES's stop: |b - A x| <= max(rtol |b|, atol). Its residual never grows within a cycle (it is the least-squares
   minimum), so the step it returns lowers |b - A x| however unsymmetric or indefinite A is. A cycle ends when its
   recurrence's residual reaches the target, and b - A x is formed after every cycle: the recurrence equals it in exact
   arithmetic only (a nearly dependent column of a singular A can take it under the least-squares minimum). It stops at
   the first of: a cycle's start within the target (0, the true residual), maxit products in all (1), a cycle whose start
   did not lower the true residual below the last cycle's (1: GMRES stalled); at either 1, when the last cycle raised it,
   as on a singular operator with b outside its range, x goes back to that cycle's start and the residual reported is that
   start's; the column of a singular operator (A M v = 0: the cycle ends without it, and the stall rule stops the next),
   or -1 for a callback's
   failure, a non-finite residual or answer, a bad argument or no memory. A new Krylov vector under 1e-14 of its column
   |A M v_j| ends the cycle (the space is exhausted), and a column whose rotated part is under 1e-14 of it is left out
   (A M v_j in the span of the last ones, as on a singular A); both are relative to the column, so A's units do not matter. With x all zero the first residual is b itself: A is not applied.

   The solve works in units of 2^e, e the exponent of b's largest entry: any scale of b gives the same iterations and x
   scaled exactly, and no norm overflows. A itself is not rescaled. The operator and preconditioner must be linear; the
   vectors they are handed are unit Krylov vectors and (for M at a cycle's end) a combination in the solver's units.

   Threads (mk_par.h, with -fopenmp): the dots, the fused Gram-Schmidt passes, the vector updates, the products and the
   Chebyshev steps run on blocks of rows; a dot over more than one block adds the blocks' partials in block order, so the
   bytes are the same at any thread count and without OpenMP. The callbacks are called from the calling thread.

   Work: mk_gmres_op takes the caller's work array of MK_GMRES_WORK(n, m) doubles, or NULL to allocate it within the
   call; mk_gmres allocates. A Chebyshev smoother (mk_cheb) keeps a borrowed pointer to its matrix and three work
   vectors, so one smoother is used by one thread at a time. Header only, C23. */
#ifndef MK_KRYLOV_H
#define MK_KRYLOV_H
#include "mk_par.h"
#include "mk_rng.h"
#include "mk_sparse.h"
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int restart;       /* m, the Krylov vectors of a cycle (MADE UP: 50) */
    int maxit;         /* the most products A M v in all cycles (MADE UP: 300) */
    double rtol, atol; /* the target max(rtol |b|, atol) on |b - A x|, atol in b's units (MADE UP: 1e-8 and 0) */
} mk_gmres_opts;
static inline mk_gmres_opts mk_gmres_defaults(void) { return (mk_gmres_opts){50, 300, 1e-8, 0}; }

typedef struct {
    int iters;    /* products A M v in the cycles */
    int cycles;   /* cycles run */
    int nop;      /* products by A in all: iters, one for b - A x after each cycle, one for a nonzero first x */
    double res;   /* |b - A x| at the stop, as described above (NAN before the first) */
    double bnorm; /* |b| */
} mk_gmres_report;

enum { MK_GMRES_MAXM = 1 << 16 };
/* doubles of work for n unknowns and m Krylov vectors a cycle */
#define MK_GMRES_WORK(n, m) (((size_t)(m) + 5) * (size_t)(n) + ((size_t)(m) + 1) * (size_t)(m) + 4 * (size_t)(m) + 1)

/* work whose rows are independent (products, row scans): blocks of 64 rows or more, at most 256 of them, handed out as
   threads free up. Each row is one thread's in a fixed order, so any cut gives the same bytes; a sum still goes through
   mk_par.h's blocks. (mk_par.h's 4096-row blocks would leave a coarse level of 3,479 rows with 1.3e6 entries on one
   thread.) */
static inline long mk_kr_blk_(long n)
{
    const long b = n / 256 + (n % 256 != 0);
    return b > 64 ? b : 64;
}
static inline long mk_kr_nblk_(long n) { return n > 0 ? n / mk_kr_blk_(n) + (n % mk_kr_blk_(n) != 0) : 0; }
#define MK_KR_FOR_(n, i0, i1, stmt)                                                                                     \
    do {                                                                                                                 \
        const long mk_n_ = (n), mk_b_ = mk_kr_blk_(mk_n_), mk_nb_ = mk_kr_nblk_(mk_n_);                                  \
        MK_OMP_(omp parallel for schedule(dynamic, 1) if(mk_nb_ > 1))                                                    \
        for (long mk_k_ = 0; mk_k_ < mk_nb_; mk_k_++) {                                                                  \
            const long i0 = mk_k_ * mk_b_, i1 = mk_b_ < mk_n_ - i0 ? i0 + mk_b_ : mk_n_;                                 \
            stmt;                                                                                                        \
        }                                                                                                                \
    } while (0)
/* y = A x (rows of any length; A may be rectangular, x as long as its columns) */
static inline void mk_kr_matvec_(const mk_csr *A, const double *x, double *y) { MK_KR_FOR_(A->n, i0, i1, mk_csr_matvec_rows_(A, x, y, i0, i1)); }

/* the serial pieces the threads run on [i0, i1) */
/* r = b 2^-e and r = (b - w) 2^-e, entry by entry (2^-e itself overflows when b's largest entry is under 2^-1022) */
static inline void mk_gm_scale_blk_(const double *b, int e, double *r, long i0, long i1)
{
#if defined(MK_MUTATE) && MK_MUTATE == 526
    const double s = ldexp(1.0, -e); /* planted fault: one factor 2^-e, infinite for a tiny b */
    for (long i = i0; i < i1; i++) r[i] = b[i] * s;
#else
    for (long i = i0; i < i1; i++) r[i] = ldexp(b[i], -e);
#endif
}
static inline void mk_gm_subscale_blk_(const double *b, const double *w, int e, double *r, long i0, long i1)
{
    for (long i = i0; i < i1; i++) r[i] = ldexp(b[i] - w[i], -e);
}
static inline void mk_gm_div_blk_(const double *w, double h, double *v, long i0, long i1) { for (long i = i0; i < i1; i++) v[i] = w[i] / h; }
/* w -= h vp, then the block's partial of w . vn: one pass for a Gram-Schmidt step and the next step's dot */
static inline double mk_gm_mgs_blk_(double *w, double h, const double *vp, const double *vn, long i0, long i1)
{
    double s = 0;
    for (long i = i0; i < i1; i++) w[i] -= h * vp[i], s += w[i] * vn[i];
    return s;
}
/* w = sum over k < j of y_k V_k, each entry from 0 in order of k */
static inline void mk_gm_comb_blk_(const double *V, long n, const double *y, int j, double *w, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double s = 0;
        for (int k = 0; k < j; k++) s += y[k] * V[(size_t)k * (size_t)n + (size_t)i];
        w[i] = s;
    }
}
static inline void mk_gm_axpy_blk_(double *x, double s, const double *z, long i0, long i1) { for (long i = i0; i < i1; i++) x[i] += s * z[i]; }
static inline void mk_gm_axpye_blk_(double *x, int e, const double *z, long i0, long i1) { for (long i = i0; i < i1; i++) x[i] += ldexp(z[i], e); }
static inline int mk_gm_zero_blk_(const double *x, long i0, long i1)
{
    for (long i = i0; i < i1; i++)
        if (x[i] != 0) return 0;
    return 1;
}

/* GMRES(m) on A x = b for n unknowns: A and M callbacks with their contexts (M NULL: none), x the first guess in and the
   answer out, opt NULL for mk_gmres_defaults, work NULL or MK_GMRES_WORK(n, opt->restart) doubles, rep NULL or the
   report. The arrays b and x must be disjoint: every cycle reads b again after updating x.
   0 converged, 1 not (maxit or a stall), -1 as above, with x as the last finished cycle left it on 1 and 0. */
static inline int mk_gmres_op(int n, mk_op_fn *A, void *actx, mk_op_fn *M, void *mctx, const double *b, double *x, const mk_gmres_opts *opt,
                              double *work, mk_gmres_report *rep)
{
    const mk_gmres_opts o = opt ? *opt : mk_gmres_defaults();
    mk_gmres_report q = {0, 0, 0, (double)NAN, (double)NAN};
    if (rep) *rep = q;
    if (n < 0 || !A || !b || !x || o.restart < 1 || o.restart > MK_GMRES_MAXM || o.maxit < 0 || !(o.rtol >= 0) || !(o.atol >= 0)) return -1;
    const int m = o.restart;
    double *wk = work ? work : malloc(sizeof(double) * MK_GMRES_WORK(n, m));
    if (!wk) return -1;
    double *V = wk, *r = V + ((size_t)m + 1) * (size_t)n, *z = r + n, *w = z + n, *xs = w + n, *H = xs + n, *cs = H + ((size_t)m + 1) * (size_t)m;
    double *sn = cs + m, *gv = sn + m, *y = gv + m + 1;
    /* units of 2^e: e from b's largest entry, taken block by block (a maximum does not depend on the order) */
    double big = 0, part[MK_PAR_NBLK];
    const long nbk = mk_par_nblk(n);
    MK_OMP_(omp parallel for schedule(static) if(nbk > 1))
    for (long k = 0; k < nbk; k++) {
        long i0, i1;
        mk_par_range(n, k, &i0, &i1), part[k] = mk_absmax_blk_(b, i0, i1);
    }
    for (long k = 0; k < nbk; k++) big = fmax(big, part[k]);
    int e = 0;
    if (big > 0 && isfinite(big)) frexp(big, &e);
    if (e > 1023) e = 1023;
#if defined(MK_MUTATE) && MK_MUTATE == 505
    e = 0; /* planted fault: unscaled */
#endif
    MK_PAR_FOR_(n, i0, i1, mk_gm_scale_blk_(b, e, r, i0, i1));
    const double bn = n ? sqrt(mk_dot_(r, r, n)) : 0, target = fmax(o.rtol * bn, ldexp(o.atol, -e));
    q.bnorm = ldexp(bn, e);
    int zero = 1, ret = 1, it = 0;
    {
        int zp[MK_PAR_NBLK];
        MK_OMP_(omp parallel for schedule(static) if(nbk > 1))
        for (long k = 0; k < nbk; k++) {
            long i0, i1;
            mk_par_range(n, k, &i0, &i1), zp[k] = mk_gm_zero_blk_(x, i0, i1);
        }
        for (long k = 0; k < nbk; k++) zero &= zp[k];
    }
#if defined(MK_MUTATE) && MK_MUTATE == 506
    zero = 0; /* planted fault: A applied to a zero first guess */
#endif
    if (!zero) {
        if (A(actx, x, w)) { ret = -1; goto done; }
        q.nop++;
        MK_PAR_FOR_(n, i0, i1, mk_gm_subscale_blk_(b, w, e, r, i0, i1));
    }
    double rn = (double)NAN, betap = (double)INFINITY;
    for (;;) {
        double beta = sqrt(mk_dot_(r, r, n));
#if defined(MK_MUTATE) && MK_MUTATE == 1067
        if (0) { /* planted fault 1067: an underflowed norm taken as 0 */
#else
        if (beta == 0 || !isfinite(beta)) {
#endif
            beta = 0;
            for (int i = 0; i < n; i++) beta = hypot(beta, r[i]);
        }
        rn = beta;
        if (!isfinite(beta)) { ret = -1; break; }
        if (beta <= target) { ret = 0; break; }
#if !(defined(MK_MUTATE) && MK_MUTATE == 503) /* planted fault 503: no stall rule */
        if (it >= o.maxit || !(beta < betap)) { /* maxit, or the last cycle did not lower |b - A x|: x goes back to its start if it rose */
            if (beta > betap) memcpy(x, xs, sizeof(double) * (size_t)n), rn = betap;
            ret = 1;
            break;
        }
#else
        if (it >= o.maxit) { ret = 1; break; }
        (void)betap;
#endif
        betap = beta;
        memcpy(xs, x, sizeof(double) * (size_t)n);
        MK_PAR_FOR_(n, i0, i1, mk_gm_div_blk_(r, beta, V, i0, i1));
        memset(gv, 0, sizeof(double) * ((size_t)m + 1));
        gv[0] = beta;
        int j = 0, fail = 0;
        while (j < m && it < o.maxit) {
            const double *vj = V + (size_t)j * (size_t)n;
            double *vn = V + ((size_t)j + 1) * (size_t)n;
            const double *zj = vj;
            if (M) {
                if (M(mctx, vj, z)) { fail = 1; break; }
                zj = z;
            }
            if (A(actx, zj, w)) { fail = 1; break; }
            q.nop++, it++;
            /* modified Gram-Schmidt: h_0 = w . v_0, then w -= h_{i-1} v_{i-1} with h_i = w . v_i in one pass, and the last
               subtraction with |w|^2 */
            double h = mk_dot_(w, V, n), hh;
            for (int i = 1; i <= j + 1; i++) {
                const double *vp = V + ((size_t)i - 1) * (size_t)n, *vi = i <= j ? V + (size_t)i * (size_t)n : w;
                H[(size_t)(i - 1) * (size_t)m + (size_t)j] = h;
#if defined(MK_MUTATE) && MK_MUTATE == 501
                const double hs = i == 1 ? 0 : h; /* planted fault: w not orthogonalized against v_0 */
#else
                const double hs = h;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 521
                hh = 0;
                MK_PAR_CUT_(n, i0, i1, hh += mk_gm_mgs_blk_(w, hs, vp, vi, i0, i1)); /* planted fault: pieces by thread count */
#else
                MK_PAR_SUM_(n, i0, i1, mk_gm_mgs_blk_(w, hs, vp, vi, i0, i1), hh);
#endif
                h = hh;
            }
            const double hn = sqrt(h); /* the last pass's dot is w . w */
            if (!isfinite(hn)) { ret = -1, fail = 2; break; }
            H[((size_t)j + 1) * (size_t)m + (size_t)j] = hn;
            double c2 = hn * hn; /* |A M v_j|^2, the column's own size: the tests below are in A's units, not b's */
            for (int i = 0; i <= j; i++) c2 += H[(size_t)i * (size_t)m + (size_t)j] * H[(size_t)i * (size_t)m + (size_t)j];
            const double cn = sqrt(c2);
            if (hn > 0) MK_PAR_FOR_(n, i0, i1, mk_gm_div_blk_(w, hn, vn, i0, i1));
            for (int i = 0; i < j; i++) { /* the earlier rotations, then this column's own */
                const double a = H[(size_t)i * (size_t)m + (size_t)j], c = H[((size_t)i + 1) * (size_t)m + (size_t)j];
                H[(size_t)i * (size_t)m + (size_t)j] = cs[i] * a + sn[i] * c, H[((size_t)i + 1) * (size_t)m + (size_t)j] = -sn[i] * a + cs[i] * c;
            }
            const double a = H[(size_t)j * (size_t)m + (size_t)j], c = H[((size_t)j + 1) * (size_t)m + (size_t)j], den = hypot(a, c);
#if defined(MK_MUTATE) && MK_MUTATE == 504
            cs[j] = den > 0 ? a / den : 1, sn[j] = den > 0 ? c / den : 0; /* planted fault: a zero column read as converged */
#else
            if (!(den > 1e-14 * cn)) break; /* A M v_j in the span of the last ones (0 for a singular A): the cycle ends without it */
            cs[j] = a / den, sn[j] = c / den;
#endif
            H[(size_t)j * (size_t)m + (size_t)j] = den, H[((size_t)j + 1) * (size_t)m + (size_t)j] = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 500
            gv[j + 1] = sn[j] * gv[j], gv[j] = cs[j] * gv[j]; /* planted fault: the rotation's sign */
#else
            gv[j + 1] = -sn[j] * gv[j], gv[j] = cs[j] * gv[j];
#endif
            rn = fabs(gv[j + 1]);
            j++;
#if defined(MK_MUTATE) && MK_MUTATE == 525
            if (rn <= target || !(hn > 1e-14 * beta)) break; /* planted fault: the space's end judged in b's units */
#else
            if (rn <= target || !(hn > 1e-14 * cn)) break;
#endif
        }
        if (fail) {
            ret = -1;
            break;
        }
        q.cycles++;
        if (j > 0) {
            for (int i = j - 1; i >= 0; i--) {
                double s = gv[i];
                for (int k = i + 1; k < j; k++) s -= H[(size_t)i * (size_t)m + (size_t)k] * y[k];
                y[i] = H[(size_t)i * (size_t)m + (size_t)i] != 0 ? s / H[(size_t)i * (size_t)m + (size_t)i] : 0;
            }
            MK_PAR_FOR_(n, i0, i1, mk_gm_comb_blk_(V, n, y, j, w, i0, i1));
            const double *zz = w;
            if (M) {
                if (M(mctx, w, z)) { ret = -1; break; }
                zz = z;
            }
            MK_PAR_FOR_(n, i0, i1, mk_gm_axpye_blk_(x, e, zz, i0, i1));
        }
        /* b - A x after every cycle, the stop above judging it: the recurrence can pass the target, or raise |b - A x|, in
           rounding (a nearly dependent column of a singular A) */
#if defined(MK_MUTATE) && MK_MUTATE == 681
        if (rn <= target) { ret = 0; break; } /* planted fault: the recurrence's residual trusted at a cycle's end */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 502
        continue; /* planted fault: the next cycle from the last residual, not b - A x */
#endif
        if (A(actx, x, w)) { ret = -1; break; }
        q.nop++;
        MK_PAR_FOR_(n, i0, i1, mk_gm_subscale_blk_(b, w, e, r, i0, i1));
    }
    if (ret >= 0)
        for (int i = 0; i < n; i++)
            if (!isfinite(x[i])) { ret = -1; break; }
#if defined(MK_MUTATE) && MK_MUTATE == 527
    q.res = rn; /* planted fault: the residual left in the solver's units */
#else
    q.res = ldexp(rn, e);
#endif
done:
    q.iters = it;
    if (rep) *rep = q;
    if (!work) free(wk);
    return ret;
}

/* mk_gmres's callbacks: the product and mk_sparse.h's preconditioner */
typedef struct { const mk_csr *A; mk_pc_ P; } mk_gm_csr_;
static inline int mk_gm_mv_(void *c, const double *x, double *y)
{
    mk_kr_matvec_(((const mk_gm_csr_ *)c)->A, x, y);
    return 0;
}
static inline int mk_gm_pc_(void *c, const double *r, double *z)
{
    const mk_gm_csr_ *g = c;
    return mk_pc_apply_(&g->P, g->A->n, r, z);
}
/* GMRES(m) on an mk_csr A with precond MK_PC_NONE, _JACOBI, _BJACOBI3 or _IC0 (IC(0) of A's lower triangle; any other bit,
   MK_PC_MEANFREE included, is -1); otherwise as mk_gmres_op, its work allocated within the call */
static inline int mk_gmres(const mk_csr *A, const double *b, double *x, int precond, const mk_gmres_opts *opt, mk_gmres_report *rep)
{
    if (rep) *rep = (mk_gmres_report){0, 0, 0, (double)NAN, (double)NAN};
    if (!A || A->n < 0 || (precond & ~15) || precond > MK_PC_IC0) return -1;
    mk_gm_csr_ g = {A, {0}};
    if (mk_pc_build_(&g.P, A, precond)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 528
    precond = MK_PC_NONE; /* planted fault: the preconditioner left out */
#endif
    const int r = mk_gmres_op(A->n, mk_gm_mv_, &g, precond == MK_PC_NONE ? NULL : mk_gm_pc_, &g, b, x, opt, NULL, rep);
    mk_pc_free_(&g.P);
    return r;
}

/* ---- the Chebyshev smoother ---- */
typedef struct {
    int deg;       /* the polynomial's degree, products by A a smoothing less one (MADE UP: 2) */
    int power_its; /* power iterations for lmax (MADE UP: 30; 15 reached 0.90 of it on an elastic body) */
    double ratio;  /* the interval [hi / ratio, hi] (MADE UP: 20) */
    double boost;  /* hi = boost lmax, above the estimate, which is low (MADE UP: 1.1) */
} mk_cheb_opts;
static inline mk_cheb_opts mk_cheb_defaults(void) { return (mk_cheb_opts){2, 30, 20, 1.1}; }
static inline int mk_cheb_opts_ok_(const mk_cheb_opts *o)
{
    return o->deg >= 1 && o->power_its >= 1 && o->ratio > 1 && isfinite(o->ratio) && o->boost > 0 && isfinite(o->boost);
}

/* y = dinv * (A x) on rows [i0, i1) */
static inline void mk_ch_pmv_blk_(const mk_csr *A, const double *dinv, const double *x, double *y, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double s = 0;
        for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++) s += A->val[e] * x[A->col[e]];
        y[i] = s * dinv[i];
    }
}
/* 1 / A_ii, or 0 where the diagonal is not positive or not stored */
static inline void mk_ch_dinv_blk_(const mk_csr *A, double *dinv, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double a = 0;
        for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++)
            if (A->col[e] == i) a = A->val[e];
        dinv[i] = a > 0 ? 1 / a : 0;
    }
}
/* the start: each index mixed by splitmix64 into [0.5, 1.5), so every mode is in it (a smooth start such as
   1 + sin(1 + i) / 2 left a 256 x 256 Laplacian's top modes so faint that 15 iterations reached 0.84 of its largest value,
   and the smoother's interval stopped under it) */
static inline void mk_ch_start_blk_(double *v, long i0, long i1)
{
#if defined(MK_MUTATE) && MK_MUTATE == 523
    for (long i = i0; i < i1; i++) v[i] = 1 + 0.5 * sin(1.0 + (double)i); /* planted fault: the smooth start */
#else
    for (long i = i0; i < i1; i++) v[i] = 0.5 + (double)(mk_mix64((uint64_t)i) >> 11) * 0x1.0p-53;
#endif
}
/* the largest eigenvalue of D^-1 A by its power iterations from that start, u and v n-vectors of work */
static inline double mk_cheb_lmax_(const mk_csr *A, const double *dinv, int its, double *v, double *u)
{
    const int n = A->n;
    double lam = 0;
    MK_PAR_FOR_(n, i0, i1, mk_ch_start_blk_(v, i0, i1));
#if defined(MK_MUTATE) && MK_MUTATE == 509
    its = 1; /* planted fault: one power iteration */
#endif
    for (int it = 0; it < its; it++) {
        MK_KR_FOR_(n, i0, i1, mk_ch_pmv_blk_(A, dinv, v, u, i0, i1));
        const double nu = sqrt(mk_dot_(u, u, n)), nv = sqrt(mk_dot_(v, v, n));
        lam = nv > 0 ? nu / nv : 0;
        if (!(nu > 0)) break;
        MK_PAR_FOR_(n, i0, i1, mk_gm_div_blk_(u, nu, v, i0, i1));
    }
    return lam > 0 ? lam : 1;
}
static inline void mk_ch_r0_blk_(const double *dinv, const double *b, double *r, double *x, double th, double *d, long i0, long i1)
{
    for (long i = i0; i < i1; i++) r[i] = dinv[i] * b[i], x[i] = 0, d[i] = r[i] / th;
}
static inline void mk_ch_r1_blk_(const mk_csr *A, const double *dinv, const double *b, const double *x, double *r, double th, double *d, long i0, long i1)
{
    for (long i = i0; i < i1; i++) {
        double s = 0;
        for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++) s += A->val[e] * x[A->col[e]];
#if defined(MK_MUTATE) && MK_MUTATE == 522
        r[i] = b[i] - s, (void)dinv; /* planted fault: the residual not scaled by D^-1 */
#else
        r[i] = dinv[i] * (b[i] - s);
#endif
        d[i] = r[i] / th;
    }
}
static inline void mk_ch_step_blk_(const double *dinv, const double *w, double c1, double c2, double *r, double *d, long i0, long i1)
{
    for (long i = i0; i < i1; i++) r[i] -= dinv[i] * w[i], d[i] = c1 * d[i] + c2 * r[i];
}
/* the smoothing: deg steps from x = 0 (zero) or from x, r d w n-vectors of work */
static inline void mk_cheb_run_(const mk_csr *A, const double *dinv, double lmax, const mk_cheb_opts *o, const double *b, double *x, int zero, int deg,
                                double *r, double *d, double *w)
{
    const int n = A->n;
#if defined(MK_MUTATE) && MK_MUTATE == 507
    const double hi = lmax; /* planted fault: no boost */
#else
    const double hi = o->boost * lmax;
#endif
    const double lo = hi / o->ratio, th = 0.5 * (hi + lo), de = 0.5 * (hi - lo), sg = th / de;
    double rho = 1 / sg;
    if (zero) MK_PAR_FOR_(n, i0, i1, mk_ch_r0_blk_(dinv, b, r, x, th, d, i0, i1));
    else MK_KR_FOR_(n, i0, i1, mk_ch_r1_blk_(A, dinv, b, x, r, th, d, i0, i1));
    for (int k = 0; k < deg; k++) {
        MK_PAR_FOR_(n, i0, i1, mk_gm_axpy_blk_(x, 1, d, i0, i1));
        if (k == deg - 1) break;
        mk_kr_matvec_(A, d, w);
#if defined(MK_MUTATE) && MK_MUTATE == 508
        const double rn = 1 / (2 * sg - rho), c1 = rn * rho, c2 = rn / de; /* planted fault: c2 half */
#else
        const double rn = 1 / (2 * sg - rho), c1 = rn * rho, c2 = 2 * rn / de;
#endif
        MK_PAR_FOR_(n, i0, i1, mk_ch_step_blk_(dinv, w, c1, c2, r, d, i0, i1));
        rho = rn;
    }
}

typedef struct {
    const mk_csr *A;    /* borrowed */
    mk_cheb_opts o;
    double lmax;        /* the estimate of D^-1 A's largest eigenvalue (1 when it is not positive) */
    double *dinv;       /* 1 / A_ii, 0 where A_ii is not positive or not stored */
    double *r, *d, *w;  /* work */
} mk_cheb;
static inline void mk_cheb_free(mk_cheb *C)
{
    free(C->dinv), free(C->r), free(C->d), free(C->w);
    C->dinv = C->r = C->d = C->w = NULL, C->A = NULL;
}
/* the smoother of a square A (kept by pointer: it must outlive C) with o (NULL: mk_cheb_defaults). 0, or -1 for a bad
   argument or no memory (C then needs no free). Costs o->power_its products. */
static inline int mk_cheb_init(mk_cheb *C, const mk_csr *A, const mk_cheb_opts *o)
{
    memset(C, 0, sizeof *C);
    C->o = o ? *o : mk_cheb_defaults();
    if (!A || A->n < 0 || !mk_cheb_opts_ok_(&C->o)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 1068
    ; /* planted fault 1068: no check of A, its diagonal's inverse or the estimate */
#else
    for (int e = 0; e < A->rowptr[A->n]; e++) if (!isfinite(A->val[e])) return -1;
#endif
    const size_t n = (size_t)A->n, b = sizeof(double) * (n ? n : 1);
    C->A = A, C->dinv = malloc(b), C->r = malloc(b), C->d = malloc(b), C->w = malloc(b);
    if (!C->dinv || !C->r || !C->d || !C->w) { mk_cheb_free(C); return -1; }
    MK_KR_FOR_(A->n, i0, i1, mk_ch_dinv_blk_(A, C->dinv, i0, i1));
#if !(defined(MK_MUTATE) && MK_MUTATE == 1068)
    for (int i = 0; i < A->n; i++) if (!isfinite(C->dinv[i])) { mk_cheb_free(C); return -1; }
#endif
    C->lmax = mk_cheb_lmax_(A, C->dinv, C->o.power_its, C->r, C->w);
#if !(defined(MK_MUTATE) && MK_MUTATE == 1068)
    if (!isfinite(C->lmax)) { mk_cheb_free(C); return -1; }
#endif
    return 0;
}
/* deg steps (deg >= 1) of the smoother on A x = b from x = 0 (zero != 0; x's content is not read) or from x. 0, or -1 for
   deg < 1 or a smoother not built. */
static inline int mk_cheb_smooth(mk_cheb *C, const double *b, double *x, int zero, int deg)
{
    if (!C->A || deg < 1) return -1;
    mk_cheb_run_(C->A, C->dinv, C->lmax, &C->o, b, x, zero, deg, C->r, C->d, C->w);
    return 0;
}
/* z = the smoother's o.deg steps on A z = r from z = 0: an mk_op_fn for mk_cg_pc, mk_bicgstab_pc and mk_gmres_op (C an
   mk_cheb *) */
static inline int mk_cheb_pc(void *C, const double *r, double *z) { return mk_cheb_smooth(C, r, z, 1, ((mk_cheb *)C)->o.deg); }
#endif
