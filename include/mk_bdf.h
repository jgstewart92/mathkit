/* mathkit: a variable-step, variable-order BDF integrator with error control for stiff y' = f(t, y), the driver that
   mk_ode.h's single BDF step lacks (on mk_ode.h's types and forward differences). The method is that of Shampine and
   Reichelt 1997 (MATLAB's ode15s): orders 1 to 5, the backward differentiation formulas or, as an option, the
   numerical differentiation formulas (NDFs: Klopfenstein 1971, Shampine's constants), in backward-difference form on
   a quasi-constant step: the step changes only when a rejected step or the end needs it, or when a longer one is
   worth a new LU, and the differences are then moved onto the new step (their polynomial kept). Newton's method on
   M = I - h / ((1 - kappa_k) gamma_k) J (mk_linalg.h's LU, of M in error-weighted variables), J kept from step to step
   (the caller's jac, or mk_ode.h's forward differences) and taken again when Newton fails or converges slowly; M
   factored again only when h or the order changes. The local error is the k+1-th backward difference times the
   formula's error constant; the order moves down or up by one when the neighbouring order's estimate allows a longer
   step. Between steps the differences' polynomial gives y anywhere in the last step without calling f (mk_bdf_dense).
   These rules differ from ode15s, each for a fault it showed here: Newton stops when its error is under 0.5 / (k + 2)
   of the tolerance (LSODE's), one iteration is enough only while its rate r keeps 2^(k+1) r < 1, and a stalled one
   whose correction is already under that tolerance counts as converged (ode15s's 0.5 and 0.05 froze the step: the
   iteration error, amplified by the predictor, filled the error estimate; f's rounding at a tight rtol stalled it); a
   slow contraction (r over 0.2, MADE UP) asks for a new J at the next step; a longer step is at most rho times the
   last with rho^k <= 32 (ode15s: 10 at any order; the differences, and their rounding, scale by up to rho^k, and an
   invariant whose terms are small beside the rounding of others keeps what it gains: E5's y2 - y3 - y4 lost every
   digit); M is factored as D^-1 M D, D the error weights, so components of very different sizes do not make it look
   singular to mk_lu (Van der Pol at mu 1e6), and if mk_lu refuses that, again with its rows and then its columns
   scaled by powers of two to largest entries in [1, 2) (a component far below its atol has atol for its weight, so D
   does not see its size: components 1e-8 and 1e5 coupled under one atol of 0.1 had a pivot refused at every
   h / ((1 - kappa_k) gamma_k) over 6.3e-7, and maxsteps ran out at t 0.02 of 1);
   the last 8 steps before a stop are equal, so pieces of one length keep one step. The BDFs are the default: at
   orders up to 5 they took 2 % fewer steps than the NDFs over seven stiff problems and four tolerances (and up to 46 %
   fewer at rtol 1e-4); with the order held to 1 or 2 the NDFs take 18-26 % fewer (Shampine and Reichelt: 26 %).

   Error per component: |e_i| <= atol_i + rtol max(|y_i|, |ynew_i|), the largest ratio over the components (the max
   norm of mk_dopri and mk_ode23s); atol_i is atol, or atolv[i] when atolv is given.

   Two ways to call it: mk_bdf integrates from t0 to t1 in one call; mk_bdf_init, mk_bdf_run and mk_bdf_free keep the
   integrator (its step, order and differences) from call to call, so a run in pieces (a tick of a simulation at a
   time) carries on where the last piece stopped instead of starting again at order 1. mk_bdf_reset starts it again
   from a new state (after the caller changed y or the problem). Forward in t only. Each call of mk_bdf_run stops at
   t1 exactly: the last 8 steps (MADE UP) are made equal to land on it, or the last one stretched by up to 10 % (never
   past hmax), so pieces of one length keep one step. With the option past it steps on beyond t1 and gives y(t1) from
   the polynomial, for a t1 that is only a time to report.

   Time: the integrator's time is s->t + s->tc exactly, s->t the nearest double and |s->tc| at most half an ulp of
   it. Each step moves that time, the differences and Newton by the same step, so a small step on a large clock
   loses nothing to t's rounding (1.7e9 s, an ulp 2^-22 s: a step of 21.4 ulps that t could only take as 21 or 22
   once put y 1.9 % of the step off its time at every step); f is called at the nearest double of each time, and y
   is the state at s->t to within that half ulp (exactly at a stop, where tc is 0).

   Options (mk_bdf_opts; NULL for the defaults of mk_bdf_defaults):
     rtol, atol  MADE UP 1e-6 and 1e-9 (atol in y's units: set it for the problem). atol_i 0 is relative error
                 alone, for a component that stays away from 0: at 0 its bound is 0 (one there at the start that f
                 moves gives the first step no scale: mk_bdf_run returns -1 before it), and near 0 the steps shrink
                 with |y_i|
     atolv       n absolute tolerances, one a component, or NULL for atol (copied at mk_bdf_init)
     h0          the first step to try; 0 picks one from y'' at t0 (BDF1's error 0.5 h^2 y'' within the tolerance,
                 with ode15s's factor 1.25)
     hmax        the largest step, met by every step (the landing's too); s->t moves by it to within an ulp of t;
                 0 no limit
     maxorder    1 to 5; 5
     ndf         0 the BDFs (default), 1 the NDFs (stability angles 90, 90, 80, 66 degrees at orders 1 to 4, against
                 the BDFs' 90, 90, 86, 73; order 5 is BDF5 in both, 51 degrees)
     past        0 stop at each t1; 1 may step past it
     maxsteps    steps tried (accepted and rejected) in one call of mk_bdf_run before it gives up; 0 = 10 million
   Refusals and failures: mk_bdf_init and mk_bdf_reset return -1 for n outside 0..46340 (mk_lu's sizes), f NULL, a t0
   or a y0 component that is not finite, or an option out of range (rtol or an atol negative or not finite, rtol and
   atol_i both 0, h0 or hmax negative or not finite, maxorder outside 1..5, ndf or past not 0 or 1), -2 for no
   memory. mk_bdf_run returns 0, or -1 for a refused request, a t1 that is not finite or behind the integrator (with
   past: before its last step), which leaves y untouched; or -1 for a failure, f not finite at the start (in any
   component) or a first step with no scale (atol_i 0 above), maxsteps run out, or a step that would fall below 16
   ulps of t (Shampine and Reichelt's floor: f NaN or infinite there, an iteration matrix that stays singular, an
   error no step can meet), where the integrator holds the last step it accepted and y gets its state there (at
   s->t). mk_bdf returns 0, -1 or -2 the same ways (a refused t1 leaves y holding y0).
   Counts (mk_bdf_stats, added to by every call, a run in pieces counting as one): steps accepted and rejected
   (error test), calls of f (each Newton iteration's; the start's f, and one more for df/dt unless h0 is given or
   df/dt's increment rounds to nothing at t; with jac NULL n for each Jacobian and one more for each after the first),
   Jacobians, LU factorizations (two for an M refused before its rows and columns are scaled), Newton iterations and
   Newton failures (a failure with a Jacobian from an earlier step takes a new one and tries again; one with a new
   Jacobian cuts the step to 0.3 of itself).
   Memory: mk_bdf_init allocates 2 n^2 + (maxorder + 15) n doubles and n ints; free with mk_bdf_free (safe after a
   failed init, and twice). mk_bdf allocates and frees within the call. No global state: one integrator serves one
   thread at a time; f and jac are called from that thread. Header only, C23. */
#ifndef MK_BDF_H
#define MK_BDF_H
#include "mk_ode.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double rtol, atol;   /* MADE UP 1e-6 and 1e-9 */
    const double *atolv; /* n absolute tolerances or NULL (copied by mk_bdf_init) */
    double h0, hmax;     /* 0: picks one; 0: no limit */
    int maxorder;        /* 1..5, 5 */
    int ndf;             /* 0: BDF, 1: NDF */
    int past;            /* 0: stop at t1; 1: may step past t1 */
    long maxsteps;       /* steps tried per mk_bdf_run; 0 = 10 million */
} mk_bdf_opts;

typedef struct {
    long accepted, rejected; /* steps that passed and failed the error test */
    long evals, jacs, lus;   /* calls of f; Jacobians (the caller's or by differences); LU factorizations */
    long iters, nfails;      /* Newton iterations; Newton failures */
} mk_bdf_stats;

typedef struct {
    mk_odefn f;
    mk_odejac jac;
    void *ctx;
    int n, kmax, ndf, past, k; /* k: the order of the next step */
    double rtol, h0, hmax;
    long maxsteps;
    double t;     /* the time the integrator has reached; y there is y[] */
    double tc;    /* what t's rounding left: the integrator's time is t + tc exactly, |tc| at most half an ulp of t */
    double hd;    /* the step the differences are scaled to */
    double hnext; /* the step to try next */
    double hlast; /* the last step accepted (0: none yet), from tlast to t: mk_bdf_dense covers [tlast, t] */
    double tlast;
    double hglu;  /* h / ((1 - kappa_k) gamma_k) of the factored M; 0: M not factored */
    double rate;  /* Newton's convergence rate, kept while M is */
    int started, jcur, havrate, nconhk; /* jcur: J is at the current step's start; nconhk: steps at this h and k */
    int jold;                           /* Newton converged slowly on the last step: a new J at the next one's start */
    double *atol, *y, *dif, *J, *M, *ynew, *psi, *dk1, *del, *fv, *sc, *tmp, *ys, *ds, *rs, *cs; /* M's row, column scales */
    int *piv;
    mk_bdf_stats st;
} mk_bdf_state;

static inline void mk_bdf_defaults(mk_bdf_opts *o)
{
    o->rtol = 1e-6, o->atol = 1e-9, o->atolv = NULL, o->h0 = 0, o->hmax = 0, o->maxorder = 5, o->ndf = 0, o->past = 0, o->maxsteps = 0;
}

/* gamma_k = sum 1/j; the NDFs' kappa (Shampine and Reichelt 1997; 0 for the BDFs and for order 5) */
static const double mk_bdf_g_[5] = {1, 3. / 2, 11. / 6, 25. / 12, 137. / 60};
static const double mk_bdf_kap_[5] = {-37. / 200, -1. / 9, -0.0823, -0.0415, 0};

static inline double mk_bdf_kappa_(const mk_bdf_state *s, int k) { return s->ndf ? mk_bdf_kap_[k - 1] : 0; }
/* the error constant of order k: kappa_k gamma_k + 1 / (k + 1) */
static inline double mk_bdf_econ_(const mk_bdf_state *s, int k)
{
#if defined(MK_MUTATE) && MK_MUTATE == 873
    return (void)s, 1.0 / (k + 1); /* planted fault 873: the NDF's share of the error constant left out */
#else
    return mk_bdf_kappa_(s, k) * mk_bdf_g_[k - 1] + 1.0 / (k + 1);
#endif
}

/* max_i |v_i| / sc_i; a NaN in any term stays NaN (fmax would drop it); no error within a zero bound passes */
static inline double mk_bdf_norm_(int n, const double *v, const double *sc)
{
    double m = 0;
    for (int i = 0; i < n; i++) {
        const double q = v[i] == 0 && sc[i] == 0 ? 0 : fabs(v[i]) / sc[i];
#if defined(MK_MUTATE) && MK_MUTATE == 877
        m = fmax(m, q); /* planted fault 877: fmax drops a NaN */
#else
        if (q > m || q != q) m = q;
#endif
    }
    return m;
}

static inline void mk_bdf_scale_(mk_bdf_state *s, const double *a, const double *b)
{
    for (int i = 0; i < s->n; i++) s->sc[i] = s->atol[i] + s->rtol * fmax(fabs(a[i]), fabs(b[i]));
}

/* the differences of order 1..k (columns 0..k-1) moved from step hd to step rho hd: D <- D R U (Shampine and
   Reichelt 1997), R[j][m] = prod_{l=1}^{j+1} (l - 1 - (m + 1) rho) / l, U[l][m] = (-1)^(l+1) C(m+1, l+1)
   (U U = I). The interpolating polynomial through y_n and the k points before it is kept. */
static inline void mk_bdf_rescale_(mk_bdf_state *s, double rho)
{
    const int k = s->k, n = s->n;
    double R[5][5], U[5][5], RU[5][5];
    for (int m = 0; m < k; m++) {
        double p = 1;
        for (int j = 0; j < k; j++) {
#if defined(MK_MUTATE) && MK_MUTATE == 874
            p *= (j - (m + 1) / rho) / (j + 1); /* planted fault 874: the inverse ratio */
#else
            p *= (j - (m + 1) * rho) / (j + 1);
#endif
            R[j][m] = p;
        }
    }
    for (int l = 0; l < k; l++)
        for (int m = 0; m < k; m++) {
            double c = 0; /* C(m + 1, l + 1) */
            if (l <= m) {
                c = 1;
                for (int q = 0; q <= l; q++) c = c * (m + 1 - q) / (q + 1);
            }
            U[l][m] = l % 2 ? c : -c;
        }
    for (int j = 0; j < k; j++)
        for (int m = 0; m < k; m++) {
            double c = 0;
            for (int l = 0; l < k; l++) c += R[j][l] * U[l][m];
            RU[j][m] = c;
        }
    for (int i = 0; i < n; i++) {
        double d[5], e[5];
        for (int j = 0; j < k; j++) d[j] = s->dif[(size_t)j * n + i];
        for (int m = 0; m < k; m++) {
            double c = 0;
            for (int j = 0; j < k; j++) c += d[j] * RU[j][m];
            e[m] = c;
        }
        for (int m = 0; m < k; m++) s->dif[(size_t)m * n + i] = e[m];
    }
}

/* J at (t, y): the caller's, or forward differences (mk_ode.h's step rule); fy = f(t, y) */
static inline void mk_bdf_jac_(mk_bdf_state *s, const double *fy)
{
    if (s->jac) s->jac(s->t, s->y, s->J, s->ctx);
    else {
        memcpy(s->ys, s->y, sizeof *s->y * (size_t)s->n);
        mk_numjac_(s->f, s->ctx, s->n, s->t, s->ys, fy, s->J, s->tmp), s->st.evals += s->n;
    }
    s->st.jacs++, s->jcur = 1, s->hglu = 0;
}

/* M = I - hg J factored; 0, or -1 for a pivot mk_lu refuses with the rows and columns scaled as well */
static inline int mk_bdf_factor_(mk_bdf_state *s, double hg)
{
    const int n = s->n;
    /* M = I - hg J factored as D^-1 M D, D the error weights atol_i + rtol |y_i| now: the solves are M's for any D,
       but the pivots (and mk_lu's refusal of one under 1e-13 of the largest entry) are those of the weighted
       variables, so components of very different sizes do not make a nonsingular M look singular (Van der Pol at
       mu 1e6: y2 near 3e10 beside y1 near 2 gave a pivot 3e-19 of M's largest entry, a determinant near 1) */
    for (int i = 0; i < n; i++) {
        const double d = s->atol[i] + s->rtol * fabs(s->y[i]);
#if defined(MK_MUTATE) && MK_MUTATE == 887
        s->ds[i] = 1, (void)d; /* planted fault 887: M factored unscaled */
#else
        s->ds[i] = d > 0 && isfinite(d) ? d : 1;
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 887
    const int passes = 1; /* planted fault 887 (with the line above): nor the rows */
#else
    const int passes = 2;
#endif
    s->havrate = 0;
    for (int pass = 0; pass < passes; pass++) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) s->M[(size_t)i * n + j] = -hg * s->J[(size_t)i * n + j] * (s->ds[j] / s->ds[i]);
        for (int i = 0; i < n; i++) s->M[(size_t)i * n + i] += 1, s->rs[i] = s->cs[i] = 1;
        int scale = pass;
#if defined(MK_MUTATE) && MK_MUTATE == 1000
        scale = 0; /* planted fault 1000: the second factoring is of the same matrix */
#endif
        if (scale) { /* refused as D^-1 M D: rows, then columns, scaled by powers of two to largest entries in [1, 2) */
            for (int i = 0; i < n; i++) {
                double r = 0;
                for (int j = 0; j < n; j++) r = fmax(r, fabs(s->M[(size_t)i * n + j]));
                if (r > 0 && isfinite(r)) {
                    s->rs[i] = ldexp(1.0, -ilogb(r));
                    for (int j = 0; j < n; j++) s->M[(size_t)i * n + j] *= s->rs[i];
                }
            }
            for (int j = 0; j < n; j++) {
                double c = 0;
                for (int i = 0; i < n; i++) c = fmax(c, fabs(s->M[(size_t)i * n + j]));
                if (c > 0 && isfinite(c)) {
                    s->cs[j] = ldexp(1.0, -ilogb(c));
                    for (int i = 0; i < n; i++) s->M[(size_t)i * n + j] *= s->cs[j];
                }
            }
        }
        s->st.lus++;
        if (!mk_lu(s->M, n, s->piv)) { s->hglu = hg; return 0; }
    }
    s->hglu = 0;
    return -1;
}

static inline int mk_bdf_reset(mk_bdf_state *s, double t0, const double *y0)
{
    if (!isfinite(t0) || (s->n > 0 && !y0)) return -1;
    for (int i = 0; i < s->n; i++)
        if (!isfinite(y0[i])) return -1;
    if (s->n > 0) memcpy(s->y, y0, sizeof *s->y * (size_t)s->n);
    s->t = s->tlast = t0, s->tc = 0, s->k = 1, s->hd = s->hnext = s->hlast = s->hglu = 0, s->rate = 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 886)
    s->started = 0; /* planted fault 886: a reset keeps the old start */
#endif
    s->jcur = s->havrate = s->nconhk = s->jold = 0;
    return 0;
}

static inline void mk_bdf_free(mk_bdf_state *s)
{
    free(s->atol), free(s->piv);
    s->atol = s->y = s->dif = s->J = s->M = s->ynew = s->psi = s->dk1 = s->del = s->fv = s->sc = s->tmp = s->ys = s->ds = s->rs = s->cs = NULL;
    s->piv = NULL;
}

static inline int mk_bdf_init(mk_bdf_state *s, mk_odefn f, mk_odejac jac, void *ctx, int n, double t0, const double *y0, const mk_bdf_opts *o)
{
    mk_bdf_opts d;
    if (!o) mk_bdf_defaults(&d), o = &d;
    memset(s, 0, sizeof *s);
    if (n < 0 || n > 46340) return -1;
    if (!f || !(o->rtol >= 0) || !isfinite(o->rtol) || !(o->h0 >= 0) || !isfinite(o->h0) || !(o->hmax >= 0) || !isfinite(o->hmax)) return -1;
    if (o->maxorder < 1 || o->maxorder > 5 || (o->ndf != 0 && o->ndf != 1) || (o->past != 0 && o->past != 1)) return -1;
    for (int i = 0; i < n; i++) {
        const double a = o->atolv ? o->atolv[i] : o->atol;
        if (!(a >= 0) || !isfinite(a) || (a == 0 && o->rtol == 0)) return -1;
    }
    if (n == 0 && (!(o->atol >= 0) || !isfinite(o->atol))) return -1;
    const int kmax = o->maxorder;
    const size_t nn = (size_t)n * n, nv = (size_t)kmax + 15;
    s->atol = malloc(sizeof(double) * (2 * nn + nv * (size_t)n) + 1);
    s->piv = malloc(sizeof(int) * (size_t)n + 1);
    if (!s->atol || !s->piv) { mk_bdf_free(s); return -2; }
    double *p = s->atol + n;
    s->y = p, p += n;
    s->dif = p, p += (size_t)(kmax + 2) * n;
    s->J = p, p += nn;
    s->M = p, p += nn;
    s->ynew = p, p += n;
    s->psi = p, p += n;
    s->dk1 = p, p += n;
    s->del = p, p += n;
    s->fv = p, p += n;
    s->sc = p, p += n;
    s->tmp = p, p += n;
    s->ys = p, p += n;
    s->ds = p, p += n;
    s->rs = p, p += n;
    s->cs = p;
    for (int i = 0; i < n; i++) s->atol[i] = o->atolv ? o->atolv[i] : o->atol;
#if defined(MK_MUTATE) && MK_MUTATE == 878
    for (int i = 0; i < n; i++) s->atol[i] = o->atol; /* planted fault 878: atolv not read */
#endif
    s->f = f, s->jac = jac, s->ctx = ctx, s->n = n, s->kmax = kmax, s->ndf = o->ndf, s->past = o->past;
    s->rtol = o->rtol, s->h0 = o->h0, s->hmax = o->hmax, s->maxsteps = o->maxsteps > 0 ? o->maxsteps : 10000000;
    if (mk_bdf_reset(s, t0, y0)) { mk_bdf_free(s); return -1; }
    return 0;
}

/* the start: f and J at t0, the first step from y'' = df/dt + J f (BDF1's error 0.5 h^2 |y''| within the
   tolerance, with ode15s's 1.25), the first difference h f */
static inline int mk_bdf_start_(mk_bdf_state *s, double span)
{
    const int n = s->n;
    s->f(s->t, s->y, s->fv, s->ctx), s->st.evals++;
    for (int i = 0; i < n; i++) s->sc[i] = s->atol[i] + s->rtol * fabs(s->y[i]);
    double rh = 1.25 * mk_bdf_norm_(n, s->fv, s->sc);
    if (!isfinite(rh)) return -1; /* f not finite at the start (in any component: the norm keeps a NaN), or a weight 0 f moves */
    mk_bdf_jac_(s, s->fv);
    const double lim = s->past ? HUGE_VAL : span; /* with past the first piece's end does not bound the step */
    double absh = s->hmax > 0 ? fmin(s->hmax, lim) : lim;
    if (s->h0 > 0) absh = fmin(absh, s->h0);
    else {
        /* h1 from f alone (0 when f is 0 and nothing bounds the step); df/dt over sqrt(eps) of t or h1, or of 1 (as
           mk_ode23s's) without h1; an increment that rounds to nothing at t (h1 under an ulp of a large t) leaves h
           from f alone */
        double h1 = absh * rh > 1 ? 1 / rh : absh;
        if (!(h1 > 0) || !isfinite(h1)) h1 = 0;
        double td = h1 > 0 ? fmin(1.4901161193847656e-8 * fmax(fabs(s->t), fabs(s->t + h1)), h1) : 1.4901161193847656e-8 * fmax(fabs(s->t), 1);
        td = (s->t + td) - s->t;
        if (!isfinite(absh) && h1 > 0) absh = h1;
        if (td > 0) {
            for (int i = 0; i < n; i++) s->ys[i] = s->y[i];
            s->f(s->t + td, s->ys, s->tmp, s->ctx), s->st.evals++;
            for (int i = 0; i < n; i++) {
                double a = (s->tmp[i] - s->fv[i]) / td;
                for (int j = 0; j < n; j++) a += s->J[(size_t)i * n + j] * s->fv[j];
                s->del[i] = a;
            }
#if defined(MK_MUTATE) && MK_MUTATE == 889
            rh = 1.25 * 0.5 * mk_bdf_norm_(n, s->del, s->sc); /* planted fault 889: h from |y''| without the root */
#else
            rh = 1.25 * sqrt(0.5 * mk_bdf_norm_(n, s->del, s->sc));
#endif
            if (isfinite(rh) && absh * rh > 1) absh = 1 / rh;
        } else if (absh * rh > 1) absh = 1 / rh;
    }
    /* past, no hmax, and f and y'' both 0 at the start: the larger of the first piece and df/dt's increment (the
       error control lengthens it tenfold every k + 2 steps) */
    if (!isfinite(absh)) absh = fmax(span, 1.4901161193847656e-8 * fmax(fabs(s->t), 1));
    const double hmin = 16 * (nextafter(fabs(s->t), INFINITY) - fabs(s->t));
    if (absh < hmin) absh = hmin;
    s->hd = s->hnext = absh, s->k = 1, s->nconhk = 0;
    for (int i = 0; i < n; i++) s->dif[i] = absh * s->fv[i];
    for (size_t i = (size_t)n; i < (size_t)(s->kmax + 2) * n; i++) s->dif[i] = 0;
    s->started = 1;
    return 0;
}

/* the time after a step h from t + tc, as the clock *tn (the nearest double) and what its rounding left, *tcn: t + h
   by Knuth's two-sum, exact, plus the tc carried (a sum of two terms each under an ulp of t) */
static inline void mk_bdf_clock_(double t, double tc, double h, double *tn, double *tcn)
{
    const double s0 = t + h;
    if (!isfinite(s0)) { *tn = s0, *tcn = 0; return; }
    const double b = s0 - t, e = (t - (s0 - b)) + (h - b);
#if defined(MK_MUTATE) && MK_MUTATE == 981
    const double c = 0 * (e + tc); /* planted fault 981: the clock's rounding dropped, the time the clock's */
#else
    const double c = e + tc;
#endif
    *tn = s0 + c, *tcn = c - (*tn - s0);
}

/* one step accepted from s->t toward t1 (t1 HUGE_VAL: no end to land on); 0, or -1 (*used counts the tries) */
static inline int mk_bdf_take_(mk_bdf_state *s, double t1, long *used)
{
    const int n = s->n;
    int nofail = 1;
    for (;;) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 882)
        if (*used >= s->maxsteps) return -1; /* planted fault 882: maxsteps not counted */
#endif
        ++*used;
        const int k = s->k;
        const double t = s->t, hmin = 16 * (nextafter(fabs(t), INFINITY) - fabs(t));
        const double tround = isfinite(t1) ? nextafter(fabs(t1), INFINITY) - fabs(t1) : 0;
#if defined(MK_MUTATE) && MK_MUTATE == 980
        const double rem = t1 - t; /* planted fault 980: the time left read off the clock alone */
#else
        const double rem = (t1 - t) - s->tc; /* the time left to t1, exactly (to its own rounding) */
#endif
        double absh = s->hnext;
#if !(defined(MK_MUTATE) && MK_MUTATE == 884)
        if (s->hmax > 0 && absh > s->hmax) absh = s->hmax; /* planted fault 884: hmax not applied */
#endif
        int done = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 983
        if (rem <= 1.1 * absh) absh = rem, done = 1; /* planted fault 983: the stretch past hmax */
#else
#if defined(MK_MUTATE) && MK_MUTATE == 1043
        if (rem <= 1.1 * absh && !(s->hmax > 0 && rem > s->hmax * (1 + 1e-12))) absh = rem, done = 1; /* planted fault 1043: past hmax by 1e-12 of it */
#else
        if (rem <= 1.1 * absh && !(s->hmax > 0 && rem > s->hmax + tround)) absh = rem, done = 1; /* stretched (past hmax by at most the clock's ulp) or shortened to land on t1 */
#endif
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 880)
        else if (rem <= 8 * absh) {
            /* a count within rounding of a whole number is that number (the time left is exact to rounding, so
               rem / h lands a hair over a whole one, and ceil's one more step would shorten them all); at least 2
               where hmax refused the stretch */
#if defined(MK_MUTATE) && MK_MUTATE == 989
            const double m = ceil(rem / absh); /* planted fault 989: the count taken past rounding */
#else
            const double m = fmax(2, ceil(rem / absh * (1 - 1e-12)));
#endif
            absh = rem / m;
        } /* planted fault 880: no equal steps */
#endif
        /* the last 8 steps to t1 equal (MADE UP 8, past the k + 2 steps at one h that growth waits for): a run in
           pieces of one length keeps one step from piece to piece, where a rescale at each end would reset that
           count every piece; a change within rounding is no change. Further from t1 the count of steps left can
           flip with t's rounding of tiny steps, so no division there */
#if defined(MK_MUTATE) && MK_MUTATE == 1044
        if (fabs(absh - s->hd) <= 1e-12 * s->hd) absh = s->hd; /* planted fault 1044: the landing snapped too */
#else
        if ((!done || fabs(absh - s->hd) <= tround) && fabs(absh - s->hd) <= 1e-12 * s->hd) absh = s->hd;
#endif
        if (!(absh >= hmin) && !done) return -1;
        if (absh != s->hd) {
            mk_bdf_rescale_(s, absh / s->hd);
            s->hd = absh, s->nconhk = 0;
        }
        if (s->jold) {
            if (!s->jac) s->f(t, s->y, s->fv, s->ctx), s->st.evals++;
            mk_bdf_jac_(s, s->fv), s->jold = 0;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 872
        const double hg = absh / (mk_bdf_g_[k - 1] * (1 + mk_bdf_kappa_(s, k))); /* planted fault 872: kappa's sign */
#else
        const double hg = absh / (mk_bdf_g_[k - 1] * (1 - mk_bdf_kappa_(s, k)));
#endif
        /* Newton's test after LSODE's: the iteration error under 0.5 / (k + 2) of the tolerance (0.05 / (k + 2)
           from a rate kept from earlier steps). An iteration stopped with a share rate of the predictor's error
           left feeds that error to the next predictor, which amplifies alternating errors by up to 2^(k+1): past
           a gain 2^(k+1) rate of 1 it sustains itself, fills the k+1-th difference and the step freezes (ode15s's
           0.5 and 0.05 froze Robertson's problem; a J kept from a fast change of the Jacobian, rate 0.055 at
           order 5, froze a smooth solution). So one iteration is enough only below that gain. (Asking for a new J
           above it as well took 5 times the Jacobians and held Van der Pol at mu 1e6 on its slow branch past the
           fold: not done.) */
        const double tol_it = 0.5 / (k + 2), tol_old = 0.05 / (k + 2), gain = ldexp(1.0, k + 1);
        /* the differences, Newton and the time all move by absh: the clock tnew is the nearest double to the new
           time and tcn what its rounding left (on a clock past 2^30 s a step of 21.4 ulps, taken as the 21 or 22 ulps
           t can move, would put y 1.9 % of the step off its time at every step) */
        double tnew = t1, tcn = 0;
        if (!done) mk_bdf_clock_(t, s->tc, absh, &tnew, &tcn);
        int conv = 0;
        if (hg != s->hglu && mk_bdf_factor_(s, hg)) goto newton_failed;
        /* the predictor, the constant part psi, and the Newton iteration for the correction dk1 */
        for (int i = 0; i < n; i++) {
            double yp = s->y[i], ps = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 870
            for (int j = 0; j < k - 1; j++) /* planted fault 870: the predictor without its last difference */
#else
            for (int j = 0; j < k; j++)
#endif
                yp += s->dif[(size_t)j * n + i];
            for (int j = 0; j < k; j++)
#if defined(MK_MUTATE) && MK_MUTATE == 871
                ps += s->dif[(size_t)j * n + i]; /* planted fault 871: gamma_j left out of psi */
#else
                ps += mk_bdf_g_[j] * s->dif[(size_t)j * n + i];
#endif
            s->ynew[i] = yp, s->psi[i] = ps * hg / absh, s->dk1[i] = 0;
        }
        mk_bdf_scale_(s, s->y, s->ynew);
        {
            const double minnrm = 100 * DBL_EPSILON * mk_bdf_norm_(n, s->ynew, s->sc);
            double oldnrm = 0;
            for (int it = 1; it <= 4; it++) {
                s->f(tnew, s->ynew, s->fv, s->ctx), s->st.evals++;
                for (int i = 0; i < n; i++) s->del[i] = hg * s->fv[i] - (s->psi[i] + s->dk1[i]);
                s->st.iters++;
#if defined(MK_MUTATE) && MK_MUTATE == 1001
                for (int i = 0; i < n; i++) s->del[i] /= s->ds[i]; /* planted fault 1001: the row scales not applied */
#else
                for (int i = 0; i < n; i++) s->del[i] = s->del[i] / s->ds[i] * s->rs[i];
#endif
                if (mk_lu_solve(s->M, n, s->piv, s->del)) break;
                for (int i = 0; i < n; i++) s->del[i] *= s->cs[i] * s->ds[i];
                const double nrm = mk_bdf_norm_(n, s->del, s->sc);
                if (!isfinite(nrm)) break;
                for (int i = 0; i < n; i++) s->dk1[i] += s->del[i], s->ynew[i] += s->del[i];
                if (nrm <= minnrm) { conv = 1; break; }
                if (it == 1) {
                    if (s->havrate) {
                        if (gain * s->rate < 1 && nrm * s->rate / (1 - s->rate) <= tol_old) { conv = 1; break; }
                    } else s->rate = 0;
                } else if (nrm > 0.9 * oldnrm) {
                    /* stalled: f's rounding (eps |J| |y| h, near the tolerance at a tight rtol) is all that is left
                       when the correction is already under the iteration's tolerance; otherwise a failure */
                    conv = nrm <= tol_it;
                    break;
                }
                else {
                    s->rate = fmax(0.9 * s->rate, nrm / oldnrm), s->havrate = 1;
                    const double errit = nrm * s->rate / (1 - s->rate);
                    if (errit <= tol_it) { conv = 1; break; }
                    if (it == 4 || tol_it < errit * pow(s->rate, 4 - it)) break;
                }
                oldnrm = nrm;
            }
        }
        if (!conv) {
        newton_failed:
            s->st.nfails++;
            if (!s->jcur) {
                /* a Jacobian from an earlier step: a new one at this step's start, then the same step again */
                if (!s->jac) s->f(t, s->y, s->fv, s->ctx), s->st.evals++;
                mk_bdf_jac_(s, s->fv);
                continue;
            }
            if (!(absh > hmin)) return -1;
            s->hnext = fmax(0.3 * absh, hmin), s->nconhk = 0;
            continue;
        }
        /* the error test */
        mk_bdf_scale_(s, s->y, s->ynew);
        double err = mk_bdf_norm_(n, s->dk1, s->sc) * mk_bdf_econ_(s, k);
        if (!isfinite(err)) err = 1e10;
        if (err > 1) {
            s->st.rejected++;
            if (!(absh > hmin)) return -1;
            if (nofail) {
                nofail = 0;
                double hopt = absh * fmax(0.1, 0.833 * pow(err, -1.0 / (k + 1)));
                if (k > 1) {
                    const double ekm1 = mk_bdf_norm_(n, s->dif + (size_t)(k - 1) * n, s->sc) * mk_bdf_econ_(s, k - 1);
                    const double hkm1 = absh * fmax(0.1, 0.769 * pow(ekm1, -1.0 / k));
                    if (hkm1 > hopt) hopt = fmin(absh, hkm1), s->k = k - 1;
                }
                s->hnext = fmax(hmin, hopt);
            } else s->hnext = fmax(hmin, 0.5 * absh);
#if defined(MK_MUTATE) && MK_MUTATE == 885
            s->hnext = absh; /* planted fault 885: a rejected step tried again at its own size */
#endif
            s->nconhk = 0;
            continue;
        }
        /* accepted: the differences of y_{n+1}, then the order and the step for the next */
        s->st.accepted++;
        double *dk = s->dif + (size_t)k * n, *dk2 = dk + n;
        for (int i = 0; i < n; i++) dk2[i] = s->dk1[i] - dk[i], dk[i] = s->dk1[i];
#if defined(MK_MUTATE) && MK_MUTATE == 875
        for (int j = 0; j < k; j++) /* planted fault 875: the sums taken upward, from differences not yet updated */
#else
        for (int j = k - 1; j >= 0; j--)
#endif
            for (int i = 0; i < n; i++) s->dif[(size_t)j * n + i] += s->dif[(size_t)(j + 1) * n + i];
        memcpy(s->y, s->ynew, sizeof *s->y * (size_t)n);
        s->hlast = tnew - s->t, s->tlast = s->t, s->t = tnew, s->tc = tcn, s->jcur = 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 876) /* planted fault 876: no new J for a slow contraction */
        if (s->havrate && s->rate > 0.2) s->jold = 1; /* MADE UP 0.2: a slow contraction asks for a new J next step */
#endif
        s->hnext = absh;
        if (s->nconhk < s->kmax + 2) s->nconhk++;
        if (s->nconhk >= k + 2) {
            double temp = 1.2 * pow(err, 1.0 / (k + 1)), hopt = temp > 0.1 ? absh / temp : 10 * absh;
            int kopt = k;
            if (k > 1) {
                const double e = mk_bdf_norm_(n, s->dif + (size_t)(k - 1) * n, s->sc) * mk_bdf_econ_(s, k - 1);
                temp = 1.3 * pow(e, 1.0 / k);
                const double hk = temp > 0.1 ? absh / temp : 10 * absh;
                if (hk > hopt) hopt = fmin(absh, hk), kopt = k - 1;
            }
#if defined(MK_MUTATE) && MK_MUTATE == 881
            if (k < 1) { /* planted fault 881: the order never raised */
#else
            if (k < s->kmax) {
#endif
                const double e = mk_bdf_norm_(n, dk2, s->sc) * mk_bdf_econ_(s, k + 1);
                temp = 1.4 * pow(e, 1.0 / (k + 2));
                const double hk = temp > 0.1 ? absh / temp : 10 * absh;
                if (hk > hopt) hopt = hk, kopt = k + 1;
            }
            /* an increase scales the differences by up to rho^k (R's entries), and with them their rounding: an
               invariant whose terms are small beside the rounding of others (E5's y2 - y3 - y4) keeps what it
               gains, so rho^k <= 32 (ode15s allows 10 at any order) */
#if !(defined(MK_MUTATE) && MK_MUTATE == 883)
            const double cap = fmin(10, pow(2.0, 5.0 / kopt)); /* planted fault 883: ode15s's 10 at any order */
#else
            const double cap = 10;
#endif
            if (hopt > cap * absh) hopt = cap * absh;
            if (hopt > absh) s->hnext = hopt, s->k = kopt;
        }
        return 0;
    }
}

/* y at t in the last step [s->tlast, s->t] from the differences' polynomial (no call of f). 0, or -1 for a
   t outside it or no step taken yet (t = s->t gives the state itself where t is the integrator's time exactly, tc 0) */
static inline int mk_bdf_dense(const mk_bdf_state *s, double t, double *y)
{
    const int n = s->n;
    if (t == s->t && s->tc == 0) {
        if (n > 0) memcpy(y, s->y, sizeof *y * (size_t)n);
        return 0;
    }
    if (!(s->hlast > 0) || !(t <= s->t) || !(t >= s->tlast)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 982
    const double x = (t - s->t) / s->hd; /* planted fault 982: the polynomial read on the clock, not the time */
#else
    const double x = ((t - s->t) - s->tc) / s->hd; /* from the integrator's time t + tc */
#endif
    double c[5];
    for (int j = 0, p = 1; j < s->k; j++, p++) {
#if defined(MK_MUTATE) && MK_MUTATE == 879
        c[j] = (j ? c[j - 1] : 1) * (x + p) / p; /* planted fault 879: the polynomial's nodes one step off */
#else
        c[j] = (j ? c[j - 1] : 1) * (x + p - 1) / p;
#endif
    }
    for (int i = 0; i < n; i++) {
        double v = s->y[i];
        for (int j = 0; j < s->k; j++) v += c[j] * s->dif[(size_t)j * n + i];
        y[i] = v;
    }
    return 0;
}

/* advance to t1 >= s->t (with past, to the first step end at or past t1); y gets y(t1). 0 or -1 */
static inline int mk_bdf_run(mk_bdf_state *s, double t1, double *y)
{
#if defined(MK_MUTATE) && MK_MUTATE == 984
    if (!isfinite(t1) || (!s->past && t1 < s->t)) { /* planted fault 984: a refused request writes y */
        if (s->n > 0) memcpy(y, s->y, sizeof *y * (size_t)s->n);
        return -1;
    }
#endif
    if (!isfinite(t1)) return -1; /* refused requests leave y untouched */
    long used = 0;
    if (s->past && t1 < s->t) {
#if defined(MK_MUTATE) && MK_MUTATE == 888
        if (s->n > 0) memcpy(y, s->y, sizeof *y * (size_t)s->n); /* planted fault 888: the state, not y(t1) */
        return 0;
#else
        return mk_bdf_dense(s, t1, y);
#endif
    }
    if (t1 < s->t) return -1;
    if (s->n == 0) { s->t = t1; return 0; }
    if (t1 > s->t && !s->started && mk_bdf_start_(s, t1 - s->t)) {
        memcpy(y, s->y, sizeof *y * (size_t)s->n);
        return -1;
    }
    while (s->t < t1 || (s->t == t1 && s->tc < 0)) { /* until the integrator's time t + tc reaches t1 */
        if (mk_bdf_take_(s, s->past ? HUGE_VAL : t1, &used)) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 985) /* planted fault 985: a failure leaves y as it came */
            memcpy(y, s->y, sizeof *y * (size_t)s->n); /* a failure gives the last accepted state */
#endif
            return -1;
        }
    }
    if (s->past && (s->t > t1 || s->tc != 0)) return mk_bdf_dense(s, t1, y);
    memcpy(y, s->y, sizeof *y * (size_t)s->n);
    return 0;
}

/* from t0 to t1 >= t0 in one call: y holds y(t0) and gets y(t1); st (may be NULL) is added to. 0, -1, -2 */
static inline int mk_bdf(mk_odefn f, mk_odejac jac, void *ctx, int n, double t0, double *y, double t1, const mk_bdf_opts *o, mk_bdf_stats *st)
{
    mk_bdf_state s;
    int r = mk_bdf_init(&s, f, jac, ctx, n, t0, y, o);
    if (r) return r;
    r = !isfinite(t1) || t1 < t0 ? -1 : mk_bdf_run(&s, t1, y);
    if (st) {
        st->accepted += s.st.accepted, st->rejected += s.st.rejected, st->evals += s.st.evals, st->jacs += s.st.jacs;
        st->lus += s.st.lus, st->iters += s.st.iters, st->nfails += s.st.nfails;
    }
    mk_bdf_free(&s);
    return r;
}
#endif
