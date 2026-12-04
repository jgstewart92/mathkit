/* Linear state estimation and single-input identification, with row-major matrices.
   The filter takes discrete-time F, H, Q and R for independent zero-mean process
   and measurement errors. A step allocates nothing. All arrays, including work
   and optional outputs, must be disjoint. Failure leaves every output except
   scratch unchanged. A finite, exactly symmetric covariance may be singular.
   Its correlation matrix must pass Cholesky with 8 n eps diagonal slack for
   roundoff. The innovation covariance itself must be positive definite. */
#ifndef MK_CTRL_EST_H
#define MK_CTRL_EST_H
#include "mk_corr.h"
#include "mk_eig.h"
#include "mk_opt.h"

static inline int mk_ctrl_est_finite_(const double *a, size_t count)
{
    if (!a) return 0;
    for (size_t i = 0; i < count; ++i)
        if (!isfinite(a[i])) return 0;
    return 1;
}

static inline double mk_ctrl_est_dot_(const double *a, int sa, const double *b, int sb, int count)
{
    double sum = 0;
    for (int i = 0; i < count; ++i) sum += a[i*sa] * b[i*sb];
    return sum;
}

static inline int mk_ctrl_est_cov_(const double *p, int n, double *scratch)
{
    if (!p) return 0;
    for (int i = 0; i < n; ++i) {
        const double d = p[i*n+i];
        if (!isfinite(d) || d < 0) return 0;
        scratch[i*n+i] = 1 + 8*n*DBL_EPSILON;
        const double di = sqrt(d);
        for (int j = 0; j < i; ++j) {
            const double cij = p[i*n+j], dj = sqrt(p[j*n+j]);
            if (!isfinite(cij) || cij != p[j*n+i]) return 0;
            if (di == 0 || dj == 0) {
                if (cij != 0) return 0;
                scratch[i*n+j] = 0;
            } else {
                scratch[i*n+j] = (cij / fmax(di,dj)) / fmin(di,dj);
            }
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3773
    return 1; /* a positive diagonal mistaken for a positive semidefinite matrix */
#else
    return mk_chol(scratch,n) == 0;
#endif
}

/* t_i = sum_k |a_ik| sqrt(p_kk). A semidefinite p has |p_kl| <= sqrt(p_kk p_ll), so (|A||P||A|')_ij <= t_i t_j. */
static inline double mk_ctrl_est_reach_(const double *row, int cols, const double *p)
{
    double t = 0;
    for (int k = 0; k < cols; ++k) t += fabs(row[k])*sqrt(p[k*cols+k]);
    return t;
}

/* Rounding moves a computed A P A' (+ B Q B') by E with |E_ij| <= g t_i t_j, g = (2 cols + 2) eps for each
   product. Since t t' <= n diag(t^2) in the semidefinite order, adding n g t_i^2 to diagonal i covers it. */
static inline double mk_ctrl_est_slack_(int i, int n, const double *a, int ca, const double *pa,
                                        const double *b, int cb, const double *pb)
{
    const double ta = mk_ctrl_est_reach_(a+(size_t)i*ca,ca,pa);
    double s = (2.0*ca+2)*n*DBL_EPSILON*ta*ta;
    if (b) {
        const double tb = mk_ctrl_est_reach_(b+(size_t)i*cb,cb,pb);
        s += (2.0*cb+2)*n*DBL_EPSILON*tb*tb;
    }
    return s;
}

/* The covariance test for a result computed from semidefinite factors: a singular result is semidefinite
   only to its own rounding, so the test allows that rounding on the diagonal. The result is not changed. */
static inline int mk_ctrl_est_result_(const double *p, int n, double *scratch, const double *a, int ca,
                                      const double *pa, const double *b, int cb, const double *pb)
{
    for (int i = 0; i < n; ++i) {
        const double d = p[i*n+i] + mk_ctrl_est_slack_(i,n,a,ca,pa,b,cb,pb);
        if (!isfinite(d) || d < 0) return 0;
        scratch[i*n+i] = 1 + 8*n*DBL_EPSILON;
        const double di = sqrt(d);
        for (int j = 0; j < i; ++j) {
            const double cij = p[i*n+j], dj = sqrt(p[j*n+j] + mk_ctrl_est_slack_(j,n,a,ca,pa,b,cb,pb));
            if (!isfinite(cij) || cij != p[j*n+i]) return 0;
            if (di == 0 || dj == 0) {
                if (cij != 0) return 0;
                scratch[i*n+j] = 0;
            } else {
                scratch[i*n+j] = (cij / fmax(di,dj)) / fmin(di,dj);
            }
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3773
    return 1;
#else
    return mk_chol(scratch,n) == 0;
#endif
}

/* out = A P A' + base for A with rows x cols entries. Only the independent
   triangle is formed. base may be NULL for zero, or out for accumulation. */
static inline void mk_ctrl_est_propagate_(int rows, int cols, const double *a, const double *p,
                                         const double *base, double *ap, double *out)
{
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
            ap[i*cols+j] = mk_ctrl_est_dot_(a+i*cols,1,p+j,cols,cols);
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j <= i; ++j) {
            const double v = mk_ctrl_est_dot_(ap+i*cols,1,a+j*cols,1,cols) +
                             (base ? base[i*rows+j] : 0);
            out[i*rows+j] = v;
            out[j*rows+i] = v;
        }
}

/* Number of scratch doubles for n states, m measurements; m=0 for prediction
   only. A correction-sized block also suffices for prediction. Zero is invalid.
   mk_chol and the matrix subscripts require each squared dimension to fit int. */
static inline size_t mk_ctrl_kalman_work(int n, int m)
{
    if (n < 1 || n > 46340 || m < 0 || m > 46340) return 0;
    const size_t nn = (size_t)n*n;
    return m ? 3*nn + 2*(size_t)n*m + (size_t)m*m + n+m : 2*nn+n;
}

/* x <- F x + bu, P <- F P F' + Q. bu is the optional known control increment
   B u in state units. With x and bu both NULL, only P is advanced. */
static inline int mk_ctrl_kalman_predict(int n, const double *f, const double *q, const double *bu,
                                         double *x, double *p, double *work, size_t count)
{
    const size_t need = mk_ctrl_kalman_work(n,0);
    if (!need || !work || count < need || (!x && bu)) return -1;
    const size_t nn = (size_t)n*n;
    if (!mk_ctrl_est_finite_(f,nn) || !mk_ctrl_est_cov_(p,n,work) || !mk_ctrl_est_cov_(q,n,work)) return -1;
    double *prior = work+nn, *xp = prior+nn;
    if (x) {
        for (int i = 0; i < n; ++i) xp[i] = mk_ctrl_est_dot_(f+i*n,1,x,1,n) + (bu ? bu[i] : 0);
        if (!mk_ctrl_est_finite_(xp,n)) return -1;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3770
    q = NULL; /* omit process noise */
#endif
    mk_ctrl_est_propagate_(n,n,f,p,q,work,prior);
    if (!mk_ctrl_est_result_(prior,n,work,f,n,p,NULL,0,NULL)) return -1;
    if (x) memcpy(x,xp,(size_t)n*sizeof *x);
    memcpy(p,prior,nn*sizeof *p);
    return 0;
}

/* x <- x + K(z-Hx), K = P H' (H P H' + R)^-1. The posterior covariance uses
   the Joseph form. gain[n*m] may be NULL. With both x and z NULL, only the
   covariance and optional gain are computed. */
static inline int mk_ctrl_kalman_correct(int n, int m, const double *h, const double *r, const double *z,
                                         double *x, double *p, double *gain, double *work, size_t count)
{
    const size_t need = mk_ctrl_kalman_work(n,m);
    if (!need || m == 0 || !work || count < need || ((x == NULL) != (z == NULL))) return -1;
    const size_t nn = (size_t)n*n, nm = (size_t)n*m, mm = (size_t)m*m;
    double *k = work, *kr = k+nm, *s = kr+nm, *a = s+mm, *tmp = a+nn, *post = tmp+nn;
    double *xp = post+nn, *innovation = xp+n;
    if (!mk_ctrl_est_finite_(h,nm) || !mk_ctrl_est_cov_(p,n,tmp) || !mk_ctrl_est_cov_(r,m,s)) return -1;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j)
            k[i*m+j] = mk_ctrl_est_dot_(p+i*n,1,h+j*n,1,n);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j <= i; ++j)
            s[i*m+j] = r[i*m+j] + mk_ctrl_est_dot_(h+i*n,1,k+j,m,n);
    if (mk_chol(s,m) != 0) return -1;
    for (int i = 0; i < n; ++i)
        if (mk_chol_solve(s,m,k+i*m) != 0) return -1;
    if (x) {
        for (int j = 0; j < m; ++j)
            innovation[j] = z[j] - mk_ctrl_est_dot_(h+j*n,1,x,1,n);
        for (int i = 0; i < n; ++i) {
            const double inc = mk_ctrl_est_dot_(k+i*m,1,innovation,1,m);
#if defined(MK_MUTATE) && MK_MUTATE == 3771
            xp[i] = x[i] - inc; /* reverse the correction */
#else
            xp[i] = x[i] + inc;
#endif
        }
        if (!mk_ctrl_est_finite_(xp,n)) return -1;
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            a[i*n+j] = (i == j) - mk_ctrl_est_dot_(k+i*m,1,h+j,n,m);
    mk_ctrl_est_propagate_(n,n,a,p,NULL,tmp,post);
#if !(defined(MK_MUTATE) && MK_MUTATE == 3772) /* omit the measurement noise in the posterior covariance */
    mk_ctrl_est_propagate_(n,m,k,r,post,kr,post);
#endif
    if (!mk_ctrl_est_result_(post,n,tmp,a,n,p,k,m,r)) return -1;
    if (x) memcpy(x,xp,(size_t)n*sizeof *x);
    memcpy(p,post,nn*sizeof *p);
    if (gain) memcpy(gain,k,nm*sizeof *gain);
    return 0;
}

/* Return whether the error dynamics decay. The matrix is scratch. */
static inline int mk_ctrl_est_stable_(double *a, int n, double complex *poles)
{
    if (n == 1) return fabs(a[0]) < 1;
    if (mk_real_eig(a,n,NULL,poles) < 0) return 0;
    for (int i = 0; i < n; ++i)
        if (!(cabs(poles[i]) < 1)) return 0;
    return 1;
}

/* Iterate the discrete filtering Riccati equation from posterior p0 (NULL:
   identity). A stable deterministic process has the exact zero fixed point.
   post[n*n] and gain[n*m] are the steady posterior and correction
   gain. Each covariance change must be <= rtol in units of its two states'
   posterior standard deviations, and every pole of (I-KH)F inside the unit
   circle. Return 0 on success, 1 at maxit, -1 on invalid inputs, memory,
   arithmetic or an unstable fixed point. All temporary memory is freed. */
static inline int mk_ctrl_riccati(int n, int m, const double *f, const double *h, const double *q,
                                  const double *r, const double *p0, double rtol, int maxit,
                                  double *post, double *gain)
{
    const size_t nw = mk_ctrl_kalman_work(n,m);
    if (!nw || !m || !f || !h || !q || !r || !post || !gain || !(rtol > 0 && rtol < 1) || maxit < 1)
        return -1;
    const size_t nn = (size_t)n*n, nm = (size_t)n*m;
    double *block = malloc((nw+2*nn+nm)*sizeof *block);
    double complex *poles = malloc((size_t)n*sizeof *poles);
    if (!block || !poles) { free(block); free(poles); return -1; }
    double *p = block+nw, *last = p+nn, *k = last+nn;
    if (p0 && !mk_ctrl_est_cov_(p0,n,block)) { free(poles); free(block); return -1; }
    if (p0) memcpy(p,p0,nn*sizeof *p);
    else for (int i = 0; i < n*n; ++i) p[i] = i/n == i%n;
    size_t qi = 0;
    while (qi < nn && q[qi] == 0) ++qi;
    if (qi == nn) {
        memcpy(block,f,nn*sizeof *block);
        if (mk_ctrl_est_stable_(block,n,poles)) memset(p,0,nn*sizeof *p);
    }
    int status = 1;
    for (int it = 0; it < maxit; ++it) {
        memcpy(last,p,nn*sizeof *p);
        if (mk_ctrl_kalman_predict(n,f,q,NULL,NULL,p,block,nw) ||
            mk_ctrl_kalman_correct(n,m,h,r,NULL,NULL,p,k,block,nw)) { status = -1; break; }
        int close = 1;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j <= i; ++j) {
                const double s = sqrt(fmax(p[i*n+i],last[i*n+i])) * sqrt(fmax(p[j*n+j],last[j*n+j]));
                if (fabs(p[i*n+j]-last[i*n+j]) > rtol*s) close = 0;
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3774
        close = 1; /* accept a single update as a steady covariance */
#endif
        if (!close) continue;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                last[i*n+j] = (i == j) - mk_ctrl_est_dot_(k+i*m,1,h+j,n,m);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                block[i*n+j] = mk_ctrl_est_dot_(last+i*n,1,f+j,n,n);
        status = mk_ctrl_est_stable_(block,n,poles) ? 0 : -1;
        if (status == 0) {
            memcpy(post,p,nn*sizeof *post);
            memcpy(gain,k,nm*sizeof *gain);
        }
        break;
    }
    free(poles);
    free(block);
    return status;
}

/* From length n records, fit the monic model
   y[k] + sum_j a[j] y[k-1-j] = sum_j b[j] u[k-nk-j] + e[k].
   na may be zero, nb >= 1, sample delay nk >= 0 (zero permits feedthrough).
   coef is na denominator coefficients then nb numerator coefficients.
   More usable rows than coefficients and full column rank are required by
   mk_ols. rms (optional) is the one-step prediction error on those rows. */
static inline int mk_ctrl_arx(const double *u, const double *y, int n, int na, int nb, int nk,
                              double *coef, double *rms)
{
    if (n < 1 || na < 0 || nb < 1 || na > MK_LSTSQ_MAX || nb > MK_LSTSQ_MAX-na ||
        nk < 0 || nk > n-nb || !coef) return -1;
    const int nc = na+nb, lag = nk+nb-1, start = lag > na ? lag : na, rows = n-start;
    if (rows <= nc || rows > INT_MAX/nc || !mk_ctrl_est_finite_(u,n) || !mk_ctrl_est_finite_(y,n)) return -1;
    double *reg = malloc((size_t)rows*nc*sizeof *reg);
    if (!reg) return -1;
    for (int i = 0; i < rows; ++i) {
        const int k = start+i;
        for (int j = 0; j < na; ++j) reg[i*nc+j] = -y[k-1-j];
        for (int j = 0; j < nb; ++j)
#if defined(MK_MUTATE) && MK_MUTATE == 3775
            reg[i*nc+na+j] = u[k-j]; /* drop the input delay */
#else
            reg[i*nc+na+j] = u[k-nk-j];
#endif
    }
    double fit[MK_LSTSQ_MAX] = {0}, err = 0;
    int status = mk_ols(reg,y+start,rows,nc,fit,NULL,NULL,NULL);
#if defined(MK_MUTATE) && MK_MUTATE == 3776
    status = 0; /* accept unidentifiable coefficients */
#endif
    if (status == 0 && rms) {
        const double norm = sqrt((double)rows);
        for (int i = 0; i < rows; ++i) {
            const double pred = mk_ctrl_est_dot_(reg+i*nc,1,fit,1,nc);
            err = hypot(err,(pred-y[start+i])/norm);
        }
        if (!isfinite(err)) status = -1;
    }
    if (status == 0) {
        memcpy(coef,fit,(size_t)nc*sizeof *coef);
        if (rms) *rms = err;
    }
    free(reg);
    return status;
}

typedef struct { double gain, tau, delay, rms; } mk_ctrl_stepfit;

typedef struct {
    const double *t, *y;
    int n;
    double baseline, span, scale;
} mk_ctrl_est_step_;

/* Parameters are amplitude in record units, log(tau / span), and signed
   delay / span (the fit uses its absolute value to enforce causality). */
static inline void mk_ctrl_est_step_eval_(const mk_ctrl_est_step_ *s, double amp, double logtau,
                                          double raw_delay, int cols, double *res, double *jac)
{
    const double tau = exp(logtau), delay = fabs(raw_delay);
    for (int i = 0; i < s->n; ++i) {
        const double t = s->t[i] / s->span;
        const double w = t > delay ? (t-delay)/tau : 0;
        const double shape = -expm1(-w);
        if (res) res[i] = amp*shape - (s->y[i]-s->baseline)/s->scale;
        if (jac) {
            const double e = exp(-w);
            jac[cols*i] = shape;
            jac[cols*i+1] = e > 0 ? -amp*w*e : 0;
            if (cols == 3)
                jac[cols*i+2] = t > delay && e > 0 ? -amp*e*copysign(1.0,raw_delay)/tau : 0;
        }
    }
}

static inline void mk_ctrl_est_step_res_(const double *p, double *res, void *ctx)
{
    mk_ctrl_est_step_eval_(ctx,p[0],p[1],p[2],3,res,NULL);
}

static inline void mk_ctrl_est_step_jac_(const double *p, double *jac, void *ctx)
{
    mk_ctrl_est_step_eval_(ctx,p[0],p[1],p[2],3,NULL,jac);
}

static inline void mk_ctrl_est_step0_res_(const double *p, double *res, void *ctx)
{
    mk_ctrl_est_step_eval_(ctx,p[0],p[1],0,2,res,NULL);
}

static inline void mk_ctrl_est_step0_jac_(const double *p, double *jac, void *ctx)
{
    mk_ctrl_est_step_eval_(ctx,p[0],p[1],0,2,NULL,jac);
}

/* First-order-plus-delay model for a known input step du at time zero:
   y(t) = baseline + du*gain*(1-exp(-(t-delay)/tau)) for t > delay; baseline
   earlier. Pass strictly increasing times (irregular sampling allowed).
   A two-level crossing estimate initializes nonlinear least squares in output
   units; the zero-delay boundary is also fitted. This is a local fit;
   the three sensitivities must be independent,
   and the data must resolve a transition. rms is reported in output units.
   Return 0 or -1 for invalid/uninformative data, range or allocation failure. */
static inline int mk_ctrl_fopdt(const double *t, const double *y, int n, double baseline, double du,
                                mk_ctrl_stepfit *out)
{
    if (n < 4 || n > INT_MAX/6 || !t || !y || !out || !isfinite(baseline) || !isfinite(du) || du == 0) return -1;
    double peak = 0;
    for (int i = 0; i < n; ++i) {
        if (!isfinite(t[i]) || !isfinite(y[i]-baseline)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3779) /* accept samples out of order */
        if (i && !(t[i] > t[i-1])) return -1;
#endif
        const double delta = y[i]-baseline;
        if (fabs(delta) > fabs(peak)) peak = delta;
    }
    const double span = t[n-1], scale = fabs(peak);
    if (!(span > 0) || !(scale > 0)) return -1;
    mk_ctrl_est_step_ s = {t,y,n,baseline,span,scale};
    const double tail = (y[n-1]-baseline)/scale;
    const double amp = fabs(tail) > DBL_EPSILON ? tail : copysign(1.0,peak);
    double cross[2] = {0};
    const double levels[] = {-expm1(-0.5),-expm1(-1.5)};
    double prevt = 0, prevy = 0;
    int found = 0;
    for (int i = 0; i < n && found < 2; ++i) {
        if (t[i] <= 0) continue;
        const double ti = t[i]/span, yi = ((y[i]-baseline)/scale)/amp;
        while (found < 2 && yi >= levels[found] && prevy < levels[found]) {
            cross[found] = prevt + (levels[found]-prevy)/(yi-prevy)*(ti-prevt);
            ++found;
        }
        prevt = ti;
        prevy = yi;
    }
    const double tau0 = found == 2 && cross[1] > cross[0] ? cross[1]-cross[0] : 1;
    double pars[] = {amp,log(tau0),fmax(0.0,cross[0]-0.5*tau0)};
    double cost = mk_lm(mk_ctrl_est_step_res_,mk_ctrl_est_step_jac_,&s,n,3,pars,NULL);
    double boundary[] = {amp,log(tau0)};
    const double boundary_cost = mk_lm(mk_ctrl_est_step0_res_,mk_ctrl_est_step0_jac_,&s,n,2,boundary,NULL);
    if (boundary_cost >= 0 && (!(cost >= 0) || boundary_cost < cost)) {
        pars[0] = boundary[0];
        pars[1] = boundary[1];
        pars[2] = 0;
        cost = boundary_cost;
    }
    if (!(cost >= 0) || !isfinite(cost)) return -1;
    mk_ctrl_stepfit fit = {
        (double)((long double)pars[0]*(long double)scale/(long double)du),
        exp(pars[1])*span, fabs(pars[2])*span, sqrt(cost/n)*scale
    };
#if defined(MK_MUTATE) && MK_MUTATE == 3777
    fit.delay = 0; /* report instantaneous response onset */
#elif defined(MK_MUTATE) && MK_MUTATE == 3778
    fit.gain = pars[0]*scale; /* confuse output amplitude with steady gain */
#endif
    if (!isfinite(fit.gain) || fit.gain == 0 || !(fit.tau > 0) || !isfinite(fit.tau) ||
        !isfinite(fit.delay) || !(fit.delay < span) || !isfinite(fit.rms)) return -1;
    double *jac = calloc((size_t)n*4,sizeof *jac);
    if (!jac) return -1;
    mk_ctrl_est_step_jac_(pars,jac,&s);
    double coeff[3];
    const int status = mk_ols(jac,jac+(size_t)n*3,n,3,coeff,NULL,NULL,NULL);
    free(jac);
    if (status != 0) return -1;
    *out = fit;
    return 0;
}
#endif
