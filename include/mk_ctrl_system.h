/* Single-input, single-output linear systems. Coefficients descend in powers of s
   or z. State arrays are row-major. A zero sample period means continuous time.
   Delays and sample periods are in seconds. Builders commit outputs together on
   success (0); -1 refuses invalid data, short storage or a failed calculation.
   Supplied output buffers must be mutually disjoint. */
#ifndef MK_CTRL_SYSTEM_H
#define MK_CTRL_SYSTEM_H
#include "mk_linalg.h"
#include <float.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct {
    int nb, na;
    const double *b, *a;
    double dt, delay;
} mk_ctrl_tf;

typedef struct {
    int n;
    const double *a, *b, *c;
    double d, dt, delay;
} mk_ctrl_ss;

static inline int mk_ctrl_sys_finite_(const double *v, size_t n)
{
    if (n && !v) return 0;
    for (size_t i = 0; i < n; ++i) if (!isfinite(v[i])) return 0;
    return 1;
}

/* An explicit sampled delay must be a whole number of samples. Allow the
   rounding in declaring a decimal period and its multiple; zero is exact. */
static inline int mk_ctrl_delay_samples(double delay, double dt)
{
    if (!isfinite(delay) || delay < 0 || !(dt > 0) || !isfinite(dt)) return -1;
    if (delay == 0) return 0;
    long double q = (long double)delay/(long double)dt, m = roundl(q);
    if (!(m >= 1 && m <= INT_MAX)) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3761)
    if (fabsl(q-m) > 2*(long double)DBL_EPSILON*m) return -1;
#endif
    return (int)m;
}

static inline int mk_ctrl_sys_time_(double dt, double delay)
{
    return isfinite(dt) && dt >= 0 && isfinite(delay) && delay >= 0 &&
           (dt == 0 || mk_ctrl_delay_samples(delay, dt) >= 0);
}

static inline int mk_ctrl_tf_valid_(const mk_ctrl_tf *g)
{
    return g && g->nb > 0 && g->na >= g->nb && g->na <= 46341 &&
           mk_ctrl_sys_time_(g->dt, g->delay) &&
           mk_ctrl_sys_finite_(g->a, (size_t)g->na) && g->a[0] != 0 &&
           mk_ctrl_sys_finite_(g->b, (size_t)g->nb);
}

/* Caller storage in doubles for A, B, C; SIZE_MAX outside the dense solver's
   index range. A pure gain has no state and needs no array storage. */
static inline size_t mk_ctrl_ss_size(int n)
{
    return n < 0 || n > 46340 ? SIZE_MAX : (size_t)n*((size_t)n+2);
}

static inline int mk_ctrl_ss_valid_(const mk_ctrl_ss *s)
{
    if (!s || mk_ctrl_ss_size(s->n) == SIZE_MAX || !isfinite(s->d) ||
        !mk_ctrl_sys_time_(s->dt, s->delay)) return 0;
    size_t n = (size_t)s->n;
    return mk_ctrl_sys_finite_(s->a,n*n) && mk_ctrl_sys_finite_(s->b,n) &&
           mk_ctrl_sys_finite_(s->c,n);
}

static inline int mk_ctrl_sys_room_(int n, double *store, size_t len)
{
    size_t need = mk_ctrl_ss_size(n);
    return need != SIZE_MAX && len >= need && (!need || store);
}

static inline int mk_ctrl_sys_commit_(int n, double d, double dt, double delay,
                                      const double *tmp, double *store, mk_ctrl_ss *out)
{
    size_t need = mk_ctrl_ss_size(n), nn = (size_t)n*n;
    if (!isfinite(d) || !mk_ctrl_sys_finite_(tmp, need)) return -1;
    if (need) memcpy(store,tmp,need*sizeof *store);
    mk_ctrl_ss s = {n, n ? store : NULL, n ? store+nn : NULL,
                    n ? store+nn+n : NULL, d, dt, delay};
    *out = s;
    return 0;
}

/* Descending coefficients, nonzero leading coefficient, zeroed matrix. */
static inline void mk_ctrl_companion_(const double *coef, int order, double *matrix)
{
    long double lead = (long double)coef[0];
    for (int j = 0; j < order; ++j) {
        matrix[j] = (double)(-(long double)coef[j+1]/lead);
        if (j) matrix[(size_t)j*order+j-1] = 1;
    }
}

/* Controllable companion realization, including the direct term of a proper
   transfer function. Store may overlap input coefficients. */
static inline int mk_ctrl_tf_ss(const mk_ctrl_tf *g, double *store, size_t len, mk_ctrl_ss *out)
{
    if (!out || !mk_ctrl_tf_valid_(g)) return -1;
    int n = g->na-1, shift = g->na-g->nb;
    if (!mk_ctrl_sys_room_(n,store,len)) return -1;
    long double divisor = (long double)g->a[0];
    long double direct = shift ? 0 : (long double)g->b[0]/divisor;
    double *tmp = n ? calloc(mk_ctrl_ss_size(n),sizeof *tmp) : NULL;
    if (n && !tmp) return -1;
    if (n) {
        size_t nn = (size_t)n*n;
        mk_ctrl_companion_(g->a,n,tmp);
        tmp[nn] = 1;
        for (int j = 0; j < n; ++j) {
            long double b = j+1 < shift ? 0 : (long double)g->b[j+1-shift]/divisor;
#if defined(MK_MUTATE) && MK_MUTATE == 3750
            tmp[nn+n+j] = (double)b; /* lose the numerator correction for direct feedthrough */
#else
            long double a = (long double)g->a[j+1]/divisor;
            tmp[nn+n+j] = (double)(b-direct*a);
#endif
        }
    }
    int rc = mk_ctrl_sys_commit_(n,(double)direct,g->dt,g->delay,tmp,store,out);
    free(tmp);
    return rc;
}

/* Whole intervals and residual for a physical continuous delay. Apart from a
   specified grid point q*h, retain the side of the grid point and its residual.
   Even an arbitrarily short positive delay changes the output at the step edge. */
static inline int mk_ctrl_sys_split_(double delay, double h, long double *residual)
{
    long double ratio = (long double)delay/(long double)h, nearest = roundl(ratio);
    if (!(ratio >= 0 && ratio <= INT_MAX)) return -1;
    if (delay == 0 || (nearest >= 1 && delay == (double)nearest*h)) {
        *residual = 0;
        return (int)nearest;
    }
    int q = (int)floorl(ratio);
    *residual = fmal(-(long double)q,(long double)h,(long double)delay);
    return q;
}

static inline int mk_ctrl_zoh_order(const mk_ctrl_ss *s, double h)
{
    if (!mk_ctrl_ss_valid_(s) || s->dt != 0 || !(h > 0) || !isfinite(h)) return -1;
    long double r;
    int q = mk_ctrl_sys_split_(s->delay,h,&r);
    return q < 0 || q > 46340-s->n-(r != 0) ? -1 : s->n+q+(r != 0);
}

/* exp(t[A B;0 0]) gives both transition blocks without an inverse of A.
   Scale using A alone: the last column is linear in B. For ||t A|| <= 1/2,
   the omitted tail of the 20-term phi_1 series is below 2*(1/2)^20/21!.
   Retain small diagonal increments through squaring in mixed time-scale systems. */
static inline int mk_ctrl_sys_hold_(const mk_ctrl_ss *s, long double t, double *result)
{
    int n = s->n, m = n+1, scale = 0;
    size_t mm = (size_t)m*m;
    long double norm = 0;
    for (int i = 0; i < n; ++i) {
        long double row = 0;
        for (int j = 0; j < n; ++j) row += fabsl((long double)s->a[(size_t)i*n+j]);
        norm = fmaxl(norm,t*row);
    }
    if (!isfinite(norm)) return -1;
    if (norm > 0.5L) {
        (void)frexpl(norm,&scale);
        ++scale;
    }
    long double step = ldexpl(t,-scale);
    long double *mem = calloc(3*mm+2*(size_t)m,sizeof *mem);
    if (!mem) return -1;
    long double *x = mem, *e = x+mm, *p = e+mm, *diag = p+mm, *nextdiag = diag+m;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) x[(size_t)i*m+j] = step*(long double)s->a[(size_t)i*n+j];
        x[(size_t)i*m+n] = step*(long double)s->b[i];
    }
    for (int i = 0; i < m; ++i) e[(size_t)i*m+i] = 1;
    for (int k = 20; k >= 1; --k) {
        for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) {
            long double v = 0;
            for (int l = 0; l < m; ++l) v += x[(size_t)i*m+l]*e[(size_t)l*m+j];
            long double term = v/k;
            if (k == 1 && i == j) diag[i] = term;
            p[(size_t)i*m+j] = (i == j)+term;
        }
        long double *swap = e; e = p; p = swap;
    }
    for (int k = 0; k < scale; ++k) {
        for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) {
            long double v = 0;
            for (int l = 0; l < m; ++l) v += e[(size_t)i*m+l]*e[(size_t)l*m+j];
            if (i == j && fabsl(diag[i]) < 0.25L) {
                long double d = diag[i]*(2+diag[i]);
                for (int l = 0; l < m; ++l)
                    if (l != i) d += e[(size_t)i*m+l]*e[(size_t)l*m+i];
                nextdiag[i] = d;
                v = 1+d;
            } else if (i == j) nextdiag[i] = v-1;
            p[(size_t)i*m+j] = v;
        }
        memcpy(diag,nextdiag,(size_t)m*sizeof *diag);
        long double *swap = e; e = p; p = swap;
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j) result[(size_t)i*m+j] = (double)e[(size_t)i*m+j];
    free(mem);
    return mk_ctrl_sys_finite_(result,(size_t)n*m) ? 0 : -1;
}

/* Exact held-input sampling in real arithmetic, including singular A and
   direct feedthrough D. A delay q*h+r appends past samples u[k-1], u[k-2], ...
   in that order, including one extra sample if r>0. Zero initial history
   means zero input before sample zero. The resulting delay is inside A,B,C,D. */
static inline int mk_ctrl_zoh(const mk_ctrl_ss *s, double h, double *store, size_t len,
                              mk_ctrl_ss *out)
{
    int m = mk_ctrl_zoh_order(s,h);
    if (!out || m < 0 || !mk_ctrl_sys_room_(m,store,len)) return -1;
    if (!m) return mk_ctrl_sys_commit_(0,s->d,h,0,NULL,store,out);
    long double r;
    int q = mk_ctrl_sys_split_(s->delay,h,&r), n = s->n, width = n+1;
    size_t need = mk_ctrl_ss_size(m), block = (size_t)n*width;
    double *tmp = calloc(need + block*(1u+(r != 0)),sizeof *tmp);
    if (!tmp) return -1;
    double *b = tmp+(size_t)m*m, *c = b+m, *late = tmp+need, *early = late+block;
    int rc = -1;
    if (n && (mk_ctrl_sys_hold_(s,(long double)h-r,late) ||
              (r != 0 && mk_ctrl_sys_hold_(s,r,early)))) goto done;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            long double v = (long double)late[(size_t)i*width+j];
            if (r != 0) {
                v = 0;
                for (int l = 0; l < n; ++l)
                    v += (long double)late[(size_t)i*width+l]*(long double)early[(size_t)l*width+j];
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3751
            if (i == j) v += 0.125L; /* perturb state transition */
#endif
            tmp[(size_t)i*m+j] = (double)v;
        }
        double recent = late[(size_t)i*width+n];
#if defined(MK_MUTATE) && MK_MUTATE == 3752
        recent *= 0.5; /* halve held input */
#endif
        if (!q) b[i] = recent;
        else tmp[(size_t)i*m+n+q-1] = recent;
        if (r != 0) {
            long double old = 0;
            for (int l = 0; l < n; ++l)
                old += (long double)late[(size_t)i*width+l]*(long double)early[(size_t)l*width+n];
#if defined(MK_MUTATE) && MK_MUTATE == 3753
            old = 0; /* discard the input held during the fractional prefix */
#endif
            tmp[(size_t)i*m+n+q] = (double)old;
        }
        c[i] = s->c[i];
    }
    for (int i = n+1; i < m; ++i) tmp[(size_t)i*m+i-1] = 1;
    if (m > n) {
        b[n] = 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3754
        c[m-1] = 0; /* discard the delayed direct path */
#else
        c[m-1] = s->d;
#endif
    }
    rc = mk_ctrl_sys_commit_(m,m == n ? s->d : 0,h,0,tmp,store,out);
done:
    free(tmp);
    return rc;
}

/* Bilinear substitution s=(z-1)/(alpha*(z+1)); alpha=h/2 at zero prewarp
   or tan(omega*h/2)/omega, with omega in rad/s strictly below Nyquist.
   An integral transport delay is retained separately. For a fractional
   delay, build its continuous rational approximation first with mk_ctrl_pade. */
static inline int mk_ctrl_tustin(const mk_ctrl_ss *s, double h, double omega, double *store,
                                 size_t len, mk_ctrl_ss *out)
{
    if (!out || !mk_ctrl_ss_valid_(s) || s->dt != 0 || !(h > 0) || !isfinite(h) ||
        !isfinite(omega) || omega < 0 || mk_ctrl_delay_samples(s->delay,h) < 0 ||
        !mk_ctrl_sys_room_(s->n,store,len)) return -1;
    long double theta = 0.5L*(long double)omega*(long double)h;
#if defined(MK_MUTATE) && MK_MUTATE == 3760
    if (!(theta < 3.141592653589793238462643383279502884L)) return -1;
#else
    /* The caller's Nyquist frequency is expressed in double precision. */
    if (omega >= acos(-1.0)/h) return -1;
#endif
    long double alpha = omega ? tanl(theta)/(long double)omega : 0.5L*(long double)h;
#if defined(MK_MUTATE) && MK_MUTATE == 3755
    alpha = 0.5L*(long double)h; /* omit prewarping */
#endif
    int n = s->n;
    if (!n) return mk_ctrl_sys_commit_(0,s->d,h,s->delay,NULL,store,out);
    size_t nn = (size_t)n*n, need = mk_ctrl_ss_size(n);
    double *tmp = malloc((need+nn+n)*sizeof *tmp);
    int *piv = malloc((size_t)n*sizeof *piv);
    int rc = -1;
    if (!tmp || !piv) goto done;
    double *b = tmp+nn, *c = b+n, *lu = tmp+need, *col = lu+nn;
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
        lu[(size_t)i*n+j] = (double)((i == j)-alpha*(long double)s->a[(size_t)i*n+j]);
    if (!mk_ctrl_sys_finite_(lu,nn) || mk_lu(lu,n,piv)) goto done;
    for (int j = 0; j < n; ++j) {
        memset(col,0,(size_t)n*sizeof *col);
        col[j] = 1;
        if (mk_lu_solve(lu,n,piv,col)) goto done;
        long double cv = 0;
        for (int i = 0; i < n; ++i) {
            tmp[(size_t)i*n+j] = 2*col[i]-(i == j);
            cv += (long double)s->c[i]*(long double)col[i];
        }
        c[j] = (double)cv;
    }
    memcpy(col,s->b,(size_t)n*sizeof *col);
    if (mk_lu_solve(lu,n,piv,col)) goto done;
    long double direct = (long double)s->d;
    for (int i = 0; i < n; ++i) {
        b[i] = (double)(2*alpha*(long double)col[i]);
#if !(defined(MK_MUTATE) && MK_MUTATE == 3756)
        direct += alpha*(long double)s->c[i]*(long double)col[i];
#endif
    }
    rc = mk_ctrl_sys_commit_(n,(double)direct,h,s->delay,tmp,store,out);
done:
    free(piv);
    free(tmp);
    return rc;
}

/* Multiply a continuous transfer function by the diagonal [p/p] Pade
   approximation to its delay; the new delay is zero. For delay>0 the
   numerator and denominator each gain p coefficients. Output arrays may
   overlap input arrays. Normalization is Q(0)=1 for the delay factor. */
static inline int mk_ctrl_pade(const mk_ctrl_tf *g, int p, double *b, size_t nb, double *a,
                               size_t na, mk_ctrl_tf *out)
{
    if (!out || !b || !a || !mk_ctrl_tf_valid_(g) || g->dt != 0 || p < 0) return -1;
    if (g->delay == 0) p = 0;
    if (p > 46341-g->na) return -1;
    int bn = g->nb+p, an = g->na+p;
    if (nb < (size_t)bn || na < (size_t)an) return -1;
    long double *v = calloc((size_t)bn+an,sizeof *v);
    if (!v) return -1;
    long double coeff = 1;
    for (int k = 0; k <= p; ++k) {
        long double signed_coeff = k % 2 ? -coeff : coeff;
#if defined(MK_MUTATE) && MK_MUTATE == 3757
        signed_coeff = coeff; /* use the denominator sign in the numerator */
#endif
        for (int j = 0; j < g->nb; ++j) v[p-k+j] += signed_coeff*(long double)g->b[j];
        for (int j = 0; j < g->na; ++j) v[bn+p-k+j] += coeff*(long double)g->a[j];
        if (k != p) coeff *= (long double)g->delay*(p-k)/((long double)(k+1)*(2*p-k));
    }
    int rc = -1;
    if ((double)v[bn] == 0) goto done;
    for (int j = 0; j < bn+an; ++j) if (!isfinite((double)v[j])) goto done;
    for (int j = 0; j < bn; ++j) b[j] = (double)v[j];
    for (int j = 0; j < an; ++j) a[j] = (double)v[bn+j];
    *out = (mk_ctrl_tf){bn,an,b,a,0,0};
    rc = 0;
done:
    free(v);
    return rc;
}

/* One sampled state step with no allocation. u is the input arriving at the
   state equations, after any external transport delay. A ZOH model already
   contains its delay line. Output uses the state before the update. x[n],
   work[n] and y are disjoint. Only work is unspecified after refusal. */
static inline int mk_ctrl_ss_step(const mk_ctrl_ss *s, double u, double *x, double *work, double *y)
{
    if (!y || !mk_ctrl_ss_valid_(s) || s->dt <= 0 || !isfinite(u) ||
        !mk_ctrl_sys_finite_(x,(size_t)s->n) || (s->n && !work)) return -1;
    long double v = (long double)s->d*(long double)u;
    for (int i = 0; i < s->n; ++i) {
        v += (long double)s->c[i]*(long double)x[i];
        long double next = (long double)s->b[i]*(long double)u;
        for (int j = 0; j < s->n; ++j)
            next += (long double)s->a[(size_t)i*s->n+j]*(long double)x[j];
        work[i] = (double)next;
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 3758)
    if (!isfinite((double)v) || !mk_ctrl_sys_finite_(work,(size_t)s->n)) return -1;
#endif
    if (s->n) memcpy(x,work,(size_t)s->n*sizeof *x);
    *y = (double)v;
    return 0;
}

/* y[k] at t=k*h from rest with a constant input starting at t=0. Continuous
   systems are held exactly. A sampled system must use its own sample period. */
static inline int mk_ctrl_step_response(const mk_ctrl_ss *s, double h, double amplitude, int count,
                                        double *y)
{
    if (!mk_ctrl_ss_valid_(s) || !(h > 0) || !isfinite(h) || !isfinite(amplitude) ||
        count < 0 || (count && !y) || (s->dt != 0 && h != s->dt)) return -1;
    if (!count) return 0;
    mk_ctrl_ss model = *s;
    long double r = 0;
    int q;
    if (s->dt == 0) {
        /* A long transport line on a single step costs just a shift of its
           time index. No dense delay register is needed. */
        if ((long double)s->delay > (long double)count*(long double)h) {
            memset(y,0,(size_t)count*sizeof *y);
            return 0;
        }
        q = mk_ctrl_sys_split_(s->delay,h,&r);
        model.delay = (double)r;
    } else q = mk_ctrl_delay_samples(s->delay,h);
    if (q < 0) return -1;
    double *store = NULL, *tmp = NULL;
    int rc = -1;
    if (s->dt == 0) {
        int n = mk_ctrl_zoh_order(&model,h);
        if (n < 0) goto done;
        size_t len = mk_ctrl_ss_size(n);
        store = len ? malloc(len*sizeof *store) : NULL;
        if (mk_ctrl_zoh(&model,h,store,len,&model)) goto done;
    }
    tmp = calloc((size_t)count+2*(size_t)model.n,sizeof *tmp);
    if (!tmp) goto done;
    double *x = tmp+count, *work = x+model.n;
    for (int i = 0; i < count; ++i) {
        double u = i >= q ? amplitude : 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3759
        u = i > q ? amplitude : 0; /* shift the step one sample late */
#endif
        /* The final sample needs only its output, even if the next state
           would overflow immediately afterwards. */
        if (i+1 == count) {
            long double last = (long double)model.d*(long double)u;
            for (int j = 0; j < model.n; ++j) last += (long double)model.c[j]*(long double)x[j];
            tmp[i] = (double)last;
            if (!isfinite(tmp[i])) goto done;
        } else if (mk_ctrl_ss_step(&model,u,x,work,tmp+i)) goto done;
    }
    memcpy(y,tmp,(size_t)count*sizeof *y);
    rc = 0;
done:
    free(tmp);
    free(store);
    return rc;
}
#endif
