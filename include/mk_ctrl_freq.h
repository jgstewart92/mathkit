/* Single-loop frequency response and margins. Frequencies are rad/s and phases
   are radians. Delay affects phase. Discrete frequency lies at or below
   Nyquist. All arrays must be disjoint. Refusals leave outputs unchanged. */
#ifndef MK_CTRL_FREQ_H
#define MK_CTRL_FREQ_H
#include "mk_ctrl_system.h"
#include "mk_eig.h"
#include "mk_root.h"

typedef struct {
    double complex response; /* Nyquist coordinates */
    double db, phase;        /* Bode magnitude in dB and unwrapped phase */
} mk_ctrl_point;

typedef struct {
    double gain, wg;         /* gain factor at negative-real crossing, its frequency */
    double phase, wp;        /* signed phase margin at unity gain, its frequency */
    double delay, wd;        /* least additional nonnegative delay in seconds, its frequency */
} mk_ctrl_margin;

/* det(qI-A) from real Schur roots, then the numerator from successive
   coefficients of adj(qI-A)B. Keeps unobservable modes as common factors.
   store has 2*(n+1) doubles and out borrows it; both change only on success. */
static inline int mk_ctrl_ss_tf(const mk_ctrl_ss *s, double *store, size_t len, mk_ctrl_tf *out)
{
    if (!mk_ctrl_ss_valid_(s) || !store || !out) return -1;
    int n = s->n;
    size_t size = (size_t)n+1;
    if (len < 2*size) return -1;
    double *a = n ? malloc((size_t)n*n*sizeof *a) : NULL;
    double complex *p = n ? malloc((size_t)n*sizeof *p) : NULL;
    long double *work = calloc(4*size, sizeof *work);
    int rc = -1;
    if (!work || (n && (!p || !a))) goto done;
    if (n) memcpy(a, s->a, (size_t)n*n*sizeof *a);
    if (mk_real_eig(a, n, NULL, p)) goto done;
    long double *den = work, *num = den+size, *v = num+size, *next = v+size;
    den[0] = 1;
    for (int i = 0; i < n;) {
        long double re = (long double)creal(p[i]), im = (long double)cimag(p[i]);
        if (im == 0) {
            for (int j = i+1; j > 0; --j) den[j] -= re*den[j-1];
            ++i;
        } else {
            if (i+1 >= n || p[i+1] != conj(p[i])) goto done;
            for (int j = i+2; j > 0; --j)
                den[j] += -2*re*den[j-1] + (j > 1 ? (re*re+im*im)*den[j-2] : 0);
            i += 2;
        }
    }
    num[0] = (long double)s->d;
    for (int j = 0; j < n; ++j) v[j] = (long double)s->b[j];
    for (int k = 1; k <= n; ++k) {
        num[k] = (long double)s->d*den[k];
#if !(defined(MK_MUTATE) && MK_MUTATE == 3762)
        for (int j = 0; j < n; ++j) num[k] += (long double)s->c[j]*v[j];
#endif
        if (k == n) break;
        for (int j = 0; j < n; ++j) {
            next[j] = den[k]*(long double)s->b[j];
            for (int l = 0; l < n; ++l) next[j] += (long double)s->a[j*n+l]*v[l];
        }
        long double *swap = v; v = next; next = swap;
    }
    for (int i = 0; i <= n; ++i)
        if (!isfinite(num[i]) || fabsl(num[i]) > (long double)DBL_MAX ||
            !isfinite(den[i]) || fabsl(den[i]) > (long double)DBL_MAX) goto done;
    for (int i = 0; i <= n; ++i) {
        store[i] = (double)num[i];
        store[size+i] = (double)den[i];
    }
    *out = (mk_ctrl_tf){n+1, n+1, store, store+size, s->dt, s->delay};
    rc = 0;
done:
    free(work); free(p); free(a);
    return rc;
}

/* Finite roots of the unreduced numerator (zeros=1) or denominator (zeros=0).
   Discrete input delay contributes poles at z=0; exp(-sL) has no finite roots.
   A null roots with cap=0 queries the count. An identically zero numerator
   has no isolated zero set and is refused on a zeros query. */
static inline int mk_ctrl_roots(const mk_ctrl_tf *g, int zeros, double complex *roots,
                                size_t cap, int *count)
{
    if (!count || !mk_ctrl_tf_valid_(g) || (zeros != 0 && zeros != 1) || (!roots && cap)) return -1;
    const double *c = zeros ? g->b : g->a;
    int n = (zeros ? g->nb : g->na)-1;
    while (n && *c == 0) { ++c; --n; }
    if (*c == 0) return -1;
    int m = !zeros && g->dt > 0 ? mk_ctrl_delay_samples(g->delay, g->dt) : 0;
    if (m < 0 || m > INT_MAX-n || (roots && cap < (size_t)(n+m))) return -1;
    if (roots && n) {
        double *a = calloc((size_t)n*n, sizeof *a);
        double complex *v = malloc((size_t)n*sizeof *v);
        int rc = -1;
        if (a && v) {
            mk_ctrl_companion_(c, n, a);
#if defined(MK_MUTATE) && MK_MUTATE == 3763
            a[n-1] = 0;
#endif
            rc = mk_real_eig(a, n, NULL, v);
            if (!rc) memcpy(roots, v, (size_t)n*sizeof *v);
        }
        free(v); free(a);
        if (rc) return -1;
    }
    if (roots) for (int i = 0; i < m; ++i) roots[n+i] = 0;
    *count = n+m;
    return 0;
}

/* Rational part only. Above unit modulus evaluate the reversed polynomials
   at 1/q, then restore the relative degree. This also handles direct feedthrough
   at frequencies where separate powers of q would overflow. */
static inline int mk_ctrl_rational_(const mk_ctrl_tf *g, double w, double complex *out)
{
    if (!isfinite(w)) return -1;
    int reverse = g->dt == 0 && fabs(w) > 1;
    long double complex q;
    if (g->dt == 0) q = (long double complex)I * (reverse ? -1.0L/(long double)w : (long double)w);
    else {
        double nyquist = acos(-1.0)/g->dt;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3768)
        if (fabs(w) > nyquist) return -1;
#endif
        long double angle = (long double)w*(long double)g->dt;
#if defined(MK_MUTATE) && MK_MUTATE == 3769
        angle = (long double)w;
#endif
        q = fabs(w) == nyquist ? -1.0L : cosl(angle)+(long double complex)I*sinl(angle);
    }
    long double complex num = 0, den = 0;
    for (int i = 0; i < g->nb; ++i) num = num*q + (long double)g->b[reverse ? g->nb-1-i : i];
    for (int i = 0; i < g->na; ++i) den = den*q + (long double)g->a[reverse ? g->na-1-i : i];
    if (den == 0) return -1;
    long double complex v = num/den;
    if (reverse) for (int i = g->nb; i < g->na; ++i) v *= q;
    if (!isfinite(creall(v)) || !isfinite(cimagl(v)) ||
        fabsl(creall(v)) > (long double)DBL_MAX || fabsl(cimagl(v)) > (long double)DBL_MAX) return -1;
    *out = mk_re_z_((double)creall(v), (double)cimagl(v));
    return 0;
}

static inline long double mk_ctrl_lag_(const mk_ctrl_tf *g, double w)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3764
    (void)g; (void)w; return 0;
#else
    return g->dt == 0 ? (long double)w*(long double)g->delay :
           (long double)w*(long double)g->dt*mk_ctrl_delay_samples(g->delay, g->dt);
#endif
}

static inline int mk_ctrl_rotate_(const mk_ctrl_tf *g, double w, double complex v, double complex *out)
{
    if (g->dt > 0 && fabs(w) == acos(-1.0)/g->dt) {
        *out = mk_ctrl_delay_samples(g->delay, g->dt)%2 ? -v : v;
        return 0;
    }
    long double lag = mk_ctrl_lag_(g, w);
    if (!isfinite(lag)) return -1;
    long double c = cosl(lag), s = sinl(lag);
    long double real = (long double)creal(v), imag = (long double)cimag(v);
    long double re = real*c+imag*s, im = imag*c-real*s;
    if (!isfinite(re) || !isfinite(im) || fabsl(re) > (long double)DBL_MAX || fabsl(im) > (long double)DBL_MAX) return -1;
    *out = mk_re_z_((double)re, (double)im);
    return 0;
}

/* L(jw) or L(exp(jwT)), including the input delay. */
static inline int mk_ctrl_frequency(const mk_ctrl_tf *g, double w, double complex *out)
{
    double complex v;
    if (!out || !mk_ctrl_tf_valid_(g) || mk_ctrl_rational_(g, w, &v)) return -1;
    return mk_ctrl_rotate_(g, w, v, out);
}

/* The strictly increasing grid must resolve turns of the rational part.
   The analytical delay phase is retained even for many turns in an interval.
   An exact zero has magnitude -infinity dB, undefined phase, and restarts unwrapping. */
static inline int mk_ctrl_bode(const mk_ctrl_tf *g, const double *w, size_t n, mk_ctrl_point *out)
{
    if (!mk_ctrl_tf_valid_(g) || !n || !w || !out || n > SIZE_MAX/sizeof *out) return -1;
    mk_ctrl_point *tmp = malloc(n*sizeof *tmp);
    if (!tmp) return -1;
    double p0 = 0, unwrapped = 0;
    int valid = 0, rc = -1;
    for (size_t i = 0; i < n; ++i) {
        double complex v;
        if ((i && !(w[i] > w[i-1])) || mk_ctrl_rational_(g, w[i], &v)) goto done;
        long double lag = mk_ctrl_lag_(g, w[i]);
        if (mk_ctrl_rotate_(g, w[i], v, &tmp[i].response)) goto done;
        if (v == 0) {
            tmp[i].db = -HUGE_VAL; tmp[i].phase = (double)NAN; valid = 0;
        } else {
            double p = carg(v);
            unwrapped = valid ? unwrapped+remainder(p-p0, 2*acos(-1.0)) : p;
            long double phase = (long double)unwrapped - lag;
            if (!isfinite(phase) || fabsl(phase) > (long double)DBL_MAX) goto done;
            tmp[i].phase = (double)phase;
            tmp[i].db = (double)(20*log10l(hypotl((long double)creal(v),(long double)cimag(v))));
            p0 = p; valid = 1;
        }
    }
    memcpy(out, tmp, n*sizeof *tmp);
    rc = 0;
done:
    free(tmp);
    return rc;
}

typedef struct { const mk_ctrl_tf *g; int axis; } mk_ctrl_cross_;

static inline double mk_ctrl_logmag_(double complex v)
{
    return (double)logl(hypotl((long double)creal(v), (long double)cimag(v)));
}

static inline double mk_ctrl_cross_value_(double w, void *ctx)
{
    mk_ctrl_cross_ *c = ctx;
    double complex v, z;
    if (mk_ctrl_rational_(c->g, w, &v) || v == 0) return (double)NAN;
    if (!c->axis) return mk_ctrl_logmag_(v);
    return mk_ctrl_rotate_(c->g, w, v, &z) ? (double)NAN : cimag(z);
}

static inline int mk_ctrl_crossing_(mk_ctrl_cross_ *c, double a, double fa,
                                    double b, double fb, mk_ctrl_margin *m)
{
    if (fa != 0 && fb != 0 && signbit(fa) == signbit(fb)) return 0;
    double w;
    if (fa == 0) w = a;
    else if (fb == 0) w = b;
    else {
        mk_root_out root;
        if (mk_root_brent(mk_ctrl_cross_value_, c, a, b, NULL, &root)) return -1;
        w = root.x;
    }
    double complex v, z;
    if (mk_ctrl_rational_(c->g, w, &v) || v == 0 || mk_ctrl_rotate_(c->g, w, v, &z)) return -1;
    if (c->axis) {
        if (creal(z) >= 0) return 0;
        if (fa == 0 && fb == 0) return -1; /* nonisolated negative-real arc */
        double lg = -mk_ctrl_logmag_(v);
#if defined(MK_MUTATE) && MK_MUTATE == 3766
        lg = -lg;
#endif
        if (isnan(m->wg) || fabs(lg) < fabs(log(m->gain))) {
            m->gain = exp(lg); m->wg = w;
        }
    } else {
        if (fa == 0 && fb == 0) return -1; /* nonisolated unity-gain arc */
        double phase = atan2(-cimag(z), -creal(z));
        double pi = acos(-1.0);
        if (phase == -pi) phase = pi;
        double delay = (phase >= 0 ? phase : phase+2*pi)/w;
#if defined(MK_MUTATE) && MK_MUTATE == 3765
        phase = -phase;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3767
        delay *= w;
#endif
        if (fabs(phase) < fabs(m->phase)) { m->phase = phase; m->wp = w; }
        if (delay < m->delay) { m->delay = delay; m->wd = w; }
    }
    return 0;
}

/* Negative unity feedback. Scan the caller's positive, increasing finite
   frequency band for isolated sign changes (or exact grid hits), refining each
   bracket with Brent's method. Resolve resonances, tangencies and all turns of
   the rational part with the grid. A half-turn or more of resolved phase
   travel per interval, a grid pole/zero, or a nonisolated crossover is refused.
   No crossing in the band gives +infinity and NAN for its frequency. Across
   crossings take the gain closest to one in log scale, the signed phase closest
   to zero, and independently the least added delay reaching the negative ray.
   Nominal closed-loop stability must be established separately. */
static inline int mk_ctrl_margins(const mk_ctrl_tf *g, const double *w, size_t n, mk_ctrl_margin *out)
{
    if (!mk_ctrl_tf_valid_(g) || !out || !w || n < 2) return -1;
    mk_ctrl_margin m = { HUGE_VAL, (double)NAN, HUGE_VAL, (double)NAN, HUGE_VAL, (double)NAN };
    double last_mag = 0, last_im = 0, last_phase = 0;
    double pi = acos(-1.0);
    mk_ctrl_cross_ magnitude = {g, 0}, axis = {g, 1};
    for (size_t i = 0; i < n; ++i) {
        double complex v, z;
        if (!(w[i] > 0) || (i && !(w[i] > w[i-1])) ||
            mk_ctrl_rational_(g, w[i], &v) || v == 0 ||
            mk_ctrl_rotate_(g, w[i], v, &z)) return -1;
        double mag = mk_ctrl_logmag_(v), phase = carg(v), im = cimag(z);
        if (i) {
            long double travel = (long double)fabs(remainder(phase-last_phase,2*pi)) + mk_ctrl_lag_(g,w[i]-w[i-1]);
            if (travel >= (long double)pi ||
                mk_ctrl_crossing_(&magnitude,w[i-1],last_mag,w[i],mag,&m) ||
                mk_ctrl_crossing_(&axis,w[i-1],last_im,w[i],im,&m)) return -1;
        }
        last_mag = mag; last_im = im; last_phase = phase;
    }
    *out = m;
    return 0;
}
#endif
