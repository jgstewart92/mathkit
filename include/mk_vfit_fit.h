/* Common-pole vector fitting on s = i*omega. Write N_h = H_h*sigma at the
   sample frequencies, with separate real numerators and a common denominator.
   Classical fitting fixes sigma(infinity)=1. Relaxed fitting fixes the mean
   real part of sigma to one; eliminating its constant gives the same pole
   update as the homogeneous least squares problem with a nontriviality row.
   Orthogonally project away each numerator, then solve for the denominator.
   The determinant lemma makes its zeros the roots of A - b*c/sigma(infinity).
   Reflect right-half-plane roots, then solve the unweighted complex response
   least squares problem in the real conjugate-pair basis. Gustavsen and
   Semlyen (1999), Eqs. (2)-(8), (A.6), (B.1)-(B.2); Gustavsen (2006),
   Eqs. (7)-(10). */
#ifndef MK_VFIT_FIT_H
#define MK_VFIT_FIT_H
#include "mk_vfit_model.h"
#include "mk_eig.h"
#include "mk_zlin.h"

typedef struct {
    int capacity, order, responses, cols, fit_d, fit_e;
    double complex *basis, *matrix, *rhs, *x, *pole;
    double *coeff, *projector, *tau, *column_scale, *mean, *column, *state;
    int *perm;
} mk_vfit_work;

/* Initialize to {0} before first use. Free or successfully reinitialize to
   release storage. One workspace serves one fit at a time. */
static inline void mk_vfit_work_free(mk_vfit_work *w)
{
    if (!w) return;
    free(w->basis); free(w->matrix); free(w->rhs); free(w->x);
    free(w->pole); free(w->coeff); free(w->projector); free(w->tau);
    free(w->column_scale); free(w->mean); free(w->column); free(w->state);
    free(w->perm);
    *w = (mk_vfit_work){0};
}

/* Allocate once for the model's order, port count, D/E choices and maximum
   number of samples. A failed allocation preserves the previous workspace. */
static inline int mk_vfit_work_init(mk_vfit_work *w, const mk_vfit_model *m, int max_samples)
{
    if (!w || !mk_vfit_shape_(m) || !mk_re_size_(m->order) ||
        max_samples <= 0 || max_samples > INT_MAX/2) return -1;
    int n = m->order, channels = m->nout*m->nin;
    int rows = 2*max_samples, cols = n+(m->d != NULL)+(m->e != NULL);
    int width = cols+(n && m->e && !m->d);
    int tail = n && rows > width ? rows-width : 0;
    if (rows < cols || !mk_zlin_shape_(tail, channels) ||
        !mk_zlin_shape_(channels, cols)) return -1;
    int projected = tail*channels;
    int largest = projected > rows ? projected : rows;
    if (!mk_zlin_shape_(largest, width)) return -1;
    mk_vfit_work next = {0};
    next.capacity = max_samples;
    next.order = n;
    next.responses = channels;
    next.cols = cols;
    next.fit_d = m->d != NULL;
    next.fit_e = m->e != NULL;
    if (cols) {
        next.basis = malloc((size_t)max_samples*width*sizeof *next.basis);
        next.matrix = malloc((size_t)largest*width*sizeof *next.matrix);
        next.rhs = malloc((size_t)largest*sizeof *next.rhs);
        next.x = malloc((size_t)cols*sizeof *next.x);
        next.coeff = malloc((size_t)channels*cols*sizeof *next.coeff);
        next.projector = malloc((size_t)rows*width*sizeof *next.projector);
        next.tau = malloc((size_t)width*sizeof *next.tau);
        next.column_scale = malloc((size_t)width*sizeof *next.column_scale);
        next.column = malloc((size_t)rows*sizeof *next.column);
        next.perm = malloc((size_t)cols*sizeof *next.perm);
    }
    if (n) {
        next.pole = malloc((size_t)n*sizeof *next.pole);
        next.mean = malloc((size_t)n*sizeof *next.mean);
        next.state = malloc((size_t)n*n*sizeof *next.state);
    }
    if ((cols && (!next.basis || !next.matrix || !next.rhs || !next.x ||
          !next.coeff || !next.projector || !next.tau || !next.column_scale ||
          !next.column || !next.perm)) || (n && (!next.pole || !next.mean || !next.state))) {
        mk_vfit_work_free(&next);
        return -1;
    }
    mk_vfit_work_free(w);
    *w = next;
    return 0;
}

/* Seed adjacent conjugate pairs at logarithmically spaced band centers with
   Re(p) = -damping*Im(p) for the positive member. An odd order adds a real
   pole at the geometric band center. Frequencies and poles are in rad/s. */
static inline int mk_vfit_seed(double complex *pole, int order, double omin, double omax,
                               double damping)
{
    if (order < 0 || (order && !pole) || !(omin > 0.0 && omax >= omin) ||
        !isfinite(omax) || !(damping > 0.0) || !isfinite(damping)) return -1;
    int pairs = order/2;
    double lo = log(omin), hi = log(omax);
    if (order%2) pole[order-1] = -exp(0.5*lo+0.5*hi);
    for (int k = 0; k < pairs; ++k) {
        double t = ((double)k+0.5)/(double)pairs;
#if defined(MK_MUTATE) && MK_MUTATE == 2280
        t *= 0.5;
#endif
        double f = exp((1.0-t)*lo+t*hi), a = -damping*f;
        if (!isfinite(f) || !isfinite(a) || !(a < 0.0)) return -1;
        pole[2*k] = mk_re_z_(a, f);
        pole[2*k+1] = conj(pole[2*k]);
    }
    return 0;
}

/* Use the real eigensolver's balanced Hessenberg reduction and Francis
   steps with caller-owned scratch[n]; both a and values are outputs. */
static inline int mk_vfit_roots_(double *a, int n, double complex *values, double *scratch)
{
    if (!mk_re_size_(n) || (n && (!a || !values || !scratch))) return -1;
    if (!n) return 0;
    for (int i = 0; i < n*n; ++i) if (!isfinite(a[i])) return -1;
    mk_re_balance_(a, n, NULL);
    double peak = 0.0;
    for (int i = 0; i < n*n; ++i) peak = fmax(peak, fabs(a[i]));
    int exp = peak == 0.0 ? 0 : ilogb(peak);
    int max_exp = DBL_MAX_EXP-6-2*(ilogb((double)n)+1);
    int shift = exp < 0 ? exp : exp > max_exp ? exp-max_exp : 0;
    if (shift)
        for (int i = 0; i < n*n; ++i) a[i] = scalbn(a[i], -shift);
    mk_re_hessenberg_(a, n, NULL, scratch);
    int hi = n-1, sweeps = 0;
    while (hi >= 0) {
        int lo = hi;
        while (lo > 0 && !mk_re_split_(a, n, lo)) --lo;
        if (lo) a[lo*n+lo-1] = 0.0;
        /* The Francis starting vector reads three rows. State that size
           requirement explicitly for fixed-size matrices in inlined callers. */
        if (n >= 3 && hi-lo >= 2) {
            if (++sweeps > 120) return -1;
            mk_re_francis_(a, n, NULL, lo, hi, sweeps%12 == 0);
        } else {
            if (hi == lo) values[lo] = a[lo*n+lo];
            else mk_re_block_(a, n, NULL, values, lo);
            hi = lo-1;
            sweeps = 0;
        }
    }
    for (int k = 0; k < n; ++k) {
#if defined(MK_MUTATE) && MK_MUTATE == 2281
        int restore = -shift;
#else
        int restore = shift;
#endif
        values[k] = mk_re_z_(scalbn(creal(values[k]), restore), scalbn(cimag(values[k]), restore));
        if (!isfinite(creal(values[k])) || !isfinite(cimag(values[k]))) return -1;
    }
    return 0;
}

/* Finite nonzero real parts, ordered conjugate pairs. A right-half-plane
   trial root is reflected; imaginary-axis roots have no strict reflection. */
static inline int mk_vfit_stabilize_(double complex *p, int n)
{
    for (int k = 0; k < n; ++k) {
        double a = creal(p[k]), b = cimag(p[k]);
        if (a == 0.0 || !isfinite(a) || !(b >= 0.0) || !isfinite(b)) return -1;
        if (b && (k+1 == n || p[k+1] != conj(p[k]))) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2282)
        a = -fabs(a);
#endif
        p[k] = mk_re_z_(a, b);
        if (b) { p[k+1] = conj(p[k]); ++k; }
    }
    return 0;
}

/* Normalize each column before QR. A pair r=u+iv and its conjugate give
   u(f+g) + iv(f-g) for f=1/(s-p), g=1/(s-conj(p)). */
static inline int mk_vfit_basis_(mk_vfit_work *w, const double *omega, int ns, int direct)
{
    int n = w->order, cols = n+direct+w->fit_e;
    for (int i = 0; i < ns; ++i) {
        double complex s = mk_re_z_(0.0, omega[i]), *row = w->basis+i*cols;
        for (int k = 0; k < n; ++k) {
            double complex f = 1.0/(s-w->pole[k]);
            if (!cimag(w->pole[k])) row[k] = f;
            else {
                double complex g = 1.0/(s-w->pole[k+1]);
                row[k] = f+g;
#if defined(MK_MUTATE) && MK_MUTATE == 2283
                row[k+1] = f-g;
#else
                row[k+1] = (double complex)I*(f-g);
#endif
                ++k;
            }
        }
        if (direct) row[n] = 1.0;
        if (w->fit_e) row[n+direct] = s;
    }
    for (int k = 0; k < cols; ++k) {
        double norm = 0.0;
        for (int i = 0; i < ns; ++i) {
            double complex z = w->basis[i*cols+k];
            if (!isfinite(creal(z)) || !isfinite(cimag(z))) return -1;
            norm = fmax(norm, fmax(fabs(creal(z)), fabs(cimag(z))));
        }
        if (norm == 0.0) return -1;
        w->column_scale[k] = norm;
        for (int i = 0; i < ns; ++i) w->basis[i*cols+k] /= norm;
    }
    return 0;
}

static inline void mk_vfit_apply_(double *x, const double *v, double tau, int rows)
{
    if (tau == 0.0) return;
    double dot = x[0];
    for (int i = 1; i < rows; ++i) dot += v[i]*x[i];
    dot *= tau;
    x[0] -= dot;
    for (int i = 1; i < rows; ++i) x[i] -= v[i]*dot;
}

/* Real/imaginary stacking enforces real coefficients. All responses share
   the numerator basis, hence its Householder factors are computed once. */
static inline int mk_vfit_projector_(mk_vfit_work *w, int ns, int cols)
{
    int rows = 2*ns;
    for (int k = 0; k < cols; ++k) {
        double *v = w->projector+k*rows;
        for (int i = 0; i < ns; ++i) {
            v[2*i] = creal(w->basis[i*cols+k]);
            v[2*i+1] = cimag(w->basis[i*cols+k]);
        }
        for (int j = 0; j < k; ++j)
            mk_vfit_apply_(v+j, w->projector+j*rows+j, w->tau[j], rows-j);
        double diagonal;
        w->tau[k] = mk_re_reflector_(v+k, rows-k, &diagonal);
        if (!(fabs(diagonal) > DBL_EPSILON*rows)) return -1;
    }
    return 0;
}

/* Multiply by gain/(base*sigma) with just the final exponent restored. */
static inline double mk_vfit_units_(double x, double gain, double base, double sigma)
{
    int ex, eg, eb, es;
    double fx = frexp(x, &ex), fg = frexp(gain, &eg), fb = frexp(base, &eb);
    double fs = frexp(sigma, &es);
    return scalbn(fx*fg/(fb*fs), ex+eg-eb-es);
}

static inline int mk_vfit_relocate_(mk_vfit_work *w, int ns, const double complex *data,
                                    double gain, int relaxed, int direct)
{
    int n = w->order, cols = n+direct+w->fit_e, channels = w->responses, rows = 2*ns;
    int tail = rows-cols;
    if (tail <= 0 || tail*channels < n || mk_vfit_projector_(w, ns, cols)) return -1;
    for (int k = 0; k < n; ++k) {
        w->x[k] = 0.0;
        w->mean[k] = 0.0;
        if (relaxed)
            for (int i = 0; i < ns; ++i) w->mean[k] += creal(w->basis[i*cols+k])/(double)ns;
#if defined(MK_MUTATE) && MK_MUTATE == 2284
        w->mean[k] = 0.0;
#endif
    }
    for (int h = 0; h < channels; ++h) {
        for (int k = 0; k <= n; ++k) {
            for (int i = 0; i < ns; ++i) {
#if defined(MK_MUTATE) && MK_MUTATE == 2285
                double complex z = data[i*channels]/gain;
#else
                double complex z = data[i*channels+h]/gain;
#endif
                if (k < n) {
                    z *= w->mean[k]-w->basis[i*cols+k];
                    w->x[k] += creal(z)*creal(z)+cimag(z)*cimag(z);
                }
                w->column[2*i] = creal(z);
                w->column[2*i+1] = cimag(z);
            }
            for (int j = 0; j < cols; ++j)
                mk_vfit_apply_(w->column+j, w->projector+j*rows+j, w->tau[j], rows-j);
            for (int t = 0; t < tail; ++t) {
#if defined(MK_MUTATE) && MK_MUTATE == 2286
                double v = w->column[t];
#else
                double v = w->column[cols+t];
#endif
                if (k < n) w->matrix[(h*tail+t)*n+k] = v;
                else w->rhs[h*tail+t] = v;
            }
        }
    }
    /* Projection can leave only roundoff when the data do not identify a
       denominator. Set the rank threshold on the unprojected column scale. */
    double source_norm = 0.0, tail_norm = 0.0;
    for (int k = 0; k < n; ++k) {
        source_norm = fmax(source_norm, sqrt(creal(w->x[k])));
        tail_norm = fmax(tail_norm, mk_zlin_norm2_(w->matrix+k, channels*tail, n));
    }
    if (tail_norm == 0.0) return -1;
    double tol = fmax(rows, channels*tail)*DBL_EPSILON;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2294)
    tol *= fmax(1.0, source_norm/tail_norm);
#else
    (void)source_norm;
#endif
    if (mk_zlstsq(w->matrix, channels*tail, n, w->rhs, w->x, w->perm, tol) != n) return -1;
    double constant = 1.0;
    for (int k = 0; k < n; ++k) constant -= creal(w->x[k])*w->mean[k];
    if (!isfinite(constant) || constant == 0.0) return -1;
    for (int k = 0; k < n; ++k) {
        double c = mk_vfit_units_(creal(w->x[k]), 1.0, w->column_scale[k], constant);
        w->column[k] = c;
        if (cimag(w->pole[k]) > 0.0) {
            w->column[k] = 2.0*c;
#if defined(MK_MUTATE) && MK_MUTATE == 2287
            double imag_factor = 2.0;
#else
            double imag_factor = -2.0;
#endif
            w->column[k+1] = mk_vfit_units_(creal(w->x[k+1]), imag_factor, w->column_scale[k+1], constant);
            ++k;
        }
    }
    memset(w->state, 0, (size_t)n*n*sizeof *w->state);
    for (int k = 0; k < n; ++k) {
        for (int j = 0; j < n; ++j) {
#if defined(MK_MUTATE) && MK_MUTATE == 2288
            w->state[k*n+j] = w->column[j];
#else
            w->state[k*n+j] = -w->column[j];
#endif
        }
        w->state[k*n+k] += creal(w->pole[k]);
        double b = cimag(w->pole[k]);
        if (b) {
            w->state[k*n+k+1] -= b;
            w->state[(k+1)*n+k] = b;
            w->state[(k+1)*n+k+1] = creal(w->pole[k]);
            ++k;
        }
    }
    return mk_vfit_roots_(w->state, n, w->pole, w->column) || mk_vfit_stabilize_(w->pole, n) ? -1 : 0;
}

/* samples[(sample*nout+out)*nin+in] at finite, nonnegative angular
   frequencies in any order. Pole storage supplies initial real roots or
   (+imag, conjugate) pairs. Steps is the number of relocations (zero fits
   fixed, reflected poles). relaxed = 0 or 1. Non-NULL D and E select those
   terms. The input and model/work arrays must be disjoint. Return 0 on
   success, -1 on invalid input, insufficient rank, or arithmetic failure.
   A failure preserves all model coefficients and poles. */
static inline int mk_vfit_fit(mk_vfit_model *m, int ns, const double *omega,
                              const double complex *samples, int steps, int relaxed, mk_vfit_work *w)
{
    if (!mk_vfit_shape_(m) || !w || ns <= 0 || ns > w->capacity || !omega ||
        !samples || steps < 0 || (relaxed != 0 && relaxed != 1) || m->order != w->order ||
        m->nout*m->nin != w->responses || (m->d != NULL) != w->fit_d ||
        (m->e != NULL) != w->fit_e || !mk_zlin_shape_(ns, w->responses)) return -1;
    int n = w->order, channels = w->responses, cols = w->cols;
    if (2*ns < cols) return -1;
    double gain = 0.0;
    for (int i = 0; i < ns; ++i) {
        if (!(omega[i] >= 0.0) || !isfinite(omega[i])) return -1;
        for (int h = 0; h < channels; ++h) {
            double complex z = samples[i*channels+h];
            if (!isfinite(creal(z)) || !isfinite(cimag(z))) {
#if defined(MK_MUTATE) && MK_MUTATE == 2289
                return 0;
#else
                return -1;
#endif
            }
            gain = fmax(gain, fmax(fabs(creal(z)), fabs(cimag(z))));
        }
    }
    if (!cols) return 0;
    if (n) memcpy(w->pole, m->pole, (size_t)n*sizeof *w->pole);
    if (mk_vfit_stabilize_(w->pole, n)) return -1;
    if (gain == 0.0) {
        gain = 1.0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2293)
        steps = 0;
#endif
    }
    /* Multiplying sE by c/(s-p) contributes E*c even if the requested
       physical D is zero. This extra numerator column is eliminated. */
    int direct = w->fit_d || w->fit_e;
#if defined(MK_MUTATE) && MK_MUTATE == 2295
    direct = w->fit_d;
#endif
    for (int i = 0; i < steps && n; ++i) {
        if (mk_vfit_basis_(w, omega, ns, direct) || mk_vfit_relocate_(w, ns, samples, gain, relaxed, direct)) return -1;
    }
    if (mk_vfit_basis_(w, omega, ns, w->fit_d)) return -1;
    for (int h = 0; h < channels; ++h) {
        for (int i = 0; i < ns; ++i) {
            double complex z = samples[i*channels+h]/gain;
            w->rhs[2*i] = creal(z);
            w->rhs[2*i+1] = cimag(z);
            for (int k = 0; k < cols; ++k) {
                double complex basis = w->basis[i*cols+k];
                w->matrix[(2*i)*cols+k] = creal(basis);
                w->matrix[(2*i+1)*cols+k] = cimag(basis);
            }
        }
        if (mk_zlstsq(w->matrix, 2*ns, cols, w->rhs, w->x, w->perm, -1.0) != cols) return -1;
        for (int k = 0; k < cols; ++k) {
            double x = mk_vfit_units_(creal(w->x[k]), gain, w->column_scale[k], 1.0);
            if (!isfinite(x)) return -1;
            w->coeff[h*cols+k] = x;
        }
    }
    if (n) memcpy(m->pole, w->pole, (size_t)n*sizeof *m->pole);
    for (int h = 0; h < channels; ++h) {
        const double *x = w->coeff+h*cols;
        for (int k = 0; k < n; ++k) {
            m->residue[h*n+k] = x[k];
            if (cimag(m->pole[k]) > 0.0) {
#if defined(MK_MUTATE) && MK_MUTATE == 2290
                m->residue[h*n+k] = mk_re_z_(x[k], -x[k+1]);
#else
                m->residue[h*n+k] = mk_re_z_(x[k], x[k+1]);
#endif
                m->residue[h*n+k+1] = conj(m->residue[h*n+k]);
                ++k;
            }
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2291
        if (m->d) m->d[h] = -x[n];
#else
        if (m->d) m->d[h] = x[n];
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2292
        if (m->e) m->e[h] = -x[n+w->fit_d];
#else
        if (m->e) m->e[h] = x[n+w->fit_d];
#endif
    }
    return 0;
}
#endif
