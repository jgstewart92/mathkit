/* Fourth-order exponential Runge-Kutta for u' = L u + f(t,u) on a periodic grid.
   The constant L is diagonal in Fourier space. lambda and the physical state u
   have species-major layout: x + nx*(y + ny*(z + nz*species)). Each symbol is
   complex, in the unshifted frequency ordering of mk_fft.h. f sees all physical
   fields together and writes their explicit derivatives at the supplied time.

   Initialize a plan with {0}. plan() prepares one positive step size h and
   copies the effect of lambda, replacing a previous plan only on success.
   step() overwrites u on success. Both return 0, or -1 for invalid arguments,
   nonfinite inputs/intermediate results, allocation failure or a nonzero
   callback return. free() empties a plan. Independent plans may run concurrently.

   Storage: 12 complex numbers per species and grid point, two lines of length
   max(n), and one mk_fftm plan per axis. mk_fftm_c can also allocate two
   Bluestein lines per transform at prime lengths. No de-aliasing is implicit.
   Cox and Matthews, Exponential Time Differencing for Stiff Systems (2002),
   eqs. 26-29; Kassam and Trefethen, Fourth-Order Time-Stepping for Stiff PDEs
   (2005), sections 2 and 4 (Cauchy contour evaluation of the coefficients). */
#ifndef MK_ETDRK4_H
#define MK_ETDRK4_H
#include "mk_mom_layer_fft.h" /* mk_fft.h with its portable C11 complex constructor */
#include <float.h>
#include <stdint.h>

typedef int (*mk_etdrk4_fn)(double t, const double complex *u,
                            double complex *du, void *ctx);

typedef struct {
    int dim, n[3], species;
    size_t points, count;
    double h;
    mk_fftm axis[3];
    double complex *data, *lines;
} mk_etdrk4;

static inline void mk_etdrk4_free(mk_etdrk4 *p)
{
    if (!p) return;
    for (int a = 0; a < 3; ++a) mk_fftm_free(&p->axis[a]);
    free(p->data);
    free(p->lines);
    memset(p, 0, sizeof *p);
}

static inline int mk_etdrk4_finite_(double complex v)
{
    return isfinite(creal(v)) && isfinite(cimag(v));
}

/* The two radii keep every quadrature node at least 1/2 from the removable
   pole at the origin, including for complex spectra. The full circle keeps
   imaginary coefficients. Write the rational terms in reciprocal powers so
   a large negative diffusion symbol need never be cubed. */
enum { MK_ETDRK4_ARC_ = 32 };
typedef struct {
    long double complex delta, half, full;
} mk_etdrk4_node_;

static inline int mk_etdrk4_coeff_(double complex *c, size_t pitch, double h,
                                  double complex lambda, const mk_etdrk4_node_ rule[2][MK_ETDRK4_ARC_])
{
    if (!mk_etdrk4_finite_(lambda)) return -1;
    const long double complex z = (long double)h * (long double complex)lambda;
    if (!isfinite(creall(z)) || !isfinite(cimagl(z))) return -1;
    long double complex E = cexpl(z), E2 = cexpl(z * 0.5L);
    int k = cabsl(z) <= 1.5L;
    long double complex Q = 0, a = 0, b = 0, g = 0;
    for (int m = 0; m < MK_ETDRK4_ARC_; ++m) {
        const mk_etdrk4_node_ *u = &rule[k][m];
        const long double complex r = 1.0L / (z + u->delta);
        const long double complex e = E * u->full;
        Q += (E2 * u->half - 1.0L) * r;
        a += r * (e + r * (-3.0L*e - 1.0L + r * (4.0L * (e-1.0L))));
        b += r*r * (1.0L + e - r * (2.0L * (e-1.0L)));
        g += r * (-1.0L + r * (-3.0L-e + r * (4.0L * (e-1.0L))));
    }
    const long double weight = (long double)h / MK_ETDRK4_ARC_;
    long double complex v[6] = {E, E2, weight*Q, weight*a, weight*b, weight*g};
#if defined(MK_MUTATE) && MK_MUTATE == 2740
    v[1] = E;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2741
    v[2] *= 2;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2742
    v[3] = -v[3];
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2744
    v[5] = v[3];
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2745
    v[0] = E2;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2756
    if (cabsl(z) > 0 && cabsl(z) < 0.001L) {
        double complex w = (double complex)z;
        v[5] = h*(-4.0-3.0*w-w*w+cexp(w)*(4.0-w))/(w*w*w);
    }
#endif
    for (int j = 0; j < 6; ++j) {
        if (cimag(lambda) == 0) v[j] = creall(v[j]);
#if defined(MK_MUTATE) && MK_MUTATE == 2755
        v[j] = creall(v[j]);
#endif
        if (!isfinite(creall(v[j])) || !isfinite(cimagl(v[j]))
            || fabsl(creall(v[j])) > (long double)DBL_MAX || fabsl(cimagl(v[j])) > (long double)DBL_MAX) return -1;
        c[(size_t)j * pitch] = (double complex)v[j];
    }
    return 0;
}

static inline int mk_etdrk4_plan(mk_etdrk4 *p, int dim, const int *n, int species,
                                double h, const double complex *lambda)
{
    mk_etdrk4 next = {0};
    if (!p || !n || !lambda || dim < 1 || dim > 3 || species < 1 || !isfinite(h)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2757
    if (h < 0) return -1;
#else
    if (h <= 0) return -1;
#endif
    const size_t max_count = SIZE_MAX / (12 * sizeof *next.data);
    size_t count = (size_t)species, longest = 1;
    for (int a = 0; a < dim; ++a) {
        if (n[a] < 1 || n[a] > (1 << 29) || count > max_count / (size_t)n[a]) return -1;
        next.n[a] = n[a];
        count *= (size_t)n[a];
        if ((size_t)n[a] > longest) longest = (size_t)n[a];
    }
    next.dim = dim;
    next.species = species;
    next.count = count;
    next.points = count / (size_t)species;
    next.h = h;
    next.data = malloc(12 * count * sizeof *next.data);
    next.lines = malloc(2 * longest * sizeof *next.lines);
    if (!next.data || !next.lines) goto fail;
    for (int a = 0; a < dim; ++a)
        if (mk_fftm_plan(&next.axis[a], n[a])) goto fail;
    mk_etdrk4_node_ rule[2][MK_ETDRK4_ARC_];
    for (int k = 0; k < 2; ++k) {
        for (int m = 0; m < MK_ETDRK4_ARC_; ++m) {
            long double theta = 2.0L * 3.14159265358979323846264338327950288L
                              * ((long double)m + 0.5L) / MK_ETDRK4_ARC_;
            long double complex u = (1.0L + k) * (cosl(theta) + (long double complex)I*sinl(theta));
            rule[k][m].delta = u;
            rule[k][m].half = cexpl(u * 0.5L);
            rule[k][m].full = cexpl(u);
        }
    }
    for (size_t i = 0; i < count; ++i) {
        size_t j = i;
#if defined(MK_MUTATE) && MK_MUTATE == 2754
        j %= next.points;
#endif
        if (mk_etdrk4_coeff_(next.data+i, count, h, lambda[j],
                             (const mk_etdrk4_node_ (*)[MK_ETDRK4_ARC_])rule)) goto fail;
    }
    mk_etdrk4_free(p);
    *p = next;
    return 0;
fail:
    mk_etdrk4_free(&next);
    return -1;
}

static inline int mk_etdrk4_transform_(mk_etdrk4 *p, double complex *values, int inverse)
{
    size_t stride = 1;
    for (int a = 0; a < p->dim; ++a) {
        const size_t n = (size_t)p->n[a], block = n * stride;
#if defined(MK_MUTATE) && MK_MUTATE == 2753
        if (a == 2) continue;
#endif
        if (n > 1) {
            for (size_t start = 0; start < p->count; start += block) {
                for (size_t j = 0; j < stride; ++j) {
                    double complex *row = values + start + j;
                    if (stride == 1) {
                        mk_fftm_c(&p->axis[a], row, p->lines, inverse);
                    } else {
                        for (size_t t = 0; t < n; ++t) p->lines[t] = row[t*stride];
                        mk_fftm_c(&p->axis[a], p->lines, p->lines+n, inverse);
                        for (size_t t = 0; t < n; ++t) row[t*stride] = p->lines[t];
                    }
                }
            }
        }
        stride = block;
    }
    double scale = inverse ? 1.0 / (double)p->points : 1.0;
#if defined(MK_MUTATE) && MK_MUTATE == 2752
    scale = 1;
#endif
    for (size_t i = 0; i < p->count; ++i) {
        values[i] *= scale;
        if (!mk_etdrk4_finite_(values[i])) return -1;
    }
    return 0;
}

static inline int mk_etdrk4_eval_(mk_etdrk4 *p, double t, const double complex *u,
                                 double complex *du, mk_etdrk4_fn f, void *ctx)
{
    if (f(t, u, du, ctx)) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 2758)
        return -1;
#endif
    }
    return mk_etdrk4_transform_(p, du, 0);
}

static inline int mk_etdrk4_step(mk_etdrk4 *p, double t, double complex *u,
                                mk_etdrk4_fn f, void *ctx)
{
    if (!p || !p->data || !u || !f || !isfinite(t)) return -1;
    const double end = t + p->h, mid = t + 0.5*p->h;
    if (!isfinite(end) || end <= t) return -1;
    const size_t n = p->count;
    double complex *E = p->data, *E2 = E+n, *Q = E2+n, *alpha = Q+n, *beta = alpha+n, *gamma = beta+n;
    double complex *v = gamma+n, *a = v+n, *n0 = a+n, *na = n0+n, *nb = na+n, *s = nb+n;
    memcpy(v, u, n * sizeof *u);
    if (mk_etdrk4_transform_(p, v, 0) || mk_etdrk4_eval_(p, t, u, n0, f, ctx)) return -1;
    for (size_t i = 0; i < n; ++i) s[i] = a[i] = E2[i]*v[i] + Q[i]*n0[i];
    double ta = mid, tb = mid, tc = end;
#if defined(MK_MUTATE) && MK_MUTATE == 2749
    ta = t;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2750
    tb = t;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2751
    tc = mid;
#endif
    if (mk_etdrk4_transform_(p, s, 1) || mk_etdrk4_eval_(p, ta, s, na, f, ctx)) return -1;
    for (size_t i = 0; i < n; ++i) {
#if defined(MK_MUTATE) && MK_MUTATE == 2746
        s[i] = E2[i]*v[i] + Q[i]*n0[i];
#else
        s[i] = E2[i]*v[i] + Q[i]*na[i];
#endif
    }
    if (mk_etdrk4_transform_(p, s, 1) || mk_etdrk4_eval_(p, tb, s, nb, f, ctx)) return -1;
    for (size_t i = 0; i < n; ++i) {
        double complex base = a[i], slope = 2.0*nb[i] - n0[i];
#if defined(MK_MUTATE) && MK_MUTATE == 2747
        base = v[i];
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2748
        slope = 2.0*nb[i];
#endif
        s[i] = E2[i]*base + Q[i]*slope;
    }
    if (mk_etdrk4_transform_(p, s, 1) || mk_etdrk4_eval_(p, tc, s, a, f, ctx)) return -1;
    for (size_t i = 0; i < n; ++i) {
        double complex middle = 2.0*beta[i]*(na[i]+nb[i]);
#if defined(MK_MUTATE) && MK_MUTATE == 2743
        middle *= 0.5;
#endif
        s[i] = E[i]*v[i] + alpha[i]*n0[i] + middle + gamma[i]*a[i];
    }
    if (mk_etdrk4_transform_(p, s, 1)) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 2759)
        return -1;
#endif
    }
    memcpy(u, s, n * sizeof *u);
    return 0;
}
#endif
