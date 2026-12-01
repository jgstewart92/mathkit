/* Complex dense linear algebra, row-major a[i*n+j]. Row operations give PA=LU;
   LL^H=A on Hermitian positive definite input. Pivoted QR uses H=I-tau*v*v^H,
   with Hx=-phase(x[0])*||x|| e1. The induced 1-norm is max_j sum_i |a[i,j]|.
   Its inverse estimate probes primal and adjoint triangular solves. All work
   storage belongs to the caller. Disjoint arrays unless a call says in place. */
#ifndef MK_ZLIN_H
#define MK_ZLIN_H
#include <complex.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

static inline int mk_zlin_shape_(int m, int n)
{
    return m >= 0 && n >= 0 && (!n || (m <= INT_MAX / n &&
           (size_t)m <= SIZE_MAX / sizeof(double complex) / (size_t)n));
}

static inline int mk_zlin_finite_(const double complex *a, int count)
{
    for (int i = 0; i < count; ++i)
        if (!isfinite(creal(a[i])) || !isfinite(cimag(a[i]))) return 0;
    return 1;
}

static inline double complex mk_zlin_scalbn_(double complex z, int exponent)
{
    double parts[2] = {scalbn(creal(z), exponent), scalbn(cimag(z), exponent)};
    double complex w;
    memcpy(&w, parts, sizeof w); /* C complex has the representation of real[2]. */
    return w;
}

/* The conjugate-linear first argument gives x^H y. */
static inline double complex mk_zdotc(const double complex *x, const double complex *y, int n)
{
    if (n < 0 || (n && (!x || !y))) return (double)NAN;
    double complex s = 0.0;
    for (int i = 0; i < n; ++i) {
#if defined(MK_MUTATE) && MK_MUTATE == 2017
        s += x[i] * y[i];
#else
        s += conj(x[i]) * y[i];
#endif
    }
    return s;
}

static inline double mk_zlin_norm2_(const double complex *x, int n, int stride)
{
    double scale = 0.0;
    for (int i = 0; i < n; ++i) {
        double complex z = x[i * stride];
        if (!isfinite(creal(z)) || !isfinite(cimag(z))) return (double)NAN;
        scale = fmax(scale, fmax(fabs(creal(z)), fabs(cimag(z))));
    }
    if (scale == 0.0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        double r = creal(x[i * stride]) / scale;
        double s = cimag(x[i * stride]) / scale;
#if defined(MK_MUTATE) && MK_MUTATE == 2018
        sum += r * r + 0.0 * s;
#else
        sum += r * r + s * s;
#endif
    }
    return scale * sqrt(sum);
}

static inline double mk_znorm2(const double complex *x, int n)
{
    if (n < 0 || (n && !x)) return (double)NAN;
    return mk_zlin_norm2_(x, n, 1);
}

static inline double mk_zmat_norm1(const double complex *a, int m, int n)
{
    if (!mk_zlin_shape_(m, n) || (m && n && !a)) return (double)NAN;
    if (!m || !n) return 0.0;
    double largest = 0.0;
    for (int j = 0; j < n; ++j) {
        double sum = 0.0;
        for (int i = 0; i < m; ++i) {
            double magnitude = cabs(a[i * n + j]);
            if (isnan(magnitude)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 2019
            sum = fmax(sum, magnitude);
#else
            sum += magnitude;
#endif
        }
        largest = fmax(largest, sum);
    }
    return largest;
}

static inline double complex mk_zlin_phase_(double complex z)
{
    double s = fmax(fabs(creal(z)), fabs(cimag(z)));
    if (s == 0.0) return 1.0;
    z /= s;
    return z / cabs(z);
}

/* Replace the strided column by v with v[0]=1. Return tau; beta is H*x at
   index zero. The caller has measured the finite norm before pivoting. */
static inline double mk_zlin_reflect_(double complex *v, int count, int stride, double norm,
                                      double complex *beta)
{
    if (norm == 0.0) {
        v[0] = 1.0;
        *beta = 0.0;
        return 0.0;
    }
    int shift = 0;
    if (norm < DBL_MIN) {
        shift = -ilogb(norm);
        for (int i = 0; i < count; ++i) v[i * stride] = mk_zlin_scalbn_(v[i * stride], shift);
        norm = mk_zlin_norm2_(v, count, stride);
    }
    double complex phase = mk_zlin_phase_(v[0]);
#if defined(MK_MUTATE) && MK_MUTATE == 2016
    phase = 1.0;
#endif
    double tau = 1.0 + cabs(v[0]) / norm;
    *beta = -phase * norm;
    if (shift) *beta = mk_zlin_scalbn_(*beta, -shift);
    for (int i = 1; i < count; ++i)
        v[i * stride] = (v[i * stride] / norm) * conj(phase) / tau;
    v[0] = 1.0;
    return tau;
}

/* PA=LU in place. piv[k] records the row exchanged with k. A nonzero pivot
   is accepted regardless of scale. Returns 0, or -1 for a bad size, a zero
   pivot or nonfinite data/arithmetic. A failed factor can be incomplete. */
static inline int mk_zlu(double complex *a, int n, int *piv)
{
    if (!mk_zlin_shape_(n, n) || (n && (!a || !piv)) || !mk_zlin_finite_(a, n * n)) return -1;
    for (int k = 0; k < n; ++k) {
        int p = k;
#if !defined(MK_MUTATE) || MK_MUTATE != 2000
        double best = cabs(a[k * n + k]);
        for (int i = k + 1; i < n; ++i) {
            double size = cabs(a[i * n + k]);
            if (size > best || (isinf(size) && isinf(best) &&
                cabs(0.5 * a[i * n + k]) > cabs(0.5 * a[p * n + k]))) {
                best = size;
                p = i;
            }
        }
#endif
        if (a[p * n + k] == 0.0) return -1;
        piv[k] = p;
        if (p != k) {
            for (int j = 0; j < n; ++j) {
                double complex t = a[k * n + j];
                a[k * n + j] = a[p * n + j];
                a[p * n + j] = t;
            }
        }
        for (int i = k + 1; i < n; ++i) {
            double complex factor = (a[i * n + k] /= a[k * n + k]);
            for (int j = k + 1; j < n; ++j) {
#if defined(MK_MUTATE) && MK_MUTATE == 2001
                a[i * n + j] += factor * a[k * n + j];
#else
                a[i * n + j] -= factor * a[k * n + j];
#endif
            }
        }
    }
    return mk_zlin_finite_(a, n * n) ? 0 : -1;
}

static inline int mk_zlin_swaps_(double complex *b, int n, int nrhs, const int *piv, int reverse)
{
    for (int step = 0; step < n; ++step) {
        int k = reverse ? n - 1 - step : step;
        int p = piv[k];
        if (p < k || p >= n) return -1;
        if (p != k) {
            for (int c = 0; c < nrhs; ++c) {
                double complex t = b[k * nrhs + c];
                b[k * nrhs + c] = b[p * nrhs + c];
                b[p * nrhs + c] = t;
            }
        }
    }
    return 0;
}

/* Solve with the selected triangle, optionally its adjoint. An exact common
   exponent on U lets condition estimates avoid forming an unscaled inverse. */
static inline int mk_zlin_tri_(const double complex *t, int n, double complex *b, int nrhs,
                               int lower, int adjoint, int unit, int exponent)
{
    int forward = lower != adjoint;
    for (int step = 0; step < n; ++step) {
        int i = forward ? step : n - 1 - step;
        int lo = forward ? 0 : i + 1, hi = forward ? i : n;
        for (int k = lo; k < hi; ++k) {
            double complex z = adjoint ? t[k * n + i] : t[i * n + k];
#if !defined(MK_MUTATE) || MK_MUTATE != 2004
            if (adjoint) z = conj(z);
#endif
            if (exponent) z = mk_zlin_scalbn_(z, exponent);
            for (int c = 0; c < nrhs; ++c) b[i * nrhs + c] -= z * b[k * nrhs + c];
        }
        if (!unit) {
            double complex d = t[i * n + i];
            if (adjoint) d = conj(d);
            if (exponent) d = mk_zlin_scalbn_(d, exponent);
            if (d == 0.0 || !isfinite(creal(d)) || !isfinite(cimag(d))) return -1;
            for (int c = 0; c < nrhs; ++c) {
#if defined(MK_MUTATE) && MK_MUTATE == 2003
                if (c > 0) continue;
#endif
                b[i * nrhs + c] /= d;
            }
        }
    }
    return 0;
}

static inline int mk_zlin_solve_(const double complex *lu, int n, const int *piv,
                                 double complex *b, int nrhs, int adjoint, int exponent)
{
    if (!mk_zlin_shape_(n, n) || !mk_zlin_shape_(n, nrhs)) return -1;
    if (!n || !nrhs) return 0;
    if (!lu || !b || !piv) return -1;
    if (!adjoint) {
#if !defined(MK_MUTATE) || MK_MUTATE != 2002
        if (mk_zlin_swaps_(b, n, nrhs, piv, 0)) return -1;
#endif
        if (mk_zlin_tri_(lu, n, b, nrhs, 1, 0, 1, 0) ||
            mk_zlin_tri_(lu, n, b, nrhs, 0, 0, 0, exponent)) return -1;
    } else {
        if (mk_zlin_tri_(lu, n, b, nrhs, 0, 1, 0, exponent) ||
            mk_zlin_tri_(lu, n, b, nrhs, 1, 1, 1, 0) ||
            mk_zlin_swaps_(b, n, nrhs, piv, 1)) return -1;
    }
    return mk_zlin_finite_(b, n * nrhs) ? 0 : -1;
}

/* AX=B or A^H X=B from mk_zlu; overwrite the n x nrhs array B with X. */
static inline int mk_zlu_solve(const double complex *lu, int n, const int *piv,
                               double complex *b, int nrhs)
{
    return mk_zlin_solve_(lu, n, piv, b, nrhs, 0, 0);
}

static inline int mk_zlu_solveh(const double complex *lu, int n, const int *piv,
                                double complex *b, int nrhs)
{
    return mk_zlin_solve_(lu, n, piv, b, nrhs, 1, 0);
}

/* det(A)=(-1)^swaps product U[k,k]. Restore the product's exponent once. */
static inline double complex mk_zlu_det(const double complex *lu, int n, const int *piv)
{
    if (!mk_zlin_shape_(n, n) || (n && (!lu || !piv))) return (double)NAN;
    double complex d = 1.0;
    int exponent = 0;
    for (int k = 0; k < n; ++k) {
        double complex u = lu[k * n + k];
        if (piv[k] < k || piv[k] >= n || !isfinite(creal(u)) || !isfinite(cimag(u))) return (double)NAN;
        if (u == 0.0) return 0.0;
#if !defined(MK_MUTATE) || MK_MUTATE != 2005
        if (piv[k] != k) u = -u;
#endif
        int shift = ilogb(fmax(fabs(creal(u)), fabs(cimag(u))));
        d *= mk_zlin_scalbn_(u, -shift);
        exponent += shift;
        shift = ilogb(fmax(fabs(creal(d)), fabs(cimag(d))));
        d = mk_zlin_scalbn_(d, -shift);
        exponent += shift;
    }
    return mk_zlin_scalbn_(d, exponent);
}

/* The columns of inv (n x n, separate from lu) solve against the identity. */
static inline int mk_zlu_inv(const double complex *lu, int n, const int *piv, double complex *inv)
{
    if (!mk_zlin_shape_(n, n) || (n && (!inv || !lu || !piv))) return -1;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
#if defined(MK_MUTATE) && MK_MUTATE == 2006
            inv[i * n + j] = i == j && i == 0;
#else
            inv[i * n + j] = i == j;
#endif
        }
    return mk_zlu_solve(lu, n, piv, inv, n);
}

/* Estimate ||A||_1 ||A^-1||_1 from the original norm and mk_zlu factors.
   For real x the subgradient of ||A^-1 x||_1 is Re(A^-H phase(A^-1 x)).
   Visit its largest-magnitude coordinate and test the alternating ramp too
   (Higham 1988, §§4-5). work holds n complex numbers. Empty returns 1,
   invalid data or an unrepresentable solve returns NaN. A finite estimate
   is a lower bound in exact arithmetic, with no fixed worst-case ratio. */
static inline double mk_zcond1(const double complex *lu, int n, const int *piv, double anorm,
                               double complex *work)
{
    if (!mk_zlin_shape_(n, n) || !isfinite(anorm) || anorm < 0.0 ||
        (n && (!lu || !piv || !work || anorm == 0.0))) return (double)NAN;
    if (!n) return 1.0;
    int exponent = -ilogb(anorm);
    double norm = scalbn(anorm, exponent), estimate = 0.0;
    int previous = -1;
    for (int i = 0; i < n; ++i) work[i] = 1.0 / n;
    for (int iteration = 0; iteration < 5 && iteration <= n; ++iteration) {
        if (mk_zlin_solve_(lu, n, piv, work, 1, 0, exponent)) return (double)NAN;
        double current = mk_zmat_norm1(work, n, 1);
        if (current <= estimate) break;
        estimate = current;
        if (n == 1) break;
#if defined(MK_MUTATE) && MK_MUTATE == 2008
        break;
#endif
        for (int i = 0; i < n; ++i) work[i] = mk_zlin_phase_(work[i]);
        if (mk_zlin_solve_(lu, n, piv, work, 1, 1, exponent)) return (double)NAN;
        int j = 0;
        for (int i = 1; i < n; ++i)
            if (fabs(creal(work[i])) > fabs(creal(work[j]))) j = i;
        if (j == previous || (previous >= 0 && fabs(creal(work[j])) <= creal(work[previous]))) break;
        previous = j;
        for (int i = 0; i < n; ++i) work[i] = i == j;
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 2009
    if (n > 1) {
        for (int i = 0; i < n; ++i)
            work[i] = (i % 2 ? -1.0 : 1.0) * (1.0 + (double)i / (n - 1));
        if (mk_zlin_solve_(lu, n, piv, work, 1, 0, exponent)) return (double)NAN;
        estimate = fmax(estimate, mk_zmat_norm1(work, n, 1) / (1.5 * n));
    }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2007
    (void)norm;
    return scalbn(estimate, exponent); /* inverse norm alone */
#else
    return norm * estimate;
#endif
}

/* LL^H in the lower triangle, upper untouched. A Hermitian diagonal is
   real. Each Schur complement diagonal must be positive and finite. */
static inline int mk_zchol(double complex *a, int n)
{
    if (!mk_zlin_shape_(n, n) || (n && !a)) return -1;
    for (int j = 0; j < n; ++j) {
        double d = creal(a[j * n + j]);
        if (cimag(a[j * n + j]) != 0.0) return -1;
        for (int k = 0; k < j; ++k) {
            double complex z = a[j * n + k];
            d -= creal(z) * creal(z) + cimag(z) * cimag(z);
        }
#if defined(MK_MUTATE) && MK_MUTATE == 2011
        d = fabs(d);
#endif
        if (!(d > 0.0) || !isfinite(d)) return -1;
        d = sqrt(d);
        a[j * n + j] = d;
        for (int i = j + 1; i < n; ++i) {
            double complex z = a[i * n + j];
            for (int k = 0; k < j; ++k) {
#if defined(MK_MUTATE) && MK_MUTATE == 2010
                z -= a[i * n + k] * a[j * n + k];
#else
                z -= a[i * n + k] * conj(a[j * n + k]);
#endif
            }
            a[i * n + j] = z / d;
            if (!isfinite(creal(a[i * n + j])) || !isfinite(cimag(a[i * n + j]))) return -1;
        }
    }
    return 0;
}

/* Overwrite n x nrhs B with X from the lower factor returned by mk_zchol. */
static inline int mk_zchol_solve(const double complex *l, int n, double complex *b, int nrhs)
{
    if (!mk_zlin_shape_(n, n) || !mk_zlin_shape_(n, nrhs)) return -1;
    if (!n || !nrhs) return 0;
    if (!l || !b || mk_zlin_tri_(l, n, b, nrhs, 1, 0, 0, 0)) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2012
    int adjoint = 0;
#else
    int adjoint = 1;
#endif
    if (mk_zlin_tri_(l, n, b, nrhs, 1, adjoint, 0, 0)) return -1;
    return mk_zlin_finite_(b, n * nrhs) ? 0 : -1;
}

static inline void mk_zlin_apply_(const double complex *v, int count, int sv, double tau,
                                  double complex *b, int sb)
{
    double scale = 0.0;
    for (int i = 0; i < count; ++i) {
        if (v[i * sv] == 0.0) continue;
        double complex z = b[i * sb];
        scale = fmax(scale, fmax(fabs(creal(z)), fabs(cimag(z))));
    }
    int exponent = 0;
    if (scale > DBL_MAX / (8.0 * count)) exponent = ilogb((double)count) + 4;
    else if (scale > 0.0 && scale < DBL_MIN) exponent = ilogb(scale);
    double complex dot = exponent ? mk_zlin_scalbn_(b[0], -exponent) : b[0];
    for (int i = 1; i < count; ++i) {
        if (v[i * sv] == 0.0) continue;
        double complex z = exponent ? mk_zlin_scalbn_(b[i * sb], -exponent) : b[i * sb];
#if defined(MK_MUTATE) && MK_MUTATE == 2014
        dot += v[i * sv] * z;
#else
        dot += conj(v[i * sv]) * z;
#endif
    }
    dot *= tau;
    for (int i = 0; i < count; ++i) {
        if (v[i * sv] == 0.0) continue;
        double complex correction = v[i * sv] * dot;
        if (!exponent) b[i * sb] -= correction;
        else {
            double complex restored = mk_zlin_scalbn_(correction, exponent);
            if (exponent > 0 && isfinite(creal(restored)) && isfinite(cimag(restored)))
                b[i * sb] -= restored;
            else
                b[i * sb] = mk_zlin_scalbn_(mk_zlin_scalbn_(b[i * sb], -exponent) - correction, exponent);
        }
    }
}

static inline int mk_zlin_small_pivot_(double best, double largest, double rtol)
{
    if (rtol == 0.0) return 0;
    int eb, el, et;
    double b = frexp(best, &eb), l = frexp(largest, &el), t = frexp(rtol, &et);
    int exponent = eb - el - et;
    if (exponent < -1) return 1;
    if (exponent > 0) return 0;
    return scalbn(b, exponent) <= l * t;
}

/* Column-pivoted QR, any m x n. Overwrites A and b[m] with the factors and
   Q^H b. Returns rank, or -1 on failure. Columns with remaining norm at most
   rtol times the largest original column norm are dropped; a negative finite
   rtol selects max(m,n)*DBL_EPSILON. x[n] is a basic solution, free entries
   zero. perm[n] maps factor columns to original columns. For numerical rank
   r, the residual norm of the truncated system is ||b[r:m]||_2. */
static inline int mk_zlstsq(double complex *a, int m, int n, double complex *b,
                            double complex *x, int *perm, double rtol)
{
    if (!mk_zlin_shape_(m, n) || !isfinite(rtol) || (m && n && !a) || (m && !b) ||
        (n && (!x || !perm)) || !mk_zlin_finite_(a, m * n) || !mk_zlin_finite_(b, m)) return -1;
    if (rtol < 0.0) rtol = (m > n ? m : n) * DBL_EPSILON;
    for (int j = 0; j < n; ++j) {
        perm[j] = j;
        x[j] = 0.0;
    }
    double largest = 0.0;
    int rank = 0;
    for (int k = 0; k < m && k < n; ++k) {
        double best = 0.0;
        int p = k;
        for (int j = k; j < n; ++j) {
            double norm = mk_zlin_norm2_(a + k * n + j, m - k, n);
            if (!isfinite(norm)) return -1;
            if (norm > best) {
                p = j;
                best = norm;
            }
        }
        if (best == 0.0) break;
        if (!k) largest = best;
#if defined(MK_MUTATE) && MK_MUTATE == 2015
        (void)largest;
#else
        if (mk_zlin_small_pivot_(best, largest, rtol)) break;
#endif
        if (p != k) {
            int pi = perm[k];
            perm[k] = perm[p];
            perm[p] = pi;
            for (int i = 0; i < m; ++i) {
                double complex z = a[i * n + k];
                a[i * n + k] = a[i * n + p];
                a[i * n + p] = z;
            }
        }
        double complex beta, *v = a + k * n + k;
        double tau = mk_zlin_reflect_(v, m - k, n, best, &beta);
        for (int j = k + 1; j < n; ++j) mk_zlin_apply_(v, m - k, n, tau, a + k * n + j, n);
        mk_zlin_apply_(v, m - k, n, tau, b + k, 1);
        v[0] = beta;
        ++rank;
    }
    for (int i = rank - 1; i >= 0; --i) {
        double complex rhs = b[i];
        for (int j = i + 1; j < rank; ++j) rhs -= a[i * n + j] * x[perm[j]];
#if defined(MK_MUTATE) && MK_MUTATE == 2013
        x[i] = rhs / a[i * n + i];
#else
        x[perm[i]] = rhs / a[i * n + i];
#endif
    }
    return mk_zlin_finite_(x, n) && mk_zlin_finite_(b, m) ? rank : -1;
}

#endif
