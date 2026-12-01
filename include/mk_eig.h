/* Dense eigenproblems and complex singular values, with matrices stored in row-major order.
   mk_real_schur reduces A by orthogonal similarities, chasing the first column of the
   trailing quadratic of a Hessenberg matrix. mk_real_eig first balances by diagonal
   similarity and maps the right eigenvectors back to the original coordinates.
   mk_herm_eig uses unitary Householder similarities, a diagonal phase change and the
   real tridiagonal QL solver. mk_zsvd_values rotates column pairs until their inner
   products vanish to working precision, then returns the column norms. */
#ifndef MK_EIG_H
#define MK_EIG_H
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include "mk_svd.h"
#include "mk_symeig.h"
#include "mk_zlin.h"

static inline double complex mk_re_z_(double re, double im)
{
    return re + (double complex)I * im;
}

/* H = I - tau v v^T takes x to alpha e_1, v_1 = 1. Scaling x first also
   permits a reflector on a subnormal column. A zero tail needs no reflector. */
static inline double mk_re_reflector_(double *v, int m, double *alpha)
{
    double tail = 0;
    for (int i = 1; i < m; ++i) tail = fmax(tail, fabs(v[i]));
    *alpha = v[0];
    if (tail == 0) return 0;
    double scale = fmax(tail, fabs(v[0])), ss = 0;
    for (int i = 0; i < m; ++i) {
        v[i] /= scale;
        ss += v[i] * v[i];
    }
    double a = -copysign(sqrt(ss), v[0]), den = v[0] - a;
    double tau = -den / a;
    for (int i = 1; i < m; ++i) v[i] /= den;
    v[0] = 1;
    *alpha = a * scale;
    return tau;
}

static inline void mk_re_left_(double *h, int n, int k, int m, int first,
                               const double *v, double tau)
{
    for (int j = first; j < n; ++j) {
        double dot = h[k*n+j];
        for (int t = 1; t < m; ++t) dot += v[t] * h[(k+t)*n+j];
        dot *= tau;
        h[k*n+j] -= dot;
        for (int t = 1; t < m; ++t) h[(k+t)*n+j] -= v[t] * dot;
    }
}

static inline void mk_re_right_(double *h, int n, int k, int m, int end,
                                const double *v, double tau)
{
    for (int i = 0; i < end; ++i) {
        double *row = h + i*n + k;
        double dot = row[0];
        for (int t = 1; t < m; ++t) dot += row[t] * v[t];
        dot *= tau;
        row[0] -= dot;
        for (int t = 1; t < m; ++t) row[t] -= dot * v[t];
    }
}

static inline void mk_re_hessenberg_(double *h, int n, double *q, double *v)
{
    for (int k = 0; k+2 < n; ++k) {
        int m = n-k-1;
        for (int t = 0; t < m; ++t) v[t] = h[(k+1+t)*n+k];
        double alpha, tau = mk_re_reflector_(v, m, &alpha);
        if (tau == 0) continue;
        mk_re_left_(h, n, k+1, m, k+1, v, tau);
#if !(defined(MK_MUTATE) && MK_MUTATE == 2020)
        mk_re_right_(h, n, k+1, m, n, v, tau);
#endif
        if (q) mk_re_right_(q, n, k+1, m, n, v, tau);
        h[(k+1)*n+k] = alpha;
        for (int i = k+2; i < n; ++i) h[i*n+k] = 0;
    }
}

/* A trial split must also leave the local determinant unchanged to working
   precision. This protects a tiny subdiagonal paired with a large superdiagonal. */
static inline int mk_re_split_(const double *h, int n, int i)
{
    double c = fabs(h[i*n+i-1]);
    if (c == 0) return 1;
    double a = h[(i-1)*n+i-1], d = h[i*n+i];
    double ds = fabs(a) + fabs(d);
#if defined(MK_MUTATE) && MK_MUTATE == 2021
    return c <= ds;
#else
    if (c > DBL_EPSILON * ds) return 0;
    double b = fabs(h[(i-1)*n+i]);
    double ab = fmax(b,c), ba = fmin(b,c);
    double aa = fmax(fabs(d),fabs(a-d)), bb = fmin(fabs(d),fabs(a-d));
    double s = aa + ab;
    return s == 0 || ba * (ab / s) <= DBL_EPSILON * (aa / s) * bb;
#endif
}

/* The first reflector acts on p(H)e_lo, where p is the characteristic
   polynomial of the trailing 2x2. Each subsequent reflector chases the three
   entries in the preceding column down to Hessenberg form. */
static inline void mk_re_francis_(double *h, int n, double *q, int lo, int hi, int exceptional)
{
    double a = h[lo*n+lo], b = h[lo*n+lo+1], c = h[(lo+1)*n+lo];
    double d = h[(lo+1)*n+lo+1], e = h[(lo+2)*n+lo+1];
    double u = h[(hi-1)*n+hi-1], v = h[(hi-1)*n+hi], w = h[hi*n+hi-1], z = h[hi*n+hi];
    if (exceptional) {
        u = z + fabs(w) + fabs(h[(hi-1)*n+hi-2]);
        z = u;
        v = w = 0;
    }
    double scale = fmax(fmax(fabs(a-u), fabs(a-z)), fmax(fabs(d-z), fabs(c)));
    scale = fmax(scale, fmax(fmax(fabs(b), fabs(e)), fmax(fabs(v), fabs(w))));
    if (scale == 0) return;
    double x[3] = {
        ((a-u)/scale)*((a-z)/scale) - (v/scale)*(w/scale) + (b/scale)*(c/scale),
        (c/scale)*((a-u)/scale + (d-z)/scale),
        (c/scale)*(e/scale)
    };
    for (int k = lo; k < hi; ++k) {
        int m = hi-k >= 2 ? 3 : 2;
        if (k > lo)
            for (int t = 0; t < m; ++t) x[t] = h[(k+t)*n+k-1];
        double alpha, tau = mk_re_reflector_(x, m, &alpha);
        if (tau == 0) continue;
        mk_re_left_(h, n, k, m, k, x, tau);
        int last = k+m < hi ? k+m : hi;
        mk_re_right_(h, n, k, m, last+1, x, tau);
        if (q) {
#if defined(MK_MUTATE) && MK_MUTATE == 2022
            mk_re_right_(q, n, k, m, n, x, 0.5*tau);
#else
            mk_re_right_(q, n, k, m, n, x, tau);
#endif
        }
        if (k > lo) {
#if defined(MK_MUTATE) && MK_MUTATE == 2023
            alpha = -alpha;
#endif
            h[k*n+k-1] = alpha;
            for (int t = 1; t < m; ++t) h[(k+t)*n+k-1] = 0;
        }
    }
}

static inline void mk_re_rotcols_(double *h, int n, int k, int end, double cs, double sn)
{
    for (int i = 0; i < end; ++i) {
        double *p = h + i*n+k, x = p[0], y = p[1];
        p[0] = cs*x + sn*y;
        p[1] = cs*y - sn*x;
    }
}

/* For opposite-signed products near cancellation, retain both rounded
   product residuals in the discriminant p^2-|bc|. Binary scaling makes
   each factor of the comparison order one even when b/c is extreme. */
static inline double mk_re_discriminant_(double p, double b, double c, double bc, int *real)
{
    double ap = fabs(p);
    if (signbit(b) == signbit(c)) {
        *real = 1;
        return hypot(p,bc);
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 2035)
    if (ap != 0 && bc != 0 && ap >= 0.5*bc && bc >= 0.5*ap) {
        int ep, eb, ec;
        double mp = frexp(ap,&ep), mb = frexp(fabs(b),&eb), mc = frexp(fabs(c),&ec);
        mc = scalbn(mc,eb+ec-2*ep);
        double product = mb*mc;
        double difference = fma(mp,mp,-product) - fma(mb,mc,-product);
        *real = difference >= 0;
        return scalbn(sqrt(fabs(difference)),ep);
    }
#endif
    *real = ap >= bc;
    return sqrt(fabs(ap-bc))*sqrt(ap+bc);
}

/* A real root gives the first column of a rotation from either row of
   (H-lambda I). A nonreal pair needs a half-angle rotation to equalize the
   diagonals. sqrt(|b|)sqrt(|c|) keeps the discriminant product in range. */
static inline void mk_re_block_(double *h, int n, double *q, double complex *values, int k)
{
    double a = h[k*n+k], b = h[k*n+k+1], c = h[(k+1)*n+k], d = h[(k+1)*n+k+1];
    double mean = 0.5*(a+d), p = 0.5*(a-d);
    double bc = sqrt(fabs(b))*sqrt(fabs(c));
    int same = signbit(b) == signbit(c), real;
    double root = mk_re_discriminant_(p,b,c,bc,&real);
    double cs = 1, sn = 0;
    if (real) {
        double far = -p-copysign(root,p);
        /* [b,lambda-a] and [lambda-d,c] span the same null space. Select the
           longer equation, forming lambda-d from b*c/(lambda-a) stably. */
        double near = 0;
        if (far != 0 && bc != 0)
            near = copysign((bc/fabs(far))*bc, same ? far : -far);
        double norm = hypot(b,far), other = hypot(near,c);
        if (other > norm) { cs = near/other; sn = c/other; }
        else if (norm != 0) { cs = b/norm; sn = far/norm; }
    } else {
        double u = b+c, v = -2*p;
        if (u < 0) { u = -u; v = -v; }
        double r = hypot(u,v);
        if (r != 0) {
            cs = sqrt(0.5*(1+u/r));
            sn = (v/r)/(2*cs);
        }
    }
    for (int j = k; j < n; ++j) {
        double x = h[k*n+j], y = h[(k+1)*n+j];
        h[k*n+j] = cs*x + sn*y;
        h[(k+1)*n+j] = cs*y - sn*x;
    }
    mk_re_rotcols_(h,n,k,k+2,cs,sn);
    if (q) mk_re_rotcols_(q,n,k,n,cs,sn);
    if (real) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 2025)
        h[(k+1)*n+k] = 0;
#else
        h[(k+1)*n+k] = fabs(b)+fabs(c);
#endif
        values[k] = h[k*n+k];
        values[k+1] = h[(k+1)*n+k+1];
    } else {
        h[k*n+k] = h[(k+1)*n+k+1] = mean;
        double *upper = h+k*n+k+1, *lower = h+(k+1)*n+k;
        double *large = fabs(*upper) >= fabs(*lower) ? upper : lower;
        double *small = large == upper ? lower : upper;
        if (*large != 0) *small = -copysign((root/fabs(*large))*root,*large);
        values[k] = mk_re_z_(mean,root);
#if defined(MK_MUTATE) && MK_MUTATE == 2026
        values[k+1] = values[k];
#else
        values[k+1] = conj(values[k]);
#endif
    }
}

static inline int mk_re_size_(int n)
{
    return n >= 0 && n <= 46340 && (size_t)n*n <= SIZE_MAX/sizeof(double complex);
}

/* Overwrite a with the real Schur form T of the ORIGINAL row-major matrix:
   A Q = Q T. q (n x n) may be NULL. values[n] follows the diagonal blocks,
   with the positive imaginary part first. Real 2x2 blocks are triangularized,
   complex blocks have equal diagonal entries. Arrays must be disjoint.
   Return 0 on success, -1 on invalid input, allocation, range or convergence
   failure. Matrices and outputs may be modified on failure. */
static inline int mk_real_schur(double *a, int n, double *q, double complex *values)
{
    if (!mk_re_size_(n) || (n && (!a || !values))) return -1;
    if (n == 0) return 0;
    double maxval = 0;
    for (int i = 0; i < n*n; ++i) {
        if (!isfinite(a[i])) {
#if defined(MK_MUTATE) && MK_MUTATE == 2034
            return 0;
#else
            return -1;
#endif
        }
        maxval = fmax(maxval,fabs(a[i]));
    }
    double *v = malloc((size_t)n*sizeof *v);
    if (!v) return -1;
    int e = maxval != 0 ? ilogb(maxval) : 0;
    /* Each similarity preserves ||A||_F <= n max|a|. A dot with an
       n-entry reflector takes at most another factor n, and the short
       sums take a few more bits. Small matrices can be scaled up exactly. */
    int top = DBL_MAX_EXP - 6 - 2*(ilogb((double)n)+1);
    int sc = e > top ? e-top : e < 0 ? e : 0;
    if (sc)
        for (int i = 0; i < n*n; ++i) a[i] = scalbn(a[i],-sc);
    if (q)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) q[i*n+j] = i == j;
    mk_re_hessenberg_(a,n,q,v);
    free(v);
    int hi = n-1, sweeps = 0;
    while (hi >= 0) {
        int lo = hi;
        while (lo > 0 && !mk_re_split_(a,n,lo)) --lo;
        if (lo > 0) a[lo*n+lo-1] = 0;
        if (lo == hi) {
            values[hi] = a[hi*n+hi];
            --hi;
            sweeps = 0;
        } else if (lo+1 == hi) {
            mk_re_block_(a,n,q,values,lo);
            hi -= 2;
            sweeps = 0;
        } else {
            if (++sweeps > 120) return -1;
            int exceptional = sweeps % 12 == 0;
#if defined(MK_MUTATE) && MK_MUTATE == 2024
            exceptional = 0;
#endif
            mk_re_francis_(a,n,q,lo,hi,exceptional);
        }
    }
    if (sc) {
        for (int i = 0; i < n*n; ++i) {
            a[i] = scalbn(a[i],sc);
            if (!isfinite(a[i])) return -1;
        }
        for (int i = 0; i < n; ++i) {
#if defined(MK_MUTATE) && MK_MUTATE == 2033
            values[i] = mk_re_z_(scalbn(creal(values[i]),-sc),scalbn(cimag(values[i]),-sc));
#else
            values[i] = mk_re_z_(scalbn(creal(values[i]),sc),scalbn(cimag(values[i]),sc));
#endif
            if (!isfinite(creal(values[i])) || !isfinite(cimag(values[i]))) return -1;
        }
    }
    return 0;
}

/* For D_ii=2^k, the affected off-diagonal row and column sums change from
   r+c to 2^-k r+2^k c. Pick the nearest integer to (log2 r - log2 c)/2.
   Only an exactly reversible binary scaling is accepted. */
static inline void mk_re_balance_(double *a, int n, int *exponents)
{
    if (exponents)
        for (int i = 0; i < n; ++i) exponents[i] = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 2027
    (void)a;
    return;
#else
    for (int pass = 0; pass < 8*n+1; ++pass) {
        int changed = 0;
        for (int i = 0; i < n; ++i) {
            double r = 0, c = 0;
            for (int j = 0; j < n; ++j) if (j != i) {
                r = fmax(r, fabs(a[i*n+j]));
                c = fmax(c, fabs(a[j*n+i]));
            }
            if (r == 0 || c == 0) continue;
            double rs = 0, cs = 0;
            for (int j = 0; j < n; ++j) if (j != i) {
                rs += fabs(a[i*n+j])/r;
                cs += fabs(a[j*n+i])/c;
            }
            double diff = (log2(r)-log2(c)) + (log2(rs)-log2(cs));
            if (fabs(diff) <= 1+16*DBL_EPSILON) continue;
            int k = (int)round(0.5*diff);
            /* A small entry in a different column can limit this step. */
            while (k != 0) {
                int safe = 1;
                for (int j = 0; j < n && safe; ++j) if (j != i) {
                    double x = a[i*n+j], y = a[j*n+i];
                    double xx = scalbn(x,-k), yy = scalbn(y,k);
                    safe = isfinite(xx) && isfinite(yy) && scalbn(xx,k) == x && scalbn(yy,-k) == y;
                }
                if (safe) break;
                k += k > 0 ? -1 : 1;
            }
            if (k == 0) continue;
            for (int j = 0; j < n; ++j) if (j != i) {
                a[i*n+j] = scalbn(a[i*n+j],-k);
                a[j*n+i] = scalbn(a[j*n+i],k);
            }
            if (exponents) exponents[i] += k;
            changed = 1;
        }
        if (!changed) break;
    }
#endif
}

/* Protect near-singular Schur substitution. A zero right side has the exact
   particular solution zero, including at a repeated semisimple eigenvalue. */
static inline double complex mk_re_div_(double complex rhs, double complex pivot, int *perturbed)
{
    if (rhs == 0) return 0;
    double mag = cabs(pivot);
    if (mag < DBL_EPSILON) {
        if (mag == 0) pivot = DBL_EPSILON;
        else pivot = (pivot/mag)*DBL_EPSILON;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2030)
        *perturbed = 1;
#else
        (void)perturbed;
#endif
    }
    return rhs/pivot;
}

static inline void mk_re_solve2_(double complex mat[4], double complex rhs[2], int *perturbed)
{
    int p = 0;
    for (int i = 1; i < 4; ++i) if (cabs(mat[i]) > cabs(mat[p])) p = i;
    int r = p/2, c = p%2;
    double complex pivot = mat[p], u = mat[2*r+1-c];
    double complex l = mat[2*(1-r)+c], d = mat[2*(1-r)+1-c];
    double complex first = rhs[r], second = rhs[1-r];
    double complex m = pivot == 0 ? 0 : l/pivot;
#if defined(MK_MUTATE) && MK_MUTATE == 2029
    m = 0;
#endif
    double complex y = mk_re_div_(second-m*first,d-m*u,perturbed);
    rhs[c] = mk_re_div_(first-u*y,pivot,perturbed);
    rhs[1-c] = y;
}

static inline int mk_re_vector_(const double *t, int n, const double *q, const int *exp2d,
                                const double complex *values, int j, int width,
                                double complex *y, double complex *v)
{
    int end = j+width, perturbed = 0;
    double complex lambda = values[j];
    y[j] = 1;
    if (width == 2) {
        double b = t[j*n+j+1], c = t[(j+1)*n+j];
        if (fabs(b) >= fabs(c)) y[j+1] = mk_re_z_(0,cimag(lambda)/b);
        else { y[j] = mk_re_z_(0,cimag(lambda)/c); y[j+1] = 1; }
    }
    for (int k = j-1; k >= 0;) {
        int two = cimag(values[k]) < 0, lo = k-two;
        double s = fmax(fabs(creal(lambda)),fabs(cimag(lambda)));
        for (int i = lo; i <= k; ++i)
            for (int l = lo; l < end; ++l) s = fmax(s, fabs(t[i*n+l]));
        if (s == 0) s = 1;
        double complex rhs[2] = {0,0}, lam = lambda/s;
        for (int i = lo; i <= k; ++i)
            for (int l = k+1; l < end; ++l) rhs[i-lo] -= (t[i*n+l]/s)*y[l];
        if (two) {
            double complex mat[4] = {t[lo*n+lo]/s-lam, t[lo*n+k]/s,
                                     t[k*n+lo]/s, t[k*n+k]/s-lam};
            mk_re_solve2_(mat,rhs,&perturbed);
        } else rhs[0] = mk_re_div_(rhs[0],t[k*n+k]/s-lam,&perturbed);
        y[lo] = rhs[0];
        if (two) y[k] = rhs[1];
        double factor = fmax(cabs(rhs[0]),cabs(rhs[1]));
        if (factor > 1)
            for (int l = lo; l < end; ++l) y[l] /= factor;
        k = lo-1;
    }
    int largest = INT32_MIN;
    for (int i = 0; i < n; ++i) {
        double complex z = 0;
        for (int k = 0; k < end; ++k) z += q[i*n+k]*y[k];
        v[i*n+j] = z;
        double m = fmax(fabs(creal(z)),fabs(cimag(z)));
        if (m != 0) {
            int e = ilogb(m)+exp2d[i];
            if (e > largest) largest = e;
        }
    }
    if (largest == INT32_MIN) return -1;
    double ss = 0;
    for (int i = 0; i < n; ++i) {
        double complex z = v[i*n+j];
        int k = exp2d[i]-largest;
#if defined(MK_MUTATE) && MK_MUTATE == 2028
        k -= 2*exp2d[i];
#endif
        double re = scalbn(creal(z),k), im = scalbn(cimag(z),k);
        v[i*n+j] = mk_re_z_(re,im);
        ss += re*re+im*im;
    }
    if (!isfinite(ss) || ss == 0) return -1;
    double norm = sqrt(ss);
#if defined(MK_MUTATE) && MK_MUTATE == 2032
    norm = 1;
#endif
    for (int i = 0; i < n; ++i) {
        v[i*n+j] /= norm;
        if (width == 2) {
#if defined(MK_MUTATE) && MK_MUTATE == 2031
            v[i*n+j+1] = v[i*n+j];
#else
            v[i*n+j+1] = conj(v[i*n+j]);
#endif
        }
    }
    return perturbed;
}

/* Real nonsymmetric A. Overwrites a; values[n] and the optional complex
   right eigenvectors (columns, unit 2-norm) refer to the original A. Binary
   diagonal balancing precedes the orthogonal Schur decomposition. A positive
   return counts vectors whose back substitution required pivot perturbation:
   clustered or defective eigenvalues need not have independent vectors.
   Return 0 otherwise, -1 on failure. With vectors NULL only values are found. */
static inline int mk_real_eig(double *a, int n, double complex *vectors, double complex *values)
{
    if (!mk_re_size_(n) || (n && (!a || !values))) return -1;
    if (n == 0) return 0;
    for (int i = 0; i < n*n; ++i) if (!isfinite(a[i])) return -1;
    int *exp2d = vectors ? malloc((size_t)n*sizeof *exp2d) : NULL;
    double *q = vectors ? malloc((size_t)n*n*sizeof *q) : NULL;
    double complex *y = vectors ? malloc((size_t)n*sizeof *y) : NULL;
    int status = -1;
    if (!vectors || (exp2d && q && y)) {
        mk_re_balance_(a,n,exp2d);
        status = mk_real_schur(a,n,q,values);
        if (status == 0 && vectors)
            for (int j = 0; j < n;) {
                int width = cimag(values[j]) > 0 ? 2 : 1;
                int perturbed = mk_re_vector_(a,n,q,exp2d,values,j,width,y,vectors);
                if (perturbed < 0) { status = -1; break; }
                status += width*perturbed;
                j += width;
            }
    }
    free(exp2d);
    free(q);
    free(y);
    return status;
}

/* For H = I - tau v v^H, H B H = B - v w^H - w v^H, where
   w = tau B v - (tau^2 / 2)(v^H B v)v. Only B's upper triangle exists. */
static inline void mk_eig_herm_update_(double complex *b, int stride, int m,
                                       const double complex *v, double tau, double complex *w)
{
    for (int i = 0; i < m; ++i) w[i] = 0.0;
    for (int i = 0; i < m; ++i) {
        const double complex *row = b + (size_t)i * stride;
        double complex s = creal(row[i]) * v[i];
        for (int j = i + 1; j < m; ++j) {
            s += row[j] * v[j];
#if !(defined(MK_MUTATE) && MK_MUTATE == 2036)
            w[j] += conj(row[j]) * v[i];
#endif
        }
        w[i] += s;
    }
    double correction = 0.5 * tau * creal(mk_zdotc(v, w, m));
#if defined(MK_MUTATE) && MK_MUTATE == 2037
    correction = 0.0;
#endif
    for (int i = 0; i < m; ++i) w[i] = tau * (w[i] - correction * v[i]);
    for (int i = 0; i < m; ++i) {
        double complex *row = b + (size_t)i * stride;
        row[i] = creal(row[i]) - 2.0 * creal(v[i] * conj(w[i]));
        for (int j = i + 1; j < m; ++j) row[j] -= v[i] * conj(w[j]) + w[i] * conj(v[j]);
    }
}

/* Hermitian A = V diag(values) V^H. Read only the upper triangle; destroy a
   and use its lower triangle as scratch. The diagonal must be real. Values ascend;
   vectors, when requested, are columns. Returns the implicit QL step count,
   or -1 for invalid dimensions/data, failed allocation/convergence or overflow.
   All arrays are disjoint. For n=0 no storage is required. */
static inline int mk_herm_eig(double complex *a, int n, double complex *vectors, double *values)
{
    if (n < 0 || n > 46340 || !mk_zlin_shape_(n, n)) return -1;
    if (n == 0) return 0;
    if (!a || !values) return -1;
    double largest = 0.0;
    for (int i = 0; i < n; ++i) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 2042)
        if (cimag(a[i * n + i]) != 0.0) return -1;
#endif
        for (int j = i; j < n; ++j) {
            double complex z = a[i * n + j];
            if (!isfinite(creal(z)) || !isfinite(cimag(z))) return -1;
            largest = fmax(largest, fmax(fabs(creal(z)), fabs(cimag(z))));
        }
    }
    size_t square = (size_t)n * n;
    double *tri = calloc(square, sizeof *tri);
    double *real_vectors = vectors ? malloc(square * sizeof *real_vectors) : NULL;
    double complex *work = malloc((size_t)n * sizeof *work);
    int steps = -1;
    if (!tri || (vectors && !real_vectors) || !work) goto finish;
    int scale = largest == 0.0 ? 0 : ilogb(largest);
    if (scale != 0)
        for (int i = 0; i < n; ++i)
            for (int j = i; j < n; ++j) a[i*n+j] = mk_zlin_scalbn_(a[i*n+j], -scale);
    for (int k = 0; k + 1 < n; ++k) {
        int m = n - k - 1;
        double complex *v = a + (size_t)k*n + k+1;
        int reflect = 0;
        for (int i = 0; i < m; ++i) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 2038)
            v[i] = conj(v[i]); /* upper row to lower column */
#endif
            if (i && v[i] != 0.0) reflect = 1;
        }
        double tau = 0.0;
        double complex beta = v[0];
        if (reflect) {
            tau = mk_zlin_reflect_(v, m, 1, mk_znorm2(v, m), &beta);
            mk_eig_herm_update_(a + (size_t)(k + 1)*n + k+1, n, m, v, tau, work);
        }
        v[0] = tau;
        a[(k+1)*n+k] = beta;
        tri[k*n+k+1] = cabs(beta);
    }
    for (int i = 0; i < n; ++i) tri[i*n+i] = creal(a[i*n+i]);

    /* Its distant upper entries are exactly zero, so mk_sym_eig bypasses
       real reflectors and uses the existing tridiagonal implicit QL directly. */
    steps = mk_sym_eig(tri, n, real_vectors, values);
    if (steps < 0) goto finish;
    for (int i = 0; i < n; ++i) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 2041)
        values[i] = scalbn(values[i], scale);
#endif
        if (!isfinite(values[i])) { steps = -1; goto finish; }
    }
    if (vectors) {
        /* With lower subdiagonal beta_i, D_{i+1}=phase(beta_i)D_i
           makes D^H T D real. Lift the real QL vectors by D, then H_0...H_{n-2}. */
        double complex phase = 1.0;
        for (int i = 0; i < n; ++i) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 2039)
            if (i) phase = mk_zlin_phase_(phase * mk_zlin_phase_(a[i*n+i-1]));
#endif
            for (int j = 0; j < n; ++j) vectors[i*n+j] = phase * real_vectors[i*n+j];
        }
        for (int k = n - 2; k >= 0; --k) {
            const double complex *v = a + (size_t)k * n + k + 1;
            double tau = creal(v[0]);
#if defined(MK_MUTATE) && MK_MUTATE == 2040
            tau *= 0.5;
#endif
            if (tau == 0.0) continue;
            int m = n-k-1;
            for (int j = 0; j < n; ++j) work[j] = vectors[(k+1)*n+j];
            for (int i = 1; i < m; ++i) {
                const double complex *row = vectors + (size_t)(k+1+i)*n;
                for (int j = 0; j < n; ++j) work[j] += conj(v[i]) * row[j];
            }
            for (int i = 0; i < m; ++i) {
                double complex c = i ? tau * v[i] : tau;
                double complex *row = vectors + (size_t)(k+1+i)*n;
                for (int j = 0; j < n; ++j) row[j] -= c * work[j];
            }
        }
    }
finish:
    free(work);
    free(real_vectors);
    free(tri);
    return steps;
}

/* Represent x as fraction * 2^exponent times a unit column. Separate binary
   exponents let a tiny column survive even beside a near-overflow column. */
static inline double mk_eig_unitcol_(double complex *x, int m, int *exponent)
{
    double largest = 0.0;
    for (int i = 0; i < m; ++i)
        largest = fmax(largest, fmax(fabs(creal(x[i])), fabs(cimag(x[i]))));
    *exponent = 0;
    if (largest == 0.0) return 0.0;
    int scale = ilogb(largest);
    for (int i = 0; i < m; ++i) x[i] = mk_zlin_scalbn_(x[i], -scale);
    double norm = mk_znorm2(x, m);
    for (int i = 0; i < m; ++i) x[i] /= norm;
    int extra;
    double fraction = frexp(norm, &extra);
    *exponent = scale + extra;
    return fraction;
}

static inline void mk_eig_renorm_(double complex *x, int m, double *fraction, int64_t *exponent)
{
    int shift, extra;
    double gain = mk_eig_unitcol_(x, m, &shift);
    *fraction = frexp(*fraction * gain, &extra);
    *exponent += shift + extra;
}

/* Singular values of the row-major m x n complex matrix, in descending order.
   Returns the number of cyclic Jacobi sweeps that performed a rotation, or -1
   on invalid input, allocation failure, nonconvergence or unrepresentable result.
   The input is preserved. values has min(m,n) entries, separate from a.
   A zero dimension needs no storage. Each pair rotation diagonalizes the
   two-column Gram matrix using its normalized complex correlation; the full
   Gram matrix and the squares of the column magnitudes are never formed. */
static inline int mk_zsvd_values(const double complex *a, int m, int n, double *values)
{
    if (!mk_zlin_shape_(m,n)) return -1;
    int height = m > n ? m : n, count = m < n ? m : n;
    if (count == 0) return 0;
    if (!a || !values || !mk_zlin_finite_(a,m*n)) return -1;
    double complex *w = malloc((size_t)m*n*sizeof *w);
    int64_t *exponents = malloc((size_t)count*sizeof *exponents);
    int result = -1;
    if (!w || !exponents) goto finish;
    for (int j = 0; j < count; ++j) {
        double complex *col = w + (size_t)j*height;
        for (int i = 0; i < height; ++i) {
#if defined(MK_MUTATE) && MK_MUTATE == 2046
            col[i] = a[i*count+j];
#else
            col[i] = m >= n ? a[i*n+j] : conj(a[j*n+i]); /* tall A or A^H */
#endif
        }
        int exponent;
        values[j] = mk_eig_unitcol_(col, height, &exponent);
        exponents[j] = exponent;
    }
    /* Each discarded column has norm < 2^discard_exp. At most count columns
       are discarded, so even their summed perturbation is below half the
       smallest representable positive value. Exact null spaces can otherwise
       keep rotating columns whose binary exponents decrease without bound. */
#if !(defined(MK_MUTATE) && MK_MUTATE == 2047)
    int discard_exp = DBL_MIN_EXP - DBL_MANT_DIG - 2 - ilogb((double)count);
#endif
    for (int sweep = 0; sweep < 2*DBL_MANT_DIG; ++sweep) {
        int changed = 0;
        for (int p = 0; p + 1 < count; ++p) {
            for (int q = p + 1; q < count; ++q) {
                if (values[p] == 0.0 || values[q] == 0.0) continue;
                double complex *x = w + (size_t)p*height, *y = w + (size_t)q*height;
                double complex xy = mk_zdotc(x, y, height);
                double g = fmin(1.0, cabs(xy));
#if defined(MK_MUTATE) && MK_MUTATE == 2045
                if (g <= 0.01) continue;
#else
                if (g <= 2.0 * DBL_EPSILON) continue;
#endif
                double complex phase = mk_zlin_phase_(xy);
#if defined(MK_MUTATE) && MK_MUTATE == 2043
                phase = conj(phase);
#endif
                int small = (exponents[p] < exponents[q] ||
                            (exponents[p] == exponents[q] && values[p] <= values[q])) ? p : q;
                int big = small == p ? q : p;
                int64_t delta = exponents[small] - exponents[big];
                double ratio = delta < DBL_MIN_EXP-DBL_MANT_DIG-1 ? 0.0 :
                               scalbn(values[small] / values[big], (int)delta);
                double diff = (1.0 - ratio) * (1.0 + ratio);
                /* |t|/ratio, where t=tan(theta). Keeping this quotient retains
                   the projection update of the smaller column even if ratio rounds to 0. */
                double tr = 2.0*g / (diff + hypot(diff, 2.0*g*ratio));
                if (small == q) tr = -tr;
                double cs, sn;
                mk_svd_givens_(1.0, tr*ratio, &cs, &sn);
                double from_y = small == p ? cs*tr : sn*ratio;
                double from_x = small == q ? cs*tr : sn*ratio;
#if defined(MK_MUTATE) && MK_MUTATE == 2044
                from_x = 0.0;
#endif
                double complex axy = from_y*conj(phase), ayx = from_x*phase;
                for (int i = 0; i < height; ++i) {
                    double complex old = x[i];
                    x[i] = cs*old - axy*y[i];
                    y[i] = cs*y[i] + ayx*old;
                }
                mk_eig_renorm_(x, height, values+p, exponents+p);
                mk_eig_renorm_(y, height, values+q, exponents+q);
#if !(defined(MK_MUTATE) && MK_MUTATE == 2047)
                if (exponents[p] <= discard_exp) values[p] = 0.0;
                if (exponents[q] <= discard_exp) values[q] = 0.0;
#endif
                changed = 1;
            }
        }
        if (!changed) { result = sweep; break; }
    }
    if (result >= 0) {
        for (int j = 0; j < count; ++j) {
            if (values[j] != 0.0) {
                if (exponents[j] > DBL_MAX_EXP) values[j] = HUGE_VAL;
                else if (exponents[j] < DBL_MIN_EXP-DBL_MANT_DIG) values[j] = 0.0;
                else values[j] = scalbn(values[j], (int)exponents[j]);
            }
#if !(defined(MK_MUTATE) && MK_MUTATE == 2049)
            if (!isfinite(values[j])) { result = -1; goto finish; }
#endif
        }
#if !(defined(MK_MUTATE) && MK_MUTATE == 2048)
        for (int i = 0; i + 1 < count; ++i) {
            int big = i;
            for (int j = i+1; j < count; ++j) if (values[j] > values[big]) big = j;
            double tmp = values[i]; values[i] = values[big]; values[big] = tmp;
        }
#endif
    }
finish:
    free(exponents);
    free(w);
    return result;
}

#endif
