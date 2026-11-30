/* mathkit: the dense symmetric eigenproblem for sizes past about 30, where mk_sym_jacobi's sweeps cost most. Householder
   reduction to tridiagonal form, then implicit QL with Wilkinson's shift. Row-major double a[i * n + j]; only the upper
   triangle (j >= i) is read. Values ascending; vectors, when asked for, in columns as mk_sym_jacobi gives them, each of
   unit length, their signs arbitrary. Normwise backward stable: |A v - lambda v| is a small multiple of
   n * 2^-52 * max|a|; |V^T V - I| is a small multiple of n * 2^-52. Small values are as accurate as the residual bound,
   not relatively. Serial and branch-for-branch the same on
   every run: the same input gives the same bits. Header only, C23. */
#ifndef MK_SYMEIG_H
#define MK_SYMEIG_H
#include <math.h>
#include <stddef.h>

/* Symmetric a (n x n, upper triangle read, all of it destroyed): a = V diag(values) V^T. vectors (n * n) may be NULL for
   values alone (about a third of the work). Returns the QL steps used (about 1.3 n on random matrices), or -1 for n
   outside 0..46340, a NaN or infinite entry, an unrepresentable value, or a value not settled in 30 steps (then values and vectors are not
   meaningful). */
static inline double mk_sym_eig_hyp_(double y, double z) /* hypot, its slow care only where a square could leave the range */
{
    double ay = fabs(y), az = fabs(z), m = ay > az ? ay : az;
    return m > 0x1p-500 && m < 0x1p500 ? sqrt(y * y + z * z) : hypot(y, z);
}

static inline int mk_sym_eig(double *a, int n, double *vectors, double *values)
{
    if (n < 0 || n > 46340) return -1; /* n * n must fit an int */
    if (n == 0) return 0;
    double mx = 0;
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) {
            if (!isfinite(a[i * n + j])) return -1;
            mx = fmax(mx, fabs(a[i * n + j]));
        }
    int sc = 0; /* a power of two (exact) brings the largest entry near 1: no squares overflow or vanish */
#if !(defined(MK_MUTATE) && MK_MUTATE == 645) /* planted fault 645: the scale not taken (and so not undone) */
    if (mx > 0) sc = ilogb(mx);
#endif
    if (sc)
        for (int i = 0; i < n; i++)
            for (int j = i; j < n; j++) a[i * n + j] = ldexp(a[i * n + j], -sc);
    double *d = values;
    /* Reduction: step k reflects row k's tail x = a[k, k+1..] onto alpha e_1 with H = I - tau v v^T, v_0 = 1, and
       applies H on both sides of the trailing block, upper triangle only. Row k keeps v (tau where v_0 would be);
       the sub-diagonal a[k+1, k], unused below the diagonal, keeps e_k. */
    for (int k = 0; k + 2 < n; k++) {
        double *x = a + (size_t)k * n + k + 1;
        int m = n - k - 1;
        d[k] = a[(size_t)k * n + k];
        double tm = 0;
        for (int i = 1; i < m; i++) tm = fmax(tm, fabs(x[i]));
        double tau = 0, alpha = x[0];
#if defined(MK_MUTATE) && MK_MUTATE == 742
        if (tm > 0) { /* planted fault: every tail reflected */
#else
        if (tm > 0x1p-960) { /* a smaller tail is negligible next to the scaled largest entry (in [1, 2)); reflecting it
                                would divide by a subnormal, whose reciprocal overflows */
#endif
            double s = fmax(tm, fabs(x[0])), q = 0;
            for (int i = 0; i < m; i++) q += (x[i] / s) * (x[i] / s);
            double xn = s * sqrt(q);
            alpha = x[0] > 0 ? -xn : xn; /* the sign away from x_0: v_0 = x_0 - alpha has no cancellation */
            tau = (alpha - x[0]) / alpha;
            double f = 1 / (x[0] - alpha);
            for (int i = 1; i < m; i++) x[i] *= f;
            x[0] = 1;
            /* p = tau B v from B's upper triangle, then w = p - (tau / 2)(v^T p) v, then B -= v w^T + w v^T */
            double *pp = values + k + 1; /* values[k+1..n-1] are not written yet: the m entries p needs */
            for (int i = 0; i < m; i++) pp[i] = 0;
            for (int i = 0; i < m; i++) {
                const double *bi = a + (size_t)(k + 1 + i) * n + k + 1;
                double s0 = bi[i] * x[i];
                for (int j = i + 1; j < m; j++) {
                    s0 += bi[j] * x[j];
#if !(defined(MK_MUTATE) && MK_MUTATE == 647) /* planted fault 647: the lower triangle's half of B v dropped */
                    pp[j] += bi[j] * x[i];
#endif
                }
                pp[i] += s0;
            }
            double vp = 0;
            for (int i = 0; i < m; i++) pp[i] *= tau, vp += x[i] * pp[i];
            double kk = 0.5 * tau * vp;
#if defined(MK_MUTATE) && MK_MUTATE == 640
            kk = 0; /* planted fault 640: w = p, the v^T p term dropped */
#endif
            for (int i = 0; i < m; i++) pp[i] -= kk * x[i];
            for (int i = 0; i < m; i++) {
                double *bi = a + (size_t)(k + 1 + i) * n + k + 1;
                double vi = x[i], wi = pp[i];
                for (int j = i; j < m; j++) bi[j] -= vi * pp[j] + wi * x[j];
            }
            x[0] = tau;
        } else
            x[0] = 0; /* the tail is zero already: H = I */
        a[(size_t)(k + 1) * n + k] = alpha;
    }
    double elast = 0;
    if (n >= 2) d[n - 2] = a[(size_t)(n - 2) * n + n - 2], elast = a[(size_t)(n - 2) * n + n - 1];
    d[n - 1] = a[(size_t)(n - 1) * n + n - 1];
    double *zt = vectors; /* Z^T while it is built: row i of zt is column i of Z, so every update runs along rows */
    if (zt) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) zt[(size_t)i * n + j] = i == j;
        /* Z^T = H_{n-3} ... H_0, built from the right: rows k+1.. of the product so far, times H_k */
#if defined(MK_MUTATE) && MK_MUTATE == 641
        for (int k = n - 4; k >= 0; k--) { /* planted fault 641: the last reflector left out */
#else
        for (int k = n - 3; k >= 0; k--) {
#endif
            const double *v = a + (size_t)k * n + k + 1;
            double tau = v[0];
            if (tau == 0) continue;
            int m = n - k - 1;
            for (int i = k + 1; i < n; i++) {
                double *r = zt + (size_t)i * n + k + 1;
                double s = r[0];
                for (int j = 1; j < m; j++) s += r[j] * v[j];
                s *= tau;
                r[0] -= s;
                for (int j = 1; j < m; j++) r[j] -= s * v[j];
            }
        }
    }
    double *e = a; /* row 0 of a, its reflector used: e_k couples d_k and d_{k+1}, e_{n-1} = 0 */
    for (int k = 0; k + 2 < n; k++) e[k] = a[(size_t)(k + 1) * n + k];
    if (n >= 2) e[n - 2] = elast;
    e[n - 1] = 0;
    double tn = 0; /* a coupling under 2^-53 of the tridiagonal's largest |d| + |e| is negligible normwise (EISPACK tql2's
                      test); the local test alone keeps blocks the implicit step cannot move (graded, or a null space) */
    for (int i = 0; i < n; i++) tn = fmax(tn, fabs(d[i]) + fabs(e[i]));
    int steps = 0, ok = 1;
    for (int l = 0; l < n && ok; l++) {
        for (int it = 0;; it++) {
            int m = l;
            for (; m < n - 1; m++) {
#if defined(MK_MUTATE) && MK_MUTATE == 646
                if (fabs(e[m]) <= 0x1p-30 * (fabs(d[m]) + fabs(d[m + 1]))) break; /* planted fault 646: loose deflation */
#else
#if defined(MK_MUTATE) && MK_MUTATE == 741
                if (fabs(e[m]) <= 0x1p-53 * (fabs(d[m]) + fabs(d[m + 1]))) break; /* planted fault: the local test alone */
#else
                if (fabs(e[m]) <= 0x1p-53 * fmax(tn, fabs(d[m]) + fabs(d[m + 1]))) break;
#endif
#endif
            }
            if (m == l) break;
            if (it == 30) { ok = 0; break; }
            steps++;
            double g = (d[l + 1] - d[l]) / (2 * e[l]), r = mk_sym_eig_hyp_(g, 1);
#if defined(MK_MUTATE) && MK_MUTATE == 642
            g = d[m]; /* planted fault 642: no shift */
#else
            g = d[m] - d[l] + e[l] / (g + copysign(r, g));
#endif
            double s = 1, c = 1, p = 0;
            int i = m - 1, gone = 0;
            for (; i >= l; i--) {
                double f = s * e[i], b = c * e[i];
                r = mk_sym_eig_hyp_(f, g);
                e[i + 1] = r;
                if (r == 0) { d[i + 1] -= p, e[m] = 0, gone = 1; break; } /* an exact split: start this value again */
                s = f / r, c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                if (zt) {
                    double *zi = zt + (size_t)i * n, *zj = zi + n;
#if defined(MK_MUTATE) && MK_MUTATE == 643
                    double ss = -s; /* planted fault 643: the vectors' rotation the wrong way */
#else
                    double ss = s;
#endif
                    for (int q = 0; q < n; q++) {
                        double t = zj[q];
                        zj[q] = ss * zi[q] + c * t;
                        zi[q] = c * zi[q] - ss * t;
                    }
                }
            }
            if (gone) continue;
            d[l] -= p, e[l] = g, e[m] = 0;
        }
    }
    for (int i = 0; i < n; i++) {
        d[i] = ldexp(d[i], sc);
#if !(defined(MK_MUTATE) && MK_MUTATE == 1096) /* planted fault 1096: a value past the range returned */
        if (!isfinite(d[i])) return -1;
#endif
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 644) /* planted fault 644: values left in QL's order */
    for (int i = 0; i + 1 < n; i++) { /* selection sort: n row swaps at most */
        int b = i;
        for (int j = i + 1; j < n; j++)
            if (d[j] < d[b]) b = j;
        if (b == i) continue;
        double t = d[i]; d[i] = d[b], d[b] = t;
        if (zt)
            for (int q = 0; q < n; q++) { t = zt[(size_t)i * n + q]; zt[(size_t)i * n + q] = zt[(size_t)b * n + q], zt[(size_t)b * n + q] = t; }
    }
#endif
    if (zt) /* rows to columns, in place */
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) {
                double t = zt[(size_t)i * n + j];
                zt[(size_t)i * n + j] = zt[(size_t)j * n + i], zt[(size_t)j * n + i] = t;
            }
    return ok ? steps : -1;
}
#endif
