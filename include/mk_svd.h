/* mathkit: the singular value decomposition A = U diag(s) V^T of a dense m x n matrix, row-major a[i * n + j], any shape.
   Householder reduction to upper bidiagonal form, then Golub and Kahan's implicit-shift QR with Wilkinson's shift,
   zero diagonal entries chased out by rotations. Thin: k = min(m, n) values, descending, all >= 0; u is m x k
   (u[i * k + j], column j the j-th left vector), vt is k x n (row j the j-th right vector). Normwise backward stable:
   |A - U S V^T| is a small multiple of max(m, n) * 2^-52 * max|a|; |U^T U - I| and |V^T V - I| are a small multiple of
   max(m, n) * 2^-52. Small values are as accurate as the reconstruction bound, not relatively. Serial: the same input
   gives the same bits. Header only, C23. */
#ifndef MK_SVD_H
#define MK_SVD_H
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

static inline void mk_svd_swap_(double *x, int c, int i, int j)
{
    double *xi = x + (size_t)i * c, *xj = x + (size_t)j * c;
    for (int q = 0; q < c; q++) { double t = xi[q]; xi[q] = xj[q], xj[q] = t; }
}
/* rows i and j of an r x c row-major x: (x_i, x_j) <- (c x_i + s x_j, -s x_i + c x_j) */
static inline void mk_svd_rot_(double *x, int c, int i, int j, double cs, double sn)
{
    double *xi = x + (size_t)i * c, *xj = x + (size_t)j * c;
    for (int q = 0; q < c; q++) {
        double a = xi[q], b = xj[q];
        xi[q] = cs * a + sn * b, xj[q] = -sn * a + cs * b;
    }
}
static inline double mk_svd_givens_(double y, double z, double *cs, double *sn) /* [c s; -s c] [y; z] = [r; 0] */
{
    double ay = fabs(y), az = fabs(z), mxa = ay > az ? ay : az;
    double r = mxa > 0x1p-500 && mxa < 0x1p500 ? sqrt(y * y + z * z) : hypot(y, z); /* hypot's care only where a square could leave the range */
    if (r == 0) { *cs = 1, *sn = 0; return 0; }
    *cs = y / r, *sn = z / r;
    return r;
}
/* w (mm x nn, mm >= nn, destroyed) = U B V^T; ut (nn x mm) = U^T and vt (nn x nn) = V^T when not NULL; s[nn] */
static inline int mk_svd_core_(double *w, int mm, int nn, double *ut, double *vt, double *s, double *f)
{
    double *d = s;
    for (int j = 0; j < nn; j++) {
        /* left: column j's rows j.. onto d_j e_1, v kept in the column below the diagonal, tau on the diagonal */
        double sc = 0;
        for (int i = j + 1; i < mm; i++) sc = fmax(sc, fabs(w[(size_t)i * nn + j])); /* the tail below the diagonal */
        double tau = 0, alpha = w[(size_t)j * nn + j];
#if defined(MK_MUTATE) && MK_MUTATE == 743
        if (sc > 0) { /* planted fault: every tail reflected */
#else
        if (sc > 0x1p-960) { /* a smaller tail is negligible next to the scaled largest entry (in [1, 2)); reflecting it would
                                divide by a subnormal: an overflowing reciprocal, or a reflector that is not orthogonal.
                                Low-rank inputs reach it by themselves: a rank-one tail's noise shrinks about 2^-40 a step */
#endif
            sc = fmax(sc, fabs(w[(size_t)j * nn + j]));
            double q = 0;
            for (int i = j; i < mm; i++) { double t = w[(size_t)i * nn + j] / sc; q += t * t; }
            double xn = sc * sqrt(q), x0 = w[(size_t)j * nn + j];
            {
                alpha = x0 > 0 ? -xn : xn;
                tau = (alpha - x0) / alpha;
                double g = 1 / (x0 - alpha);
                for (int i = j + 1; i < mm; i++) w[(size_t)i * nn + j] *= g;
                /* the rest of the columns: c -= tau u (u^T c), u_0 = 1; u^T c accumulated row by row into f[j+1..] */
                double *t = f + j + 1;
                int r = nn - j - 1;
                for (int c = 0; c < r; c++) t[c] = w[(size_t)j * nn + j + 1 + c];
                for (int i = j + 1; i < mm; i++) {
                    double ui = w[(size_t)i * nn + j];
                    const double *row = w + (size_t)i * nn + j + 1;
                    for (int c = 0; c < r; c++) t[c] += ui * row[c];
                }
#if !(defined(MK_MUTATE) && MK_MUTATE == 650) /* planted fault 650: the left reflector not applied to the rest */
                for (int c = 0; c < r; c++) t[c] *= tau;
                for (int c = 0; c < r; c++) w[(size_t)j * nn + j + 1 + c] -= t[c];
                for (int i = j + 1; i < mm; i++) {
                    double ui = w[(size_t)i * nn + j];
                    double *row = w + (size_t)i * nn + j + 1;
                    for (int c = 0; c < r; c++) row[c] -= ui * t[c];
                }
#endif
            }
        }
        d[j] = alpha;
        w[(size_t)j * nn + j] = tau;
        if (j + 1 >= nn) break;
        /* right: row j's columns j+1.. onto f_j e_1, v kept in the row right of f_j, tau where f_j stood */
        double *x = w + (size_t)j * nn + j + 1;
        int r = nn - j - 1;
        sc = 0;
        for (int c = 1; c < r; c++) sc = fmax(sc, fabs(x[c]));
        tau = 0, alpha = x[0];
        if (sc > 0x1p-960) { /* as on the left */
            sc = fmax(sc, fabs(x[0]));
            double q = 0;
            for (int c = 0; c < r; c++) { double t = x[c] / sc; q += t * t; }
            double xn = sc * sqrt(q), x0 = x[0];
            alpha = x0 > 0 ? -xn : xn;
            tau = (alpha - x0) / alpha;
            double g = 1 / (x0 - alpha);
            for (int c = 1; c < r; c++) x[c] *= g;
            x[0] = 1;
            for (int i = j + 1; i < mm; i++) {
                double *row = w + (size_t)i * nn + j + 1, t = 0;
                for (int c = 0; c < r; c++) t += row[c] * x[c];
                t *= tau;
                for (int c = 0; c < r; c++) row[c] -= t * x[c];
            }
        }
        f[j] = alpha;
        x[0] = tau;
    }
    if (ut) { /* U^T = [I 0] H_{nn-1} ... H_0, from the right: rows j.. times H_j */
        for (int i = 0; i < nn; i++)
            for (int q = 0; q < mm; q++) ut[(size_t)i * mm + q] = i == q;
        for (int j = nn - 1; j >= 0; j--) {
            double tau = w[(size_t)j * nn + j];
            if (tau == 0) continue;
            for (int i = j; i < nn; i++) {
                double *row = ut + (size_t)i * mm;
                double t = row[j];
                for (int q = j + 1; q < mm; q++) t += row[q] * w[(size_t)q * nn + j];
                t *= tau;
                row[j] -= t;
                for (int q = j + 1; q < mm; q++) row[q] -= t * w[(size_t)q * nn + j];
            }
        }
    }
    if (vt) { /* V^T = H'_{nn-2} ... H'_0, from the right: rows j+1.. times H'_j */
        for (int i = 0; i < nn; i++)
            for (int q = 0; q < nn; q++) vt[(size_t)i * nn + q] = i == q;
        for (int j = nn - 2; j >= 0; j--) {
            const double *v = w + (size_t)j * nn + j + 1;
            double tau = v[0];
            if (tau == 0) continue;
            int r = nn - j - 1;
            for (int i = j + 1; i < nn; i++) {
                double *row = vt + (size_t)i * nn + j + 1;
                double t = row[0];
                for (int c = 1; c < r; c++) t += row[c] * v[c];
                t *= tau;
                row[0] -= t;
                for (int c = 1; c < r; c++) row[c] -= t * v[c];
            }
        }
    }
    /* the bidiagonal d, f: QR steps on the unreduced block lo..hi at the bottom */
    double bn = 0;
    for (int i = 0; i < nn; i++) bn = fmax(bn, fabs(d[i]));
    for (int i = 0; i + 1 < nn; i++) bn = fmax(bn, fabs(f[i]));
    double tol = 0x1p-52 * bn;
    int steps = 0, hi = nn - 1;
    while (hi > 0) {
        for (int i = 0; i < hi; i++) /* f under tol is negligible normwise, as d is: kept, the rotations between subnormal
                                        entries are not orthogonal */
#if defined(MK_MUTATE) && MK_MUTATE == 744
            if (fabs(f[i]) <= 0x1p-53 * (fabs(d[i]) + fabs(d[i + 1]))) f[i] = 0; /* planted fault: no floor */
#else
            if (fabs(f[i]) <= fmax(0x1p-53 * (fabs(d[i]) + fabs(d[i + 1])), tol)) f[i] = 0;
#endif
        if (f[hi - 1] == 0) { hi--; continue; }
        int lo = hi - 1;
        while (lo > 0 && f[lo - 1] != 0) lo--;
        int z = -1;
        for (int i = lo; i <= hi; i++)
            if (fabs(d[i]) <= tol) { d[i] = 0, z = i; break; }
#if defined(MK_MUTATE) && MK_MUTATE == 656
        z = -1; /* planted fault 656: a zero on the diagonal not chased out */
#endif
        if (z >= 0 && z < hi) { /* row z holds only f_z: rotate it into the rows below, from the left */
            double x = f[z];
            f[z] = 0;
            for (int j = z + 1; j <= hi && x != 0; j++) {
                double cs, sn;
                d[j] = mk_svd_givens_(d[j], x, &cs, &sn);
                if (j < hi) x = -sn * f[j], f[j] = cs * f[j];
                if (ut) mk_svd_rot_(ut, mm, j, z, cs, sn);
            }
            continue;
        }
        if (z == hi) { /* column hi holds only f_{hi-1}: rotate it into the columns to its left */
            double x = f[hi - 1];
            f[hi - 1] = 0;
            for (int j = hi - 1; j >= lo && x != 0; j--) {
                double cs, sn;
                d[j] = mk_svd_givens_(d[j], x, &cs, &sn);
                if (j > lo) x = -sn * f[j - 1], f[j - 1] = cs * f[j - 1];
                if (vt) mk_svd_rot_(vt, nn, j, hi, cs, sn);
            }
            continue;
        }
        if (steps == 30 * nn) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 2660) /* planted fault: refuse rounding-sized couplings at the QR limit */
            /* At the step limit, equal singular values can still have a coupling of a few ulps.
               Split only the current block, after all paths that converge at the usual tolerance. */
            int split = 0;
            for (int i = lo; i < hi; i++) {
                if (fabs(f[i]) <= 0x1p-51 * (fabs(d[i]) + fabs(d[i + 1]))) {
                    f[i] = 0;
                    split = 1;
                }
            }
            if (split) continue;
#endif
            return -1;
        }
        steps++;
        /* Wilkinson's shift: the eigenvalue of B^T B's trailing 2 x 2 nearer its last entry */
        double fa = hi - 1 > lo ? f[hi - 2] : 0;
        double t11 = d[hi - 1] * d[hi - 1] + fa * fa, t12 = d[hi - 1] * f[hi - 1], t22 = d[hi] * d[hi] + f[hi - 1] * f[hi - 1];
        double h = 0.5 * (t11 - t22), mu = t22 - t12 * t12 / (h + copysign(hypot(h, t12), h == 0 ? 1 : h));
#if defined(MK_MUTATE) && MK_MUTATE == 651
        mu = 0; /* planted fault 651: no shift */
#endif
        double y = d[lo] * d[lo] - mu, zz = d[lo] * f[lo];
        for (int k = lo; k < hi; k++) {
            double cs, sn, r = mk_svd_givens_(y, zz, &cs, &sn);
            if (k > lo) f[k - 1] = r;
            y = cs * d[k] + sn * f[k];
            f[k] = -sn * d[k] + cs * f[k];
            zz = sn * d[k + 1];
            d[k + 1] = cs * d[k + 1];
#if defined(MK_MUTATE) && MK_MUTATE == 652
            if (vt) mk_svd_rot_(vt, nn, k, k + 1, cs, -sn); /* planted fault 652: V's rotation the wrong way */
#else
            if (vt) mk_svd_rot_(vt, nn, k, k + 1, cs, sn);
#endif
            d[k] = mk_svd_givens_(y, zz, &cs, &sn);
            y = cs * f[k] + sn * d[k + 1];
            d[k + 1] = -sn * f[k] + cs * d[k + 1];
            f[k] = y;
            if (k + 1 < hi) zz = sn * f[k + 1], f[k + 1] = cs * f[k + 1];
#if defined(MK_MUTATE) && MK_MUTATE == 653
            if (ut) mk_svd_rot_(ut, mm, k, k + 1, cs, -sn); /* planted fault 653: U's rotation the wrong way */
#else
            if (ut) mk_svd_rot_(ut, mm, k, k + 1, cs, sn);
#endif
        }
    }
    for (int i = 0; i < nn; i++)
        if (d[i] < 0) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 654) /* planted fault 654: a negative value left as it is */
            d[i] = -d[i];
            if (vt)
                for (int q = 0; q < nn; q++) vt[(size_t)i * nn + q] = -vt[(size_t)i * nn + q];
#endif
        }
#if !(defined(MK_MUTATE) && MK_MUTATE == 655) /* planted fault 655: values left in QR's order */
    for (int i = 0; i + 1 < nn; i++) { /* selection sort, descending: nn row swaps at most */
        int b = i;
        for (int j = i + 1; j < nn; j++)
            if (d[j] > d[b]) b = j;
        if (b == i) continue;
        double t = d[i]; d[i] = d[b], d[b] = t;
        if (ut) mk_svd_swap_(ut, mm, i, b);
        if (vt) mk_svd_swap_(vt, nn, i, b);
    }
#endif
    return steps;
}

/* a (m x n, destroyed) = U diag(s) V^T with k = min(m, n): s[k] descending, u (m x k) and vt (k x n) each may be NULL.
   Returns the QR steps used (about 2k on random matrices), or -1 for a side outside 0..46340, a NaN or infinite
   entry, an unrepresentable singular value, no memory, or a value not settled in 30 k steps. */
static inline int mk_svd(double *a, int m, int n, double *u, double *s, double *vt)
{
    if (m < 0 || n < 0 || m > 46340 || n > 46340) return -1;
    int k = m < n ? m : n;
    if (k == 0) return 0;
    double mx = 0;
    for (size_t i = 0; i < (size_t)m * n; i++) {
        if (!isfinite(a[i])) return -1;
        mx = fmax(mx, fabs(a[i]));
    }
    int sc = mx > 0 ? ilogb(mx) : 0; /* exact power-of-two prescale: no square overflows or vanishes */
    if (sc)
        for (size_t i = 0; i < (size_t)m * n; i++) a[i] = ldexp(a[i], -sc);
    int big = m >= n ? m : n;
    double *f = malloc(sizeof *f * (size_t)big), *w = a, *ut = NULL, *vk = NULL;
    if (!f) return -1;
    if (m >= n) {
        if (u) { ut = malloc(sizeof *ut * (size_t)n * m); if (!ut) { free(f); return -1; } }
        int r = mk_svd_core_(a, m, n, ut, vt, s, f);
        if (ut) {
            for (int i = 0; i < m; i++)
                for (int j = 0; j < n; j++) u[(size_t)i * n + j] = ut[(size_t)j * m + i];
            free(ut);
        }
        free(f);
#if defined(MK_MUTATE) && MK_MUTATE == 1096
        for (int i = 0; i < k; i++) s[i] = ldexp(s[i], sc); /* planted fault 1096: a value past the range returned */
#else
        for (int i = 0; i < k; i++) { s[i] = ldexp(s[i], sc); if (!isfinite(s[i])) r = -1; }
#endif
        return r;
    }
    /* m < n: A^T = U' S V'^T, so U = V' and V^T = U'^T: the core's U^T is vt as it stands, its V^T is u's transpose */
    w = malloc(sizeof *w * (size_t)n * m);
    if (u) vk = malloc(sizeof *vk * (size_t)m * m);
    if (!w || (u && !vk)) { free(f), free(w), free(vk); return -1; }
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) w[(size_t)j * m + i] = a[(size_t)i * n + j];
    int r = mk_svd_core_(w, n, m, vt, vk, s, f);
    if (vk) {
#if defined(MK_MUTATE) && MK_MUTATE == 657
        memcpy(u, vk, sizeof *u * (size_t)m * m); /* planted fault 657: V' not transposed into U */
#else
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) u[(size_t)i * m + j] = vk[(size_t)j * m + i];
#endif
    }
    free(f), free(w), free(vk);
#if defined(MK_MUTATE) && MK_MUTATE == 1096
    for (int i = 0; i < k; i++) s[i] = ldexp(s[i], sc); /* planted fault 1096: a value past the range returned */
#else
    for (int i = 0; i < k; i++) { s[i] = ldexp(s[i], sc); if (!isfinite(s[i])) r = -1; }
#endif
    return r;
}
#endif
