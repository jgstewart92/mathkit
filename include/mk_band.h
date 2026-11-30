/* mathkit: banded symmetric positive definite systems, the next width up from mk_tridiag. Lower band stored by columns:
   column c of A's lower triangle at B[c * (bw + 1) + k] = A[c + k][c], k = 0..bw (entries past row n - 1 not read).
   Cholesky A = L L^T in place in O(n bw^2), the forward (L) and back (L^T) solves in O(n bw), and a partial form:
   factor the first nstop columns only and leave the trailing block as its Schur complement A22 - L21 L21^T, for
   problems that join two banded parts through a small dense one. Serial: the same input gives the same bits. Header
   only, C23. */
#ifndef MK_BAND_H
#define MK_BAND_H
#include <math.h>
#include <stddef.h>

/* Factor columns 0..nstop-1 in place (nstop = n: the whole matrix). 0, or -1 for n, bw or nstop out of range, or a
   pivot that is not positive and finite (A is not positive definite to rounding, or holds a NaN). On -1 the columns
   before the failing one are factored and the rest are partly updated: refactor from the original. */
static inline int mk_band_chol(double *B, int n, int bw, int nstop)
{
    if (n < 0 || bw < 0 || nstop < 0 || nstop > n) return -1;
    for (int c = 0; c < nstop; c++) {
        double *col = B + (size_t)c * ((size_t)bw + 1);
#if defined(MK_MUTATE) && MK_MUTATE == 664
        if (!(col[0] > 0)) return -1; /* planted fault 664: an infinite pivot taken */
#else
        if (!(col[0] > 0) || !isfinite(col[0])) return -1;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 660
        double d = col[0], inv = 1 / d; /* planted fault 660: no square root */
#else
        double d = sqrt(col[0]), inv = 1 / d;
#endif
        col[0] = d;
        int mm = n - 1 - c < bw ? n - 1 - c : bw;
        for (int k = 1; k <= mm; k++) col[k] *= inv;
        for (int k = 1; k <= mm; k++) {
            double lk = col[k];
            if (lk == 0) continue;
            double *ck = B + (size_t)(c + k) * ((size_t)bw + 1) - k; /* ck[i] is A[c + i][c + k] for i = k..mm */
#if defined(MK_MUTATE) && MK_MUTATE == 661
            for (int i = k; i < mm; i++) ck[i] -= col[i] * lk; /* planted fault 661: the band's last row left out */
#else
            for (int i = k; i <= mm; i++) ck[i] -= col[i] * lk;
#endif
        }
    }
    return 0;
}

/* v <- L^-1 v over columns 0..nstop-1 (v[nstop..] gets the Schur part's right side) */
static inline void mk_band_fwd(const double *B, int n, int bw, int nstop, double *v)
{
    for (int c = 0; c < nstop; c++) {
        const double *col = B + (size_t)c * ((size_t)bw + 1);
#if defined(MK_MUTATE) && MK_MUTATE == 662
        double z = v[c]; /* planted fault 662: the forward solve's division left out */
#else
        double z = v[c] /= col[0];
#endif
        int mm = n - 1 - c < bw ? n - 1 - c : bw;
        for (int k = 1; k <= mm; k++) v[c + k] -= col[k] * z;
    }
}

/* v <- L^-T v over columns nstop-1..0 (v[nstop..] already the Schur part's answer) */
static inline void mk_band_back(const double *B, int n, int bw, int nstop, double *v)
{
    for (int c = nstop - 1; c >= 0; c--) {
        const double *col = B + (size_t)c * ((size_t)bw + 1);
        int mm = n - 1 - c < bw ? n - 1 - c : bw;
        double s = v[c];
#if defined(MK_MUTATE) && MK_MUTATE == 663
        for (int k = 1; k <= mm; k++) s -= col[k] * v[c + k - 1]; /* planted fault 663: the back solve one place off */
#else
        for (int k = 1; k <= mm; k++) s -= col[k] * v[c + k];
#endif
        v[c] = s / col[0];
    }
}

/* A x = b for a whole factor (mk_band_chol with nstop = n): b becomes x */
static inline void mk_band_solve(const double *B, int n, int bw, double *b)
{
    mk_band_fwd(B, n, bw, n, b);
    mk_band_back(B, n, bw, n, b);
}
#endif
