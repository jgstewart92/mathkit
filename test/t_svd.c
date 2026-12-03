/* mk_svd: reconstruction and orthogonality on random matrices of every shape, values against mk_sym_eig of A^T A and
   closed forms, rank deficiency (zero values chased out), values alone, exact power-of-two scaling, refusals */
#include "../include/mk_svd.h"
#include "../include/mk_symeig.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>

/* max |A - U S V^T| over max|a|, |U^T U - I| and |V V^T - I|, all over max(m, n) eps */
static void quality(const double *A, int m, int n, const double *U, const double *s, const double *Vt, double *rec, double *ou, double *ov)
{
    int k = m < n ? m : n, big = m > n ? m : n;
    double mx = 0;
    for (int i = 0; i < m * n; i++) mx = fmax(mx, fabs(A[i]));
    *rec = *ou = *ov = 0;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            double t = 0;
            for (int q = 0; q < k; q++) t += U[i * k + q] * s[q] * Vt[q * n + j];
            *rec = fmax(*rec, fabs(t - A[i * n + j]));
        }
    for (int p = 0; p < k; p++)
        for (int q = 0; q < k; q++) {
            double tu = 0, tv = 0;
            for (int i = 0; i < m; i++) tu += U[i * k + p] * U[i * k + q];
            for (int j = 0; j < n; j++) tv += Vt[p * n + j] * Vt[q * n + j];
            *ou = fmax(*ou, fabs(tu - (p == q))), *ov = fmax(*ov, fabs(tv - (p == q)));
        }
    double e = big * 0x1p-52;
    *rec /= (mx > 0 ? mx : 1) * e, *ou /= e, *ov /= e;
}
static int descending(const double *s, int k)
{
    for (int i = 0; i < k; i++)
        if (!(s[i] >= 0) || (i && !(s[i - 1] >= s[i]))) return 0;
    return 1;
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    double mat[6], values[3], vectors[9];
    for (int i = 0; i < 4; i++) mat[i] = 0x1p1023;
    CHECK(mk_svd(mat, 2, 2, vectors, values, NULL) == -1, "mk_svd of the 2 x 2 matrix of 2^1023s (its value 2^1024 past the range): -1");
    for (int i = 0; i < 4; i++) mat[i] = 0x1p1023;
    CHECK(mk_svd(mat, 1, 4, NULL, values, NULL) == -1, "mk_svd of the 1 x 4 row of 2^1023s: -1");
    int ok = 1;
    for (int tall = 0; tall < 2; tall++) {
        const int m = tall ? 3 : 2, n = tall ? 2 : 3;
        double a[6] = {1, 2, 3, 4, 5, 7}, b[6], c[6], u[6], uonly[6], vt[6], vonly[6], s[2], sb[2], sc[2];
        memcpy(b, a, sizeof a), memcpy(c, a, sizeof a);
        ok &= mk_svd(a, m, n, u, s, vt) >= 0 && mk_svd(b, m, n, uonly, sb, NULL) >= 0 && mk_svd(c, m, n, NULL, sc, vonly) >= 0;
        ok &= !memcmp(u, uonly, (size_t)m * 2 * sizeof(double)) && !memcmp(vt, vonly, (size_t)n * 2 * sizeof(double)) && !memcmp(s, sb, sizeof s) && !memcmp(s, sc, sizeof s);
    }
    CHECK(ok, "mk_svd with u alone and with vt alone: the same vectors and values as with both, 3 x 2 and 2 x 3");
}
int main(void)
{
    double s0[1];
    CHECK(mk_svd(NULL, 0, 5, NULL, s0, NULL) == 0 && mk_svd(NULL, 3, 0, NULL, s0, NULL) == 0, "a side 0: returns 0");
    CHECK(mk_svd(s0, -1, 2, NULL, s0, NULL) == -1, "a side -1: refused");
    {
        double a[1] = {-2.5}, u[1], s[1], vt[1];
        CHECK(mk_svd(a, 1, 1, u, s, vt) >= 0 && s[0] == 2.5 && u[0] * vt[0] == -1, "1 x 1 of -2.5: value 2.5, u vt = -1");
    }
    int shapes[][2] = {{2, 2}, {3, 3}, {5, 3}, {3, 5}, {1, 7}, {7, 1}, {17, 17}, {40, 12}, {12, 40}, {100, 100}, {150, 60}};
    for (int t = 0; t < 11; t++) {
        int m = shapes[t][0], n = shapes[t][1], k = m < n ? m : n;
        double *A = malloc(sizeof *A * m * n), *a = malloc(sizeof *a * m * n), *U = malloc(sizeof *U * m * k), *Vt = malloc(sizeof *Vt * k * n);
        double *s = malloc(sizeof *s * k), *s2 = malloc(sizeof *s2 * k), *U2 = malloc(sizeof *U2 * m * k), *V2 = malloc(sizeof *V2 * k * n);
        for (int i = 0; i < m * n; i++) A[i] = t_rand();
        memcpy(a, A, sizeof *a * m * n);
        int st = mk_svd(a, m, n, U, s, Vt);
        double rec, ou, ov;
        quality(A, m, n, U, s, Vt, &rec, &ou, &ov);
        CHECK(st >= 0 && st <= 3 * k && rec < 4 && ou < 4 && ov < 4 && descending(s, k),
              "random %d x %d: reconstruction %.2f, U %.2f, V %.2f (units of max(m, n) eps, under 4), descending, %d steps (at most 3k)", m, n, rec, ou, ov, st);
        memcpy(a, A, sizeof *a * m * n);
        mk_svd(a, m, n, NULL, s2, NULL);
        CHECK(!memcmp(s2, s, sizeof *s * k), "random %d x %d: values alone are the same bits", m, n);
        /* against the square roots of A^T A's (or A A^T's) eigenvalues: within sqrt-of-eps for small ones, so on the largest only */
        double *G = malloc(sizeof *G * k * k), *ev = malloc(sizeof *ev * k);
        for (int p = 0; p < k; p++)
            for (int q = 0; q < k; q++) {
                double g = 0;
                if (m >= n) for (int i = 0; i < m; i++) g += A[i * n + p] * A[i * n + q];
                else for (int j = 0; j < n; j++) g += A[p * n + j] * A[q * n + j];
                G[p * k + q] = g;
            }
        mk_sym_eig(G, k, NULL, ev);
        CHECK(fabs(sqrt(ev[k - 1]) - s[0]) <= 16 * (m > n ? m : n) * 0x1p-52 * s[0], "random %d x %d: the largest value is sqrt of the largest of the Gram matrix's", m, n);
        free(G), free(ev);
        for (int e = 0; e < 2; e++) {
            int p = e ? -1000 : 900;
            for (int i = 0; i < m * n; i++) a[i] = ldexp(A[i], p);
            mk_svd(a, m, n, U2, s2, V2);
            int same = 1;
            for (int i = 0; i < k; i++) same &= s2[i] == ldexp(s[i], p) || (p < 0 && fabs(s2[i] - ldexp(s[i], p)) <= 0x1p-1074);
            CHECK(same && !memcmp(U2, U, sizeof *U * m * k) && !memcmp(V2, Vt, sizeof *Vt * k * n),
                  "random %d x %d times 2^%d: values scaled exactly, vectors the same bits", m, n, p);
        }
        free(A), free(a), free(U), free(Vt), free(s), free(s2), free(U2), free(V2);
    }
    /* known values: Q1 diag(s) Q2^T, Q1 and Q2 orthogonal from mk_sym_eig of random matrices; graded 1 .. 1e-12 and two equal */
    {
        int m = 9, n = 6;
        double R1[81], Q1[81], w1[9], R2[36], Q2[36], w2[6], sv[6] = {3, 2, 2, 1e-4, 1e-8, 1e-12}, A[54], a[54], U[54], s[6], Vt[36];
        for (int i = 0; i < 9; i++) for (int j = i; j < 9; j++) R1[i * 9 + j] = R1[j * 9 + i] = t_rand();
        for (int i = 0; i < 6; i++) for (int j = i; j < 6; j++) R2[i * 6 + j] = R2[j * 6 + i] = t_rand();
        mk_sym_eig(R1, 9, Q1, w1), mk_sym_eig(R2, 6, Q2, w2);
        for (int i = 0; i < m; i++)
            for (int j = 0; j < n; j++) {
                double t = 0;
                for (int q = 0; q < 6; q++) t += Q1[i * 9 + q] * sv[q] * Q2[j * 6 + q];
                A[i * n + j] = t;
            }
        memcpy(a, A, sizeof a);
        int st = mk_svd(a, m, n, U, s, Vt);
        double dm = 0, rec, ou, ov;
        for (int i = 0; i < 6; i++) dm = fmax(dm, fabs(s[i] - sv[i]));
        quality(A, m, n, U, s, Vt, &rec, &ou, &ov);
        CHECK(st >= 0 && dm < 1e-14 && rec < 4 && ou < 4 && ov < 4, "9 x 6 with values 3, 2, 2, 1e-4, 1e-8, 1e-12: within 1e-14 (%.2g), orthonormal (%.2f, %.2f)", dm, ou, ov);
    }
    /* rank 2 of 7 x 5 (two outer products): three values under 8 n eps of the largest, the vectors still orthonormal */
    {
        int m = 7, n = 5;
        double A[35], a[35], U[35], s[5], Vt[25], x[7], y[5], p[7], q[5];
        for (int i = 0; i < 7; i++) x[i] = t_rand(), p[i] = t_rand();
        for (int j = 0; j < 5; j++) y[j] = t_rand(), q[j] = t_rand();
        for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) A[i * n + j] = x[i] * y[j] + p[i] * q[j];
        memcpy(a, A, sizeof a);
        int st = mk_svd(a, m, n, U, s, Vt);
        double rec, ou, ov;
        quality(A, m, n, U, s, Vt, &rec, &ou, &ov);
        CHECK(st >= 0 && s[2] < 8 * 7 * 0x1p-52 * s[0] && s[1] > 1e-3 && rec < 4 && ou < 4 && ov < 4,
              "rank 2 of 7 x 5: s3..s5 under 8 n eps of s1 (%.2g), orthonormal (%.2f, %.2f), reconstruction %.2f", s[2] / s[0], ou, ov, rec);
    }
    /* exact zeros on the bidiagonal's diagonal: [[0, 1, 0], [0, 0, 1], [0, 0, 0]] (a shift matrix), values 1, 1, 0 */
    {
        double A[9] = {0, 1, 0, 0, 0, 1, 0, 0, 0}, a[9], U[9], s[3], Vt[9], rec, ou, ov;
        memcpy(a, A, sizeof a);
        int st = mk_svd(a, 3, 3, U, s, Vt);
        quality(A, 3, 3, U, s, Vt, &rec, &ou, &ov);
        CHECK(st >= 0 && s[0] == 1 && s[1] == 1 && s[2] == 0 && rec < 4 && ou < 4 && ov < 4, "the 3 x 3 shift matrix: 1, 1, 0 exactly, orthonormal (%.2f, %.2f)", ou, ov);
        double B[16] = {1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 2, 1, 0, 0, 0, 3}, b[16], U4[16], s4[4], V4[16];
        memcpy(b, B, sizeof b);
        st = mk_svd(b, 4, 4, U4, s4, V4);
        quality(B, 4, 4, U4, s4, V4, &rec, &ou, &ov);
        CHECK(st >= 0 && fabs(s4[3]) < 1e-15 && rec < 4 && ou < 4 && ov < 4, "a 4 x 4 bidiagonal with a 0 on its diagonal: smallest value 0 (%.2g), reconstruction %.2f, orthonormal (%.2f, %.2f)", s4[3], rec, ou, ov);
    }
    /* a low-rank matrix's tails shrink into the subnormals (1 / (x0 - alpha) overflowed: -1 or NaN), and the
       QR phase rotated subnormal entries (U not orthogonal); entries spread past 2^1024 the same */
    {
        double cs[2] = {1, -0x1.52fep-5};
        int ns[2] = {64, 89};
        for (int t = 0; t < 2; t++) {
            int n = ns[t];
            double *A = malloc(sizeof *A * n * n), *a = malloc(sizeof *a * n * n), *U = malloc(sizeof *U * n * n), *Vt = malloc(sizeof *Vt * n * n), *s = malloc(sizeof *s * n), rec, ou, ov;
            for (int i = 0; i < n * n; i++) A[i] = cs[t];
            memcpy(a, A, sizeof *a * n * n);
            int st = mk_svd(a, n, n, U, s, Vt);
            quality(A, n, n, U, s, Vt, &rec, &ou, &ov);
            CHECK(st >= 0 && fabs(s[0] - n * fabs(cs[t])) <= 16 * n * 0x1p-52 * s[0] && s[1] <= 16 * n * 0x1p-52 * s[0] && rec < 4 && ou < 4 && ov < 4 && descending(s, n),
                  "the %d x %d matrix of %a: %.17g and zeros (%.2g), reconstruction %.2f, orthonormal (%.2f, %.2f), ret %d", n, n, cs[t], s[0], s[1], rec, ou, ov, st);
            free(A), free(a), free(U), free(Vt), free(s);
        }
        double A[9] = {1e154, 0, 0, 0, 0, 1e-155, 0, 1e-155, 0}, a[9], U[9], s[3], Vt[9], rec, ou, ov;
        memcpy(a, A, sizeof a);
        int st = mk_svd(a, 3, 3, U, s, Vt);
        quality(A, 3, 3, U, s, Vt, &rec, &ou, &ov);
        CHECK(st >= 0 && s[0] == 1e154 && descending(s, 3) && rec < 4 && ou < 4 && ov < 4, "[[1e154, 0, 0], [0, 0, 1e-155], [0, 1e-155, 0]]: 1e154 and values within rounding (%.3g, %.3g), orthonormal (%.2f, %.2f)", s[1], s[2], ou, ov);
    }
    {
        double a[12] = {0}, U[12], s[3], Vt[9];
        CHECK(mk_svd(a, 4, 3, U, s, Vt) == 0 && s[0] == 0 && s[2] == 0, "the 4 x 3 zero matrix: values 0");
        double b[6] = {1, 2, NAN, 4, 5, 6}, c[6] = {1, 2, 3, INFINITY, 5, 6};
        CHECK(mk_svd(b, 2, 3, NULL, s, NULL) == -1 && mk_svd(c, 3, 2, NULL, s, NULL) == -1, "a NaN or infinite entry: refused (-1)");
    }
    range_rows();
    {
        /* The columns are orthogonal and have the same norm in exact arithmetic. */
        const double x = 0x1.8407e10e01e3fp-1, y = 0x1.8271ea3a23c67p+0;
        const double z = -0x1.644318787bb12p-1, w = 0x1.d8ad56401e069p-3;
        const double input[] = {x, -y, z, -w, y, x, w, z};
        const double value = hypot(hypot(x, y), hypot(z, w));
        double a[8], u[8], sv[2], vt[4], rec = HUGE_VAL, ou = HUGE_VAL, ov = HUGE_VAL;
        memcpy(a, input, sizeof a);
        int steps = mk_svd(a, 4, 2, u, sv, vt);
        if (steps >= 0) quality(input, 4, 2, u, sv, vt, &rec, &ou, &ov);
        CHECK(steps >= 0 && descending(sv, 2) && fabs(sv[0] - value) <= 4 * DBL_EPSILON * value &&
              fabs(sv[1] - value) <= 4 * DBL_EPSILON * value && rec < 4 && ou < 4 && ov < 4,
              "equal singular values of orthogonal columns, 4 x 2, steps %d, reconstruction %.2f, U %.2f, V %.2f",
              steps, rec, ou, ov);
    }
    return wrong;
}
