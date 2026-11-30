/* mk_sym_eig: residual and orthogonality on random matrices, values against mk_sym_jacobi and closed forms, the
   values-only path, the upper triangle alone read, exact power-of-two scaling, refusals, and the step count */
#include "../include/mk_symeig.h"
#include "../include/mk_linalg.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>

static void rsym(double *a, int n)
{
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) a[i * n + j] = a[j * n + i] = t_rand();
}
/* max |A v_k - lambda_k v_k| and max |V^T V - I|, both over max |a| and n */
static void quality(const double *A, int n, const double *V, const double *w, double *res, double *orth)
{
    double mx = 0;
    for (int i = 0; i < n * n; i++) mx = fmax(mx, fabs(A[i]));
    *res = 0, *orth = 0;
    for (int k = 0; k < n; k++)
        for (int i = 0; i < n; i++) {
            double s = 0, o = 0;
            for (int j = 0; j < n; j++) s += A[i * n + j] * V[j * n + k], o += V[j * n + i] * V[j * n + k];
            *res = fmax(*res, fabs(s - w[k] * V[i * n + k]));
            *orth = fmax(*orth, fabs(o - (i == k)));
        }
    *res /= (mx > 0 ? mx : 1) * n * 0x1p-52, *orth /= n * 0x1p-52;
}
static int ascending(const double *w, int n)
{
    for (int i = 1; i < n; i++)
        if (!(w[i - 1] <= w[i])) return 0;
    return 1;
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    double mat[9], values[3], vectors[9];
    for (int i = 0; i < 9; i++) mat[i] = 0x1p1023;
    CHECK(mk_sym_eig(mat, 3, vectors, values) == -1, "mk_sym_eig of the 3 x 3 matrix of 2^1023s (its value 3 2^1023 past the range): -1");
}
int main(void)
{
    double w[2];
    CHECK(mk_sym_eig(NULL, 0, NULL, w) == 0, "n 0: returns 0");
    CHECK(mk_sym_eig(w, -1, NULL, w) == -1, "n -1: refused");
    double a1[1] = {-3.5}, v1[1], w1[1];
    CHECK(mk_sym_eig(a1, 1, v1, w1) == 0 && w1[0] == -3.5 && v1[0] == 1, "n 1: the entry, vector 1");
    double a2[4] = {2, 1, 1, 2}, v2[4], w2[2];
    int r2 = mk_sym_eig(a2, 2, v2, w2);
    CHECK(r2 >= 0 && fabs(w2[0] - 1) < 1e-15 && fabs(w2[1] - 3) < 4e-15 && fabs(fabs(v2[0]) - sqrt(0.5)) < 1e-15,
          "[[2, 1], [1, 2]]: 1 and 3, vectors at 45 deg (got %.17g %.17g)", w2[0], w2[1]);

    int sizes[] = {3, 4, 5, 17, 64, 150};
    for (int t = 0; t < 6; t++) {
        int n = sizes[t];
        double *A = malloc(sizeof *A * n * n), *a = malloc(sizeof *a * n * n), *V = malloc(sizeof *V * n * n);
        double *wv = malloc(sizeof *wv * n), *wn = malloc(sizeof *wn * n), *wj = malloc(sizeof *wj * n);
        rsym(A, n);
        memcpy(a, A, sizeof *a * n * n);
        int st = mk_sym_eig(a, n, V, wv);
        double res, orth;
        quality(A, n, V, wv, &res, &orth);
        CHECK(st >= 0 && st <= 3 * n && res < 4 && orth < 4 && ascending(wv, n),
              "random %d x %d: residual %.2f and orthogonality %.2f (units of n eps max|a|, under 4), ascending, %d steps (at most 3n)", n, n, res, orth, st);
        memcpy(a, A, sizeof *a * n * n);
        mk_sym_eig(a, n, NULL, wn);
        CHECK(!memcmp(wn, wv, sizeof *wn * n), "random %d x %d: values alone are the same bits", n, n);
        memcpy(a, A, sizeof *a * n * n);
        double *Vj = malloc(sizeof *Vj * n * n);
        mk_sym_jacobi(a, n, Vj, wj);
        double dj = 0;
        for (int i = 0; i < n; i++) dj = fmax(dj, fabs(wj[i] - wv[i]));
        double wm = fmax(fabs(wv[0]), fabs(wv[n - 1]));
        CHECK(dj < 8 * n * 0x1p-52 * wm, "random %d x %d: values within 8 n eps max|value| of mk_sym_jacobi's (%.2f of that)", n, n, dj / (8 * n * 0x1p-52 * wm));
        /* only the upper triangle is read: NaN below it changes nothing */
        memcpy(a, A, sizeof *a * n * n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < i; j++) a[i * n + j] = NAN;
        double *V2 = malloc(sizeof *V2 * n * n), *w3 = malloc(sizeof *w3 * n);
        int s2 = mk_sym_eig(a, n, V2, w3);
        CHECK(s2 == st && !memcmp(w3, wv, sizeof *w3 * n) && !memcmp(V2, V, sizeof *V * n * n),
              "random %d x %d: NaN under the diagonal, the same bits", n, n);
        /* 2^900 and 2^-1000 times the matrix: values the same bits scaled */
        for (int e = 0; e < 2; e++) {
            int p = e ? -1000 : 900;
            for (int i = 0; i < n * n; i++) a[i] = ldexp(A[i], p);
            mk_sym_eig(a, n, V2, w3);
            int same = 1;
            for (int i = 0; i < n; i++) same &= w3[i] == ldexp(wv[i], p) || (p < 0 && fabs(w3[i] - ldexp(wv[i], p)) <= 0x1p-1074);
            CHECK(same && !memcmp(V2, V, sizeof *V * n * n), "random %d x %d times 2^%d: values scaled exactly, vectors the same bits", n, n, p);
        }
        free(A), free(a), free(V), free(wv), free(wn), free(wj), free(Vj), free(V2), free(w3);
    }

    /* tridiag(-1, 2, -1), n 50: 2 - 2 cos(k pi / 51) */
    {
        int n = 50;
        double *a = calloc(n * n, sizeof *a), *V = malloc(sizeof *V * n * n), *wv = malloc(sizeof *wv * n);
        for (int i = 0; i < n; i++) {
            a[i * n + i] = 2;
            if (i + 1 < n) a[i * n + i + 1] = a[(i + 1) * n + i] = -1;
        }
        int st = mk_sym_eig(a, n, V, wv);
        double dm = 0;
        for (int k = 0; k < n; k++) dm = fmax(dm, fabs(wv[k] - (2 - 2 * cos((k + 1) * T_PI / (n + 1)))));
        CHECK(st >= 0 && dm < 1e-14, "tridiag(-1, 2, -1) n 50: 2 - 2 cos(k pi / 51) within 1e-14 (%.2g)", dm);
        free(a), free(V), free(wv);
    }
    /* Wilkinson's W21+: its two largest values agree to 7e-14 */
    {
        int n = 21;
        double *a = calloc(n * n, sizeof *a), *V = malloc(sizeof *V * n * n), *wv = malloc(sizeof *wv * n), *A = malloc(sizeof *A * n * n);
        for (int i = 0; i < n; i++) {
            a[i * n + i] = fabs(10.0 - i);
            if (i + 1 < n) a[i * n + i + 1] = a[(i + 1) * n + i] = 1;
        }
        memcpy(A, a, sizeof *a * n * n);
        int st = mk_sym_eig(a, n, V, wv);
        double res, orth;
        quality(A, n, V, wv, &res, &orth);
        CHECK(st >= 0 && fabs(wv[20] - 10.746194182903393) < 1e-13 && fabs(wv[19] - 10.746194182903322) < 1e-13 && res < 4 && orth < 4,
              "W21+: 10.746194182903322 and ...393 within 1e-13 (got %.17g, %.17g), orthogonal (%.2f)", wv[19], wv[20], orth);
        free(a), free(V), free(wv), free(A);
    }
    /* repeated values: Q diag(1, 1, 1, 2, 2, 3) Q^T, Q random orthogonal (from mk_sym_jacobi of a random matrix) */
    {
        int n = 6;
        double R[36], Q[36], q[6], A[36], a[36], V[36], wv[6], dg[6] = {1, 1, 1, 2, 2, 3};
        rsym(R, n);
        mk_sym_jacobi(R, n, Q, q);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double s = 0;
                for (int k = 0; k < n; k++) s += Q[i * n + k] * dg[k] * Q[j * n + k];
                A[i * n + j] = s;
            }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < i; j++) A[i * n + j] = A[j * n + i]; /* exactly symmetric */
        memcpy(a, A, sizeof a);
        int st = mk_sym_eig(a, n, V, wv);
        double res, orth, dm = 0;
        quality(A, n, V, wv, &res, &orth);
        for (int i = 0; i < n; i++) dm = fmax(dm, fabs(wv[i] - dg[i]));
        CHECK(st >= 0 && dm < 1e-14 && res < 4 && orth < 4, "values 1, 1, 1, 2, 2, 3: within 1e-14 (%.2g), orthonormal vectors (%.2f, %.2f)", dm, res, orth);
    }
    /* a diagonal matrix: its entries, sorted, exactly */
    {
        double a[9] = {3, 0, 0, 0, -1, 0, 0, 0, 2}, V[9], wv[3];
        int st = mk_sym_eig(a, 3, V, wv);
        CHECK(st == 0 && wv[0] == -1 && wv[1] == 2 && wv[2] == 3 && fabs(V[1 * 3 + 0]) == 1 && fabs(V[2 * 3 + 1]) == 1 && fabs(V[0 * 3 + 2]) == 1,
              "diag(3, -1, 2): -1, 2, 3 exactly, unit vectors, 0 steps (%d)", st);
    }
    /* the zero matrix */
    {
        double a[16] = {0}, V[16], wv[4];
        CHECK(mk_sym_eig(a, 4, V, wv) == 0 && wv[0] == 0 && wv[3] == 0 && V[0] == 1 && V[15] == 1, "the 4 x 4 zero matrix: values 0, vectors I");
    }
    /* a reflector tail under 2^-1024 of the largest entry (1 / (x_0 - alpha) overflowed); a null
       space's rounding noise against a local deflation test (-1 after 30 steps), on an exact rank-30 Gram matrix */
    {
        double A[9] = {1, 0, 0x1p-1074, 0, 1, 0, 0x1p-1074, 0, 1}, a[9], V[9], wv[3], res, orth;
        memcpy(a, A, sizeof a);
        int st = mk_sym_eig(a, 3, V, wv);
        quality(A, 3, V, wv, &res, &orth);
        CHECK(st >= 0 && wv[0] == 1 && wv[1] == 1 && wv[2] == 1 && res < 4 && orth < 4, "I3 with a[0][2] = a[2][0] = 2^-1074: 1, 1, 1, orthonormal (ret %d)", st);
        int n = 60, rk = 30;
        double *G = malloc(sizeof *G * n * n), *g = malloc(sizeof *g * n * n), *V2 = malloc(sizeof *V2 * n * n), *w2 = malloc(sizeof *w2 * n), *B = malloc(sizeof *B * n * rk);
        unsigned long long s = 0x9E3779B97F4A7C15ULL;
        for (int i = 0; i < n * rk; i++) { s ^= s << 13, s ^= s >> 7, s ^= s << 17; B[i] = (double)(int)(s % 7) - 3; }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double q = 0;
                for (int c = 0; c < rk; c++) q += B[i * rk + c] * B[j * rk + c];
                G[i * n + j] = q;
            }
        memcpy(g, G, sizeof *g * n * n);
        st = mk_sym_eig(g, n, V2, w2);
        quality(G, n, V2, w2, &res, &orth);
        CHECK(st >= 0 && st <= 3 * n && res < 4 && orth < 4 && ascending(w2, n), "B B^T of rank 30, B 60 x 30 integers in [-3, 3]: residual %.2f, orthogonality %.2f, %d steps (at most 3n)", res, orth, st);
        free(G), free(g), free(V2), free(w2), free(B);
    }
    /* refusals */
    {
        double a[4] = {1, INFINITY, INFINITY, 1}, V[4], wv[2];
        CHECK(mk_sym_eig(a, 2, V, wv) == -1, "an infinite entry: refused (-1)");
        double b[4] = {NAN, 0, 0, 1};
        CHECK(mk_sym_eig(b, 2, V, wv) == -1, "a NaN on the diagonal: refused (-1)");
    }
    range_rows();
    return wrong;
}
