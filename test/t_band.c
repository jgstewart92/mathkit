/* mk_band: solves against mk_chol's on random SPD bands of every width, the partial factor's Schur complement against
   its dense form, the full width equal to a dense factor, bw 0 and n 0, and the refusals */
#include "../include/mk_band.h"
#include "../include/mk_linalg.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>

/* a random SPD band: off-diagonals in [-1, 1), the diagonal 2 bw + 1 + |noise| (diagonally dominant) */
static void rband(double *B, double *A, int n, int bw)
{
    memset(A, 0, sizeof *A * n * n);
    for (int c = 0; c < n; c++)
        for (int k = 0; k <= bw; k++) {
            double v = k == 0 ? 2 * bw + 1 + fabs(t_rand()) : t_rand();
            B[c * (bw + 1) + k] = c + k < n ? v : 0;
            if (c + k < n) A[(c + k) * n + c] = A[c * n + c + k] = v;
        }
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
/* f run in a child process: a crash or a sanitizer's stop there fails the row, not the test */
static int kid_ok_(int (*f)(void))
{
    fflush(NULL);
    const pid_t pid = fork();
    if (pid == 0) _Exit(f() ? 0 : 1);
    if (pid < 0) return 0;
    int s = 0;
    return waitpid(pid, &s, 0) == pid && WIFEXITED(s) && WEXITSTATUS(s) == 0;
}

static int band_stride(void)
{
    double B[2] = {4, 0}, b[2] = {4, 0};
    volatile int bw = INT_MAX, n = 1;
    if (mk_band_chol(B, n, bw, n) != 0 || B[0] != 2) return 0;
    mk_band_solve(B, n, bw, b);
    return b[0] == 1;
}
static void range_rows(void)
{
    CHECK(kid_ok_(band_stride), "one column of bandwidth INT_MAX factored and solved (4 x = 4: x 1), the column stride bw + 1 in size_t (an int's overflow shows under -fsanitize=undefined)");
}
int main(void)
{
    int cases[][2] = {{1, 0}, {5, 0}, {6, 1}, {7, 2}, {30, 3}, {64, 7}, {200, 10}, {9, 8}, {9, 20}};
    for (int t = 0; t < 9; t++) {
        int n = cases[t][0], bw = cases[t][1];
        double *B = malloc(sizeof *B * n * (bw + 1)), *A = malloc(sizeof *A * n * n), *b = malloc(sizeof *b * n), *x = malloc(sizeof *x * n), *y = malloc(sizeof *y * n);
        rband(B, A, n, bw);
        for (int i = 0; i < n; i++) b[i] = t_rand();
        memcpy(x, b, sizeof *x * n), memcpy(y, b, sizeof *y * n);
        int r = mk_band_chol(B, n, bw, n);
        mk_band_solve(B, n, bw, x);
        mk_chol(A, n);
        mk_chol_solve(A, n, y);
        double dm = 0, xm = 0;
        for (int i = 0; i < n; i++) dm = fmax(dm, fabs(x[i] - y[i])), xm = fmax(xm, fabs(y[i]));
        CHECK(r == 0 && dm <= 8 * (bw + 1) * 0x1p-52 * xm, "n %d, bw %d: x within 8 (bw + 1) eps max|x| of mk_chol's (%.2g of max|x|)", n, bw, dm / xm);
        /* the factor itself against the dense one, entry by entry */
        double lm = 0;
        for (int c = 0; c < n; c++)
            for (int k = 0; k <= bw && c + k < n; k++) lm = fmax(lm, fabs(B[c * (bw + 1) + k] - A[(c + k) * n + c]));
        CHECK(lm <= 8 * (bw + 1) * 0x1p-52 * sqrt(2 * bw + 2), "n %d, bw %d: L within rounding of mk_chol's L (%.2g)", n, bw, lm);
        free(B), free(A), free(b), free(x), free(y);
    }
    /* partial: factor 40 of 50 columns, bw 6; the trailing 10 x 10 must be A22 - A21 A11^-1 A12, and solving it densely
       then back-substituting must give A's solution */
    {
        int n = 50, bw = 6, ns = 40, nt = n - ns;
        double *B = malloc(sizeof *B * n * (bw + 1)), *A = malloc(sizeof *A * n * n), *A0 = malloc(sizeof *A0 * n * n);
        rband(B, A, n, bw);
        memcpy(A0, A, sizeof *A * n * n);
        int r = mk_band_chol(B, n, bw, ns);
        /* dense Schur complement: S = A22 - A21 A11^-1 A12, column by column through mk_chol on A11 */
        double *A11 = malloc(sizeof *A11 * ns * ns), S[100], col[40];
        for (int i = 0; i < ns; i++) for (int j = 0; j < ns; j++) A11[i * ns + j] = A[i * n + j];
        mk_chol(A11, ns);
        for (int j = 0; j < nt; j++) {
            for (int i = 0; i < ns; i++) col[i] = A[i * n + ns + j];
            mk_chol_solve(A11, ns, col);
            for (int i = 0; i < nt; i++) {
                double s = A[(ns + i) * n + ns + j];
                for (int q = 0; q < ns; q++) s -= A[(ns + i) * n + q] * col[q];
                S[i * nt + j] = s;
            }
        }
        double sm = 0;
        for (int c = 0; c < nt; c++)
            for (int k = 0; k <= bw && c + k < nt; k++) sm = fmax(sm, fabs(B[(ns + c) * (bw + 1) + k] - S[(c + k) * nt + c]));
        CHECK(r == 0 && sm < 1e-13, "partial factor of 40 of 50 columns (bw 6): the trailing block is the Schur complement (%.2g)", sm);
        double x[50], y[50], Sd[100];
        for (int i = 0; i < n; i++) y[i] = x[i] = t_rand();
        mk_band_fwd(B, n, bw, ns, x);
        for (int i = 0; i < nt; i++) for (int j = 0; j < nt; j++) /* the Schur block, full, from the band (lower) */
            Sd[i * nt + j] = i >= j ? (i - j <= bw ? B[(ns + j) * (bw + 1) + i - j] : 0) : (j - i <= bw ? B[(ns + i) * (bw + 1) + j - i] : 0);
        mk_chol(Sd, nt);
        mk_chol_solve(Sd, nt, x + ns);
        mk_band_back(B, n, bw, ns, x);
        mk_chol(A0, n);
        mk_chol_solve(A0, n, y);
        double dm = 0;
        for (int i = 0; i < n; i++) dm = fmax(dm, fabs(x[i] - y[i]));
        CHECK(dm < 1e-14, "partial: forward, the Schur solve, back gives A's solution (%.2g)", dm);
        free(B), free(A), free(A0), free(A11);
    }
    /* bw 0: x = b / a exactly for a power-of-two diagonal; n 0 */
    {
        double B[3] = {4, 16, 0.25}, x[3] = {1, 2, 3};
        CHECK(mk_band_chol(B, 3, 0, 3) == 0 && (mk_band_solve(B, 3, 0, x), x[0] == 0.25 && x[1] == 0.125 && x[2] == 12), "bw 0, diag(4, 16, 0.25): x = b / a exactly");
        CHECK(mk_band_chol(B, 0, 2, 0) == 0, "n 0: returns 0");
    }
    /* refusals */
    {
        double B[6] = {1, 2, 1, 0, 1, 0}; /* [[1, 2], [2, 1]]: indefinite, its second pivot -3 */
        CHECK(mk_band_chol(B, 3, 1, 3) == -1, "an indefinite band: refused (-1)");
        double C[4] = {INFINITY, 0, 1, 0};
        CHECK(mk_band_chol(C, 2, 1, 2) == -1, "an infinite pivot: refused (-1)");
        double D[4] = {1, NAN, 1, 0};
        CHECK(mk_band_chol(D, 2, 1, 2) == -1, "a NaN below the diagonal: refused at the next pivot (-1)");
        double E[2] = {1, 1};
        CHECK(mk_band_chol(E, 2, 0, 3) == -1 && mk_band_chol(E, 2, -1, 2) == -1 && mk_band_chol(E, -1, 0, 0) == -1, "nstop past n, bw -1, n -1: refused");
    }
    range_rows();
    return wrong;
}
