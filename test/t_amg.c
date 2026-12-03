/* mk_amg.h: the aggregates of a chain (counted by hand) and of an anisotropic grid (each in one row); the tentative
   prolongator's columns orthonormal and reproducing B; the coarse operator against R A P formed column by column here,
   and R = P^T; the V-cycle symmetric; CG with it on 2-D Poisson at three sizes (iterations nearly flat) and 3-D Poisson;
   an elastic beam of tetrahedra with its rigid-body modes against its translations alone; a Neumann problem's shifted
   coarse factor and a high-contrast chain's unshifted one; strength from another matrix; GMRES and BiCGSTAB with it;
   any scale of A; refusals. */
#include "../include/mk_amg.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>

/* a k x k grid, 5 points: coupling ax along x, ay along y, the diagonal their sum (Dirichlet), or a Neumann problem
   (each diagonal the sum of its row's couplings, so the constants are its null space) */
static void grid2(mk_csr *A, int k, double ax, double ay, int neumann)
{
    const int n = k * k;
    int *ri = malloc(sizeof(int) * 10 * (size_t)n), *ci = ri + 5 * (size_t)n;
    double *v = malloc(sizeof(double) * 5 * (size_t)n);
    long z = 0;
    for (int j = 0; j < k; j++)
        for (int i = 0; i < k; i++) {
            const int r = j * k + i;
            double d = neumann ? 0 : 2 * (ax + ay);
            if (i > 0) ri[z] = r, ci[z] = r - 1, v[z++] = -ax, d += neumann ? ax : 0;
            if (i < k - 1) ri[z] = r, ci[z] = r + 1, v[z++] = -ax, d += neumann ? ax : 0;
            if (j > 0) ri[z] = r, ci[z] = r - k, v[z++] = -ay, d += neumann ? ay : 0;
            if (j < k - 1) ri[z] = r, ci[z] = r + k, v[z++] = -ay, d += neumann ? ay : 0;
            ri[z] = r, ci[z] = r, v[z++] = d;
        }
    mk_csr_from_triplets(A, n, z, ri, ci, v);
    free(ri), free(v);
}
static void grid3(mk_csr *A, int m)
{
    const int n = m * m * m;
    int *ri = malloc(sizeof(int) * 14 * (size_t)n), *ci = ri + 7 * (size_t)n;
    double *v = malloc(sizeof(double) * 7 * (size_t)n);
    long z = 0;
    for (int c = 0; c < m; c++)
        for (int b = 0; b < m; b++)
            for (int a = 0; a < m; a++) {
                const int r = (c * m + b) * m + a, nb[6][3] = {{a - 1, b, c}, {a + 1, b, c}, {a, b - 1, c}, {a, b + 1, c}, {a, b, c - 1}, {a, b, c + 1}};
                ri[z] = r, ci[z] = r, v[z++] = 6;
                for (int e = 0; e < 6; e++) {
                    if (nb[e][0] < 0 || nb[e][1] < 0 || nb[e][2] < 0 || nb[e][0] >= m || nb[e][1] >= m || nb[e][2] >= m) continue;
                    ri[z] = r, ci[z] = (nb[e][2] * m + nb[e][1]) * m + nb[e][0], v[z++] = -1;
                }
            }
    mk_csr_from_triplets(A, n, z, ri, ci, v);
    free(ri), free(v);
}
/* an elastic beam of nx x ny x nz unit cubes, each 6 tetrahedra (Kuhn), linear elements, Lame lambda and mu; the nodes at
   x = 0 held when clamp. K over the free nodes (3 unknowns each, x y z), their coordinates in X */
static int beam(mk_csr *K, int nx, int ny, int nz, double lam, double mu, int clamp, double **X)
{
    const int px = nx + 1, py = ny + 1, pz = nz + 1, nn = px * py * pz;
    int *id = malloc(sizeof(int) * nn), nf = 0;
    for (int c = 0; c < pz; c++)
        for (int b = 0; b < py; b++)
            for (int a = 0; a < px; a++) id[(c * py + b) * px + a] = clamp && a == 0 ? -1 : nf++;
    *X = malloc(sizeof(double) * 3 * nf);
    for (int c = 0; c < pz; c++)
        for (int b = 0; b < py; b++)
            for (int a = 0; a < px; a++) {
                const int q = id[(c * py + b) * px + a];
                if (q >= 0) (*X)[3 * q] = a, (*X)[3 * q + 1] = b, (*X)[3 * q + 2] = c;
            }
    const long cap = (long)nx * ny * nz * 6 * 144;
    int *ri = malloc(sizeof(int) * cap), *ci = malloc(sizeof(int) * cap);
    double *v = malloc(sizeof(double) * cap);
    long z = 0;
    static const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    for (int c = 0; c < nz; c++)
        for (int b = 0; b < ny; b++)
            for (int a = 0; a < nx; a++)
                for (int t = 0; t < 6; t++) {
                    int p[4][3], node[4];
                    p[0][0] = a, p[0][1] = b, p[0][2] = c;
                    for (int s = 1; s < 4; s++) {
                        memcpy(p[s], p[s - 1], sizeof p[s]);
                        p[s][perm[t][s - 1]]++;
                    }
                    for (int s = 0; s < 4; s++) node[s] = id[(p[s][2] * py + p[s][1]) * px + p[s][0]];
                    double M[9], Mi[9];
                    for (int r = 0; r < 3; r++)
                        for (int s = 0; s < 3; s++) M[3 * r + s] = p[s + 1][r] - p[0][r]; /* columns: edges */
                    const double det = M[0] * (M[4] * M[8] - M[5] * M[7]) - M[1] * (M[3] * M[8] - M[5] * M[6]) + M[2] * (M[3] * M[7] - M[4] * M[6]);
                    Mi[0] = (M[4] * M[8] - M[5] * M[7]) / det, Mi[1] = (M[2] * M[7] - M[1] * M[8]) / det, Mi[2] = (M[1] * M[5] - M[2] * M[4]) / det;
                    Mi[3] = (M[5] * M[6] - M[3] * M[8]) / det, Mi[4] = (M[0] * M[8] - M[2] * M[6]) / det, Mi[5] = (M[2] * M[3] - M[0] * M[5]) / det;
                    Mi[6] = (M[3] * M[7] - M[4] * M[6]) / det, Mi[7] = (M[1] * M[6] - M[0] * M[7]) / det, Mi[8] = (M[0] * M[4] - M[1] * M[3]) / det;
                    double g[4][3]; /* grad N_s: rows of M^-1 for s = 1..3, and minus their sum */
                    for (int s = 0; s < 3; s++)
                        for (int r = 0; r < 3; r++) g[s + 1][r] = Mi[3 * s + r];
                    for (int r = 0; r < 3; r++) g[0][r] = -(g[1][r] + g[2][r] + g[3][r]);
                    const double V = fabs(det) / 6;
                    for (int s = 0; s < 4; s++)
                        for (int u = 0; u < 4; u++) {
                            if (node[s] < 0 || node[u] < 0) continue;
                            const double gg = g[s][0] * g[u][0] + g[s][1] * g[u][1] + g[s][2] * g[u][2];
                            for (int i = 0; i < 3; i++)
                                for (int j = 0; j < 3; j++)
                                    ri[z] = 3 * node[s] + i, ci[z] = 3 * node[u] + j, v[z++] = V * (lam * g[s][i] * g[u][j] + mu * g[s][j] * g[u][i] + (i == j ? mu * gg : 0));
                        }
                }
    const int r = mk_csr_from_triplets(K, 3 * nf, z, ri, ci, v);
    free(id), free(ri), free(ci), free(v);
    return r ? -1 : nf;
}
/* the 6 rigid-body modes at the nodes X (centred, scaled by the rms radius), n rows of 6 */
static double *rigid(const double *X, int nf)
{
    double c[3] = {0, 0, 0}, s = 0, *B = malloc(sizeof(double) * 18 * nf);
    for (int k = 0; k < nf; k++)
        for (int a = 0; a < 3; a++) c[a] += X[3 * k + a] / nf;
    for (int k = 0; k < nf; k++)
        for (int a = 0; a < 3; a++) s += (X[3 * k + a] - c[a]) * (X[3 * k + a] - c[a]) / nf;
    s = 1 / sqrt(s);
    for (int k = 0; k < nf; k++) {
        const double y[3] = {(X[3 * k] - c[0]) * s, (X[3 * k + 1] - c[1]) * s, (X[3 * k + 2] - c[2]) * s};
        for (int a = 0; a < 3; a++) {
            double *b = B + (size_t)(3 * k + a) * 6;
            for (int t = 0; t < 3; t++) b[t] = a == t;
            b[3] = a == 0 ? 0 : a == 1 ? -y[2] : y[1];
            b[4] = a == 0 ? y[2] : a == 1 ? 0 : -y[0];
            b[5] = a == 0 ? -y[1] : a == 1 ? y[0] : 0;
        }
    }
    return B;
}
static double entry(const mk_csr *A, int i, int j)
{
    for (int e = A->rowptr[i]; e < A->rowptr[i + 1]; e++)
        if (A->col[e] == j) return A->val[e];
    return 0;
}
/* at most 200 iterations (the rows below need 128 at most; a broken cycle stops there) */
static int cgamg(const mk_csr *A, mk_amg *G, const double *b, double *x, int *it)
{
    double rr;
    memset(x, 0, sizeof(double) * A->n);
    return mk_cg_pc(A, b, x, mk_amg_pc, G, 1e-10, 200, it, &rr);
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    int rp[] = {0, 2, 5, 7}, col[] = {0, 1, 0, 1, 2, 1, 2}, dp[] = {0, 1, 2, 3}, dn[] = {0, 1, 2};
    double val[] = {2, -1, -1, 2, -1, -1, 2};
    mk_csr A = {3, rp, col, val}, S = {0}, U = {0};
    const double huge[] = {DBL_MAX, DBL_MAX, DBL_MAX};
    mk_amg_opts opts = mk_amg_defaults();
    opts.coarse = 1, opts.max_levels = 2;
    mk_amg out;
    int rc = mk_amg_build(&out, &A, NULL, 0, NULL, 1, huge, &opts);
    CHECK(rc == -1 && out.nl == 0, "unrepresentable coarse basis coefficient for a finite constant column of DBL_MAX: rc %d, %d levels (-1, empty)", rc, out.nl);
    mk_amg_free(&out);
    int ok = mk_amg_strength_(&A, 3, dp, dn, 0.25, &S) == 0;
    for (int i = 0; i < 7; ++i) val[i] *= 0x1p-1060;
    ok &= mk_amg_strength_(&A, 3, dp, dn, 0.25, &U) == 0;
    ok &= S.rowptr && U.rowptr && S.rowptr[3] == U.rowptr[3];
    if (ok) ok &= !memcmp(S.rowptr, U.rowptr, sizeof(int) * 4) && !memcmp(S.col, U.col, sizeof(int) * (size_t)S.rowptr[3]);
    CHECK(ok, "the strength graph of a 3-point Laplacian and of it times 2^-1060: the same %d and %d links", S.rowptr ? S.rowptr[3] : -1, U.rowptr ? U.rowptr[3] : -1);
    mk_csr_free(&S), mk_csr_free(&U);
    const double scales[] = {0x1p600, 0x1p-600, 1};
    ok = 1;
    for (int i = 0; i < 3; ++i) {
        const int tdp[] = {0, 1, 2}, agg[] = {0, 0};
        const double B[] = {scales[i], scales[i]};
        mk_csr T = {0};
        int nc = 0, *cp = NULL;
        double *Bc = NULL;
        const int r = mk_amg_tent_(2, 2, tdp, agg, 1, B, 1, &T, &nc, &Bc, &cp);
        const double v0 = r == 0 && nc == 1 ? T.val[0] * Bc[0] / scales[i] : NAN, v1 = r == 0 && nc == 1 ? T.val[1] * Bc[0] / scales[i] : NAN;
        ok &= r == 0 && nc == 1 && fabs(v0 - 1) < 8 * DBL_EPSILON && fabs(v1 - 1) < 8 * DBL_EPSILON;
        mk_csr_free(&T), free(Bc), free(cp);
    }
    CHECK(ok, "the tentative prolongator of a near-null column (s, s) at s 2^600, 2^-600 and 1: T Bc gives it back within 8 eps");
    int arp[] = {0, 2, 5, 7}, acol[] = {0, 1, 0, 1, 2, 1, 2};
    double aval[] = {2, -1, -1, 2, -1, -1, 2}, B3[] = {0x1p600, 0x1p600, 0x1p600};
    mk_csr A3 = {3, arp, acol, aval};
    mk_amg G;
    mk_amg_opts o = mk_amg_defaults();
    o.coarse = 1, o.max_levels = 2;
    int r = mk_amg_build(&G, &A3, NULL, 0, NULL, 1, B3, &o);
    CHECK(r == 0 && G.nl == 2 && G.L[0].nc == 1 && G.L[1].n == 1, "mk_amg_build with the near-null column 2^600 (1, 1, 1): %d, %d levels, %d coarse (0, 2, 1)", r, G.nl, G.L[0].nc);
    mk_amg_free(&G);
    for (int j = 0; j < 2; ++j) {
        B3[1] = j ? INFINITY : NAN;
        r = mk_amg_build(&G, &A3, NULL, 0, NULL, 1, B3, &o);
        CHECK(r == -1 && G.nl == 0, "nonfinite near-null column: %s in B gives %d, %d levels (-1, empty)", j ? "infinity" : "NaN", r, G.nl);
        mk_amg_free(&G);
    }
    int drp[] = {0, 1, 2}, dcol[] = {0, 1};
    double dval[] = {1, -0.002};
    mk_csr D = {2, drp, dcol, dval};
    mk_amg H = {0};
    r = mk_amg_dense_(&H, &D);
    CHECK(r == 0 && H.ch && fabs(H.shift - 0.01) < 1e-17, "the coarse factor of diag(1, -0.002) takes the last shift, 1e-2: %d, shift %.17g", r, H.shift);
    mk_amg_free(&H);
    int lrp[] = {0, 2, 4}, lcol[] = {0, 1, 0, 1};
    double lval[] = {-1, -1, -1, -1}, dinv[2], v[2], w[2];
    mk_csr L = {2, lrp, lcol, lval};
    mk_ch_dinv_blk_(&L, dinv, 0, 2);
    const double lm = mk_cheb_lmax_(&L, dinv, 4, v, w);
    CHECK(lm == 1, "the smoother's largest-value estimate with no positive diagonal: the fallback 1 (%.17g)", lm);
    int nrp[] = {0, 2, 4}, ncol[] = {0, 1, 0, 1};
    double nval[] = {2, NAN, -1, 2};
    mk_csr N = {2, nrp, ncol, nval};
    mk_amg_opts no = mk_amg_defaults();
    no.coarse = 1;
    r = mk_amg_build(&G, &N, NULL, 0, NULL, 1, NULL, &no);
    CHECK(r == -1 && G.nl == 0, "mk_amg_build on a matrix holding a NaN: %d (-1), no levels", r);
    mk_amg_free(&G);
}
int main(void)
{
    /* ---- aggregates ---- */
    {
        mk_csr A, L;
        int tr[27], tc[27], tz = 0;
        double tv[27];
        for (int i = 0; i < 9; i++) {
            tr[tz] = i, tc[tz] = i, tv[tz++] = 2;
            if (i) tr[tz] = i, tc[tz] = i - 1, tv[tz++] = -1;
            if (i < 8) tr[tz] = i, tc[tz] = i + 1, tv[tz++] = -1;
        }
        mk_csr_from_triplets(&L, 9, tz, tr, tc, tv);
        int dp[10], dn[9], agg[9];
        for (int i = 0; i <= 9; i++) dp[i] = i;
        for (int i = 0; i < 9; i++) dn[i] = i;
        const int na = mk_amg_aggregate_(&L, 9, dp, dn, 0, 1, agg);
        static const int want[9] = {0, 0, 1, 1, 1, 2, 2, 2, 2};
        CHECK(na == 3 && !memcmp(agg, want, sizeof want), "a chain of 9: aggregates {0 1} {2 3 4} {5 6 7 8} (got %d: %d %d %d %d %d %d %d %d %d)", na, agg[0], agg[1], agg[2],
              agg[3], agg[4], agg[5], agg[6], agg[7], agg[8]);
        mk_csr_free(&L);
        /* a coupling dropped as weak in one row (an exact zero) and met again by the next: the next row keeps it */
        int zr[] = {0, 0, 0, 1, 1, 1, 2, 2}, zc[] = {0, 1, 2, 0, 1, 2, 1, 2};
        double zv[] = {2, -1, 0, -1, 2, -1, -1, 2};
        mk_csr Z, SZ;
        mk_csr_from_triplets(&Z, 3, 8, zr, zc, zv);
        const int sr = mk_amg_strength_(&Z, 3, dp, dn, 0, &SZ);
        CHECK(!sr && SZ.rowptr[1] == 1 && SZ.rowptr[2] - SZ.rowptr[1] == 2 && SZ.col[1] == 0 && SZ.col[2] == 2 && SZ.val[1] == 1 && SZ.val[2] == 1,
              "strength: an exact zero dropped from node 0's row, node 1's row keeps both its neighbours (%d of 2)", sr ? -1 : SZ.rowptr[2] - SZ.rowptr[1]);
        mk_csr_free(&Z), mk_csr_free(&SZ);
        /* strong along x only (ay 1e-3, theta 0.1): every aggregate in one grid row */
        const int k = 30, n = k * k;
        grid2(&A, k, 1, 1e-3, 0);
        int *dpp = malloc(sizeof(int) * (n + 1)), *dnn = malloc(sizeof(int) * n), *ag = malloc(sizeof(int) * n), *row = malloc(sizeof(int) * n);
        for (int i = 0; i <= n; i++) dpp[i] = i;
        for (int i = 0; i < n; i++) dnn[i] = i;
        const int nb = mk_amg_aggregate_(&A, n, dpp, dnn, 0.1, 1, ag);
        for (int i = 0; i < nb; i++) row[i] = -1;
        int one = 1;
        for (int i = 0; i < n; i++) {
            if (row[ag[i]] < 0) row[ag[i]] = i / k;
            one &= row[ag[i]] == i / k;
        }
        CHECK(nb > 0 && one && nb >= n / 4, "a 30 x 30 grid strong along x (theta 0.1): %d aggregates, each in one row: %s", nb, one ? "yes" : "NO");
        free(dpp), free(dnn), free(ag), free(row), mk_csr_free(&A);
    }
    /* ---- the beam: tentative prolongator, the hierarchy, CG ---- */
    double *X;
    mk_csr K;
    const int nf = beam(&K, 32, 6, 6, 1.0, 0.5, 1, &X), n = 3 * nf;
    if (nf < 1) { CHECK(0, "the beam's mesh built"); return wrong; } /* also tells gcc -O3 nf is positive */
    double *B = rigid(X, nf), *b = malloc(sizeof(double) * n), *x = malloc(sizeof(double) * n), *w = malloc(sizeof(double) * n);
    int *dp = malloc(sizeof(int) * (nf + 1)), *dn = malloc(sizeof(int) * n);
    for (int i = 0; i <= nf; i++) dp[i] = 3 * i;
    for (int i = 0; i < n; i++) dn[i] = i / 3;
    {
        /* the test's own assembly: an unclamped beam's K annihilates the 6 rigid modes */
        double *Xu;
        mk_csr Ku;
        const int nu = beam(&Ku, 4, 2, 2, 1.0, 0.5, 0, &Xu);
        double *Bu = rigid(Xu, nu), *col = malloc(sizeof(double) * 3 * nu), *kc = malloc(sizeof(double) * 3 * nu), worst = 0, kmax = 0;
        for (int t = 0; t < 6; t++) {
            for (int i = 0; i < 3 * nu; i++) col[i] = Bu[(size_t)i * 6 + t];
            mk_csr_matvec(&Ku, col, kc);
            for (int i = 0; i < 3 * nu; i++) worst = fmax(worst, fabs(kc[i]));
        }
        for (int e = 0; e < Ku.rowptr[3 * nu]; e++) kmax = fmax(kmax, fabs(Ku.val[e]));
        CHECK(worst <= 1e-13 * kmax, "the test's elastic stiffness: K times each rigid-body mode within %.1e of its largest entry", worst / kmax);
        free(Xu), free(Bu), free(col), free(kc), mk_csr_free(&Ku);
    }
    {
        int *agg = malloc(sizeof(int) * nf);
        const int na = mk_amg_aggregate_(&K, nf, dp, dn, 0, 1, agg);
        mk_csr T;
        int nc, *cp;
        double *Bc;
        const int r = mk_amg_tent_(n, nf, dp, agg, na, B, 6, &T, &nc, &Bc, &cp);
        double orth = 0, rep = 0;
        for (int a = 0; a < na && !r; a++) /* each aggregate's columns: T^T T = I on them */
            for (int c1 = cp[a]; c1 < cp[a + 1]; c1++)
                for (int c2 = cp[a]; c2 < cp[a + 1]; c2++) {
                    double s = 0;
                    for (int i = 0; i < n; i++) s += entry(&T, i, c1) * entry(&T, i, c2);
                    orth = fmax(orth, fabs(s - (c1 == c2)));
                }
        for (int i = 0; i < n && !r; i++) /* T Bc = B */
            for (int t = 0; t < 6; t++) {
                double s = 0;
                for (int e = T.rowptr[i]; e < T.rowptr[i + 1]; e++) s += T.val[e] * Bc[(size_t)T.col[e] * 6 + t];
                rep = fmax(rep, fabs(s - B[(size_t)i * 6 + t]));
            }
        CHECK(!r && nc == 6 * na && orth < 1e-13 && rep < 1e-13, "the beam's tentative prolongator: %d aggregates, %d columns, T^T T = I within %.1e, T Bc = B within %.1e", na, nc,
              orth, rep);
        free(agg), free(Bc), free(cp), mk_csr_free(&T);
    }
    for (int i = 0; i < nf; i++) b[3 * i] = 0, b[3 * i + 1] = 0, b[3 * i + 2] = -1e-3; /* its weight, down */
    mk_amg G6, G3;
    int it6 = -1, it3 = -1;
    double *B3 = malloc(sizeof(double) * 3 * n);
    for (int i = 0; i < n; i++)
        for (int t = 0; t < 3; t++) B3[(size_t)i * 3 + t] = B[(size_t)i * 6 + t];
    const int g6 = mk_amg_build(&G6, &K, NULL, nf, dp, 6, B, NULL), g3 = mk_amg_build(&G3, &K, NULL, nf, dp, 3, B3, NULL);
    const int c6 = cgamg(&K, &G6, b, x, &it6), c3 = cgamg(&K, &G3, b, w, &it3);
    double dx = 0, xm = 0;
    for (int i = 0; i < n; i++) dx = fmax(dx, fabs(x[i] - w[i])), xm = fmax(xm, fabs(x[i]));
    CHECK(!g6 && !g3 && !c6 && !c3 && G6.nl >= 2 && it6 < it3 && it6 <= 40 && dx <= 1e-7 * xm,
          "the clamped beam (%d unknowns, 3 a node): CG with the V-cycle, %d levels, %d iterations with the 6 rigid-body modes, %d with the 3 translations; answers %.1e apart",
          n, G6.nl, it6, it3, dx / xm);
    {
        /* the V-cycle is symmetric: u . M v = v . M u */
        double *u = malloc(sizeof(double) * n), *v = malloc(sizeof(double) * n), *mu = malloc(sizeof(double) * n), *mv = malloc(sizeof(double) * n), a = 0, c = 0, s = 0;
        for (int i = 0; i < n; i++) u[i] = sin(0.37 * i + 0.1), v[i] = cos(1.3 * i * i);
        mk_amg_pc(&G6, u, mu), mk_amg_pc(&G6, v, mv);
        for (int i = 0; i < n; i++) a += u[i] * mv[i], c += v[i] * mu[i], s += fabs(u[i] * mv[i]);
        CHECK(fabs(a - c) <= 1e-12 * s && a * c > 0, "  its V-cycle is symmetric: u . M v %.12e, v . M u %.12e", a, c);
        free(u), free(v), free(mu), free(mv);
    }
    mk_amg_free(&G3);
    {
        /* every unknown its own node and only the constants: it still converges, more slowly */
        mk_amg Gs;
        int its = -1;
        const int gs = mk_amg_build(&Gs, &K, NULL, 0, NULL, 1, NULL, NULL), cs = cgamg(&K, &Gs, b, w, &its);
        CHECK(!gs && !cs && its > it6, "  the beam as scalar unknowns with the constants alone: %d iterations", its);
        mk_amg_free(&Gs);
    }
    mk_amg_free(&G6), mk_csr_free(&K), free(B), free(B3), free(X), free(b), free(x), free(w), free(dp), free(dn);

    /* ---- Poisson ---- */
    {
        int its[3];
        double err = 0;
        static const int ks[3] = {64, 128, 256};
        int ok = 1;
        for (int q = 0; q < 3; q++) {
            mk_csr A;
            grid2(&A, ks[q], 1, 1, 0);
            const int m = A.n;
            double *xt = malloc(sizeof(double) * m), *bb = malloc(sizeof(double) * m), *xx = malloc(sizeof(double) * m);
            for (int i = 0; i < m; i++) xt[i] = sin(3.0 * (i % ks[q]) / ks[q]) * cos(2.0 * (i / ks[q]) / ks[q]);
            mk_csr_matvec(&A, xt, bb);
            mk_amg G;
            ok &= !mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, NULL) && !cgamg(&A, &G, bb, xx, &its[q]);
            for (int i = 0; i < m; i++) err = fmax(err, fabs(xx[i] - xt[i]));
            if (q == 0) {
                /* the coarse operator against R A P formed column by column here, and R = P^T */
                const mk_amg_level *L = G.L;
                const int nc = L->nc;
                double *e = calloc(nc, sizeof(double)), *pe = malloc(sizeof(double) * m), *ape = malloc(sizeof(double) * m), *col = malloc(sizeof(double) * nc), dif = 0, amax = 0;
                for (int j = 0; j < nc; j++) {
                    e[j] = 1;
                    mk_csr_matvec(&L->P, e, pe), mk_csr_matvec(&A, pe, ape), mk_csr_matvec(&L->R, ape, col);
                    e[j] = 0;
                    for (int i = 0; i < nc; i++) dif = fmax(dif, fabs(col[i] - entry(&G.L[1].A, i, j))), amax = fmax(amax, fabs(col[i]));
                }
                int rt = L->R.n == nc && L->P.n == m && L->R.rowptr[nc] == L->P.rowptr[m];
                for (int i = 0; i < m && rt; i++)
                    for (int e2 = L->P.rowptr[i]; e2 < L->P.rowptr[i + 1]; e2++) rt &= entry(&L->R, L->P.col[e2], i) == L->P.val[e2];
                int sorted = 1;
                for (int l = 0; l < G.nl; l++) {
                    const mk_csr *M = l ? &G.L[l].A : &A;
                    for (int i = 0; i < M->n; i++)
                        for (int e2 = M->rowptr[i] + 1; e2 < M->rowptr[i + 1]; e2++) sorted &= M->col[e2] > M->col[e2 - 1];
                }
                CHECK(dif <= 1e-12 * amax && rt && sorted && G.nl >= 2, "Poisson 64 x 64: level 1 (%d unknowns) is R A P within %.1e of its largest, R = P^T exactly, every level's columns sorted",
                      nc, dif / amax);
                free(e), free(pe), free(ape), free(col);
            }
            mk_amg_free(&G), mk_csr_free(&A), free(xt), free(bb), free(xx);
        }
        CHECK(ok && its[0] <= 25 && its[1] <= 25 && its[2] <= 25 && its[2] <= its[0] + 8 && err < 1e-7,
              "2-D Poisson, CG with the V-cycle: %d, %d and %d iterations at 64^2, 128^2 and 256^2; the known solution within %.1e", its[0], its[1], its[2], err);
    }
    {
        mk_csr A;
        grid3(&A, 24);
        const int m = A.n;
        double *bb = malloc(sizeof(double) * m), *xx = malloc(sizeof(double) * m);
        for (int i = 0; i < m; i++) bb[i] = 1 + 0.5 * sin(0.01 * i);
        mk_amg G;
        int it = -1;
        const int ok = !mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, NULL) && !cgamg(&A, &G, bb, xx, &it);
        CHECK(ok && it <= 20, "3-D Poisson 24^3: CG with the V-cycle, %d levels, %d iterations", G.nl, it);
        /* BiCGSTAB with it */
        double rr;
        int itb = -1;
        memset(xx, 0, sizeof(double) * m);
        const int rb = mk_bicgstab_pc(&A, bb, xx, mk_amg_pc, &G, 1e-10, 500, &itb, &rr);
        CHECK(rb == 0 && itb <= 15 && rr <= 1e-10, "  mk_bicgstab_pc with it: %d iterations, relres %.1e", itb, rr);
        mk_amg_free(&G), mk_csr_free(&A), free(bb), free(xx);
    }
    {
        /* held unknowns kept as identity rows (the edge of a 64 x 64 grid, 252 nodes, decoupled): they are in no aggregate,
           so level 1 is the 62 x 62 interior's own */
        const int k = 64, m = k * k;
        int *ri = malloc(sizeof(int) * 10 * m), *ci = ri + 5 * m;
        double *v = malloc(sizeof(double) * 5 * m);
        long z = 0;
        for (int j = 0; j < k; j++)
            for (int i = 0; i < k; i++) {
                const int r = j * k + i, edge = i == 0 || j == 0 || i == k - 1 || j == k - 1;
                ri[z] = r, ci[z] = r, v[z++] = edge ? 1 : 4;
                if (edge) continue;
                const int nb4[4] = {r - 1, r + 1, r - k, r + k};
                for (int e = 0; e < 4; e++) {
                    const int c = nb4[e], ce = c % k == 0 || c / k == 0 || c % k == k - 1 || c / k == k - 1;
                    if (!ce) ri[z] = r, ci[z] = c, v[z++] = -1;
                }
            }
        mk_csr A, I;
        mk_csr_from_triplets(&A, m, z, ri, ci, v);
        free(ri), free(v);
        grid2(&I, k - 2, 1, 1, 0);
        mk_amg G, GI;
        const int a = mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, NULL), ai = mk_amg_build(&GI, &I, NULL, 0, NULL, 1, NULL, NULL);
        double *bb = malloc(sizeof(double) * m), *xx = malloc(sizeof(double) * m);
        for (int i = 0; i < m; i++) bb[i] = 1;
        int it = -1;
        const int c = a ? -1 : cgamg(&A, &G, bb, xx, &it);
        CHECK(!a && !ai && G.nl >= 2 && G.L[1].n == GI.L[1].n && c == 0 && it <= 20,
              "a 64 x 64 grid with its 252 edge nodes held as identity rows: level 1 %d unknowns, the 62 x 62 interior's %d; CG %d iterations", a ? -1 : G.L[1].n,
              ai ? -1 : GI.L[1].n, it);
        mk_amg_free(&G), mk_amg_free(&GI), mk_csr_free(&A), mk_csr_free(&I), free(bb), free(xx);
    }
    {
        /* a piece the rest does not reach (a 3-node chain beside a 128 x 128 grid): one aggregate on the first level, a node
           with no neighbour on the second, kept there so the coarse solve reaches it */
        const int k = 128, m = k * k + 3;
        int *ri = malloc(sizeof(int) * 10 * m), *ci = ri + 5 * m;
        double *v = malloc(sizeof(double) * 5 * m);
        long z = 0;
        for (int j = 0; j < k; j++)
            for (int i = 0; i < k; i++) {
                const int r = j * k + i;
                ri[z] = r, ci[z] = r, v[z++] = 4;
                if (i > 0) ri[z] = r, ci[z] = r - 1, v[z++] = -1;
                if (i < k - 1) ri[z] = r, ci[z] = r + 1, v[z++] = -1;
                if (j > 0) ri[z] = r, ci[z] = r - k, v[z++] = -1;
                if (j < k - 1) ri[z] = r, ci[z] = r + k, v[z++] = -1;
            }
        for (int q = 0; q < 3; q++) {
            const int r = k * k + q;
            ri[z] = r, ci[z] = r, v[z++] = 2.5;
            if (q > 0) ri[z] = r, ci[z] = r - 1, v[z++] = -1;
            if (q < 2) ri[z] = r, ci[z] = r + 1, v[z++] = -1;
        }
        mk_csr A, A0;
        mk_csr_from_triplets(&A, m, z, ri, ci, v);
        free(ri), free(v);
        grid2(&A0, k, 1, 1, 0);
        mk_amg G, G0;
        const int a = mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, NULL), a0 = mk_amg_build(&G0, &A0, NULL, 0, NULL, 1, NULL, NULL);
        double *bb = malloc(sizeof(double) * m), *xx = malloc(sizeof(double) * m);
        for (int i = 0; i < m; i++) bb[i] = 1;
        int it = -1;
        const int c = a ? -1 : cgamg(&A, &G, bb, xx, &it);
        CHECK(!a && !a0 && G.nl >= 3 && G.nl == G0.nl && G.L[1].n == G0.L[1].n + 1 && G.L[2].n == G0.L[2].n + 1 && c == 0,
              "a 3-node piece beside a 128 x 128 grid: levels 1 and 2 %d and %d unknowns, the grid's alone %d and %d; CG %d iterations", a ? -1 : G.L[1].n, a ? -1 : G.L[2].n,
              a0 ? -1 : G0.L[1].n, a0 ? -1 : G0.L[2].n, it);
        mk_amg_free(&G), mk_amg_free(&G0), mk_csr_free(&A), mk_csr_free(&A0), free(bb), free(xx);
    }
    {
        /* a Neumann problem: singular (the constants), its coarsest factored with the first shift; a mean-free b solves */
        mk_csr A;
        grid2(&A, 64, 1, 1, 1);
        const int m = A.n;
        double *bb = malloc(sizeof(double) * m), *xx = malloc(sizeof(double) * m), mean = 0;
        for (int i = 0; i < m; i++) bb[i] = sin(0.1 * i) + cos(0.05 * (i % 64)), mean += bb[i] / m;
        for (int i = 0; i < m; i++) bb[i] -= mean;
        mk_amg G;
        int it = -1;
        const int ok = !mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, NULL);
        const int c = cgamg(&A, &G, bb, xx, &it);
        CHECK(ok && G.ch && G.shift == 1e-6 && !G.piv && c == 0 && it <= 30, "a 64 x 64 Neumann problem: its coarsest (%d unknowns) Cholesky with shift %g; CG %d iterations (rc %d)",
              G.L[G.nl - 1].n, G.shift, it, c);
        mk_amg_free(&G), mk_csr_free(&A), free(bb), free(xx);
    }
    {
        /* a high-contrast chain: 400 unknowns held at both ends, the springs falling from 1 to 1e-8 along it; one level,
           its Cholesky unshifted (the least pivot about 5e-9 of the largest diagonal entry, over the floor), so CG takes
           one iteration (A + 1e-6 max(diag A) I took 308) */
        const int m = 400;
        int *ri = malloc(sizeof(int) * 6 * m), *ci = ri + 3 * m;
        double *v = malloc(sizeof(double) * 3 * m), *s = malloc(sizeof(double) * (m + 1));
        for (int i = 0; i <= m; i++) s[i] = pow(1e-8, (double)i / m);
        long z = 0;
        for (int i = 0; i < m; i++) {
            if (i > 0) ri[z] = i, ci[z] = i - 1, v[z++] = -s[i];
            if (i < m - 1) ri[z] = i, ci[z] = i + 1, v[z++] = -s[i + 1];
            ri[z] = i, ci[z] = i, v[z++] = s[i] + s[i + 1];
        }
        mk_csr A;
        mk_csr_from_triplets(&A, m, z, ri, ci, v);
        free(ri), free(v), free(s);
        double *bb = malloc(sizeof(double) * m), *xx = malloc(sizeof(double) * m);
        for (int i = 0; i < m; i++) bb[i] = 1 + sin(0.37 * i);
        mk_amg G;
        int it = -1;
        const int ok = !mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, NULL);
        const int c = cgamg(&A, &G, bb, xx, &it);
        CHECK(ok && G.nl == 1 && G.ch && !G.piv && G.shift == 0 && c == 0 && it <= 2, "a chain of 400, springs 1 to 1e-8: one level, its Cholesky with shift %g; CG %d iterations (rc %d)", G.shift,
              it, c);
        mk_amg_free(&G), mk_csr_free(&A), free(bb), free(xx);
    }
    {
        /* strength from another matrix: S strong along y only, A isotropic: aggregates are short columns, so many more */
        mk_csr A, S;
        grid2(&A, 64, 1, 1, 0), grid2(&S, 64, 1e-3, 1, 0);
        mk_amg Ga, Gs;
        mk_amg_opts o = mk_amg_defaults();
        o.theta = 0.1;
        const int a = mk_amg_build(&Ga, &A, NULL, 0, NULL, 1, NULL, &o), s = mk_amg_build(&Gs, &A, &S, 0, NULL, 1, NULL, &o);
        CHECK(!a && !s && 2 * Gs.L[0].nc > 3 * Ga.L[0].nc, "strength from S (strong along y) in A's place: %d coarse unknowns, %d from A", Gs.L[0].nc, Ga.L[0].nc);
        mk_amg_free(&Ga), mk_amg_free(&Gs), mk_csr_free(&S), mk_csr_free(&A);
        /* a level of at most `coarse` unknowns (more than the default's): one level, its factor exact */
        grid2(&A, 40, 1, 1, 0);
        o = mk_amg_defaults(), o.coarse = 5000;
        double *bb = malloc(sizeof(double) * A.n), *xx = malloc(sizeof(double) * A.n);
        for (int i = 0; i < A.n; i++) bb[i] = 1;
        int it = -1;
        const int one = !mk_amg_build(&Ga, &A, NULL, 0, NULL, 1, NULL, &o) && Ga.nl == 1 && Ga.ch && !cgamg(&A, &Ga, bb, xx, &it);
        CHECK(one && it <= 3, "1600 unknowns with coarse 5000: one level, factored; CG %d iterations", it);
        mk_amg_free(&Ga), free(bb), free(xx), mk_csr_free(&A);
    }
    {
        /* GMRES with it on mild convection-diffusion (nonsymmetric): the coarsest by LU */
        const int k = 128, m = k * k;
        int *ri = malloc(sizeof(int) * 10 * m), *ci = ri + 5 * m;
        double *v = malloc(sizeof(double) * 5 * m), c = 0.3;
        long z = 0;
        for (int j = 0; j < k; j++)
            for (int i = 0; i < k; i++) {
                const int r = j * k + i;
                ri[z] = r, ci[z] = r, v[z++] = 4 + 2 * c;
                if (i > 0) ri[z] = r, ci[z] = r - 1, v[z++] = -1 - c;
                if (i < k - 1) ri[z] = r, ci[z] = r + 1, v[z++] = -1;
                if (j > 0) ri[z] = r, ci[z] = r - k, v[z++] = -1 - c;
                if (j < k - 1) ri[z] = r, ci[z] = r + k, v[z++] = -1;
            }
        mk_csr A;
        mk_csr_from_triplets(&A, m, z, ri, ci, v);
        free(ri), free(v);
        double *bb = malloc(sizeof(double) * m), *xx = calloc(m, sizeof(double));
        for (int i = 0; i < m; i++) bb[i] = 1 + sin(0.01 * i);
        mk_amg G;
        const int ok = !mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, NULL);
        mk_gmres_opts o = mk_gmres_defaults();
        o.rtol = 1e-10;
        mk_gmres_report rp;
        const int r = mk_gmres_op(m, mk_gm_mv_, &(mk_gm_csr_){&A, {0}}, mk_amg_pc, &G, bb, xx, &o, NULL, &rp);
        CHECK(ok && G.piv && r == 0 && rp.iters <= 40, "convection-diffusion 128^2 (c 0.3): the coarsest by LU; GMRES with the V-cycle %d iterations", rp.iters);
        mk_amg_free(&G), mk_csr_free(&A), free(bb), free(xx);
    }
    {
        /* any scale of A, theta 0: a 64 x 64 grid times 2^600 and 2^-600 (squares past the range of double) has the
           levels of the grid itself */
        mk_csr A1, Ab, As;
        grid2(&A1, 64, 1, 1, 0), grid2(&Ab, 64, 1, 1, 0), grid2(&As, 64, 1, 1, 0);
        for (int e = 0; e < A1.rowptr[A1.n]; e++) Ab.val[e] = ldexp(Ab.val[e], 600), As.val[e] = ldexp(As.val[e], -600);
        mk_amg G1, Gb, Gs;
        const int ok = !mk_amg_build(&G1, &A1, NULL, 0, NULL, 1, NULL, NULL) && !mk_amg_build(&Gb, &Ab, NULL, 0, NULL, 1, NULL, NULL) &&
                       !mk_amg_build(&Gs, &As, NULL, 0, NULL, 1, NULL, NULL);
        CHECK(ok && G1.nl >= 2 && Gb.nl == G1.nl && Gs.nl == G1.nl && Gb.L[0].nc == G1.L[0].nc && Gs.L[0].nc == G1.L[0].nc,
              "a 64 x 64 grid times 2^600 and 2^-600: %d and %d levels, first coarse level %d and %d unknowns; the grid's own %d, %d", ok ? Gb.nl : -1,
              ok ? Gs.nl : -1, ok ? Gb.L[0].nc : -1, ok ? Gs.L[0].nc : -1, ok ? G1.nl : -1, ok ? G1.L[0].nc : -1);
        mk_amg_free(&G1), mk_amg_free(&Gb), mk_amg_free(&Gs), mk_csr_free(&A1), mk_csr_free(&Ab), mk_csr_free(&As);
    }
    {
        /* refusals */
        mk_csr A;
        grid2(&A, 40, 1, 1, 0);
        mk_amg G;
        mk_amg_opts o;
        int dpb[3] = {0, 2, 1600}, r = 0;
        double Bz[1600];
        for (int i = 0; i < 1600; i++) Bz[i] = 1;
        r += mk_amg_build(&G, NULL, NULL, 0, NULL, 1, NULL, NULL) == -1;
        mk_csr S;
        grid2(&S, 10, 1, 1, 0);
        r += mk_amg_build(&G, &A, &S, 0, NULL, 1, NULL, NULL) == -1;
        mk_csr_free(&S);
        dpb[0] = 1, r += mk_amg_build(&G, &A, NULL, 2, dpb, 1, Bz, NULL) == -1;
        dpb[0] = 0, dpb[2] = 1599, r += mk_amg_build(&G, &A, NULL, 2, dpb, 1, Bz, NULL) == -1;
        int dpd[4] = {0, 900, 800, 1600};
        r += mk_amg_build(&G, &A, NULL, 3, dpd, 1, Bz, NULL) == -1;
        r += mk_amg_build(&G, &A, NULL, 0, NULL, 0, Bz, NULL) == -1;
        r += mk_amg_build(&G, &A, NULL, 0, NULL, MK_AMG_MAXNB + 1, Bz, NULL) == -1;
        o = mk_amg_defaults(), o.theta = -1, r += mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, &o) == -1;
        o = mk_amg_defaults(), o.stall = 0, r += mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, &o) == -1;
        o = mk_amg_defaults(), o.coarse = 0, r += mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, &o) == -1;
        o = mk_amg_defaults(), o.max_levels = MK_AMG_MAXLEV + 1, r += mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, &o) == -1;
        o = mk_amg_defaults(), o.cheb.deg = 0, r += mk_amg_build(&G, &A, NULL, 0, NULL, 1, NULL, &o) == -1;
        double z1[1600], z2[1600];
        r += mk_amg_pc(&G, z1, z2) == -1; /* empty after the refusals */
        CHECK(r == 13, "refused: no matrix, S of another size, dp[0] not 0, dp's end not n, dp falling, nb 0, nb past MK_AMG_MAXNB, theta < 0, stall 0, coarse 0, levels past "
                       "MK_AMG_MAXLEV, degree 0; a V-cycle on an empty hierarchy (%d of 13)",
              r);
        mk_amg_free(&G), mk_csr_free(&A);
    }
    range_rows();
    return wrong;
}
