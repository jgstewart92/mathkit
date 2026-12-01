/* Complex dense systems. Residuals use long-double accumulation; the
   condition reference enumerates all columns of a Gauss-Jordan inverse. */
#include "../include/mk_zlin.h"
#include "t.h"

static double complex zpair(double x, double y)
{
    return x + (double complex)I * y;
}

static double complex sample(void)
{
    double r = t_rand();
    double s = t_rand();
    return zpair(r, s);
}

static double discrepancy(double complex a, double complex b)
{
    double error = cabs(a - b);
    return isfinite(error) ? error : HUGE_VAL;
}

static long double norm1_ref(const double complex *a, int m, int n)
{
    long double norm = 0.0L;
    for (int j = 0; j < n; ++j) {
        long double sum = 0.0L;
        for (int i = 0; i < m; ++i) sum += cabsl((long double complex)a[i * n + j]);
        if (!isfinite(sum)) return HUGE_VALL;
        norm = fmaxl(norm, sum);
    }
    return norm;
}

static void products(const double complex *a, int n, const double complex *x, int cols,
                     double complex *b, int adjoint)
{
    for (int i = 0; i < n; ++i) {
        for (int c = 0; c < cols; ++c) {
            long double complex sum = 0.0L;
            for (int j = 0; j < n; ++j) {
                double complex v = adjoint ? conj(a[j * n + i]) : a[i * n + j];
                sum += (long double complex)v * (long double complex)x[j * cols + c];
            }
            b[i * cols + c] = (double complex)sum;
        }
    }
}

static void helpers(void)
{
    double complex a[6] = {zpair(3,4), 1, zpair(0,2), 5, 2, 0};
    double err = fabs(mk_zmat_norm1(a, 3, 2) - 9.0);
    if (mk_zmat_norm1(NULL, 0, 2) != 0.0 || !isnan(mk_zmat_norm1(NULL, 2, 1))) err = HUGE_VAL;
    CHECK(err == 0.0, "induced matrix one-norm error %.9g <= 0", err);
    double complex u[] = {zpair(1,2), zpair(3,-1)}, v[] = {zpair(4,1), zpair(-2,3)};
    err = discrepancy(mk_zdotc(u, v, 2), zpair(-3,0));
    if (mk_zdotc(NULL, NULL, 0) != 0.0 || !isnan(creal(mk_zdotc(NULL, NULL, 1)))) err = HUGE_VAL;
    CHECK(err == 0.0, "conjugate dot-product error %.9g <= 0", err);
    err = 0.0;
    for (int k = -900; k <= 900; k += 900) {
        double complex w[] = {zpair(scalbn(3.0,k),scalbn(4.0,k)), scalbn(12.0,k)};
        err = fmax(err, fabs(scalbn(mk_znorm2(w, 2), -k) - 13.0));
    }
    if (mk_znorm2(NULL, 0) != 0.0 || !isnan(mk_znorm2(NULL, -1))) err = HUGE_VAL;
    CHECK(err <= 4 * DBL_EPSILON * 13, "scaled vector two-norm error %.9g <= %.9g", err, 52 * DBL_EPSILON);
    double complex base[] = {zpair(2,1),zpair(-1,2),zpair(1,-1)}, h[3], beta;
    for (int i = 0; i < 3; ++i) h[i] = base[i] * DBL_TRUE_MIN;
    double tau = mk_zlin_reflect_(h, 3, 1, mk_znorm2(h, 3), &beta);
    double complex inner = 0.0;
    for (int i = 0; i < 3; ++i) inner += conj(h[i]) * base[i];
    err = fmax(cabs(base[1] - h[1] * (tau * inner)), cabs(base[2] - h[2] * (tau * inner)));
    double complex top = base[0] - h[0] * (tau * inner);
    if (discrepancy(beta / DBL_TRUE_MIN, top) > 1.0 || h[0] != 1.0) err = HUGE_VAL;
    CHECK(err <= 24 * DBL_EPSILON, "subnormal Householder tail in input quanta %.9g <= %.9g", err, 24 * DBL_EPSILON);
}

static void small_lu(void)
{
    double complex a[] = {0, zpair(1,2), 3, zpair(1,1), 0, zpair(2,-1), zpair(4,-3), zpair(-1,1), 0};
    double complex lu[9], permuted[9], b[6];
    const double complex x[] = {1, zpair(0,2), zpair(2,-1), zpair(1,-2), -1, zpair(-1,3)};
    int piv[3];
    memcpy(lu, a, sizeof a);
    memcpy(permuted, a, sizeof a);
    int status = mk_zlu(lu, 3, piv);
    double err = status || piv[0] != 2 ? HUGE_VAL : 0.0;
    if (!status) {
        for (int k = 0; k < 3; ++k) for (int j = 0; j < 3; ++j) {
            double complex t = permuted[k * 3 + j];
            permuted[k * 3 + j] = permuted[piv[k] * 3 + j];
            permuted[piv[k] * 3 + j] = t;
        }
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
            double complex prod = 0.0;
            for (int k = 0; k <= i && k <= j; ++k)
                prod += (i == k ? 1.0 : lu[i * 3 + k]) * lu[k * 3 + j];
            err = fmax(err, discrepancy(prod, permuted[i * 3 + j]));
        }
    }
    double complex bad = (double)NAN, singular = 0.0;
    int p;
    if (mk_zlu(&bad, 1, &p) != -1 || mk_zlu(&singular, 1, &p) != -1 ||
        mk_zlu(NULL, 0, NULL) || mk_zlu(NULL, INT_MAX, NULL) != -1) err = HUGE_VAL;
    CHECK(err <= 32 * DBL_EPSILON, "pivoted PA=LU maximum entry error %.9g <= %.9g", err, 32 * DBL_EPSILON);
    for (int adj = 0; adj <= 1; ++adj) {
        products(a, 3, x, 2, b, adj);
        int failed = status;
        if (!failed) failed = adj ? mk_zlu_solveh(lu, 3, piv, b, 2) : mk_zlu_solve(lu, 3, piv, b, 2);
        err = failed ? HUGE_VAL : 0.0;
        if (!failed) for (int i = 0; i < 6; ++i) err = fmax(err, discrepancy(x[i], b[i]));
        if (mk_zlu_solve(NULL, 3, NULL, NULL, 0) || mk_zlu_solve(NULL, -1, NULL, NULL, 0) != -1) err = HUGE_VAL;
        if (adj) {
            CHECK(err <= 32 * DBL_EPSILON, "two adjoint right-hand sides error %.9g <= %.9g", err, 32 * DBL_EPSILON);
        } else {
            CHECK(err <= 32 * DBL_EPSILON, "two direct right-hand sides error %.9g <= %.9g", err, 32 * DBL_EPSILON);
        }
    }
    double complex inverse[9], identity[9];
    err = status || mk_zlu_inv(lu, 3, piv, inverse) ? HUGE_VAL : 0.0;
    if (isfinite(err)) {
        products(a, 3, inverse, 3, identity, 0);
        for (int i = 0; i < 9; ++i) err = fmax(err, discrepancy(identity[i], i % 4 == 0));
    }
    CHECK(err <= 32 * DBL_EPSILON, "inverse A*X-I maximum entry %.9g <= %.9g", err, 32 * DBL_EPSILON);
    double complex a2[] = {0, zpair(1,2), zpair(3,-1), 4};
    double complex det = -a2[1] * a2[2];
    err = mk_zlu(a2, 2, piv) ? HUGE_VAL : discrepancy(mk_zlu_det(a2, 2, piv), det);
    double complex diag[16] = {0};
    int pi4[] = {0, 1, 2, 3};
    diag[0] = zpair(0x1p900,0x1p900);
    diag[5] = 0x1p900;
    diag[10] = diag[15] = 0x1p-900;
    err = fmax(err, discrepancy(mk_zlu_det(diag, 4, pi4), zpair(1,1)));
    if (mk_zlu_det(NULL, 0, NULL) != 1.0) err = HUGE_VAL;
    CHECK(err == 0.0, "determinant swap sign and scaled product error %.9g <= 0", err);
}

enum { max_order = 400, cond_order = 16 };
static double complex original[max_order * max_order], factors[max_order * max_order];

static double backward(int n, int family)
{
    const double complex phase[] = {1, (double complex)I, -1, -(double complex)I};
    double complex x[max_order * 2], b[max_order * 2], saved[max_order * 2];
    int piv[max_order];
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        double complex a;
        if (family == 2) {
            a = phase[(i + 3 * j) % 4] / (double)(i + j + 1);
        } else {
            a = sample();
            if (family == 1) a *= scalbn(1.0, -40 * i / (n - 1) - 40 * j / (n - 1));
        }
        original[i * n + j] = a;
    }
    for (int i = 0; i < n * 2; ++i) x[i] = sample();
    products(original, n, x, 2, b, 0);
    memcpy(saved, b, (size_t)n * 2 * sizeof *b);
    memcpy(factors, original, (size_t)n * (size_t)n * sizeof *factors);
    if (mk_zlu(factors, n, piv) || mk_zlu_solve(factors, n, piv, b, 2)) return HUGE_VAL;
    long double anorm = norm1_ref(original, n, n), worst = 0.0L;
    for (int c = 0; c < 2; ++c) {
        long double xn = 0.0L, rn = 0.0L;
        for (int i = 0; i < n; ++i) {
            long double complex residual = -(long double complex)saved[2 * i + c];
            for (int j = 0; j < n; ++j)
                residual += (long double complex)original[i * n + j] * (long double complex)b[2 * j + c];
            rn += cabsl(residual);
            xn += cabsl((long double complex)b[2 * i + c]);
        }
        long double error = rn / (anorm * xn);
        if (!isfinite(error)) return HUGE_VAL;
        worst = fmaxl(worst, error);
    }
    return (double)worst;
}

static void backward_sweep(void)
{
    const int sizes[] = {3, 17, 96, 400};
    const char *const families[] = {"random", "graded", "Hilbert-like"};
    for (int family = 0; family < 3; ++family) {
        double ratio = -1.0, error = 0.0, limit = 0.0, last = 0.0;
        int order = 0;
        for (int k = 0; k < 4; ++k) {
            int n = sizes[k];
            last = backward(n, family);
            double bound = 10.0 * n * DBL_EPSILON;
            if (last / bound > ratio) {
                ratio = last / bound;
                error = last;
                order = n;
                limit = bound;
            }
        }
        CHECK(ratio < 1.0, "%s backward error, limiting of 4 orders %.9g < %.9g (n=%d, n=400 eta %.9g)",
              families[family], error, limit, order, last);
    }
}

static long double true_condition(const double complex *a, int n)
{
    long double complex g[cond_order][2 * cond_order];
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        g[i][j] = (long double complex)a[i * n + j];
        g[i][n + j] = i == j;
    }
    for (int k = 0; k < n; ++k) {
        int p = k;
        for (int i = k + 1; i < n; ++i) if (cabsl(g[i][k]) > cabsl(g[p][k])) p = i;
        if (g[p][k] == 0.0L) return HUGE_VALL;
        for (int j = 0; j < 2 * n; ++j) {
            long double complex t = g[k][j];
            g[k][j] = g[p][j];
            g[p][j] = t;
        }
        long double complex d = g[k][k];
        for (int j = 0; j < 2 * n; ++j) g[k][j] /= d;
        for (int i = 0; i < n; ++i) if (i != k) {
            long double complex multiplier = g[i][k];
            for (int j = 0; j < 2 * n; ++j) g[i][j] -= multiplier * g[k][j];
        }
    }
    long double inverse = 0.0L;
    for (int j = 0; j < n; ++j) {
        long double sum = 0.0L;
        for (int i = 0; i < n; ++i) sum += cabsl(g[i][j + n]);
        inverse = fmaxl(sum, inverse);
    }
    return norm1_ref(a, n, n) * inverse;
}

static void condition_sweep(void)
{
    int piv[cond_order];
    double complex a[cond_order * cond_order], lu[cond_order * cond_order], work[cond_order];
    double worst = 1.0;
    int at = 0;
    t_state = 0xbad5eed47a6b82f1ULL;
    for (int trial = 0; trial < 200; ++trial) {
        int n = 2 + trial % (cond_order - 1);
        int family = trial % 4;
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
            double complex z = sample();
            if (family == 1) z *= scalbn(1.0, i - 2 * j);
            if (family == 2 && i == j) z += n;
            if (family == 3 && i == n - 1) z = a[(i - 1) * n + j] + 0.01 * z;
            a[i * n + j] = z;
        }
        memcpy(lu, a, (size_t)n * (size_t)n * sizeof *a);
        double norm = mk_zmat_norm1(a, n, n);
        long double truth = true_condition(a, n);
        double est = mk_zlu(lu, n, piv) ? (double)NAN : mk_zcond1(lu, n, piv, norm, work);
        double factor = est > 0.0 && isfinite(est) && isfinite(truth) ?
                        (double)fmaxl(truth / (long double)est, (long double)est / truth) : HUGE_VAL;
        if (factor > worst) { worst = factor; at = trial; }
    }
    CHECK(worst <= 3.0, "one-norm condition vs explicit inverse, 200 random matrices worst factor %.9g <= 3 (case %d)", worst, at);
}

static void condition_probes(void)
{
    int p[16];
    double complex work[16], diag[256] = {0};
    for (int i = 0; i < 16; ++i) diag[i * 16 + i] = i == 7 ? 0x1p-10 : 1.0;
    double err = mk_zlu(diag, 16, p) ? HUGE_VAL : fabs(mk_zcond1(diag, 16, p, 1.0, work) / 1024.0 - 1.0);
    double complex tiny = 0x1p-1050;
    if (mk_zlu(&tiny, 1, p) || mk_zcond1(&tiny, 1, p, 0x1p-1050, work) != 1.0 ||
        mk_zcond1(NULL, 0, NULL, 0.0, NULL) != 1.0 || !isnan(mk_zcond1(&tiny, 1, p, -1.0, work))) err = HUGE_VAL;
    CHECK(err <= 4 * DBL_EPSILON, "coordinate condition probe relative error %.9g <= %.9g", err, 4 * DBL_EPSILON);
    double u[] = {1, -1, 0, 0}, v[] = {0, 0, 1, -1};
    double complex a[16];
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j)
        a[4 * i + j] = (i == j) - 8.0 * u[i] * v[j];
    double w[4], sum = 0.0;
    for (int i = 0; i < 4; ++i) w[i] = (i % 2 ? -1.0 : 1.0) * (1.0 + (double)i / 3.0);
    for (int i = 0; i < 4; ++i) sum += fabs(w[i] + 8 * u[i] * (w[2] - w[3]));
    double expected = 17.0 * sum / 6.0;
    err = mk_zlu(a, 4, p) ? HUGE_VAL : fabs(mk_zcond1(a, 4, p, 17.0, work) / expected - 1.0);
    CHECK(err <= 8 * DBL_EPSILON, "alternating condition probe relative error %.9g <= %.9g", err, 8 * DBL_EPSILON);
}

static void cholesky(void)
{
    double complex l[9] = {2,0,0, zpair(1,1),3,0, zpair(0.5,-2),zpair(-1,0.75),1.5};
    double complex a[9] = {0}, fac[9], x[6] = {1,zpair(1,2),3,2,zpair(-2,-1),-1}, b[6];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k) a[3 * i + j] += l[3 * i + k] * conj(l[3 * j + k]);
    memcpy(fac, a, sizeof a);
    for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) fac[3 * i + j] = (double)NAN;
    int status = mk_zchol(fac, 3);
    double err = status ? HUGE_VAL : 0.0;
    for (int i = 0; i < 3 && !status; ++i) for (int j = 0; j < 3; ++j) {
        if (i >= j) err = fmax(err, discrepancy(fac[3 * i + j], l[3 * i + j]));
        else if (!isnan(creal(fac[3 * i + j]))) err = HUGE_VAL;
    }
    CHECK(err <= 12 * DBL_EPSILON, "Hermitian Cholesky lower-factor error %.9g <= %.9g", err, 12 * DBL_EPSILON);
    double complex negative = -1, nonreal = zpair(1,0.25), semidef[] = {1,1,1,1}, bad = (double)NAN;
    int missed = (mk_zchol(&negative, 1) != -1) + (mk_zchol(&nonreal, 1) != -1) +
                 (mk_zchol(semidef, 2) != -1) + (mk_zchol(&bad, 1) != -1) + (mk_zchol(NULL, 0) != 0);
    CHECK(missed == 0, "Cholesky definiteness and domain checks missed %d <= 0", missed);
    products(a, 3, x, 2, b, 0);
    err = status || mk_zchol_solve(fac, 3, b, 2) ? HUGE_VAL : 0.0;
    for (int i = 0; i < 6; ++i) err = fmax(err, discrepancy(x[i], b[i]));
    CHECK(err <= 32 * DBL_EPSILON, "Cholesky solve two right-hand sides error %.9g <= %.9g", err, 32 * DBL_EPSILON);
}

static void least_squares(void)
{
    const double complex truth[] = {zpair(1,-2), zpair(-0.25,1), zpair(2,1)};
    double complex a[] = {1,zpair(2,3),0, zpair(0,1),-2,4, 2,5,zpair(0,-1),
                          1,zpair(1,2),zpair(-1,1), 0,0,0};
    double complex scale = zpair(1,2), r = zpair(0.5,-0.25), b[5], x[4];
    int perm[4];
    for (int j = 0; j < 3; ++j) a[12 + j] = scale * a[9 + j];
    for (int i = 0; i < 5; ++i) {
        b[i] = 0.0;
        for (int j = 0; j < 3; ++j) b[i] += a[3 * i + j] * truth[j];
    }
    b[3] -= conj(scale) * r;
    b[4] += r;
    int rank = mk_zlstsq(a, 5, 3, b, x, perm, -1.0);
    double err = rank == 3 ? 0.0 : HUGE_VAL;
    for (int i = 0; i < 3; ++i) err = fmax(err, discrepancy(x[i], truth[i]));
    err = fmax(err, fabs(mk_znorm2(b + 3, 2) - sqrt(6.0) * cabs(r)));
    double complex single[] = {1,0}, separated[] = {0x1p-900,DBL_MAX};
    if (mk_zlstsq(single, 2, 1, separated, x, perm, 0.0) != 1 ||
        x[0] != 0x1p-900 || separated[1] != DBL_MAX) err = HUGE_VAL;
    CHECK(err <= 64 * DBL_EPSILON, "pivoted least squares fit and orthogonal residual error %.9g <= %.9g", err, 64 * DBL_EPSILON);
    double complex wide[] = {0,0,zpair(0,3),zpair(0,6), 0,zpair(5,-1),1,2};
    double complex target[] = {zpair(0,12),zpair(9,-1)};
    rank = mk_zlstsq(wide, 2, 4, target, x, perm, -1.0);
    err = rank == 2 ? 0.0 : HUGE_VAL;
    double complex basic[] = {0,1,0,2};
    for (int i = 0; i < 4; ++i) err = fmax(err, discrepancy(x[i], basic[i]));
    double complex tall[] = {0,0, 1,2, zpair(0,1),zpair(0,2)}, rhs[] = {0,6,zpair(0,6)};
    rank = mk_zlstsq(tall, 3, 2, rhs, x, perm, -1.0);
    if (rank != 1) err = HUGE_VAL;
    err = fmax(err, discrepancy(x[0], 0.0));
    err = fmax(err, discrepancy(x[1], 3.0));
    CHECK(err <= 24 * DBL_EPSILON, "wide and rank-deficient basic solution error %.9g <= %.9g", err, 24 * DBL_EPSILON);
    int failures = 0;
    double discarded = 0.0, full_residual = 0.0;
    for (int k = -1; k <= 1; ++k) {
        double q = scalbn(1.0, k - 20);
        double complex d[] = {1,0,0,q}, y[] = {1,q};
        rank = mk_zlstsq(d, 2, 2, y, x, perm, 0x1p-20);
        if (rank != (k <= 0 ? 1 : 2) || x[0] != 1.0 || x[1] != (k <= 0 ? 0.0 : 1.0)) ++failures;
        if (!k) discarded = cabs(y[1]);
        double complex df[] = {1,0,0,q}, yf[] = {1,q};
        if (mk_zlstsq(df, 2, 2, yf, x, perm, 0.0) != 2) ++failures;
        full_residual = fmax(full_residual, discrepancy(q * x[1], q));
    }
    double complex extreme[] = {DBL_MAX,0,0,0x1p-900}, be[] = {DBL_MAX,0x1p-900};
    if (mk_zlstsq(extreme, 2, 2, be, x, perm, 0.0) != 2 || x[0] != 1.0 || x[1] != 1.0) ++failures;
    double complex near[] = {0x1p900,0,0,0x1.4p-174}, bn[] = {0x1p900,0x1.4p-174};
    if (mk_zlstsq(near, 2, 2, bn, x, perm, DBL_TRUE_MIN) != 2 || x[1] != 1.0) ++failures;
    for (int k = -1; k <= 1; ++k) {
        double q = scalbn(2.0 * DBL_EPSILON, k);
        double complex d[] = {1,0,0,q}, y[] = {1,q};
        if (mk_zlstsq(d, 2, 2, y, x, perm, -1.0) != (k <= 0 ? 1 : 2)) ++failures;
    }
    if (discarded != 0x1p-20 || full_residual != 0.0 || mk_zlstsq(NULL, 0, 2, NULL, x, perm, -1.0) != 0 ||
        mk_zlstsq(NULL, 1, 2, NULL, x, perm, -1.0) != -1) ++failures;
    CHECK(failures == 0, "QR relative cutoff mismatches %d <= 0 (boundary residual %.9g, full-rank residual %.9g)",
          failures, discarded, full_residual);
}

int main(void)
{
    helpers();
    small_lu();
    backward_sweep();
    condition_sweep();
    condition_probes();
    cholesky();
    least_squares();
    return wrong;
}
