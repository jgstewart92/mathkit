/* mk_corr.h: covariance and Pearson's r against long-double two-pass sums, offsets of 1e8 and 1e12, and scaling by
   2^600; ranks and Spearman's rho with ties; the least-squares line on hand-worked data, with weights, and the p-column
   form against (X^T X)^-1 in long double; Theil-Sen against every slope sorted, with outliers and Sen's interval; the
   weighted Welford sums against mk_welford and repeated data; histogram bins against their edges; every refusal. */
#include "../include/mk_corr.h"
#include "t.h"
#include <float.h>
#include <stdint.h>
#include <string.h>

static long double ref_cov(const double *x, const double *y, long n, long double *sxx, long double *syy)
{
    long double mx = 0, my = 0, a = 0, b = 0, c = 0;
    for (long i = 0; i < n; i++) mx += x[i], my += y[i];
    mx /= n, my /= n;
    for (long i = 0; i < n; i++) a += (x[i] - mx) * (y[i] - my), b += (x[i] - mx) * (x[i] - mx), c += (y[i] - my) * (y[i] - my);
    if (sxx) *sxx = b;
    if (syy) *syy = c;
    return a;
}
static int cmpd(const void *p, const void *q) { double a = *(const double *)p, b = *(const double *)q; return (a > b) - (a < b); }
static int same_bits(double a, double b) { return memcmp(&a, &b, sizeof a) == 0; }

int main(void)
{
    enum { N = 2000 };
    static double x[N], y[N], w[N], z[N];
    /* Pearson and covariance against long double */
    for (int i = 0; i < N; i++) x[i] = t_rand() * 3 + 1, y[i] = 0.7 * x[i] + t_rand();
    long double sxx, syy, sxy = ref_cov(x, y, N, &sxx, &syy);
    double r = mk_pearson(x, y, N), c = mk_cov(x, y, N), rr = (double)(sxy / sqrtl(sxx * syy)), cr = (double)(sxy / (N - 1));
    CHECK(fabs(r - rr) < 4e-16 && fabs(c - cr) < 4e-16 * fabs(cr), "Pearson's r and the covariance of 2000 pairs: %.17g and %.17g against long double %.17g and %.17g", r, c, rr, cr);
    for (int i = 0; i < 50; i++) z[i] = 3 * x[i] - 7, w[i] = -0.5 * x[i] + 2;
    CHECK(mk_pearson(x, z, 50) == 1 && mk_pearson(x, w, 50) == -1, "an exact line: r 1, and -1 falling (%.17g, %.17g)", mk_pearson(x, z, 50), mk_pearson(x, w, 50));
    for (int i = 0; i < 50; i++) z[i] = 4.25;
    CHECK(isnan(mk_pearson(x, z, 50)) && isnan(mk_pearson(z, x, 50)) && mk_cov(x, z, 50) == 0, "a constant series: r NaN either way round, covariance 0");
    {
        int nc = 0;
        for (int n = 2; n <= N; n += 7) {
            for (int i = 0; i < n; i++) z[i] = 0.1 + 0.6 * n / N;
            mk_linefit lf = {0};
            nc += !isnan(mk_pearson(z, y, n)) || !isnan(mk_pearson(y, z, n)) || mk_cov(z, y, n) != 0 || mk_ols_line(z, y, NULL, n, &lf) != -1;
        }
        CHECK(nc == 0, "constants that are not sums of powers of two (0.1 + 0.6 n / 2000, n 2 to 2000): r NaN, covariance 0, the line refused (%d not)", nc);
    }
    double one = 1, nanv = NAN;
    CHECK(isnan(mk_pearson(x, y, 1)) && isnan(mk_cov(x, y, 1)) && isnan(mk_pearson(x, NULL, 5)) && isnan(mk_cov(NULL, y, 5)) && isnan(mk_pearson(&one, &nanv, 1)), "refusals: n 1, NULL arrays: NaN");
    memcpy(z, y, sizeof z), z[17] = NAN;
    double zi = z[17];
    z[17] = INFINITY;
    CHECK(isnan(zi) && isnan(mk_pearson(x, z, N)) && isnan(mk_cov(x, z, N)), "an infinite or NaN value: NaN");
    z[17] = NAN;
    CHECK(isnan(mk_pearson(x, z, N)), "a NaN value: NaN");
    /* a large offset: x = 1e8 + u, u in 1/1024 steps, y = 2 x + v; the reference from the offsets taken off exactly */
    {
        static double xo[N], yo[N], xs[N], ys[N];
        for (int i = 0; i < N; i++) {
            const double u = floor((t_rand() + 1) * 512) / 1024, v = floor(t_rand() * 256) / 1024;
            xo[i] = 1e8 + u, yo[i] = 2e8 + 2 * u + v, xs[i] = u, ys[i] = 2 * u + v;
        }
        long double a, b, s = ref_cov(xs, ys, N, &a, &b);
        const double rref = (double)(s / sqrtl(a * b)), r8 = mk_pearson(xo, yo, N), c8 = mk_cov(xo, yo, N), cref = (double)(s / (N - 1));
        double sx = 0, sy = 0, sxx1 = 0, syy1 = 0, sxy1 = 0;
        for (int i = 0; i < N; i++) sx += xo[i], sy += yo[i], sxx1 += xo[i] * xo[i], syy1 += yo[i] * yo[i], sxy1 += xo[i] * yo[i];
        const double naive = (N * sxy1 - sx * sy) / sqrt((N * sxx1 - sx * sx) * (N * syy1 - sy * sy));
        CHECK(fabs(r8 - rref) < 1e-15 && fabs(c8 - cref) < 1e-14 * fabs(cref), "x = 1e8 + u, y = 2 x + v: r %.17g against %.17g (%.1e), covariance off by %.1e of itself", r8, rref, fabs(r8 - rref), fabs(c8 - cref) / fabs(cref));
        CHECK(!(fabs(naive - rref) < 1e-3), "the input is hard: the one-pass sums (n sxy - sx sy) give %.6g", naive);
    }
    /* scaling by a power of two changes no bit; at 2^600 and 2^-600 the squares would overflow and underflow */
    {
        static double xb[N], yb[N];
        for (int i = 0; i < N; i++) xb[i] = ldexp(x[i], 600), yb[i] = ldexp(y[i], -600);
        const double rb = mk_pearson(xb, yb, N), cb = mk_cov(xb, yb, N);
        CHECK(same_bits(rb, r) && same_bits(cb, ldexp(c, 0)), "x times 2^600 and y times 2^-600: r the same bits (%.17g), covariance %.17g (the same bits as unscaled: %d)", rb, cb, same_bits(cb, c));
        for (int i = 0; i < N; i++) xb[i] = ldexp(x[i], 1000), yb[i] = ldexp(y[i], 1000);
        const double cc = mk_cov(xb, yb, N);
        CHECK(same_bits(mk_pearson(xb, yb, N), r) && isinf(cc), "both times 2^1000: r the same bits, the covariance past the largest double: %g", cc);
    }
    /* ranks and Spearman */
    {
        double a[4] = {1, 2, 2, 3}, b[4] = {1, 3, 2, 4}, ra[4] = {0, 0, 0, 0};
        int ok = !mk_rank(a, 4, ra);
        CHECK(ok && ra[0] == 1 && ra[1] == 2.5 && ra[2] == 2.5 && ra[3] == 4, "ranks of 1 2 2 3: 1 2.5 2.5 4 (%g %g %g %g)", ra[0], ra[1], ra[2], ra[3]);
        const double rho = mk_spearman(a, b, 4);
        CHECK(fabs(rho - sqrt(0.9)) < 2e-16, "Spearman of 1 2 2 3 and 1 3 2 4: sqrt(0.9) = 0.9486832980505138 (%.17g)", rho);
        double c0[6] = {-0.0, 0.0, -INFINITY, INFINITY, 5, -0.0}, rc[6] = {0};
        ok = !mk_rank(c0, 6, rc);
        CHECK(ok && rc[0] == 3 && rc[1] == 3 && rc[5] == 3 && rc[2] == 1 && rc[3] == 6 && rc[4] == 5, "-0 and +0 tie (ranks 2..4: 3); infinities rank as values");
        int bad = 0;
        for (int rep = 0; rep < 50; rep++) {
            const int n = 20 + rep;
            double p[80], q[80];
            for (int i = 0; i < n; i++) p[i] = i, q[i] = i;
            for (int i = n - 1; i > 0; i--) { int j = (int)((t_rand() + 1) * 0.5 * (i + 1)); j = j > i ? i : j; double t = q[i]; q[i] = q[j], q[j] = t; }
            double d2 = 0;
            for (int i = 0; i < n; i++) d2 += (p[i] - q[i]) * (p[i] - q[i]);
            const double want = 1 - 6 * d2 / ((double)n * ((double)n * n - 1)), got = mk_spearman(p, q, n);
            if (!(fabs(got - want) < 1e-14)) bad++;
        }
        CHECK(bad == 0, "Spearman of 50 random permutations (n 20 to 69) against 1 - 6 sum d^2 / (n (n^2 - 1)): %d differ", bad);
        for (int i = 0; i < 50; i++) z[i] = exp(x[i]) - 1e6 * (i == 3);
        z[3] = exp(x[3]);
        CHECK(mk_spearman(x, z, 50) == 1 && mk_spearman(x, x, 50) == 1, "a monotone transform: rho exactly 1");
        double nn[3] = {1, NAN, 2};
        CHECK(mk_rank(nn, 3, ra) == -1 && isnan(mk_spearman(nn, a, 3)) && isnan(mk_spearman(a, b, 1)) && mk_rank(a, 0, ra) == -1, "refusals: a NaN, n 1 or 0");
    }
    /* the line: x -2..2, y = 3 + 2 x + noise orthogonal to 1 and x */
    {
        double lx[5] = {-2, -1, 0, 1, 2}, ln[5] = {1, -2, 2, -2, 1}, ly[5];
        for (int i = 0; i < 5; i++) ly[i] = 3 + 2 * lx[i] + ln[i];
        mk_linefit f = {0};
        int ok = !mk_ols_line(lx, ly, NULL, 5, &f);
        CHECK(ok && f.slope == 2 && f.intercept == 3 && f.sse == 14 && f.n == 5 && f.sw == 5 && f.sxx == 10, "the line through 5 points: slope %.17g, intercept %.17g, sse %.17g (2, 3, 14)", f.slope, f.intercept, f.sse);
        CHECK(ok && fabs(f.se_slope - sqrt(14.0 / 30)) < 1e-16 && fabs(f.se_intercept - sqrt(14.0 / 15)) < 2e-16 && fabs(f.r2 - 40.0 / 54) < 2e-16 && f.cov == 0,
              "its errors: se slope %.17g (sqrt(14/30)), se intercept %.17g (sqrt(14/15)), R^2 %.17g (40/54), covariance %g (0)", f.se_slope, f.se_intercept, f.r2, f.cov);
        double tx[5], ty[5];
        for (int i = 0; i < 5; i++) tx[i] = lx[i] + 1e12, ty[i] = ly[i];
        mk_linefit g = {0};
        ok = !mk_ols_line(tx, ty, NULL, 5, &g);
        CHECK(ok && g.slope == 2 && fabs(g.se_slope - sqrt(14.0 / 30)) < 1e-15 && g.sse == 14 && fabs(g.intercept - (3 - 2e12)) < 1e-3,
              "x moved by 1e12: slope %.17g, se %.17g, sse %.17g, intercept %.17g (3 - 2e12)", g.slope, g.se_slope, g.sse, g.intercept);
        const double cv = -1e12 * (14.0 / 3) / 10;
        CHECK(ok && fabs(g.se_intercept - sqrt(14.0 / 3 * (0.2 + 1e24 / 10))) < 1e-14 * g.se_intercept && fabs(g.cov - cv) < 1e-14 * fabs(cv), "and its intercept's error %.17g and covariance %.17g", g.se_intercept, g.cov);
        /* weights: whole numbers repeat a point; zero drops it, bit for bit */
        double wx[12], wy[12], ww[12] = {1, 3, 2, 1, 4, 1, 1, 2, 5, 1, 1, 2}, rx[40], ry[40];
        int m = 0;
        for (int i = 0; i < 12; i++) {
            wx[i] = i * 0.37 + 1, wy[i] = 2 - 0.8 * wx[i] + sin(3.0 * i);
            for (int k = 0; k < (int)ww[i]; k++) rx[m] = wx[i], ry[m++] = wy[i];
        }
        mk_linefit fw = {0}, fr = {0};
        ok = !mk_ols_line(wx, wy, ww, 12, &fw) && !mk_ols_line(rx, ry, NULL, m, &fr);
        CHECK(ok && fabs(fw.slope - fr.slope) < 1e-14 && fabs(fw.intercept - fr.intercept) < 1e-14 && fabs(fw.sse - fr.sse) < 1e-13 * fr.sse && fw.sw == m && fw.n == 12 && fabs(fw.r2 - fr.r2) < 1e-14,
              "weights 1 to 5 against the points repeated: slope %.17g and %.17g, sse %.17g and %.17g", fw.slope, fr.slope, fw.sse, fr.sse);
        CHECK(ok && fabs(fw.se_slope * sqrt(10.0 / (m - 2)) - fr.se_slope) < 1e-14, "the weighted errors take n 12, not the weights' sum (se ratio sqrt(%d/10))", m - 2);
        double w1[12], w0[12], dx[11], dy[11];
        for (int i = 0; i < 12; i++) w1[i] = 1, w0[i] = i == 5 ? 0 : ww[i];
        for (int i = 0, k = 0; i < 12; i++) if (i != 5) dx[k] = wx[i], dy[k] = wy[i], k++;
        double w0d[11];
        for (int i = 0, k = 0; i < 12; i++) if (i != 5) w0d[k++] = ww[i];
        mk_linefit f1 = {0}, f0 = {0}, fd = {0};
        ok = !mk_ols_line(wx, wy, w1, 12, &f1) && !mk_ols_line(wx, wy, NULL, 12, &fr) && !mk_ols_line(wx, wy, w0, 12, &f0) && !mk_ols_line(dx, dy, w0d, 11, &fd);
        CHECK(ok && !memcmp(&f1, &fr, sizeof f1) && same_bits(f0.slope, fd.slope) && same_bits(f0.se_slope, fd.se_slope) && same_bits(f0.sse, fd.sse) && f0.n == 11,
              "weights all 1 are no weights, and a zero weight drops its point, bit for bit");
        mk_linefit two = {0};
        ok = !mk_ols_line(lx, ly, NULL, 2, &two);
        CHECK(ok && fabs(two.slope - (ly[1] - ly[0])) < 1e-15 && isnan(two.se_slope) && isnan(two.se_intercept), "two points: the line through them, errors NaN");
        mk_linefit keep = f, h = f;
        double cx[4] = {2, 2, 2, 2}, nw[5] = {1, 1, -1, 1, 1}, zw[5] = {0, 0, 0, 0, 1}, nx[5] = {1, 2, NAN, 4, 5};
        int refused = mk_ols_line(lx, ly, NULL, 1, &h) == -1 && mk_ols_line(cx, ly, NULL, 4, &h) == -1 && mk_ols_line(lx, ly, nw, 5, &h) == -1 &&
                      mk_ols_line(lx, ly, zw, 5, &h) == -1 && mk_ols_line(nx, ly, NULL, 5, &h) == -1 && mk_ols_line(lx, NULL, NULL, 5, &h) == -1 && mk_ols_line(lx, ly, NULL, 5, NULL) == -1;
        CHECK(refused && !memcmp(&h, &keep, sizeof h), "refusals: one point, x constant, a negative weight, one point of positive weight, a NaN, NULL: -1, out untouched");
        /* 1e8 + u with exact offsets */
        static double xo[N], yo[N], xs[N], ys[N];
        for (int i = 0; i < N; i++) {
            const double u = floor((t_rand() + 1) * 512) / 1024, v = floor(t_rand() * 256) / 1024;
            xo[i] = 1e8 + u, yo[i] = 3 + 2 * u + v, xs[i] = u, ys[i] = yo[i];
        }
        long double a, b, s = ref_cov(xs, ys, N, &a, &b);
        const double bref = (double)(s / a);
        mk_linefit fo = {0};
        ok = !mk_ols_line(xo, yo, NULL, N, &fo);
        double sx = 0, sy = 0, sxx1 = 0, sxy1 = 0;
        for (int i = 0; i < N; i++) sx += xo[i], sy += yo[i], sxx1 += xo[i] * xo[i], sxy1 += xo[i] * yo[i];
        const double naive = (N * sxy1 - sx * sy) / (N * sxx1 - sx * sx);
        CHECK(ok && fabs(fo.slope - bref) < 1e-14 * fabs(bref), "x = 1e8 + u: slope %.17g against %.17g (%.1e of it); the one-pass sums give %.6g", fo.slope, bref, fabs(fo.slope - bref) / fabs(bref), naive);
    }
    /* p columns */
    {
        enum { M = 40 };
        double X[M * 3], yv[M], beta[3], se[3], r2;
        for (int i = 0; i < M; i++) {
            const double t = i * 0.25 - 3;
            X[3 * i] = 1, X[3 * i + 1] = t, X[3 * i + 2] = t * t, yv[i] = 1 + 2 * t + 3 * t * t;
        }
        int ok = !mk_ols(X, yv, M, 3, beta, se, NULL, &r2);
        CHECK(ok && fabs(beta[0] - 1) < 1e-13 && fabs(beta[1] - 2) < 1e-13 && fabs(beta[2] - 3) < 1e-13 && se[0] < 1e-12 && r2 > 1 - 1e-15, "an exact quadratic: %.15g %.15g %.15g, errors under 1e-12, R^2 %.17g", beta[0], beta[1], beta[2], r2);
        /* correlated columns with noise: the errors against s^2 (X^T X)^-1 inverted in long double */
        long double G[3][6] = {{0}};
        for (int i = 0; i < M; i++) {
            const double t = i * 0.25 - 3;
            X[3 * i + 1] = t, X[3 * i + 2] = t + 0.05 * sin(7.0 * i), yv[i] = 1 + 2 * t - X[3 * i + 2] + 0.3 * cos(5.0 * i);
        }
        for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) for (int i = 0; i < M; i++) G[j][k] += (long double)X[3 * i + j] * X[3 * i + k];
        for (int j = 0; j < 3; j++) G[j][3 + j] = 1;
        for (int p = 0; p < 3; p++) {
            long double d = G[p][p];
            for (int k = 0; k < 6; k++) G[p][k] /= d;
            for (int q = 0; q < 3; q++) if (q != p) { long double f = G[q][p]; for (int k = 0; k < 6; k++) G[q][k] -= f * G[p][k]; }
        }
        double cov[9];
        ok = !mk_ols(X, yv, M, 3, beta, se, cov, &r2);
        long double sse = 0;
        for (int i = 0; i < M; i++) { long double e = yv[i] - ((long double)beta[0] + beta[1] * (long double)X[3 * i + 1] + beta[2] * (long double)X[3 * i + 2]); sse += e * e; }
        double worst = 0;
        for (int j = 0; j < 3; j++) worst = fmax(worst, fabs(se[j] - (double)sqrtl(sse / (M - 3) * G[j][3 + j])) / se[j]);
        CHECK(ok && worst < 1e-9, "two nearly equal columns: errors %.6g %.6g %.6g, against s^2 (X^T X)^-1 within %.1e", se[0], se[1], se[2], worst);
        double wc = 0;
        for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) wc = fmax(wc, fabs(cov[3 * j + k] - (double)(sse / (M - 3) * G[j][3 + k])) / (se[j] * se[k]));
        CHECK(ok && wc < 1e-9 && cov[1] == cov[3] && cov[4] == se[1] * se[1], "and the whole covariance, s^2 (X^T X)^-1, within %.1e of each se_j se_k; symmetric, its diagonal se^2", wc);
        double X2[M * 2], b2[2], s2[2], r22;
        mk_linefit f = {0};
        double tx[M];
        for (int i = 0; i < M; i++) X2[2 * i] = 1, X2[2 * i + 1] = tx[i] = X[3 * i + 1];
        double c2[4];
        ok = !mk_ols(X2, yv, M, 2, b2, s2, c2, &r22) && !mk_ols_line(tx, yv, NULL, M, &f);
        CHECK(ok && fabs(b2[1] - f.slope) < 1e-14 && fabs(b2[0] - f.intercept) < 1e-14 && fabs(s2[1] - f.se_slope) < 1e-13 * f.se_slope && fabs(s2[0] - f.se_intercept) < 1e-13 * f.se_intercept && fabs(r22 - f.r2) < 1e-14 && fabs(c2[1] - f.cov) < 1e-12 * fabs(f.cov),
              "columns 1 and x: the line's slope, intercept, errors, their covariance and R^2");
        double keep[3] = {7, 8, 9}, ks[3] = {7, 8, 9}, kc[9] = {7, 7, 7, 7, 7, 7, 7, 7, 7};
        for (int i = 0; i < M; i++) X[3 * i + 2] = 2 * X[3 * i + 1] - 1;
        const int dep = mk_ols(X, yv, M, 3, keep, ks, kc, NULL);
        CHECK(dep == -1 && keep[0] == 7 && ks[0] == 7 && ks[2] == 9 && kc[0] == 7 && mk_ols(X, yv, M, 3, keep, NULL, NULL, NULL) == -1, "a column in the others' span: -1, beta, se and cov untouched (with and without se)");
        X[5] = NAN;
        CHECK(mk_ols(X, yv, M, 3, beta, se, NULL, NULL) == -1 && mk_ols(X, yv, 3, 3, beta, se, NULL, NULL) == -1 && mk_ols(X, yv, M, 0, beta, se, NULL, NULL) == -1 && mk_ols(X, yv, M, 65, beta, se, NULL, NULL) == -1, "refusals: a NaN, m = p, p 0 and 65");
    }
    /* Theil-Sen */
    {
        enum { M = 61 };
        double tx[M + 1], ty[M + 1], all[M * M];
        mk_theilfit f = {0};
        int bad = 0, rows = 0;
        for (int n = 2; n <= M + 1; n += 3) {
            for (int i = 0; i < n; i++) tx[i] = floor(t_rand() * 8), ty[i] = 0.5 * tx[i] + t_rand(); /* many equal x */
            int N2 = 0;
            for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (tx[j] != tx[i]) all[N2++] = (ty[j] - ty[i]) / (tx[j] - tx[i]);
            if (!N2) continue;
            qsort(all, (size_t)N2, sizeof *all, cmpd);
            const double want = N2 % 2 ? all[N2 / 2] : 0.5 * (all[N2 / 2 - 1] + all[N2 / 2]);
            /* Sen's interval written out: ties by counting pairs, ranks rounded to even */
            double vs = (double)n * (n - 1) * (2.0 * n + 5);
            for (int i = 0; i < n; i++) {
                int t = 0, first = 1;
                for (int j = 0; j < n; j++) { if (tx[j] == tx[i]) t++; if (tx[j] == tx[i] && j < i) first = 0; }
                if (first) vs -= (double)t * (t - 1) * (2.0 * t + 5);
            }
            const double C = 1.96 * sqrt(vs / 18);
            long rl = (long)nearbyint((N2 - C) / 2), ru = (long)nearbyint((N2 + C) / 2) + 1;
            rl = rl < 1 ? 1 : rl > N2 ? N2 : rl, ru = ru < 1 ? 1 : ru > N2 ? N2 : ru;
            rows++;
            if (mk_theil_sen(tx, ty, n, 1.96, &f) || !same_bits(f.slope, want) || f.pairs != N2 || !same_bits(f.lo, all[rl - 1]) || !same_bits(f.hi, all[ru - 1])) bad++;
        }
        CHECK(bad == 0 && rows > 15, "Theil-Sen on %d sets of 2 to 62 points with equal x among them: the median of every slope sorted, and Sen's interval, bit for bit (%d differ)", rows, bad);
        for (int i = 0; i < 40; i++) tx[i] = i, ty[i] = 2 * i + 1;
        for (int i = 0; i < 40; i += 4) ty[i] += 1000 * (i % 8 ? 1 : -3); /* a quarter gross outliers */
        int ok = !mk_theil_sen(tx, ty, 40, 0, &f);
        CHECK(ok && f.slope == 2 && f.intercept == 1 && isnan(f.lo) && isnan(f.hi), "a line with a quarter of its points 1000 to 3000 off: slope %.17g, intercept %.17g (2, 1); z 0 leaves the interval NaN", f.slope, f.intercept);
        int cover = 0;
        for (int rep = 0; rep < 1000; rep++) {
            for (int i = 0; i < 30; i++) {
                double u1 = (t_rand() + 1) * 0.5, u2 = (t_rand() + 1) * 0.5;
                tx[i] = i, ty[i] = 0.3 * i + sqrt(-2 * log(u1 > 0 ? u1 : 1e-300)) * cos(2 * T_PI * u2);
            }
            if (!mk_theil_sen(tx, ty, 30, 1.96, &f) && f.lo <= 0.3 && 0.3 <= f.hi) cover++;
        }
        CHECK(cover >= 920 && cover <= 980, "Sen's 95 %% interval covers the true slope in %d of 1000 sets of 30 points with normal noise (920 to 980)", cover);
        double ex[3] = {1, 1, 1}, nx[3] = {1, NAN, 2};
        mk_theilfit keep = f;
        CHECK(mk_theil_sen(ex, ty, 3, 1.96, &f) == -1 && mk_theil_sen(nx, ty, 3, 1.96, &f) == -1 && mk_theil_sen(tx, ty, 1, 1.96, &f) == -1 && mk_theil_sen(tx, ty, MK_THEIL_MAXN + 1, 1.96, &f) == -1 && !memcmp(&f, &keep, sizeof f),
              "refusals: x all equal, a NaN, n 1, n over MK_THEIL_MAXN: -1, out untouched");
        static double bx[MK_THEIL_MAXN], by[MK_THEIL_MAXN];
        for (int i = 0; i < MK_THEIL_MAXN; i++) bx[i] = t_rand() * 100, by[i] = -1.5 * bx[i] + t_rand();
        ok = !mk_theil_sen(bx, by, MK_THEIL_MAXN, 1.96, &f);
        CHECK(ok && f.pairs == (long)MK_THEIL_MAXN * (MK_THEIL_MAXN - 1) / 2 && fabs(f.slope + 1.5) < 0.01 && f.lo < f.slope && f.slope < f.hi, "n MK_THEIL_MAXN (%ld pairs): slope %.6g, interval %.6g to %.6g", f.pairs, f.slope, f.lo, f.hi);
    }
    /* weighted Welford */
    {
        mk_welford a, b;
        mk_wwelford wa, wb;
        mk_welford_init(&a), mk_welford_init(&b), mk_wwelford_init(&wa), mk_wwelford_init(&wb);
        for (int i = 0; i < 1000; i++) {
            const double v = 1e9 + 3 * t_rand();
            if (i < 600) mk_welford_add(&a, v), mk_wwelford_add(&wa, v, 1);
            else mk_welford_add(&b, v), mk_wwelford_add(&wb, v, 1);
        }
        int same = same_bits(a.mean, wa.mean) && same_bits(a.m2, wa.m2) && same_bits(a.smean, wa.smean) && a.n == wa.n && same_bits(mk_welford_var(&a), mk_wwelford_var(&wa, MK_WVAR_FREQ)) && same_bits(mk_welford_var(&a), mk_wwelford_var(&wa, MK_WVAR_REL));
        mk_welford_merge(&a, &b), mk_wwelford_merge(&wa, &wb);
        same &= same_bits(a.mean, wa.mean) && same_bits(a.m2, wa.m2) && a.min == wa.min && a.max == wa.max && same_bits(mk_welford_var(&a), mk_wwelford_var(&wa, MK_WVAR_REL));
        CHECK(same, "weights all 1: mean, m2 and both variances mk_welford's bit for bit, added and merged (1000 values near 1e9)");
        mk_wwelford ww, wr;
        mk_wwelford_init(&ww), mk_wwelford_init(&wr);
        long double s1 = 0, sw = 0;
        for (int i = 0; i < 300; i++) {
            const double v = 1e9 + 5 * t_rand(), k = 1 + (i % 5);
            mk_wwelford_add(&ww, v, k);
            for (int j = 0; j < (int)k; j++) mk_wwelford_add(&wr, v, 1);
            s1 += k * (long double)v, sw += k;
        }
        const long double mu = s1 / sw;
        CHECK(fabs(ww.mean - wr.mean) < 1e-6 && fabs(mk_wwelford_var(&ww, MK_WVAR_FREQ) - mk_wwelford_var(&wr, MK_WVAR_FREQ)) < 1e-12 * mk_wwelford_var(&wr, MK_WVAR_FREQ) && fabs(ww.mean - (double)mu) < 1e-6 && ww.sw == 900 && ww.n == 300,
              "weights 1 to 5 against the values repeated, near 1e9: mean %.17g and %.17g, variance %.17g and %.17g", ww.mean, wr.mean, mk_wwelford_var(&ww, MK_WVAR_FREQ), mk_wwelford_var(&wr, MK_WVAR_FREQ));
        mk_wwelford h;
        mk_wwelford_init(&h);
        mk_wwelford_add(&h, 1, 0.5), mk_wwelford_add(&h, 3, 1.5);
        /* mean 2.5, m2 = 0.5 (1 - 2.5)^2 + 1.5 (3 - 2.5)^2 = 1.5; sw 2, sw2 2.5 */
        CHECK(h.mean == 2.5 && h.m2 == 1.5 && mk_wwelford_var(&h, MK_WVAR_POP) == 0.75 && mk_wwelford_var(&h, MK_WVAR_FREQ) == 1.5 && mk_wwelford_var(&h, MK_WVAR_REL) == 1.5 / (2 - 1.25),
              "1 and 3 with weights 0.5 and 1.5: mean 2.5, variance 0.75, 1.5 and 2 (population, counts, reliability)");
        mk_wwelford k2 = h;
        int ref = mk_wwelford_add(&h, 5, -1) == -1 && mk_wwelford_add(&h, 5, NAN) == -1 && mk_wwelford_add(&h, 5, INFINITY) == -1 && mk_wwelford_add(&h, 7, 0) == 0;
        CHECK(ref && !memcmp(&h, &k2, sizeof h) && isnan(mk_wwelford_var(&h, 3)), "a negative, NaN or infinite weight: -1; a zero weight: 0; the sums untouched; an unknown kind NaN");
        mk_wwelford e;
        mk_wwelford_init(&e);
        CHECK(isnan(mk_wwelford_var(&e, MK_WVAR_POP)) && isnan(mk_wwelford_var(&e, MK_WVAR_REL)) && (mk_wwelford_add(&e, 4, 0.5), isnan(mk_wwelford_var(&e, MK_WVAR_FREQ)) && isnan(mk_wwelford_var(&e, MK_WVAR_REL)) && mk_wwelford_var(&e, MK_WVAR_POP) == 0),
              "no data, or one value of weight 0.5: the variances NaN but the population one, 0");
        mk_wwelford m1 = e, m0;
        mk_wwelford_init(&m0);
        mk_wwelford_merge(&m1, &m0), mk_wwelford_merge(&m0, &e);
        CHECK(!memcmp(&m1, &e, sizeof e) && !memcmp(&m0, &e, sizeof e), "merging an empty one changes nothing, either way round");
    }
    /* histograms */
    {
        long cnt[64] = {0}, tail[3] = {0}, cnt2[64] = {0}, tail2[3] = {0};
        const double lo = 0.1, hi = 0.7;
        const int nb = 49;
        int bad = 0, mono = 1;
        for (int k = 0; k < nb; k++) mono &= mk_hist_edge(lo, hi, nb, k) <= mk_hist_edge(lo, hi, nb, k + 1);
        static double v[20000];
        int nv = 0;
        for (int k = 0; k <= nb; k++) {
            const double e = mk_hist_edge(lo, hi, nb, k);
            v[nv++] = e, v[nv++] = nextafter(e, -INFINITY), v[nv++] = nextafter(e, INFINITY);
        }
        while (nv < 19990) v[nv++] = 0.05 + 0.7 * (t_rand() + 1) * 0.5;
        v[nv++] = NAN, v[nv++] = INFINITY, v[nv++] = -INFINITY, v[nv++] = hi, v[nv++] = lo;
        for (int i = 0; i < nv; i++) {
            int want;
            if (isnan(v[i])) want = MK_HIST_NAN;
            else if (v[i] < lo) want = -1;
            else if (v[i] > hi) want = nb;
            else { want = nb - 1; for (int k = 0; k < nb - 1; k++) if (v[i] < mk_hist_edge(lo, hi, nb, k + 1)) { want = k; break; } }
            if (mk_hist_bin(lo, hi, nb, v[i]) != want) bad++;
        }
        CHECK(mono && bad == 0, "49 bins over [0.1, 0.7]: each edge, its neighbours either side and 20,000 values in the bin their edges say (%d differ); edges monotone", bad);
        int ok = !mk_hist(v, nv, lo, hi, nb, cnt, tail) && !mk_hist(v, 7000, lo, hi, nb, cnt2, tail2) && !mk_hist(v + 7000, nv - 7000, lo, hi, nb, cnt2, tail2);
        long tot = tail[0] + tail[1] + tail[2];
        for (int k = 0; k < nb; k++) tot += cnt[k];
        CHECK(ok && tot == nv && tail[2] == 1 && !memcmp(cnt, cnt2, sizeof cnt) && !memcmp(tail, tail2, sizeof tail), "the counts add to %d (below %ld, above %ld, NaN %ld); two calls add up to one", nv, tail[0], tail[1], tail[2]);
        CHECK(mk_hist_bin(lo, hi, nb, hi) == nb - 1 && mk_hist_bin(lo, hi, nb, lo) == 0 && mk_hist_bin(lo, hi, nb, -INFINITY) == -1 && mk_hist_bin(lo, hi, nb, INFINITY) == nb && mk_hist_bin(0, 1, 1, 0.5) == 0,
              "hi in the last bin, lo in the first, the infinities below and above");
        double e[6] = {-INFINITY, 10, 100, 1e3, 1e4, 1e5}, q[9] = {5, 10, 99.999, 100, 1e4, 1e5, 2e5, NAN, -1e300};
        long ce[5] = {0}, te[3] = {0};
        ok = !mk_hist_edges(q, 9, e, 5, ce, te);
        CHECK(ok && ce[0] == 2 && ce[1] == 2 && ce[2] == 1 && ce[3] == 0 && ce[4] == 2 && te[0] == 0 && te[1] == 1 && te[2] == 1, "given edges -inf 10 100 1e3 1e4 1e5: %ld %ld %ld %ld %ld, below %ld, above %ld, NaN %ld (2 2 1 0 2, 0 1 1)", ce[0], ce[1], ce[2], ce[3], ce[4], te[0], te[1], te[2]);
        double ed[50];
        for (int k = 0; k <= nb; k++) ed[k] = mk_hist_edge(lo, hi, nb, k);
        long c3[64] = {0}, t3[3] = {0};
        ok = !mk_hist_edges(v, nv, ed, nb, c3, t3);
        CHECK(ok && !memcmp(c3, cnt, sizeof c3) && !memcmp(t3, tail, sizeof t3), "the equal bins' edges given as edges: the same counts");
        long cz[4] = {0}, tz[3] = {0};
        double bade[3] = {1, 1, 2}, nane[3] = {0, NAN, 1};
        int refused = mk_hist(v, 5, 1, 1, 4, cz, tz) == -1 && mk_hist(v, 5, 0, NAN, 4, cz, tz) == -1 && mk_hist(v, 5, -DBL_MAX, DBL_MAX, 4, cz, tz) == -1 && mk_hist(v, 5, 0, 1, 0, cz, tz) == -1 &&
                      mk_hist(v, -1, 0, 1, 4, cz, tz) == -1 && mk_hist(NULL, 5, 0, 1, 4, cz, tz) == -1 && mk_hist_edges(v, 5, bade, 2, cz, tz) == -1 && mk_hist_edges(v, 5, nane, 2, cz, tz) == -1 && mk_hist_edges(v, 5, e, 0, cz, tz) == -1;
        CHECK(refused && !cz[0] && !cz[1] && !cz[2] && !cz[3] && !tz[0] && !tz[1] && !tz[2], "refusals: lo = hi, a NaN bound, a width past the largest double, no bin, n -1, NULL, edges not rising or NaN: -1, nothing counted");
    }
    /* zero weights take no part: the constant test and the scale come from the points of positive weight */
    {
        double zx[4] = {1.97, 1.97, 1.97, 2.97}, zy[4] = {1, 2, 4, 3}, zw[4] = {0.7, 0.7, 0.7, 0}, ux[4] = {0, 1, 2, 3};
        mk_linefit lf = {0}, ly = {0};
        const int r1 = mk_ols_line(zx, zy, zw, 4, &lf), r2 = mk_ols_line(ux, zx, zw, 4, &ly);
        CHECK(r1 == -1 && r2 == 0 && isnan(ly.r2) && ly.slope == 0, "three points of weight 0.7 at x 1.97, a zero weight at x 2.97: refused (%d, slope %.3g); y 1.97 three times, a zero weight at 2.97: r2 NaN (%.3g), slope 0 (%.3g)", r1, lf.slope, ly.r2, ly.slope);
        double sx[4] = {1, 1 + 0x1p-30, 1 + 0x1p-29, 0x1p700}, sy[4] = {2, 2 + 0x1p-29, 2 + 0x1p-28, 0};
        mk_linefit a = {0}, b = {0};
        const int r3 = mk_ols_line(sx, sy, zw, 4, &a), r4 = mk_ols_line(sx, sy, zw, 3, &b);
        CHECK(r3 == 0 && r4 == 0 && same_bits(a.slope, b.slope) && same_bits(a.intercept, b.intercept) && same_bits(a.sxx, b.sxx) && same_bits(a.sse, b.sse) && a.n == 3,
              "x 1, 1 + 2^-30, 1 + 2^-29 and a zero-weight x of 2^700: the line of the three alone, bit for bit (%d, slope %.17g against %.17g)", r3, a.slope, b.slope);
    }
    /* Theil-Sen with z infinite or past 2^63: the ranks clamp to 1 and N, no cast past a long */
    {
        double tx5[5] = {0, 1, 2, 3, 4}, ty5[5] = {0, 5, 1, 7, 2};
        mk_theilfit zi = {0}, zh = {0};
        const int ok = !mk_theil_sen(tx5, ty5, 5, INFINITY, &zi) && !mk_theil_sen(tx5, ty5, 5, 1e30, &zh);
        CHECK(ok && zi.lo == -5 && zi.hi == 6 && zh.lo == -5 && zh.hi == 6, "Theil-Sen with z infinite and 1e30: the least and the largest slope, [%g, %g] and [%g, %g] (-5 and 6)", zi.lo, zi.hi, zh.lo, zh.hi);
    }
    return wrong;
}
