/* mk_rvar.h: every variate against its distribution by a goodness-of-fit test over 10^6 draws (Kolmogorov-Smirnov
   against the CDF for the continuous ones, chi-square over bins of expected count 5 or more for the counts), each row
   passing at p > 1e-4 with its p-value printed; means against their values; the log densities against lgammal; the words
   each draw takes; the same bytes from the same stream, and the bytes recorded for this version; every refusal taking
   no word. The CDFs (incomplete gamma and beta) and the reference densities are written out here, independent of the
   header. */
#include "../include/mk_rvar.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>

enum { ND = 1000000 };
static double d[ND];

/* the regularized incomplete gamma P(a, x) (upper 0) or Q(a, x) (upper 1): the series below a + 1, Lentz's continued
   fraction for Q above */
static double t_ginc(double a, double x, int upper)
{
    if (x <= 0) return upper ? 1 : 0;
    const double lpre = a * log(x) - x - lgamma(a);
    if (x < a + 1) {
        double s = 1 / a, t = s;
        for (int n = 1; n < 100000; n++) { t *= x / (a + n); s += t; if (fabs(t) < fabs(s) * 1e-17) break; }
        return upper ? 1 - s * exp(lpre) : s * exp(lpre);
    }
    double b = x + 1 - a, c = 1e300, dd = 1 / b, h = dd;
    for (int i = 1; i < 100000; i++) {
        const double an = -i * (i - a);
        b += 2, dd = an * dd + b, c = b + an / c;
        if (fabs(dd) < 1e-300) dd = 1e-300;
        if (fabs(c) < 1e-300) c = 1e-300;
        dd = 1 / dd;
        const double del = dd * c;
        h *= del;
        if (fabs(del - 1) < 1e-16) break;
    }
    return upper ? exp(lpre) * h : 1 - exp(lpre) * h;
}
static double t_gammp(double a, double x) { return t_ginc(a, x, 0); }
static double t_gammq(double a, double x) { return t_ginc(a, x, 1); }
/* P(a, e^l), for logs of draws: the leading term of the series where e^l is tiny */
static double t_gammp_log(double a, double l) { return l < -40 ? exp(a * l - lgamma(a + 1)) : t_gammp(a, exp(l)); }
/* the regularized incomplete beta I_x(a, b) by its continued fraction (Lentz) */
static double t_betacf(double a, double b, double x)
{
    const double qab = a + b, qap = a + 1, qam = a - 1;
    double c = 1, dd = 1 - qab * x / qap;
    if (fabs(dd) < 1e-300) dd = 1e-300;
    dd = 1 / dd;
    double h = dd;
    for (int m = 1; m < 100000; m++) {
        const int m2 = 2 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        dd = 1 + aa * dd, c = 1 + aa / c;
        if (fabs(dd) < 1e-300) dd = 1e-300;
        if (fabs(c) < 1e-300) c = 1e-300;
        dd = 1 / dd, h *= dd * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        dd = 1 + aa * dd, c = 1 + aa / c;
        if (fabs(dd) < 1e-300) dd = 1e-300;
        if (fabs(c) < 1e-300) c = 1e-300;
        dd = 1 / dd;
        const double del = dd * c;
        h *= del;
        if (fabs(del - 1) < 1e-16) break;
    }
    return h;
}
static double t_betai(double a, double b, double x)
{
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const double lbt = lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log1p(-x);
    if (x < (a + 1) / (a + b + 2)) return exp(lbt) * t_betacf(a, b, x) / a;
    return 1 - exp(lbt) * t_betacf(b, a, 1 - x) / b;
}
static int cmpd(const void *p, const void *q) { double a = *(const double *)p, b = *(const double *)q; return (a > b) - (a < b); }
/* Kolmogorov-Smirnov: D of the sorted sample against F, and its p-value (Stephens' form of the asymptotic law) */
typedef double (*cdf_fn)(double, const double *);
static double ks(double *s, long n, cdf_fn F, const double *par, double *Dout)
{
    qsort(s, (size_t)n, sizeof *s, cmpd);
    double D = 0;
    for (long i = 0; i < n; i++) {
        const double f = F(s[i], par);
        D = fmax(D, fmax(f - (double)i / n, (double)(i + 1) / n - f));
    }
    const double sn = sqrt((double)n), lam = (sn + 0.12 + 0.11 / sn) * D;
    double p = 0;
    for (int k = 1; k < 200; k++) p += (k % 2 ? 2 : -2) * exp(-2.0 * k * k * lam * lam);
    *Dout = D;
    return fmin(1, fmax(0, p));
}
static double cdf_exp(double x, const double *p) { return -expm1(-p[0] * x); }
static double cdf_gamma(double x, const double *p) { return t_gammp(p[0], x / p[1]); }
static double cdf_gamma_log(double l, const double *p) { return t_gammp_log(p[0], l); }
static double cdf_beta(double x, const double *p) { return t_betai(p[0], p[1], x); }

/* chi-square of integer draws against a pmf given in long double, bins of width W from k0 (each of expected count 5 or
   more), the rest in one bin; returns the p-value, df through *df */
typedef long double (*lpmf_fn)(long double k, const double *par);
static long double lp_pois(long double k, const double *p) { return k * logl((long double)p[0]) - p[0] - lgammal(k + 1); }
static long double lp_binom(long double k, const double *p)
{
    const long double n = p[0], pr = p[1];
    long double lc = 0;
    if (k < 1000) /* log C(n, k) as a sum: lgammal of n near 2^53 is off by a few hundredths */
        for (long j = 0; j < (long)k; j++) lc += logl((n - j) / (j + 1));
    else
        lc = lgammal(n + 1) - lgammal(k + 1) - lgammal(n - k + 1);
    return lc + k * logl(pr) + (n - k) * log1pl(-pr);
}
static long double ratio_pois(long double k, const double *p) { return (long double)p[0] / (k + 1); }               /* P(k+1)/P(k) */
static long double ratio_binom(long double k, const double *p) { return (p[0] - k) / (k + 1) * p[1] / (1 - (long double)p[1]); }
static double chisq(const double *x, long n, double mean, double sd, lpmf_fn lp, long double (*ratio)(long double, const double *), const double *par, double kmax, int *df)
{
    double W = floor(sd / 8);
    if (W < 1) W = 1;
    double k0 = floor(mean - 6 * sd);
    if (k0 < 0) k0 = 0;
    enum { NB = 200 };
    long double pb[NB];
    long cnt[NB + 1];
    int nb = 0;
    double edge[NB + 1];
    long double tot = 0;
    for (double a = k0; nb < NB && a <= kmax; a += W) {
        long double pk = expl(lp((long double)a, par)), s = 0;
        for (double k = a; k < a + W && k <= kmax; k++) s += pk, pk *= ratio((long double)k, par);
        if (s * n < 5 && a > mean) break;
        edge[nb] = a, pb[nb++] = s, tot += s;
    }
    edge[nb] = edge[nb - 1] + W;
    /* merge the low bins under 5 into the outside bin */
    int first = 0;
    while (first < nb && pb[first] * n < 5) tot -= pb[first], first++;
    memset(cnt, 0, sizeof cnt);
    for (long i = 0; i < n; i++) {
        const double v = x[i];
        int b = -1;
        if (v >= edge[first] && v < edge[nb]) b = (int)((v - edge[0]) / W);
        if (b >= first && b < nb) cnt[b]++;
        else cnt[NB]++;
    }
    double c2 = 0;
    int bins = 0;
    for (int b = first; b < nb; b++) { const double e = (double)(pb[b] * n); c2 += (cnt[b] - e) * (cnt[b] - e) / e, bins++; }
    const double eo = (double)((1 - tot) * n);
    if (eo >= 5) c2 += (cnt[NB] - eo) * (cnt[NB] - eo) / eo, bins++;
    else if (cnt[NB] > 5 + 10 * sqrt(eo + 1)) c2 += 1e9; /* draws where the distribution has almost none */
    *df = bins - 1;
    return t_gammq(0.5 * *df, 0.5 * c2);
}

/* the words a call took: the stream state after, found by stepping a copy of the state before */
static long words(const mk_rng *before, const mk_rng *after)
{
    mk_rng c = *before;
    for (long j = 0; j < 10000000; j++) {
        if (!memcmp(c.s, after->s, sizeof c.s)) return j;
        (void)mk_rng_next(&c);
    }
    return -1;
}
static uint64_t fnv(const double *x, long n)
{
    uint64_t h = 1469598103934665603ULL;
    const unsigned char *b = (const unsigned char *)x;
    for (long i = 0; i < n * (long)sizeof *x; i++) h = (h ^ b[i]) * 1099511628211ULL;
    return h;
}

/* one stream through every kind of draw in turn: 20000 rounds into e[6][20000] */
static void mixed(double e[6][20000])
{
    mk_rng g;
    mk_rng_seed(&g, 2026, 11);
    const double a3[3] = {0.5, 1, 4};
    for (int i = 0; i < 20000; i++) {
        double x3[3] = {0, 0, 0};
        e[0][i] = mk_rvar_exp(&g, 3);
        e[1][i] = mk_rvar_gamma(&g, i % 2 ? 0.6 : 2.2, 2);
        e[2][i] = mk_rvar_beta(&g, 0.4, 3);
        mk_rvar_dirichlet(&g, a3, 3, x3), e[3][i] = x3[0];
        e[4][i] = mk_rvar_poisson(&g, i % 2 ? 4.5 : 120);
        e[5][i] = mk_rvar_binomial(&g, 400, i % 3 ? 0.01 : 0.6);
    }
}

int main(void)
{
    mk_rng g;
    double D, p;
    /* exponential */
    {
        const double rates[2] = {1, 1e-3};
        for (int r = 0; r < 2; r++) {
            mk_rng_seed(&g, 101, (uint64_t)r);
            double s = 0;
            for (long i = 0; i < ND; i++) d[i] = mk_rvar_exp(&g, rates[r]), s += d[i];
            p = ks(d, ND, cdf_exp, &rates[r], &D);
            CHECK(p > 1e-4 && fabs(s / ND * rates[r] - 1) < 6e-3, "exponential, rate %g: KS D %.2e, p %.3f over 10^6 draws; mean %.6g (1/rate %g)", rates[r], D, p, s / ND, 1 / rates[r]);
        }
        mk_rng a, b;
        mk_rng_seed(&a, 7, 3), mk_rng_seed(&b, 7, 3);
        int same = 1;
        for (int i = 0; i < 100000; i++) { const double e = mk_rvar_exp(&a, 2.5), f = -log(mk_rng_u01(&b)) / 2.5; same &= !memcmp(&e, &f, sizeof e); }
        CHECK(same && !memcmp(a.s, b.s, sizeof a.s), "exponential: -log(mk_rng_u01) / rate bit for bit, one word each, 100000 draws");
    }
    /* gamma: KS at shapes either side of 1 and both paths */
    {
        const double shapes[9] = {0.01, 0.3, 0.999, 1, 1.5, 3, 10, 1e4, 2.5};
        const double scales[9] = {1, 1, 1, 1, 1, 1, 1, 1, 7};
        for (int k = 0; k < 9; k++) {
            mk_rng_seed(&g, 202, (uint64_t)k);
            double par[2] = {shapes[k], scales[k]}, s = 0;
            mk_rng g0 = g;
            if (shapes[k] < 0.05) {
                for (long i = 0; i < ND; i++) d[i] = mk_rvar_gamma_log(&g, shapes[k]), s += exp(d[i]);
                p = ks(d, ND, cdf_gamma_log, par, &D);
            } else {
                for (long i = 0; i < ND; i++) d[i] = mk_rvar_gamma(&g, shapes[k], scales[k]), s += d[i];
                p = ks(d, ND, cdf_gamma, par, &D);
            }
            const double m = shapes[k] * scales[k], tol = 6 * sqrt(shapes[k] / ND) * scales[k];
            CHECK(p > 1e-4 && fabs(s / ND - m) < tol, "gamma, shape %g scale %g%s: KS D %.2e, p %.3f; mean %.6g (%g); %.3f words a draw", shapes[k], scales[k], shapes[k] < 0.05 ? " (its log)" : "", D, p, s / ND, m, (double)words(&g0, &g) / ND);
        }
        mk_rng a, b;
        mk_rng_seed(&a, 9, 1), mk_rng_seed(&b, 9, 1);
        double worst = 0;
        int same = 1;
        for (int i = 0; i < 100000; i++) {
            const double sh = i % 2 ? 0.37 : 4.2, x = mk_rvar_gamma(&a, sh, 1), l = mk_rvar_gamma_log(&b, sh);
            worst = fmax(worst, fabs(exp(l) - x) / x);
            same &= !memcmp(a.s, b.s, sizeof a.s) && a.has_spare == b.has_spare;
        }
        CHECK(same && worst < 1e-13, "gamma and the log of gamma: the same words, values within %.1e", worst);
        mk_rng_seed(&g, 5, 5);
        int bad = 0;
        for (int i = 0; i < 100000; i++) bad += !(mk_rvar_gamma_log(&g, 0.001) > -INFINITY);
        mk_rng_seed(&g, 5, 5);
        long under = 0;
        for (int i = 0; i < 100000; i++) under += mk_rvar_gamma(&g, 0.001, 1) < 0x1p-1022;
        CHECK(bad == 0 && under > 40000 && under < 60000, "shape 0.001: %ld of 100000 draws under the smallest normal double, their logs all finite", under);
    }
    /* beta */
    {
        const double ab[6][2] = {{0.5, 0.5}, {2, 5}, {0.1, 3}, {1, 1}, {50, 0.2}, {3, 0.7}};
        for (int k = 0; k < 6; k++) {
            mk_rng_seed(&g, 303, (uint64_t)k);
            double s = 0;
            for (long i = 0; i < ND; i++) d[i] = mk_rvar_beta(&g, ab[k][0], ab[k][1]), s += d[i];
            const double m = ab[k][0] / (ab[k][0] + ab[k][1]), v = m * (1 - m) / (ab[k][0] + ab[k][1] + 1);
            p = ks(d, ND, cdf_beta, ab[k], &D);
            CHECK(p > 1e-4 && fabs(s / ND - m) < 6 * sqrt(v / ND), "beta(%g, %g): KS D %.2e, p %.3f; mean %.6g (%.6g)", ab[k][0], ab[k][1], D, p, s / ND, m);
        }
    }
    /* Dirichlet: marginals beta(alpha_i, sum - alpha_i), the sum 1, covariance */
    {
        const double al[2][3] = {{2, 3, 5}, {0.1, 0.2, 0.3}};
        for (int c = 0; c < 2; c++) {
            mk_rng_seed(&g, 404, (uint64_t)c);
            const double a0 = al[c][0] + al[c][1] + al[c][2];
            double x[3], worst = 0, s01 = 0, s0 = 0, s1 = 0;
            static double d1[ND];
            for (long i = 0; i < ND; i++) {
                if (mk_rvar_dirichlet(&g, al[c], 3, x)) { worst = 1; break; }
                worst = fmax(worst, fabs(x[0] + x[1] + x[2] - 1));
                d[i] = x[0], d1[i] = x[1], s0 += x[0], s1 += x[1], s01 += x[0] * x[1];
            }
            const double cov = s01 / ND - (s0 / ND) * (s1 / ND), cw = -al[c][0] * al[c][1] / (a0 * a0 * (a0 + 1));
            double pa[2] = {al[c][0], a0 - al[c][0]}, pb[2] = {al[c][1], a0 - al[c][1]}, D1, p1;
            p = ks(d, ND, cdf_beta, pa, &D), p1 = ks(d1, ND, cdf_beta, pb, &D1);
            CHECK(p > 1e-4 && p1 > 1e-4 && worst < 4e-16 && fabs(cov - cw) < 0.02 * fabs(cw) + 2e-5, "Dirichlet(%g, %g, %g): marginals beta, KS p %.3f and %.3f; sums 1 within %.1e; covariance %.5f (%.5f)", al[c][0], al[c][1], al[c][2], p, p1, worst, cov, cw);
        }
        double one[1] = {2.5}, x1[1] = {0};
        mk_rng_seed(&g, 1, 1);
        CHECK(!mk_rvar_dirichlet(&g, one, 1, x1) && x1[0] == 1, "Dirichlet of one alpha: 1");
    }
    /* Poisson */
    {
        const double means[9] = {0.5, 3, 9.99, 10, 25, 1000, 1e6, 1e12, 7.5};
        for (int k = 0; k < 9; k++) {
            mk_rng_seed(&g, 505, (uint64_t)k);
            mk_rng g0 = g;
            double s = 0;
            int integer = 1;
            for (long i = 0; i < ND; i++) d[i] = mk_rvar_poisson(&g, means[k]), s += d[i], integer &= d[i] == floor(d[i]) && d[i] >= 0;
            const long wd = words(&g0, &g);
            int df;
            p = chisq(d, ND, means[k], sqrt(means[k]), lp_pois, ratio_pois, &means[k], INFINITY, &df);
            CHECK(integer && p > 1e-4 && fabs(s / ND - means[k]) < 6 * sqrt(means[k] / ND) && (means[k] >= 10 || wd == ND) && (means[k] < 10 || wd % 2 == 0),
                  "Poisson(%g): chi-square p %.3f over %d degrees of freedom; mean %.10g; %.3f words a draw", means[k], p, df, s / ND, (double)wd / ND);
        }
        mk_rng_seed(&g, 506, 0);
        double s = 0, s2 = 0;
        for (long i = 0; i < ND; i++) { const double v = mk_rvar_poisson(&g, 1e15) - 1e15; s += v, s2 += v * v; }
        CHECK(fabs(s / ND) < 6 * sqrt(1e15 / ND) && fabs(s2 / ND / 1e15 - 1) < 0.01, "Poisson(1e15): mean 1e15 %+.4g, variance %.5g of the mean", s / ND, s2 / ND / 1e15);
        mk_rng_seed(&g, 1, 2);
        mk_rng g0 = g;
        int z = 1;
        for (int i = 0; i < 1000; i++) z &= mk_rvar_poisson(&g, 0) == 0;
        CHECK(z && words(&g0, &g) == 1000, "Poisson(0): 0, one word");
    }
    /* binomial */
    {
        const double nb[11][2] = {{20, 0.3}, {1000, 0.009}, {1000, 0.01}, {100, 0.5}, {100, 0.9}, {1e6, 0.3}, {1099511627776.0, 0.5}, {9007199254740992.0, 1e-15}, {30, 0.99}, {500, 0.7}, {2, 0.5}};
        for (int k = 0; k < 11; k++) {
            mk_rng_seed(&g, 606, (uint64_t)k);
            mk_rng g0 = g;
            const int64_t n = (int64_t)nb[k][0];
            double s = 0;
            int inr = 1;
            for (long i = 0; i < ND; i++) d[i] = mk_rvar_binomial(&g, n, nb[k][1]), s += d[i], inr &= d[i] >= 0 && d[i] <= nb[k][0] && d[i] == floor(d[i]);
            const long wd = words(&g0, &g);
            const double pp = nb[k][1] > 0.5 ? 1 - nb[k][1] : nb[k][1], m = nb[k][0] * nb[k][1], sd = sqrt(nb[k][0] * nb[k][1] * (1 - nb[k][1]));
            int df;
            p = chisq(d, ND, m, sd, lp_binom, ratio_binom, nb[k], nb[k][0], &df);
            const int inv = nb[k][0] * pp < 10;
            CHECK(inr && p > 1e-4 && fabs(s / ND - m) < 6 * sd / sqrt(ND) + 1e-9 * m && (inv ? wd == ND : wd % 2 == 0), "binomial(%.17g, %g): chi-square p %.3f over %d degrees of freedom; mean %.10g (%.10g); %.3f words a draw (%s)", nb[k][0], nb[k][1], p, df, s / ND, m, (double)wd / ND, inv ? "inversion" : "BTRS");
        }
        mk_rng_seed(&g, 3, 3);
        mk_rng g0 = g;
        int ex = mk_rvar_binomial(&g, 0, 0.5) == 0 && mk_rvar_binomial(&g, 77, 0) == 0 && mk_rvar_binomial(&g, 77, 1) == 77 && mk_rvar_binomial(&g, (int64_t)1 << 53, 1) == 0x1p53;
        CHECK(ex && words(&g0, &g) == 0, "binomial with n 0, p 0 or p 1: exact, no word");
    }
    /* the log densities: against lgammal where long double holds them (means and n to 1e5), and beyond by the ratio of
       neighbours, log P(k + 1) - log P(k), which the one-line form k log m - m - lgamma(k + 1) loses at large means */
    {
        double worst = 0, wb = 0, wd = 0, wbd = 0;
        const double ms[4] = {10, 37.5, 1000, 1e5};
        for (int j = 0; j < 4; j++)
            for (int i = -8; i <= 12; i++) {
                const double kk = i <= 4 ? floor((double)(i + 8) * (i + 8) / 4) : floor(ms[j] + (i - 8) * sqrt(ms[j]));
                if (kk < 0) continue;
                const long double want = kk * logl(ms[j]) - ms[j] - lgammal(kk + 1);
                worst = fmax(worst, fabs(mk_rvar_lpois_(kk, ms[j]) - (double)want) / fmax(1, fabs((double)want)));
            }
        const double ns[3] = {50, 1000, 1e5};
        for (int i = 0; i < 3; i++)
            for (double f = 0; f <= 1; f += 0.0625) {
                const double k = floor(ns[i] * f), pp = 0.27;
                const long double want = lgammal(ns[i] + 1) - lgammal(k + 1) - lgammal(ns[i] - k + 1) + k * logl(pp) + (ns[i] - k) * log1pl(-pp);
                wb = fmax(wb, fabs(mk_rvar_lbinom_(k, ns[i], pp, 1 - pp) - (double)want) / fmax(1, fabs((double)want)));
            }
        const double big[3] = {1e9, 1e14, 4e15};
        for (int j = 0; j < 3; j++)
            for (int i = -5; i <= 5; i++) {
                const double m = big[j], k = floor(m + i * sqrt(m)), n = 2 * m, pp = 0.5;
                const double dp = mk_rvar_lpois_(k + 1, m) - mk_rvar_lpois_(k, m), wantp = (double)(logl(m) - logl(k + 1));
                const double db = mk_rvar_lbinom_(k + 1, n, pp, pp) - mk_rvar_lbinom_(k, n, pp, pp), wantb = (double)(logl(n - k) - logl(k + 1));
                wd = fmax(wd, fabs(dp - wantp)), wbd = fmax(wbd, fabs(db - wantb));
            }
        CHECK(worst < 1e-13 && wb < 1e-13, "log densities against lgammal (means and n to 1e5, where its own rounding stays under 1e-13): Poisson within %.1e, binomial within %.1e (relative, or absolute under 1)", worst, wb);
        CHECK(wd < 1e-12 && wbd < 1e-12, "means 1e9 to 4e15 and n twice them, 5 sd either side: log P(k + 1) - log P(k) within %.1e (Poisson) and %.1e (binomial) of the log of the ratio", wd, wbd);
    }
    /* the same stream gives the same bytes, and the bytes recorded for this version */
    {
        static double e1[6][20000], e2[6][20000];
        const uint64_t want[6] = {0x8ab1b8d6df82d7b6ULL, 0x290c1df3810e9b86ULL, 0x69ba5341fb0bbf76ULL, 0x613ffb0db99317e0ULL, 0x28b8b3196f40e448ULL, 0x722c0d6764503298ULL};
        uint64_t got[6];
        mixed(e1), mixed(e2);
        const int same = !memcmp(e1, e2, sizeof e1);
        int rec = 1;
        for (int k = 0; k < 6; k++) got[k] = fnv(e1[k], 20000), rec &= got[k] == want[k];
        CHECK(same, "one stream, mixed draws: the same bytes twice");
        CHECK(rec, "the bytes recorded for this version: %016llx %016llx %016llx %016llx %016llx %016llx", (unsigned long long)got[0], (unsigned long long)got[1], (unsigned long long)got[2], (unsigned long long)got[3], (unsigned long long)got[4], (unsigned long long)got[5]);
    }
    /* refusals: NaN or -1, no word */
    {
        mk_rng_seed(&g, 8, 8);
        mk_rng g0 = g;
        double x[2] = {5, 5};
        const double a0[2] = {1, 0}, an[2] = {1, NAN};
        int ok = isnan(mk_rvar_exp(&g, 0)) && isnan(mk_rvar_exp(&g, -1)) && isnan(mk_rvar_exp(&g, NAN)) && isnan(mk_rvar_exp(&g, INFINITY)) &&
                 isnan(mk_rvar_gamma(&g, 0, 1)) && isnan(mk_rvar_gamma(&g, 1, 0)) && isnan(mk_rvar_gamma(&g, INFINITY, 1)) && isnan(mk_rvar_gamma(&g, NAN, 1)) && isnan(mk_rvar_gamma_log(&g, -2)) &&
                 isnan(mk_rvar_beta(&g, 0, 1)) && isnan(mk_rvar_beta(&g, 1, NAN)) && mk_rvar_dirichlet(&g, a0, 2, x) == -1 && mk_rvar_dirichlet(&g, an, 2, x) == -1 && mk_rvar_dirichlet(&g, a0, 0, x) == -1 &&
                 isnan(mk_rvar_poisson(&g, -1)) && isnan(mk_rvar_poisson(&g, NAN)) && isnan(mk_rvar_poisson(&g, 0x1p53)) && isnan(mk_rvar_binomial(&g, -1, 0.5)) && isnan(mk_rvar_binomial(&g, 10, 1.5)) &&
                 isnan(mk_rvar_binomial(&g, 10, NAN)) && isnan(mk_rvar_binomial(&g, ((int64_t)1 << 53) + 1, 0.5)) && isnan(mk_rvar_binomial(&g, 10, -0.1));
        CHECK(ok && x[0] == 5 && x[1] == 5 && words(&g0, &g) == 0 && g.has_spare == g0.has_spare, "refusals: a rate, shape, scale, mean, n or p out of range, NaN or infinite: NaN or -1, no word taken, x untouched");
    }
    return wrong;
}
