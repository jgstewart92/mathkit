/* mk_dist.h against references computed apart in GNU MPFR at 400 to 2400 bits (test/data/dist_ref.txt; each argument a
   double exactly): log Gamma by recurrence to 60 and Stirling's series; P(a, x) by its everywhere-convergent series with
   exact log factorials, Q as 1 - P at full precision; Phi by its odd series; Student's t by the closed forms of
   Abramowitz and Stegun 26.7.3 and 26.7.4 for whole nu, the hypergeometric series of I_x otherwise; quantiles by Newton
   steps on those. Each family's largest relative error in eps against its stated bound (for P, Q and t the bound grows
   with the problem's own condition number c = |x f(x) / F|, the input's last bit as the scale). Then closed forms
   (P(1, x), chi-square with 2 degrees, t with 1 and 2, log n!), symmetries bit for bit, the ends, every refusal,
   quantiles that underflow, printed table values, the C library's signgam untouched, and the three points where fuzzing
   found the largest errors against the stated bounds. */
#include "../include/mk_dist.h"
#include "t.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

extern int signgam; /* the C library's, which its lgamma writes */

typedef struct { int n; double worst, ratio; char at[200]; } fam;
static void add(fam *f, double got, long double ref, double bound, const char *line)
{
    if (!(fabsl(ref) >= DBL_MIN)) return; /* a subnormal reference: no relative error to speak of */
    const double e = isnan(got) ? INFINITY : (double)(fabsl((long double)got - ref) / fabsl(ref) / DBL_EPSILON);
    f->n++;
    if (e > f->worst) f->worst = e;
    if (!(e / bound <= f->ratio)) {
        f->ratio = e / bound;
        snprintf(f->at, sizeof f->at, "%.120s: %.17g", line, got);
    }
}
#define ROW(f, what, bound) CHECK((f).n > 0 && (f).ratio <= 1, "%s: %d points, max %.2f eps (bound %s)%s%s", what, (f).n, (f).worst, bound, (f).ratio > 1 ? "; worst against it " : "", (f).ratio > 1 ? (f).at : "")

static long double lgl(long double x) { return lgammal(x); } /* the test's own; it writes signgam, set again below */
/* x f(x) / T for the gamma distribution: P's or Q's own condition number in x */
static double cond_gamma(double a, double x, long double T) { return (double)(expl(a * logl(x) - x - lgl(a)) / T); }
static double cond_t(double nu, double t, long double F)
{
    const long double f = expl(lgl((nu + 1) / 2.0L) - lgl(nu / 2.0L) - 0.5L * logl(nu * 3.14159265358979323846264338L) - (nu + 1) / 2.0L * log1pl((long double)t * t / nu));
    return (double)(fabsl(t * f / F));
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    const double k = DBL_TRUE_MIN;
    CHECK(mk_chi2_cdf(0, k) == 0 && mk_chi2_upper(0, k) == 1 && mk_chi2_quantile(0, k) == 0 && mk_chi2_quantile_upper(1, k) == 0,
          "chi-square of k 2^-1074 (k / 2 rounds to 0): cdf(0) 0, upper(0) 1, quantile(0) 0, upper quantile(1) 0");
    const double tail = mk_chi2_upper(k, k), quant = mk_chi2_quantile_upper(k, k);
    const double tref = (double)((long double)k * 0.5L * (-0.57721566490153286061L - logl((long double)k) + logl(2)));
    CHECK(mk_chi2_cdf(1, k) == 1 && tail == tref && quant > 0 && quant < 1 && mk_chi2_upper(quant, k) == k,
          "chi-square of k 2^-1074: upper(2^-1074) %a, (k / 2) E1(x / 2) %a; upper quantile(2^-1074) %.17g, its upper tail back %a", tail, tref, quant, mk_chi2_upper(quant, k));
}
int main(void)
{
    signgam = 7;
    fam lg = {0}, P = {0}, Q = {0}, nc = {0}, nq = {0}, c2l = {0}, c2u = {0}, tc = {0}, tcs = {0}, tq = {0};
    FILE *in = fopen("test/data/dist_ref.txt", "r");
    CHECK(in != NULL, "test/data/dist_ref.txt read");
    if (!in) return wrong;
    char l[512];
    int zeros = 1;
    while (fgets(l, sizeof l, in)) {
        l[strcspn(l, "\n")] = 0;
        char fm[8], s1[64], s2[64], s3[64], s4[64];
        const int n = sscanf(l, "%7s %63s %63s %63s %63s", fm, s1, s2, s3, s4);
        if (n < 3) continue;
        const double a = strtod(s1, 0), b = strtod(s2, 0);
        if (!strcmp(fm, "lg")) add(&lg, mk_lgamma(a), strtold(s2, 0), 4, l);
        else if (!strcmp(fm, "gp")) {
            const long double rp = strtold(s3, 0);
            add(&P, mk_gamma_p(a, b), rp, 8 * (1 + cond_gamma(a, b, rp)), l);
            if (strcmp(s4, "nan")) {
                const long double rq = strtold(s4, 0);
                add(&Q, mk_gamma_q(a, b), rq, 8 * (1 + cond_gamma(a, b, rq)), l);
            }
        } else if (!strcmp(fm, "nc")) add(&nc, mk_norm_cdf(a), strtold(s2, 0), 2, l);
        else if (!strcmp(fm, "nq")) {
            const long double r = strtold(s2, 0);
            if (r == 0) zeros &= mk_norm_quantile(a) == 0;
            else add(&nq, mk_norm_quantile(a), r, 4, l);
        } else if (!strcmp(fm, "c2")) {
            if (strcmp(s3, "upper")) add(&c2l, mk_chi2_quantile(b, a), strtold(s4, 0), 8, l);
            else add(&c2u, mk_chi2_quantile_upper(b, a), strtold(s4, 0), 8, l);
        } else if (!strcmp(fm, "tc")) {
            const long double r = strtold(s3, 0);
            add(&tc, mk_t_cdf(b, a), r, 8 * (1 + cond_t(a, b, r)) + 24 + (a > 100 ? 1.5 * (a + b * b) / (b * b) : 0), l);
            if (a <= 100) add(&tcs, mk_t_cdf(b, a), r, 8 * (1 + cond_t(a, b, r)) + 24, l);
        } else if (!strcmp(fm, "tq")) add(&tq, mk_t_quantile(b, a), strtold(s3, 0), 16, l);
    }
    fclose(in);
    ROW(lg, "log Gamma from 1e-300 to 1e300", "4");
    ROW(P, "P(a, x), a 0.001 to 1e5, down to 1e-300", "8 (1 + c), c = x f(x) / P");
    ROW(Q, "Q(a, x), a 0.001 to 1e5, down to 1e-300", "8 (1 + c), c = x f(x) / Q");
    ROW(nc, "Phi from -38 to 8.5", "2");
    ROW(nq, "Phi^-1 from the least subnormal to 1 - 2^-30", "4");
    CHECK(zeros, "Phi^-1(1/2) is 0");
    ROW(c2l, "chi-square quantiles, lower tail 1e-100 to 1/2, k 1 to 1e5", "8");
    ROW(c2u, "chi-square quantiles, upper tail 1e-100 to 1/2, k 1 to 1e5", "8");
    ROW(tc, "t cdf, nu 0.5 to 1e5, |t| 1e-8 to 1e150", "8 (1 + c) + 24, + 1.5 (nu + t^2) / t^2 past nu 100");
    ROW(tcs, "t cdf, nu 0.5 to 100", "8 (1 + c) + 24");
    ROW(tq, "t quantiles, nu 1 to 1000, tails 1e-300 to 0.4", "16");

    /* closed forms */
    {
        double w1 = 0, w2 = 0, w3 = 0, w4 = 0;
        for (double x = 1e-6; x <= 40; x *= 1.37) {
            w1 = fmax(w1, fabs(mk_gamma_p(1, x) + expm1(-x)) / -expm1(-x));
            w2 = fmax(w2, fabs(mk_gamma_q(1, x) - exp(-x)) / exp(-x));
            w3 = fmax(w3, fabs(mk_chi2_cdf(x, 2) + expm1(-x / 2)) / -expm1(-x / 2));
            w4 = fmax(w4, fabs(mk_chi2_upper(x, 2) - exp(-x / 2)) / exp(-x / 2));
        }
        CHECK(w1 <= 8 * DBL_EPSILON && w2 <= 8 * DBL_EPSILON, "P(1, x) = 1 - e^-x, Q = e^-x, x 1e-6 to 40: %.2f, %.2f eps", w1 / DBL_EPSILON, w2 / DBL_EPSILON);
        CHECK(w3 <= 8 * DBL_EPSILON && w4 <= 8 * DBL_EPSILON, "chi-square, 2 degrees: 1 - e^(-x/2) and e^(-x/2): %.2f, %.2f eps", w3 / DBL_EPSILON, w4 / DBL_EPSILON);
        double t1 = 0, t2 = 0;
        for (double t = -1; t <= 1; t += 1.0 / 64) {
            const long double f1 = 0.5L + atanl(t) / 3.14159265358979323846264338L, f2 = 0.5L + t / (2 * sqrtl(2 + (long double)t * t));
            t1 = fmax(t1, (double)(fabsl(mk_t_cdf(t, 1) - f1) / f1)), t2 = fmax(t2, (double)(fabsl(mk_t_cdf(t, 2) - f2) / f2));
        }
        CHECK(t1 <= 16 * DBL_EPSILON && t2 <= 16 * DBL_EPSILON, "t with 1 and 2 degrees against 1/2 + atan(t) / pi and 1/2 + t / 2 sqrt(2 + t^2): %.2f, %.2f eps", t1 / DBL_EPSILON, t2 / DBL_EPSILON);
        double lf = 0;
        long double fact = 0;
        for (int k = 1; k <= 170; k++) { /* log Gamma(k + 1) = log k! */
            fact += logl(k);
            lf = fmax(lf, (double)(fabsl(mk_lgamma(k + 1) - fact) / (fact > 0 ? fact : 1)));
        }
        CHECK(lf <= 4 * DBL_EPSILON && mk_lgamma(1) == 0 && mk_lgamma(2) == 0, "log Gamma(n + 1) = log n! to n 170: %.2f eps; log Gamma(1) and (2) exactly 0", lf / DBL_EPSILON);
        double pq = 0;
        for (int i = 0; i < 2000; i++) {
            const double a = exp(t_rand() * 8), x = a * exp(t_rand() * 2);
            pq = fmax(pq, fabs(mk_gamma_p(a, x) + mk_gamma_q(a, x) - 1));
        }
        CHECK(pq <= 4 * DBL_EPSILON, "P + Q = 1 to %.2f eps at 2000 random points", pq / DBL_EPSILON);
    }
    /* symmetries, bit for bit */
    {
        int sym = 1, tsym = 1, csym = 1;
        for (int k = 1; k < 512; k++) {
            const double p = k / 1024.0;
            sym &= mk_norm_quantile(1 - p) == -mk_norm_quantile(p);
            tsym &= mk_t_quantile(1 - p, 7.5) == -mk_t_quantile(p, 7.5);
        }
        for (double x = -9; x <= 9; x += 0.125) csym &= mk_t_cdf(x, 3) == 1 - mk_t_cdf(-x, 3) || mk_t_cdf(-x, 3) == 1 - mk_t_cdf(x, 3);
        CHECK(sym && tsym, "Phi^-1(1 - p) = -Phi^-1(p) and the same for t, p = k/1024, bit for bit");
        CHECK(csym, "t cdf: F(-t) = 1 - F(t) as rounded");
        int inf = 1;
        for (double t = -5; t <= 5; t += 0.25) inf &= mk_t_cdf(t, INFINITY) == mk_norm_cdf(t) && mk_t_quantile((t + 5.25) / 10.5, INFINITY) == mk_norm_quantile((t + 5.25) / 10.5);
        CHECK(inf, "nu INFINITY: the normal's cdf and quantile, bit for bit");
    }
    /* ends and refusals */
    CHECK(mk_norm_cdf(0) == 0.5 && mk_norm_cdf(-INFINITY) == 0 && mk_norm_cdf(INFINITY) == 1 && isnan(mk_norm_cdf(NAN)), "Phi: 0, the infinities, NaN");
    CHECK(mk_norm_quantile(0) == -INFINITY && mk_norm_quantile(1) == INFINITY && isnan(mk_norm_quantile(-0.1)) && isnan(mk_norm_quantile(1.1)) && isnan(mk_norm_quantile(NAN)),
          "Phi^-1: 0 and 1 the infinities; outside [0, 1] and NaN refused");
    CHECK(isnan(mk_lgamma(0)) && isnan(mk_lgamma(-1.5)) && isnan(mk_lgamma(NAN)) && mk_lgamma(INFINITY) == INFINITY && mk_lgamma(1e308) == INFINITY,
          "log Gamma: 0, below 0, NaN refused; INFINITY and 1e308 (past the range) INFINITY");
    CHECK(fabs(mk_lgamma(DBL_TRUE_MIN) + log(DBL_TRUE_MIN)) <= 4 * DBL_EPSILON * -log(DBL_TRUE_MIN), "log Gamma of the least subnormal: -log x");
    CHECK(mk_gamma_p(2, 0) == 0 && mk_gamma_q(2, 0) == 1 && mk_gamma_p(2, INFINITY) == 1 && mk_gamma_q(2, INFINITY) == 0, "P and Q at 0 and INFINITY");
    CHECK(isnan(mk_gamma_p(0, 1)) && isnan(mk_gamma_p(-1, 1)) && isnan(mk_gamma_p(1, -1)) && isnan(mk_gamma_q(NAN, 1)) && isnan(mk_gamma_q(1, NAN)) &&
          isnan(mk_gamma_p(0x1p41, 1)) && isnan(mk_gamma_p(INFINITY, 1)), "P and Q: a <= 0, x < 0, NaN, a past 2^40 refused");
    {
        const double a = 0x1p40, p = mk_gamma_p(a, a), q = mk_gamma_q(a, a + 1e7);
        CHECK(p > 0.4999 && p < 0.5001 && q > 0 && q < 1, "a = 2^40 taken: P(a, a) %.6f, Q(a, a + 1e7) %.3g", p, q);
    }
    CHECK(mk_gamma_p_inv(3, 0) == 0 && mk_gamma_p_inv(3, 1) == INFINITY && mk_gamma_q_inv(3, 0) == INFINITY && mk_gamma_q_inv(3, 1) == 0 &&
          mk_chi2_quantile(0, 4) == 0 && mk_chi2_quantile_upper(0, 4) == INFINITY, "the gamma and chi-square quantiles at 0 and 1");
    CHECK(isnan(mk_gamma_p_inv(3, -0.1)) && isnan(mk_gamma_p_inv(3, 1.5)) && isnan(mk_gamma_q_inv(0, 0.5)) && isnan(mk_chi2_quantile(0.5, -1)) && isnan(mk_chi2_quantile_upper(NAN, 2)),
          "the quantiles refuse p outside [0, 1], NaN, k or a <= 0");
    CHECK(mk_gamma_p_inv(0.5, 1e-200) == 0 && mk_chi2_quantile(1e-300, 1) == 0, "quantiles below the least double: 0 (P(1/2, x) = 1e-200 at x 7.9e-401)");
    {
        double prev = -1;
        int mono = 1;
        for (double p = 1e-12; p < 1; p = p < 0.5 ? p * 3 : 1 - (1 - p) / 3) {
            const double x = mk_chi2_quantile(p, 7);
            mono &= x > prev;
            prev = x;
            if (1 - p < 1e-12) break;
        }
        CHECK(mono, "chi-square quantiles rise with p, 1e-12 to 1 - 1e-12");
    }
    CHECK(mk_chi2_cdf(-1, 3) == 0 && mk_chi2_upper(-1, 3) == 1 && isnan(mk_chi2_cdf(1, 0)) && isnan(mk_chi2_cdf(NAN, 3)), "chi-square: x < 0 is 0; k 0 and NaN refused");
    CHECK(mk_t_cdf(0, 5) == 0.5 && mk_t_cdf(-INFINITY, 5) == 0 && mk_t_cdf(INFINITY, 5) == 1 && mk_t_quantile(0.5, 5) == 0 && mk_t_quantile(0, 5) == -INFINITY && mk_t_quantile(1, 5) == INFINITY,
          "t: 0 and the infinities, both ways");
    CHECK(isnan(mk_t_cdf(1, 0)) && isnan(mk_t_cdf(1, -2)) && isnan(mk_t_cdf(NAN, 2)) && isnan(mk_t_cdf(1, 0x1p42)) && isnan(mk_t_quantile(0.3, NAN)) && isnan(mk_t_quantile(-0.3, 2)),
          "t: nu <= 0, NaN, past 2^41 (not INFINITY) refused; p outside [0, 1]");
    CHECK(mk_t_quantile(1e-310, 1) == -INFINITY || mk_t_quantile(1e-310, 1) < -1e308, "t quantile past the largest double: -INFINITY (%.3g)", mk_t_quantile(1e-310, 1));
    {   /* the 0.975 points every table prints, to their 3 decimals */
        const double tab[] = {12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228};
        int ok = 1;
        for (int k = 1; k <= 10; k++) ok &= fabs(mk_t_quantile(0.975, k) - tab[k - 1]) < 0.0005;
        const double c95[] = {3.841, 5.991, 7.815, 9.488, 11.070};
        for (int k = 1; k <= 5; k++) ok &= fabs(mk_chi2_quantile(0.95, k) - c95[k - 1]) < 0.0005;
        CHECK(ok && fabs(mk_norm_quantile(0.975) - 1.959964) < 5e-7, "the printed tables' 0.975 points of t (1 to 10 degrees), 0.95 of chi-square (1 to 5), 1.959964");
    }
    {
        signgam = 7;
        volatile double s = mk_lgamma(0.5) + mk_lgamma(-0.0 + 3.5) + mk_gamma_p(2.5, 1) + mk_gamma_q(30, 31) + mk_chi2_quantile(0.3, 3) +
                            mk_chi2_quantile_upper(0.01, 50) + mk_t_cdf(-2, 7) + mk_t_quantile(0.01, 3.5) + mk_norm_cdf(-3) + mk_norm_quantile(0.2);
        CHECK(signgam == 7 && isfinite(s), "signgam untouched by every call: none goes through the C library's lgamma");
    }
    {   /* references in binary128 (checked against MPFR); arguments through volatile so
           nothing folds at compile time */
        volatile double a1 = 10.5, x1 = 1e-15, a3 = 0x1p-50, x3 = 0x1.7ffffffffffffp+0, a4 = 5e-4, p4 = 0.75, q5 = 0x1.42ea7ec7fe8cp-3, k5 = 2 * 0x1.383d23b2a0203p+0;
        volatile double p6 = 0.4999, n6 = 5, t7 = -0x1.29a3e514fd64cp+69, n7 = 15;
        const double r1 = 2.657505021760609177056527e-165, r4 = 7.4477271582906820557366e-251, r5 = 4.371405630539406316110995;
        const double r6 = -0.0002634305560701855145424707, r7 = 1.89887252722579554640963e-305;
        const double v1 = mk_gamma_p(a1, x1), v3 = mk_gamma_p(a3, x3), v4 = mk_gamma_p_inv(a4, p4), v5 = mk_chi2_quantile_upper(q5, k5);
        const double v6 = mk_t_quantile(p6, n6), v7 = mk_t_cdf(t7, n7);
        CHECK(fabs(v1 - r1) <= 92 * DBL_EPSILON * r1, "P(10.5, 1e-15) (a >= 10, x << a) within 8 (1 + c) = 92 eps: %.2f eps", fabs(v1 - r1) / r1 / DBL_EPSILON);
        CHECK(v3 <= 1, "P(2^-50, 1.5 - 2^-52) not past 1: 1 + %.3g", v3 - 1);
        CHECK(fabs(v4 - r4) <= 1e-12 * r4, "P^-1(5e-4, 0.75) = 7.4477e-251 (a bracket over many binades): %.17g", v4);
        CHECK(fabs(v5 - r5) <= 5 * DBL_EPSILON * r5, "chi-square upper quantile, k 2.44, q 0.158, within 5 eps: %.2f eps", fabs(v5 - r5) / r5 / DBL_EPSILON);
        CHECK(fabs(v6 - r6) <= 10 * DBL_EPSILON * fabs(r6), "t quantile p 0.4999, nu 5 (near p = 1/2) within 10 eps: %.2f eps", fabs(v6 - r6) / fabs(r6) / DBL_EPSILON);
        CHECK(fabs(v7 - r7) <= 152 * DBL_EPSILON * r7, "t cdf at -1.1e21, nu 15 (under 2^-1000) within 8 (1 + c) + 24 = 152 eps: %.2f eps", fabs(v7 - r7) / r7 / DBL_EPSILON);
    }
    {   /* the three points where fuzzing found the largest errors against the stated bounds, each against an MPFR
           reference made as test/data/dist_ref.txt's were (600 and 1200 bits agree to 30 digits) */
        volatile double x1 = 0x1.ffffc0e2fb42dp+0, nu2 = 0x1.32e20865307ecp+4, t2 = -0x1.a5f37a9b77112p+0, nu3 = 0x1.2bdd7ae272092p-30, p3 = 0x1.000001df6ccedp-1;
        const long double r1 = 1.353357923484728563759438872003e-01L, r2 = 5.779314550747938009355237431306e-02L, r3 = 4.532356430171048277971605968030e+39L;
        const double c1 = cond_gamma(1, x1, r1), c2 = cond_t(nu2, t2, r2);
        const double e1 = (double)(fabsl(mk_gamma_q(1, x1) - r1) / r1 / DBL_EPSILON), e1c = (double)(fabsl(mk_chi2_upper(2 * x1, 2) - r1) / r1 / DBL_EPSILON);
        const double e2 = (double)(fabsl(mk_t_cdf(t2, nu2) - r2) / r2 / DBL_EPSILON), e3 = (double)(fabsl(mk_t_quantile(p3, nu3) - r3) / r3);
        CHECK(e1 <= 10 * (1 + c1) && e1c <= 10 * (1 + c1), "Q(1, x) just under the switch x = a + 1 = 2, and the chi-square upper tail at k 2 and 2x, within 10 (1 + c) eps: %.2f and %.2f (1 + c)",
              e1 / (1 + c1), e1c / (1 + c1));
        CHECK(e2 <= 2.5 * (8 * (1 + c2) + 24), "t cdf at nu 19.2, t -1.65, where the two fractions meet, within 2.5 times 8 (1 + c) + 24 eps: %.2f times", e2 / (8 * (1 + c2) + 24));
        CHECK(e3 <= 1e-5, "t quantile near p = 1/2 (p - 1/2 5.6e-8) at nu 1.1e-9, t 4.5e39, within 1e-5: %.2g", e3);
    }
    range_rows();
    return wrong;
}
