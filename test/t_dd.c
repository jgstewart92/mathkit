/* mk_dd.h: the error-free transforms checked exactly in 128-bit integers; each operation against references computed
   apart in GNU MPFR at 2400 bits (test/data/dd_ref.txt: the inputs and the exact result as three doubles r0 + r1 + r2,
   each the nearest double to what is left; the papers' hard cases first, then random normalized pairs over 2^-300 to
   2^300 of both signs, a third of the sums near cancellation); the sums and dot products against exact integer sums.
   Run from the tree's root (check.sh does). */
#include "../include/mk_dd.h"
#include "../include/mk_rng.h"
#include "t.h"
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

__extension__ typedef __int128 i128;

static const double U = 0x1p-53, U2 = 0x1p-106;

/* v = m 2^e, m an odd integer (0 for v = 0): e is v's lowest bit */
static void t_me(double v, long long *m, int *e)
{
    if (v == 0) { *m = 0, *e = 0; return; }
    int k;
    const double f = frexp(v, &k);
    *m = (long long)ldexp(f, 53), *e = k - 53;
    while (*m % 2 == 0) *m /= 2, ++*e;
}
/* sum of n doubles exactly, as an integer multiple of 2^e0 (every term's lowest bit at or above e0; the span under 2^70) */
static i128 t_exact(const double *v, int n, int e0)
{
    i128 s = 0;
    for (int k = 0; k < n; k++) {
        long long m;
        int e;
        t_me(v[k], &m, &e);
        if (m) s += (i128)m * ((i128)1 << (e - e0)); /* a multiply: a negative m shifted is undefined */
    }
    return s;
}
static int t_lowexp(const double *v, int n)
{
    int lo = 1 << 20;
    for (int k = 0; k < n; k++) {
        long long m;
        int e;
        t_me(v[k], &m, &e);
        if (m && e < lo) lo = e;
    }
    return lo;
}
static double t_rd(int emin, int emax) /* random significand, exponent in [emin, emax], random sign */
{
    const double f = 1.5 + 0.5 * t_rand();
    const int e = emin + (int)((0.5 + 0.5 * t_rand()) * (emax - emin + 1));
    const double v = ldexp(f, e > emax ? emax : e);
    return t_rand() < 0 ? -v : v;
}
static int t_normal(mk_dd z)
{
    if (z.lo == 0) return 1;
    int e;
    frexp(z.hi, &e);
    return z.hi + z.lo == z.hi && fabs(z.lo) <= ldexp(1, e - 54);
}
static int t_same(double a, double b) { return a == b && signbit(a) == signbit(b); }
static int t_samedd(mk_dd a, mk_dd b) { return (t_same(a.hi, b.hi) || (isnan(a.hi) && isnan(b.hi))) && t_same(a.lo, b.lo); }

/* the exact integer value of an mk_dd whose words are integers */
static i128 t_ival(mk_dd z) { return (i128)z.hi + (i128)z.lo; }
static double t_i2d(i128 v) { return (double)v; } /* rounded to nearest */
/* the header's words on hi for an exact integer sum S and the pair's error bound eb: where eb is under half an ulp,
   hi one of the two doubles next to S (or S itself); and the nearest unless S lies within eb of a midpoint. Adds the
   cases judged to *nf and *nr and the ones that hold to *okf and *okr. */
static void t_round(double hi, i128 S, double eb, long *nf, long *okf, long *nr, long *okr)
{
    const double r = t_i2d(S);
    if ((i128)r == S) {
        if (eb < 0.5 * fabs(r) * 0x1p-53) ++*nf, ++*nr, *okf += hi == r, *okr += hi == r;
        return;
    }
    const double o = nextafter(r, (i128)r < S ? INFINITY : -INFINITY), lo = r < o ? r : o, up = r < o ? o : r;
    if (!(eb < 0.5 * (up - lo))) return;
    ++*nf, *okf += hi == lo || hi == up;
    const i128 mid = ((i128)lo + (i128)up) / 2, dm = S > mid ? S - mid : mid - S;
    if ((double)dm > eb * (1 + 0x1p-40)) ++*nr, *okr += hi == r;
}

int main(void)
{
    /* the error-free transforms, exactly */
    {
        long bad_s = 0, bad_f = 0, bad_p = 0, n = 0, nf = 0, big = 0;
        for (int i = 0; i < 100000; i++) {
            const double a = t_rd(-40, 40);
            int ea;
            frexp(a, &ea);
            const double b = t_rd(ea - 60, ea + 60);
            const mk_dd s = mk_two_sum(a, b);
            const double v[4] = {a, b, s.hi, s.lo};
            const int e0 = t_lowexp(v, 4);
            const double vin[2] = {a, b}, vout[2] = {s.hi, s.lo};
            if (s.hi != a + b || t_exact(vin, 2, e0) != t_exact(vout, 2, e0)) bad_s++;
            n++, big += fabs(b) > fabs(a);
            if (fabs(a) >= fabs(b)) {
                const mk_dd f = mk_fast_two_sum(a, b);
                const double vf[2] = {f.hi, f.lo};
                const double w[4] = {a, b, f.hi, f.lo};
                const int e1 = t_lowexp(w, 4);
                if (f.hi != a + b || t_exact(vin, 2, e1) != t_exact(vf, 2, e1)) bad_f++;
                nf++;
            }
            /* a product over 2^-969 */
            const double x = t_rd(-200, 200), y = t_rd(-200, 200);
            const mk_dd p = mk_two_prod(x, y);
            long long mx, my, mp, mq;
            int ex, ey, ep, eq;
            t_me(x, &mx, &ex), t_me(y, &my, &ey), t_me(p.hi, &mp, &ep), t_me(p.lo, &mq, &eq);
            const int e2 = ex + ey;
            const i128 want = (i128)mx * my, got = (i128)mp * ((i128)1 << (ep - e2)) + (mq ? (i128)mq * ((i128)1 << (eq - e2)) : 0);
            if (p.hi != x * y || want != got) bad_p++;
        }
        CHECK(bad_s == 0, "mk_two_sum: s = fl(a + b) and s + e = a + b exactly, %ld pairs (%ld with |b| > |a|), b within 2^60 of a either way: %ld wrong", n, big, bad_s);
        CHECK(bad_f == 0, "mk_fast_two_sum: the same exactly where |a| >= |b|, %ld pairs: %ld wrong", nf, bad_f);
        CHECK(bad_p == 0, "mk_two_prod: p = fl(a b) and p + e = a b exactly, %ld products over 2^-400: %ld wrong", n, bad_p);
        const mk_dd z = mk_two_sum(0x1p-1074, -0x1p-1074), w = mk_two_prod(0, -3);
        CHECK(z.hi == 0 && z.lo == 0 && w.hi == 0 && w.lo == 0, "mk_two_sum of opposite subnormals and mk_two_prod by 0: zeros");
    }
    /* each operation against the MPFR references */
    {
        FILE *in = fopen("test/data/dd_ref.txt", "r");
        CHECK(in != NULL, "test/data/dd_ref.txt read");
        if (!in) return wrong;
        const char *ops[] = {"add", "mul", "div", "sqrt", "addd", "muld", "divd"};
        const char *names[] = {"mk_dd_add", "mk_dd_mul", "mk_dd_div", "mk_dd_sqrt", "mk_dd_add_d", "mk_dd_mul_d", "mk_dd_div_d"};
        /* the bounds proved, in u^2, and the test's resolution (the error is formed in long double: within 0.003 u^2) */
        const double bound[7] = {3 / (1 - 4 * U), 4, 15 + 56 * U, 25.0 / 8, 2, 2, 3}, res = 0.01;
        /* the hard cases of the papers, in file order: the errors they print (Joldes, Muller and Popescu 2017; Muller
           and Rideau 2022) */
        const char *hop[] = {"add", "add", "mul", "mul", "div", "addd", "muld", "divd"};
        const double hpub[] = {2.25, 3.0, 3.997, 3.936, 8.465, 2.0, 1.984, 2.9516};
        double worst[7] = {0}, hard[8] = {0};
        long cnt[7] = {0}, notnorm[7] = {0}, subsame = 0, nsub = 0;
        int nh = 0;
        char op[16], s[7][64];
        static_assert(LDBL_MANT_DIG >= 64, "a long double of 64 bits at least");
        while (fscanf(in, "%15s %63s %63s %63s %63s %63s %63s %63s", op, s[0], s[1], s[2], s[3], s[4], s[5], s[6]) == 8) {
            double v[7];
            for (int k = 0; k < 7; k++) v[k] = strtod(s[k], 0);
            const mk_dd x = {v[0], v[1]}, y = {v[2], v[3]};
            int o = 0;
            while (o < 7 && strcmp(op, ops[o])) o++;
            if (o == 7) continue;
            mk_dd z;
            switch (o) {
            case 0: z = mk_dd_add(x, y); break;
            case 1: z = mk_dd_mul(x, y); break;
            case 2: z = mk_dd_div(x, y); break;
            case 3: z = mk_dd_sqrt(x); break;
            case 4: z = mk_dd_add_d(x, y.hi); break;
            case 5: z = mk_dd_mul_d(x, y.hi); break;
            default: z = mk_dd_div_d(x, y.hi); break;
            }
            if (o == 0) {
                const mk_dd d = mk_dd_sub(x, mk_dd_neg(y));
                nsub++, subsame += t_samedd(d, z);
            }
            const long double e = (long double)(z.hi - v[4]) + (long double)z.lo - (long double)v[5] - (long double)v[6];
            const long double r = (long double)v[4] + (long double)v[5];
            const double rel = r != 0 ? (double)(fabsl(e) / fabsl(r)) / U2 : (z.hi == 0 && z.lo == 0 ? 0 : INFINITY);
            cnt[o]++, notnorm[o] += !t_normal(z);
            if (rel > worst[o]) worst[o] = rel;
            if (nh < 8 && !strcmp(op, hop[nh])) hard[nh++] = rel;
        }
        fclose(in);
        for (int o = 0; o < 7; o++) {
            CHECK(cnt[o] >= 100 && worst[o] <= bound[o] + res, "%s: largest relative error %.4f u^2 over %ld cases, within the bound %.4f u^2 proved", names[o], worst[o], cnt[o], bound[o]);
            CHECK(notnorm[o] == 0, "%s: every result normalized (hi + lo rounds to hi, |lo| <= ulp(hi) / 2): %ld not", names[o], notnorm[o]);
        }
        CHECK(nsub == cnt[0] && subsame == nsub, "mk_dd_sub(x, -y) = mk_dd_add(x, y) bit for bit, %ld of %ld", subsame, nsub);
        for (int k = 0; k < 8; k++)
            CHECK(nh == 8 && fabs(hard[k] - hpub[k]) <= res, "%s hard case %d: relative error %.4f u^2, the papers' %.4f (the algorithm as printed)", hop[k], k, hard[k], hpub[k]);
    }
    /* non-finite values and zeros */
    {
        const mk_dd one = {1, 0}, inf = {INFINITY, 0}, ninf = {-INFINITY, 0}, nan = {(double)NAN, 0}, zero = {0, 0}, big = {DBL_MAX, 0};
        mk_dd z = mk_dd_add(inf, one);
        CHECK(z.hi == INFINITY && z.lo == 0, "mk_dd_add: inf + 1 is (inf, 0)");
        z = mk_dd_add_d(one, INFINITY);
        CHECK(z.hi == INFINITY && z.lo == 0, "mk_dd_add_d: 1 + inf is (inf, 0)");
        z = mk_dd_add(inf, ninf);
        CHECK(isnan(z.hi) && z.lo == 0, "mk_dd_add: inf + -inf is (NaN, 0)");
        z = mk_dd_add(big, big);
        CHECK(z.hi == INFINITY && z.lo == 0, "mk_dd_add: an overflow gives (inf, 0)");
        z = mk_dd_mul((mk_dd){1e200, 0}, (mk_dd){-1e200, 0});
        CHECK(z.hi == -INFINITY && z.lo == 0, "mk_dd_mul: an overflow gives (-inf, 0)");
        z = mk_dd_mul(inf, zero);
        CHECK(isnan(z.hi) && z.lo == 0, "mk_dd_mul: inf times 0 is (NaN, 0)");
        z = mk_dd_div(one, zero);
        CHECK(z.hi == INFINITY && z.lo == 0, "mk_dd_div: 1 / 0 is (inf, 0)");
        z = mk_dd_div(zero, zero);
        CHECK(isnan(z.hi) && z.lo == 0, "mk_dd_div: 0 / 0 is (NaN, 0)");
        z = mk_dd_div_d(one, 0);
        CHECK(z.hi == INFINITY && z.lo == 0, "mk_dd_div_d: 1 / 0 is (inf, 0)");
        z = mk_dd_mul_d(nan, 2);
        CHECK(isnan(z.hi) && z.lo == 0, "mk_dd_mul_d: NaN times 2 is (NaN, 0)");
        z = mk_dd_sqrt((mk_dd){-1, 0});
        CHECK(isnan(z.hi) && z.lo == 0, "mk_dd_sqrt: of -1 is (NaN, 0)");
        z = mk_dd_sqrt(inf);
        CHECK(z.hi == INFINITY && z.lo == 0, "mk_dd_sqrt: of inf is (inf, 0)");
        z = mk_dd_sqrt((mk_dd){-0.0, 0});
        CHECK(t_same(z.hi, -0.0) && z.lo == 0, "mk_dd_sqrt: of -0 is (-0, 0)");
        const mk_dd nz = {-0.0, 0}, pone = {1, 0};
        const mk_dd z1 = mk_dd_add(nz, nz), z2 = mk_dd_add_d(nz, -0.0), z3 = mk_dd_mul(nz, pone), z4 = mk_dd_mul_d(pone, -0.0), z5 = mk_dd_div(nz, pone), z6 = mk_dd_div_d(nz, 2), z7 = mk_dd_sub(nz, (mk_dd){0.0, 0});
        CHECK(t_same(z1.hi, -0.0) && t_same(z2.hi, -0.0) && t_same(z3.hi, -0.0) && t_same(z4.hi, -0.0) && t_same(z5.hi, -0.0) && t_same(z6.hi, -0.0) && t_same(z7.hi, -0.0) && z1.lo == 0 && z5.lo == 0,
              "a zero result keeps IEEE's sign: -0 + -0, -0 + -0 (a double), -0 times 1, 1 times -0, -0 / 1, -0 / 2, -0 - +0 all -0");
        z = mk_dd_sqrt((mk_dd){4, 0});
        CHECK(z.hi == 2 && z.lo == 0, "mk_dd_sqrt: of 4 is (2, 0)");
        z = mk_dd_div((mk_dd){1, 0}, (mk_dd){3, 0});
        const mk_dd t = mk_dd_mul_d(z, 3);
        CHECK(t.hi == 1 && fabs(t.lo) <= 4 * U2, "mk_dd_div then mk_dd_mul_d: (1 / 3) 3 = 1 within 4 u^2 (lo %a)", t.lo);
        /* dividends under 2^-969, quotients far over it: against the same division with both operands times 2^200 */
        static const double xs[] = { 0x1.3456789abcdefp-1000, 0x1.3456789abcdefp-1040, 0x1.fffffffffffffp-970, -0x1p-1074 };
        const mk_dd y = { 0x1.9876543210fedp-100, 0x1.234p-160 };
        double wq = 0, wd = 0;
        for (int k = 0; k < 4; k++) {
            const mk_dd x = { xs[k], 0 }, q = mk_dd_div(x, y), q2 = mk_dd_div((mk_dd){ x.hi * 0x1p200, 0 }, (mk_dd){ y.hi * 0x1p200, y.lo * 0x1p200 });
            const mk_dd r = mk_dd_div_d(x, y.hi), r2 = mk_dd_div_d((mk_dd){ x.hi * 0x1p200, 0 }, y.hi * 0x1p200);
            const double eq = fabs((q.hi - q2.hi) + (q.lo - q2.lo)) / fabs(q2.hi) / U2, ed = fabs((r.hi - r2.hi) + (r.lo - r2.lo)) / fabs(r2.hi) / U2;
            if (!(eq <= wq)) wq = isnan(eq) ? INFINITY : eq; /* a NaN stays the worst */
            if (!(ed <= wd)) wd = isnan(ed) ? INFINITY : ed;
        }
        CHECK(wq <= 2 * 15.01 && wd <= 2 * 3.01, "mk_dd_div and mk_dd_div_d: dividends 2^-1000, 2^-1040, just under 2^-969 and -2^-1074 by 1.6 2^-100 within twice the bounds of the same divisions times 2^200 (%.3g and %.3g u^2)", wq, wd);
    }
    /* sums and dot products: integer data, so every word is an integer and the exact sum is a 128-bit integer */
    {
        enum { NC = 60 };
        long okb = 0, okr = 0, nr = 0, okf = 0, nf = 0, okdb = 0, okdr = 0, ndr = 0, okdf = 0, ndf = 0, dd_hit = 0, nm_hit = 0, nhard = 0;
        double wbound = 0, wdbound = 0, cmax = 0;
        for (int c = 0; c < NC; c++) {
            const long n = c < 20 ? 1000 : c < 40 ? 100 : 20000;
            double *x = malloc(sizeof *x * (size_t)n), *y = malloc(sizeof *y * (size_t)n);
            if (!x || !y) { CHECK(0, "memory"); return wrong; }
            /* 53-bit integers times 2^0 .. 2^50; in four of five sets all but a few cancel in pairs, those few times
               2^0 .. 2^10 only: condition numbers sum |x| / |sum x| from 1 to about 2^60 */
            const long keep = c % 5 == 0 ? n : 1 + c % 7;
            const int ek = c % 5 == 0 ? 50 : 10;
            long i = 0;
            for (; i < keep; i++) {
                const double rm = t_rand(), re = t_rand(), rs = t_rand();
                x[i] = ldexp(floor(ldexp(1.5 + 0.5 * rm, 52)), (int)((0.5 + 0.5 * re) * ek)) * (rs < 0 ? -1 : 1);
            }
            for (; i + 1 < n; i += 2) {
                const double rm = t_rand(), re = t_rand(), rs = t_rand();
                x[i] = ldexp(floor(ldexp(1.5 + 0.5 * rm, 52)), (int)((0.5 + 0.5 * re) * 50)) * (rs < 0 ? -1 : 1);
                x[i + 1] = -x[i];
            }
            for (; i < n; i++) {
                const double rm = t_rand(), re = t_rand();
                x[i] = ldexp(floor(ldexp(1.5 + 0.5 * rm, 52)), (int)((0.5 + 0.5 * re) * ek));
            }
            for (i = n - 1; i > 0; i--) { /* shuffled */
                const long j = (long)((0.5 + 0.5 * t_rand()) * (double)(i + 1)) % (i + 1);
                const double t = x[i];
                x[i] = x[j], x[j] = t;
            }
            i128 S = 0, sabs = 0, part = 0;
            for (long i = 0; i < n; i++) {
                S += (i128)x[i];
                part += S < 0 ? -S : S;
                sabs += x[i] < 0 ? -(i128)x[i] : (i128)x[i];
            }
            {
                const double cn = S != 0 ? (double)sabs / fabs((double)S) : INFINITY;
                if (cn > cmax) cmax = cn;
            }
            const mk_dd z = mk_dd_sum(x, n);
            const i128 err = t_ival(z) - S;
            const double eb = 2 * U2 * (double)part * (1 + 1e-9), ea = (double)(err < 0 ? -err : err);
            okb += ea <= eb;
            if (eb > 0 && ea / eb > wbound) wbound = ea / eb;
            /* the double result: faithful where the bound is under half an ulp, the nearest away from a midpoint */
            const double sd = t_i2d(S);
            t_round(z.hi, S, eb, &nf, &okf, &nr, &okr);
            mk_sum ns = {0, 0};
            for (long i = 0; i < n; i++) mk_sum_add(&ns, x[i]);
            if (mk_sum_value(&ns) != sd) nhard++, dd_hit += z.hi == sd;
            nm_hit += mk_sum_value(&ns) == sd;
            /* dot: 50-bit x times 51-bit y, products to 2^101, rounded; pairs cancel as above, the few kept of 11 bits
               each (in the sets without cancellation all of 50 and 51) */
            const int bx = c % 5 == 0 ? 49 : 10, by = c % 5 == 0 ? 50 : 10;
            for (i = 0; i < keep; i++) {
                x[i] = floor(ldexp(1.5 + 0.5 * t_rand(), bx));
                const double ry = t_rand(), rs = t_rand();
                y[i] = floor(ldexp(1.5 + 0.5 * ry, by)) * (rs < 0 ? -1 : 1);
            }
            for (; i + 1 < n; i += 2) {
                x[i] = floor(ldexp(1.5 + 0.5 * t_rand(), 49));
                const double ry = t_rand(), rs = t_rand();
                y[i] = floor(ldexp(1.5 + 0.5 * ry, 50)) * (rs < 0 ? -1 : 1);
                x[i + 1] = x[i], y[i + 1] = -y[i];
            }
            for (; i < n; i++) x[i] = floor(ldexp(1.5 + 0.5 * t_rand(), bx)), y[i] = floor(ldexp(1.5 + 0.5 * t_rand(), by));
            for (i = n - 1; i > 0; i--) {
                const long j = (long)((0.5 + 0.5 * t_rand()) * (double)(i + 1)) % (i + 1);
                const double t = x[i], u = y[i];
                x[i] = x[j], x[j] = t, y[i] = y[j], y[j] = u;
            }
            i128 D = 0, dpart = 0;
            for (long i = 0; i < n; i++) {
                D += (i128)x[i] * (i128)y[i];
                dpart += D < 0 ? -D : D;
            }
            const mk_dd d = mk_dd_dot(x, y, n);
            const i128 derr = t_ival(d) - D;
            const double db = 3 / (1 - 4 * U) * U2 * (double)dpart * (1 + 1e-9), da = (double)(derr < 0 ? -derr : derr);
            okdb += da <= db;
            if (db > 0 && da / db > wdbound) wdbound = da / db;
            t_round(d.hi, D, db, &ndf, &okdf, &ndr, &okdr);
            free(x), free(y);
        }
        CHECK(okb == NC, "mk_dd_sum: error within 2 u^2 sum_k |S_k| (the partial sums) on %ld of %d sums, n 100 to 20000, condition numbers to %.1e (the largest share of it %.2e)", okb, NC, cmax, wbound);
        CHECK(nf > 10 && okf == nf, "mk_dd_sum: hi next to the exact sum where that bound is under half an ulp: %ld of %ld", okf, nf);
        CHECK(nr > 10 && okr == nr, "mk_dd_sum: hi the exact sum rounded to nearest there unless it lies within the bound of a midpoint: %ld of %ld", okr, nr);
        CHECK(nhard > 0 && dd_hit == nhard, "mk_dd_sum: rounded right on all %ld sums where mk_sum (Neumaier) is not (mk_sum right on %ld of %d)", nhard, nm_hit, NC);
        CHECK(okdb == NC, "mk_dd_dot: error within 3 u^2 / (1 - 4 u) sum_k |S_k| on %ld of %d dot products (the largest share %.2e)", okdb, NC, wdbound);
        CHECK(ndf > 10 && okdf == ndf, "mk_dd_dot: hi next to the exact dot product where that bound is under half an ulp: %ld of %ld", okdf, ndf);
        CHECK(ndr > 10 && okdr == ndr, "mk_dd_dot: hi the exact dot product rounded to nearest there unless it lies within the bound of a midpoint: %ld of %ld", okdr, ndr);
        {
            const double mid[4] = {0x1p106, 0x1p53, 3, -3}; /* 2^106 + 2^53: a midpoint, the bound 8 */
            const mk_dd z = mk_dd_sum(mid, 4);
            CHECK(z.hi == 0x1p106 + 0x1p54 && z.lo == -0x1p53 + 1, "mk_dd_sum(2^106, 2^53, 3, -3) = (2^106 + 2^54, -2^53 + 1): next to the midpoint 2^106 + 2^53, not the nearest (as the header says)");
        }
        const double one[3] = {1, (double)NAN, 2}, infs[2] = {INFINITY, -INFINITY};
        const mk_dd e = mk_dd_sum(one, 0), f = mk_dd_sum(one, 3), g = mk_dd_sum(infs, 1), h = mk_dd_sum(infs, 2);
        CHECK(e.hi == 0 && e.lo == 0 && isnan(f.hi) && g.hi == INFINITY && g.lo == 0 && isnan(h.hi),
              "mk_dd_sum: n 0 gives (0, 0); a NaN term NaN; inf (inf, 0); inf and -inf NaN");
    }
    return wrong;
}
