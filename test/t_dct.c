#include "../include/mk_dct.h"
#include "t.h"
#include <float.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static const char *tname[9] = {"", "DCT-I", "DCT-II", "DCT-III", "DCT-IV", "DST-I", "DST-II", "DST-III", "DST-IV"};
#define PI_L 3.14159265358979323846264338327950288L

/* the definition in long double, its angles pi m / (4 q) reduced in integers (m mod 8 q) */
static void ref(int type, int n, const double *x, long double *X)
{
    const long long q = type == MK_DCT_I ? n - 1 : type == MK_DST_I ? n + 1 : n, P = 8 * q;
    long double *c = malloc(sizeof(long double) * 2 * (size_t)P), *s = c + P;
    for (long long m = 0; m < P; m++) {
        const long double a = PI_L * (long double)m / (long double)(4 * q);
        c[m] = cosl(a), s[m] = sinl(a);
    }
    for (long long k = 0; k < n; k++) {
        long double sum = 0, sg = k % 2 ? -1 : 1;
        switch (type) {
        case MK_DCT_I:
            sum = x[0] + sg * x[n - 1];
            for (long long j = 1; j < n - 1; j++) sum += 2 * x[j] * c[4 * j * k % P];
            break;
        case MK_DCT_II: for (long long j = 0; j < n; j++) sum += 2 * x[j] * c[2 * (2 * j + 1) * k % P]; break;
        case MK_DCT_III:
            sum = x[0];
            for (long long j = 1; j < n; j++) sum += 2 * x[j] * c[2 * j * (2 * k + 1) % P];
            break;
        case MK_DCT_IV: for (long long j = 0; j < n; j++) sum += 2 * x[j] * c[(2 * j + 1) * (2 * k + 1) % P]; break;
        case MK_DST_I: for (long long j = 0; j < n; j++) sum += 2 * x[j] * s[4 * (j + 1) * (k + 1) % P]; break;
        case MK_DST_II: for (long long j = 0; j < n; j++) sum += 2 * x[j] * s[2 * (2 * j + 1) * (k + 1) % P]; break;
        case MK_DST_III:
            sum = sg * x[n - 1];
            for (long long j = 0; j < n - 1; j++) sum += 2 * x[j] * s[2 * (j + 1) * (2 * k + 1) % P];
            break;
        case MK_DST_IV: for (long long j = 0; j < n; j++) sum += 2 * x[j] * s[(2 * j + 1) * (2 * k + 1) % P]; break;
        }
        X[k] = sum;
    }
    free(c);
}
/* max |X - R| over eps (log2 n + 6) max |R|: the bound is 1 */
static double ratio(const double *X, const long double *R, int n, ptrdiff_t s)
{
    long double e = 0, m = 0;
    for (int k = 0; k < n; k++) {
        const long double d = fabsl((long double)X[k * s] - R[k]);
        if (d > e || d != d) e = d;
        if (fabsl(R[k]) > m) m = fabsl(R[k]);
    }
    return (double)(e / (DBL_EPSILON * (log2((double)n) + 6) * (m > 0 ? m : 1)));
}
static int inverse_of(int t) { return t == MK_DCT_II ? MK_DCT_III : t == MK_DCT_III ? MK_DCT_II : t == MK_DST_II ? MK_DST_III : t == MK_DST_III ? MK_DST_II : t; }
static double factor(int t, int n) { return t == MK_DCT_I ? 2.0 * (n - 1) : t == MK_DST_I ? 2.0 * (n + 1) : 2.0 * n; }

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    mk_dct p;
    int rc = mk_dct_plan(&p, MK_DCT_II, 1);
    double x = 0x1p1023;
    double complex *dw = rc ? NULL : malloc(mk_dct_work(&p) * sizeof *dw);
    if (!rc && dw) rc = mk_dct_pair(&p, &x, NULL, 1, 0.25, dw);
    CHECK(!rc && dw && x == 0x1p1022, "DCT-II of one value 2^1023, scale 1/4: %a (2^1022: the sum past the range before its scale)", x);
    free(dw);
    mk_dct_free(&p);
    double lines[4] = {0x1p1023, 0x1p1023, 1, 1};
    rc = mk_dct_grid(MK_DCT_II, lines, 2, 2, 1, 0, 1);
    CHECK(!rc && lines[2] == 4 && lines[3] == 0, "DCT-II grid, a line past the range beside the line (1, 1): that line (%.17g, %.17g), (4, 0), not NaN", lines[2], lines[3]);
}
int main(void)
{
    static const int big[] = {161, 255, 256, 257, 509, 1000, 1021, 1031, 1080, 2042, 2161, 4093, 4096};
    enum { NB = sizeof big / sizeof *big, NMX = 4096 };
    double *x = malloc(sizeof(double) * NMX * 9), *y = x + NMX, *xa = y + NMX, *xb = xa + NMX, *pb = xb + NMX, *st = pb + NMX;
    long double *Ra = malloc(sizeof(long double) * NMX * 2), *Rb = Ra + NMX;
    double complex *work = malloc(sizeof(double complex) * 8 * NMX);
    if (!x || !Ra || !work) return 1;
    for (int t = MK_DCT_I; t <= MK_DST_IV; t++) {
        double worst = 0, worstb = 0, worst1 = 0, rt = 0;
        int nworst = 0, ok = 1, n_tried = 0, strided = 1;
        for (int c = 0; c < 160 + NB; c++) {
            const int n = c < 160 ? c + 1 : big[c - 160];
            if (t == MK_DCT_I && n < 2) continue;
            mk_dct p;
            if (mk_dct_plan(&p, t, n) || mk_dct_work(&p) > 8 * (size_t)NMX) { ok = 0; continue; }
            n_tried++;
            for (int j = 0; j < n; j++) xa[j] = x[j] = t_rand(), xb[j] = y[j] = t_rand();
            ref(t, n, x, Ra), ref(t, n, y, Rb);
            mk_dct_pair(&p, xa, xb, 1, 1.0, work); /* two lines through one transform */
            const double ra = ratio(xa, Ra, n, 1), rb = ratio(xb, Rb, n, 1);
            if (ra > worst) worst = ra, nworst = n;
            if (rb > worstb) worstb = rb;
            memcpy(pb, xb, sizeof *x * (size_t)n);
            memcpy(xb, x, sizeof *x * (size_t)n);
            mk_dct_pair(&p, xb, NULL, 1, 1.0, work); /* one line alone */
            const double r1 = ratio(xb, Ra, n, 1);
            if (r1 > worst1) worst1 = r1;
            /* strided, with the pair as above: the same bytes, and the values between untouched */
            if (n <= 300) {
                for (int j = 0; j < 3 * n; j++) st[j] = -7.25;
                for (int j = 0; j < n; j++) st[3 * j] = x[j], st[3 * j + 1] = y[j];
                mk_dct_pair(&p, st, st + 1, 3, 1.0, work);
                for (int j = 0; j < n; j++) strided &= st[3 * j] == xa[j] && st[3 * j + 1] == pb[j] && st[3 * j + 2] == -7.25;
            }
            /* round trip: the inverse type over its factor */
            mk_dct q;
            if (mk_dct_plan(&q, inverse_of(t), n)) { ok = 0; mk_dct_free(&p); continue; }
            memcpy(xa, x, sizeof *x * (size_t)n), memcpy(xb, y, sizeof *x * (size_t)n);
            mk_dct_pair(&p, xa, xb, 1, 1.0, work);
            mk_dct_pair(&q, xa, xb, 1, 1.0 / factor(t, n), work);
            double e = 0;
            for (int j = 0; j < n; j++) e = fmax(e, fmax(fabs(xa[j] - x[j]), fabs(xb[j] - y[j])));
            e /= DBL_EPSILON * (log2((double)n) + 6);
            if (e > rt || e != e) rt = e;
            mk_dct_free(&p), mk_dct_free(&q);
        }
        CHECK(ok && n_tried == (t == MK_DCT_I ? 159 : 160) + NB, "%s: planned at every n to 160 and %d longer lengths to 4096", tname[t], NB);
        CHECK(worst <= 1 && worstb <= 1, "%s: two lines through one transform against the long double definition: max |err| %.3f, %.3f of eps (log2 n + 6) max |X| (worst n %d; bound 1)", tname[t], worst, worstb, nworst);
        CHECK(worst1 <= 1, "%s: one line alone against the definition: %.3f of the same scale", tname[t], worst1);
        CHECK(strided, "%s: a line at stride 3 gives the same bytes and leaves the values between untouched", tname[t]);
        CHECK(rt <= 2, "%s then %s over %s: x back within %.3f eps (log2 n + 6) max |x| (bound 2)", tname[t], tname[inverse_of(t)],
              t == MK_DCT_I ? "2 (n - 1)" : t == MK_DST_I ? "2 (n + 1)" : "2 n", rt);
    }
    /* a sine series sampled: DST-I picks out its coefficients exactly where the modes are */
    {
        enum { N = 63 };
        double v[N];
        for (int j = 0; j < N; j++) v[j] = 3 * sin(T_PI * (j + 1) * 5 / (N + 1.0)) - 0.5 * sin(T_PI * (j + 1) * 40 / (N + 1.0));
        mk_dct p;
        int r = mk_dct_plan(&p, MK_DST_I, N) || mk_dct_pair(&p, v, NULL, 1, 1.0 / (N + 1), work);
        double e = 0;
        for (int k = 0; k < N; k++) e = fmax(e, fabs(v[k] - (k == 4 ? 3 : k == 39 ? -0.5 : 0)));
        CHECK(!r && e < 1e-13, "DST-I of 3 sin(5 pi x) - 0.5 sin(40 pi x) on 63 points over n + 1: the two coefficients, the rest 0, within %.2g", e);
        mk_dct_free(&p);
    }
    /* grids: every line along each axis against the definition, 3-D 7 x 5 x 6 and 2-D 9 x 4 */
    {
        static const int dims[2][3] = {{7, 5, 6}, {9, 4, 1}};
        static const int types[] = {MK_DCT_II, MK_DST_I, MK_DCT_IV, MK_DST_III};
        for (int g = 0; g < 2; g++)
            for (int ti = 0; ti < 4; ti++)
                for (int ax = 0; ax < (g ? 2 : 3); ax++) {
                    const int n0 = dims[g][0], n1 = dims[g][1], n2 = dims[g][2], N = n0 * n1 * n2, nn[3] = {n0, n1, n2}, t = types[ti];
                    double *a = malloc(sizeof(double) * 2 * (size_t)N), *a0 = a + N, line[16];
                    long double R[16];
                    for (int k = 0; k < N; k++) a[k] = a0[k] = t_rand();
                    int r = mk_dct_grid(t, a, n0, n1, n2, ax, 0.5);
                    double w = 0;
                    const ptrdiff_t s = ax == 0 ? 1 : ax == 1 ? n0 : (ptrdiff_t)n0 * n1;
                    for (int k = 0; k < n2; k++)
                        for (int j = 0; j < n1; j++)
                            for (int i = 0; i < n0; i++) {
                                const int c[3] = {i, j, k};
                                if (c[ax]) continue; /* one line per start */
                                const size_t o = ((size_t)k * n1 + j) * n0 + i;
                                for (int m = 0; m < nn[ax]; m++) line[m] = a0[o + m * s];
                                ref(t, nn[ax], line, R);
                                for (int m = 0; m < nn[ax]; m++) R[m] *= 0.5L;
                                w = fmax(w, ratio(a + o, R, nn[ax], s));
                            }
                    CHECK(!r && w <= 1, "%s along axis %d of a %d x %d x %d grid, times 0.5: every line within %.3f of the bound's scale", tname[t], ax, n0, n1, n2, w);
                    free(a);
                }
    }
    /* threads: the same bytes at 1, 2 and 12 threads (with -fopenmp); the hash, the same in a build without */
    {
        const int n0 = 37, n1 = 29, n2 = 23, N = n0 * n1 * n2;
        double *a = malloc(sizeof(double) * 3 * (size_t)N), *b = a + N, *c = b + N;
        for (int k = 0; k < N; k++) c[k] = t_rand();
        unsigned long long h = 1469598103934665603ULL;
        int same = 1, r = 0;
        for (int ax = 0; ax < 3; ax++) {
#ifdef _OPENMP
            static const int th[3] = {1, 2, 12};
            for (int t = 0; t < 3; t++) {
                double *o = t ? b : a;
                memcpy(o, c, sizeof(double) * (size_t)N);
                omp_set_num_threads(th[t]);
                r |= mk_dct_grid(ax == 1 ? MK_DST_I : MK_DCT_II, o, n0, n1, n2, ax, 1.0);
                if (t) same &= !memcmp(a, b, sizeof(double) * (size_t)N);
            }
#else
            (void)b;
            memcpy(a, c, sizeof(double) * (size_t)N);
            r |= mk_dct_grid(ax == 1 ? MK_DST_I : MK_DCT_II, a, n0, n1, n2, ax, 1.0);
#endif
            for (int k = 0; k < N; k++) {
                const unsigned char *u = (const unsigned char *)(a + k);
                for (size_t i = 0; i < sizeof(double); i++) h = (h ^ u[i]) * 1099511628211ULL;
            }
        }
#ifdef _OPENMP
        const char *how = "the same bytes at 1, 2 and 12 threads";
#else
        const char *how = "without OpenMP";
#endif
        CHECK(!r && same, "a 37 x 29 x 23 grid along each axis %s: hash %016llx", how, h);
        free(a);
    }
    /* refusals */
    {
        mk_dct p;
        double a[4] = {1, 2, 3, 4};
        int bad = 0;
        bad += mk_dct_plan(&p, 0, 8) == -1 && p.n == 0;
        bad += mk_dct_plan(&p, 9, 8) == -1;
        bad += mk_dct_plan(&p, MK_DCT_II, 0) == -1;
        bad += mk_dct_plan(&p, MK_DCT_I, 1) == -1;
        bad += mk_dct_plan(&p, MK_DST_I, MK_DCT_NMAX + 1) == -1;
        bad += mk_dct_pair(&p, a, NULL, 1, 1.0, work) == -1; /* the empty plan the refusal left */
        bad += mk_dct_grid(MK_DCT_II, a, 2, 2, 1, 3, 1.0) == -1;
        bad += mk_dct_grid(MK_DCT_II, a, 0, 2, 1, 0, 1.0) == -1;
        bad += mk_dct_grid(MK_DCT_I, a, 1, 4, 1, 0, 1.0) == -1; /* DCT-I of one point */
        bad += mk_dct_grid(MK_DCT_II, a, 1 << 30, 1 << 30, 4, 0, 1.0) == -1;
        bad += mk_dct_grid(MK_DCT_IV, a, 4, 1, 1, 0, 1.0) == 0 && mk_dct_grid(0, a, 4, 1, 1, 0, 1.0) == -1;
        CHECK(bad == 11 && a[0] != 1, "refusals: types 0 and 9, n 0, DCT-I of 1 point, n past 2^28 - 1, an empty plan, axis 3, a size 0, a grid past 2^60 (%d of 11)", bad);
        double b[4] = {1, 2, 3, 4};
        CHECK(mk_dct_grid(MK_DCT_I, b, 1, 4, 1, 0, 1.0) == -1 && b[0] == 1 && b[3] == 4, "a refused grid is left untouched");
    }

    /* mk_dct_grid pairs line 2p with 2p + 1: a small line beside a large one keeps its own bound, a zero line stays 0 */
    {
        double g[8] = {1, 2, 3, 4, 1e-20, 0, 0, 0}, z[8] = {1, 2, 3, 4, 0, 0, 0, 0};
        const int r1 = mk_dct_grid(MK_DCT_II, g, 4, 2, 1, 0, 1.0), r2 = mk_dct_grid(MK_DCT_II, z, 4, 2, 1, 0, 1.0);
        const long double bound = DBL_EPSILON * (2 + 6) * 2e-20L;
        double worst = 0, zmax = 0;
        for (int k = 0; k < 4; k++) {
            const long double X = 2e-20L * cosl(PI_L * k / 8);
            const double e = (double)(fabsl(g[4 + k] - X) / bound);
            worst = e > worst ? e : worst, zmax = fabs(z[4 + k]) > zmax ? fabs(z[4 + k]) : zmax;
        }
        CHECK(r1 == 0 && r2 == 0 && worst <= 1 && zmax == 0, "DCT-II grid of two lines, {1e-20, 0, 0, 0} beside {1, 2, 3, 4}: %.3g of its own bound; a zero line beside it %.3g (want 0)", worst, zmax);
    }
    free(x), free(Ra), free(work);
    range_rows();
    return wrong;
}
