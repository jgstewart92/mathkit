/* mk_smooth.h: Savitzky-Golay weights against exact rational ones (test/data/sg_ref.txt: the least-squares normal
   equations solved apart in GMP integers and rounded to nearest; 330 windows, w to 201, p to 85 (6 sqrt(w), the
   largest taken), d to 3, the fit at the centre, the end and between), polynomials kept exactly, each edge rule against a plain padded sum written
   here, the running median against sorting each window, the Gaussian's weights, sums and edges. Run from the tree's
   root (check.sh does). */
#include "../include/mk_smooth.h"
#include "t.h"
#include <float.h>
#include <stdlib.h>
#include <string.h>

static const double EPS = 0x1p-52;

/* the edge rules, written apart from the header: sample j of a line of n */
static long t_at(long j, long n, int edge)
{
    if (j >= 0 && j < n) return j;
    if (edge == MK_SM_INSIDE) return -1;
    if (edge == MK_SM_NEAREST) return j < 0 ? 0 : n - 1;
    if (edge == MK_SM_WRAP) return ((j % n) + n) % n;
    if (n == 1) return 0;
    for (;;) { /* fold by mirrors until inside */
        if (j < 0) j = -j;
        else if (j > n - 1) j = 2 * (n - 1) - j;
        else return j;
    }
}
static int t_bits(double a, double b) { return (isnan(a) && isnan(b)) || (a == b && signbit(a) == signbit(b)); }
static int t_cmp2(const void *a, const void *b) /* (value, index) pairs */
{
    const double *x = a, *y = b;
    return x[0] < y[0] ? -1 : x[0] > y[0] ? 1 : (x[1] > y[1]) - (x[1] < y[1]);
}
/* the median of a window by sorting, as the header states it */
static double t_median(const double *x, long n, long i, int w, int edge, double *buf)
{
    long c = 0;
    for (long k = -(w / 2); k <= w / 2; k++) {
        const long j = t_at(i + k, n, edge);
        if (j < 0 || isnan(x[j])) continue;
        buf[2 * c] = x[j], buf[2 * c + 1] = (double)(i + k), c++;
    }
    if (!c) return NAN;
    qsort(buf, (size_t)c, 2 * sizeof *buf, t_cmp2);
    if (c % 2) return buf[2 * (c / 2)];
    const double a = buf[2 * (c / 2 - 1)], b = buf[2 * (c / 2)], m = 0.5 * (a + b);
    return isfinite(m) ? m : 0.5 * a + 0.5 * b;
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void work_rows(void)
{
    mk_sg sg;
    mk_gauss gg;
    double input[17], a[17], b[17];
    for (int k = 0; k < 17; k++) input[k] = k * k + 1;
    int ok = !mk_sg_plan(&sg, 5, 2, 0, 1, MK_SM_REFLECT) && !mk_gauss_plan(&gg, 1, 3, MK_SM_REFLECT);
    const long ns = mk_sg_work(&sg, 17), ng = mk_gauss_work(&gg, 17);
    double *ws = malloc(((size_t)ns + 2) * sizeof *ws), *wg = malloc(((size_t)ng + 2) * sizeof *wg);
    if (ws && wg && ok) {
        ws[0] = ws[ns + 1] = wg[0] = wg[ng + 1] = 123456;
        ok &= !mk_sg_apply(&sg, input, 1, a, 1, 17, ws + 1) && !mk_sg_apply(&sg, input, 1, b, 1, 17, NULL) && !memcmp(a, b, sizeof a);
        ok &= !mk_gauss_apply(&gg, input, 1, a, 1, 17, wg + 1) && !mk_gauss_apply(&gg, input, 1, b, 1, 17, NULL) && !memcmp(a, b, sizeof a);
        ok &= ws[0] == 123456 && ws[ns + 1] == 123456 && wg[0] == 123456 && wg[ng + 1] == 123456;
    } else ok = 0;
    CHECK(ok, "Savitzky-Golay and Gaussian on the caller's work of exactly the size mk_sg_work and mk_gauss_work give: the same bits as their own, nothing written past it");
    free(ws), free(wg), mk_sg_free(&sg), mk_gauss_free(&gg);
}
int main(void)
{
    /* ---------------- Savitzky-Golay weights against the exact ones */
    {
        FILE *in = fopen("test/data/sg_ref.txt", "r");
        CHECK(in != NULL, "test/data/sg_ref.txt read");
        if (!in) return wrong;
        int w, p, d, pos;
        long nwin = 0, nbig = 0, bigok = 0, nsmall = 0, smallok = 0, refused = 0;
        double c[256], r[256];
        while (fscanf(in, "%d %d %d %d", &w, &p, &d, &pos) == 4) {
            for (int j = 0; j < w; j++) {
                char b[64];
                if (fscanf(in, "%63s", b) != 1) { w = -1; break; }
                r[j] = strtod(b, 0);
            }
            if (w < 1 || w > 256) break;
            nwin++;
            if (mk_sg_coeffs(c, w, p, d, pos)) { refused++; continue; }
            double mx = 0;
            for (int j = 0; j < w; j++) if (fabs(r[j]) > mx) mx = fabs(r[j]);
            for (int j = 0; j < w; j++) {
                if (fabs(r[j]) >= mx * 0x1p-20) nbig++, bigok += c[j] == r[j];
                else nsmall++, smallok += fabs(c[j] - r[j]) <= mx * 0x1p-70;
            }
        }
        fclose(in);
        CHECK(nwin == 330 && refused == 0, "mk_sg_coeffs: %ld windows read, %ld refused", nwin, refused);
        CHECK(nbig > 4000 && bigok == nbig, "mk_sg_coeffs: each weight of at least 2^-20 of the largest is the exact one rounded to nearest: %ld of %ld", bigok, nbig);
        CHECK(smallok == nsmall, "mk_sg_coeffs: the smaller (and zero) weights within 2^-70 of the largest: %ld of %ld", smallok, nsmall);
        double k[5] = {9, 9, 9, 9, 9};
        const int bad = mk_sg_coeffs(k, 4, 1, 0, 1) == -1 && mk_sg_coeffs(k, 0, 0, 0, 0) == -1 && mk_sg_coeffs(k, 5, 5, 0, 2) == -1 &&
                        mk_sg_coeffs(k, 5, 2, 3, 2) == -1 && mk_sg_coeffs(k, 5, 2, -1, 2) == -1 && mk_sg_coeffs(k, 5, 2, 0, 5) == -1 &&
                        mk_sg_coeffs(k, 5, 2, 0, -1) == -1 && mk_sg_coeffs(NULL, 5, 2, 0, 2) == -1 && mk_sg_coeffs(k, 5, -1, 0, 2) == -1;
        CHECK(bad && k[0] == 9 && k[4] == 9, "mk_sg_coeffs: an even or empty window, p >= w or < 0, d > p or < 0, pos outside, NULL: -1, c untouched");
        double big[201];
        const int lim = mk_sg_coeffs(big, 101, 60, 0, 50) == 0 && mk_sg_coeffs(big, 101, 61, 0, 50) == -1 && mk_sg_coeffs(big, 201, 85, 1, 0) == 0 &&
                        mk_sg_coeffs(big, 201, 86, 1, 0) == -1 && mk_sg_coeffs(big, 37, 36, 0, 18) == 0 && mk_sg_coeffs(big, 39, 38, 0, 19) == -1;
        CHECK(lim, "mk_sg_coeffs: p^2 over 36 w refused (101: p 60 taken, 61 not; 201: 85 and 86; 37: p 36 = w - 1 taken; 39: p 38 not)");
        mk_sg_coeffs(k, 5, 2, 0, 2);
        CHECK(k[0] == -3.0 / 35 && k[1] == 12.0 / 35 && k[2] == 17.0 / 35 && k[3] == 12.0 / 35 && k[4] == -3.0 / 35, "mk_sg_coeffs(5, 2, 0, centre) = (-3, 12, 17, 12, -3) / 35, each rounded to nearest");
    }
    /* ---------------- Savitzky-Golay filters keep polynomials of degree p: values and derivatives, every edge rule */
    {
        enum { N = 61 };
        double x[N], y[N], want[N];
        long nrow = 0, okrow = 0;
        const double deltas[2] = {0.25, 0.3};
        for (int di = 0; di < 2; di++)
            for (int w = 3; w <= 15; w += 4)
                for (int p = 0; p < w && p <= 6; p++)
                    for (int d = 0; d <= p && d <= 3; d++)
                        for (int edge = 0; edge <= 3; edge++) {
                            const double h = deltas[di];
                            /* P(t) = sum_q a_q t^q, t = i h, degree p, small integer coefficients */
                            double a[8];
                            for (int q = 0; q <= p; q++) a[q] = (double)(((q * 7 + p * 3 + d) % 9) - 4);
                            for (int i = 0; i < N; i++) {
                                long double t = (long double)i * h, v = 0, dv = 0;
                                for (int q = p; q >= 0; q--) v = v * t + a[q];
                                /* the d-th derivative: sum_q a_q q (q - 1) .. (q - d + 1) t^(q - d) */
                                for (int q = p; q >= d; q--) {
                                    long double f = 1;
                                    for (int e = 0; e < d; e++) f *= q - e;
                                    dv = dv * t + f * a[q];
                                }
                                x[i] = (double)v, want[i] = (double)dv;
                            }
                            mk_sg s;
                            if (mk_sg_plan(&s, w, p, d, h, edge)) { nrow++; continue; }
                            const int m = (w - 1) / 2;
                            mk_sg_apply(&s, x, 1, y, 1, N, NULL);
                            /* where the window lies inside, or by the fitted end rows: exact to rounding; elsewhere the
                               padding is not the polynomial (NEAREST, REFLECT, WRAP), so only the inside is judged */
                            int ok = 1;
                            for (int i = 0; i < N; i++) {
                                if (edge != MK_SM_INSIDE && (i < m || i >= N - m)) continue;
                                double B = 0, X = 0, cm = 0;
                                const double *c = s.c;
                                const int base = edge == MK_SM_INSIDE ? (i < m ? 0 : i >= N - m ? N - w : i - m) : i - m;
                                const double *R = edge == MK_SM_INSIDE && i < m ? s.c + w + (size_t)i * w : edge == MK_SM_INSIDE && i >= N - m ? s.c + w + (size_t)(N - 1 - i) * w : c;
                                for (int j = 0; j < w; j++) {
                                    const int jj = edge == MK_SM_INSIDE && i >= N - m ? N - 1 - j : base + j;
                                    B += fabs(R[j] * x[jj]), X += fabs(x[jj]);
                                    if (fabs(R[j]) > cm) cm = fabs(R[j]);
                                }
                                /* the sum's rounding, and the small weights' error (within 2^-70 of the largest) */
                                const double tol = (w + 4) * EPS * B + 0x1p-70 * cm * X + 4 * EPS * fabs(want[i]);
                                const double e = fabs(y[i] - want[i]);
                                if (!(e <= tol)) ok = 0;
                            }
                            nrow++, okrow += ok;
                            mk_sg_free(&s);
                        }
        /* the largest orders taken: a line and its slope come back at every sample, the fitted ends too */
        {
            enum { NH = 450 };
            static double xh[NH], yh[NH];
            const int hw[2] = {101, 201}, hp[2] = {60, 85};
            for (int a = 0; a < 2; a++)
                for (int d = 0; d <= 1; d++) {
                    mk_sg s;
                    for (int i = 0; i < NH; i++) xh[i] = 0.75 * i - 40;
                    if (mk_sg_plan(&s, hw[a], hp[a], d, 1, MK_SM_INSIDE) || mk_sg_apply(&s, xh, 1, yh, 1, NH, NULL)) { nrow++; continue; }
                    double cs = 0;
                    for (int j = 0; j < hw[a] * (1 + (hw[a] - 1) / 2); j++) cs = fmax(cs, fabs(s.c[j]));
                    int ok = 1;
                    for (int i = 0; i < NH; i++) {
                        const double want = d ? 0.75 : xh[i], X = 0.75 * NH + 40;
                        double B = 0;
                        const double *R = s.c;
                        if (i < (hw[a] - 1) / 2) R = s.c + hw[a] + (size_t)i * hw[a];
                        else if (i >= NH - (hw[a] - 1) / 2) R = s.c + hw[a] + (size_t)(NH - 1 - i) * hw[a];
                        for (int j = 0; j < hw[a]; j++) B += fabs(R[j]);
                        ok &= fabs(yh[i] - want) <= (hw[a] + 4) * EPS * B * X + 0x1p-70 * cs * hw[a] * X + 4 * EPS * fabs(want);
                    }
                    nrow++, okrow += ok;
                    mk_sg_free(&s);
                }
        }
        CHECK(okrow == nrow && nrow > 300, "mk_sg_apply: degree-p polynomials give their value or d-th derivative per spacing h (0.25, 0.3) within (w + 4) eps sum |c x| + 2^-70 max |c| sum |x|, the edge rows too, and lines at w 101 p 60, w 201 p 85: %ld of %ld filters", okrow, nrow);
    }
    /* ---------------- each edge rule against a plain padded sum, strides, in place */
    {
        enum { N = 37 };
        double x[N], y[N], z[3 * N], v[N];
        for (int i = 0; i < N; i++) x[i] = t_rand();
        long nf = 0, same = 0, sstr = 0, sinp = 0;
        const int ns[4] = {1, 2, 5, N};
        for (int ni = 0; ni < 4; ni++)
            for (int w = 1; w <= 9; w += 2)
                for (int edge = 0; edge <= 2; edge++) {
                    const long n = ns[ni];
                    mk_sg s;
                    if (mk_sg_plan(&s, w, w > 2 ? 2 : 0, w > 2 ? 1 : 0, 1, edge)) continue;
                    mk_sg_apply(&s, x, 1, y, 1, n, NULL);
                    int ok = 1;
                    for (long i = 0; i < n; i++) {
                        double a = 0;
                        for (int j = 0; j < w; j++) a += s.c[j] * x[t_at(i - (w - 1) / 2 + j, n, edge)];
                        ok &= t_bits(a, y[i]);
                    }
                    nf++, same += ok;
                    /* a stride of 3 into z, read back reversed with stride -3: the same bytes */
                    for (long i = 0; i < n; i++) z[3 * i] = x[i];
                    mk_sg_apply(&s, z + 3 * (n - 1), -3, z + 3 * (n - 1) + 1, -3, n, NULL);
                    int ok2 = 1;
                    double rev[N];
                    for (long i = 0; i < n; i++) rev[i] = x[n - 1 - i];
                    double yr[N];
                    mk_sg_apply(&s, rev, 1, yr, 1, n, NULL);
                    for (long i = 0; i < n; i++) ok2 &= t_bits(z[3 * (n - 1 - i) + 1], yr[i]);
                    sstr += ok2;
                    memcpy(v, x, sizeof v);
                    double wk[N + 9];
                    mk_sg_apply(&s, v, 1, v, 1, n, wk);
                    int ok3 = 1;
                    for (long i = 0; i < n; i++) ok3 &= t_bits(v[i], y[i]);
                    sinp += ok3;
                    mk_sg_free(&s);
                }
        CHECK(nf == 60 && same == nf, "mk_sg_apply: NEAREST, REFLECT and WRAP the same bytes as a padded sum written here, n 1 to 37, w 1 to 9: %ld of %ld", same, nf);
        CHECK(sstr == nf, "mk_sg_apply: a stride of -3 the same bytes as the line laid out reversed: %ld of %ld", sstr, nf);
        CHECK(sinp == nf, "mk_sg_apply: in place, with the caller's work, the same bytes: %ld of %ld", sinp, nf);
        mk_sg s;
        double q[5] = {1, 2, 3, 4, 5}, o[5] = {7, 7, 7, 7, 7};
        const int r1 = mk_sg_plan(&s, 5, 2, 0, 1, MK_SM_INSIDE);
        const int r2 = mk_sg_apply(&s, q, 1, o, 1, 4, NULL), r3 = mk_sg_apply(&s, q, 1, o, 1, 5, NULL);
        CHECK(r1 == 0 && r2 == -1 && r3 == 0 && fabs(o[0] - 1) < 4 * EPS && fabs(o[4] - 5) < 8 * EPS, "mk_sg_apply: MK_SM_INSIDE refuses n < w and fits n = w (a line kept: %g .. %g)", o[0], o[4]);
        mk_sg_free(&s);
        mk_sg_free(&s);
        const int pb = mk_sg_plan(&s, 5, 2, 1, 0, 0) == -1 && mk_sg_plan(&s, 5, 2, 1, -1, 0) == -1 && mk_sg_plan(&s, 5, 2, 1, (double)NAN, 0) == -1 &&
                       mk_sg_plan(&s, 5, 2, 1, (double)INFINITY, 0) == -1 && mk_sg_plan(&s, 5, 2, 1, 1, 4) == -1 && mk_sg_plan(&s, 6, 2, 1, 1, 0) == -1 &&
                       mk_sg_plan(&s, 5, 2, 2, 1e-200, 0) == -1 && mk_sg_plan(&s, 5, 2, 2, 1e160, 0) == -1 && mk_sg_plan(&s, 101, 61, 0, 1, 0) == -1 && s.c == NULL;
        CHECK(pb, "mk_sg_plan: spacing 0, -1, NaN or inf, an edge rule 4, an even window, a spacing whose d-th power overflows or is subnormal, p^2 over 36 w: -1, the plan empty");
        mk_sg_plan(&s, 5, 2, 0, 1, 0);
        for (int i = 0; i < 5; i++) o[i] = 7;
        const int ab = mk_sg_apply(&s, NULL, 1, o, 1, 5, NULL) == -1 && mk_sg_apply(&s, q, 1, NULL, 1, 5, NULL) == -1 && mk_sg_apply(&s, q, 1, o, 1, 0, NULL) == -1;
        CHECK(ab && o[0] == 7 && o[4] == 7, "mk_sg_apply: NULL x or y, n 0: -1, y untouched");
        mk_sg_free(&s);
        /* a NaN sample: NaN within m of it where the weight is not 0, the rest untouched */
        double xn[21], yn[21], y0[21];
        for (int i = 0; i < 21; i++) xn[i] = i * i * 0.5;
        mk_sg_plan(&s, 7, 2, 0, 1, MK_SM_NEAREST);
        mk_sg_apply(&s, xn, 1, y0, 1, 21, NULL);
        xn[10] = NAN;
        mk_sg_apply(&s, xn, 1, yn, 1, 21, NULL);
        int okn = 1;
        for (int i = 0; i < 21; i++) okn &= (i >= 7 && i <= 13) ? isnan(yn[i]) : t_bits(yn[i], y0[i]);
        CHECK(okn, "mk_sg_apply: a NaN sample gives NaN at the 7 outputs whose window holds it, the others unchanged");
        mk_sg_free(&s);
    }
    /* ---------------- running median against sorting each window */
    {
        enum { NM = 300 };
        double *x = malloc(sizeof *x * NM), *y = malloc(sizeof *y * NM), *buf = malloc(sizeof *buf * 2 * 1001);
        long nrun = 0, okrun = 0, nnan = 0, even = 0;
        const long ns[5] = {1, 2, 7, 100, NM};
        const int ws[6] = {1, 3, 5, 11, 51, 201};
        for (int ni = 0; ni < 5; ni++)
            for (int wi = 0; wi < 6; wi++)
                for (int edge = 0; edge <= 3; edge++)
                    for (int kind = 0; kind < 3; kind++) {
                        const long n = ns[ni];
                        for (long i = 0; i < n; i++) {
                            const double u = t_rand();
                            x[i] = kind == 0 ? u : kind == 1 ? floor(3 * u) : (u < -0.6 ? (double)NAN : u < -0.5 ? -0.0 : u < -0.4 ? 0.0 : u > 0.95 ? (double)INFINITY : floor(4 * u));
                            nnan += isnan(x[i]);
                        }
                        if (mk_median_filter(x, 1, y, 1, n, ws[wi], edge)) continue;
                        int ok = 1;
                        for (long i = 0; i < n; i++) {
                            const double m = t_median(x, n, i, ws[wi], edge, buf);
                            ok &= t_bits(m, y[i]);
                        }
                        nrun++, okrun += ok;
                        even += edge == MK_SM_INSIDE || kind == 2;
                    }
        CHECK(nrun == 360 && okrun == nrun, "mk_median_filter: the same bytes as sorting each window by (value, index), %ld of %ld runs: n 1 to 300, w 1 to 201, every edge rule, ties, -0 and +0, inf, NaN left out (%ld NaN samples; %ld runs with even counts)", okrun, nrun, nnan, even);
        /* strides and in place */
        for (long i = 0; i < NM; i++) x[i] = floor(5 * t_rand());
        double *z = malloc(sizeof *z * 2 * NM), *v = malloc(sizeof *v * NM);
        mk_median_filter(x, 1, y, 1, NM, 11, MK_SM_REFLECT);
        for (long i = 0; i < NM; i++) z[2 * i] = x[i];
        mk_median_filter(z, 2, z + 1, 2, NM, 11, MK_SM_REFLECT);
        memcpy(v, x, sizeof *v * NM);
        mk_median_filter(v, 1, v, 1, NM, 11, MK_SM_REFLECT);
        int oks = 1, oki = 1;
        for (long i = 0; i < NM; i++) oks &= t_bits(z[2 * i + 1], y[i]), oki &= t_bits(v[i], y[i]);
        CHECK(oks && oki, "mk_median_filter: stride 2 into the same array, and in place: the same bytes");
        double q[3] = {1, 2, 3}, o[3] = {7, 7, 7};
        const int bad = mk_median_filter(q, 1, o, 1, 3, 4, 0) == -1 && mk_median_filter(q, 1, o, 1, 3, 0, 0) == -1 &&
                        mk_median_filter(q, 1, o, 1, 3, MK_SM_WMAX + 1, 0) == -1 && mk_median_filter(q, 1, o, 1, 0, 3, 0) == -1 &&
                        mk_median_filter(NULL, 1, o, 1, 3, 3, 0) == -1 && mk_median_filter(q, 1, NULL, 1, 3, 3, 0) == -1 &&
                        mk_median_filter(q, 1, o, 1, 3, 3, 4) == -1 && mk_median_filter(q, 1, o, 1, 3, 3, -1) == -1;
        CHECK(bad && o[0] == 7 && o[2] == 7, "mk_median_filter: an even, empty or too long window, n 0, NULL, an edge rule 4 or -1: -1, y untouched");
        double allnan[4] = {(double)NAN, (double)NAN, (double)NAN, (double)NAN}, on[4];
        mk_median_filter(allnan, 1, on, 1, 4, 3, MK_SM_NEAREST);
        CHECK(isnan(on[0]) && isnan(on[3]), "mk_median_filter: a window of NaN only gives NaN");
        free(x), free(y), free(buf), free(z), free(v);
    }
    /* ---------------- Gaussian */
    {
        const double sig[4] = {0.5, 1, 2.5, 7.3}, tr[3] = {2.5, 3, 4};
        long nplan = 0, okr = 0, okw = 0, oks = 0, okc = 0;
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 3; b++)
                for (int edge = 0; edge <= 3; edge++) {
                    mk_gauss g;
                    if (mk_gauss_plan(&g, sig[a], tr[b], edge)) continue;
                    nplan++;
                    const int r = (int)ceil(tr[b] * sig[a]);
                    okr += g.r == r;
                    /* the weights by the header's words, computed here */
                    double e[64], s = 0;
                    for (int k = 0; k <= r; k++) e[k] = exp(-0.5 * k * k / (sig[a] * sig[a]));
                    for (int k = -r; k <= r; k++) s += e[k < 0 ? -k : k];
                    int ok = 1;
                    double tot = 0;
                    for (int k = 0; k <= r; k++) ok &= g.g[k] == e[k] / s, tot += (k ? 2 : 1) * g.g[k];
                    okw += ok;
                    oks += fabs(tot - 1) <= (2 * r + 2) * EPS;
                    /* a constant line comes back, the ends too */
                    double x[40], y[40];
                    for (int i = 0; i < 40; i++) x[i] = 3.7;
                    mk_gauss_apply(&g, x, 1, y, 1, 40, NULL);
                    int okk = 1;
                    for (int i = 0; i < 40; i++) okk &= fabs(y[i] - 3.7) <= (2 * r + 4) * EPS * 3.7;
                    okc += okk;
                    mk_gauss_free(&g);
                }
        CHECK(nplan == 48 && okr == nplan, "mk_gauss_plan: r = ceil(trunc sigma) for sigma 0.5 to 7.3, trunc 2.5, 3, 4: %ld of %ld", okr, nplan);
        CHECK(okw == nplan, "mk_gauss_plan: each weight exp(-0.5 k k / (sigma sigma)) over their sum from -r to r, bit for bit: %ld of %ld", okw, nplan);
        CHECK(oks == nplan, "mk_gauss_plan: the weights sum to 1 within (2 r + 2) eps: %ld of %ld", oks, nplan);
        CHECK(okc == nplan, "mk_gauss_apply: a constant line comes back within (2 r + 4) eps at every sample, every edge rule (MK_SM_INSIDE's ends scaled to sum 1): %ld of %ld", okc, nplan);
        /* the impulse response and its variance */
        double vmax = 0;
        const double vs[3] = {1, 2, 5};
        int vok = 1;
        for (int a = 0; a < 3; a++) {
            mk_gauss g;
            mk_gauss_plan(&g, vs[a], 4, MK_SM_NEAREST);
            double x[201] = {0}, y[201];
            x[100] = 1;
            mk_gauss_apply(&g, x, 1, y, 1, 201, NULL);
            double m0 = 0, m2 = 0;
            for (int i = 0; i < 201; i++) {
                m0 += y[i], m2 += y[i] * (i - 100) * (i - 100);
                vok &= (abs(i - 100) <= g.r) ? y[i] == g.g[abs(i - 100)] : y[i] == 0;
            }
            const double rel = fabs(m2 / m0 - vs[a] * vs[a]) / (vs[a] * vs[a]);
            if (rel > vmax) vmax = rel;
            mk_gauss_free(&g);
        }
        CHECK(vok && vmax < 3e-3, "mk_gauss_apply: an impulse gives the weights; its variance within %.2e of sigma^2 at sigma 1, 2, 5, trunc 4", vmax);
        /* each edge rule against a padded sum written here; strides; in place */
        double x[23], y[23], v[23], z[69];
        for (int i = 0; i < 23; i++) x[i] = t_rand();
        long nf = 0, same = 0, sstr = 0, sinp = 0;
        const long ns[3] = {1, 4, 23};
        for (int ni = 0; ni < 3; ni++)
            for (int edge = 0; edge <= 3; edge++) {
                const long n = ns[ni];
                mk_gauss g;
                mk_gauss_plan(&g, 1.7, 3, edge);
                mk_gauss_apply(&g, x, 1, y, 1, n, NULL);
                int ok = 1;
                for (long i = 0; i < n; i++) {
                    double a = 0, sw = 0;
                    for (long k = -g.r; k <= g.r; k++) {
                        const long j = t_at(i + k, n, edge);
                        a += g.g[k < 0 ? -k : k] * (j < 0 ? 0 : x[j]);
                    }
                    if (edge == MK_SM_INSIDE && (i < g.r || n - 1 - i < g.r)) {
                        double lo = 0, hi = 0;
                        for (long k = 1; k <= g.r && k <= i; k++) lo += g.g[k];
                        for (long k = 1; k <= g.r && k <= n - 1 - i; k++) hi += g.g[k];
                        sw = g.g[0] + (lo + hi);
                        a /= sw;
                    }
                    ok &= t_bits(a, y[i]);
                }
                nf++, same += ok;
                for (long i = 0; i < n; i++) z[3 * i] = x[i];
                mk_gauss_apply(&g, z, 3, z + 1, 3, n, NULL);
                int ok2 = 1;
                for (long i = 0; i < n; i++) ok2 &= t_bits(z[3 * i + 1], y[i]);
                sstr += ok2;
                memcpy(v, x, sizeof v);
                mk_gauss_apply(&g, v, 1, v, 1, n, NULL);
                int ok3 = 1;
                for (long i = 0; i < n; i++) ok3 &= t_bits(v[i], y[i]);
                sinp += ok3;
                mk_gauss_free(&g);
            }
        CHECK(same == nf && nf == 12, "mk_gauss_apply: every edge rule the same bytes as a padded sum written here, n 1, 4, 23: %ld of %ld", same, nf);
        CHECK(sstr == nf && sinp == nf, "mk_gauss_apply: a stride of 3 and in place, the same bytes: %ld and %ld of %ld", sstr, sinp, nf);
        /* weights that underflow are dropped, so an infinite sample past them is not met */
        mk_gauss g;
        mk_gauss_plan(&g, 1, 50, MK_SM_NEAREST);
        double xi[100] = {0}, yi[100];
        xi[99] = INFINITY;
        mk_gauss_apply(&g, xi, 1, yi, 1, 100, NULL);
        CHECK(g.r == 38 && g.g[38] > 0 && yi[99 - 39] == 0 && yi[99 - 38] == INFINITY, "mk_gauss_plan: sigma 1, trunc 50 keeps r 38 (exp(-722) the last weight over 0): an inf sample reaches 38 samples, not 39 (r %d)", g.r);
        mk_gauss_free(&g);
        mk_gauss_free(&g);
        {
            mk_gauss t;
            double qi[5] = {1, 2, 3, 4, 5}, qo[5];
            const int ok = mk_gauss_plan(&t, 1e-170, 4, MK_SM_NEAREST) == 0 && t.r == 0 && t.g[0] == 1 && mk_gauss_apply(&t, qi, 1, qo, 1, 5, NULL) == 0;
            CHECK(ok && qo[0] == 1 && qo[2] == 3 && qo[4] == 5, "mk_gauss_plan: sigma 1e-170 (sigma sigma under the least double) is the identity, r 0");
            mk_gauss_free(&t);
        }
        const int pb = mk_gauss_plan(&g, 0, 4, 0) == -1 && mk_gauss_plan(&g, -1, 4, 0) == -1 && mk_gauss_plan(&g, (double)NAN, 4, 0) == -1 &&
                       mk_gauss_plan(&g, (double)INFINITY, 4, 0) == -1 && mk_gauss_plan(&g, 1, 0, 0) == -1 && mk_gauss_plan(&g, 1, (double)NAN, 0) == -1 &&
                       mk_gauss_plan(&g, 1e9, 4, 0) == -1 && mk_gauss_plan(&g, 1, 4, 4) == -1 && g.g == NULL;
        CHECK(pb, "mk_gauss_plan: sigma 0, -1, NaN or inf, trunc 0 or NaN, a window over MK_SM_WMAX, an edge rule 4: -1, the plan empty");
        double q[3] = {1, 2, 3}, o[3] = {7, 7, 7};
        mk_gauss_plan(&g, 1, 3, 0);
        const int ab = mk_gauss_apply(&g, NULL, 1, o, 1, 3, NULL) == -1 && mk_gauss_apply(&g, q, 1, NULL, 1, 3, NULL) == -1 &&
                       mk_gauss_apply(&g, q, 1, o, 1, 0, NULL) == -1 && mk_gauss_apply(NULL, q, 1, o, 1, 3, NULL) == -1;
        CHECK(ab && o[0] == 7, "mk_gauss_apply: NULL x, y or plan, n 0: -1, y untouched");
        mk_gauss_free(&g);
    }
    work_rows();
    return wrong;
}
