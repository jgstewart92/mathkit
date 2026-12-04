/* mk_hexq.h: each rule's count, and every monomial x^a y^b z^c up to its degree integrated within its rounding bound
   (in long double sums) while one of the next degree is off (the degree is not higher); weights positive, points
   strictly inside, distinct, invariant under the cube's 48 symmetries; degree 5 against its closed form; the points' order;
   fewer points than the Gauss product of the same degree, to 21; smooth integrands on the cube against their closed
   forms, the errors falling with the degree; mk_hex_map on the reference cube, on parallelepipeds (polynomials of each rule's degree exact, against a
   Gauss product) and on trilinear hexahedra (the volume against Gauss's 2^3, exact there, by every rule but the centre,
   which misses it; a smooth integrand converging to 1e-14); in place; every refusal; far from the origin (a cube and a
   warped cell moved by exact offsets to 2^52: the weights bit for bit, the places moved) and a fold between the points
   (passed by every rule, refused at its corner). */
#include "../include/mk_hexq.h"
#include "../include/mk_quad.h"
#include <limits.h>
#include <stdbool.h>
#include <string.h>
#include "t.h"

static const int count[11] = {1, 8, 14, 34, 58, 90, 148, 199, 282, 369, 495}, product[11] = {1, 8, 27, 64, 125, 216, 343, 512, 729, 1000, 1331}; /* degree 1, 3, ..., 21 */
static const int rule_deg[11] = {1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21};
enum { NR = 11 };

static long double mono_exact(int a, int b, int c)
{
    if (a % 2 || b % 2 || c % 2) return 0;
    return 8.0L / ((a + 1) * (b + 1) * (c + 1));
}
static long double powil(long double x, int k)
{
    long double r = 1;
    while (k-- > 0) r *= x;
    return r;
}
/* the largest error of the rule over the monomials of total degree d, over its rounding bound (d + 2) 2^-52 sum |w m| */
static long double mono_worst(const double p[][3], const double w[], int n, int d, long double *abs_worst)
{
    long double worst = 0, aw = 0;
    for (int a = 0; a <= d; a++)
        for (int b = 0; a + b <= d; b++) {
            const int c = d - a - b;
            long double s = 0, sa = 0;
            for (int i = 0; i < n; i++) {
                const long double m = w[i] * powil(p[i][0], a) * powil(p[i][1], b) * powil(p[i][2], c);
                s += m, sa += fabsl(m);
            }
            const long double e = fabsl(s - mono_exact(a, b, c));
            if (e / ((d + 2) * 0x1p-52L * sa) > worst) worst = e / ((d + 2) * 0x1p-52L * sa);
            if (e > aw) aw = e;
        }
    if (abs_worst) *abs_worst = aw;
    return worst;
}

static void rule_rows(void)
{
    double p[MK_HEXQ_MAXPTS][3], w[MK_HEXQ_MAXPTS];
    int counts = 1;
    for (int d = -2; d <= 21; d++) {
        const int n = mk_hex_rule(d, p, w), q = mk_hex_rule(d, NULL, NULL);
        counts &= n == count[d < 1 ? 0 : d / 2] && q == n;
    }
    CHECK(counts, "counts by degree -2 to 21: 1 8 14 34 58 90 148 199 282 369 495 for 1, 3, ..., 21, an even degree served by the next odd one; the same asked with NULL");
    for (int d = 22; d <= 24; d++) {
        p[0][0] = 7, w[0] = 7;
        CHECK(mk_hex_rule(d, p, w) == 0 && mk_hex_rule(d, NULL, NULL) == 0 && p[0][0] == 7 && w[0] == 7, "degree %d: no rule, count 0, nothing written", d);
    }
    CHECK(mk_hex_rule(INT_MAX, p, w) == 0 && mk_hex_rule(INT_MIN, p, w) == 1 && mk_hex_rule(5, p, NULL) == 0 && mk_hex_rule(5, NULL, w) == 0,
          "degree INT_MAX none, INT_MIN the centre; p or w alone NULL: 0");
    for (int r = 0; r < NR; r++) {
        const int d = rule_deg[r], n = mk_hex_rule(d, p, w);
        long double worst = 0, aw, next;
        for (int k = 0; k <= d; k++) {
            const long double e = mono_worst(p, w, n, k, &aw);
            if (e > worst) worst = e;
        }
        mono_worst(p, w, n, d + 1, &next);
        CHECK(worst <= 1 && next > 1e-9L, "degree %d, %d points: every monomial to degree %d within %.2Lf of its rounding bound; at degree %d one is off by %.2Le", d, n, d, worst, d + 1, next);
        int pos = 1, inside = 1, distinct = 1, sym = 1, zero = 1;
        long double sw = 0;
        for (int i = 0; i < n; i++) {
            pos &= w[i] > 0, sw += w[i];
            for (int c = 0; c < 3; c++) inside &= fabs(p[i][c]) < 1, zero &= !(p[i][c] == 0 && signbit(p[i][c]));
            for (int j = 0; j < i; j++) distinct &= !(p[i][0] == p[j][0] && p[i][1] == p[j][1] && p[i][2] == p[j][2]);
            /* each of the 48 images a point of the rule with the same weight */
            static const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
            for (int k = 0; k < 6; k++)
                for (int sg = 0; sg < 8; sg++) {
                    double x[3];
                    for (int c = 0; c < 3; c++) x[c] = (sg >> c & 1) ? -p[i][perm[k][c]] : p[i][perm[k][c]];
                    int found = 0;
                    for (int j = 0; j < n && !found; j++) found = p[j][0] == x[0] && p[j][1] == x[1] && p[j][2] == x[2] && w[j] == w[i];
                    sym &= found;
                }
        }
        CHECK(pos && inside && distinct && sym && zero && fabsl(sw - 8) <= 8 * 0x1p-50L, "degree %d: weights positive (sum 8 %+.1Le), points strictly inside, distinct, +0 never -0, the 48 symmetries kept", d, sw - 8);
    }
    /* the products of the same degree: n^3 for degree 2n - 1 */
    int fewer = 1;
    for (int r = 2; r < NR; r++) fewer &= mk_hex_rule(rule_deg[r], NULL, NULL) < product[r];
    CHECK(fewer, "fewer points than the Gauss products of the same degree: 14 < 27, 34 < 64, 58 < 125, 90 < 216, 148 < 343, 199 < 512, 282 < 729, 369 < 1000, 495 < 1331");
    /* degree 5: 6 points at distance sqrt(19/30) on the axes, 320/361 each, and 8 at (+-sqrt(19/33))^3, 121/361 each */
    const int n = mk_hex_rule(5, p, w);
    int five = n == 14;
    for (int i = 0; i < 14 && five; i++) {
        const double a = i < 6 ? sqrt(19.0 / 30) : sqrt(19.0 / 33), big = fmax(fabs(p[i][0]), fmax(fabs(p[i][1]), fabs(p[i][2])));
        five &= fabs(big - a) <= 0x1p-52 && fabs(w[i] - (i < 6 ? 320.0 : 121.0) / 361) <= 0x1p-52;
    }
    CHECK(five, "degree 5: Hammer and Stroud's closed form, a^2 19/30 and 19/33, weights 320/361 and 121/361");
    /* the order of an orbit's points: the generator's permutations, then the signs, the first coordinate's turning fastest */
    const double a = p[0][0], b = p[6][0];
    int order = a > 0 && b > 0;
    for (int i = 0; i < 6; i++)
        for (int c = 0; c < 3; c++) order &= p[i][c] == (c == i / 2 ? (i % 2 ? -a : a) : 0);
    for (int i = 0; i < 8; i++)
        for (int c = 0; c < 3; c++) order &= p[6 + i][c] == ((i >> c & 1) ? -b : b);
    CHECK(order, "the points' order in degree 5: (a, 0, 0) (-a, 0, 0) (0, a, 0) ..., then (b, b, b) (-b, b, b) (b, -b, b) ...");
}

/* smooth integrands that are no polynomials, on the cube itself, against closed forms */
static void smooth_rows(void)
{
    static double p[MK_HEXQ_MAXPTS][3], w[MK_HEXQ_MAXPTS];
    const double e0 = 8 * sinh(1.0) * (sinh(0.5) / 0.5) * (sinh(0.7) / 0.7), c0 = 8 * (sin(2.0) / 2) * sin(1.0) * (sin(1.5) / 1.5);
    double e[NR], c[NR];
    int fall = 1;
    for (int r = 0; r < NR; r++) {
        const int n = mk_hex_rule(rule_deg[r], p, w);
        long double se = 0, sc = 0;
        for (int i = 0; i < n; i++) se += w[i] * exp(p[i][0] + 0.5 * p[i][1] - 0.7 * p[i][2]), sc += w[i] * cos(2 * p[i][0] + p[i][1] + 1.5 * p[i][2]);
        e[r] = (double)fabsl(se / e0 - 1), c[r] = (double)fabsl(sc / c0 - 1);
        if (r) fall &= e[r] < fmax(e[r - 1] / (r < 3 ? 1 : 5), 4e-15) && c[r] < fmax(c[r - 1] / (r < 3 ? 1 : 5), 4e-15);
    }
    CHECK(fall && e[0] > 0.1 && c[0] > 0.1, "exp(x + y/2 - 0.7 z) and cos(2 x + y + 1.5 z) on the cube against their closed forms: from %.2f and %.2f of themselves at degree 1, %.1e and %.1e at 7, %.1e and %.1e at 13 to %.0e and %.0e at 21, each degree under the one below, from 7 under a fifth of it, or under 4e-15",
          e[0], c[0], e[3], c[3], e[6], c[6], e[NR - 1], c[NR - 1]);
}

/* a product rule of g points a direction from mk_gauss_legendre */
static int gauss_prod(int g, double p[][3], double w[])
{
    double x[32], wx[32];
    if (mk_gauss_legendre(g, x, wx)) return 0;
    int n = 0;
    for (int i = 0; i < g; i++)
        for (int j = 0; j < g; j++)
            for (int k = 0; k < g; k++) p[n][0] = x[i], p[n][1] = x[j], p[n][2] = x[k], w[n] = wx[i] * wx[j] * wx[k], n++;
    return n;
}

static const double S[8][3] = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1}, {-1, -1, 1}, {1, -1, 1}, {1, 1, 1}, {-1, 1, 1}};

static void map_rows(void)
{
    static double p[MK_HEXQ_MAXPTS][3], w[MK_HEXQ_MAXPTS], P[MK_HEXQ_MAXPTS][3], W[MK_HEXQ_MAXPTS], gp[1331][3], gw[1331], GP[1331][3], GW[1331];
    /* the reference cube itself */
    double X[8][3];
    memcpy(X, S, sizeof X);
    int n = mk_hex_rule(21, p, w), same = mk_hex_map(X, n, (const double(*)[3])p, w, P, W) == 0;
    double dmax = 0;
    for (int i = 0; i < n; i++) {
        for (int c = 0; c < 3; c++) dmax = fmax(dmax, fabs(P[i][c] - p[i][c]));
        dmax = fmax(dmax, fabs(W[i] - w[i]) / w[i]);
    }
    CHECK(same && dmax <= 8 * 0x1p-53, "on the reference cube: the points and weights back, within %.1e (det J 1)", dmax);
    /* parallelepipeds: polynomials of each rule's degree in x, y, z exact, against Gauss's 11^3 */
    int ok = 1;
    double worst = 0;
    const int ng = gauss_prod(11, gp, gw);
    for (int trial = 0; trial < 20; trial++) {
        double A[3][3], c0[3];
        for (int u = 0; u < 3; u++) {
            c0[u] = 3 * t_rand();
            for (int v = 0; v < 3; v++) A[u][v] = (u == v ? 1.5 : 0) + 0.4 * t_rand();
        }
        for (int k = 0; k < 8; k++)
            for (int u = 0; u < 3; u++) X[k][u] = c0[u] + A[u][0] * S[k][0] + A[u][1] * S[k][1] + A[u][2] * S[k][2];
        ok &= mk_hex_map(X, ng, (const double(*)[3])gp, gw, GP, GW) == 0;
        for (int r = 0; r < NR; r++) {
            const int d = rule_deg[r], m = mk_hex_rule(d, p, w);
            ok &= mk_hex_map(X, m, (const double(*)[3])p, w, P, W) == 0;
            /* a random polynomial of total degree d in x - c0 */
            double cf[20];
            int ex[20][3];
            for (int t = 0; t < 20; t++) {
                cf[t] = t_rand(), ex[t][0] = (int)((0.5 + 0.5 * t_rand()) * (d + 1)), ex[t][1] = (int)((0.5 + 0.5 * t_rand()) * (d + 1 - ex[t][0]));
                ex[t][2] = d - ex[t][0] - ex[t][1];
                if (ex[t][0] > d) ex[t][0] = d, ex[t][1] = ex[t][2] = 0;
            }
            long double q1 = 0, q2 = 0, sc = 0;
            for (int i = 0; i < m; i++)
                for (int t = 0; t < 20; t++) {
                    const long double v = W[i] * cf[t] * powil(P[i][0] - c0[0], ex[t][0]) * powil(P[i][1] - c0[1], ex[t][1]) * powil(P[i][2] - c0[2], ex[t][2]);
                    q1 += v;
                }
            for (int i = 0; i < ng; i++)
                for (int t = 0; t < 20; t++)
                    q2 += GW[i] * cf[t] * powil(GP[i][0] - c0[0], ex[t][0]) * powil(GP[i][1] - c0[1], ex[t][1]) * powil(GP[i][2] - c0[2], ex[t][2]),
                    sc += fabsl(GW[i] * cf[t] * powil(GP[i][0] - c0[0], ex[t][0]) * powil(GP[i][1] - c0[1], ex[t][1]) * powil(GP[i][2] - c0[2], ex[t][2]));
            worst = fmax(worst, (double)(fabsl(q1 - q2) / sc));
        }
    }
    CHECK(ok && worst < 1e-13, "20 parallelepipeds: polynomials of each rule's degree exact, against Gauss's 11^3 (largest difference %.1e of the sum of |terms|)", worst);
    /* trilinear hexahedra: the volume against Gauss's 2^3, exact for det J (degree at most 2 in each variable, 4 in all) */
    double wv[NR] = {0}, g3 = 0;
    int okv = 1;
    for (int trial = 0; trial < 200; trial++) {
        for (int k = 0; k < 8; k++)
            for (int u = 0; u < 3; u++) X[k][u] = S[k][u] + 0.3 * t_rand();
        const int n2 = gauss_prod(2, gp, gw);
        okv &= mk_hex_map(X, n2, (const double(*)[3])gp, gw, GP, GW) == 0;
        long double v2 = 0, v3 = 0;
        for (int i = 0; i < n2; i++) v2 += GW[i];
        const int n3 = gauss_prod(3, gp, gw);
        okv &= mk_hex_map(X, n3, (const double(*)[3])gp, gw, GP, GW) == 0;
        for (int i = 0; i < n3; i++) v3 += GW[i];
        g3 = fmax(g3, (double)fabsl(v3 / v2 - 1));
        for (int r = 0; r < NR; r++) {
            const int m = mk_hex_rule(rule_deg[r], p, w);
            okv &= mk_hex_map(X, m, (const double(*)[3])p, w, P, W) == 0;
            long double v = 0;
            for (int i = 0; i < m; i++) v += W[i];
            wv[r] = fmax(wv[r], (double)fabsl(v / v2 - 1));
        }
    }
    double wvmax = 0;
    for (int r = 1; r < NR; r++) wvmax = fmax(wvmax, wv[r]);
    CHECK(okv && g3 < 1e-14 && wvmax < 2e-14 && wv[0] > 1e-4,
          "200 trilinear hexahedra (corners moved up to 0.3): the volume by every rule of degree 3 to 21 Gauss's 2^3 to %.1e (3^3: %.1e); the centre off by up to %.1e", wvmax, g3, wv[0]);
    /* a smooth integrand on one of them: each degree closer, against Gauss's 24^3 */
    for (int k = 0; k < 8; k++)
        for (int u = 0; u < 3; u++) X[k][u] = S[k][u] + 0.25 * t_rand();
    double xg[32], wg[32];
    long double ref = 0;
    mk_gauss_legendre(24, xg, wg);
    for (int i = 0; i < 24; i++)
        for (int j = 0; j < 24; j++)
            for (int k = 0; k < 24; k++) {
                const double r3[1][3] = {{xg[i], xg[j], xg[k]}}, w3[1] = {wg[i] * wg[j] * wg[k]};
                double P1[1][3], W1[1];
                mk_hex_map(X, 1, r3, w3, P1, W1);
                ref += W1[0] * exp(P1[0][0] + 0.5 * P1[0][1] - 0.7 * P1[0][2]) * cos(P1[0][2]);
            }
    double err[NR];
    for (int r = 0; r < NR; r++) {
        const int m = mk_hex_rule(rule_deg[r], p, w);
        mk_hex_map(X, m, (const double(*)[3])p, w, P, W);
        long double s = 0;
        for (int i = 0; i < m; i++) s += W[i] * exp(P[i][0] + 0.5 * P[i][1] - 0.7 * P[i][2]) * cos(P[i][2]);
        err[r] = (double)fabsl(s / ref - 1);
    }
    int down = 1;
    for (int r = 3; r < NR; r++) down &= err[r] < err[r - 2];
    CHECK(down && err[NR - 1] < 1e-12, "exp(x + y/2 - 0.7 z) cos z on a trilinear hexahedron: relative errors from %.1e at degree 3 to %.1e at 11 and %.1e at 21, each under the one 4 degrees below", err[1], err[5], err[NR - 1]);
    /* refusals: the cube mirrored (det J -1), flat, a NaN corner, n < 0; n = 0 */
    memcpy(X, S, sizeof X);
    for (int k = 0; k < 8; k++) X[k][0] = -X[k][0];
    n = mk_hex_rule(5, p, w);
    CHECK(mk_hex_map(X, n, (const double(*)[3])p, w, P, W) == -1 && W[0] < 0 && fabs(W[0] + w[0]) < 1e-15, "refused: the cube mirrored (det J -1), every weight still written (negative)");
    memcpy(X, S, sizeof X);
    for (int k = 0; k < 8; k++) X[k][2] = 0;
    CHECK(mk_hex_map(X, n, (const double(*)[3])p, w, P, W) == -1, "refused: a flat hexahedron (det J 0)");
    memcpy(X, S, sizeof X);
    X[6][1] = NAN;
    CHECK(mk_hex_map(X, n, (const double(*)[3])p, w, P, W) == -1, "refused: a NaN corner");
    memcpy(X, S, sizeof X);
    X[6][0] = X[6][1] = X[6][2] = -0.9; /* one corner pushed through the centre: det J negative near it */
    const int n11 = mk_hex_rule(21, p, w);
    CHECK(mk_hex_map(X, n11, (const double(*)[3])p, w, P, W) == -1, "refused: a corner pushed through the centre (det J negative at some points)");
    memcpy(X, S, sizeof X);
    CHECK(mk_hex_map(X, -1, (const double(*)[3])p, w, P, W) == -1 && mk_hex_map(X, 0, (const double(*)[3])p, w, P, W) == 0, "refused: n -1; n 0 taken");
    /* in place */
    for (int k = 0; k < 8; k++) X[k][0] = 2 * S[k][0] + 1;
    n = mk_hex_rule(9, p, w);
    memcpy(P, p, sizeof(double) * 3 * n), memcpy(W, w, sizeof(double) * n);
    int inpl = mk_hex_map(X, n, (const double(*)[3])P, W, P, W) == 0;
    double din = 0;
    for (int i = 0; i < n; i++) din = fmax(din, fmax(fabs(P[i][0] - (2 * p[i][0] + 1)) / 3, fabs(W[i] - 2 * w[i]) / (2 * w[i])));
    inpl &= din <= 8 * 0x1p-53;
    CHECK(inpl, "in place: x stretched by 2 and moved by 1, the weights doubled, within %.1e (8 2^-53 of 3 and of 2 w)", din);
}

/* far from the origin: the unit cube [0, 1]^3 and a warped cell moved by offsets their corners hold exactly give every
   rule's weights bit for bit as at home and the places moved (the cube's, from corner 0 at the origin, are T + x, one
   rounding); a fold between the points (det J -1/65536 at two corners) passes every rule and is refused at its corner */
static void far_rows(void)
{
    static double p[MK_HEXQ_MAXPTS][3], w[MK_HEXQ_MAXPTS], P0[MK_HEXQ_MAXPTS][3], W0[MK_HEXQ_MAXPTS], P[MK_HEXQ_MAXPTS][3], W[MK_HEXQ_MAXPTS];
    static const double T[] = {0x1p20, 0x1p32, 0x1p40, 0x1p44, 0x1p47, 0x1p50, 0x1p51, 0x1p52, -0x1p52, 0x1.8p49 + 5, -1e15};
    enum { NT = sizeof T / sizeof *T };
    double X0[8][3], X[8][3], Y0[8][3], Y[8][3];
    for (int k = 0; k < 8; k++)
        for (int u = 0; u < 3; u++) {
            X0[k][u] = (S[k][u] + 1) / 2;
            Y0[k][u] = u == 0 ? S[k][0] * (1 + S[k][2] / 4) : u == 1 ? S[k][1] * (1 + S[k][2] / 8) : S[k][2]; /* dyadic */
        }
    int ok = 1, rcs = 0, wsame = 1, psame = 1, ysame = 1;
    double vworst = 0;
    for (int r = 0; r < NR; r++) {
        const int n = mk_hex_rule(rule_deg[r], p, w);
        ok &= mk_hex_map(X0, n, (const double(*)[3])p, w, P0, W0) == 0;
        for (int t = 0; t < NT; t++) {
            for (int k = 0; k < 8; k++)
                for (int u = 0; u < 3; u++) X[k][u] = T[t] + X0[k][u];
            rcs += mk_hex_map(X, n, (const double(*)[3])p, w, P, W) == 0;
            long double v = 0;
            for (int i = 0; i < n; i++) {
                v += W[i];
                wsame &= !memcmp(&W[i], &W0[i], sizeof W[i]);
                for (int c = 0; c < 3; c++) {
                    const double want = T[t] + P0[i][c];
                    psame &= !memcmp(&P[i][c], &want, sizeof want);
                }
            }
            if (r) vworst = fmax(vworst, (double)fabsl(v - 1));
        }
        ok &= mk_hex_map(Y0, n, (const double(*)[3])p, w, P0, W0) == 0;
        for (int t = 0; t < 4; t++) {
            for (int k = 0; k < 8; k++)
                for (int u = 0; u < 3; u++) Y[k][u] = T[t] + Y0[k][u];
            ok &= mk_hex_map(Y, n, (const double(*)[3])p, w, P, W) == 0;
            ysame &= !memcmp(W, W0, sizeof(double) * (size_t)n);
        }
    }
    CHECK(ok && rcs == NR * NT && wsame && psame && ysame && vworst <= 4 * 0x1p-52,
          "the unit cube moved by %d offsets 2^20 to 2^52 (and -2^52, 3 2^48 + 5, -1e15), 11 rules each: every map 0, every weight the cube's at the origin bit for bit (volume 1 within %.1e), every place T + its place there; a warped cell at 4 of them, its weights bit for bit", NT, vworst);
    /* x = r, y = s, z = t (1 - (65537/262144)(1 + r)(1 + s)): det J = 1 - (65537/262144)(1 + r)(1 + s), -1/65536 at r = s = 1 */
    for (int k = 0; k < 8; k++) X[k][0] = S[k][0], X[k][1] = S[k][1], X[k][2] = S[k][2] * (1 - (65537.0 / 262144) * (1 + S[k][0]) * (1 + S[k][1]));
    int pass = 0;
    double least = INFINITY;
    for (int r = 0; r < NR; r++) {
        const int n = mk_hex_rule(rule_deg[r], p, w);
        pass += mk_hex_map(X, n, (const double(*)[3])p, w, P, W) == 0;
        for (int i = 0; i < n; i++) least = fmin(least, W[i] / w[i]);
    }
    const double c1[1][3] = {{1, 1, 1}}, c2[1][3] = {{1, 1, -1}}, w1[1] = {1};
    double Pc[1][3], Wc[2];
    const int rc1 = mk_hex_map(X, 1, c1, w1, Pc, Wc), rc2 = mk_hex_map(X, 1, c2, w1, Pc, Wc + 1);
    CHECK(pass == NR && least > 0 && rc1 == -1 && rc2 == -1 && Wc[0] == -1.0 / 65536 && Wc[1] == -1.0 / 65536,
          "a fold between the points (det J -1/65536 at the corners r = s = 1): all %d rules return 0, the least det J at their points %.4g; the corners (1, 1, +-1) given as points -1, det J %g and %g", pass, least, Wc[0], Wc[1]);
}

int main(void)
{
    rule_rows();
    smooth_rows();
    map_rows();
    far_rows();
    return wrong;
}
