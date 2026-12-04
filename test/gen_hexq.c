/* Make mk_hexq.h's table of rules from starting values. test/search_hexq.c found them, to the digits given here; Newton's
   method on the moment equations in double-double arithmetic gives the rest, and each rule is checked before it is
   printed: every monomial up to its degree, weights positive, points inside. Degree 1, 3 and 5 are closed forms. */
#include "../include/mk_dd.h"
#include <float.h>
#include <stdio.h>
#include <string.h>

enum { NTYPE = 7, MAXORB = 32, MAXEQ = 80, MAXUN = 128, MAXEVEN = 10 };
typedef struct { int type; double v[4]; } start; /* the type's free coordinates, then each point's weight */
static const int points[NTYPE] = {1, 6, 8, 12, 24, 24, 48}, name[NTYPE] = {1, 6, 8, 12, 24, 25, 48}, coords[NTYPE] = {0, 1, 1, 1, 2, 2, 3};

static const start starts[] = {
#include "gen_hexq_starts.h"
};
enum { NSTART = sizeof starts / sizeof *starts };

static int type_of(int nm) { int t = 0; while (t < NTYPE && name[t] != nm) t++; return t; }
static mk_dd dd(double x) { return (mk_dd){x, 0}; }
static void place(int t, const mk_dd *q, mk_dd x[3])
{
    static const int from[NTYPE][3] = {{3, 3, 3}, {0, 3, 3}, {0, 0, 0}, {0, 0, 3}, {0, 1, 3}, {0, 0, 1}, {0, 1, 2}};
    for (int c = 0; c < 3; c++) x[c] = from[t][c] == 3 ? dd(0) : q[from[t][c]];
}
/* the even Legendre polynomials P_0, P_2, ..., P_2m and their derivatives */
static void legendre(mk_dd x, int m, mk_dd *L, mk_dd *D)
{
    mk_dd p0 = dd(1), p1 = x, d0 = dd(0), d1 = dd(1);
    L[0] = p0, D[0] = d0;
    for (int n = 2; n <= 2 * m; n++) {
        const mk_dd xp = mk_dd_mul(x, p1);
        const mk_dd p2 = mk_dd_div_d(mk_dd_sub(mk_dd_mul_d(xp, 2 * n - 1), mk_dd_mul_d(p0, n - 1)), n);
        const mk_dd d2 = mk_dd_add(d0, mk_dd_mul_d(p1, 2 * n - 1));
        p0 = p1, p1 = p2, d0 = d1, d1 = d2;
        if (n % 2 == 0) L[n / 2] = p1, D[n / 2] = d1;
    }
}
/* the equations: the sum of w P_2i(x) P_2j(y) P_2k(z) over the rule's points, i >= j >= k and 2 (i + j + k) <= degree,
   is 8 for i = 0 and 0 for the others. The other polynomials of the degree follow from the cube's symmetries. */
static int eq[MAXEQ][3], neq;
static double scale[MAXEQ]; /* the polynomial's norm's inverse, about */
static void equations(int m)
{
    neq = 0;
    for (int d = 0; d <= m; d++)
        for (int i = d; i >= 0; i--)
            for (int j = d - i < i ? d - i : i; j >= 0; j--)
                if (d - i - j <= j) {
                    const int k = d - i - j;
                    eq[neq][0] = i, eq[neq][1] = j, eq[neq][2] = k;
                    scale[neq++] = sqrt((2 * i + 0.5) * (2 * j + 0.5) * (2 * k + 0.5));
                }
}
typedef struct { int n, type[MAXORB]; mk_dd v[MAXORB][4]; } rule;

/* the mean over the 6 permutations of F_i(x) G_j(y) H_k(z) */
static mk_dd mean6(const mk_dd *F, const mk_dd *G, const mk_dd *H, const int *e)
{
    static const int p[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    mk_dd s = dd(0);
    for (int k = 0; k < 6; k++) s = mk_dd_add(s, mk_dd_mul(mk_dd_mul(F[e[p[k][0]]], G[e[p[k][1]]]), H[e[p[k][2]]]));
    return mk_dd_div_d(s, 6);
}
static mk_dd J[MAXEQ][MAXUN], R[MAXEQ], K[MAXEQ][MAXEQ], d[MAXUN];
/* the residuals R and their derivatives J; the largest residual */
static double residuals(const rule *r, int m)
{
    for (int e = 0; e < neq; e++) R[e] = dd(e ? 0 : -8);
    int u = 0;
    for (int o = 0; o < r->n; o++) {
        const int t = r->type[o], nc = coords[t];
        mk_dd x[3], L[3][MAXEVEN + 1], D[3][MAXEVEN + 1];
        place(t, r->v[o], x);
        for (int c = 0; c < 3; c++) legendre(x[c], m, L[c], D[c]);
        const mk_dd w = mk_dd_mul_d(r->v[o][nc], points[t]);
        for (int e = 0; e < neq; e++) {
            const mk_dd f = mean6(L[0], L[1], L[2], eq[e]);
            R[e] = mk_dd_add(R[e], mk_dd_mul(w, f));
            J[e][u + nc] = mk_dd_mul_d(f, points[t]);
            if (!nc) continue;
            const mk_dd g[3] = {mk_dd_mul(w, mean6(D[0], L[1], L[2], eq[e])), mk_dd_mul(w, mean6(L[0], D[1], L[2], eq[e])), mk_dd_mul(w, mean6(L[0], L[1], D[2], eq[e]))};
            switch (t) {
            case 1: J[e][u] = g[0]; break;
            case 2: J[e][u] = mk_dd_add(mk_dd_add(g[0], g[1]), g[2]); break;
            case 3: J[e][u] = mk_dd_add(g[0], g[1]); break;
            case 4: J[e][u] = g[0], J[e][u + 1] = g[1]; break;
            case 5: J[e][u] = mk_dd_add(g[0], g[1]), J[e][u + 1] = g[2]; break;
            default: J[e][u] = g[0], J[e][u + 1] = g[1], J[e][u + 2] = g[2];
            }
        }
        u += nc + 1;
    }
    double worst = 0;
    for (int e = 0; e < neq; e++) worst = fmax(worst, fabs(R[e].hi));
    return worst;
}
/* one Newton step, the shortest where the unknowns are more than the equations: d = -J^T (J J^T)^-1 R, by Cholesky */
static int newton(rule *r, int unknowns)
{
    for (int a = 0; a < neq; a++) {
        R[a] = mk_dd_mul_d(R[a], scale[a]);
        for (int u = 0; u < unknowns; u++) J[a][u] = mk_dd_mul_d(J[a][u], scale[a]);
    }
    for (int a = 0; a < neq; a++)
        for (int b = 0; b <= a; b++) {
            mk_dd s = dd(0);
            for (int u = 0; u < unknowns; u++) s = mk_dd_add(s, mk_dd_mul(J[a][u], J[b][u]));
            for (int k = 0; k < b; k++) s = mk_dd_sub(s, mk_dd_mul(K[a][k], K[b][k]));
            if (a == b) {
                if (!(s.hi > 0)) return -1;
                K[a][a] = mk_dd_sqrt(s);
            } else K[a][b] = mk_dd_div(s, K[b][b]);
        }
    for (int a = 0; a < neq; a++) {
        for (int k = 0; k < a; k++) R[a] = mk_dd_sub(R[a], mk_dd_mul(K[a][k], R[k]));
        R[a] = mk_dd_div(R[a], K[a][a]);
    }
    for (int a = neq - 1; a >= 0; a--) {
        for (int k = a + 1; k < neq; k++) R[a] = mk_dd_sub(R[a], mk_dd_mul(K[k][a], R[k]));
        R[a] = mk_dd_div(R[a], K[a][a]);
    }
    for (int u = 0; u < unknowns; u++) {
        d[u] = dd(0);
        for (int a = 0; a < neq; a++) d[u] = mk_dd_add(d[u], mk_dd_mul(J[a][u], R[a]));
    }
    int u = 0;
    for (int o = 0; o < r->n; o++)
        for (int c = 0; c <= coords[r->type[o]]; c++) r->v[o][c] = mk_dd_sub(r->v[o][c], d[u++]);
    return 0;
}
/* the largest error over the monomials of total degree n with even exponents (the odd ones vanish by symmetry) */
static double monomials(const rule *r, int n)
{
    double worst = 0;
    for (int a = 0; a <= n; a += 2)
        for (int b = 0; b <= a && a + b <= n; b += 2) {
            const int c = n - a - b, e[3] = {a / 2, b / 2, c / 2};
            if (c > b) continue;
            mk_dd s = dd(0), P[3][MAXEVEN + 2];
            for (int o = 0; o < r->n; o++) {
                const int t = r->type[o];
                mk_dd x[3];
                place(t, r->v[o], x);
                for (int k = 0; k < 3; k++) {
                    P[k][0] = dd(1);
                    for (int i = 1; i <= MAXEVEN + 1; i++) P[k][i] = mk_dd_mul(P[k][i - 1], mk_dd_mul(x[k], x[k]));
                }
                s = mk_dd_add(s, mk_dd_mul(mk_dd_mul_d(r->v[o][coords[t]], points[t]), mean6(P[0], P[1], P[2], e)));
            }
            s = mk_dd_sub(s, mk_dd_div_d(dd(8), (double)((a + 1) * (b + 1) * (c + 1))));
            worst = fmax(worst, fabs(s.hi));
        }
    return worst;
}
static int orbit(const rule *r, int o)
{
    const int t = r->type[o];
    mk_dd x[3];
    place(t, r->v[o], x);
    return printf("    {%d, %.17g, %.17g, %.17g, %.17g},\n", name[t], x[0].hi, x[1].hi, x[2].hi, r->v[o][coords[t]].hi);
}

int main(int argc, char **argv)
{
    const int report = argc == 2 && !strcmp(argv[1], "--report"); /* a line a rule instead of the table */
    if (argc > 1 && !report) return fputs("usage: gen_hexq [--report]\n", stderr), 1;
    int table[16][4] = {{1, 1, 0, 1}, {3, 8, 1, 1}}, nr = 2, first = 2, most = 0;
    if (report) puts("degree\tpoints\torbits\tequations\tunknowns\tsteps\tresidual\tmonomials\tnext_degree\tleast_weight\tlargest_weight\tlargest_coordinate");
    else {
        puts("/* BEGIN generated hexahedron rules */");
        puts("/* the orbits: {type, a, b, c, w}, the generator's coordinates and the weight of each of its points. Types by their\n"
             "   point counts: 1 (0, 0, 0), 6 (a, 0, 0), 8 (a, a, a), 12 (a, a, 0), 24 (a, b, 0), 25 (a, a, b; 24 points), 48\n"
             "   (a, b, c). Made by test/gen_hexq.c, which solves the moment equations to 1e-30 and rounds. */");
        puts("static const double mk_hexq_orb_[][5] = {\n    /* degree 1: 1 point */\n    {1, 0, 0, 0, 8},\n    /* degree 3: 8 points */");
        puts("#if defined(MK_MUTATE) && MK_MUTATE == 929");
        printf("    {8, %.17g, %.17g, %.17g, 1}, /* planted fault: 1/sqrt 2 for 1/sqrt 3 */\n", sqrt(0.5), sqrt(0.5), sqrt(0.5));
        const double g = mk_dd_sqrt(mk_dd_div_d(dd(1), 3)).hi;
        printf("#else\n    {8, %.17g, %.17g, %.17g, 1},\n#endif\n", g, g, g);
    }
    for (int at = 0; at < NSTART;) {
        /* a rule: {0, {degree, points}} and its orbits */
        const int degree = (int)starts[at].v[0], want = (int)starts[at].v[1], m = degree / 2;
        if (starts[at].type || degree % 2 == 0 || m > MAXEVEN) return fputs("gen_hexq: bad starting values\n", stderr), 1;
        rule r = {0};
        int unknowns = 0, n = 0;
        for (at++; at < NSTART && starts[at].type; at++) {
            const int t = r.type[r.n] = type_of(starts[at].type);
            if (t == NTYPE || r.n == MAXORB) return fputs("gen_hexq: bad orbit\n", stderr), 1;
            for (int c = 0; c <= coords[t]; c++) r.v[r.n][c] = dd(starts[at].v[c]);
            r.n++, unknowns += coords[t] + 1, n += points[t];
        }
        equations(m);
        if (degree == 5) { /* (a, 0, 0) and (b, b, b): a^2 = 19/30, weight 320/361; b^2 = 19/33, weight 121/361 */
            r.v[0][0] = mk_dd_sqrt(mk_dd_div_d(dd(19), 30)), r.v[0][1] = mk_dd_div_d(dd(320), 361);
            r.v[1][0] = mk_dd_sqrt(mk_dd_div_d(dd(19), 33)), r.v[1][1] = mk_dd_div_d(dd(121), 361);
        }
        /* until a step no longer lowers the residual */
        double worst = residuals(&r, m);
        int steps = 0;
        for (; degree > 5 && steps < 12; steps++) {
            const rule before = r;
            if (newton(&r, unknowns)) return fprintf(stderr, "gen_hexq: degree %d: singular\n", degree), 1;
            const double now = residuals(&r, m);
            if (!(now < worst)) { r = before; break; }
            worst = now;
        }
        double mono = 0, wmin = INFINITY, wmax = 0, xmax = 0;
        for (int k = 0; k < degree; k += 2) mono = fmax(mono, monomials(&r, k));
        const double next = monomials(&r, degree + 1);
        for (int o = 0; o < r.n; o++) {
            const int nc = coords[r.type[o]];
            wmin = fmin(wmin, r.v[o][nc].hi), wmax = fmax(wmax, r.v[o][nc].hi);
            for (int c = 0; c < nc; c++) xmax = fmax(xmax, fabs(r.v[o][c].hi));
        }
        if (n != want || !(worst < 1e-30) || !(mono < 1e-30) || !(next > 1e-9) || !(wmin > 0) || !(xmax < 1))
            return fprintf(stderr, "gen_hexq: degree %d: %d points, residual %.1e, monomials %.1e, next %.1e, least weight %.1e, largest coordinate %.17g\n", degree, n, worst, mono, next, wmin, xmax), 1;
        if (report) printf("%d\t%d\t%d\t%d\t%d\t%d\t%.1e\t%.1e\t%.1e\t%.3g\t%.3g\t%.6f\n", degree, n, r.n, neq, unknowns, steps, worst, mono, next, wmin, wmax, xmax);
        else {
            printf("    /* degree %d: %d points */\n", degree, n);
            for (int o = 0; o < r.n; o++) orbit(&r, o);
        }
        if (nr == 16) return 1;
        table[nr][0] = degree, table[nr][1] = n, table[nr][2] = first, table[nr][3] = r.n, nr++, first += r.n;
    }
    for (int i = 0; i < nr; i++) if (table[i][1] > most) most = table[i][1];
    if (!report) {
        puts("};\n/* each rule: its degree, its point count, its first orbit and its number of orbits */\nstatic const int mk_hexq_rules_[][4] = {");
        for (int i = 0; i < nr; i++) printf("    {%d, %d, %d, %d},\n", table[i][0], table[i][1], table[i][2], table[i][3]);
        printf("};\n#define MK_HEXQ_MAXDEG %d /* the highest degree with a rule here */\n#define MK_HEXQ_MAXPTS %d /* the most points a rule has */\n", table[nr - 1][0], most);
        puts("/* END generated hexahedron rules */");
    }
    return fflush(stdout) == EOF;
}
