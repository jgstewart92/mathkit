/* Search for the rules of mk_hexq.h from nothing but the moment equations and a seed: fully symmetric on [-1, 1]^3,
   weights positive, points inside, as few points as it finds.
       search_hexq DEGREE SECONDS SEED [LOG]
   DEGREE odd, 5 to 21; SECONDS of processor time. Each rule with fewer points than those before it, or as many and a
   lower pick number, is printed in the form of test/gen_hexq_starts.h. LOG: a line a trial. A trial is its seed's and
   its number's alone, given the rules found before it; another libm walks elsewhere and finds other rules.

   A rule is a set of orbits of the cube's 48 symmetries, of 7 types: 1 (0, 0, 0), 6 (a, 0, 0), 8 (a, a, a), 12 (a, a, 0),
   24 (a, b, 0), 25 (a, a, b; 24 points) and 48 (a, b, c). Equations: the sum of w phi over the rule's points is
   the integral of phi, for the invariant orthonormal polynomials phi to the degree: products of even Legendre polynomials
   symmetrised over the axes (as test/gen_hexq.c). Unknowns: each orbit's total weight s^2 and coordinates sin(theta), so
   that no weight is negative and no point outside.
   Structures, the numbers of orbits of each type, come from a count: the invariants that vanish on a set of planes and
   axes of symmetry see only the orbits off it, whose unknowns must be at least as many. A trial takes a structure and a
   start (random, or a rule already found with orbits dropped, added or moved onto a plane or axis of symmetry) and solves
   by Levenberg-Marquardt. The rules found make a pool, the fewest points first; a pool that has not improved for a
   while is emptied and a new walk begins.
   Between rules of one count the pick number decides: the root of the sum of squares of the rule's moments of the next
   even degree, plus those of the one after over 16 (both weights MADE UP): the first terms of its error. */
#include "../include/mk_linalg.h"
#include "../include/mk_rng.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { NT = 7, MAXEQ = 68, MAXPHI = 128, MAXORB = 48, MAXUN = 160, POOL = 40, MAXSLACK = 8 };
enum { STALL = 2000 }; /* trials without fewer points before a new walk; twice that for a walk at the least count yet (MADE UP) */
static const int points[NT] = {1, 6, 8, 12, 24, 24, 48}, coords[NT] = {0, 1, 1, 1, 2, 2, 3}, name[NT] = {1, 6, 8, 12, 24, 25, 48};
static const double PI = 3.14159265358979323846;

typedef struct { int n, type[MAXORB]; double s[MAXORB], th[MAXORB][3]; } rule;

static mk_rng rg;
static double U(void) { return mk_rng_u53(&rg); }

/* the basis: i >= j >= k, P_2i(x) P_2j(y) P_2k(z) over the distinct permutations, orthonormal; by degree */
static int nphi, ix[MAXPHI][3], half[MAXPHI]; /* half the degree */
static double norm[MAXPHI];
static int basis(int m)
{
    nphi = 0;
    for (int d = 0; d <= m; d++)
        for (int i = d; i >= 0; i--)
            for (int j = d - i < i ? d - i : i; j >= 0; j--) {
                const int k = d - i - j;
                if (k > j) continue;
                ix[nphi][0] = i, ix[nphi][1] = j, ix[nphi][2] = k, half[nphi] = d;
                norm[nphi++] = sqrt(i == j && j == k ? 1 : i == j || j == k ? 3 : 6) / 6;
            }
    return nphi;
}
static void legendre(double x, int m, double *L, double *D)
{
    double p0 = 1, p1 = x, d0 = 0, d1 = 1;
    L[0] = sqrt(0.5), D[0] = 0;
    for (int n = 2; n <= 2 * m; n++) {
        const double p2 = ((2 * n - 1) * x * p1 - (n - 1) * p0) / n, d2 = d0 + (2 * n - 1) * p1;
        p0 = p1, p1 = p2, d0 = d1, d1 = d2;
        if (n % 2 == 0) L[n / 2] = sqrt(n + 0.5) * p2, D[n / 2] = sqrt(n + 0.5) * d2;
    }
}
static void place(int t, const double *q, double *x)
{
    x[0] = t ? q[0] : 0;
    x[1] = t == 2 || t == 3 || t == 5 ? q[0] : t == 4 || t == 6 ? q[1] : 0;
    x[2] = t == 2 ? q[0] : t == 5 ? q[1] : t == 6 ? q[2] : 0;
}
/* phi[b], b < M, at an orbit's generator and, with g, the derivatives to its free coordinates */
static void phi(int t, const double *q, int m, int M, double *f, double (*g)[MAXEQ])
{
    double x[3], L[3][16], D[3][16];
    place(t, q, x);
    for (int c = 0; c < 3; c++) legendre(x[c], m, L[c], D[c]);
    const double *X = L[0], *Y = L[1], *Z = L[2], *A = D[0], *B = D[1], *C = D[2];
    for (int b = 0; b < M; b++) {
        const int i = ix[b][0], j = ix[b][1], k = ix[b][2];
        const double jk = Y[j] * Z[k] + Y[k] * Z[j], ik = Y[i] * Z[k] + Y[k] * Z[i], ij = Y[i] * Z[j] + Y[j] * Z[i];
        f[b] = norm[b] * (X[i] * jk + X[j] * ik + X[k] * ij);
        if (!g || !t) continue;
        const double gx = norm[b] * (A[i] * jk + A[j] * ik + A[k] * ij);
        const double gy = norm[b] * (B[i] * (X[j] * Z[k] + X[k] * Z[j]) + B[j] * (X[i] * Z[k] + X[k] * Z[i]) + B[k] * (X[i] * Z[j] + X[j] * Z[i]));
        const double gz = norm[b] * (C[i] * (X[j] * Y[k] + X[k] * Y[j]) + C[j] * (X[i] * Y[k] + X[k] * Y[i]) + C[k] * (X[i] * Y[j] + X[j] * Y[i]));
        switch (t) {
        case 1: g[0][b] = gx; break;
        case 2: g[0][b] = gx + gy + gz; break;
        case 3: g[0][b] = gx + gy; break;
        case 4: g[0][b] = gx, g[1][b] = gy; break;
        case 5: g[0][b] = gx + gy, g[1][b] = gz; break;
        default: g[0][b] = gx, g[1][b] = gy, g[2][b] = gz;
        }
    }
}
/* the residuals R over M equations, with Jt their derivatives (a row an unknown); the sum of squares */
static double residuals(const rule *r, int m, int M, double *R, double (*Jt)[MAXEQ])
{
    for (int b = 0; b < M; b++) R[b] = 0;
    R[0] = -sqrt(8);
    int u = 0;
    for (int o = 0; o < r->n; o++) {
        const int t = r->type[o];
        double q[3], f[MAXPHI], g[3][MAXEQ];
        for (int c = 0; c < coords[t]; c++) q[c] = sin(r->th[o][c]);
        phi(t, q, m, M, f, Jt ? g : NULL);
        const double W = r->s[o] * r->s[o];
        for (int b = 0; b < M; b++) R[b] += W * f[b];
        if (!Jt) continue;
        for (int b = 0; b < M; b++) Jt[u][b] = 2 * r->s[o] * f[b];
        u++;
        for (int c = 0; c < coords[t]; c++, u++) {
            const double k = W * cos(r->th[o][c]);
            for (int b = 0; b < M; b++) Jt[u][b] = k * g[c][b];
        }
    }
    double e = 0;
    for (int b = 0; b < M; b++) e += R[b] * R[b];
    return e;
}
/* Levenberg-Marquardt: the step -J^T (J J^T + mu)^-1 R; the residual's norm */
static double solve(rule *r, int m, int M, int *iterations)
{
    static double R[MAXEQ], R2[MAXEQ], Jt[MAXUN][MAXEQ], K[MAXEQ * MAXEQ], A[MAXEQ * MAXEQ], y[MAXEQ];
    double e = residuals(r, m, M, R, Jt), mu = 1e-2, e30 = e;
    int n = 0, fresh = 1, it = 0;
    for (int o = 0; o < r->n; o++) n += 1 + coords[r->type[o]];
    for (; it < 400 && e > 1e-27 && mu < 1e6; it++) {
        if (it % 30 == 29) { /* given up when 30 steps do not halve it */
            if (e > 1e-12 && e > 0.5 * e30) break;
            e30 = e;
        }
        if (fresh) {
            memset(K, 0, sizeof K);
            for (int u = 0; u < n; u++)
                for (int a = 0; a < M; a++)
                    for (int b = 0; b <= a; b++) K[a * M + b] += Jt[u][a] * Jt[u][b];
        }
        memcpy(A, K, sizeof(double) * (size_t)(M * M));
        for (int a = 0; a < M; a++) A[a * M + a] += mu, y[a] = R[a];
        fresh = 0;
        rule t = *r;
        double step2 = 0, e2 = INFINITY;
        if (!mk_chol(A, M) && !mk_chol_solve(A, M, y)) {
            int u = 0;
            for (int o = 0; o < r->n; o++)
                for (int c = 0; c <= coords[r->type[o]]; c++, u++) {
                    double d = 0;
                    for (int a = 0; a < M; a++) d += Jt[u][a] * y[a];
                    step2 += d * d;
                    if (c) t.th[o][c - 1] -= d; else t.s[o] -= d;
                }
            if (step2 <= 1) e2 = residuals(&t, m, M, R2, NULL);
        }
        if (e2 < e) *r = t, e = residuals(r, m, M, R, Jt), fresh = 1, mu = fmax(0.2 * mu, 1e-16);
        else mu = 5 * mu + 1e-15;
    }
    *iterations = it;
    return sqrt(e);
}

/* loci: bit t for the points of type t, closed under the types within them */
static const int within[NT] = {1, 1 | 2, 1 | 4, 1 | 8, 1 | 2 | 8 | 16, 1 | 2 | 4 | 8 | 32, 127};
static int loci, locus[64], need[64]; /* the unknowns the orbits off each must have: the invariants that vanish on it */
static void count_invariants(int m, int M)
{
    for (int V = 0; V < 64; V++) {
        int closed = 0, n = 0, rank = 0;
        for (int t = 0; t < 6; t++) if (V >> t & 1) closed |= within[t];
        if (closed != V) continue;
        /* the rank of the invariants on it, from points drawn on it, by pivoted Gram-Schmidt */
        static double S[400][MAXPHI];
        for (int t = 0; t < 6; t++)
            for (int i = 0; V >> t & 1 && i < (t == 0 ? 1 : coords[t] == 1 ? 25 : 130); i++) {
                const double a = U(), b = U(), q[3] = {sin(a * PI / 2), sin(b * PI / 2), 0};
                phi(t, q, m, M, S[n++], NULL);
            }
        for (; rank < n && rank < M; rank++) {
            int p = -1;
            double best = 1e-12;
            for (int i = rank; i < n; i++) {
                double z = 0;
                for (int b = 0; b < M; b++) z += S[i][b] * S[i][b];
                if (z > best) best = z, p = i;
            }
            if (p < 0) break;
            for (int b = 0; b < M; b++) { const double z = S[p][b]; S[p][b] = S[rank][b], S[rank][b] = z / sqrt(best); }
            for (int i = rank + 1; i < n; i++)
                for (int twice = 0; twice < 2; twice++) {
                    double z = 0;
                    for (int b = 0; b < M; b++) z += S[i][b] * S[rank][b];
                    for (int b = 0; b < M; b++) S[i][b] -= z * S[rank][b];
                }
        }
        locus[loci] = V, need[loci++] = M - rank;
    }
}
typedef struct { int n, k[NT]; } structure;
static structure *C;
static int nC;
static int by_points(const void *a, const void *b)
{
    const structure *x = a, *y = b;
    for (int t = 0; x->n == y->n && t < NT; t++) if (x->k[t] != y->k[t]) return x->k[t] - y->k[t];
    return x->n - y->n;
}
/* every structure of at most nmax points that the counts allow, with at most MAXSLACK unknowns over the equations */
static int enumerate(int M, int nmax)
{
    int most[NT] = {1, 0, 0, 0, nmax / 24, nmax / 24, nmax / 48}, room = 0;
    for (int i = 0; i < loci; i++)
        for (int t = 1; t < 4; t++) if (locus[i] == within[t]) most[t] = (M - need[i] + 1) / 2; /* an axis takes no more */
    int k[NT] = {0};
    for (;;) {
        int n = 0, u = -M, ok = 1;
        for (int t = 0; t < NT; t++) n += k[t] * points[t], u += k[t] * (1 + coords[t]);
        ok = n <= nmax && u >= 0 && u <= MAXSLACK;
        for (int i = 0; ok && i < loci; i++) {
            int off = 0;
            for (int t = 0; t < NT; t++) if (!(locus[i] >> t & 1)) off += k[t] * (1 + coords[t]);
            ok = off >= need[i];
        }
        if (ok) {
            if (nC == room) {
                structure *z = realloc(C, sizeof *C * (size_t)(room = 2 * room + 1024));
                if (!z) return -1;
                C = z;
            }
            C[nC].n = n;
            memcpy(C[nC++].k, k, sizeof k);
        }
        /* the next counts; a digit too far in points or unknowns goes back to 0 */
        int t = NT - 1;
        for (; t >= 0; t--) {
            k[t]++, n = 0, u = -M;
            for (int s = 0; s <= t; s++) n += k[s] * points[s], u += k[s] * (1 + coords[s]);
            if (k[t] <= most[t] && n <= nmax && u <= MAXSLACK) break;
            k[t] = 0;
        }
        if (t < 0) break;
    }
    qsort(C, (size_t)nC, sizeof *C, by_points);
    return 0;
}

static void add_orbit(rule *r, int t)
{
    const int o = r->n++;
    double q[3], x[3], w = points[t];
    r->type[o] = t;
    for (int c = 0; c < 3; c++) r->th[o][c] = U() * PI / 2, q[c] = sin(r->th[o][c]);
    place(t, q, x);
    for (int c = 0; c < 3; c++) w *= 0.1 + sqrt(1 - x[c] * x[c]);
    r->s[o] = sqrt(w);
}
static void total8(rule *r)
{
    double s = 0;
    for (int o = 0; o < r->n; o++) s += r->s[o] * r->s[o];
    for (int o = 0; o < r->n; o++) r->s[o] *= sqrt(8 / s);
}
/* the generator of orbit o with x >= y >= z >= 0 */
static void sorted(const rule *r, int o, double *x)
{
    double q[3];
    for (int c = 0; c < 3; c++) q[c] = fabs(sin(r->th[o][c]));
    place(r->type[o], q, x);
    for (int i = 0; i < 3; i++) { const int j = i % 2; if (x[j] < x[j + 1]) { const double z = x[j]; x[j] = x[j + 1], x[j + 1] = z; } }
}
/* orbit o moved to the nearest place of type `to`, if that lies within its type */
static int move_orbit(rule *r, int o, int to)
{
    const int t = r->type[o];
    if (to == t || !(within[t] >> to & 1)) return 0;
    double x[3], y[3] = {0};
    sorted(r, o, x);
    if (to == 1) y[0] = x[0];
    if (to == 2) y[0] = (x[0] + x[1] + x[2]) / 3;
    if (to == 3) y[0] = (x[0] + x[1]) / 2;
    if (to == 4) y[0] = x[0], y[1] = x[1];
    if (to == 5) { const int low = x[0] - x[1] < x[1] - x[2]; y[0] = low ? (x[0] + x[1]) / 2 : (x[1] + x[2]) / 2, y[1] = low ? x[2] : x[0]; }
    r->type[o] = to, r->s[o] *= sqrt((double)points[to] / points[t]);
    for (int c = 0; c < 3; c++) r->th[o][c] = asin(fmin(1, y[c]));
    return 1;
}
/* a start for structure c from rule p: its surplus orbits (light ones first) moved to a type that lacks one or dropped,
   the lacking ones drawn, half the time all shaken */
static void start_near(rule *r, const rule *p, const structure *c)
{
    int have[NT] = {0};
    *r = *p;
    for (int o = 0; o < r->n; o++) have[r->type[o]]++;
    for (int t = NT - 1; t >= 0; t--)
        for (; have[t] > c->k[t]; have[t]--) {
            int pick = 0, moved = 0;
            double least = INFINITY;
            for (int o = 0; o < r->n; o++)
                if (r->type[o] == t) {
                    const double v = r->s[o] * r->s[o] * exp(1.5 * mk_rng_gauss(&rg));
                    if (v < least) least = v, pick = o;
                }
            if (U() < 0.7)
                for (int to = t - 1; to >= 0 && !moved; to--)
                    if (have[to] < c->k[to] && move_orbit(r, pick, to)) have[to]++, moved = 1;
            if (moved) continue;
            r->n--, r->type[pick] = r->type[r->n], r->s[pick] = r->s[r->n];
            memcpy(r->th[pick], r->th[r->n], sizeof r->th[0]);
        }
    total8(r);
    const int kept = r->n;
    double s = 0;
    for (int o = 0; o < kept; o++) s += r->s[o] * r->s[o] / points[r->type[o]] / kept;
    for (int t = 0; t < NT; t++)
        for (; have[t] < c->k[t]; have[t]++) {
            add_orbit(r, t);
            if (kept) r->s[r->n - 1] = sqrt(0.5 * s * points[t]);
        }
    total8(r);
    if (U() < 0.5) {
        const double z = 0.1 * U();
        for (int o = 0; o < r->n; o++) {
            r->s[o] *= 1 + z * mk_rng_gauss(&rg);
            for (int k = 0; k < 3; k++) r->th[o][k] += z * mk_rng_gauss(&rg);
        }
    }
}
/* points apart, off the faces and off the smaller types' places, no weight under 1e-4 of the largest */
static int sound(const rule *r)
{
    double wm = 0, X[MAXORB][3];
    for (int o = 0; o < r->n; o++) wm = fmax(wm, r->s[o] * r->s[o] / points[r->type[o]]);
    for (int o = 0; o < r->n; o++) {
        const int t = r->type[o];
        double *x = X[o];
        sorted(r, o, x);
        if (r->s[o] * r->s[o] / points[t] < 1e-4 * wm || x[0] > 1 - 1e-5) return 0;
        const double xy = x[0] - x[1], yz = x[1] - x[2];
        if (t && x[0] < 1e-4) return 0;
        if ((t == 4 && (xy < 1e-4 || x[1] < 1e-4)) || (t == 5 && (fmax(xy, yz) < 1e-4 || (xy < yz && x[2] < 1e-4))) || (t == 6 && (xy < 1e-4 || yz < 1e-4 || x[2] < 1e-4))) return 0;
        for (int p = 0; p < o; p++) if (fabs(X[p][0] - x[0]) + fabs(X[p][1] - x[1]) + fabs(X[p][2] - x[2]) < 1e-4) return 0;
    }
    return 1;
}
static double pick_number(const rule *r, int m)
{
    double R[MAXPHI], q = 0;
    residuals(r, m + 2, nphi, R, NULL);
    for (int b = 0; b < nphi; b++) q += half[b] <= m ? 0 : half[b] == m + 1 ? R[b] * R[b] : R[b] * R[b] / 16;
    return sqrt(q);
}
static void print_rule(const rule *r, int degree, int n, double q, unsigned long seed, long trial, double residual)
{
    printf("/* seed %lu, trial %ld: residual %.0e, pick number %.4f */\n{0, {%d, %d}},\n", seed, trial, residual, q, degree, n);
    for (int t = 0; t < NT; t++)
        for (int o = 0; o < r->n; o++)
            if (r->type[o] == t) {
                printf("{%d, {", name[t]);
                for (int c = 0; c < coords[t]; c++) printf("%.9g, ", fabs(sin(r->th[o][c])));
                printf("%.9g}},\n", r->s[o] * r->s[o] / points[t]);
            }
    fflush(stdout);
}

static struct { rule r; int n; double q; long trial; } pool[POOL];

int main(int argc, char **argv)
{
    const int degree = argc > 3 ? atoi(argv[1]) : 0, m = degree / 2, g = m + 1, nmax = g * g * g - 1;
    if (degree < 5 || degree > 21 || degree % 2 == 0) return fputs("usage: search_hexq DEGREE SECONDS SEED [LOG]\n", stderr), 1;
    const double seconds = atof(argv[2]);
    const unsigned long seed = strtoul(argv[3], NULL, 10);
    FILE *log = argc > 4 ? fopen(argv[4], "w") : NULL;
    if (argc > 4 && !log) return perror(argv[4]), 1;
    const int M = basis(m);
    basis(m + 2);
    mk_rng_seed2(&rg, seed, 0);
    count_invariants(m, M);
    if (enumerate(M, nmax) || !nC) return 1;
    fprintf(stderr, "degree %d: %d equations, %d structures of at most %d points, the fewest %d\n", degree, M, nC, nmax, C[0].n);
    if (log) fputs("trial\twalk\tparent\tpoints\torbits_1.6.8.12.24.25.48\titerations\tresidual\toutcome\n", log);
    int np = 0, here = nmax + 1, least = nmax + 1; /* the fewest points of this walk, of all */
    double low = INFINITY;
    long trial = 0, last = 0, walk = 1;
    for (; (double)clock() / CLOCKS_PER_SEC < seconds; trial++) {
        if (trial - last > STALL * (here <= least ? 2 : 1)) {
            if (log) fprintf(log, "walk %ld ends: %d points\n", walk, here);
            np = 0, here = nmax + 1, last = trial, walk++;
        }
        mk_rng_seed2(&rg, seed, (uint64_t)trial + 1);
        rule r = {0};
        int ci = 0, parent = -1, hi = nC, below = 0;
        while (hi > 0 && C[hi - 1].n > here) hi--;
        for (below = hi; below > 0 && C[below - 1].n >= here;) below--;
        if (np && U() < 0.85) {
            const double a = U(), b = U();
            parent = (int)(np * a * b);
            if (below > 0 && U() < 0.8) hi = below; /* mostly fewer points than the walk's fewest, else as many too */
            int have[NT] = {0};
            for (int o = 0; o < pool[parent].r.n; o++) have[pool[parent].r.type[o]]++;
            /* the structure nearest the parent's, by the counts' differences and chance, of 4000 */
            double best = INFINITY;
            for (int s = 0; s < 4000 && s < hi; s++) {
                const int i = hi <= 4000 ? s : (int)(hi * U());
                double d = -2 * log1p(-U()) + 0.02 * (here - C[i].n);
                for (int t = 0; t < NT; t++) d += abs(C[i].k[t] - have[t]);
                if (d < best) best = d, ci = i;
            }
            start_near(&r, &pool[parent].r, &C[ci]);
        } else {
            /* the count first, then one of its structures */
            if (below > 0) hi = below;
            const double f = U(), v = U();
            const int want = C[0].n + (int)((C[hi - 1].n - C[0].n + 1) * (np ? 0.5 + 0.5 * f : f));
            int a = 0, b;
            while (a < hi - 1 && C[a].n < want) a++;
            for (b = a; b < hi && C[b].n == C[a].n;) b++;
            ci = a + (int)((b - a) * v);
            for (int t = 0; t < NT; t++) for (int k = 0; k < C[ci].k[t]; k++) add_orbit(&r, t);
            total8(&r);
        }
        int its;
        const double e = solve(&r, m, M, &its);
        const int n = C[ci].n, *k = C[ci].k, solved = e < 1e-12, ok = solved && sound(&r);
        if (log) fprintf(log, "%ld\t%ld\t%ld\t%d\t%d.%d.%d.%d.%d.%d.%d\t%d\t%.1e\t%s\n", trial, walk, parent < 0 ? -1 : pool[parent].trial, n, k[0], k[1], k[2], k[3], k[4], k[5], k[6], its, e, ok ? "rule" : solved ? "degenerate" : "no");
        if (!ok) continue;
        const double q = pick_number(&r, m);
        int known = 0;
        for (int i = 0; i < np; i++) known |= pool[i].n == n && fabs(pool[i].q - q) < 1e-9 * q;
        if (known) continue;
        if (n < here) here = n, last = trial;
        if (n < least || (n == least && q < low)) {
            if (n < least) fprintf(stderr, "%.0f s, trial %ld: %d points\n", (double)clock() / CLOCKS_PER_SEC, trial, n);
            least = n, low = q;
            print_rule(&r, degree, n, q, seed, trial, e);
        }
        int at = np;
        while (at > 0 && (pool[at - 1].n > n || (pool[at - 1].n == n && pool[at - 1].q > q))) at--;
        if (at == POOL) continue;
        if (np < POOL) np++;
        for (int i = np - 1; i > at; i--) pool[i] = pool[i - 1];
        pool[at].r = r, pool[at].n = n, pool[at].q = q, pool[at].trial = trial;
    }
    fprintf(stderr, "degree %d, seed %lu: %d points, pick number %.4f, after %ld trials in %ld walks, %.0f s\n", degree, seed, least, low, trial, walk, (double)clock() / CLOCKS_PER_SEC);
    if (log) fclose(log);
    free(C);
    return least > nmax;
}
