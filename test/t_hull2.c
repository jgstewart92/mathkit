/* mk_hull2: the orientation test against exact integer determinants on points within a few units in the last place of
   a line; hulls of random, circular, grid, collinear, repeated and near-degenerate point sets checked by an exact
   oracle (every corner a strict turn, every point inside or on the hull, the corners input points, the first the
   lowest leftmost, the lower chain ending at the highest rightmost); the same set in another order; perimeters and
   signed distances against known values and a long double reference; the refusals */
#include "../include/mk_hull2.h"
#include "t.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

__extension__ typedef __int128 i128;
/* every coordinate here is an integer times 2^-56 below 2^6 in magnitude, so 2^56 x is an integer below 2^62 and the
   determinant of three such points is exact in 128 bits */
static int64_t ik(double x) { return (int64_t)ldexp(x, 56); }
static int ok56(double x) { return fabs(x) < 64 && ldexp(x, 56) == (double)ik(x); }
static int iorient(const double *a, const double *b, const double *c)
{
    const i128 d = (i128)(ik(b[0]) - ik(a[0])) * (ik(c[1]) - ik(a[1])) - (i128)(ik(b[1]) - ik(a[1])) * (ik(c[0]) - ik(a[0]));
    return (d > 0) - (d < 0);
}
/* the rounded determinant's sign, as most hull codes take it */
static int porient(const double *a, const double *b, const double *c)
{
    const double d = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    return (d > 0) - (d < 0);
}
/* the hull h (nh corners, nl in the lower chain) of the n points P, by the exact test: 0 when it is the convex hull
   mk_hull2 promises, else a code saying what is wrong */
static int verify(const double *P, int n, const int *h, int nh, int nl)
{
    if (n == 0) return nh == 0 ? 0 : 1;
    char *seen = calloc((size_t)n, 1);
    for (int i = 0; i < nh; i++) {
        if (h[i] < 0 || h[i] >= n || seen[h[i]]) { free(seen); return 2; }
        seen[h[i]] = 1;
    }
    free(seen);
    for (int i = 0; i < nh; i++) /* distinct places */
        for (int j = i + 1; j < nh && nh < 2000; j++)
            if (P[2 * h[i]] == P[2 * h[j]] && P[2 * h[i] + 1] == P[2 * h[j] + 1]) return 3;
    /* the first corner the lowest leftmost point, and the smallest index there */
    int lo = 0, hi = 0;
    for (int i = 1; i < n; i++) {
        const double *p = P + 2 * i, *q = P + 2 * lo, *r = P + 2 * hi;
        if (p[0] < q[0] || (p[0] == q[0] && p[1] < q[1])) lo = i;
        if (p[0] > r[0] || (p[0] == r[0] && p[1] > r[1])) hi = i;
    }
    if (h[0] != lo) return 4;
    if (nl < 1 || nl > nh || P[2 * h[nl - 1]] != P[2 * hi] || P[2 * h[nl - 1] + 1] != P[2 * hi + 1]) return 5;
    if (nh >= 3)
        for (int i = 0; i < nh; i++)
            if (iorient(P + 2 * h[i], P + 2 * h[(i + 1) % nh], P + 2 * h[(i + 2) % nh]) <= 0) return 6;
    for (int p = 0; p < n; p++) {
        if (nh == 1 && (P[2 * p] != P[2 * h[0]] || P[2 * p + 1] != P[2 * h[0] + 1])) return 7;
        if (nh == 2 && iorient(P + 2 * h[0], P + 2 * h[1], P + 2 * p) != 0) return 7;
        if (nh >= 3)
            for (int i = 0; i < nh; i++)
                if (iorient(P + 2 * h[i], P + 2 * h[(i + 1) % nh], P + 2 * p) < 0) return 7;
    }
    if (nh == 2) /* the two ends of the line: every point between them */
        for (int p = 0; p < n; p++) {
            const double *a = P + 2 * h[0], *b = P + 2 * h[1], *q = P + 2 * p;
            if (q[0] < fmin(a[0], b[0]) || q[0] > fmax(a[0], b[0]) || q[1] < fmin(a[1], b[1]) || q[1] > fmax(a[1], b[1])) return 8;
        }
    return 0;
}
/* a 53-bit integer times 2^-e, e 47 to 56: a double below 32 on the 2^-56 lattice */
static double r56(void)
{
    t_state ^= t_state << 13, t_state ^= t_state >> 7, t_state ^= t_state << 17;
    const double m = (double)(t_state >> 11) - 0x1p52;
    return ldexp(m, -47 - (int)(t_state % 10));
}
/* the monotone chain with the rounded test, the form most hull codes take: n points, hull into h, its count */
static int plain_hull(const double *P, int n, int *h, int *nl)
{
    int *o = malloc(sizeof *o * (size_t)n), *st = malloc(sizeof *st * (2 * (size_t)n + 1)), k = 0;
    for (int i = 0; i < n; i++) o[i] = i;
    for (int i = 1; i < n; i++) /* insertion sort by (x, y, index) */
        for (int j = i; j > 0; j--) {
            const double *a = P + 2 * o[j - 1], *b = P + 2 * o[j];
            if (a[0] < b[0] || (a[0] == b[0] && (a[1] < b[1] || (a[1] == b[1] && o[j - 1] < o[j])))) break;
            const int t = o[j]; o[j] = o[j - 1], o[j - 1] = t;
        }
    for (int i = 0; i < n; i++) {
        while (k >= 2 && porient(P + 2 * st[k - 2], P + 2 * st[k - 1], P + 2 * o[i]) <= 0) k--;
        st[k++] = o[i];
    }
    *nl = k;
    for (int i = n - 2, t = k + 1; i >= 0; i--) {
        while (k >= t && porient(P + 2 * st[k - 2], P + 2 * st[k - 1], P + 2 * o[i]) <= 0) k--;
        if (i > 0) st[k++] = o[i];
    }
    memcpy(h, st, sizeof *h * (size_t)k);
    free(o), free(st);
    return k;
}
/* q's distance from the polygon h of P in long double, and its side by the exact test */
static long double ref_dist(const double *P, const int *h, int nh, const double *q)
{
    long double d = 1e300L;
    int out = 0;
    for (int i = 0; i < nh; i++) {
        const double *a = P + 2 * h[i], *b = P + 2 * h[(i + 1) % nh];
        const long double ex = (long double)b[0] - a[0], ey = (long double)b[1] - a[1], qx = (long double)q[0] - a[0], qy = (long double)q[1] - a[1];
        long double s = (qx * ex + qy * ey) / (ex * ex + ey * ey);
        s = s < 0 ? 0 : s > 1 ? 1 : s;
        const long double dx = qx - s * ex, dy = qy - s * ey, di = sqrtl(dx * dx + dy * dy);
        if (di < d) d = di;
        out |= iorient(a, b, q) < 0;
    }
    return out ? d : -d;
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
/* f run in a child process: a crash or a sanitizer's stop there fails the row, not the test */
static int kid_ok_(int (*f)(void))
{
    fflush(NULL);
    const pid_t pid = fork();
    if (pid == 0) _Exit(f() ? 0 : 1);
    if (pid < 0) return 0;
    int s = 0;
    return waitpid(pid, &s, 0) == pid && WIFEXITED(s) && WEXITSTATUS(s) == 0;
}

static int hull_count(void)
{
    volatile int n = INT_MAX / 2 + 1;
    double p[2] = {0, 0};
    int h = -1;
    return mk_hull2(p, n, &h, NULL) == -1;
}
static void range_rows(void)
{
    const double P[6] = {0, 0, 0x1p500, 0, 0, 0x1p500}, q[2] = {0x1p600, 0x1p600};
    const int h[3] = {0, 1, 2};
    const double d = mk_hull2_dist(P, h, 3, q);
    CHECK(isnan(d) || (d > 0 && isfinite(d)), "mk_hull2_dist of (2^600, 2^600) from a triangle of side 2^500: %.3g (NaN: past 2^500), not 0", d);
    CHECK(kid_ok_(hull_count), "mk_hull2 given INT_MAX / 2 + 1 points: -1 before 2 n is formed (an int's overflow shows under -fsanitize=undefined)");
}
int main(void)
{
    /* 1. the orientation test on points a few units in the last place off a line: Kettner et al.'s grid near (0.5,
       0.5) against (12, 12) and (24, 24), and random lattice points pushed onto a line between two others */
    {
        long bad = 0, pbad = 0, cnt = 0, zero = 0;
        const double q[2] = {12, 12}, r[2] = {24, 24};
        for (int i = 0; i < 256; i++)
            for (int j = 0; j < 256; j++) {
                const double p[2] = {0.5 + ldexp(i, -53), 0.5 + ldexp(j, -53)};
                const int e = iorient(p, q, r);
                bad += mk_orient2(p, q, r) != e || mk_orient2(q, r, p) != e || mk_orient2(r, p, q) != e || mk_orient2(q, p, r) != -e;
                pbad += porient(p, q, r) != e;
                zero += e == 0, cnt++;
            }
        CHECK(bad == 0, "orientation: %ld triples within 256 units in the last place of a line, all exact (%ld on it; the rounded determinant's sign wrong in %ld)", cnt, zero, pbad);
        bad = pbad = cnt = zero = 0;
        for (int it = 0; it < 200000; it++) {
            const double a[2] = {r56(), r56()}, b[2] = {r56(), r56()}, t = 0.5 + 0.5 * t_rand();
            double c[2] = {a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])};
            if (it % 3 == 1) c[0] = nextafter(c[0], 9);
            if (it % 3 == 2) c[1] = nextafter(c[1], -9);
            if (!ok56(c[0]) || !ok56(c[1])) continue;
            const int e = iorient(a, b, c);
            bad += mk_orient2(a, b, c) != e || mk_orient2(b, c, a) != e || mk_orient2(b, a, c) != -e;
            pbad += porient(a, b, c) != e;
            zero += e == 0, cnt++;
        }
        CHECK(bad == 0 && cnt > 100000, "orientation: %ld random triples rounded onto a line, all exact (%ld on it; the rounded sign wrong in %ld)", cnt, zero, pbad);
        /* far from a line, the filter's answer; a repeated point and an exactly vertical line */
        const double o[2] = {0, 0}, x[2] = {1, 0}, y[2] = {0, 1}, v1[2] = {3, 1}, v2[2] = {3, 7}, v3[2] = {3, -2}, v4[2] = {2, 5};
        CHECK(mk_orient2(o, x, y) == 1 && mk_orient2(o, y, x) == -1 && mk_orient2(o, o, x) == 0 && mk_orient2(v1, v2, v3) == 0 && mk_orient2(v1, v2, v4) == 1,
              "orientation: a right turn, a left turn, a repeated point, a vertical line");
        /* tiny and huge coordinates inside the exact range, scaled lattice points */
        long sbad = 0;
        for (int it = 0; it < 20000; it++) {
            const double a[2] = {r56(), r56()}, b[2] = {r56(), r56()}, t = 0.5 + 0.5 * t_rand();
            const double c[2] = {a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])};
            if (!ok56(c[0]) || !ok56(c[1])) continue;
            const int e = iorient(a, b, c), sc = it % 2 ? 400 : -420;
            const double A[2] = {ldexp(a[0], sc), ldexp(a[1], sc)}, B[2] = {ldexp(b[0], sc), ldexp(b[1], sc)}, C[2] = {ldexp(c[0], sc), ldexp(c[1], sc)};
            sbad += mk_orient2(A, B, C) != e;
        }
        CHECK(sbad == 0, "orientation: the same triples scaled by 2^400 and 2^-420, all exact");
    }
    /* 2. hulls checked by the exact oracle */
    {
        static double P[2 * 20000];
        static int h[20000], h2[20000];
        int fails = 0, nh = 0, nl = 0, cases = 0;
        const int sizes[] = {1, 2, 3, 4, 10, 100, 1000, 20000};
        for (int s = 0; s < 8; s++)
            for (int rep = 0; rep < 3; rep++) {
                const int n = sizes[s];
                for (int i = 0; i < 2 * n; i++) P[i] = r56();
                nh = mk_hull2(P, n, h, &nl);
                fails += nh < 0 || verify(P, n, h, nh, nl) != 0, cases++;
            }
        CHECK(fails == 0, "random points: %d sets of 1 to 20000 points, each hull exact by the oracle", cases);
        /* a circle of 5000 points, nearly all corners */
        for (int i = 0; i < 5000; i++) P[2 * i] = ldexp(round(ldexp(cos(2 * T_PI * i / 5000), 52)), -52), P[2 * i + 1] = ldexp(round(ldexp(sin(2 * T_PI * i / 5000), 52)), -52);
        nh = mk_hull2(P, 5000, h, &nl);
        int v = verify(P, 5000, h, nh, nl);
        int pl = 0;
        const int pn = plain_hull(P, 5000, h2, &pl), pv = verify(P, 5000, h2, pn, pl);
        CHECK(v == 0 && nh > 4900, "a circle of 5000 points: %d corners, exact by the oracle (the rounded test's hull: %d corners, oracle code %d)", nh, pn, pv);
        /* a 30 x 30 grid of integers: 4 corners, the points on its edges left out */
        for (int i = 0; i < 900; i++) P[2 * i] = i % 30, P[2 * i + 1] = i / 30;
        nh = mk_hull2(P, 900, h, &nl);
        CHECK(nh == 4 && nl == 3 && h[0] == 0 && h[1] == 29 && h[2] == 899 && h[3] == 870 && verify(P, 900, h, nh, nl) == 0, "a 30 x 30 grid: the 4 corners %d %d %d %d, lower chain %d", h[0], h[1], h[2], h[3], nl);
        /* points on one line, shuffled: its two ends */
        for (int i = 0; i < 500; i++) { const int k = (i * 7919) % 500; P[2 * i] = 0.25 + k * 0x1p-7, P[2 * i + 1] = -3 + k * 0x1p-6; }
        nh = mk_hull2(P, 500, h, &nl);
        CHECK(nh == 2 && nl == 2 && P[2 * h[0]] == 0.25 && P[2 * h[1]] == 0.25 + 499 * 0x1p-7 && verify(P, 500, h, nh, nl) == 0, "500 points on one line: its two ends (%d corners)", nh);
        /* repeated points: a square's corners each 5 times, in mixed order, and 300 copies of one point */
        const double sq[4][2] = {{0, 0}, {2, 0}, {2, 2}, {0, 2}};
        for (int i = 0; i < 20; i++) P[2 * i] = sq[(i * 3) % 4][0], P[2 * i + 1] = sq[(i * 3) % 4][1];
        nh = mk_hull2(P, 20, h, &nl);
        int smallest = 1;
        for (int i = 0; i < nh; i++)
            for (int j = 0; j < h[i]; j++) smallest &= !(P[2 * j] == P[2 * h[i]] && P[2 * j + 1] == P[2 * h[i] + 1]);
        CHECK(nh == 4 && smallest && verify(P, 20, h, nh, nl) == 0, "a square's corners 5 times each: 4 corners, each the smallest index of its copies (%d %d %d %d)", h[0], h[1], h[2], h[3]);
        for (int i = 0; i < 300; i++) P[2 * i] = 1.5, P[2 * i + 1] = -2;
        nh = mk_hull2(P, 300, h, &nl);
        CHECK(nh == 1 && h[0] == 0 && nl == 1, "300 copies of one point: one corner, index 0 (%d, %d)", nh, h[0]);
        /* points a few units in the last place off a line, as Kettner et al.'s, with two far ends: the rounded test's
           hull fails the oracle, this one does not */
        int pfail = 0, kfail = 0;
        for (int rep = 0; rep < 40; rep++) {
            int n = 0;
            P[n++] = 24, P[n++] = 24, P[n++] = 12, P[n++] = 12;
            for (int i = 0; i < 400; i++) {
                const double t = t_rand();
                P[2 * (n / 2)] = 0.5 + ldexp(floor(fabs(t) * 64), -53), P[2 * (n / 2) + 1] = 0.5 + ldexp(floor(fabs(t_rand()) * 64), -53);
                n += 2;
            }
            n /= 2;
            nh = mk_hull2(P, n, h, &nl);
            kfail += verify(P, n, h, nh, nl) != 0;
            int pl = 0;
            const int m = plain_hull(P, n, h2, &pl);
            pfail += verify(P, n, h2, m, pl) != 0;
        }
        CHECK(kfail == 0, "40 sets of 402 points within 64 units in the last place of a line: every hull exact (the rounded test's hull wrong in %d)", pfail);
        /* the same set in another order: the same corners, as places */
        for (int i = 0; i < 2 * 3000; i++) P[i] = r56();
        static double Q[2 * 3000];
        static int perm[3000];
        for (int i = 0; i < 3000; i++) perm[i] = (int)(((long)i * 1031) % 3000);
        for (int i = 0; i < 3000; i++) Q[2 * i] = P[2 * perm[i]], Q[2 * i + 1] = P[2 * perm[i] + 1];
        int nl2 = 0;
        const int na = mk_hull2(P, 3000, h, &nl), nb = mk_hull2(Q, 3000, h2, &nl2);
        int same = na == nb && nl == nl2;
        for (int i = 0; same && i < na; i++) same = perm[h2[i]] == h[i];
        CHECK(same, "3000 points in another order: the same %d corners, the same lower chain (%d)", na, nl);
        /* the input untouched */
        static double P0[2 * 3000];
        memcpy(P0, P, sizeof P0);
        mk_hull2(P, 3000, h, NULL);
        CHECK(!memcmp(P0, P, sizeof P0), "the points are left as they were");
        /* the lower chain: x increasing along it; the rest x decreasing */
        int mono = 1;
        for (int i = 0; i + 1 < nl; i++) mono &= P[2 * h[i]] < P[2 * h[i + 1]] || (P[2 * h[i]] == P[2 * h[i + 1]] && i == 0);
        for (int i = nl - 1; i + 1 < na; i++) mono &= P[2 * h[i]] >= P[2 * h[i + 1]];
        CHECK(mono && nl >= 2 && nl < na, "the lower chain runs left to right (%d corners of %d), the rest back", nl, na);
    }
    /* 3. small cases and the refusals */
    {
        double P[8] = {1, 1, 1, 1, 3, 4, -1, 5};
        int h[4] = {-7, -7, -7, -7}, nl = -7;
        CHECK(mk_hull2(P, 0, h, &nl) == 0 && nl == 0 && mk_hull2(NULL, 0, NULL, NULL) == 0, "no points: no corners");
        CHECK(mk_hull2(P, 1, h, &nl) == 1 && h[0] == 0 && nl == 1, "one point: itself");
        CHECK(mk_hull2(P, 2, h, &nl) == 1 && h[0] == 0 && nl == 1, "two copies of a point: one corner, the first");
        CHECK(mk_hull2(P + 2, 2, h, &nl) == 2 && h[0] == 0 && h[1] == 1 && nl == 2, "two points: both, the lower first");
        CHECK(mk_hull2(P, 4, h, &nl) == 3 && h[0] == 3 && h[1] == 0 && h[2] == 2 && nl == 3, "four points with a copy: the triangle (%d %d %d)", h[0], h[1], h[2]);
        double B[6] = {0, 0, 1, 1, 2, 2};
        CHECK(mk_hull2(B, -1, h, &nl) == -1 && mk_hull2(NULL, 3, h, &nl) == -1 && mk_hull2(B, 3, NULL, &nl) == -1, "refused: a negative count, no points, no room");
        B[3] = NAN;
        int r1 = mk_hull2(B, 3, h, &nl);
        B[3] = INFINITY;
        int r2 = mk_hull2(B, 3, h, &nl);
        B[3] = 0x1p501;
        int r3 = mk_hull2(B, 3, h, &nl);
        B[3] = -0x1p500;
        int r4 = mk_hull2(B, 3, h, &nl);
        CHECK(r1 == -1 && r2 == -1 && r3 == -1 && r4 == 3, "refused: a NaN, an infinity, 2^501; taken: -2^500 (%d %d %d %d)", r1, r2, r3, r4);
    }
    /* 4. perimeter and signed distance */
    {
        const double S[8] = {0, 0, 1, 0, 1, 1, 0, 1};
        int h[4], nl;
        const int nh = mk_hull2(S, 4, h, &nl);
        CHECK(nh == 4 && mk_hull2_perimeter(S, h, nh) == 4 && mk_hull2_perimeter(S, h, 2) == 2 && mk_hull2_perimeter(S, h, 1) == 0 && mk_hull2_perimeter(S, h, 0) == 0 && isnan(mk_hull2_perimeter(S, h, -1)),
              "perimeter: the unit square 4, two corners twice their distance, one corner 0, refused for -1");
        const double c[2] = {0.5, 0.5}, far[2] = {2, 2}, side[2] = {0.5, -0.25}, edge[2] = {1, 0.3}, corner[2] = {1, 1}, in2[2] = {0.9, 0.5};
        const double dc = mk_hull2_dist(S, h, nh, c), df = mk_hull2_dist(S, h, nh, far), ds = mk_hull2_dist(S, h, nh, side), de = mk_hull2_dist(S, h, nh, edge),
                     dk = mk_hull2_dist(S, h, nh, corner), di = mk_hull2_dist(S, h, nh, in2);
        CHECK(dc == -0.5 && fabs(df - sqrt(2)) <= 0x1p-52 * 2 && ds == 0.25 && de == 0 && dk == 0 && fabs(di + 0.1) < 1e-15,
              "distance: the square's centre -0.5 (%g), past a corner sqrt 2 (%.17g), below an edge 0.25, on an edge and at a corner 0, inside near an edge -0.1 (%.17g)", dc, df, di);
        /* a segment and a point as hulls */
        const double L[4] = {0, 0, 4, 2};
        int hl[2];
        mk_hull2(L, 2, hl, NULL);
        const double on[2] = {2, 1}, off[2] = {2, 2}, beyond[2] = {6, 3}, pt[2] = {3, 4};
        CHECK(mk_hull2_dist(L, hl, 2, on) == 0 && fabs(mk_hull2_dist(L, hl, 2, off) - 2 / sqrt(5)) < 1e-15 && fabs(mk_hull2_dist(L, hl, 2, beyond) - sqrt(5)) < 1e-15 && mk_hull2_dist(L, hl, 1, pt) == 5,
              "distance: a segment's hull 0 on it, 2 / sqrt 5 off it, sqrt 5 past its end; a point's hull the distance to it");
        CHECK(isnan(mk_hull2_dist(S, h, 0, c)) && isnan(mk_hull2_dist(S, h, nh, (double[2]){NAN, 0})) && isnan(mk_hull2_dist(S, h, nh, (double[2]){0, INFINITY})), "distance refused: no corners, a NaN or an infinite point");
        /* random hulls and points against the long double reference, the side exact */
        static double P[2 * 64];
        int hh[64], bad = 0, sidebad = 0, cnt = 0;
        double worst = 0;
        for (int rep = 0; rep < 300; rep++) {
            const int n = 3 + rep % 60;
            for (int i = 0; i < 2 * n; i++) P[i] = r56();
            const int m = mk_hull2(P, n, hh, NULL);
            if (m < 3) continue;
            double scale = 0;
            for (int i = 0; i < 2 * n; i++) scale = fmax(scale, fabs(P[i]));
            for (int k = 0; k < 40; k++) {
                const double q[2] = {r56(), r56()}; /* (on the lattice: the side by the exact oracle) */
                const double d = mk_hull2_dist(P, hh, m, q);
                const long double r = ref_dist(P, hh, m, q);
                const double err = (double)fabsl((long double)d - r), sc = fmax(scale, fmax(fabs(q[0]), fabs(q[1])));
                worst = fmax(worst, err / sc);
                bad += err > 8 * 0x1p-52 * sc;
                sidebad += (r < 0) != (d < 0);
                cnt++;
            }
        }
        CHECK(bad == 0 && sidebad == 0, "distance: %d points against %s, within 8 eps of the largest coordinate, q's too (worst %.2g, %d over), every side right (%d not)", cnt, "a long double reference", worst, bad, sidebad);
        /* points a few units in the last place off an edge, where the distance rounds to 0: the sign still the side */
        const double T3[6] = {0, 0, 1, 3, 0, 3};
        int ht[3], tried = 0, zero = 0;
        const int mt = mk_hull2(T3, 3, ht, NULL);
        for (int m = 1; m < 64; m++)
            for (int dx = -2; dx <= 2; dx++)
                for (int dy = -2; dy <= 2; dy++) {
                    double q[2] = {m / 64.0, 3 * (m / 64.0)};
                    for (int k = 0; k < (dx < 0 ? -dx : dx); k++) q[0] = nextafter(q[0], dx > 0 ? 2 : -2);
                    for (int k = 0; k < (dy < 0 ? -dy : dy); k++) q[1] = nextafter(q[1], dy > 0 ? 4 : -4);
                    const int o = mk_orient2(T3, T3 + 2, q);
                    if (o == 0) continue;
                    const double d = mk_hull2_dist(T3, ht, mt, q);
                    tried++;
                    zero += o < 0 ? !(d > 0) : !(d < 0);
                }
        CHECK(mt == 3 && ht[1] == 1 && tried > 0 && zero == 0, "distance: %d points a few units in the last place off an edge, each positive outside and negative inside (%d not)", tried, zero);
        /* the support-polygon case: 8 contact points of two feet, a centre of mass moved across it */
        const double F[16] = {-0.15, 0.10, -0.05, 0.12, -0.04, -0.13, -0.14, -0.12, 0.05, 0.115, 0.15, 0.10, 0.14, -0.13, 0.04, -0.12};
        int hf[8];
        const int mf = mk_hull2(F, 8, hf, NULL);
        const double inside[2] = {0, 0}, front[2] = {0, 0.2}, rightout[2] = {0.2, -0.2};
        /* inside: the edge from (0.05, 0.115) to (-0.05, 0.12) is nearest, 0.1175 / sqrt(1.0025); in front, 0.0825 /
           sqrt(1.0025) from it; past the corner (0.14, -0.13) its distance */
        const double dpi = mk_hull2_dist(F, hf, mf, inside), dfr = mk_hull2_dist(F, hf, mf, front), dro = mk_hull2_dist(F, hf, mf, rightout);
        CHECK(mf == 7 && fabs(dpi + 0.1175 / sqrt(1.0025)) < 1e-15 && fabs(dfr - 0.0825 / sqrt(1.0025)) < 1e-15 && fabs(dro - hypot(0.2 - 0.14, -0.2 + 0.13)) < 1e-15,
              "a support polygon of 8 contacts: %d corners; the centre inside by %.6f, 0.2 forward outside by %.6f, past a corner %.6f", mf, -dpi, dfr, dro);
    }
    range_rows();
    return wrong;
}
