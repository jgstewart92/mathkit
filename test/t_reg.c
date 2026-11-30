/* t_reg: mk_reg_horn against known rotations, translations and scales (noise-free to rounding, with noise against an
   independent polar decomposition and local optimality), weights against repeated points, mirror images, planar,
   collinear and one-point sets, 180-degree turns, scaled and offset coordinates, refusals; mk_icp onto a bumpy closed
   mesh and a point cloud, with a scale, outliers trimmed, cut by distance and weighted out, its stop rules and report,
   point to plane, refusals, and with -fopenmp the same bytes at 1, 2 and 12 threads. */
#include "../include/mk_reg.h"
#include "t.h"
#include "tmesh.h"
#include <float.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* Rodrigues' matrix for a unit axis and an angle, written out apart from mk_vec */
static void t_rot(const double *ax, double a, double R[3][3])
{
    const double l = sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]), x = ax[0] / l, y = ax[1] / l, z = ax[2] / l;
    const double c = cos(a), s = sin(a), u = 1 - c;
    const double M[3][3] = {{u * x * x + c, u * x * y - s * z, u * x * z + s * y}, {u * x * y + s * z, u * y * y + c, u * y * z - s * x}, {u * x * z - s * y, u * y * z + s * x, u * z * z + c}};
    memcpy(R, M, sizeof M);
}
static void t_apply(const double R[3][3], double s, const double *t, const double *x, double *y)
{
    for (int i = 0; i < 3; i++) y[i] = s * (R[i][0] * x[0] + R[i][1] * x[1] + R[i][2] * x[2]) + t[i];
}
/* largest entry of R(T) - R */
static double t_rerr(const mk_sim *T, const double R[3][3])
{
    double M[3][3], e = 0;
    mk_q_to_mat(T->r, M);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) e = fmax(e, fabs(M[i][j] - R[i][j]));
    return e;
}
static double t_terr(const mk_sim *T, const double *t) { return fmax(fabs(T->t.x - t[0]), fmax(fabs(T->t.y - t[1]), fabs(T->t.z - t[2]))); }
static double t_det(const double M[3][3])
{
    return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
}
/* the cost sum w |s R x + t - y|^2 of a transform */
static double t_cost(const double *X, const double *Y, const double *w, long n, const double R[3][3], double s, const double *t)
{
    double c = 0;
    for (long i = 0; i < n; i++) {
        double y[3];
        t_apply(R, s, t, X + 3 * i, y);
        for (int k = 0; k < 3; k++) c += (w ? w[i] : 1) * (y[k] - Y[3 * i + k]) * (y[k] - Y[3 * i + k]);
    }
    return c;
}
/* the best rigid cost for a fixed R: t from the centroids */
static double t_cost_R(const double *X, const double *Y, long n, const double R[3][3])
{
    double cx[3] = {0, 0, 0}, cy[3] = {0, 0, 0}, t[3], rc[3];
    for (long i = 0; i < n; i++) for (int k = 0; k < 3; k++) cx[k] += X[3 * i + k] / (double)n, cy[k] += Y[3 * i + k] / (double)n;
    t_apply(R, 1, (double[3]){0, 0, 0}, cx, rc);
    for (int k = 0; k < 3; k++) t[k] = cy[k] - rc[k];
    return t_cost(X, Y, NULL, n, R, 1, t);
}
/* the rotation of the polar decomposition of M (det M > 0) by Newton's iteration X <- (X + X^-T) / 2 */
static void t_polar(const double M[3][3], double Rp[3][3])
{
    double Xm[3][3];
    memcpy(Xm, M, sizeof Xm);
    for (int it = 0; it < 100; it++) {
        const double d = t_det(Xm);
        double I[3][3]; /* inverse transpose: cofactors over det */
        I[0][0] = (Xm[1][1] * Xm[2][2] - Xm[1][2] * Xm[2][1]) / d, I[0][1] = (Xm[1][2] * Xm[2][0] - Xm[1][0] * Xm[2][2]) / d, I[0][2] = (Xm[1][0] * Xm[2][1] - Xm[1][1] * Xm[2][0]) / d;
        I[1][0] = (Xm[0][2] * Xm[2][1] - Xm[0][1] * Xm[2][2]) / d, I[1][1] = (Xm[0][0] * Xm[2][2] - Xm[0][2] * Xm[2][0]) / d, I[1][2] = (Xm[0][1] * Xm[2][0] - Xm[0][0] * Xm[2][1]) / d;
        I[2][0] = (Xm[0][1] * Xm[1][2] - Xm[0][2] * Xm[1][1]) / d, I[2][1] = (Xm[0][2] * Xm[1][0] - Xm[0][0] * Xm[1][2]) / d, I[2][2] = (Xm[0][0] * Xm[1][1] - Xm[0][1] * Xm[1][0]) / d;
        double ch = 0;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                const double v = 0.5 * (Xm[i][j] + I[i][j]);
                ch = fmax(ch, fabs(v - Xm[i][j])), Xm[i][j] = v;
            }
        if (ch < 1e-16) break;
    }
    memcpy(Rp, Xm, sizeof Xm);
}
static void t_cloud(double *X, long n, double sx, double sy, double sz)
{
    for (long i = 0; i < n; i++) X[3 * i] = sx * t_rand(), X[3 * i + 1] = sy * t_rand(), X[3 * i + 2] = sz * t_rand();
}
static void t_move(const double *X, double *Y, long n, const double R[3][3], double s, const double *t, double noise)
{
    for (long i = 0; i < n; i++) {
        t_apply(R, s, t, X + 3 * i, Y + 3 * i);
        for (int k = 0; k < 3; k++) Y[3 * i + k] += noise * t_rand();
    }
}
/* a bumpy closed surface with no symmetry: an icosphere of radius 1 pushed out along its normals */
static void t_bumpy(tm_mesh *m, int S)
{
    tm_sphere(m, 1, (double[3]){0, 0, 0}, S);
    for (int v = 0; v < m->nv; v++) {
        double *p = m->V + 3 * v;
        const double r = 1 + 0.25 * p[0] * p[1] + 0.2 * p[2] * p[2] * p[2] + 0.12 * p[0] + 0.1 * sin(3 * p[1] + 1);
        for (int k = 0; k < 3; k++) p[k] *= r;
    }
}
/* a point on triangle t at barycentric (u, v) */
static void t_onsurf(const tm_mesh *m, int t, double u, double v, double *p)
{
    const double *a = m->V + 3 * m->T[3 * t], *b = m->V + 3 * m->T[3 * t + 1], *c = m->V + 3 * m->T[3 * t + 2];
    for (int k = 0; k < 3; k++) p[k] = a[k] + u * (b[k] - a[k]) + v * (c[k] - a[k]);
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <string.h>
static void range_rows(void)
{
#if defined(MK_ICP_W_) || defined(MK_REG_NOINLINE_)
    CHECK(0, "mk_reg.h's own macros (MK_ICP_W_, MK_REG_NOINLINE_) undefined after it");
#else
    CHECK(1, "mk_reg.h's own macros (MK_ICP_W_, MK_REG_NOINLINE_) undefined after it");
#endif
    const double X[6] = {0, 0, 0, 0x1p1000, 0, 0}, Y[6] = {0, 0, 0, 0x1p1001, 0, 0}, w[2] = {0x1p1000, 0x1p-1000};
    mk_sim T = mk_sim_identity(), before = T;
    mk_reg_info info;
    const int r = mk_reg_horn(X, Y, w, 2, MK_REG_SCALE, &T, &info);
    CHECK((r == 0 && T.s == 2) || (r == -1 && !memcmp(&T, &before, sizeof T)), "mk_reg_horn, weights 2^1000 and 2^-1000 (the second lost in its scaling): %d, scale %.17g (-1 and T untouched, or scale 2)", r, T.s);
}
int main(void)
{
    enum { N = 60 };
    static double X[3 * 4 * N], Y[3 * 4 * N], w[4 * N];
    mk_sim T;
    mk_reg_info inf;
    /* ---- known transforms, noise-free ---- */
    {
        const double axes[6][3] = {{1, 2, 3}, {0, 0, 1}, {1, 0, 0}, {-0.3, 0.9, 0.1}, {1, 1, 1}, {0.2, -0.7, 0.5}};
        const double angs[8] = {0, 1e-9, 1e-4, 0.5, 1.5707963267948966, 2.5, 3.14159, T_PI};
        double er = 0, et = 0, ers = 0, es = 0, rmsmax = 0;
        int bad = 0, cnt = 0;
        for (int a = 0; a < 6; a++)
            for (int g = 0; g < 8; g++) {
                const double e0 = t_rand(), e1 = t_rand(), e2 = t_rand();
                double R[3][3], t[3] = {10 * e0, 10 * e1, 10 * e2};
                t_rot(axes[a], angs[g], R);
                t_cloud(X, N, 3, 2, 1);
                t_move(X, Y, N, R, 1, t, 0);
                if (mk_reg_horn(X, Y, NULL, N, 0, &T, &inf)) bad++;
                er = fmax(er, t_rerr(&T, R)), et = fmax(et, t_terr(&T, t)), rmsmax = fmax(rmsmax, inf.rms);
                bad += T.s != 1 || inf.free != 0 || !(T.r.w >= 0);
                const double sc = 0.37 + 3 * fabs(t_rand());
                t_move(X, Y, N, R, sc, t, 0);
                if (mk_reg_horn(X, Y, NULL, N, MK_REG_SCALE, &T, &inf)) bad++;
                ers = fmax(ers, t_rerr(&T, R)), es = fmax(es, fabs(T.s - sc) / sc), et = fmax(et, t_terr(&T, t));
                cnt++;
            }
        CHECK(!bad && er < 1e-14 && et < 1e-13 && rmsmax < 1e-13, "rigid: %d turns (0 to 180 degrees about 6 axes), R within %.1e, t %.1e, rms %.1e, s 1, w >= 0", cnt, er, et, rmsmax);
        CHECK(!bad && ers < 1e-14 && es < 1e-14, "similarity: the same turns at scales 0.37..3.4, R within %.1e, s within %.1e relative", ers, es);
    }
    /* ---- 180-degree turns about the axes of an axis-aligned symmetric set (the identity is an eigenvector of the 4 x 4) ---- */
    {
        double er = 0;
        int bad = 0;
        const double ax[4][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 0}};
        for (int a = 0; a < 4; a++) {
            int n = 0;
            for (int i = 0; i < 8; i++) X[3 * n] = (i & 1 ? 1 : -1) * 3, X[3 * n + 1] = (i & 2 ? 1 : -1) * 2, X[3 * n + 2] = (i & 4 ? 1 : -1), n++;
            double R[3][3];
            t_rot(ax[a], T_PI, R);
            t_move(X, Y, n, R, 1, (double[3]){0, 0, 0}, 0);
            bad += mk_reg_horn(X, Y, NULL, n, 0, &T, &inf) != 0 || inf.free != 0;
            er = fmax(er, t_rerr(&T, R));
        }
        CHECK(!bad && er < 1e-15, "180 degrees about x, y, z and x + y on a box's corners: R within %.1e, unique", er);
    }
    /* ---- noise: the polar decomposition's rotation, and no small turn lowers the cost ---- */
    {
        double er = 0, worse = INFINITY;
        for (int c = 0; c < 20; c++) {
            const double e0 = t_rand(), e1 = t_rand(), e2 = t_rand(), e3 = t_rand(), e4 = t_rand(), e5 = t_rand();
            double R[3][3], t[3] = {e0, e1, e2}, ax[3] = {e3, e4, e5};
            t_rot(ax, 3 * t_rand(), R);
            t_cloud(X, N, 2, 1.5, 1);
            t_move(X, Y, N, R, 1, t, 0.1);
            mk_reg_horn(X, Y, NULL, N, 0, &T, &inf);
            double cx[3] = {0, 0, 0}, cy[3] = {0, 0, 0}, M[3][3] = {{0}}, Rp[3][3];
            for (int i = 0; i < N; i++) for (int k = 0; k < 3; k++) cx[k] += X[3 * i + k] / N, cy[k] += Y[3 * i + k] / N;
            for (int i = 0; i < N; i++)
                for (int j = 0; j < 3; j++)
                    for (int k = 0; k < 3; k++) M[j][k] += (Y[3 * i + j] - cy[j]) * (X[3 * i + k] - cx[k]);
            t_polar(M, Rp);
            er = fmax(er, t_rerr(&T, Rp));
            double RT[3][3];
            mk_q_to_mat(T.r, RT);
            const double c0 = t_cost_R(X, Y, N, RT);
            for (int k = 0; k < 6; k++) {
                const double d[3] = {k / 2 == 0, k / 2 == 1, k / 2 == 2}, ang = k % 2 ? 1e-5 : -1e-5;
                double D[3][3], R2[3][3];
                t_rot(d, ang, D);
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++) R2[i][j] = D[i][0] * RT[0][j] + D[i][1] * RT[1][j] + D[i][2] * RT[2][j];
                worse = fmin(worse, t_cost_R(X, Y, N, R2) - c0);
            }
            if (fabs(inf.rms - sqrt(c0 / N)) > 1e-12) worse = -1;
        }
        CHECK(er < 1e-13 && worse > 0, "noise 0.1 on 20 sets: R within %.1e of the polar decomposition's, every turn of 1e-5 rad raises the cost (least rise %.1e), rms its cost", er, worse);
        /* the scale with noise: s is the least-squares one (no s (1 +- 1e-6) with t from the centroids does better) and
           equals sum b.R a / sum |a|^2 written out */
        {
            double R[3][3], t[3] = {1, 0, -1};
            t_rot((double[3]){2, -1, 1}, 1.2, R);
            t_cloud(X, N, 2, 1.5, 1);
            t_move(X, Y, N, R, 0.7, t, 0.2);
            const int r = mk_reg_horn(X, Y, NULL, N, MK_REG_SCALE, &T, &inf);
            double RT[3][3], cx[3] = {0, 0, 0}, cy[3] = {0, 0, 0}, num = 0, den = 0;
            mk_q_to_mat(T.r, RT);
            for (int i = 0; i < N; i++) for (int k = 0; k < 3; k++) cx[k] += X[3 * i + k] / N, cy[k] += Y[3 * i + k] / N;
            for (int i = 0; i < N; i++) {
                double a[3], ra[3];
                for (int k = 0; k < 3; k++) a[k] = X[3 * i + k] - cx[k];
                t_apply(RT, 1, (double[3]){0, 0, 0}, a, ra);
                for (int k = 0; k < 3; k++) num += (Y[3 * i + k] - cy[k]) * ra[k], den += a[k] * a[k];
            }
            double rise = INFINITY;
            for (int k = -1; k <= 1; k += 2) {
                const double s2 = T.s * (1 + k * 1e-6);
                double rc[3], t2[3];
                t_apply(RT, s2, (double[3]){0, 0, 0}, cx, rc);
                for (int j = 0; j < 3; j++) t2[j] = cy[j] - rc[j];
                rise = fmin(rise, t_cost(X, Y, NULL, N, RT, s2, t2) - t_cost(X, Y, NULL, N, RT, T.s, (double[3]){T.t.x, T.t.y, T.t.z}));
            }
            CHECK(!r && fabs(T.s - num / den) < 1e-14 && rise > 0, "noise 0.2 at scale 0.7: s %.6f is sum b.Ra / sum |a|^2 within %.1e, and s (1 +- 1e-6) costs more (by %.1e)", T.s, fabs(T.s - num / den), rise);
        }
    }
    /* ---- weights: integer weights equal repeated points; weight 0 equals the point left out ---- */
    {
        double R[3][3], t[3] = {1, -2, 0.5};
        t_rot((double[3]){1, 2, 3}, 0.7, R);
        const int n = 25;
        t_cloud(X, n, 1, 1, 1);
        t_move(X, Y, n, R, 1.3, t, 0.05);
        long m = 0;
        static double X2[3 * 4 * N], Y2[3 * 4 * N];
        for (int i = 0; i < n; i++) {
            w[i] = i % 4;
            for (int r = 0; r < i % 4; r++, m++) memcpy(X2 + 3 * m, X + 3 * i, 24), memcpy(Y2 + 3 * m, Y + 3 * i, 24);
        }
        mk_sim A, Bs;
        mk_reg_info ia, ib;
        const int ra = mk_reg_horn(X, Y, w, n, MK_REG_SCALE, &A, &ia), rb = mk_reg_horn(X2, Y2, NULL, m, MK_REG_SCALE, &Bs, &ib);
        double RB[3][3];
        mk_q_to_mat(Bs.r, RB);
        const double er = t_rerr(&A, RB), et = t_terr(&A, (double[3]){Bs.t.x, Bs.t.y, Bs.t.z});
        CHECK(!ra && !rb && er < 1e-14 && et < 1e-14 && fabs(A.s - Bs.s) < 1e-14 && fabs(ia.rms - ib.rms) < 1e-14,
              "weights 0..3 against the points repeated (%ld): R %.1e, t %.1e, s %.1e, rms %.1e apart", m, er, et, fabs(A.s - Bs.s), fabs(ia.rms - ib.rms));
        /* weight scale: w and 2^700 w and 2^-700 w give the same bits */
        double w2[4 * N], w3[4 * N];
        for (int i = 0; i < n; i++) w2[i] = ldexp(w[i] + 1, 700), w3[i] = ldexp(w[i] + 1, -700), w[i] += 1;
        mk_sim C1, C2, C3;
        mk_reg_horn(X, Y, w, n, MK_REG_SCALE, &C1, NULL), mk_reg_horn(X, Y, w2, n, MK_REG_SCALE, &C2, NULL), mk_reg_horn(X, Y, w3, n, MK_REG_SCALE, &C3, NULL);
        CHECK(!memcmp(&C1, &C2, sizeof C1) && !memcmp(&C1, &C3, sizeof C1), "weights times 2^700 and 2^-700: the same bytes");
    }
    /* ---- a mirror image: a rotation, no worse than any other ---- */
    {
        const int n = 40;
        t_cloud(X, n, 2, 1, 0.5);
        for (int i = 0; i < n; i++) Y[3 * i] = -X[3 * i] + 0.01 * t_rand(), Y[3 * i + 1] = X[3 * i + 1], Y[3 * i + 2] = X[3 * i + 2];
        const int r = mk_reg_horn(X, Y, NULL, n, 0, &T, &inf);
        double RT[3][3];
        mk_q_to_mat(T.r, RT);
        const double c0 = t_cost_R(X, Y, n, RT);
        double least = INFINITY;
        for (int k = 0; k < 20000; k++) {
            const double e0 = t_rand(), e1 = t_rand(), e2 = t_rand();
            double ax[3] = {e0, e1, e2}, R2[3][3];
            t_rot(ax, T_PI * fabs(t_rand()), R2);
            least = fmin(least, t_cost_R(X, Y, n, R2));
        }
        CHECK(!r && fabs(t_det(RT) - 1) < 1e-14 && c0 <= least, "x mirrored: det R = 1 (%.1e off), cost %.6g against the least of 20000 random turns %.6g", fabs(t_det(RT) - 1), c0, least);
    }
    /* ---- planar and near-planar sets ---- */
    {
        double R[3][3], t[3] = {3, 1, -2}, er = 0;
        t_rot((double[3]){0.3, -1, 2}, 2.2, R);
        const double th[3] = {0, 1e-6, 1e-12};
        int bad = 0;
        for (int k = 0; k < 3; k++) {
            t_cloud(X, N, 2, 1, th[k]);
            t_move(X, Y, N, R, 1, t, 0);
            bad += mk_reg_horn(X, Y, NULL, N, 0, &T, &inf) != 0 || inf.free != 0;
            er = fmax(er, t_rerr(&T, R));
        }
        CHECK(!bad && er < 1e-14, "points in a plane, and 1e-6 and 1e-12 out of it: R within %.1e, unique", er);
    }
    /* ---- collinear and near-collinear: the line carried exactly; on a line, the smallest such turn ---- */
    {
        double R[3][3], t[3] = {1, 2, 3}, d[3] = {0.6, 0.0, 0.8};
        t_rot((double[3]){1, 1, 0}, 1.1, R);
        for (int i = 0; i < N; i++) {
            const double u = 3 * t_rand();
            for (int k = 0; k < 3; k++) X[3 * i + k] = 0.5 + u * d[k];
        }
        t_move(X, Y, N, R, 1, t, 0);
        const int r = mk_reg_horn(X, Y, NULL, N, 0, &T, &inf);
        double Rd[3], dd[3], RT[3][3];
        t_apply(R, 1, (double[3]){0, 0, 0}, d, Rd);
        mk_q_to_mat(T.r, RT);
        t_apply(RT, 1, (double[3]){0, 0, 0}, d, dd);
        const double ang = 2 * acos(fmin(1, T.r.w)), want = acos(Rd[0] * d[0] + Rd[1] * d[1] + Rd[2] * d[2]);
        const double el = fmax(fabs(dd[0] - Rd[0]), fmax(fabs(dd[1] - Rd[1]), fabs(dd[2] - Rd[2])));
        CHECK(!r && inf.free == 1 && inf.gap == 0 && el < 1e-14 && fabs(ang - want) < 1e-7 && inf.rms < 1e-13,
              "on a line: free 1, the line's direction carried within %.1e, the turn %.12f rad against the least %.12f, rms %.1e", el, ang, want, inf.rms);
        /* the line turned 180 degrees: d onto -d */
        t_rot((double[3]){0, 1, 0}, T_PI, R);
        t_move(X, Y, N, R, 1, t, 0);
        const int r2 = mk_reg_horn(X, Y, NULL, N, 0, &T, &inf);
        mk_q_to_mat(T.r, RT);
        t_apply(RT, 1, (double[3]){0, 0, 0}, d, dd);
        CHECK(!r2 && inf.free == 1 && fabs(dd[0] + d[0]) < 1e-14 && fabs(dd[2] + d[2]) < 1e-14 && inf.rms < 1e-13 && fabs(T.r.w) < 1e-14,
              "a line reversed: free 1, d onto -d within %.1e, a half turn (w %.1e), rms %.1e", fmax(fabs(dd[0] + d[0]), fabs(dd[2] + d[2])), T.r.w, inf.rms);
        /* near-collinear, noise-free: within h of the line the gap is about h^2 and the turn comes out to about 2^-53 / gap;
           at 1e-7 the gap is a tie, the turn about the line free, and the fit's rms at the thickness's scale */
        double worst = 0, rfree = 0;
        int bad = 0;
        t_rot((double[3]){1, 1, 0}, 1.1, R);
        const double hs[5] = {1e-2, 1e-3, 1e-4, 1e-5, 1e-7};
        for (int k = 0; k < 5; k++) {
            for (int i = 0; i < N; i++) {
                const double u = 3 * t_rand();
                for (int c = 0; c < 3; c++) X[3 * i + c] = 0.5 + u * d[c];
                X[3 * i + 1] += hs[k] * t_rand();
            }
            t_move(X, Y, N, R, 1, t, 0);
            bad += mk_reg_horn(X, Y, NULL, N, 0, &T, &inf) != 0 || inf.free != (k == 4);
            if (k < 4) worst = fmax(worst, t_rerr(&T, R) * inf.gap);
            else rfree = inf.rms / hs[k];
        }
        CHECK(!bad && worst < 1e-14 && rfree < 1, "1e-2 to 1e-5 off a line: unique, R's error times the gap at most %.1e; 1e-7 off: free 1, rms %.2f of the thickness", worst, rfree);
    }
    /* ---- one point; every y at one point ---- */
    {
        const double x1[3] = {1, 2, 3}, y1[3] = {-4, 0.5, 9};
        const int r = mk_reg_horn(x1, y1, NULL, 1, MK_REG_SCALE, &T, &inf);
        CHECK(!r && T.r.w == 1 && T.r.x == 0 && T.r.y == 0 && T.r.z == 0 && T.s == 1 && T.t.x == -5 && T.t.y == -1.5 && T.t.z == 6 && inf.free == 3 && inf.rms == 0,
              "one point: the identity turn, s 1, t = y - x exactly, free 3");
        t_cloud(X, 10, 1, 1, 1);
        for (int i = 0; i < 10; i++) Y[3 * i] = 7, Y[3 * i + 1] = 8, Y[3 * i + 2] = 9;
        const int r2 = mk_reg_horn(X, Y, NULL, 10, MK_REG_SCALE, &T, &inf);
        mk_v3 p = mk_sim_apply(T, (mk_v3){X[0], X[1], X[2]});
        CHECK(!r2 && T.s == 0 && inf.free == 3 && T.r.w == 1 && fabs(p.x - 7) + fabs(p.y - 8) + fabs(p.z - 9) < 1e-14, "every y at one point: s 0 (least squares), every x onto it, free 3");
        /* a point whose weighted mean over the set does not come out exactly itself in double (0.1, 0.2, 0.3 over
           three points; weights 1 and 0.7; one point of weight 0.7): still every turn free */
        const double x3[9] = {0, 0, 1, 1, 1, 1, 2, 4, 1}, y3[9] = {0.1, 0.2, 0.3, 0.1, 0.2, 0.3, 0.1, 0.2, 0.3}, w2[2] = {1, 0.7}, w1[1] = {0.7};
        const int r3 = mk_reg_horn(x3, y3, NULL, 3, 0, &T, &inf);
        CHECK(!r3 && inf.free == 3 && T.r.w == 1 && T.r.x == 0 && T.r.y == 0 && T.r.z == 0, "every y at (0.1, 0.2, 0.3), three points: the identity, free 3 (free %d, w %.17g)",
              inf.free, T.r.w);
        const double x2[6] = {1, 2, 3, -1, 0.5, 2};
        const int r4 = mk_reg_horn(x2, y3, w2, 2, MK_REG_SCALE, &T, &inf);
        CHECK(!r4 && inf.free == 3 && T.s == 0 && T.r.w == 1, "every y at one point, weights 1 and 0.7, a scale: s 0, the identity, free 3 (s %.3g, free %d)", T.s, inf.free);
        const double x1b[3] = {1, 2, 3}, y1b[3] = {4, 5, 6};
        const int r5 = mk_reg_horn(x1b, y1b, w1, 1, 0, &T, &inf);
        CHECK(!r5 && inf.free == 3 && T.r.w == 1 && T.t.x == 3 && T.t.y == 3 && T.t.z == 3, "one point of weight 0.7: the identity, t = y - x exactly, free 3 (free %d, t.z %.17g)",
              inf.free, T.t.z);
        const double v1[3] = {0.1, 0.2, 0.3}, P6[18] = {0, 0, 1, 1, 1, 1, 2, 4, 1, 3, 9, 1, 4, 16, 1, 5, 25, 1};
        const int t1[3] = {0, 0, 0};
        mk_bvh B1;
        mk_bvh_build(&B1, v1, t1, 1);
        mk_sim T1 = mk_sim_identity();
        mk_icp_report rp1;
        const int r6 = mk_icp(&B1, P6, NULL, 6, NULL, &T1, &rp1);
        CHECK(r6 >= 0 && T1.r.w == 1 && T1.r.x == 0 && T1.r.y == 0 && T1.r.z == 0, "mk_icp onto a one-point cloud from the identity: the guess's turn kept (w %.17g)", T1.r.w);
        mk_bvh_free(&B1);
    }
    /* ---- scaled and offset coordinates: 2^600 and 2^-600 give the same turn, bit for bit ---- */
    {
        double R[3][3], t[3] = {0.25, -1, 2};
        t_rot((double[3]){1, -2, 0.5}, 2, R);
        t_cloud(X, N, 1, 2, 3);
        t_move(X, Y, N, R, 1.5, t, 0.01);
        static double Xa[3 * 4 * N], Ya[3 * 4 * N], Xb[3 * 4 * N], Yb[3 * 4 * N];
        for (int i = 0; i < 3 * N; i++) Xa[i] = ldexp(X[i], 600), Ya[i] = ldexp(Y[i], 600), Xb[i] = ldexp(X[i], -600), Yb[i] = ldexp(Y[i], -600);
        mk_sim A, Bh, Bt;
        mk_reg_info ia, ih, it;
        int r = mk_reg_horn(X, Y, NULL, N, MK_REG_SCALE, &A, &ia) | mk_reg_horn(Xa, Ya, NULL, N, MK_REG_SCALE, &Bh, &ih) | mk_reg_horn(Xb, Yb, NULL, N, MK_REG_SCALE, &Bt, &it);
        CHECK(!r && !memcmp(&A.r, &Bh.r, sizeof A.r) && !memcmp(&A.r, &Bt.r, sizeof A.r) && A.s == Bh.s && A.s == Bt.s && ldexp(A.t.x, 600) == Bh.t.x && ldexp(A.t.z, -600) == Bt.t.z &&
                  ldexp(ia.rms, 600) == ih.rms && ldexp(ia.rms, -600) == it.rms,
              "the sets times 2^600 and 2^-600: the same turn and scale bit for bit, t and rms scaled exactly");
        /* X near 1e150, Y near 1e-150: s 1.5e-300 */
        for (int i = 0; i < 3 * N; i++) Xa[i] = 1e150 * X[i], Yb[i] = 1e-150 * Y[i];
        r = mk_reg_horn(Xa, Yb, NULL, N, MK_REG_SCALE, &Bh, &ih);
        CHECK(!r && fabs(Bh.s / (1.5e-300) - 1) < 1e-2 && t_rerr(&Bh, R) < 1e-2, "X about 1e150, Y about 1e-150: s %.4g (1.5e-300 wanted), R within %.1e", Bh.s, t_rerr(&Bh, R));
        /* offset by 1e8 with a spread of 1 */
        t_move(X, Y, N, R, 1, t, 0);
        for (int i = 0; i < 3 * N; i++) Xa[i] = X[i] + 1e8, Ya[i] = Y[i] + 1e8;
        double ta[3], rc[3];
        t_apply(R, 1, (double[3]){0, 0, 0}, (double[3]){1e8, 1e8, 1e8}, rc);
        for (int k = 0; k < 3; k++) ta[k] = t[k] + 1e8 - rc[k];
        r = mk_reg_horn(Xa, Ya, NULL, N, 0, &Bh, &ih);
        CHECK(!r && t_rerr(&Bh, R) < 1e-7 && t_terr(&Bh, ta) < 10 && ih.rms < 1e-7, "offset 1e8, spread 1: R within %.1e (eps 1e8 is %.1e), t %.1e, rms %.1e", t_rerr(&Bh, R), DBL_EPSILON * 1e8, t_terr(&Bh, ta), ih.rms);
    }
    /* ---- edges: a far point of weight 0, a scale under the least double, a rigid rms across 1e310,
       a set fitted to its point reflection ---- */
    {
        double R[3][3], t[3] = {1, 2, 3};
        t_rot((double[3]){1, -1, 2}, 0.8, R);
        t_cloud(X, 10, 1, 1, 1);
        t_move(X, Y, 10, R, 1, t, 0.01);
        for (int i = 0; i < 10; i++) w[i] = 1 + i % 2;
        mk_sim A, Bw;
        mk_reg_info ia, ib;
        const int ra = mk_reg_horn(X, Y, w, 10, MK_REG_SCALE, &A, &ia);
        for (int k = 0; k < 3; k++) X[30 + k] = 1e200 * (k ? -1 : 1), Y[30 + k] = -1e200;
        w[10] = 0;
        const int rb = mk_reg_horn(X, Y, w, 11, MK_REG_SCALE, &Bw, &ib);
        CHECK(!ra && !rb && !memcmp(&A, &Bw, sizeof A) && ia.rms == ib.rms && ia.gap == ib.gap && ia.free == ib.free, "a point of weight 0 at 1e200: the same bytes as without it");
        static double Xa[3 * N], Yb[3 * N];
        for (int i = 0; i < 30; i++) Xa[i] = 1e300 * X[i], Yb[i] = 1e-300 * Y[i];
        T = A;
        const int r2 = mk_reg_horn(Xa, Yb, NULL, 10, MK_REG_SCALE, &T, &inf);
        CHECK(r2 == -1 && !memcmp(&T, &A, sizeof T), "X about 1e300 onto Y about 1e-300 with a scale: s 1e-600 is not a double, -1");
        for (int i = 0; i < 30; i++) Xa[i] = 1e10 * X[i];
        const int r3 = mk_reg_horn(Xa, Yb, NULL, 10, 0, &T, &inf);
        double cx[3] = {0, 0, 0}, ss = 0;
        for (int i = 0; i < 10; i++) for (int k = 0; k < 3; k++) cx[k] += Xa[3 * i + k] / 10;
        for (int i = 0; i < 10; i++) for (int k = 0; k < 3; k++) ss += (Xa[3 * i + k] - cx[k]) * (Xa[3 * i + k] - cx[k]);
        CHECK(!r3 && fabs(inf.rms / sqrt(ss / 10) - 1) < 1e-12, "rigid, X spread 1e10 onto Y spread 1e-300: rms %.6g (the spread of X, %.6g)", inf.rms, sqrt(ss / 10));
        int n = 0;
        for (int i = 0; i < 8; i++, n++)
            for (int k = 0; k < 3; k++) X[3 * n + k] = (i >> k & 1) ? 1 : -1, Y[3 * n + k] = -X[3 * n + k];
        const int r4 = mk_reg_horn(X, Y, NULL, n, 0, &T, &inf);
        CHECK(!r4 && inf.free == 2 && fabs(T.r.w) < 1e-15 && fabs(inf.rms - 2) < 1e-14, "a cube's corners onto their point reflection: free 2, a half turn (w %.1e), rms %.15f", T.r.w, inf.rms);
    }
    /* ---- the similarity's own calls ---- */
    {
        mk_sim a = {mk_q_axis_angle((mk_v3){1, 2, 3}, 0.8), {1, -2, 3}, 2.5}, b = {mk_q_axis_angle((mk_v3){-1, 0, 2}, 2.1), {0.5, 0.25, -4}, 0.4};
        const mk_v3 p = {0.3, -0.7, 1.9};
        const mk_v3 q1 = mk_sim_apply(mk_sim_compose(a, b), p), q2 = mk_sim_apply(a, mk_sim_apply(b, p));
        const mk_v3 p2 = mk_sim_apply(mk_sim_inv(a), mk_sim_apply(a, p));
        const mk_v3 i0 = mk_sim_apply(mk_sim_identity(), p);
        CHECK(mk_v3_dist(q1, q2) < 1e-14 && mk_v3_dist(p2, p) < 1e-14 && i0.x == p.x && i0.y == p.y && i0.z == p.z, "compose = one after the other (%.1e), inverse undoes (%.1e), identity exact", mk_v3_dist(q1, q2), mk_v3_dist(p2, p));
    }
    /* ---- refusals ---- */
    {
        const mk_sim keep = {{0.5, 0.5, 0.5, 0.5}, {1, 2, 3}, 4};
        double Xn[9] = {0, 0, 0, 1, 0, 0, 0, 1, 0}, Yn[9] = {0, 0, 0, 1, 0, 0, 0, 1, 0}, wn[3] = {1, 1, 1};
        int bad = 0, cnt = 0;
#define T_REFUSE(call) do { T = keep; bad += (call) != -1 || memcmp(&T, &keep, sizeof T); cnt++; } while (0)
        T_REFUSE(mk_reg_horn(Xn, Yn, NULL, 0, 0, &T, NULL));
        T_REFUSE(mk_reg_horn(NULL, Yn, NULL, 3, 0, &T, NULL));
        T_REFUSE(mk_reg_horn(Xn, NULL, NULL, 3, 0, &T, NULL));
        bad += mk_reg_horn(Xn, Yn, NULL, 3, 0, NULL, NULL) != -1, cnt++;
        T_REFUSE(mk_reg_horn(Xn, Yn, NULL, 3, 4, &T, NULL));
        Xn[4] = NAN;
        T_REFUSE(mk_reg_horn(Xn, Yn, NULL, 3, 0, &T, NULL));
        Xn[4] = 0, Yn[8] = INFINITY;
        T_REFUSE(mk_reg_horn(Xn, Yn, NULL, 3, 0, &T, NULL));
        Yn[8] = 0, wn[1] = -1;
        T_REFUSE(mk_reg_horn(Xn, Yn, wn, 3, 0, &T, NULL));
        wn[1] = NAN;
        T_REFUSE(mk_reg_horn(Xn, Yn, wn, 3, 0, &T, NULL));
        wn[1] = INFINITY;
        T_REFUSE(mk_reg_horn(Xn, Yn, wn, 3, 0, &T, NULL));
        wn[0] = wn[1] = wn[2] = 0;
        T_REFUSE(mk_reg_horn(Xn, Yn, wn, 3, 0, &T, NULL));
        CHECK(!bad, "mk_reg_horn refuses %d bad calls with -1, T untouched (n 0, NULL arrays or T, unknown flag, NaN and infinite coordinates, weights -1, NaN, infinite, all 0)", cnt);
    }

    /* ==== mk_icp ==== */
    tm_mesh M = {0};
    t_bumpy(&M, 4); /* 5120 triangles */
    mk_bvh B;
    mk_bvh_build(&B, M.V, M.T, M.nt);
    enum { NP = 2000, NC = 40000, NS = 1000 };
    static double P[3 * NP], Ptrue[3 * NP], wp[2 * NP];
    double Rm[3][3], tm[3] = {0.05, -0.08, 0.03};
    t_rot((double[3]){1, 2, 3}, 0.15, Rm);
    /* surface points (true places), then moved by the inverse of (Rm, tm): ICP should find (Rm, tm) */
    for (int i = 0; i < NP; i++) {
        const int t = (int)((t_rand() + 1) / 2 * M.nt) % M.nt;
        double u = (t_rand() + 1) / 2, v = (t_rand() + 1) / 2;
        if (u + v > 1) u = 1 - u, v = 1 - v;
        t_onsurf(&M, t, u, v, Ptrue + 3 * i);
    }
    const mk_sim truth = {mk_q_from_mat(Rm), {tm[0], tm[1], tm[2]}, 1}, inv = mk_sim_inv(truth);
    for (int i = 0; i < NP; i++) {
        const mk_v3 q = mk_sim_apply(inv, (mk_v3){Ptrue[3 * i], Ptrue[3 * i + 1], Ptrue[3 * i + 2]});
        P[3 * i] = q.x, P[3 * i + 1] = q.y, P[3 * i + 2] = q.z;
    }
    /* a point cloud target: NC surface points as triangles (k, k, k); the source NS of its own points, moved */
    double *Vc = malloc(sizeof(double) * 3 * NC);
    int *Tc = malloc(sizeof(int) * 3 * NC);
    for (int i = 0; i < NC; i++) {
        const int t = (int)((t_rand() + 1) / 2 * M.nt) % M.nt;
        double u = (t_rand() + 1) / 2, v = (t_rand() + 1) / 2;
        if (u + v > 1) u = 1 - u, v = 1 - v;
        t_onsurf(&M, t, u, v, Vc + 3 * i);
        Tc[3 * i] = Tc[3 * i + 1] = Tc[3 * i + 2] = i;
    }
    mk_bvh Bc;
    mk_bvh_build(&Bc, Vc, Tc, NC);
    static double Pc[3 * NS];
    for (int i = 0; i < NS; i++) {
        const mk_v3 q = mk_sim_apply(inv, (mk_v3){Vc[3 * (37 * i)], Vc[3 * (37 * i) + 1], Vc[3 * (37 * i) + 2]});
        Pc[3 * i] = q.x, Pc[3 * i + 1] = q.y, Pc[3 * i + 2] = q.z;
    }
    mk_icp_report rp;
    mk_icp_opts o = mk_icp_defaults();
    o.maxit = 600, o.rtol = 0; /* to the rounding floor (under 200 fits here): point to point slides slowly along a smooth surface, with plateaus a relative stop can end on */
    {
        /* point to point onto a smooth surface slides slowly: about 2 % a fit here */
        mk_icp_opts o50 = o;
        o50.maxit = 50;
        T = mk_sim_identity();
        const int r = mk_icp(&B, P, NULL, NP, &o50, &T, &rp);
        CHECK(r == MK_ICP_MAXIT && rp.iters == 50 && t_rerr(&T, Rm) < 0.05 && rp.rms < rp.rms0 / 10 && rp.rms0 > 0.03 && rp.pairs == NP,
              "point to point onto a bumpy mesh, 8.6 degrees and 0.1 off: after 50 fits R within %.1e (0.15 at the start), rms %.1e from %.3f, %ld pairs", t_rerr(&T, Rm), rp.rms, rp.rms0, rp.pairs);
        mk_icp_opts orl = o;
        orl.rtol = 0.05, orl.maxit = 50;
        mk_sim Tr = mk_sim_identity();
        mk_icp_report rr;
        const int r1 = mk_icp(&B, P, NULL, NP, &orl, &Tr, &rr);
        CHECK(r1 == MK_ICP_CONVERGED && rr.iters > 1 && rr.iters < 50 && t_rerr(&Tr, Rm) < 0.15, "rtol 0.05: stopped by it after %d fits (R within %.1e)", rr.iters, t_rerr(&Tr, Rm));
        mk_icp_opts op = o;
        op.flags = MK_ICP_PLANE, op.maxit = 50; /* it takes 4 to 8 here: 50 bounds a diverging step */
        mk_sim Tp = mk_sim_identity();
        const int r2 = mk_icp(&B, P, NULL, NP, &op, &Tp, &rp);
        CHECK(r2 == 0 && t_rerr(&Tp, Rm) < 1e-12 && t_terr(&Tp, tm) < 1e-12 && rp.iters <= 8, "point to plane, the same start: R within %.1e, t %.1e, rms %.1e, %d fits", t_rerr(&Tp, Rm), t_terr(&Tp, tm), rp.rms, rp.iters);
        /* the same with the mesh and points 20 away from the origin: each step turns about the pairs' centre */
        {
            double *Vo = malloc(sizeof(double) * 3 * (size_t)M.nv);
            static double Po2[3 * NP];
            const double off[3] = {20, -12, 8};
            for (int v = 0; v < M.nv; v++) for (int k = 0; k < 3; k++) Vo[3 * v + k] = M.V[3 * v + k] + off[k];
            mk_bvh Bo;
            mk_bvh_build(&Bo, Vo, M.T, M.nt);
            const mk_v3 ro3 = mk_q_rotate(truth.r, (mk_v3){off[0], off[1], off[2]});
            const double to[3] = {off[0] + tm[0] - ro3.x, off[1] + tm[1] - ro3.y, off[2] + tm[2] - ro3.z}; /* the same motion about the moved shape */
            const mk_sim invo = mk_sim_inv((mk_sim){truth.r, {to[0], to[1], to[2]}, 1});
            for (int i = 0; i < NP; i++) {
                const mk_v3 q = mk_sim_apply(invo, (mk_v3){Ptrue[3 * i] + off[0], Ptrue[3 * i + 1] + off[1], Ptrue[3 * i + 2] + off[2]});
                Po2[3 * i] = q.x, Po2[3 * i + 1] = q.y, Po2[3 * i + 2] = q.z;
            }
            mk_sim To = mk_sim_identity();
            mk_icp_report ro;
            const int r6 = mk_icp(&Bo, Po2, NULL, NP, &op, &To, &ro);
            CHECK(r6 == 0 && t_rerr(&To, Rm) < 1e-12 && t_terr(&To, to) < 1e-11 && ro.iters <= 8, "point to plane 25 from the origin, the same motion about the shape: R within %.1e, t %.1e, %d fits", t_rerr(&To, Rm), t_terr(&To, to), ro.iters);
            mk_bvh_free(&Bo), free(Vo);
        }
        T = mk_sim_identity();
        const int r3 = mk_icp(&Bc, Pc, NULL, NS, &o, &T, &rp);
        CHECK(r3 == 0 && t_rerr(&T, Rm) < 1e-12 && t_terr(&T, tm) < 1e-12 && rp.rms < 1e-12 && rp.iters < 500,
              "point to point onto a point cloud (40000 points as triangles k k k), its own points moved: R within %.1e, t %.1e, rms %.1e, %d fits to the rounding floor", t_rerr(&T, Rm), t_terr(&T, tm), rp.rms, rp.iters);
        mk_sim Tn = mk_sim_identity();
        mk_icp_report rn;
        const int r4 = mk_icp(&Bc, Pc, NULL, NS, NULL, &Tn, &rn);
        const mk_icp_opts od = mk_icp_defaults();
        mk_sim Td = mk_sim_identity();
        mk_icp_report rdd;
        const int r5 = mk_icp(&Bc, Pc, NULL, NS, &od, &Td, &rdd);
        CHECK(r4 == r5 && rn.iters <= 100 && !memcmp(&Tn, &Td, sizeof T) && !memcmp(&rn, &rdd, sizeof rn), "options NULL: the defaults, the same bytes (status %d after %d fits)", r4, rn.iters);
        mk_icp_opts opc = o;
        opc.flags = MK_ICP_PLANE;
        mk_sim Tpc = mk_sim_identity();
        const int r6 = mk_icp(&Bc, Pc, NULL, NS, &opc, &Tpc, &rn);
        CHECK(r6 == MK_ICP_FEW && rn.iters == 0 && Tpc.r.w == 1 && Tpc.t.x == 0, "point to plane onto a point cloud (no triangle has a normal): MK_ICP_FEW, no fit");
    }
    /* a scale */
    {
        static double Ps[3 * NS];
        const mk_sim tr = {truth.r, truth.t, 1.25}, iv = mk_sim_inv(tr);
        for (int i = 0; i < NS; i++) {
            const mk_v3 q = mk_sim_apply(iv, (mk_v3){Vc[3 * (37 * i)], Vc[3 * (37 * i) + 1], Vc[3 * (37 * i) + 2]});
            Ps[3 * i] = q.x, Ps[3 * i + 1] = q.y, Ps[3 * i + 2] = q.z;
        }
        mk_icp_opts os = o;
        os.flags = MK_REG_SCALE;
        T = mk_sim_identity();
        const int r = mk_icp(&Bc, Ps, NULL, NS, &os, &T, &rp);
        CHECK(r == 0 && fabs(T.s - 1.25) < 1e-12 && t_rerr(&T, Rm) < 1e-12 && t_terr(&T, tm) < 1e-12, "with MK_REG_SCALE, the source shrunk by 1.25: s 1.25 within %.1e, R within %.1e, t %.1e, %d fits", fabs(T.s - 1.25), t_rerr(&T, Rm), t_terr(&T, tm), rp.iters);
        mk_sim g = {mk_q_identity(), {0, 0, 0}, 1.25};
        const int r2 = mk_icp(&Bc, Ps, NULL, NS, &o, &g, &rp);
        CHECK(r2 == 0 && g.s == 1.25 && t_rerr(&g, Rm) < 1e-12, "rigid from a guess of scale 1.25: the scale held, R within %.1e", t_rerr(&g, Rm));
    }
    /* outliers: a fifth of the points 0.3 to 0.6 off the surface; trimmed, cut by distance, weighted 0 */
    {
        static double Po[3 * NS];
        memcpy(Po, Pc, sizeof Po);
        for (int i = 0; i < NS; i++) {
            wp[i] = 1;
            if (i % 5 == 0) {
                const double l = sqrt(Po[3 * i] * Po[3 * i] + Po[3 * i + 1] * Po[3 * i + 1] + Po[3 * i + 2] * Po[3 * i + 2]), f = 1 + (0.3 + 0.3 * fabs(t_rand())) / l;
                for (int k = 0; k < 3; k++) Po[3 * i + k] *= f;
                wp[i] = 0;
            }
        }
        /* from 1.1 degrees off: point to point onto 800 points of a cloud can stop at a local minimum (a pairing that repeats) from 8.6 */
        const mk_sim g0 = mk_sim_compose((mk_sim){mk_q_axis_angle((mk_v3){0.3, -1, 0.4}, 0.02), {0.01, 0, -0.01}, 1}, truth);
        T = g0;
        mk_icp(&Bc, Po, NULL, NS, &o, &T, &rp);
        const double eu = t_rerr(&T, Rm);
        mk_icp_opts ot = o;
        ot.trim = 0.25;
        mk_sim Tt = g0;
        mk_icp_report rt;
        const int r = mk_icp(&Bc, Po, NULL, NS, &ot, &Tt, &rt);
        CHECK(r == 0 && t_rerr(&Tt, Rm) < 1e-12 && t_terr(&Tt, tm) < 1e-12 && eu > 1e-3 && rt.pairs == NS - (long)(0.25 * NS),
              "a fifth of the points 0.3-0.6 out: untrimmed R off by %.1e; trim 0.25: R within %.1e, t %.1e, %ld pairs kept, status %d, %d fits", eu, t_rerr(&Tt, Rm), t_terr(&Tt, tm), rt.pairs, rt.status, rt.iters);
        mk_icp_opts om = o;
        om.maxd = 0.2;
        mk_sim Tm = g0;
        const int r2 = mk_icp(&Bc, Po, NULL, NS, &om, &Tm, &rt);
        CHECK(r2 == 0 && t_rerr(&Tm, Rm) < 1e-12 && rt.pairs == NS - NS / 5, "maxd 0.2: R within %.1e, %ld pairs", t_rerr(&Tm, Rm), rt.pairs);
        mk_sim Tw = g0;
        const int r3 = mk_icp(&Bc, Po, wp, NS, &o, &Tw, &rt);
        CHECK(r3 == 0 && t_rerr(&Tw, Rm) < 1e-12 && rt.pairs == NS - NS / 5, "the outliers weighted 0: R within %.1e, %ld pairs", t_rerr(&Tw, Rm), rt.pairs);
        /* point to plane onto the mesh, the same outliers trimmed */
        static double Pm[3 * NP];
        memcpy(Pm, P, sizeof Pm);
        for (int i = 0; i < NP; i += 5) {
            const double l = sqrt(Pm[3 * i] * Pm[3 * i] + Pm[3 * i + 1] * Pm[3 * i + 1] + Pm[3 * i + 2] * Pm[3 * i + 2]), f = 1 + (0.3 + 0.3 * fabs(t_rand())) / l;
            for (int k = 0; k < 3; k++) Pm[3 * i + k] *= f;
        }
        mk_icp_opts opt = ot;
        opt.flags = MK_ICP_PLANE, opt.maxit = 50;
        mk_sim Tq = mk_sim_identity();
        const int r4 = mk_icp(&B, Pm, NULL, NP, &opt, &Tq, &rt);
        CHECK(r4 == 0 && t_rerr(&Tq, Rm) < 1e-12 && t_terr(&Tq, tm) < 1e-12, "point to plane with the outliers, trim 0.25: R within %.1e, t %.1e, %d fits", t_rerr(&Tq, Rm), t_terr(&Tq, tm), rt.iters);
        /* weights 2 against the points twice */
        static double P2[6 * NP];
        for (int i = 0; i < NP; i++) wp[i] = 1 + (i % 3 == 0);
        int m = 0;
        for (int i = 0; i < NP; i++)
            for (int r5 = 0; r5 < (int)wp[i]; r5++, m++) memcpy(P2 + 3 * m, P + 3 * i, 24);
        mk_sim Ta = mk_sim_identity(), Tb = mk_sim_identity();
        mk_icp_report ra, rb;
        mk_icp_opts o5 = o;
        o5.maxit = 5, o5.rtol = 0;
        mk_icp(&B, P, wp, NP, &o5, &Ta, &ra), mk_icp(&B, P2, NULL, m, &o5, &Tb, &rb);
        double RB[3][3];
        mk_q_to_mat(Tb.r, RB);
        CHECK(t_rerr(&Ta, RB) < 1e-13 && t_terr(&Ta, (double[3]){Tb.t.x, Tb.t.y, Tb.t.z}) < 1e-13 && fabs(ra.rms - rb.rms) < 1e-13 && ra.status == 1 && ra.iters == 5,
              "weights 1 and 2 against the points repeated, 5 fits each: R %.1e, t %.1e, rms %.1e apart; status MK_ICP_MAXIT", t_rerr(&Ta, RB), t_terr(&Ta, (double[3]){Tb.t.x, Tb.t.y, Tb.t.z}), fabs(ra.rms - rb.rms));
    }
    /* trimming's ties: the nearest k, of equal distances the lower index; 12 of the cloud's own points (distance 0) */
    {
        static double Pt[3 * 12];
        for (int i = 0; i < 12; i++)
            for (int k = 0; k < 3; k++) Pt[3 * i + k] = Vc[3 * (1000 * i) + k];
        mk_icp_opts o1 = o;
        o1.trim = 0.5;
        T = mk_sim_identity();
        const int r = mk_icp(&Bc, Pt, NULL, 12, &o1, &T, &rp);
        CHECK(r == 0 && rp.pairs == 6 && rp.iters == 1 && rp.rms0 == 0 && rp.rms < 1e-15, "12 points at distance 0 exactly (ties), trim 0.5: 6 pairs kept, one fit, converged (rms %.1e)", rp.rms);
    }
    /* too few pairs: maxd under every distance */
    {
        mk_icp_opts of = o;
        of.maxd = 1e-6;
        const mk_sim g = {mk_q_axis_angle((mk_v3){0, 0, 1}, 0.4), {0.5, 0, 0}, 1};
        T = g;
        const int r = mk_icp(&B, P, NULL, NP, &of, &T, &rp);
        mk_sim g2 = g;
        g2.r = mk_q_norm(g2.r);
        CHECK(r == MK_ICP_FEW && rp.status == MK_ICP_FEW && rp.iters == 0 && !memcmp(&T, &g2, sizeof T), "maxd 1e-6 from a far guess: MK_ICP_FEW, no fit, T the guess");
        /* exactly 3 pairs fit; a fourth point's weight 0 */
        double P3[12];
        for (int i = 0; i < 4; i++) t_onsurf(&M, 700 * i + 3, 0.2, 0.5, P3 + 3 * i);
        const double w3[4] = {1, 1, 0, 1};
        T = mk_sim_identity();
        const int r3 = mk_icp(&B, P3, w3, 4, &o, &T, &rp);
        const double w2[4] = {1, 0, 0, 1};
        T = mk_sim_identity();
        const int r4 = mk_icp(&B, P3, w2, 4, &o, &T, &rp);
        CHECK(r3 == 0 && r4 == MK_ICP_FEW, "three pairs of weight above 0 fit (%d); two do not (%d)", r3, r4);
    }
    /* edges: units and weights at the ends of the range, a guess of extreme length, a free turn kept */
    {
        mk_icp_opts op = o;
        op.flags = MK_ICP_PLANE, op.maxit = 50;
        mk_sim T0 = mk_sim_identity();
        mk_icp_report r0;
        mk_icp(&B, P, NULL, NP, &op, &T0, &r0);
        int same = 1;
        for (int e = -40; e <= 40; e += 80) {
            double *Vs = malloc(sizeof(double) * 3 * (size_t)M.nv);
            static double Ps[3 * NP];
            for (int v = 0; v < 3 * M.nv; v++) Vs[v] = ldexp(M.V[v], e);
            for (int i = 0; i < 3 * NP; i++) Ps[i] = ldexp(P[i], e);
            mk_bvh Bs;
            mk_bvh_build(&Bs, Vs, M.T, M.nt);
            mk_sim Ts = mk_sim_identity();
            mk_icp_report rs;
            mk_icp(&Bs, Ps, NULL, NP, &op, &Ts, &rs);
            same &= !memcmp(&Ts.r, &T0.r, sizeof Ts.r) && ldexp(Ts.t.x, -e) == T0.t.x && rs.iters == r0.iters;
            mk_bvh_free(&Bs), free(Vs);
        }
        CHECK(same, "point to plane with every coordinate times 2^-40 and 2^40: the same turn bit for bit, t scaled exactly, %d fits", r0.iters);
        for (int i = 0; i < NP; i++) wp[i] = 0x1p1000;
        mk_sim Tw = mk_sim_identity();
        mk_icp_report rw;
        mk_icp(&B, P, wp, NP, &op, &Tw, &rw);
        for (int i = 0; i < NP; i++) wp[i] = 1e-315;
        mk_sim Tv = mk_sim_identity();
        mk_icp_report rv;
        mk_icp(&B, P, wp, NP, &op, &Tv, &rv);
        CHECK(!memcmp(&Tw, &T0, sizeof Tw) && !memcmp(&rw, &r0, sizeof rw) && t_rerr(&Tv, Rm) < 1e-14 && fabs(rv.rms0 / r0.rms0 - 1) < 1e-14,
              "point to plane, weights 2^1000 all: the bytes of weights 1; 1e-315 (subnormal) all: R within %.1e, rms0 %.1e relative", t_rerr(&Tv, Rm), fabs(rv.rms0 / r0.rms0 - 1));
        mk_sim g1 = {{1e-170, 0, 0, 0}, {0, 0, 0}, 1}, g2 = {{1e170, 0, 0, 0}, {0, 0, 0}, 1};
        mk_icp_report r1, r2;
        const int a1 = mk_icp(&B, P, NULL, NP, &op, &g1, &r1), a2 = mk_icp(&B, P, NULL, NP, &op, &g2, &r2);
        CHECK(a1 == 0 && a2 == 0 && !memcmp(&g1, &T0, sizeof g1) && !memcmp(&g2, &T0, sizeof g2), "guesses (1e-170, 0, 0, 0) and (1e170, 0, 0, 0): the identity's bytes");
        /* a source on a line, on a target cloud of the same line: the guess's turn about the line is kept */
        static double Vl[3 * 50], Pl[3 * 50];
        static int Tl[3 * 50];
        for (int i = 0; i < 50; i++) Vl[3 * i] = Pl[3 * i] = i, Vl[3 * i + 1] = Vl[3 * i + 2] = Pl[3 * i + 1] = Pl[3 * i + 2] = 0, Tl[3 * i] = Tl[3 * i + 1] = Tl[3 * i + 2] = i;
        mk_bvh Bl;
        mk_bvh_build(&Bl, Vl, Tl, 50);
        const mk_sim gl = {mk_q_axis_angle((mk_v3){1, 0, 0}, 1), {0, 0, 0}, 1};
        mk_sim Tl2 = gl;
        mk_icp_report rl;
        const int a3 = mk_icp(&Bl, Pl, NULL, 50, &o, &Tl2, &rl);
        CHECK(a3 == 0 && fabs(mk_q_dot(Tl2.r, gl.r)) > 1 - 1e-15 && rl.rms < 1e-12, "a source on a line, a guess turned 1 rad about it: the turn kept (|q.g| 1 - %.1e), rms %.1e", 1 - fabs(mk_q_dot(Tl2.r, gl.r)), rl.rms);
        mk_bvh_free(&Bl);
    }
    /* refusals */
    {
        const mk_sim keep = {{1, 0, 0, 0}, {1, 2, 3}, 1};
        int bad = 0, cnt = 0;
        mk_bvh E = {0};
#define T_IREFUSE(call) do { T = keep; bad += (call) != -1 || memcmp(&T, &keep, sizeof T); cnt++; } while (0)
        T_IREFUSE(mk_icp(NULL, P, NULL, NP, &o, &T, &rp));
        T_IREFUSE(mk_icp(&E, P, NULL, NP, &o, &T, &rp));
        T_IREFUSE(mk_icp(&B, NULL, NULL, NP, &o, &T, &rp));
        T_IREFUSE(mk_icp(&B, P, NULL, 0, &o, &T, &rp));
        bad += mk_icp(&B, P, NULL, NP, &o, NULL, &rp) != -1, cnt++;
        mk_icp_opts ob = o;
        ob.maxit = 0;
        T_IREFUSE(mk_icp(&B, P, NULL, NP, &ob, &T, &rp));
        ob = o, ob.rtol = NAN;
        T_IREFUSE(mk_icp(&B, P, NULL, NP, &ob, &T, &rp));
        ob = o, ob.rtol = -1;
        T_IREFUSE(mk_icp(&B, P, NULL, NP, &ob, &T, &rp));
        ob = o, ob.trim = 1;
        T_IREFUSE(mk_icp(&B, P, NULL, NP, &ob, &T, &rp));
        ob = o, ob.trim = -0.1;
        T_IREFUSE(mk_icp(&B, P, NULL, NP, &ob, &T, &rp));
        ob = o, ob.maxd = 0;
        T_IREFUSE(mk_icp(&B, P, NULL, NP, &ob, &T, &rp));
        ob = o, ob.maxd = NAN;
        T_IREFUSE(mk_icp(&B, P, NULL, NP, &ob, &T, &rp));
        ob = o, ob.flags = 4;
        T_IREFUSE(mk_icp(&B, P, NULL, NP, &ob, &T, &rp));
        ob = o, ob.flags = MK_ICP_PLANE | MK_REG_SCALE;
        T_IREFUSE(mk_icp(&B, P, NULL, NP, &ob, &T, &rp));
        mk_sim bt = keep;
        bt.s = 0;
        bad += mk_icp(&B, P, NULL, NP, &o, &bt, &rp) != -1, cnt++;
        bt = keep, bt.t.y = NAN;
        bad += mk_icp(&B, P, NULL, NP, &o, &bt, &rp) != -1, cnt++;
        bt = keep, bt.r = (mk_quat){0, 0, 0, 0};
        bad += mk_icp(&B, P, NULL, NP, &o, &bt, &rp) != -1, cnt++;
        static double Pn[3 * 10];
        memcpy(Pn, P, sizeof Pn);
        Pn[13] = NAN;
        T_IREFUSE(mk_icp(&B, Pn, NULL, 10, &o, &T, &rp));
        double wn[10] = {1, 1, 1, 1, -1, 1, 1, 1, 1, 1};
        T_IREFUSE(mk_icp(&B, P, wn, 10, &o, &T, &rp));
        wn[4] = INFINITY;
        T_IREFUSE(mk_icp(&B, P, wn, 10, &o, &T, &rp));
        CHECK(!bad, "mk_icp refuses %d bad calls with -1, T untouched (no tree, an empty one, no points, n 0, no T, maxit 0, rtol NaN and -1, trim 1 and -0.1, maxd 0 and NaN, unknown flag, plane with scale, guesses of scale 0, NaN t, zero turn, a NaN point, weights -1 and infinite)", cnt);
    }
#ifdef _OPENMP
    /* the same bytes at 1, 2 and 12 threads */
    {
        const int t0 = omp_get_max_threads(), th[3] = {1, 2, 12};
        mk_sim Ts[3];
        mk_icp_report rs[3];
        mk_icp_opts ox = o;
        ox.trim = 0.1, ox.maxit = 40;
        for (int q = 0; q < 3; q++) {
            omp_set_num_threads(th[q]);
            Ts[q] = mk_sim_identity();
            mk_icp(&B, P, NULL, NP, &ox, &Ts[q], &rs[q]);
        }
        omp_set_num_threads(t0);
        CHECK(!memcmp(&Ts[0], &Ts[1], sizeof Ts[0]) && !memcmp(&Ts[0], &Ts[2], sizeof Ts[0]) && !memcmp(&rs[0], &rs[1], sizeof rs[0]) && !memcmp(&rs[0], &rs[2], sizeof rs[0]),
              "mk_icp with -fopenmp: the same bytes at 1, 2 and 12 threads (%d fits)", rs[0].iters);
    }
#endif
    mk_bvh_free(&B), mk_bvh_free(&Bc), tm_free(&M), free(Vc), free(Tc);
    range_rows();
    return wrong;
}
