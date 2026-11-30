/* mk_wind against the exact sum (mk_winding_number, and the solid angle of a square from its formula), on closed
   surfaces of known winding number (a sphere either way round, a torus, a box, two overlapping spheres), an open one and
   a random soup: the exact mode to rounding, the expansions' error within the stated bound at every point and the
   bound's scale, their rate of convergence, each node's radius, the inside test against the exact sum's decision on a
   hole's half level, the batches and the batch of first hits against the single calls, scaled meshes bit for bit,
   degenerate and far inputs, a zero-area triangle on a line through a cube, tiny meshes (taken scaled: to 2^-1060
   across) and a tiny part beside an ordinary one, every refusal, and a triangle past about 1e76 across (its moments
   past DBL_MAX only with the kernel's factors) refused or finite. Tolerances are MADE UP at two to three times what the
   test measured. Random draws one a statement (t.h), so every compiler builds the same meshes. */
#include "../include/mk_wind.h"
#include "t.h"
#include "tmesh.h"
#include <float.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* the mesh's triangles whose centroid is not above zc (an open sphere when zc cuts it) */
static void t_cut_above(tm_mesh *m, double zc)
{
    int k = 0;
    for (int t = 0; t < m->nt; t++) {
        const double z = (m->V[3 * m->T[3 * t] + 2] + m->V[3 * m->T[3 * t + 1] + 2] + m->V[3 * m->T[3 * t + 2] + 2]) / 3;
        if (z <= zc) memmove(m->T + 3 * k, m->T + 3 * t, sizeof(int) * 3), k++;
    }
    m->nt = k;
}
/* the root expansion's worst error over 200 directions at distance f r */
static double t_root_err(const mk_wind *W, const tm_mesh *m, double f)
{
    const double *o = W->c;
    double emax = 0;
    for (int i = 0; i < 200; i++) {
        const double d0 = t_rand(), d1 = t_rand(), d2 = t_rand();
        double d[3] = {d0, d1, d2}, p[3];
        const double l = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        for (int k = 0; k < 3; k++) p[k] = o[k] + f * o[3] * d[k] / l;
        const double x = o[0] - p[0], y = o[1] - p[1], z = o[2] - p[2];
        const double far = mk_wind_far_(o, x, y, z, x * x + y * y + z * z, NULL) / (4 * T_PI);
        emax = fmax(emax, fabs(far - mk_winding_number(m->V, m->T, m->nt, p)));
    }
    return emax;
}
/* over np points P: the largest |w - exact| at beta, the largest error over its bound (0 when every bound holds), the
   largest bound */
static void t_errs(const mk_wind *W, const tm_mesh *m, const double *P, int np, double beta, double *emax, double *over, double *bmax)
{
    *emax = *over = *bmax = 0;
    for (int i = 0; i < np; i++) {
        double e;
        const double w = mk_wind_at(W, P + 3 * i, beta, &e), x = mk_winding_number(m->V, m->T, m->nt, P + 3 * i), d = fabs(w - x);
        *emax = fmax(*emax, d), *bmax = fmax(*bmax, e);
        if (d > e + 1e-13) *over = fmax(*over, d - e);
    }
}
int main(void)
{
    tm_mesh S = {0}, Si = {0}, Tor = {0}, Bx = {0}, Two = {0}, Op = {0}, Soup = {0};
    tm_sphere(&S, 1.0, (double[3]){0, 0, 0}, 4); /* 5120 faces */
    tm_sphere(&Si, 1.0, (double[3]){0, 0, 0}, 3);
    for (int t = 0; t < Si.nt; t++) { const int a = Si.T[3 * t]; Si.T[3 * t] = Si.T[3 * t + 1], Si.T[3 * t + 1] = a; } /* inward */
    tm_torus(&Tor, 1.0, 0.35, 64, 24);
    tm_box(&Bx, (double[3]){-0.7, -0.4, -0.3}, (double[3]){1.4, 0.8, 0.6}, 6);
    tm_sphere(&Two, 0.8, (double[3]){-0.4, 0, 0}, 3), tm_sphere(&Two, 0.8, (double[3]){0.4, 0.05, 0}, 3);
    tm_sphere(&Op, 1.0, (double[3]){0, 0, 0}, 4), t_cut_above(&Op, 0.8);
    for (int t = 0; t < 600; t++) { /* triangles of random size and place in a cube */
        const double c0 = t_rand(), c1 = t_rand(), c2 = t_rand(), s = 0.05 + 0.3 * fabs(t_rand());
        int v[3];
        for (int j = 0; j < 3; j++) {
            const double dx = t_rand(), dy = t_rand(), dz = t_rand();
            v[j] = tm_vert(&Soup, c0 + s * dx, c1 + s * dy, c2 + s * dz);
        }
        tm_tri(&Soup, v[0], v[1], v[2]);
    }
    tm_mesh *Ms[7] = {&S, &Si, &Tor, &Bx, &Two, &Op, &Soup};
    const char *name[7] = {"sphere", "inward sphere", "torus", "box", "two spheres", "open sphere", "soup"};
    mk_bvh Bs[7];
    mk_wind Ws[7];
    int bres = 0;
    for (int i = 0; i < 7; i++) bres |= mk_bvh_build(&Bs[i], Ms[i]->V, Ms[i]->T, Ms[i]->nt) | mk_wind_build(&Ws[i], &Bs[i]);
    CHECK(bres == 0, "the trees and their moments build for 7 meshes (%d to %d faces)", Soup.nt, S.nt);

    /* points: 1500 in a box round each mesh */
    enum { NP = 1500 };
    static double P[7][3 * NP];
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 3 * NP; j++) P[i][j] = 1.6 * t_rand();

    { /* the exact modes: beta 1e300 walks the tree with every node near, so every leaf adds its solid angles (the same
         terms as mk_winding_number, in the tree's order); beta INFINITY is mk_winding_number itself */
        double dmax = 0;
        int same = 1;
        for (int i = 0; i < 7; i++)
            for (int j = 0; j < 300; j++) {
                const double *p = P[i] + 3 * j, x = mk_winding_number(Ms[i]->V, Ms[i]->T, Ms[i]->nt, p), wi = mk_wind_at(&Ws[i], p, INFINITY, NULL);
                dmax = fmax(dmax, fabs(mk_wind_at(&Ws[i], p, 1e300, NULL) - x)), same &= !memcmp(&wi, &x, sizeof x);
            }
        CHECK(dmax <= 1e-13 && same, "the exact sum: the tree's leaves alone (beta 1e300) within %.2g of mk_winding_number at 2100 points of 7 meshes, beta INFINITY its bits", dmax);
    }
    { /* a square of side 2a at height h on its axis subtends 4 asin(a^2 / (a^2 + h^2)); wound with its normal up, it
         winds negative above (its normal faces the point), positive below */
        tm_mesh Q = {0};
        const double a = 0.75;
        tm_vert(&Q, -a, -a, 0), tm_vert(&Q, a, -a, 0), tm_vert(&Q, a, a, 0), tm_vert(&Q, -a, a, 0);
        tm_tri(&Q, 0, 1, 2), tm_tri(&Q, 0, 2, 3);
        mk_bvh B;
        mk_wind W;
        mk_bvh_build(&B, Q.V, Q.T, Q.nt), mk_wind_build(&W, &B);
        double dmax = 0, fmaxe = 0;
        for (double h = 0.01; h < 200; h *= 1.7) {
            const double ex = 4 * asin(a * a / (a * a + h * h)) / (4 * T_PI);
            dmax = fmax(dmax, fabs(mk_wind_at(&W, (double[3]){0, 0, h}, INFINITY, NULL) + ex) / ex);
            dmax = fmax(dmax, fabs(mk_wind_at(&W, (double[3]){0, 0, -h}, INFINITY, NULL) - ex) / ex);
            if (h > 4) fmaxe = fmax(fmaxe, fabs(mk_wind_at(&W, (double[3]){0, 0, -h}, 2, NULL) - ex) / ex);
        }
        CHECK(dmax <= 3e-14 && fmaxe <= 1e-3, "a square's solid angle on its axis from h 0.01 to 200: exact within %.2g relative, beta 2 past 4 sides within %.2g", dmax, fmaxe);
        mk_bvh_free(&B), mk_wind_free(&W), tm_free(&Q);
    }
    { /* closed surfaces: 1, -1, 1 in the tube, 1 in the box, 2 in the lens of the two spheres, 0 outside, at points
         0.02 or more from every surface */
        int bad = 0, n = 0;
        double emax = 0;
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < NP; j++) {
                const double *p = P[i] + 3 * j;
                double want, dist;
                if (i <= 1) { const double r = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]); want = r < 1 ? (i ? -1 : 1) : 0, dist = fabs(r - 1); }
                else if (i == 2) { const double q = sqrt(p[0] * p[0] + p[1] * p[1]) - 1, r = sqrt(q * q + p[2] * p[2]); want = r < 0.35, dist = fabs(r - 0.35); }
                else if (i == 3) {
                    const double lo[3] = {-0.7, -0.4, -0.3}, hi[3] = {0.7, 0.4, 0.3};
                    int in = 1;
                    dist = INFINITY;
                    for (int k = 0; k < 3; k++) in &= p[k] > lo[k] && p[k] < hi[k], dist = fmin(dist, fmin(fabs(p[k] - lo[k]), fabs(p[k] - hi[k])));
                    want = in;
                } else {
                    const double r1 = sqrt((p[0] + 0.4) * (p[0] + 0.4) + p[1] * p[1] + p[2] * p[2]), r2 = sqrt((p[0] - 0.4) * (p[0] - 0.4) + (p[1] - 0.05) * (p[1] - 0.05) + p[2] * p[2]);
                    want = (r1 < 0.8) + (r2 < 0.8), dist = fmin(fabs(r1 - 0.8), fabs(r2 - 0.8));
                }
                if (dist < 0.02) continue; /* the facets lie within 0.003 of the analytic surfaces */
                const double w = mk_wind_at(&Ws[i], p, 2, NULL);
                emax = fmax(emax, fabs(w - want)), bad += fabs(w - want) > 1e-2, n++;
            }
        CHECK(bad == 0 && n > 6000, "closed surfaces at beta 2: within 1e-2 of 1, -1, 2 and 0 at %d of %d points (largest error %.2g)", n - bad, n, emax);
    }
    { /* the expansions' error never above the bound: every mesh at beta 1, 1.5, 2, 4 and 8 */
        double over = 0, emax2 = 0, bmax8 = 0, emax8 = 0;
        for (int i = 0; i < 7; i++) {
            const double betas[5] = {1, 1.5, 2, 4, 8};
            for (int b = 0; b < 5; b++) {
                double em, ov, bm;
                t_errs(&Ws[i], Ms[i], P[i], 300, betas[b], &em, &ov, &bm);
                over = fmax(over, ov);
                if (b == 2) emax2 = fmax(emax2, em);
                if (b == 4) bmax8 = fmax(bmax8, bm), emax8 = fmax(emax8, em);
            }
        }
        CHECK(over == 0 && emax2 <= 1e-2 && emax8 <= 2e-5 && bmax8 <= 0.015, "the bound holds at 10,500 points of 7 meshes at 5 betas (largest error %.2g at beta 2 and %.2g at 8, largest bound at 8 %.2g; above the bound by %.2g)", emax2, emax8, bmax8, over);
    }
    { /* the bound's scale: every coordinate times 2^-30 and 2^30 gives the same w and bound, bit for bit, and the bound
         holds there */
        int same = 1;
        double over = 0;
        for (int sc = -30; sc <= 30; sc += 60) {
            tm_mesh M = {0};
            M.nv = Op.nv, M.nt = Op.nt, M.V = malloc(sizeof(double) * 3 * (size_t)Op.nv), M.T = Op.T;
            for (int j = 0; j < 3 * Op.nv; j++) M.V[j] = ldexp(Op.V[j], sc);
            mk_bvh B;
            mk_wind W;
            mk_bvh_build(&B, M.V, M.T, M.nt), mk_wind_build(&W, &B);
            for (int j = 0; j < 300; j++) {
                double q[3], e0, e1;
                for (int k = 0; k < 3; k++) q[k] = ldexp(P[5][3 * j + k], sc);
                const double w0 = mk_wind_at(&Ws[5], P[5] + 3 * j, 2, &e0), w1 = mk_wind_at(&W, q, 2, &e1), x = mk_winding_number(M.V, M.T, M.nt, q);
                same &= w0 == w1 && e0 == e1;
                if (fabs(w1 - x) > e1 + 1e-13) over = fmax(over, fabs(w1 - x) - e1);
            }
            mk_bvh_free(&B), mk_wind_free(&W), free(M.V);
        }
        CHECK(same && over == 0, "the open sphere times 2^-30 and 2^30: w and its bound the same bits at 300 points each, the bound holding (over by %.2g)", over);
    }
    { /* the rate: one node's expansion against the exact sum at 4, 8, 16, 32 radii falls 32 times a doubling (second
         order), on a cap of the sphere and on one large triangle; a closed surface's expansion is 0 */
        tm_mesh cap = {0}, one = {0};
        tm_sphere(&cap, 1.0, (double[3]){0, 0, 0}, 3);
        for (int t = 0; t < cap.nt; t++) { /* flip: keep the triangles above z 0.5 */
            const double z = (cap.V[3 * cap.T[3 * t] + 2] + cap.V[3 * cap.T[3 * t + 1] + 2] + cap.V[3 * cap.T[3 * t + 2] + 2]) / 3;
            if (z < 0.5) cap.T[3 * t] = cap.T[3 * t + 1] = cap.T[3 * t + 2] = -1;
        }
        int k = 0;
        for (int t = 0; t < cap.nt; t++)
            if (cap.T[3 * t] >= 0) memmove(cap.T + 3 * k, cap.T + 3 * t, sizeof(int) * 3), k++;
        cap.nt = k;
        tm_vert(&one, 0, 0, 0), tm_vert(&one, 1, 0.2, 0.1), tm_vert(&one, 0.3, 1, -0.2), tm_tri(&one, 0, 1, 2);
        tm_mesh *ms[2] = {&cap, &one};
        double rmin = INFINITY, rmax = 0;
        for (int i = 0; i < 2; i++) {
            mk_bvh B;
            mk_wind W;
            mk_bvh_build(&B, ms[i]->V, ms[i]->T, ms[i]->nt), mk_wind_build(&W, &B);
            double prev = 0;
            for (double f = 4; f <= 32; f *= 2) {
                const double e = t_root_err(&W, ms[i], f);
                if (prev > 0) rmin = fmin(rmin, prev / e), rmax = fmax(rmax, prev / e);
                prev = e;
            }
            mk_bvh_free(&B), mk_wind_free(&W);
        }
        double zmax = 0;
        for (int i = 0; i < 4; i++) zmax = fmax(zmax, t_root_err(&Ws[i], Ms[i], 4));
        CHECK(rmin >= 24 && rmax <= 44 && zmax <= 1e-15, "one node's expansion: its error falls %.1f to %.1f times a doubling of the distance (second order: 32) on a cap and a triangle; the closed meshes' expansions within %.2g of 0", rmin, rmax, zmax);
        tm_free(&cap), tm_free(&one);
    }
    { /* each node's radius holds every vertex of its triangles, and its centroid is its triangles' by area */
        int bad = 0, nodes = 0;
        double cerr = 0;
        for (int i = 0; i < 7; i++) {
            const mk_bvh *B = &Bs[i];
            int *lo = malloc(sizeof(int) * (size_t)B->nnode), *hi = malloc(sizeof(int) * (size_t)B->nnode);
            for (int k = B->nnode - 1; k >= 0; k--) { /* the range of B->tri under each node */
                const mk_bvh_node *nd = &B->node[k];
                if (nd->count) lo[k] = nd->first, hi[k] = nd->first + nd->count;
                else lo[k] = lo[nd->first] < lo[nd->first + 1] ? lo[nd->first] : lo[nd->first + 1], hi[k] = hi[nd->first] > hi[nd->first + 1] ? hi[nd->first] : hi[nd->first + 1];
            }
            for (int k = 0; k < B->nnode; k++) {
                const double *o = Ws[i].c + MK_WIND_NODE * (size_t)k;
                double A = 0, c[3] = {0, 0, 0}, sc = 0;
                for (int j = lo[k]; j < hi[k]; j++) {
                    const int t = B->tri[j];
                    double Nt[3], ct[3], at;
                    mk_wind_tri_mom_(B, t, Ws[i].scale, Nt, ct, &at);
                    A += at;
                    for (int q = 0; q < 3; q++) c[q] += at * ct[q];
                    for (int v = 0; v < 3; v++) {
                        const double *x = Ms[i]->V + 3 * Ms[i]->T[3 * t + v];
                        bad += sqrt((x[0] - o[0]) * (x[0] - o[0]) + (x[1] - o[1]) * (x[1] - o[1]) + (x[2] - o[2]) * (x[2] - o[2])) > o[3] * (1 + 1e-15);
                    }
                }
                for (int q = 0; q < 3; q++) sc = fmax(sc, fabs(c[q] / A - o[q]));
                cerr = fmax(cerr, sc), nodes++;
            }
            free(lo), free(hi);
        }
        CHECK(bad == 0 && cerr <= 1e-14, "every node's radius holds its triangles (%d vertices outside, %d nodes of 7 meshes); its centroid the area-weighted one within %.2g", bad, nodes, cerr);
    }
    { /* the inside test is the exact sum's decision: points on the open sphere's half level (found by bisection on rays
         through the hole) moved 1e-7 either way, and the closed meshes' points */
        tm_mesh *m = &Op;
        int agree = 0, n = 0, fastwrong = 0;
        for (int j = 0; j < 60; j++) {
            const double th = 2 * T_PI * j / 60, d[3] = {0.3 * cos(th), 0.3 * sin(th), 1};
            double a = 0, b = 1.2; /* w(0) = 1 (inside), w(1.2 d) small: the half level between */
            for (int it = 0; it < 50; it++) {
                const double mid = 0.5 * (a + b), p[3] = {mid * d[0], mid * d[1], mid * d[2]};
                if (mk_winding_number(m->V, m->T, m->nt, p) > 0.5) a = mid;
                else b = mid;
            }
            for (int side = -1; side <= 1; side += 2) {
                const double t = 0.5 * (a + b) + side * 1e-7, p[3] = {t * d[0], t * d[1], t * d[2]};
                const int ex = fabs(mk_winding_number(m->V, m->T, m->nt, p)) > 0.5, in = mk_wind_inside(&Ws[5], p);
                agree += in == ex, n++, fastwrong += (fabs(mk_wind_at(&Ws[5], p, MK_WIND_BETA_FIRST, NULL)) > 0.5) != ex;
            }
        }
        int cagree = 0, cn = 0;
        for (int i = 0; i < 7; i++)
            for (int j = 0; j < 200; j++) {
                const double *p = P[i] + 3 * j;
                cagree += mk_wind_inside(&Ws[i], p) == (fabs(mk_winding_number(Ms[i]->V, Ms[i]->T, Ms[i]->nt, p)) > 0.5), cn++;
            }
        CHECK(agree == n && cagree == cn, "mk_wind_inside is the exact sum's decision at %d of %d points 1e-7 off a hole's half level (its first estimate alone: %d wrong) and at %d of %d points of 7 meshes", agree, n, fastwrong, cagree, cn);
    }
    { /* the batches: every answer the single call's, bit for bit, on 1000 points (blocks of 64 and a part) */
        enum { NB = 1000 };
        static double w[NB], e[NB];
        static int in[NB];
        int same = 1;
        for (int i = 0; i < 7; i++) {
            mk_wind_many(&Ws[i], P[i], NB, 2, w, e);
            mk_wind_inside_many(&Ws[i], P[i], NB, in);
            for (int j = 0; j < NB; j++) {
                double ej;
                const double wj = mk_wind_at(&Ws[i], P[i] + 3 * j, 2, &ej);
                same &= !memcmp(&wj, &w[j], sizeof wj) && !memcmp(&ej, &e[j], sizeof ej) && in[j] == mk_wind_inside(&Ws[i], P[i] + 3 * j);
            }
            mk_wind_many(&Ws[i], P[i], NB, 2, w, NULL);
            for (int j = 0; j < NB; j++) same &= w[j] == mk_wind_at(&Ws[i], P[i] + 3 * j, 2, NULL);
        }
        CHECK(same, "mk_wind_many and mk_wind_inside_many: each of 7000 answers (and bounds) the single call's, bit for bit");
    }
    { /* mk_bvh_first_hit_many: each ray's hit, its t and weights the single call's, bit for bit, and a miss's left as
         they were; tri alone the same */
        enum { NR = 1000 };
        static double O[3 * NR], D[3 * NR], t[NR], bary[3 * NR];
        static int tri[NR], tri2[NR];
        int same = 1, hits = 0, n = 0;
        for (int i = 0; i < 7; i++) {
            for (int j = 0; j < 3 * NR; j++) O[j] = P[i][j], D[j] = t_rand(), bary[j] = -1;
            for (int j = 0; j < NR; j++) t[j] = -1, tri[j] = tri2[j] = -2;
            mk_bvh_first_hit_many(&Bs[i], O, D, NR, 0, INFINITY, tri, t, bary);
            mk_bvh_first_hit_many(&Bs[i], O, D, NR, 0, INFINITY, tri2, NULL, NULL);
            for (int j = 0; j < NR; j++) {
                double tt = -1, bb[3] = {-1, -1, -1};
                const int k = mk_bvh_first_hit(&Bs[i], O + 3 * j, D + 3 * j, 0, INFINITY, &tt, bb);
                same &= k == tri[j] && k == tri2[j] && !memcmp(&tt, &t[j], sizeof tt) && !memcmp(bb, bary + 3 * j, sizeof bb);
                hits += k >= 0, n++;
            }
        }
        CHECK(same && hits > 1000 && hits < n, "mk_bvh_first_hit_many: each of %d rays (%d hits) the single call's triangle, t and weights bit for bit, a miss's left untouched", n, hits);
    }
#ifdef _OPENMP
    { /* the same bytes at 1, 2 and 12 threads */
        enum { NB = 1500 };
        static double w[3][NB], e[3][NB], D[3 * NB], th_t[3][NB], th_b[3][3 * NB];
        static int in[3][NB], th_k[3][NB];
        const int t0 = omp_get_max_threads(), th[3] = {1, 2, 12};
        for (int j = 0; j < 3 * NB; j++) D[j] = t_rand();
        for (int q = 0; q < 3; q++) {
            omp_set_num_threads(th[q]);
            mk_wind_many(&Ws[5], P[5], NB, 2, w[q], e[q]);
            mk_wind_inside_many(&Ws[5], P[5], NB, in[q]);
            mk_bvh_first_hit_many(&Bs[5], P[5], D, NB, 0, INFINITY, th_k[q], th_t[q], th_b[q]);
        }
        omp_set_num_threads(t0);
        CHECK(!memcmp(w[0], w[1], sizeof w[0]) && !memcmp(w[0], w[2], sizeof w[0]) && !memcmp(e[0], e[1], sizeof e[0]) && !memcmp(e[0], e[2], sizeof e[0]) && !memcmp(in[0], in[1], sizeof in[0]) && !memcmp(in[0], in[2], sizeof in[0]) &&
                  !memcmp(th_k[0], th_k[1], sizeof th_k[0]) && !memcmp(th_k[0], th_k[2], sizeof th_k[0]) && !memcmp(th_t[0], th_t[1], sizeof th_t[0]) && !memcmp(th_t[0], th_t[2], sizeof th_t[0]) && !memcmp(th_b[0], th_b[1], sizeof th_b[0]) && !memcmp(th_b[0], th_b[2], sizeof th_b[0]),
              "mk_wind_many, mk_wind_inside_many and mk_bvh_first_hit_many with -fopenmp: the same bytes at 1, 2 and 12 threads (%d points)", NB);
    }
#endif
    { /* degenerate and far: repeated corners and zero-area slivers count 0; a mesh of only such faces gives 0 */
        tm_mesh D = {0};
        tm_sphere(&D, 1.0, (double[3]){0, 0, 0}, 2);
        const int nt0 = D.nt;
        for (int t = 0; t < nt0; t++) tm_tri(&D, D.T[3 * t], D.T[3 * t], D.T[3 * t + 1]); /* each face's two corners again */
        int a = tm_vert(&D, 0.2, 0.1, 0), b = tm_vert(&D, 0.4, 0.2, 0), c = tm_vert(&D, 0.6, 0.3, 0);
        tm_tri(&D, a, b, c); /* three points on a line */
        mk_bvh B, Bz;
        mk_wind W, Wz;
        mk_bvh_build(&B, D.V, D.T, D.nt), mk_wind_build(&W, &B);
        mk_bvh_build(&Bz, D.V, D.T + 3 * nt0, D.nt - nt0), mk_wind_build(&Wz, &Bz);
        double dmax = 0, zmax = 0;
        for (int j = 0; j < 300; j++) {
            const double *p = P[0] + 3 * j;
            dmax = fmax(dmax, fabs(mk_wind_at(&W, p, 2, NULL) - mk_winding_number(D.V, D.T, nt0, p)));
            zmax = fmax(zmax, fabs(mk_wind_at(&Wz, p, 2, NULL)));
        }
        const double far = mk_wind_at(&Ws[0], (double[3]){1e300, -1e300, 1e300}, 2, NULL), far2 = mk_wind_at(&Ws[5], (double[3]){1e160, 0, 0}, 2, NULL);
        CHECK(dmax <= 3e-3 && zmax <= 1e-15 && far == 0 && far2 == 0 && !signbit(far), "zero-area faces: a sphere with %d of them within %.2g of the sphere alone, only them %.2g; points at 1e300 and 1e160 (squares overflow) give %g and %g", D.nt - nt0, dmax, zmax, far, far2);
        mk_bvh_free(&B), mk_wind_free(&W), mk_bvh_free(&Bz), mk_wind_free(&Wz), tm_free(&D);
    }
    static const double ucv[24] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1};
    static const int uct[36] = {0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7}; /* outward */
    { /* a zero-area triangle with distinct corners on a line through an inward cube's inside, (0, 0, 0), (1, 1, 1),
         (3, 3, 3), adds 0: the cube's answers stand at points 1e-9 off the line (its formula there is rounding alone,
         up to half a turn) */
        int same = 1, inok = 1, n = 0;
        double dmax = 0;
        for (int side = 1; side <= 6; side++) {
            tm_mesh M = {0};
            for (int j = 0; j < 8; j++) tm_vert(&M, side * ucv[3 * j], side * ucv[3 * j + 1], side * ucv[3 * j + 2]);
            for (int t = 0; t < 12; t++) tm_tri(&M, uct[3 * t], uct[3 * t + 2], uct[3 * t + 1]);
            const int a = tm_vert(&M, 0, 0, 0), b = tm_vert(&M, 1, 1, 1), c = tm_vert(&M, 3, 3, 3);
            tm_tri(&M, a, b, c);
            mk_bvh B12, B13;
            mk_wind W12, W13;
            mk_bvh_build(&B12, M.V, M.T, 12), mk_wind_build(&W12, &B12), mk_bvh_build(&B13, M.V, M.T, 13), mk_wind_build(&W13, &B13);
            static const double ts[7] = {0.1, 0.5, 0.9, 1.5, 2.5, 3.5, 5.5};
            for (int k = 0; k < 7 && ts[k] < side; k++) {
                const double p[3] = {ts[k] + 1e-9, ts[k], ts[k]}, x12 = mk_winding_number(M.V, M.T, 12, p), x13 = mk_winding_number(M.V, M.T, 13, p);
                const double w12 = mk_wind_at(&W12, p, 2, NULL), w13 = mk_wind_at(&W13, p, 2, NULL), e13 = mk_wind_at(&W13, p, INFINITY, NULL);
                same &= !memcmp(&x13, &x12, sizeof x12) && !memcmp(&e13, &x12, sizeof x12);
                dmax = fmax(dmax, fmax(fabs(w13 - w12), fabs(w13 + 1)));
                inok &= mk_wind_inside(&W13, p) == 1, n++;
            }
            mk_wind_free(&W12), mk_wind_free(&W13), mk_bvh_free(&B12), mk_bvh_free(&B13), tm_free(&M);
        }
        CHECK(same && inok && dmax <= 1e-2, "a zero-area triangle with distinct corners on a line through an inward cube (sides 1 to 6): at %d points 1e-9 off the line the exact sum the cube's bit for bit, beta 2 within %.2g of -1 and of the cube alone, inside at every one", n, dmax);
    }
    { /* tiny meshes are taken scaled: the unit cube either way round and the open sphere times 2^-370, a square 2^-270
         across, give w and its bound at beta 2, the exact sum and the inside test the same bits as unscaled at the
         point unscaled; a cube 2^-1060 across (subnormal corners) is still right, its error within its bound; a point
         1e300 away from a tiny mesh gives 0 */
        int same = 1, wrongin = 0, over = 0, n = 0, tiny_in = 0, tiny_over = 0, tn = 0;
        for (int rev = 0; rev < 2; rev++) {
            tm_mesh M = {0}, Q = {0}, Z = {0};
            for (int j = 0; j < 8; j++) tm_vert(&M, ucv[3 * j], ucv[3 * j + 1], ucv[3 * j + 2]), tm_vert(&Q, ldexp(ucv[3 * j], -370), ldexp(ucv[3 * j + 1], -370), ldexp(ucv[3 * j + 2], -370)),
                tm_vert(&Z, ldexp(ucv[3 * j], -1060), ldexp(ucv[3 * j + 1], -1060), ldexp(ucv[3 * j + 2], -1060));
            for (int t = 0; t < 12; t++) {
                const int i0 = uct[3 * t], i1 = uct[3 * t + 1 + rev], i2 = uct[3 * t + 2 - rev];
                tm_tri(&M, i0, i1, i2), tm_tri(&Q, i0, i1, i2), tm_tri(&Z, i0, i1, i2);
            }
            mk_bvh BM, BQ, BZ;
            mk_wind WM, WQ, WZ;
            mk_bvh_build(&BM, M.V, M.T, 12), mk_wind_build(&WM, &BM), mk_bvh_build(&BQ, Q.V, Q.T, 12), mk_wind_build(&WQ, &BQ), mk_bvh_build(&BZ, Z.V, Z.T, 12), mk_wind_build(&WZ, &BZ);
            for (int x = -2; x < 8; x++)
                for (int y = -2; y < 8; y++)
                    for (int z = -2; z < 8; z++) {
                        const double p[3] = {(x + 0.375) / 6, (y + 0.1875) / 6, (z + 0.625) / 6}, q[3] = {ldexp(p[0], -370), ldexp(p[1], -370), ldexp(p[2], -370)};
                        const double r[3] = {ldexp(p[0], -1060), ldexp(p[1], -1060), ldexp(p[2], -1060)};
                        const int in = x >= 0 && x < 6 && y >= 0 && y < 6 && z >= 0 && z < 6;
                        double e0, e1, ez;
                        const double w0 = mk_wind_at(&WM, p, 2, &e0), w1 = mk_wind_at(&WQ, q, 2, &e1), x0 = mk_wind_at(&WM, p, INFINITY, NULL), x1 = mk_wind_at(&WQ, q, INFINITY, NULL);
                        const int i0 = mk_wind_inside(&WM, p), i1 = mk_wind_inside(&WQ, q);
                        same &= !memcmp(&w0, &w1, sizeof w0) && !memcmp(&e0, &e1, sizeof e0) && !memcmp(&x0, &x1, sizeof x0) && i0 == i1;
                        wrongin += i1 != in, over += fabs(w1 - (rev ? -in : in)) > e1 + 1e-13, n++;
                        const double wz = mk_wind_at(&WZ, r, 2, &ez);
                        tiny_in += mk_wind_inside(&WZ, r) != in, tiny_over += fabs(wz - (rev ? -in : in)) > ez + 1e-13, tn++;
                    }
            const double far[3] = {1e300, -1e300, 0};
            const double exact_far = mk_wind_at(&WQ, far, INFINITY, NULL);
            const double leaf_far = mk_wind_at(&WQ, far, DBL_MAX, NULL);
            CHECK(exact_far == 0 && leaf_far == 0, "tiny cube at a finite far point: exact %.17g, leaf sum %.17g", exact_far, leaf_far);
            double ef = 1;
            const double wf = mk_wind_at(&WQ, (double[3]){1e300, 0, 0}, 2, &ef);
            same &= wf == 0 && ef == 0 && mk_wind_inside(&WQ, (double[3]){1e300, -1e300, 0}) == 0 && WM.scale == 1 && WQ.scale == 0x1p370 && WZ.scale == 0x1p1023;
            mk_wind_free(&WM), mk_wind_free(&WQ), mk_wind_free(&WZ), mk_bvh_free(&BM), mk_bvh_free(&BQ), mk_bvh_free(&BZ), tm_free(&M), tm_free(&Q), tm_free(&Z);
        }
        tm_mesh M = {0};
        M.nv = Op.nv, M.nt = Op.nt, M.V = malloc(sizeof(double) * 3 * (size_t)Op.nv), M.T = Op.T;
        for (int j = 0; j < 3 * Op.nv; j++) M.V[j] = ldexp(Op.V[j], -370);
        mk_bvh B;
        mk_wind W;
        mk_bvh_build(&B, M.V, M.T, M.nt), mk_wind_build(&W, &B);
        for (int j = 0; j < 300; j++) {
            double q[3], e0, e1;
            for (int k = 0; k < 3; k++) q[k] = ldexp(P[5][3 * j + k], -370);
            const double w0 = mk_wind_at(&Ws[5], P[5] + 3 * j, 2, &e0), w1 = mk_wind_at(&W, q, 2, &e1);
            same &= !memcmp(&w0, &w1, sizeof w0) && !memcmp(&e0, &e1, sizeof e0) && mk_wind_inside(&Ws[5], P[5] + 3 * j) == mk_wind_inside(&W, q);
        }
        mk_bvh_free(&B), mk_wind_free(&W), free(M.V);
        double sq_err[2], sq_bnd[2], sq_w[2];
        for (int k = 0; k < 2; k++) { /* a square of side 2^-270 (and 1) at h = 2 sides on the axis over a corner */
            const double a = k ? 0x1p-270 : 1;
            tm_mesh Sq = {0};
            tm_vert(&Sq, 0, 0, 0), tm_vert(&Sq, a, 0, 0), tm_vert(&Sq, a, a, 0), tm_vert(&Sq, 0, a, 0), tm_tri(&Sq, 0, 1, 2), tm_tri(&Sq, 0, 2, 3);
            mk_bvh Bq;
            mk_wind Wq;
            mk_bvh_build(&Bq, Sq.V, Sq.T, 2), mk_wind_build(&Wq, &Bq);
            sq_w[k] = mk_wind_at(&Wq, (double[3]){a / 2, a / 2, 2 * a}, 2, &sq_bnd[k]);
            sq_err[k] = fabs(sq_w[k] + atan(0.25 / (2 * sqrt(4.5))) / T_PI); /* the square's solid angle 4 atan(1 / (8 sqrt 4.5)) from (a/2, a/2, 2a), negative above */
            mk_bvh_free(&Bq), mk_wind_free(&Wq), tm_free(&Sq);
        }
        same &= !memcmp(&sq_w[0], &sq_w[1], sizeof sq_w[0]) && sq_bnd[0] == sq_bnd[1] && sq_err[1] <= sq_bnd[1] && sq_bnd[1] > 0;
        CHECK(same && wrongin == 0 && over == 0 && tiny_in == 0 && tiny_over == 0,
              "tiny meshes taken scaled: a cube both ways round at 2^-370 (%d points) and the open sphere (300) the unscaled mesh's w, bound, exact sum and inside bit for bit, a point 1e300 away 0; a square 2^-270 across the unit one's (error %.3g within its bound %.3g); a cube 2^-1060 across: %d of %d inside wrong, %d over the bound",
              n, sq_err[1], sq_bnd[1], tiny_in, tn, tiny_over);
    }
    { /* a part 2^-300 across beside an ordinary one (a unit cube 3 away), one mesh at scale 1: its nodes are summed
         exactly, never expanded, so the bound holds at every point round it and the inside test is right */
        tm_mesh M = {0};
        for (int j = 0; j < 8; j++) tm_vert(&M, 3 + ucv[3 * j], ucv[3 * j + 1], ucv[3 * j + 2]);
        for (int j = 0; j < 8; j++) tm_vert(&M, ldexp(ucv[3 * j], -300), ldexp(ucv[3 * j + 1], -300), ldexp(ucv[3 * j + 2], -300));
        for (int t = 0; t < 12; t++) tm_tri(&M, uct[3 * t], uct[3 * t + 1], uct[3 * t + 2]), tm_tri(&M, 8 + uct[3 * t], 8 + uct[3 * t + 1], 8 + uct[3 * t + 2]);
        mk_bvh B;
        mk_wind W;
        mk_bvh_build(&B, M.V, M.T, M.nt), mk_wind_build(&W, &B);
        int over = 0, bad = 0, n = 0;
        double emax = 0;
        for (int x = -3; x < 9; x++)
            for (int y = -3; y < 9; y++)
                for (int z = -3; z < 9; z++) {
                    const double p[3] = {ldexp((x + 0.375) / 6, -300), ldexp((y + 0.1875) / 6, -300), ldexp((z + 0.625) / 6, -300)};
                    const int in = x >= 0 && x < 6 && y >= 0 && y < 6 && z >= 0 && z < 6;
                    double e;
                    const double w = mk_wind_at(&W, p, 2, &e);
                    over += fabs(w - in) > e + 1e-13, emax = fmax(emax, fabs(w - in)), bad += mk_wind_inside(&W, p) != in, n++;
                }
        CHECK(over == 0 && bad == 0 && W.scale == 1, "a cube 2^-300 across beside a unit cube (one mesh, not scaled): at %d points round the small one the error (at most %.2g) within the bound, the inside test right at all", n, emax);
        mk_bvh_free(&B), mk_wind_free(&W), tm_free(&M);
    }
    { /* refusals and empty inputs */
        int ok = 1;
        mk_wind W;
        ok &= mk_wind_build(&W, NULL) == -1 && !W.c && !W.B;
        tm_mesh N = {0};
        tm_sphere(&N, 1.0, (double[3]){0, 0, 0}, 1);
        mk_bvh B;
        mk_bvh_build(&B, N.V, N.T, N.nt);
        N.V[4] = NAN;
        ok &= mk_wind_build(&W, &B) == -1 && !W.c && !W.B;
        N.V[4] = 1e120; /* its cubes overflow */
        ok &= mk_wind_build(&W, &B) == -1 && !W.c;
        N.V[4] = INFINITY;
        ok &= mk_wind_build(&W, &B) == -1 && !W.c;
        ok &= mk_wind_at(&W, (double[3]){0, 0, 0}, 2, NULL) == 0 && mk_wind_inside(&W, (double[3]){0, 0, 0}) == 0; /* empty: no mesh */
        mk_bvh_free(&B);
        mk_bvh E;
        mk_bvh_build(&E, N.V, N.T, 0);
        double e = 1;
        ok &= mk_wind_build(&W, &E) == 0 && mk_wind_at(&W, (double[3]){0, 0, 0}, 2, &e) == 0 && e == 0;
        mk_wind_free(&W), mk_bvh_free(&E), tm_free(&N);
        const double bad[4] = {0.5, 0.999999, -1, NAN};
        for (int i = 0; i < 4; i++) {
            e = 0;
            ok &= isnan(mk_wind_at(&Ws[0], (double[3]){0.1, 0, 0}, bad[i], &e)) && isnan(e);
        }
        ok &= mk_wind_at(&Ws[0], (double[3]){0.1, 0, 0}, 1, NULL) > 0.99; /* beta 1 is taken */
        mk_bvh_free(&Bs[6]), mk_wind_free(&Ws[6]); /* freed: no mesh */
        ok &= !Ws[6].c && mk_wind_at(&Ws[6], (double[3]){0, 0, 0}, 2, NULL) == 0 && mk_wind_inside(&Ws[6], (double[3]){0, 0, 0}) == 0;
        CHECK(ok, "refusals: no tree, a NaN, a 1e120 and an infinite coordinate (W empty, read as no mesh), beta 0.5, 0.999999, -1 and NaN (NaN); an empty tree and a freed W give 0");
    }
    { /* past about 1e76 across: one triangle with corners on a quarter grid times 2^256 (2.5e77 across), whose second
         moments pass DBL_MAX only times the kernel's factors: refused with W empty, or every moment and answer finite and
         the inside test 0 at a far point (w 8.0e-4 there) */
        double V[9] = {0, 0.75, -0.5, -0.5, -0.5, -0.5, 0, -1, 0.75};
        const int T[3] = {0, 1, 2};
        for (int i = 0; i < 9; i++) V[i] = ldexp(V[i], 256);
        const double p[3] = {ldexp(8.0, 256), ldexp(1.0, 256), ldexp(0.5, 256)};
        mk_bvh B;
        mk_wind W;
        mk_bvh_build(&B, V, T, 1);
        const int rc = mk_wind_build(&W, &B);
        int ok = rc == -1 ? !W.c && !W.B : rc == 0;
        if (rc == 0) {
            double e;
            const double w = mk_wind_at(&W, p, 2, &e);
            for (int m = 0; m < MK_WIND_NODE * B.nnode; m++) ok &= isfinite(W.c[m]) != 0;
            ok &= isfinite(w) && isfinite(e) && mk_wind_inside(&W, p) == 0;
        }
        CHECK(ok, "a triangle 2.5e77 across, its moments past DBL_MAX times the kernel's factors: refused (%d), or every moment and answer finite", rc);
        mk_wind_free(&W), mk_bvh_free(&B);
    }
    for (int i = 0; i < 6; i++) mk_bvh_free(&Bs[i]), mk_wind_free(&Ws[i]);
    for (int i = 0; i < 7; i++) tm_free(Ms[i]);
    (void)name;
    return wrong;
}
