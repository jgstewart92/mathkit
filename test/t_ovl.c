/* mk_overlap_volume: two unit spheres' lens against its analytic volume, pi (4R + d)(2R - d)^2 / 12; a sphere's own
   volume against the mesh's signed volume; two boxes whose faces lie on the line lattice, where the count is exact
   (0.28125); the three line axes; disjoint and nested pairs; an open mesh's odd lines; the refusals. */
#include "../include/mk_ovl.h"
#include "t.h"
#include "tmesh.h"

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <string.h>
static void range_rows(void)
{
    const int T[36] = {0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7};
    double V[24];
    const int xy[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    for (int i = 0; i < 8; i++) for (int k = 0; k < 3; k++) V[3 * i + k] = (k < 2 ? 0x1p53 : 0) + 10 * xy[i][k];
    mk_ovl_report r;
    const int rc = mk_overlap_volume(V, 8, T, 12, V, 8, T, 12, 1, 2, MK_OVL_ALL, &r);
    CHECK(rc == 0 && r.both == 1000 && r.vol_a == 1000 && r.vol_b == 1000, "a box 10 wide at x = y = 2^53 with itself, h 1: %d, shared %.17g (1000), each %.17g", rc, r.both, r.vol_a);
    {
        double A[24], B[24];
        for (int i = 0; i < 8; i++) for (int k = 0; k < 3; k++) {
            A[3 * i + k] = (k < 2 ? 0x1p55 : 0) + 16 * xy[i][k];
            B[3 * i + k] = A[3 * i + k] + (k == 0 ? 8 : 0);
        }
        mk_ovl_report common, all;
        const int cr = mk_overlap_volume(A, 8, T, 12, B, 8, T, 12, 3, 2, 0, &common);
        const int ar = mk_overlap_volume(A, 8, T, 12, B, 8, T, 12, 3, 2, MK_OVL_ALL, &all);
        CHECK(cr == 0 && ar == 0 && common.both == all.both && common.both == 2160,
              "two 16-wide boxes offset 8 at x = y = 2^55, h 3: common %.17g and ALL %.17g share one lattice (2160)", common.both, all.both);
    }
    int failures = 0;
    const int tris[6] = {0, 1, 2, 1, 0, 3};
    for (int k = 0; k < 1000; k++) {
        double v[12] = {0, 0, 1, 2, 2, 2, 2, -1, 0, -1, 2, 0};
        const double u = 4 * t_rand(), w = 4 * t_rand();
        v[8] = u, v[11] = w;
        mk_bvh B;
        if (mk_bvh_build(&B, v, tris, 2)) { failures++; continue; }
        const double o[3] = {1, 1, 0};
        double hits[4];
        const int n = mk_ovl_hits_(&B, o, 2, 4, hits, 4);
        if (n != 1 || hits[0] != 1.5) failures++;
        mk_bvh_free(&B);
    }
    CHECK(failures == 0, "a line through the shared edge of two triangles, 1000 random bends: one crossing, at 1.5, every time (%d otherwise)", failures);
}
int main(void)
{
    const double R = 1, d = 1.2, h = 0.02, c0[3] = {0, 0, 0}, c1[3] = {d, 0, 0}, c2[3] = {5, 0, 0}, c3[3] = {0.1, 0.05, 0};
    tm_mesh A = {0}, B = {0}, D = {0}, S = {0};
    tm_sphere(&A, R, c0, 5), tm_sphere(&B, R, c1, 5), tm_sphere(&D, R, c2, 5), tm_sphere(&S, 0.4, c3, 4);
    mk_ovl_report r, r1, r2, ra;
    const double lens = T_PI * (4 * R + d) * (2 * R - d) * (2 * R - d) / 12, va = tm_volume(A.V, A.T, A.nt);
    int e = mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, B.nt, h, 2, 0, &r);
    CHECK(e == 0 && fabs(r.both / lens - 1) < 2e-3 && r.odd == 0, "two unit spheres 1.2 apart: lens %.5f against %.5f analytic (%.3f %%), %ld lines, %ld odd", r.both, lens,
          100 * (r.both / lens - 1), r.cols, r.odd);
    e = mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, B.nt, h, 2, MK_OVL_ALL, &ra);
    CHECK(e == 0 && fabs(ra.vol_a / va - 1) < 2e-3 && ra.both == r.both, "the sphere's own volume by columns %.5f against its mesh %.5f; the lens the same over both boxes", ra.vol_a, va);
    const double vb = tm_volume(B.V, B.T, B.nt);
    CHECK(e == 0 && fabs(ra.vol_a / va - 1) < 5e-4 && fabs(ra.vol_b / vb - 1) < 5e-4 && r.vol_a < 0.5 * va && r.vol_b < 0.5 * vb,
          "whole volumes with MK_OVL_ALL, h R / 50: A %.5f and B %.5f against their meshes' %.5f and %.5f (%+.4f %%, %+.4f %%, within 0.05 %%); without it, B's lines in the common box only: %.3f and %.3f of them",
          ra.vol_a, ra.vol_b, va, vb, 100 * (ra.vol_a / va - 1), 100 * (ra.vol_b / vb - 1), r.vol_a / va, r.vol_b / vb);
    CHECK(fabs(ra.only_a + ra.both - ra.vol_a) <= 1e-12 * ra.vol_a && fabs(ra.only_b + ra.both - ra.vol_b) <= 1e-12 * ra.vol_b && fabs(ra.only_a - ra.only_b) < 1e-3 * ra.only_a,
          "only_a + both = vol_a, only_b + both = vol_b; the pair symmetric (only_a %.5f, only_b %.5f)", ra.only_a, ra.only_b);
    mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, B.nt, h, 0, 0, &r1), mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, B.nt, h, 1, 0, &r2);
    CHECK(fabs(r1.both / lens - 1) < 2e-3 && fabs(r2.both / lens - 1) < 2e-3, "along x and along y: %.5f, %.5f", r1.both, r2.both);
    e = mk_overlap_volume(A.V, A.nv, A.T, A.nt, D.V, D.nv, D.T, D.nt, h, 2, 0, &r);
    CHECK(e == 0 && r.both == 0 && r.cols == 0, "disjoint spheres: 0, no lines (%g, %ld)", r.both, r.cols);
    e = mk_overlap_volume(A.V, A.nv, A.T, A.nt, S.V, S.nv, S.T, S.nt, h, 2, 0, &r);
    const double vs = tm_volume(S.V, S.T, S.nt);
    CHECK(e == 0 && fabs(r.both / vs - 1) < 5e-3, "a sphere inside another: %.5f, its volume %.5f", r.both, vs);
    { /* boxes with faces on multiples of h: every line misses every edge, so the overlap 0.5 x 0.75 x 0.75 is exact */
        tm_mesh P = {0}, Q = {0};
        const double lo0[3] = {0, 0, 0}, s0[3] = {1, 1, 1}, lo1[3] = {0.5, 0.25, 0.25}, s1[3] = {1, 1, 1};
        tm_box(&P, lo0, s0, 4), tm_box(&Q, lo1, s1, 4);
        e = mk_overlap_volume(P.V, P.nv, P.T, P.nt, Q.V, Q.nv, Q.T, Q.nt, 0.01, 2, MK_OVL_ALL, &r);
        CHECK(e == 0 && fabs(r.both - 0.28125) < 1e-9 && fabs(r.vol_a - 1) < 1e-9 && r.odd == 0, "two unit boxes 0.5, 0.25, 0.25 apart: %.12f (0.28125), each %.12f, %ld odd", r.both,
              r.vol_a, r.odd);
        tm_free(&P), tm_free(&Q);
    }
    { /* an open mesh (a face less): its lines through the hole are left out and counted */
        tm_mesh O = {0};
        tm_sphere(&O, R, c1, 5);
        for (int t = 0; t < O.nt; t++) { /* cut out the faces whose centre is within 0.08 of (0.4, 0, 0.6), inside A */
            double g[3];
            for (int k = 0; k < 3; k++) g[k] = (O.V[3 * O.T[3 * t] + k] + O.V[3 * O.T[3 * t + 1] + k] + O.V[3 * O.T[3 * t + 2] + k]) / 3;
            if ((g[0] - 0.4) * (g[0] - 0.4) + g[1] * g[1] + (g[2] - 0.6) * (g[2] - 0.6) < 0.0064) memcpy(O.T + 3 * t, O.T + 3 * (O.nt - 1), 3 * sizeof *O.T), O.nt--, t--;
        }
        e = mk_overlap_volume(A.V, A.nv, A.T, A.nt, O.V, O.nv, O.T, O.nt, h, 2, 0, &r);
        CHECK(e == 0 && r.odd > 0 && fabs(r.both / lens - 1) < 0.03, "one sphere with a hole 0.16 across inside the other: %ld odd lines left out and counted, the lens %.5f (%.2f %%)", r.odd, r.both, 100 * (r.both / lens - 1));
        tm_free(&O);
    }
    {
        int k = 0, n = 0;
        double bad[9] = {0, 0, 0, 1, 0, 0, 0, NAN, 0};
        const int T1[3] = {0, 1, 2}, Tb[3] = {0, 1, 3};
#define REF(call) (k++, n += (call) == -1 && r.both == 0)
        REF(mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, B.nt, 0, 2, 0, &r));
        REF(mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, B.nt, NAN, 2, 0, &r));
        REF(mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, B.nt, INFINITY, 2, 0, &r));
        REF(mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, B.nt, h, 3, 0, &r));
        REF(mk_overlap_volume(A.V, A.nv, A.T, A.nt, bad, 3, T1, 1, h, 2, 0, &r));
        REF(mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, 3, Tb, 1, h, 2, 0, &r));
        REF(mk_overlap_volume(A.V, 0, A.T, A.nt, B.V, B.nv, B.T, B.nt, h, 2, 0, &r));
        REF(mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, 0, h, 2, 0, &r));
        REF(mk_overlap_volume(A.V, A.nv, A.T, A.nt, B.V, B.nv, B.T, B.nt, 1e-12, 2, 0, &r));
#undef REF
        CHECK(n == k, "refusals: %d of %d (h 0, NaN, inf, axis 3, a NaN vertex, an index out of range, no vertices, no faces, 2^40 lines)", n, k);
    }
    tm_free(&A), tm_free(&B), tm_free(&D), tm_free(&S);
    range_rows();
    return wrong;
}
