/* mk_edt.h: the distance transform against brute force (every source tried at every point) on grids of one, two and three
   dimensions with no source to all sources, its bytes against the same method written out here, the one-line form on its
   own, the labels against the nearest sources, the signed form against a ball's distance, and the refusals. The same
   bytes at any thread count: t_par. The card's bytes (bk_edt3) are compared outside these tests, on the card. */
#include "../include/mk_edt.h"
#include "t.h"
#include <limits.h>
#include <stdint.h>
#include <string.h>

/* the exact least squared distance from (i, j, k) to a source of a (0 a source), -1 with none, and the source (-1 when
   two tie) */
static long long brute(const float *a, int nx, int ny, int nz, int i, int j, int k, long *src)
{
    long long best = -1;
    *src = -1;
    for (int p = 0; p < nx; p++)
        for (int q = 0; q < ny; q++)
            for (int r = 0; r < nz; r++) {
                const long v = ((long)p * ny + q) * nz + r;
                if (a[v] != 0) continue;
                const long long d = (long long)(i - p) * (i - p) + (long long)(j - q) * (j - q) + (long long)(k - r) * (k - r);
                if (best < 0 || d < best) best = d, *src = v;
                else if (d == best) *src = -1;
            }
    return best;
}

/* the method written out once more, line by line along z, y, x: the bytes the header and the card must give */
static void ref1(float *D, long b, long st, int n, float *f, int *v, float *z)
{
    for (int q = 0; q < n; q++) f[q] = D[b + q * st];
    int k = 0;
    v[0] = 0, z[0] = -1e30f, z[1] = 1e30f;
    for (int q = 1; q < n; q++) {
        float s;
        while (1) {
            s = (float)((((double)f[q] + (double)q * q) - ((double)f[v[k]] + (double)v[k] * v[k])) / (2.0 * q - 2.0 * v[k]));
            if (s <= z[k] && k > 0) k--;
            else break;
        }
        if (s <= z[k]) {
            v[k] = q, z[k] = -1e30f, z[k + 1] = 1e30f;
            continue;
        }
        k++, v[k] = q, z[k] = s, z[k + 1] = 1e30f;
    }
    k = 0;
    for (int q = 0; q < n; q++) {
        while (z[k + 1] < q) k++;
        D[b + q * st] = (float)(q - v[k]) * (q - v[k]) + f[v[k]];
    }
}
static void ref3(float *D, int nx, int ny, int nz)
{
    const int m = nx > ny ? (nx > nz ? nx : nz) : (ny > nz ? ny : nz);
    float *f = malloc(sizeof(float) * (2 * (size_t)m + 1));
    int *v = malloc(sizeof(int) * (size_t)m);
    for (int i = 0; i < nx; i++)
        for (int j = 0; j < ny; j++) ref1(D, ((long)i * ny + j) * nz, 1, nz, f, v, f + m);
    for (int i = 0; i < nx; i++)
        for (int k = 0; k < nz; k++) ref1(D, (long)i * ny * nz + k, nz, ny, f, v, f + m);
    for (int j = 0; j < ny; j++)
        for (int k = 0; k < nz; k++) ref1(D, (long)j * nz + k, (long)ny * nz, nx, f, v, f + m);
    free(f), free(v);
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    const int ny = 8000, nz = 2;
    float *d = malloc(sizeof *d * ny * nz);
    int *lab = malloc(sizeof *lab * ny * nz);
    if (!d || !lab) { CHECK(0, "the long line's memory"); free(d), free(lab); return; }
    for (int q = 0; q < ny * nz; ++q) d[q] = MK_EDT_FAR, lab[q] = q;
    d[3000 * nz + 1] = d[7000 * nz] = 0;
    int ok = mk_edt3_label_f32(d, lab, sizeof *lab, 1, ny, nz) == 0;
    for (int y = 0; y < ny; ++y)
        for (int z = 0; z < nz; ++z) {
            const int a = (y - 3000) * (y - 3000) + (z - 1) * (z - 1), b = (y - 7000) * (y - 7000) + z * z, best = a < b ? a : b;
            if (best < (1 << 24)) ok &= d[y * nz + z] == (float)best;
            ok &= (lab[y * nz + z] == 6001 && a <= b) || (lab[y * nz + z] == 14000 && b <= a);
        }
    CHECK(ok, "1 x 8000 x 2, sources (3000, 1) and (7000, 0): every distance exact and every label a nearest source's (at y 5000, z 0: %.0f, label %d)", (double)d[10000], lab[10000]);
    free(d), free(lab);
    float *f = malloc(sizeof *f * 8000), *w = malloc(sizeof *w * 16001);
    int *v = malloc(sizeof *v * 8000);
    if (f && w && v) {
        for (int i = 0; i < 8000; ++i) f[i] = MK_EDT_FAR;
        f[3000] = 1, f[7000] = 0;
        mk_edt1_f32(f, f, 8000, w, v, w + 8000);
    }
    CHECK(f && w && v && f[5000] == 4000000, "mk_edt1_f32, 8000 long, sources 3000 (value 1) and 7000 (0): at 5000 %.0f (4000000), the float scratch not deciding", f && w && v ? (double)f[5000] : -1.0);
    free(f), free(w), free(v);
    const int n = (1 << 24) + 2;
    float *g = malloc(sizeof *g * (size_t)n), *s = malloc(sizeof *s * (size_t)n), *zz = malloc(sizeof *zz * ((size_t)n + 1));
    int *vv = malloc(sizeof *vv * (size_t)n);
    if (g && s && zz && vv) {
        for (int i = 0; i < n; ++i) g[i] = MK_EDT_FAR;
        g[n - 2] = g[n - 1] = 0;
        mk_edt1_f32(g, g, n, s, vv, zz);
    }
    CHECK(g && s && zz && vv && g[n - 2] == 0 && g[n - 1] == 0, "a line 2^24 + 2 long, its last two points sources: both 0 (%.0f, %.0f), no square of an index past 2^24 subtracted",
          g && s && zz && vv ? (double)g[n - 2] : -1.0, g && s && zz && vv ? (double)g[n - 1] : -1.0);
    free(g), free(s), free(zz), free(vv);
}
int main(void)
{
    enum { NX = 23, NY = 17, NZ = 29, NV = NX * NY * NZ };
    static float a[NV], b[NV], w[NV];
    long nsrc = 0;
    for (long i = 0; i < NV; i++) {
        a[i] = t_rand() > 0.97 ? 0.0f : 1e20f;
        nsrc += a[i] == 0;
    }
    a[NV / 2] = 0, a[0] = 0;
    memcpy(b, a, sizeof a);
    CHECK(!mk_edt3_f32(b, NX, NY, NZ), "a %d x %d x %d grid with %ld sources: done", NX, NY, NZ, nsrc);
    long off = 0;
    for (int i = 0; i < NX; i++)
        for (int j = 0; j < NY; j++)
            for (int k = 0; k < NZ; k++) {
                double best = INFINITY;
                for (int p = 0; p < NX; p++)
                    for (int q = 0; q < NY; q++)
                        for (int r = 0; r < NZ; r++)
                            if (a[((long)p * NY + q) * NZ + r] == 0) {
                                const double dd = (double)(i - p) * (i - p) + (double)(j - q) * (j - q) + (double)(k - r) * (k - r);
                                if (dd < best) best = dd;
                            }
                off += b[((long)i * NY + j) * NZ + k] != (float)best;
            }
    CHECK(off == 0, "every point's squared distance equals brute force's exactly (%ld differ of %d)", off, NV);

    /* grids of one, two and three dimensions, from no source to all sources: every point against brute force, and with
       no source every point keeps MK_EDT_FAR bit for bit */
    static const int shp[][3] = {{1, 1, 1}, {1, 1, 37}, {1, 29, 1}, {31, 1, 1}, {1, 13, 11}, {9, 1, 7}, {12, 10, 1}, {7, 9, 5}, {12, 10, 11}};
    static const double dens[] = {0, -1, 0.03, 0.5, 1}; /* -1: one source */
    for (size_t c = 0; c < sizeof shp / sizeof *shp; c++) {
        const int nx = shp[c][0], ny = shp[c][1], nz = shp[c][2], nv = nx * ny * nz;
        long bad = 0, empty_bad = 0, pts = 0, ns_all = 0;
        for (size_t e = 0; e < sizeof dens / sizeof *dens; e++) {
            long ns = 0;
            for (int v = 0; v < nv; v++) {
                a[v] = dens[e] < 0 ? (v == nv / 3 ? 0 : MK_EDT_FAR) : (t_rand() * 0.5 + 0.5 < dens[e] ? 0 : MK_EDT_FAR);
                ns += a[v] == 0;
            }
            memcpy(b, a, sizeof(float) * (size_t)nv);
            if (mk_edt3_f32(b, nx, ny, nz)) {
                bad += nv;
                continue;
            }
            for (int i = 0; i < nx; i++)
                for (int j = 0; j < ny; j++)
                    for (int k = 0; k < nz; k++) {
                        const long v = ((long)i * ny + j) * nz + k;
                        long src;
                        const long long d = brute(a, nx, ny, nz, i, j, k, &src);
                        if (d < 0) empty_bad += memcmp(&b[v], &(float){MK_EDT_FAR}, sizeof(float)) != 0;
                        else bad += b[v] != (float)d;
                        pts++;
                    }
            ns_all += ns;
        }
        CHECK(bad == 0 && empty_bad == 0, "%d x %d x %d, no source, one, 3 %%, half and all (%ld sources in all): %ld of %ld points differ from brute force, %ld of a sourceless grid not MK_EDT_FAR",
              nx, ny, nz, ns_all, bad, pts, empty_bad);
    }
    {
        static float e[1 << 16];
        for (int i = 0; i < 1 << 16; i++) e[i] = MK_EDT_FAR;
        long nf = 0;
        if (!mk_edt3_f32(e, 1, 1, 1 << 16))
            for (int i = 0; i < 1 << 16; i++) nf += e[i] != MK_EDT_FAR;
        else nf = -1;
        for (int i = 0; i < 1 << 16; i++) e[i] = MK_EDT_FAR;
        long nf2 = 0;
        if (!mk_edt3_f32(e, 16, 64, 64))
            for (int i = 0; i < 1 << 16; i++) nf2 += e[i] != MK_EDT_FAR;
        else nf2 = -1;
        CHECK(nf == 0 && nf2 == 0, "no source: a line of 65536 points and a 16 x 64 x 64 grid keep MK_EDT_FAR (%ld, %ld not)", nf, nf2);
    }

    /* sides of 4096, the most the float form holds exactly: 4096 x 3 and 3 x 4096 with sources 1 in 20, and a line of
       4096 with three, every point against brute force */
    {
        static float L[3 * 4096], L0[3 * 4096];
        static const int sh2[][2] = {{4096, 3}, {3, 4096}, {1, 4096}};
        long bad = 0, pts = 0;
        for (int c = 0; c < 3; c++) {
            const int ny = sh2[c][0], nz = sh2[c][1], nv = ny * nz;
            int src[4096], ns = 0;
            for (int v = 0; v < nv; v++) {
                const int s = c < 2 ? t_rand() * 0.5 + 0.5 < 0.05 : v == 17 || v == 2000 || v == 4095;
                L[v] = L0[v] = s ? 0 : MK_EDT_FAR;
                if (s && ns < 4096) src[ns++] = v;
            }
            if (mk_edt3_f32(L, 1, ny, nz)) bad += nv;
            for (int v = 0; v < nv; v++) {
                long long best = -1;
                for (int k = 0; k < ns; k++) {
                    const long long dy = v / nz - src[k] / nz, dz = v % nz - src[k] % nz, d2 = dy * dy + dz * dz;
                    if (best < 0 || d2 < best) best = d2;
                }
                bad += L[v] != (float)best, pts++;
            }
        }
        CHECK(bad == 0, "sides of 4096 (4096 x 3, 3 x 4096, a line with 3 sources): %ld of %ld points differ from brute force", bad, pts);
    }

    /* sides past 4096, in double: 4500 x 30 with sources 1 in 20 and a line of 10000 with three, every point against
       brute force (the float form had 549 of the 135,000 wrong) */
    {
        static float L[4500 * 30];
        static int src[4500 * 30];
        static const int sh3[][2] = {{4500, 30}, {1, 10000}};
        long bad = 0, pts = 0;
        for (int c = 0; c < 2; c++) {
            const int ny = sh3[c][0], nz = sh3[c][1], nv = ny * nz;
            int ns = 0;
            for (int v = 0; v < nv; v++) {
                const int s = c == 0 ? t_rand() * 0.5 + 0.5 < 0.05 : v == 17 || v == 6000 || v == 9999;
                L[v] = s ? 0 : MK_EDT_FAR;
                if (s) src[ns++] = v;
            }
            if (mk_edt3_f32(L, 1, ny, nz)) bad += nv;
            for (int v = 0; v < nv; v++) {
                long long best = -1;
                for (int k = 0; k < ns; k++) {
                    const long long dy = v / nz - src[k] / nz, dz = v % nz - src[k] % nz, d2 = dy * dy + dz * dz;
                    if (best < 0 || d2 < best) best = d2;
                }
                bad += L[v] != (float)best, pts++;
            }
        }
        CHECK(bad == 0, "sides past 4096 (4500 x 30, a line of 10000 with 3 sources): %ld of %ld points differ from brute force", bad, pts);
    }

    /* every side under 4096 and the diagonal past it, where a later pass's g + q^2 passes 2^24: a wall (a source at the
       last z of every row of 1 x 4096 x 300 and 1 x 4096 x 600) and two sources at (4094, 129) and (4095, 129) of
       1 x 4096 x 130, every point against its exact distance (float breakpoints had 377, 4004 and 1 points one high) */
    {
        static float W[4096 * 600];
        long bad = 0, pts = 0;
        for (int nz = 300; nz <= 600; nz += 300) {
            for (long i = 0; i < 4096L * nz; i++) W[i] = i % nz == nz - 1 ? 0 : MK_EDT_FAR;
            if (mk_edt3_f32(W, 1, 4096, nz)) bad += 4096L * nz;
            for (long i = 0; i < 4096L * nz; i++) {
                const long e = (long)(nz - 1 - i % nz) * (nz - 1 - i % nz);
                bad += W[i] != (float)e, pts++;
            }
        }
        for (int i = 0; i < 4096 * 130; i++) W[i] = MK_EDT_FAR;
        W[4094 * 130 + 129] = 0, W[4095 * 130 + 129] = 0;
        if (mk_edt3_f32(W, 1, 4096, 130)) bad += 4096 * 130;
        for (int y = 0; y < 4096; y++)
            for (int z = 0; z < 130; z++) {
                const long dy0 = y - 4094, dy1 = y - 4095, dz = z - 129, a = dy0 * dy0 + dz * dz, b = dy1 * dy1 + dz * dz;
                bad += W[y * 130 + z] != (float)(a < b ? a : b), pts++;
            }
        CHECK(bad == 0, "sides under 4096, diagonal past it (walls of 1 x 4096 x 300 and x 600, two sources in 1 x 4096 x 130): %ld of %ld points differ from the exact distance", bad, pts);
    }

    /* a line past 4096 whose results pass 2^24: one source of value 0.75, each result the nearest float to q^2 + 0.75 */
    {
        static float L[5000];
        L[0] = 0.75f;
        for (int q = 1; q < 5000; q++) L[q] = MK_EDT_FAR;
        long bad = mk_edt3_f32(L, 1, 1, 5000) ? 5000 : 0;
        for (int q = 0; q < 5000; q++) bad += L[q] != (float)((double)q * q + 0.75);
        CHECK(bad == 0, "a line of 5000 from one source of value 0.75: %ld of 5000 results not the nearest float to q^2 + 0.75", bad);
    }

    /* real-valued inputs (a sampled field): the lower envelope, checked along one line against brute force in double */
    float f[40], d[40], g[40], z[41];
    int v[40];
    for (int q = 0; q < 40; q++) f[q] = (float)(30 * (t_rand() + 1));
    mk_edt1_f32(f, d, 40, g, v, z);
    double worst = 0;
    for (int q = 0; q < 40; q++) {
        double best = INFINITY;
        for (int p = 0; p < 40; p++) best = fmin(best, (double)(q - p) * (q - p) + f[p]);
        worst = fmax(worst, fabs(d[q] - best) / fmax(1, best));
    }
    CHECK(worst < 4e-7, "one line of real values: within 4e-7 relative of brute force (worst %.2e)", worst);
    memcpy(g, f, sizeof f);
    mk_edt1_f32(g, g, 40, w, v, z);
    { /* and a rising line, whose points take their distances from points before them */
        float r[40], rd[40];
        for (int q = 0; q < 40; q++) r[q] = 2.5f * q;
        mk_edt1_f32(r, rd, 40, w, v, z);
        mk_edt1_f32(r, r, 40, w, v, z);
        CHECK(!memcmp(g, d, sizeof d) && !memcmp(r, rd, sizeof r), "the line in place gives the same bits (the line above and a rising one)");
    }

    /* the bytes: sources with real values, a real field everywhere and large values, against the method written out above */
    for (int kind = 0; kind < 3; kind++) {
        for (long i = 0; i < NV; i++) {
            const double r = t_rand() * 0.5 + 0.5;
            a[i] = kind == 0 ? (r < 0.05 ? (float)(100 * (t_rand() + 1)) : MK_EDT_FAR) : kind == 1 ? (float)(1e4 * (t_rand() + 1)) : (float)(r < 0.5 ? 3e37 * r : 1e30 * r);
        }
        memcpy(b, a, sizeof a), memcpy(w, a, sizeof a);
        const int rc = mk_edt3_f32(b, NX, NY, NZ);
        ref3(w, NX, NY, NZ);
        long nd = 0;
        for (long i = 0; i < NV; i++) nd += memcmp(&b[i], &w[i], sizeof(float)) != 0;
        CHECK(rc == 0 && nd == 0, "%s: the same bytes as the method written out (%ld of %d differ)",
              kind == 0 ? "sources with real values" : kind == 1 ? "a real field everywhere" : "values from 1e30 to 3e37", nd, NV);
    }

    /* labels: the distances as without them; each label names a source at the least distance; where one source is
       nearest, that source; labels of 1, 2 and 8 bytes the same choices */
    {
        static int32_t L4[NV];
        static int64_t L8[NV];
        static uint16_t L2[NV];
        static uint8_t L1[NV];
        for (long i = 0; i < NV; i++) a[i] = t_rand() > 0.96 ? 0.0f : MK_EDT_FAR;
        a[NV - 1] = 0;
        for (long i = 0; i < NV; i++) L4[i] = a[i] == 0 ? (int32_t)i : -1, L8[i] = L4[i], L2[i] = (uint16_t)L4[i], L1[i] = (uint8_t)L4[i];
        memcpy(b, a, sizeof a), memcpy(w, a, sizeof a);
        const int r4 = mk_edt3_label_f32(b, L4, 4, NX, NY, NZ);
        mk_edt3_f32(w, NX, NY, NZ);
        CHECK(r4 == 0 && !memcmp(b, w, sizeof b), "labels: the distances the same bytes as without labels");
        long notsrc = 0, notnear = 0, notbrute = 0, uniq = 0;
        for (int i = 0; i < NX; i++)
            for (int j = 0; j < NY; j++)
                for (int k = 0; k < NZ; k++) {
                    const long p = ((long)i * NY + j) * NZ + k, s = L4[p];
                    long src;
                    const long long dd = brute(a, NX, NY, NZ, i, j, k, &src);
                    if (s < 0 || s >= NV || a[s] != 0) {
                        notsrc++;
                        continue;
                    }
                    const int si = (int)(s / (NY * NZ)), sj = (int)(s / NZ % NY), sk = (int)(s % NZ);
                    const long long ds = (long long)(i - si) * (i - si) + (long long)(j - sj) * (j - sj) + (long long)(k - sk) * (k - sk);
                    notnear += ds != dd || b[p] != (float)ds;
                    if (src >= 0) uniq++, notbrute += s != src;
                }
        CHECK(notsrc == 0 && notnear == 0, "labels: every point's label a source at the least distance, its distance that source's (%ld not a source, %ld not nearest)",
              notsrc, notnear);
        CHECK(notbrute == 0 && uniq > NV / 2, "labels: where one source is nearest (%ld points), that source (%ld not)", uniq, notbrute);
        const int r8 = mk_edt3_label_f32(memcpy(b, a, sizeof a), L8, 8, NX, NY, NZ), r2 = mk_edt3_label_f32(memcpy(b, a, sizeof a), L2, 2, NX, NY, NZ),
                  r1 = mk_edt3_label_f32(memcpy(b, a, sizeof a), L1, 1, NX, NY, NZ);
        long nd = 0;
        for (long i = 0; i < NV; i++) nd += L8[i] != L4[i] || L2[i] != (uint16_t)L4[i] || L1[i] != (uint8_t)L4[i];
        CHECK(!r8 && !r2 && !r1 && nd == 0, "labels of 8, 2 and 1 bytes: the choices of 4-byte labels (%ld differ)", nd);
        memcpy(b, a, sizeof a);
        CHECK(mk_edt3_label_f32(b, L4, 3, NX, NY, NZ) == -1 && mk_edt3_label_f32(b, L4, 0, NX, NY, NZ) == -1 && mk_edt3_label_f32(b, L8, 16, NX, NY / 2, NZ) == -1 &&
                  mk_edt3_label_f32(b, NULL, 4, NX, NY, NZ) == -1 && !memcmp(b, a, sizeof a),
              "labels: sizes of 3, 0 and 16 and no labels refused, the grid untouched");
        int32_t one = 9;
        float d1 = 0;
        CHECK(mk_edt3_label_f32(&d1, &one, 4, 1, 1, 1) == 0 && one == 9 && d1 == 0, "labels: one point keeps its label");
    }

    /* the signed form: a ball's distance |x - c| - R at every point, within the bound of the half-step surface: from
       -h/2 to (sqrt(3) - 1/2) h either side; negative exactly inside; the mean error on each side small */
    {
        enum { M = 40, MV = M * M * M };
        static unsigned char in[MV];
        static float S[MV], S2[MV];
        const double h = 0.25, R = 3.3, c[3] = {5.01, 4.93, 5.07};
        long nin = 0;
        for (int i = 0; i < M; i++)
            for (int j = 0; j < M; j++)
                for (int k = 0; k < M; k++) {
                    const double x = i * h - c[0], y = j * h - c[1], u = k * h - c[2];
                    nin += in[((long)i * M + j) * M + k] = sqrt(x * x + y * y + u * u) < R;
                }
        const int rs = mk_edt3_signed_f32(in, S, M, M, M, h);
        double emax = 0, sin_ = 0, sout = 0;
        long badsign = 0, nb_in = 0, nb_out = 0;
        for (int i = 0; i < M; i++)
            for (int j = 0; j < M; j++)
                for (int k = 0; k < M; k++) {
                    const long p = ((long)i * M + j) * M + k;
                    const double x = i * h - c[0], y = j * h - c[1], u = k * h - c[2], e = S[p] - (sqrt(x * x + y * y + u * u) - R);
                    badsign += (S[p] < 0) != in[p];
                    emax = fmax(emax, fabs(e));
                    if (fabs(S[p]) < 3 * h) {
                        if (in[p]) sin_ += e, nb_in++;
                        else sout += e, nb_out++;
                    }
                }
        CHECK(rs == 0 && badsign == 0, "signed: a ball of %ld points on a %d^3 grid, negative exactly inside (%ld points not)", nin, M, badsign);
        CHECK(emax <= (sqrt(3) - 0.5) * h, "signed: within (sqrt(3) - 1/2) h of the ball's distance everywhere (worst %.3f h)", emax / h);
        CHECK(fabs(sin_ / nb_in) < 0.25 * h && fabs(sout / nb_out) < 0.25 * h, "signed: mean error within 3 h of the surface %.3f h inside, %.3f h outside", sin_ / nb_in / h,
              sout / nb_out / h);
        mk_edt3_signed_f32(in, S2, M, M, M, 2 * h);
        long nd = 0;
        for (long p = 0; p < MV; p++) nd += S2[p] != 2 * S[p];
        CHECK(nd == 0, "signed: twice the step, twice every value bit for bit (%ld differ)", nd);
        memset(in, 1, sizeof in);
        mk_edt3_signed_f32(in, S, M, M, M, h);
        memset(in, 0, sizeof in);
        mk_edt3_signed_f32(in, S2, M, M, M, h);
        long nn = 0;
        for (long p = 0; p < MV; p++) nn += !(S[p] == -INFINITY) + !(S2[p] == INFINITY);
        CHECK(nn == 0, "signed: all inside -INFINITY everywhere, all outside +INFINITY (%ld not)", nn);
        CHECK(mk_edt3_signed_f32(in, S, M, M, M, 0) == -1 && mk_edt3_signed_f32(in, S, M, M, M, -1) == -1 && mk_edt3_signed_f32(in, S, M, M, M, NAN) == -1 &&
                  mk_edt3_signed_f32(in, S, M, M, M, INFINITY) == -1 && mk_edt3_signed_f32(in, S, -1, M, M, h) == -1 && mk_edt3_signed_f32(NULL, S, M, M, M, h) == -1 &&
                  mk_edt3_signed_f32(in, S, 0, M, M, h) == 0,
              "signed: a step of 0, -1, NaN or INFINITY, a negative side and no mask refused, an empty grid done");
    }

    memcpy(b, a, sizeof a);
    b[5] = INFINITY;
    CHECK(mk_edt3_f32(b, NX, NY, NZ) == -1 && b[0] == a[0] && b[6] == a[6], "an infinity is refused, the grid untouched");
    b[5] = NAN;
    CHECK(mk_edt3_f32(b, NX, NY, NZ) == -1 && b[6] == a[6], "a NaN is refused, the grid untouched");
    memcpy(b, a, sizeof a), memcpy(w, a, sizeof a);
    CHECK(mk_edt3_f32(b, -1, NY, NZ) == -1 && mk_edt3_f32(b, -NX, -NY, NZ) == -1 && !memcmp(b, w, sizeof b) && mk_edt3_f32(b, 0, NY, NZ) == 0 &&
              mk_edt3_f32(NULL, NX, NY, NZ) == -1,
          "a negative side (or two) and no grid refused, the grid untouched; an empty grid done");
    CHECK(mk_edt3_f32(b, INT_MAX, INT_MAX, INT_MAX) == -1, "sides whose product passes a long refused");
    float one = 7;
    CHECK(!mk_edt3_f32(&one, 1, 1, 1) && one == 7, "a single point keeps its value");
    range_rows();
    return wrong;
}
