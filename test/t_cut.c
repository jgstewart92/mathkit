/* t_cut: mk_cut.h. mk_cut_loops on a closed U tube (genus 0, rounded ends): three cuts, the left leg's plane also crossing
   the right leg (that loop stays whole), the pieces closed and outward, their volumes summing to the whole, each cap shared
   wound opposite, each cap vertex on its plane, the source map reproducing every new vertex bit for bit; a cut 2 um off a
   ring of vertices, which snaps; a cone whose plane must move one step to pass; a flat tube's cap shape. mk_cut_clip on a
   ball (one plane, then three), on a torus through its axis (two loops, two halves) and through its equator (nested,
   refused). The probe on a tube inside a tube. Each refusal. With a folder argument it writes OBJ files for meshcheck. */
#include "../include/mk_cut.h"
#include "../include/mk_geom.h"
#include "t.h"
#include "tmesh.h"
#include <stdint.h>
#define K 48
#define M 400
static double V[3 * (K * M + 2)];
static int T[3 * (2 * K * M + 2 * K)];
static int nv, nt;
static void centre(double s, double *c, double *tg)
{
    /* s in [0,3]: up the left leg (x=-0.05, z 0 -> 0.1), round the bend (radius 0.05, centre (0,0,0.1)), down the right leg */
    if (s < 1) c[0] = -0.05, c[1] = 0, c[2] = 0.1 * s, tg[0] = 0, tg[1] = 0, tg[2] = 1;
    else if (s < 2) { const double a = T_PI * (s - 1); c[0] = -0.05 * cos(a), c[1] = 0, c[2] = 0.1 + 0.05 * sin(a); tg[0] = sin(a), tg[1] = 0, tg[2] = cos(a); }
    else c[0] = 0.05, c[1] = 0, c[2] = 0.1 - 0.1 * (s - 2), tg[0] = 0, tg[1] = 0, tg[2] = -1;
}
static double vol(const double *VV, const int *TT, int n) { return tm_volume(VV, TT, n); }
static int cmp64(const void *a, const void *b) { const int64_t x = *(const int64_t *)a, y = *(const int64_t *)b; return x < y ? -1 : x > y; }
/* closed and consistently wound: every directed edge once, and its reverse once */
static int oriented(const int *TT, int n, int nvv)
{
    int64_t *k = malloc(sizeof *k * 3 * (size_t)n);
    for (int t = 0; t < n; t++) for (int e = 0; e < 3; e++) k[3 * t + e] = (int64_t)TT[3 * t + e] * nvv + TT[3 * t + (e + 1) % 3];
    qsort(k, 3 * (size_t)n, sizeof *k, cmp64);
    int ok = n > 0;
    for (size_t i = 0; ok && i < 3 * (size_t)n; i++) {
        if (i + 1 < 3 * (size_t)n && k[i + 1] == k[i]) ok = 0;
        const int64_t r = (k[i] % nvv) * nvv + k[i] / nvv;
        if (!bsearch(&r, k, 3 * (size_t)n, sizeof *k, cmp64)) ok = 0;
    }
    free(k);
    return ok;
}
/* the smallest twice-area over squared edge lengths of the triangles (0 for one of zero area) */
static double minshape(const double *VV, const int *TT, int n)
{
    double q = INFINITY;
    for (int t = 0; t < n; t++) {
        const double *a = VV + 3 * TT[3 * t], *b = VV + 3 * TT[3 * t + 1], *c = VV + 3 * TT[3 * t + 2];
        const double e1[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, e2[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]}, e3[3] = {c[0] - b[0], c[1] - b[1], c[2] - b[2]};
        const double x = e1[1] * e2[2] - e1[2] * e2[1], y = e1[2] * e2[0] - e1[0] * e2[2], z = e1[0] * e2[1] - e1[1] * e2[0];
        const double l2 = e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2] + e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2] + e3[0] * e3[0] + e3[1] * e3[1] + e3[2] * e3[2];
        q = fmin(q, sqrt(x * x + y * y + z * z) / l2);
    }
    return q;
}
/* every piece of o: oriented, outward; their volumes' sum against the split surface's (relative: the caps cancel); *dv
   the split surface's against the input's vtot (relative: the snapped vertices' moves); written as NAME0, NAME1, ... */
static int pieces(const mk_cut_out *o, double vtot, double *rel, double *dv, const char *name)
{
    int ok = 1;
    double vs = 0;
    unsigned char *used = calloc((size_t)o->nv, 1);
    for (int g = 0; g < o->nreg; g++) {
        int *TT, m;
        if (mk_cut_piece(o, g, &TT, &m)) { ok = 0; continue; }
        const double v = vol(o->V, TT, m);
        ok &= oriented(TT, m, o->nv) && v > 0;
        vs += v;
        if (name) {
            char nm[64];
            memset(used, 0, (size_t)o->nv);
            for (int i = 0; i < 3 * m; i++) used[TT[i]] = 1;
            snprintf(nm, sizeof nm, "%s%d", name, g);
            tm_write(nm, o->V, o->nv, TT, m, used);
        }
        free(TT);
    }
    free(used);
    const double vsplit = vol(o->V, o->T, o->nt);
    *rel = fabs(vs - vsplit) / vsplit, *dv = fabs(vsplit - vtot) / vtot;
    return ok;
}
/* each cap triangle is in its loop's two pieces, as it is in the - piece and reversed in the + piece */
static int caps_shared(const mk_cut_out *o)
{
    int ok = o->ncapt > 0;
    for (int s = 0; ok && s < 2; s++)
        for (int l = 0; ok && l < o->nloop; l++) {
            int *TT, m;
            if (mk_cut_piece(o, o->side[2 * l + s], &TT, &m)) return 0;
            int64_t *k = malloc(sizeof *k * (size_t)(m ? m : 1));
            for (int t = 0; t < m; t++) { /* each triangle by its corners rotated smallest first */
                const int *c = TT + 3 * t, r = c[0] < c[1] ? (c[0] < c[2] ? 0 : 2) : (c[1] < c[2] ? 1 : 2);
                k[t] = ((int64_t)c[r] * o->nv + c[(r + 1) % 3]) * o->nv + c[(r + 2) % 3];
            }
            qsort(k, (size_t)m, sizeof *k, cmp64);
            for (int t = 0; ok && t < o->ncapt; t++) {
                if (o->capk[t] != l) continue;
                const int *c = o->capT + 3 * t;
                const int w[3] = {c[0], s ? c[2] : c[1], s ? c[1] : c[2]}, r = w[0] < w[1] ? (w[0] < w[2] ? 0 : 2) : (w[1] < w[2] ? 1 : 2);
                const int64_t q = ((int64_t)w[r] * o->nv + w[(r + 1) % 3]) * o->nv + w[(r + 2) % 3];
                if (!bsearch(&q, k, (size_t)m, sizeof *k, cmp64)) ok = 0;
            }
            free(k), free(TT);
        }
    return ok;
}
/* the largest distance of a cap vertex from its plane (through Pc, normal N) */
static double capoff(const mk_cut_out *o, const double *N)
{
    double w = 0;
    for (int t = 0; t < o->ncapt; t++) {
        const int k = o->loopk[o->capk[t]];
        const double *n = N + 3 * k, nn = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        for (int j = 0; j < 3; j++) {
            const double *x = o->V + 3 * o->capT[3 * t + j];
            w = fmax(w, fabs((x[0] - o->Pc[3 * k]) * n[0] + (x[1] - o->Pc[3 * k + 1]) * n[1] + (x[2] - o->Pc[3 * k + 2]) * n[2]) / nn);
        }
    }
    return w;
}
/* Every new vertex from its input edge and fraction, including the legacy edge margin. (Without the margin a fraction
   can round to an end of its edge.) */
static int check_sources(const mk_cut_out *o, const double *VV, const int *TT, int ntt, int legacy, int *nnew)
{
    int64_t *e = malloc(sizeof *e * 3 * (size_t)ntt);
    for (int t = 0; t < ntt; t++) for (int j = 0; j < 3; j++) { const int64_t a = TT[3 * t + j], b = TT[3 * t + (j + 1) % 3]; e[3 * t + j] = (a < b ? a : b) * o->nv0 + (a < b ? b : a); }
    qsort(e, 3 * (size_t)ntt, sizeof *e, cmp64);
    int ok = 1;
    *nnew = o->nv - o->nv0;
    for (int i = 0; i < *nnew; i++) {
        const int a = o->src[2 * i], b = o->src[2 * i + 1];
        const double t = o->frac[i];
        const int64_t key = (int64_t)(a < b ? a : b) * o->nv0 + (a < b ? b : a);
        const int fraction = legacy ? t >= 0.001 && t <= 0.999 : t >= 0 && t <= 1;
        if (a < 0 || b < 0 || a >= o->nv0 || b >= o->nv0 || !bsearch(&key, e, 3 * (size_t)ntt, sizeof *e, cmp64) || !fraction) { ok = 0; continue; }
        for (int j = 0; j < 3; j++) if (VV[3 * a + j] + t * (VV[3 * b + j] - VV[3 * a + j]) != o->V[3 * (o->nv0 + i) + j]) ok = 0;
    }
    free(e);
    return ok;
}
static int srcmap(const mk_cut_out *o, const double *VV, const int *TT, int ntt, int *nnew)
{
    return check_sources(o, VV, TT, ntt, 1, nnew);
}
/* a closed tube along z from 0 to 1, rings of k points of radius ra(z) (x) and rb(z) (y), capped by a point at each end */
static void tube(tm_mesh *m, int rings, int k, double r0, double slope, double flat)
{
    for (int i = 0; i < rings; i++) {
        const double z = (double)i / (rings - 1), r = r0 + slope * z;
        for (int j = 0; j < k; j++) { const double a = 2 * T_PI * j / k; tm_vert(m, r * cos(a), flat * r * sin(a), z); }
    }
    const int p0 = tm_vert(m, 0, 0, -r0), p1 = tm_vert(m, 0, 0, 1 + r0);
    for (int i = 0; i + 1 < rings; i++)
        for (int j = 0; j < k; j++) {
            const int a = i * k + j, b = i * k + (j + 1) % k, c = (i + 1) * k + (j + 1) % k, d = (i + 1) * k + j;
            tm_tri(m, a, b, c), tm_tri(m, a, c, d);
        }
    for (int j = 0; j < k; j++) tm_tri(m, p0, (j + 1) % k, j), tm_tri(m, p1, (rings - 1) * k + j, (rings - 1) * k + (j + 1) % k);
}
static void outward(tm_mesh *m)
{
    if (tm_volume(m->V, m->T, m->nt) < 0)
        for (int t = 0; t < m->nt; t++) { const int x = m->T[3 * t + 1]; m->T[3 * t + 1] = m->T[3 * t + 2], m->T[3 * t + 2] = x; }
}
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static const double xt_v_[] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
static const int xt_t_[] = {0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3};
static void scaled_normal_rows(void)
{
    const double P[] = {0.125, 0.125, 0.125}, R = 2;
    const double scale[] = {1, 0x1p600, 0x1p-600, 0x1p-1074};
    mk_cut_opts opts;
    mk_cut_defaults(&opts, 1);
    {
        mk_cut_probe probe;
        const double direction[3] = {1, 2, 3}, large[3] = {0x1p600, 0x1p601, 3 * 0x1p600};
        double r = 0, area = 0, ref_r = 0, ref_area = 0;
        int m = 0, nested = 0, ref_m = 0, ref_nested = 0;
        const int init = mk_cut_probe_init(&probe, xt_v_, 4, xt_t_, 4, &opts);
        const int ref = init ? -1 : mk_cut_probe_loop(&probe, P, direction, &ref_r, &ref_area, &ref_m, &ref_nested);
        const int rc = init ? -1 : mk_cut_probe_loop(&probe, P, large, &r, &area, &m, &nested);
        CHECK(!ref && !rc && r == ref_r && area == ref_area && m == ref_m && nested == ref_nested && mk_cut_probe_inside(&probe, P),
              "tetrahedron loop probe with the normal scaled by 2^600: status %d, %d steps, same radius and area", rc, m);
        mk_cut_probe_free(&probe);
    }
    for (int clip = 0; clip <= 1; ++clip) {
        mk_cut_out ref = {0};
        for (int i = 0; i < 4; ++i) {
            const double N[] = {scale[i], 2 * scale[i], 3 * scale[i]};
            mk_cut_out out;
            int rc = clip ? mk_cut_clip(xt_v_, 4, xt_t_, 4, 1, P, N, &opts, &out)
                          : mk_cut_loops(xt_v_, 4, xt_t_, 4, 1, P, N, &R, &opts, &out);
            int ok = rc == 0 && out.nloop == 1 && out.nreg == 2 && out.ncapt == 1;
            if (i && ok) {
                ok = out.nv == ref.nv && out.nt == ref.nt && ref.ncapt == 1
                  && !memcmp(out.V, ref.V, 3 * (size_t)out.nv * sizeof *out.V)
                  && !memcmp(out.T, ref.T, 3 * (size_t)out.nt * sizeof *out.T)
                  && !memcmp(out.reg, ref.reg, (size_t)out.nt * sizeof *out.reg)
                  && !memcmp(out.capT, ref.capT, 3 * sizeof *out.capT)
                  && !memcmp(out.side, ref.side, 2 * sizeof *out.side)
                  && out.looparea[0] == ref.looparea[0] && out.loopr[0] == ref.loopr[0];
            }
            if (i == 0) ref = out;
            else {
                CHECK(ok && ref.nreg == 2 && ref.nloop == 1, "%s of a tetrahedron with normal (1,2,3) times %a: rc %d, same loop, caps and two pieces", clip ? "clip" : "loop cut", scale[i], rc);
                mk_cut_free(&out);
            }
        }
        mk_cut_free(&ref);
    }
}
static void probe_rows(void)
{
    scaled_normal_rows();
    mk_cut_opts o;
    mk_cut_defaults(&o, 1);
    mk_cut_probe p;
    int T[12];
    memcpy(T, xt_t_, sizeof T);
    for (int j = 0; j < 12; ++j) if (T[j] == 3) T[j] = 4;
    int r = mk_cut_probe_init(&p, xt_v_, 4, T, 4, &o);
    CHECK(r == -1, "mk_cut_probe_init with a corner index 4 of 4 vertices: %d (-1, before the adjacency is built)", r);
    mk_cut_probe_free(&p);
    double V[12];
    memcpy(V, xt_v_, sizeof V);
    V[0] = NAN;
    r = mk_cut_probe_init(&p, V, 4, xt_t_, 4, &o);
    CHECK(r == -1, "mk_cut_probe_init with a NaN coordinate: %d (-1)", r);
    mk_cut_probe_free(&p);
    r = mk_cut_probe_init(&p, xt_v_, 4, xt_t_, 4, &o);
    CHECK(r == 0, "mk_cut_probe_init on the unit tetrahedron: %d (0)", r);
    mk_cut_probe_free(&p);
}
static void quad_face(tm_mesh *m, int a, int b, int c, int d)
{
    tm_tri(m, a, b, c);
    tm_tri(m, a, c, d);
}

/* A single annulus, or two annuli joined below z = 0. The four-radii fixture
   leaves its middle band empty above z = 0. */
static int filled_band(int level, int band, int nr)
{
    return level >= 0 && level < 2 && band >= 0 && band < nr - 1 && !(nr == 4 && level == 1 && band == 1);
}
static void annular_layers(tm_mesh *m, const double *scale, int nr)
{
    /* All twelve points lie on a circle of radius 5. Their polygon has area
       4 (15 + 7 + 15) / 2 = 74 from the three determinants per quadrant. */
    const int xy[12][2] = {{5,0},{4,3},{3,4},{0,5},{-3,4},{-4,3},
                           {-5,0},{-4,-3},{-3,-4},{0,-5},{3,-4},{4,-3}};
    int v[3][4][12];
    for (int z = 0; z < 3; z++)
        for (int s = 0; s < nr; s++)
            for (int i = 0; i < 12; i++) v[z][s][i] = tm_vert(m, scale[s]*xy[i][0], scale[s]*xy[i][1], z-1);
    for (int z = 0; z < 2; z++)
        for (int s = 0; s < nr-1; s++) {
            if (!filled_band(z, s, nr)) continue;
            for (int i = 0; i < 12; i++) {
                const int j = (i+1) % 12;
                if (!filled_band(z, s-1, nr)) quad_face(m, v[z][s][j], v[z][s][i], v[z+1][s][i], v[z+1][s][j]);
                if (!filled_band(z, s+1, nr)) quad_face(m, v[z][s+1][i], v[z][s+1][j], v[z+1][s+1][j], v[z+1][s+1][i]);
                if (!filled_band(z-1, s, nr)) quad_face(m, v[z][s][i], v[z][s][j], v[z][s+1][j], v[z][s+1][i]);
                if (!filled_band(z+1, s, nr)) quad_face(m, v[z+1][s][i], v[z+1][s+1][i], v[z+1][s+1][j], v[z+1][s][j]);
            }
        }
}
static void annular_prism(tm_mesh *m, double outer, double inner)
{
    const double radii[] = {inner, outer};
    annular_layers(m, radii, 2);
}

static void reverse_shell(tm_mesh *m, int first)
{
    for (int t = first; t < m->nt; t++) {
        int *f = m->T + 3 * t, b = f[1];
        f[1] = f[2], f[2] = b;
    }
}

/* All three fixtures have a 5 by 3 base. The shoulder adds a sixth column
   to the lower layer. The fork has a through-hole at the left and joins its
   solid right leg to the left only below the middle plane. */
enum { TWO_HOLES, SHOULDER, FORK };
static int filled_cell(int x, int y, int z, int shape)
{
    if (z < 0 || z >= 2 || y < 0 || y >= 3 || x < 0 || x >= 5 + (shape == SHOULDER && z == 0)) return 0;
    if (shape == FORK && z == 1 && x == 3) return 0;
    return !(y == 1 && (x == 1 || (shape != FORK && x == 3)));
}
static void grid_box(tm_mesh *m, int shape)
{
    const int delta[6][3] = {{-1,0,0},{1,0,0},{0,-1,0},{0,1,0},{0,0,-1},{0,0,1}};
    const int face[6][4] = {{0,28,35,7},{1,8,36,29},{0,1,29,28},
                            {7,35,36,8},{0,7,8,1},{28,29,36,35}};
    const int base = m->nv;
    for (int z = 0; z < 3; z++)
        for (int y = 0; y < 4; y++)
            for (int x = 0; x < 7; x++) tm_vert(m, x, y, z - 1);
    for (int z = 0; z < 2; z++)
        for (int y = 0; y < 3; y++)
            for (int x = 0; x < 6; x++) {
                if (!filled_cell(x, y, z, shape)) continue;
                const int o = base + (z * 4 + y) * 7 + x;
                for (int i = 0; i < 6; i++)
                    if (!filled_cell(x + delta[i][0], y + delta[i][1], z + delta[i][2], shape))
                        quad_face(m, o + face[i][0], o + face[i][1], o + face[i][2], o + face[i][3]);
            }
}

static long crossing_pairs(const double *v, const int *t, int nt)
{
    mk_bvh tree;
    if (mk_bvh_build(&tree, v, t, nt)) return -1;
    const long n = mk_bvh_crossings(&tree, NULL);
    mk_bvh_free(&tree);
    return n;
}

typedef struct { double x, y; int filled; } cap_sample;

/* Test in the input XY projection, independent of the triangulator's basis
   and of diagonal choices. A point on a shared triangle edge is covered. */
static int covers_sample(const double *a, const double *b, const double *c, cap_sample p)
{
    const double ab = (b[0] - a[0]) * (p.y - a[1]) - (b[1] - a[1]) * (p.x - a[0]);
    const double bc = (c[0] - b[0]) * (p.y - b[1]) - (c[1] - b[1]) * (p.x - b[0]);
    const double ca = (a[0] - c[0]) * (p.y - c[1]) - (a[1] - c[1]) * (p.x - c[0]);
    return (ab >= 0 && bc >= 0 && ca >= 0) || (ab <= 0 && bc <= 0 && ca <= 0);
}

/* These fixtures use one or two planes with a nonzero Z normal. Expected
   areas and membership are for the XY projection; volumes use the 3D mesh. */
static void check_hole_cut(const char *name, const tm_mesh *m, int selected, int planes, const double *p,
                           const double *n, const mk_cut_opts *opt, int loops, int regions, int groups,
                           const double *want_area, double whole, const cap_sample *sample, int ns)
{
    const double radius[2] = {20, 20};
    mk_cut_out o;
    int rc = selected ? mk_cut_loops_holes(m->V, m->nv, m->T, m->nt, planes, p, n, radius, opt, &o)
                      : mk_cut_clip_holes(m->V, m->nv, m->T, m->nt, planes, p, n, opt, &o);
    CHECK(!rc && o.nloop == loops && o.nreg == regions, "%s: rc %d, %d loops and %d pieces (%s)",
          name, rc, o.nloop, o.nreg, rc ? o.reason : "ok");
    if (rc || o.nloop != loops || o.nreg != regions) { mk_cut_free(&o); return; }

    int valid = o.ncapt > 0;
    for (int l = 0; l < o.nloop; l++) {
        valid &= o.loopk[l] >= 0 && o.loopk[l] < planes && o.side[2*l] != o.side[2*l+1];
        for (int s = 0; s < 2; s++) valid &= o.side[2*l+s] >= 0 && o.side[2*l+s] < o.nreg;
    }
    for (int t = 0; t < o.ncapt; t++) {
        valid &= o.capk[t] >= 0 && o.capk[t] < o.nloop;
        for (int j = 0; j < 3; j++) valid &= o.capT[3*t+j] >= 0 && o.capT[3*t+j] < o.nv;
    }
    int nnew = 0;
    CHECK(valid && o.nv0 == m->nv && o.nv >= m->nv && !memcmp(m->V, o.V, 3 * (size_t)m->nv * sizeof *m->V)
          && check_sources(&o, m->V, m->T, m->nt, 0, &nnew) && caps_shared(&o),
          "%s: original vertices unchanged, %d exact edge interpolants, cap triangles shared and wound oppositely", name, nnew);
    if (!valid) { mk_cut_free(&o); return; }
    double area[2] = {0,0};
    int covered[2][8] = {{0}}, ccw = 1;
    unsigned char *used = calloc((size_t)o.nv, 1), *owner = calloc((size_t)o.nloop, 1);
    for (int t = 0; t < o.ncapt; t++) {
        const int *f = o.capT + 3*t, l = o.capk[t], k = o.loopk[l];
        const double *a = o.V + 3*f[0], *b = o.V + 3*f[1], *c = o.V + 3*f[2];
        const double twice = (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]);
        ccw &= twice * n[3*k+2] * whole > 0;
        area[k] += 0.5 * fabs(twice);
        owner[l] = 1;
        for (int j = 0; j < 3; j++) used[f[j]] = 1;
        for (int s = 0; s < ns; s++) covered[k][s] |= covers_sample(a, b, c, sample[s]);
    }
    int capverts = 0, owners = 0, shape = ccw;
    for (int i = 0; i < o.nv; i++) capverts += used[i];
    for (int i = 0; i < o.nloop; i++) owners += owner[i];
    free(used), free(owner);
    for (int k = 0; k < planes; k++) {
        shape &= fabs(area[k] - want_area[k]) <= 128 * DBL_EPSILON * want_area[k];
        for (int s = 0; s < ns; s++) shape &= covered[k][s] == sample[s].filled;
    }
    const double off = capoff(&o, n);
    CHECK(shape && owners == groups && o.ncapt == capverts + 2 * loops - 4 * groups && off < 1e-12,
          "%s: projected area %.12g of %.12g on plane 0, %d probes per plane, %d surface patches, plane error %.1e",
          name, area[0], want_area[0], ns, owners, off);
    double sum = 0;
    long crossings = 0;
    int closed = 1, checked = 0;
    for (int g = 0; g < o.nreg; g++) {
        int *f, nf;
        if (mk_cut_piece(&o, g, &f, &nf)) { closed = 0; continue; }
        const double v = vol(o.V, f, nf);
        const long pairs = crossing_pairs(o.V, f, nf);
        closed &= oriented(f, nf, o.nv) && v * whole > 0;
        if (pairs >= 0) { crossings += pairs; checked++; }
        sum += v;
        free(f);
    }
    const double tol = 256 * DBL_EPSILON * fabs(whole);
    CHECK(closed && checked == regions && crossings == 0 && fabs(sum - whole) <= tol
          && fabs(sum - vol(m->V, m->T, m->nt)) <= tol,
          "%s: %d closed pieces wound as the input, %ld crossing pairs, volume sum %.12g of %.12g",
          name, checked, crossings, sum, whole);
    mk_cut_free(&o);
}

static void hole_rows(void)
{
    const double z[] = {0,0,1, 0,0,1}, p[] = {0,0,0.25, 0,0,-0.25};
    const cap_sample tube_samples[] = {{0,0,0},{1.5,0,0},{3.5,0,1},{6,0,0}};
    const cap_sample box_samples[] = {{0.5,0.5,1},{1.5,1.5,0},{2.5,1.5,1},{3.5,1.5,0},{4.5,1.5,1}};
    mk_cut_opts opt;
    mk_cut_defaults(&opt, 1);
    opt.snap = 1e-9, opt.shift = 0;
    {
        const double a = 74 * (1 - 0.25), aa[] = {a, a};
        tm_mesh m = {0};
        annular_prism(&m, 1, 0.5);
        check_hole_cut("hollow cylinder, two cuts", &m, 0, 2, p, z, &opt, 4, 3, 2, aa, 2*a, tube_samples, 4);
        check_hole_cut("hollow cylinder, seed on its axis", &m, 1, 1, p, z, &opt, 2, 2, 1, aa, 2*a, tube_samples, 4);
        reverse_shell(&m, 0);
        const double down[] = {0,0,-1};
        check_hole_cut("inward hollow cylinder, negative normal", &m, 0, 1, p, down, &opt, 2, 2, 1, aa, -2*a, tube_samples, 4);
        tm_free(&m);
    }
    {
        tm_mesh m = {0};
        annular_prism(&m, 0.5, 0.25);
        annular_prism(&m, 1, 0.75);
        const double a = 74 * (1 - 0.75*0.75 + 0.5*0.5 - 0.25*0.25);
        const cap_sample points[] = {{0,0,0},{1.75,0,1},{3,0,0},{4,0,1},{6,0,0}};
        check_hole_cut("ring inside a ring, inner boundary traced first", &m, 0, 1, p, z, &opt, 4, 4, 2, &a, 2*a, points, 5);
        tm_free(&m);
    }
    {
        tm_mesh m = {0};
        const double radii[] = {0.25,0.5,0.75,1};
        annular_layers(&m, radii, 4);
        const double inner = 74 * (0.5*0.5 - 0.25*0.25), outer = 74 * (1 - 0.75*0.75);
        const double whole = inner + outer + 74 * (1 - 0.25*0.25), seed[] = {4,0,0.25};
        const cap_sample inside[] = {{0,0,0},{1.75,0,1},{3,0,0},{4,0,0}}, outside[] = {{0,0,0},{1.75,0,0},{3,0,0},{4,0,1}};
        check_hole_cut("depth-four section, inner annulus selected", &m, 1, 1, p, z, &opt, 2, 2, 1, &inner, whole, inside, 4);
        check_hole_cut("depth-four section, outer annulus selected", &m, 1, 1, seed, z, &opt, 2, 2, 1, &outer, whole, outside, 4);
        tm_free(&m);
    }
    {
        tm_mesh m = {0};
        grid_box(&m, TWO_HOLES);
        const double a = 13, pb[] = {2.5,1.5,0.25};
        check_hole_cut("box with two holes, selected cut", &m, 1, 1, pb, z, &opt, 3, 2, 1, &a, 26, box_samples, 5);
        /* Unit-determinant shear, so both projected area and volume are unchanged. */
        for (int v = 0; v < m.nv; v++) m.V[3*v+2] += 0.5*m.V[3*v] - 0.25*m.V[3*v+1];
        const double oblique[] = {-0.5,0.25,1};
        check_hole_cut("oblique section of the sheared two-hole box", &m, 0, 1, p, oblique, &opt, 3, 2, 1, &a, 26, box_samples, 5);
        tm_free(&m);
    }
    {
        tm_mesh m = {0};
        grid_box(&m, SHOULDER);
        const double heights[] = {-0x1p-14, 0, 0x1p-14};
        const char *name[] = {"cut just below the horizontal step", "cut on the horizontal step", "cut just above the horizontal step"};
        mk_cut_opts near = opt;
        near.snap = 0.01;
        for (int i = 0; i < 3; i++) {
            const double pb[] = {0,0,heights[i]}, a = i == 0 ? 16 : 13;
            const cap_sample samples[] = {{1.5,1.5,0},{3.5,1.5,0},{0.5,0.5,1},{5.5,1.5,i == 0}};
            check_hole_cut(name[i], &m, 0, 1, pb, z, &near, 3, 2, 1, &a, 29, samples, 4);
        }
        tm_free(&m);
    }
    {
        tm_mesh m = {0};
        grid_box(&m, FORK);
        const double a = 8, seed[] = {0.5,0.5,0.25};
        const cap_sample points[] = {{0.5,1.5,1},{1.5,1.5,0},{2.5,0.5,1},{4.5,1.5,0}};
        check_hole_cut("selected perforated leg beside an uncut leg", &m, 1, 1, seed, z, &opt, 2, 2, 1, &a, 25, points, 4);
        tm_free(&m);
    }
    {
        tm_mesh m = {0};
        const double outer[] = {-3,-3,-1.5}, size[] = {6,6,3}, inner[] = {-1,-1,-0.5}, pocket[] = {2,2,1};
        tm_box(&m, outer, size, 2);
        const int first = m.nt;
        tm_box(&m, inner, pocket, 2);
        reverse_shell(&m, first);
        const double a = 32;
        const cap_sample points[] = {{0,0,0},{2,0,1},{4,0,0}};
        check_hole_cut("box enclosing a separate cavity wall", &m, 0, 1, p, z, &opt, 2, 2, 1, &a, 104, points, 3);
        /* the cavity's middle row of vertices 2^-60 above the plane: its walls' split points come in pairs that round
           onto one another, one vertex each. The defaults' snap, as a caller passes it */
        mk_cut_opts def;
        mk_cut_defaults(&def, 1);
        const double mid[] = {0,0,0}, seed[] = {2,0,0};
        for (int v = 0; v < m.nv; v++)
            if (fabs(m.V[3*v]) <= 1 && fabs(m.V[3*v+1]) <= 1 && m.V[3*v+2] == 0) m.V[3*v+2] = 0x1p-60;
        check_hole_cut("cavity with a row of vertices 2^-60 off the plane, clipped", &m, 0, 1, mid, z, &def, 2, 2, 1, &a, 104, points, 3);
        check_hole_cut("cavity with a row of vertices 2^-60 off the plane, selected", &m, 1, 1, seed, z, &def, 2, 2, 1, &a, 104, points, 3);
        /* the row below the plane: the pairs differ by 2^-61 in one coordinate, and are one point of the cap's coordinates
           (taken from P, rounded) */
        const double side[] = {1.5,0.25,0};
        for (int v = 0; v < m.nv; v++) if (m.V[3*v+2] == 0x1p-60) m.V[3*v+2] = -0x1p-60;
        check_hole_cut("cavity with a row of vertices 2^-60 under the plane, clipped", &m, 0, 1, side, z, &def, 2, 2, 1, &a, 104, points, 3);
        check_hole_cut("cavity with a row of vertices 2^-60 under the plane, selected", &m, 1, 1, side, z, &def, 2, 2, 1, &a, 104, points, 3);
        tm_free(&m);
    }
}

static void check_hole_refusal(const char *name, int rc, int want, int bad, mk_cut_out *o)
{
    const int empty = !o->V && !o->T && !o->reg && !o->capT && !o->capk && !o->loopk && !o->side
                   && !o->loopn && !o->loopr && !o->looparea && !o->margin && !o->Pc && !o->src && !o->frac
                   && !o->snapped && !o->nv && !o->nt && !o->nreg && !o->nloop && !o->ncapt;
    CHECK(rc == want && o->code == want && o->bad == bad && o->reason[0] && empty,
          "%s: refusal %d of %d, cut %d of %d, empty result %d", name, rc, want, o->bad, bad, empty);
    mk_cut_free(o);
}

typedef struct { double xyz[3]; } wall_point;
typedef struct { wall_point p[3]; } wall_triangle;
typedef struct { wall_point *v; wall_triangle *t; int nv, nt, reference; } wall_keys;
static int point_bits(const void *a, const void *b) { return memcmp(a, b, sizeof(wall_point)); }
static int face_bits(const void *a, const void *b) { return memcmp(a, b, sizeof(wall_triangle)); }

/* The previous cap is z = 0. Take only its surface faces after the oblique
   cut, rotating each to its smallest vertex key. The other side is reversed. */
static void collect_wall(const mk_cut_out *o, int reverse, wall_keys *w)
{
    w->t = malloc((size_t)o->nt * sizeof *w->t);
    w->v = malloc((size_t)o->nv * sizeof *w->v);
    for (int t = 0; t < o->nt; t++) {
        const int *f = o->T + 3*t;
        const double *p[3] = {o->V + 3*f[0], o->V + 3*f[1], o->V + 3*f[2]};
        if (p[0][2] != 0 || p[1][2] != 0 || p[2][2] != 0) continue;
        int first = 0;
        for (int j = 1; j < 3; j++) if (point_bits(p[j], p[first]) < 0) first = j;
        for (int j = 0; j < 3; j++) memcpy(w->t[w->nt].p[j].xyz, p[(first + j*(reverse ? 2 : 1)) % 3], sizeof(wall_point));
        w->nt++;
    }
    for (int i = 0; i < o->nv - o->nv0; i++) {
        const double *a = o->V + 3*o->src[2*i], *b = o->V + 3*o->src[2*i+1];
        if (a[2] != 0 || b[2] != 0) continue;
        memcpy(w->v[w->nv++].xyz, o->V + 3*(o->nv0+i), sizeof(wall_point));
        /* The plane divides (0,5,0) -> (-3,4,0) at 83/216 of the edge. */
        if (a[0] == 0 && a[1] == 5 && b[0] == -3 && b[1] == 4) w->reference |= fabs(o->frac[i] - 83.0/216) < 4*DBL_EPSILON;
        if (b[0] == 0 && b[1] == 5 && a[0] == -3 && a[1] == 4) w->reference |= fabs(o->frac[i] - 133.0/216) < 4*DBL_EPSILON;
    }
    qsort(w->v, (size_t)w->nv, sizeof *w->v, point_bits);
    qsort(w->t, (size_t)w->nt, sizeof *w->t, face_bits);
}

static void recut_shared_wall(void)
{
    tm_mesh m = {0};
    mk_cut_out first = {0};
    mk_cut_opts opt;
    mk_cut_defaults(&opt, 1);
    const double p0[] = {0,0,0}, normal[] = {0,0,1}, p[] = {0.5,0.125,0.125}, oblique[] = {1,0.375,0.25};
    annular_prism(&m, 1, 0.5);
    const int r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt, 1, p0, normal, &opt, &first);
    wall_keys w[2] = {{0},{0}};
    int ready = !r && first.nreg == 2, pieces_checked = 0;
    long pairs = 0;
    double total = 0;
    for (int s = 0; ready && s < 2; s++) {
        int *f, nf;
        if (mk_cut_piece(&first, s, &f, &nf)) { ready = 0; break; }
        double *v = malloc(3 * (size_t)first.nv * sizeof *v);
        for (int i = 0; i < first.nv; i++) memcpy(v + 3*i, first.V + 3*(s ? first.nv-1-i : i), sizeof(wall_point));
        if (s) {
            for (int i = 0; i < nf; i++) {
                int *face = f + 3*i;
                const int a = face[0], b = face[1], c = face[2];
                face[0] = first.nv-1-b, face[1] = first.nv-1-c, face[2] = first.nv-1-a;
            }
            for (int i = 0; i < nf/2; i++)
                for (int j = 0; j < 3; j++) {
                    const int a = f[3*i+j];
                    f[3*i+j] = f[3*(nf-1-i)+j], f[3*(nf-1-i)+j] = a;
                }
        }
        mk_cut_out o;
        const int rc = mk_cut_clip_holes(v, first.nv, f, nf, 1, p, oblique, &opt, &o);
        int nnew = 0;
        ready = !rc && o.nreg == 2 && caps_shared(&o) && check_sources(&o, v, f, nf, 0, &nnew) && nnew > 0;
        if (ready) collect_wall(&o, s, w+s);
        for (int g = 0; ready && g < o.nreg; g++) {
            int *t, nt;
            if (mk_cut_piece(&o, g, &t, &nt)) { ready = 0; break; }
            const double volume = vol(o.V, t, nt);
            const long n = crossing_pairs(o.V, t, nt);
            if (n >= 0 && oriented(t, nt, o.nv) && volume > 0) { pieces_checked++; pairs += n; }
            total += volume;
            free(t);
        }
        free(v), free(f), mk_cut_free(&o);
    }
    CHECK(ready && w[0].reference && w[1].reference && w[0].nv == w[1].nv && w[0].nv > 0
          && !memcmp(w[0].v, w[1].v, (size_t)w[0].nv * sizeof *w[0].v),
          "oblique recut from opposite sides: %d and %d bit-identical edge intersections, including fraction 83/216",
          w[0].nv, w[1].nv);
    CHECK(ready && w[0].nt > first.ncapt && w[0].nt == w[1].nt
          && !memcmp(w[0].t, w[1].t, (size_t)w[0].nt * sizeof *w[0].t),
          "reindexed and reordered other half: the original shared wall has %d and %d geometrically identical opposite triangles",
          w[0].nt, w[1].nt);
    CHECK(ready && pieces_checked == 4 && !pairs && fabs(total - 111) <= 256 * DBL_EPSILON * 111,
          "recut hollow cylinder: %d closed outward pieces, %ld crossing pairs, sum %.12g of 111", pieces_checked, pairs, total);
    for (int i = 0; i < 2; i++) { free(w[i].v); free(w[i].t); }
    mk_cut_free(&first), tm_free(&m);
}

static void hole_refusals(void)
{
    const double z[] = {0,0,1, 0,0,1}, p[] = {0,0,0.25, 0,0,0.25};
    const double up[] = {0,0,1}, down[] = {0,0,-1}, away[] = {15,15,0.25}, zero[] = {0,0,0};
    const double radius = 20, short_radius = 3.5;
    mk_cut_opts opt;
    mk_cut_defaults(&opt, 1);
    opt.shift = 0;
    mk_cut_out o;
    tm_mesh m = {0};
    annular_prism(&m, 1, 0.5);
    int r = mk_cut_loops_holes(m.V, m.nv, m.T, m.nt, 1, p, z, &short_radius, &opt, &o);
    check_hole_refusal("hole encloses the seed but the outer loop exceeds rmax", r, MK_CUT_FAR, 0, &o);
    r = mk_cut_loops_holes(m.V, m.nv, m.T, m.nt, 1, away, z, &radius, &opt, &o);
    check_hole_refusal("point outside every contour", r, MK_CUT_NOLOOP, 0, &o);
    for (int k = 0; k < 2; k++) {
        const double edge[] = {k ? 2.5 : 5, 0, 0.25};
        r = mk_cut_loops_holes(m.V, m.nv, m.T, m.nt, 1, edge, z, &radius, &opt, &o);
        check_hole_refusal(k ? "seed exactly on the bore" : "seed exactly on the outer wall", r, MK_CUT_NOLOOP, 0, &o);
    }
    r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt - 1, 1, p, z, &opt, &o);
    check_hole_refusal("open hollow cylinder", r, MK_CUT_OPEN, -1, &o);
    r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt, 1, p, zero, &opt, &o);
    check_hole_refusal("invalid section normal", r, -1, 0, &o);
    r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt, 2, p, z, &opt, &o);
    check_hole_refusal("two cuts on the same hollow-cylinder triangles", r, MK_CUT_CROSS, 1, &o);
    for (int k = 0; k < 2; k++) {
        const double *face = k ? down : up;
        r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt, 1, face, z, &opt, &o);
        check_hole_refusal(k ? "plane only on the bottom faces" : "plane only on the top faces", r, MK_CUT_NOLOOP, 0, &o);
    }
    tm_free(&m);
    {
        const double lo[] = {0x1p-550,-1,-1}, size[] = {2,2,2};
        tm_box(&m, lo, size, 1);
        r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt, 1, p, z, &opt, &o);
        check_hole_refusal("section coordinates requiring more than 500 integer bits", r, MK_CUT_CAP, 0, &o);
        tm_free(&m);
    }
    {
        tm_torus(&m, 1, 0.3, 24, 12);
        const double seed[] = {0.0123,1,0}, normal[] = {1,0,0}, bound = 0.5;
        r = mk_cut_loops_holes(m.V, m.nv, m.T, m.nt, 1, seed, normal, &bound, &opt, &o);
        check_hole_refusal("selected meridian does not separate a torus", r, MK_CUT_REGIONS, -1, &o);
        tm_free(&m);
    }
    {
        const double lo[] = {-1,-1,-1}, size[] = {2,2,2};
        tm_box(&m, lo, size, 1);
        for (int v = 0; v < m.nv; v++) if (m.V[3*v+1] > 0) m.V[3*v] = -m.V[3*v];
        r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt, 1, p, z, &opt, &o);
        check_hole_refusal("self-crossing section of a folded prism", r, MK_CUT_CAP, 0, &o);
        tm_free(&m);
        for (int k = 0; k < 2; k++) {
            const double other[] = {k ? 1 : 0.25, 0.25, -1};
            tm_box(&m, lo, size, 1), tm_box(&m, other, size, 1);
            r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt, 1, p, z, &opt, &o);
            check_hole_refusal(k ? "two contours sharing part of an edge" : "two transverse crossing contours",
                               r, MK_CUT_CAP, 0, &o);
            tm_free(&m);
        }
    }
    {
        const double lo[] = {-3,-3,-1.5}, size[] = {6,6,3}, inner[] = {-1,-1,-0.5}, pocket[] = {2,2,1};
        tm_box(&m, lo, size, 2), tm_box(&m, inner, pocket, 2);
        r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt, 1, p, z, &opt, &o);
        check_hole_refusal("cavity surface wound toward its surrounding material", r, MK_CUT_SPLIT, -1, &o);
        tm_free(&m);
    }
    {
        const double lo[] = {-1,-1,-1}, size[] = {2,2,2}, below[] = {0,0,-0.25};
        tm_box(&m, lo, size, 2);
        for (int i = 0; i < m.nv; i++) {
            double *v = m.V + 3*i;
            if (v[0] == 1 && v[1] == 1 && v[2] == 1) v[0] = -1.375, v[1] = -1.25, v[2] = 0.75;
        }
        const long pairs = crossing_pairs(m.V, m.T, m.nt);
        r = mk_cut_clip_holes(m.V, m.nv, m.T, m.nt, 1, below, z, &opt, &o);
        CHECK(pairs > 0 && strstr(o.reason, "crossing"), "fold above a simple square cut: %ld input crossing pairs, caught in a piece", pairs);
        check_hole_refusal("a crossing elsewhere in an otherwise closed piece", r, MK_CUT_SPLIT, -1, &o);
        tm_free(&m);
    }
    {
        const double v[] = {0,0,0, 4,0,0, 0,4,0, 1,1,-1, 1,1,1, 2,1,1};
        const int f[] = {0,1,2, 3,4,5};
        const long pairs = crossing_pairs(v, f, 2);
        CHECK(pairs == 1, "crossing control: one edge through a triangle gives %ld crossing pair", pairs);
    }
}

int main(int argc, char **argv)
{
    tm_dir = argc > 1 ? argv[1] : NULL;
    mk_cut_opts om, o1;
    mk_cut_defaults(&om, 1e-3), mk_cut_defaults(&o1, 1);
    CHECK(om.snap == 5e-6 && om.shift == 1e-4 && om.step == 1e-5 && o1.snap == 0.005 && o1.shift == 0.1 && o1.step == 0.01,
          "defaults: snap %g, shift %g in steps of %g in metres (mm 1e-3); %g, %g, %g in mm", om.snap, om.shift, om.step, o1.snap, o1.shift, o1.step);
    const double r = 0.01;
    for (int i = 0; i < M; i++) {
        double c[3], tg[3];
        centre(3.0 * i / (M - 1), c, tg);
        const double u[3] = {0, 1, 0}, w[3] = {tg[1] * u[2] - tg[2] * u[1], tg[2] * u[0] - tg[0] * u[2], tg[0] * u[1] - tg[1] * u[0]};
        for (int j = 0; j < K; j++) {
            const double a = 2 * T_PI * j / K;
            for (int q = 0; q < 3; q++) V[3 * nv + q] = c[q] + r * (cos(a) * u[q] + sin(a) * w[q]);
            nv++;
        }
    }
    const int p0 = nv, p1 = nv + 1;
    { double c[3], tg[3]; centre(0, c, tg); V[3 * nv] = c[0], V[3 * nv + 1] = c[1], V[3 * nv + 2] = c[2] - r; nv++; centre(3, c, tg); V[3 * nv] = c[0], V[3 * nv + 1] = c[1], V[3 * nv + 2] = c[2] - r; nv++; }
    for (int i = 0; i + 1 < M; i++)
        for (int j = 0; j < K; j++) {
            const int a = i * K + j, b = i * K + (j + 1) % K, c = (i + 1) * K + (j + 1) % K, d = (i + 1) * K + j;
            T[3 * nt] = a, T[3 * nt + 1] = b, T[3 * nt + 2] = c, nt++;
            T[3 * nt] = a, T[3 * nt + 1] = c, T[3 * nt + 2] = d, nt++;
        }
    for (int j = 0; j < K; j++) {
        T[3 * nt] = p0, T[3 * nt + 1] = (j + 1) % K, T[3 * nt + 2] = j, nt++;
        T[3 * nt] = p1, T[3 * nt + 1] = (M - 1) * K + j, T[3 * nt + 2] = (M - 1) * K + (j + 1) % K, nt++;
    }
    const double V0 = vol(V, T, nt);
    if (V0 < 0) for (int t = 0; t < nt; t++) { const int x = T[3 * t + 1]; T[3 * t + 1] = T[3 * t + 2], T[3 * t + 2] = x; }
    const double vtot = fabs(V0);
    CHECK(oriented(T, nt, nv), "U tube: %d vertices, %d triangles, closed and wound one way, volume %.6e", nv, nt, vtot);
    mk_cut_out o;
    const double P[9] = {-0.05, 0, 0.05, 0, 0, 0.15, 0.05, 0, 0.03}, N[9] = {0, 0, 1, 1, 0, 0, 0, 0, -1}, R[3] = {0.02, 0.02, 0.02};
    {
        const int rc = mk_cut_loops(V, nv, T, nt, 3, P, N, R, &om, &o);
        CHECK(rc == 0 && o.nreg == 4 && o.nloop == 3 && o.code == 0 && o.bad == -1, "three cuts: rc %d (%s), regions %d, loops %d, cap triangles %d", rc, rc ? o.reason : "ok", o.nreg, o.nloop, o.ncapt);
        if (!rc) {
            double rel, dv;
            const int ok = pieces(&o, vtot, &rel, &dv, "cut_u");
            CHECK(ok && rel < 1e-12 && dv < 1e-12, "the 4 pieces closed, wound one way and outward, their volumes summing to the whole: %.2e relative (the input's %.2e)", rel, dv);
            CHECK(caps_shared(&o), "each cap in its two pieces, as it is on the - side and reversed on the + side");
            int near = 1;
            for (int l = 0; l < 3; l++) { /* the loop cut is the one round its cut's point: its crossings' centre within r of P */
                double c[3] = {0, 0, 0};
                int n = 0;
                for (int t = 0; t < o.ncapt; t++) if (o.capk[t] == l) for (int j = 0; j < 3; j++) { for (int q = 0; q < 3; q++) c[q] += o.V[3 * o.capT[3 * t + j] + q]; n++; }
                near &= n > 0 && hypot(hypot(c[0] / n - P[3 * l], c[1] / n - P[3 * l + 1]), c[2] / n - P[3 * l + 2]) < r;
            }
            CHECK(near && o.loopn[0] <= 2 * K + 2, "each loop the one round its point; the left cut's plane leaves the right leg whole (loop %d steps, a ring of %d)", o.loopn[0], K);
            int nnew;
            const int sm = srcmap(&o, V, T, nt, &nnew);
            CHECK(sm && nnew == o.nv - nv && nnew > 0, "the source map: each of %d new vertices V[a] + t (V[b] - V[a]) bit for bit, (a, b) an input edge, t in [0.001, 0.999]", nnew);
            const double off = capoff(&o, N);
            CHECK(off < 1e-15, "every cap vertex on its plane: %.1e at most", off);
            const double q = minshape(o.V, o.capT, o.ncapt);
            CHECK(q > 0.002, "the caps' worst triangle, best-shaped ears first: twice its area over its squared edges %.4f, over 0.002 (an equilateral 0.29; the first valid ear each time 0.0006)", q);
        }
        mk_cut_free(&o);
    }
    { /* snapping: a cut 2 um off ring 50 of the left leg: the ring's vertices go onto the plane, the loop through them */
        const double zr = 0.1 * 3.0 * 50 / (M - 1);
        const double Ps[3] = {-0.05, 0, zr + 2e-6}, Ns[3] = {0, 0, 1}, Rr[1] = {0.02};
        const int rs = mk_cut_loops(V, nv, T, nt, 1, Ps, Ns, Rr, &om, &o);
        double rel = 1, dv = 1, moved = 0;
        int ok = 0, za = 0;
        if (!rs) {
            ok = pieces(&o, vtot, &rel, &dv, NULL);
            for (int g = 0; g < o.nreg; g++) { int *TT, m; mk_cut_piece(&o, g, &TT, &m); za += minshape(o.V, TT, m) < 1e-6; free(TT); }
            for (int i = 0; i < o.nsnapped; i++) { const int v = o.snapped[i]; moved = fmax(moved, hypot(hypot(o.V[3 * v] - V[3 * v], o.V[3 * v + 1] - V[3 * v + 1]), o.V[3 * v + 2] - V[3 * v + 2])); }
        }
        CHECK(!rs && o.nreg == 2 && ok && za == 0 && rel < 1e-12 && dv < 1e-6 && o.loopn[0] == 2 * K && o.nv == nv && o.nsnapped == K && moved < om.snap,
              "a cut 2 um off a ring snaps onto it: rc %d, regions %d, closed %d, no sliver %d, volume %.1e relative (the input's %.1e), loop %d steps, %d new vertices, %d snapped, moved %.2g",
              rs, o.nreg, ok, za == 0, rel, dv, rs ? 0 : o.loopn[0], rs ? -1 : o.nv - nv, o.nsnapped, moved);
        const double off = rs ? 1 : capoff(&o, Ns);
        CHECK(!rs && off < 1e-15, "the snapped ring lies on the plane: %.1e at most", off);
        const double ns[3] = {0, 0, 0x1p-600};
        mk_cut_out small;
        const int sr = mk_cut_loops(V, nv, T, nt, 1, Ps, ns, Rr, &om, &small);
        CHECK(!rs && !sr && o.nsnapped == K && small.nsnapped == K && o.nv == small.nv &&
              !memcmp(small.V, o.V, 3 * (size_t)o.nv * sizeof *o.V),
              "snapped ring with the normal scaled by 2^-600: status %d, %d vertices snapped onto the same plane", sr, small.nsnapped);
        mk_cut_free(&small);
        mk_cut_free(&o);
    }
    { /* the refusals on the U tube */
        const double Rs[3] = {0.005, 0.02, 0.02};
        int n = mk_cut_loops(V, nv, T, nt, 3, P, N, Rs, &om, &o);
        CHECK(n == MK_CUT_FAR && o.bad == 0 && !o.V && !o.T, "a search radius under the tube's: MK_CUT_FAR, out empty (%s)", o.reason);
        mk_cut_free(&o);
        const double P2[6] = {-0.05, 0, 0.05, -0.05, 0, 0.051}, N2[6] = {0, 0, 1, 0.6, 0, 0.8}, R2[2] = {0.02, 0.02};
        n = mk_cut_loops(V, nv, T, nt, 2, P2, N2, R2, &om, &o);
        CHECK(n == MK_CUT_CROSS && o.bad == 1, "two crossing cuts: MK_CUT_CROSS (%s)", o.reason);
        mk_cut_free(&o);
        const double P3[3] = {0.5, 0.5, 0.5};
        n = mk_cut_loops(V, nv, T, nt, 1, P3, N, R, &om, &o);
        CHECK(n == MK_CUT_NOLOOP, "a point off the mesh: MK_CUT_NOLOOP (%s)", o.reason);
        mk_cut_free(&o);
        n = mk_cut_clip(V, nv, T, nt, 1, P3, N, &om, &o);
        CHECK(n == MK_CUT_NOLOOP, "a clip plane that misses the mesh: MK_CUT_NOLOOP (%s)", o.reason);
        mk_cut_free(&o);
        const int t0 = T[0];
        T[0] = nv;
        n = mk_cut_loops(V, nv, T, nt, 1, P, N, R, &om, &o);
        T[0] = t0;
        const double v0 = V[1];
        V[1] = NAN;
        const int n2 = mk_cut_loops(V, nv, T, nt, 1, P, N, R, &om, &o);
        V[1] = v0;
        const double Z[3] = {0, 0, 0};
        const int n3 = mk_cut_loops(V, nv, T, nt, 1, P, Z, R, &om, &o);
        const int n4 = mk_cut_clip(V, nv, T, nt, 0, P, N, &om, &o);
        CHECK(n == -1 && n2 == -1 && n3 == -1 && n4 == -1, "bad arguments: an index out of range %d, a NaN coordinate %d, a zero normal %d, no cut %d (all -1)", n, n2, n3, n4);
        n = mk_cut_loops(V, nv, T, nt - 1, 1, P, N, R, &om, &o);
        CHECK(n == MK_CUT_OPEN, "a triangle dropped: MK_CUT_OPEN (%s)", o.reason);
        mk_cut_free(&o);
    }
    { /* a cone (radius 0.2 + 0.5 z): at P its loop reaches 0.002 past rmax, one step down it passes */
        tm_mesh c = {0};
        tube(&c, 40, K, 0.2, 0.5, 1);
        outward(&c);
        const double Pc[3] = {0, 0, 0.5035}, Nc[3] = {0, 0, 1}, Rc[1] = {0.2 + 0.5 * 0.5035 - 0.002};
        const int rc = mk_cut_loops(c.V, c.nv, c.T, c.nt, 1, Pc, Nc, Rc, &o1, &o);
        const double want = Pc[2] + (-1 * 1) * o1.step * 1.0;
        CHECK(rc == 0 && o.Pc[2] == want && o.Pc[0] == 0 && o.Pc[1] == 0 && o.loopr[0] <= Rc[0], "a cone: the plane moved one step down to pass rmax: rc %d, Pc z %.6f (want %.6f), loop %.5f <= %.5f", rc, rc ? 0 : o.Pc[2], want, rc ? 0 : o.loopr[0], Rc[0]);
        mk_cut_free(&o);
        tm_free(&c);
    }
    { /* the same cone, shift 0.6 of a step: no whole step fits in shift, so the plane may not move and the cut is refused */
        tm_mesh c = {0};
        tube(&c, 40, K, 0.2, 0.5, 1);
        outward(&c);
        const double Pc[3] = {0, 0, 0.5035}, Nc[3] = {0, 0, 1}, Rc[1] = {0.2 + 0.5 * 0.5035 - 0.002};
        mk_cut_opts os = o1;
        os.shift = 0.6 * os.step;
        const int rc = mk_cut_loops(c.V, c.nv, c.T, c.nt, 1, Pc, Nc, Rc, &os, &o);
        CHECK(rc == MK_CUT_FAR, "a cone, shift 0.6 of a step: refused, not moved a step past shift: rc %d (want %d), Pc z %.6f", rc, MK_CUT_FAR, rc ? Pc[2] : o.Pc[2]);
        mk_cut_free(&o);
        tm_free(&c);
    }
    { /* ear clipping of a triangle with three points along each side (collinear to rounding): it used to find no ear */
        const double C[3][2] = {{0.62771525095162328, 0.13010466858942163}, {-0.09252613225740336, 0.097665699433785863}, {-0.032775963062944724, -1.2495572287837899}};
        double q[12][2];
        int tri[10][3], n = 0;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 4; j++) q[n][0] = C[i][0] + j / 4.0 * (C[(i + 1) % 3][0] - C[i][0]), q[n][1] = C[i][1] + j / 4.0 * (C[(i + 1) % 3][1] - C[i][1]), n++;
        const int rc = mk_cut_ears_(12, (const double (*)[2])q, tri);
        double a = 0, worst = INFINITY;
        int used[12] = {0}, all = 1;
        for (int t = 0; !rc && t < 10; t++) {
            const double *x = q[tri[t][0]], *y = q[tri[t][1]], *z = q[tri[t][2]];
            const double tw = (y[0] - x[0]) * (z[1] - x[1]) - (y[1] - x[1]) * (z[0] - x[0]);
            a += tw / 2, worst = fmin(worst, tw);
            for (int j = 0; j < 3; j++) used[tri[t][j]] = 1;
        }
        for (int i = 0; i < 12; i++) all &= used[i];
        const double want = ((C[1][0] - C[0][0]) * (C[2][1] - C[0][1]) - (C[1][1] - C[0][1]) * (C[2][0] - C[0][0])) / 2;
        CHECK(!rc && fabs(a - want) < 1e-14 && worst > 0 && all, "ear clipping, a triangle with three points a side: rc %d (0: clipped), area %.15g of %.15g, every corner used %d, no triangle turned %d", rc, a, want, all, worst > 0);
    }
    { /* a ball clipped: one plane, two halves; then three planes, four pieces */
        tm_mesh b = {0};
        const double c0[3] = {0, 0, 0};
        tm_sphere(&b, 1, c0, 4);
        outward(&b);
        const double vb = tm_volume(b.V, b.T, b.nt);
        const double Pb[9] = {0, 0, 0.1234567, 0, 0, -0.5, 0, 0, 0.6}, Nb[9] = {0, 0, 1, 0, 0, 1, 0, 0, 1};
        int rc = mk_cut_clip(b.V, b.nv, b.T, b.nt, 1, Pb, Nb, &o1, &o);
        double rel = 1, dv = 1;
        int ok = !rc && pieces(&o, vb, &rel, &dv, "cut_ball");
        int plus = 1;
        if (!rc) for (int t = 0; t < o.nt; t++) for (int j = 0; j < 3; j++) { const int v = o.T[3 * t + j]; if (v < b.nv && o.V[3 * v + 2] > Pb[2] + o1.snap) plus &= o.reg[t] == o.side[1]; }
        CHECK(ok && o.nloop == 1 && o.nreg == 2 && rel < 1e-12 && plus && caps_shared(&o), "a ball clipped by one plane: rc %d, loops %d, pieces %d, closed and outward, volumes %.1e relative, the + piece above it", rc, o.nloop, o.nreg, rel);
        CHECK(!rc && dv < o1.snap * 4 * T_PI / vb && o.nsnapped > 0, "its %d snapped vertices (snap %g) moved the volume by %.1e of it, under snap times the area over the volume", o.nsnapped, o1.snap, dv);
        mk_cut_free(&o);
        rc = mk_cut_clip(b.V, b.nv, b.T, b.nt, 3, Pb, Nb, &o1, &o);
        ok = !rc && pieces(&o, vb, &rel, &dv, NULL);
        CHECK(ok && o.nloop == 3 && o.nreg == 4 && rel < 1e-12 && caps_shared(&o), "a ball clipped by three planes in one call: rc %d, loops %d, pieces %d, volumes %.1e relative", rc, o.nloop, o.nreg, rel);
        mk_cut_free(&o);
        /* the ball wound inward: the pieces follow it */
        for (int t = 0; t < b.nt; t++) { const int x = b.T[3 * t + 1]; b.T[3 * t + 1] = b.T[3 * t + 2], b.T[3 * t + 2] = x; }
        rc = mk_cut_clip(b.V, b.nv, b.T, b.nt, 1, Pb, Nb, &o1, &o);
        int inw = !rc && o.nreg == 2;
        double vs = 0;
        for (int g = 0; inw && g < o.nreg; g++) {
            int *TT, m;
            mk_cut_piece(&o, g, &TT, &m);
            const double v = vol(o.V, TT, m);
            inw &= oriented(TT, m, o.nv) && v < 0;
            vs += v;
            free(TT);
        }
        const double vsplit = rc ? 1 : vol(o.V, o.T, o.nt);
        CHECK(inw && fabs(vs - vsplit) < 1e-12 * fabs(vsplit) && caps_shared(&o), "the ball wound inward, clipped: rc %d, pieces %d, each wound one way and inward, volumes %.1e relative", rc, o.nreg, fabs(vs - vsplit) / fabs(vsplit));
        mk_cut_free(&o);
        tm_free(&b);
    }
    { /* a torus (R 1, r 0.3) */
        tm_mesh t = {0};
        tm_torus(&t, 1, 0.3, 48, 24);
        outward(&t);
        const double vt = tm_volume(t.V, t.T, t.nt);
        const double Pt[3] = {0.0123, 0, 0}, Nt[3] = {1, 0, 0};
        int rc = mk_cut_clip(t.V, t.nv, t.T, t.nt, 1, Pt, Nt, &o1, &o);
        double rel = 1, dv = 1;
        int ok = !rc && pieces(&o, vt, &rel, &dv, "cut_torus");
        CHECK(ok && o.nloop == 2 && o.nreg == 2 && rel < 1e-12 && dv < 1e-12 && caps_shared(&o), "a torus clipped through its axis: rc %d, loops %d, pieces %d (two halves, each with two caps), volumes %.1e relative", rc, o.nloop, o.nreg, rel);
        int nnew;
        CHECK(!rc && srcmap(&o, t.V, t.T, t.nt, &nnew) && nnew > 0, "its source map: %d new vertices bit for bit", rc ? 0 : nnew);
        if (!rc && tm_dir) { /* the negative control for meshcheck: a half with its + side cap not reversed */
            int *TT, m;
            const int g = o.side[1];
            mk_cut_piece(&o, g, &TT, &m);
            unsigned char *used = calloc((size_t)o.nv, 1);
            for (int i = 0; i < 3 * m; i++) used[TT[i]] = 1;
            int n0 = 0;
            for (int q = 0; q < o.nt; q++) n0 += o.reg[q] == g;
            for (int q = n0; q < m; q++) { const int x = TT[3 * q + 1]; TT[3 * q + 1] = TT[3 * q + 2], TT[3 * q + 2] = x; }
            tm_write("cut_flip", o.V, o.nv, TT, m, used);
            free(used), free(TT);
        }
        mk_cut_free(&o);
        const double Pl[3] = {0.0123, 1, 0}, Rl[1] = {0.5};
        rc = mk_cut_loops(t.V, t.nv, t.T, t.nt, 1, Pl, Nt, Rl, &o1, &o);
        CHECK(rc == MK_CUT_REGIONS, "one loop of the two through its axis does not separate: MK_CUT_REGIONS (%s)", o.reason);
        mk_cut_free(&o);
        const double Pe[3] = {0, 0, 0.0123}, Ne[3] = {0, 0, 1};
        rc = mk_cut_clip(t.V, t.nv, t.T, t.nt, 1, Pe, Ne, &o1, &o);
        CHECK(rc == MK_CUT_NESTED && o.bad == 0, "a torus clipped through its equator (its inner loop inside its outer): MK_CUT_NESTED (%s)", o.reason);
        mk_cut_free(&o);
        tm_free(&t);
    }
    { /* the snap where moving onto the plane would change the cut: snap 0.001 */
        mk_cut_opts os = o1;
        os.snap = 0.001;
        tm_mesh t = {0};
        tm_torus(&t, 1, 0.3, 48, 24);
        outward(&t);
        /* a plane 0.0005 off the torus's inner equator vertex (0.7, 0, 0), a saddle: on the plane, the loop's two passes
           beside it would meet at it */
        int sv = -1;
        for (int i = 0; i < t.nv; i++) if (fabs(t.V[3 * i] - 0.7) < 1e-12 && fabs(t.V[3 * i + 1]) < 1e-12 && fabs(t.V[3 * i + 2]) < 1e-12) sv = i;
        const double Ps[3] = {0.7005, 0, 0}, Ns[3] = {1, 0, 0};
        int rc = mk_cut_clip(t.V, t.nv, t.T, t.nt, 1, Ps, Ns, &os, &o);
        double rel = 1, dv = 1;
        int ok = !rc && pieces(&o, tm_volume(t.V, t.T, t.nt), &rel, &dv, NULL), listed = 0;
        for (int i = 0; !rc && i < o.nsnapped; i++) listed |= o.snapped[i] == sv;
        CHECK(sv >= 0 && ok && o.nloop == 1 && o.nreg == 2 && rel < 1e-12 && !listed && caps_shared(&o),
              "a plane %.4f off a saddle vertex (snap %g): it keeps its place, the loop passes it on both sides: rc %d, loops %d, pieces %d, closed, volumes %.1e (%s)", 0.0005, os.snap, rc, o.nloop, o.nreg, rel, rc ? o.reason : "ok");
        mk_cut_free(&o);
        tm_free(&t);
        /* a plane 0.0005 inside a ball's vertex, every neighbour on the far side: a dimple thinner than snap, not cut */
        tm_mesh b = {0};
        const double c0[3] = {0, 0, 0};
        tm_sphere(&b, 1, c0, 3);
        outward(&b);
        const double *v0 = b.V, Pd[3] = {0.9995 * v0[0], 0.9995 * v0[1], 0.9995 * v0[2]}, Nd[3] = {-v0[0], -v0[1], -v0[2]};
        rc = mk_cut_clip(b.V, b.nv, b.T, b.nt, 1, Pd, Nd, &os, &o);
        CHECK(rc == MK_CUT_NOLOOP, "a plane 0.0005 short of a ball's vertex, all its neighbours beyond it: no loop, MK_CUT_NOLOOP (%s)", o.reason);
        mk_cut_free(&o);
        tm_free(&b);
    }
    { /* a small closed tube inside a big one (two pieces): the probe */
        static double V2[3 * 2 * (K * 20 + 2)];
        static int T2[3 * 2 * (2 * K * 20 + 2 * K)];
        int n2 = 0, t2 = 0;
        for (int c = 0; c < 2; c++) {
            const double rr = c ? 0.005 : 0.03, x0 = c ? 0.015 : 0, z0 = c ? 0.02 : 0, z1 = c ? 0.08 : 0.1;
            const int b = n2;
            for (int i = 0; i < 20; i++) for (int j = 0; j < K; j++) { const double a = 2 * T_PI * j / K; V2[3 * n2] = x0 + rr * cos(a), V2[3 * n2 + 1] = rr * sin(a), V2[3 * n2 + 2] = z0 + (z1 - z0) * i / 19; n2++; }
            const int pa = n2, pb = n2 + 1;
            V2[3 * n2] = x0, V2[3 * n2 + 1] = 0, V2[3 * n2 + 2] = z0 - rr; n2++;
            V2[3 * n2] = x0, V2[3 * n2 + 1] = 0, V2[3 * n2 + 2] = z1 + rr; n2++;
            for (int i = 0; i + 1 < 20; i++) for (int j = 0; j < K; j++) {
                const int a = b + i * K + j, bb = b + i * K + (j + 1) % K, cc = b + (i + 1) * K + (j + 1) % K, d = b + (i + 1) * K + j;
                T2[3 * t2] = a, T2[3 * t2 + 1] = bb, T2[3 * t2 + 2] = cc, t2++; T2[3 * t2] = a, T2[3 * t2 + 1] = cc, T2[3 * t2 + 2] = d, t2++;
            }
            for (int j = 0; j < K; j++) { T2[3 * t2] = pa, T2[3 * t2 + 1] = b + (j + 1) % K, T2[3 * t2 + 2] = b + j, t2++; T2[3 * t2] = pb, T2[3 * t2 + 1] = b + 19 * K + j, T2[3 * t2 + 2] = b + 19 * K + (j + 1) % K, t2++; }
        }
        mk_cut_probe pr;
        const int ri = mk_cut_probe_init(&pr, V2, n2, T2, t2, &om);
        double rl, ar;
        int m, nest;
        const double pz[3] = {-0.015, 0, 0.05}, nz[3] = {0, 0, 1}, pin[3] = {0.015, 0, 0.05}, far[3] = {-0.02, 0.01, 0.05};
        const int r1 = mk_cut_probe_loop(&pr, pz, nz, &rl, &ar, &m, &nest);
        const int in1 = mk_cut_probe_inside(&pr, pin), in2 = mk_cut_probe_inside(&pr, far);
        CHECK(!ri && !r1 && nest == 1 && in1 && in2, "the probe: a loop round a point between the tubes holds the small tube's loop: rc %d, nested %d (loop %.1f mm), both points inside it", r1, nest, rl * 1e3);
        const int r2 = mk_cut_probe_loop(&pr, pin, nz, &rl, &ar, &m, &nest);
        const int in3 = mk_cut_probe_inside(&pr, pin), in4 = mk_cut_probe_inside(&pr, far);
        CHECK(!r2 && nest == 0 && rl < 0.006 && in3 && !in4, "a loop round the small tube's own axis: rc %d, nested %d (loop %.1f mm), its centre inside, the far point not", r2, nest, rl * 1e3);
        const int r3 = mk_cut_probe_loop(&pr, P, nz, &rl, &ar, &m, &nest);
        CHECK(r3 == 1, "a probe plane round a point outside every loop: 1");
        const double Pn[3] = {-0.015, 0, 0.05}, Rn[1] = {0.05};
        const int r4 = mk_cut_loops(V2, n2, T2, t2, 1, Pn, nz, Rn, &om, &o);
        CHECK(r4 == MK_CUT_NESTED && o.bad == 0, "mk_cut_loops there: MK_CUT_NESTED (%s)", o.reason);
        mk_cut_free(&o);
        mk_cut_probe_free(&pr);
        int *TT, mm;
        CHECK(mk_cut_piece(&o, 0, &TT, &mm) == -1 && !TT, "mk_cut_piece of an empty result: -1");
    }
    { /* a closed tube whose cross-section is a figure eight (the surface crosses itself): its loop is not simple */
        tm_mesh f = {0};
        for (int i = 0; i < 20; i++)
            for (int j = 0; j < K; j++) { const double a = 2 * T_PI * (j + 0.5) / K; tm_vert(&f, cos(a), sin(a) * cos(a), i / 19.0); }
        const int q0 = tm_vert(&f, 0.5, 0.2, -0.3), q1 = tm_vert(&f, 0.5, 0.2, 1.3);
        for (int i = 0; i + 1 < 20; i++)
            for (int j = 0; j < K; j++) {
                const int a = i * K + j, b = i * K + (j + 1) % K, c = (i + 1) * K + (j + 1) % K, d = (i + 1) * K + j;
                tm_tri(&f, a, b, c), tm_tri(&f, a, c, d);
            }
        for (int j = 0; j < K; j++) tm_tri(&f, q0, (j + 1) % K, j), tm_tri(&f, q1, 19 * K + j, 19 * K + (j + 1) % K);
        const double Pf[3] = {0.5, 0.2, 0.5123}, Nf[3] = {0, 0, 1};
        const int rc = mk_cut_clip(f.V, f.nv, f.T, f.nt, 1, Pf, Nf, &o1, &o);
        CHECK(rc == MK_CUT_CAP && o.bad == 0, "a tube of figure-eight section (crossing itself) clipped: MK_CUT_CAP (%s)", o.reason);
        mk_cut_free(&o);
        tm_free(&f);
    }
    { /* never a piece left open: a snap large against the edges near the cut is refused (MK_CUT_SPLIT), not returned open */
        tm_mesh c = {0};
        tube(&c, 20, 24, 0.2, 0.3, 1), outward(&c);
        mk_cut_opts ob;
        mk_cut_defaults(&ob, 1);
        ob.snap = 0.055, ob.shift = 0.01, ob.step = 0.001;
        const double P[3] = {0, 0, 0.262}, N[3] = {0.3, 0.1, 1};
        mk_cut_out o;
        const int rc = mk_cut_clip(c.V, c.nv, c.T, c.nt, 1, P, N, &ob, &o);
        CHECK(rc == MK_CUT_SPLIT && o.nreg == 0, "a snap of 0.055 against edges of about 0.05: refused MK_CUT_SPLIT (%d), not returned open: %s", rc, o.reason);
        if (rc == 0) mk_cut_free(&o);
        /* one triangle wound the other way round: not consistently wound, MK_CUT_OPEN */
        const int x = c.T[3 * 7 + 1];
        c.T[3 * 7 + 1] = c.T[3 * 7 + 2], c.T[3 * 7 + 2] = x;
        const double P2[3] = {0, 0, 0.5}, N2[3] = {0, 0, 1};
        const int r2 = mk_cut_clip(c.V, c.nv, c.T, c.nt, 1, P2, N2, &o1, &o);
        CHECK(r2 == MK_CUT_OPEN, "one triangle flipped: refused MK_CUT_OPEN (%d): %s", r2, o.reason);
        if (r2 == 0) mk_cut_free(&o);
        tm_free(&c);
    }
    probe_rows();
    hole_rows();
    hole_refusals();
    recut_shared_wall();
    return wrong;
}
