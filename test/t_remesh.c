/* An unevenly sampled sphere, a block with twelve creases and a square with an open rim and two caller-marked edges.
   Length statistics use each undirected edge once. Distances search all faces, independently of the projection tree.
   Fixture dimensions, target lengths and tolerances below are MADE UP. */
#include "../include/mk_refit.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static _Atomic long allocation, fail_at;
static void *test_alloc(size_t n) { return ++allocation == fail_at ? NULL : malloc(n); }
[[maybe_unused]] static void *test_calloc(size_t n, size_t s) { return ++allocation == fail_at ? NULL : calloc(n, s); }
[[maybe_unused]] static void *test_realloc(void *p, size_t n) { return ++allocation == fail_at ? NULL : realloc(p, n); }
#define malloc test_alloc
#define calloc test_calloc
#define realloc test_realloc
#include "../include/mk_remesh.h"
#undef malloc
#undef calloc
#undef realloc
#include "t.h"
#include "tmesh.h"
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct { const double *v; const int *t; int nv, nt; } surface;
typedef struct { int a, b, count, direction; } edge;
typedef struct { edge *e; int ne, rim, manifold, valence_error; double mean, cv, angle; } quality;

static surface input_mesh(const tm_mesh *m) { return (surface){m->V, m->T, m->nv, m->nt}; }
static surface output_mesh(const mk_gmesh *m) { return (surface){m->V, m->T, m->nv, m->nt}; }
static long crossing_pairs(surface s)
{
    mk_bvh tree;
    if (!s.v || !s.t || s.nt <= 0 || mk_bvh_build(&tree, s.v, s.t, s.nt)) return -1;
    long pairs = mk_bvh_crossings(&tree, NULL);
    mk_bvh_free(&tree);
    return pairs;
}
static double distance(const double *p, const double *q)
{
    double x = p[0] - q[0], y = p[1] - q[1], z = p[2] - q[2];
    return sqrt(x*x + y*y + z*z);
}
static int order_edge(const void *x, const void *y)
{
    const edge *a = x, *b = y;
    return a->a != b->a ? a->a - b->a : a->b - b->b;
}
static quality measure(surface s)
{
    quality q = {.angle = 180};
    if (!s.v || !s.t || s.nv < 3 || s.nt < 1) return q;
    for (int i = 0; i < 3*s.nv; ++i) if (!isfinite(s.v[i])) return q;
    for (int i = 0; i < 3*s.nt; ++i) if (s.t[i] < 0 || s.t[i] >= s.nv) return q;
    q.e = malloc((size_t)(3*s.nt)*sizeof *q.e);
    int *degree = calloc((size_t)s.nv, sizeof *degree), *boundary = calloc((size_t)s.nv, sizeof *boundary);
    if (!q.e || !degree || !boundary) exit(2);
    q.manifold = 1;
    for (int i = 0; i < s.nt; ++i) {
        const int *v = s.t + 3*i;
        for (int j = 0; j < 3; ++j) {
            int a = v[j], b = v[(j + 1)%3], c = v[(j + 2)%3];
            q.e[3*i + j] = (edge){a < b ? a : b, a < b ? b : a, 1, a < b ? 1 : -1};
            double u[3], w[3];
            for (int k = 0; k < 3; ++k) {
                u[k] = s.v[3*b + k] - s.v[3*a + k];
                w[k] = s.v[3*c + k] - s.v[3*a + k];
            }
            const double n[] = {u[1]*w[2] - u[2]*w[1], u[2]*w[0] - u[0]*w[2], u[0]*w[1] - u[1]*w[0]};
            double h = sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
            double angle = atan2(h, u[0]*w[0] + u[1]*w[1] + u[2]*w[2]) * (180 / T_PI);
            if (!(h > 0)) q.manifold = 0;
            if (angle < q.angle) q.angle = angle;
        }
    }
    qsort(q.e, (size_t)(3*s.nt), sizeof *q.e, order_edge);
    for (int i = 0; i < 3*s.nt;) {
        edge e = q.e[i++];
        while (i < 3*s.nt && !order_edge(&e, &q.e[i])) {
            e.direction += q.e[i++].direction;
            ++e.count;
        }
        q.e[q.ne++] = e;
        ++degree[e.a]; ++degree[e.b];
        if (e.count == 1) {
            ++q.rim;
            boundary[e.a] = boundary[e.b] = 1;
        } else if (e.count != 2 || e.direction) q.manifold = 0;
        q.mean += distance(s.v + 3*e.a, s.v + 3*e.b);
    }
    for (int v = 0; v < s.nv; ++v) {
        int delta = degree[v] - (boundary[v] ? 4 : 6);
        q.valence_error += delta*delta;
        if (!degree[v]) q.manifold = 0;
    }
    q.mean /= q.ne;
    double sum = 0;
    for (int i = 0; i < q.ne; ++i) {
        double delta = distance(s.v + 3*q.e[i].a, s.v + 3*q.e[i].b) - q.mean;
        sum += delta*delta;
    }
    q.cv = sqrt(sum / q.ne) / q.mean;
    free(degree); free(boundary);
    return q;
}

typedef struct { double all, vertices; } distances;
static distances sample_side(surface from, surface to)
{
    distances d = {0};
    const int weights[7][3] = {{1,0,0}, {0,1,0}, {0,0,1}, {1,1,0}, {0,1,1}, {1,0,1}, {1,1,1}};
    for (int i = 0; i < from.nt; ++i) {
        const int *v = from.t + 3*i;
        for (int sample = 0; sample < 7; ++sample) {
            const int *w = weights[sample];
            double p[3];
            for (int k = 0; k < 3; ++k)
                p[k] = (w[0]*from.v[3*v[0]+k] + w[1]*from.v[3*v[1]+k] + w[2]*from.v[3*v[2]+k]) / (w[0]+w[1]+w[2]);
            double best = HUGE_VAL;
            for (int j = 0; j < to.nt; ++j) {
                const int *f = to.t + 3*j;
                double b[3], closest[3];
                double square = mk_closest_pt_tri(p, to.v + 3*f[0], to.v + 3*f[1], to.v + 3*f[2], b, closest);
                if (square < best) best = square;
            }
            double gap = sqrt(best);
            d.all = fmax(d.all, gap);
            if (sample < 3) d.vertices = fmax(d.vertices, gap);
        }
    }
    return d;
}
/* Add a point near the first corner and split the old triangle into three with the same orientation. */
static void skinny_fan(tm_mesh *m, int i, int on_sphere)
{
    int a = m->T[3*i], b = m->T[3*i+1], c = m->T[3*i+2];
    double p[3];
    for (int k = 0; k < 3; ++k)
        p[k] = (60*m->V[3*a+k] + 3*m->V[3*b+k] + m->V[3*c+k]) / 64;
    if (on_sphere) {
        double r = sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2]);
        for (int k = 0; k < 3; ++k) p[k] /= r;
    }
    int v = tm_vert(m, p[0], p[1], p[2]);
    m->T[3*i+2] = v;
    tm_tri(m, b, c, v); tm_tri(m, c, a, v);
}
/* The cell with lower-left corner at (reverse, reverse) uses the other diagonal. */
static void grid(tm_mesh *m, int n, double side, double offset, int reverse)
{
    int base = m->nv;
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i) tm_vert(m, offset + side*i/n, side*j/n, 0);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            int a = base + (n+1)*j+i, b = a+1, d = a+n+1, c = d+1;
            if (i == reverse && j == reverse) {
                tm_tri(m, a, b, d); tm_tri(m, b, c, d);
            } else {
                tm_tri(m, a, b, c); tm_tri(m, a, c, d);
            }
        }
}
/* Parameter along ab, or -1 if p is not on the segment. Endpoints and features here are binary fractions. */
static double parameter(const double *p, const double *a, const double *b)
{
    int axis = 0;
    for (int k = 1; k < 3; ++k) if (fabs(b[k]-a[k]) > fabs(b[axis]-a[axis])) axis = k;
    double t = (p[axis]-a[axis]) / (b[axis]-a[axis]);
    for (int k = 0; k < 3; ++k)
        if (fabs(p[k] - (a[k] + t*(b[k]-a[k]))) > 2e-12) return -1;
    return t >= 0 && t <= 1 ? t : -1;
}
static int chain(const mk_gmesh *m, const quality *q, const double *a, const double *b, int uses)
{
    if (!m->keep || !q->manifold) return 0;
    int v = -1;
    for (int i = 0; i < m->nv; ++i) if (!distance(m->V + 3*i, a)) v = i;
    int pieces = 0;
    while (v >= 0 && pieces <= m->nv && m->keep[v]) {
        const double *p = m->V + 3*v;
        if (!distance(p, b)) return pieces;
        double here = parameter(p, a, b);
        int next = -1;
        for (int i = 0; i < q->ne; ++i) {
            const edge e = q->e[i];
            int w = e.a == v ? e.b : (e.b == v ? e.a : -1);
            if (w >= 0 && e.count == uses && parameter(m->V + 3*w, a, b) > here) {
                if (next >= 0) return 0;
                next = w;
            }
        }
        v = next; ++pieces;
    }
    return 0;
}
static const double sides[3] = {1.5, 1, .75};
static int box_planes(const double *p, const double *q)
{
    int n = 0;
    for (int k = 0; k < 3; ++k) n += (p[k] == q[k]) && (p[k] == 0 || p[k] == sides[k]);
    return n;
}
static const int marks[2][2] = {{6,12}, {12,13}};

static void feature_rows(int which, surface in, const quality *iq, const mk_gmesh *m, const quality *q)
{
    int all = q->manifold && m->keep, segments = 0, pieces = 0;
    for (int i = 0; i < iq->ne; ++i) {
        const edge e = iq->e[i];
        const double *a = in.v + 3*e.a, *b = in.v + 3*e.b;
        if (which == 1 ? box_planes(a,b) >= 2 : e.count == 1) {
            ++segments;
            int count = chain(m, q, a, b, e.count);
            all &= count > 0;
            pieces += count;
        }
    }
    if (which == 1) {
        for (int i = 0; all && i < m->nv; ++i)
            all &= !!m->keep[i] == (box_planes(m->V + 3*i, m->V + 3*i) >= 2);
        CHECK(all && segments == 24 && pieces > segments, "block all twelve creases and eight corners");
    } else {
        CHECK(all && segments == 16, "sheet open rim follows every original segment");
        int chains = 0;
        for (int i = 0; i < 2; ++i)
            chains += chain(m, q, in.v + 3*marks[i][0], in.v + 3*marks[i][1], 2) > 0;
        int flags = q->manifold && m->keep;
        for (int i = 0; flags && i < m->nv; ++i) {
            const double *p = m->V + 3*i;
            int want = p[0] == 0 || p[0] == 1 || p[1] == 0 || p[1] == 1;
            for (int j = 0; j < 2; ++j)
                want |= parameter(p, in.v + 3*marks[j][0], in.v + 3*marks[j][1]) >= 0;
            flags &= !!m->keep[i] == want;
        }
        CHECK(chains == 2 && flags, "sheet caller marks preserve a bent interior chain");
    }
}

static uint64_t hash_bytes(uint64_t h, const void *bytes, size_t n)
{
    const unsigned char *p = bytes;
    for (size_t i = 0; i < n; ++i) h = (h ^ p[i]) * UINT64_C(1099511628211);
    return h;
}
static int same_mesh(const mk_gmesh *a, const mk_gmesh *b)
{
    return a->nv > 0 && a->nt > 0 && a->nv == b->nv && a->nt == b->nt && a->keep && b->keep
        && !memcmp(a->V, b->V, 3*(size_t)a->nv*sizeof *a->V)
        && !memcmp(a->T, b->T, 3*(size_t)a->nt*sizeof *a->T)
        && !memcmp(a->keep, b->keep, (size_t)a->nv);
}
static void repeat_row(surface in, mk_remesh_opts opts, const mk_gmesh *first, const mk_remesh_report *rep)
{
    int same = first->nv > MK_GEOM_QBLK && first->keep;
    for (int threads = 2; threads <= 4; threads *= 2) {
#ifdef _OPENMP
        omp_set_num_threads(threads);
#endif
        mk_gmesh other = {0};
        mk_remesh_report r = {0};
        int rc = mk_remesh(in.v, in.nv, in.t, in.nt, &opts, &other, &r);
        same &= rc == 0 && same_mesh(first, &other) && !memcmp(rep, &r, sizeof r);
        mk_gmesh_free(&other);
    }
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    uint64_t h = UINT64_C(14695981039346656037);
    if (first->nv && first->nt && first->keep) {
        h = hash_bytes(h, first->V, 3*(size_t)first->nv*sizeof *first->V);
        h = hash_bytes(h, first->T, 3*(size_t)first->nt*sizeof *first->T);
        h = hash_bytes(h, first->keep, (size_t)first->nv);
        h = hash_bytes(h, rep, sizeof *rep);
    }
    CHECK(same, "repeated projection batches have identical mesh, marks and report bytes");
    printf("BITS remesh %d %d %016llx\n", first->nv, first->nt, (unsigned long long)h);
}
static void shape_rows(int which)
{
    const char *names[] = {"sphere","block","sheet"};
    const char *name = names[which];
    const double h[] = {.40, .35, .21}, origin[3] = {0};
    tm_mesh m = {0};
    if (which == 0) tm_sphere(&m, 1, origin, 1);
    if (which == 1) tm_box(&m, origin, sides, 2);
    if (which == 2) grid(&m, 4, 1, 0, -1);
    int nt = m.nt;
    for (int i = 0; i < nt; i += 2) skinny_fan(&m, i, which == 0);
    mk_remesh_opts o = {.edge = h[which], .feature_angle = which == 1 ? 45 : 180, .iterations = 6};
    unsigned char *mark = NULL;
    if (which == 2) {
        if (m.nt <= 0) exit(2);
        mark = calloc(3*(size_t)m.nt, 1);
        if (!mark) exit(2);
        for (int i = 0; i < m.nt; ++i)
            for (int k = 0; k < 3; ++k)
                for (int j = 0; j < 2; ++j)
                    if (m.T[3*i+k] == marks[j][0] && m.T[3*i+(k+1)%3] == marks[j][1]) mark[3*i+k] = 1;
        o.feature = mark;
    }
    mk_gmesh result = {0};
    mk_remesh_report rep = {0};
    surface in = input_mesh(&m);
    int rc = mk_remesh(m.V, m.nv, m.T, m.nt, &o, &result, &rep);
    surface out = output_mesh(&result);
    quality before = measure(in), after = measure(out);
    CHECK(rc == 0 && after.manifold && after.cv < before.cv && after.angle > before.angle,
          "%s edges more uniform and smallest angle larger", name);
    distances forward = {HUGE_VAL,HUGE_VAL}, backward = {HUGE_VAL,HUGE_VAL};
    if (before.manifold && after.manifold) {
        forward = sample_side(in, out);
        backward = sample_side(out, in);
    }
    const double bound = which == 0 ? .12 : 2e-12;
    CHECK(fmax(forward.all, backward.all) <= bound && backward.vertices <= 2e-12,
          "%s two-way sampled distance within bound and vertices on the input", name);
    int closed = which != 2, upright = after.manifold;
    long crossings = -1;
    if (after.manifold) {
        crossings = crossing_pairs(out);
        if (closed) upright = tm_volume(out.v, out.t, out.nt) > 0;
        else for (int i = 0; i < out.nt; ++i) {
            const int *f = out.t + 3*i;
            const double *a = out.v + 3*f[0], *b = out.v + 3*f[1], *c = out.v + 3*f[2];
            upright &= (b[0]-a[0])*(c[1]-a[1]) > (b[1]-a[1])*(c[0]-a[0]);
        }
    }
    int chi = out.nv - after.ne + out.nt;
    CHECK(after.manifold && chi == (closed ? 2 : 1) && upright && crossings == 0
          && (after.rim == 0) == closed && mk_refit_open_edges(out.t, out.nt) == after.rim,
          "%s oriented topology and zero crossing pairs", name);
    if (which == 0) repeat_row(in, o, &result, &rep);
    else feature_rows(which, in, &before, &result, &after);
    printf("METRIC %s input_nv %d nt %d output_nv %d nt %d mean %.9g %.9g cv %.9g %.9g angle_deg %.9g %.9g "
           "in_out %.9g out_in %.9g vertex %.9g bound %.9g crossings %ld rim %d chi %d splits %ld collapses %ld flips %ld moved %ld\n",
           name, in.nv, in.nt, out.nv, out.nt, before.mean, after.mean, before.cv, after.cv, before.angle, after.angle,
           forward.all, backward.all, backward.vertices, bound, crossings, after.rim, chi, rep.splits, rep.collapses, rep.flips, rep.moved);
    free(mark); free(before.e); free(after.e); mk_gmesh_free(&result); tm_free(&m);
}

static void operation_rows(void)
{
    const double v[] = {0,0,0, 1,0,0, 0,1,0};
    const int t[] = {0,1,2};
    mk_remesh_opts o = {.edge = .6, .feature_angle = 180, .iterations = 4};
    mk_gmesh m = {0};
    mk_remesh_report r = {0};
    int rc = mk_remesh(v, 3, t, 1, &o, &m, &r);
    quality q = measure(output_mesh(&m));
    double longest_rim = 0;
    for (int i = 0; i < q.ne; ++i)
        if (q.e[i].count == 1) longest_rim = fmax(longest_rim, distance(m.V + 3*q.e[i].a, m.V + 3*q.e[i].b));
    CHECK(rc == 0 && r.splits > 0 && q.rim > 3 && longest_rim <= (4./3)*o.edge,
          "splitting shortens the overlong sides of one triangle");
    free(q.e); mk_gmesh_free(&m);

    tm_mesh square = {0};
    grid(&square, 4, 4, 0, -1);
    skinny_fan(&square, 2*(4+1), 0);
    o.edge = 1.15; o.iterations = 1;
    rc = mk_remesh(square.V, square.nv, square.T, square.nt, &o, &m, &r);
    CHECK(rc == 0 && !r.splits && r.collapses > 0 && m.nv < square.nv && m.nt < square.nt,
          "collapse removes the extra point in a short interior fan");
    mk_gmesh_free(&m); tm_free(&square);

    grid(&square, 8, 8, 0, 4);
    int displaced = 2*9 + 2;
    square.V[3*displaced] += .06;
    square.V[3*displaced+1] -= .03;
    q = measure(input_mesh(&square));
    rc = mk_remesh(square.V, square.nv, square.T, square.nt, &o, &m, &r);
    quality fixed = measure(output_mesh(&m));
    CHECK(rc == 0 && r.flips > 0 && !r.splits && !r.collapses && fixed.valence_error < q.valence_error,
          "flips reduce squared deviations from interior and boundary valences");
    double nearest = HUGE_VAL, zmax = 0;
    for (int i = 0; i < m.nv; ++i) {
        nearest = fmin(nearest, distance(square.V + 3*displaced, m.V + 3*i));
        zmax = fmax(zmax, fabs(m.V[3*i+2]));
    }
    CHECK(rc == 0 && r.moved > 0 && nearest > 1e-6 && nearest < .5 && zmax < 2e-12,
          "tangential relaxation moves a displaced interior point in its plane");
    free(q.e); free(fixed.e); mk_gmesh_free(&m); tm_free(&square);
}

static void field_row(void)
{
    tm_mesh grids = {0};
    grid(&grids, 2, 1, 0, -1);
    int split = grids.nv;
    grid(&grids, 2, 1, 2, -1);
    double *field = malloc((size_t)grids.nv*sizeof *field);
    if (!field) exit(2);
    for (int i = 0; i < grids.nv; ++i) field[i] = i < split ? .17 : .6;
    mk_remesh_opts o = {.edge = .4, .field = field, .feature_angle = 180, .iterations = 6};
    mk_gmesh m = {0};
    mk_remesh_report r = {0};
    int rc = mk_remesh(grids.V, grids.nv, grids.T, grids.nt, &o, &m, &r);
    quality q = measure(output_mesh(&m));
    int n[2] = {0}; double sum[2] = {0};
    for (int i = 0; i < q.ne; ++i) {
        const double *a = m.V + 3*q.e[i].a, *b = m.V + 3*q.e[i].b;
        int side = a[0] > 1.5;
        ++n[side]; sum[side] += distance(a, b);
    }
    double left = n[0] ? sum[0]/n[0] : 0, right = n[1] ? sum[1]/n[1] : 0;
    CHECK(rc == 0 && left > 0 && right > 1.5*left && n[0] > 2*n[1],
          "the length field gives the finer of two identical sheets shorter and more numerous edges");
    printf("FIELD mean %.9g %.9g edges %d %d\n", left, right, n[0], n[1]);
    free(q.e); free(field); mk_gmesh_free(&m); tm_free(&grids);
}

/* This affine function has the same linear interpolant on every original triangle. Its value at an
   updated vertex is known from coordinates alone. All long edges split at the start of a cycle. */
static double target_at(const double *p) { return .14 + .32*p[0] + .035*p[1]; }
static void affine_row(void)
{
    tm_mesh sheet = {0};
    grid(&sheet, 4, 1, 0, -1);
    double field[25];
    for (int i = 0; i < sheet.nv; ++i) field[i] = target_at(sheet.V + 3*i);
    mk_remesh_opts o = {.edge = 1, .field = field, .feature_angle = 180, .iterations = 1};
    mk_gmesh first = {0}, second = {0};
    mk_remesh_report r1 = {0}, r2 = {0};
    int one = mk_remesh(sheet.V, sheet.nv, sheet.T, sheet.nt, &o, &first, &r1);
    o.iterations = 2;
    int two = mk_remesh(sheet.V, sheet.nv, sheet.T, sheet.nt, &o, &second, &r2);
    quality q = measure(output_mesh(&first));
    long expected = 0;
    double margin = HUGE_VAL;
    for (int i = 0; i < q.ne; ++i) {
        const double *a = first.V + 3*q.e[i].a, *b = first.V + 3*q.e[i].b;
        double excess = distance(a,b) - (4./3)*(.5*(target_at(a)+target_at(b)));
        expected += excess > 0;
        margin = fmin(margin, fabs(excess));
    }
    CHECK(!one && !two && !r2.stopped && r1.moved > 0 && expected > 0 && margin > 1e-12 && r2.splits-r1.splits == expected,
          "second-cycle splits follow the affine target at relocated vertices");
    printf("AFFINE predicted %ld splits %ld threshold_margin %.9g\n", expected, r2.splits-r1.splits, margin);
    free(q.e); mk_gmesh_free(&first); mk_gmesh_free(&second); tm_free(&sheet);
}

static void fan(double *v, int *t, int base, double dz)
{
    const double points[5][3] = {{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0},{.5,0,1}};
    for (int i = 0; i < 5; ++i) {
        memcpy(v + 3*i, points[i], 3*sizeof *v);
        v[3*i+2] += dz;
    }
    for (int i = 0; i < 4; ++i) {
        t[3*i] = base+4; t[3*i+1] = base+i; t[3*i+2] = base+(i+1)%4;
    }
}
static void nearby_rows(void)
{
    int apart = 1;
    for (int exponent = -800; exponent <= 800; exponent += 800) {
        double v[30]; int t[24];
        fan(v,t,0,0); fan(v+15,t+12,5,1./16);
        for (int i = 0; i < 30; ++i) v[i] = scalbn(v[i],exponent);
        mk_remesh_opts o = {.edge = scalbn(1.625,exponent), .feature_angle = 180, .iterations = 1};
        mk_gmesh m = {0};
        mk_remesh_report r = {0};
        int rc = mk_remesh(v,10,t,8,&o,&m,&r);
        int moved = !rc && m.nv == 10 && r.moved == 2 && !r.stopped;
        if (moved) {
            for (int i = 0; i < 30; ++i) m.V[i] = scalbn(m.V[i],-exponent);
            moved = m.V[12] != .5 && fabs(m.V[27]-m.V[12]) < 1e-14
                && fabs(m.V[28]-m.V[13]) < 1e-14 && fabs((m.V[29]-m.V[14])-1./16) < 1e-14
                && crossing_pairs(output_mesh(&m)) == 0;
        }
        apart &= moved;
        mk_gmesh_free(&m);
    }
    CHECK(apart, "projections on two nearby patches keep their separation at three binary scales");

    /* Close the fan with four triangles, then place a second closed surface just inside the peak. */
    double v[30]; int t[36];
    fan(v,t,0,0);
    v[15] = v[16] = v[17] = 0;
    const double tetra[] = {.46875,-.03125,.59375, .53125,-.03125,.59375, .5,.03125,.59375, .5,0,.75};
    const int faces[] = {6,8,7, 6,7,9, 7,8,9, 8,6,9};
    memcpy(v+18,tetra,sizeof tetra); memcpy(t+24,faces,sizeof faces);
    unsigned char mark[36] = {0};
    for (int i = 0; i < 4; ++i) {
        mark[3*i+1] = 1;
        t[12+3*i] = 5; t[13+3*i] = (i+1)%4; t[14+3*i] = i;
    }
    memset(mark+24,1,12);
    mk_remesh_opts o = {.edge = 1.625, .feature_angle = 180, .iterations = 1, .feature = mark};
    mk_gmesh m = {0};
    mk_remesh_report r = {0};
    int rc = mk_remesh(v,10,t,12,&o,&m,&r);
    int same = !rc && m.nv == 10 && m.nt == 12 && !memcmp(m.V,v,sizeof v) && !memcmp(m.T,t,sizeof t);
    long crossed = crossing_pairs(output_mesh(&m));
    CHECK(same && r.stopped && !r.splits && !r.collapses && !r.flips && !r.moved && crossed == 0
          && mk_refit_open_edges(t,12) == 0 && crossing_pairs((surface){v,t,10,12}) == 0
          && mk_refit_open_edges(m.T,m.nt) == 0,
          "a cycle that would cross a second closed surface returns the preceding mesh and counts");
    printf("ROLLBACK unchanged %d stopped %ld moved %ld crossings %ld\n", same, r.stopped, r.moved, crossed);
    mk_gmesh_free(&m);
}

static void right_angle_row(void)
{
    /* The shared side is the only long edge. Its midpoint has four unit-length spokes whose
       tangential mean is zero. Its feature flag distinguishes the two sides of the threshold. */
    const double v[] = {0,0,0, 2,0,0, 1,1,0, 1,0,1}, mid[] = {1,0,0};
    const int t[] = {0,1,2, 1,0,3};
    int ok = 1;
    for (int crease = 0; crease < 2; ++crease) {
        mk_remesh_opts o = {.edge = 1.1, .feature_angle = crease ? nextafter(90.,0.) : 90., .iterations = 1};
        mk_gmesh m = {0};
        mk_remesh_report r = {0};
        int rc = mk_remesh(v,4,t,2,&o,&m,&r);
        int found = 0;
        for (int i = 0; i < m.nv; ++i) {
            if (distance(m.V+3*i,mid) <= 2e-12 && m.keep && !!m.keep[i] == crease) ++found;
        }
        ok &= !rc && r.splits == 1 && found == 1;
        mk_gmesh_free(&m);
    }
    CHECK(ok, "a right-angle crease is selected only below a ninety-degree threshold");
}

static const double triangle_v[] = {0,0,0, 1,0,0, 0,1,0};
static const int triangle_t[] = {0,1,2};
/* A previous, owned result makes a write on a refused call visible. */
static int refuses(const double *v, int nv, const int *t, int nt, const mk_remesh_opts *o, long failing)
{
    mk_gmesh m = {.nv = 3, .nt = 1};
    m.V = malloc(sizeof triangle_v); m.T = malloc(sizeof triangle_t); m.keep = malloc(3);
    if (!m.V || !m.T || !m.keep) exit(2);
    memcpy(m.V, triangle_v, sizeof triangle_v); memcpy(m.T, triangle_t, sizeof triangle_t);
    memset(m.keep, 1, 3);
    const mk_gmesh old = m;
    mk_remesh_report r, saved;
    memset(&r, 0x53, sizeof r); memcpy(&saved, &r, sizeof r);
    allocation = 0; fail_at = failing;
    int rc = mk_remesh(v, nv, t, nt, o, &m, &r);
    fail_at = 0;
    int kept = rc < 0 && m.nv == old.nv && m.nt == old.nt && m.V == old.V && m.T == old.T && m.keep == old.keep
        && !memcmp(m.V, triangle_v, sizeof triangle_v) && !memcmp(m.T, triangle_t, sizeof triangle_t)
        && m.keep[0] == 1 && m.keep[1] == 1 && m.keep[2] == 1 && !memcmp(&r, &saved, sizeof r);
    mk_gmesh_free(&m);
    return kept;
}
static void contract_rows(void)
{
    mk_remesh_opts o = {.edge = 1, .feature_angle = 180, .iterations = 0};
    mk_gmesh m = {0};
    mk_remesh_report r = {0};
    allocation = 0;
    int rc = mk_remesh(triangle_v, 3, triangle_t, 1, &o, &m, &r);
    long calls = allocation;
    int copy = !rc && m.nv == 3 && m.nt == 1 && m.keep && m.V != triangle_v && m.T != triangle_t;
    if (copy) {
        rc = mk_remesh(m.V, m.nv, m.T, m.nt, &o, &m, &r);
        copy = !rc && m.nv == 3 && m.nt == 1 && m.keep
            && !memcmp(m.V, triangle_v, sizeof triangle_v) && !memcmp(m.T, triangle_t, sizeof triangle_t)
            && m.keep[0] && m.keep[1] && m.keep[2] && !r.splits && !r.collapses && !r.flips && !r.moved;
    }
    CHECK(copy, "zero iterations return an owned copy and permit replacement from its own arrays");
    mk_gmesh_free(&m);
    int first = refuses(triangle_v,3,triangle_t,1,&o,1);
    int last = refuses(triangle_v,3,triangle_t,1,&o,calls);
    CHECK(calls > 1 && first && last, "early and late allocation refusals preserve an owned result and report");
    int params = 1;
    o.edge = 0; params &= refuses(triangle_v,3,triangle_t,1,&o,0);
    o.edge = HUGE_VAL; params &= refuses(triangle_v,3,triangle_t,1,&o,0);
    o.edge = 1; o.feature_angle = -1; params &= refuses(triangle_v,3,triangle_t,1,&o,0);
    o.feature_angle = NAN; params &= refuses(triangle_v,3,triangle_t,1,&o,0);
    o.feature_angle = 180; o.iterations = -1; params &= refuses(triangle_v,3,triangle_t,1,&o,0);
    o.iterations = 0; o.field = (const double[]){1,1,NAN}; params &= refuses(triangle_v,3,triangle_t,1,&o,0);
    o.field = NULL;
    CHECK(params, "bad target, angle, field and iteration requests refuse without changing the result");
    int faces = refuses(triangle_v,3,(const int[]){0,1,3},1,&o,0)
        && refuses(triangle_v,3,(const int[]){0,0,1},1,&o,0)
        && refuses(triangle_v,3,(const int[]){0,1,2, 0,1,2},2,&o,0)
        && refuses((const double[]){0,0,0, 1,0,0, 2,0,0},3,triangle_t,1,&o,0)
        && refuses((const double[]){NAN,0,0, 1,0,0, 0,1,0},3,triangle_t,1,&o,0);
    CHECK(faces, "invalid indices, repeated or flat faces and nonfinite vertices refuse atomically");
    const double pinched[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1, -1,0,0, 0,-1,0, 0,0,-1};
    const int pinch_t[] = {0,2,1,0,1,3,0,3,2,1,2,3, 0,4,5,0,6,4,0,5,6,4,6,5};
    CHECK(refuses(pinched,7,pinch_t,8,&o,0), "two closed tetrahedra meeting only at a vertex refuse");
    const double x[] = {0,0,0, 2,0,0, 0,2,0, .5,.5,-1, .5,.5,1, 1.5,1.5,1};
    const int xt[] = {0,1,2,3,4,5};
    long crossed = crossing_pairs((surface){x,xt,6,2});
    CHECK(crossed == 1 && refuses(x,6,xt,2,&o,0), "one known crossing pair refuses even with zero iterations");
}

int main(void)
{
#ifdef _OPENMP
    omp_set_dynamic(0);
    omp_set_num_threads(1);
#endif
    for (int shape = 0; shape < 3; ++shape) shape_rows(shape);
    operation_rows();
    field_row();
    affine_row();
    nearby_rows();
    right_angle_row();
    contract_rows();
    return wrong;
}
