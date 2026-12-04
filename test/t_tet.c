/* Tetrahedral volumes, angles, face pairs and refusal paths on analytic solids. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "../include/mk_sdf.h"
static int allocation_at = -1, allocation_calls;
static int fail_allocation(void)
{
    return allocation_at >= 0 && allocation_calls++ == allocation_at;
}
static void *test_alloc(size_t n) { return fail_allocation() ? NULL : malloc(n); }
static void *test_calloc(size_t n, size_t w) { return fail_allocation() ? NULL : calloc(n,w); }
static void *test_realloc(void *p, size_t n) { return fail_allocation() ? NULL : realloc(p,n); }
#define malloc test_alloc
#define calloc test_calloc
#define realloc test_realloc
#include "../include/mk_tet.h"
#undef malloc
#undef calloc
#undef realloc
#include "t.h"

/* Analytic solids, centered on the origin. The bounding lattice has a fixed phase through refinement. */
enum shape_kind { SPHERE, TORUS, BOXES, PLATE };
typedef struct {
    const char *name;
    enum shape_kind kind;
    mk_tet_point lo, hi;
    double h;
} solid;

static const solid solids[] = {
    {"sphere", SPHERE, {-1.27,-1.21,-1.23}, {1.28,1.29,1.31}, 0.2},
    {"torus", TORUS, {-1.31,-1.26,-0.69}, {1.32,1.30,0.70}, 0.2},
    {"boxes", BOXES, {-1.23,-1.01,-0.86}, {1.26,1.03,0.88}, 0.2},
    {"plate", PLATE, {-1.03,-0.81,-0.36}, {1.06,0.83,0.38}, 0.1}
};
static const double split_x = 0.03;

static double shape_field(const void *ctx, mk_tet_point p)
{
    const solid *s = ctx;
    if (s->kind == SPHERE) return hypot(hypot(p.x, p.y), p.z) - 0.83;
    if (s->kind == TORUS) return hypot(hypot(p.x, p.y) - 0.64, p.z) - 0.27;
    const double x = fabs(p.x) - (s->kind == BOXES ? 0.79 : 0.80);
    const double y = fabs(p.y) - 0.55, z = fabs(p.z) - (s->kind == BOXES ? 0.43 : 0.11);
    return hypot(hypot(fmax(x, 0), fmax(y, 0)), fmax(z, 0)) + fmin(fmax(x, fmax(y, z)), 0);
}
static double shape_volume(const solid *s)
{
    if (s->kind == SPHERE) return (4.0 / 3.0) * T_PI * 0.83 * 0.83 * 0.83;
    if (s->kind == TORUS) return 2 * T_PI * T_PI * 0.64 * 0.27 * 0.27;
    if (s->kind == BOXES) return 8 * 0.79 * 0.55 * 0.43;
    return 8 * 0.80 * 0.55 * 0.11;
}
static int left_box(const void *ctx, mk_tet_point p)
{
    (void)ctx;
    return p.x < split_x;
}
/* A determinant gives the signed volume. Outward face normals give the six interior
   dihedrals by atan2(|a x b|,-a.b), independently of edge projection and acos. */
typedef struct { double min_angle, max_angle, volume; long inverted; } geometry;

static geometry scan_geometry(const double *x, int nv, const int *t, long nt, int angles)
{
    geometry g = {180, 0, 0, 0};
    long double total = 0;
    static const int face[4][3] = {{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    for (long it = 0; it < nt; it++) {
        long double p[4][3], edges[3][3], normals[4][3];
        for (int k = 0; k < 4; k++) {
            const int v = t[4*it+k];
            if (v < 0 || v >= nv) { g.inverted++; return g; }
            for (int a = 0; a < 3; a++) p[k][a] = x[3L*v+a];
        }
        for (int i = 0; i < 3; i++) for (int a = 0; a < 3; a++) edges[i][a] = p[i+1][a]-p[0][a];
        long double v = 0;
        for (int a = 0; a < 3; a++) {
            int b = (a+1)%3, c = (a+2)%3;
            v += edges[0][a] * (edges[1][b]*edges[2][c]-edges[1][c]*edges[2][b]);
        }
        g.inverted += !(v > 0);
        total += v/6;
        if (!angles) continue;
        for (int f = 0; f < 4; f++) for (int a = 0; a < 3; a++) {
            const long double *u = p[face[f][0]], *r = p[face[f][1]], *s = p[face[f][2]];
            int b = (a+1)%3, c = (a+2)%3;
            normals[f][a] = (r[b]-u[b])*(s[c]-u[c])-(r[c]-u[c])*(s[b]-u[b]);
        }
        for (int i = 0; i < 3; i++) for (int j = i+1; j < 4; j++) {
            long double dot = 0, cross2 = 0;
            for (int a = 0; a < 3; a++) {
                int b = (a+1)%3, c = (a+2)%3;
                long double k = normals[i][b]*normals[j][c]-normals[i][c]*normals[j][b];
                cross2 += k*k;
                dot += normals[i][a]*normals[j][a];
            }
            const double angle = (double)(atan2l(sqrtl(cross2), -dot)*(180.L/3.141592653589793238462643383279502884L));
            if (angle < g.min_angle) g.min_angle = angle;
            if (angle > g.max_angle) g.max_angle = angle;
        }
    }
    g.volume = (double)total;
    return g;
}

static geometry measure_geometry(const double *x, int nv, const int *t, long nt)
{
    return scan_geometry(x, nv, t, nt, 1);
}
typedef struct { int v[3], sign, label; } face_record;
typedef struct {
    long exterior, shared, unmatched_interface, same_orientation, nonmanifold, flag_errors;
    double projected_area;
    long bad_boundary_edges, boundary_euler;
} face_counts;

static int compare_face(const void *aa, const void *bb)
{
    const face_record *a = aa, *b = bb;
    for (int k = 0; k < 3; k++)
        if (a->v[k] != b->v[k]) return a->v[k] < b->v[k] ? -1 : 1;
    return 0;
}

static int compare_edge(const void *a, const void *b);
static uint64_t oriented_edge(int a, int b)
{
    const unsigned lo = (unsigned)(a < b ? a : b), hi = (unsigned)(a < b ? b : a);
    return ((uint64_t)lo << 32) | ((uint64_t)hi << 1) | (a > b);
}

/* A face is identified by its three vertex indices. Its signed permutation recovers
   the outward winding; paired neighbours must give opposite signs. */
static face_counts faces(const mk_tet_labels *m, unsigned char exterior_bit, unsigned char interface_bit)
{
    static const int out[4][3] = {{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    face_counts q = {0};
    face_record *all = malloc((size_t)m->nt*4*sizeof *all);
    unsigned char *boundary = calloc((size_t)m->nv, 1);
    uint64_t *edges = malloc((size_t)m->nt*12*sizeof *edges);
    if (!all || !boundary || !edges) {
        free(all); free(boundary); free(edges); q.nonmanifold = 1; return q;
    }
    long ne = 0;
    for (long t = 0; t < m->nt; t++) for (int f = 0; f < 4; f++) {
        face_record *a = &all[4*t+f];
        a->label = m->reg[t];
        a->sign = 1;
        for (int k = 0; k < 3; k++) a->v[k] = m->t[4*t+out[f][k]];
        for (int i = 0; i < 2; i++) for (int j = i+1; j < 3; j++) if (a->v[i] > a->v[j]) {
            int tmp = a->v[i]; a->v[i] = a->v[j]; a->v[j] = tmp;
            a->sign = -a->sign;
        }
    }
    qsort(all, (size_t)m->nt*4, sizeof *all, compare_face);
    for (long i = 0; i < m->nt*4;) {
        long j = i+1;
        while (j < m->nt*4 && !compare_face(all+i, all+j)) j++;
        face_record *a = all+i;
        const int va = a->v[0], vb = a->v[1], vc = a->v[2];
        const int marked = (m->iface[va] & m->iface[vb] & m->iface[vc] & interface_bit) != 0;
        if (j-i == 1) {
            q.exterior++;
            if (a->sign > 0) {
                edges[ne++] = oriented_edge(va,vb); edges[ne++] = oriented_edge(vb,vc); edges[ne++] = oriented_edge(vc,va);
            } else {
                edges[ne++] = oriented_edge(vb,va); edges[ne++] = oriented_edge(vc,vb); edges[ne++] = oriented_edge(va,vc);
            }
            boundary[va] = boundary[vb] = boundary[vc] = 1;
            q.unmatched_interface += marked;
        } else if (j-i == 2) {
            q.same_orientation += a[0].sign == a[1].sign;
            if (a[0].label != a[1].label) {
                const double *p = m->x+3L*va, *r = m->x+3L*vb, *s = m->x+3L*vc;
                q.projected_area += 0.5*fabs((r[1]-p[1])*(s[2]-p[2])-(r[2]-p[2])*(s[1]-p[1]));
                q.shared++;
                q.flag_errors += !marked;
            }
        } else q.nonmanifold++;
        i = j;
    }
    if (exterior_bit) for (int i = 0; i < m->nv; i++)
        q.flag_errors += ((m->iface[i] & exterior_bit) != 0) != (boundary[i] != 0);
    qsort(edges,(size_t)ne,sizeof *edges,compare_edge);
    long nu = 0;
    for (long i = 0; i < ne;) {
        long j = i+1;
        while (j < ne && edges[j]/2 == edges[i]/2) j++;
        q.bad_boundary_edges += j-i != 2 || edges[i] == edges[j-1];
        nu++; i = j;
    }
    q.boundary_euler = q.exterior-nu;
    for (int i = 0; i < m->nv; i++) q.boundary_euler += boundary[i] != 0;
    free(all); free(boundary); free(edges);
    return q;
}

static int compare_edge(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x>y)-(x<y);
}
static long crossing_edges(const mk_tet_mesh *m)
{
    uint64_t *keys = malloc((size_t)m->nt*6*sizeof *keys);
    if (!keys) return -1;
    long n = 0;
    for (long t = 0; t < m->nt; t++) for (int a = 0; a < 4; a++) for (int b = a+1; b < 4; b++) {
        int i = m->t[4*t+a], j = m->t[4*t+b];
        if ((m->x[3L*i] < split_x) == (m->x[3L*j] < split_x)) continue;
        if (i > j) { int tmp = i; i = j; j = tmp; }
        keys[n++] = ((uint64_t)(unsigned)i<<32) | (unsigned)j;
    }
    qsort(keys, (size_t)n, sizeof *keys, compare_edge);
    long unique = 0;
    for (long i = 0; i < n; i++) unique += !i || keys[i] != keys[i-1];
    free(keys);
    return unique;
}
/* Named sums of sines define a single-valued roof. Its lowest possible height
   (-0.25) is above the box floor (-0.63), so the region is connected. */
static double roof(const void *ctx, mk_tet_point p)
{
    (void)ctx;
    static const double mode[4][3] = {
        { 0x1.f2a8f83cp+3,  0x1.d5145088p+3, 0x1.22ce723bf5e67p+0},
        {-0x1.5a551700p-1, -0x1.f417ea68p+2, 0x1.fdff96e4a6f0ap+1},
        {-0x1.9022ea8cp+3,  0x1.ced61c60p+3, 0x1.a904543b9ca09p-1},
        {-0x1.90341fd8p+3,  0x1.7c9c3f08p+2, 0x1.46f572b5a4a8ep+0}
    };
    double z = 0;
    for (int k = 0; k < 4; k++) z += 0.0625*sin(mode[k][0]*p.x+mode[k][1]*p.y+mode[k][2]);
    return fmax(fmax(fabs(p.x)-0.83,fabs(p.y)-0.79), fmax(-0.63-p.z,p.z-z));
}

static double scaled_sphere(const void *ctx, mk_tet_point p)
{
    const double radius = *(const double *)ctx;
    return hypot(hypot(p.x,p.y),p.z)-radius;
}
static void check_bounded(void)
{
    const double h = 1e-5, radius = 4.15*h;
    mk_tet_mesh m = {0};
    mk_tet_point lo = {-6.35*h,-6.05*h,-6.15*h}, hi = {6.4*h,6.45*h,6.55*h};
    int rc = mk_tet_stuff_bounded(&m,scaled_sphere,&radius,lo,hi,h);
    geometry g = measure_geometry(m.x,m.nv,m.t,m.nt);
    CHECK(!rc && m.nt > 0 && !g.inverted && g.min_angle >= 9.0551 && g.max_angle <= 160.5331 &&
          fabs(g.volume/(4.0*T_PI/3*radius*radius*radius)-1) < h/radius,
          "angle-bounded stuffing retains the small sphere below the absolute volume cutoff");
    mk_tet_mesh_free(&m);
    lo = (mk_tet_point){-1.18,-1.12,-0.97}; hi = (mk_tet_point){1.19,1.18,0.64};
    rc = mk_tet_stuff_bounded(&m,roof,NULL,lo,hi,0.18);
    g = measure_geometry(m.x,m.nv,m.t,m.nt);
    mk_tet_labels a = {0};
    int flag_rc = rc ? rc : mk_tet_labels_from_mesh(&a,&m,0,4);
    face_counts f = {0};
    if (!flag_rc) f = faces(&a,4,0);
    CHECK(!rc && m.nt > 0 && !g.inverted && g.min_angle >= 9.0551 && g.max_angle <= 160.5331 &&
          !flag_rc && !f.nonmanifold && !f.same_orientation && !f.bad_boundary_edges && f.boundary_euler == 2,
          "angle-bounded stuffing fills a connected wavy box with a closed oriented boundary");
    mk_tet_labels_free(&a); mk_tet_mesh_free(&m);
}

static double diagonal_field(const void *ctx, mk_tet_point p)
{
    const int intact = *(const int *)ctx;
    if (intact)
        return fmax(p.y+p.z-0.5, fmax(fabs(p.x)-2.75,fmax(fabs(p.y)-2.75,fabs(p.z)-2.75)));
    return fmax(fmax(p.x-0.75,-p.x-2.75),fmax(fabs(p.y)-2.75,fabs(p.z)-2.75));
}
static int vertex_id(const mk_tet_mesh *m, mk_tet_point p)
{
    int id = -1;
    for (int i = 0; i < m->nv; i++) {
        const double *x = m->x+3L*i;
        if (x[0]!=p.x || x[1]!=p.y || x[2]!=p.z) continue;
        if (id >= 0) return -1;
        id = i;
    }
    return id;
}
static int mesh_edge(const mk_tet_mesh *m, mk_tet_point p, mk_tet_point q)
{
    int a = vertex_id(m,p), b = vertex_id(m,q);
    if (a<0 || b<0) return -1;
    for (long t = 0; t < m->nt; t++) {
        int have_a = 0, have_b = 0;
        for (int k = 0; k < 4; k++) {
            have_a |= m->t[4*t+k] == a;
            have_b |= m->t[4*t+k] == b;
        }
        if (have_a && have_b) return 1;
    }
    return 0;
}
/* A=(0,0,0), B=(1,0,0) and C=(1/2,1/2,1/2) form a lattice face. Its clipped
   quadrilateral has two possible diagonals; all four endpoints are exactly representable. */
static void check_diagonals(void)
{
    const mk_tet_point lo = {-5,-5,-5}, hi = {5,5,5};
    const mk_tet_point a = {0,0,0}, b = {1,0,0}, c = {0.5,0.5,0.5};
    const mk_tet_point ab = {0.75,0,0}, ac = {0.25,0.25,0.25}, bc = {0.75,0.25,0.25};
    for (int intact = 0; intact <= 1; intact++) {
        mk_tet_mesh m = {0};
        int rc = mk_tet_stuff_bounded(&m,diagonal_field,&intact,lo,hi,1);
        int wanted = mesh_edge(&m,intact?b:c,intact?ac:ab);
        int other = mesh_edge(&m,a,bc);
        CHECK(!rc && wanted==1 && other==0, "%s long lattice edge selects the prescribed face diagonal",
              intact ? "intact" : "truncated");
        mk_tet_mesh_free(&m);
    }
}

/* The BCC tetrahedron (.5,.5,.5), (1.5,.5,.5), (1,0,0), (1,1,0) has these
   barycentric coordinates and volume 1/12. Translating every score by -8 leaves their order intact. */
static double material_coordinate(int j, mk_tet_point p)
{
    if (j == 0) return 1 + p.z - p.x;
    if (j == 1) return p.z + p.x - 1;
    if (j == 2) return 1 - p.y - p.z;
    return p.y - p.z;
}

static double material_score(const void *ctx, int j, mk_tet_point p)
{
    int n = *(const int *)ctx;
    if (n == 3 && j == 2) return material_coordinate(2,p) + material_coordinate(3,p) - 8;
    return material_coordinate(j,p) - 8;
}

static double material_plane(const void *ctx, int j, mk_tet_point p)
{
    (void)ctx;
    return j ? p.x - 0.31 : 0.31 - p.x;
}

static double material_bad(const void *ctx, int j, mk_tet_point p)
{
    (void)ctx;
    return j && p.z > 0.5 ? (double)NAN : -3;
}

static int material_parent(const mk_tet_labels *m, int n)
{
    double volume[4] = {0};
    unsigned mask = 0, line_mask = 0;
    int junction_id = -1, face_id = -1;
    long children = 0;
    const double z = n == 3 ? 1.0/3 : 0.25;
    for (long t = 0; t < m->nt; t++) {
        mk_tet_point c = {0};
        int at_junction = 0, on_face = 0, label = m->reg[t];
        if (label >= n) return 0;
        for (int k = 0; k < 4; k++) {
            int id = m->t[4*t+k];
            const double *p = m->x + 3L*id;
            if (fabs(p[0]-1) < 1e-14 && fabs(p[1]-0.5) < 1e-14 && fabs(p[2]-z) < 1e-14) {
                if (junction_id >= 0 && id != junction_id) return 0;
                junction_id = id; at_junction = 1;
            }
            if (n == 3 && fabs(p[0]-1) < 1e-14 && fabs(p[1]-1.0/3) < 1e-14 && fabs(p[2]-z) < 1e-14) {
                if (face_id >= 0 && id != face_id) return 0;
                face_id = id; on_face = 1;
            }
            c.x += p[0]*0.25; c.y += p[1]*0.25; c.z += p[2]*0.25;
        }
        if (at_junction) mask |= 1u << label;
        if (at_junction && on_face) line_mask |= 1u << label;
        int within = 1;
        for (int k = 0; k < 4; k++) within &= material_coordinate(k,c) > 0;
        if (within) {
            volume[label] += scan_geometry(m->x,m->nv,m->t + 4*t,1,0).volume;
            children++;
        }
    }
    if (children != 24 || mask != (1u<<n)-1 || (n == 3 && line_mask != 7u)) return 0;
    for (int k = 0; k < n; k++) {
        /* Three groups have simplex density 6w in u,v,w=1-u-v. The w-largest region
           integrates 6w(3w-1) from 1/3 to 1/2 and 6w(1-w) from 1/2 to 1: 11/18. */
        double fraction = n == 4 ? 0.25 : k == 2 ? 11.0/18 : 7.0/36;
        if (fabs(volume[k]-fraction/12) > 5e-15) return 0;
    }
    return 1;
}

static void material_tests(void)
{
    const mk_tet_point lo = {0,0,0}, hi = {2,1,1};
    mk_tet_labels m = {0};
    int n = 3;
    int rc = mk_tet_materials(&m,material_score,&n,n,-1,lo,hi,1);
    int triple = !rc && material_parent(&m,3);
    n = 4;
    rc = mk_tet_materials(&m,material_score,&n,n,-1,lo,hi,1);
    geometry geo = measure_geometry(m.x,m.nv,m.t,m.nt);
    const double bound = asin(1.0/2048.0)*(180/T_PI);
    CHECK(!rc && m.nt == 24*(4+10*4) && !geo.inverted && fabs(geo.volume-2) < 1e-13 &&
          geo.min_angle >= bound && geo.max_angle <= 180-bound,
          "material mesh covers every box face with positive angle-bounded cells");
    CHECK(triple, "three materials meet on a common junction with the integrated simplex volumes");
    CHECK(!rc && material_parent(&m,4), "four materials meet at one point with four equal simplex volumes");
    face_counts f = faces(&m,1,2);
    CHECK(!rc && f.shared > 0 && !f.nonmanifold && !f.same_orientation && !f.flag_errors &&
          f.exterior == 10*4*6, "material neighbors share the same face ids and opposite windings");
    rc = mk_tet_materials(&m,material_plane,NULL,2,1,lo,hi,1);
    int cut = 0, retained = !rc && m.nt > 0;
    for (int i = 0; i < m.nv; i++) {
        const double *p = m.x + 3L*i;
        cut += !p[1] && !p[2] && fabs(p[0] - 0.31) < 1e-14 && (m.iface[i] & 1);
    }
    for (long t = 0; t < m.nt; t++) retained &= m.reg[t] == 0;
    CHECK(retained && cut == 1, "omitted material leaves a shared boundary cut at the affine score equality");
    mk_tet_labels saved = m;
    rc = mk_tet_materials(&m,material_bad,NULL,2,-1,lo,hi,1);
    int refused = rc == MK_TET_FIELD && m.x == saved.x && m.t == saved.t && m.nv == saved.nv && m.nt == saved.nt;
    const mk_tet_point coarse_lo = {0x1p53,0,0}, coarse_hi = {0x1p53+2,1,1};
    rc = mk_tet_materials(&m,material_plane,NULL,2,-1,coarse_lo,coarse_hi,1);
    CHECK(refused && rc < 0 && m.x == saved.x && m.t == saved.t && m.reg == saved.reg && m.iface == saved.iface,
          "invalid material scores and unresolvable physical coordinates preserve the previous mesh");
    mk_tet_labels_free(&m);
}
static int same_mesh(const mk_tet_mesh *a, const mk_tet_mesh *b)
{
    return a->nv > 0 && a->nv == b->nv && a->nt > 0 && a->nt == b->nt &&
        a->nwarp == b->nwarp && a->ncut == b->ncut &&
        !memcmp(a->x,b->x,(size_t)a->nv*3*sizeof *a->x) &&
        !memcmp(a->t,b->t,(size_t)a->nt*4*sizeof *a->t);
}

static void check_solids(void)
{
    for (int i = 0; i < 4; i++) {
        const solid *s = &solids[i];
        const double exact = shape_volume(s);
        double errors[3] = {0};
        int positive = 1, angle_match = 1, reported = 1, built = 1;
        for (int level = 0; level < 3; level++) {
            mk_tet_mesh m = {0};
            int rc = mk_tet_stuff(&m,shape_field,s,s->lo,s->hi,ldexp(s->h,-level));
            if (rc || !m.nv || !m.nt) { built = 0; mk_tet_mesh_free(&m); break; }
            geometry g = scan_geometry(m.x,m.nv,m.t,m.nt,level==0);
            positive &= !g.inverted && g.volume > 0;
            errors[level] = fabs(g.volume-exact);
            if (level == 0) {
                mk_tet_stats q = {0};
                reported = !mk_tet_measure(&m,exact,&q) && q.nv == m.nv && q.nt == m.nt &&
                    q.nwarp == m.nwarp && q.nwarp > 0 && q.ncut == m.ncut && q.ncut > 0 &&
                    q.field_volume == exact && q.volume_error == q.volume-exact &&
                    fabs(q.volume-g.volume) < 5e-12*exact;
                angle_match = fabs(q.min_dihedral-g.min_angle) < 2e-8 &&
                    fabs(q.max_dihedral-g.max_angle) < 2e-8 &&
                    g.min_angle >= 9.0551 && g.max_angle <= 160.5331 &&
                    mk_tet_check_angles(&m,9.0551,160.5331) == 0;
            }
            mk_tet_mesh_free(&m);
        }
        CHECK(built && positive, "%s: every tetrahedron has positive signed volume at three spacings", s->name);
        CHECK(built && angle_match, "%s: six-angle extrema agree with face normals and meet the sample interval", s->name);
        CHECK(built && reported, "%s: counts, total volume and difference from the analytic solid", s->name);
        /* A fourfold reduction in h gives a factor 16 for h^2. Allow half an order
           on either side; corners and lattice phase change the two individual ratios. */
        CHECK(built && errors[1] < errors[0] && errors[2] < errors[1] &&
              errors[0] > 8*errors[2] && errors[0] < 32*errors[2],
              "%s: volume converges within half an order of quadratic over fourfold refinement", s->name);
    }
}

static void check_report(void)
{
    double x[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1};
    int cell[] = {0,1,2,3};
    mk_tet_mesh m = {.nv=4,.nt=1,.x=x,.t=cell};
    mk_tet_stats q = {0};
    const double low = acos(1/sqrt(3.0))*180/T_PI;
    int rc = mk_tet_quality(&m,&q);
    int bins = 1;
    for (int i = 0; i < 18; i++) bins &= q.hist[i] == (i == 10);
    CHECK(!rc && fabs(q.min_dihedral-low) < 1e-11 && fabs(q.max_dihedral-90) < 1e-11,
          "right tetrahedron: analytic least and largest interior angles");
    CHECK(!rc && q.volume == 1.0/6 && q.min_vol == 1.0/6 && !q.nonpositive && !q.below10 && bins,
          "right tetrahedron: signed volume and the five-degree histogram");
    CHECK(!mk_tet_check_angles(&m,54,91) && mk_tet_check_angles(&m,55,91) == MK_TET_ANGLE,
          "lower angle limit rejects the right tetrahedron strictly above its minimum");
    CHECK(!mk_tet_check_angles(&m,54,91) && mk_tet_check_angles(&m,54,89) == MK_TET_ANGLE,
          "upper angle limit rejects the right tetrahedron strictly below its maximum");
}

static void check_labels(void)
{
    const solid *s = &solids[BOXES];
    mk_tet_mesh m = {0};
    mk_tet_labels a = {0}, marked = {0};
    mk_tet_cleave_stats cs = {0};
    int rc = mk_tet_stuff(&m,shape_field,s,s->lo,s->hi,s->h);
    rc = rc ? rc : mk_tet_labels_from_mesh(&marked,&m,7,4);
    int reg_ok = !rc && marked.nt == m.nt && marked.nv == m.nv && marked.nt > 0;
    if (reg_ok) for (long t = 0; t < marked.nt; t++) reg_ok &= marked.reg[t] == 7;
    CHECK(reg_ok, "initial material covers every tetrahedron of the copy");
    face_counts original = {0};
    if (!rc) original = faces(&marked,4,0);
    CHECK(!rc && original.exterior > 0 && !original.flag_errors && !original.nonmanifold,
          "exterior bit marks exactly those nodes on singly incident faces");
    mk_tet_labels_free(&marked);
    if (!rc) rc = mk_tet_labels_from_mesh(&a,&m,0,0);
    long crossing = rc ? -1 : crossing_edges(&m);
    long count = rc ? -1 : mk_tet_cleave(&a,0,1,2,left_box,NULL,0.25,1,&cs);
    const int split = count > m.nt && a.nt == count;
    face_counts f = {0};
    geometry g = {0};
    const geometry before = scan_geometry(m.x,m.nv,m.t,m.nt,0);
    long left = 0, right = 0, wrong_side = 0;
    if (split) {
        f = faces(&a,0,1);
        g = measure_geometry(a.x,a.nv,a.t,a.nt);
        for (long t = 0; t < a.nt; t++) {
            double cx = 0;
            for (int k = 0; k < 4; k++) cx += 0.25*a.x[3L*a.t[4*t+k]];
            left += a.reg[t] == 1; right += a.reg[t] == 2;
            if (fabs(cx-split_x) > 0.15*s->h) wrong_side += a.reg[t] != (cx < split_x ? 1 : 2);
        }
    }
    CHECK(split && left > 0 && right > 0 && left+right == a.nt && !wrong_side,
          "the two touching boxes retain distinct materials on the respective sides");
    CHECK(split && !f.nonmanifold && !f.same_orientation && f.shared > 0 && !f.unmatched_interface &&
          f.projected_area > 0.5*(4*0.55*0.43),
          "every interior interface face has opposite windings on the same three vertex indices");
    CHECK(split && f.shared > 0 && !f.flag_errors,
          "every shared material face has the interface bit on all three vertices");
    CHECK(split && !g.inverted && g.min_angle > 0 && g.max_angle < 180 &&
          fabs(g.volume-before.volume) < 5e-12*before.volume,
          "cleaving preserves positive volume and nondegenerate angles on both sides");
    CHECK(split && crossing > 0 && cs.crossing_edges == crossing && cs.cut_nodes > 0 && cs.split_tets > 0,
          "crossing edge count equals the unique original edges that change side");
    if (split) {
        mk_tet_labels prior = a;
        mk_tet_cleave_stats untouched = {.crossing_edges=123};
        long refused = mk_tet_cleave(&a,1,3,4,left_box,NULL,-0.25,2,&untouched);
        CHECK(refused == MK_TET_INVALID && untouched.crossing_edges == 123 &&
              a.nv == prior.nv && a.nt == prior.nt && a.t == prior.t && a.x == prior.x &&
              a.reg == prior.reg && a.iface == prior.iface,
              "negative cleave fraction preserves the labelled mesh and report");
    } else CHECK(0, "negative cleave fraction preserves the labelled mesh and report");
    mk_tet_labels_free(&a); mk_tet_mesh_free(&m);
}

static double sample_field(const void *ctx, mk_tet_point p)
{
    const double v[3] = {p.x,p.y,p.z};
    return mk_sdf_sample(ctx,v);
}

static double target_size(const void *ctx, mk_tet_point p)
{
    (void)p;
    return *(const double *)ctx;
}
static double undefined_field(const void *ctx, mk_tet_point p)
{
    (void)ctx; (void)p;
    return NAN;
}

static void check_calls(void)
{
    const solid *s = solids;
    mk_tet_mesh m = {0}, copy = {0}, fine = {0};
    mk_sdf grid = {.n={15,15,15}, .lo={-1.75,-1.75,-1.75}, .h=0.25};
    float grid_nodes[15*15*15];
    grid.d = grid_nodes;
    for (int z = 0; z < 15; z++) for (int y = 0; y < 15; y++) for (int x = 0; x < 15; x++) {
        mk_tet_point p = {grid.lo[0]+grid.h*x,grid.lo[1]+grid.h*y,grid.lo[2]+grid.h*z};
        grid.d[(z*15+y)*15+x] = (float)shape_field(s,p);
    }
    int r1 = mk_tet_stuff_grid(&m,&grid,s->lo,s->hi,s->h);
    int r2 = mk_tet_stuff(&copy,sample_field,&grid,s->lo,s->hi,s->h);
    CHECK(!r1 && !r2 && same_mesh(&m,&copy), "grid entry matches direct trilinear sampling byte for byte");
    mk_tet_mesh_free(&m); mk_tet_mesh_free(&copy);

    const double h = 0.4, target = 0.75*h;
    r1 = mk_tet_stuff(&m,shape_field,s,s->lo,s->hi,h);
    r2 = mk_tet_stuff_graded(&fine,shape_field,s,s->lo,s->hi,h,target_size,&target);
    CHECK(!r1 && !r2 && m.nt > 0 && fine.nt > m.nt, "graded sizing refines a coarse lattice");
    mk_tet_mesh_free(&fine);

    mk_tet_mesh_free(&m);
    const double thread_h = 0.125; /* over four 4096-node sampling blocks */
    r1 = mk_tet_stuff(&m,shape_field,s,s->lo,s->hi,thread_h);
    int identical = !r1 && m.nt > 0;
    const int threads[3] = {1,2,4};
#ifdef _OPENMP
    int saved = omp_get_max_threads();
    omp_set_dynamic(0);
#endif
    for (int i = 0; i < 3; i++) {
#ifdef _OPENMP
        omp_set_num_threads(threads[i]);
#else
        (void)threads;
#endif
        r2 = mk_tet_stuff(&copy,shape_field,s,s->lo,s->hi,thread_h);
        identical &= !r2 && same_mesh(&m,&copy);
        mk_tet_mesh_free(&copy);
    }
#ifdef _OPENMP
    omp_set_num_threads(saved);
#endif
    CHECK(identical, "repeated callbacks preserve all vertex and index bytes across thread settings");
    mk_tet_mesh saved_mesh = m;
    r2 = mk_tet_stuff(&m,shape_field,s,s->lo,s->hi,0);
    CHECK(!r1 && r2 == MK_TET_INVALID && m.nv == saved_mesh.nv && m.nt == saved_mesh.nt &&
          m.t == saved_mesh.t && m.x == saved_mesh.x,
          "zero spacing refuses without changing a populated output");
    r2 = mk_tet_stuff(&m,undefined_field,NULL,s->lo,s->hi,h);
    CHECK(!r1 && r2 == MK_TET_FIELD && m.t == saved_mesh.t && m.x == saved_mesh.x &&
          m.nv == saved_mesh.nv && m.nt == saved_mesh.nt,
          "nonfinite samples refuse without changing a populated output");
    allocation_calls = 0; allocation_at = 0;
    r2 = mk_tet_stuff(&m,shape_field,s,s->lo,s->hi,h);
    allocation_at = -1;
    CHECK(!r1 && r2 == MK_TET_MEMORY && m.t == saved_mesh.t && m.x == saved_mesh.x &&
          m.nv == saved_mesh.nv && m.nt == saved_mesh.nt,
          "allocation failure preserves all output pointers and counts");
    mk_tet_mesh_free(&m);
}

static double reference_plane(const void *ctx, mk_tet_point p)
{
    (void)ctx;
    return p.z-0.31;
}
static void check_field_reference(void)
{
    const mk_tet_point lo = {-0.25,0.07,-0.11}, hi = {1.05,0.96,0.88};
    /* This tetrahedron fills one sixth of the box below the plane. The three
       box widths and the plane height each end between reference-grid nodes. */
    const double reference = (hi.x-lo.x)*(hi.y-lo.y)*(0.31-lo.z);
    double x[] = {lo.x,lo.y,lo.z, hi.x,lo.y,lo.z, lo.x,hi.y,lo.z, lo.x,lo.y,0.31};
    int ids[] = {0,1,2,3};
    mk_tet_mesh m = {.nv=4,.nt=1,.x=x,.t=ids};
    mk_tet_stats stats = {0};
    int rc = mk_tet_measure_field(&m,reference_plane,NULL,lo,hi,0.23,&stats);
    CHECK(!rc && fabs(stats.field_volume-reference) < 5e-13*reference &&
          fabs(stats.volume-reference/6) < 5e-13*reference &&
          fabs(stats.volume_error+5*reference/6) < 5e-13*reference,
          "an off-grid plane integrates to its clipped box volume and the signed mesh difference");
    memset(&stats,0x5a,sizeof stats);
    unsigned char before[sizeof stats];
    memcpy(before,&stats,sizeof stats);
    rc = mk_tet_measure_field(&m,undefined_field,NULL,lo,hi,0.23,&stats);
    int preserved = rc == MK_TET_FIELD && !memcmp(before,&stats,sizeof stats);
    rc = mk_tet_measure_field(&m,reference_plane,NULL,lo,hi,0,&stats);
    CHECK(preserved && rc == MK_TET_INVALID && !memcmp(before,&stats,sizeof stats),
          "a nonfinite reference sample or invalid reference spacing preserves every report byte");
}

/* A sphere of radius 5 and the same sphere scaled by 2^-20 (4.77 um in metres), each meshed in its own units with the
   box and spacing scaled alike: the cells must be the same, every coordinate the large mesh's times 2^-20 exactly. */
static double plain_sphere(const void *ctx, mk_tet_point p)
{
    const double radius = *(const double *)ctx;
    return sqrt(p.x*p.x+p.y*p.y+p.z*p.z)-radius;
}
static int below_plane(const void *ctx, mk_tet_point p) { return p.x < *(const double *)ctx; }
static int same_scaled(const double *xa, int nva, const int *ta, long nta,
                       const double *xb, int nvb, const int *tb, long ntb, int e)
{
    if (nva != nvb || nta != ntb || nta <= 0) return 0;
    for (long i = 0; i < 3L*nva; i++) if (xb[i] != ldexp(xa[i],e)) return 0;
    return !memcmp(ta,tb,(size_t)nta*4*sizeof *ta);
}
static void check_scale(void)
{
    const int e = -20;
    const double big = 5, small = ldexp(big,e), cut = 0.37, small_cut = ldexp(cut,e);
    const mk_tet_point lo = {-6.3,-6.1,-6.2}, hi = {6.4,6.2,6.3};
    const mk_tet_point slo = {ldexp(lo.x,e),ldexp(lo.y,e),ldexp(lo.z,e)}, shi = {ldexp(hi.x,e),ldexp(hi.y,e),ldexp(hi.z,e)};
    mk_tet_mesh a = {0}, b = {0};
    mk_tet_labels la = {0}, lb = {0};
    int ra = mk_tet_stuff(&a,plain_sphere,&big,lo,hi,1.0), rb = mk_tet_stuff(&b,plain_sphere,&small,slo,shi,ldexp(1.0,e));
    CHECK(!ra && !rb && same_scaled(a.x,a.nv,a.t,a.nt,b.x,b.nv,b.t,b.nt,e),
          "a sphere of %.3g m meshes to the same cells as one of 5 m, scaled by 2^-20 exactly (%ld and %ld cells)",
          small,ra ? -1L : a.nt,rb ? -1L : b.nt);
    long ca = ra ? -1 : mk_tet_labels_from_mesh(&la,&a,0,0), cb = rb ? -1 : mk_tet_labels_from_mesh(&lb,&b,0,0);
    if (!ca) ca = mk_tet_cleave(&la,0,1,2,below_plane,&cut,0.25,1,NULL);
    if (!cb) cb = mk_tet_cleave(&lb,0,1,2,below_plane,&small_cut,0.25,1,NULL);
    CHECK(ca > a.nt && cb == ca && same_scaled(la.x,la.nv,la.t,la.nt,lb.x,lb.nv,lb.t,lb.nt,e) &&
          !memcmp(la.reg,lb.reg,(size_t)la.nt) && !memcmp(la.iface,lb.iface,(size_t)la.nv),
          "one binary cut of each gives the same cells and labels, scaled by 2^-20 exactly (%ld and %ld cells)",ca,cb);
    mk_tet_labels_free(&la); mk_tet_labels_free(&lb); mk_tet_mesh_free(&a); mk_tet_mesh_free(&b);
}

/* Interface smoothing and sliver repair on the cut ball and on the same cut ball scaled by 2^-40 (4.5e-12 m): the same moves,
   every coordinate scaled exactly. */
static double repair_cut;
static int repair_oracle(int bit, mk_tet_point p) { (void)bit; return p.x < repair_cut; }
static int repair_cut_ball(int e, mk_tet_labels *l, int moved[2])
{
    const double radius = ldexp(5.0,e), cut = ldexp(0.37,e);
    const mk_tet_point lo = {ldexp(-6.3,e),ldexp(-6.1,e),ldexp(-6.2,e)}, hi = {ldexp(6.4,e),ldexp(6.2,e),ldexp(6.3,e)};
    mk_tet_mesh m = {0};
    int rc = mk_tet_stuff(&m,plain_sphere,&radius,lo,hi,ldexp(1.0,e));
    if (!rc) rc = mk_tet_labels_from_mesh(l,&m,0,4);
    if (!rc && mk_tet_cleave(l,0,1,2,below_plane,&cut,0.25,1,NULL) < 0) rc = -1;
    repair_cut = cut;
    if (!rc) { moved[0] = mk_tet_smooth_iface(l,3,repair_oracle,30); moved[1] = mk_tet_unsliver(l,25,2,repair_oracle); }
    mk_tet_mesh_free(&m);
    return rc;
}
static void check_scale_repair(void)
{
    const int e = -40;
    mk_tet_labels a = {0}, b = {0};
    int ma[2] = {-1,-1}, mb[2] = {-2,-2};
    int ra = repair_cut_ball(0,&a,ma), rb = repair_cut_ball(e,&b,mb);
    CHECK(!ra && !rb && ma[0] > 0 && ma[1] > 0 && ma[0] == mb[0] && ma[1] == mb[1] &&
          same_scaled(a.x,a.nv,a.t,a.nt,b.x,b.nv,b.t,b.nt,e) && !memcmp(a.reg,b.reg,(size_t)a.nt) && !memcmp(a.iface,b.iface,(size_t)a.nv),
          "interface smoothing and sliver repair move the same nodes at 2^-40 scale (%d, %d and %d, %d moves)",ma[0],ma[1],mb[0],mb[1]);
    mk_tet_labels_free(&a); mk_tet_labels_free(&b);
}

int main(void)
{
    check_report(); check_solids(); check_labels(); check_calls(); check_bounded(); check_diagonals(); material_tests(); check_field_reference(); check_scale();
    check_scale_repair();
    return wrong;
}
