/* mk_refit and its checker on shapes with known answers, in millimetres: a ball refit against a ball it overlaps; a
   ball beside one 0.03 apart, one inside, crossing, and an open sheet through it (the checker's counts, inside only
   against a closed mesh); edge uses; a thin open sheet and a thin closed slab given their shells; two balls as one
   source (both pieces kept) and two overlapping balls (UNION solid, PARITY hollow at the overlap); a hollow ball's
   cavity (dropped, or kept on request); an open obstacle through a ball (clear on both sides, nothing taken as inside
   it); a first build in contact and the wider gap after it; a target volume, never passed; the budget's h against its
   formula; refusals; with OpenMP, the same bytes at 1, 2 and 12 threads. Writes OBJ files for meshcheck. Then the
   target edge, after every row above (whose output it leaves as it was): its defaults; a ball alone at the part's own
   edge (2 V / A) and at a given one, against its equivalent edge, longest edge and volume; the vertex count alone with
   edge_long 4; the part's edge within its bounds, an open sheet's at edge_lo with the build's own edges bounded too; the
   distance bound by brute force; a ball cut clear of another (clear by brute force, the second decimation's bound), and
   the build itself, byte for byte, when the decimated surface is in contact; an edge under the build's own; edge 0 as
   before whatever the other fields hold; a build in contact left alone; a ring and its mirror image; a target volume
   too; refusals; the bound by brute force in long double on tetrahedra whose raw builds are full of needles to the
   decimator (never MET past it, and MET without the clean-up); the bound's own check on sheets; with OpenMP, the same
   bytes at 1, 2 and 12 threads. Last, thin places (thin_rows): tubes, rings and plates from 0.1 to 3 h, some exact, a
   taper, a rod on a wall, two overlapping rods, one folded through itself, and rods a block cuts to a segment: the inside
   ball along the shape's middle, and a second call that gives the same bytes; what keeps a source from being returned as
   it is; a plate squeezed between two walls. again_rows: pieces that cover or touch one another, PARITY with a ring round a
   plate and with a kept cavity, coarse snap and decimation, a piece that decimation takes under vmin, a wedge far from 0. */
#include "../include/mk_geom.h"
#include <stdlib.h>
static int fail_dec_alloc;
static void *dec_malloc(size_t n)
{
    if (fail_dec_alloc) { fail_dec_alloc = 0; return NULL; }
    return malloc(n);
}
#define malloc dec_malloc
#include "../include/mk_dec.h"
#undef malloc
static _Atomic long refit_mallocs, refit_fail; /* mk_refit.h's own mallocs, counted; the refit_fail-th gives NULL */
static void *refit_malloc(size_t n) { return ++refit_mallocs == refit_fail ? NULL : malloc(n); }
#define malloc refit_malloc
#include "../include/mk_refit.h"
#undef malloc
#include "t.h"
#include "tmesh.h"
#ifdef _OPENMP
#include <omp.h>
#endif

/* every result's own checks: closed, no crossing pair, outward (positive volume) */
static int clean(const mk_gmesh *m)
{
    mk_bvh B;
    if (!m->nt || mk_bvh_build(&B, m->V, m->T, m->nt)) return 0;
    const long x = mk_bvh_crossings(&B, NULL);
    mk_bvh_free(&B);
    return mk_refit_open_edges(m->T, m->nt) == 0 && x == 0 && tm_volume(m->V, m->T, m->nt) > 0;
}
/* the least distance from m's vertices to o's surface, and o's to m's, by brute force over faces */
static double gapbf(const double *V, int nv, const double *W, const int *T, int nt)
{
    double g = INFINITY;
    for (int i = 0; i < nv; i++)
        for (int t = 0; t < nt; t++) {
            double w[3], q[3];
            const double d = mk_closest_pt_tri(V + 3 * i, W + 3 * T[3 * t], W + 3 * T[3 * t + 1], W + 3 * T[3 * t + 2], w, q);
            if (d < g) g = d;
        }
    return sqrt(g);
}
[[maybe_unused]] static uint64_t hashm(const mk_gmesh *m)
{
    uint64_t h = 1469598103934665603u;
    const unsigned char *p = (const unsigned char *)m->V;
    for (size_t i = 0; i < 24 * (size_t)m->nv; i++) h = (h ^ p[i]) * 1099511628211u;
    p = (const unsigned char *)m->T;
    for (size_t i = 0; i < 12 * (size_t)m->nt; i++) h = (h ^ p[i]) * 1099511628211u;
    return h;
}
/* a mesh's area, its equivalent edge sqrt(4 A / (sqrt 3 F)) (the side of an equilateral face of the mean area), its
   longest edge, and the farthest of P's vertices from its surface (brute force) */
static double area_of(const double *V, const int *T, int nt)
{
    double a = 0;
    for (int t = 0; t < nt; t++) {
        const double *p = V + 3 * T[3 * t], *q = V + 3 * T[3 * t + 1], *r = V + 3 * T[3 * t + 2];
        const double u[3] = {q[0] - p[0], q[1] - p[1], q[2] - p[2]}, w[3] = {r[0] - p[0], r[1] - p[1], r[2] - p[2]};
        const double x = u[1] * w[2] - u[2] * w[1], y = u[2] * w[0] - u[0] * w[2], z = u[0] * w[1] - u[1] * w[0];
        a += 0.5 * sqrt(x * x + y * y + z * z);
    }
    return a;
}
static double eqedge(const mk_gmesh *m) { return sqrt(4 * area_of(m->V, m->T, m->nt) / (sqrt(3.0) * m->nt)); }
static double longest(const mk_gmesh *m)
{
    double l = 0;
    for (int t = 0; t < m->nt; t++)
        for (int k = 0; k < 3; k++) {
            const double *a = m->V + 3 * m->T[3 * t + k], *b = m->V + 3 * m->T[3 * t + (k + 1) % 3];
            l = fmax(l, sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])));
        }
    return l;
}
static double farthest(const mk_gmesh *P, const mk_gmesh *m)
{
    double g = 0;
    for (int i = 0; i < P->nv; i++) {
        double d = INFINITY;
        for (int t = 0; t < m->nt; t++) {
            double w[3], q[3];
            d = fmin(d, mk_closest_pt_tri(P->V + 3 * i, m->V + 3 * m->T[3 * t], m->V + 3 * m->T[3 * t + 1], m->V + 3 * m->T[3 * t + 2], w, q));
        }
        g = fmax(g, d);
    }
    return sqrt(g);
}
/* the same in long double and without mk_geom: the plane where p projects inside the face, else the nearest of its
   three edges */
static long double seg2l(const long double *p, const long double *a, const long double *b)
{
    long double e[3], w[3], ee = 0, we = 0, s = 0;
    for (int k = 0; k < 3; k++) e[k] = b[k] - a[k], w[k] = p[k] - a[k], ee += e[k] * e[k], we += w[k] * e[k];
    const long double t = ee > 0 ? fminl(1, fmaxl(0, we / ee)) : 0;
    for (int k = 0; k < 3; k++) s += (w[k] - t * e[k]) * (w[k] - t * e[k]);
    return s;
}
static long double tri2l(const double *pd, const double *ad, const double *bd, const double *cd)
{
    long double p[3], x[3][3], n[3], e[3][3], nn = 0, best;
    for (int k = 0; k < 3; k++) p[k] = pd[k], x[0][k] = ad[k], x[1][k] = bd[k], x[2][k] = cd[k];
    for (int i = 0; i < 3; i++)
        for (int k = 0; k < 3; k++) e[i][k] = x[(i + 1) % 3][k] - x[i][k];
    for (int k = 0; k < 3; k++) n[k] = e[0][(k + 1) % 3] * e[1][(k + 2) % 3] - e[0][(k + 2) % 3] * e[1][(k + 1) % 3], nn += n[k] * n[k];
    best = fminl(seg2l(p, x[0], x[1]), fminl(seg2l(p, x[1], x[2]), seg2l(p, x[2], x[0])));
    int in = nn > 0;
    for (int i = 0; i < 3 && in; i++) { /* p on the inner side of each edge: (e_i x (p - x_i)) . n >= 0 */
        long double w[3], c[3], s = 0;
        for (int k = 0; k < 3; k++) w[k] = p[k] - x[i][k];
        for (int k = 0; k < 3; k++) c[k] = e[i][(k + 1) % 3] * w[(k + 2) % 3] - e[i][(k + 2) % 3] * w[(k + 1) % 3], s += c[k] * n[k];
        in = s >= 0;
    }
    if (in) {
        long double h = 0;
        for (int k = 0; k < 3; k++) h += n[k] * (p[k] - x[0][k]);
        best = fminl(best, h * h / nn);
    }
    return best;
}
static double farthestl(const mk_gmesh *P, const mk_gmesh *m)
{
    long double g = 0;
    for (int i = 0; i < P->nv; i++) {
        long double d = INFINITY;
        for (int t = 0; t < m->nt; t++) d = fminl(d, tri2l(P->V + 3 * i, m->V + 3 * m->T[3 * t], m->V + 3 * m->T[3 * t + 1], m->V + 3 * m->T[3 * t + 2]));
        g = fmaxl(g, d);
    }
    return (double)sqrtl(g);
}
/* an open square sheet in the plane z = z0, side L about (cx, cy), n x n quads */
static void sheet(tm_mesh *m, double cx, double cy, double z0, double L, int n)
{
    const int base = m->nv;
    for (int j = 0; j <= n; j++)
        for (int i = 0; i <= n; i++) tm_vert(m, cx - L / 2 + L * i / n, cy - L / 2 + L * j / n, z0);
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++) {
            const int a = base + j * (n + 1) + i, b = a + 1, c = a + n + 2, d = a + n + 1;
            tm_tri(m, a, b, c), tm_tri(m, a, c, d);
        }
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <signal.h>
#include <sys/wait.h>
#include <unistd.h>
static const int xr_t_[12] = {0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3};
static const double xr_v_[12] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
static void range_rows(void)
{
    {
        const int faces[12] = {0,2,1, 0,1,3, 0,3,2, 1,2,3};
        mk_refit_opts o;
        mk_refit_defaults(&o, 1);
        o.h = 0.125, o.vmin = 0;
        mk_gmesh m;
        const int built = mk_refit(xr_v_, 4, faces, 4, NULL, 0, &o, &m, NULL);
        const int valid = built == MK_REFIT_OK && m.nt > 0;
        mk_gmesh_free(&m);
        fail_dec_alloc = 1;
        const int rc = mk_refit(xr_v_, 4, faces, 4, NULL, 0, &o, &m, NULL);
        CHECK(valid && !fail_dec_alloc && rc == -1 && !m.V && !m.T && !m.nt,
              "refit when its decimator's first malloc fails: status %d, %d faces (-1, empty)", rc, m.nt);
        mk_gmesh_free(&m);
    }
    {
        const double sheetv[12] = {0,0,0, 2,0,0, 2,2,0, 0,2,0};
        const int sheett[6] = {0,1,2, 0,2,3};
        mk_refit_opts opt;
        double *fields[] = {&opt.nact, &opt.shell, &opt.shell_h, &opt.thin, &opt.gap_h, &opt.gap_ok,
                            &opt.gap_step, &opt.vmin, &opt.dec_h, &opt.maxedge, &opt.mm, &opt.grow_tol};
        int valid = 0, refused = 0;
        const int count = (int)(sizeof fields / sizeof fields[0]);
        for (int i = -1; i < count; i++) {
            mk_refit_defaults(&opt, 1);
            opt.h = 0.25, opt.vmin = 0;
            if (i >= 0) *fields[i] = INFINITY;
            mk_gmesh m;
            const int rc = mk_refit(sheetv, 4, sheett, 2, NULL, 0, &opt, &m, NULL);
            if (i < 0) valid = rc == MK_REFIT_OK && m.nt > 0;
            else refused += rc == -1 && !m.V && !m.T && !m.nt;
            mk_gmesh_free(&m);
        }
        CHECK(valid && refused == count, "open sheet, one infinite refit option at a time: %d of %d refused with empty output", refused, count);
    }
    double V[15];
    for (int i = 0; i < 12; i++) V[i] = xr_v_[i] + (i % 3 == 0 ? 3 : 0);
    V[12] = V[13] = V[14] = 0.125;
    mk_refit_obj a, b;
    mk_refit_pair R;
    mk_refit_opts o;
    mk_refit_defaults(&o, 1);
    o.reach = 10, o.gap_ok = 0;
    const int ok = !mk_refit_obj_init(&a, xr_v_, 4, xr_t_, 4, 1) && !mk_refit_obj_init(&b, V, 5, xr_t_, 4, 1);
    const int r = ok ? mk_refit_check(&a, &b, &o, &R) : -1;
    CHECK(ok && r == 0 && R.b_in_a == 0, "mk_refit_check, a tetrahedron 3 off the unit one, its pool's unused fifth vertex inside it: %d, %ld vertices inside (0)", r, ok ? R.b_in_a : -1L);
    if (ok) mk_refit_obj_free(&a), mk_refit_obj_free(&b);
    for (int k = 0; k < 2; k++) {
        fflush(NULL);
        const pid_t pid = fork();
        if (pid == 0) {
            alarm(2);
            mk_refit_opts z;
            mk_refit_defaults(&z, 1);
            z.hmin = k ? DBL_MAX : DBL_TRUE_MIN, z.edge = 0;
            mk_refit_report rep;
            mk_gmesh out;
            const int rc = mk_refit(xr_v_, 4, xr_t_, 4, NULL, 0, &z, &out, &rep);
            if (!rc) mk_gmesh_free(&out);
            _exit(rc == -1 ? 0 : 1);
        }
        int status = 0;
        if (pid > 0) waitpid(pid, &status, 0);
        CHECK(pid > 0 && WIFEXITED(status) && WEXITSTATUS(status) == 0, "mk_refit with hmin %s (its spacing cannot grow): -1 within 2 s", k ? "DBL_MAX" : "2^-1074");
    }
    mk_refit_opts first;
    mk_refit_defaults(&first, 1);
    first.h = 0.125, first.vmin = 0, first.dec_h = 0, first.edge = 0, first.thin = 0; /* no thin places: those are thin_rows' */
    mk_gmesh initial = {0};
    mk_refit_report ir;
    const int rc = mk_refit(xr_v_, 4, xr_t_, 4, NULL, 0, &first, &initial, &ir);
    CHECK(rc == 0, "the unit tetrahedron rebuilt at h 1/8: %d", rc);
    if (rc) return;
    const double base = ir.vol_out;
    mk_gmesh_free(&initial);
    int over = 0, bad = 0;
    double worst = 0;
    for (int k = 1; k <= 6; k++) {
        mk_refit_opts g = first;
        g.grow_max = 0.5, g.grow_tol = 1e-4, g.tries_target = 10, g.target = (1 + 0.1 * k) * base;
        mk_gmesh m = {0};
        mk_refit_report rr;
        const int s = mk_refit(xr_v_, 4, xr_t_, 4, NULL, 0, &g, &m, &rr);
        bad += s != 0, over += rr.vol_out > g.target, worst = fmax(worst, rr.vol_out / g.target);
        mk_gmesh_free(&m);
    }
    CHECK(!bad && !over, "grown to targets 1.1 to 1.6 times its volume: %d of 6 past the target (the most %.9g of it), %d failed", over, worst, bad);
}
static void snapped_refit_rows(void)
{
    mk_refit_opts o;
    mk_refit_defaults(&o,1);
    CHECK(o.snap == 0,"snap refit defaults to held extraction");
    o.h = 0.25; o.thin = 0; o.gap_h = 0; o.vmin = 0; o.dec_h = 0;
    {   /* At the shared face x=0, the neighbour at x=1 is also zero only because of x=2. */
        enum { halo = MK_REFIT_SNAP_HALO_, side = 3+2*halo };
        const int grid[3] = {side,side,side};
        const double origin[3] = {-2-halo,-halo,-halo};
        float field[side*side*side];
        for (int i = 0; i < side*side*side; i++) {
            const int x = i%side-2-halo;
            field[i] = x < 0 ? -8 : x == 0 ? 0 : x == 1 ? -1 : 16;
        }
        mk_gmesh tile;
        const int status = mk_mtet_core_(field,grid,origin,1,0.1,halo,&tile);
        int flat = 1;
        for (int v = 0; v < tile.nv; v++) flat &= tile.V[3*v] == 0;
        CHECK(!status && flat && tile.nv == 9 && tile.nt == 8,
              "snap tile boundary beside a zero plateau: %d shared vertices, %d outward faces",tile.nv,tile.nt);
        mk_gmesh_free(&tile);
    }
    const double box_lo[3] = {-2,-2,-1}, dims[3] = {4,4,1.234375};
    tm_mesh box = {0};
    tm_box(&box,box_lo,dims,1);
    mk_gmesh m = {0};
    mk_refit_report r;
    const double fractions[3] = {0.03125, 0.125, MK_REFIT_SNAP_EXACT};
    for (int i = 0; i < 3; i++) {
        o.snap = fractions[i];
        const int status = mk_refit(box.V,box.nv,box.T,box.nt,NULL,0,&o,&m,&r);
        double top = -INFINITY;
        for (int v = 0; v < m.nv; v++) {
            const double *p = m.V+3*v;
            if (fabs(p[0]) < 1 && fabs(p[1]) < 1) top = fmax(top,p[2]);
        }
        CHECK(status == MK_REFIT_OK && clean(&m) && r.gap == o.gap && fabs(top-(i == 1 ? 0.25 : 0.234375)) < 1e-10,
              "snap refit fraction %.5f: flat face at %.6f, field gap %.3f mm independent of h",o.snap,top,r.gap);
        mk_gmesh_free(&m);
    }
    const double invalid[] = {-0.1,0.5,1,INFINITY,NAN};
    int refused = 0;
    mk_refit_obj bx;
    mk_refit_obj_init(&bx,box.V,box.nv,box.T,box.nt,1);
    mk_refit_pair pr;
    for (int i = 0; i < 5; i++) {
        o.snap = invalid[i];
        refused += mk_refit(box.V,box.nv,box.T,box.nt,NULL,0,&o,&m,&r) == -1 && !m.nt && !m.V;
        refused += mk_refit_check(&bx,&bx,&o,&pr) == -1;
        mk_gmesh_free(&m);
    }
    o.snap = 0.1;
    o.gap = NAN;
    refused += mk_refit_check(&bx,&bx,&o,&pr) == -1;
    CHECK(refused == 11,"snap refit and contact checker: %d/11 invalid option refusals",refused);
    mk_refit_obj_free(&bx); tm_free(&box);

    tm_mesh a = {0}, b = {0};
    sheet(&a,0,0,0,2,1); sheet(&b,0,0,0.0625,2,1);
    mk_refit_obj oa, ob;
    mk_refit_obj_init(&oa,a.V,a.nv,a.T,a.nt,0); mk_refit_obj_init(&ob,b.V,b.nv,b.T,b.nt,0);
    o.gap = 0.07; o.gap_ok = 0.05; o.reach = 0.01;
    const double on[3] = {0,0,0}, near[3] = {0,0,0x1p-51};
    CHECK(mk_refit_node_distance_(0x1p-51,0x1p-49,&oa.B,0,on) == 0 &&
          mk_refit_node_distance_(0x1p-51,0x1p-49,&oa.B,0,near) == 0x1p-51,
          "snap exact refit: a point on a triangle and a nearby off-face point stay distinct");
    const int s0 = mk_refit_check(&oa,&ob,&o,&pr);
    const double g0 = pr.gap; const int checked = pr.tested;
    o.gap = 0.01; o.gap_ok = 0.07; o.reach = 2;
    const int s1 = mk_refit_check(&oa,&ob,&o,&pr);
    CHECK(s0 == 1 && checked && s1 == 1 && g0 == 0.0625 && pr.gap == g0,
          "snap face clearance uses the larger of gap and gap_ok even beyond reach: two sheets %.4f mm apart",g0);
    mk_refit_obj_free(&oa); mk_refit_obj_free(&ob); tm_free(&a); tm_free(&b);

    const double c0[3] = {0,0,0}, c1[3] = {1.5,0,0};
    tm_sphere(&a,1,c0,4); tm_sphere(&b,1,c1,4);
    mk_refit_obj_init(&ob,b.V,b.nv,b.T,b.nt,1);
    mk_refit_defaults(&o,1); o.h = 0.1; o.thin = 0; o.snap = MK_MTET_SNAP_DEFAULT; o.gap_h = 0;
    const int st = mk_refit(a.V,a.nv,a.T,a.nt,&ob,1,&o,&m,&r);
    CHECK(st == MK_REFIT_OK && clean(&m) && !r.contacts && r.least_gap >= o.gap,
          "snap overlapping balls: least face gap %.4f mm against %.2f after %d tries",r.least_gap,o.gap,r.tries);
    mk_gmesh_free(&m); mk_refit_obj_free(&ob); tm_free(&b);
    sheet(&b,0,0,0.003,3,24);
    mk_refit_obj_init(&ob,b.V,b.nv,b.T,b.nt,0);
    const int ss = mk_refit(a.V,a.nv,a.T,a.nt,&ob,1,&o,&m,&r);
    const double gap = m.nt ? gapbf(m.V,m.nv,b.V,b.T,b.nt) : -1;
    CHECK(ss == MK_REFIT_OK && clean(&m) && r.pieces_out == 2 && gap >= o.gap && r.least_gap >= o.gap,
          "snap ball split by an open sheet: %d pieces, measured gap %.4f mm against %.2f",r.pieces_out,gap,o.gap);
    mk_gmesh_free(&m); mk_refit_obj_free(&ob); tm_free(&a); tm_free(&b);

    /* An oblique capped tube crosses a tile seam. A box clips the same side along its length. */
    enum { sides = 20 };
    for (int end = 0; end < 2; end++) {
        const double x = end ? 8.21 : -7.67;
        tm_vert(&a,x,0.02*x,0.03*x);
        for (int j = 0; j < sides; j++) {
            const double angle = 2*T_PI*j/sides;
            tm_vert(&a,x,0.02*x+0.51*cos(angle),0.03*x+0.51*sin(angle));
        }
    }
    for (int j = 0; j < sides; j++) {
        const int k = 1+j, l = 1+(j+1)%sides, u = sides+1;
        tm_tri(&a,0,l,k); tm_tri(&a,u,u+k,u+l);
        tm_tri(&a,k,l,u+l); tm_tri(&a,k,u+l,u+k);
    }
    const double wall_lo[3] = {-10,0.35,-2}, wall_size[3] = {20,2,4};
    tm_box(&b,wall_lo,wall_size,1);
    mk_refit_obj_init(&ob,b.V,b.nv,b.T,b.nt,1);
    o.h = 0.18; o.gap = 0.07; o.thin = 0; o.vmin = 0.01; o.dec_h = 0.2;
    uint64_t bytes[2]; int ok = 1;
#ifdef _OPENMP
    const int threads = omp_get_max_threads();
#endif
    for (int pass = 0; pass < 2; pass++) {
#ifdef _OPENMP
        omp_set_num_threads(pass+1);
#endif
        const int status = mk_refit(a.V,a.nv,a.T,a.nt,&ob,1,&o,&m,&r);
        double ymax = -INFINITY;
        for (int v = 0; v < m.nv; v++) ymax = fmax(ymax,m.V[3*v+1]);
        bytes[pass] = hashm(&m);
        const long padded = MK_REFIT_TILE+5;
        ok &= status == MK_REFIT_OK && clean(&m) && r.pieces_out == 1 && !r.lost && r.tiles > 1
            && r.nodes == r.tiles*padded*padded*padded && wall_lo[1]-ymax >= o.gap && r.least_gap >= o.gap;
        mk_gmesh_free(&m);
    }
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    CHECK(ok && bytes[0] == bytes[1],"snap thin tube beside a wall: %d piece across %ld tiles, gap %.4f mm, closed outward and repeatable",r.pieces_out,r.tiles,r.least_gap);
    mk_refit_obj_free(&ob); tm_free(&a); tm_free(&b);
}

/* Thin places. The shapes are known, so the thickness of a result is read along the shape's own middle: the largest
   inside ball whose centre lies in the plane across it (a plate: on the line through it). h is 1 throughout. */
enum { TP_ROD, TP_RING, TP_PLATE, TP_BACK, TP_TAPER, TP_WALL, TP_UNION, TP_FOLD };
static const char *const tp_name[] = {"rod", "ring", "plate", "plate wound inward", "taper", "rod on a wall", "two rods as one", "rod folded through itself"};
/* a tube of m rings about the points c (and the direction up), joined end to end or capped */
static void tp_tube(tm_mesh *m, int rings, int sides, const double (*c)[3], const double (*ax)[3], const double *r, int closed)
{
    const int b = m->nv;
    for (int i = 0; i < rings; i++) {
        /* two directions across the tube's axis: y, and the axis times y */
        const double *a = ax[i], u[3] = {-a[2], 0, a[0]}, v[3] = {0, 1, 0}, l = sqrt(u[0] * u[0] + u[2] * u[2]);
        for (int j = 0; j < sides; j++) {
            const double t = 2 * T_PI * j / sides, p = r[i] * cos(t), q = r[i] * sin(t);
            tm_vert(m, c[i][0] + p * v[0] + q * u[0] / l, c[i][1] + p * v[1], c[i][2] + p * v[2] + q * u[2] / l);
        }
    }
    for (int i = 0; i + !closed < rings; i++)
        for (int j = 0; j < sides; j++) {
            const int k = (j + 1) % sides, p = b + i * sides, q = b + (i + 1) % rings * sides;
            tm_tri(m, p + j, p + k, q + k), tm_tri(m, p + j, q + k, q + j);
        }
    if (closed) return;
    const int lo = tm_vert(m, c[0][0], c[0][1], c[0][2]), hi = tm_vert(m, c[rings - 1][0], c[rings - 1][1], c[rings - 1][2]), e = b + (rings - 1) * sides;
    for (int j = 0; j < sides; j++) tm_tri(m, lo, b + (j + 1) % sides, b + j), tm_tri(m, hi, e + j, e + (j + 1) % sides);
}
/* the largest inside ball of B centred within 1.2 of p in the plane of y and z, or with plate on the line along y */
static double tp_ball(const mk_bvh *B, const double *p, const double *z, int plate)
{
    double best = -1, o[2] = {0, 0}, s = 0.6;
    for (int it = 0; it < 14; it++, s *= 0.6) {
        const double c0[2] = {o[0], o[1]};
        for (int i = -2; i <= 2; i++)
            for (int j = plate ? 0 : -2; j <= (plate ? 0 : 2); j++) {
                const double a = c0[0] + i * s, b = c0[1] + j * s, c[3] = {p[0] + b * z[0], p[1] + a, p[2] + b * z[2]};
                double q[3];
                int t;
                if (fabs(a) > 1.2 || fabs(b) > 1.2 || !mk_bvh_inside(B, c)) continue;
                const double d = sqrt(mk_bvh_nearest(B, c, INFINITY, &t, q));
                if (d > best) best = d, o[0] = a, o[1] = b;
            }
    }
    return best;
}
static int tp_same(const mk_gmesh *a, const mk_gmesh *b)
{
    return a->nv == b->nv && a->nt == b->nt && a->nt && !memcmp(a->V, b->V, sizeof *a->V * 3 * (size_t)a->nv) && !memcmp(a->T, b->T, sizeof *a->T * 3 * (size_t)a->nt);
}
static void tp_case(int shape, double rad, double snap, double dec, const double *off)
{
    enum { N = 48 };
    double c[N][3], ax[N][3], r[N], mid[64][3], az[64][3];
    int nmid = 0;
    tm_mesh S = {0}, W = {0};
    mk_refit_obj ob = {0};
    if (shape == TP_RING)
        for (int i = 0; i < N; i++) {
            const double t = 2 * T_PI * i / N, p[3] = {off[0] + 6 * cos(t), off[1], off[2] + 6 * sin(t)}, a[3] = {-sin(t), 0, cos(t)}, z[3] = {cos(t), 0, sin(t)};
            memcpy(c[i], p, sizeof p), memcpy(ax[i], a, sizeof a), r[i] = rad, memcpy(mid[nmid], p, sizeof p), memcpy(az[nmid++], z, sizeof z);
        }
    else
        for (int i = 0; i < N; i++) {
            const double x = -8 + 16.0 * i / (N - 1), a[3] = {1, 0, 0}, p[3] = {off[0] + x, off[1], off[2]}, z[3] = {0, 0, 1};
            memcpy(c[i], p, sizeof p), memcpy(ax[i], a, sizeof a), r[i] = shape == TP_TAPER ? fmax(rad, fmin(3, rad + 0.35 * (x + 1))) : rad;
            if (fabs(x) < 6.5) memcpy(mid[nmid], p, sizeof p), memcpy(az[nmid++], z, sizeof z);
        }
    if (shape == TP_PLATE || shape == TP_BACK) {
        const double lo[3] = {off[0] - 7, off[1] - rad, off[2] - 5}, dim[3] = {14, 2 * rad, 10};
        tm_box(&S, lo, dim, 4);
        if (shape == TP_BACK)
            for (int t = 0; t < S.nt; t++) { const int v = S.T[3 * t]; S.T[3 * t] = S.T[3 * t + 1], S.T[3 * t + 1] = v; }
    } else if (shape == TP_FOLD) { /* a rod that turns back along itself, its two arms overlapping */
        for (int i = 0; i < N; i++) {
            const double t = -T_PI / 2 + T_PI * (i - 15) / 17, R = 0.8 * rad;
            double p[3] = {off[0] + 4, off[1], off[2]}, a[3] = {1, 0, 0};
            if (i < 15) p[0] -= 0.8 * (15 - i), p[2] -= R;
            else if (i > 32) p[0] -= 0.8 * (i - 32), p[2] += R, a[0] = -1;
            else p[0] += R * cos(t), p[2] += R * sin(t), a[0] = -sin(t), a[2] = cos(t);
            memcpy(c[i], p, sizeof p), memcpy(ax[i], a, sizeof a), r[i] = rad;
        }
        nmid = 0;
        tp_tube(&S, N, 16, c, ax, r, 0);
    } else {
        tp_tube(&S, N, 24, c, ax, r, shape == TP_RING);
        if (shape == TP_UNION) {
            for (int i = 0; i < N; i++) c[i][0] += 3.3, c[i][1] += 0.6 * rad;
            tp_tube(&S, N, 24, c, ax, r, 0);
        }
    }
    if (shape == TP_WALL) {
        const double lo[3] = {-20, off[1] + rad, -20}, dim[3] = {40, 6, 40};
        tm_box(&W, lo, dim, 1), mk_refit_obj_init(&ob, W.V, W.nv, W.T, W.nt, 1);
    }
    mk_refit_opts o;
    mk_refit_defaults(&o, 1);
    o.h = 1, o.thin = 9, o.vmin = 0, o.snap = snap, o.dec_h = dec, o.gap = o.gap_ok = 0.25, o.gap_h = 0;
    const int nob = shape == TP_WALL;
    mk_gmesh a = {0}, b = {0}, l = {0};
    mk_refit_report ra, rb, rl;
    const int sa = mk_refit(S.V, S.nv, S.T, S.nt, &ob, nob, &o, &a, &ra), sb = a.nt ? mk_refit(a.V, a.nv, a.T, a.nt, &ob, nob, &o, &b, &rb) : -1;
    o.legacy_shell = 1;
    const int sl = a.nt && snap == 0 ? mk_refit(a.V, a.nv, a.T, a.nt, &ob, nob, &o, &l, &rl) : -1;
    double least = INFINITY, most = 0;
    mk_bvh B;
    if (a.nt && !mk_bvh_build(&B, a.V, a.T, a.nt)) {
        if (shape == TP_PLATE || shape == TP_BACK)
            for (int i = 0; i < 35; i++) {
                const double p[3] = {off[0] + 1.75 * (i % 7 - 3), off[1], off[2] + 1.75 * (i / 7 - 2)}, z[3] = {0, 0, 1}, d = tp_ball(&B, p, z, 1);
                least = fmin(least, d), most = fmax(most, d);
            }
        else
            for (int i = 0; i < nmid; i++) {
                const double d = tp_ball(&B, mid[i], az[i], 0);
                least = fmin(least, d), most = fmax(most, d);
            }
        mk_bvh_free(&B);
    }
    /* 1 - 0.09: the width of two cells less the held crossings' loss; a neck beside a cone that widens fast keeps less */
    const double want = shape == TP_FOLD ? 0 : shape == TP_TAPER ? 0.7 : 0.91, cap = shape == TP_TAPER || shape == TP_FOLD || shape == TP_UNION ? INFINITY : fmax(rad, 1.4);
    const int whole = rad >= 0.95 && shape <= TP_PLATE; /* over the floor of a surface to keep (0.9 h): returned as it is the first time too */
    CHECK(sa == MK_REFIT_OK && sb == MK_REFIT_OK && clean(&a) && ra.pieces_out == 1 && !ra.lost && tp_same(&a, &b) && rb.tries == 1 && !rb.tiles && rb.h == ra.h && (!whole || !ra.tiles) && least >= want && most <= cap,
          "thin places, %s %.2f h, %s, dec_h %g: OK, 1 piece, the second call the same bytes; inside ball %.4f to %.4f h (at least %.2f, at most %.2f)", tp_name[shape], rad,
          snap == 0 ? "held" : "exact", dec, least, most, want, cap);
    if (sl == MK_REFIT_OK && l.nt)
        CHECK(rl.vol_out > 1.15 * ra.vol_out, "  with legacy_shell the second call grows it: %.2f to %.2f h^3", ra.vol_out, rl.vol_out);
    mk_gmesh_free(&a), mk_gmesh_free(&b), mk_gmesh_free(&l), mk_refit_obj_free(&ob), tm_free(&S), tm_free(&W);
}
/* a round rod beside a block that cuts it lengthwise and leaves a segment `left` high, called again on its own result */
static void tp_cut(double rad, double left)
{
    enum { N = 21 };
    double c[N][3], ax[N][3], r[N];
    for (int i = 0; i < N; i++) c[i][0] = 0.23 + 1.5 * i, c[i][1] = 0.31, c[i][2] = 0.17, ax[i][0] = 1, ax[i][1] = ax[i][2] = 0, r[i] = rad;
    tm_mesh S = {0}, W = {0};
    tp_tube(&S, N, 48, c, ax, r, 0);
    mk_refit_opts o;
    mk_refit_defaults(&o, 1);
    o.h = 1, o.thin = 10, o.vmin = 0, o.gap = 0.7, o.gap_ok = 0.5, o.gap_h = 0.6;
    const double top = 0.31 + rad - left - 1.3, lo[3] = {-60, top - 60, -60}, dim[3] = {120, 60, 120};
    tm_box(&W, lo, dim, 1);
    mk_refit_obj ob;
    mk_refit_obj_init(&ob, W.V, W.nv, W.T, W.nt, 1);
    mk_gmesh a = {0}, b = {0}, d = {0};
    mk_refit_report ra, rb, rd;
    const int sa = mk_refit(S.V, S.nv, S.T, S.nt, &ob, 1, &o, &a, &ra), sb = a.nt ? mk_refit(a.V, a.nv, a.T, a.nt, &ob, 1, &o, &b, &rb) : -1, sd = b.nt ? mk_refit(b.V, b.nv, b.T, b.nt, &ob, 1, &o, &d, &rd) : -1;
    double least = INFINITY;
    mk_bvh B;
    if (a.nt && !mk_bvh_build(&B, a.V, a.T, a.nt)) {
        for (int i = 2; i < 28; i++) { /* across the middle of what is left */
            const double p[3] = {0.23 + i, 0.31 + rad - 0.5 * left, 0.17}, z[3] = {0, 0, 1};
            least = fmin(least, tp_ball(&B, p, z, 0));
        }
        mk_bvh_free(&B);
    }
    CHECK(sa == 0 && sb == 0 && sd == 0 && clean(&a) && ra.pieces_out == 1 && tp_same(&a, &b) && tp_same(&b, &d) && least >= 0.91 && ra.least_gap >= 0.5,
          "a rod of %.1f h cut to %.1f h by a block: 1 piece, the same bytes three times, inside ball at least %.4f h, %.3f h off the block", rad, left, least, ra.least_gap);
    mk_gmesh_free(&a), mk_gmesh_free(&b), mk_gmesh_free(&d), mk_refit_obj_free(&ob), tm_free(&S), tm_free(&W);
}
static void thin_rows(void)
{
    const double off[3][3] = {{0.37, 0.5, 0.5}, {0.16, -0.27, 0.13}, {-0.15, 0, 0}}, rr[] = {0.3, 0.75, 1, 1.5, 3};
    for (int e = 0; e < 2; e++) {
        const double snap = e ? MK_REFIT_SNAP_EXACT : 0;
        for (int k = 0; k < 5; k++) {
            if (!e || k < 2) tp_case(TP_ROD, rr[k], snap, 0, off[k % 3]);
            if (!e) tp_case(TP_RING, rr[k], snap, 0, off[k % 3]);
        }
        tp_case(TP_ROD, 0.3, snap, 0.2, off[1]), tp_case(TP_PLATE, 0.6, snap, 0, off[1]), tp_case(TP_WALL, 0.75, snap, 0, off[1]);
        if (e) continue; /* exact crossings: one case a shape */
        tp_case(TP_PLATE, 0.1, snap, 0, off[0]), tp_case(TP_BACK, 0.3, snap, 0, off[0]), tp_case(TP_TAPER, 0.3, snap, 0, off[0]), tp_case(TP_WALL, 2.25, snap, 0, off[1]);
        tp_case(TP_UNION, 0.75, snap, 0, off[1]), tp_case(TP_FOLD, 1.2, snap, 0, off[0]), tp_case(TP_PLATE, 0.96, snap, 0, off[0]);
    }
    tp_cut(5, 3), tp_cut(5, 1), tp_cut(2, 2), tp_cut(2, 1), tp_cut(0.6, 0.6);
    mk_refit_opts o;
    mk_refit_defaults(&o, 1);
    const int l0 = o.legacy_shell;
    o.h = 1, o.thin = 9, o.vmin = 0;
    tm_mesh S = {0}, P = {0}, W = {0};
    const double lo[3] = {0.1, 0.2, 0.3}, dim[3] = {12, 5, 12};
    tm_box(&S, lo, dim, 2);
    mk_gmesh m = {0}, n = {0};
    mk_refit_report q, u;
    { /* five cells thick: nothing thin, so it comes back as it is, its square edges too */
        const int s = mk_refit(S.V, S.nv, S.T, S.nt, NULL, 0, &o, &m, &q);
        const mk_gmesh src = {S.V, S.T, S.nv, S.nt, NULL};
        CHECK(l0 == 0 && s == 0 && tp_same(&m, &src) && q.tries == 1 && !q.tiles && !q.nodes && fabs(q.vol_out / 720 - 1) < 1e-12 && q.vol_fine == q.vol_out && q.pieces_out == 1,
              "a box 5 h thick under `thin`, legacy_shell %d by default: returned as it is, volume %.3f (720), %ld tiles", l0, q.vol_out, q.tiles);
        mk_gmesh_free(&m);
        o.legacy_shell = 1;
        mk_refit(S.V, S.nv, S.T, S.nt, NULL, 0, &o, &m, &q);
        CHECK(q.vol_out > 1.5 * 720, "  with legacy_shell its whole surface moves out: volume %.1f (a shell of h: %.1f)", q.vol_out, 720 + 2 * (144 + 60 + 60) + T_PI * 29 + 4 * T_PI / 3);
        mk_gmesh_free(&m);
        int no = 0;
        o.legacy_shell = 2, no += mk_refit(S.V, S.nv, S.T, S.nt, NULL, 0, &o, &m, &q) == -1 && !m.nt, mk_gmesh_free(&m);
        o.legacy_shell = -1, no += mk_refit(S.V, S.nv, S.T, S.nt, NULL, 0, &o, &m, &q) == -1 && !m.nt, mk_gmesh_free(&m);
        CHECK(no == 2, "legacy_shell 2 and -1: %d of 2 refused", no);
        o.legacy_shell = 0;
    }
    { /* what keeps a source from coming back as it is */
        o.vmin = 800;
        const int s0 = mk_refit(S.V, S.nv, S.T, S.nt, NULL, 0, &o, &m, &q);
        mk_gmesh_free(&m), o.vmin = 0;
        o.target = 900, o.grow_max = 3;
        const int s1 = mk_refit(S.V, S.nv, S.T, S.nt, NULL, 0, &o, &n, &u);
        mk_gmesh_free(&n), o.target = 0;
        CHECK(s0 == MK_REFIT_EMPTY && q.dropped > 600 && s1 == 0 && u.vol_out > 870 && u.vol_out <= 900, "the same box under vmin 800: nothing left (%d, %.1f dropped); toward a volume of 900: %.2f", s0, q.dropped, u.vol_out);
        const double wl[3] = {-20, 5.3, -20}, wd[3] = {50, 6, 50}; /* 0.1 off the box */
        tm_box(&W, wl, wd, 1);
        mk_refit_obj ob;
        mk_refit_obj_init(&ob, W.V, W.nv, W.T, W.nt, 1);
        o.gap = 0.4, o.gap_ok = 0.05, o.gap_h = 0;
        const int s2 = mk_refit(S.V, S.nv, S.T, S.nt, &ob, 1, &o, &m, &q);
        CHECK(s2 == 0 && q.least_gap >= 0.3 && q.tiles > 0, "the same box 0.1 h off a wall, clear by gap_ok 0.05 but not by gap 0.4: built again, %.3f off", q.least_gap);
        mk_gmesh_free(&m), mk_refit_obj_free(&ob);
        const double il[3] = {4.1, 1.4, 4.3}, id[3] = {3, 2.6, 3};
        tm_box(&P, lo, dim, 2), tm_box(&P, il, id, 1);
        const int s3 = mk_refit(P.V, P.nv, P.T, P.nt, NULL, 0, &o, &m, &q);
        CHECK(s3 == 0 && q.pieces_in == 2 && q.pieces_out == 1 && q.tiles > 0 && q.vol_out < 721, "a box inside the box: built again as one piece, volume %.2f", q.vol_out);
        mk_gmesh_free(&m);
    }
    { /* a thin plate beside a thick one: only the piece under `thin` gets balls; and the same thin plate grown toward a volume */
        tm_mesh D = {0};
        const double tl[3] = {0.1, 20.2, 0.3}, td[3] = {12, 0.4, 12}, ul[3] = {0.1, 30.2, 0.3}, ud[3] = {12, 1.6, 12};
        tm_box(&D, lo, dim, 2), tm_box(&D, tl, td, 2), tm_box(&D, ul, ud, 2);
        o.thin = 1;
        const int s = mk_refit(D.V, D.nv, D.T, D.nt, NULL, 0, &o, &m, &q), s2 = m.nt ? mk_refit(m.V, m.nv, m.T, m.nt, NULL, 0, &o, &n, &u) : -1;
        double top[2] = {-INFINITY, -INFINITY}, thick = 0;
        for (int v = 0; v < m.nv; v++) {
            const double y = m.V[3 * v + 1];
            if (y < 12) top[0] = fmax(top[0], y);
            else if (y > 26) top[1] = fmax(top[1], y);
            else thick = fmax(thick, 2 * fabs(y - 20.4));
        }
        CHECK(s == 0 && s2 == 0 && q.pieces_out == 3 && top[0] < 5.3 && top[1] < 31.9 && thick > 1.82 && thick < 2.6, "plates 0.4 and 1.6 h and a box 5 h thick, thin 1: three pieces, the thin plate %.3f h thick, the others' tops at %.3f (5.2) and %.3f (31.8)", thick, top[0], top[1]);
        mk_gmesh_free(&m), mk_gmesh_free(&n);
        tm_mesh E = {0};
        tm_box(&E, tl, td, 2);
        o.thin = 9, o.target = 700, o.grow_max = 4, o.grow_tol = 0.02;
        const int s3 = mk_refit(E.V, E.nv, E.T, E.nt, NULL, 0, &o, &m, &q);
        CHECK(s3 == 0 && q.vol_out <= 700 && q.vol_out > 680 && q.tries < 7 && q.grow < 1, "the plate toward a volume of 700: %.2f in %d tries, grown %.3f", q.vol_out, q.tries, q.grow);
        mk_gmesh_free(&m), tm_free(&D), tm_free(&E), o.target = 0;
    }
    { /* squeezed: a plate 0.4 h thick between two walls 2 h apart with 0.25 h to keep off each */
        tm_mesh E = {0}, A = {0}, C = {0};
        const double tl[3] = {0.1, -0.13, 0.3}, td[3] = {12, 0.4, 12}, al[3] = {-9, 1.07, -9}, ad[3] = {30, 5, 30}, cl[3] = {-9, -5.93, -9};
        tm_box(&E, tl, td, 2), tm_box(&A, al, ad, 1), tm_box(&C, cl, ad, 1);
        mk_refit_obj w[2];
        mk_refit_obj_init(w, A.V, A.nv, A.T, A.nt, 1), mk_refit_obj_init(w + 1, C.V, C.nv, C.T, C.nt, 1);
        o.gap = o.gap_ok = 0.25, o.gap_h = 0, o.snap = MK_REFIT_SNAP_EXACT;
        const int s = mk_refit(E.V, E.nv, E.T, E.nt, w, 2, &o, &m, &q), s2 = m.nt ? mk_refit(m.V, m.nv, m.T, m.nt, w, 2, &o, &n, &u) : -1;
        double a = INFINITY, b = -INFINITY;
        for (int v = 0; v < m.nv; v++) a = fmin(a, m.V[3 * v + 1]), b = fmax(b, m.V[3 * v + 1]);
        CHECK(s == 0 && s2 == 0 && q.pieces_out == 1 && b - a > 1.3 && b - a <= 1.5 + 1e-9 && q.least_gap >= 0.25 - 1e-9 && tp_same(&m, &n),
              "a plate 0.4 h thick with room for 1.5 h: 1 piece, %.4f h thick, %.4f h off the walls, the same bytes again", b - a, q.least_gap);
        mk_gmesh_free(&m), mk_gmesh_free(&n), mk_refit_obj_free(w), mk_refit_obj_free(w + 1), tm_free(&E), tm_free(&A), tm_free(&C);
    }
    { /* squeezed: a rod of 0.3 h in a slot 2 h wide, where a ball loses most */
        double c[21][3], ax[21][3], r[21];
        for (int i = 0; i < 21; i++) c[i][0] = 0.23 + 0.7 * i, c[i][1] = 0.37, c[i][2] = 0.5, ax[i][0] = 1, ax[i][1] = ax[i][2] = 0, r[i] = 0.3;
        tm_mesh E = {0}, A = {0};
        const double al[3] = {-9, 1.37, -9}, ad[3] = {35, 5, 30}, cl[3] = {-9, -5.63, -9};
        tp_tube(&E, 21, 24, c, ax, r, 0), tm_box(&A, al, ad, 1);
        mk_refit_obj w[2];
        tm_mesh C = {0};
        tm_box(&C, cl, ad, 1);
        mk_refit_obj_init(w, A.V, A.nv, A.T, A.nt, 1), mk_refit_obj_init(w + 1, C.V, C.nv, C.T, C.nt, 1);
        o.snap = 0;
        const int s = mk_refit(E.V, E.nv, E.T, E.nt, w, 2, &o, &m, &q), s2 = m.nt ? mk_refit(m.V, m.nv, m.T, m.nt, w, 2, &o, &n, &u) : -1;
        CHECK(s == 0 && s2 == 0 && q.pieces_out == 1 && q.vol_out > 12 && q.vol_out < 35 && tp_same(&m, &n), "a rod of 0.3 h with room for 0.75 h: 1 piece, volume %.2f (a rod of 0.75 h: 24.7), the same bytes again (%.2f)", q.vol_out, u.vol_out);
        mk_gmesh_free(&m), mk_gmesh_free(&n), mk_refit_obj_free(w), mk_refit_obj_free(w + 1), tm_free(&E), tm_free(&A), tm_free(&C);
    }
    { /* two rods overlapping under MK_REFIT_PARITY: each is three cells thick, the walls left round the hollow are not */
        double c[21][3], ax[21][3], r[21];
        tm_mesh E = {0};
        for (int p = 0; p < 2; p++) {
            for (int i = 0; i < 21; i++) c[i][0] = 0.23 + 0.7 * i + 1.3 * p, c[i][1] = 0.31 + 0.9 * p, c[i][2] = 0.17, ax[i][0] = 1, ax[i][1] = ax[i][2] = 0, r[i] = 1.5;
            tp_tube(&E, 21, 24, c, ax, r, 0);
        }
        mk_refit_defaults(&o, 1), o.h = 1, o.thin = 9, o.vmin = 0, o.sign = MK_REFIT_PARITY;
        const int s = mk_refit(E.V, E.nv, E.T, E.nt, NULL, 0, &o, &m, &q), s2 = m.nt ? mk_refit(m.V, m.nv, m.T, m.nt, NULL, 0, &o, &n, &u) : -1;
        CHECK(s == 0 && s2 == 0 && q.pieces_out == 1 && q.tries == 1 && tp_same(&m, &n), "two rods of 1.5 h overlapping, PARITY: 1 piece, volume %.2f, the same bytes again (%.2f)", q.vol_out, u.vol_out);
        int settled = 0;
        mk_gmesh_free(&n);
        const int s3 = mk_refit_once_(E.V, E.nv, E.T, E.nt, NULL, 0, &o, &n, &u, &settled); /* mk_refit gives what its repeats left to a call of its own: not here */
        CHECK(s3 == 0 && settled && tp_same(&m, &n), "  settled by the repeats with more balls alone (%d): volume %.2f", settled, u.vol_out);
        mk_gmesh_free(&m), mk_gmesh_free(&n), tm_free(&E);
    }
    { /* a strip 1.25 h thick in units whose squares' squares leave double's range */
        const int e[4] = {0, -40, -330, 270};
        double v[4] = {0};
        int ok = 1;
        for (int i = 0; i < 4; i++) {
            const double unit = scalbn(1, e[i]), lo[3] = {0, 0, 0}, d[3] = {4 * unit, 2 * unit, 0.5 * unit};
            tm_mesh B = {0};
            tm_box(&B, lo, d, 1);
            mk_refit_defaults(&o, unit), o.h = 0.4 * unit, o.vmin = 0;
            ok &= mk_refit(B.V, B.nv, B.T, B.nt, NULL, 0, &o, &m, &q) == MK_REFIT_OK && q.tiles > 0;
            v[i] = q.vol_out / unit / unit / unit;
            mk_gmesh_free(&m), tm_free(&B);
        }
        CHECK(ok && v[0] > 6.5 && v[0] < 10.5 && fabs(v[1] / v[0] - 1) < 1e-9 && fabs(v[2] / v[0] - 1) < 0.06 && fabs(v[3] / v[0] - 1) < 0.06,
              "a strip of 1.25 h (volume 4) in units of 1, 2^-40, 2^-330 and 2^270: thickened to %.3f, %.3f, %.3f and %.3f", v[0], v[1], v[2], v[3]);
    }
    tm_mesh E = {0};
    const double fl[3] = {0.1, 20.2, 0.3}, fd[3] = {12, 0.4, 12};
    tm_box(&E, fl, fd, 40);
    mk_refit_defaults(&o, 1), o.h = 0.5, o.thin = 9;
    { /* more faces than one block of the scan */
        const int s = mk_refit(E.V, E.nv, E.T, E.nt, NULL, 0, &o, &m, &q);
        CHECK(s == 0 && q.pieces_out == 1 && q.vol_out > 0.92 * 144 && q.vol_out < 1.4 * 144, "a plate of %d faces, 0.8 h thick: 1 piece, volume %.2f (2 h thick: 144)", E.nt, q.vol_out);
        mk_gmesh_free(&m);
        mk_refit_src_ Q;
        int none, got = !mk_refit_src_init_(&Q, E.V, E.nv, E.T, E.nt, fl, MK_REFIT_UNION) && !mk_refit_balls_(&Q, E.V, NULL, 0, 9, 0.5, 0, 0, 1, MK_REFIT_MAKE_, &none);
        double a = INFINITY, b = -INFINITY;
        for (long i = 0; got && i < Q.nball; i++)
            if (fabs(Q.ball[4 * i] - 6.1) < 1) a = fmin(a, Q.ball[4 * i + 2]), b = fmax(b, Q.ball[4 * i + 2]);
        CHECK(got && a < 1 && b > 11.6, "  its %ld balls reach across it, z %.3f to %.3f (0.3 to 12.3)", Q.nball, a, b);
        mk_refit_src_free_(&Q);
    }
#ifdef _OPENMP
    { /* the same bytes at any thread count */
        uint64_t hs[3];
        for (int i = 0; i < 3; i++) {
            omp_set_num_threads(i == 0 ? 1 : i == 1 ? 2 : 12);
            mk_refit(E.V, E.nv, E.T, E.nt, NULL, 0, &o, &m, &q);
            hs[i] = hashm(&m), mk_gmesh_free(&m);
        }
        CHECK(hs[0] == hs[1] && hs[0] == hs[2], "a thin plate of %d faces: the same bytes at 1, 2 and 12 threads (%016llx)", E.nt, (unsigned long long)hs[0]);
    }
#endif
    tm_free(&E), tm_free(&S), tm_free(&P), tm_free(&W);
}

/* what comes back as it is and what must not, and calls on a result: s twice under o, the volume and pieces of the first */
static int again2_(const tm_mesh *s, const mk_refit_obj *w, int nw, const mk_refit_opts *o, mk_refit_report *q, mk_refit_report *u)
{
    mk_gmesh m = {0}, n = {0};
    memset(u, 0, sizeof *u);
    const int a = mk_refit(s->V, s->nv, s->T, s->nt, w, nw, o, &m, q), b = a == MK_REFIT_OK ? mk_refit(m.V, m.nv, m.T, m.nt, w, nw, o, &n, u) : -1;
    const int same = a == MK_REFIT_OK && b == MK_REFIT_OK && clean(&m) && tp_same(&m, &n);
    mk_gmesh_free(&m), mk_gmesh_free(&n);
    return same;
}
static int again_(const tm_mesh *s, const mk_refit_opts *o, mk_refit_report *q, mk_refit_report *u) { return again2_(s, NULL, 0, o, q, u); }
static void again_rows(void)
{
    mk_refit_opts o;
    mk_refit_report q, u;
    mk_refit_defaults(&o, 1), o.h = 1, o.thin = 9, o.vmin = 0, o.maxedge = 8;
    const double lo[3] = {0.1, 0.2, 0.3}, d[3] = {10, 10, 3}, l2[3] = {6.1, 0.2, 0.3}, l3[3] = {0.1, 0.2, 3.3};
    { /* closed pieces that cover one another or meet face on face: their faces cross nowhere */
        const double *at[3] = {lo, l2, l3}, want[3] = {300, 480, 600};
        int ok = 0;
        double v[3];
        for (int i = 0; i < 3; i++) {
            tm_mesh S = {0};
            tm_box(&S, lo, d, 1), tm_box(&S, at[i], d, 1);
            ok += again_(&S, &o, &q, &u) && q.pieces_out == 1 && fabs(q.vol_out / want[i] - 1) < 0.1;
            v[i] = q.vol_out;
            tm_free(&S);
        }
        CHECK(ok == 3, "a plate given twice, two over one another in one plane, two face on face: %d of 3 one piece, the same bytes again, volume %.1f, %.1f and %.1f (300, 480 and 600)", ok, v[0], v[1], v[2]);
    }
    { /* MK_REFIT_PARITY: a plate in the box of a ring round it, and a hollow ball whose cavity is kept */
        enum { N = 36 };
        double c[N][3], ax[N][3], r[N];
        for (int i = 0; i < N; i++) {
            const double a = 2 * T_PI * i / N;
            c[i][0] = 12 * cos(a), c[i][1] = 0.37, c[i][2] = 12 * sin(a), ax[i][0] = -sin(a), ax[i][1] = 0, ax[i][2] = cos(a), r[i] = 0.4;
        }
        tm_mesh S = {0}, H = {0};
        const double pl[3] = {-4.1, -0.7, -4.2}, pd[3] = {8, 2.2, 8}, z[3] = {0.1, 0.2, 0.3};
        tp_tube(&S, N, 12, c, ax, r, 1), tm_box(&S, pl, pd, 1);
        o.sign = MK_REFIT_PARITY;
        const int s = again_(&S, &o, &q, &u);
        CHECK(s && q.pieces_out == 2 && q.tiles > 0 && !u.tiles, "a thin ring round a plate, PARITY: two pieces, the same bytes again (volume %.2f, %.2f)", q.vol_out, u.vol_out);
        tm_sphere(&H, 8, z, 3);
        const int t0 = H.nt;
        tm_sphere(&H, 5, z, 3);
        for (int t = t0; t < H.nt; t++) { const int x = H.T[3 * t]; H.T[3 * t] = H.T[3 * t + 1], H.T[3 * t + 1] = x; }
        o.keep_voids = 1;
        const int k = again_(&H, &o, &q, &u);
        CHECK(k && q.pieces_out == 2 && q.vol_out > 1400 && q.vol_out < 1650, "a hollow ball, PARITY and its cavity kept: two pieces, the same bytes again (volume %.2f, %.2f)", q.vol_out, u.vol_out);
        tm_free(&S), tm_free(&H), o.sign = MK_REFIT_UNION, o.keep_voids = 0;
    }
    { /* a build by a snap fraction of 0.44, or decimated to 0.5 h, loses more of a ball */
        const double b1[3] = {8, 2.3, 1.6}, b2[3] = {5, 0.5, 0.7};
        int ok = 0;
        double v[4];
        for (int i = 0; i < 4; i++) {
            tm_mesh S = {0};
            tm_box(&S, lo, i & 1 ? b2 : b1, 1);
            o.snap = i < 2 ? 0.44 : 0, o.dec_h = i < 2 ? 0.2 : 0.5;
            ok += again_(&S, &o, &q, &u), v[i] = q.vol_out;
            tm_free(&S);
        }
        o.snap = 0, o.dec_h = 0.2;
        CHECK(ok == 4, "thin bars, snap 0.44 and dec_h 0.5: %d of 4 the same bytes again (volume %.2f, %.2f, %.2f, %.2f)", ok, v[0], v[1], v[2], v[3]);
    }
    { /* a box cut by two leaning walls, in contact after the first try: the next call looks at what the wider gap left */
        int ok = 0, tries = 0;
        double v = 0;
        for (int i = 0; i < 4; i += 3) {
            tm_mesh S = {0}, A = {0}, C = {0};
            const double bl[3] = {0.1, 0.2, 0.3}, bd[3] = {12, 8, 12}, al[3] = {-9, 5.9 + 0.1 * i, -9}, ad[3] = {30, 5, 30}, cl[3] = {-9, -2.3, -9};
            tm_box(&S, bl, bd, 1), tm_box(&A, al, ad, 1), tm_box(&C, cl, ad, 1);
            for (int k = 0; k < A.nv; k++) A.V[3 * k + 1] += 0.03 * A.V[3 * k], C.V[3 * k + 1] += 0.03 * C.V[3 * k];
            mk_refit_obj w[2];
            mk_refit_obj_init(w, A.V, A.nv, A.T, A.nt, 1), mk_refit_obj_init(w + 1, C.V, C.nv, C.T, C.nt, 1);
            o.gap = o.gap_ok = 0.4, o.gap_h = 0, o.gap_step = 0.6, o.reach = 4;
            const int s = again2_(&S, w, 2, &o, &q, &u);
            ok += s, tries += q.tries > 1, v = q.vol_out;
            mk_refit_obj_free(w), mk_refit_obj_free(w + 1), tm_free(&S), tm_free(&A), tm_free(&C);
        }
        CHECK(ok == 2 && tries == 2, "a box cut to a plate by two walls: %d of 2 the same bytes again, %d built at a wider gap, volume %.2f", ok, tries, v);
        { /* the same with the spacing from the budget, the delivered surface's own in the report; and no memory while it is given back */
            tm_mesh S = {0}, A = {0}, C = {0};
            const double bl[3] = {0.1, 0.2, 0.3}, bd[3] = {12, 8, 12}, al[3] = {-9, 5.9, -9}, ad[3] = {30, 5, 30}, cl[3] = {-9, -2.3, -9};
            tm_box(&S, bl, bd, 1), tm_box(&A, al, ad, 1), tm_box(&C, cl, ad, 1);
            for (int k = 0; k < A.nv; k++) A.V[3 * k + 1] += 0.03 * A.V[3 * k], C.V[3 * k + 1] += 0.03 * C.V[3 * k];
            mk_refit_obj w[2];
            mk_refit_obj_init(w, A.V, A.nv, A.T, A.nt, 1), mk_refit_obj_init(w + 1, C.V, C.nv, C.T, C.nt, 1);
            o.h = 0, o.hmin = 0.05, o.nact = 2000;
            mk_gmesh m = {0}, n = {0};
            (void)mk_refit(S.V, S.nv, S.T, S.nt, NULL, 0, &o, &n, &u), mk_gmesh_free(&n);
            const double h0 = u.h; /* the source's own spacing */
            refit_mallocs = 0;
            const int a = mk_refit(S.V, S.nv, S.T, S.nt, w, 2, &o, &m, &q);
            const long all = refit_mallocs;
            o.h = q.h;
            const int b = a == MK_REFIT_OK ? mk_refit(m.V, m.nv, m.T, m.nt, w, 2, &o, &n, &u) : -1;
            CHECK(b == MK_REFIT_OK && q.h < h0 && tp_same(&m, &n), "  from a budget: built at %.4f, then at %.4f, the one reported; at that one the same bytes again", h0, q.h);
            mk_gmesh_free(&m), mk_gmesh_free(&n), o.h = 0;
            int empty = 0;
            for (int i = 0; i < 3; i++) {
                refit_mallocs = 0;
                refit_fail = all - i;
                const int c = mk_refit(S.V, S.nv, S.T, S.nt, w, 2, &o, &m, &u);
                empty += c == -1 && !m.V && !m.T && !m.nt && u.status == MK_REFIT_EMPTY && u.worst == -1 && !u.vol_out;
                mk_gmesh_free(&m);
            }
            refit_fail = 0;
            CHECK(empty == 3, "  each of its last 3 allocations failing: %d of 3 return -1 with no mesh and an empty report", empty);
            /* the first call alone, counted: the allocations after it are the call inside's (the last 3 above are not).
               A fixed spacing near the budget's keeps these calls cheap whatever the budget's search does */
            int settled = 1, inner = 0;
            o.h = 1.4;
            refit_mallocs = 0;
            (void)mk_refit_once_(S.V, S.nv, S.T, S.nt, w, 2, &o, &m, &u, &settled), mk_gmesh_free(&m);
            const long first = refit_mallocs;
            for (int i = 0; i < 3 && !settled; i++) {
                refit_mallocs = 0;
                refit_fail = first + 1 + i;
                const int c = mk_refit(S.V, S.nv, S.T, S.nt, w, 2, &o, &m, &u);
                inner += c == -1 && !m.V && !m.T && !m.nt && u.status == MK_REFIT_EMPTY && u.worst == -1 && !u.vol_out;
                mk_gmesh_free(&m);
            }
            refit_fail = 0;
            CHECK(!settled && inner == 3, "  each of the first 3 allocations of the call inside failing (%ld before it): %d of 3 return -1 with no mesh and an empty report", first, inner);
            mk_refit_obj_free(w), mk_refit_obj_free(w + 1), tm_free(&S), tm_free(&A), tm_free(&C);
        }
        mk_refit_defaults(&o, 1), o.h = 1, o.thin = 9, o.vmin = 0, o.maxedge = 8;
    }
    { /* 2^27 h from 0, where a sample's own rounding is over 1e-9 h */
        double v[2];
        for (int i = 0; i < 2; i++) {
            tm_mesh S = {0};
            const double w[3] = {6, 5, 2.3};
            tm_box(&S, lo, w, 1);
            for (int k = 0; k < S.nv; k++) { const double x = S.V[3 * k]; S.V[3 * k] += 0.5 * S.V[3 * k + 2], S.V[3 * k + 2] += 0.4 * x, S.V[3 * k + 1] *= 1 - 0.1 * x; } /* a leaning wedge */
            for (int k = 0; k < 3 * S.nv; k++) S.V[k] += i * 0x1p27;
            v[i] = again_(&S, &o, &q, &u) ? q.vol_out : 0;
            tm_free(&S);
        }
        CHECK(v[0] > 0 && fabs(v[1] / v[0] - 1) < 0.05, "a thin wedge at 0 and 2^27 h from it: volume %.3f and %.3f, the same bytes again", v[0], v[1]);
    }
    { /* a cube just over vmin, its corners rounded off under it, beside a thin plate */
        tm_mesh S = {0};
        const double pd[3] = {12, 12, 0.4}, cl[3] = {20.1, 0.2, 0.3}, cd[3] = {3.9, 3.9, 3.9};
        tm_box(&S, lo, pd, 1), tm_box(&S, cl, cd, 1);
        o.vmin = 51.8;
        const int s = again_(&S, &o, &q, &u);
        CHECK(s && q.pieces_out == 1 && q.dropped > 0, "a cube of 59.3 that comes out under vmin 51.8: dropped (%.2f), the same bytes again", q.dropped);
        o.vmin = 45;
        const int s2 = again_(&S, &o, &q, &u);
        CHECK(s2 && q.pieces_out == 2, "  vmin 45: kept, the same bytes again");
        tm_free(&S), o.vmin = 0;
    }
}

int main(int argc, char **argv)
{
    tm_dir = argc > 1 ? argv[1] : NULL;
    mk_refit_opts o;
    mk_refit_defaults(&o, 1.0);
    o.h = 0.1, o.thin = 0; /* no shell for thin closed pieces but where it is tested: volumes then compare with the shapes' own */
    const double c0[3] = {0, 0, 0}, c1[3] = {1.5, 0, 0}, R = 1;
    { /* the defaults scale with mm */
        mk_refit_opts m3;
        mk_refit_defaults(&m3, 1e-3);
        CHECK(fabs(m3.hmin / 0.08e-3 - 1) < 1e-15 && fabs(m3.gap / 0.07e-3 - 1) < 1e-15 && fabs(m3.vmin / 5e-10 - 1) < 1e-15 && fabs(m3.reach / 2e-3 - 1) < 1e-15 && fabs(m3.thin / 1e-3 - 1) < 1e-15 && o.vmin == 0.5 && o.sign == MK_REFIT_UNION && o.tries == 3 && o.tries_target == 7,
              "defaults in metres: hmin %g, gap %g, vmin %g m^3 (0.5 mm^3), reach %g; in mm vmin %g; UNION, 3 tries (7 with a target)", m3.hmin, m3.gap, m3.vmin, m3.reach, o.vmin);
    }
    tm_mesh A = {0}, Bm = {0};
    tm_sphere(&A, R, c0, 4), tm_sphere(&Bm, R, c1, 4);
    mk_refit_obj ob, oa;
    CHECK(mk_refit_obj_init(&ob, Bm.V, Bm.nv, Bm.T, Bm.nt, 1) == 0 && mk_refit_obj_init(&oa, A.V, A.nv, A.T, A.nt, 1) == 0, "obstacle objects made");
    { /* edge uses */
        tm_mesh O = {0}, P = {0};
        tm_sphere(&O, R, c0, 2);
        const long e0 = mk_refit_open_edges(O.T, O.nt);
        O.nt--;
        const long e1 = mk_refit_open_edges(O.T, O.nt);
        tm_tri(&O, O.T[0], O.T[1], O.T[2]), tm_tri(&O, O.T[3 * (O.nt - 2)], O.T[3 * (O.nt - 2) + 1], O.T[3 * (O.nt - 2) + 2]);
        const long e2 = mk_refit_open_edges(O.T, O.nt);
        const double ca[3] = {0, 0, 0}, cb[3] = {2, 0, 0};
        tm_sphere(&P, R, ca, 2), tm_sphere(&P, R, cb, 2); /* two balls touching at (1, 0, 0), each with its own vertex there */
        const long e3 = mk_refit_open_edges(P.T, P.nt);
        CHECK(e0 == 0 && e1 == 3 && e2 >= 9 && e3 == 0, "edge uses on no edge used other than twice: closed ball %ld (0), a face less %ld (3), faces doubled %ld (an edge used three times counts 3 times), two balls touching at a point as given %ld (0)", e0, e1, e2, e3);
        tm_free(&O), tm_free(&P);
    }
    { /* the checker on pairs with known answers */
        tm_mesh G = {0}, In = {0}, X = {0}, Sh = {0};
        const double cg[3] = {2.03, 0, 0}, ci[3] = {0.2, 0, 0}, cx[3] = {1.0, 0, 0};
        tm_sphere(&G, R, cg, 3), tm_sphere(&In, 0.3, ci, 3), tm_sphere(&X, R, cx, 4);
        sheet(&Sh, 0, 0, 0.01, 3, 12);
        mk_refit_obj og, oi, ox, os, osc;
        mk_refit_obj_init(&og, G.V, G.nv, G.T, G.nt, 1), mk_refit_obj_init(&oi, In.V, In.nv, In.T, In.nt, 1), mk_refit_obj_init(&ox, X.V, X.nv, X.T, X.nt, 1);
        mk_refit_obj_init(&os, Sh.V, Sh.nv, Sh.T, Sh.nt, 0), mk_refit_obj_init(&osc, Sh.V, Sh.nv, Sh.T, Sh.nt, 1);
        mk_refit_pair p0, p1, p2, p3, p4, p5;
        const int r0 = mk_refit_check(&oa, &og, &o, &p0), r1 = mk_refit_check(&oa, &oi, &o, &p1), r2 = mk_refit_check(&oa, &ox, &o, &p2);
        const int r3 = mk_refit_check(&oa, &os, &o, &p3), r4 = mk_refit_check(&os, &oa, &o, &p4), r5 = mk_refit_check(&oa, &osc, &o, &p5);
        const double gb = fmin(gapbf(A.V, A.nv, G.V, G.T, G.nt), gapbf(G.V, G.nv, A.V, A.T, A.nt));
        CHECK(r0 == 1 && p0.tested && p0.cross == 0 && p0.a_in_b == 0 && p0.b_in_a == 0 && fabs(p0.gap - gb) < 1e-12 && p0.gap < 0.05,
              "two balls 0.03 apart: contact by the gap alone, %.6f (brute force %.6f, under gap_ok 0.05)", p0.gap, gb);
        CHECK(r1 == 1 && p1.b_in_a == In.nv && p1.a_in_b == 0 && p1.cross == 0, "a small ball inside: all %ld of its %d vertices inside, none of the big one's in it, no crossing", p1.b_in_a, In.nv);
        CHECK(r2 == 1 && p2.cross > 0 && p2.a_in_b > 0 && p2.b_in_a > 0, "two balls 1.0 apart: %ld crossing pairs, %ld and %ld vertices inside", p2.cross, p2.a_in_b, p2.b_in_a);
        CHECK(r3 == 1 && r4 == 1 && p3.cross > 0 && p4.cross == p3.cross && p3.a_in_b == 0 && p4.b_in_a == 0 && p4.a_in_b > 0,
              "an open sheet through the ball: %ld crossing pairs either way round; nothing inside the open sheet (%ld, %ld); %ld of its vertices inside the ball", p3.cross, p3.a_in_b, p4.b_in_a, p4.a_in_b);
        CHECK(r5 == 1 && p5.a_in_b > 0, "the same sheet flagged closed: %ld of the ball's vertices read inside it (why the flag matters)", p5.a_in_b);
        tm_mesh Far = {0};
        const double cf[3] = {5, 0, 0};
        tm_sphere(&Far, R, cf, 2);
        mk_refit_obj of;
        mk_refit_obj_init(&of, Far.V, Far.nv, Far.T, Far.nt, 1);
        mk_refit_pair pf;
        const int rf = mk_refit_check(&oa, &of, &o, &pf);
        CHECK(rf == 0 && !pf.tested && pf.gap == o.reach, "a ball 3 mm off: past reach, not tested, gap = reach %.1f", pf.gap);
        { /* a needle through a plate: only the needle's edges pierce the plate's two faces */
            tm_mesh Pl = {0}, Nd = {0};
            sheet(&Pl, 0, 0, 0, 2, 1);
            const double nlo[3] = {0.25, -0.25, -1}, ns[3] = {0.1, 0.1, 2}; /* off the plate's diagonal */
            tm_box(&Nd, nlo, ns, 1);
            mk_refit_obj opl, ond;
            mk_refit_obj_init(&opl, Pl.V, Pl.nv, Pl.T, Pl.nt, 0), mk_refit_obj_init(&ond, Nd.V, Nd.nv, Nd.T, Nd.nt, 1);
            mk_refit_pair q1, q2;
            mk_refit_check(&opl, &ond, &o, &q1), mk_refit_check(&ond, &opl, &o, &q2);
            CHECK(q1.cross > 0 && q1.cross == q2.cross, "a needle through a plate of two faces: %ld and %ld crossing pairs, either way round", q1.cross, q2.cross);
            mk_refit_obj_free(&opl), mk_refit_obj_free(&ond), tm_free(&Pl), tm_free(&Nd);
        }
        mk_refit_obj_free(&og), mk_refit_obj_free(&oi), mk_refit_obj_free(&ox), mk_refit_obj_free(&os), mk_refit_obj_free(&osc), mk_refit_obj_free(&of);
        tm_free(&G), tm_free(&In), tm_free(&X), tm_free(&Sh), tm_free(&Far);
    }
    { /* a ball refit against a ball it overlaps (centres 1.5 apart): closed, clear of it, the cut off */
        mk_gmesh m;
        mk_refit_report r;
        const int s = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &o, &m, &r);
        mk_refit_obj om;
        mk_refit_pair p;
        mk_refit_obj_init(&om, m.V, m.nv, m.T, m.nt, 1);
        const int c = mk_refit_check(&om, &ob, &o, &p);
        const double va = tm_volume(A.V, A.T, A.nt), v = tm_volume(m.V, m.T, m.nt), g = gapbf(m.V, m.nv, Bm.V, Bm.T, Bm.nt);
        /* the ball less its lens with the other grown by the gap 0.13 (radius 1.13, 1.5 apart): 0.595 */
        CHECK(s == MK_REFIT_OK && clean(&m) && c == 0 && r.contacts == 0 && r.pieces_out == 1 && r.lost == 0 && g >= o.gap_ok && v < va - 0.45 && v > va - 0.75 && fabs(r.vol_out - v) < 1e-9 * va,
              "a ball against a ball it overlaps: OK, closed and uncrossed, 1 piece, clear (least gap %.4f, report %.4f), volume %.4f of %.4f", g, r.least_gap, v, va);
        CHECK(r.h == 0.1 && fabs(r.gap - (0.07 + 0.06)) < 1e-12 && r.tries == 1 && r.obstacles == 1 && r.pieces_in == 1 && r.open_in == 0 && fabs(r.vol_in - va) < 1e-9 * va,
              "its report: h %.3f, gap %.3f (0.07 + 0.6 h), %d try, %d obstacle, %d piece in", r.h, r.gap, r.tries, r.obstacles, r.pieces_in);
        tm_write("refit_ball", m.V, m.nv, m.T, m.nt, NULL);
        mk_refit_obj_free(&om), mk_gmesh_free(&m);
    }
    { /* a thin open sheet: a closed slab of its shell's thickness; a thin closed slab with the old shell of h (thin_rows has the new) */
        tm_mesh Sh = {0}, Sl = {0};
        mk_refit_opts o1 = o;
        o1.thin = 1, o1.legacy_shell = 1;
        sheet(&Sh, 0, 0, 0, 2, 8);
        const double slo[3] = {-1, -1, -0.04}, ss[3] = {2, 2, 0.08};
        tm_box(&Sl, slo, ss, 4);
        mk_gmesh m, n;
        mk_refit_report r, q;
        const int s = mk_refit(Sh.V, Sh.nv, Sh.T, Sh.nt, NULL, 0, &o1, &m, &r), t = mk_refit(Sl.V, Sl.nv, Sl.T, Sl.nt, NULL, 0, &o1, &n, &q);
        const double v = tm_volume(m.V, m.T, m.nt), w = tm_volume(n.V, n.T, n.nt);
        /* the sheet's shell, the sheet swept by a ball of radius max(0.15, 0.12): 2 x 2 x 0.3 + its rim 8 x pi 0.15^2 / 2 = 1.48;
           the slab swept by a ball of radius h: 0.32 + 0.2 (4 + 0.32) + pi 0.01 (4.08) + 4/3 pi 0.001 = 1.32 */
        CHECK(s == MK_REFIT_OK && clean(&m) && r.open_in == 1 && r.pieces_out == 1 && v > 1.3 && v < 1.6, "an open sheet 2 x 2: OK, closed, 1 piece, volume %.4f (its shell 1.48)", v);
        CHECK(t == MK_REFIT_OK && clean(&n) && q.pieces_out == 1 && q.lost == 0 && w > 1.15 && w < 1.45, "a closed slab 0.08 thick, under h: OK, closed, 1 piece, volume %.4f (with its shell of h 1.32; without, it falls apart)", w);
        tm_write("refit_sheet", m.V, m.nv, m.T, m.nt, NULL), tm_write("refit_slab", n.V, n.nv, n.T, n.nt, NULL);
        mk_gmesh_free(&m), mk_gmesh_free(&n), tm_free(&Sh), tm_free(&Sl);
    }
    { /* two balls apart as one source: both kept; two overlapping: UNION solid, PARITY hollow where they overlap */
        tm_mesh Two = {0}, Ov = {0};
        const double ca[3] = {0, 0, 0}, cb[3] = {3, 0, 0}, cc[3] = {1.0, 0, 0};
        tm_sphere(&Two, R, ca, 4), tm_sphere(&Two, 0.6, cb, 4);
        tm_sphere(&Ov, R, ca, 4), tm_sphere(&Ov, R, cc, 4);
        mk_gmesh m, u, p;
        mk_refit_report r, ru, rp;
        mk_refit_opts ou = o, op = o, o3 = o; /* voids kept, so a hollow shows */
        ou.keep_voids = 1, op.keep_voids = 1, op.sign = MK_REFIT_PARITY, o3.h = 0.14;
        const int s = mk_refit(Two.V, Two.nv, Two.T, Two.nt, NULL, 0, &o3, &m, &r);
        const int su = mk_refit(Ov.V, Ov.nv, Ov.T, Ov.nt, NULL, 0, &ou, &u, &ru), sp = mk_refit(Ov.V, Ov.nv, Ov.T, Ov.nt, NULL, 0, &op, &p, &rp);
        const double lens = T_PI * (4 * R + 1.0) * (2 * R - 1.0) * (2 * R - 1.0) / 12, uni = 2 * 4.0 / 3 * T_PI - lens;
        const double vu = tm_volume(u.V, u.T, u.nt), vp = tm_volume(p.V, p.T, p.nt);
        CHECK(s == MK_REFIT_OK && clean(&m) && r.pieces_in == 2 && r.pieces_out == 2 && r.lost == 0, "two balls 3 apart (radii 1 and 0.6) as one source: %d pieces in, %d out, %d lost", r.pieces_in, r.pieces_out, r.lost);
        CHECK(su == MK_REFIT_OK && clean(&u) && ru.pieces_out == 1 && fabs(vu / uni - 1) < 0.03, "two balls overlapping by a lens of %.4f, UNION: one solid piece (%d, status %d, clean %d), volume %.4f against their union %.4f", lens, ru.pieces_out, su, clean(&u), vu, uni);
        CHECK(sp == MK_REFIT_OK && clean(&p) && vp < vu - 0.5 * lens, "the same, PARITY: the overlap read outside, volume %.4f (UNION %.4f, lens %.4f)", vp, vu, lens);
        tm_write("refit_union", u.V, u.nv, u.T, u.nt, NULL);
        mk_gmesh_free(&m), mk_gmesh_free(&u), mk_gmesh_free(&p), tm_free(&Two), tm_free(&Ov);
    }
    { /* a hollow ball (outer shell outward, inner inward): PARITY keeps the cavity in the field; the void is dropped, or
         kept with keep_voids. A ball much larger than the band: its inside far from the surface stays solid. */
        tm_mesh H = {0};
        tm_sphere(&H, 1.5, c0, 4);
        const int b = H.nv;
        tm_sphere(&H, 0.8, c0, 4);
        for (int t = 0; t < H.nt; t++)
            if (H.T[3 * t] >= b) { const int x = H.T[3 * t + 1]; H.T[3 * t + 1] = H.T[3 * t + 2], H.T[3 * t + 2] = x; }
        mk_refit_opts op = o;
        op.sign = MK_REFIT_PARITY, op.h = 0.14;
        mk_gmesh m, k;
        mk_refit_report r, rk;
        const int s = mk_refit(H.V, H.nv, H.T, H.nt, NULL, 0, &op, &m, &r);
        op.keep_voids = 1;
        const int sk = mk_refit(H.V, H.nv, H.T, H.nt, NULL, 0, &op, &k, &rk);
        const double vo = 4.0 / 3 * T_PI * 1.5 * 1.5 * 1.5, vi = 4.0 / 3 * T_PI * 0.8 * 0.8 * 0.8, v = tm_volume(m.V, m.T, m.nt), w = tm_volume(k.V, k.T, k.nt);
        CHECK(s == MK_REFIT_OK && clean(&m) && r.pieces_out == 1 && fabs(v / vo - 1) < 0.03, "a hollow ball, voids dropped: 1 piece, volume %.4f (the outer ball %.4f)", v, vo);
        CHECK(sk == MK_REFIT_OK && rk.pieces_out == 2 && fabs(w / (vo - vi) - 1) < 0.04, "kept: 2 pieces, volume %.4f (the shell %.4f)", w, vo - vi);
        mk_gmesh_free(&m), mk_gmesh_free(&k), tm_free(&H);
        tm_mesh Big = {0};
        tm_sphere(&Big, 4, c0, 4);
        mk_gmesh g;
        mk_refit_report rg;
        mk_refit_opts o2 = o;
        o2.h = 0.12, o2.keep_voids = 1, o2.dec_h = 0; /* a hollow would show; 2 x 2 x 2 tiles, welded */
        const int sg = mk_refit(Big.V, Big.nv, Big.T, Big.nt, NULL, 0, &o2, &g, &rg);
        const double vb = tm_volume(Big.V, Big.T, Big.nt), vg = tm_volume(g.V, g.T, g.nt);
        CHECK(sg == MK_REFIT_OK && clean(&g) && rg.pieces_out == 1 && rg.tiles == 8 && fabs(vg / vb - 1) < 0.02,
              "a ball of radius 4 at h 0.12, far nodes inside it: 1 solid piece over %ld tiles, closed where they meet, volume %.3f of %.3f", rg.tiles, vg, vb);
        mk_gmesh_free(&g), tm_free(&Big);
    }
    { /* an open obstacle through the ball: the ball cut in two, clear of the sheet on both sides; nothing taken as inside it */
        tm_mesh Sh = {0};
        sheet(&Sh, 0, 0, 0.003, 3, 24);
        mk_refit_obj os;
        mk_refit_obj_init(&os, Sh.V, Sh.nv, Sh.T, Sh.nt, 0);
        mk_gmesh m;
        mk_refit_report r;
        const int s = mk_refit(A.V, A.nv, A.T, A.nt, &os, 1, &o, &m, &r);
        const double va = tm_volume(A.V, A.T, A.nt), v = tm_volume(m.V, m.T, m.nt), g = gapbf(m.V, m.nv, Sh.V, Sh.T, Sh.nt);
        CHECK(s == MK_REFIT_OK && clean(&m) && r.pieces_out == 2 && g >= o.gap_ok && v > va - 1.1 && v < va - 0.5,
              "a ball through an open sheet: OK, 2 pieces, clear of it (least gap %.4f), volume %.4f of %.4f (a slot 0.26 wide through the middle: about 0.82)", g, v, va);
        tm_write("refit_slot", m.V, m.nv, m.T, m.nt, NULL);
        mk_refit_obj_free(&os), mk_gmesh_free(&m), tm_free(&Sh);
    }
    { /* a first build in contact: no clearance built, so the checker's 0.05 is missed; the next try is wider */
        mk_refit_opts oc = o;
        oc.gap = 0, oc.gap_h = 0, oc.gap_step = 0.06, oc.dec_h = 0;
        mk_gmesh m;
        mk_refit_report r;
        const int s = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &oc, &m, &r);
        CHECK(s == MK_REFIT_OK && r.tries >= 2 && r.contacts == 0 && r.least_gap >= oc.gap_ok && fabs(r.gap - 0.06 * (r.tries - 1)) < 1e-12,
              "no clearance built: %d tries, the kept one at gap %.2f clear (least gap %.4f)", r.tries, r.gap, r.least_gap);
        mk_gmesh_free(&m);
        oc.tries = 1;
        const int s1 = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &oc, &m, &r);
        CHECK(s1 == MK_REFIT_CONTACT && r.contacts == 1 && r.worst == 0, "the same with one try: CONTACT, %d contact with obstacle %d (least gap %.4f)", r.contacts, r.worst, r.least_gap);
        mk_gmesh_free(&m);
    }
    { /* a target volume: the cut ball grows into free room toward the whole ball's volume, never past it */
        mk_refit_opts ot = o;
        const double va = tm_volume(A.V, A.T, A.nt);
        mk_gmesh m0, m;
        mk_refit_report r0, r;
        mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &o, &m0, &r0);
        ot.target = va;
        const int s = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &ot, &m, &r);
        const double v0 = tm_volume(m0.V, m0.T, m0.nt), v = tm_volume(m.V, m.T, m.nt);
        CHECK(s == MK_REFIT_OK && clean(&m) && r.contacts == 0 && v > v0 + 0.1 && v <= va * 1.0001 && r.grow > 0 && r.grow <= ot.grow_max && r.tries >= 2,
              "a target of the whole ball %.4f: grown %.3f in %d tries, volume %.4f (without: %.4f), never past it, clear", va, r.grow, r.tries, v, v0);
        ot.target = 0.5 * va;
        mk_gmesh_free(&m);
        const int s2 = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &ot, &m, &r);
        CHECK(s2 == MK_REFIT_OK && r.grow == 0 && r.vol_out == r0.vol_out && r.tries == 1, "a target under what is built: no growth, the result as without (%.4f), %d try", r.vol_out, r.tries);
        mk_gmesh_free(&m0), mk_gmesh_free(&m);
    }
    { /* the checker's gap is face to face: an edge 0.02 over a plate with every vertex 1 or more away */
        tm_mesh P = {0}, E = {0};
        sheet(&P, 0, 0, 0, 2, 1);
        tm_vert(&E, -3, 0, 0.02), tm_vert(&E, 3, 0, 0.02), tm_vert(&E, 0, 0, 1), tm_tri(&E, 0, 1, 2);
        mk_refit_obj op, oe;
        mk_refit_pair p;
        mk_refit_obj_init(&op, P.V, P.nv, P.T, P.nt, 0), mk_refit_obj_init(&oe, E.V, E.nv, E.T, E.nt, 0);
        const int c = mk_refit_check(&op, &oe, &o, &p);
        CHECK(c == 1 && p.cross == 0 && fabs(p.gap - 0.02) < 1e-12, "a face's edge 0.02 over a plate, every vertex 1 or more off: contact, gap %.6f (0.02), %ld crossing pairs", p.gap, p.cross);
        mk_refit_obj_free(&op), mk_refit_obj_free(&oe), tm_free(&P), tm_free(&E);
    }
    { /* a plate 0.4 thick cutting into a ball of radius 3, gap = gap_ok = 0.05 at h 0.3: clear of it face to face, checked by
         sampling the result's faces against the plate's surface */
        tm_mesh Bl = {0}, Pl = {0};
        tm_sphere(&Bl, 3, c0, 4);
        const double x0 = 1.5, x1 = 8, y0 = -6, y1 = 6, z0 = -0.2, z1 = 0.2;
        const double cx[8][3] = {{x0, y0, z0}, {x1, y0, z0}, {x1, y1, z0}, {x0, y1, z0}, {x0, y0, z1}, {x1, y0, z1}, {x1, y1, z1}, {x0, y1, z1}};
        static const int f[12][3] = {{0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4}, {1, 2, 6}, {1, 6, 5}, {2, 3, 7}, {2, 7, 6}, {3, 0, 4}, {3, 4, 7}};
        for (int i = 0; i < 8; i++) tm_vert(&Pl, cx[i][0], cx[i][1], cx[i][2]);
        for (int i = 0; i < 12; i++) tm_tri(&Pl, f[i][0], f[i][1], f[i][2]);
        mk_refit_obj opl;
        mk_refit_obj_init(&opl, Pl.V, Pl.nv, Pl.T, Pl.nt, 1);
        mk_refit_opts og = o;
        og.h = 0.3, og.gap = og.gap_ok = 0.05, og.gap_h = 0, og.gap_step = 0.1, og.tries = 8; /* thinning moves the surface up to 0.2 h: more tries widen the gap */
        mk_gmesh m;
        mk_refit_report r;
        const int s = mk_refit(Bl.V, Bl.nv, Bl.T, Bl.nt, &opl, 1, &og, &m, &r);
        double g = INFINITY;
        for (int t = 0; t < m.nt; t++)
            for (int i = 0; i <= 12; i++)
                for (int j = 0; i + j <= 12; j++) {
                    double p[3], q[3];
                    int tt;
                    for (int k = 0; k < 3; k++) p[k] = (m.V[3 * m.T[3 * t] + k] * (12 - i - j) + m.V[3 * m.T[3 * t + 1] + k] * i + m.V[3 * m.T[3 * t + 2] + k] * j) / 12;
                    g = fmin(g, sqrt(mk_bvh_nearest(&opl.B, p, 1, &tt, q)));
                }
        CHECK(s == MK_REFIT_OK && clean(&m) && g >= og.gap_ok && r.least_gap >= og.gap_ok, "a plate cutting into a ball, gap 0.05 at h 0.3, 8 tries: OK in %d tries, least gap %.4f reported, %.4f sampled on its faces", r.tries, r.least_gap, g);
        const uint64_t had = hashm(&m);
        const int had_s = s;
        const long had_tiles = r.tiles;
        mk_gmesh_free(&m);
        { /* a growth target 1.3 times the ball's volume, the room far: met from under, never past it */
            mk_refit_obj ofar;
            const double cf[3] = {40, 0, 0};
            tm_mesh Fb = {0};
            tm_sphere(&Fb, 1, cf, 3);
            mk_refit_obj_init(&ofar, Fb.V, Fb.nv, Fb.T, Fb.nt, 1);
            mk_refit_opts ot = og;
            const double vb = tm_volume(Bl.V, Bl.T, Bl.nt);
            ot.target = 1.3 * vb;
            const int s2 = mk_refit(Bl.V, Bl.nv, Bl.T, Bl.nt, &ofar, 1, &ot, &m, &r);
            const double v = tm_volume(m.V, m.T, m.nt);
            CHECK(s2 == MK_REFIT_OK && clean(&m) && v <= ot.target * 1.0001 && v >= ot.target * (1 - ot.grow_tol), "a target 1.3 times the ball (%.3f): %.3f in %d tries, grown %.4f", ot.target, v, r.tries, r.grow);
            mk_gmesh_free(&m), mk_refit_obj_free(&ofar), tm_free(&Fb);
        }
        { /* a vertex no face uses, far off, changes nothing */
            mk_gmesh m1;
            mk_refit_report r1;
            tm_vert(&Bl, 1e7, 1e7, 1e7);
            const int s1 = mk_refit(Bl.V, Bl.nv, Bl.T, Bl.nt, &opl, 1, &og, &m1, &r1);
            CHECK(had_s == MK_REFIT_OK && s1 == MK_REFIT_OK && had == hashm(&m1) && had_tiles == r1.tiles, "a vertex of no face at 1e7: the same bytes (%016llx), %ld tiles either way", (unsigned long long)hashm(&m1), r1.tiles);
            mk_gmesh_free(&m1);
        }
        mk_refit_obj_free(&opl), tm_free(&Bl), tm_free(&Pl);
    }
    { /* the budget: h from hmin by 7 % steps until 0.5 A (2 V / A + 8 h) / h^3 fits nact */
        mk_refit_opts ob2 = o;
        ob2.h = 0, ob2.hmin = 0.02, ob2.nact = 2e4;
        mk_gmesh m;
        mk_refit_report r;
        mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &ob2, &m, &r);
        double area = 0;
        for (int t = 0; t < A.nt; t++) {
            const double *a = A.V + 3 * A.T[3 * t], *b = A.V + 3 * A.T[3 * t + 1], *c = A.V + 3 * A.T[3 * t + 2];
            const double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, w[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
            area += 0.5 * sqrt((u[1] * w[2] - u[2] * w[1]) * (u[1] * w[2] - u[2] * w[1]) + (u[2] * w[0] - u[0] * w[2]) * (u[2] * w[0] - u[0] * w[2]) + (u[0] * w[1] - u[1] * w[0]) * (u[0] * w[1] - u[1] * w[0]));
        }
        const double tau = 2 * tm_volume(A.V, A.T, A.nt) / area;
        double h = 0.02;
        while (0.5 * area * (tau + 8 * h) / (h * h * h) > 2e4) h *= 1.07;
        CHECK(fabs(r.h - h) < 1e-12 * h && r.h > 0.02, "the budget's h: %.5f (by its formula %.5f, from hmin 0.02 at 2e4 nodes)", r.h, h);
        mk_gmesh_free(&m);
    }
    { /* refusals */
        mk_gmesh m;
        mk_refit_report r;
        mk_refit_opts bad = o;
        int n = 0, k = 0;
        double nanv[9] = {0, 0, 0, 1, 0, 0, 0, NAN, 0};
        const int T1[3] = {0, 1, 2}, Tb[3] = {0, 1, 3};
#define REF(call) (k++, n += (call) == -1 && m.nt == 0 && m.V == NULL)
        REF(mk_refit(A.V, A.nv, A.T, 0, NULL, 0, &o, &m, &r));
        REF(mk_refit(A.V, 3, Tb, 1, NULL, 0, &o, &m, &r));
        REF(mk_refit(nanv, 3, T1, 1, NULL, 0, &o, &m, &r));
        REF(mk_refit(A.V, A.nv, A.T, A.nt, NULL, -1, &o, &m, &r));
        bad.sign = 7;
        REF(mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &bad, &m, &r));
        bad = o, bad.h = NAN;
        REF(mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &bad, &m, &r));
        bad = o, bad.tries = 0;
        REF(mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &bad, &m, &r));
        bad = o, bad.hmin = 0, bad.h = 0;
        REF(mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &bad, &m, &r));
        mk_refit_obj x;
        k++, n += mk_refit_obj_init(&x, nanv, 3, T1, 1, 1) == -1;
        k++, n += mk_refit_obj_init(&x, A.V, 3, Tb, 1, 1) == -1;
        mk_refit_pair p;
        k++, n += mk_refit_check(&oa, NULL, &o, &p) == -1;
        k++, n += mk_refit_open_edges(NULL, 3) == -1;
        CHECK(n == k, "refusals: %d of %d (no face, an index out of range, NaN, a negative room, a bad sign, h NaN, no tries, no h at all, bad objects, no obstacle, no faces)", n, k);
        mk_refit_obj zero;
        memset(&zero, 0, sizeof zero);
        const int rx = mk_refit_obj_init(&x, nanv, 3, T1, 1, 1);
        CHECK(rx == -1 && !memcmp(&x, &zero, sizeof x), "an obstacle with a NaN coordinate: %d, the object left empty", rx);
        /* a lattice too fine for the part: its node indices past 2^52 (past 2^53 nodes coincide) */
        tm_mesh F = {0};
        const double cf[3] = {1e18, 0, 0};
        tm_sphere(&F, R, cf, 4);
        bad = o, bad.h = 1e-20;
        const int rf0 = mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &bad, &m, &r), m0 = m.nt == 0 && m.V == NULL;
        mk_gmesh_free(&m);
        bad = o, bad.h = 0.5;
        const int rf1 = mk_refit(F.V, F.nv, F.T, F.nt, NULL, 0, &bad, &m, &r), m1 = m.nt == 0 && m.V == NULL;
        mk_gmesh_free(&m), tm_free(&F);
        CHECK(rf0 == -1 && rf1 == -1 && m0 && m1, "a lattice past 2^52 h from 0: the ball at h 1e-20 %d, at x 1e18 with h 0.5 %d (-1 each, nothing built)", rf0, rf1);
    }
#ifdef _OPENMP
    { /* the same bytes at 1, 2 and 12 threads */
        tm_mesh Ov = {0};
        const double ca[3] = {0, 0, 0}, cc[3] = {1.2, 0.3, 0};
        tm_sphere(&Ov, R, ca, 4), tm_sphere(&Ov, 0.7, cc, 4);
        mk_refit_opts ot = o;
        ot.h = 0.03; /* several tiles */
        uint64_t hs[3];
        long tiles = 0;
        const int nth[3] = {1, 2, 12};
        for (int i = 0; i < 3; i++) {
            omp_set_num_threads(nth[i]);
            mk_gmesh m;
            mk_refit_report r;
            mk_refit(Ov.V, Ov.nv, Ov.T, Ov.nt, &ob, 1, &ot, &m, &r);
            hs[i] = hashm(&m), tiles = r.tiles;
            mk_gmesh_free(&m);
        }
        CHECK(hs[0] == hs[1] && hs[0] == hs[2] && tiles > 4, "the same bytes at 1, 2 and 12 threads (%016llx, %ld tiles)", (unsigned long long)hs[0], tiles);
        tm_free(&Ov);
    }
#endif
    { /* the target edge: edge 0 leaves the result as built; a positive edge, or MK_REFIT_EDGE_PART (2 V / A of the source
         within [edge_lo, edge_hi]), decimates a clear build on toward it, the result judged by the same checks */
        mk_refit_opts d3;
        mk_refit_defaults(&d3, 1e-3);
        CHECK(d3.edge == 0 && fabs(d3.edge_lo / 0.2e-3 - 1) < 1e-15 && fabs(d3.edge_hi / 2e-3 - 1) < 1e-15 && d3.edge_dist == 0.2 && d3.edge_long == 1.5 && d3.edge_margin == 0.9 && MK_REFIT_EDGE_PART == -1,
              "target edge defaults in metres: edge 0 (none), edge_lo %g, edge_hi %g, edge_dist %g, edge_long %g, edge_margin %g", d3.edge_lo, d3.edge_hi, d3.edge_dist, d3.edge_long, d3.edge_margin);
        const double va = tm_volume(A.V, A.T, A.nt), tau = 2 * va / area_of(A.V, A.T, A.nt), Ep = fmin(fmax(tau, 0.2), 2);
        mk_refit_opts e = o, f0;
        mk_gmesh m, f;
        mk_refit_report r, rf;
        e.edge = MK_REFIT_EDGE_PART;
        int s = mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &e, &m, &r);
        double q = eqedge(&m), lg = longest(&m);
        CHECK(s == MK_REFIT_OK && r.edge_status == MK_REFIT_EDGE_MET && clean(&m) && fabs(r.edge / Ep - 1) < 1e-12 && q > 0.85 * Ep && q < 1.05 * Ep && lg <= 1.5 * r.edge * (1 + 1e-9) &&
                  r.edge_fine < 0.6 * Ep && fabs(r.edge_out / q - 1) < 1e-12 && fabs(r.edge_bound / (0.2 * r.edge) - 1) < 1e-15,
              "a ball of radius 1 alone, the edge from the part: E %.4f (2 V / A %.4f), MET, closed; equivalent edge %.4f (reported %.4f; the build's %.4f), longest %.4f (at most 1.5 E), %d faces, within %.4f (0.2 E)", r.edge, tau, q,
              r.edge_out, r.edge_fine, lg, m.nt, r.edge_bound);
        CHECK(r.vol_out < r.vol_fine && r.vol_out > 0.8 * r.vol_fine && fabs(r.vol_out / tm_volume(m.V, m.T, m.nt) - 1) < 1e-9, "its volume %.4f against the build's %.4f (%.1f %%: faces cut inside a round part)", r.vol_out, r.vol_fine,
              100 * (r.vol_out / r.vol_fine - 1));
        mk_gmesh_free(&m);
        e.edge = 0.4;
        s = mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &e, &m, &r), q = eqedge(&m);
        CHECK(s == MK_REFIT_OK && r.edge_status == MK_REFIT_EDGE_MET && clean(&m) && r.edge == 0.4 && q > 0.85 * 0.4 && q < 1.05 * 0.4, "the same ball, an edge of 0.4 given: MET, closed, equivalent edge %.4f, %d faces", q, m.nt);
        mk_gmesh_free(&m);
        { /* with edge_long 4 nothing but the vertex count stops it: 2 A / (sqrt 3 E^2) + 2 vertices, so F = 4 A / (sqrt 3 E^2) */
            mk_refit_opts e4 = e;
            e4.edge_long = 4;
            s = mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &e4, &m, &r), q = eqedge(&m);
            mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &o, &f, &rf); /* the build it starts from: 1.6 caps nothing under maxedge 1.5 */
            const double want = 2 * area_of(f.V, f.T, f.nt) / (sqrt(3.0) * 0.4 * 0.4) + 2;
            CHECK(s == MK_REFIT_OK && r.edge_status == MK_REFIT_EDGE_MET && clean(&m) && q > 0.95 * 0.4 && q < 1.05 * 0.4 && m.nv <= (int)ceil(want) && m.nv >= (int)ceil(want) - 2,
                  "edge 0.4 with edge_long 4: the vertex count alone stops it, %d vertices for 2 A / (sqrt 3 E^2) + 2 = %.2f, equivalent edge %.4f", m.nv, want, q);
            mk_gmesh_free(&m), mk_gmesh_free(&f);
        }
        { /* the part's edge kept within its bounds; an open source has no volume, so its edge is edge_lo */
            tm_mesh Sh = {0};
            sheet(&Sh, 0, 0, 0, 2, 8);
            mk_refit_report r1, r2, r3;
            e.edge = MK_REFIT_EDGE_PART, e.edge_hi = 0.5;
            const int s1 = mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &e, &m, &r1);
            mk_gmesh_free(&m);
            e.edge_hi = 2, e.edge_lo = 0.8;
            const int s2 = mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &e, &m, &r2);
            mk_gmesh_free(&m);
            e.edge_lo = 0.2;
            const int s3 = mk_refit(Sh.V, Sh.nv, Sh.T, Sh.nt, NULL, 0, &e, &m, &r3);
            lg = longest(&m);
            CHECK(s1 == MK_REFIT_OK && s2 == MK_REFIT_OK && s3 == MK_REFIT_OK && r1.edge == 0.5 && r2.edge == 0.8 && r3.edge == 0.2 && r1.edge_status == MK_REFIT_EDGE_MET && r2.edge_status == MK_REFIT_EDGE_MET && clean(&m) &&
                      (r3.edge_status == MK_REFIT_EDGE_MET || r3.edge_status == MK_REFIT_EDGE_COARSE) && lg <= 1.5 * 0.2 * (1 + 1e-9),
                  "the part's edge within its bounds: %.2f under edge_hi 0.5, %.2f over edge_lo 0.8 (2 V / A %.4f); an open sheet's (no volume) %.2f, status %d, its longest edge %.4f (at most 1.5 E: the build's own decimation bounded too)",
                  r1.edge, r2.edge, tau, r3.edge, r3.edge_status, lg);
            mk_gmesh_free(&m), tm_free(&Sh);
        }
        { /* the decimation's distance bound holds: every vertex of the build within edge_dist E of the result */
            e = o, e.edge = 1.0, e.edge_dist = 0.05;
            s = mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &e, &m, &r);
            mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &o, &f, &rf); /* the build: the cap 1.5 E is not under maxedge 1.5 */
            const double far = farthest(&f, &m);
            q = eqedge(&m);
            CHECK(s == MK_REFIT_OK && r.edge_status == MK_REFIT_EDGE_MET && clean(&m) && far <= 0.05 * (1 + 1e-9) && q < 0.8 && r.edge_bound == 0.05 && fabs(r.edge_fine / eqedge(&f) - 1) < 1e-12,
                  "an edge of 1 with edge_dist 0.05: the build's vertices at most %.5f from the result (bound 0.05), so it stops short: equivalent edge %.4f, %d faces", far, q, m.nt);
            mk_gmesh_free(&m), mk_gmesh_free(&f);
        }
        { /* in a room: the ball cut clear of the ball it overlaps; the first decimation comes within gap_ok of it, the
             second (dist edge_margin of the build's gap over gap_ok) is clear */
            e = o, e.edge = MK_REFIT_EDGE_PART;
            s = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &e, &m, &r);
            const double g = fmin(gapbf(m.V, m.nv, Bm.V, Bm.T, Bm.nt), gapbf(Bm.V, Bm.nv, m.V, m.T, m.nt));
            CHECK(s == MK_REFIT_OK && r.edge_status == MK_REFIT_EDGE_MET && clean(&m) && g >= o.gap_ok && r.least_gap >= o.gap_ok && r.least_gap <= g + 1e-12 && r.contacts == 0 &&
                      fabs(r.edge_bound - e.edge_margin * (r.gap_fine - e.gap_ok)) < 1e-15 && r.edge_out > r.edge_fine,
                  "a ball cut clear of another, the edge from the part: MET at the second decimation (within %.4f, 0.9 of the build's gap %.4f over 0.05), clear: least gap %.4f (brute force %.4f), equivalent edge %.4f (the build's %.4f, E %.4f), %d faces",
                  r.edge_bound, r.gap_fine, r.least_gap, g, r.edge_out, r.edge_fine, r.edge, m.nt);
            mk_gmesh_free(&m);
            /* with no second decimation the first is in contact, so the result is the build itself: the same bytes as the
               build alone at maxedge edge_long E */
            e.edge_margin = 0;
            s = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &e, &m, &r);
            f0 = o, f0.maxedge = 1.5 * r.edge;
            mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &f0, &f, &rf);
            CHECK(s == MK_REFIT_OK && r.edge_status == MK_REFIT_EDGE_FINER && r.edge_fail == MK_REFIT_CONTACT && hashm(&m) == hashm(&f) && r.vol_out == rf.vol_out && r.least_gap == rf.least_gap && r.edge_out == r.edge_fine,
                  "edge_margin 0: the decimated surface in contact (status %d), so the finer one is the result, the same bytes as the build at maxedge 1.5 E (%016llx), least gap %.4f", r.edge_fail, (unsigned long long)hashm(&m), r.least_gap);
            mk_gmesh_free(&m), mk_gmesh_free(&f);
        }
        { /* an edge under the build's own: nothing to decimate, the build as it is */
            e = o, e.edge = 0.03;
            s = mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &e, &m, &r);
            f0 = o, f0.maxedge = 1.5 * 0.03;
            mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &f0, &f, &rf);
            CHECK(s == MK_REFIT_OK && r.edge_status == MK_REFIT_EDGE_COARSE && hashm(&m) == hashm(&f) && r.edge_fine > 0.03, "an edge of 0.03 under the build's %.4f: COARSE, the build at maxedge 1.5 E as it is (the same bytes)", r.edge_fine);
            mk_gmesh_free(&m), mk_gmesh_free(&f);
        }
        { /* edge 0: the result as before, whatever the other target fields hold */
            e = o, e.edge_lo = 0.3, e.edge_hi = 0.4, e.edge_dist = 0.05, e.edge_long = 3, e.edge_margin = 0.2;
            s = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &e, &m, &r);
            mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &o, &f, &rf);
            CHECK(s == MK_REFIT_OK && hashm(&m) == hashm(&f) && r.edge_status == MK_REFIT_EDGE_OFF && r.edge == 0 && r.edge_out == r.edge_fine && fabs(r.edge_out / eqedge(&m) - 1) < 1e-12 && r.vol_fine == r.vol_out &&
                      r.gap_fine == r.least_gap && r.edge_bound == 0 && r.edge_fail == 0,
                  "edge 0 with the other target fields changed: the same bytes as the defaults' (%016llx), OFF, equivalent edge %.4f reported", (unsigned long long)hashm(&m), r.edge_out);
            mk_gmesh_free(&m), mk_gmesh_free(&f);
        }
        { /* a build in contact is not decimated on */
            mk_refit_opts oc = o;
            oc.gap = 0, oc.gap_h = 0, oc.dec_h = 0, oc.tries = 1;
            e = oc, e.edge = MK_REFIT_EDGE_PART;
            s = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &e, &m, &r);
            mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &oc, &f, &rf);
            CHECK(s == MK_REFIT_CONTACT && r.edge_status == MK_REFIT_EDGE_OFF && hashm(&m) == hashm(&f), "a build in contact (one try, no clearance): CONTACT, not decimated on (OFF), the same bytes");
            mk_gmesh_free(&m), mk_gmesh_free(&f);
        }
        { /* a ring and its mirror image: the same edge, the same faces within 5 % */
            tm_mesh Ra = {0}, Rb = {0};
            tm_torus(&Ra, 1.5, 0.4, 48, 16), tm_torus(&Rb, 1.5, 0.4, 48, 16);
            for (int i = 0; i < Ra.nv; i++) Ra.V[3 * i] += 0.37, Ra.V[3 * i + 1] += 0.11, Ra.V[3 * i + 2] += 0.05, Rb.V[3 * i] = -Ra.V[3 * i], Rb.V[3 * i + 1] = Ra.V[3 * i + 1], Rb.V[3 * i + 2] = Ra.V[3 * i + 2];
            for (int t = 0; t < Rb.nt; t++) { const int x = Rb.T[3 * t + 1]; Rb.T[3 * t + 1] = Rb.T[3 * t + 2], Rb.T[3 * t + 2] = x; }
            e = o, e.edge = MK_REFIT_EDGE_PART;
            mk_refit_report ra, rb;
            const int sa = mk_refit(Ra.V, Ra.nv, Ra.T, Ra.nt, NULL, 0, &e, &m, &ra), sb = mk_refit(Rb.V, Rb.nv, Rb.T, Rb.nt, NULL, 0, &e, &f, &rb);
            CHECK(sa == MK_REFIT_OK && sb == MK_REFIT_OK && ra.edge_status == MK_REFIT_EDGE_MET && rb.edge_status == MK_REFIT_EDGE_MET && clean(&m) && clean(&f) && fabs((double)m.nt / f.nt - 1) < 0.05 && fabs(ra.edge_out / rb.edge_out - 1) < 0.03,
                  "a ring and its mirror image: %d and %d faces (the builds %.4f and %.4f apart in equivalent edge), equivalent edges %.4f and %.4f at E %.4f", m.nt, f.nt, ra.edge_fine, rb.edge_fine, ra.edge_out, rb.edge_out, ra.edge);
            mk_gmesh_free(&m), mk_gmesh_free(&f), tm_free(&Ra), tm_free(&Rb);
        }
        { /* a target volume as well: grown toward it, never past it, decimated on at each clear try */
            e = o, e.edge = MK_REFIT_EDGE_PART, e.target = va;
            s = mk_refit(A.V, A.nv, A.T, A.nt, &ob, 1, &e, &m, &r);
            CHECK(s == MK_REFIT_OK && clean(&m) && r.vol_out <= va * 1.0001 && r.grow > 0 && r.edge_status == MK_REFIT_EDGE_MET && fabs(r.vol_out / tm_volume(m.V, m.T, m.nt) - 1) < 1e-9,
                  "with a target volume %.4f too: grown %.3f in %d tries, volume %.4f, decimated (equivalent edge %.4f)", va, r.grow, r.tries, r.vol_out, r.edge_out);
            mk_gmesh_free(&m);
        }
        { /* refusals of the target fields */
            mk_refit_opts bad;
            int n = 0, k = 0;
#define REFE(field, value) (bad = o, bad.edge = MK_REFIT_EDGE_PART, field = (value), k++, n += mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &bad, &m, &r) == -1 && m.nt == 0 && m.V == NULL)
            REFE(bad.edge, -0.5), REFE(bad.edge, NAN), REFE(bad.edge, INFINITY), REFE(bad.edge_lo, 0), REFE(bad.edge_hi, 0.1), REFE(bad.edge_hi, INFINITY), REFE(bad.edge_dist, NAN), REFE(bad.edge_dist, -1),
                REFE(bad.edge_long, -1), REFE(bad.edge_margin, 1.5), REFE(bad.edge_margin, NAN);
#undef REFE
            bad = o, bad.edge_lo = NAN, bad.edge_dist = -1; /* edge 0: the target fields not read */
            const int s0 = mk_refit(A.V, A.nv, A.T, A.nt, NULL, 0, &bad, &m, &r);
            CHECK(n == k && s0 == MK_REFIT_OK, "target edge refusals: %d of %d (edge -0.5, NaN, INFINITY; edge_lo 0; edge_hi under edge_lo, INFINITY; edge_dist NaN, -1; edge_long -1; edge_margin 1.5, NaN); edge 0 reads none of them (%d)", n, k, s0);
            mk_gmesh_free(&m);
        }
        { /* the bound against the build by brute force in long double, where mk_decimate's needle clean-up would break it: a
             tetrahedron's raw build (no decimation of its own, h 0.2) in units of which one millimetre is 20 or 50, so the
             decimator's needle height (0.001 mm) is a tenth or a quarter of h: 4 to 61 % of the build's faces are needles;
             five placements, the bound 0.001 E and 0.00001 E */
            static const int tet[12] = {0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3};
            static const double tv[12] = {.6, .4, .4, 1.8, .4, .4, .6, 1.6, .4, .6, .4, 1.6};
            const double shift[5] = {.0001, .001, .017, .047, .1}, mmv[2] = {20, 50}, fr[2] = {.001, .00001};
            int n = 0, met = 0, kept = 0, fewer = 0;
            double worst = 0, wb = 0;
            for (int u = 0; u < 2; u++)
                for (int c = 0; c < 5; c++) {
                    double W[12];
                    for (int j = 0; j < 12; j++) W[j] = tv[j] + shift[c] * (1 + .53 * (j % 3));
                    mk_refit_opts ot;
                    mk_refit_defaults(&ot, mmv[u]);
                    ot.h = .2, ot.vmin = 0, ot.thin = 0, ot.dec_h = 0;
                    mk_refit(W, 4, tet, 4, NULL, 0, &ot, &f, &rf); /* the build: no decimation, so no edge cap either */
                    for (int i = 0; i < 2; i++) {
                        ot.edge = .6, ot.edge_dist = fr[i], ot.edge_long = 3;
                        s = mk_refit(W, 4, tet, 4, NULL, 0, &ot, &m, &r);
                        const double d = farthestl(&f, &m);
                        n++;
                        if (r.edge_status == MK_REFIT_EDGE_MET) {
                            const int in = s == MK_REFIT_OK && clean(&m) && d <= r.edge_bound && r.edge_bound == fr[i] * .6;
                            kept += in, met += in, fewer += m.nv < f.nv;
                            if (d / r.edge_bound > worst) worst = d / r.edge_bound, wb = r.edge_bound;
                        } else
                            kept += r.edge_status == MK_REFIT_EDGE_FINER && r.edge_fail == MK_REFIT_FAR && hashm(&m) == hashm(&f);
                        mk_gmesh_free(&m);
                    }
                    mk_gmesh_free(&f);
                }
            CHECK(kept == n, "never past its bound: %d of %d tetrahedra (one mm 20 and 50 units, h 0.2, no decimation of their own) MET within edge_bound of their build by brute force, or FINER (MK_REFIT_FAR) with the build's bytes; the farthest %.3g of its bound %.3g", kept, n, worst, wb);
            CHECK(met == n && fewer == n, "their bound kept, the decimation without the clean-up: MET within it %d of %d, each with fewer vertices than its build (%d)", met, n, fewer);
        }
        { /* the check itself (1: a vertex past the bound): a sheet's vertices against a surface 0.25 over it */
            tm_mesh Sh = {0}, Up = {0}, Pt = {0};
            sheet(&Sh, 0, 0, 0, 2, 4), sheet(&Up, 0, 0, 0.25, 2, 1), sheet(&Pt, 0, 0, 0.25, 0.2, 1);
            mk_gmesh a = {Sh.V, Sh.T, Sh.nv, Sh.nt, NULL}, b = {Up.V, Up.T, Up.nv, Up.nt, NULL}, p = {Pt.V, Pt.T, Pt.nv, Pt.nt, NULL};
            const int k0 = mk_refit_far_(&a, &b, 0.26), k1 = mk_refit_far_(&a, &b, 0.24), k2 = mk_refit_far_(&a, &b, 0.25), k3 = mk_refit_far_(&a, &b, 0);
            const int k4 = mk_refit_far_(&a, &p, 0.26), k5 = mk_refit_far_(&p, &a, 0.26);
            Sh.V[3 * (Sh.nv - 1) + 2] = -0.6; /* the last vertex 0.85 from the surface, the others 0.25 */
            const int k6 = mk_refit_far_(&a, &b, 0.5);
            CHECK(k0 == 0 && k1 == 1 && k2 == 1 && k3 == 0 && k4 == 1 && k5 == 0 && k6 == 1,
                  "the bound's check: a sheet 0.25 under a surface within 0.26 (%d), not 0.24 (%d), not exactly 0.25 (%d: the rounding counted against it), no bound 0 (%d); not within 0.26 of a patch over its middle (%d), which is of it (%d); the last vertex 0.85 off, not within 0.5 (%d)",
                  k0, k1, k2, k3, k4, k5, k6);
            tm_free(&Sh), tm_free(&Up), tm_free(&Pt);
        }
#ifdef _OPENMP
        { /* the same bytes at 1, 2 and 12 threads, decimated on */
            tm_mesh Ov = {0};
            const double ca[3] = {0, 0, 0}, cc[3] = {1.2, 0.3, 0};
            tm_sphere(&Ov, R, ca, 4), tm_sphere(&Ov, 0.7, cc, 4);
            e = o, e.h = 0.03, e.edge = MK_REFIT_EDGE_PART;
            uint64_t hs[3];
            int st[3];
            const int nth[3] = {1, 2, 12};
            for (int i = 0; i < 3; i++) {
                omp_set_num_threads(nth[i]);
                mk_refit(Ov.V, Ov.nv, Ov.T, Ov.nt, &ob, 1, &e, &m, &r);
                hs[i] = hashm(&m), st[i] = r.edge_status;
                mk_gmesh_free(&m);
            }
            CHECK(hs[0] == hs[1] && hs[0] == hs[2] && st[0] == MK_REFIT_EDGE_MET && st[1] == st[0] && st[2] == st[0], "decimated on: the same bytes at 1, 2 and 12 threads (%016llx), MET", (unsigned long long)hs[0]);
            tm_free(&Ov);
        }
#endif
    }
    mk_refit_obj_free(&ob), mk_refit_obj_free(&oa), tm_free(&A), tm_free(&Bm);
    range_rows();
    snapped_refit_rows();
    thin_rows();
    again_rows();
    return wrong;
}
