/* A cut cylinder and cone have exact planar developments. The four-face octahedral hemisphere has distinct
   closed-form conformal and rigid minima. Refined hemispheres also admit a stereographic competitor. */
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

/* Counted allocations: the k-th request can be refused. */
static size_t requests, refuse_at;
static long live;
static void *test_malloc(size_t n)
{
    if (++requests == refuse_at) return NULL;
    void *p = malloc(n);
    if (p) live++;
    return p;
}
static void *test_calloc(size_t n, size_t width)
{
    if (++requests == refuse_at) return NULL;
    void *p = calloc(n, width);
    if (p) live++;
    return p;
}
static void test_free(void *p)
{
    if (p) live--;
    free(p);
}
#define malloc test_malloc
#define calloc test_calloc
#define free test_free
#include "../include/mk_flat.h"
#undef malloc
#undef calloc
#undef free
#include "t.h"

enum { max_v = 257, max_f = 480 };
typedef struct {
    int nv, nf;
    double xyz[3 * max_v], net[2 * max_v];
    int tri[3 * max_f];
} patch;

static FILE *values, *maps;

static void value(const char *shape, const char *field, double x)
{
    if (values) fprintf(values, "%s\t%s\t%.17g\n", shape, field, x);
}

/* An optional binary dump permits exact comparisons of every returned field at different thread counts. */
static void record(const patch *p, const mk_flat_map *m)
{
    if (!maps || m->nb < 1 || m->nb > p->nv) return;
    fwrite(&p->nv, sizeof p->nv, 1, maps);
    fwrite(&p->nf, sizeof p->nf, 1, maps);
    fwrite(&m->nb, sizeof m->nb, 1, maps);
    fwrite(&m->iterations, sizeof m->iterations, 1, maps);
    fwrite(&m->lscm_energy, sizeof(double), 1, maps);
    fwrite(&m->arap_energy, sizeof(double), 1, maps);
    fwrite(m->uv, sizeof(double), (size_t)2 * p->nv, maps);
    fwrite(m->area_ratio, sizeof(double), (size_t)p->nf, maps);
    fwrite(m->angle_error, sizeof(double), (size_t)p->nf, maps);
    fwrite(m->boundary, sizeof(int), (size_t)m->nb, maps);
    fwrite(m->stretch, sizeof(double), (size_t)m->nb, maps);
}

static int run(const patch *p, const mk_flat_opts *opt, mk_flat_map *m)
{
    if (mk_flatten(p->nv, p->xyz, p->nf, p->tri, opt, m) != MK_FLAT_OK) return 0;
    if (!m->uv || !m->area_ratio || !m->angle_error || !m->stretch || !m->boundary) return 0;
    record(p, m);
    return 1;
}

static void point(patch *p, double x, double y, double z, double u, double v)
{
    const int j = p->nv++;
    p->xyz[3*j] = x; p->xyz[3*j+1] = y; p->xyz[3*j+2] = z;
    p->net[2*j] = u; p->net[2*j+1] = v;
}

static void face(patch *p, int a, int b, int c)
{
    int *t = &p->tri[3*p->nf++];
    t[0] = a; t[1] = b; t[2] = c;
}

static int close_to(double a, double b, double eps)
{
    return isfinite(a) && isfinite(b) && fabs(a - b) <= eps * fmax(1.0, fabs(b));
}

static double maximum(double x, double y)
{
    return isfinite(x) && isfinite(y) ? fmax(x, y) : INFINITY;
}

static double dot3(const double a[3], const double b[3])
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static double parallelogram(const double a[3], const double b[3])
{
    return hypot(hypot(a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2]), a[0]*b[1]-a[1]*b[0]);
}

static double distance3(const double *a, const double *b)
{
    return hypot(hypot(a[0]-b[0], a[1]-b[1]), a[2]-b[2]);
}

static double distance2(const double *a, const double *b)
{
    return hypot(a[0]-b[0], a[1]-b[1]);
}

/* trace(G^-1 H) and the ratio of oriented areas are ||J||_F² and det J. G and H are the two Gram
   matrices of the same pair of edges. This oracle needs no local frames or solve. */
typedef struct { double area, angle, conformal, rigid; } face_result;
static face_result measure(const patch *p, const double *uv, int f)
{
    const int *t = &p->tri[3*f];
    face_result out = {0};
    for (int j = 0; j < 3; j++) {
        const int o = t[j], a = t[(j+1)%3], b = t[(j+2)%3];
        double e[3], h[3];
        for (int k = 0; k < 3; k++) {
            e[k] = p->xyz[3*a+k] - p->xyz[3*o+k];
            h[k] = p->xyz[3*b+k] - p->xyz[3*o+k];
        }
        const double ex = uv[2*a]-uv[2*o], ey = uv[2*a+1]-uv[2*o+1];
        const double hx = uv[2*b]-uv[2*o], hy = uv[2*b+1]-uv[2*o+1];
        const double src = parallelogram(e,h), flat = ex*hy - ey*hx, dh = dot3(e,h), dh2 = ex*hx + ey*hy;
        const double angle3 = atan2(src,dh), angle2 = atan2(fabs(flat),dh2);
        out.angle = maximum(out.angle, fabs(angle2-angle3));
        if (j == 0) {
            const double tr = (dot3(h,h)*(ex*ex+ey*ey) + dot3(e,e)*(hx*hx+hy*hy) - 2*dh*dh2)/(src*src);
            out.area = flat/src;
            out.conformal = 0.5*src*(tr-2*out.area);
            out.rigid = 0.5*src*(tr+2-2*sqrt(fmax(0.0,tr+2*out.area)));
        }
    }
    return out;
}

static void cut_surface(patch *p, int cone)
{
    enum { n = 11, levels = 4 };
    const double radius = 1.3, height = 2.1, side = hypot(radius,height), chord = 2*radius*sin(T_PI/n);
    const double turn = 2*asin(chord/(2*side));
    p->nv = p->nf = 0;
    if (cone) point(p, 0,0,height, 0,0);
    for (int j = cone; j <= levels; j++) {
        const int first = p->nv;
        double fraction = (double)j/levels, r = cone ? radius*fraction : radius;
        for (int i = 0; i <= n; i++) {
            double phi = i == n ? 0 : i*(2*T_PI/n);
            double u = cone ? side*fraction*cos(i*turn) : i*chord;
            double v = cone ? side*fraction*sin(i*turn) : height*fraction;
            point(p, r*cos(phi),r*sin(phi),height*(cone ? 1-fraction : fraction), u,v);
        }
        for (int i = 0; i < n; i++) {
            const int a = first + i;
            if (cone && j == 1) face(p, 0,a,a+1);
            else if (j > 0) {
                const int old = a - (n+1);
                if (cone) { face(p, old,a,a+1); face(p, old,a+1,old+1); }
                else { face(p, old,old+1,a+1); face(p, old,a+1,a); }
            }
        }
    }
}

static void developments(void)
{
    for (int cone = 0; cone <= 1; cone++) {
        patch p;
        cut_surface(&p, cone);
        mk_flat_opts opt = mk_flat_defaults();
        int ok = 1;
        double chord_error = 0, seam_error = 0;
        for (int mode = 0; mode < 2; mode++) {
            mk_flat_map m = {0};
            opt.arap_steps = 5*mode;
            if (!run(&p, &opt, &m) || m.nb != (cone ? 19 : 30)) ok = 0;
            else {
                for (int i = 0; i < p.nv; i++) for (int j = 0; j < i; j++) {
                    double d = distance2(m.uv+2*i,m.uv+2*j), want = distance2(p.net+2*i,p.net+2*j);
                    chord_error = maximum(chord_error, fabs(d-want));
                }
                for (int i = 0; i < m.nb; i++) seam_error = maximum(seam_error, fabs(m.stretch[i]-1));
                for (int f = 0; f < p.nf; f++)
                    ok &= close_to(m.area_ratio[f],1,5e-12) && close_to(m.angle_error[f],0,5e-12);
            }
            mk_flat_free(&m);
        }
        value(cone ? "cut_cone" : "cut_cylinder", "max_pair_distance_error", chord_error);
        value(cone ? "cut_cone" : "cut_cylinder", "max_boundary_stretch_error", seam_error);
        CHECK(ok && chord_error < 8e-12 && seam_error < 5e-12, "cut %s agrees with its exact development, including both sides of the seam", cone ? "cone" : "cylinder");
    }
}

static void pins(void)
{
    patch p = {0};
    point(&p,1,2,3,4.25,-2); point(&p,1,4,3,-1.75,6); point(&p,1,2,4,0.25,-5);
    face(&p,0,1,2);
    mk_flat_opts opt = mk_flat_defaults();
    opt.pin[0] = 0; opt.pin[1] = 1;
    memcpy(opt.pin_uv, p.net, 4*sizeof(double));
    mk_flat_map m = {0};
    int ok = run(&p,&opt,&m) && m.nb == 3;
    if (ok) {
        ok &= memcmp(m.uv,opt.pin_uv,4*sizeof(double)) == 0;
        for (int i = 0; i < 6; i++) ok &= close_to(m.uv[i], p.net[i], 1e-12);
        for (int i = 0; i < 3; i++) ok &= close_to(m.stretch[i], 5, 1e-12);
        ok &= close_to(m.area_ratio[0],25,1e-12) && close_to(m.angle_error[0],0,1e-12);
    }
    CHECK(ok, "two explicit planar pins set translation, rotation and scale exactly");
    mk_flat_free(&m);
}

static void octahedron(patch *p)
{
    p->nv = p->nf = 0;
    point(p,0,0,1,0,0);
    point(p,1,0,0,1,0); point(p,0,1,0,0,1); point(p,-1,0,0,-1,0); point(p,0,-1,0,0,-1);
    for (int i = 0; i < 4; i++) face(p,0,1+i,1+(i+1)%4);
}

static void exact_hemisphere(void)
{
    patch p;
    octahedron(&p);
    const double root3 = sqrt(3.0), r = (3+root3)/4, e = 2*root3-3;
    mk_flat_opts opt = mk_flat_defaults();
    opt.pin[0] = 1; opt.pin[1] = 3; opt.pin_uv[0] = r; opt.pin_uv[2] = -r;
    opt.pin_uv[1] = opt.pin_uv[3] = 0;
    mk_flat_map m = {0};
    int ok = run(&p,&opt,&m);
    if (ok) {
        for (int i = 0; i < p.nv; i++) {
            ok &= close_to(m.uv[2*i], r*p.net[2*i], 5e-10);
            ok &= close_to(m.uv[2*i+1], 0.5*root3*r*p.net[2*i+1], 5e-10);
        }
        ok &= close_to(m.lscm_energy, r*r/root3, 5e-10);
        value("octahedral_hemisphere", "lscm_energy", m.lscm_energy);
        value("octahedral_hemisphere", "arap_energy_at_lscm", m.arap_energy);
    }
    CHECK(ok, "octahedral hemisphere has the analytic two-pin conformal rhombus and minimum conformal energy");
    const double start = ok ? m.arap_energy : INFINITY;
    opt.arap_steps = 96;
    ok = run(&p,&opt,&m) && m.nb == 4;
    if (ok) {
        ok &= m.iterations > 0 && m.iterations <= opt.arap_steps && m.arap_energy < start;
        ok &= close_to(m.arap_energy,e,2e-10) && close_to(m.lscm_energy,r*r/root3,5e-10);
        ok &= m.uv[2] == r && m.uv[3] == 0 && m.uv[6] == -r && m.uv[7] == 0;
        value("octahedral_hemisphere", "arap_energy", m.arap_energy);
        value("octahedral_hemisphere", "arap_minimum", e);
    }
    CHECK(ok, "rigid refinement reaches the global octahedral energy minimum with the same opposite pins");
    mk_flat_free(&m);
    opt = mk_flat_defaults(); opt.arap_steps = 96;
    ok = run(&p,&opt,&m) && m.nb == 4;
    if (ok) {
        ok &= close_to(m.arap_energy,e,1e-9);
        for (int i = 0; i < 4; i++)
            ok &= close_to(m.stretch[i],r,7e-5) && close_to(m.area_ratio[i],r*r/root3,9e-5)
                  && close_to(m.angle_error[i],T_PI/6,9e-5);
        value("octahedral_hemisphere", "free_arap_energy", m.arap_energy);
        value("octahedral_hemisphere", "free_max_corner_error_rad", m.angle_error[0]);
    }
    CHECK(ok, "free rigid refinement recovers the optimum equator length and sharp angular distortion");
    mk_flat_free(&m);
}

static void round_cap(patch *p, int rings)
{
    const int sectors = 4*rings;
    p->nf = p->nv = 0;
    point(p,0,0,1,0,0);
    for (int j = 1; j <= rings; j++) {
        const double theta = (T_PI/2)*j/rings, z = j == rings ? 0 : cos(theta);
        int start = p->nv;
        for (int i = 0; i < sectors; i++) {
            double phi = (2*T_PI)*i/sectors, x = sin(theta)*cos(phi), y = sin(theta)*sin(phi);
            point(p,x,y,z,x/(1+z),y/(1+z));
        }
        for (int i = 0; i < sectors; i++) {
            int a = start+i, b = start+(i+1)%sectors;
            if (j == 1) face(p,0,a,b);
            else { face(p,a-sectors,a,b); face(p,a-sectors,b,b-sectors); }
        }
    }
}

static void hemisphere_refinement(void)
{
    double previous = INFINITY;
    int ok = 1;
    for (int rings = 4; rings <= 8; rings *= 2) {
        patch p;
        round_cap(&p,rings);
        mk_flat_opts opt = mk_flat_defaults();
        opt.pin[0] = p.nv-4*rings; opt.pin[1] = p.nv-2*rings;
        memcpy(opt.pin_uv,p.net+2*opt.pin[0],2*sizeof(double));
        memcpy(opt.pin_uv+2,p.net+2*opt.pin[1],2*sizeof(double));
        double trial = 0;
        for (int i = 0; i < p.nf; i++) trial += measure(&p,p.net,i).conformal;
        mk_flat_map m = {0};
        if (!run(&p,&opt,&m)) ok = 0;
        else {
            double actual = 0;
            for (int i = 0; i < p.nf; i++) actual += measure(&p,m.uv,i).conformal;
            ok &= actual > 0 && actual <= trial+1e-11 && actual < previous && close_to(actual,m.lscm_energy,1e-10);
            value(rings == 4 ? "hemisphere_112_faces" : "hemisphere_480_faces","stereographic_trial_energy",trial);
            value(rings == 4 ? "hemisphere_112_faces" : "hemisphere_480_faces","solved_conformal_energy",actual);
            previous = actual;
        }
        mk_flat_free(&m);
    }
    CHECK(ok, "refined hemispheres approach zero conformal energy within the stereographic upper bound");
}

static void irregular(patch *p)
{
    static const double rim[][3] = {{1.5,0,0.25},{0.75,1,0},{-0.5,1.75,-0.25},{-1.5,0.25,0.125},
                                   {-1,-0.75,0.5},{0.25,-1.5,0.25},{1.25,-0.875,-0.125}};
    p->nv = p->nf = 0;
    point(p,0.125,0.25,1.25,0,0);
    for (int i = 0; i < 7; i++) point(p,rim[i][0],rim[i][1],rim[i][2],0,0);
    for (int i = 0; i < 7; i++) face(p,0,1+i,1+(i+1)%7);
}

static void fields_and_invariance(void)
{
    patch p;
    irregular(&p);
    mk_flat_opts opt = mk_flat_defaults();
    mk_flat_map a = {0}, b = {0}, c = {0};
    int started = run(&p,&opt,&a);
    opt.arap_steps = 9;
    int ok = started && run(&p,&opt,&b) && b.nb == 7;
    double err_area = 0, err_angle = 0, err_edge = 0, c0 = 0, r0 = 0, r1 = 0;
    double min_edge = INFINITY, max_edge = 0;
    int boundary_ok = ok && a.nb == 7;
    if (ok) {
        for (int j = 0; j < p.nf; j++) {
            face_result u = measure(&p,a.uv,j), v = measure(&p,b.uv,j);
            err_area = maximum(err_area, fabs(v.area-b.area_ratio[j]));
            err_angle = maximum(err_angle, fabs(v.angle-b.angle_error[j]));
            c0 += u.conformal; r0 += u.rigid; r1 += v.rigid;
        }
        int seen = 0;
        double perimeter3 = 0, perimeter2 = 0;
        for (int j = 0; j < b.nb; j++) {
            const int i = b.boundary[j], k = b.boundary[(j+1)%b.nb];
            if (i < 1 || i > 7 || k != 1+i%7 || (seen & (1<<i))) { boundary_ok = 0; break; }
            seen |= 1<<i;
            const double ratio = distance2(b.uv+2*i,b.uv+2*k)/distance3(p.xyz+3*i,p.xyz+3*k);
            err_edge = maximum(err_edge,fabs(b.stretch[j]-ratio));
            min_edge = fmin(min_edge,ratio); max_edge = maximum(max_edge,ratio);
            perimeter3 += distance3(p.xyz+3*i,p.xyz+3*k);
            perimeter2 += distance2(a.uv+2*i,a.uv+2*k);
        }
        boundary_ok &= seen == 254 && close_to(perimeter2,perimeter3,5e-12);
        value("irregular_cap","boundary_stretch_min",min_edge);
        value("irregular_cap","boundary_stretch_max",max_edge);
        value("irregular_cap","input_perimeter",perimeter3);
        value("irregular_cap","lscm_perimeter",perimeter2);
    }
    /* Pin the high apex of a cone and just one rim point. The free rim draws together
       on that side of the apex; the two faces opposite the pinned rim point turn over. */
    patch cone;
    octahedron(&cone);
    cone.xyz[2] = 4;
    mk_flat_opts fixed = mk_flat_defaults();
    fixed.pin[0] = 0; fixed.pin[1] = 1; fixed.pin_uv[2] = 1;
    int folds = 0;
    if (run(&cone,&fixed,&c)) {
        for (int i = 0; i < cone.nf; i++) {
            const double signed_area = measure(&cone,c.uv,i).area;
            folds += signed_area < -0.001;
            err_area = maximum(err_area,fabs(c.area_ratio[i]-signed_area));
        }
        value("folded_cone","signed_area_ratio_opposite_pin",c.area_ratio[1]);
    }
    mk_flat_free(&c);
    CHECK(ok && folds == 2 && err_area < 5e-11, "each triangle reports its signed planar area divided by its surface area");
    CHECK(ok && err_angle < 5e-11, "each triangle reports the largest change among its three angles in radians");
    CHECK(boundary_ok && max_edge-min_edge > 0.02 && err_edge < 5e-11, "every boundary edge including the closing edge reports its own length ratio");
    CHECK(ok && r1 < r0 && close_to(c0,a.lscm_energy,3e-10) && close_to(c0,b.lscm_energy,3e-10)
          && close_to(r0,a.arap_energy,3e-10) && close_to(r1,b.arap_energy,3e-10),
          "both area-weighted energies match independent triangle measurements before and after refinement");
    int invariant = ok, scaled = ok;
    for (int mode = 0; mode < 3; mode++) {
        patch q = p;
        for (int j = 0; j < p.nv; j++) {
            const double x = p.xyz[3*j], y = p.xyz[3*j+1], z = p.xyz[3*j+2];
            if (mode == 0) {
                q.xyz[3*j] = 4+(3*x-4*y)/5; q.xyz[3*j+1] = -2+(4*x+3*y)/5; q.xyz[3*j+2] = 3+z;
            } else if (mode == 1) q.xyz[3*j+2] = -z;
            else { q.xyz[3*j] = 8*x; q.xyz[3*j+1] = 8*y; q.xyz[3*j+2] = 8*z; }
        }
        int eq = ok && run(&q,&opt,&c) && c.nb == b.nb;
        if (eq) {
            double s = mode == 2 ? 8 : 1;
            for (int i = 0; i < 2*p.nv; i++) eq &= close_to(c.uv[i],s*b.uv[i],2e-9);
            for (int i = 0; i < p.nf; i++)
                eq &= close_to(c.area_ratio[i],b.area_ratio[i],2e-9) && close_to(c.angle_error[i],b.angle_error[i],2e-9);
            for (int i = 0; i < b.nb; i++)
                eq &= b.boundary[i] == c.boundary[i] && close_to(c.stretch[i],b.stretch[i],2e-9);
            eq &= close_to(c.arap_energy,s*s*b.arap_energy,2e-9) && close_to(c.lscm_energy,s*s*b.lscm_energy,2e-9);
        }
        if (mode == 2) scaled &= eq; else invariant &= eq;
        mk_flat_free(&c);
    }
    CHECK(invariant, "rotation, reflection and translation preserve the flattened patch and its distortions");
    CHECK(scaled, "changing surface units scales planar lengths and squared energies while preserving distortion ratios");
    mk_flat_free(&a); mk_flat_free(&b);
}

static void refusals(void)
{
    patch p;
    octahedron(&p);
    int held = 1, pins_ok = 1, geometry_ok = 1;
    for (int i = 0; i < 7; i++) {
        patch q = p;
        mk_flat_opts opt = mk_flat_defaults();
        mk_flat_map m = {0};
        if (!run(&p,&opt,&m)) { held = pins_ok = geometry_ok = 0; mk_flat_free(&m); break; }
        unsigned char keep[sizeof m];
        double kept_uv[10];
        memcpy(keep,&m,sizeof m);
        memcpy(kept_uv,m.uv,sizeof kept_uv);
        int want = MK_FLAT_ARGUMENT;
        if (i == 0) opt.arap_steps = -1;
        if (i == 1) { opt.pin[0] = 1; opt.pin[1] = 1; }
        if (i == 2) { opt.pin[0] = 1; opt.pin[1] = q.nv; }
        if (i == 3) { opt.pin[0] = 1; opt.pin[1] = 3; memset(opt.pin_uv,0,sizeof opt.pin_uv); }
        if (i == 4) { opt.pin[0] = 1; opt.pin[1] = 3; opt.pin_uv[2] = (double)NAN; }
        if (i == 5) q.xyz[0] = (double)NAN;
        if (i == 6) { memcpy(q.xyz,q.xyz+3,3*sizeof(double)); want = MK_FLAT_DEGENERATE; }
        int status = mk_flatten(q.nv,q.xyz,q.nf,q.tri,&opt,&m);
        if (i == 5) geometry_ok &= status != MK_FLAT_OK;
        else if (i == 6) geometry_ok &= status == want;
        else pins_ok &= status == want;
        held &= status != MK_FLAT_OK && memcmp(keep,&m,sizeof m) == 0 && memcmp(kept_uv,m.uv,sizeof kept_uv) == 0;
        mk_flat_free(&m);
    }
    CHECK(pins_ok, "invalid iteration counts, pin indices and pin coordinates give an argument refusal");
    CHECK(geometry_ok, "a nonfinite vertex and a zero-area triangle are refused");
    CHECK(held, "a refusal preserves the previous output object and planar coordinates");
}

/* A sphere cap numbered so that its band is wide: the solves take conjugate gradients, whose storage can fail too. */
static void solver_allocations(void)
{
    enum { n = 12 };
    static patch p;
    p.nv = p.nf = 0;
    for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
        const double x = -0.8 + 1.6*i/(n-1), y = -0.8 + 1.6*j/(n-1), r = sqrt(x*x + y*y + 1);
        point(&p, x/r, y/r, 1/r, 0, 0);
    }
    int order[n*n];
    for (int k = 0; k < n*n; k++) order[k] = (37*k) % (n*n);
    double xyz[3*n*n];
    for (int k = 0; k < n*n; k++) memcpy(xyz + 3*order[k], p.xyz + 3*k, 3*sizeof(double));
    memcpy(p.xyz, xyz, sizeof xyz);
    for (int j = 0; j + 1 < n; j++) for (int i = 0; i + 1 < n; i++) {
        const int a = order[i+n*j], b = order[i+1+n*j], c = order[i+1+n*(j+1)], d = order[i+n*(j+1)];
        face(&p, a, b, c); face(&p, a, c, d);
    }
    int ok = 1;
    size_t total = 0;
    const long live0 = live;
    for (int steps = 0; steps <= 2; steps += 2) {
        mk_flat_opts opt = mk_flat_defaults();
        opt.arap_steps = steps;
        mk_flat_map m = {0};
        requests = 0;
        refuse_at = 0;
        ok &= run(&p, &opt, &m);
        const size_t count = requests;
        total += count;
        for (size_t at = 1; at <= count; at++) {
            unsigned char keep[sizeof m];
            memcpy(keep, &m, sizeof m);
            const long before = live;
            requests = 0;
            refuse_at = at;
            const int status = mk_flatten(p.nv, p.xyz, p.nf, p.tri, &opt, &m);
            refuse_at = 0;
            if (status == MK_FLAT_MEMORY) ok &= memcmp(keep, &m, sizeof m) == 0 && live == before;
            else ok &= status == MK_FLAT_OK && live == before;
        }
        mk_flat_free(&m);
    }
    CHECK(ok && total > 0 && live == live0, "each allocation of a conjugate-gradient flattening can fail: allocation status "
          "with the previous map intact, or a complete map, and all storage released");
}

int main(int argc, char **argv)
{
    if (argc > 3) return 2;
    if (argc > 1) {
        values = fopen(argv[1],"w");
        if (!values) return 2;
        fputs("shape\tmeasurement\tvalue\n",values);
    }
    if (argc > 2) {
        maps = fopen(argv[2],"wb");
        if (!maps) return 2;
    }
    developments();
    pins();
    exact_hemisphere();
    hemisphere_refinement();
    fields_and_invariance();
    refusals();
    solver_allocations();
    if (values && (ferror(values) || fclose(values) != 0)) return 2;
    if (maps && (ferror(maps) || fclose(maps) != 0)) return 2;
    return wrong;
}
