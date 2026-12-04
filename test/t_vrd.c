/* mk_vrd.h: reaction-diffusion on closed meshed shapes against closed forms. A sphere (steady profile with zero-order
   uptake and the Robin decay rate), first-order loss, capacity, Michaelis-Menten uptake, a finite cylinder and a cube
   (separable rates and series), two nested spheres with a continuous interface and with a membrane, an ellipsoid, the
   refusals and the threads. All shapes and parameters are made up; sizes are of a small cell, in SI units. */
#include "../include/mk_conv.h"
#include "../include/mk_root.h"
#include "../include/mk_tet.h"
#include "../include/mk_vrd.h"
#include "t.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define R0 5e-6   /* m */
#define D0 2e-9   /* m^2/s */
#define U0 0.2    /* mol/m^3 outside */

static double sphere_f(const void *c, mk_v3 p) { return sqrt(p.x * p.x + p.y * p.y + p.z * p.z) - *(const double *)c; }
static double ell_f(const void *c, mk_v3 p)
{
    const double *ax = c, q = sqrt(p.x * p.x / (ax[0] * ax[0]) + p.y * p.y / (ax[1] * ax[1]) + p.z * p.z / (ax[2] * ax[2]));
    return (q - 1) * ax[2];
}
static int in_ball(const void *c, mk_v3 p) { return sqrt(p.x * p.x + p.y * p.y + p.z * p.z) < *(const double *)c; }

/* fields are in units of R0: mesh at spacing h R0, then scale to metres */
static int mesh_field(mk_tet_mesh *m, mk_tet_field f, const void *c, double ext, double h)
{
    const double e = ext + 2 * h;
    const int rc = mk_tet_stuff_bounded(m, f, c, mk_v3_make(-e, -e, -e), mk_v3_make(e, e, e), h);
    for (long i = 0; !rc && i < 3L * m->nv; i++) m->x[i] *= R0;
    return rc;
}

static mk_vrd_region iso(double d, double s0) { return (mk_vrd_region){.cap = 1, .d = {d, 0, 0, d, 0, d}, .s0 = s0}; }

static double *fill(int n, double x)
{
    double *u = malloc((size_t)n * sizeof *u);
    for (int i = 0; u && i < n; i++) u[i] = x;
    return u;
}

/* ---- closed forms ---- */
static double sph_root(double x, void *c) { return x * cos(x) - (1 - *(double *)c) * sin(x); } /* x cot x = 1 - Bi */
static double sphere_rate(double r, double d, double p)
{
    double bi = p * r / d;
    mk_root_opts o; mk_root_defaults(&o);
    mk_root_out out;
    mk_root_brent(sph_root, &bi, 1e-9, 3.14159265358979, &o, &out);
    return d * out.x * out.x / (r * r);
}
static double slab_root(double x, void *c) { return x * sin(x) - *(double *)c * cos(x); } /* x tan x = Bi */
static double slab_rate(double a, double d, double p)
{
    double bi = p * a / d;
    mk_root_opts o; mk_root_defaults(&o);
    mk_root_out out;
    mk_root_brent(slab_root, &bi, 0, 1.5707963267948966, &o, &out);
    return d * out.x * out.x / (a * a);
}
static double bessel_j(int nu, double x) /* power series, x below 3 */
{
    double t = nu ? x / 2 : 1, s = t;
    for (int k = 1; k < 40; k++) t *= -(x * x / 4) / (k * (double)(k + nu)), s += t;
    return s;
}
static double cyl_root(double x, void *c) { return x * bessel_j(1, x) - *(double *)c * bessel_j(0, x); }
static double cyl_rate(double r, double d, double p)
{
    double bi = p * r / d;
    mk_root_opts o; mk_root_defaults(&o);
    mk_root_out out;
    mk_root_brent(cyl_root, &bi, 0, 2.404825557695773, &o, &out);
    return d * out.x * out.x / (r * r);
}
/* cube [-a,a]^3, diagonal D, steady mean with uniform source s0: sum of (int phi)^2 / (lambda |phi|^2) / volume */
static double cube_mean(double a, const double *d, double p, double s0, int terms)
{
    double g[3][400], b2n[3][400];
    for (int k = 0; k < 3; k++)
        for (int m = 0; m < terms; m++) {
            double bi = p * a / d[k];
            mk_root_opts o; mk_root_defaults(&o);
            mk_root_out out;
            const double lo = m * 3.14159265358979323846, hi = lo + 1.5707963267948966;
            mk_root_brent(slab_root, &bi, lo, hi, &o, &out);
            const double gm = out.x / a, bb = 2 * sin(gm * a) / gm, nn = a + sin(2 * gm * a) / (2 * gm);
            g[k][m] = d[k] * gm * gm, b2n[k][m] = bb * bb / nn;
        }
    double s = 0;
    for (int i = terms - 1; i >= 0; i--)
        for (int j = terms - 1; j >= 0; j--)
            for (int k = terms - 1; k >= 0; k--) s += b2n[0][i] * b2n[1][j] * b2n[2][k] / (g[0][i] + g[1][j] + g[2][k]);
    return U0 + s0 * s / (8 * a * a * a);
}
/* nested spheres: core radius a (d1, s1), shell to b (d2, s2), outer exchange p, inner membrane pi (INFINITY: none) */
typedef struct { double a, b, d1, d2, s1, s2, p, pi; } nest;
static double nest_u(const nest *q, double r, double *c1, double *c2, double *e2)
{
    const double qt = (q->s1 * q->a * q->a * q->a + q->s2 * (q->b * q->b * q->b - q->a * q->a * q->a)) / 3;
    *e2 = (q->s1 - q->s2) * q->a * q->a * q->a / (3 * q->d2);
    const double ub = U0 + qt / (q->b * q->b * q->p);
    *c2 = ub + q->s2 * q->b * q->b / (6 * q->d2) - *e2 / q->b;
    double ua = *c2 - q->s2 * q->a * q->a / (6 * q->d2) + *e2 / q->a;
    if (isfinite(q->pi)) ua += q->s1 * q->a / (3 * q->pi);
    *c1 = ua + q->s1 * q->a * q->a / (6 * q->d1);
    return r <= q->a ? *c1 - q->s1 * r * r / (6 * q->d1) : *c2 - q->s2 * r * r / (6 * q->d2) + *e2 / r;
}
static double nest_mean(const nest *q)
{
    double c1, c2, e2;
    nest_u(q, 0, &c1, &c2, &e2);
    const double a = q->a, b = q->b;
    const double core = c1 * a * a * a / 3 - q->s1 * pow(a, 5) / (30 * q->d1);
    const double shell = c2 * (b * b * b - a * a * a) / 3 - q->s2 * (pow(b, 5) - pow(a, 5)) / (30 * q->d2) + e2 * (b * b - a * a) / 2;
    return (core + shell) * 3 / (b * b * b);
}
static double nest_det(double lam, void *c)
{
    const nest *q = c;
    const double k1 = sqrt(lam / q->d1), k2 = sqrt(lam / q->d2), a = q->a, b = q->b;
    const double s1 = sin(k1 * a), c1 = cos(k1 * a), sa = sin(k2 * a), ca = cos(k2 * a), sb = sin(k2 * b), cb = cos(k2 * b);
    /* u r: core A sin(k1 r), shell B sin(k2 r) + C cos(k2 r); r^2 u' = r (r u)' - (r u) */
    const double u1 = s1 / a, du1 = (k1 * a * c1 - s1) / (a * a);
    const double ub = sa / a, uc = ca / a, dub = (k2 * a * ca - sa) / (a * a), duc = (-k2 * a * sa - ca) / (a * a);
    const double vb = sb / b, vc = cb / b, dvb = (k2 * b * cb - sb) / (b * b), dvc = (-k2 * b * sb - cb) / (b * b);
    double m[3][3] = {{u1, -ub, -uc}, {q->d1 * du1, -q->d2 * dub, -q->d2 * duc}, {0, q->d2 * dvb + q->p * vb, q->d2 * dvc + q->p * vc}};
    if (isfinite(q->pi)) m[0][0] = q->d1 * du1 + q->pi * u1, m[0][1] = -q->pi * ub, m[0][2] = -q->pi * uc;
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
           m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}
static double nest_rate(nest *q, double guess)
{
    double lo, hi;
    if (mk_root_scan(nest_det, q, guess * 0.05, guess * 3, 600, 1, &lo, &hi)) return (double)NAN;
    mk_root_opts o; mk_root_defaults(&o);
    mk_root_out out;
    mk_root_brent(nest_det, q, lo, hi, &o, &out);
    return out.x;
}

/* ---- one solved level: steady mean, flux, source, slowest rate ---- */
typedef struct { double mean, flux, src, lam, nodal, vol; int n, iters, rc; } level;
static level solve_level(const mk_vrd *v, const double *x, double (*exact)(const double *, const void *), const void *ec)
{
    level L = {.n = v->n, .rc = -1};
    double *u = fill(v->n, U0);
    if (!u) return L;
    int rs = mk_vrd_steady(v, U0, u, 1e-13, 50, &L.iters), its;
    double lam[2], res;
    int re = mk_vrd_modes(v, NULL, 1, lam, NULL, 1e-10, &its, &res);
    L.rc = rs || re;
    L.mean = mk_vrd_mean(v, u, -1), L.flux = mk_vrd_flux(v, u, U0), L.src = mk_vrd_source(v, u), L.lam = lam[0];
    for (int r = 0; r < v->nreg; r++) L.vol += v->vol[r];
    if (exact)
        for (int i = 0; i < v->n; i++) L.nodal = fmax(L.nodal, fabs(u[i] - exact(x + 3 * (size_t)v->vert[i], ec)));
    free(u);
    return L;
}

static double sphere_exact(const double *x, const void *c)
{
    const double *q = c, r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2]; /* R, D, P, s0 */
    return U0 + q[3] * (q[0] * q[0] - r2) / (6 * q[1]) + q[3] * q[0] / (3 * q[2]);
}

/* the observed order, Richardson limit and band of three levels (finest first) */
static int conv(const double *h, const double *val, mk_conv_out *o) { return mk_conv3(h, val, 1.25, o); }

static void sphere(void)
{
    const double R = R0, D = D0, P = 4e-4, s0 = -2.0, q[4] = {R, D, P, s0}, one = 1;
    const double mean = U0 + s0 * R * R / (15 * D) + s0 * R / (3 * P), lam = sphere_rate(R, D, P);
    const double div[3] = {10, 7.0710678118654755, 5};
    double h[3], vm[3], vl[3], nod[3], bal = 0;
    int ok = 1;
    for (int k = 0; k < 3; k++) {
        h[k] = R / div[k];
        mk_tet_mesh m = {0};
        mk_vrd v;
        const mk_vrd_region rp = iso(D, s0);
        if (mesh_field(&m, sphere_f, &one, 1, 1 / div[k]) || mk_vrd_init(&v, m.nv, m.x, m.nt, m.t, NULL, 1, &rp, &P, NULL, NULL)) {
            ok = 0; mk_tet_mesh_free(&m); continue;
        }
        level L = solve_level(&v, m.x, sphere_exact, q);
        ok &= !L.rc;
        vm[k] = L.mean, vl[k] = L.lam, nod[k] = L.nodal / fabs(mean - U0);
        bal = fmax(bal, fabs(L.flux - L.src) / fabs(L.src));
        mk_vrd_free(&v); mk_tet_mesh_free(&m);
    }
    mk_conv_out cm = {0}, cl = {0};
    const int rm = conv(h, vm, &cm), rl = conv(h, vl, &cl);
    CHECK(ok, "sphere: three levels meshed, built and solved");
    CHECK(fabs(vm[0] - mean) <= 2e-3 * fabs(mean - U0) && rm == 0 && cm.order > 1.6 && cm.order < 2.4 &&
          fabs(cm.extrapolated - mean) <= cm.gci_abs && cm.gci_abs < 3e-3 * fabs(mean - U0),
          "sphere steady mean, zero-order uptake and exchange: error %.2e of the drop, order %.2f, limit off by %.2e, band %.2e",
          (vm[0] - mean) / (mean - U0), cm.order, (cm.extrapolated - mean) / (mean - U0), cm.gci_abs / fabs(mean - U0));
    CHECK(nod[0] < 2e-3 && nod[2] / nod[0] > 3, "sphere steady profile, largest nodal error %.2e of the drop, falls %.2fx over 2x",
          nod[0], nod[2] / nod[0]);
    CHECK(fabs(vl[0] / lam - 1) < 2e-3 && rl == 0 && cl.order > 1.6 && cl.order < 2.4 && fabs(cl.extrapolated - lam) <= cl.gci_abs && cl.gci_abs < 3e-3 * lam,
          "sphere slowest rate against x cot x = 1 - Bi: error %.2e, order %.2f, limit off by %.2e, band %.2e",
          vl[0] / lam - 1, cl.order, cl.extrapolated / lam - 1, cl.gci_abs / lam);
    CHECK(bal < 1e-12, "sphere mass balance, flux out against total uptake, worst level %.2e", bal);
}

/* first-order loss shifts every rate by k1/cap; capacity scales it by 1/cap; time run against the eigenproblem */
static void shifts_and_run(void)
{
    const double one = 1, P = 4e-4, k1 = 37.5, cap = 4.2e6;
    mk_tet_mesh m = {0};
    if (mesh_field(&m, sphere_f, &one, 1, 0.25)) { CHECK(0, "sphere coarse mesh"); return; }
    mk_vrd_region rp[3] = {iso(D0, -2.0), iso(D0, -2.0), iso(D0, -2.0)};
    rp[1].k1 = k1, rp[2].cap = cap;
    double lam[3][2];
    int ok = 1;
    for (int k = 0; k < 3; k++) {
        mk_vrd v;
        ok &= !mk_vrd_init(&v, m.nv, m.x, m.nt, m.t, NULL, 1, rp + k, &P, NULL, NULL);
        ok &= !mk_vrd_modes(&v, NULL, 2, lam[k], NULL, 1e-11, NULL, NULL);
        mk_vrd_free(&v);
    }
    CHECK(ok && fabs((lam[1][0] - lam[0][0]) / k1 - 1) < 1e-8 && fabs((lam[1][1] - lam[0][1]) / k1 - 1) < 1e-8,
          "first-order loss k1 shifts the two slowest rates by k1: %.3e, %.3e off", (lam[1][0] - lam[0][0]) / k1 - 1,
          (lam[1][1] - lam[0][1]) / k1 - 1);
    CHECK(ok && fabs(lam[2][0] * cap / lam[0][0] - 1) < 1e-8, "capacity rho c divides the rate: %.3e off",
          lam[2][0] * cap / lam[0][0] - 1);
    /* the run's approach to steady state gives the same time constant */
    mk_vrd v;
    ok = !mk_vrd_init(&v, m.nv, m.x, m.nt, m.t, NULL, 1, rp, &P, NULL, NULL);
    const int ns = 300;
    double *u = fill(v.n, U0), *us = fill(v.n, U0), *mean = malloc((ns + 1) * sizeof *mean), tau = 0, sp = 0;
    ok = ok && u && us && mean && !mk_vrd_steady(&v, U0, us, 1e-14, 50, NULL);
    const double dt = 1 / lam[0][0] / 40;
    ok = ok && !mk_vrd_run(&v, NULL, NULL, U0, 0, dt, ns, u, mean, NULL);
    ok = ok && !mk_vrd_tau_run(mean, ns, dt, mk_vrd_mean(&v, us, -1), &tau, &sp);
    CHECK(ok && fabs(tau * lam[0][0] - 1) < 1e-5 && sp < 1e-5 * tau,
          "time run's approach (SBDF2, 40 steps a time constant) against the eigenproblem: %.2e off, spread %.2e",
          tau * lam[0][0] - 1, sp / tau);
    free(u); free(us); free(mean);
    mk_vrd_free(&v); mk_tet_mesh_free(&m);
}

/* a ramped outside value: the lag of the mean is the steady state of a uniform uptake equal to the ramp rate */
static double ramp(double t, void *c) { return U0 + *(double *)c * t; }
static void ramp_check(void)
{
    const double one = 1, P = 4e-4;
    double rate = 3.0;
    mk_tet_mesh m = {0};
    mk_vrd v = {0}, w = {0};
    const mk_vrd_region a = iso(D0, 0), b = iso(D0, -rate);
    int ok = !mesh_field(&m, sphere_f, &one, 1, 0.25) && !mk_vrd_init(&v, m.nv, m.x, m.nt, m.t, NULL, 1, &a, &P, NULL, NULL) &&
             !mk_vrd_init(&w, m.nv, m.x, m.nt, m.t, NULL, 1, &b, &P, NULL, NULL);
    double lam = 0, *u = ok ? fill(v.n, U0) : NULL, *us = ok ? fill(v.n, U0) : NULL;
    ok = ok && u && us && !mk_vrd_modes(&v, NULL, 1, &lam, NULL, 1e-11, NULL, NULL);
    const double dt = 1 / lam / 10;
    const int ns = 200;
    ok = ok && !mk_vrd_run(&v, ramp, &rate, 0, 0, dt, ns, u, NULL, NULL) && !mk_vrd_steady(&w, U0, us, 1e-14, 50, NULL);
    const double lag = ok ? mk_vrd_mean(&v, u, -1) - ramp(ns * dt, &rate) : 0, want = ok ? mk_vrd_mean(&w, us, -1) - U0 : 1;
    CHECK(ok && fabs(lag / want - 1) < 1e-6, "ramped outside value: lag of the mean %.6e, steady uptake form %.6e", lag, want);
    free(u); free(us);
    mk_vrd_free(&v), mk_vrd_free(&w);
    mk_tet_mesh_free(&m);
}

/* Michaelis-Menten uptake: Newton's quadratic convergence, the run's end against it, the linearized rate */
static void michaelis(void)
{
    const double one = 1, P = 4e-4;
    mk_tet_mesh m = {0};
    mk_vrd_region rp = iso(D0, 0);
    rp.vmax = 6.0, rp.km = 0.05;
    mk_vrd v = {0};
    int ok = !mesh_field(&m, sphere_f, &one, 1, 0.25) && !mk_vrd_init(&v, m.nv, m.x, m.nt, m.t, NULL, 1, &rp, &P, NULL, NULL);
    double *us = ok ? fill(v.n, U0) : NULL, *u = ok ? fill(v.n, U0) : NULL, lam[1] = {0};
    int it = 0;
    ok = ok && us && u && !mk_vrd_steady(&v, U0, us, 1e-13, 50, &it);
    const double bal = ok ? fabs(mk_vrd_flux(&v, us, U0) / mk_vrd_source(&v, us) - 1) : 1;
    ok = ok && !mk_vrd_modes(&v, us, 1, lam, NULL, 1e-11, NULL, NULL);
    const int ns = 1000;
    const double dt = 1 / lam[0] / 40;
    double *mean = malloc((ns + 1) * sizeof *mean), tau = 0, sp = 0;
    ok = ok && mean && !mk_vrd_run(&v, NULL, NULL, U0, 0, dt, ns, u, mean, NULL);
    double dev = 0;
    for (int i = 0; ok && i < v.n; i++) dev = fmax(dev, fabs(u[i] - us[i]));
    const double ms = ok ? mk_vrd_mean(&v, us, -1) : 0;
    ok = ok && !mk_vrd_tau_run(mean, ns, dt, ms, &tau, &sp);
    CHECK(ok && it <= 6 && bal < 1e-11, "Michaelis-Menten steady state: Newton %d steps, balance %.2e", it, bal);
    CHECK(ok && dev < 1e-9 * fabs(U0 - ms), "run's end against Newton's steady state: %.2e of the drop", dev / fabs(U0 - ms));
    CHECK(ok && fabs(tau * lam[0] - 1) < 2e-3, "uptake linearized at steady state against the run's approach: %.2e off",
          tau * lam[0] - 1);
    free(us); free(u); free(mean);
    mk_vrd_free(&v);
    mk_tet_mesh_free(&m);
}

/* a tetrahedron's vertices in positive order */
static void orient(const double *x, int *v)
{
    const double *p0 = x + 3 * v[0], *p1 = x + 3 * v[1], *p2 = x + 3 * v[2], *p3 = x + 3 * v[3];
    const double e1[3] = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]}, e2[3] = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]},
                 e3[3] = {p3[0] - p0[0], p3[1] - p0[1], p3[2] - p0[2]};
    const double det = e1[0] * (e2[1] * e3[2] - e2[2] * e3[1]) - e1[1] * (e2[0] * e3[2] - e2[2] * e3[0]) +
                       e1[2] * (e2[0] * e3[1] - e2[1] * e3[0]);
    if (det < 0) { int w = v[1]; v[1] = v[2]; v[2] = w; }
}

/* cylinder radius r, ends at z = +-l: a disk of nr rings (6k points on ring k, zipped into triangles; the rim an
   inscribed polygon) extruded in nz layers, each prism in three tetrahedra by vertex order (conforming diagonals) */
static int extrude(int nr, int nz, double r, double l, double **x, int **t, int *nv, long *nt)
{
    const int nd = 1 + 3 * nr * (nr + 1), ntri = 6 * nr * nr;
    *nv = nd * (nz + 1), *nt = 3L * ntri * nz;
    double *d = malloc((size_t)nd * 2 * sizeof *d);
    int *tri = malloc((size_t)ntri * 3 * sizeof *tri), q = 0;
    *x = malloc((size_t)*nv * 3 * sizeof **x), *t = malloc((size_t)*nt * 4 * sizeof **t);
    if (!d || !tri || !*x || !*t) { free(d); free(tri); return -1; }
    d[0] = d[1] = 0;
    for (int k = 1, o = 1; k <= nr; o += 6 * k, k++) {
        const int m = k == 1 ? 1 : 6 * (k - 1), n = 6 * k, oa = k == 1 ? 0 : o - 6 * (k - 1);
        for (int j = 0; j < n; j++) d[2 * (o + j)] = r * k / nr * cos(6.283185307179586 * j / n), d[2 * (o + j) + 1] = r * k / nr * sin(6.283185307179586 * j / n);
        for (int i = k == 1, j = 0; i < m || j < n;) { /* ring 1 fans from the center */
            const double ta = (i + 1.0) / m, tb = (j + 1.0) / n;
            int *f = tri + 3 * q++;
            if (j < n && (i == m || tb <= ta)) f[0] = oa + i % m, f[1] = o + j % n, f[2] = o + (j + 1) % n, j++;
            else f[0] = oa + i % m, f[1] = o + j % n, f[2] = oa + (i + 1) % m, i++;
        }
    }
    for (int l2 = 0; l2 <= nz; l2++)
        for (int p = 0; p < nd; p++) {
            double *y = *x + 3 * ((size_t)l2 * nd + p);
            y[0] = d[2 * p], y[1] = d[2 * p + 1], y[2] = -l + 2 * l * l2 / nz;
        }
    long e = 0;
    for (int l2 = 0; l2 < nz; l2++)
        for (int f = 0; f < ntri; f++) {
            int a = tri[3 * f], b = tri[3 * f + 1], c = tri[3 * f + 2], w;
            if (a > b) w = a, a = b, b = w;
            if (b > c) w = b, b = c, c = w;
            if (a > b) w = a, a = b, b = w;
            const int lo = l2 * nd, up = lo + nd;
            const int cells[3][4] = {{lo + a, lo + b, lo + c, up + c}, {lo + a, lo + b, up + b, up + c}, {lo + a, up + a, up + b, up + c}};
            for (int i = 0; i < 3; i++, e++) { memcpy(*t + 4 * e, cells[i], sizeof cells[i]); orient(*x, *t + 4 * e); }
        }
    free(d); free(tri);
    return 0;
}

static void cylinder(void)
{
    const double R = R0, P = 4e-4, l = 2 * R0, lam = cyl_rate(R, D0, P) + slab_rate(l, D0, P);
    const int nr[3] = {16, 8, 4};
    double h[3], vl[3];
    int ok = 1;
    for (int k = 0; k < 3; k++) {
        double *x; int *t, nv; long nt;
        h[k] = R / nr[k];
        mk_vrd v;
        const mk_vrd_region rp = iso(D0, -1);
        if (extrude(nr[k], 4 * nr[k], R, l, &x, &t, &nv, &nt) || mk_vrd_init(&v, nv, x, nt, t, NULL, 1, &rp, &P, NULL, NULL)) {
            ok = 0; continue;
        }
        ok &= !mk_vrd_modes(&v, NULL, 1, vl + k, NULL, 1e-10, NULL, NULL);
        mk_vrd_free(&v); free(x); free(t);
    }
    mk_conv_out c = {0};
    const int rc = conv(h, vl, &c);
    CHECK(ok && fabs(vl[0] / lam - 1) < 5e-3 && rc == 0 && c.order > 1.8 && c.order < 2.2 && fabs(c.extrapolated - lam) <= c.gci_abs,
          "cylinder, length twice its diameter, rate against alpha J1 = Bi J0 plus x tan x = Bi: error %.2e, order %.3f, limit off by %.2e, band %.2e",
          vl[0] / lam - 1, c.order, c.extrapolated / lam - 1, c.gci_abs / lam);
}

/* cube [-a,a]^3 in Kuhn's six tetrahedra a cell: exact geometry */
static int kuhn(int nc, double a, double **x, int **t, int *nv, long *nt)
{
    const int s = nc + 1;
    *nv = s * s * s, *nt = 6L * nc * nc * nc;
    *x = malloc((size_t)*nv * 3 * sizeof **x), *t = malloc((size_t)*nt * 4 * sizeof **t);
    if (!*x || !*t) return -1;
    for (int k = 0; k < s; k++) for (int j = 0; j < s; j++) for (int i = 0; i < s; i++) {
        double *p = *x + 3 * ((size_t)(k * s + j) * s + i);
        p[0] = -a + 2 * a * i / nc, p[1] = -a + 2 * a * j / nc, p[2] = -a + 2 * a * k / nc;
    }
    static const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    long e = 0;
    for (int k = 0; k < nc; k++) for (int j = 0; j < nc; j++) for (int i = 0; i < nc; i++)
        for (int q = 0; q < 6; q++) {
            int c[3] = {i, j, k}, *v = *t + 4 * e++;
            v[0] = (c[2] * s + c[1]) * s + c[0];
            for (int l = 0; l < 3; l++) { c[perm[q][l]]++; v[l + 1] = (c[2] * s + c[1]) * s + c[0]; }
            orient(*x, v);
        }
    return 0;
}

static void cube(void)
{
    const double a = R0, P = 4e-4, s0 = -2.0, dk[3] = {D0, 0.5 * D0, 0.25 * D0};
    const double lam = slab_rate(a, dk[0], P) + slab_rate(a, dk[1], P) + slab_rate(a, dk[2], P);
    const double mean = cube_mean(a, dk, P, s0, 200), mean2 = cube_mean(a, dk, P, s0, 100);
    const int nc[3] = {32, 16, 8};
    double h[3], vl[3], vm[3], rot_l = 0, rot_m = 0;
    int ok = 1;
    for (int k = 0; k < 3; k++) {
        double *x; int *t, nv; long nt;
        h[k] = 2 * a / nc[k];
        mk_vrd v;
        mk_vrd_region rp = {.cap = 1, .d = {dk[0], 0, 0, dk[1], 0, dk[2]}, .s0 = s0};
        if (kuhn(nc[k], a, &x, &t, &nv, &nt) || mk_vrd_init(&v, nv, x, nt, t, NULL, 1, &rp, &P, NULL, NULL)) { ok = 0; continue; }
        level L = solve_level(&v, x, NULL, NULL);
        ok &= !L.rc;
        vl[k] = L.lam, vm[k] = L.mean;
        mk_vrd_free(&v);
        if (k == 2) { /* the same cube and tensor turned: the same numbers */
            const double ax[3] = {0.2672612419124244, 0.5345224838248488, 0.8017837257372732}, th = 0.7;
            const double cth = cos(th), sth = sin(th);
            double q[9];
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++) {
                    const int l = 3 - i - j;
                    q[3 * i + j] = cth * (i == j) + (1 - cth) * ax[i] * ax[j] + (i == j ? 0 : sth * ax[l] * ((j - i + 3) % 3 == 1 ? -1 : 1));
                }
            double dd[9] = {0};
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int l = 0; l < 3; l++) dd[3 * i + j] += q[3 * i + l] * dk[l] * q[3 * j + l];
            for (int p = 0; p < nv; p++) {
                double y[3] = {0};
                for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) y[i] += q[3 * i + j] * x[3 * p + j];
                memcpy(x + 3 * p, y, sizeof y);
            }
            rp.d[0] = dd[0], rp.d[1] = dd[1], rp.d[2] = dd[2], rp.d[3] = dd[4], rp.d[4] = dd[5], rp.d[5] = dd[8];
            if (mk_vrd_init(&v, nv, x, nt, t, NULL, 1, &rp, &P, NULL, NULL)) ok = 0;
            else {
                level T = solve_level(&v, x, NULL, NULL);
                ok &= !T.rc;
                rot_l = T.lam / L.lam - 1, rot_m = (T.mean - L.mean) / (L.mean - U0);
                mk_vrd_free(&v);
            }
        }
        free(x); free(t);
    }
    mk_conv_out cl = {0}, cm = {0};
    const int rl = conv(h, vl, &cl), rm = conv(h, vm, &cm);
    CHECK(ok, "cube: three Kuhn meshes built and solved");
    CHECK(fabs(vl[0] / lam - 1) < 5e-3 && rl == 0 && cl.order > 1.8 && cl.order < 2.2 && fabs(cl.extrapolated - lam) <= cl.gci_abs,
          "cube, diagonal anisotropic D, rate against D_k g tan(g a) = P per axis: error %.2e, order %.3f, limit off by %.2e, band %.2e",
          vl[0] / lam - 1, cl.order, cl.extrapolated / lam - 1, cl.gci_abs / lam);
    CHECK(fabs((vm[0] - mean) / (mean - U0)) < 5e-3 && rm == 0 && cm.order > 1.8 && cm.order < 2.2 &&
          fabs(cm.extrapolated - mean) <= cm.gci_abs && fabs((mean2 - mean) / (mean - U0)) < 1e-6,
          "cube steady mean against its separable series: error %.2e, order %.3f, limit off by %.2e (series tail %.1e)",
          (vm[0] - mean) / (mean - U0), cm.order, (cm.extrapolated - mean) / (mean - U0), (mean2 - mean) / (mean - U0));
    CHECK(fabs(rot_l) < 1e-10 && fabs(rot_m) < 1e-10, "cube and tensor turned together: rate %.1e, mean %.1e off", rot_l, rot_m);
}

static void nested(int membrane)
{
    nest q = {0.5 * R0, R0, D0, 0.25 * D0, -4.0, -1.0, 4e-4, membrane ? 2e-4 : INFINITY};
    const double mean = nest_mean(&q), lam = nest_rate(&q, sphere_rate(R0, 0.25 * D0, 4e-4));
    const double ab[2] = {q.a, q.b}, div[3] = {12, 8.485281374238571, 6};
    double h[3], vm[3], vl[3], bal = 0, pf = 0, jump = 0;
    int ok = isfinite(lam);
    for (int k = 0; k < 3; k++) {
        h[k] = R0 / div[k];
        mk_tet_mesh m0 = {0};
        mk_tet_labels m = {0};
        mk_vrd v;
        mk_vrd_region rp[3] = {iso(D0, 0), iso(q.d2, q.s2), iso(q.d1, q.s1)};
        double pout[3] = {0, q.p, 0}, perm[9] = {0};
        perm[1 * 3 + 2] = perm[2 * 3 + 1] = q.pi;
        /* the outer sphere stuffed, the core cut out of it; region 0 is unused */
        const double one = 1, core = ab[0] / ab[1];
        int rc = mk_tet_stuff_bounded(&m0, sphere_f, &one, mk_v3_make(-1.5, -1.5, -1.5), mk_v3_make(1.5, 1.5, 1.5), 1 / div[k]);
        rc = rc ? rc : mk_tet_labels_from_mesh(&m, &m0, 1, 1);
        rc = rc ? rc : mk_tet_cleave(&m, 1, 2, 1, in_ball, &core, 0.2, 2, NULL) < 1;
        for (long i = 0; !rc && i < 3L * m.nv; i++) m.x[i] *= R0;
        mk_tet_mesh_free(&m0);
        if (rc || mk_vrd_init(&v, m.nv, m.x, m.nt, m.t, m.reg, 3, rp, pout, perm, NULL)) { ok = 0; mk_tet_labels_free(&m); continue; }
        level L = solve_level(&v, m.x, NULL, NULL);
        ok &= !L.rc && v.npair == membrane && (v.n > v.nv) == membrane;
        vm[k] = L.mean, vl[k] = L.lam;
        bal = fmax(bal, fabs(L.flux / L.src - 1));
        if (membrane && k == 0) { /* the core's uptake all crosses the membrane; the jump across it */
            double *u = fill(v.n, U0);
            mk_vrd_steady(&v, U0, u, 1e-13, 50, NULL);
            double core = 0;
            for (int i = 0; i < v.n; i++) core += v.lump[2 * (size_t)v.n + i] * q.s1;
            pf = mk_vrd_pair_flux(&v, u, 0) / -core - 1; /* from the shell into the consuming core */
            const double want = q.s1 * q.a / (3 * q.pi);
            for (int e2 = 0; e2 < v.nmem; e2++) {
                const int i = v.mem[3 * e2], j = v.mem[3 * e2 + 1];
                const int in = v.lump[2 * (size_t)v.n + i] > 0 ? i : j, out = in == i ? j : i;
                jump = fmax(jump, fabs((u[in] - u[out]) / want - 1));
            }
            free(u);
        }
        mk_vrd_free(&v); mk_tet_labels_free(&m);
    }
    mk_conv_out cm = {0}, cl = {0};
    const int rm = conv(h, vm, &cm), rl = conv(h, vl, &cl);
    const char *name = membrane ? "nested spheres, inner membrane" : "nested spheres, continuous";
    CHECK(ok, "%s: three labelled meshes built and solved", name);
    CHECK(fabs((vm[0] - mean) / (mean - U0)) < 1e-2 && rm == 0 && cm.order > 1.2 && fabs((cm.extrapolated - mean) / (mean - U0)) < 2e-3,
          "%s, steady mean against the closed form: error %.2e, order %.2f, limit off by %.2e, band %.2e", name,
          (vm[0] - mean) / (mean - U0), cm.order, (cm.extrapolated - mean) / (mean - U0), cm.gci_abs / fabs(mean - U0));
    CHECK(fabs(vl[0] / lam - 1) < 1e-2 && rl == 0 && cl.order > 1.2 && fabs(cl.extrapolated / lam - 1) < 2e-3,
          "%s, slowest rate against the composite-sphere equation: error %.2e, order %.2f, limit off by %.2e, band %.2e", name,
          vl[0] / lam - 1, cl.order, cl.extrapolated / lam - 1, cl.gci_abs / lam);
    CHECK(bal < 1e-11, "%s, mass balance %.2e", name, bal);
    if (membrane)
        CHECK(fabs(pf) < 1e-10 && jump < 0.1, "membrane carries the core's uptake (%.2e off); jump within %.1f%% of s a/(3 P)", pf, 100 * jump);
}

static void ellipsoid(void)
{
    const double ax[3] = {1, 0.7, 0.4}, P = 4e-4;
    const double div[3] = {16, 11.313708498984761, 8};
    double h[3], vm[3], vl[3], bal = 0;
    int ok = 1;
    for (int k = 0; k < 3; k++) {
        h[k] = R0 / div[k];
        mk_tet_mesh m = {0};
        mk_vrd v;
        const mk_vrd_region rp = iso(D0, -2.0);
        if (mesh_field(&m, ell_f, ax, 1, 1 / div[k]) || mk_vrd_init(&v, m.nv, m.x, m.nt, m.t, NULL, 1, &rp, &P, NULL, NULL)) {
            ok = 0; mk_tet_mesh_free(&m); continue;
        }
        level L = solve_level(&v, m.x, NULL, NULL);
        ok &= !L.rc;
        vm[k] = L.mean, vl[k] = L.lam, bal = fmax(bal, fabs(L.flux / L.src - 1));
        mk_vrd_free(&v); mk_tet_mesh_free(&m);
    }
    mk_conv_out cm = {0}, cl = {0};
    const int rm = conv(h, vm, &cm), rl = conv(h, vl, &cl);
    CHECK(ok && rm == 0 && rl == 0 && cm.order > 1.4 && cm.order < 2.8 && cl.order > 1.4 && cl.order < 2.8 && bal < 1e-11,
          "ellipsoid 1 : 0.7 : 0.4, end to end: mean order %.2f band %.2e, rate order %.2f band %.2e, balance %.1e",
          cm.order, cm.gci_abs / fabs(vm[0] - U0), cl.order, cl.gci_abs / vl[0], bal);
}

/* well mixed, closed, cap 1: s0 0.02, vmax 2, km 1; the explicit uptake's SBDF2 limit (4/3) km / vmax = 0.667 */
static double mm_offset(double h)
{
    const double x[12] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
    const int t[4] = {0, 1, 2, 3};
    const mk_vrd_region rg = {.cap = 1, .d = {1, 0, 0, 1, 0, 1}, .s0 = 0.02, .vmax = 2, .km = 1};
    const double us = 0.02 / (2 - 0.02);
    double u[4] = {1.5 * us, 1.5 * us, 1.5 * us, 1.5 * us}, off = INFINITY;
    mk_vrd v;
    if (!mk_vrd_init(&v, 4, x, 1, t, NULL, 1, &rg, NULL, NULL, NULL) && !mk_vrd_run(&v, NULL, NULL, 0, 0, h, 300, u, NULL, NULL))
        off = fabs(mk_vrd_mean(&v, u, -1) - us) / (0.5 * us);
    mk_vrd_free(&v);
    return off;
}
static void mm_step_limit(void)
{
    const double a = mm_offset(0.6), b = mm_offset(0.75);
    CHECK(a < 1e-9 && b > 0.5, "Michaelis-Menten step: settles at 0.9 of (4/3) km/vmax (%.1e), not at 1.12 of it (%.2f)", a, b);
}

static void refusals(void)
{
    double x[15] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1};
    int t[12] = {0, 1, 2, 3, 1, 2, 3, 4, 0, 1, 2, 3}, t2[8] = {0, 1, 2, 3, 1, 2, 3, 4};
    const mk_vrd_region good = iso(1, -1);
    mk_vrd_region bad = good;
    mk_vrd v;
    int b = 0, ok;
    double p = 1;
    ok = !mk_vrd_init(&v, 5, x, 2, t2, NULL, 1, &good, &p, NULL, &b) && v.n == 5 && b == -1;
    mk_vrd_free(&v);
    CHECK(ok, "two tetrahedra accepted");
    bad.d[0] = -1, bad.d[3] = -1, bad.d[5] = -1;
    CHECK(mk_vrd_init(&v, 5, x, 2, t2, NULL, 1, &bad, &p, NULL, &b) == -1 && b == -2 && !v.a.rowptr, "negative diffusivity refused");
    bad = good, bad.d[1] = 2;
    CHECK(mk_vrd_init(&v, 5, x, 2, t2, NULL, 1, &bad, &p, NULL, &b) == -1 && b == -2, "indefinite tensor refused");
    bad = good, bad.cap = 0;
    CHECK(mk_vrd_init(&v, 5, x, 2, t2, NULL, 1, &bad, &p, NULL, &b) == -1 && b == -2, "zero capacity refused");
    bad = good, bad.k1 = -1;
    CHECK(mk_vrd_init(&v, 5, x, 2, t2, NULL, 1, &bad, &p, NULL, &b) == -1 && b == -2, "negative first-order rate refused");
    mk_vrd_region two[2] = {good, good};
    const unsigned char reg[2] = {0, 1};
    double asym[4] = {0, 1, 2, 0}, same[4] = {0, INFINITY, INFINITY, 0}, mixed[4] = {0, 1, 1, 0};
    CHECK(mk_vrd_init(&v, 5, x, 2, t2, reg, 2, two, NULL, asym, &b) == -1 && b == -2, "asymmetric membrane permeability refused");
    ok = !mk_vrd_init(&v, 5, x, 2, t2, reg, 2, two, NULL, same, &b) && v.n == 5 && v.npair == 0;
    mk_vrd_free(&v);
    ok &= !mk_vrd_init(&v, 5, x, 2, t2, reg, 2, two, NULL, mixed, &b) && v.n == 8 && v.npair == 1 && v.nmem == 3;
    mk_vrd_free(&v);
    CHECK(ok, "a shared face: continuous keeps 5 unknowns, a membrane adds 3 copies");
    CHECK(mk_vrd_init(&v, 5, x, 3, t, NULL, 1, &good, &p, NULL, &b) == -1 && b == 2, "a face of three tetrahedra refused");
    CHECK(mk_vrd_init(&v, 5, x, 1, t, NULL, 1, &good, &p, NULL, &b) == -1 && b == -3, "an unused vertex refused");
    int neg[4] = {0, 2, 1, 3};
    CHECK(mk_vrd_init(&v, 4, x, 1, neg, NULL, 1, &good, &p, NULL, &b) == -1 && b == 0, "a negative tetrahedron refused");
}

static double nan_after(double t, void *c) { (void)c; return t < 0.045 ? 1 : NAN; }
static void run_and_steady_edges(void)
{
    const double x[12] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
    const int t[4] = {0, 1, 2, 3};
    mk_vrd_region rg = iso(1, 0);
    double p = 1, u[4] = {0}, u5[4] = {0}, mean[11];
    mk_vrd v;
    int ok = !mk_vrd_init(&v, 4, x, 1, t, NULL, 1, &rg, &p, NULL, NULL);
    for (int k = 0; k < 11; k++) mean[k] = -1;
    ok = ok && mk_vrd_run(&v, nan_after, NULL, 0, 0, 0.01, 10, u, mean, NULL) == -1 &&
         mk_vrd_run(&v, nan_after, NULL, 0, 0, 0.01, 5, u5, NULL, NULL) == 0 && !memcmp(u, u5, sizeof u) && mean[5] != -1 &&
         mean[6] == -1;
    mk_vrd_free(&v);
    CHECK(ok, "a NaN outside value from the callback refuses the step; u holds the last accepted state");
    rg.k1 = 1;
    double w[4] = {1, 1, 1, 1};
    int it = -1;
    ok = !mk_vrd_init(&v, 4, x, 1, t, NULL, 1, &rg, &p, NULL, NULL) && mk_vrd_steady(&v, 0, w, 1e-12, 20, &it) == 0 &&
         w[0] == 0 && w[1] == 0 && w[2] == 0 && w[3] == 0;
    mk_vrd_free(&v);
    CHECK(ok, "no source and outside value 0: steady state 0, status 0 (%d steps)", it);
    /* weak exchange, small production, Michaelis-Menten uptake, guess 0: the full Newton step cycles across u = 0 */
    rg = (mk_vrd_region){.cap = 1, .d = {1, 0, 0, 1, 0, 1}, .s0 = 0.1, .vmax = 2.6, .km = 0.34};
    p = 0.002;
    double y[4] = {0}, lo = 0, hi = 10;
    const double vol = 1.0 / 6, area = 1.5 + sqrt(3) / 2;
    for (int k = 0; k < 200; k++) {
        const double m = (lo + hi) / 2;
        if (0.1 * vol - 2.6 * vol * m / (0.34 + m) - 0.002 * area * m > 0) lo = m; else hi = m;
    }
    ok = !mk_vrd_init(&v, 4, x, 1, t, NULL, 1, &rg, &p, NULL, NULL) && mk_vrd_steady(&v, 0, y, 1e-12, 60, &it) == 0;
    double e = 0;
    for (int k = 0; ok && k < 4; k++) e = fmax(e, fabs(y[k] - lo));
    mk_vrd_free(&v);
    CHECK(ok && e < 0.05 * lo, "weak exchange and Michaelis-Menten from guess 0: Newton converges (%d steps, %.2e off the well-mixed balance %.5f)", it, e / lo, lo);
    /* two regions alternating 0 1 0 1 around an edge (an octahedron's four tetrahedra), a membrane between them */
    const double xo[18] = {0, 0, -1, 0, 0, 1, 1, 0, 0, 0, 1, 0, -1, 0, 0, 0, -1, 0};
    int to[16];
    for (int k = 0; k < 4; k++) to[4 * k] = 0, to[4 * k + 1] = 1, to[4 * k + 2] = 2 + k, to[4 * k + 3] = 2 + (k + 1) % 4;
    const unsigned char reg[4] = {0, 1, 0, 1};
    const mk_vrd_region two[2] = {iso(1, 0), iso(1, 0)};
    const double perm[4] = {0, 1, 1, 0};
    int b = 0;
    ok = !mk_vrd_init(&v, 6, xo, 4, to, reg, 2, two, NULL, perm, &b) && v.npair == 1 && v.n == 12;
    double sw = 0;
    for (int k = 0; ok && k < v.nmem; k++) sw += v.memw[k];
    if (ok) mk_vrd_free(&v);
    CHECK(ok && fabs(sw - 4) < 1e-14, "a membrane around an edge shared 0 1 0 1: accepted, perm times its area %.15g (4)", sw);
}

static unsigned long long fnv(unsigned long long h, const void *p, size_t n)
{
    const unsigned char *c = p;
    for (size_t i = 0; i < n; i++) h = (h ^ c[i]) * 1099511628211ULL;
    return h;
}
static unsigned long long run_bits(void)
{
    const double one = 1, P = 4e-4;
    mk_tet_mesh m = {0};
    mk_vrd v;
    mk_vrd_region rp = iso(D0, -2.0);
    rp.vmax = 3, rp.km = 0.05;
    unsigned long long x = 14695981039346656037ULL;
    if (mesh_field(&m, sphere_f, &one, 1, 1.0 / 12) || mk_vrd_init(&v, m.nv, m.x, m.nt, m.t, NULL, 1, &rp, &P, NULL, NULL)) return 0;
    double *u = fill(v.n, U0), lam[2], mean[21];
    mk_vrd_steady(&v, U0, u, 1e-13, 50, NULL);
    mk_vrd_modes(&v, u, 2, lam, NULL, 1e-10, NULL, NULL);
    x = fnv(x, u, (size_t)v.n * sizeof *u);
    x = fnv(x, lam, sizeof lam);
    mk_vrd_run(&v, NULL, NULL, U0, 0, 1e-4, 20, u, mean, NULL);
    x = fnv(x, mean, sizeof mean);
    free(u);
    mk_vrd_free(&v); mk_tet_mesh_free(&m);
    return x;
}

int main(void)
{
    sphere();
    shifts_and_run();
    ramp_check();
    michaelis();
    mm_step_limit();
    cylinder();
    cube();
    nested(0);
    nested(1);
    ellipsoid();
    refusals();
    run_and_steady_edges();
#ifdef _OPENMP
    unsigned long long b[3];
    const int th[3] = {1, 2, 4};
    for (int i = 0; i < 3; i++) { omp_set_num_threads(th[i]); b[i] = run_bits(); }
    CHECK(b[0] && b[0] == b[1] && b[0] == b[2], "steady state, two rates and a run: the same bytes at 1, 2 and 4 threads");
    printf("BITS vrd %016llx\n", b[0]);
#else
    printf("BITS vrd %016llx\n", run_bits());
#endif
    return wrong;
}
