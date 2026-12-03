/* magnetoquasistatics of thin wires: the elliptic integrals against Gamma(1/4) and Legendre's relation; a polygon's
   Biot-Savart field and Neumann mutual inductance (Richardson over two polygon sizes) against the ring's closed forms
   (on the axis, off it, Maxwell's coaxial rings); the segment field against a long wire and against direct quadrature;
   the dipole against a small ring; the parallel-filament closed form against the general Neumann integral; a wire
   ring's inductance from partial inductances against mu0 R (ln(8R/r) - 2); the mesh solver against the two-circuit
   formula with and without a conducting plane; the layered ground against images and its own recursion identities. */
#include "../include/mk_mqs.h"
#include <limits.h>
#include <stdlib.h>
#include "t.h"

static double rel(double a, double b) { return fabs(a - b) / fmax(fabs(b), 1e-300); }

static void ellip(void)
{
    double K, E;
    int st = mk_ellipke(0.0, &K, &E);
    CHECK(!st && rel(K, T_PI / 2) < 1e-15 && rel(E, T_PI / 2) < 1e-15, "K(0), E(0) = pi/2: %.17g %.17g", K, E);
    st = mk_ellipke(0.5, &K, &E);
    double k5 = tgamma(0.25) * tgamma(0.25) / (4.0 * sqrt(T_PI)); /* K(1/2) = Gamma(1/4)^2 / (4 sqrt(pi)) */
    double e5 = (K * K + T_PI / 2) / (2.0 * K);                   /* Legendre's relation at m = 1/2: 2 E K - K^2 = pi/2 */
    CHECK(!st && rel(K, k5) < 2e-15, "K(1/2) against Gamma(1/4)^2/(4 sqrt pi): %.17g, relative %.3g", K, rel(K, k5));
    CHECK(!st && rel(E, (k5 * k5 + T_PI / 2) / (2 * k5)) < 4e-15, "E(1/2) against Legendre with that K: %.17g, relative %.3g", E, rel(E, e5));
    /* both against the trapezoid rule over a whole period, which converges geometrically for these smooth periodic integrands */
    double wk = 0, we = 0;
    for (int c = 0; c < 4; c++) {
        double m = (double[]){0.2, 0.5, 0.8, -1.5}[c], tk = 0, te = 0;
        int n = 400;
        for (int i = 0; i < n; i++) {
            double sn = sin(2 * T_PI * i / n), q = 1 - m * sn * sn;
            tk += 1 / sqrt(q), te += sqrt(q);
        }
        tk *= T_PI / (2 * n), te *= T_PI / (2 * n); /* (1/4) int_0^{2 pi} */
        mk_ellipke(m, &K, &E);
        wk = fmax(wk, rel(K, tk)), we = fmax(we, rel(E, te));
    }
    CHECK(wk < 4e-15 && we < 4e-15, "K and E at m 0.2, 0.5, 0.8, -1.5 against a 400-point periodic trapezoid: worst %.3g %.3g", wk, we);
    const double ms[] = {-3.0, 0.1, 0.3, 0.7, 0.9, 0.999, 1 - 1e-9};
    for (size_t i = 0; i < sizeof ms / sizeof ms[0]; i++) {
        double K1, E1, K2, E2;
        int s1 = mk_ellipke(ms[i], &K1, &E1), s2 = mk_ellipke(1.0 - ms[i], &K2, &E2);
        if (ms[i] < 0) { /* 1 - m > 1 is refused: the imaginary-modulus transformation instead, DLMF 19.7.5 */
            double mm = -ms[i] / (1.0 - ms[i]), Kt, Et;
            int s3 = mk_ellipke(mm, &Kt, &Et);
            double kk = Kt / sqrt(1.0 - ms[i]), ee = Et * sqrt(1.0 - ms[i]);
            CHECK(!s1 && s2 == -1 && !s3 && rel(K1, kk) < 1e-14 && rel(E1, ee) < 1e-14,
                  "m = %g: K, E against the imaginary-modulus transformation, relative %.3g %.3g", ms[i], rel(K1, kk), rel(E1, ee));
            continue;
        }
        double leg = E1 * K2 + E2 * K1 - K1 * K2;
        CHECK(!s1 && !s2 && rel(leg, T_PI / 2) < 2e-14, "Legendre's relation at m = %.10g: %.17g, relative %.3g", ms[i], leg, rel(leg, T_PI / 2));
    }
    CHECK(mk_ellipke(1.0, &K, &E) == -1 && isnan(K) && mk_ellipke(NAN, &K, &E) == -1, "m = 1 and NaN refused");
}

/* a regular n-gon of radius a in the plane z = zc, counterclockwise from +z */
static void ngon(int n, double a, double zc, double (*p)[3])
{
    for (int i = 0; i <= n; i++) p[i][0] = a * cos(2 * T_PI * i / n), p[i][1] = a * sin(2 * T_PI * i / n), p[i][2] = zc;
}

static void ngon_b(int n, double a, const double q[3], double B[3])
{
    double (*p)[3] = malloc(sizeof(double[3]) * (size_t)(n + 1));
    ngon(n, a, 0, p);
    B[0] = B[1] = B[2] = 0;
    for (int i = 0; i < n; i++) mk_mqs_seg_b(p[i], p[i + 1], 1.0, q, B);
    free(p);
}

static double ngon_m(int n, double a, double b, double d)
{
    double (*p)[3] = malloc(sizeof(double[3]) * (size_t)(n + 1)), (*q)[3] = malloc(sizeof(double[3]) * (size_t)(n + 1)), m = 0;
    ngon(n, a, 0, p), ngon(n, b, d, q);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) m += mk_mqs_seg_mutual(p[i], p[i + 1], q[j], q[j + 1]);
    free(p), free(q);
    return m;
}

static void ring(void)
{
    double a = 0.3, br, bz;
    for (int k = 0; k < 3; k++) {
        double z = (double[]){0.0, 0.17, -0.9}[k], ref = MK_MQS_MU0 * a * a / (2.0 * pow(a * a + z * z, 1.5));
        int st = mk_mqs_ring_b(a, 1.0, 0.0, z, &br, &bz);
        CHECK(!st && rel(bz, ref) < 1e-14 && br == 0, "ring on its axis at z %.2f against mu0 a^2/(2 (a^2+z^2)^1.5): relative %.3g", z, rel(bz, ref));
        /* the polygon: inscribed n-gons' error goes as 1/n^2, so (4 B(2n) - B(n)) / 3 */
        double q[3] = {0, 0, z}, b1[3], b2[3];
        ngon_b(256, a, q, b1), ngon_b(512, a, q, b2);
        double rich = (4 * b2[2] - b1[2]) / 3;
        CHECK(rel(rich, ref) < 1e-9, "polygon Biot-Savart on the axis at z %.2f, Richardson 256/512 against the closed form: relative %.3g (512-gon alone %.3g)",
              z, rel(rich, ref), rel(b2[2], ref));
    }
    double rho = 0.21, z = 0.09, q[3] = {rho, 0, z}, b1[3], b2[3];
    int st = mk_mqs_ring_b(a, 1.0, rho, z, &br, &bz);
    ngon_b(256, a, q, b1), ngon_b(512, a, q, b2);
    double rr = (4 * b2[0] - b1[0]) / 3, rz = (4 * b2[2] - b1[2]) / 3;
    CHECK(!st && rel(br, rr) < 1e-8 && rel(bz, rz) < 1e-8, "ring off its axis (rho 0.7a, z 0.3a): elliptic closed form against the polygon, relative %.3g %.3g", rel(br, rr), rel(bz, rz));
    rho = 1e-8, st = mk_mqs_ring_b(a, 1.0, rho, z, &br, &bz);
    double brs = 3 * MK_MQS_MU0 * a * a * z * rho / (4 * pow(a * a + z * z, 2.5));
    CHECK(!st && rel(br, brs) < 1e-6, "ring near its axis: B_rho %.6g against its first term %.6g", br, brs);
    double near = 0;
    for (int i = 0; i < 20; i++) { /* from 1e-6 a to 2e-5 a, where the first term is good to 1e-9 */
        rho = a * 1e-6 * (1 + i), st |= mk_mqs_ring_b(a, 1.0, rho, z, &br, &bz);
        near = fmax(near, rel(br, 3 * MK_MQS_MU0 * a * a * z * rho / (4 * pow(a * a + z * z, 2.5))));
    }
    CHECK(!st && near < 1e-8, "ring at 1e-6 to 2e-5 radii off its axis: B_rho against its first term, worst relative %.3g", near);
    CHECK(mk_mqs_ring_b(a, 1.0, a, 0.0, &br, &bz) == -1 && isnan(bz), "a point on the wire is refused");
    /* Maxwell's coaxial rings against the polygons' Neumann sum */
    double cases[][3] = {{0.3, 0.2, 0.15}, {0.3, 0.3, 0.02}, {0.3, 0.05, 0.4}};
    for (int c = 0; c < 3; c++) {
        double mx = mk_mqs_coax_mutual(cases[c][0], cases[c][1], cases[c][2]);
        double m1 = ngon_m(128, cases[c][0], cases[c][1], cases[c][2]), m2 = ngon_m(256, cases[c][0], cases[c][1], cases[c][2]);
        double rich = (4 * m2 - m1) / 3;
        CHECK(rel(rich, mx) < 2e-7, "coaxial rings a %.2f b %.2f d %.2f: Maxwell %.12g H, Neumann polygons 128/256 Richardson %.12g, relative %.3g",
              cases[c][0], cases[c][1], cases[c][2], mx, rich, rel(rich, mx));
    }
}

typedef struct { const double *a, *u, *p; double len; int comp; } bsctx;
static double bsf(double s, void *v)
{
    const bsctx *c = v;
    double r[3] = {c->p[0] - c->a[0] - s * c->u[0], c->p[1] - c->a[1] - s * c->u[1], c->p[2] - c->a[2] - s * c->u[2]};
    double d = sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]), x[3] = {c->u[1] * r[2] - c->u[2] * r[1], c->u[2] * r[0] - c->u[0] * r[2], c->u[0] * r[1] - c->u[1] * r[0]};
    return MK_MQS_MU0 / (4 * T_PI) * x[c->comp] / (d * d * d);
}

static void segment(void)
{
    double a[3] = {0, -5000, 0}, b[3] = {0, 5000, 0}, p[3] = {0.5, 0.3, 0}, B[3] = {0, 0, 0};
    int st = mk_mqs_seg_b(a, b, 2.0, p, B);
    double ref = MK_MQS_MU0 * 2.0 / (2 * T_PI * 0.5); /* +y current, point at +x: B along -z */
    CHECK(!st && rel(-B[2], ref) < 1e-8 && fabs(B[0]) + fabs(B[1]) < 1e-20, "10 km segment against mu0 I/(2 pi d): B_z %.12g, relative %.3g", B[2], rel(-B[2], ref));
    double a2[3] = {0.1, -0.2, 0.05}, b2[3] = {-0.3, 0.4, 0.25}, q[3] = {0.2, 0.1, -0.15}, B2[3] = {0, 0, 0}, u[3], len = 0;
    for (int i = 0; i < 3; i++) u[i] = b2[i] - a2[i], len += u[i] * u[i];
    len = sqrt(len);
    for (int i = 0; i < 3; i++) u[i] /= len;
    st = mk_mqs_seg_b(a2, b2, 1.0, q, B2);
    double worst = 0;
    for (int k = 0; k < 3; k++) {
        bsctx c = {a2, u, q, len, k};
        double err; int s2;
        double v = mk_quad_adapt(bsf, &c, 0, len, 0, 1e-13, 200, &err, &s2);
        worst = fmax(worst, fabs(v - B2[k]) / sqrt(B2[0] * B2[0] + B2[1] * B2[1] + B2[2] * B2[2]));
    }
    CHECK(!st && worst < 1e-12, "oblique segment's closed form against Biot-Savart by quadrature: worst %.3g of |B|", worst);
    double on[3] = {0, 0.5, 0}, off[3] = {0, 6000, 0}, B3[3] = {0, 0, 0};
    CHECK(mk_mqs_seg_b(a, b, 1.0, on, B3) == 1 && mk_mqs_seg_b(a, b, 1.0, off, B3) == 0 && B3[0] == 0 && B3[2] == 0, "on the segment: 1, nothing added; on its line beyond: 0, nothing");
    /* a 10 mm square loop, 5 mm past a corner on one side's own line: that side's field is 0 up to the coordinates'
       rounding, and the loop's is the same wherever it stands (moved: the ends round by 4e-16 m) */
    double moved = 0;
    for (int k = 0; k < 256; k++) {
        double cs = cos(2 * T_PI * (k + 0.5) / 256), sn = sin(2 * T_PI * (k + 0.5) / 256), bz2[2];
        for (int w = 0; w < 2; w++) {
            const double at[3] = {w ? 3.1 : 0, w ? 2.3 : 0, w ? 1.2 : 0}, lx[6] = {-5e-3, 5e-3, 5e-3, -5e-3, -5e-3, 1e-2}, ly[6] = {-5e-3, -5e-3, 5e-3, 5e-3, -5e-3, -5e-3};
            double v[6][3], Bl[3] = {0, 0, 0};
            for (int i = 0; i < 6; i++) v[i][0] = at[0] + cs * lx[i] - sn * ly[i], v[i][1] = at[1] + sn * lx[i] + cs * ly[i], v[i][2] = at[2];
            for (int i = 0; i < 4; i++) mk_mqs_seg_b(v[i], v[i + 1], 1.0, v[5], Bl);
            bz2[w] = Bl[2];
        }
        moved = fmax(moved, rel(bz2[1], bz2[0]));
    }
    CHECK(moved < 1e-11, "a loop's field on the line of its own side, at the origin and at (3.1, 2.3, 1.2) m: worst relative difference %.3g", moved);
    /* the dipole: a small ring far away, and the exact axial form */
    double m[3] = {0, 0, T_PI * 0.01 * 0.01}, r0[3] = {0, 0, 0}, pz[3] = {0.3, 0.2, 0.4}, Bd[3] = {0, 0, 0}, br, bz;
    mk_mqs_dipole_b(m, r0, pz, Bd);
    double rho = hypot(pz[0], pz[1]);
    mk_mqs_ring_b(0.01, 1.0, rho, pz[2], &br, &bz);
    double brd = (Bd[0] * pz[0] + Bd[1] * pz[1]) / rho;
    CHECK(rel(Bd[2], bz) < 1e-3 && rel(brd, br) < 1e-3, "dipole against a ring of radius 1/54 of the distance: relative %.3g %.3g (order (a/r)^2 = 3.4e-4)", rel(Bd[2], bz), rel(brd, br));
    double pa[3] = {0, 0, 0.7}, Ba[3] = {0, 0, 0};
    mk_mqs_dipole_b(m, r0, pa, Ba);
    double axial = MK_MQS_MU0 * m[2] / (2 * T_PI * 0.343);
    CHECK(rel(Ba[2], axial) < 1e-15, "dipole on its axis: mu0 m / (2 pi r^3), relative %.3g", rel(Ba[2], axial));
}

static void mutual(void)
{
    const double ld[][2] = {{0.15, 0.006}, {0.15, 0.15}, {10.0, 0.3}, {0.05, 2.0}};
    for (int i = 0; i < 4; i++) {
        double l = ld[i][0], d = ld[i][1], a0[3] = {0, 0, 0}, a1[3] = {l, 0, 0}, b0[3] = {0, d, 0}, b1[3] = {l, d, 0};
        double num = mk_mqs_seg_mutual(a0, a1, b0, b1), cf = mk_mqs_par_mutual(l, d), anti = mk_mqs_seg_mutual(a0, a1, b1, b0);
        CHECK(rel(num, cf) < 1e-9 && rel(-anti, cf) < 1e-9, "parallel filaments l %.3g d %.3g: Neumann %.12g against closed form %.12g H, relative %.3g; reversed %.3g",
              l, d, num, cf, rel(num, cf), rel(-anti, cf));
    }
    double a0[3] = {0, 0, 0}, a1[3] = {1, 0, 0}, b0[3] = {1, 0, 0}, b1[3] = {1, 1, 0}, c1[3] = {2, 0, 0};
    double perp = mk_mqs_seg_mutual(a0, a1, b0, b1), col = mk_mqs_seg_mutual(a0, a1, b0, c1);
    double colref = MK_MQS_MU0 / (4 * T_PI) * 2 * log(2.0); /* int_0^1 int_1^2 ds dt / (t - s) = 2 ln 2 */
    CHECK(perp == 0 && rel(col, colref) < 1e-9, "perpendicular: 0; collinear touching unit segments: %.12g against mu0/(4 pi) 2 ln 2, relative %.3g", col, rel(col, colref));
    /* a wire ring from partial inductances against mu0 R (ln(8R/r) - 2) (surface current); expected error well under 1 % */
    int n = 200;
    double R = 0.3, r = 0.001, (*p)[3] = malloc(sizeof(double[3]) * (size_t)(n + 1)), L = 0;
    ngon(n, R, 0, p);
    double side = 2 * R * sin(T_PI / n);
    double Lfil = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            L += mk_mqs_wire_mutual(p[i], p[i + 1], r, p[j], p[j + 1], r);
            Lfil += i == j ? mk_mqs_par_mutual(side, r) : mk_mqs_seg_mutual(p[i], p[i + 1], p[j], p[j + 1]);
        }
    double Lref = MK_MQS_MU0 * R * (log(8 * R / r) - 2);
    CHECK(rel(L, Lref) < 1e-3, "ring of wire R 0.3 m r 1 mm, 200 thin-wire segments: %.8g H against mu0 R (ln(8R/r) - 2) %.8g H, relative %.3g (plain filaments between segments: %.3g)",
          L, Lref, rel(L, Lref), rel(Lfil, Lref));
    free(p);
    double w0[3] = {0, 0, 0}, w1[3] = {0.2, 0, 0}, w2[3] = {0.4, 0, 0}, rw = 0.006;
    double whole = mk_mqs_par_mutual(0.4, rw), half = mk_mqs_par_mutual(0.2, rw), cross = mk_mqs_wire_mutual(w0, w1, rw, w1, w2, rw);
    double selfw = mk_mqs_wire_mutual(w0, w1, rw, w0, w1, rw);
    CHECK(rel(2 * half + 2 * cross, whole) < 1e-9 && rel(selfw, half) < 1e-9, "a 0.4 m wire of radius 6 mm from two touching halves: %.3g; a wire with itself against its self term: %.3g",
          rel(2 * half + 2 * cross, whole), rel(selfw, half));
}

/* int int ds dt / R over two segments from one point, p and q long, their ends c apart: homogeneous of degree 1 in the
   lengths, so (Euler) p times its derivative in p plus q times that in q, each a straight segment's potential */
static double corner(double p, double q, double cosine)
{
    double c = sqrt(p * p + q * q - 2 * p * q * cosine);
    return p * log((p + c + q) / (p + c - q)) + q * log((q + c + p) / (q + c - p));
}

/* close to a ring's wire, and segments that cross */
static void near_and_crossing(void)
{
    double worst = 0, wm = 0, side = 0;
    int st = 0;
    for (int e = 6; e <= 14; e++) { /* leading terms in d / a: (mu0 I / 2 pi d, mu0 I / 4 pi a (ln(8a/d) - 1)), mu0 a (ln(8a/d) - 2) */
        double a = 1, d = pow(10, -e), br, bz, lg = log(8 * a / d);
        st |= mk_mqs_ring_b(a, 1.0, a, d, &br, &bz);
        worst = fmax(worst, fmax(rel(br, MK_MQS_MU0 / (2 * T_PI * d)), rel(bz, MK_MQS_MU0 / (4 * T_PI * a) * (lg - 1))));
        wm = fmax(wm, rel(mk_mqs_coax_mutual(a, a, d), MK_MQS_MU0 * a * (lg - 2)));
    }
    CHECK(!st && worst < 1e-9 && wm < 1e-9, "1e-6 to 1e-14 radii from a ring's wire, and two equal rings as close: field and mutual against their first terms, relative %.3g %.3g", worst, wm);
    for (int k = 3; k < 40; k++) {
        double a = 1.0 / k, rho = a * (1 + 1e-12 * k), br, bz;
        st |= mk_mqs_ring_b(a, 1.0, rho, 0.0, &br, &bz);
        side = fmax(side, rel(bz, -MK_MQS_MU0 / (2 * T_PI * (rho - a))));
    }
    CHECK(!st && side < 5e-9, "outside a ring's wire in its plane, 3e-12 to 4e-11 radii away: B_z against -mu0 I/(2 pi d), relative %.3g", side);
    double cross = 0;
    for (int k = 1; k < 16; k++) { /* at k/16 of the length: quarters and halves are points of the quadrature rule */
        double f = k / 16.0, p[3] = {-f, -f, 0}, q[3] = {1 - f, 1 - f, 0}, u[3] = {-f, 0, 0}, v[3] = {1 - f, 0, 0}, s2 = sqrt(2), c = 1 / s2;
        double ref = MK_MQS_MU0 / (4 * T_PI) * c * (corner(f * s2, f, c) + corner((1 - f) * s2, 1 - f, c) + corner(f * s2, 1 - f, -c) + corner((1 - f) * s2, f, -c));
        double m = mk_mqs_seg_mutual(p, q, u, v);
        cross = isnan(m) ? (double)INFINITY : fmax(cross, rel(m, ref));
    }
    CHECK(cross < 1e-10, "two segments crossing at 45 degrees at 1/16 to 15/16 of their length against the closed form: relative %.3g", cross);
}

/* a ring as branches and one mesh */
static void ring_branches(int n, double a, double zc, double rad, double rpm, mk_mqs_branch *b)
{
    double (*p)[3] = malloc(sizeof(double[3]) * (size_t)(n + 1));
    ngon(n, a, zc, p);
    for (int i = 0; i < n; i++) memcpy(b[i].a, p[i], sizeof p[i]), memcpy(b[i].b, p[i + 1], sizeof p[i]), b[i].radius = rad, b[i].rpm = rpm;
    free(p);
}

static void mesh(void)
{
    enum { n = 48 };
    mk_mqs_branch ring1[n], src[n];
    int mstart[2] = {0, n}, mbr[n];
    double complex is[n], ib[n];
    for (int i = 0; i < n; i++) mbr[i] = i + 1, is[i] = 2.0 - 0.5 * (double complex)I;
    double w = 2 * T_PI * 3.58e6, zp = -0.08;
    ring_branches(n, 0.25, 0.10, 0.002, 2.0, ring1);
    ring_branches(n, 0.30, 0.00, 0.001, 0.0, src);
    for (int pl = 0; pl < 2; pl++) {
        const double *zplane = pl ? &zp : NULL;
        int st = mk_mqs_mesh_solve(n, ring1, 1, mstart, mbr, n, src, is, w, zplane, ib);
        /* the two-circuit formula from the same parts, the images written out here */
        double L = 0, M = 0, Rr = 0;
        for (int i = 0; i < n; i++) {
            double li = sqrt(pow(ring1[i].b[0] - ring1[i].a[0], 2) + pow(ring1[i].b[1] - ring1[i].a[1], 2));
            Rr += 2.0 * li;
            for (int j = 0; j < n; j++) {
                L += i == j ? mk_mqs_par_mutual(li, 0.002) : mk_mqs_wire_mutual(ring1[i].a, ring1[i].b, 0.002, ring1[j].a, ring1[j].b, 0.002);
                M += mk_mqs_wire_mutual(ring1[i].a, ring1[i].b, 0.002, src[j].a, src[j].b, 0.001);
                if (pl) {
                    double c0[3] = {ring1[j].a[0], ring1[j].a[1], 2 * zp - ring1[j].a[2]}, c1[3] = {ring1[j].b[0], ring1[j].b[1], 2 * zp - ring1[j].b[2]};
                    double d0[3] = {src[j].a[0], src[j].a[1], 2 * zp - src[j].a[2]}, d1[3] = {src[j].b[0], src[j].b[1], 2 * zp - src[j].b[2]};
                    L -= mk_mqs_wire_mutual(ring1[i].a, ring1[i].b, 0.002, c0, c1, 0.002);
                    M -= mk_mqs_wire_mutual(ring1[i].a, ring1[i].b, 0.002, d0, d1, 0.001);
                }
            }
        }
        double complex i2 = -(double complex)I * w * M * is[0] / (Rr + (double complex)I * w * L);
        double worst = 0;
        for (int i = 0; i < n; i++) worst = fmax(worst, cabs(ib[i] - i2) / cabs(i2));
        CHECK(!st && worst < 1e-10, "mesh solver, one ring driven by a coaxial ring%s, R/(omega L) %.2f: worst branch %.3g from -j w M I/(R + j w L)",
              pl ? " above a conducting plane" : "", Rr / (w * L), worst);
        /* the field of the solved currents against the branches summed by hand */
        double q[3] = {0.05, 0.02, 0.3}, br_[3] = {0, 0, 0}, bi_[3] = {0, 0, 0};
        double complex B[3] = {0, 0, 0};
        mk_mqs_net_b(n, ring1, ib, zplane, q, B);
        for (int i = 0; i < n; i++) {
            mk_mqs_seg_b(ring1[i].a, ring1[i].b, creal(ib[i]), q, br_), mk_mqs_seg_b(ring1[i].a, ring1[i].b, cimag(ib[i]), q, bi_);
            if (pl) {
                double c0[3] = {ring1[i].a[0], ring1[i].a[1], 2 * zp - ring1[i].a[2]}, c1[3] = {ring1[i].b[0], ring1[i].b[1], 2 * zp - ring1[i].b[2]};
                mk_mqs_seg_b(c0, c1, -creal(ib[i]), q, br_), mk_mqs_seg_b(c0, c1, -cimag(ib[i]), q, bi_);
            }
        }
        double e = 0, s = 0;
        for (int k = 0; k < 3; k++) e += cabs(B[k] - (br_[k] + (double complex)I * bi_[k])), s += cabs(B[k]);
        CHECK(e <= 1e-14 * s, "net field of complex branch currents%s: %.3g of |B|", pl ? " with images" : "", e / s);
    }
    const int from1[2] = {1, n}, empty[2] = {0, 0}, wrongbr[3] = {0, n + 1, INT_MIN};
    int refused = mk_mqs_mesh_solve(n, ring1, 1, from1, mbr, n, src, is, w, NULL, ib) == -1;
    refused += mk_mqs_mesh_solve(n, ring1, 1, empty, mbr, n, src, is, w, NULL, ib) == -1;
    for (int k = 0; k < 3; k++) {
        mbr[5] = wrongbr[k];
        refused += mk_mqs_mesh_solve(n, ring1, 1, mstart, mbr, n, src, is, w, NULL, ib) == -1;
    }
    CHECK(refused == 5, "refused: a mesh list not starting at 0, an empty mesh, a branch 0, past the last and INT_MIN (%d of 5)", refused);
    /* a loop with a hub and four spokes: its four triangles are independent; with one of them again reversed, the outer loop
       beside them, or a branch there and back, the system is singular */
    int solved = 0;
    refused = 0;
    for (int s = 0; s < 60; s++) {
        const double P[5][3] = {{0, 0, 0}, {0.1, 0, 0}, {0, 0.1 + 0.001 * s, 0}, {-0.1 - 0.002 * (s % 7), 0, 0}, {0, -0.1, 0}};
        mk_mqs_branch wh[8];
        for (int i = 0; i < 8; i++) {
            const double *from = i < 4 ? P[0] : P[i - 3], *to = i < 4 ? P[i + 1] : P[(i - 3) % 4 + 1];
            wh[i] = (mk_mqs_branch){{from[0], from[1], 0}, {to[0], to[1], 0}, 5e-4, 0.02};
        }
        const mk_mqs_branch wire = {{-1, 0.07, 0.05}, {1, 0.07, 0.05}, 0, 0};
        const double complex amp = 1;
        double complex cur[8];
        const int tri[] = {1, 5, -2, 2, 6, -3, 3, 7, -4, 4, 8, -1}, extra[3][4] = {{2, -5, -1, 0}, {5, 6, 7, 8}, {3, -3, 0, 0}}, len[] = {3, 4, 2}, from4[] = {0, 3, 6, 9, 12};
        solved += mk_mqs_mesh_solve(8, wh, 4, from4, tri, 1, &wire, &amp, 2e7, NULL, cur) == 0;
        for (int k = 0; k < 3; k++) {
            int list[16], from5[] = {0, 3, 6, 9, 12, 12 + len[k]};
            memcpy(list, tri, sizeof tri), memcpy(list + 12, extra[k], sizeof extra[k]);
            refused += mk_mqs_mesh_solve(8, wh, 5, from5, list, 1, &wire, &amp, 2e7, NULL, cur) == -1;
        }
    }
    CHECK(solved == 60 && refused == 180, "four triangles of a loop with a hub: %d of 60 solved; a dependent fifth mesh: %d of 180 refused", solved, refused);
}

static void ground(void)
{
    double w = 2 * T_PI * 3.58e6, h = 0.1, pts[][2] = {{0.0, 0.3}, {0.4, 0.3}, {-0.25, 0.05}};
    double c = MK_MQS_MU0 / (2 * T_PI);
    for (int k = 0; k < 3; k++) {
        double x = pts[k][0], z = pts[k][1];
        /* a very good conductor: the image -I at (0, -h) */
        mk_mqs_layer pec[1] = {{0, 1e12, 1}};
        double complex B[2];
        int st = mk_mqs_line_ground(h, x, z, w, 1, pec, 0, 0, 1e-10, B);
        double dz = z - h, r2 = x * x + dz * dz, zi = z + h, ri2 = x * x + zi * zi;
        double bx = c * (dz / r2 - zi / ri2), bz = c * (-x / r2 + x / ri2);
        double e = (cabs(B[0] - bx) + cabs(B[1] - bz)) / hypot(bx, bz);
        CHECK(!st && e < 1e-5, "line current over sigma 1e12 S/m (skin depth 0.27 um) at (%.2f, %.2f) against its image: %.3g of |B|", x, z, e);
        /* an insulating layer 0.05 m over a perfect conductor: image at (0, -h - 0.1) */
        mk_mqs_layer lay[2] = {{0.05, 0, 1}, {0, INFINITY, 1}};
        st = mk_mqs_line_ground(h, x, z, w, 2, lay, 0, 0, 1e-10, B);
        zi = z + h + 0.1, ri2 = x * x + zi * zi;
        bx = c * (dz / r2 - zi / ri2), bz = c * (-x / r2 + x / ri2);
        e = (cabs(B[0] - bx) + cabs(B[1] - bz)) / hypot(bx, bz);
        CHECK(!st && e < 1e-9, "insulating 5 cm over a perfect conductor at (%.2f, %.2f) against the image 10 cm deeper: %.3g of |B|", x, z, e);
        /* an empty ground: the free line */
        mk_mqs_layer air[1] = {{0, 0.0, 1}};
        st = mk_mqs_line_ground(h, x, z, w, 1, air, 0, 0, 1e-10, B);
        e = (cabs(B[0] - c * dz / r2) + cabs(B[1] + c * x / r2)) / (c / sqrt(r2));
        CHECK(!st && e < 1e-12, "line current over an insulating ground at (%.2f, %.2f): the free field within %.3g", x, z, e);
    }
    /* the recursion: a layer over a half-space of its own conductivity is that half-space; a thin layer is Maxwell's sheet */
    mk_mqs_layer one[1] = {{0, 1.0, 1}}, two[2] = {{0.1, 1.0, 1}, {0, 1.0, 1}}, mag[1] = {{0, 1.0, 100}};
    double worst = 0, wsheet = 0;
    for (int k = 0; k < 5; k++) {
        double lam = (double[]){0.01, 0.3, 3, 30, 300}[k];
        worst = fmax(worst, cabs(mk_mqs_layer_refl(lam, w, 1, one) - mk_mqs_layer_refl(lam, w, 2, two)));
        double g = 1e5 * 1e-7; /* thin against 1/lambda (lambda tau <= 3e-5) and the skin depth (u tau 1.7e-4) */
        mk_mqs_layer th[2] = {{1e-7, 1e5, 1}, {0, 0, 1}};
        double complex al = (double complex)I * w * MK_MQS_MU0 * g / (2 * lam), rs = -al / (1 + al);
        wsheet = fmax(wsheet, cabs(mk_mqs_layer_refl(lam, w, 2, th) - rs) / cabs(rs));
    }
    CHECK(worst < 1e-14, "layer of sigma 1 over half-space of sigma 1 against the half-space: %.3g", worst);
    CHECK(wsheet < 1e-4, "0.1 um layer of 1e5 S/m against Maxwell's thin sheet -a/(1+a), a = j w mu0 G/(2 lambda): relative %.3g", wsheet);
    double complex rm = mk_mqs_layer_refl(5.0, w, 1, mag), um = csqrt(25 + (double complex)I * w * MK_MQS_MU0 * 100);
    CHECK(cabs(rm - (5 - um / 100) / (5 + um / 100)) < 1e-15, "a permeable half-space: R = (lambda - u/mur)/(lambda + u/mur)");
    /* a sheet: none at all is the plain result; a very good one shields */
    mk_mqs_layer soil[2] = {{0.08, 0.0, 1}, {0, 0.02, 1}};
    double complex B0[2], B1[2], B2[2];
    int s0 = mk_mqs_line_ground(0.1, 0.2, 0.45, w, 2, soil, 0, 0, 1e-10, B0);
    int s1 = mk_mqs_line_ground(0.1, 0.2, 0.45, w, 2, soil, 1e-12, 0.12, 1e-10, B1);
    int s2 = mk_mqs_line_ground(0.1, 0.2, 0.45, w, 2, soil, 1e6, 0.12, 1e-10, B2);
    double e1 = (cabs(B1[0] - B0[0]) + cabs(B1[1] - B0[1])) / (cabs(B0[0]) + cabs(B0[1]));
    double e2 = (cabs(B2[0]) + cabs(B2[1])) / (cabs(B0[0]) + cabs(B0[1]));
    CHECK(!s0 && !s1 && e1 < 1e-9, "a sheet of 1e-12 S changes nothing: %.3g", e1);
    CHECK(!s2 && e2 < 1e-3, "a sheet of 1e6 S between source and observer shields: %.3g of the field passes", e2);
    CHECK(mk_mqs_line_ground(0.1, 0.2, 0.45, w, 2, soil, 1.0, 0.5, 1e-10, B2) == -1, "a sheet above the observer is refused");
    /* far to the side of a wire over a perfect conductor, where the image cancels most of the field: within tol of |B| */
    const mk_mqs_layer cond = {1, INFINITY, 1}, earth = {1, 0.01, 1};
    double far = 0;
    int sf = 0;
    for (int k = 0; k < 4; k++) {
        double x = (double[]){20, 75, 150, 400}[k], r1 = x * x + 0.25, r2 = x * x + 2.25, fx = c * (-0.5 / r1 - 1.5 / r2), fz = c * x * (r1 - r2) / (r1 * r2);
        for (int t = 3; t <= 7; t += 2) {
            double tol = pow(10, -t);
            sf |= mk_mqs_line_ground(1, x, 0.5, w, 1, &cond, 0, 0, tol, B0);
            far = fmax(far, hypot(cabs(B0[0] - fx), cabs(B0[1] - fz)) / hypot(fx, fz) / tol);
        }
    }
    CHECK(!sf && far < 1, "20 to 400 m beside a wire 1 m over a perfect conductor, against its image: worst error %.3g tol", far);
    sf = mk_mqs_line_ground(1, 150, 0.5, w, 1, &cond, 0, 0, 1e-9, B0);
    CHECK(!sf, "the same 150 m beside to tol 1e-9: status %d", sf);
    /* a wire 2 cm over soil at 10 kHz: the ground's part sits at 0.03 / m, far under 1 / (z + h). Reference: 20-point Gauss
       panels in long double, graded to lambda = 0 */
    const double complex rx = 9.7296425144461578e-07 - 2.6166592077343979e-09 * (double complex)I, rz = -1.2195091044712353e-06 + 2.1568580534569439e-11 * (double complex)I;
    double low = 0;
    sf = 0;
    for (int t = 3; t <= 12; t++) {
        sf |= mk_mqs_line_ground(0.02, 0.1, 0.1, 2 * T_PI * 1e4, 1, &earth, 0, 0, pow(10, -t), B0);
        low = fmax(low, hypot(cabs(B0[0] - rx), cabs(B0[1] - rz)) / hypot(cabs(rx), cabs(rz)) * pow(10, t));
    }
    CHECK(!sf && low < 1, "a wire 2 cm over soil at 10 kHz, tol 1e-3 to 1e-12: worst error %.3g tol", low);
    /* a sheet that lets 3e-5 of the field through: tol is of the field that is left */
    const mk_mqs_layer slab[2] = {{2.51519, 147747, 4.37477}, {0, 0, 1}};
    const double complex sx = -3.830712123841e-15 + 5.01120446302253e-12 * (double complex)I, sz = 2.165810705775e-15 + 3.35904026618529e-12 * (double complex)I;
    double left = 0;
    sf = 0;
    for (int t = 6; t <= 36; t++) {
        double tol = pow(10, -0.25 * t);
        sf |= mk_mqs_line_ground(3.28247, 8.53684, 7.09342, 3.94617e7, 2, slab, 12.34, 5.74219, tol, B0);
        left = fmax(left, hypot(cabs(B0[0] - sx), cabs(B0[1] - sz)) / hypot(cabs(sx), cabs(sz)) / tol);
    }
    CHECK(!sf && left < 1, "behind a sheet that shields to 3e-5, tol 0.03 to 1e-9: worst error %.3g tol", left);
    const mk_mqs_layer wrong_[][2] = {{{1, -1, 1}, {1, 1, 1}}, {{1, 1, -5}, {1, 1, 1}}, {{1, 1, 0}, {1, 1, 1}}, {{-0.1, 10, 1}, {1, 1, 1}}, {{1, NAN, 1}, {1, 1, 1}}, {{1, 1, 1}, {1, -1, 1}}};
    int refused = 0;
    for (int i = 0; i < 6; i++) refused += mk_mqs_line_ground(1, 1, 0.5, 1e5, 2, wrong_[i], 0, 0, 1e-6, B0) == -1;
    refused += mk_mqs_line_ground((double)INFINITY, 1, 0.5, 1e5, 1, &earth, 0, 0, 1e-6, B0) == -1;
    refused += mk_mqs_line_ground(1, 1, (double)INFINITY, 1e5, 1, &earth, 0, 0, 1e-6, B0) == -1;
    CHECK(refused == 8, "bad layers and infinite heights: %d of 8 refused", refused);
}

int main(void)
{
    ellip();
    ring();
    near_and_crossing();
    segment();
    mutual();
    mesh();
    ground();
    printf("%d wrong\n", wrong);
    return wrong;
}
