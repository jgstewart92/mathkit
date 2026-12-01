/* Exact TEM solutions, primary printed cases and a refined field solution. */
#include "../include/mk_tline.h"
#include "../include/mk_linalg.h"
#include "t.h"

static void near(const char *name, double got, double want, double tol)
{
    CHECK(fabs(got - want) <= tol, "%s: %.12g, reference %.12g +/- %.4g", name, got, want, tol);
}

/* Fourier inversion of the dielectric/air interface Green function, integrated
   over each constant charge panel. g=0 with sign=0 denotes a single strip.
   Charge in units of eps0 for one volt gives the modal per-strip capacitance. */
enum { MAXP = 48 };
static double primitive(double x, double height)
{
    if (x == 0.0) return 0.0;
    const double r = height / x;
    return x * log1p(r * r) + 2.0 * height * atan(x / height);
}

static double cap(int n, double u, double g, double er, int sign)
{
    double edge[MAXP + 1], a[MAXP * MAXP], density[MAXP];
    int piv[MAXP];
    const double p = (er - 1.0) / (er + 1.0);
    for (int j = 0; j <= n; ++j)
        edge[j] = 0.5 * (g + u * (1.0 - cos(T_PI * j / n)));
    for (int i = 0; i < n; ++i) {
        const double x = 0.5 * (edge[i] + edge[i + 1]);
        density[i] = 1.0;
        for (int j = 0; j < n; ++j) {
            double sum = 0.0, weight = 1.0;
            for (int k = 1; fabs(weight) > 2e-15; ++k) {
                const double y = 2.0 * k;
                const double direct = primitive(x - edge[j], y) - primitive(x - edge[j + 1], y);
                const double mirror = sign ? primitive(x + edge[j + 1], y) - primitive(x + edge[j], y) : 0.0;
                sum += weight * (direct + sign * mirror);
                weight *= -p;
            }
            a[i * n + j] = sum * (1.0 + p) / (2.0 * T_PI * (1.0 + er));
        }
    }
    if (mk_lu(a, n, piv) || mk_lu_solve(a, n, piv, density)) return (double)NAN;
    double total = 0.0;
    for (int j = 0; j < n; ++j) total += density[j] * (edge[j + 1] - edge[j]);
    return total;
}

static mk_tline_mode field(int n, double u, double g, double er, int sign)
{
    const double air = cap(n, u, g, 1.0, sign);
    const double filled = cap(n, u, g, er, sign);
    return (mk_tline_mode){376.730313412 / sqrt(air * filled), filled / air};
}

static void tem(void)
{
    const double a = 0.0004, b = a * exp(2.0 * T_PI * 75.0 * sqrt(2.25) / 376.730313412);
    near("coax TEM design, ohm", mk_tline_coax(a, b, 2.25), 75.0, 3e-14);
    const double lo = 1e-260, hi = 1e260;
    near("coax ratio outside double, ohm", mk_tline_coax(lo, hi, 1.0),
         376.730313412 / (2.0 * T_PI) * 520.0 * log(10.0), 3e-11);

    const double wd = 2.0 * asinh(1.0) / T_PI;
    near("stripline equal elliptic moduli, ohm", mk_tline_stripline(wd, 1.0, 0.0, 4.0),
         376.730313412 / 8.0, 2e-14);
    const double z = mk_tline_stripline_sheet(0.35, 1.0, 1.0);
    const double zn = (376.730313412 / (2.0 * T_PI)) * log(8.0 / (T_PI * 0.35));
    near("Cohn p54 narrow-strip discrepancy at w/b=.35, percent", 100.0 * (1.0 - zn / z), 1.2, 0.05);
    const double zw = 0.25 * 376.730313412 / (0.5 + 2.0 * log(2.0) / T_PI);
    near("Cohn p54 broad-strip discrepancy at w/b=.50, percent",
         100.0 * (1.0 - zw / mk_tline_stripline_sheet(0.5, 1.0, 1.0)), 0.4, 0.05);
    near("Packard Fig 2 broad strip, t/b=.20, ohm", mk_tline_stripline(2.0, 1.0, 0.2, 1.0),
         30.0, 1.0);
    near("Packard Fig 2 narrow strip, t/b=.10, ohm", mk_tline_stripline(0.2, 1.0, 0.1, 1.0),
         119.0, 2.0);
    near("Packard Fig 2 square strip, t/b=.20, ohm", mk_tline_stripline(0.2, 1.0, 0.2, 1.0),
         100.0, 2.0);
    near("broad plate plus exact edge fringe", mk_tline_stripline_sheet(80.0, 1.0, 1.0),
         0.25 * 376.730313412 / (80.0 + 2.0 * log(2.0) / T_PI), 6e-16);
}

static void static_lines(void)
{
    near("Schneider Table I narrow rational at w/h=1, ohm", mk_tline_microstrip(1.0, 1.0, 1.0).z0,
         126.613, 0.0005);
    near("Schneider Table I wide rational at w/h=1+, ohm",
         mk_tline_microstrip(nextafter(1.0, 2.0), 1.0, 1.0).z0, 126.507, 0.0005);

    const double u = 0.5, g = 0.5, er = 6.0;
    const mk_tline_mode invalid = {(double)NAN, (double)NAN};
    mk_tline_mode modes[3] = {invalid, invalid, invalid};
    modes[0] = mk_tline_microstrip(u, 1.0, er);
    const int rc = mk_tline_coupled(u, 1.0, g, er, modes[0], &modes[1], &modes[2]);
    CHECK(rc == 0, "coupled geometry return %d, expected 0", rc);
    const int parity[3] = {0, 1, -1};
    const char *const label[3] = {"single strip", "even pair", "odd pair"};
    for (int i = 0; i < 3; ++i) {
        const mk_tline_mode coarse = field(24, u, g, er, parity[i]);
        const mk_tline_mode fine = field(48, u, g, er, parity[i]);
        const double refine = fmax(fabs(coarse.eps_eff / fine.eps_eff - 1.0),
                                   fabs(coarse.z0 / fine.z0 - 1.0));
        CHECK(isfinite(refine) && refine < 0.004, "%s charge panels 24 to 48: change %.8g < .004",
              label[i], refine);
        const double ee = fabs(modes[i].eps_eff / fine.eps_eff - 1.0);
        CHECK(ee < 0.01, "%s permittivity %.10g vs interface capacitance %.10g: %.6g < .01",
              label[i], modes[i].eps_eff, fine.eps_eff, ee);
        const double ez = fabs(modes[i].z0 / fine.z0 - 1.0);
        CHECK(ez < 0.01, "%s Z %.10g vs interface capacitance %.10g ohm: %.6g < .01",
              label[i], modes[i].z0, fine.z0, ez);
    }
}

static void propagation(void)
{
    const double w = 0.000762, h = w, t = 0.000002;
    near("Schneider Table V 30 GHz surface resistance, ohm/square",
         mk_tline_surface_resistance(30e9, 1.0 / 3e-8), 0.060, 0.0005);
    near("Schneider Table V arithmetic from its printed A, dB",
         0.0420 * 1.68 * 0.060 * 100.0, 0.423, 0.0005);
    const double nonuniform = 20.0 / log(10.0) * 0.0762 *
                              mk_tline_conductor_loss(w, h, t, 0.060, 1.68 * 1.68);
    /* Table V reads A from Fig. 8 and rounds Rs to .060 ohm. Half of its last
       Rs digit alone gives .00355 dB uncertainty when the geometry is evaluated. */
    near("Schneider Table V independent geometry to loss, 30 GHz and 3 in, dB", nonuniform, 0.423, 0.0041);
    const double narrow = 0.10 * h;
    const double za = 60.0 * log(8.0 / 0.1 + 0.1 / 4.0);
    const double dw = log(4.0 * T_PI * narrow / t) / T_PI;
    const double A = (10.0 / (T_PI * log(10.0))) *
                     (80.0 - 0.025) * (1.0 + 10.0 + 10.0 * dw) / (za * exp(za / 60.0));
    near("Schneider Eq 44 narrow-strip normalized loss, dB/ohm",
         20.0 / log(10.0) * h * mk_tline_conductor_loss(narrow,h,t,1.0,1.0), A, 5e-15);

    const double er = 4.0, eps = mk_tline_microstrip(w,h,er).eps_eff, de = 1e-4;
    const double deps = (mk_tline_microstrip(w,h,er+de).eps_eff -
                         mk_tline_microstrip(w,h,er-de).eps_eff) / (2.0 * de);
    const double alpha = T_PI * 1e10 / 299792458.0 * er / sqrt(eps) * deps * 0.01;
    near("dielectric loss vs phase-permittivity derivative, Np/m",
         mk_tline_dielectric_loss(w,h,er,1e10,0.01), alpha, 2e-9);
    near("lossless substrate and zero-frequency loss, Np/m",
         mk_tline_dielectric_loss(w,h,er,1e10,0.0) + mk_tline_dielectric_loss(w,h,er,0.0,0.1),
         0.0, 0.0);
}

static void wells_dispersion_examples(void)
{
    const mk_tline_mode wide = { 48.0, 5.0 }, narrow = { 110.0, 2.5 };
    /* Choose f independently so D*fx+E*fx^2=1; both effective widths and
       both permittivities are then arithmetic means of their limiting values. */
    const mk_tline_mode a = mk_tline_microstrip_wells(0.001, 0.001, 9.0,
                                                       22990962849.96568778, wide);
    const mk_tline_mode b = mk_tline_microstrip_wells(0.0002, 0.001, 4.0,
                                                       44121399584.24791657, narrow);
    near("Wells wide half-dispersion relative permittivity", a.eps_eff, 7.0, 3e-14);
    near("Wells narrow half-dispersion relative permittivity", b.eps_eff, 3.25, 2e-14);
    near("Wells wide half-width impedance in ohms", a.z0, 63.154426391383879, 5e-13);
    near("Wells narrow half-width impedance in ohms", b.z0, 176.652956683558534, 1e-12);

    /* Wells, Appendix B, p. 132. Reference row w=0.082 cm, h=0.127 cm,
       cover height 0.635 cm; low-frequency anchors as actually printed. */
    static const double ghz[] = {0.1,0.5,1,2,3,4,8,12,16,20,25,30,35,40,50,60,70,80,90,100};
    static const double ref[] = {5.68,5.69,5.72,5.80,5.87,5.94,6.19,6.47,6.74,6.98,
                                 7.26,7.49,7.69,7.85,8.10,8.28,8.40,8.51,8.57,8.62};
    const mk_tline_mode anchor = { 65.225, 5.68 };
    double worst = 0.0;
    for (size_t i = 0; i < sizeof ghz / sizeof *ghz; ++i) {
        const mk_tline_mode m = mk_tline_microstrip_wells(0.00082,0.00127,8.875,ghz[i]*1e9,anchor);
        const double error = fabs(m.eps_eff - ref[i]) / ref[i];
        if (!isfinite(error)) { worst = (double)INFINITY; break; }
        if (error > worst) worst = error;
        if (ghz[i] == 1.0) near("Wells p. 132 independent solver at 1 GHz", m.eps_eff, 5.72, 0.005);
    }
    near("Wells p. 132 all 20 solver points, relative error (Table 3.3)", worst, 0.0, 0.0308);

    const mk_tline_mode dc = mk_tline_microstrip_wells(1.0,1.0,9.0,0.0,wide);
    const mk_tline_mode air = { 80.0, 1.0 };
    const mk_tline_mode hom = mk_tline_microstrip_wells(1.0,1.0,1.0,1e18,air);
    const mk_tline_mode lim = mk_tline_microstrip_wells(1.0,1.0,9.0,DBL_MAX,wide);
    const mk_tline_mode bad = mk_tline_microstrip_wells(0.01,1.0,9.0,1.0,wide);
    const mk_tline_mode neg = mk_tline_microstrip_wells(1.0,1.0,9.0,-1.0,wide);
    CHECK(dc.z0 == wide.z0 && dc.eps_eff == wide.eps_eff && hom.z0 == air.z0 &&
          hom.eps_eff == 1.0 && lim.eps_eff == 9.0 && fabs(lim.z0 - 40.0*T_PI) < 1e-12 &&
          isnan(bad.z0) && isnan(bad.eps_eff) && isnan(neg.z0) && isnan(neg.eps_eff),
          "Wells zero, homogeneous and high-frequency limits; invalid domain, Z(inf)=%.12g ohm", lim.z0);
}

int main(void)
{
    tem();
    static_lines();
    propagation();
    wells_dispersion_examples();
    const mk_tline_mode single = mk_tline_microstrip(1.0, 1.0, 4.0);
    mk_tline_mode e = {3.0, 2.0}, o = {5.0, 3.0};
    const int invalid = !!isnan(mk_tline_coax(1.0, 1.0, 1.0)) +
        !!isnan(mk_tline_stripline(0.5, 1.0, 0.26, 1.0)) +
        !!isnan(mk_tline_microstrip(1.0, -1.0, 4.0).eps_eff) +
        !!isnan(mk_tline_conductor_loss(2.0, 1.0, 0.0, 1.0, 2.0)) +
        !!isnan(mk_tline_dielectric_loss(1.0, 1.0, 2.0, 1.0, -1.0)) +
        !!isnan(mk_tline_microstrip_wells(1.0, 1.0, 1.0, 1.0, single).eps_eff) +
        (mk_tline_coupled(0.0,1.0,1.0,4.0,single,&e,&o) == -1 && e.z0 == 3.0 && o.z0 == 5.0);
    CHECK(invalid == 7, "invalid physical inputs refused %d of 7", invalid);
    return wrong;
}
