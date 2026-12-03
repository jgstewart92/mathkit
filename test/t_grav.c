/* Surface check values are from NIMA TR8350.2 (2000), Table 3.4, p. 3-7,
   and NGA.STND.0036_1.0.0 (2014), p. B-7. Height checks differentiate
   the scalar potential independently of the component and projection code. */
#include "../include/mk_grav.h"
#include "../include/mk_quad.h"
#include "t.h"
#include <float.h>

static double nodes[16], weights[16];

static long double q_integral(long double x)
{
    /* Integrating (4-11) by parts gives q(x) = x^3 times this integral.
       In the focal region x can be large and the atan form is well scaled. */
    if (x > 1.0L) return ((1.0L + 3.0L/(x*x))*atanl(x) - 3.0L/x)/2.0L;
    long double sum = 0;
    for (int i = 0; i < 16; ++i) {
        const long double t = (nodes[i] + 1.0L)/2.0L, t2 = t*t, den = 1.0L + x*x*t2;
        sum += weights[i]*t2*(1.0L - t2)/(den*den);
    }
    return x*x*x*sum/2.0L;
}

static long double potential(long double lat, long double h)
{
    /* Torge & Müller (2012), Geodesy, p. 102, (4.38),(4.39). Find the
       confocal ellipsoid from its meridian ellipse equation by bisection. */
    const long double a = 6378137, b = a*(1.0L - 1.0L/298.257223563L);
    const long double E2 = (a-b)*(a+b), E = sqrtl(E2), omega = 7.292115e-5L;
    const long double phi = lat*(acosl(-1.0L)/180.0L), s = sinl(phi);
    const long double c = fabsl(lat) == 90.0L ? 0.0L : cosl(phi);
    const long double N = a/sqrtl(1.0L - E2/(a*a)*s*s);
    const long double p = (N+h)*c, z = ((b*b)/(a*a)*N+h)*s;
    long double low = 0, high = hypotl(p, z);
    for (int k = 0; k < 80; ++k) {
        const long double mid = (low+high)/2.0L;
        if (p*p/(mid*mid+E2) + (z/mid)*(z/mid) > 1.0L) low = mid;
        else high = mid;
    }
    const long double u = (low+high)/2.0L, sb = z/u;
    const long double qratio = q_integral(E/u)/q_integral(E/b);
    return (3.986004418e14L/E)*atanl(E/u) +
           0.5L*omega*omega*(a*a*qratio*(sb*sb - 1.0L/3.0L) + p*p);
}

static long double potential_down(long double lat, long double h)
{
    const long double step = 0.00002L*(6378137.0L+h);
    const long double inner = potential(lat, h+step) - potential(lat, h-step);
    const long double outer = potential(lat, h+2*step) - potential(lat, h-2*step);
    return (outer - 8*inner)/(12*step);
}

static void published_rows(void)
{
    const double ge = mk_grav_normal(0, 0), gp = mk_grav_normal(90, 0);
    CHECK(MK_G0 == 980665.0/100000.0, "CGPM standard gravity equals 980.665 cm/s^2");
    CHECK(fabs(ge - 9.7803253359) < 0.5e-10, "NIMA Table 3.4 equator %.12f m/s^2", ge);
    CHECK(floor(gp*1e10) == 98321849378.0, "NIMA Table 3.4 pole 9.8321849378, first ten decimals of %.13f", gp);
    CHECK(fabs(gp - 9.8321849379) < 0.5e-10, "NGA eq. B-25 pole rounds to 9.8321849379 m/s^2");
    CHECK(mk_grav_normal(-90, 0) == gp, "equal values at the two poles");
    const long double U0 = potential(38, 0);
    CHECK(fabsl(U0 - 62636851.7146L) < 0.00005L, "independent potential, NIMA Table 3.4 surface %.5Lf m^2/s^2", U0);
    /* Area weight for x = sin(phi) is M*N dx. The constant factor cancels. */
    const double f = 1.0/298.257223563, e2 = f*(2-f);
    long double area = 0, weighted = 0;
    for (int i = 0; i < 16; ++i) {
        const double x = (nodes[i]+1)/2, d = 1-e2*x*x, w = weights[i]/(d*d);
        weighted += w*mk_grav_normal(asin(x)*(180.0/T_PI), 0);
        area += w;
    }
    const long double mean = weighted/area;
    CHECK(floorl(mean*1e10L) == 97976432222.0L, "NIMA Table 3.4 area mean 9.7976432222, first ten decimals of %.13Lf", mean);
}

static void field_rows(void)
{
    double last = mk_grav_normal(0, 0);
    int increasing = 0, symmetric = 0;
    for (int i = 1; i <= 900; ++i) {
        const double lat = i/10.0, g = mk_grav_normal(lat, 0);
        increasing += g > last;
        const double h = i*23.0 - 8000.0;
        symmetric += g == mk_grav_normal(-lat, 0) &&
                     mk_grav_normal(lat, h) == mk_grav_normal(-lat, h) &&
                     mk_grav_gradient(lat) == mk_grav_gradient(-lat);
        last = g;
    }
    CHECK(increasing == 900, "surface gravity increases with absolute latitude, %d of 900", increasing);
    CHECK(symmetric == 900, "hemispheres agree at the surface and at height and in gradient, %d of 900", symmetric);

    const double lat[] = {-90, -72.5, -45, -1, 0, 12.25, 43, 79, 89.9999, 90};
    const double h[] = {-500, 0, 30, 4200, 20000, 100000, 400000, 3000000, 36000000, 50000000};
    double worst = 0;
    for (size_t i = 0; i < sizeof lat/sizeof *lat; ++i)
        for (size_t j = 0; j < sizeof h/sizeof *h; ++j) {
            const long double error = mk_grav_normal(lat[i], h[j]) - potential_down(lat[i], h[j]);
            worst = isfinite(error) ? fmax(worst, (double)fabsl(error)) : INFINITY;
        }
    CHECK(worst < 2e-9, "100 downward components vs differentiated potential, max %.3g m/s^2", worst);
    const double inner[][2] = {{23, -5000000}, {-77, -5800000}, {45, -6100000}, {0, -5650000}, {90, -6190000}};
    worst = 0;
    for (size_t i = 0; i < sizeof inner/sizeof *inner; ++i) {
        const long double ref = potential_down(inner[i][0], inner[i][1]);
        const long double rel = (mk_grav_normal(inner[i][0], inner[i][1])-ref)/ref;
        worst = isfinite(rel) ? fmax(worst, (double)fabsl(rel)) : INFINITY;
    }
    CHECK(worst < 5e-10, "five interior continuation points vs differentiated potential, max relative %.3g", worst);
    const double edge = mk_grav_normal(90, 0);
    CHECK(fabs(mk_grav_normal(90, 1e-8)-edge) < 8e-14 &&
          fabs(mk_grav_normal(90, -1e-8)-edge) < 8e-14, "closed height field joins Somigliana at the pole");
    CHECK(mk_grav_normal(0, 50000000) < 0 && mk_grav_normal(90, 50000000) > 0,
          "downward sign at high altitude includes centrifugal acceleration");
    CHECK(mk_grav_normal(90, DBL_MAX) == 0 && mk_grav_normal(-90, DBL_MAX) == 0,
          "exact axis has no centrifugal acceleration at the largest finite height");
    const double far = -7.292115e-5 * 7.292115e-5 * DBL_MAX;
    CHECK(fabs(mk_grav_normal(0, DBL_MAX)/far-1) < 1e-14 &&
          fabs(mk_grav_normal(45, DBL_MAX)/far-0.5) < 1e-14,
          "largest finite height retains the projected centrifugal term");

    worst = 0;
    for (int i = -90; i <= 90; i += 5) {
        const double t = 128.0;
        const double first = mk_grav_normal(i, t)-mk_grav_normal(i, -t);
        const double second = mk_grav_normal(i, 2*t)-mk_grav_normal(i, -2*t);
        const double error = mk_grav_gradient(i) - (8*first-second)/(12*t);
        worst = isfinite(error) ? fmax(worst, fabs(error)) : INFINITY;
    }
    CHECK(worst < 2e-15, "surface gradient vs height differentiation at 37 latitudes, max %.3g s^-2", worst);
}

static void fast_rows(void)
{
    double worst = 0;
    for (int i = 0; i < 36000; ++i) {
        const double lat = -90 + (i+0.5)*0.005;
        const double error = mk_grav_surface_fast(lat) - mk_grav_normal(lat, 0);
        worst = isfinite(error) ? fmax(worst, fabs(error)) : INFINITY;
    }
    CHECK(worst < 6.1e-8, "surface polynomial on 36000 off-grid latitudes, max %.4e m/s^2", worst);
    const double anchors[] = {20, 230};
    for (int i = 0; i < 2; ++i) {
        const double site_h = anchors[i], lat = -31.25, low = -50, high = 260;
        double error = -1, dense = 0;
        const double g = mk_grav_site(lat, site_h, low, high, &error);
        for (int j = 0; j <= 4000; ++j) {
            const double sample = mk_grav_normal(lat, low+(high-low)*(j/4000.0));
            dense = fmax(dense, fabs(g-sample));
        }
        CHECK(g == mk_grav_normal(lat, site_h) && error == dense,
              "site %.0f m, both band ends and 4001-height independent scan, max %.9g m/s^2", site_h, error);
    }
    double error = -1;
    CHECK(mk_grav_site(50, 87, 87, 87, &error) == mk_grav_normal(50, 87) && error == 0,
          "zero-width band gives the exact site value and zero measured error");
}

static void invalid_rows(void)
{
    const double badlat[] = {NAN, INFINITY, -INFINITY, nextafter(90, INFINITY), nextafter(-90, -INFINITY), 90.25};
    int refused = 0;
    for (size_t i = 0; i < sizeof badlat/sizeof *badlat; ++i) {
        double err = -1;
        refused += isnan(mk_grav_normal(badlat[i], 0)) && isnan(mk_grav_normal(badlat[i], 15)) &&
                   isnan(mk_grav_surface_fast(badlat[i])) && isnan(mk_grav_gradient(badlat[i])) &&
                   isnan(mk_grav_site(badlat[i], 0, -1, 1, &err)) && err == -1;
    }
    CHECK(refused == 6, "every latitude entry point refuses six invalid latitudes, %d of 6", refused);
    const double badh[] = {NAN, INFINITY, -INFINITY, -6378137.0, -13000000.0};
    refused = 0;
    for (size_t i = 0; i < sizeof badh/sizeof *badh; ++i)
        refused += isnan(mk_grav_normal(0, badh[i])) && isnan(mk_grav_normal(45, badh[i])) &&
                   isnan(mk_grav_normal(-90, badh[i]));
    CHECK(refused == 5, "non-finite heights and heights at or below the centre, %d of 5", refused);
    const double b = 6378137.0 * (1.0 - 1.0/298.257223563);
    CHECK(isnan(mk_grav_normal(90, -b)) && isfinite(mk_grav_normal(90, -b+1)),
          "polar centre refused, field defined one metre above it");
    CHECK(isnan(mk_grav_normal(0, -6000000.0)) && isfinite(mk_grav_normal(0, -5800000.0)),
          "equatorial focal disk and its exterior are distinguished");
    CHECK(isnan(mk_grav_site(0, 0, -1, 1, NULL)), "site refuses a missing error output");
    const double v[][3] = {{NAN,-1,1},{INFINITY,-1,INFINITY},{-INFINITY,-INFINITY,0},
                           {1,NAN,5},{1,-1,NAN},{1,-INFINITY,5},{1,-1,INFINITY},
                           {1,5,-1},{-2,-1,1},{2,-1,1},{0,-7000000,1},{-8e6,-9e6,0}};
    refused = 0;
    for (size_t i = 0; i < sizeof v/sizeof *v; ++i) {
        double err = -1;
        refused += isnan(mk_grav_site(35, v[i][0], v[i][1], v[i][2], &err)) && err == -1;
    }
    CHECK(refused == 12, "invalid site, non-finite or reversed band, anchor or sample outside domain; output untouched, %d of 12", refused);
}

int main(void)
{
    if (mk_gauss_legendre(16, nodes, weights) != 0) {
        CHECK(0, "quadrature for independent potential and mean");
        return wrong;
    }
    published_rows();
    field_rows();
    fast_rows();
    invalid_rows();
    return wrong;
}
