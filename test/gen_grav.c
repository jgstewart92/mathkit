/* Regenerate the surface polynomial from WGS 84. With --site, report a
   constant at the caller's height and its sampled error across a band. */
#include "../include/mk_grav.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double decimal12(double x) { return round(x * 1e12) / 1e12; }

static int coefficients(void)
{
    const double g0 = mk_grav_normal(0, 0), g45 = mk_grav_normal(45, 0), g90 = mk_grav_normal(90, 0);
    /* Interpolate at sin^2(latitude) = 0, 1/2, 1. Measure the coefficients
       at the same decimal precision as the ones written to the header. */
    const double quadratic = 2.0*((g90 - g45) - (g45 - g0));
    const double a = decimal12(g0), b = decimal12(g90 - g0 - quadratic), c = decimal12(quadratic);
    double worst = 0.0;
    for (int i = -90000; i <= 90000; ++i) {
        const double lat = i/1000.0, s = sin(mk_grav_angle_(lat));
        const double difference = mk_grav_poly_(s*s, a, b, c) - mk_grav_normal(lat, 0);
        if (!isfinite(difference)) return 1;
        worst = fmax(worst, fabs(difference));
    }
    double band_error;
    const double site = mk_grav_site(45, 100, 0, 200, &band_error);
    if (!isfinite(site)) return 1;
    puts("/* BEGIN generated gravity coefficients */");
    puts("/* test/gen_grav.c: measured maximum absolute differences from mk_grav_normal.");
    printf("   Surface, -90 to +90 degrees, h = 0 m, 0.001 degree grid: %.4e m/s^2.\n", worst);
    printf("   Constant %.10f m/s^2 at 45 degrees, 100 m; 257 heights from 0 to 200 m: %.4e m/s^2. */\n",
           site, band_error);
    printf("#define MK_GRAV_COEF0_ %.12f\n#define MK_GRAV_COEF1_ %.12f\n#define MK_GRAV_COEF2_ %.12f\n", a, b, c);
    puts("/* END generated gravity coefficients */");
    return 0;
}

static int site_row(char **args)
{
    double v[4];
    for (int i = 0; i < 4; ++i) {
        char *end;
        v[i] = strtod(args[i], &end);
        if (end == args[i] || *end || !isfinite(v[i])) return 1;
    }
    double error;
    const double g = mk_grav_site(v[0], v[1], v[2], v[3], &error);
    if (!isfinite(g)) return 1;
    puts("latitude_deg\theight_m\tlow_m\thigh_m\tconstant_m_s2\theights_sampled\tmax_abs_error_m_s2");
    printf("%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t257\t%.17g\n", v[0], v[1], v[2], v[3], g, error);
    return 0;
}

int main(int argc, char **argv)
{
    int rc;
    if (argc == 1) rc = coefficients();
    else if (argc == 6 && strcmp(argv[1], "--site") == 0) rc = site_row(argv + 2);
    else rc = 1;
    if (rc) fputs("usage: gen_grav [--site LAT_DEG HEIGHT_M LOW_M HIGH_M] (use a valid closed band)\n", stderr);
    return rc || fflush(stdout) == EOF;
}
