/* Standard acceleration of gravity and the WGS 84 normal field, in m/s^2.
   mk_grav_normal(latitude_deg, height_m) gives the signed, positive-down
   component along the geodetic normal. Height is relative to the ellipsoid.
   mk_grav_gradient(latitude_deg) is its surface derivative per metre upward.
   mk_grav_surface_fast(latitude_deg) approximates the field at height zero.
   mk_grav_site(latitude_deg, height_m, low_m, high_m, &error) evaluates one
   constant and measures its largest absolute error at 257 equally spaced
   heights including both ends. The closed band must contain height_m.
   Calls return NaN for non-finite arguments, |latitude| > 90 degrees, or a
   height on or beyond the focal disk along the inward normal (including the
   centre). Below the reference surface this is a mathematical continuation.
   The site call also refuses a null error pointer or an invalid band and
   leaves the output untouched on failure. All calls are allocation-free. */
#ifndef MK_GRAV_H
#define MK_GRAV_H
#include <math.h>

/* 3rd CGPM (1901), Declaration 2, point 3 (CR 70), BIPM SI Brochure,
   9th ed., v4.01, Appendix 1, p. 154. The decimal definition is exact. */
#if defined(MK_MUTATE) && MK_MUTATE == 2630
#define MK_G0 9.81
#else
#define MK_G0 9.80665
#endif

/* NIMA (2000), Department of Defense World Geodetic System 1984,
   TR8350.2, 3rd ed., Amendment 1, Table 3.1 (p. 3-5). GM includes the
   atmosphere. The derived geometry and surface gravity are in Tables 3.3–3.4. */
#define MK_WGS84_A 6378137.0 /* semi-major axis, metres */
#define MK_WGS84_F (1.0 / 298.257223563) /* flattening */
#define MK_GRAV_A_ MK_WGS84_A
#if defined(MK_MUTATE) && MK_MUTATE == 2634
#define MK_GRAV_F_ (1.0 / 298.257)
#else
#define MK_GRAV_F_ MK_WGS84_F
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2635
#define MK_GRAV_GM_ 3.9860009e14
#else
#define MK_GRAV_GM_ 3.986004418e14
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2636
#define MK_GRAV_W_ 7.292e-5
#else
#define MK_GRAV_W_ 7.292115e-5
#endif
#define MK_GRAV_E2_ (MK_GRAV_F_ * (2.0 - MK_GRAV_F_))

static inline double mk_grav_angle_(double latitude_deg)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2632
    const double limit = 91.0;
#else
    const double limit = 90.0;
#endif
    if (!(fabs(latitude_deg) <= limit)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 2631
    return fabs(latitude_deg) * (3.14159265358979323846 / 360.0);
#else
    return fabs(latitude_deg) * (3.14159265358979323846 / 180.0);
#endif
}

/* q and q' of (4-11)–(4-13), with u and E in the same units. For small
   E/u the atan expressions subtract their leading terms. Expanding atan
   gives alternating series in (E/u)^2; the first omitted term relative
   to the leading term is below (1/16)^15. q' is the report's symbol. */
static inline void mk_grav_q_(double u, double E, double *q, double *qp)
{
    if (E <= 0.25 * u) {
        const double x = E / u, x2 = x * x;
        double a = 0.0, b = 0.0;
        for (int j = 14; j >= 0; --j) {
            const double den = (2*j + 3) * (2*j + 5);
#if defined(MK_MUTATE) && MK_MUTATE == 2639
            a = 2.0 * (j + 1) / den + x2 * a;
#else
            a = 2.0 * (j + 1) / den - x2 * a;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2640
            b = 3.0 / den - x2 * b;
#else
            b = 6.0 / den - x2 * b;
#endif
        }
        *q = x * x2 * a;
        *qp = x2 * b;
    } else {
        const double t = u / E, angle = atan2(E, u);
#if defined(MK_MUTATE) && MK_MUTATE == 2641
        *q = 0.5 * ((1.0 + 2.0*t*t) * angle - 3.0*t);
#else
        *q = 0.5 * ((1.0 + 3.0*t*t) * angle - 3.0*t);
#endif
        *qp = 3.0 * (1.0 + t*t) * (1.0 - t*angle) - 1.0;
    }
}

/* Evaluating (4-5) at both ends of the ellipsoid supplies the two
   constants for Somigliana (4-1), without rounding them to table precision. */
static inline double mk_grav_surface_(double sin2)
{
    const double a = MK_GRAV_A_, ratio = 1.0 - MK_GRAV_F_, b = a * ratio;
    const double E = a * sqrt(MK_GRAV_E2_), omega2 = MK_GRAV_W_ * MK_GRAV_W_;
    double q0, qp0;
    mk_grav_q_(b, E, &q0, &qp0);
    const double central = MK_GRAV_GM_ / (a*a), figure = omega2 * E * (qp0/q0);
    const double equator = (central - figure/6.0 - omega2*b) / ratio;
    const double pole = central + figure/3.0;
#if defined(MK_MUTATE) && MK_MUTATE == 2637
    const double den = 1.0 - MK_GRAV_E2_ * sin2;
#else
    const double den = sqrt(1.0 - MK_GRAV_E2_ * sin2);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2638
    return (equator + (pole - equator) * sin2) / den;
#else
    return (equator + (ratio*pole - equator) * sin2) / den;
#endif
}

static inline double mk_grav_normal(double latitude_deg, double height_m)
{
    const double angle = mk_grav_angle_(latitude_deg);
    if (!isfinite(angle)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 2633
    if (!isfinite(height_m)) return 0.0;
#else
    if (!isfinite(height_m)) return (double)NAN;
#endif
    const double s = sin(angle), s2 = s*s;
    if (height_m == 0.0) return mk_grav_surface_(s2);
#if defined(MK_MUTATE) && MK_MUTATE == 2651
    const double c = cos(angle);
#else
    const double c = fabs(latitude_deg) == 90.0 ? 0.0 : cos(angle);
#endif
    const double a = MK_GRAV_A_, b = a * (1.0 - MK_GRAV_F_);
    const double E = a * sqrt(MK_GRAV_E2_), N = a / sqrt(1.0 - MK_GRAV_E2_*s2);
#if defined(MK_MUTATE) && MK_MUTATE == 2643
    const double Nz = N;
#else
    const double Nz = c == 0.0 ? b : (1.0 - MK_GRAV_E2_) * N;
#endif
#if !(defined(MK_MUTATE) && MK_MUTATE == 2649)
    if (height_m <= -Nz) return (double)NAN;
#endif

    /* (4-7)–(4-15) in the meridian plane. Scale lengths before squaring;
       use the conjugate root inside the focal sphere to avoid cancellation. */
    const double scale = fmax(a, height_m), e = E/scale;
    const double p = ((N + height_m)/scale)*c, z = ((Nz + height_m)/scale)*s;
    const double d = (p - e)*(p + e) + z*z;
#if defined(MK_MUTATE) && MK_MUTATE == 2644
    const double disc = fabs(d);
#else
    const double disc = hypot(d, 2.0*e*z);
#endif
    const double u = d >= 0.0 ? sqrt(0.5*(disc + d)) : fabs(e*z) / sqrt(0.5*(disc - d));
    if (!(u > 0.0)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2650
        return 0.0;
#else
        return (double)NAN;
#endif
    }
    const double rho = hypot(u, e), sb = z/u, cb = p/rho;
    const double axis = (u/rho)*cb, w = hypot(axis, sb);
    const double du = (axis*c + sb*s)/w, dbeta = (axis*s - sb*c)/w;
    double q, qp, q0, qp0;
    mk_grav_q_(u, e, &q, &qp);
    mk_grav_q_(b, E, &q0, &qp0);

    /* Attraction from (4-5),(4-6), projected onto the geodetic normal
       as in (4-16)–(4-20). The centrifugal acceleration points away from
       the rotation axis, so its down component can be added directly. */
    const double invrho = (1.0/scale)/rho, wa = MK_GRAV_W_ * a;
    const double zonal = (wa*wa*invrho) * (E*invrho) * (qp/q0);
    const double central = (MK_GRAV_GM_ * invrho) * invrho;
#if defined(MK_MUTATE) && MK_MUTATE == 2642
    const double inward_u = (central - zonal * (0.5*sb*sb - 1.0/6.0))/w;
#else
    const double inward_u = (central + zonal * (0.5*sb*sb - 1.0/6.0))/w;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2646
    const double north_beta = -(wa*wa*invrho) * (q/q0) * sb*cb/w;
#else
    const double north_beta = (wa*wa*invrho) * (q/q0) * sb*cb/w;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2645
    const double centrifugal = (MK_GRAV_W_ * MK_GRAV_W_ * scale) * p;
#else
    const double centrifugal = (MK_GRAV_W_ * MK_GRAV_W_ * scale) * p*c;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2647
    (void)dbeta;
    const double down = inward_u*du - centrifugal;
    (void)north_beta;
#else
    const double down = inward_u*du - north_beta*dbeta - centrifugal;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2648
    return fabs(down);
#else
    return down;
#endif
}

static inline double mk_grav_gradient(double latitude_deg)
{
    const double s = sin(mk_grav_angle_(latitude_deg)), s2 = s*s;
    const double v = 1.0 - MK_GRAV_E2_*s2, invN = sqrt(v)/MK_GRAV_A_;
#if defined(MK_MUTATE) && MK_MUTATE == 2653
    const double invM = invN;
#else
    const double invM = invN * v / (1.0 - MK_GRAV_E2_);
#endif
    /* On the equipotential surface, Laplace's equation for attraction
       gives dg/dh = -g(1/M + 1/N) - 2 omega^2. Torge & Müller,
       Geodesy (2012), pp. 95, 104, (4.19),(4.60). */
#if defined(MK_MUTATE) && MK_MUTATE == 2652
    return -mk_grav_surface_(s2) * (invM + invN);
#else
    return -mk_grav_surface_(s2) * (invM + invN) - 2.0*MK_GRAV_W_*MK_GRAV_W_;
#endif
}

static inline double mk_grav_poly_(double x, double a, double b, double c)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2654
    (void)c;
    return a + x*b;
#else
    return a + x*(b + x*c);
#endif
}

/* BEGIN generated gravity coefficients */
/* test/gen_grav.c: measured maximum absolute differences from mk_grav_normal.
   Surface, -90 to +90 degrees, h = 0 m, 0.001 degree grid: 6.0186e-08 m/s^2.
   Constant 9.8058892169 m/s^2 at 45 degrees, 100 m; 257 heights from 0 to 200 m: 3.0855e-04 m/s^2. */
#define MK_GRAV_COEF0_ 9.780325335904
#define MK_GRAV_COEF1_ 0.051630131934
#define MK_GRAV_COEF2_ 0.000229470025
/* END generated gravity coefficients */

static inline double mk_grav_surface_fast(double latitude_deg)
{
    const double s = sin(mk_grav_angle_(latitude_deg));
    return mk_grav_poly_(s*s, MK_GRAV_COEF0_, MK_GRAV_COEF1_, MK_GRAV_COEF2_);
}

static inline double mk_grav_site(double latitude_deg, double height_m, double low_m,
                                  double high_m, double *sampled_error)
{
    if (!sampled_error || !isfinite(low_m) || !isfinite(high_m)) return (double)NAN;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2657)
    if (!(low_m <= height_m && height_m <= high_m)) return (double)NAN;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2655
    const double site = mk_grav_normal(latitude_deg, low_m + (high_m - low_m)*0.5);
    (void)height_m;
#else
    const double site = mk_grav_normal(latitude_deg, height_m);
#endif
    if (!isfinite(site)) return (double)NAN;
    double worst = 0.0;
    for (int i = 0; i <= 256; ++i) {
#if defined(MK_MUTATE) && MK_MUTATE == 2656
        if (i == 256) continue;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2659
        if (i == 0) continue;
#endif
        const double h = i == 256 ? high_m : low_m + (high_m - low_m) * (i/256.0);
        const double g = mk_grav_normal(latitude_deg, h);
#if !(defined(MK_MUTATE) && MK_MUTATE == 2658)
        if (!isfinite(g)) return (double)NAN;
#endif
        worst = fmax(worst, fabs(g - site));
    }
    *sampled_error = worst;
    return site;
}

#undef MK_GRAV_COEF0_
#undef MK_GRAV_COEF1_
#undef MK_GRAV_COEF2_
#undef MK_GRAV_A_
#undef MK_GRAV_F_
#undef MK_GRAV_GM_
#undef MK_GRAV_W_
#undef MK_GRAV_E2_
#endif
