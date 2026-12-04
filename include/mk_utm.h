/* WGS 84 Universal Transverse Mercator. Angles are degrees, east positive.
   Each call returns 0 on success, -1 on refusal and leaves outputs untouched
   on refusal. No allocation. Zone 0 on forward selects the standard zone,
   including the Norway and Svalbard exceptions. An explicit zone (1..60)
   may be used within six degrees of its central meridian, including seams.
   The latitude range is [-80,84], longitude [-180,180]. The two dateline
   spellings select zone 1. The equator defaults to the northern hemisphere.
   Inverse returns longitude in [-180,180) and needs distinct outputs. */
#ifndef MK_UTM_H
#define MK_UTM_H
#include <float.h>
#include "mk_grav.h"

typedef struct {
    int zone, south; /* south is 0 for north, 1 for south */
    double easting, northing; /* metres */
} mk_utm_point;

static inline int mk_utm_zone_(double lat, double lon)
{
    /* floor before the offset preserves the side of a zone boundary even
       for a longitude one floating-point step west of Greenwich. */
    int zone = 1 + ((int)floor(lon) + 180)/6;
    if (lat >= 56.0 && lat < 64.0 && lon >= 3.0 && lon < 12.0)
        zone = 32;
    if (lat >= 72.0 && lon >= 0.0 && lon < 42.0) {
        if (lon < 9.0) zone = 31;
#if defined(MK_MUTATE) && MK_MUTATE == 3850
        else if (lon < 21.0) zone = 32;
#else
        else if (lon < 21.0) zone = 33;
#endif
        else if (lon < 33.0) zone = 35;
        else zone = 37;
    }
    return zone;
}

/* Karney (2011), Eq. (29): 2*pi*A is the ellipsoid's meridian circumference. */
static inline double mk_utm_radius_(void)
{
    const double n = MK_WGS84_F/(2.0 - MK_WGS84_F), n2 = n*n;
    const double a = MK_WGS84_A/(1.0+n) * (1.0+n2*(0.25+n2*(1.0/64.0+n2/256.0)));
#if defined(MK_MUTATE) && MK_MUTATE == 3847
    return a;
#else
    return 0.9996*a;
#endif
}

/* Eqs. (11), (16), (35), (36): real and imaginary parts of the sine
   series. c[j-1] is alpha_j/n^j or beta_j/n^j through order six. */
static inline void mk_utm_series_(int inverse, double xi, double eta, double *x, double *y)
{
    const double n = MK_WGS84_F/(2.0 - MK_WGS84_F);
    double c[6];
    if (inverse) {
        c[0] = 1.0/2+n*(-2.0/3+n*(37.0/96+n*(-1.0/360+n*(-81.0/512+n*(96199.0/604800)))));
        c[1] = 1.0/48+n*(1.0/15+n*(-437.0/1440+n*(46.0/105-n*(1118711.0/3870720))));
        c[2] = 17.0/480+n*(-37.0/840+n*(-209.0/4480+n*(5569.0/90720)));
        c[3] = 4397.0/161280+n*(-11.0/504-n*(830251.0/7257600));
        c[4] = 4583.0/161280-n*(108847.0/3991680);
        c[5] = 20648693.0/638668800;
    } else {
        c[0] = 1.0/2+n*(-2.0/3+n*(5.0/16+n*(41.0/180+n*(-127.0/288+n*(7891.0/37800)))));
        c[1] = 13.0/48+n*(-3.0/5+n*(557.0/1440+n*(281.0/630-n*(1983433.0/1935360))));
        c[2] = 61.0/240+n*(-103.0/140+n*(15061.0/26880+n*(167603.0/181440)));
        c[3] = 49561.0/161280+n*(-179.0/168+n*(6601661.0/7257600));
        c[4] = 34729.0/80640-n*(3418889.0/1995840);
        c[5] = 212378941.0/319334400;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3848
    if (!inverse) c[1] = 0.0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3849
    if (inverse) c[0] = 0.0;
#endif
    double power = inverse ? -n : n, north = 0.0, east = 0.0;
    for (int j = 1; j <= 6; ++j) {
        const double angle = (2*j)*xi, arg = (2*j)*eta, weight = power*c[j-1];
        north += weight*sin(angle)*cosh(arg);
        east += weight*cos(angle)*sinh(arg);
        power *= n;
    }
    *x = xi + north;
    *y = eta + east;
}

static inline int mk_utm_forward(double lat_deg, double lon_deg, int zone, mk_utm_point *out)
{
    if (!out || !(lat_deg >= -80.0 && lat_deg <= 84.0) ||
        !(lon_deg >= -180.0 && lon_deg <= 180.0) || zone < 0 || zone > 60) return -1;
    if (lon_deg == 180.0) lon_deg = -180.0;
    if (zone == 0) zone = mk_utm_zone_(lat_deg, lon_deg);
    double delta = lon_deg - (6*zone-183);
    if (delta > 180.0) delta -= 360.0;
    if (delta < -180.0) delta += 360.0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3851)
    if (fabs(delta) > 6.0) return -1;
#endif
    const double rad = 3.14159265358979323846/180.0, phi = lat_deg*rad, lam = delta*rad;
    const double e = sqrt(MK_WGS84_F*(2.0-MK_WGS84_F));
    const double tau = tan(phi), sec = hypot(1.0, tau);
    const double sigma = sinh(e*atanh(e*tau/sec));
    const double taup = tau*hypot(1.0, sigma)-sigma*sec;
    const double xi = atan2(taup, cos(lam)), eta = asinh(sin(lam)/hypot(taup, cos(lam)));
    double north, east;
    mk_utm_series_(0, xi, eta, &north, &east);
    const double radius = mk_utm_radius_();
    const mk_utm_point point = {zone, lat_deg < 0.0, 500000.0+radius*east,
                                (lat_deg < 0.0 ? 10000000.0 : 0.0)+radius*north};
    *out = point;
    return 0;
}

static inline int mk_utm_inverse(mk_utm_point point, double *lat_deg, double *lon_deg)
{
    if (!lat_deg || !lon_deg || lat_deg == lon_deg || point.zone < 1 || point.zone > 60 ||
        (point.south != 0 && point.south != 1) ||
        !(point.northing >= 0.0 && point.northing <= 10000000.0)) return -1;
    const double radius = mk_utm_radius_();
    const double eta = (point.easting-500000.0)/radius;
    /* At six degrees |eta| < 0.11. This loose outer bound also keeps
       hyperbolic arguments finite on corrupt input before the angle check. */
    if (!(fabs(eta) <= 1.0)) return -1;
    const double xi = (point.northing-(point.south ? 10000000.0 : 0.0))/radius;
    double xp, yp;
    mk_utm_series_(1, xi, eta, &xp, &yp);
    const double sh = sinh(yp), cx = cos(xp), deg = 180.0/3.14159265358979323846;
    double delta = atan2(sh, cx)*deg;
    const double slack = 32.0*DBL_EPSILON*180.0; /* inverse roundoff at closed limits */
    if (fabs(delta) > 6.0+slack) return -1;
    if (fabs(delta) > 6.0) delta = copysign(6.0, delta);
    const double taup = sin(xp)/hypot(cx, sh), target = asinh(taup);
    const double e2 = MK_WGS84_F*(2.0-MK_WGS84_F), e = sqrt(e2);
    double phi = atan(taup);
    /* Newton inversion of isometric latitude using dpsi/dphi. */
    for (int i = 0; i < 5; ++i) {
        const double s = sin(phi), c = cos(phi);
        const double psi = asinh(tan(phi))-e*atanh(e*s);
        const double next = phi + (target-psi)*c*(1.0-e2*s*s)/(1.0-e2);
        if (next == phi) break;
        phi = next;
    }
    double lat = phi*deg, lon = (6*point.zone-183)+delta;
    if (!(lat >= -80.0-slack && lat <= 84.0+slack)) return -1;
    if (lat < -80.0) lat = -80.0;
    if (lat > 84.0) lat = 84.0;
    if (lon >= 180.0) lon -= 360.0;
    if (lon < -180.0) lon += 360.0;
    *lat_deg = lat;
    *lon_deg = lon;
    return 0;
}
#endif
