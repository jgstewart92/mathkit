/* WGS 84 geodetic, Earth-centered Earth-fixed (ECEF) and local east/north/up
   coordinates. Distances and heights are metres. Angles are degrees, latitude
   positive north and longitude positive east. Heights are above the ellipsoid.
   The inverse selects the nearest surface normal. On the equatorial disk where
   two are equally near it selects the northern one. Returned longitude is in
   [-180,180), zero on the axis. The center maps to latitude 90 at height -b.
   ENU frame axes are fixed by the supplied origin, including its chosen polar
   longitude. Pass a frame returned by mk_earth_frame_init.
   mk_earth_geodesic returns surface distance and the forward bearing at each
   end, clockwise from north in [0,360). Coincident points give three zeros.
   Vincenty's inverse can fail for nearly antipodal points. It returns -2 for
   those failures and exact antipodes, including opposite poles. All calls
   return 0 on success or -1 for invalid arguments or unrepresentable results.
   Every refusal leaves the output untouched. No allocation or shared state. */
#ifndef MK_EARTH_H
#define MK_EARTH_H
#include <float.h>
#include "mk_grav.h"
#include "mk_vec.h"

typedef struct { double lat_deg, lon_deg, height_m; } mk_geodetic;
typedef struct { mk_v3 origin, east, north, up; } mk_enu_frame;
typedef struct { double distance_m, azimuth1_deg, azimuth2_deg; } mk_geodesic_result;

#define MK_EARTH_PI_ 3.14159265358979323846
#define MK_EARTH_RAD_ (MK_EARTH_PI_ / 180.0)
#define MK_EARTH_E2_ (MK_WGS84_F * (2.0 - MK_WGS84_F))

/* Reducing in degrees first gives exact zeros on all four axes and keeps
   low bits of the distance from a pole or the antimeridian. */
static inline void mk_earth_sincos_(double deg, double *s, double *c)
{
    int q;
    const double angle = remquo(deg, 90.0, &q) * MK_EARTH_RAD_;
    const double x = sin(angle), y = cos(angle);
    switch ((q % 4 + 4) % 4) {
    case 0: *s = x;  *c = y;  break;
    case 1: *s = y;  *c = -x; break;
    case 2: *s = -x; *c = -y; break;
    default:*s = -y; *c = x;  break;
    }
}

static inline int mk_earth_store_(mk_v3 value, mk_v3 *out)
{
    if (!out || !isfinite(value.x) || !isfinite(value.y) || !isfinite(value.z)) return -1;
    *out = value;
    return 0;
}

static inline int mk_earth_ecef(mk_geodetic point, mk_v3 *out)
{
    if (!out || !(fabs(point.lat_deg) <= 90) || !isfinite(point.lon_deg) || !isfinite(point.height_m))
        return -1;
    double sp, cp, sl, cl;
    mk_earth_sincos_(point.lat_deg, &sp, &cp);
    mk_earth_sincos_(point.lon_deg, &sl, &cl);
    const double n = MK_WGS84_A / sqrt(1.0 - MK_EARTH_E2_ * sp * sp);
    const double p = (n + point.height_m) * cp;
#if defined(MK_MUTATE) && MK_MUTATE == 3840
    const double nz = n;
#else
    const double b = MK_WGS84_A * (1.0 - MK_WGS84_F);
    const double nz = cp == 0 ? b : (1.0 - MK_EARTH_E2_) * n;
#endif
    return mk_earth_store_((mk_v3){p * cl, p * sl, (nz + point.height_m) * sp}, out);
}

/* On the meridian ellipse write the foot as (a cos u, b sin u). Orthogonality
   of point-foot to the tangent gives cos u=p/(v+d), sin u=q/v for d=a e^2,
   q=(b/a)|z|. Their squared sum decreases with v. The limits below enclose
   its unit crossing. Comparing sin u to sqrt((1-cos u)(1+cos u)) keeps the
   sign even at the rim of the focal disk, where cos u can round to one. */
static inline int mk_earth_geodetic(mk_v3 xyz, mk_geodetic *out)
{
    if (!out || !isfinite(xyz.x) || !isfinite(xyz.y) || !isfinite(xyz.z)) return -1;
    const double p = hypot(xyz.x, xyz.y), z = fabs(xyz.z);
    const double k = 1.0 - MK_WGS84_F, b = k * MK_WGS84_A, d = MK_WGS84_A * MK_EARTH_E2_;
    if (!isfinite(p)) return -1;
    double lon = p == 0 ? 0 : atan2(xyz.y, xyz.x) / MK_EARTH_RAD_;
    if (lon == 180) lon = -180;
    if (p == 0) {
        *out = (mk_geodetic){xyz.z < 0 ? -90.0 : 90.0, lon, z - b};
        return 0;
    }
    if (z == 0 && p >= d) {
        *out = (mk_geodetic){0, lon, p - MK_WGS84_A};
        return 0;
    }
    double su, cu;
    if (z == 0) {
        cu = p / d;
        su = sqrt(((d - p) / d) * (1.0 + cu));
    } else {
        const double q = k * z;
        double lo = fmax(q, p - d), hi = hypot(p, q);
        if (!isfinite(hi)) return -1;
        /* Geometric bisection spans the full range of exponents in at most
           12 steps; ordinary bisection finishes the 53-bit significand. */
        for (int i = 0; i < 70; ++i) {
            const double v = hi * 0.5 > lo ? sqrt(lo) * sqrt(hi) : lo + (hi - lo) * 0.5;
            if (!(v > lo && v < hi)) break;
            const double divisor = v + d, c = p / divisor;
            const double vertical = sqrt((v - (p - d)) / divisor) * sqrt(1.0 + c);
            if (q / v > vertical) lo = v;
            else hi = v;
        }
        const double v = lo + (hi - lo) * 0.5;
        cu = p / (v + d);
        su = p < d ? sqrt((v - (p - d)) / (v + d)) * sqrt(1.0 + cu) : q / v;
        const double norm = hypot(cu, su);
        cu /= norm;
        su /= norm;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3841
    const double xnormal = cu;
#else
    const double xnormal = k * cu;
#endif
    const double norm = hypot(su, xnormal), sp = su / norm, cp = xnormal / norm;
    const double h = (p - MK_WGS84_A * cu) * cp + (z - b * su) * sp;
    if (!isfinite(h)) return -1;
    const double lat = atan2(su, xnormal) / MK_EARTH_RAD_;
    *out = (mk_geodetic){xyz.z < 0 ? -lat : lat, lon, h};
    return 0;
}

static inline int mk_earth_frame_init(mk_geodetic origin, mk_enu_frame *out)
{
    mk_enu_frame frame;
    if (!out || mk_earth_ecef(origin, &frame.origin) != 0) return -1;
    double sp, cp, sl, cl;
    mk_earth_sincos_(origin.lat_deg, &sp, &cp);
    mk_earth_sincos_(origin.lon_deg, &sl, &cl);
#if defined(MK_MUTATE) && MK_MUTATE == 3842
    frame.east = (mk_v3){sl, cl, 0};
#else
    frame.east = (mk_v3){-sl, cl, 0};
#endif
    frame.north = (mk_v3){-sp * cl, -sp * sl, cp};
    frame.up = (mk_v3){cp * cl, cp * sl, sp};
    *out = frame;
    return 0;
}

static inline int mk_earth_to_enu(const mk_enu_frame *frame, mk_v3 ecef, mk_v3 *out)
{
    if (!frame) return -1;
    const mk_v3 d = mk_v3_sub(ecef, frame->origin);
    return mk_earth_store_((mk_v3){mk_v3_dot(d, frame->east), mk_v3_dot(d, frame->north),
                                    mk_v3_dot(d, frame->up)}, out);
}

static inline int mk_earth_from_enu(const mk_enu_frame *frame, mk_v3 enu, mk_v3 *out)
{
    if (!frame) return -1;
    mk_v3 d = mk_v3_mad(mk_v3_scale(frame->east, enu.x), frame->north, enu.y);
#if !(defined(MK_MUTATE) && MK_MUTATE == 3843)
    d = mk_v3_mad(d, frame->up, enu.z);
#endif
    return mk_earth_store_(mk_v3_add(frame->origin, d), out);
}

static inline double mk_earth_bearing_(double east, double north)
{
    double angle = atan2(east, north) / MK_EARTH_RAD_;
    if (angle < 0) angle += 360.0;
    return angle == 0 || angle == 360.0 ? 0.0 : angle;
}

/* Vincenty (1975), pp. 89-90, equations (3)-(6), (10)-(11), (13)-(21).
   Solve for the longitude on the auxiliary sphere. Distance is an elliptic
   integral along its great circle; these are Vincenty's unabridged series. */
static inline int mk_earth_geodesic(double lat1, double lon1, double lat2, double lon2,
                                     mk_geodesic_result *out)
{
    if (!out || !(fabs(lat1) <= 90 && fabs(lat2) <= 90) || !isfinite(lon1) || !isfinite(lon2))
        return -1;
    lon1 = remainder(lon1, 360.0);
    lon2 = remainder(lon2, 360.0);
    double delta = lon2 - lon1;
    if (delta > 180) delta = (lon2 - 180.0) - (lon1 + 180.0);
    else if (delta < -180) delta = (lon2 + 180.0) + (180.0 - lon1);
    if (lat1 == lat2 && (delta == 0 || fabs(lat1) == 90)) {
        *out = (mk_geodesic_result){0, 0, 0};
        return 0;
    }
    if (lat1 == -lat2 && (fabs(delta) == 180 || fabs(lat1) == 90)) return -2;
    const double f = MK_WGS84_F, k = 1.0 - f, L = delta * MK_EARTH_RAD_;
    double sp1, cp1, sp2, cp2;
    mk_earth_sincos_(lat1, &sp1, &cp1);
    mk_earth_sincos_(lat2, &sp2, &cp2);
    const double n1 = hypot(k * sp1, cp1), n2 = hypot(k * sp2, cp2);
    const double s1 = k * sp1 / n1, c1 = cp1 / n1, s2 = k * sp2 / n2, c2 = cp2 / n2;
    double sd, cd;
    mk_earth_sincos_(lat2 - lat1, &sd, &cd);
    const double sin_diff = k * sd / (n1 * n2);
    double lambda = L, az1_north, az2_north, sl, ss, cs, sigma, ca2, cm;
    for (int i = 0; ; ++i) {
        sl = fabs(lambda) == MK_EARTH_PI_ ? copysign(0.0, lambda) : sin(lambda);
        const double cl = cos(lambda);
        if (cl >= 0) {
            const double half = sin(0.5 * lambda), chord = 2.0 * half * half;
            az1_north = sin_diff + s1 * c2 * chord;
            az2_north = sin_diff - c1 * s2 * chord;
        } else {
            az1_north = c1 * s2 - s1 * c2 * cl;
            az2_north = c1 * s2 * cl - s1 * c2;
        }
        ss = hypot(c2 * sl, az1_north);
        cs = s1 * s2 + c1 * c2 * cl;
        if (ss == 0) return -2;
        sigma = atan2(ss, cs);
        const double sa = c1 * (c2 * sl / ss), v = c1 * (az1_north / ss);
        ca2 = s1 * s1 + v * v;
        cm = ca2 == 0 ? 0 : cs - 2.0 * s1 * s2 / ca2;
        const double C = f * ca2 * (4.0 + f * (4.0 - 3.0 * ca2)) / 16.0;
        const double next = L + (1.0 - C) * f * sa * (sigma + C * ss * (cm + C * cs * (2.0 * cm * cm - 1.0)));
        if (fabs(next - lambda) <= 2.0 * DBL_EPSILON * fabs(lambda)) break;
        if (fabs(next) > MK_EARTH_PI_ || i == 199) {
#if defined(MK_MUTATE) && MK_MUTATE == 3846
            break;
#else
            return -2;
#endif
        }
        lambda = next;
    }
    const double u2 = ca2 * MK_EARTH_E2_ / (k * k);
    const double A = 1.0 + u2 / 16384.0 * (4096.0 + u2 * (-768.0 + u2 * (320.0 - 175.0 * u2)));
    const double B = u2 / 1024.0 * (256.0 + u2 * (-128.0 + u2 * (74.0 - 47.0 * u2)));
    const double cm2 = cm * cm;
    const double corr = B * ss * (cm + B / 4.0 * (cs * (-1.0 + 2.0 * cm2) -
                              B / 6.0 * cm * (-3.0 + 4.0 * ss * ss) * (-3.0 + 4.0 * cm2)));
#if defined(MK_MUTATE) && MK_MUTATE == 3844
    const double distance = MK_WGS84_A * A * (sigma - corr);
#else
    const double distance = k * MK_WGS84_A * A * (sigma - corr);
#endif
    const double az1 = mk_earth_bearing_(c2 * sl, az1_north);
#if defined(MK_MUTATE) && MK_MUTATE == 3845
    const double az2 = mk_earth_bearing_(c1 * sl, -az2_north);
#else
    const double az2 = mk_earth_bearing_(c1 * sl, az2_north);
#endif
    if (!isfinite(distance) || !isfinite(az1) || !isfinite(az2)) return -2;
    *out = (mk_geodesic_result){distance, az1, az2};
    return 0;
}

#undef MK_EARTH_PI_
#undef MK_EARTH_RAD_
#undef MK_EARTH_E2_
#endif
