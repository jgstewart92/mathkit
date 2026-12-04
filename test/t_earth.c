/* WGS 84 station coordinates, independent meridian ellipse geometry, local
   frames, and Vincenty's inverse against two published WGS 84 geodesics. */
#include "../include/mk_earth.h"
#include "t.h"
#include <string.h>

/* NGA.STND.0036_1.0.0_WGS84 (2014), pp. 2-6 and 2-7, Tables 2.2 and 2.3.
   The Cartesian coordinates and ellipsoid heights are printed to 1 mm and
   angles to 1e-8 deg, so these rounded tables can differ by over 1 mm. */
static const struct { mk_geodetic point; mk_v3 xyz; } stations[] = {
    {{38.80293817, 255.47540411, 1911.778}, {-1248599.695, -4819441.002, 3976490.117}},
    {{-7.95132931, 345.58786964, 106.281}, {6118523.866, -1572350.772, -876463.909}},
    {{-7.26984216, 72.37092367, -64.371}, {1916196.855, 6029998.797, -801737.183}},
    {{8.72250188, 167.73052378, 39.652}, {-6160884.028, 1339852.169, 960843.154}}
};

static double station_error(void)
{
    double worst = 0;
    for (size_t i = 0; i < sizeof stations / sizeof stations[0]; ++i) {
        mk_v3 v;
        if (mk_earth_ecef(stations[i].point, &v) != 0) return (double)INFINITY;
        worst = fmax(worst, mk_v3_dist(v, stations[i].xyz));
    }
    return worst;
}

/* Parameterize the surface by reduced latitude, add height along the unit
   normal from the gradient of its defining quadratic, then rotate about Z. */
static mk_v3 ellipse_point(long double lat_deg, long double lon_deg, long double height)
{
    const long double rad = acosl(-1.0L) / 180.0L, a = 6378137.0L;
    const long double b = a * (1.0L - 1.0L / 298.257223563L);
    const long double phi = lat_deg * rad;
    const long double beta = atan2l(b * sinl(phi), a * cosl(phi));
    const long double c = cosl(beta), s = sinl(beta);
    const long double len = hypotl(c / a, s / b);
    const long double p = a * c + height * (c / a) / len;
    const long double z = b * s + height * (s / b) / len;
    return (mk_v3){(double)(p * cosl(lon_deg * rad)), (double)(p * sinl(lon_deg * rad)), (double)z};
}

static int inverse_grid(double *max_lat, double *max_lon, double *max_h)
{
    static const double lat[] = {-89.999999999, -72, -28.125, -0.0000001, 0, 0.125, 44.75, 85, 89.999999999};
    static const double lon[] = {-179.999999999, -70.25, 0, 127.5, 180};
    static const double h[] = {-6000000, -350, 0, 1000, 42000000};
    *max_lat = *max_lon = *max_h = 0;
    for (size_t i = 0; i < sizeof lat / sizeof lat[0]; ++i)
        for (size_t j = 0; j < sizeof lon / sizeof lon[0]; ++j)
            for (size_t m = 0; m < sizeof h / sizeof h[0]; ++m) {
                mk_geodetic out;
                const mk_v3 v = ellipse_point(lat[i], lon[j], h[m]);
                if (mk_earth_geodetic(v, &out) != 0) return 0;
                *max_lat = fmax(*max_lat, fabs(lat[i] - out.lat_deg));
                *max_lon = fmax(*max_lon, fabs(remainder(lon[j] - out.lon_deg, 360.0)));
                *max_h = fmax(*max_h, fabs(h[m] - out.height_m));
            }
    return *max_lat < 1e-12 && *max_lon < 1e-12 && *max_h < 5e-8;
}

static int deep_points(void)
{
    const double d = MK_WGS84_A * MK_WGS84_F * (2.0 - MK_WGS84_F);
    const mk_v3 p[] = {{0, 0, 0}, {0, 0, -17000}, {d / 2, 0, 0}, {d / 2, 0, -0x1p-1074},
                       {d, 0, 0.001}, {d + 5, 0, -0.001}, {d - 5, 0, 0.001}};
    for (size_t i = 0; i < sizeof p / sizeof p[0]; ++i) {
        mk_geodetic g;
        mk_v3 v;
        if (mk_earth_geodetic(p[i], &g) || mk_earth_ecef(g, &v) || mk_v3_dist(p[i], v) > 4e-9)
            return 0;
        if (i == 0 && !(g.lat_deg == 90 && g.lon_deg == 0)) return 0;
        if (i == 1 && !(g.lat_deg == -90 && g.lon_deg == 0)) return 0;
        if (i == 2 && !(g.lat_deg > 60)) return 0;
        if (i == 3 && !(g.lat_deg < -60)) return 0;
    }
    mk_geodetic seam;
    return mk_earth_geodetic((mk_v3){-MK_WGS84_A, 0, 0}, &seam) == 0 &&
           seam.lat_deg == 0 && seam.lon_deg == -180 && seam.height_m == 0;
}

static int frame_axes(void)
{
    mk_enu_frame frame;
    mk_v3 enu;
    if (mk_earth_frame_init((mk_geodetic){0, 90, 300}, &frame) ||
        mk_earth_to_enu(&frame, (mk_v3){-2, 6378440, 5}, &enu)) return 0;
    if (!(enu.x == 2 && enu.y == 5 && enu.z == 3)) return 0;
    if (mk_earth_frame_init((mk_geodetic){90, 90, 0}, &frame)) return 0;
    if (!(frame.north.x == 0 && frame.north.y == -1 && frame.up.z == 1)) return 0;
    if (mk_earth_frame_init((mk_geodetic){-33.5, 151, 43}, &frame)) return 0;
    return mk_v3_dist(mk_v3_cross(frame.east, frame.north), frame.up) < 5e-16 &&
           fabs(mk_v3_dot(frame.up, frame.north)) < 5e-16;
}

static int frame_round_trip(void)
{
    mk_enu_frame frame;
    mk_v3 local = {32, -15, 8.25}, xyz, back;
    if (mk_earth_frame_init((mk_geodetic){-33.5, 151.25, -30}, &frame) ||
        mk_earth_from_enu(&frame, local, &xyz) || mk_earth_to_enu(&frame, xyz, &back) ||
        mk_v3_dist(local, back) > 1e-9) return 0;
    const mk_enu_frame saved = frame;
    const mk_v3 invalid = {(double)NAN, 1, 2}, kept = back;
    mk_geodetic g = {12, 23, 34}, before = g;
    if (mk_earth_from_enu(&frame, invalid, &back) != -1 ||
        mk_earth_to_enu(&frame, invalid, &back) != -1 ||
        mk_earth_to_enu(NULL, xyz, &back) != -1 ||
        mk_earth_ecef((mk_geodetic){91, 0, 4}, &back) != -1 ||
        mk_earth_ecef((mk_geodetic){0, (double)INFINITY, 4}, &back) != -1 ||
        mk_earth_ecef(g, NULL) != -1 || mk_earth_geodetic(invalid, &g) != -1 ||
        mk_earth_geodetic((mk_v3){DBL_MAX, DBL_MAX, DBL_MAX}, &g) != -1 ||
        mk_earth_frame_init((mk_geodetic){(double)NAN, 0, 0}, &frame) != -1) return 0;
    return !memcmp(&frame, &saved, sizeof frame) && !memcmp(&back, &kept, sizeof back) &&
           !memcmp(&g, &before, sizeof g);
}

/* Karney (2013), Tables 2 and 3, author preprint pp. 4 and 7. Table 2
   specifies a 10,000 km direct journey. Recover its length and both azimuths
   from the endpoints. Table 3 is a 4.944208 m survey line. */
static int published_geodesics(mk_geodesic_result *far, mk_geodesic_result *near)
{
    return mk_earth_geodesic(40, 0, 41.79331020506, 137.84490004377, far) == 0 &&
           mk_earth_geodesic(-30.12345, 0, -30.12344, 0.00005, near) == 0;
}

static int distances(void)
{
    mk_geodesic_result far, near, equator, meridian;
    const double equatorial_arc = MK_WGS84_A * T_PI / 90.0;
    if (!published_geodesics(&far, &near) || fabs(far.distance_m - 1e7) >= 0.001 ||
        fabs(near.distance_m - 4.944208) >= 1e-6 ||
        mk_earth_geodesic(0, 179, 0, -179, &equator) || fabs(equator.distance_m - equatorial_arc) >= 1e-6 ||
        mk_earth_geodesic(0, 31, 90, -42, &meridian)) return 0;
    /* Integrate the parametric ellipse speed from equator to pole. */
    long double length = 0;
    const long double step = acosl(-1.0L) / (2 * 1024), k = 1.0L - 1.0L / 298.257223563L;
    for (int i = 0; i <= 1024; ++i) {
        const long double beta = i * step;
        const int w = i == 0 || i == 1024 ? 1 : (i % 2 ? 4 : 2);
        length += w * hypotl(sinl(beta), k * cosl(beta));
    }
    return fabsl(6378137.0L * length * step / 3.0L - (long double)meridian.distance_m) < 0.001L;
}

static int bearings(void)
{
    mk_geodesic_result far, near, reverse, polar;
    return published_geodesics(&far, &near) &&
           fabs(far.azimuth1_deg - 30) < 2e-8 && fabs(far.azimuth2_deg - 149.09016931807) < 2e-8 &&
           fabs(near.azimuth1_deg - 77.04353354237) < 1e-7 && fabs(near.azimuth2_deg - 77.04350844913) < 1e-7 &&
           mk_earth_geodesic(41.79331020506, 137.84490004377, 40, 360, &reverse) == 0 &&
           fabs(reverse.azimuth1_deg - far.azimuth2_deg - 180) < 2e-8 &&
           fabs(reverse.azimuth2_deg - far.azimuth1_deg - 180) < 2e-8 &&
           mk_earth_geodesic(90, 0, 0, 90, &polar) == 0 && fabs(polar.azimuth1_deg - 90) < 1e-12 &&
           fabs(polar.azimuth2_deg - 180) < 1e-12;
}

static int geodesic_limits(void)
{
    const double cases[][4] = {{0, 0, 0, 180}, {22, -140, -22, 40}, {90, 99, -90, 0},
                                {-30, 0, 29.9, 179.8}, {0, 0, 0.5, 179.7}};
    mk_geodesic_result r = {23, 42, -15}, saved = r;
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
        const double *p = cases[i];
        if (mk_earth_geodesic(p[0], p[1], p[2], p[3], &r) != -2 || memcmp(&r, &saved, sizeof r))
            return 0;
    }
    if (mk_earth_geodesic(91, 0, 0, 120, &r) != -1 ||
        mk_earth_geodesic(1, 0, 1, (double)NAN, &r) != -1 || memcmp(&r, &saved, sizeof r) ||
        mk_earth_geodesic(1, 0, 1, 0, NULL) != -1) return 0;
    if (mk_earth_geodesic(90, 123, 90, -40, &r) || r.distance_m || r.azimuth1_deg || r.azimuth2_deg) return 0;
    if (mk_earth_geodesic(10, -180, 10, 180, &r) || r.distance_m || r.azimuth1_deg || r.azimuth2_deg) return 0;
    return mk_earth_geodesic(0, 178, 0, 0, &r) == 0 &&
           fabs(r.distance_m - MK_WGS84_A * (178 * T_PI / 180)) < 1e-6;
}

int main(void)
{
    double lat, lon, h;
    CHECK(station_error() < 0.002, "earth WGS 84 stations match both published coordinate tables");
    CHECK(inverse_grid(&lat, &lon, &h) && deep_points(), "earth inverse spans buried, orbital, polar and focal-disk points");
    CHECK(frame_axes(), "earth ENU axes follow east, north and the ellipsoid normal");
    CHECK(frame_round_trip(), "earth local frame round trip and untouched outputs on refusal");
    CHECK(distances(), "earth ellipsoid lengths on long, short, equatorial and polar paths");
    CHECK(bearings(), "earth initial and arrival bearings in both directions");
    CHECK(geodesic_limits(), "earth coincident points and stated antipodal refusals");
    return wrong;
}
