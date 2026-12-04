/* NGA (2006), UTM and UPS Coordinates, pp. 4-5; Clynch (2003), UTM and
   UPS, p. 6. The longer reference series below is calculated from the
   WGS 84 meridian arc, independently of the sixth-order coefficients. */
#include "../include/mk_utm.h"
#include "t.h"
#include <string.h>

enum { harmonics = 12, samples = 128 };
typedef struct { long double radius, alpha[harmonics]; } reference;
typedef struct {
    int forwards, inverses, roundtrips;
    long double forward, inverse, roundtrip;
} errors;

/* Integrate the meridian radius a(1-e^2)/(1-e^2 sin(phi)^2)^(3/2).
   Expand the denominator and integrate sin(phi)^(2k) by parts. For WGS 84
   the first omitted binomial term is below 1e-33 times the leading term. */
static long double arc(long double phi, long double e2)
{
    const long double s = sinl(phi), c = cosl(phi);
    long double integral = phi, power = s, weight = 1.0L, sum = phi;
    for (int k = 1; k <= 16; ++k) {
        integral = ((2*k-1)*integral-power*c)/(2*k);
        weight *= e2*(2*k+1)/(2*k);
        sum += weight*integral;
        power *= s*s;
    }
    return 6378137.0L*(1.0L-e2)*sum;
}

static long double conformal_psi(long double phi, long double e)
{
    const long double s = sinl(phi);
    return atanhl(s)-e*atanhl(e*s);
}

/* Along the central meridian the exact northing has constant scale:
   the rectifying latitude mu is the meridian arc divided by its mean
   radius. Extract the sine coefficients of mu-chi at equally spaced
   conformal latitudes chi, without using any production coefficients. */
static reference make_reference(void)
{
    reference r = {0};
    const long double halfpi = acosl(-1.0L)/2, f = 1.0L/298.257223563L;
    const long double e2 = f*(2.0L-f), e = sqrtl(e2);
    r.radius = arc(halfpi, e2)/halfpi;
    for (int i = 0; i < samples; ++i) {
        const long double chi = halfpi*(i+0.5L)/samples, target = asinhl(tanl(chi));
        long double lo = 0, hi = halfpi;
        for (int k = 0; k < 70; ++k) {
            const long double mid = (lo+hi)/2;
            if (conformal_psi(mid,e) < target) lo = mid;
            else hi = mid;
        }
        const long double diff = arc((lo+hi)/2,e2)/r.radius-chi;
        for (int j = 1; j <= harmonics; ++j)
            r.alpha[j-1] += (2.0L/samples)*diff*sinl((2*j)*chi);
    }
    return r;
}

static void project(const reference *r, double latitude, double offset,
                    long double *east, long double *north)
{
    const long double rad = acosl(-1.0L)/180, f = 1.0L/298.257223563L;
    const long double psi = conformal_psi(latitude*rad,sqrtl(f*(2-f))), lam = offset*rad;
    const long double xi = atan2l(sinhl(psi),cosl(lam)), eta = atanhl(sinl(lam)/coshl(psi));
    long double x = eta, y = xi;
    for (int j = 1; j <= harmonics; ++j) {
        const long double u = (2*j)*xi, v = (2*j)*eta;
        x += r->alpha[j-1]*cosl(u)*sinhl(v);
        y += r->alpha[j-1]*sinl(u)*coshl(v);
    }
    *east = 500000 + 0.9996L*r->radius*x;
    *north = (latitude < 0 ? 10000000 : 0) + 0.9996L*r->radius*y;
}

/* First-order physical distance between nearby latitudes and longitudes.
   M and N are the ellipsoid's meridional and prime vertical radii. */
static long double separation(double lat, double lon, double lat2, double lon2)
{
    const long double rad = acosl(-1.0L)/180, f = 1.0L/298.257223563L, e2 = f*(2-f);
    const long double phi = lat*rad, s = sinl(phi), d = 1-e2*s*s;
    const long double n = 6378137.0L/sqrtl(d), m = n*(1-e2)/d;
    return hypotl(m*rad*((long double)lat2-lat),
                  n*cosl(phi)*rad*remainderl((long double)lon2-lon,360.0L));
}

static errors measure(void)
{
    reference r = make_reference();
    errors e = {0};
    for (int i = 0; i <= 164; ++i) for (int j = 0; j <= 24; ++j) {
        const int zone = 1+(19*i+7*j)%60;
        const double lat = i-80, delta = (j-12)*0.5;
        const double lon = remainder((6*zone-183)+delta,360.0);
        long double east, north;
        project(&r,lat,delta,&east,&north);
        mk_utm_point p;
        double recovered_lat, recovered_lon;
        if (mk_utm_forward(lat,lon,zone,&p) == 0 && p.zone == zone && p.south == (lat < 0)) {
            const long double fe = hypotl(p.easting-east,p.northing-north);
            if (isfinite(fe)) {
                e.forward = fmaxl(e.forward,fe);
                ++e.forwards;
            }
            if (mk_utm_inverse(p,&recovered_lat,&recovered_lon) == 0) {
                const long double te = separation(lat,lon,recovered_lat,recovered_lon);
                if (isfinite(te)) {
                    e.roundtrip = fmaxl(e.roundtrip,te);
                    ++e.roundtrips;
                }
            }
        }
        mk_utm_point ref = {zone,lat < 0,(double)east,(double)north};
        if (mk_utm_inverse(ref,&recovered_lat,&recovered_lon) == 0) {
            const long double ie = separation(lat,lon,recovered_lat,recovered_lon);
            if (isfinite(ie)) {
                e.inverse = fmaxl(e.inverse,ie);
                ++e.inverses;
            }
        }
    }
    return e;
}

static int published(void)
{
    /* Complete WGS 84 central-meridian table from Clynch p. 6, and
       NGA's whole-metre example at 38 N, 92 W. */
    const double rows[][4] = {
        {84,-93,500000,9328094}, {80,-93,500000,8881586},
        {45,-93,500000,4982950}, {0,-93,500000,0},
        {-45,-93,500000,5017050}, {-80,-93,500000,1118414},
        {38,-92,587798,4206287}
    };
    for (size_t i = 0; i < sizeof rows/sizeof *rows; ++i) {
        mk_utm_point p;
        if (mk_utm_forward(rows[i][0],rows[i][1],0,&p) || p.zone != 15 ||
            p.south != (rows[i][0] < 0) || round(p.easting) != rows[i][2] ||
            round(p.northing) != rows[i][3]) return 0;
    }
    return 1;
}

static int zones(void)
{
    /* NGA.STND.0037, Tables 3 and 6-8, including each widened band seam. */
    const double cases[][3] = {
        {0,-180,1},{0,180,1},{0,-0x1p-1074,30},{0,0,31},
        {55.999999,3,31},{56,2.999999,31},{56,3,32},{63.999999,6,32},
        {60,11.999999,32},{60,12,33},{64,3,31},
        {71.999999,9,32},{72,0,31},{72,8.999999,31},{72,9,33},
        {84,20.999999,33},{84,21,35},{76,32.999999,35},{76,33,37},
        {76,41.999999,37},{76,42,38}
    };
    for (size_t i = 0; i < sizeof cases/sizeof *cases; ++i) {
        mk_utm_point p;
        if (mk_utm_forward(cases[i][0],cases[i][1],0,&p) || p.zone != (int)cases[i][2]) return 0;
    }
    for (int z = 1; z <= 60; ++z) {
        mk_utm_point p;
        double lat, lon;
        if (mk_utm_forward(0,6*z-183,0,&p) || p.zone != z || p.south != 0 ||
            p.easting != 500000 || p.northing != 0) return 0;
        p.south = 1;
        p.northing = 10000000;
        if (mk_utm_inverse(p,&lat,&lon) || lat != 0 || lon != 6*z-183) return 0;
    }
    return 1;
}

static int refusals(void)
{
    mk_utm_point p = {31,0,500000,0};
    unsigned char before[sizeof p];
    memcpy(before,&p,sizeof p);
    const double bad[][3] = {{NAN,0,0},{-80.01,0,0},{84.01,0,0},{0,INFINITY,0},
                             {20,181,0},{20,-182,0},{0,0,61},{0,0,-1},{10,9.001,31}};
    for (size_t i = 0; i < sizeof bad/sizeof *bad; ++i)
        if (mk_utm_forward(bad[i][0],bad[i][1],(int)bad[i][2],&p) != -1 ||
            memcmp(before,&p,sizeof p)) return 0;
    double lat = 8, lon = 9;
    if (mk_utm_forward(0,3,31,NULL) != -1 || mk_utm_inverse(p,NULL,&lon) != -1 ||
        mk_utm_inverse(p,&lat,NULL) != -1 || mk_utm_inverse(p,&lat,&lat) != -1 ||
        lat != 8 || lon != 9) return 0;
    const mk_utm_point invalid[] = {{0,0,500000,0},{61,1,500000,0},{1,2,500000,0},
        {1,1,500000,-1},{1,0,500000,10000001},{1,0,500000,9900000},
        {1,1,500000,200000},{31,0,2000000,1000},{31,0,DBL_MAX,1000},
        {1,0,NAN,0},{1,0,500000,NAN}};
    for (size_t i = 0; i < sizeof invalid/sizeof *invalid; ++i)
        if (mk_utm_inverse(invalid[i],&lat,&lon) != -1 || lat != 8 || lon != 9) return 0;
    return 1;
}

int main(void)
{
    CHECK(published(), "WGS 84 UTM published coordinates round to the seven printed metre pairs");
    errors e = measure();
    CHECK(e.forwards == 4125 && e.forward < 0.001L,
          "UTM forward agrees with twelve independently derived harmonics within 1 mm at 4125 points");
    CHECK(e.inverses == 4125 && e.roundtrips == 4125 && e.inverse < 0.001L && e.roundtrip < 0.001L,
          "UTM inverse and round trip recover ground positions within 1 mm at 4125 points");
    CHECK(zones(), "all sixty UTM origins, the dateline and the Norway and Svalbard zone edges");
    CHECK(refusals(), "UTM refuses invalid positions, hemispheres, zones and output storage atomically");
    return wrong;
}
