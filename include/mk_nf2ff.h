/* mathkit: frequency-domain radiation from a closed rectangular surface in a homogeneous lossless exterior.
   Peak phasors have time factor exp(+i omega t). Keeping the exterior field and setting the interior to zero
   gives surface currents J = n x H, M = -n x E. The outgoing Green function gives the Fourier weight
   exp(+i k s.r') and F = i k/(4 pi) [s x Mhat - eta (Jhat - s(s.Jhat))] in observation direction s.
   E(r s) = exp(-i k r) F/r + O(r^-2). All calls use caller-owned storage and a fixed summation order. */
#ifndef MK_NF2FF_H
#define MK_NF2FF_H
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stddef.h>

#define MK_NF2FF_PI 3.14159265358979323846

typedef struct { size_t n; const double *x, *w; } mk_nf2ff_axis; /* coordinates (m), optional quadrature weights (m) */
typedef struct { double complex eu, ev, hu, hv; } mk_nf2ff_sample; /* V/m and A/m, collocated in space and time */
typedef struct {
    double plane;            /* coordinate along the face normal axis, metres */
    mk_nf2ff_axis u, v;      /* +y,+z on x faces; +z,+x on y faces; +x,+y on z faces, on either side */
    const mk_nf2ff_sample *sample; /* index iv*u.n + iu */
} mk_nf2ff_face;
typedef struct { double complex theta, phi; } mk_nf2ff_field; /* components of F, in volts */

/* Moments of t^p exp(i z t) on [0,1], p=0..degree. Integration by parts is contractive for |z| >= degree.
   Use the integrated exponential series for small phase, including z=0, to avoid cancellation there. */
static inline void mk_nf2ff_moments_(double z, int degree, double complex *moment)
{
    const double complex iz = (double complex)I * z;
    if (fabs(z) >= 5) {
        const double complex end = cos(z) + (double complex)I * sin(z);
        moment[0] = (end - 1.0) / iz;
        for (int p = 1; p <= degree; ++p) {
            moment[p] = (end - p * moment[p-1]) / iz;
#if defined(MK_MUTATE) && MK_MUTATE == 2272
            moment[p] = end / iz;
#endif
        }
    } else {
        for (int p = 0; p <= degree; ++p) moment[p] = 1.0 / (p+1);
        double complex term = 1;
        for (int r = 1; r <= 64; ++r) {
            term *= iz / r;
            for (int p = 0; p <= degree; ++p) moment[p] += term / (p+r+1);
#if defined(MK_MUTATE) && MK_MUTATE == 2273
            if (r == 1) break;
#endif
            if (cabs(term) <= DBL_EPSILON) break;
        }
    }
}

/* Complex line weights for the integral of f(x) exp(i wave*x) dx. With a.w == NULL, the coordinates include both
   ends. On each interval integrate the local Lagrange interpolant of the measured f (up to six nodes) against the
   known exponential. With explicit line weights, use the caller's quadrature, e.g. cell centres and cell widths.
   out[a.n] is disjoint from the inputs. Returns -1 on an empty rule, too few interpolation nodes, nonfinite wave,
   coordinates or weights, or nonincreasing interpolation nodes. Coordinate differences and phases must fit double. */
static inline int mk_nf2ff_weights(mk_nf2ff_axis a, double wave, double complex *out)
{
    if (!isfinite(wave) || a.n == 0 || (!a.w && a.n < 2)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2250
        return 0;
#else
        return -1;
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2257
    wave = -wave;
#endif
    for (size_t i = 0; i < a.n; ++i) {
        if (!isfinite(a.x[i]) || (a.w ? !isfinite(a.w[i]) : (i && !(a.x[i] > a.x[i-1])))) {
#if defined(MK_MUTATE) && MK_MUTATE == 2251
            return 0;
#else
            return -1;
#endif
        }
        out[i] = 0;
        if (a.w) {
            double phase = wave * a.x[i];
            double w = a.w[i];
#if defined(MK_MUTATE) && MK_MUTATE == 2271
            w = 1;
#endif
            out[i] = w * (cos(phase) + (double complex)I * sin(phase));
        }
    }
    if (a.w) return 0;
    size_t m = a.n < 6 ? a.n : 6;
#if defined(MK_MUTATE) && MK_MUTATE == 2252
    if (m > 3) m = 3;
#endif
    for (size_t j = 0; j < a.n - 1; ++j) {
        size_t start = j > 2 ? j - 2 : 0;
        if (start > a.n - m) start = a.n - m;
        const double h = a.x[j+1] - a.x[j];
        double phase = wave * a.x[j];
#if defined(MK_MUTATE) && MK_MUTATE == 2274
        phase = 0;
#endif
        const double complex factor = h * (cos(phase) + (double complex)I * sin(phase));
        double complex moment[6];
        mk_nf2ff_moments_(wave*h, (int)m-1, moment);
        for (size_t i = start; i < start+m; ++i) {
            double poly[6] = {1}; /* cardinal polynomial in t = (x - x[j])/h */
            int degree = 0;
            for (size_t b = start; b < start+m; ++b) {
                if (i == b) continue;
                double den = a.x[i] - a.x[b], c = (a.x[j] - a.x[b])/den, slope = h/den;
                for (int p = ++degree; p > 0; --p) poly[p] = c*poly[p] + slope*poly[p-1];
                poly[0] *= c;
            }
            double complex w = poly[0]*moment[0];
            for (int p = 1; p <= degree; ++p) w += poly[p]*moment[p];
#if defined(MK_MUTATE) && MK_MUTATE == 2253
            w -= poly[degree]*moment[degree];
#endif
            out[i] += factor * w;
        }
    }
    return 0;
}

/* The six faces in order x-, x+, y-, y+, z-, z+ enclose all sources. Each pair of quadrature axes covers its
   entire face. k > 0 is the wave number (rad/m), eta > 0 the wave impedance (ohms). theta is colatitude from
   +z, phi is azimuth from +x toward +y (radians). The phase origin is the origin of the supplied coordinates.
   work holds at least max over faces of (u.n + v.n) double complex entries. An invalid axis gives NaN fields. */
static inline mk_nf2ff_field mk_nf2ff_at(const mk_nf2ff_face face[6], double k, double eta, double theta, double phi,
                                        double complex *work)
{
    const double st = sin(theta), ct = cos(theta), sp = sin(phi), cp = cos(phi);
    const double s[3] = {st * cp, st * sp, ct}, et[3] = {ct * cp, ct * sp, -st}, ep[3] = {-sp, cp, 0};
    double complex j[3] = {0}, m[3] = {0};
    for (int f = 0; f < 6; ++f) {
#if defined(MK_MUTATE) && MK_MUTATE == 2254
        if (f == 5) continue;
#endif
        const mk_nf2ff_face *p = &face[f];
        const int d = f / 2, u = (d + 1) % 3, v = (d + 2) % 3;
        double sign = f % 2 ? 1.0 : -1.0;
#if defined(MK_MUTATE) && MK_MUTATE == 2255
        sign = 1;
#endif
        double complex *wu = work, *wv = work + p->u.n;
        if (mk_nf2ff_weights(p->u, k*s[u], wu) || mk_nf2ff_weights(p->v, k*s[v], wv)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2275
            return (mk_nf2ff_field){0,0};
#else
            return (mk_nf2ff_field){(double)NAN,(double)NAN};
#endif
        }
        double phase = k * s[d] * p->plane;
#if defined(MK_MUTATE) && MK_MUTATE == 2256
        phase = 0;
#endif
        const double complex normal = sign * (cos(phase) + (double complex)I * sin(phase));
        double complex eu = 0, ev = 0, hu = 0, hv = 0;
        for (size_t b = 0; b < p->v.n; ++b) {
            double complex row = normal * wv[b];
#if defined(MK_MUTATE) && MK_MUTATE == 2258
            row = normal;
#endif
            for (size_t a = 0; a < p->u.n; ++a) {
                const double complex w = row * wu[a];
                size_t i = b * p->u.n + a;
#if defined(MK_MUTATE) && MK_MUTATE == 2259
                i = a * p->v.n + b;
#endif
                const mk_nf2ff_sample *h = &p->sample[i];
                eu += w * h->eu;
                ev += w * h->ev;
                hu += w * h->hu;
                hv += w * h->hv;
            }
        }
        j[u] -= hv;
        j[v] += hu;
#if defined(MK_MUTATE) && MK_MUTATE == 2260
        eu = -eu; ev = -ev;
#endif
        m[u] += ev;
        m[v] -= eu;
    }
    double complex ft = 0, fp = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 2261
    eta = 1;
#endif
    for (int d = 0; d < 3; ++d) {
        ft += eta * j[d] * et[d] + m[d] * ep[d];
        fp += eta * j[d] * ep[d] - m[d] * et[d];
    }
    double complex prefactor = -(double complex)I * (k / (4 * MK_NF2FF_PI));
#if defined(MK_MUTATE) && MK_MUTATE == 2262
    prefactor = -prefactor;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2263
    fp = -fp;
#endif
    return (mk_nf2ff_field){prefactor * ft, prefactor * fp};
}

/* Tensor grid of angles. out[it*np + ip] is mk_nf2ff_at(theta[it], phi[ip]). Disjoint output slices can be
   evaluated concurrently with separate work arrays. All array products must fit size_t and the supplied storage. */
static inline void mk_nf2ff_grid(const mk_nf2ff_face face[6], double k, double eta, size_t nt, const double *theta,
                                 size_t np, const double *phi, mk_nf2ff_field *out, double complex *work)
{
    for (size_t it = 0; it < nt; ++it) {
        for (size_t ip = 0; ip < np; ++ip) {
            size_t i = it * np + ip;
#if defined(MK_MUTATE) && MK_MUTATE == 2264
            i = ip * nt + it;
#endif
            out[i] = mk_nf2ff_at(face, k, eta, theta[it], phi[ip], work);
        }
    }
}

/* Radiation intensity U (W/sr) from the time-averaged far-zone Poynting flux of peak phasors. */
static inline double mk_nf2ff_intensity(mk_nf2ff_field f, double eta)
{
    double t = cabs(f.theta), p = cabs(f.phi);
#if defined(MK_MUTATE) && MK_MUTATE == 2265
    p = 0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2266
    return (t*t + p*p) / eta;
#else
    return (t*t + p*p) / (2 * eta);
#endif
}

/* Total radiated power (W). wt integrates sin(theta) dtheta, wp integrates dphi. For a full sphere their sums
   are 2 and 2*pi. Include each azimuth sector once. The field grid has the same layout as mk_nf2ff_grid. */
static inline double mk_nf2ff_power(size_t nt, const double *wt, size_t np, const double *wp,
                                    const mk_nf2ff_field *field, double eta)
{
    double power = 0;
    for (size_t it = 0; it < nt; ++it) {
        double ring = 0;
        for (size_t ip = 0; ip < np; ++ip) {
            double w = wp[ip];
#if defined(MK_MUTATE) && MK_MUTATE == 2267
            w = 1;
#endif
            ring += w * mk_nf2ff_intensity(field[it*np + ip], eta);
        }
        double w = wt[it];
#if defined(MK_MUTATE) && MK_MUTATE == 2268
        w = 1;
#endif
        power += w * ring;
    }
    return power;
}

/* Linear directional gain 4*pi*U/P. Pass accepted input power (W) for gain, mk_nf2ff_power for directivity.
   A nonpositive or nonfinite reference power has no defined normalization. */
static inline double mk_nf2ff_gain(mk_nf2ff_field f, double eta, double power)
{
    if (!(power > 0) || !isfinite(power)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2269
        return 0;
#else
        return (double)NAN;
#endif
    }
    double omega = 4 * MK_NF2FF_PI;
#if defined(MK_MUTATE) && MK_MUTATE == 2270
    omega *= 0.5;
#endif
    return omega * (mk_nf2ff_intensity(f, eta) / power);
}
#endif
