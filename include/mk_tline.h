/* Closed-form transmission-line references, nonmagnetic substrates and ideal ground.
   Coax: Gauss and Ampere give C'=2 pi eps/log(b/a), L'=mu log(b/a)/(2 pi).
   Centered stripline with a sheet conductor: a quarter-section conformal map
   gives C'=4 eps K(k)/K(k'), k=tanh(pi w/(2 b)), b the ground-plane spacing.
   All lengths are in m, frequencies in Hz, impedances in ohms and losses in Np/m. */
#ifndef MK_TLINE_H
#define MK_TLINE_H

#include <float.h>
#include <math.h>

#define MK_TLINE_PI_ 3.14159265358979323846264338327950288
#define MK_TLINE_C_ 299792458.0
#define MK_TLINE_ETA_ 376.730313412

/* Radii of the inner conductor and inner surface of the outer conductor. */
static inline double mk_tline_coax(double a, double b, double er)
{
#if defined(MK_MUTATE) && MK_MUTATE == 2199
    if (a == b && a > 0.0) return 0.0;
#endif
    if (!(a > 0.0 && b > a && er > 0.0) || !isfinite(b) || !isfinite(er))
        return (double)NAN;
    const double gap = (b - a) / a;
    const double lr = isfinite(gap) ? log1p(gap) : log(b) - log(a);
#if defined(MK_MUTATE) && MK_MUTATE == 2180
    return MK_TLINE_ETA_ * lr / (MK_TLINE_PI_ * sqrt(er));
#else
    return (MK_TLINE_ETA_ / (2.0 * MK_TLINE_PI_)) * (lr / sqrt(er));
#endif
}

/* K(k) = pi/[2 AGM(1,k')]. The arithmetic and geometric averages converge
   quadratically. The scaled sum also stops when they straddle adjacent doubles. */
static inline double mk_tline_agm_(double b)
{
    double a = 1.0;
    for (int i = 0; i < 32 && a - b > 2.0 * DBL_EPSILON * a; ++i) {
        const double mean = 0.5 * (a + b);
        b = sqrt(a * b);
        a = mean;
    }
    return 0.5 * (a + b);
}

/* Exact for an infinitesimally thin strip, centered between infinite planes. */
static inline double mk_tline_stripline_sheet(double w, double b, double er)
{
    if (!(w > 0.0 && b > 0.0 && er > 0.0) ||
        !isfinite(w) || !isfinite(b) || !isfinite(er))
        return (double)NAN;
    const double x = (MK_TLINE_PI_ * 0.5) * (w / b);
#if defined(MK_MUTATE) && MK_MUTATE == 2181
    const double scale = 0.5 * MK_TLINE_ETA_ / sqrt(er);
#else
    const double scale = 0.25 * MK_TLINE_ETA_ / sqrt(er);
#endif
    /* sech(x) rounds toward zero for a broad plate. K(k) = x + log(2)
       + O(x exp(-2x)); at x > 20 the omitted relative term is < 1 ulp. */
    if (x > 20.0)
        return scale * (MK_TLINE_PI_ * 0.5 / (x + log(2.0)));
    if (x == 0.0)
        return scale * (2.0 / MK_TLINE_PI_) *
               (log(8.0 / MK_TLINE_PI_) + log(b) - log(w));
    const double k = tanh(x), kp = 1.0 / cosh(x);
    return scale * (mk_tline_agm_(kp) / mk_tline_agm_(k));
}

/* E(sqrt(m)) - mc K(sqrt(m)), with m+mc=1. The AGM gives E/K
   = 1 - m/2 - c1^2 - 2 c2^2 - ... where cj is half the preceding AGM gap. */
static inline double mk_tline_rect_side_(double m, double mc)
{
    if (mc == 0.0) return 1.0;
    double a = 1.0, b = sqrt(mc), d = 0.5 * m, weight = 1.0;
    for (int i = 0; i < 32 && a - b > 2.0 * DBL_EPSILON * a; ++i) {
        const double c = 0.5 * (a - b);
        const double mean = 0.5 * (a + b);
        d -= weight * c * c;
        b = sqrt(a * b);
        a = mean;
        weight *= 2.0;
    }
    return MK_TLINE_PI_ * d / (a + b);
}

/* Logarithmic capacity of a rectangle. Its equivalent cylinder has radius cap:
   an exterior circle map gives short/long = D(m)/D(1-m), cap=long/(4 D(1-m)).
   D(m)=E(sqrt(m))-(1-m)K(sqrt(m)); m is monotone on [0,1/2]. */
static inline double mk_tline_rect_cap_(double w, double t)
{
    const double longer = fmax(w, t);
    const double ratio = fmin(w, t) / longer;
    double lo = 0.0, hi = 0.5;
    for (int i = 0; i < 56; ++i) {
        const double m = 0.5 * (lo + hi);
        if (mk_tline_rect_side_(m, 1.0 - m) < ratio * mk_tline_rect_side_(1.0 - m, m))
            lo = m;
        else
            hi = m;
    }
    const double m = 0.5 * (lo + hi);
    return longer / (4.0 * mk_tline_rect_side_(1.0 - m, m));
}

/* Cohn (1954), pp. 53-54, Eqs. (1)-(6). The sheet result is exact. For a
   rectangle the paper's approximations cover 0 < t/b <= 0.25. The broad-strip
   fringe is that of a semi-infinite electrode. Narrow strips use the exterior
   logarithmic capacity in place of reading the equivalent diameter in Fig. 4. */
static inline double mk_tline_stripline(double w, double b, double t, double er)
{
    if (t == 0.0) return mk_tline_stripline_sheet(w, b, er);
    if (!(w > 0.0 && b > 0.0 && t > 0.0 && t <= 0.25 * b && er > 0.0) ||
        !isfinite(w) || !isfinite(b) || !isfinite(er))
        return (double)NAN;
    const double width = w / (b - t);
    if (width >= 0.35) {
        const double v = t / (b - t);
        /* lim v log(v) = 0 when the ratio underflows. */
        const double fringe = ((2.0 + v) * log(2.0 + v) -
                               (v == 0.0 ? 0.0 : v * log(v))) / MK_TLINE_PI_;
#if defined(MK_MUTATE) && MK_MUTATE == 2182
        (void)fringe;
        return (0.25 * MK_TLINE_ETA_ / sqrt(er)) / width;
#else
        return (0.25 * MK_TLINE_ETA_ / sqrt(er)) / (width + fringe);
#endif
    }
    const double large = fmax(w, t);
    const double cap = mk_tline_rect_cap_(w / large, t / large);
#if defined(MK_MUTATE) && MK_MUTATE == 2183
    const double radius = 2.0 * cap;
#else
    const double radius = cap;
#endif
    const double log_ratio = log(b) - log(large) + log(2.0 / (MK_TLINE_PI_ * radius));
    return (MK_TLINE_ETA_ / (2.0 * MK_TLINE_PI_ * sqrt(er))) * log_ratio;
}

typedef struct { double z0, eps_eff; } mk_tline_mode;

/* The isolated-strip limit of Kirschning and Jansen (1984), Eq. (3);
   their v is the width u for a single strip and a wider argument for even mode. */
static inline double mk_tline_eps_(double u, double er, double *derivative)
{
    const double u2 = u * u, u4 = u2 * u2;
    const double a = 1.0 + log((u4 + u2 / (52.0 * 52.0)) / (u4 + 0.432)) / 49.0 +
                     log1p(pow(u / 18.1, 3.0)) / 18.7;
    const double b = 0.564 * pow((er - 0.9) / (er + 3.0), 0.053);
    const double h = -a * log1p(10.0 / u);
    const double q = exp(h * b);
    if (derivative) {
        const double db = b * 0.053 * (3.9 / (er + 3.0)) / (er - 0.9);
        *derivative = 0.5 * (1.0 + q + (er - 1.0) * q * h * db);
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2184
    return 0.5 * ((er + 1.0) - (er - 1.0) * q);
#else
    return 0.5 * ((er + 1.0) + (er - 1.0) * q);
#endif
}

/* Schneider (1969), Eqs. (16)-(17). Its conventional free-space impedance
   is 120 pi ohms. dZ/du is used in the incremental-inductance loss formula. */
static inline double mk_tline_schneider_air_(double u, double *derivative)
{
    if (u <= 1.0) {
        const double u2 = u * u;
        if (derivative) *derivative = (60.0 / u) * ((u2 - 32.0) / (u2 + 32.0));
        const double logarithm = log(8.0 + 0.25 * u2) - log(u);
#if defined(MK_MUTATE) && MK_MUTATE == 2185
        return 30.0 * logarithm;
#else
        return 60.0 * logarithm;
#endif
    }
    const double v = 1.0 / u, a = 1.0 - v, a2 = a * a, a5 = a2 * a2 * a;
    const double den = u + 2.42 - 0.44 * v + a5 * a;
    const double z = (120.0 * MK_TLINE_PI_) / den;
    if (derivative) *derivative = -z / den * (1.0 + v * v * (0.44 + 6.0 * a5));
#if defined(MK_MUTATE) && MK_MUTATE == 2186
    return 2.0 * z;
#else
    return z;
#endif
}

/* Single sheet microstrip, air above, substrate and one ground below.
   Static Z = Zair/sqrt(eps_eff). A bad geometry gives two NaNs. */
static inline mk_tline_mode mk_tline_microstrip(double w, double h, double er)
{
    mk_tline_mode m = {(double)NAN, (double)NAN};
    if (!(w > 0.0 && h > 0.0 && er >= 1.0 && isfinite(er))) return m;
    const double u = w / h;
    if (!(u > 0.0 && isfinite(u))) return m;
    m.eps_eff = mk_tline_eps_(u, er, 0);
    m.z0 = mk_tline_schneider_air_(u, 0) / sqrt(m.eps_eff);
    return m;
}

/* Wells (1996), pp. 47, 55–56, 88–89. Open, zero-thickness microstrip:
   the author uses a cover height of 5 h for the open limit; 0.1 <= w/h <= 10.
   Supply the quasistatic mode (ohms, relative permittivity), w and h in m,
   and frequency in Hz. The model was compared with substrates er=2.22..80. */
static inline mk_tline_mode mk_tline_microstrip_wells(double w, double h,
        double er, double hz, mk_tline_mode dc)
{
    const mk_tline_mode bad = { (double)NAN, (double)NAN };
    if (!(w > 0.0 && h > 0.0 && er >= 1.0 && hz >= 0.0 && dc.z0 > 0.0 &&
          dc.eps_eff >= 1.0 && dc.eps_eff <= er) || !isfinite(w) ||
        !isfinite(h) || !isfinite(er) || !isfinite(hz) || !isfinite(dc.z0))
        return bad;
    const double u = w / h;
    if (u < 0.1 || u > 10.0) return bad;
    if (hz == 0.0 || er == 1.0) return dc;

    const double log_height = -log(5.0);
    const double d = u >= 0.41 ? 0.77 + 0.31 * log_height :
                     0.5 + u + (0.1 + 0.5 * u) * log_height;
    const double e = u >= 0.41 ? 0.94 : 1.4 - 1.5 * u;
    /* fx = 2 mu0 h f sqrt(eps_dc/er)/Zdc. Scale h*f/Zdc together. */
    int eh, ef, ez;
    const double mh = frexp(h, &eh), mf = frexp(hz, &ef), mz = frexp(dc.z0, &ez);
    double x = scalbn((8e-7 * MK_TLINE_PI_) * mh * mf / mz *
                      sqrt(dc.eps_eff / er), eh + ef - ez);
#if defined(MK_MUTATE) && MK_MUTATE == 2196
    x *= 2.0;
#endif
    /* s = 1/(1+D*x+E*x*x); form both s and 1-s without cancellation. */
    double s, blend;
    if (x <= 1.0) {
        const double p = x * (d + e * x);
        s = 1.0 / (1.0 + p);
        blend = p / (1.0 + p);
    } else {
        const double invx = 1.0 / x;
        const double q = e + d * invx;
        const double denom = q + invx * invx;
        s = invx * invx / denom;
        blend = q / denom;
    }
    mk_tline_mode ac;
    ac.eps_eff = dc.eps_eff + (er - dc.eps_eff) * blend;
    const double root_ac = sqrt(ac.eps_eff);
    const double static_width_z = dc.z0 * (sqrt(dc.eps_eff) / root_ac);
    const double strip_width_z = (120.0 * MK_TLINE_PI_ / u) / root_ac;
#if defined(MK_MUTATE) && MK_MUTATE == 2197
    (void)s;
    (void)strip_width_z;
    ac.z0 = static_width_z;
#else
    /* Interpolate widths w/h, weff(0)/h. The reciprocal impedance is
       their weighted sum times sqrt(eps_ac)/(120*pi), Eqs. 4.45–4.47. */
    if (s == 0.0) ac.z0 = strip_width_z;
    else if (blend == 0.0) ac.z0 = dc.z0;
    else if (static_width_z < strip_width_z)
        ac.z0 = static_width_z / (s + blend * (static_width_z / strip_width_z));
    else
        ac.z0 = strip_width_z / (blend + s * (strip_width_z / static_width_z));
#endif
    return ac;
}

/* Kirschning and Jansen (1982), pp. 272-273, Eqs. (1)-(2). Phase effective
   permittivity of an open, zero-thickness strip. Supply its static effective
   permittivity at the same substrate er. Returns NaN outside the fit:
   0.1 <= w/h <= 100, 1 <= er <= 20, 0 <= h*f/c <= 0.13. */
static inline double mk_tline_microstrip_kj(double w, double h, double er,
                                            double hz, double eps_static)
{
    if (!(w > 0.0 && h > 0.0 && er >= 1.0 && er <= 20.0 && hz >= 0.0) ||
        !isfinite(w) || !isfinite(h) || !isfinite(hz)) return (double)NAN;
    const double u = w / h, hf = h * hz;
#if !defined(MK_MUTATE) || MK_MUTATE != 4004
    if (u < 0.1 || u > 100.0 || hf > 0.13 * MK_TLINE_C_) return (double)NAN;
#endif
    if (!(eps_static >= 1.0 && eps_static <= er)) return (double)NAN;
    if (hf == 0.0) {
#if defined(MK_MUTATE) && MK_MUTATE == 4003
        return er;
#else
        return eps_static;
#endif
    }
    /* h in cm times f in GHz. Form h*f before converting to avoid
       overflow from changing the units of either input on its own. */
#if defined(MK_MUTATE) && MK_MUTATE == 4001
    const double fh = hf * 1e-6;
#else
    const double fh = hf * 1e-7;
#endif
    const double p1 = 0.27488 + (0.6315 + 0.525 / pow(1.0 + 0.157 * fh, 20.0)) * u
                    - 0.065683 * exp(-8.7513 * u);
    const double p2 = -0.33622 * expm1(-0.03442 * er);
    const double p3 = -0.0363 * exp(-4.6 * u) * expm1(-pow(fh / 3.87, 4.97));
    const double p4 = 1.0 - 2.751 * expm1(-pow(er / 15.916, 8.0));
#if defined(MK_MUTATE) && MK_MUTATE == 4002
    const double shape = 0.1844 + p3 * (0.0 * p4 + 1.0);
#else
    const double shape = 0.1844 + p3 * p4;
#endif
    const double p = p1 * p2 * pow(10.0 * fh * shape, 1.5763);
    const double blend = p / (1.0 + p);
    return eps_static + (er - eps_static) * blend;
}

/* Substrate attenuation in Np/m. Supply the substrate and the line's effective
   relative permittivity at hz. Hammerstad and Jensen (1980), p. 408, Eq. (33):
   in air, eff = (1-q) + q*er and the effective loss tangent is q*er/eff
   times the substrate tangent. Use alpha = beta*tan_eff/2 for weak loss.
   NaN for invalid inputs or undetermined filling (er=1 with nonzero loss
   at nonzero frequency). */
static inline double mk_tline_dielectric_loss_at(double er, double eps_eff,
                                                  double hz, double tan_delta)
{
#if !defined(MK_MUTATE) || MK_MUTATE != 4006
    if (!(tan_delta >= 0.0) || !isfinite(tan_delta)) return (double)NAN;
#endif
    if (!(er >= 1.0 && eps_eff >= 1.0 && eps_eff <= er && hz >= 0.0) ||
        !isfinite(er) || !isfinite(hz)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 4008
    tan_delta = 1.0;
#endif
    if (hz == 0.0 || tan_delta == 0.0) return 0.0;
    if (er == 1.0) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 4007
    const double weighted = er;
#else
    /* q*er in this order also works when q alone would underflow. */
    const double weighted = (er / (er - 1.0)) * (eps_eff - 1.0);
#endif
    int ef, et;
    const double m = frexp(hz, &ef) * frexp(tan_delta, &et);
#if defined(MK_MUTATE) && MK_MUTATE == 4005
    return scalbn((MK_TLINE_PI_ / MK_TLINE_C_) * weighted * m, ef + et);
#else
    return scalbn((MK_TLINE_PI_ / MK_TLINE_C_) * (weighted / sqrt(eps_eff)) * m, ef + et);
#endif
}

/* Nonmagnetic thick conductor in the skin-effect regime: the decaying
   diffusion solution in a half space gives Rs = sqrt(pi f mu0 / sigma).
   Returns ohms per square, sigma in S/m. */
static inline double mk_tline_surface_resistance(double hz, double sigma)
{
    if (!(hz >= 0.0 && sigma > 0.0) || !isfinite(hz) || !isfinite(sigma))
        return (double)NAN;
    const double mu = MK_TLINE_ETA_ / MK_TLINE_C_;
#if defined(MK_MUTATE) && MK_MUTATE == 2195
    return (sqrt(2.0 * MK_TLINE_PI_ * mu) * sqrt(hz)) / sqrt(sigma);
#else
    return (sqrt(MK_TLINE_PI_ * mu) * sqrt(hz)) / sqrt(sigma);
#endif
}

/* Smooth metal with given surface resistance Rs in ohms/square. Schneider
   (1969), Eqs. (3), (37), (40)-(42). Assumes several skin depths across t,
   t << h and t < w/2. Inputs can use measured Rs and measured phase velocity. */
static inline double mk_tline_conductor_loss(double w, double h, double t,
                                             double rs, double eps_eff)
{
    if (!(w > 0.0 && h > 0.0 && t > 0.0 && t < 0.5 * w && t < h &&
          rs >= 0.0 && eps_eff >= 1.0) ||
        !isfinite(w) || !isfinite(h) || !isfinite(rs) || !isfinite(eps_eff))
        return (double)NAN;
    const double u = w / h;
    double slope;
    const double za = mk_tline_schneider_air_(u, &slope);
    const double dw = (u <= 0.5 / MK_TLINE_PI_ ?
                       log(4.0 * MK_TLINE_PI_) + log(w) - log(t) :
                       log(2.0) + log(h) - log(t)) / MK_TLINE_PI_;
#if defined(MK_MUTATE) && MK_MUTATE == 2187
    const double factor = 1.0 + u + 0.0 * dw;
#else
    const double factor = 1.0 + u + dw;
#endif
    return -(rs / (120.0 * MK_TLINE_PI_ * h)) * (slope / za) * factor * sqrt(eps_eff);
}

/* First-order dielectric loss of the static single-strip model. Analytic
   continuation er -> er(1-i tan delta) gives alpha=(pi f/c) er tan(delta)
   (d eps_eff/d er)/sqrt(eps_eff) from beta=(2 pi f/c) sqrt(eps_eff). */
static inline double mk_tline_dielectric_loss(double w, double h, double er,
                                              double hz, double tan_delta)
{
    if (!(w > 0.0 && h > 0.0 && er >= 1.0 && hz >= 0.0 && tan_delta >= 0.0) ||
        !isfinite(w) || !isfinite(h) || !isfinite(er) ||
        !isfinite(hz) || !isfinite(tan_delta)) return (double)NAN;
    double deps;
    const double eff = mk_tline_eps_(w / h, er, &deps);
#if defined(MK_MUTATE) && MK_MUTATE == 2188
    deps = 1.0;
#endif
    return (MK_TLINE_PI_ / MK_TLINE_C_) * hz * (er / sqrt(eff)) * deps * tan_delta;
}

/* Static even/odd modes of two equal strips, edge separation s. Inputs and
   output port impedances are per conductor. Kirschning and Jansen (1984),
   Eqs. (3), (4), (8), (9). Supplying the isolated strip explicitly also
   permits an independently determined single-strip capacitance and impedance.
   The fits can give a positive off-diagonal Maxwell capacitance at wide gaps
   (Faria 2009, Fig. 2). With s/h=5, w/h=2.90 and er=17 the fitted electric
   coupling is -0.00418; an independent electrostatic solution gives +0.00149.
   The output objects must be distinct; on failure both keep their values. */
static inline int mk_tline_coupled(double w, double h, double s, double er,
                                   mk_tline_mode single, mk_tline_mode *even,
                                   mk_tline_mode *odd)
{
    if (!even || !odd || even == odd || !(w > 0.0 && h > 0.0 && s > 0.0 &&
        er >= 1.0 && single.z0 > 0.0 && single.eps_eff >= 1.0 && single.eps_eff <= er) ||
        !isfinite(er) || !isfinite(single.z0)) return -1;
    const double u = w / h, g = s / h;
    if (!(u > 0.0 && g > 0.0 && isfinite(u) && isfinite(g))) return -1;
    const double eg = exp(-g), g2 = g * g;
    const double v = u * (1.0 + 10.0 / (10.0 + g2)) + g * eg;
    mk_tline_mode e, o;
#if defined(MK_MUTATE) && MK_MUTATE == 2189
    e.eps_eff = mk_tline_eps_(u, er, 0) + 0.0 * v;
#else
    e.eps_eff = mk_tline_eps_(v, er, 0);
#endif
    const double mid = 0.5 * (er + 1.0);
    const double ao = 0.7287 * (single.eps_eff - mid) * (-expm1(-0.179 * u));
    const double bo = 0.747 * er / (0.15 + er);
    const double co = bo - (bo - 0.207) * exp(-0.414 * u);
    const double d = 0.593 + 0.694 * exp(-0.562 * u);
#if defined(MK_MUTATE) && MK_MUTATE == 2190
    o.eps_eff = single.eps_eff - (mid + ao - single.eps_eff) * exp(-co * pow(g, d));
#else
    o.eps_eff = single.eps_eff + (mid + ao - single.eps_eff) * exp(-co * pow(g, d));
#endif
    const double q1 = 0.8695 * pow(u, 0.194);
    const double q2 = 1.0 + 0.7519 * g + 0.189 * pow(g, 2.31);
    const double g10 = pow(g, 10.0);
    const double q3 = 0.1975 + pow(16.6 + pow(8.4 / g, 6.0), -0.387) +
                      (10.0 * log(g) - log1p(g10 / pow(3.4, 10.0))) / 241.0;
    const double uq = pow(u, q3);
    const double q4 = (2.0 * q1 / q2) / (eg * uq + (2.0 - eg) / uq);
    const double q5 = 1.794 + 1.14 * log1p(0.638 / (g + 0.517 * pow(g, 2.43)));
    const double q6 = 0.2305 + (10.0 * log(g) - log1p(g10 / pow(5.8, 10.0))) / 281.3 +
                      log1p(0.598 * pow(g, 1.154)) / 5.1;
    const double q7 = (10.0 + 190.0 * g2) / (1.0 + 82.3 * g2 * g);
    const double q8 = exp(-6.5 - 0.95 * log(g) - pow(g / 0.15, 5.0));
    const double q9 = log(q7) * (q8 + 1.0 / 16.5);
    const double q10 = q4 - (q5 / q2) * exp(log(u) * q6 * pow(u, -q9));
    const double za = single.z0 * sqrt(single.eps_eff);
#if defined(MK_MUTATE) && MK_MUTATE == 2191
    e.z0 = za / (sqrt(e.eps_eff) * (1.0 + za * q4 / 377.0));
#else
    e.z0 = za / (sqrt(e.eps_eff) * (1.0 - za * q4 / 377.0));
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 2192
    o.z0 = za / (sqrt(o.eps_eff) * (1.0 + za * q10 / 377.0));
#else
    o.z0 = za / (sqrt(o.eps_eff) * (1.0 - za * q10 / 377.0));
#endif
    if (!(e.z0 > 0.0 && o.z0 > 0.0) || !isfinite(e.z0) || !isfinite(o.z0)) return -1;
    *even = e;
    *odd = o;
    return 0;
}

#endif
