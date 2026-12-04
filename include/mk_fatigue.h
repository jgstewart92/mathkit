/* mathkit: fatigue from a signed stress history or a one-sided stress spectrum.
   Rainflow reports full ranges, means and counts, including the ordered open ends.
   The material S-N curve uses amplitudes (half ranges). The spectral and weld
   calls use ranges. Stresses are in Pa unless a record is being counted in its own
   load units. Geometry is in m, forces in N, moments in N m and frequency in Hz.
   Scalar functions return NaN for a refused input. Status-returning functions
   leave outputs untouched on refusal. Header only. Callers own their arrays. */
#ifndef MK_FATIGUE_H
#define MK_FATIGUE_H
#include "mk_dist.h"
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

enum {
    MK_FATIGUE_OK = 0, MK_FATIGUE_ARG = -1, MK_FATIGUE_CAP = -2,
    MK_FATIGUE_MEM = -3, MK_FATIGUE_NUM = -4
};

typedef struct {
    double range, mean, count;   /* count is 1 for a closed pair, 0.5 in the residue */
    size_t first, last;         /* original sample indices, in time order */
} mk_fatigue_cycle;

/* Reversals alternate. The inner endpoints B,C lie within the outer span
   A,D exactly when BC is no greater than either adjacent range. Comparing
   endpoints avoids overflow and a rounded tie between unequal large ranges. */
static inline void mk_fatigue_push_(const double *x, size_t *indices, size_t *used,
                                    size_t *back, size_t at)
{
    size_t top = *used;
    indices[top++] = at;
    while (top >= 4) {
        const size_t a = indices[top-4], b = indices[top-3], c = indices[top-2], d = indices[top-1];
        if (x[b] > x[c] ? (x[a] > x[c] || x[d] < x[b]) : (x[a] < x[c] || x[d] > x[b])) break;
#if defined(MK_MUTATE) && MK_MUTATE == 3690
        break; /* leave a closed inner cycle in the residue */
#endif
        top -= 2;
        indices[top-1] = d;
        *back -= 2;
        indices[*back] = b;
        indices[*back+1] = c;
    }
    *used = top;
}

/* Four-point rainflow, O(n) time and n temporary indices. Interior flat
   reversals use their first sample; the first and last sample bound an open
   history. Full cycles appear in closure order, then the half cycles in time
   order. Sum counts of equal ranges and means when binning. A NULL cycle array
   and zero capacity queries the exact count. n-1 entries suffice for n>0.
   ARG: bad pointer, size or nonfinite sample; CAP: buffer too short; MEM:
   allocation failed; NUM: a returned range would exceed double. Buffers disjoint. */
static inline int mk_fatigue_rainflow(const double *x, size_t n, mk_fatigue_cycle *cycles,
                                      size_t capacity, size_t *ncycles)
{
    if (!ncycles || (!x && n) || (!cycles && capacity) || n > SIZE_MAX/sizeof *x ||
        n > SIZE_MAX/sizeof(size_t) || capacity > SIZE_MAX/sizeof *cycles) return MK_FATIGUE_ARG;
    for (size_t i = 0; i < n; ++i) if (!isfinite(x[i])) return MK_FATIGUE_ARG;
    if (n < 2) { *ncycles = 0; return MK_FATIGUE_OK; }
    size_t *indices = (size_t *)malloc(n * sizeof *indices);
    if (!indices) return MK_FATIGUE_MEM;
    size_t used = 1, back = n, last = 0;
    indices[0] = 0;
    int direction = 0;
    for (size_t i = 1; i < n; ++i) {
        const int step = (x[i] > x[last]) - (x[i] < x[last]);
#if defined(MK_MUTATE) && MK_MUTATE == 3692
        if (!step) break; /* a plateau ends the recording */
#else
        if (!step) continue;
#endif
        if (direction && direction != step) mk_fatigue_push_(x, indices, &used, &back, last);
        direction = step;
        last = i;
    }
    if (direction) mk_fatigue_push_(x, indices, &used, &back, n-1);
    const size_t full = (n-back)/2, total = full + used-1;
    if (cycles && total > capacity) {
#if defined(MK_MUTATE) && MK_MUTATE == 3693
        *ncycles = total; /* change a caller's output on refusal */
#endif
        free(indices);
        return MK_FATIGUE_CAP;
    }
    /* The front holds the residue; the back holds pairs, newest first. Validate
       every range before publishing even the first event. */
    for (size_t i = 0; i < total; ++i) {
        const size_t j = i < full ? n-2*(i+1) : i-full;
        const double r = fabs(x[indices[j+1]] - x[indices[j]]);
#if defined(MK_MUTATE) && MK_MUTATE == 3694
        if (isnan(r)) { free(indices); return MK_FATIGUE_NUM; }
#else
        if (!isfinite(r)) { free(indices); return MK_FATIGUE_NUM; }
#endif
    }
    for (size_t i = 0; cycles && i < total; ++i) {
        const size_t j = i < full ? n-2*(i+1) : i-full;
        const size_t from = indices[j], to = indices[j+1];
        const double a = x[from], b = x[to];
        const double mean = fabs(a) > DBL_MAX/2 || fabs(b) > DBL_MAX/2 ? a*0.5+b*0.5 : (a+b)*0.5;
#if defined(MK_MUTATE) && MK_MUTATE == 3691
        const double count = 1.0; /* count open ends as full cycles */
#else
        const double count = i < full ? 1.0 : 0.5;
#endif
        cycles[i] = (mk_fatigue_cycle){fabs(b-a), mean, count, from, to};
    }
    free(indices);
    *ncycles = total;
    return MK_FATIGUE_OK;
}

typedef struct {
    double amplitude, cycles;  /* S-N anchor in Pa and cycles, at the knee if there is one */
    double k_high, k_low;      /* positive inverse slopes. k_low=0 selects a hard endurance limit */
} mk_fatigue_sn;

static inline int mk_fatigue_sn_valid_(mk_fatigue_sn s)
{
    return s.amplitude > 0 && isfinite(s.amplitude) && s.cycles > 0 && isfinite(s.cycles)
        && s.k_high > 0 && isfinite(s.k_high) && s.k_low >= 0 && isfinite(s.k_low);
}

static inline double mk_fatigue_positive_(long double value)
{
    if (!(value > 0) || value > (long double)DBL_MAX) return (double)NAN;
    const double r = (double)value;
    return r > 0 ? r : (double)NAN;
}

/* N = Nref (Aref/A)^k. A single Basquin branch uses equal positive slopes.
   k_low=0: infinite life at and below Aref; cycles is the limiting life
   approached from above. An unrepresentable finite life returns NaN. */
static inline double mk_fatigue_life(mk_fatigue_sn s, double amplitude)
{
    if (!mk_fatigue_sn_valid_(s) || !isfinite(amplitude) || amplitude < 0) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 3697
    if (amplitude == 0 || (s.k_low == 0 && amplitude < s.amplitude)) return (double)INFINITY;
#else
    if (amplitude == 0 || (s.k_low == 0 && amplitude <= s.amplitude)) return (double)INFINITY;
#endif
    if (amplitude == s.amplitude) return s.cycles;
#if defined(MK_MUTATE) && MK_MUTATE == 3696
    const double k = s.k_high; /* keep the high-stress slope below the knee */
#else
    const double k = amplitude > s.amplitude ? s.k_high : s.k_low;
#endif
    const long double ratio = (long double)s.amplitude / (long double)amplitude;
#if defined(MK_MUTATE) && MK_MUTATE == 3695
    return mk_fatigue_positive_((long double)s.cycles * powl(ratio, 1.0L/(long double)k));
#else
    return mk_fatigue_positive_((long double)s.cycles * powl(ratio, (long double)k));
#endif
}

typedef struct { double surface, size, load, temperature, reliability, miscellaneous; } mk_fatigue_factors;

/* Correct the rotating-beam endurance amplitude. Each modifier is a measured
   or supplied ratio; 1 is neutral. This changes the endurance anchor only. */
static inline double mk_fatigue_marin(double polished, mk_fatigue_factors f)
{
    const double factors[] = {f.surface, f.size, f.load, f.temperature, f.reliability, f.miscellaneous};
    if (!(polished > 0) || !isfinite(polished)) return (double)NAN;
    long double corrected = (long double)polished;
    for (size_t i = 0; i < sizeof factors/sizeof factors[0]; ++i) {
        if (!(factors[i] > 0) || !isfinite(factors[i])) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 3698
        if (i == 4) continue; /* omit reliability */
#endif
        corrected *= (long double)factors[i];
    }
    return mk_fatigue_positive_(corrected);
}

enum { MK_FATIGUE_GROUND, MK_FATIGUE_MACHINED, MK_FATIGUE_HOT_ROLLED, MK_FATIGUE_AS_FORGED };

/* Steel fits from Budynas and Nisbett (2008), pp. 279-285. The surface fit
   uses MPa internally, and the rotating round bending/torsion fit uses mm. */
static inline double mk_fatigue_surface(int finish, double ultimate_pa)
{
    const double a[] = {1.58, 4.51, 57.7, 272.0}, b[] = {-0.085, -0.265, -0.718, -0.995};
    if (finish < 0 || finish > MK_FATIGUE_AS_FORGED || !(ultimate_pa > 0) || !isfinite(ultimate_pa)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 3699
    const long double mpa = (long double)ultimate_pa; /* feed Pa to the MPa fit */
#else
    const long double mpa = (long double)ultimate_pa / 1e6L;
#endif
    return mk_fatigue_positive_((long double)a[finish] * powl(mpa, (long double)b[finish]));
}

static inline double mk_fatigue_round_size(double diameter_m)
{
    const double d = diameter_m * 1000;
    if (!(diameter_m >= 2.79e-3 && diameter_m <= 0.254)) return (double)NAN;
    return d <= 51 ? 1.24*pow(d, -0.107) : 1.51*pow(d, -0.157);
}

static inline double mk_fatigue_temperature(double temperature_k)
{
    if (!(temperature_k >= 273.15+(70.0-32)/1.8 && temperature_k <= 273.15+(1000.0-32)/1.8)) return (double)NAN;
    const double t = (temperature_k-273.15)*1.8+32;
    return 0.975+t*(0.432e-3+t*(-0.115e-5+t*(0.104e-8-t*0.595e-12)));
}

/* Lower normal quantile of endurance strength / median, given survival
   probability and standard deviation / median. A nonpositive strength is
   outside this model. The steel reference table assumes a coefficient of 0.08. */
static inline double mk_fatigue_reliability(double survival, double coefficient_of_variation)
{
    if (!(survival > 0 && survival < 1 && coefficient_of_variation >= 0 && isfinite(coefficient_of_variation))) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 3700
    return mk_fatigue_positive_(1.0L+(long double)coefficient_of_variation*(long double)mk_norm_quantile(survival));
#else
    return mk_fatigue_positive_(1.0L-(long double)coefficient_of_variation*(long double)mk_norm_quantile(survival));
#endif
}

enum { MK_FATIGUE_REVERSED, MK_FATIGUE_GOODMAN, MK_FATIGUE_GERBER, MK_FATIGUE_SWT, MK_FATIGUE_MORROW };

/* Fully reversed equivalent stress amplitude. For Goodman/Gerber strength
   is ultimate tensile strength; for elastic Morrow it is the fatigue strength
   coefficient sigma'_f. REVERSED (no correction) and elastic SWT ignore it.
   Goodman and Morrow retain the signed mean; Gerber uses its square.
   A nonpositive denominator is outside the law. SWT gives 0 for a cycle
   wholly in compression (no tensile opening in this model). */
static inline double mk_fatigue_equivalent(int method, double amplitude, double mean, double strength)
{
    if (!(amplitude >= 0) || !isfinite(amplitude) || !isfinite(mean)) return (double)NAN;
    if (method == MK_FATIGUE_REVERSED) return amplitude;
    const long double a = (long double)amplitude, m = (long double)mean;
    if (method == MK_FATIGUE_SWT) {
        const long double peak = a+m;
        if (peak <= 0 || a == 0) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3703
        return mk_fatigue_positive_(peak); /* use the peak itself */
#else
        return mk_fatigue_positive_(sqrtl(peak)*sqrtl(a));
#endif
    }
    if (!(strength > 0) || !isfinite(strength)) return (double)NAN;
    const long double limit = (long double)strength;
    long double denominator;
    if (method == MK_FATIGUE_GOODMAN || method == MK_FATIGUE_MORROW) {
        if (m >= limit) return (double)NAN;
        denominator = (limit-m)/limit;
#if defined(MK_MUTATE) && MK_MUTATE == 3701
        if (method == MK_FATIGUE_GOODMAN && m < 0) denominator = 1;
#elif defined(MK_MUTATE) && MK_MUTATE == 3704
        if (method == MK_FATIGUE_MORROW) denominator = 1+m/limit;
#endif
    } else if (method == MK_FATIGUE_GERBER) {
        if (fabsl(m) >= limit) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 3702
        denominator = (limit-m)/limit;
#else
        denominator = ((limit-fabsl(m))/limit)*(1+fabsl(m)/limit);
#endif
    } else return (double)NAN;
    return a == 0 ? 0 : mk_fatigue_positive_(a/denominator);
}

/* Add observed cycles at a supplied life to a running Miner sum. This also
   accepts lives from a weld detail or a measured material curve. Start at 0.
   Positive infinity represents an endurance limit. */
static inline int mk_fatigue_miner_add(double count, double life, long double *damage)
{
    if (!damage || !isfinite(*damage) || *damage < 0 || !isfinite(count) || count < 0 || !(life > 0))
        return MK_FATIGUE_ARG;
#if defined(MK_MUTATE) && MK_MUTATE == 3705
    const long double increment = 1.0L/(long double)life; /* discard the fractional or grouped count */
#else
    const long double increment = (long double)count/(long double)life;
#endif
    const long double next = *damage+increment;
    if (!isfinite(next) || (increment == 0 && count > 0 && isfinite(life))) return MK_FATIGUE_NUM;
    *damage = next;
    return MK_FATIGUE_OK;
}

/* Miner damage in the recorded block, sum(count/life). A repeat count of
   1/damage is the linear model's estimate. Counts may also be aggregated.
   ARG: invalid events, curve or correction. NUM: finite life or damage outside
   the representable range. An overload that makes the chosen correction invalid
   is refused. A valid infinite-life event or an empty block contributes zero. */
static inline int mk_fatigue_miner(const mk_fatigue_cycle *cycles, size_t n, mk_fatigue_sn s,
                                   int method, double strength, double *damage)
{
    if (!damage || (!cycles && n) || n > SIZE_MAX/sizeof *cycles || !mk_fatigue_sn_valid_(s) ||
        isnan(mk_fatigue_equivalent(method, 0, 0, strength))) return MK_FATIGUE_ARG;
    long double sum = 0;
    for (size_t i = 0; i < n; ++i) {
        const mk_fatigue_cycle c = cycles[i];
        if (!isfinite(c.range) || c.range < 0 || !isfinite(c.mean) || !isfinite(c.count) || c.count < 0) return MK_FATIGUE_ARG;
        if (c.count == 0) continue;
        const double amplitude = c.range*0.5;
        if (amplitude == 0 && c.range != 0) return MK_FATIGUE_NUM;
        const double a = mk_fatigue_equivalent(method, amplitude, c.mean, strength);
        if (isnan(a)) return MK_FATIGUE_ARG;
        const double life = mk_fatigue_life(s, a);
        if (isnan(life)) return MK_FATIGUE_NUM;
        const int rc = mk_fatigue_miner_add(c.count, life, &sum);
        if (rc) return rc;
#if defined(MK_MUTATE) && MK_MUTATE == 3706
        *damage = (double)sum; /* leak an intermediate block on a later refusal */
#endif
    }
    if (sum > (long double)DBL_MAX || (sum > 0 && (double)sum == 0)) return MK_FATIGUE_NUM;
    *damage = (double)sum;
    return MK_FATIGUE_OK;
}

typedef struct { double m0, m1, m2, m4; } mk_fatigue_moments;
enum { MK_FATIGUE_NARROW_BAND, MK_FATIGUE_DIRLIK };

/* One-sided stress PSD in squared stress units per Hz, as from mk_welch with
   MK_SPEC_DENSITY. Bin i represents density[i] * df_hz at i * df_hz.
   Use a centered stress record. The same Hz moments may be supplied directly
   when the caller integrates a continuous spectrum or has nonuniform bins.
   Bands lost on rounding the four moments to double cannot be recovered. */
static inline int mk_fatigue_psd_moments(const double *density, size_t n, double df_hz,
                                         mk_fatigue_moments *out)
{
    if (!out || !density || !n || n > (size_t)-1 / sizeof *density || !(df_hz > 0) || !isfinite(df_hz))
        return MK_FATIGUE_ARG;
    long double m0 = 0, m1 = 0, m2 = 0, m4 = 0;
    for (size_t i = 0; i < n; ++i) {
        if (!(density[i] >= 0) || !isfinite(density[i])) return MK_FATIGUE_ARG;
        if (density[i] == 0) continue;
        const long double f = (long double)i * (long double)df_hz;
        const long double w = (long double)density[i] * (long double)df_hz;
        const long double w1 = w * f, w2 = w1 * f;
        m0 += w;
        m1 += w1;
        m2 += w2;
#if defined(MK_MUTATE) && MK_MUTATE == 3707
        m4 += w2 * f;
#else
        m4 += w2 * f * f;
#endif
    }
    const long double largest = (long double)DBL_MAX;
    if (!(m0 <= largest && m1 <= largest && m2 <= largest && m4 <= largest)) return MK_FATIGUE_NUM;
    const mk_fatigue_moments v = { (double)m0, (double)m1, (double)m2, (double)m4 };
    if ((m0 > 0 && !v.m0) || (m1 > 0 && !v.m1) || (m2 > 0 && !v.m2) || (m4 > 0 && !v.m4))
        return MK_FATIGUE_NUM;
    *out = v;
    return MK_FATIGUE_OK;
}

/* Expected Miner damage per second for a stationary, centered Gaussian
   stress and a single range-based S-N slope: N=Nref*(range_ref/range)^k.
   Narrow-band uses the mean upcrossing rate and Rayleigh amplitudes. Dirlik
   (1985, pp. 110-111, 129) uses the peak rate and fitted rainflow ranges.
   A spectral line uses the Gaussian narrow-band limit. A static record has
   zero damage. An invalid or unrepresentable result leaves the output alone. */
static inline int mk_fatigue_psd_damage(mk_fatigue_moments m, int method, double range_ref,
                                        double cycles_ref, double exponent, double *damage_per_second)
{
    if (!damage_per_second) return MK_FATIGUE_ARG;
#if defined(MK_MUTATE) && MK_MUTATE == 3712
    *damage_per_second = 0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3713
    if (method != MK_FATIGUE_DIRLIK) method = MK_FATIGUE_NARROW_BAND;
#endif
    if ((method != MK_FATIGUE_NARROW_BAND && method != MK_FATIGUE_DIRLIK) ||
        !(range_ref > 0) || !isfinite(range_ref) || !(cycles_ref > 0) || !isfinite(cycles_ref) ||
        !(exponent > 0) || !isfinite(exponent) || !(m.m0 >= 0) || !isfinite(m.m0) ||
        !(m.m1 >= 0) || !isfinite(m.m1) || !(m.m2 >= 0) || !isfinite(m.m2) ||
        !(m.m4 >= 0) || !isfinite(m.m4)) return MK_FATIGUE_ARG;
    if (m.m1 == 0 && m.m2 == 0 && m.m4 == 0) {
        *damage_per_second = 0;
        return MK_FATIGUE_OK;
    }
    if (m.m0 == 0 || m.m1 == 0 || m.m2 == 0 || m.m4 == 0) return MK_FATIGUE_ARG;
    const long double sigma = sqrtl((long double)m.m0), s2 = sqrtl((long double)m.m2);
    const long double up = s2 / sigma, peak = sqrtl((long double)m.m4) / s2, g = up / peak;
    /* For f >= 0, log-convexity of its moments requires g <= a1 <= 1.
       The moments were each rounded to double before this call. */
    long double a1 = ((long double)m.m1 / sigma) / s2;
    const long double tol = 8.0L * (long double)DBL_EPSILON;
    if (g > 1 + tol || a1 > 1 + tol || a1 < g * (1 - tol)) return MK_FATIGUE_ARG;
    a1 = fminl(1, fmaxl(g, a1));
    const long double k = (long double)exponent, log2_ = logl(2);
    long double rate = method == MK_FATIGUE_DIRLIK ? peak : up;
#if defined(MK_MUTATE) && MK_MUTATE == 3710
    rate = up;
#endif
    const long double base = logl(rate) - logl((long double)cycles_ref) + k * (log2_ + logl(sigma) - logl((long double)range_ref));
    long double ray = base + k * log2_ / 2 + (long double)mk_lgamma(1 + 0.5 * exponent);
#if defined(MK_MUTATE) && MK_MUTATE == 3708
    if (method == MK_FATIGUE_NARROW_BAND) ray -= k * log2_;
#endif
    long double value;
    if (method == MK_FATIGUE_NARROW_BAND || 1 - g <= tol) {
        value = expl(ray);
#if defined(MK_MUTATE) && MK_MUTATE == 3711
        if (method == MK_FATIGUE_DIRLIK) value *= 0.5L;
#endif
    } else {
        /* z = D1/(1-g), h = (1-g-D1+D1^2)/(1-g). Factoring the small
           differences keeps the narrow-band limit and very small D3 usable. */
        const long double u = 1 - g, z = (2 * g / (1 + g*g)) * ((a1 - g) / u);
        const long double d1 = u*z, h = (1 - z) + u*z*z;
        const long double den = (1 - z) + (u/2 + 2*z)*z;
        const long double r = (g*(1-a1) - d1*d1) / (u*h);
        const long double d2 = h*h / den;
        const long double d3 = z * (1 - u/2 + (g - u*u/2 - u*u*z*z)*z) / den;
        /* Q = 1.25 D1 follows from D3=1-D1-D2 and D2(1-R)=1-g-D1+D1^2.
           Only |R| occurs in the Rayleigh density. */
        long double q = 1.25L * d1;
#if defined(MK_MUTATE) && MK_MUTATE == 3709
        q *= 2;
#endif
        value = 0;
        if (d1 > 0) value += expl(base + logl(d1) + k*logl(q) + (long double)mk_lgamma(1 + exponent));
        if (d2 > 0 && r != 0) value += expl(ray + logl(d2) + k*logl(fabsl(r)));
        if (d3 > 0) value += expl(ray + logl(d3));
    }
    if (!(value > 0) || !(value <= (long double)DBL_MAX) || !((double)value > 0)) return MK_FATIGUE_NUM;
    *damage_per_second = (double)value;
    return MK_FATIGUE_OK;
}
enum { MK_FATIGUE_FILLET, MK_FATIGUE_BUTT };
typedef struct { double sigma_perp, tau_perp, tau_parallel; } mk_fatigue_weld_stress;
typedef struct { double transverse, longitudinal; } mk_fatigue_weld_range;

/* Straight rectangular effective throat. x runs along the weld; right-handed y,z point down its two
   equal fillet legs. Across the throat is (y+z)/sqrt(2) for a fillet, y for a butt; the normal is
   x cross across. size_m is the fillet leg or the effective butt thickness. The length is effective
   length. Supply the force (N) and moment (N m) on the positive-normal face about its centroid, in
   x,y,z. Coordinates along and across run from -1 to +1 across the full rectangle, centred at zero.
   Nominal elastic distribution: uniform direct traction, linear bending, rigid rotation in shear.
   Returns signed components in Pa. The caller resolves a group's loads onto each individual throat. */
static inline int mk_fatigue_weld_throat(int kind, double length_m, double size_m,
                                         const double force[3], const double moment[3],
                                         double along, double across, mk_fatigue_weld_stress *out)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3719
    if (out) out->sigma_perp = 0; /* planted fault: change the caller's object before validation */
#endif
    if (!out || !force || !moment || (kind != MK_FATIGUE_FILLET && kind != MK_FATIGUE_BUTT) ||
        !isfinite(length_m) || length_m <= 0 || !isfinite(size_m) || size_m <= 0 ||
        !(fabs(along) <= 1) || !(fabs(across) <= 1)) return MK_FATIGUE_ARG;
    for (int i = 0; i < 3; ++i)
        if (!isfinite(force[i]) || !isfinite(moment[i])) return MK_FATIGUE_ARG;

    const long double c = kind == MK_FATIGUE_FILLET ? sqrtl(0.5L) : 1.0L;
    const long double s = kind == MK_FATIGUE_FILLET ? c : 0.0L;
    const long double length = (long double)length_m;
    long double width = c * (long double)size_m;
#if defined(MK_MUTATE) && MK_MUTATE == 3714
    width = (long double)size_m; /* planted fault: the whole fillet leg carries load */
#endif
    const long double area = length * width, sum_squares = length * length + width * width;
    if (!isfinite(area) || area == 0 || !isfinite(sum_squares) || sum_squares == 0) return MK_FATIGUE_NUM;
    const long double x = 0.5L * length * (long double)along, u = 0.5L * width * (long double)across;
    const long double fn = c * (long double)force[2] - s * (long double)force[1];
    const long double fu = c * (long double)force[1] + s * (long double)force[2];
    const long double mu = c * (long double)moment[1] + s * (long double)moment[2];
    const long double mn = c * (long double)moment[2] - s * (long double)moment[1];
    long double twist = 12.0L * mn / sum_squares;
#if defined(MK_MUTATE) && MK_MUTATE == 3715
    twist = -twist; /* planted fault: reverse both components of the torque */
#endif
    const long double normal = (fn + 6.0L * ((long double)moment[0] * (long double)across / width -
                                             mu * (long double)along / length)) / area;
    const long double transverse = (fu + twist * x) / area;
    const long double longitudinal = ((long double)force[0] - twist * u) / area;
    if (!(fabsl(normal) <= (long double)DBL_MAX && fabsl(transverse) <= (long double)DBL_MAX &&
          fabsl(longitudinal) <= (long double)DBL_MAX)) return MK_FATIGUE_NUM;
    *out = (mk_fatigue_weld_stress){(double)normal, (double)transverse, (double)longitudinal};
    return MK_FATIGUE_OK;
}

/* Two extrema of one proportional load cycle. Rotate their signed traction difference into the
   transverse magnitude and the longitudinal range for separate checks (EN 1993-1-9:2005, 5(6)).
   Use a history-specific multiaxial assessment for nonproportional loads. */
static inline int mk_fatigue_weld_ranges(mk_fatigue_weld_stress a, mk_fatigue_weld_stress b,
                                         mk_fatigue_weld_range *out)
{
    if (!out || !isfinite(a.sigma_perp) || !isfinite(a.tau_perp) || !isfinite(a.tau_parallel) ||
        !isfinite(b.sigma_perp) || !isfinite(b.tau_perp) || !isfinite(b.tau_parallel)) return MK_FATIGUE_ARG;
    long double transverse = hypotl((long double)b.sigma_perp - (long double)a.sigma_perp,
                                    (long double)b.tau_perp - (long double)a.tau_perp);
#if defined(MK_MUTATE) && MK_MUTATE == 3716
    transverse = fabsl(hypotl((long double)b.sigma_perp, (long double)b.tau_perp) -
                        hypotl((long double)a.sigma_perp, (long double)a.tau_perp));
#endif
    const long double longitudinal = fabsl((long double)b.tau_parallel - (long double)a.tau_parallel);
    if (!(transverse <= (long double)DBL_MAX && longitudinal <= (long double)DBL_MAX)) return MK_FATIGUE_NUM;
    *out = (mk_fatigue_weld_range){(double)transverse, (double)longitudinal};
    return MK_FATIGUE_OK;
}

enum { MK_FATIGUE_EN_DIRECT_CONSTANT, MK_FATIGUE_EN_DIRECT_MIXED, MK_FATIGUE_EN_SHEAR };

/* Characteristic nominal stress-range curves (Pa), EN 1993-1-9:2005, 7.1, Figures 7.1-7.2.
   category is the tabulated number in MPa at 2 million cycles. DIRECT_MIXED applies to a spectrum
   that includes ranges above the direct constant-amplitude limit. The caller selects the category,
   stress component, and applicable size/design factors. E.g., Table 8.3 detail 13: direct 36 for a
   transverse one-sided unbacked butt; 71 with full penetration verified by NDT (use the size rule).
   Table 8.5 detail 8: shear 80 for a continuous fillet transmitting shear flow. Returns cycles,
   infinity below the applicable limit (equality is on the curve), NaN for an invalid input. */
static inline double mk_fatigue_en1993_life(int mode, int category, double range_pa)
{
    if (!isfinite(range_pa) || range_pa < 0) return (double)NAN;
    const double ref = (double)category * 1e6;
    if (mode == MK_FATIGUE_EN_SHEAR) {
        if (category != 80 && category != 100) return (double)NAN;
        if (range_pa < ref * pow(0.02, 0.2)) return (double)INFINITY;
        double slope = 5;
#if defined(MK_MUTATE) && MK_MUTATE == 3718
        slope = 3; /* planted fault: shear follows the high-range direct slope */
#endif
        return mk_fatigue_life((mk_fatigue_sn){0.5 * ref, 2e6, slope, slope}, 0.5 * range_pa);
    }
    if (mode != MK_FATIGUE_EN_DIRECT_CONSTANT && mode != MK_FATIGUE_EN_DIRECT_MIXED) return (double)NAN;
    switch (category) {
    case 36: case 40: case 45: case 50: case 56: case 63: case 71:
    case 80: case 90: case 100: case 112: case 125: case 140: case 160: break;
    default: return (double)NAN;
    }
    const double knee = ref * cbrt(0.4);
    const double cutoff = mode == MK_FATIGUE_EN_DIRECT_MIXED ? knee * pow(0.05, 0.2) : knee;
    if (range_pa < cutoff) return (double)INFINITY;
    double low = 5;
#if defined(MK_MUTATE) && MK_MUTATE == 3717
    low = 3; /* planted fault: omit the slope change below the direct knee */
#endif
    return mk_fatigue_life((mk_fatigue_sn){0.5 * knee, 5e6, 3, low}, 0.5 * range_pa);
}

#endif
