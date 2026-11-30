/* mathkit: digital filters for sampled signals. The biquad section in transposed direct form II and its designs from
   Bristow-Johnson's Audio EQ Cookbook (lowpass, highpass, bandpass, peaking, low shelf); sections of one or two equal
   real poles by the bilinear transform, a lowpass or (with as many zeros at 0 Hz) a highpass, and IEC 61672's
   A-weighting made of four of them; the one-pole lowpass's coefficient and the rms of white noise through two equal
   one-poles; a lowpass FIR by a windowed sinc (Kaiser's window); a delay line read between samples by four-point
   Lagrange interpolation; the comb allpass.

   Rates and frequencies are in Hz. Every call whose result depends on the sample rate takes it, fs, as an argument;
   the calls that work in samples (running a section, a delay, an allpass) take none.

   mk_biquad            b0, b1, b2, a1, a2 (a0 divided out) and the state z1, z2. mk_bq_run: y = b0 x + z1,
                        z1 = b1 x - a1 y + z2, z2 = b2 x - a2 y.
   mk_bq_set            b0 + b1 z^-1 + b2 z^-2 over a0 + a1 z^-1 + a2 z^-2, divided by a0.
   mk_bq_lowpass, mk_bq_highpass, mk_bq_bandpass, mk_bq_peak, mk_bq_lowshelf
                        the cookbook's sections at f: lowpass 1 / (s^2 + s/Q + 1), highpass s^2 over the same, bandpass
                        (s/Q) over it (0 dB at f), peak (s^2 + s A/Q + 1) / (s^2 + s/(A Q) + 1) with A = 10^(db/40) (db at
                        f), low shelf db at 0 Hz and 0 dB at fs/2 with slope S (1 the steepest without overshoot); each the
                        analog prototype through the bilinear transform prewarped at f.
   mk_bq_poles_lp, mk_bq_poles_hp
                        order (1 or 2) equal real poles at f by the bilinear transform prewarped at f: (2 pi f / (s + 2 pi
                        f))^order, unit gain at 0 Hz, or (s / (s + 2 pi f))^order, unit gain at fs/2.
   mk_aweight           A-weighting: poles 20.6 Hz (double, with two zeros at 0 Hz), 107.7 and 737.9 Hz (each with a
                        zero at 0 Hz) and 12194 Hz (double), IEC 61672's rounded values, and norm, the chain's gain at
                        1 kHz as a run measures it: a 1 kHz sine of fs/2 samples, the rms of its second half times sqrt 2.
                        mk_aweight_run gives the chain's output divided by norm.
   mk_onepole_a         1 - exp(-2 pi fc / fs), the coefficient a of y += a (x - y) with its corner at fc.
   mk_twopole_rms       the rms of unit-variance white noise through two such one-poles of coefficient a in series,
                        a^2 sqrt((1 + b^2) / (1 - b^2)^3) with b = 1 - a.
   mk_fir_lowpass       ntap taps of the sinc cut at fc on a symmetric Kaiser window of shape beta, divided by their sum.
   mk_delay             a ring of the caller's doubles, a power of 2 long. mk_delay_read(d, n) is what was written n
                        writes before the next one (read before writing, a delay of n samples), between samples by the
                        cubic through the four samples round it.
   mk_allpass           y[n] = -g x[n] + x[n - d] + g y[n - d], on two rings of the caller's doubles, a power of 2 long.

   A design sets all five coefficients and leaves the section at rest (z1 = z2 = 0): to retune a running section keep
   z1 and z2 across the call. A refused call returns -1 (or NaN where it returns a value) and leaves its object
   untouched, so a caller checks the return: fs not positive and finite, f not inside (0, fs/2), Q or S not positive and
   finite, an order not 1 or 2, a coefficient that comes out not finite (a gain past the double range, a shelf too steep
   for its gain), and the limits given at each call.

   Order of operations: each call computes its expressions in the order written here, which later versions keep, and a
   design checks its coefficients after their arithmetic (using &); the equal-pole designs first select their order.
   Built with -ffp-contract=off and without -ffast-math, the
   kit's flags, under which every accuracy below holds, a call's bits are those of its expressions in any program. Under
   -ffast-math or FMA contraction a compiler rewrites an expression where it is inlined, not always the same way in two
   places, so there the bits belong to the caller's build, which checks them itself; nor are the refusals of non-finite
   values reliable there.

   Accuracy (MEASURED in t_dsp, x86-64 and glibc): a design's response within 32 eps of the cookbook's formulas in long
   double, eps times the response's condition there (the sums of |coefficient| over |numerator| and over |denominator|;
   6.7 the worst found), the lowpass also eps / (1 - cos w0) for its 1 - cos w0: about 2 eps / w0^2, 2.5e4 eps at f =
   fs / 1000. Past 0.45 fs two more terms count: the highpass's eps / (1 + cos w0) for its 1 + cos w0, the lowpass's
   term mirrored (about 2 eps / (pi - w0)^2), and in every design w0's own rounding, which moves sin w0 and tan(w0 / 2)
   by about eps / (pi - w0) relative (the highpass 335 times the bound above at 0.4995 fs, the bandpass 474 times at
   0.499995 fs). For 0.45 fs < f < 0.4995 fs the near-Nyquist test uses the larger of 1e-11 relative and the
   condition-scaled bound above. A low shelf that cuts deeply loses more (its
   terms cancel to about 2A): a cut to 60 dB is within the bound, one of 240 dB 6 times past it. A section's run
   within 4 eps (1 + G) (1 + max |y|) of the difference equation in long double, G the sum of |g| over the impulse
   response g of 1 / A(z) (0.064 of it the worst found); G grows as the poles near z = 1: 3.6e4 for a shelf at
   fs / 1000. mk_onepole_a is 1 - exp(x), not expm1: within 2 eps absolute (0.45 found), so 2 eps / a relative for
   small a; mk_twopole_rms within 8 eps / a relative (0.8 found), through 1 - b^2 (for a over 1 or under 2^-53, where
   1 - b b cancels or b rounds to 1, sqrt(a (1 + b^2) / (2 - a)^3), the same value). A-weighting's norm is a
   measurement: within 2e-4 of the chain's gain at 1 kHz, the bound 1 / (2 N sin w) of a mean of sin^2 over N samples
   (1.1e-5 found). mk_fir_lowpass's Bessel series has 29 terms, good to 2^-55 relative for beta up to 16, so a larger
   beta is refused; its taps are symmetric bit for bit and within 64 eps of max |h| of the design in long double (6.2
   found), for fc / fs from 2^-1022 (a ratio in the subnormals is refused: its taps came out up to 1.9e12 times that
   bound off). Header only, C23; no state outside the caller's objects. */
#ifndef MK_DSP_H
#define MK_DSP_H
#include <math.h>
#include <stddef.h>

#define MK_DSP_PI 3.14159265358979323846
#define MK_FIR_BETA_MAX 16.0 /* the 29-term series of I0 is good to 2^-55 relative up to here */

typedef struct { double b0, b1, b2, a1, a2, z1, z2; } mk_biquad;

/* one sample through the section */
static inline double mk_bq_run(mk_biquad *q, double x)
{
    double y = q->b0 * x + q->z1;
    q->z1 = q->b1 * x - q->a1 * y + q->z2;
#if defined(MK_MUTATE) && MK_MUTATE == 820
    q->z2 = q->b2 * x + q->a2 * y; /* planted fault: the feedback's sign */
#else
    q->z2 = q->b2 * x - q->a2 * y;
#endif
    return y;
}

/* Every design below does its arithmetic first, with no branch before or inside it, and tests its arguments and results
   after, without branching (&, not &&), so that where a caller inlines several designs together the compiler sees each
   one's arithmetic as it was written; one branch at the end stores the section or refuses. */

static inline int mk_dsp_fin_(double v) { return isfinite(v) != 0; } /* 0 or 1, for &: isfinite's true is any nonzero */
/* the end of a design: r stored, or -1 with q untouched where ok is 0 or a coefficient is not finite */
static inline int mk_bq_store_(mk_biquad *q, const mk_biquad *r, int ok)
{
    if (!(ok & mk_dsp_fin_(r->b0) & mk_dsp_fin_(r->b1) & mk_dsp_fin_(r->b2) & mk_dsp_fin_(r->a1) & mk_dsp_fin_(r->a2))) return -1;
    *q = *r;
    return 0;
}
/* fs positive and finite, f inside (0, fs/2) */
static inline int mk_dsp_ok_(double fs, double f)
{
#if defined(MK_MUTATE) && MK_MUTATE == 838
    return (fs > 0) & (fs < (double)INFINITY) & (f > 0); /* planted fault: f at and past fs/2 accepted */
#else
    return (fs > 0) & (fs < (double)INFINITY) & (f > 0) & (2 * f < fs);
#endif
}
static inline int mk_dsp_pos_(double v) { return (v > 0) & (v < (double)INFINITY); }

/* the section from its six coefficients, divided by a0, at rest; -1 with q untouched for an a0 of 0 or a coefficient,
   given or divided, not finite */
static inline int mk_bq_set(mk_biquad *q, double b0, double b1, double b2, double a0, double a1, double a2)
{
#if defined(MK_MUTATE) && MK_MUTATE == 821
    const mk_biquad r = { b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2, 0, 0 }; /* planted fault: a2 not divided */
#else
    const mk_biquad r = { b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0, 0, 0 };
#endif
    return mk_bq_store_(q, &r, mk_dsp_fin_(b0) & mk_dsp_fin_(b1) & mk_dsp_fin_(b2) & mk_dsp_fin_(a0) & mk_dsp_fin_(a1) & mk_dsp_fin_(a2) & (a0 != 0));
}

/* lowpass 1 / (s^2 + s/Q + 1) at f; -1 if the numerator rounds to zero */
static inline int mk_bq_lowpass(mk_biquad *q, double fs, double f, double Q)
{
#if defined(MK_MUTATE) && MK_MUTATE == 822
    double w = 2 * MK_DSP_PI * f / fs, al = sin(w) / Q, c = cos(w), a0 = 1 + al; /* planted fault: alpha twice its size */
#else
    double w = 2 * MK_DSP_PI * f / fs, al = sin(w) / (2 * Q), c = cos(w), a0 = 1 + al;
#endif
    mk_biquad r;
    r.b0 = r.b2 = (1 - c) / 2 / a0; r.b1 = (1 - c) / a0; r.a1 = -2 * c / a0; r.a2 = (1 - al) / a0; r.z1 = r.z2 = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 1135
    return mk_bq_store_(q, &r, mk_dsp_ok_(fs, f) & mk_dsp_pos_(Q)); /* planted fault: accept a silent lowpass */
#else
    return mk_bq_store_(q, &r, mk_dsp_ok_(fs, f) & mk_dsp_pos_(Q) & (r.b1 != 0));
#endif
}

/* highpass s^2 / (s^2 + s/Q + 1) at f; -1 if the numerator rounds to zero */
static inline int mk_bq_highpass(mk_biquad *q, double fs, double f, double Q)
{
    double w = 2 * MK_DSP_PI * f / fs, al = sin(w) / (2 * Q), c = cos(w), a0 = 1 + al;
    mk_biquad r;
#if defined(MK_MUTATE) && MK_MUTATE == 823
    r.b0 = r.b2 = (1 + c) / 2 / a0; r.b1 = (1 + c) / a0; r.a1 = -2 * c / a0; r.a2 = (1 - al) / a0; r.z1 = r.z2 = 0; /* planted fault: b1's sign */
#else
    r.b0 = r.b2 = (1 + c) / 2 / a0; r.b1 = -(1 + c) / a0; r.a1 = -2 * c / a0; r.a2 = (1 - al) / a0; r.z1 = r.z2 = 0;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 1136
    return mk_bq_store_(q, &r, mk_dsp_ok_(fs, f) & mk_dsp_pos_(Q)); /* planted fault: accept a silent highpass */
#else
    return mk_bq_store_(q, &r, mk_dsp_ok_(fs, f) & mk_dsp_pos_(Q) & (r.b1 != 0));
#endif
}

/* bandpass (s/Q) / (s^2 + s/Q + 1) at f: 0 dB and no phase at f */
static inline int mk_bq_bandpass(mk_biquad *q, double fs, double f, double Q)
{
    double w = 2 * MK_DSP_PI * f / fs, al = sin(w) / (2 * Q), a0 = 1 + al;
#if defined(MK_MUTATE) && MK_MUTATE == 824
    const mk_biquad r = { Q * al / a0, 0 / a0, -Q * al / a0, -2 * cos(w) / a0, (1 - al) / a0, 0, 0 }; /* planted fault: the skirt-gain form (Q at f) */
#else
    const mk_biquad r = { al / a0, 0 / a0, -al / a0, -2 * cos(w) / a0, (1 - al) / a0, 0, 0 };
#endif
    return mk_bq_store_(q, &r, mk_dsp_ok_(fs, f) & mk_dsp_pos_(Q));
}

/* peak: db at f, 0 dB far from it, Q its width */
static inline int mk_bq_peak(mk_biquad *q, double fs, double f, double Q, double db)
{
#if defined(MK_MUTATE) && MK_MUTATE == 825
    double A = pow(10, db / 20), w = 2 * MK_DSP_PI * f / fs, al = sin(w) / (2 * Q), a0 = 1 + al / A; /* planted fault: A the amplitude, not its root */
#else
    double A = pow(10, db / 40), w = 2 * MK_DSP_PI * f / fs, al = sin(w) / (2 * Q), a0 = 1 + al / A;
#endif
    mk_biquad r;
    r.b0 = (1 + al * A) / a0; r.b1 = -2 * cos(w) / a0; r.b2 = (1 - al * A) / a0; r.a1 = r.b1; r.a2 = (1 - al / A) / a0; r.z1 = r.z2 = 0;
    return mk_bq_store_(q, &r, mk_dsp_ok_(fs, f) & mk_dsp_pos_(Q) & mk_dsp_fin_(db));
}

/* low shelf: db at 0 Hz, db/2 at f, 0 dB at fs/2; S the slope, 1 the steepest without overshoot */
static inline int mk_bq_lowshelf(mk_biquad *q, double fs, double f, double S, double db)
{
#if defined(MK_MUTATE) && MK_MUTATE == 826
    double A = pow(10, db / 40), w = 2 * MK_DSP_PI * f / fs, c = cos(w), al = sin(w) / 2 * sqrt((A + 1 / A) * (1 / S - 1) + 2), sa = 2 * A * al; /* planted fault: A where sqrt(A) belongs */
#else
    double A = pow(10, db / 40), w = 2 * MK_DSP_PI * f / fs, c = cos(w), al = sin(w) / 2 * sqrt((A + 1 / A) * (1 / S - 1) + 2), sa = 2 * sqrt(A) * al;
#endif
    double a0 = (A + 1) + (A - 1) * c + sa;
    mk_biquad r;
    r.b0 = A * ((A + 1) - (A - 1) * c + sa) / a0; r.b1 = 2 * A * ((A - 1) - (A + 1) * c) / a0; r.b2 = A * ((A + 1) - (A - 1) * c - sa) / a0;
    r.a1 = -2 * ((A - 1) + (A + 1) * c) / a0; r.a2 = ((A + 1) + (A - 1) * c - sa) / a0; r.z1 = r.z2 = 0;
    return mk_bq_store_(q, &r, mk_dsp_ok_(fs, f) & mk_dsp_pos_(S) & mk_dsp_fin_(db));
}

/* order (1 or 2) equal real poles at f, zeros at fs/2: unit gain at 0 Hz */
static inline int mk_bq_poles_lp(mk_biquad *q, double fs, double f, int order)
{
#if defined(MK_MUTATE) && MK_MUTATE == 827
    double w = MK_DSP_PI * f / fs; /* planted fault: not prewarped */
#else
    double w = tan(MK_DSP_PI * f / fs);
#endif
    mk_biquad r;
    if (order == 1) { double a0 = 1 + w; r.b0 = r.b1 = w / a0; r.b2 = 0; r.a1 = (w - 1) / a0; r.a2 = 0; }
    else { double a0 = 1 + 2 * w + w * w; r.b0 = w * w / a0; r.b1 = 2 * r.b0; r.b2 = r.b0; r.a1 = (2 * w * w - 2) / a0; r.a2 = (1 - 2 * w + w * w) / a0; }
    r.z1 = r.z2 = 0;
    return mk_bq_store_(q, &r, mk_dsp_ok_(fs, f) & ((order == 1) | (order == 2)));
}
/* order (1 or 2) equal real poles at f, as many zeros at 0 Hz: unit gain at fs/2 */
static inline int mk_bq_poles_hp(mk_biquad *q, double fs, double f, int order)
{
    double w = tan(MK_DSP_PI * f / fs);
    mk_biquad r;
    if (order == 1) { double a0 = 1 + w; r.b0 = r.b1 = w / a0; r.b2 = 0; r.a1 = (w - 1) / a0; r.a2 = 0; }
    else { double a0 = 1 + 2 * w + w * w; r.b0 = w * w / a0; r.b1 = 2 * r.b0; r.b2 = r.b0; r.a1 = (2 * w * w - 2) / a0; r.a2 = (1 - 2 * w + w * w) / a0; }
    r.z1 = r.z2 = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 828
    if (order == 1) { double w2 = tan(MK_DSP_PI * f / fs), a0 = 1 + w2; r.b0 = 1 / a0; r.b1 = -1 / a0; }
    else { double w2 = tan(MK_DSP_PI * f / fs), a0 = 1 + 2 * w2 + w2 * w2; r.b0 = 1 / a0; r.b1 = -1 / a0; r.b2 = 1 / a0; } /* planted fault: b1 -1, not -2 */
#else
    if (order == 1) { double w2 = tan(MK_DSP_PI * f / fs), a0 = 1 + w2; r.b0 = 1 / a0; r.b1 = -1 / a0; }
    else { double w2 = tan(MK_DSP_PI * f / fs), a0 = 1 + 2 * w2 + w2 * w2; r.b0 = 1 / a0; r.b1 = -2 / a0; r.b2 = 1 / a0; }
#endif
    return mk_bq_store_(q, &r, mk_dsp_ok_(fs, f) & ((order == 1) | (order == 2)));
}


typedef struct { mk_biquad s[4]; double norm; } mk_aweight;
/* the four sections at rest and norm; -1 with a untouched for fs not above 2 x 12194 Hz, the last pole's Nyquist, or
   above 2^31 - 1 (the measuring run counts its samples in an int) */
static inline int mk_aweight_init(mk_aweight *a, double fs)
{
    if (!(fs > 2 * 12194.0 && fs <= 2147483647.0)) return -1;
    mk_aweight r;
#if defined(MK_MUTATE) && MK_MUTATE == 829
    int bad = mk_bq_poles_hp(&r.s[0], fs, 20.6, 2) | mk_bq_poles_hp(&r.s[1], fs, 107.7, 1) | mk_bq_poles_hp(&r.s[2], fs, 737.9, 2); /* planted fault: a pole doubled */
#else
    int bad = mk_bq_poles_hp(&r.s[0], fs, 20.6, 2) | mk_bq_poles_hp(&r.s[1], fs, 107.7, 1) | mk_bq_poles_hp(&r.s[2], fs, 737.9, 1);
#endif
    if (bad | mk_bq_poles_lp(&r.s[3], fs, 12194, 2)) return -1;
    mk_biquad f[4] = { r.s[0], r.s[1], r.s[2], r.s[3] };
    double p = 0;
    int n = (int)(fs / 2);
    for (int i = 0; i < n; i++) {
        double x = sin(2 * MK_DSP_PI * 1000 * i / fs), y = x;
        for (int k = 0; k < 4; k++) y = mk_bq_run(&f[k], y);
#if defined(MK_MUTATE) && MK_MUTATE == 830
        p += y * y; /* planted fault: the start's transient measured too */
#else
        if (i > n / 2) p += y * y;
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 830
    r.norm = sqrt(p / n * 2);
#else
    r.norm = sqrt(p / (n - n / 2 - 1) * 2);
#endif
    if (!(r.norm > 0 && r.norm < (double)INFINITY)) return -1;
    *a = r;
    return 0;
}
/* one sample through the chain, divided by norm */
static inline double mk_aweight_run(mk_aweight *a, double x)
{
    return mk_bq_run(&a->s[3], mk_bq_run(&a->s[2], mk_bq_run(&a->s[1], mk_bq_run(&a->s[0], x)))) / a->norm;
}

/* 1 - exp(-2 pi fc / fs); fc 0 gives 0 (a one-pole that holds its value); NaN for fs not positive and finite or fc
   negative, infinite or NaN */
static inline double mk_onepole_a(double fs, double fc)
{
    if (!(mk_dsp_pos_(fs) && fc >= 0 && fc < (double)INFINITY)) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 831
    return 1 - exp(-MK_DSP_PI * fc / fs); /* planted fault: the corner at 2 fc */
#else
    double exponent = -2 * MK_DSP_PI * fc / fs;
#if defined(MK_MUTATE) && MK_MUTATE == 1053
    ; /* planted fault 1053: the product past the range kept */
#else
    if (!isfinite(exponent)) exponent = -2 * MK_DSP_PI * (fc / fs);
#endif
    return 1 - exp(exponent);
#endif
}
/* the rms of unit white noise through two one-poles of coefficient a; NaN for a outside (0, 2), where |1 - a| < 1 */
static inline double mk_twopole_rms(double a)
{
    if (!(a > 0 && a < 2)) return (double)NAN;
    double b = 1 - a;
#if !(defined(MK_MUTATE) && MK_MUTATE == 847) /* planted fault 847: 1 - b^2 left to cancel at both ends */
    if (a > 1 || a < 0x1p-53) {
#if defined(MK_MUTATE) && MK_MUTATE == 1054
        ; /* planted fault 1054: a under the range in the radicand */
#else
        if (a < 0x1p-1020) return sqrt(a) * sqrt((1 + b * b) / pow(2 - a, 3));
#endif
        return sqrt(a * (1 + b * b) / pow(2 - a, 3)); /* the same value, 1 - b^2 = a (2 - a) */
    }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 832
    return a * a * sqrt((1 + b * b) / pow(1 - b * b, 2)); /* planted fault: one pole's power */
#else
    return a * a * sqrt((1 + b * b) / pow(1 - b * b, 3));
#endif
}

/* h[ntap]: the lowpass cut at fc (Hz, at rate fs) by a sinc on a symmetric Kaiser window of shape beta (0 is the
   rectangle), the taps divided by their sum (unit gain at 0 Hz). -1 with h untouched for h NULL, ntap under 2, fs not
   positive and finite, fc / fs not inside [2^-1022, 1/2) (so 0 and the subnormals are refused), beta not in
   [0, MK_FIR_BETA_MAX]. */
static inline int mk_fir_lowpass(double *h, int ntap, double fs, double fc, double beta)
{
    if (!h || ntap < 2 || !mk_dsp_pos_(fs) || !(beta >= 0 && beta <= MK_FIR_BETA_MAX)) return -1;
    const double fn = fc / fs;
#if defined(MK_MUTATE) && MK_MUTATE == 930
    if (!(fn > 0 && fn < 0.5)) return -1; /* planted fault 930: a ratio in the subnormals taken */
#else
    if (!(fn >= 0x1p-1022 && fn < 0.5)) return -1;
#endif
    double sum = 0, i0 = 1, t = 1;
    for (int k = 1; k < 30; k++) { t *= (beta / 2) / k; i0 += t * t; }
    for (int n = 0; n < ntap; n++) {
        double x = n - (ntap - 1) / 2.0, r = 2 * x / (ntap - 1), a = beta * sqrt(1 - r * r), w = 1, u = 1;
#if defined(MK_MUTATE) && MK_MUTATE == 833
        for (int k = 1; k < 30; k++) { u *= (a / 2) / k; w += u; } /* planted fault: the series' terms not squared */
#else
        for (int k = 1; k < 30; k++) { u *= (a / 2) / k; w += u * u; }
#endif
        h[n] = (x == 0 ? 2 * fn : sin(2 * MK_DSP_PI * fn * x) / (MK_DSP_PI * x)) * w / i0;
        sum += h[n];
    }
#if defined(MK_MUTATE) && MK_MUTATE == 834
    (void)sum; /* planted fault: not divided by the sum */
#else
    for (int n = 0; n < ntap; n++) h[n] /= sum;
#endif
    return 0;
}

typedef struct { double *b; long w, mask; } mk_delay;
/* the ring buf[len], len a power of 2 from 4, zeroed; -1 with d and buf untouched otherwise */
static inline int mk_delay_init(mk_delay *d, double *buf, long len)
{
#if defined(MK_MUTATE) && MK_MUTATE == 839
    if (!buf || len < 4) return -1; /* planted fault: a length not a power of 2 accepted */
#else
    if (!buf || len < 4 || (len & (len - 1))) return -1;
#endif
    for (long i = 0; i < len; i++) buf[i] = 0;
    d->b = buf, d->w = 0, d->mask = len - 1;
    return 0;
}
static inline void mk_delay_write(mk_delay *d, double x)
{
    d->b[d->w & d->mask] = x;
    d->w++;
}
/* what was written n writes before the next one, n from 2 to len - 1 (NaN outside, NaN included) */
static inline double mk_delay_read(const mk_delay *d, double n)
{
    if (!(n >= 2 && n <= (double)d->mask)) return (double)NAN;
    double p = (double)d->w - n, fl = floor(p), f = p - fl;
    long i = (long)fl;
#if defined(MK_MUTATE) && MK_MUTATE == 1052
    ; /* planted fault 1052: a whole delay interpolated */
#else
    if (f == 0) return d->b[i & d->mask];
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 836
    double a = d->b[i & d->mask], b = d->b[i & d->mask], c = d->b[(i + 1) & d->mask], e = d->b[(i + 2) & d->mask]; /* planted fault: a read at i, not i - 1 */
#else
    double a = d->b[(i - 1) & d->mask], b = d->b[i & d->mask], c = d->b[(i + 1) & d->mask], e = d->b[(i + 2) & d->mask];
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 835
    return b + f * (-a / 6 - b / 2 + c - e / 6 + f * ((a + c) / 2 - b + f * (e - a + 3 * (b - c)) / 6)); /* planted fault: a/6 for a/3 */
#else
    return b + f * (-a / 3 - b / 2 + c - e / 6 + f * ((a + c) / 2 - b + f * (e - a + 3 * (b - c)) / 6));
#endif
}

typedef struct { double *x, *y, g; int w, d, mask; } mk_allpass;
/* rings x[len] and y[len] (apart), len a power of 2 from 2, zeroed; the delay d from 1 to len, |g| < 1; -1 with a, x
   and y untouched otherwise */
static inline int mk_allpass_init(mk_allpass *a, double *x, double *y, int len, int d, double g)
{
    if (!x || !y || x == y || len < 2 || (len & (len - 1)) || d < 1 || d > len || !(fabs(g) < 1)) return -1;
    for (int i = 0; i < len; i++) x[i] = y[i] = 0;
    a->x = x, a->y = y, a->g = g, a->w = 0, a->d = d, a->mask = len - 1;
    return 0;
}
static inline double mk_allpass_run(mk_allpass *a, double in)
{
    int r = (a->w - a->d + a->mask + 1) & a->mask;
#if defined(MK_MUTATE) && MK_MUTATE == 837
    double out = a->g * in + a->x[r] + a->g * a->y[r]; /* planted fault: the feed-forward's sign */
#else
    double out = -a->g * in + a->x[r] + a->g * a->y[r];
#endif
    a->x[a->w] = in, a->y[a->w] = out, a->w = (a->w + 1) & a->mask;
    return out;
}
#endif
