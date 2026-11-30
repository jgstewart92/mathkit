/* mk_dsp.h: each design against the cookbook's formulas in long double (magnitude and phase as one complex ratio, within
   a bound of the response's condition) and its closed-form values at its own frequency; the section's run against the
   difference equation in long double; the bilinear sections against their analog prototypes at the warped frequency;
   A-weighting against IEC 61672-1's table; the one-pole coefficient and the two-pole rms; the FIR design's symmetry,
   sum, taps and response; the delay's exactness on cubics; the allpass's unit magnitude; every refusal. */
#include "../include/mk_dsp.h"
#include "t.h"
#include <complex.h>
#include <float.h>
#include <stdint.h>
#include <string.h>

#define EPS DBL_EPSILON
typedef long double complex lcx;
static const long double LPI = 3.141592653589793238462643383279502884L;

/* the section's response at w (radians a sample), from its double coefficients, in long double */
static lcx h_of(const mk_biquad *q, long double w)
{
    lcx z1 = cexpl(-I * w), z2 = z1 * z1;
    return (q->b0 + q->b1 * z1 + q->b2 * z2) / (1 + q->a1 * z1 + q->a2 * z2);
}
/* six coefficients (not divided by a0) in long double: response and condition */
static lcx h6(const long double c[6], long double w)
{
    lcx z1 = cexpl(-I * w), z2 = z1 * z1;
    return (c[0] + c[1] * z1 + c[2] * z2) / (c[3] + c[4] * z1 + c[5] * z2);
}
static long double cond6(const long double c[6], long double w)
{
    lcx z1 = cexpl(-I * w), z2 = z1 * z1;
    return (fabsl(c[0]) + fabsl(c[1]) + fabsl(c[2])) / cabsl(c[0] + c[1] * z1 + c[2] * z2) + (fabsl(c[3]) + fabsl(c[4]) + fabsl(c[5])) / cabsl(c[3] + c[4] * z1 + c[5] * z2);
}
/* the cookbook in long double: kind 0 lowpass, 1 highpass, 2 bandpass, 3 peak, 4 low shelf */
static void rbj(int kind, long double fs, long double f, long double Q, long double db, long double S, long double c[6])
{
    long double w = 2 * LPI * f / fs, cw = cosl(w), sw = sinl(w), al = sw / (2 * Q), A = powl(10, db / 40);
    switch (kind) {
    case 0: c[0] = (1 - cw) / 2, c[1] = 1 - cw, c[2] = (1 - cw) / 2, c[3] = 1 + al, c[4] = -2 * cw, c[5] = 1 - al; break;
    case 1: c[0] = (1 + cw) / 2, c[1] = -(1 + cw), c[2] = (1 + cw) / 2, c[3] = 1 + al, c[4] = -2 * cw, c[5] = 1 - al; break;
    case 2: c[0] = al, c[1] = 0, c[2] = -al, c[3] = 1 + al, c[4] = -2 * cw, c[5] = 1 - al; break;
    case 3: c[0] = 1 + al * A, c[1] = -2 * cw, c[2] = 1 - al * A, c[3] = 1 + al / A, c[4] = -2 * cw, c[5] = 1 - al / A; break;
    default: {
        long double a = sw / 2 * sqrtl((A + 1 / A) * (1 / S - 1) + 2), sa = 2 * sqrtl(A) * a;
        c[0] = A * ((A + 1) - (A - 1) * cw + sa), c[1] = 2 * A * ((A - 1) - (A + 1) * cw), c[2] = A * ((A + 1) - (A - 1) * cw - sa);
        c[3] = (A + 1) + (A - 1) * cw + sa, c[4] = -2 * ((A - 1) + (A + 1) * cw), c[5] = (A + 1) + (A - 1) * cw - sa;
    }
    }
}
static int design(int kind, mk_biquad *q, double fs, double f, double Q, double db, double S)
{
    switch (kind) {
    case 0: return mk_bq_lowpass(q, fs, f, Q);
    case 1: return mk_bq_highpass(q, fs, f, Q);
    case 2: return mk_bq_bandpass(q, fs, f, Q);
    case 3: return mk_bq_peak(q, fs, f, Q, db);
    default: return mk_bq_lowshelf(q, fs, f, S, db);
    }
}
static const char *kname[5] = { "lowpass", "highpass", "bandpass", "peak", "low shelf" };

/* a section untouched: its bytes the sentinel's */
static mk_biquad sentinel(void) { mk_biquad s; memset(&s, 0x5a, sizeof s); return s; }
static int untouched(const mk_biquad *q) { mk_biquad s = sentinel(); return !memcmp(q, &s, sizeof s); }

/* one-pole impulse-response energy, the two-pole rms in long double */
static long double twopole_ld(long double a)
{
    long double b = 1 - a, s = 0, t = a * a;
    for (long n = 0; n < 100000000; n++) {
        long double h = t * (n + 1);
        s += h * h;
        t *= b;
        if (h * h < 1e-40L * s && n > 10) break;
    }
    return sqrtl(s);
}
/* the FIR design in long double: the series run to its end */
static void fir_ld(long double *h, int ntap, long double fn, long double beta)
{
    long double sum = 0, i0 = 1, t = 1;
    for (int k = 1; k < 200; k++) { t *= (beta / 2) / k; i0 += t * t; }
    for (int n = 0; n < ntap; n++) {
        long double x = n - (ntap - 1) / 2.0L, r = 2 * x / (ntap - 1), a = beta * sqrtl(fmaxl(0, 1 - r * r)), w = 1, u = 1;
        for (int k = 1; k < 200; k++) { u *= (a / 2) / k; w += u * u; }
        h[n] = (x == 0 ? 2 * fn : sinl(2 * LPI * fn * x) / (LPI * x)) * w / i0;
        sum += h[n];
    }
    for (int n = 0; n < ntap; n++) h[n] /= sum;
}
static long double fir_mag(const double *h, int ntap, long double w)
{
    lcx s = 0;
    for (int n = 0; n < ntap; n++) s += h[n] * cexpl(-I * w * n);
    return cabsl(s);
}

#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static void range_rows(void)
{
    mk_biquad low = sentinel(), high = sentinel();
    int rl = mk_bq_lowpass(&low, 48000, 1e-6, 0.7071);
    int rh = mk_bq_highpass(&high, 48000, nextafter(24000.0, 0.0), 0.7071);
    CHECK(rl == -1 && untouched(&low), "lowpass with a rounded-zero numerator: status %d (-1), section unchanged %d (1)", rl, untouched(&low));
    CHECK(rh == -1 && untouched(&high), "highpass with a rounded-zero numerator: status %d (-1), section unchanged %d (1)", rh, untouched(&high));
    double ring[4];
    mk_delay d;
    mk_delay_init(&d, ring, 4);
    mk_delay_write(&d, INFINITY);
    mk_delay_write(&d, 1);
    mk_delay_write(&d, 2);
    mk_delay_write(&d, 3);
    const double r2 = mk_delay_read(&d, 2);
    CHECK(r2 == 2, "mk_delay_read at a whole delay of 2 reads that sample (2), the infinite one beside it of weight 0 left out: %.17g", r2);
    const double one = mk_onepole_a(0x1p1023, 0x1p1022);
    CHECK(fabs(one - (1 - exp(-T_PI))) <= 2 * DBL_EPSILON, "mk_onepole_a(2^1023, 2^1022), fc / fs = 2: %.17g (1 - e^-pi %.17g)", one, 1 - exp(-T_PI));
    const double rms = mk_twopole_rms(DBL_TRUE_MIN);
    CHECK(rms == 0x1p-538, "mk_twopole_rms at a = 2^-1074: %a (2^-538: sqrt(a) / 2, a's square root taken apart)", rms);
}
int main(void)
{
    CHECK(system("sh test/docs.sh dsp-readme") == 0, "the filter usage notes give the tested near-Nyquist band and tolerance");
    CHECK(system("sh test/docs.sh dsp-header") == 0, "the filter header gives the tested near-Nyquist band and tolerance");
    /* ---- the designs against the cookbook in long double ---- */
    static const double rates[] = { 8000, 44100, 48000, 96000, 192000 }, frac[] = { 1e-3, 0.01, 0.1, 0.25, 0.4, 0.49 }, Qs[] = { 0.1, 0.7071, 1, 5, 30 }, dbs[] = { -24, -6, 0, 3, 18 }, Ss[] = { 0.3, 0.7071, 1 };
    for (int kind = 0; kind < 5; kind++) {
        long double worst = 0;
        long n = 0, bad = 0;
        for (int ir = 0; ir < 5; ir++) for (int jf = 0; jf < 6; jf++) for (int kq = 0; kq < 5; kq++) for (int ld = 0; ld < 5; ld++) for (int ms = 0; ms < 3; ms++) {
            if (kind < 3 && (ld || ms)) continue;
            if (kind == 3 && ms) continue;
            if (kind == 4 && kq) continue;
            double fs = rates[ir], f = frac[jf] * fs, Q = Qs[kq], db = dbs[ld], S = Ss[ms];
            mk_biquad q;
            if (design(kind, &q, fs, f, Q, db, S)) { bad++; continue; }
            long double c[6];
            rbj(kind, fs, f, Q, db, S, c);
            long double ws[] = { 0, 0.25L * 2 * LPI * f / fs, 0.5L * 2 * LPI * f / fs, 2 * LPI * f / fs, 2 * 2 * LPI * f / fs, 0.45L * 2 * LPI, 0.499L * 2 * LPI };
            for (int k = 0; k < 7; k++) {
                if (ws[k] >= LPI) continue;
                if ((kind == 1 || kind == 2) && k == 0) continue; /* a zero of the response at 0 Hz */
                /* the lowpass forms 1 - cos w0, whose rounding costs eps / (1 - cos w0) of its gain */
                long double cd = cond6(c, ws[k]) + (kind == 0 ? 1 / (1 - cosl(2 * LPI * f / fs)) : 0), e = cabsl(h_of(&q, ws[k]) / h6(c, ws[k]) - 1) / (EPS * cd);
                if (!isfinite(e)) { bad++; continue; }
                if (e > worst) worst = e;
                n++;
            }
        }
        CHECK(bad == 0 && n > 50 && worst <= 32, "%s: the response at %ld points against the cookbook in long double within 32 eps x (condition + the lowpass's 1 / (1 - cos w0)) (worst %.2Lf)", kname[kind], n, worst);
    }
    /* closed forms at the design's own frequency (exact in exact arithmetic) */
    {
        long double worst = 0;
        int n = 0, bad = 0;
        for (int ir = 0; ir < 5; ir++) for (int jf = 1; jf < 5; jf++) for (int kq = 1; kq < 4; kq++) {
            double fs = rates[ir], f = frac[jf] * fs, Q = Qs[kq];
            long double w0 = 2 * LPI * f / fs;
            mk_biquad q;
            struct { int kind; double db; lcx want; long double at; } cases[] = {
                { 0, 0, -I * (long double)Q, w0 }, { 1, 0, I * (long double)Q, w0 }, { 2, 0, 1, w0 }, { 3, 12, powl(10, 12 / 20.0L), w0 },
                { 3, -18, powl(10, -18 / 20.0L), w0 }, { 4, 12, powl(10, 12 / 20.0L), 0 }, { 4, -9, powl(10, -9 / 20.0L), 0 }, { 4, 12, 1, LPI },
            };
            for (int k = 0; k < 8; k++) {
                if (design(cases[k].kind, &q, fs, f, Q, cases[k].db, 1)) { bad++; continue; }
                long double c[6];
                rbj(cases[k].kind, fs, f, Q, cases[k].db, 1, c);
                long double e = cabsl(h_of(&q, cases[k].at) - cases[k].want) / cabsl(cases[k].want) / (EPS * cond6(c, cases[k].at));
                if (e > worst) worst = e;
                n++;
            }
            /* the shelf at f: half its gain, the phase not fixed */
            if (mk_bq_lowshelf(&q, fs, f, 0.5, 10)) bad++;
            else {
                long double c[6];
                rbj(4, fs, f, 0, 10, 0.5, c);
                long double e = fabsl(cabsl(h_of(&q, w0)) - powl(10, 10 / 40.0L)) / powl(10, 10 / 40.0L) / (EPS * cond6(c, w0));
                if (e > worst) worst = e;
                n++;
            }
        }
        CHECK(bad == 0 && worst <= 32, "closed forms at f (%d): lowpass Q at -90 deg, highpass Q at +90, bandpass 1, peak 10^(db/20), shelf db at 0 Hz, 0 dB at fs/2, db/2 at f; within 32 eps x condition (worst %.2Lf)", n, worst);
    }
    /* mk_bq_set divides by a0 and leaves the section at rest */
    {
        mk_biquad q = sentinel();
        int r = mk_bq_set(&q, 1, 2, 3, 2, 0.5, -0.25);
        CHECK(r == 0 && q.b0 == 0.5 && q.b1 == 1 && q.b2 == 1.5 && q.a1 == 0.25 && q.a2 == -0.125 && q.z1 == 0 && q.z2 == 0, "mk_bq_set: divided by a0 = 2 exactly, at rest");
    }
    /* ---- the section's run against the difference equation in long double ---- */
    {
        long double worst = 0;
        int n = 0, bad = 0;
        for (int kind = 0; kind < 7; kind++) for (int ir = 0; ir < 5; ir++) for (int jf = 0; jf < 5; jf++) {
            double fs = rates[ir], f = frac[jf] * fs;
            mk_biquad q;
            int r = kind < 5 ? design(kind, &q, fs, f, 2, 6, 0.7) : kind == 5 ? mk_bq_poles_lp(&q, fs, f, 2) : mk_bq_poles_hp(&q, fs, f, 2);
            if (r) { bad++; continue; }
            enum { N = 4096 };
            long double y1 = 0, y2 = 0, x1 = 0, x2 = 0, s1 = 0, e = 0, ymax = 0;
            double xs[N];
            for (int i = 0; i < N; i++) xs[i] = i == 0 ? 1 : (i < 2048 ? 0 : t_rand());
            long double yl[N];
            for (int i = 0; i < N; i++) {
                long double x = xs[i], y = q.b0 * x + q.b1 * x1 + q.b2 * x2 - q.a1 * y1 - q.a2 * y2;
                x2 = x1, x1 = x, y2 = y1, y1 = y, yl[i] = y;
                if (i < 2048) s1 += fabsl(y);
            }
            for (int i = 0; i < N; i++) {
                double y = mk_bq_run(&q, xs[i]);
                long double d = fabsl(y - yl[i]);
                if (d > e) e = d;
                if (fabsl(yl[i]) > ymax) ymax = fabsl(yl[i]);
            }
            /* a step's roundings, a few eps of |x| and |y|, reach the output through 1 / A(z): G the sum of |g|, g its
               impulse response */
            long double g1 = 0, g2 = 0, G = 0;
            for (int i = 0; i < 400000; i++) { long double g = (i == 0) - q.a1 * g1 - q.a2 * g2; g2 = g1, g1 = g, G += fabsl(g); }
            long double b = 4 * EPS * (1 + G) * (1 + ymax);
            (void)s1;
            if (e / b > worst) worst = e / b;
            n++;
        }
        CHECK(bad == 0 && worst <= 1, "the run, %d sections (an impulse, then noise): within 4 eps (1 + G) (1 + max |y|) of the difference equation in long double, G the sum of |g|, g the impulse response of 1 / A(z) (worst %.3Lf)", n, worst);
    }
    /* ---- the bilinear sections against their analog prototypes at the warped frequency ---- */
    {
        long double worst = 0;
        int n = 0, bad = 0;
        static const double fk[] = { 1, 20.6, 107.7, 1000, 12194, 20000 };
        for (int ir = 1; ir < 5; ir++) for (int jf = 0; jf < 6; jf++) for (int order = 1; order <= 2; order++) for (int hp = 0; hp < 2; hp++) {
            double fs = rates[ir], f = fk[jf];
            mk_biquad q;
            if ((hp ? mk_bq_poles_hp : mk_bq_poles_lp)(&q, fs, f, order)) { bad++; continue; }
            long double wk = tanl(LPI * f / fs), c[6];
            long double ws[] = { 0.1L * f, 0.5L * f, f, 2.0L * f, 0.25L * fs, 0.45L * fs };
            /* prototype as six coefficients for the condition: (w (1 + z^-1))^n over ((1 + w) + (w - 1) z^-1)^n, or (1 - z^-1)^n */
            if (order == 1) { c[0] = hp ? 1 : wk, c[1] = hp ? -1 : wk, c[2] = 0, c[3] = 1 + wk, c[4] = wk - 1, c[5] = 0; }
            else { long double g = hp ? 1 : wk * wk; c[0] = g, c[1] = hp ? -2 : 2 * g, c[2] = g, c[3] = (1 + wk) * (1 + wk), c[4] = 2 * (wk * wk - 1), c[5] = (wk - 1) * (wk - 1); }
            for (int k = 0; k < 6; k++) {
                long double wd = 2 * LPI * ws[k] / fs;
                if (wd >= LPI) continue;
                lcx s = I * tanl(wd / 2), one = hp ? s / (s + wk) : wk / (s + wk), want = order == 1 ? one : one * one;
                long double e = cabsl(h_of(&q, wd) / want - 1) / (EPS * cond6(c, wd));
                if (e > worst) worst = e;
                n++;
            }
            lcx at = h_of(&q, 2 * LPI * f / fs), want = cpowl(hp ? (1 + I) / 2 : (1 - I) / 2, order);
            long double e = cabsl(at / want - 1) / (EPS * cond6(c, 2 * LPI * f / fs));
            if (e > worst) worst = e;
            n++;
        }
        CHECK(bad == 0 && worst <= 32, "poles_lp and poles_hp, orders 1 and 2, %d points: the analog (w / (s + w))^n and (s / (s + w))^n at s = j tan(w/2), w = tan(pi f / fs), and at f 2^(-n/2) at -+45 n deg; within 32 eps x condition (worst %.2Lf)", n, worst);
    }
    /* ---- A-weighting ---- */
    {
        /* IEC 61672-1:2013 Table 3, A-weighting in dB at the nominal frequencies 10 Hz to 20 kHz (the values are those
           of exact frequencies 1000 x 10^(k/10)); taken from memory of the standard (UNVERIFIED against its text),
           and equal within 0.05 dB to its Annex E formula at the exact frequencies */
        static const double iec[34] = { -70.4, -63.4, -56.7, -50.5, -44.7, -39.4, -34.6, -30.2, -26.2, -22.5, -19.1, -16.1, -13.4, -10.9, -8.6, -6.6, -4.8,
                                        -3.2, -1.9, -0.8, 0.0, 0.6, 1.0, 1.2, 1.3, 1.2, 1.0, 0.5, -0.1, -1.1, -2.5, -4.3, -6.6, -9.3 };
        mk_aweight a;
        int r = mk_aweight_init(&a, 3e6);
        double worst = 0;
        for (int k = 0; k < 34 && !r; k++) {
            long double fe = 1000 * powl(10, (k - 20) / 10.0L), w = 2 * LPI * fe / 3e6;
            lcx h = 1;
            for (int s = 0; s < 4; s++) h *= h_of(&a.s[s], w);
            double db = (double)(20 * log10l(cabsl(h) / a.norm)), d = fabs(db - iec[k]);
            if (d > worst) worst = d;
        }
        CHECK(r == 0 && worst <= 0.07, "A-weighting at fs 3 MHz (no warping to speak of) against IEC 61672-1's table at its 34 frequencies, 10 Hz to 20 kHz: within 0.07 dB (the table's rounding 0.05, the rounded poles 0.005, norm 0.004, warping 0.003; worst %.4f)", worst);
        /* the norm against the chain's exact gain at 1 kHz */
        static const double ars[] = { 32000, 44100, 48000, 96000, 192000, 3e6 };
        double wn = 0;
        int bad = 0;
        for (int k = 0; k < 6; k++) {
            if (mk_aweight_init(&a, ars[k])) { bad++; continue; }
            lcx h = 1;
            for (int s = 0; s < 4; s++) h *= h_of(&a.s[s], 2 * LPI * 1000 / ars[k]);
            double e = (double)fabsl(a.norm / cabsl(h) - 1);
            if (e > wn) wn = e;
        }
        /* the mean of sin^2 over N = fs/4 samples is 1/2 within 1 / (2 N sin w): the gain within 1.6e-4 at any fs here */
        CHECK(bad == 0 && wn <= 2e-4, "A-weighting's norm, a measured gain, within 2e-4 of the chain's exact gain at 1 kHz at 6 rates, 32 kHz to 3 MHz (worst %.2e)", wn);
        static const double nr[5] = { 32000, 44100, 48000, 96000, 192000 }, nb[5] = { 0x1.990f4d8a202efp-1, 0x1.981342d43b037p-1, 0x1.97e0be037f628p-1, 0x1.970337a4d9d32p-1, 0x1.96c81b5d01e6p-1 };
        int same = 1;
        for (int k = 0; k < 5; k++) same &= mk_aweight_init(&a, nr[k]) == 0 && !memcmp(&a.norm, &nb[k], sizeof a.norm);
        CHECK(same, "A-weighting's norm at 32, 44.1, 48, 96 and 192 kHz: the bytes recorded for this version");
        /* a 1 kHz sine through mk_aweight_run at 48 kHz: 0 dB */
        mk_aweight_init(&a, 48000);
        double p = 0;
        for (int i = 0; i < 48000; i++) {
            double y = mk_aweight_run(&a, sin(2 * T_PI * 1000 * i / 48000.0));
            if (i >= 24000) p += y * y;
        }
        double g = sqrt(2 * p / 24000);
        CHECK(fabs(g - 1) <= 4e-4, "A-weighting run on a 1 kHz sine at 48 kHz: gain %.6f, within 4e-4 of 1 (the norm's 2e-4 and this run's own)", g);
        /* at 48 kHz the sections are bilinear: their product is the analog chain at the warped frequency (the poles check
           covers each); what that costs against the table near fs/2 is printed */
        for (int k = 20; k < 34; k++) {
            long double fe = 1000 * powl(10, (k - 20) / 10.0L);
            lcx h = 1;
            for (int s = 0; s < 4; s++) h *= h_of(&a.s[s], 2 * LPI * fe / 48000);
            printf("INFO  A-weighting at 48 kHz, %.0Lf Hz: %+.2f dB against the table's %+.1f\n", fe, (double)(20 * log10l(cabsl(h) / a.norm)), iec[k]);
        }
        mk_aweight u;
        memset(&u, 0x5a, sizeof u);
        mk_aweight s0 = u;
        int rf = mk_aweight_init(&u, 2 * 12194.0) | mk_aweight_init(&u, 22050) | mk_aweight_init(&u, 2147483648.0) | mk_aweight_init(&u, NAN) | mk_aweight_init(&u, -48000);
        CHECK(rf == -1 && !memcmp(&u, &s0, sizeof u) && mk_aweight_init(&a, 24389) == 0, "A-weighting refuses fs 24388 (2 x 12194), 22050, 2^31, NaN, -48000 with the object untouched; takes 24389");
    }
    /* ---- one-pole coefficient ---- */
    {
        double worst = 0;
        int n = 0;
        for (int ir = 0; ir < 5; ir++) for (int k = 0; k <= 200; k++) {
            double fs = rates[ir], fc = k == 0 ? 0 : 0.5 * fs * pow(10, -6.0 * (200 - k) / 200);
            double a = mk_onepole_a(fs, fc);
            long double al = 1 - expl(-2 * LPI * fc / fs);
            double e = (double)fabsl(a - al) / EPS;
            if (e > worst) worst = e;
            n++;
        }
        CHECK(worst <= 2 && mk_onepole_a(48000, 0) == 0, "mk_onepole_a at %d corners, 5e-7 to 1/2 of 5 rates: within 2 eps absolute of 1 - exp in long double (worst %.2f eps); fc 0 gives 0", n, worst);
        int nan = isnan(mk_onepole_a(0, 100)) + isnan(mk_onepole_a(-1, 100)) + isnan(mk_onepole_a(NAN, 100)) + isnan(mk_onepole_a((double)INFINITY, 100)) + isnan(mk_onepole_a(48000, -1)) + isnan(mk_onepole_a(48000, NAN)) + isnan(mk_onepole_a(48000, (double)INFINITY));
        CHECK(nan == 7, "mk_onepole_a: NaN for fs 0, -1, NaN, inf and fc -1, NaN, inf (%d of 7)", nan);
    }
    /* ---- two-pole rms ---- */
    {
        double worst = 0;
        static const double as[] = { 1e-4, 1e-3, 0.01, 0.1, 0.5, 1, 1.5, 1.9 };
        for (int k = 0; k < 8; k++) {
            double e = (double)fabsl(mk_twopole_rms(as[k]) / twopole_ld(as[k]) - 1) * as[k] / EPS;
            if (e > worst) worst = e;
        }
        CHECK(worst <= 8, "mk_twopole_rms against the impulse response's energy summed in long double, a 1e-4 to 1.9: within 8 eps / a relative (worst %.2f)", worst);
        double wr = 0;
        static const double an[] = { 0.01, 0.1, 0.5, 1.0, 1.5 };
        for (int k = 0; k < 5; k++) {
            double y1 = 0, y2 = 0, p = 0, a = an[k];
            long m = 0;
            for (long i = 0; i < 4000000; i++) {
                double x = sqrt(3.0) * t_rand();
                y1 += a * (x - y1), y2 += a * (y1 - y2);
                if (i >= 10000) p += y2 * y2, m++;
            }
            double e = fabs(sqrt(p / (double)m) / mk_twopole_rms(a) - 1);
            if (e > wr) wr = e;
        }
        CHECK(wr <= 0.02, "mk_twopole_rms against a simulated run, 4e6 samples of unit white noise through two one-poles, a 0.01 to 1.5: within 2 %% (worst %.4f)", wr);
        int nan = isnan(mk_twopole_rms(0)) + isnan(mk_twopole_rms(2)) + isnan(mk_twopole_rms(-0.5)) + isnan(mk_twopole_rms(NAN)) + isnan(mk_twopole_rms((double)INFINITY));
        CHECK(nan == 5, "mk_twopole_rms: NaN for a 0, 2, -0.5, NaN, inf (%d of 5)", nan);
        /* the ends: a near 2 and under 2^-53, against a^2 sqrt((1 + b^2) / (a (2 - a))^3) in long double */
        static const double ae[] = { 2 - 0x1p-29, 2 - 0x1p-52, 1.999, 0x1p-57, 0x1p-1000, 0x1p-53 };
        double we = 0;
        for (int k = 0; k < 6; k++) {
            const long double a = ae[k], b = 1 - a, d = a * (2 - a), want = a * a * sqrtl((1 + b * b) / (d * d * d));
            const double e = (double)(fabsl(mk_twopole_rms(ae[k]) / want - 1) * a / EPS);
            if (!(e <= we)) we = isnan(e) ? INFINITY : e; /* a NaN stays the worst */
        }
        CHECK(we <= 8, "mk_twopole_rms at a 2 - 2^-29, 2 - 2^-52, 1.999, 2^-57, 2^-1000, 2^-53: within 8 eps / a relative of the closed form in long double (worst %.2f)", we);
    }
    /* ---- FIR design ---- */
    {
        static const int nt[] = { 2, 3, 16, 31, 64, 101 };
        static const double be[] = { 0, 4.55, 8.6, 16 }, fns[] = { 0.05, 0.25, 0.45 };
        int sym = 1, n = 0, bad = 0;
        double ws = 0, wt = 0;
        for (int i = 0; i < 6; i++) for (int j = 0; j < 4; j++) for (int k = 0; k < 3; k++) {
            double h[101];
            long double hl[101];
            if (mk_fir_lowpass(h, nt[i], 1000, fns[k] * 1000, be[j])) { bad++; continue; }
            fir_ld(hl, nt[i], fns[k], be[j]);
            double s = 0, mx = 0, e = 0;
            for (int m = 0; m < nt[i]; m++) {
                if (memcmp(&h[m], &h[nt[i] - 1 - m], sizeof h[m])) sym = 0;
                s += h[m];
                if (fabs(h[m]) > mx) mx = fabs(h[m]);
                if (fabsl(h[m] - hl[m]) > e) e = (double)fabsl(h[m] - hl[m]);
            }
            if (fabs(s - 1) / (nt[i] * EPS) > ws) ws = fabs(s - 1) / (nt[i] * EPS);
            if (e / (mx * EPS) > wt) wt = e / (mx * EPS);
            n++;
        }
        CHECK(bad == 0 && sym, "mk_fir_lowpass, %d designs (2 to 101 taps, beta 0 to 16, cut 0.05 to 0.45 of fs): symmetric bit for bit", n);
        CHECK(bad == 0 && ws <= 2, "mk_fir_lowpass: the taps sum to 1 within 2 ntap eps (worst %.2f)", ws);
        CHECK(bad == 0 && wt <= 64, "mk_fir_lowpass: the taps within 64 eps of max |h| of the design in long double, its series run to the end (worst %.2f)", wt);
        /* the response, against Kaiser's estimates: stopband A = beta / 0.1102 + 8.7 dB (beta over 4.55: A > 50) or the
           inverse of 0.5842 (A - 21)^0.4 + 0.07886 (A - 21), ripple d = 10^(-A/20) in both bands, transition (A - 8) /
           (2.285 2 pi (ntap - 1)) of fs about the cut; each within twice d */
        struct { int nt; double fs, fc, beta, A; } fr[] = { { 16, 96000, 24000, 4.55, 50.0 }, { 101, 48000, 6000, 8.6, 86.7 }, { 63, 44100, 11025, 6.0, 64.0 } };
        for (int c = 0; c < 3; c++) {
            double h[101], d = pow(10, -fr[c].A / 20), tw = (fr[c].A - 8) / (2.285 * 2 * T_PI * (fr[c].nt - 1)) * fr[c].fs, pb = 0, sb = 0;
            mk_fir_lowpass(h, fr[c].nt, fr[c].fs, fr[c].fc, fr[c].beta);
            for (int k = 0; k <= 2000; k++) {
                double f = 0.5 * fr[c].fs * k / 2000;
                long double m = fir_mag(h, fr[c].nt, 2 * LPI * f / fr[c].fs);
                if (f <= fr[c].fc - tw / 2 && fabsl(m - 1) > pb) pb = (double)fabsl(m - 1);
                if (f >= fr[c].fc + tw / 2 && m > sb) sb = (double)m;
            }
            CHECK(pb <= 2 * d && sb <= 2 * d, "mk_fir_lowpass %d taps, cut %.0f of %.0f Hz, beta %.2f: ripple %.2e below %.0f Hz and %.2e (%.1f dB) above %.0f Hz, within twice Kaiser's %.2e",
                  fr[c].nt, fr[c].fc, fr[c].fs, fr[c].beta, pb, fr[c].fc - tw / 2, sb, 20 * log10(sb), fr[c].fc + tw / 2, d);
        }
        /* the bytes recorded for this version */
        static const double rec[16] = { -0x1.aeb486929d43dp-10, -0x1.57d3c6631f415p-8, 0x1.829c34fa2333ap-7, 0x1.74938f89f6cbp-6, -0x1.4cd8f7604bebep-5, -0x1.2580ceeeedd7bp-4,
                                        0x1.1b75bde10fd8cp-3, 0x1.c8f05cb6eb9afp-2, 0x1.c8f05cb6eb9afp-2, 0x1.1b75bde10fd8cp-3, -0x1.2580ceeeedd7bp-4, -0x1.4cd8f7604bebep-5,
                                        0x1.74938f89f6cbp-6, 0x1.829c34fa2333ap-7, -0x1.57d3c6631f415p-8, -0x1.aeb486929d43dp-10 };
        double h[16];
        CHECK(mk_fir_lowpass(h, 16, 96000, 24000, 4.55) == 0 && !memcmp(h, rec, sizeof h), "mk_fir_lowpass(16, 96 kHz, 24 kHz, 4.55): the bytes recorded for this version");
        double hz[4] = { 7, 7, 7, 7 }, h0[4] = { 7, 7, 7, 7 };
        int rf = mk_fir_lowpass(NULL, 4, 1000, 100, 4) | mk_fir_lowpass(hz, 1, 1000, 100, 4) | mk_fir_lowpass(hz, 4, 0, 100, 4) | mk_fir_lowpass(hz, 4, NAN, 100, 4)
                 | mk_fir_lowpass(hz, 4, 1000, 0, 4) | mk_fir_lowpass(hz, 4, 1000, 500, 4) | mk_fir_lowpass(hz, 4, 1000, -1, 4) | mk_fir_lowpass(hz, 4, 1000, NAN, 4)
                 | mk_fir_lowpass(hz, 4, 1000, 100, -0.1) | mk_fir_lowpass(hz, 4, 1000, 100, 16.001) | mk_fir_lowpass(hz, 4, 1000, 100, NAN);
        CHECK(rf == -1 && !memcmp(hz, h0, sizeof hz) && mk_fir_lowpass(hz, 4, 1000, 100, 16) == 0, "mk_fir_lowpass refuses h NULL, ntap 1, fs 0 and NaN, fc 0, fs/2, -1, NaN, beta -0.1, 16.001, NaN, the taps untouched; takes beta 16");
        /* fc / fs in the subnormals refused (its taps would be far off); from 2^-1022 on within the bound */
        double hs[4] = { 7, 7, 7, 7 };
        const int rsub = mk_fir_lowpass(hs, 4, 1, 0x1p-1023, 4) | mk_fir_lowpass(hs, 4, 1, 0x1p-1074, 4) | mk_fir_lowpass(hs, 4, 1e20, 1e-300, 4);
        double wn = 0;
        int okn = 1;
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
            const int nn = i ? 101 : 16;
            double hn[101];
            long double hl[101];
            okn &= mk_fir_lowpass(hn, nn, 1, 0x1p-1022, j ? 16 : 0) == 0;
            fir_ld(hl, nn, 0x1p-1022L, j ? 16 : 0);
            double mx = 0, e = 0;
            for (int m = 0; m < nn; m++) mx = fmax(mx, fabs(hn[m])), e = fmax(e, (double)fabsl(hn[m] - hl[m]));
            wn = fmax(wn, e / (mx * EPS));
        }
        CHECK(rsub == -1 && !memcmp(hs, h0, sizeof hs) && okn && wn <= 64,
              "mk_fir_lowpass refuses fc / fs 2^-1023, 2^-1074 and 1e-320, the taps untouched; takes 2^-1022, its taps within 64 eps of max |h| (16 and 101 taps, beta 0 and 16: worst %.2f)", wn);
    }
    /* ---- the delay ---- */
    {
        enum { L = 1024 };
        static double buf[L];
        mk_delay d;
        CHECK(mk_delay_init(&d, buf, L) == 0, "mk_delay_init on 1024");
        /* cubics with small integer coefficients, t = 0..4999 written; reads between samples */
        static const double cf[4][4] = { { 3, -2, 1, 0.5 }, { -1, 0, 0, 1 }, { 0, 1, 0, 0 }, { 5, 0, -3, 0 } };
        double worst = 0;
        int n = 0, exact = 1;
        for (int p = 0; p < 4; p++) {
            mk_delay_init(&d, buf, L);
            for (int t = 0; t < 5000; t++) {
                double x = cf[p][0] + cf[p][1] * t * 1e-3 + cf[p][2] * t * 1e-3 * t * 1e-3 + cf[p][3] * t * 1e-3 * t * 1e-3 * t * 1e-3;
                mk_delay_write(&d, x);
            }
            for (int k = 0; k < 400; k++) {
                double nn = 2 + (L - 3) * (0.5 + 0.5 * t_rand());
                long double tt = ((long double)d.w - nn) * 1e-3L, want = cf[p][0] + cf[p][1] * tt + cf[p][2] * tt * tt + cf[p][3] * tt * tt * tt;
                long i = (long)floor((double)d.w - nn);
                double sc = fabs(d.b[(i - 1) & (L - 1)]) + fabs(d.b[i & (L - 1)]) + fabs(d.b[(i + 1) & (L - 1)]) + fabs(d.b[(i + 2) & (L - 1)]);
                double e = (double)fabsl(mk_delay_read(&d, nn) - want) / (EPS * (sc + 1));
                if (e > worst) worst = e;
                n++;
            }
            for (int k = 2; k < L; k += 37) if (mk_delay_read(&d, k) != d.b[(d.w - k) & (L - 1)]) exact = 0;
        }
        CHECK(worst <= 16, "mk_delay_read exact on 4 cubics at %d points between samples: within 16 eps (sum of the four samples + 1), the cubic in long double (worst %.2f)", n, worst);
        CHECK(exact, "mk_delay_read at whole n gives the sample written n writes back, bit for bit");
        /* t^4 is not: t^4 less the cubic through t = -1, 0, 1, 2 is (f + 1) f (f - 1) (f - 2), 0.5625 at f = 1/2 */
        mk_delay_init(&d, buf, L);
        for (int t = 0; t < 100; t++) mk_delay_write(&d, (double)t * t * t * t * 1e-6);
        double miss = mk_delay_read(&d, 10.5) - 89.5 * 89.5 * 89.5 * 89.5 * 1e-6;
        CHECK(fabs(miss + 0.5625e-6) <= 16 * EPS * (88.0 * 88 * 88 * 88 + 89.0 * 89 * 89 * 89 + 90.0 * 90 * 90 * 90 + 91.0 * 91 * 91 * 91) * 1e-6, "mk_delay_read on t^4 (scaled 1e-6) falls short by 0.5625e-6 at f = 1/2, the stencil's error, within 16 eps of the four samples (%.9e)", miss);
        int nan = isnan(mk_delay_read(&d, 1.999)) + isnan(mk_delay_read(&d, L - 1 + 1e-9)) + isnan(mk_delay_read(&d, NAN)) + isnan(mk_delay_read(&d, -5)) + isnan(mk_delay_read(&d, (double)INFINITY));
        CHECK(nan == 5 && !isnan(mk_delay_read(&d, 2)) && !isnan(mk_delay_read(&d, L - 1)), "mk_delay_read: NaN for n 1.999, len - 1 + 1e-9, NaN, -5, inf; reads n 2 and len - 1");
        mk_delay d0;
        memset(&d0, 0x5a, sizeof d0);
        mk_delay d1 = d0;
        int rf = mk_delay_init(&d1, NULL, 1024) | mk_delay_init(&d1, buf, 2) | mk_delay_init(&d1, buf, 1000) | mk_delay_init(&d1, buf, 0) | mk_delay_init(&d1, buf, -1024);
        CHECK(rf == -1 && !memcmp(&d0, &d1, sizeof d0) && mk_delay_init(&d1, buf, 4) == 0, "mk_delay_init refuses NULL, length 2, 1000, 0, -1024 with the object untouched; takes 4");
    }
    /* ---- the allpass ---- */
    {
        static double x[256], y[256];
        mk_allpass a;
        double we = 0, wm = 0;
        int bad = 0, n = 0;
        static const int ds[] = { 1, 7, 64, 255, 256 };
        static const double gs[] = { -0.9, -0.3, 0.5, 0.9 };
        for (int i = 0; i < 5; i++) for (int j = 0; j < 4; j++) {
            if (mk_allpass_init(&a, x, y, 256, ds[i], gs[j])) { bad++; continue; }
            /* long enough that the tail's energy, g^(2 N / d), is under 1e-30 */
            const int N = ds[i] * (int)ceil(30 / -log10(fabs(gs[j])) / 2) + ds[i] + 1;
            static double h[100000];
            long double e = 0;
            for (int k = 0; k < N; k++) h[k] = mk_allpass_run(&a, k == 0), e += (long double)h[k] * h[k];
            if (fabsl(e - 1) > we) we = (double)fabsl(e - 1);
            for (int k = 1; k < 8; k++) {
                long double w = LPI * k / 8.5L;
                lcx s = 0, zd = cexpl(-I * w * ds[i]), want = (-gs[j] + zd) / (1 - gs[j] * zd), zm = 1, z1 = cexpl(-I * w);
                for (int m = 0; m < N; m++, zm *= z1) s += h[m] * zm;
                if (cabsl(s - want) > wm) wm = (double)cabsl(s - want);
                n++;
            }
        }
        CHECK(bad == 0 && we <= 1e-12, "mk_allpass_run, delays 1 to 256, g -0.9 to 0.9: the impulse response's energy 1 within 1e-12 (worst %.2e)", we);
        CHECK(bad == 0 && wm <= 1e-10, "mk_allpass_run: its transform at %d frequencies is (-g + z^-d) / (1 - g z^-d), of magnitude 1, within 1e-10 (worst %.2e)", n, wm);
        mk_allpass a0;
        memset(&a0, 0x5a, sizeof a0);
        mk_allpass a1 = a0;
        int rf = mk_allpass_init(&a1, NULL, y, 256, 3, 0.5) | mk_allpass_init(&a1, x, NULL, 256, 3, 0.5) | mk_allpass_init(&a1, x, x, 256, 3, 0.5) | mk_allpass_init(&a1, x, y, 100, 3, 0.5)
                 | mk_allpass_init(&a1, x, y, 256, 0, 0.5) | mk_allpass_init(&a1, x, y, 256, 257, 0.5) | mk_allpass_init(&a1, x, y, 256, 3, 1) | mk_allpass_init(&a1, x, y, 256, 3, -1)
                 | mk_allpass_init(&a1, x, y, 256, 3, NAN) | mk_allpass_init(&a1, x, y, 1, 1, 0.5);
        CHECK(rf == -1 && !memcmp(&a0, &a1, sizeof a0), "mk_allpass_init refuses x or y NULL, x = y, length 100 and 1, d 0 and 257, g 1, -1, NaN with the object untouched");
    }
    /* ---- refusals of the designs: q untouched ---- */
    {
        int all = 1, cnt = 0;
        double bad_fs[] = { 0, -48000, NAN, (double)INFINITY }, bad_f[] = { 0, -10, 24000, 30000, NAN, (double)INFINITY }, bad_q[] = { 0, -1, NAN, (double)INFINITY };
        for (int kind = 0; kind < 5; kind++) {
            mk_biquad q;
            for (int i = 0; i < 4; i++) { q = sentinel(); all &= design(kind, &q, bad_fs[i], 1000, 1, 3, 1) == -1 && untouched(&q); cnt++; }
            for (int i = 0; i < 6; i++) { q = sentinel(); all &= design(kind, &q, 48000, bad_f[i], 1, 3, 1) == -1 && untouched(&q); cnt++; }
            if (kind < 4) for (int i = 0; i < 4; i++) { q = sentinel(); all &= design(kind, &q, 48000, 1000, bad_q[i], 3, 1) == -1 && untouched(&q); cnt++; }
            if (kind == 4) for (int i = 0; i < 4; i++) { q = sentinel(); all &= design(kind, &q, 48000, 1000, 1, 3, bad_q[i]) == -1 && untouched(&q); cnt++; }
            if (kind >= 3) {
                q = sentinel(); all &= design(kind, &q, 48000, 1000, 1, NAN, 1) == -1 && untouched(&q); cnt++;
                q = sentinel(); all &= design(kind, &q, 48000, 1000, 1, (double)INFINITY, 1) == -1 && untouched(&q); cnt++;
                q = sentinel(); all &= design(kind, &q, 48000, 1000, 1, 1e5, 1) == -1 && untouched(&q); cnt++; /* 10^2500: past the doubles */
            }
        }
        mk_biquad q = sentinel();
        all &= mk_bq_lowshelf(&q, 48000, 1000, 3, 40) == -1 && untouched(&q); /* S 3 with 40 dB: the root of a negative number */
        cnt++;
        for (int order = -1; order <= 3; order++) {
            if (order == 1 || order == 2) continue;
            q = sentinel(); all &= mk_bq_poles_lp(&q, 48000, 1000, order) == -1 && untouched(&q);
            q = sentinel(); all &= mk_bq_poles_hp(&q, 48000, 1000, order) == -1 && untouched(&q);
            cnt += 2;
        }
        q = sentinel(); all &= mk_bq_poles_lp(&q, 48000, 24000, 1) == -1 && untouched(&q);
        q = sentinel(); all &= mk_bq_poles_hp(&q, 48000, 0, 2) == -1 && untouched(&q);
        q = sentinel(); all &= mk_bq_set(&q, 1, 0, 0, 0, 0, 0) == -1 && untouched(&q);
        q = sentinel(); all &= mk_bq_set(&q, NAN, 0, 0, 1, 0, 0) == -1 && untouched(&q);
        q = sentinel(); all &= mk_bq_set(&q, 1, 0, 0, 1e-320, 0, 0) == -1 && untouched(&q); /* 1 / 1e-320 overflows */
        cnt += 5;
        q = sentinel();
        int ok = mk_bq_lowpass(&q, 48000, 23999.999, 1) == 0 && mk_bq_poles_lp(&q, 48000, 23999, 2) == 0;
        CHECK(all && ok, "the designs refuse (%d calls) fs 0, -48000, NaN, inf; f 0, -10, fs/2, past it, NaN, inf; Q or S 0, -1, NaN, inf; db NaN, inf, 1e5; a shelf too steep for its gain; orders -1, 0, 3; mk_bq_set's a0 0, a NaN, a quotient past the doubles; each with the section untouched; f just under fs/2 taken", cnt);
    }
    range_rows();
    return wrong;
}
