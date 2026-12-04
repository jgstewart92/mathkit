/* mathkit: spectral analysis on mk_fft.h. Windows (rectangular, Hann, Hamming, 4-term Blackman-Harris, Kaiser),
   periodic (DFT-even) as spectral analysis wants; STFT frames; periodograms and Welch averages, one-sided, as a density
   (units^2 / Hz: white noise of variance s^2 reads 2 s^2 / fs) or as a power spectrum (a sine of amplitude A centred on
   a bin reads A^2/2 there); cross-spectra (conj(X) Y, scipy's convention), transfer function and coherence. nfft a
   power of 2, >= 4. Header only. */
#ifndef MK_SPEC_H
#define MK_SPEC_H
#include <stdint.h>
#include "mk_fft.h"
#include <complex.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

enum { MK_WIN_RECT = 0, MK_WIN_HANN = 1, MK_WIN_HAMMING = 2, MK_WIN_BLACKMAN_HARRIS = 3, MK_WIN_KAISER = 4 };
enum { MK_SPEC_DENSITY = 0, MK_SPEC_POWER = 1 };

/* modified Bessel function of the first kind, order 0, by its power series (all terms positive: no cancellation) */
static inline double mk_bessel_i0(double x)
{
    double q = 0.25 * x * x, term = 1, sum = 1;
    for (int k = 1; k < 500; k++) {
        term *= q / ((double)k * k);
        sum += term;
#if defined(MK_MUTATE) && MK_MUTATE == 82
        if (k >= 4) break; /* planted fault: the series cut short */
#endif
        if (term < 1e-17 * sum) break;
    }
    return sum;
}
static inline double mk_bessel_i0e_(double x)
{
    if (x <= 50) return exp(-x) * mk_bessel_i0(x);
    double term = 1, sum = 1;
    for (int k = 1; k < 20; k++) {
        term *= ((2.0 * k - 1) * (2.0 * k - 1) / (8.0 * k)) / x;
        sum += term;
        if (term < 1e-17 * sum) break;
    }
    return (sum / sqrt(2 * MK_FFT_PI)) / sqrt(x);
}
/* w[n], periodic; beta is Kaiser's shape (8.6 is near Blackman's) and unused otherwise */
static inline void mk_window(int type, int n, double beta, double *w)
{
    const double tp = 2 * MK_FFT_PI;
    for (int i = 0; i < n; i++) {
        double c = cos(tp * i / n);
        switch (type) {
        case MK_WIN_HANN: w[i] = 0.5 - 0.5 * c; break;
        case MK_WIN_HAMMING: w[i] = 0.54 - 0.46 * c; break;
        case MK_WIN_BLACKMAN_HARRIS:
#if defined(MK_MUTATE) && MK_MUTATE == 83 /* planted fault: a wrong coefficient */
            w[i] = 0.35875 - 0.48 * c + 0.14128 * cos(2 * tp * i / n) - 0.01168 * cos(3 * tp * i / n);
#else
            w[i] = 0.35875 - 0.48829 * c + 0.14128 * cos(2 * tp * i / n) - 0.01168 * cos(3 * tp * i / n);
#endif
            break;
        case MK_WIN_KAISER: {
            double r = 2.0 * i / n - 1;
            const double b = fabs(beta), a = b * sqrt(fmax(0, 1 - r * r));
#if defined(MK_MUTATE) && MK_MUTATE == 1093
            w[i] = mk_bessel_i0(a) / mk_bessel_i0(b); /* planted fault 1093: I0 past the range */
#else
            w[i] = b > 500 ? exp(a - b) * (mk_bessel_i0e_(a) / mk_bessel_i0e_(b)) : mk_bessel_i0(a) / mk_bessel_i0(b);
#endif
            break;
        }
        default: w[i] = 1;
        }
    }
}

typedef struct {
    int nfft;
    double fs, s1, s2; /* sum of w, sum of w^2 */
    double *w;
    mk_fft half;
} mk_spec;

static inline void mk_spec_free(mk_spec *s)
{
    free(s->w), mk_fft_free(&s->half);
    s->w = NULL;
}
/* 0, or -1 for a size not a power of 2 (or under 4), a window not one of MK_WIN_*, a nonfinite Kaiser beta, fs not positive and finite, or no
   memory. mk_spec_free releases it. */
static inline int mk_spec_init(mk_spec *s, int nfft, int window, double beta, double fs)
{
    s->w = NULL, s->s1 = s->s2 = 0, s->nfft = 0, s->fs = 1;
    s->half.rev = NULL, s->half.c = s->half.s = NULL, s->half.n = 0;
    if (nfft < 4 || (nfft & (nfft - 1)) || window < MK_WIN_RECT || window > MK_WIN_KAISER || (window == MK_WIN_KAISER && !isfinite(beta)) || !(fs > 0 && fs < (double)INFINITY) || mk_fft_plan(&s->half, nfft / 2)) return -1;
    s->w = malloc(sizeof(double) * (size_t)nfft);
    if (!s->w) { mk_fft_free(&s->half); return -1; }
    s->nfft = nfft, s->fs = fs;
    mk_window(window, nfft, beta, s->w);
    s->s1 = s->s2 = 0;
    for (int i = 0; i < nfft; i++) s->s1 += s->w[i], s->s2 += s->w[i] * s->w[i];
    return 0;
}
/* the windowed frame x[start .. start + nfft) to X[0 .. nfft/2]; samples outside [0, len) count as 0; detrend 1 removes
   the frame's mean first (over the samples inside). The plan is only read, so one plan serves any number of threads. */
static inline void mk_stft_frame(const mk_spec *s, const double *x, long len, long start, int detrend, double complex *X)
{
    int n = s->nfft;
    double mean = 0;
    long cnt = 0;
    if (detrend)
        for (int i = 0; i < n; i++) if (start <= LONG_MAX - i && start + i >= 0 && start + i < len) mean += x[start + i], cnt++;
    mean = cnt ? mean / cnt : 0;
    for (int i = 0; i < n; i += 2) {
        double z[2] = {0, 0};
        for (int k = 0; k < 2; k++) if (start <= LONG_MAX - (i + k)) {
            const long j = start + (i + k);
            if (j >= 0 && j < len) z[k] = (x[j] - mean) * s->w[i + k];
        }
        X[i / 2] = CMPLX(z[0], z[1]);
    }
    mk_rfft_packed_(&s->half, X);
}
/* |X|^2 (or a cross product) to the one-sided scale: density or power */
static inline double mk_spec_scale_(const mk_spec *s, int k, int scaling)
{
    double one = (k == 0 || k == s->nfft / 2) ? 1 : 2;
#if defined(MK_MUTATE) && MK_MUTATE == 81
    one = 1; /* planted fault: the one-sided spectrum not doubled */
#endif
    return scaling == MK_SPEC_POWER ? one / (s->s1 * s->s1) : one / (s->fs * s->s2);
}
/* Welch: segments of nfft stepping nfft - noverlap (nfft if that is not positive) through x[len], the last partial one
   dropped, each detrended to its mean if detrend, periodograms averaged into p[0 .. nfft/2]. Returns the segments used
   (0: x shorter than one), or -1 for no memory. */
static inline long mk_welch(const mk_spec *s, const double *x, long len, int noverlap, int detrend, int scaling, double *p)
{
    int n = s->nfft, nb = n / 2 + 1;
    long step = (long)n - noverlap > 0 ? (long)n - noverlap : n;
    double complex *X = malloc(sizeof *X * (size_t)nb);
    if (!X) return -1;
    for (int k = 0; k < nb; k++) p[k] = 0;
    long seg = 0;
    for (long st = 0; len >= n && st <= len - n;) {
        mk_stft_frame(s, x, len, st, detrend, X);
        for (int k = 0; k < nb; k++) p[k] += creal(X[k]) * creal(X[k]) + cimag(X[k]) * cimag(X[k]);
        seg++;
        if (step > len - n - st) break;
        st += step;
    }
    for (int k = 0; k < nb; k++) p[k] = seg ? p[k] / seg * mk_spec_scale_(s, k, scaling) : 0;
    free(X);
    return seg;
}
/* Welch cross-spectral density of x and y: pxy = <conj(X) Y>, and pxx, pyy (any may be NULL), density scaling; segments
   and return as mk_welch */
static inline long mk_csd(const mk_spec *s, const double *x, const double *y, long len, int noverlap, int detrend,
                          double complex *pxy, double *pxx, double *pyy)
{
    int n = s->nfft, nb = n / 2 + 1;
    long step = (long)n - noverlap > 0 ? (long)n - noverlap : n;
    double complex *X = malloc(sizeof *X * 2 * (size_t)nb), *Y = X ? X + nb : NULL;
    if (!X) return -1;
    for (int k = 0; k < nb; k++) {
        if (pxy) pxy[k] = 0;
        if (pxx) pxx[k] = 0;
        if (pyy) pyy[k] = 0;
    }
    long seg = 0;
    for (long st = 0; len >= n && st <= len - n;) {
        mk_stft_frame(s, x, len, st, detrend, X), mk_stft_frame(s, y, len, st, detrend, Y);
        for (int k = 0; k < nb; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 84
            if (pxy) pxy[k] += X[k] * Y[k]; /* planted fault: no conjugate */
#else
            if (pxy) pxy[k] += conj(X[k]) * Y[k];
#endif
            if (pxx) pxx[k] += creal(X[k] * conj(X[k]));
            if (pyy) pyy[k] += creal(Y[k] * conj(Y[k]));
        }
        seg++;
        if (step > len - n - st) break;
        st += step;
    }
    for (int k = 0; k < nb; k++) {
        double c = seg ? mk_spec_scale_(s, k, MK_SPEC_DENSITY) / seg : 0;
        if (pxy) pxy[k] *= c;
        if (pxx) pxx[k] *= c;
        if (pyy) pyy[k] *= c;
    }
    free(X);
    return seg;
}
/* magnitude-squared coherence |Pxy|^2 / (Pxx Pyy), 0 where a spectrum is 0; and the transfer function H = Pxy / Pxx */
static inline void mk_coherence(const double complex *pxy, const double *pxx, const double *pyy, int nb, double *coh)
{
    for (int k = 0; k < nb; k++) {
        double d = pxx[k] * pyy[k];
        const double z = creal(pxy[k] * conj(pxy[k]));
#if defined(MK_MUTATE) && MK_MUTATE == 1094
        if (0) { /* planted fault 1094: products past the range kept */
#else
        if (pxx[k] > 0 && pyy[k] > 0 && (!(d >= 0x1p-1022 && isfinite(d)) || !(z >= 0x1p-1022 && isfinite(z)))) {
#endif
            const double a = sqrt(pxx[k]), b = sqrt(pyy[k]);
            const double r = hypot(creal(pxy[k]) / a, cimag(pxy[k]) / a) / b;
            coh[k] = r * r;
        } else coh[k] = d > 0 ? z / d : 0;
    }
}
static inline void mk_transfer(const double complex *pxy, const double *pxx, int nb, double complex *H)
{
    for (int k = 0; k < nb; k++) H[k] = pxx[k] > 0 ? pxy[k] / pxx[k] : 0;
}
/* With mk_csd's Pxy = mean(conj(X) Y), mk_transfer above is H1. H2 = Pyy / conj(Pxy).
   H1 assumes noise on the output, H2 on the input, uncorrelated with the excitation.
   A zero cross-spectrum, a negative auto-spectrum or a nonfinite bin gives complex NaN;
   an unrepresentable component gives signed infinity. H may replace pxy. Other arrays
   must be disjoint. Returns -1 for a null array or nb < 1, leaving H untouched. */
static inline int mk_transfer_h2(const double complex *pxy, const double *pyy, int nb, double complex *H)
{
    if (!pxy || !pyy || !H || nb < 1) return -1;
    for (int k = 0; k < nb; k++) {
        double x = creal(pxy[k]), y = cimag(pxy[k]);
        double peak = fmax(fabs(x), fabs(y));
        if (peak == 0 || !isfinite(x) || !isfinite(y) || !isfinite(pyy[k]) || pyy[k] < 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3829
            H[k] = 0; /* planted fault: missing excitation reported as zero response */
#else
            H[k] = CMPLX((double)NAN, (double)NAN);
#endif
            continue;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3827
        y = -y; /* planted fault: reverse the transfer phase */
#endif
        /* Separate exponents also for the numerator's two components: their ratio
           can underflow even when the smaller final component is representable. */
        int e, ex, ey, ep;
        (void)frexp(peak, &e);
        double xr = scalbn(x, -e), yr = scalbn(y, -e);
        double p = frexp(pyy[k], &ep);
#if defined(MK_MUTATE) && MK_MUTATE == 3828
        p = frexp(peak, &ep); /* planted fault: normalize by the cross-spectrum */
#endif
        double q = p / (xr * xr + yr * yr);
        double a = frexp(x, &ex), b = frexp(y, &ey);
        H[k] = CMPLX(scalbn(q * a, ep + ex - 2 * e), scalbn(q * b, ep + ey - 2 * e));
#if defined(MK_MUTATE) && MK_MUTATE == 3830
        H[k] = pyy[k] * CMPLX(x, y) / (x * x + y * y); /* planted fault: unscaled products */
#endif
    }
    return 0;
}
static inline double mk_spec_freq(const mk_spec *s, int k) { return k * s->fs / s->nfft; }

/* Analytic signal of one periodic record, with the original n samples as the
   real part. Keep DC and the even-length Nyquist bin, double the positive
   bins and discard the negative bins. mk_fftm handles odd and prime lengths
   directly. Returns -1 with z untouched for invalid sizes, nonfinite input,
   insufficient memory or an unrepresentable quadrature. */
static inline int mk_analytic_fft(const double *x, int n, double complex *z)
{
    if (!x || !z || n < 1 || n > (1 << 29) ||
        (size_t)n > SIZE_MAX / (16 * sizeof *z)) return -1; /* includes Bluestein plan counts on 32-bit hosts */
    double largest = 0;
    for (int i = 0; i < n; ++i) {
        if (!isfinite(x[i])) {
#if defined(MK_MUTATE) && MK_MUTATE == 3817
            z[i] = 0; /* planted fault: output written on refusal */
#endif
            return -1;
        }
        largest = fmax(largest, fabs(x[i]));
    }
    mk_fftm p;
    if (mk_fftm_plan(&p, n)) return -1;
    double complex *a = malloc(2 * (size_t)n * sizeof *a);
    if (!a) { mk_fftm_free(&p); return -1; }
    int exponent = 0;
    (void)frexp(largest, &exponent);
    for (int i = 0; i < n; ++i) a[i] = scalbn(x[i], -exponent);
    mk_fftm_c(&p, a, a + n, 0);
    for (int k = 1; k <= (n - 1) / 2; ++k) a[k] *= 2;
#if defined(MK_MUTATE) && MK_MUTATE == 3813
    for (int k = n / 2; k < n; ++k) a[k] = 0; /* planted fault: drops the highest positive bin for odd n */
#else
    for (int k = n / 2 + 1; k < n; ++k) a[k] = 0;
#endif
    mk_fftm_c(&p, a, a + n, 1);
    mk_fftm_free(&p);
    for (int i = 0; i < n; ++i) {
        double q = scalbn(cimag(a[i]) / n, exponent);
        if (!isfinite(q)) { free(a); return -1; }
        a[i] = CMPLX(x[i], q);
    }
    memcpy(z, a, (size_t)n * sizeof *z);
    free(a);
    return 0;
}

static inline double mk_analytic_envelope(double complex z)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3816
    return fabs(creal(z)); /* planted fault: the quadrature omitted */
#else
    return cabs(z);
#endif
}

/* Mean phase rate in Hz from adjacent analytic samples a,b at fs samples/s,
   located halfway between them. Principal phase advance, with exactly opposite
   samples assigned +pi. Turns past a half-cycle per sample alias. NaN for zero magnitude, nonfinite
   components or fs outside (0, infinity). Scale before the cross/dot products
   so the answer is independent of the samples' amplitudes. */
static inline double mk_analytic_frequency(double complex a, double complex b, double fs)
{
    double ar = creal(a), ai = cimag(a), br = creal(b), bi = cimag(b);
    if (!(fs > 0) || !isfinite(fs) || !isfinite(ar) || !isfinite(ai) ||
        !isfinite(br) || !isfinite(bi)) return (double)NAN;
    double sa = fmax(fabs(ar), fabs(ai)), sb = fmax(fabs(br), fabs(bi));
    if (sa == 0 || sb == 0) return (double)NAN;
#if defined(MK_MUTATE) && MK_MUTATE == 3815
    return (atan2(bi, br) - atan2(ai, ar)) / (2 * MK_FFT_PI) * fs; /* planted fault: phase wrap left in the rate */
#else
    ar /= sa; ai /= sa; br /= sb; bi /= sb;
    double cross = ar * bi - ai * br, dot = ar * br + ai * bi;
    double advance = cross == 0 && dot < 0 ? MK_FFT_PI : atan2(cross, dot);
    return advance / (2 * MK_FFT_PI) * fs;
#endif
}
#endif
