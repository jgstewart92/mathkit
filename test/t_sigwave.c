/* Finite records at rational rates, quadrature in time and frequency, and phase
   advances. Reference waves are evaluated at the actual output sample times.
   Test signals, grids and acceptance tolerances are design choices (MADE UP). */
#include <stdlib.h>
static int fail_alloc;
static void *test_alloc(size_t bytes)
{
    if (fail_alloc && --fail_alloc == 0) return NULL;
    return malloc(bytes);
}
#define malloc(bytes) test_alloc(bytes)
#include "../include/mk_dsp.h"
#include "../include/mk_spec.h"
#undef malloc
#include "t.h"

static double wave(double cycles, double t)
{
    return 0.2 + 0.37 * cos(2 * T_PI * 0.27 * cycles * t + 0.23)
               + 0.88 * sin(2 * T_PI * 0.78 * cycles * t);
}

static int rate_wave(void)
{
    const int rates[][2] = {{1,1}, {3,2}, {2,3}, {5,7}, {7,5}, {1,4}, {4,1}, {147,160}, {160,147}};
    enum { N = 577 };
    double x[N], y[4*N];
    mk_resampler r = {0};
    int ok = 1;
    for (size_t p = 0; p < sizeof rates / sizeof *rates; ++p) {
        const int l = rates[p][0], m = rates[p][1];
        const double limit = 0.5 * fmin(1, (double)l / m);
        for (int i = 0; i < N; ++i) x[i] = wave(limit, i);
        if (mk_resample_plan(&r, l, m) || mk_resample_apply(&r, x, N, y, 4*N)) { ok = 0; break; }
        const double edge = (double)(r.ntap / 2) / l;
        for (int j = 0; j < mk_resample_count(&r, N); ++j) {
            double t = (double)j * m / l;
            if (t >= edge && t <= N - 1 - edge) ok &= fabs(y[j] - wave(limit, t)) < 1.5e-4;
        }
    }
    /* Independent zero insertion, full linear convolution and downsampling:
       both record ends, an impulse away from time zero and all three phases. */
    if (mk_resample_plan(&r, 3, 2)) ok = 0;
    else {
        double in[17], fine[51] = {0};
        for (int i = 0; i < 17; ++i) fine[3*i] = in[i] = (i == 5) - 0.025 * i;
        if (mk_resample_apply(&r, in, 17, y, 4*N)) ok = 0;
        else for (int j = 0; j < 26; ++j) {
            long double expected = 0;
            for (int k = 0; k < r.ntap; ++k) {
                int u = 2*j + r.ntap/2 - k;
                if (u >= 0 && u < 51) expected += (long double)r.h[k] * fine[u];
            }
            ok &= fabsl((long double)y[j] - expected) < 2e-15L;
        }
    }
    /* Pure tones above the output Nyquist must not fold down at substantial amplitude. */
    if (mk_resample_plan(&r, 2, 5)) ok = 0;
    else {
        for (int i = 0; i < N; ++i) x[i] = sin(2 * T_PI * 0.31 * i);
        if (mk_resample_apply(&r, x, N, y, 4*N)) ok = 0;
        else for (int j = 40; j < mk_resample_count(&r, N) - 40; ++j) ok &= fabs(y[j]) < 1e-4;
    }
    mk_resample_free(&r);
    return ok;
}

/* Exact band edges often fall between FFT bins. Evaluate the symmetric tap
   polynomial there as well, independently of the transform used for the grid. */
static double prototype_at(const mk_resampler *r, double f)
{
    int c = r->ntap / 2;
    long double h = r->h[c], pi = acosl(-1.0L);
    for (int k = 1; k <= c; ++k) h += 2 * (long double)r->h[c+k] * cosl(2 * pi * (long double)f * k);
    return fabs((double)(h / r->up));
}

static int response(void)
{
    const int rates[][2] = {{2,1}, {2,3}, {4,3}, {3,5}, {5,7}, {147,160}, {160,147}};
    mk_resampler r = {0};
    int ok = 1;
    for (size_t p = 0; p < sizeof rates / sizeof *rates; ++p) {
        if (mk_resample_plan(&r, rates[p][0], rates[p][1])) { ok = 0; break; }
        int q = r.up > r.down ? r.up : r.down, nfft = 1;
        while (nfft < 32*r.ntap) nfft *= 2;
        mk_fft fft;
        if (mk_fft_plan(&fft, nfft)) { ok = 0; break; }
        double complex *a = calloc((size_t)nfft, sizeof *a);
        if (!a) { mk_fft_free(&fft); ok = 0; break; }
        for (int i = 0; i < r.ntap; ++i) a[i] = r.h[i] / r.up;
        mk_fft_c(&fft, a, 0);
        double pass = prototype_at(&r, 0.4/q), lo = pass, hi = pass, stop = prototype_at(&r, 0.5/q);
        for (int k = 0; k <= nfft/2; ++k) {
            double f = (double)k/nfft, mag = cabs(a[k]);
            if (f <= 0.4/q) { lo = fmin(lo, mag); hi = fmax(hi, mag); }
            if (f >= 0.5/q) stop = fmax(stop, mag);
        }
        double ripple = 20*log10(hi/lo), rejection = -20*log10(stop);
        ok &= lo > 0.99985 && hi < 1.00015 && ripple <= 0.002 && rejection >= 75;
#ifdef T_SIGWAVE_MEASURE
        printf("%d\t%d\t%d\t%d\t%.12g\t%.12g\t%.12g\t%.12g\n", r.up, r.down, r.ntap, nfft, lo, hi, ripple, rejection);
#endif
        free(a); mk_fft_free(&fft);
    }
    mk_resample_free(&r);
    return ok;
}

static int rate_count(void)
{
    mk_resampler r = {0};
    double x[12] = {1, -2, 3, -4, 5}, apart[12] = {0}, guard = 71;
    if (mk_resample_plan(&r, 6, 4)) return 0;
    int ok = r.up == 3 && r.down == 2 && mk_resample_count(&r, 5) == 8 && mk_resample_count(&r, INT_MAX) == -1;
    ok &= mk_resample_apply(&r, x, 5, &guard, 0) == -1 && guard == 71;
    ok &= mk_resample_apply(&r, x, 5, apart, 12) == 0 && mk_resample_apply(&r, x, 5, x, 12) == 0;
    ok &= !memcmp(x, apart, 8 * sizeof *x);
    if (mk_resample_plan(&r, INT_MAX, INT_MAX)) ok = 0;
    else {
        ok &= mk_resample_count(&r, 0) == 0 && mk_resample_apply(&r, NULL, 0, NULL, 0) == 0;
        double a[] = {1, -0.0, 3};
        ok &= mk_resample_apply(&r, a, 2, a+1, 2) == 0 && a[1] == 1 && signbit(a[2]);
    }
    mk_resample_free(&r);
    return ok;
}

static int analytic_fft(void)
{
    const int lengths[] = {1, 2, 3, 4, 9, 32, 67, 127};
    double x[127], q[127];
    double complex z[127];
    int ok = 1;
    for (size_t j = 0; j < sizeof lengths / sizeof *lengths; ++j) {
        int n = lengths[j], high = (n-1)/2;
        for (int i = 0; i < n; ++i) {
            double t = 2*T_PI*i/n;
            x[i] = -0.4 + (n%2 == 0 ? (i%2 ? 0.6 : -0.6) : 0);
            q[i] = 0;
            if (high) {
                x[i] += 0.31*cos(t+0.2) + 0.27*sin(high*t-0.3);
                q[i] = 0.31*sin(t+0.2) - 0.27*cos(high*t-0.3);
            }
        }
        if (mk_analytic_fft(x, n, z)) return 0;
        for (int i = 0; i < n; ++i) ok &= creal(z[i]) == x[i] && fabs(cimag(z[i])-q[i]) < 3e-13;
    }
    double huge[4] = {DBL_MAX, 0, -DBL_MAX, 0};
    ok &= mk_analytic_fft(huge, 4, z) == 0 && cimag(z[1]) == DBL_MAX && cimag(z[3]) == -DBL_MAX;
    huge[0] = DBL_TRUE_MIN; huge[2] = -DBL_TRUE_MIN;
    ok &= mk_analytic_fft(huge, 4, z) == 0 && cimag(z[1]) == huge[0] && cimag(z[3]) == -huge[0];
    return ok;
}

static int analytic_fir(void)
{
    enum { N = 385 };
    double x[N]; double complex z[N];
    for (int i = 0; i < N; ++i) x[i] = 0.17 + (i%2 ? -0.23 : 0.23) + 0.7*cos(2*T_PI*0.113*i+0.2) + 0.29*sin(2*T_PI*0.32*i);
    if (mk_analytic_fir(x, N, 127, 8.6, z)) return 0;
    int ok = 1;
    for (int i = 63; i < N-63; ++i) {
        double expected = 0.7*sin(2*T_PI*0.113*i+0.2) - 0.29*cos(2*T_PI*0.32*i);
        ok &= creal(z[i]) == x[i] && fabs(cimag(z[i])-expected) < 1e-4;
    }
    /* Unit impulse at the first sample: the boundary uses zero extension.
       With a rectangular window the halfband sinc's DC normalizer is explicit. */
    memset(x, 0, sizeof x); x[0] = 1;
    if (mk_analytic_fir(x, N, 17, 0, z)) return 0;
    const double norm = 0.5 + 2/T_PI*(1-1.0/3+1.0/5-1.0/7);
    for (int i = 0; i < N; ++i) {
        double expected = i%2 && i < 9 ? 2/(T_PI*i*norm) : 0;
        ok &= creal(z[i]) == x[i] && fabs(cimag(z[i]) - expected) < 1e-15;
    }
    return ok;
}

static int frequency(void)
{
    enum { N = 255, K = 88 };
    double x[N]; double complex z[N];
    for (int i = 0; i < N; ++i) {
        double t = 2*T_PI*i/N;
        x[i] = (1+0.4*cos(3*t))*cos(K*t-2.7);
    }
    if (mk_analytic_fft(x, N, z)) return 0;
    int ok = 1;
    for (int i = 1; i < N; ++i) {
        ok &= fabs(mk_analytic_frequency(z[i-1], z[i], N) - K) < 5e-12;
        ok &= fabs(mk_analytic_frequency(z[i], z[i-1], N) + K) < 5e-12;
    }
    /* Linear chirp: the interval's exact rate is the derivative at its midpoint. */
    for (int i = 0; i < 30; ++i) {
        double phase = 2*T_PI*(0.01*i + 0.005*i*i);
        z[i] = CMPLX(cos(phase), sin(phase));
        if (i) ok &= fabs(mk_analytic_frequency(z[i-1], z[i], 64) - 64*(0.01+0.01*(i-0.5))) < 1e-13;
    }
    ok &= mk_analytic_frequency(DBL_MAX, CMPLX(0, DBL_TRUE_MIN), 4) == 1;
    ok &= mk_analytic_frequency(1, -1, 8) == 4;
    ok &= isnan(mk_analytic_frequency(0, 1, 8)) && isnan(mk_analytic_frequency(1, 0, 8));
    ok &= isnan(mk_analytic_frequency(1, 1, 0)) && isnan(mk_analytic_frequency(1, CMPLX(INFINITY,0), 8));
    return ok;
}

static int amplitude(void)
{
    enum { N = 128 };
    double x[N]; double complex z[N];
    for (int i = 0; i < N; ++i) {
        double t = 2*T_PI*i/N;
        x[i] = (1.4+0.35*cos(3*t))*cos(37*t+0.11);
    }
    if (mk_analytic_fft(x, N, z)) return 0;
    int ok = 1;
    for (int i = 0; i < N; ++i)
        ok &= fabs(mk_analytic_envelope(z[i]) - (1.4+0.35*cos(6*T_PI*i/N))) < 5e-14;
    ok &= mk_analytic_envelope(CMPLX(3,-4)) == 5 && mk_analytic_envelope(0) == 0;
    return ok;
}

static int refusals(void)
{
    mk_resampler r = {0};
    if (mk_resample_plan(&r, 3, 2)) return 0;
    double *saved = r.h, x[32] = {0}, out[48], ref[48];
    double complex z[32], before[32];
    for (int i = 0; i < 32; ++i) before[i] = z[i] = CMPLX(-i, i+1);
    for (int i = 0; i < 48; ++i) ref[i] = out[i] = 7.0+i;
    int ok = mk_resample_plan(&r, 0, 1) == -1 && mk_resample_plan(&r, INT_MAX, 1) == -1 &&
             r.h == saved && r.up == 3 && r.down == 2 && r.ntap == 193;
    x[31] = NAN;
    ok &= mk_resample_apply(&r, x, 32, out, 48) == -1 && !memcmp(out, ref, sizeof out);
    ok &= mk_analytic_fft(x, 32, z) == -1 && !memcmp(z, before, sizeof z);
    ok &= mk_analytic_fir(x, 32, 7, 0, z) == -1 && !memcmp(z, before, sizeof z);
    x[31] = 0;
    ok &= mk_resample_apply(&r, x, 32, out, 47) == -1 && !memcmp(out, ref, sizeof out);
    ok &= mk_resample_apply(NULL, x, 32, out, 48) == -1 && mk_resample_count(&r, -1) == -1;
    ok &= mk_analytic_fft(x, -1, z) == -1 && mk_analytic_fft(x, INT_MAX, z) == -1;
    ok &= mk_analytic_fir(x, 32, 8, 0, z) == -1 && mk_analytic_fir(x, 32, 7, NAN, z) == -1;
    fail_alloc = 1;
    ok &= mk_resample_plan(&r, 2, 3) == -1 && r.h == saved && r.up == 3 && r.down == 2;
    fail_alloc = 1;
    ok &= mk_resample_apply(&r, x, 32, out, 48) == -1 && !memcmp(out, ref, sizeof out);
    for (int a = 1; a <= 2; ++a) {
        fail_alloc = a;
        ok &= mk_analytic_fir(x, 32, 7, 0, z) == -1 && !memcmp(z, before, sizeof z);
    }
    for (int a = 1; a <= 3; ++a) {
        fail_alloc = a;
        ok &= mk_analytic_fft(x, 32, z) == -1 && !memcmp(z, before, sizeof z);
    }
    fail_alloc = 0;
    for (int i = 0; i < 32; ++i) x[i] = i < 16 ? DBL_MAX : -DBL_MAX;
    ok &= mk_analytic_fft(x, 32, z) == -1 && mk_analytic_fir(x,32,31,0,z) == -1 && !memcmp(z, before, sizeof z);
    ok &= mk_resample_apply(&r, x, 32, out, 48) == -1 && !memcmp(out, ref, sizeof out);
    mk_resample_free(&r);
    return ok;
}

int main(void)
{
    CHECK(rate_wave(), "polyphase samples agree with exact waves and explicit zero insertion at both ends");
    CHECK(response(), "Kaiser prototypes meet measured passband ripple and stopband attenuation");
    CHECK(rate_count(), "reduced rate, ceiling output count, identity and overlapping storage");
    CHECK(analytic_fft(), "FFT quadrature of signed harmonics at odd, even, prime and extreme amplitudes");
    CHECK(analytic_fir(), "centered FIR quadrature of tones and the half impulse at a zero-extended edge");
    CHECK(frequency(), "phase rate across wraps, either direction, unequal amplitudes and undefined phase");
    CHECK(amplitude(), "analytic envelope recovers the amplitude modulation");
    CHECK(refusals(), "rate and quadrature refusals preserve the previous plan and output arrays");
    return wrong;
}
