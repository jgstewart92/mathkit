/* Frequency response from paired, windowed records and time-domain stability of
   equally spaced fractional frequency. The worked reference is IEEE 1139.
   Generated signals, seeds, rates and test tolerances are design choices (MADE UP). */
#include "../include/mk_spec.h"
#include "../include/mk_stats.h"
#include "t.h"
#include <float.h>
#include <limits.h>

static void response_rows(void)
{
    enum { F = 64, N = 8 * F, K = 9, B = F / 2 + 1 };
    double x[N], y[N], xx[B], yy[B], coh[B];
    double complex xy[B], h1[B], h2[B];
    const double complex h = CMPLX(1.25, -0.75);
    const double noise = 0.625, mag2 = 2.125;
    for (int input_noise = 0; input_noise < 2; input_noise++) {
        int ok = 1;
        for (int i = 0; i < N; i++) {
            double t = 2 * T_PI * K * (i % F) / F;
            double d = ((i / F) % 2 ? -noise : noise) * sin(t);
            x[i] = cos(t) + (input_noise ? d : 0);
            y[i] = creal(h) * cos(t) - cimag(h) * sin(t) + (input_noise ? 0 : d);
        }
        const double bias = 1 + noise * noise / (input_noise ? 1 : mag2);
        for (int win = MK_WIN_RECT; win <= MK_WIN_BLACKMAN_HARRIS; win++) {
            mk_spec plan;
            if (mk_spec_init(&plan, F, win, 0, 2048)) { ok = 0; break; }
            long frames = mk_csd(&plan, x, y, N, 0, 0, xy, xx, yy);
            mk_transfer(xy, xx, B, h1);
            mk_coherence(xy, xx, yy, B, coh);
            int rc = mk_transfer_h2(xy, yy, B, h2);
            ok &= frames == 8 && rc == 0 && cabs(h1[K] - (input_noise ? h / bias : h)) < 3e-13 &&
                  cabs(h2[K] - (input_noise ? h : h * bias)) < 3e-13 && fabs(coh[K] - 1 / bias) < 3e-13;
            mk_spec_free(&plan);
        }
        CHECK(ok, "known complex gain, %s noise: H1, H2 and coherence on four windows",
              input_noise ? "input" : "output");
    }

    /* Independently sum the DFT; half-overlapped frames cross the noise sign changes. */
    mk_spec plan;
    int ok = mk_spec_init(&plan, F, MK_WIN_HANN, 0, 2048) == 0;
    if (ok) {
        long frames = mk_csd(&plan, x, y, N, F / 2, 0, xy, xx, yy);
        double complex sxy = 0;
        double sxx = 0, syy = 0;
        for (int i = 0; i + F <= N; i += F / 2) {
            double complex X = 0, Y = 0;
            for (int j = 0; j < F; j++) {
                double t = 2 * T_PI * j / F;
                double complex w = (0.5 - 0.5 * cos(t)) * CMPLX(cos(K * t), -sin(K * t));
                X += x[i + j] * w;
                Y += y[i + j] * w;
            }
            sxy += conj(X) * Y;
            sxx += creal(X * conj(X));
            syy += creal(Y * conj(Y));
        }
        mk_transfer(xy, xx, B, h1);
        mk_coherence(xy, xx, yy, B, coh);
        ok = frames == 15 && mk_transfer_h2(xy, yy, B, h2) == 0 &&
             cabs(h1[K] - sxy / sxx) < 3e-13 && cabs(h2[K] - syy / conj(sxy)) < 3e-13 &&
             fabs(coh[K] - (creal(sxy * conj(sxy)) / (sxx * syy))) < 3e-13;
        mk_spec_free(&plan);
    }
    CHECK(ok, "15 half-overlapped Hann frames against sums of complex sinusoids");

    double complex p[5] = {CMPLX(0.5, -0.5), CMPLX(0.5, -0.5), CMPLX(0x1p-800, 0x1p240),
                           CMPLX(5, -12), CMPLX(1, 1)};
    double ps[5] = {0x1p900, 0x1p-900, 0x1p800, 0, 0};
    p[0] *= ps[0]; p[1] *= ps[1];
    ok = mk_transfer_h2(p, ps, 5, p) == 0 && p[0] == CMPLX(1, -1) && p[1] == CMPLX(1, -1) &&
         creal(p[2]) == 0x1p-480 && cimag(p[2]) == 0x1p560 && p[3] == 0;
    CHECK(ok, "H2 in place across 1800 binary exponents, a small component and zero output");
    double complex bad[5] = {0, CMPLX((double)NAN, 1), CMPLX(1, (double)INFINITY), 1, 1};
    double pb[5] = {1, 1, 1, -1, (double)NAN};
    ok = mk_transfer_h2(bad, pb, 5, bad) == 0;
    for (int i = 0; i < 5; i++) ok &= isnan(creal(bad[i])) && isnan(cimag(bad[i]));
    bad[0] = 19;
    ok &= mk_transfer_h2(NULL, pb, 1, bad) == -1 && mk_transfer_h2(bad, NULL, 1, bad) == -1 &&
          mk_transfer_h2(bad, pb, 1, NULL) == -1 && mk_transfer_h2(bad, pb, 0, bad) == -1 && bad[0] == 19;
    CHECK(ok, "undefined H2 bins are missing; invalid arguments preserve the destination");
}

/* Independent phase-domain second differences, including the modified average. */
static long double phase_reference(const double *y, int n, int m, int kind, long *terms)
{
    long double x[24] = {0};
    for (int i = 0; i < n; i++) x[i + 1] = x[i] + (long double)y[i];
    int width = kind == MK_ALLAN_MODIFIED ? m : 1;
    long double ss = 0;
    *terms = 0;
    for (int i = 0; i + 2 * m + width - 1 <= n; i += kind == MK_ALLAN_CLASSIC ? m : 1) {
        long double d = 0;
        for (int j = i; j < i + width; j++) d += x[j + 2 * m] - 2 * x[j + m] + x[j];
        d /= m * width;
        ss += d * d;
        ++*terms;
    }
    return *terms ? sqrtl(ss / (2 * *terms)) : -1;
}

static void allan_rows(void)
{
    /* IEEE Std 1139-2022, Annex C, Tables C.1-C.4; input in parts per billion. */
    const double table[] = {43.6, 46.1, 31.9, 42.1, 44.7, 39.6, 41.0, 30.8};
    const double printed[] = {4.6, 3.95, 2.47};
    const double last_digit[] = {0.05, 0.005, 0.005};
    const long pair_counts[] = {3, 5, 4};
    for (int k = 0; k < 3; k++) {
        double a = -1, b = -1;
        long pairs = -1;
        int ok = mk_allan_dev(table, 8, 1, k, &a, NULL) == 0 &&
                 mk_allan_dev(table, 8, 2, k, &b, &pairs) == 0 &&
                 fabs(a - 5.67) < 0.005 && fabs(b - printed[k]) < last_digit[k] && pairs == pair_counts[k];
        CHECK(ok, "IEEE 1139 eight-sample example, estimator %d at one and two seconds", k);
        printf("MEASURE IEEE %d %.8f %.8f %ld\n", k, a, b, pairs);
    }
    double line[19];
    for (int i = 0; i < 19; i++) line[i] = (double)((i * 11 + i * i * 3) % 13) - 6;
    int ok = 1;
    for (int n = 2; n <= 19; n++) for (int m = 1; m <= n / 2; m++) for (int k = 0; k < 3; k++) {
        long want, terms = -1;
        double got = -1;
        long double ref = phase_reference(line, n, m, k, &want);
        int rc = mk_allan_dev(line, n, m, k, &got, &terms);
        ok &= want ? rc == 0 && terms == want && fabsl((long double)got - ref) < 4e-14L :
                     rc == -1 && terms == -1 && got == -1;
    }
    CHECK(ok, "all record ends, partial groups and last single terms vs direct phase second differences");
    ok = 1;
    const double scales[] = {0x1p-1010, 0x1p990, 1};
    for (int q = 0; q < 3; q++) for (int i = 0; i < 2; i++) {
        double y[3] = {scales[q], 2 * scales[q], 4 * scales[q]}, got = -1;
        double carrier = i ? 32 * scales[q] : 0;
        for (int j = 0; j < 3; j++) y[j] += carrier;
        ok &= mk_allan_dev(y, 3, 1, MK_ALLAN_OVERLAP, &got, NULL) == 0 &&
              fabs(got / scales[q] - sqrt(1.25)) < 2e-14;
    }
    double ext[9] = {-DBL_MAX, DBL_MAX, DBL_MAX, DBL_MAX, DBL_MAX, DBL_MAX, DBL_MAX, DBL_MAX, DBL_MAX};
    double got = -1;
    ok &= mk_allan_dev(ext, 9, 1, MK_ALLAN_OVERLAP, &got, NULL) == 0 && got == DBL_MAX / 2;
    const double mixed[] = {0x1p990, 0, -0x1p990, -0x1p990, 0x1p-960, 0x1p990};
    ok &= mk_allan_dev(mixed, 6, 3, MK_ALLAN_CLASSIC, &got, NULL) == 0 &&
          fabs(got / (0x1p-960 / (3 * sqrt(2.0))) - 1) < 2e-15;
    const double adjacent[] = {1, 1 + DBL_EPSILON};
    ok &= mk_allan_dev(adjacent, 2, 1, MK_ALLAN_CLASSIC, &got, NULL) == 0 &&
          fabs(got / DBL_EPSILON - 1 / sqrt(2.0)) < 2e-15;
    CHECK(ok, "deviation with extreme scales, a DC offset, an overflowing pair and wide cancellation");
    double bad[] = {1, 2, 3, 4, (double)NAN};
    long pairs = -7;
    got = 18;
    ok = mk_allan_dev(bad, 5, 2, MK_ALLAN_CLASSIC, &got, &pairs) == -1 &&
         mk_allan_dev(NULL, 4, 2, 0, &got, &pairs) == -1 &&
         mk_allan_dev(bad, LONG_MAX, LONG_MAX, 2, &got, &pairs) == -1 &&
         mk_allan_dev(bad, 4, 0, 0, &got, &pairs) == -1 &&
         mk_allan_dev(bad, 4, 2, 2, &got, &pairs) == -1 &&
         mk_allan_dev(bad, 4, 2, 7, &got, &pairs) == -1 &&
         mk_allan_dev(bad, 4, 2, 0, NULL, &pairs) == -1 &&
         mk_allan_dev(ext, 2, 1, 0, &got, &pairs) == -1 && got == 18 && pairs == -7;
    CHECK(ok, "invalid data, sizes and out-of-range deviation preserve both results");
}

static void noise_rows(void)
{
    const int types[] = {MK_ALLAN_WALK_FM, MK_ALLAN_FLICKER_FM, MK_ALLAN_WHITE_FM,
                         MK_ALLAN_FLICKER_PM, MK_ALLAN_WHITE_PM};
    int ok = 1, kind = -1;
    double s = 19;
    for (int k = 0; k < 3; k++) for (int j = 0; j < 5; j++) {
        double want = 0.5 - 0.5 * j;
        int expected = k == MK_ALLAN_MODIFIED || j < 3 ? types[j] : j == 3 ? MK_ALLAN_PM : MK_ALLAN_UNKNOWN;
        ok &= mk_allan_noise(k, 1, 2, 4, 2 * pow(4, want), 1e-12, &s, &kind) == 0 &&
              fabs(s - want) < 2e-15 && kind == expected;
    }
    CHECK(ok, "fractional-frequency and phase noise types, including the common ordinary phase slope");
    ok = mk_allan_noise(MK_ALLAN_MODIFIED, 1, 1, 16, 2, 0.26, &s, &kind) == 0 &&
         kind == MK_ALLAN_UNKNOWN && fabs(s - 0.25) < 1e-15;
    ok &= mk_allan_noise(MK_ALLAN_CLASSIC, 1, 1, 16, 16, 0.02, &s, &kind) == 0 && kind == MK_ALLAN_UNKNOWN;
    s = 3; kind = -2;
    ok &= mk_allan_noise(1, 1, 0, 4, 1, 0.1, &s, &kind) == -1 &&
          mk_allan_noise(1, 4, 1, 4, 1, 0.1, &s, &kind) == -1 &&
          mk_allan_noise(1, 1, 1, 4, 1, -1, &s, &kind) == -1 && s == 3 && kind == -2;
    CHECK(ok, "ambiguous and unmatched slopes stay unknown; invalid fits preserve their outputs");

    enum { N = 32768 };
    static double white[N], flicker[N], walk[N], im[N];
    double *const rec[] = {white, flicker, walk};
    const int labels[] = {MK_ALLAN_WHITE_FM, MK_ALLAN_FLICKER_FM, MK_ALLAN_WALK_FM};
    const unsigned long long seed[] = {76391, 1905431};
    int pass[3] = {1,1,1};
    mk_fft plan;
    if (mk_fft_plan(&plan, N)) { CHECK(0, "allocate noise reference transform"); return; }
    for (int run = 0; run < 2; run++) {
        t_state = seed[run];
        double sum = 0;
        for (int j = 0; j < N; j++) {
            white[j] = t_rand();
            sum += white[j]; walk[j] = sum;
            flicker[j] = white[j]; im[j] = 0;
        }
        /* Scale amplitudes by f^-1/2 so the power spectrum is proportional to 1/f. */
        mk_fft_ri(&plan, flicker, im, 0);
        flicker[0] = im[0] = 0;
        for (int j = 1; j < N; j++) {
            double weight = 1 / sqrt((double)(j <= N / 2 ? j : N - j));
            flicker[j] *= weight; im[j] *= weight;
        }
        mk_fft_ri(&plan, flicker, im, 1);
        for (int j = 0; j < N; j++) flicker[j] /= N;
        for (int k = 0; k < 3; k++) for (int j = 0; j < 3; j++) {
            double a = 0, b = 0, slope = 0;
            int label = -1;
            pass[j] &= mk_allan_dev(rec[j], N, 8, k, &a, NULL) == 0 &&
                       mk_allan_dev(rec[j], N, 128, k, &b, NULL) == 0 &&
                       mk_allan_noise(k, 8, a, 128, b, 0.15, &slope, &label) == 0 && label == labels[j];
            printf("MEASURE slope %llu %d %d %.6f\n", seed[run], k, j, slope);
        }
    }
    mk_fft_free(&plan);
    for (int j = 0; j < 3; j++)
        CHECK(pass[j], "generated %s noise follows the predicted slopes over 8 to 128 samples, two seeds",
              j == 0 ? "white" : j == 1 ? "flicker" : "random-walk");
}

int main(void)
{
    response_rows(); allan_rows(); noise_rows();
    return wrong;
}
