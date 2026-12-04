/* Finite-record forward/backward filtering against exact rational arithmetic and an infinite-record impulse
   response. Known accelerating shafts give their pulse times, speed, vibration and angle independently.
   Filter coefficients, records and numerical test tolerances are design choices (MADE UP). */
#include "../include/mk_dsp.h"
#include "t.h"
#include <float.h>
#include <string.h>

static int near(double a, double b, double tol) { return isfinite(a) && fabs(a - b) <= tol; }

static void filter_rows(void)
{
    /* Multiplying the two rational transfer functions gives a single third-order difference equation.
       Exact Gaussian elimination equating the two pass orders, using the three past outputs at each
       end as unknowns, gives the eight values below (rounded once to double). */
    const mk_biquad q[2] = { {0.25, 0.375, 0.125, -0.5, 0.125, 47, 11}, {0.5, 0.25, 0, -0.25, 0, -3, 19} };
    const double x[] = {3, -2, 1, 4, 0, -1, 7, 2};
    const double ref[] = {1.5507166412062967, 1.4241673445201104, 1.5850738964898063, 1.9134739094620301,
                          2.3494156696165551, 3.064978904878136, 3.9901930180071883, 4.7855045832749461};
    double y[8], reversed[8], inplace[9];
    for (int i = 0; i < 8; i++) reversed[i] = x[7-i], inplace[i] = x[i];
    int ok = mk_filtfilt(q, 2, x, 8, y) == 0 && mk_filtfilt(q, 2, reversed, 8, reversed) == 0 &&
             mk_filtfilt(q, 2, inplace, 8, inplace + 1) == 0;
    for (int i = 0; ok && i < 8; i++)
        ok = near(y[i], ref[i], 2e-12) && near(reversed[7-i], ref[i], 2e-12) && y[i] == inplace[i+1];
    CHECK(ok, "Gustafsson states match eight exact cascade outputs through both endpoints, reversal and overlap");

    /* h[k] = (1-p) p^k, hence h * reverse(h) = (1-p)/(1+p) p^|k|. A single mid-record impulse lets
       both tails decay more than 140 bits before reaching an end. */
    enum { N = 513 };
    double impulse[N] = {0}, resp[N];
    impulse[N/2] = 1;
    const double p = 0.625;
    const mk_biquad lp = {1 - p, 0, 0, -p, 0, 0, 0};
    ok = mk_filtfilt(&lp, 1, impulse, N, resp) == 0;
    for (int i = 0; ok && i < N; i++) {
        double exact = (1 - p) / (1 + p) * pow(p, abs(i - N/2));
        ok = near(resp[i], exact, 20 * DBL_EPSILON);
    }
    CHECK(ok, "zero-delay impulse peaks at its input sample and has the two analytic exponential tails");

    /* Three samples, a symmetric FIR with taps (1,2,1)/4 and four free end states. Direct triangular
       convolution F and the first two coordinate columns O give the exact minimum-norm solution
       M^T (M M^T)^-1 rhs. Identity with cancelling poles has rank zero; pure gains have no states. */
    const mk_biquad fir = {0.25, 0.5, 0.25, 0, 0, 0, 0}, id = {1, -0.4, 0.2, -0.4, 0.2, 9, 8};
    const mk_biquad gain = {-2, 0, 0, 0, 0, 1, 2};
    const double s[] = {2, -3, 5}, exact[] = {-41.0/624, -37.0/208, 947.0/624};
    ok = mk_filtfilt(&fir, 1, s, 3, y) == 0;
    for (int i = 0; ok && i < 3; i++) ok = near(y[i], exact[i], 1e-13);
    ok = ok && mk_filtfilt(&id, 1, s, 3, y) == 0;
    for (int i = 0; ok && i < 3; i++) ok = y[i] == s[i];
    ok = ok && mk_filtfilt(&gain, 1, s, 1, y) == 0 && y[0] == 8;
    CHECK(ok, "short record gives exact minimum-norm endpoints, cancelling poles preserve input and a scalar gain squares");

    const double bad[] = {1, 2, (double)NAN}, keep[] = {8, -6, 3};
    const mk_biquad unstable = {1, 0, 0, 0, 1, 0, 0}, overflow = {DBL_MAX, 0, 0, 0, 0, 0, 0};
    memcpy(y, keep, sizeof keep);
    ok = mk_filtfilt(&lp, 1, bad, 3, y) == -1 && mk_filtfilt(&unstable, 1, s, 3, y) == -1 &&
         mk_filtfilt(&overflow, 1, s, 3, y) == -1 && mk_filtfilt(q, 0, s, 3, y) == -1 &&
         mk_filtfilt(NULL, 1, s, 3, y) == -1 && mk_filtfilt(q, 1, NULL, 3, y) == -1 &&
         mk_filtfilt(q, 1, s, 3, NULL) == -1 && mk_filtfilt(q, 1, s, 0, y) == -1;
    CHECK(ok && !memcmp(y, keep, sizeof keep), "bad filter inputs, unstable poles and overflowing outputs leave the destination intact");
}

static void order_rows(void)
{
    enum { N = 1025, M = 512, NP = 65 };
    double t[N], speed[N], x[N], y[M], pulse[NP];
    for (int i = 0; i < N; i++) {
        t[i] = i / 512.0;
        speed[i] = 4 + 4 * t[i];
        double turns = 4 * t[i] + 2 * t[i] * t[i];
        x[i] = cos(2 * T_PI * 3 * turns);
    }
    /* For linear interpolation the error is <= h^2 max|x''|/8, where w=2 pi order
       and |x''| <= (w max speed)^2 + w |acceleration|. */
    double w = 6 * T_PI, bound = (w * w * 12 * 12 + w * 4) / (8.0 * 512 * 512);
    int ok = mk_order_speed(t, x, speed, N, 0, 1.0/32, M, y) == 0;
    double amp = 0, leakage = 0;
    for (int i = 0; ok && i < M; i++) {
        double turns = i / 32.0, exact = cos(w * turns);
        ok = near(y[i], exact, bound + 128 * DBL_EPSILON);
        amp += y[i] * exact;
        leakage += y[i] * cos(2 * T_PI * 4 * turns);
    }
    CHECK(ok && near(2 * amp / M, 1, 2 * bound) && near(2 * leakage / M, 0, 2 * bound),
          "a measured-speed run-up gives the known third order at every angle and rejects the fourth order");

    const double ts[] = {0, 1, 3}, accel[] = {0, 2, 6}, brake[] = {6, 4, 0};
    double small[37];
    ok = mk_order_speed(ts, ts, accel, 3, 0, 0.25, 37, small) == 0;
    for (int i = 0; ok && i < 37; i++) ok = near(small[i], sqrt(0.25 * i), 8 * DBL_EPSILON);
    memcpy(small, ts, sizeof ts);
    ok = ok && mk_order_speed(ts, small, brake, 3, 0, 0.25, 37, small) == 0;
    for (int i = 0; ok && i < 37; i++) ok = near(small[i], 3 - sqrt(9 - 0.25 * i), 8 * DBL_EPSILON);
    CHECK(ok, "inverting speed through rest on a nonuniform clock reproduces quadratic angle in run-up and run-down");

    /* Four pulses per turn. Inverting 4 t + 2 t^2 gives the exact arrival time. */
    for (int j = 0; j < NP; j++) {
        double turns = j / 4.0;
        pulse[j] = 2 * turns / (4 + sqrt(16 + 8 * turns));
    }
    ok = mk_order_tach(t, t, N, pulse, NP, 4, 0, 1.0/32, M, y) == 0;
    for (int i = 0; ok && i < M; i++) {
        double turns = i / 32.0, exact = 2 * turns / (4 + sqrt(16 + 8 * turns));
        ok = near(y[i], exact, 12 * DBL_EPSILON);
    }
    ok = ok && mk_order_tach(t, x, N, pulse, NP, 4, 0, 1.0/32, M, y) == 0;
    for (int i = 0; ok && i < M; i++) ok = near(y[i], cos(w * (i / 32.0)), bound + 128 * DBL_EPSILON);
    CHECK(ok, "three-pulse angle reconstruction returns the exact run-up times and the third-order vibration");

    /* A sharply shorter third interval would give negative initial speed if its acceleration were
       extrapolated over the first. Both it and a single measured interval use constant speed. */
    const double times[] = {0, 1, 2, 3}, ticks[] = {0.5, 2.5, 2.75};
    ok = mk_order_tach(times, times, 4, ticks, 3, 1, 0, 0.25, 5, small) == 0;
    for (int i = 0; ok && i < 5; i++) ok = small[i] == 0.5 + 0.5 * i;
    ok = ok && mk_order_tach(times, times, 4, ticks, 2, 2, 0, 0.125, 5, small) == 0;
    for (int i = 0; ok && i < 5; i++) ok = small[i] == 0.5 + 0.5 * i;
    CHECK(ok, "a two-pulse interval and a fit predicting reversal interpolate between the measured pulse times");

    const double neg[] = {1, -1, 2}, stall[] = {0, 0, 1}, unordered[] = {0, 1, 1};
    const double missing[] = {0, 1, (double)NAN}, outside[] = {0, 1, 4}, keep[] = {7, 0, -6, 13};
    memcpy(small, keep, sizeof keep);
    ok = mk_order_speed(ts, ts, neg, 3, 0, 1, 2, small) == -1 &&
         mk_order_speed(ts, ts, stall, 3, 0, 1, 2, small) == -1 &&
         mk_order_speed(ts, missing, accel, 3, 0, 1, 2, small) == -1 &&
         mk_order_speed(unordered, ts, accel, 3, 0, 1, 2, small) == -1 &&
         mk_order_speed(ts, ts, accel, 3, 0, 4, 4, small) == -1 &&
         mk_order_tach(ts, ts, 3, ticks, 3, 0, 0, 0.5, 2, small) == -1 &&
         mk_order_tach(ts, ts, 3, unordered, 3, 1, 0, 0.5, 2, small) == -1 &&
         mk_order_tach(ts, ts, 3, missing, 3, 1, 0, 0.5, 2, small) == -1 &&
         mk_order_tach(ts, ts, 3, ticks, 3, 1, 0, 1, 4, small) == -1 &&
         mk_order_tach(ts, ts, 3, outside, 3, 1, 0, 1, 3, small) == -1;
    CHECK(ok && !memcmp(small, keep, sizeof keep), "invalid speeds, times, samples, pulse counts and either form of extrapolation leave output intact");
}

int main(void)
{
    filter_rows();
    order_rows();
    return wrong;
}
