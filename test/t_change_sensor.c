/* Synthetic ADC codes, known rail probabilities and missing/uneven times. The constants for
   a one-code and two-code Gaussian bin are the standard-normal masses within 0.5 and 1 SD. */
#include "../include/mk_change_sensor.h"
#include "t.h"
#include <string.h>

static mk_change_sensor_config codes(void)
{
    return (mk_change_sensor_config){.alpha = .02, .step = 1, .sigma = 1, .low = NAN, .high = NAN};
}

static int close_p(double actual, double expected)
{
    return fabs(actual - expected) <= 2e-14 * expected;
}

static void stuck(void)
{
    mk_change_sensor s;
    mk_change_sensor_alarm a[MK_CHANGE_SENSOR_ALARMS] = {0};
    mk_change_sensor_config c = codes();
    int ok = mk_change_sensor_init(&s, &c, 0) == 0, hits = 0;
    for (int i = 0; i < 5; ++i) ok &= mk_change_sensor_add(&s, i, 42, a) == 0;
    ok &= mk_change_sensor_add(&s, 5, NAN, a) == 0;
    for (int i = 0; i < 20; ++i) {
        const double t = 6.0 + i * i * .25 + i;
        const int n = mk_change_sensor_add(&s, t, 42, a);
        hits += n;
        ok &= n == (i == 5);
        if (n) ok &= a[0].kind == MK_CHANGE_SENSOR_STUCK && a[0].time == t && a[0].since == 6 &&
            close_p(a[0].p, 2 * pow(.3829249225480262, 5)) && a[0].period == 0;
    }
    for (int j = 0; j < 3; ++j) {
        c = codes();
        c.max_period = 8;
        if (j == 0) c.sigma = .01; /* a genuinely quiet constant input */
        if (j == 1) c.sigma = 0;
        if (j == 2) c.step = 0;
        ok &= mk_change_sensor_init(&s, &c, 0) == 0;
        for (int i = 0; i < 1024; ++i) ok &= mk_change_sensor_add(&s, i, 42, a) == 0;
    }
    CHECK(ok && hits == 1, "equal codes: missing breaks the run, five matches then one report; quiet and unknown calibrations stay silent");
}

static void digit(void)
{
    mk_change_sensor s;
    mk_change_sensor_config c = codes();
    c.alpha = .1;
    c.step = c.sigma = .1;
    int ok = mk_change_sensor_init(&s, &c, 0) == 0;
    mk_change_sensor_alarm a[MK_CHANGE_SENSOR_ALARMS] = {0};
    for (int i = 0; i < 3; ++i) ok &= mk_change_sensor_add(&s, i, (i + 1) * .3, a) == 0;
    for (int i = 0; i < 22; ++i) {
        const int n = mk_change_sensor_add(&s, i + 3, (i % 2) ? .2 : .1, a);
        ok &= n == (i == 10);
        if (n) ok &= a[0].kind == MK_CHANGE_SENSOR_DIGIT && a[0].since == 3 && a[0].time == 13 &&
            close_p(a[0].p, 4 * pow(.6826894921370859, 10));
    }
    CHECK(ok, "alternating adjacent decimal codes: two possible neighbor pairs, first report on the tenth match");
}

static void clipping(void)
{
    mk_change_sensor s;
    mk_change_sensor_config c = codes();
    c.low = -3; c.high = 3; c.low_p = .1; c.high_p = .2;
    int ok = mk_change_sensor_init(&s, &c, 0) == 0;
    mk_change_sensor_alarm a[MK_CHANGE_SENSOR_ALARMS] = {0};
    const double x[] = {-3, -3, NAN, -3, -3, -3, -3, 3, 3, 3, 3, 3};
    for (int i = 0; i < 12; ++i) {
        const int n = mk_change_sensor_add(&s, i, x[i], a);
        ok &= n == (i == 5 || i == 10);
        if (n && i == 5) ok &= a[0].kind == MK_CHANGE_SENSOR_CLIP_LOW && a[0].since == 3 &&
            a[0].time == 5 && close_p(a[0].p, .004);
        if (n && i == 10) ok &= a[0].kind == MK_CHANGE_SENSOR_CLIP_HIGH && a[0].since == 7 &&
            a[0].time == 10 && close_p(a[0].p, .0064);
    }
    c.low_p = c.high_p = 0; c.max_period = 8;
    ok &= mk_change_sensor_init(&s, &c, 0) == 0;
    for (int i = 0; i < 100; ++i) ok &= mk_change_sensor_add(&s, i, c.high, a) == 0;
    CHECK(ok, "each clipping limit uses its own conditional probability; rails with unknown rates do not enter ordinary bin tests");
}

static void repeating(void)
{
    mk_change_sensor s;
    mk_change_sensor_config c = codes();
    c.alpha = .06; c.max_period = 5;
    int ok = mk_change_sensor_init(&s, &c, 0) == 0;
    mk_change_sensor_alarm a[MK_CHANGE_SENSOR_ALARMS] = {0};
    const double block[] = {0, 4, -3};
    for (int i = 0; i < 100; ++i) {
        ok &= mk_change_sensor_tick(&s, i, a) == 0;
        const int n = mk_change_sensor_add(&s, i, block[i % 3], a);
        ok &= n == (i == 7);
        if (n) ok &= a[0].kind == MK_CHANGE_SENSOR_REPEAT && a[0].since == 0 && a[0].time == 7 &&
            a[0].period == 3 && close_p(a[0].p, 6 * pow(.3829249225480262, 5));
    }
    c.max_period = MK_CHANGE_SENSOR_MAX_PERIOD;
    ok &= mk_change_sensor_init(&s, &c, 0) == 0;
    for (int i = 0; i < 100; ++i) {
        const int n = mk_change_sensor_add(&s, i, 3 * (i % MK_CHANGE_SENSOR_MAX_PERIOD), a);
        ok &= n == (i == 2 * MK_CHANGE_SENSOR_MAX_PERIOD - 1);
        if (n) ok &= a[0].period == MK_CHANGE_SENSOR_MAX_PERIOD && a[0].since == 0;
    }
    CHECK(ok, "repeated blocks: periods 3 and 32, clock ticks between readings, full-block eligibility and one report");
}

static void silence(void)
{
    mk_change_sensor s;
    mk_change_sensor_config c = codes();
    c.step = 0; c.alpha = .1; c.rate = 1;
    int ok = mk_change_sensor_init(&s, &c, 3) == 0;
    mk_change_sensor_alarm a[MK_CHANGE_SENSOR_ALARMS] = {0};
    ok &= mk_change_sensor_add(&s, 3, NAN, a) == 0 && mk_change_sensor_add(&s, 4, NAN, a) == 0;
    ok &= mk_change_sensor_tick(&s, 5, a) == 0 && mk_change_sensor_tick(&s, 5.5, a) == 1;
    ok &= a[0].kind == MK_CHANGE_SENSOR_SILENT && a[0].since == 3 && a[0].time == 5.5 &&
        close_p(a[0].p, .0820849986238988);
    ok &= mk_change_sensor_tick(&s, 6, a) == 0 && mk_change_sensor_add(&s, 6, 42, a) == 0;
    ok &= mk_change_sensor_add(&s, 9, 42, a) == 1 && a[0].since == 6 &&
        a[0].time == 9 && close_p(a[0].p, .04978706836786394);
    CHECK(ok, "silence: leading blanks and an independent clock detect one gap; a late arrival reports the next gap");
}

static void refusals(void)
{
    mk_change_sensor s;
    mk_change_sensor_config c = codes(), bad = c;
    c.low = -5; c.high = 5;
    mk_change_sensor_alarm a[MK_CHANGE_SENSOR_ALARMS] = {0};
    unsigned char state[sizeof s], out[sizeof a];
    memset(a, 0, sizeof a);
    int ok = mk_change_sensor_init(&s, &c, 3) == 0 && mk_change_sensor_add(&s, 3, 1, a) == 0;
    memcpy(state, &s, sizeof s); memcpy(out, a, sizeof a);
    ok &= mk_change_sensor_add(&s, 3, 1, a) == -1 && mk_change_sensor_add(&s, 4, INFINITY, a) == -1;
    ok &= mk_change_sensor_add(&s, 4, 6, a) == -1 && mk_change_sensor_tick(&s, 2, a) == -1;
    ok &= mk_change_sensor_tick(&s, NAN, a) == -1 && mk_change_sensor_add(&s, 4, 0, NULL) == -1;
    bad.max_period = MK_CHANGE_SENSOR_MAX_PERIOD + 1;
    ok &= mk_change_sensor_init(&s, &bad, 0) == -1;
    bad = c; bad.low = NAN; bad.low_p = .2;
    ok &= mk_change_sensor_init(&s, &bad, 0) == -1;
    ok &= memcmp(state, &s, sizeof s) == 0 && memcmp(out, a, sizeof a) == 0;
    CHECK(ok, "duplicate rows, invalid clocks, out-of-range codes and invalid configuration leave state and alarms untouched");
}

static void recorded(void)
{
    mk_change_sensor_config c = codes(); c.rate = 1;
    double t[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11};
    const double x[] = {3, 3, 3, 3, 3, 3, 3, NAN, 5, 5, 5, 5};
    mk_change_sensor s;
    mk_change_sensor_alarm a[MK_CHANGE_SENSOR_ALARMS] = {0}, stream[4] = {0}, batch[4] = {0};
    size_t found = 0, count = 0;
    int ok = mk_change_sensor_init(&s, &c, 0) == 0;
    for (int i = 0; i <= 12; ++i) {
        const int k = i == 12 ? mk_change_sensor_tick(&s, 20, a) : mk_change_sensor_add(&s, t[i], x[i], a);
        if (k < 0 || found + (size_t)k > 4) { ok = 0; break; }
        if (k) memcpy(stream + found, a, (size_t)k * sizeof *a);
        found += (size_t)k;
    }
    ok &= found == 2 && stream[0].kind == MK_CHANGE_SENSOR_STUCK && stream[0].time == 6 &&
          stream[1].kind == MK_CHANGE_SENSOR_SILENT && stream[1].time == 20;
    ok &= mk_change_sensor_scan(&c, 0, t, x, 12, 20, NULL, 0, &count) == 0 && count == found;
    ok &= mk_change_sensor_scan(&c, 0, t, x, 12, 20, batch, count, &count) == 0 &&
          count == found && memcmp(batch, stream, found * sizeof *batch) == 0;
    ok &= mk_change_sensor_scan(&c, 0, NULL, NULL, 0, 20, NULL, 0, &count) == 0 && count == 1;
    memset(batch, 0x35, sizeof batch);
    unsigned char before[sizeof batch]; memcpy(before, batch, sizeof before);
    count = 101;
    ok &= mk_change_sensor_scan(&c, 0, t, x, 12, 20, batch, 1, &count) == -1;
    ok &= mk_change_sensor_scan(&c, 0, t, x, 12, 9, batch, 4, &count) == -1;
    t[11] = t[10];
    ok &= mk_change_sensor_scan(&c, 0, t, x, 12, 20, batch, 4, &count) == -1;
    ok &= count == 101 && memcmp(before, batch, sizeof batch) == 0;
    CHECK(ok, "recorded faults: stream bytes and trailing silence, count-only, insufficient room and late refusal");
}

int main(void)
{
    stuck(); digit(); clipping(); repeating(); silence(); refusals(); recorded();
    return wrong;
}
