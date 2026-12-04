/* mathkit: runs of unlikely sensor codes and gaps between usable readings. A finite reading is one
   conversion, a NaN is a known missing conversion (breaks code runs), and a clock tick tests the
   gap without inventing a conversion. Times may be uneven. Initialize at the start of observation;
   the first row can have that time. Later rows are strictly increasing. Clock ticks never go back.

   step is the spacing of a uniform rounding quantizer. sigma is a lower bound on the standard
   deviation of fresh Gaussian input noise conditional on the past, in the same units. The input
   mean can move. One ordinary code has width step, so its probability, largest with the Gaussian
   centered in its bin, is at most q1 = erf(step/(sqrt(8)*sigma)). Once the first code is seen,
   k further copies have probability at most q1^k. A run spanning at most one digit fits one of
   two adjacent pairs containing that first code: its bound is 2*q2^k, q2 = erf(2*step/(sqrt(8)*
   sigma)). Each match against the already observed code p readings back has bound q1, also when
   successive blocks overlap. A repeat requires a full additional block and some variation.
   Rapp, Dawson and Goyal (2019), preprint p. 2, eq. (2), give the Gaussian bin mass and describe
   the identical-reading case for a quiet input near a bin center.
   Unknown step or noise (zero) disables those three tests. Do not use the marginal spread of a
   drifting or filtered signal for sigma. Timestamps/omissions must not select the noise draws.
   Give the actual end codes (low/high, NaN if absent): saturation bins extend past their rails
   and do not satisfy q1. The ordinary encoded levels must be distinguishable at the supplied
   floating-point precision. low_p/high_p give separate healthy conditional upper bounds for a
   hit on either specified rail; zero means unknown. k consecutive rail hits have bound p^k.
   A reading that its own process holds at a set value (a chip that throttles at its temperature limit,
   a thermostat) gives long runs of equal codes on a healthy sensor. The fresh noise that sigma stands
   for is not there, and the stuck and last-digit tests alarm. The set value is no rail: readings can go
   slightly above it, so low, high and their probabilities don't describe it. Leave the code tests off
   while the process is at its set value (a state initialized with sigma 0), or take the longest such
   run from healthy records and give a smaller sigma, one for which q1^k and 2*q2^k at that k are still
   above alpha divided by the number of tests: the smaller sigma, the longer the run that alarms.
   An optional rate is a healthy lower bound on the instantaneous arrival rate of usable readings
   after each reading or initial start: gap survival at elapsed d is at most exp(-rate*d), exactly
   that for Poisson arrivals. Zero disables this model. Blanks advance this same gap clock.

   alpha in (0,1) is an upper bound on the expected number of false reports per healthy reading
   opportunity, including its following gap. Each enabled test (each candidate period separately)
   receives alpha divided by the number of tests. For a fixed ending index, k matches require the
   last k predictions to match; the bound applies even when the beginning of the run was selected
   during the scan. Repeated clock checks can report each interarrival gap only once. An alarm's p
   includes the multiplication by the number of tests (positive values below DBL_TRUE_MIN are
   reported as DBL_TRUE_MIN). Over N opportunities the union bound is min(1,N*alpha), allowing
   one extra opportunity for an unfinished gap. p measures the healthy model, not the probability
   the sensor has failed. since is the first observed time of the run or gap; time is when it was
   reported. Held faults report once, and overlapping periodic descriptions report one lag.

   mk_change_sensor_init returns 0, add/tick return the number of alarms in the nonoverlapping
   caller array (space for MK_CHANGE_SENSOR_ALARMS). A refusal returns -1 and leaves all outputs
   and state untouched. Use a successfully initialized, caller-owned state. scan runs the same
   detector on n recorded rows from start through the final tick at end. An out pointer of NULL
   with zero capacity requests only the count. The output buffer and count remain untouched on
   refusal, including insufficient capacity. Supply disjoint input and output storage. Work per
   reading is O(max_period), with bounded storage. Header only, C23. */
#ifndef MK_CHANGE_SENSOR_H
#define MK_CHANGE_SENSOR_H
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

/* MADE UP storage limit: periods 2 through 32 readings; zero disables block detection. */
#define MK_CHANGE_SENSOR_MAX_PERIOD 32
#define MK_CHANGE_SENSOR_ALARMS 4 /* one gap plus up to three ordinary code tests */

typedef enum {
    MK_CHANGE_SENSOR_STUCK, MK_CHANGE_SENSOR_DIGIT, MK_CHANGE_SENSOR_CLIP_LOW,
    MK_CHANGE_SENSOR_CLIP_HIGH, MK_CHANGE_SENSOR_REPEAT, MK_CHANGE_SENSOR_SILENT
} mk_change_sensor_kind;

static inline const char *mk_change_sensor_name(mk_change_sensor_kind kind)
{
    switch (kind) {
    case MK_CHANGE_SENSOR_STUCK: return "stuck";
    case MK_CHANGE_SENSOR_DIGIT: return "last-digit";
    case MK_CHANGE_SENSOR_CLIP_LOW: return "clip-low";
    case MK_CHANGE_SENSOR_CLIP_HIGH: return "clip-high";
    case MK_CHANGE_SENSOR_REPEAT: return "repeat";
    case MK_CHANGE_SENSOR_SILENT: return "silence";
    }
    return "unknown";
}

typedef struct {
    double alpha, step, sigma, low, high, low_p, high_p, rate;
    unsigned max_period;
} mk_change_sensor_config;

typedef struct {
    mk_change_sensor_kind kind;
    unsigned period;
    double time, since, p;
} mk_change_sensor_alarm;

typedef struct {
    double since;
    unsigned long long count;
    int fired;
} mk_change_sensor_run_;

typedef struct {
    mk_change_sensor_config config;
    double log_count, log_alpha, log_one, log_two, log_low, log_high;
    double clock, last_valid, row_time, digit_low, digit_high;
    int has_row, silent, rail;
    unsigned used, next, repeat_lag;
    double values[MK_CHANGE_SENSOR_MAX_PERIOD], times[MK_CHANGE_SENSOR_MAX_PERIOD];
    mk_change_sensor_run_ equal, digit, clip, match[MK_CHANGE_SENSOR_MAX_PERIOD + 1];
} mk_change_sensor;

static inline double mk_change_sensor_log_bin_(double step, double sigma, int bins)
{
    const long double z = ((long double)step / (long double)sigma) * (bins / sqrtl(8.0L));
    /* In the wide-bin tail erf rounds to one. In the narrow-bin tail 1-erfc loses the mass. */
    if (z > 1) return (double)log1pl(-erfcl(z));
    if (z > 0) return (double)logl(erfl(z));
    /* The true bin mass is below the smallest positive double on this platform. */
    return log(DBL_TRUE_MIN);
}

static inline int mk_change_sensor_init(mk_change_sensor *s, const mk_change_sensor_config *c,
                                        double start)
{
    if (!s || !c || !isfinite(start) || !(c->alpha > 0 && c->alpha < 1)
        || !isfinite(c->step) || c->step < 0 || !isfinite(c->sigma) || c->sigma < 0
        || isinf(c->low) || isinf(c->high) || (isfinite(c->low) && c->low >= c->high)
        || !(c->low_p >= 0 && c->low_p <= 1) || !(c->high_p >= 0 && c->high_p <= 1)
        || (c->low_p > 0 && isnan(c->low)) || (c->high_p > 0 && isnan(c->high))
        || !isfinite(c->rate) || c->rate < 0 || c->max_period == 1
        || c->max_period > MK_CHANGE_SENSOR_MAX_PERIOD) return -1;
    mk_change_sensor v = {0};
    v.config = *c;
    v.clock = v.last_valid = start;
    unsigned tests = (unsigned)(c->low_p > 0) + (unsigned)(c->high_p > 0) + (unsigned)(c->rate > 0);
    if (c->step > 0 && c->sigma > 0) {
        tests += 2 + (c->max_period > 0 ? c->max_period - 1 : 0);
        v.log_one = mk_change_sensor_log_bin_(c->step, c->sigma, 1);
        v.log_two = mk_change_sensor_log_bin_(c->step, c->sigma, 2);
    }
    v.log_count = tests ? log((double)tests) : 0;
    v.log_alpha = log(c->alpha);
    if (c->low_p > 0) v.log_low = log(c->low_p);
    if (c->high_p > 0) v.log_high = log(c->high_p);
    *s = v;
    return 0;
}

static inline int mk_change_sensor_emit_(const mk_change_sensor *s, mk_change_sensor_alarm *a,
                                         mk_change_sensor_kind kind, double t, double since,
                                         unsigned period, double log_prob)
{
    const double lp = s->log_count + log_prob;
    if (lp > s->log_alpha) return 0;
    *a = (mk_change_sensor_alarm){.kind = kind, .period = period, .time = t, .since = since,
                                .p = fmax(DBL_TRUE_MIN, exp(lp))};
    return 1;
}

static inline int mk_change_sensor_tick(mk_change_sensor *s, double t, mk_change_sensor_alarm *a)
{
    if (!s || !a || !isfinite(t) || t < s->clock) return -1;
    s->clock = t;
    if (s->silent || s->config.rate == 0) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3198
    s->last_valid = t; /* planted fault: a clock tick passes for a valid reading */
#endif
    const long double age = (long double)t - (long double)s->last_valid;
    s->silent = mk_change_sensor_emit_(s, a, MK_CHANGE_SENSOR_SILENT, t, s->last_valid, 0,
                                       (double)(-(long double)s->config.rate * age));
    return s->silent;
}

static inline void mk_change_sensor_inc_(mk_change_sensor_run_ *r)
{
    if (r->count < ULLONG_MAX) ++r->count;
}

static inline int mk_change_sensor_run_alarm_(const mk_change_sensor *s, mk_change_sensor_run_ *r,
                                              mk_change_sensor_alarm *a, mk_change_sensor_kind kind,
                                              double t, double log_q, double log_factor)
{
    if (r->fired || !r->count) return 0;
    r->fired = mk_change_sensor_emit_(s, a, kind, t, r->since, 0,
                                      log_factor + (double)r->count * log_q);
    return r->fired;
}

static inline void mk_change_sensor_break_(mk_change_sensor *s)
{
    if (s->used) {
        s->used = s->next = s->repeat_lag = 0;
        memset(s->match, 0, sizeof s->match);
    }
}

static inline int mk_change_sensor_add(mk_change_sensor *s, double t, double x, mk_change_sensor_alarm *a)
{
    if (!s || !a || !isfinite(t) || t < s->clock || isinf(x) || x < s->config.low || x > s->config.high) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 3199
    if (s->has_row && t < s->row_time) return -1; /* planted fault: count a row twice */
#else
    if (s->has_row && t <= s->row_time) return -1;
#endif
    int n = mk_change_sensor_tick(s, t, a);
    s->row_time = t;
    s->has_row = 1;
    if (isnan(x)) {
        mk_change_sensor_break_(s);
        s->rail = 0;
        return n;
    }
    s->last_valid = t;
    s->silent = 0;
    const int rail = x == s->config.low ? -1 : x == s->config.high ? 1 : 0;
    if (rail) {
        mk_change_sensor_break_(s);
        if (rail != s->rail) s->clip = (mk_change_sensor_run_){.since = t};
        s->rail = rail;
        mk_change_sensor_inc_(&s->clip);
        if ((rail < 0 ? s->config.low_p : s->config.high_p) > 0) {
            const double log_q = rail < 0 ? s->log_low : s->log_high;
#if defined(MK_MUTATE) && MK_MUTATE == 3196
            (void)log_q; /* planted fault: reject the calibrated rail */
#else
            n += mk_change_sensor_run_alarm_(s, &s->clip, a + n,
                         rail < 0 ? MK_CHANGE_SENSOR_CLIP_LOW : MK_CHANGE_SENSOR_CLIP_HIGH, t, log_q, 0);
#endif
        }
        return n;
    }
    s->rail = 0;
    if (s->config.step == 0 || s->config.sigma == 0) return n;
    const unsigned size = MK_CHANGE_SENSOR_MAX_PERIOD;
    const unsigned last = (s->next + size - 1) % size;
    if (s->used && s->values[last] == x) mk_change_sensor_inc_(&s->equal);
    else s->equal = (mk_change_sensor_run_){.since = t};
#if !defined(MK_MUTATE) || MK_MUTATE != 3194
    n += mk_change_sensor_run_alarm_(s, &s->equal, a + n, MK_CHANGE_SENSOR_STUCK, t, s->log_one, 0);
#endif
    const double low = fmin(x, s->digit_low), high = fmax(x, s->digit_high);
    /* On a uniform grid, 1.5 code widths separates adjacent codes from codes two apart.
       A decimal step and the two labels need not have exact binary representations. */
    if (s->used && ((long double)high - (long double)low) / (long double)s->config.step < 1.5L) {
        mk_change_sensor_inc_(&s->digit);
        s->digit_low = low;
        s->digit_high = high;
    } else {
        s->digit = (mk_change_sensor_run_){.since = t};
        s->digit_low = s->digit_high = x;
    }
    if (s->digit_low < s->digit_high) {
#if defined(MK_MUTATE) && MK_MUTATE == 3195
        const double log_factor = 0; /* planted fault: choose the neighbor after looking with no correction */
#else
        const double log_factor = log(2.0);
#endif
        n += mk_change_sensor_run_alarm_(s, &s->digit, a + n, MK_CHANGE_SENSOR_DIGIT, t, s->log_two, log_factor);
    }
    unsigned first_lag = 0;
    mk_change_sensor_alarm repeat;
    for (unsigned lag = 2; lag <= s->config.max_period && lag <= s->used; ++lag) {
        mk_change_sensor_run_ *r = &s->match[lag];
        const unsigned j = (s->next + size - lag) % size;
        if (x != s->values[j]) {
            r->count = 0;
            if (s->repeat_lag == lag) s->repeat_lag = 0;
            continue;
        }
        if (!r->count) r->since = s->times[j];
        mk_change_sensor_inc_(r);
        if (!first_lag && r->count >= lag && s->equal.count < lag - 1 &&
            mk_change_sensor_emit_(s, &repeat, MK_CHANGE_SENSOR_REPEAT, t, r->since, lag,
                                  (double)r->count * s->log_one)) first_lag = lag;
    }
    if (!s->repeat_lag && first_lag) {
#if !defined(MK_MUTATE) || MK_MUTATE != 3197
        a[n++] = repeat;
#endif
        s->repeat_lag = first_lag;
    }
    s->values[s->next] = x;
    s->times[s->next] = t;
    s->next = (s->next + 1) % size;
    if (s->used < size) ++s->used;
    return n;
}

static inline int mk_change_sensor_scan(const mk_change_sensor_config *c, double start,
                                        const double *time, const double *value, size_t n, double end,
                                        mk_change_sensor_alarm *out, size_t capacity, size_t *count)
{
    if (!count || (n && (!time || !value)) || (!out && capacity) || n > SIZE_MAX / sizeof *time
        || capacity > SIZE_MAX / sizeof *out || !isfinite(end) || end < start) return -1;
    size_t used = 0;
    for (int pass = 0; pass < (out ? 2 : 1); ++pass) {
        mk_change_sensor s;
        if (mk_change_sensor_init(&s, c, start)) return -1;
        used = 0;
        for (size_t i = 0; ; ++i) {
            mk_change_sensor_alarm a[MK_CHANGE_SENSOR_ALARMS];
            const int k = i == n ? mk_change_sensor_tick(&s, end, a) : mk_change_sensor_add(&s, time[i], value[i], a);
            if (k < 0 || used > SIZE_MAX - (size_t)k) return -1;
            const size_t next = used + (size_t)k;
            if (out && next > capacity) return -1;
            if (out && pass && k) memcpy(out + used, a, (size_t)k * sizeof *out);
            used = next;
            if (i == n) break;
        }
    }
    *count = used;
    return 0;
}
#endif
