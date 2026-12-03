/* mk_onset.h: onsets on scripted score streams at 10 ms frames, the energy score on synthetic audio (16 kHz), the
   batch call against the stream, and the refusals. */
#include "../include/mk_onset.h"
#include "t.h"
#include <string.h>

#define DT 0.01
#define NMAX 60000 /* 600 s of frames */
#define OMAX 64

static double sc[NMAX];
static long ns;
static void seg(double dur, double score) /* dur s of frames at one score */
{
    long k = lround(dur / DT);
    for (long i = 0; i < k && ns < NMAX; i++) sc[ns++] = score;
}

static long onsets(const mk_onset_params *p, double *t) /* streams sc through a detector */
{
    mk_onset d;
    if (mk_onset_init(&d, p)) return -1;
    long c = 0;
    for (long i = 0; i < ns; i++) {
        double to;
        int r = mk_onset_push(&d, sc[i], (double)i * DT, &to);
        if (r < 0) return -1;
        if (r && c < OMAX) t[c] = to;
        c += r;
    }
    return c;
}
static int near(double a, double b) { return fabs(a - b) <= DT * 1.0001; }

int main(void)
{
    double t[OMAX];
    long c;

    /* the header's example: speak 5 s, silence 30 s, speak 1 s, silence 6 min */
    ns = 0, seg(5, 0.9), seg(30, 0.05), seg(1, 0.9), seg(360, 0.05);
    c = onsets(NULL, t);
    CHECK(c == 2 && near(t[0], 0.0) && near(t[1], 35.0), "the header's example: 2 onsets at 0.0 and 35.0 s (got %ld: %.2f %.2f)",
          c, c > 0 ? t[0] : NAN, c > 1 ? t[1] : NAN);
    double tb[OMAX];
    long cb = mk_onset_run(NULL, sc, ns, 0.0, DT, tb, OMAX);
    CHECK(cb == c && cb == 2 && tb[0] == t[0] && tb[1] == t[1], "batch call: same count and times as the stream");
    cb = mk_onset_run(NULL, sc, ns, 0.0, DT, tb, 1);
    CHECK(cb == 2 && tb[0] == t[0], "batch call with room for 1: counts 2, writes the first");

    /* short noise bursts under min_on (0.05 s and 0.09 s) in 60 s of silence */
    ns = 0;
    for (int k = 0; k < 15; k++) seg(1.95, 0.05), seg(k % 2 ? 0.05 : 0.09, 0.95), seg(2.0, 0.05);
    c = onsets(NULL, t);
    CHECK(c == 0, "bursts of 0.05 and 0.09 s (under min_on 0.10 s): no onsets (got %ld of 15 bursts)", c);

    /* min_on boundary: 0.10 s (10 frames) counts */
    ns = 0, seg(10, 0.05), seg(0.10, 0.95), seg(10, 0.05);
    c = onsets(NULL, t);
    CHECK(c == 1 && near(t[0], 10.0), "a 0.10 s burst (exactly min_on) after 10 s of silence: 1 onset at 10.0 s (got %ld)", c);

    /* a cough of 0.15 s after 60 s of silence reads as speech */
    ns = 0, seg(60, 0.05), seg(0.15, 0.85), seg(10, 0.05);
    c = onsets(NULL, t);
    CHECK(c == 1 && near(t[0], 60.0), "a 0.15 s cough after 60 s of silence: 1 onset at 60.0 s (got %ld)", c);

    /* speech with 0.5 s pauses inside: one onset */
    ns = 0, seg(20, 0.05);
    for (int k = 0; k < 8; k++) seg(1.0, 0.9), seg(0.5, 0.05);
    seg(20, 0.05);
    c = onsets(NULL, t);
    CHECK(c == 1 && near(t[0], 20.0), "12 s of speech with 0.5 s pauses: 1 onset at 20.0 s (got %ld)", c);

    /* min_off boundary: 0.9 s of silence joins, 1.1 s separates */
    ns = 0, seg(2, 0.9), seg(0.9, 0.05), seg(2, 0.9), seg(1.1, 0.05), seg(2, 0.9), seg(5, 0.05);
    c = onsets(NULL, t);
    CHECK(c == 2 && near(t[0], 0.0) && near(t[1], 6.0), "pauses of 0.9 and 1.1 s (min_off 1.0 s): onsets at 0.0 and 6.0 s only (got %ld)", c);

    /* chatter around the on level: alternating 0.55 / 0.45, then random in [0.40, 0.60] */
    ns = 0, seg(10, 0.05);
    for (int k = 0; k < 150; k++) seg(DT, 0.55), seg(DT, 0.45);
    seg(10, 0.05);
    seg(DT, 0.55); /* the stretch starts at on: a score under it is not yet speech */
    for (int k = 1; k < 300; k++) seg(DT, 0.5 + 0.1 * t_rand());
    seg(10, 0.05);
    c = onsets(NULL, t);
    CHECK(c == 2 && near(t[0], 10.0) && near(t[1], 23.0), "chatter around on (0.5) after silence: 1 onset each, at 10.0 and 23.0 s (got %ld: %.2f %.2f)", c, c > 0 ? t[0] : NAN, c > 1 ? t[1] : NAN);

    /* a short burst just before speech does not restart the silence clock */
    ns = 0, seg(29.5, 0.05), seg(0.05, 0.95), seg(0.45, 0.05), seg(2, 0.9), seg(5, 0.05);
    c = onsets(NULL, t);
    CHECK(c == 1 && near(t[0], 30.0), "a 0.05 s burst 0.5 s before speech at 30.0 s: its onset kept (got %ld)", c);

    /* refusals leave the detector as it was */
    mk_onset d, d0;
    double to = -7;
    mk_onset_init(&d, NULL);
    mk_onset_push(&d, 0.1, 1.0, &to);
    memcpy(&d0, &d, sizeof d); /* every byte, padding too, for the memcmp below */
    int r1 = mk_onset_push(&d, NAN, 2.0, &to), r2 = mk_onset_push(&d, 0.9, 1.0, &to), r3 = mk_onset_push(&d, 0.9, INFINITY, &to);
    CHECK(r1 == -1 && r2 == -1 && r3 == -1 && !memcmp(&d, &d0, sizeof d) && to == -7, "NaN score, a time not later, an infinite time: refused, state untouched");
    mk_onset_params bp = mk_onset_defaults();
    bp.off = 0.6;
    int r4 = mk_onset_init(&d, &bp);
    bp = mk_onset_defaults(), bp.min_off = -1;
    int r5 = mk_onset_init(&d, &bp);
    CHECK(r4 == -1 && r5 == -1 && mk_onset_run(NULL, sc, 10, 0, 0, NULL, 0) == -1, "off above on, a negative min_off, dt 0: refused");

    /* a floor that starts at the first level (floor0 NaN): an infinite first level (10 log10 of a digital zero) would be a
       floor no later level could move; refused, the object as it was, and the next finite level is the floor */
    mk_onset_floor_params fq = mk_onset_floor_defaults();
    fq.floor0 = (double)NAN;
    mk_onset_floor fi, fi0;
    const int r6 = mk_onset_floor_init(&fi, &fq);
    memcpy(&fi0, &fi, sizeof fi);
    const double sa = mk_onset_floor_score(&fi, -INFINITY, 0.0), sb = mk_onset_floor_score(&fi, INFINITY, 0.0);
    const int kept = !memcmp(&fi, &fi0, sizeof fi);
    double sc1 = 1;
    for (int i = 1; i <= 100; i++) sc1 = mk_onset_floor_score(&fi, -60.0, 0.01 * i);
    CHECK(!r6 && isnan(sa) && isnan(sb) && kept && fi.floor == -60.0 && sc1 == 0.0,
          "floor0 NaN, a first level of -inf or inf: refused (%g %g), state untouched; then 1 s of -60 dB: floor %g dB, score %g", sa, sb, fi.floor, sc1);

    /* the energy score on synthetic audio: 16 kHz, 160-sample frames; background noise from -60 dBFS rising to -40
       dBFS over the run (0.05 dB/s), speech-like bursts (a 4 Hz syllable envelope on a 200 Hz tone with two
       harmonics) at -20 dBFS rms, timed as the header's example; and a one-frame dropout of digital zero at 100.0 s */
    enum { FS = 16000, FN = 160 };
    static double x[FN];
    const double total = 396.0;
    for (int pass = 0; pass < 2; pass++) {
        mk_onset_floor f;
        mk_onset_floor_init(&f, NULL);
        mk_onset_init(&d, NULL);
        long n = lround(total / DT), cnt = 0;
        double ts[OMAX], last_floor = 0, noise_end = 0;
        for (long i = 0; i < n; i++) {
            const double tf = (double)i * DT;
            const double ndb = pass ? -60.0 + 20.0 * tf / total : -60.0;
            const double na = pow(10.0, ndb / 20.0) * sqrt(3.0); /* uniform [-a, a) has rms a / sqrt 3 */
            const int speech = tf < 5.0 || (tf >= 35.0 && tf < 36.0);
            for (int j = 0; j < FN; j++) {
                const double ts_ = tf + (double)j / FS, w = 2 * T_PI * 200.0 * ts_;
                double v = na * t_rand();
                if (speech) {
                    const double env = 0.6 + 0.4 * sin(2 * T_PI * 4.0 * ts_);
                    v += 0.1 * 0.9 * env * (sin(w) + 0.5 * sin(2 * w) + 0.25 * sin(3 * w)); /* rms about -20 dBFS */
                }
                x[j] = (i == 10000) ? 0.0 : v;
            }
            const double s = mk_onset_floor_score(&f, mk_onset_dbfs(x, FN), tf);
            int r = mk_onset_push(&d, s, tf, &to);
            if (r == 1 && cnt < OMAX) ts[cnt] = to;
            cnt += r == 1;
            last_floor = f.floor, noise_end = ndb;
        }
        CHECK(cnt == 2 && near(ts[0], 0.0) && near(ts[1], 35.0),
              "energy score, %s floor, a dropout frame at 100 s: 2 onsets at 0.0 and 35.0 s (got %ld: %.2f %.2f)",
              pass ? "rising (-60 to -40 dBFS)" : "steady -60 dBFS", cnt, cnt > 0 ? ts[0] : NAN, cnt > 1 ? ts[1] : NAN);
        CHECK(fabs(last_floor - noise_end) < 3.0, "energy score, %s floor: tracked floor %.1f dBFS within 3 dB of the noise rms %.1f dBFS",
              pass ? "rising" : "steady", last_floor, noise_end);
    }
    double sine[FN];
    for (int j = 0; j < FN; j++) sine[j] = sin(2 * T_PI * 1000.0 * j / FS);
    CHECK(fabs(mk_onset_dbfs(sine, FN) + 3.0103) < 0.01 && mk_onset_dbfs(x, 0) != mk_onset_dbfs(x, 0), "dbfs: full-scale 1 kHz sine -3.01 dBFS; n 0 refused (NaN)");
    return wrong;
}
