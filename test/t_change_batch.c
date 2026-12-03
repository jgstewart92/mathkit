/* Exact batch cuts, their Gaussian scan bounds, and the optimum over every partition on small records.
   All timings and signal parameters here are synthetic fixtures. */
#include "../include/mk_change_batch.h"
#include "t.h"
#include <string.h>

static long double direct_piece(mk_change_batch_model model, const double *t, const double *y,
                                int a, int b, double center, double scale)
{
    long double mx = 0, my = 0, xy = 0, xx = 0, slope = 0, rss = 0;
    const int k = b - a;
    for (int i = a; i < b; ++i) mx += t[i], my += y[i];
    mx /= k;
    my = model == MK_CHANGE_BATCH_SPREAD ? center : my / k;
    if (model == MK_CHANGE_BATCH_LINE) {
        for (int i = a; i < b; ++i) {
            const long double dx = t[i] - mx;
            xx += dx * dx;
            xy += dx * (y[i] - my);
        }
        slope = xy / xx;
    }
    for (int i = a; i < b; ++i) {
        const long double r = ((y[i] - my) - slope * (t[i] - mx)) / scale;
        rss += r * r;
    }
    if (model == MK_CHANGE_BATCH_SPREAD) {
        const long double v = fmaxl(1, rss / k);
        return k * logl(v) + rss / v;
    }
    return rss;
}

static void exhaustive(void)
{
    enum { N = 9 };
    int agree = 0;
    for (int pass = 0; pass < 24; ++pass) {
        double t[N], y[N];
        for (int i = 0; i < N; ++i) {
            t[i] = 3 * i + t_rand();
            y[i] = 5 * t_rand() + (i < 3 ? 0 : i < 6 ? 3 : -2);
        }
        for (int mode = 0; mode < 3; ++mode) {
            const mk_change_batch_model model = (mk_change_batch_model)mode;
            const int k = 2 + pass % 2;
            const double penalty = 0.5 + pass % 6;
            const double center = -0.75, scale = 1.25;
            long double best = (long double)INFINITY;
            for (int mask = 0; mask < (1 << (N-1)); ++mask) {
                long double sum = 0;
                int a = 0;
                for (int b = 1; b <= N; ++b) if (b == N || (mask & (1 << (b-1)))) {
                    if (b - a < k) { sum = (long double)INFINITY; break; }
                    sum += direct_piece(model, t, y, a, b, center, scale) + (a ? penalty : 0);
                    a = b;
                }
                best = fminl(best, sum);
            }
            double objective = -1;
            mk_change_cut cuts[N];
            const long ncut = mk_change_segment(model, t, y, N, k, center, scale, penalty, cuts, N, &objective);
            if (ncut < 0 || ncut > N / k - 1) continue;
            int a = 0, valid = 1;
            long double recovered = 0;
            for (long j = 0; j <= ncut; ++j) {
                const long b = j == ncut ? N : cuts[j].index;
                if (b > N || b - a < k || (j < ncut && (b == N ||
                    (cuts[j].model != model || cuts[j].time != t[b] || !(cuts[j].p > 0 && cuts[j].p <= 1))))) {
                    valid = 0; break;
                }
                recovered += direct_piece(model, t, y, a, (int)b, center, scale) + (a ? penalty : 0);
                a = (int)b;
            }
            const long double tol = 1e-11L * (1 + best);
            agree += valid && fabsl(objective - best) < tol && fabsl(recovered - best) < tol;
        }
    }
    CHECK(agree == 72, "all 256 partitions enumerated on each record: the cost and recovered cuts attain the minimum in %d/72 cases", agree);
}

static void constructed(void)
{
    const double t[] = {0, 0.5, 1, 2, 3, 5, 8, 20, 24, 25, 29};
    const double y[] = {NAN, -1, 1, NAN, -1, 1, NAN, 5, 7, 5, 7};
    mk_change_cut cuts[20];
    double obj = -1, query_obj = -2;
    long count = mk_change_segment(MK_CHANGE_BATCH_LEVEL, t, y, 11, 2, 0, 1, 6, cuts, 20, &obj);
    const long count_only = mk_change_segment(MK_CHANGE_BATCH_LEVEL, t, y, 11, 2, 0, 1, 6, NULL, 0, &query_obj);
    CHECK(count == 1 && count_only == count && cuts[0].model == MK_CHANGE_BATCH_LEVEL &&
          cuts[0].index == 7 && cuts[0].time == 20 && obj == query_obj,
          "one six-unit rise after missing samples: original row 7 at 20 s and the same count with no output array");
    /* Eight valid points, minimum two per side: 35 possible start/split/end triples. */
    const double p = 35 * erfc(6);
    CHECK(count == 1 && fabs(obj - 14) < 1e-12 && fabs(cuts[0].p / p - 1) < 5e-13,
          "level cost 8 + 6 and scan probability 35 times the two-sided normal tail for a six-unit rise");

    double ts[16], xs[16];
    for (int i = 0; i < 16; ++i) {
        ts[i] = i;
        xs[i] = 123 + (i % 2 ? -1 : 1) * (i < 8 ? 0.5 : 4);
    }
    count = mk_change_segment(MK_CHANGE_BATCH_SPREAD, ts, xs, 16, 4, 123, 1, 7, cuts, 20, &obj);
    const double split = 2 + 8 * (1 + log(16));
    const double gain = 16 * (1 + log(8.125)) - split;
    const double bound = 165 * 2 * exp(-0.5 * gain);
    CHECK(count == 1 && cuts[0].model == MK_CHANGE_BATCH_SPREAD && cuts[0].index == 8 &&
          fabs(obj - (split + 7)) < 1e-12 && fabs(cuts[0].p / bound - 1) < 5e-13,
          "fixed-center spread: the variance floor on the quiet side, a cut at 8 and the two-sided scan bound");

    const double tl[] = {0, 1, 6, 7, 11, 21, 23, 33, 34, 41, 43, 60};
    double yl[12], t_epoch[12];
    for (int i = 0; i < 12; ++i) {
        t_epoch[i] = 0x1p40 + tl[i];
        yl[i] = 0x1p40 + (i < 6 ? 0.5 * tl[i] : 55 - 2 * tl[i]);
    }
    count = mk_change_segment(MK_CHANGE_BATCH_LINE, t_epoch, yl, 12, 3, 0, 1, 5, cuts, 20, &obj);
    const int slope_ok = count == 1 && cuts[0].model == MK_CHANGE_BATCH_LINE && cuts[0].index == 6 &&
                         cuts[0].time == t_epoch[6] && fabs(obj - 5) < 1e-12 && cuts[0].p < 1e-10;
    for (int i = 0; i < 12; ++i) yl[i] = 0x1p45 + 123456789.0 * tl[i];
    count = mk_change_segment(MK_CHANGE_BATCH_LINE, t_epoch, yl, 12, 3, 0, 1, 5, cuts, 20, &obj);
    CHECK(slope_ok && count == 0 && obj < 1e-20,
          "uneven times and a large time origin: slopes +0.5 and -2 meet at one cut, a single steep line has zero cuts");
}

/* Two readings close in time beside an hour of others: the fitted line's cost is the direct sum's whatever the gap. */
static void close_times(void)
{
    enum { N = 60 };
    double t[N], y[N], worst = 0;
    int cuts_seen = 0, refused = 0;
    for (int gap = 0; gap <= 15; gap += 3) {
        for (int i = 0; i < N; ++i) {
            t[i] = 60.0 * i;
            y[i] = 20 + t_rand();
        }
        t[1] = pow(10, -gap);
        double obj = 0;
        const long n = mk_change_segment(MK_CHANGE_BATCH_LINE, t, y, N, 4, 0, 1, 40, NULL, 0, &obj);
        if (n < 0) { refused++; continue; }
        cuts_seen += n != 0;
        const double direct = (double)direct_piece(MK_CHANGE_BATCH_LINE, t, y, 0, N, 0, 1);
        worst = fmax(worst, fabs(obj / direct - 1));
    }
    CHECK(refused == 0 && cuts_seen == 0 && worst < 1e-12,
          "two readings 1 s to 1e-15 s apart in an hour of noise: no cut, the line's cost is the direct sum's (worst %.1e)", worst);
}

static void refusals(void)
{
    double t[] = {0, 1, 2, 3}, y[] = {0, 0, 5, 5}, z = 42;
    mk_change_cut cut, kept;
    memset(&cut, 0x5a, sizeof(cut));
    memcpy(&kept, &cut, sizeof(cut));
    int ok = 1;
    ok &= mk_change_segment(MK_CHANGE_BATCH_LEVEL, t, y, 4, 2, 0, 1, 1, &cut, 0, &z) == -1;
    y[0] = NAN;
    ok &= mk_change_segment(MK_CHANGE_BATCH_LEVEL, t, y, 4, 4, 0, 1, 1, &cut, 1, &z) == -1;
    t[1] = t[0];
    ok &= mk_change_segment(MK_CHANGE_BATCH_LEVEL, t, y, 4, 1, 0, 1, 1, &cut, 1, &z) == -1;
    t[1] = 1;
    y[1] = INFINITY;
    ok &= mk_change_segment(MK_CHANGE_BATCH_SPREAD, t, y, 4, 1, 0, 1, 1, &cut, 1, &z) == -1;
    y[1] = NAN;
    ok &= mk_change_segment(MK_CHANGE_BATCH_SPREAD, t, y, 4, 1, NAN, 1, 1, &cut, 1, &z) == -1;
    ok &= mk_change_segment(MK_CHANGE_BATCH_LINE, t, y, 4, 1, 0, 1, 1, &cut, 1, &z) == -1;
    ok &= mk_change_segment(MK_CHANGE_BATCH_LEVEL, t, y, 4, 1, 0, 0, 1, &cut, 1, &z) == -1;
    ok &= mk_change_segment(MK_CHANGE_BATCH_LEVEL, t, y, 4, 1, 0, 1, -1, &cut, 1, &z) == -1;
    t[0] = NAN;
    ok &= mk_change_segment(MK_CHANGE_BATCH_LEVEL, t, y, 4, 2, 0, 1, 1, &cut, 1, &z) == -1;
    ok &= z == 42 && !memcmp(&cut, &kept, sizeof(cut));
    t[0] = 0;
    y[2] = y[3] = NAN;
    ok &= mk_change_segment(MK_CHANGE_BATCH_LEVEL, t, y, 4, 2, 0, 1, 1, &cut, 1, &z) == 0 &&
          z == 0 && !memcmp(&cut, &kept, sizeof(cut));
    CHECK(ok, "bad inputs, insufficient observations or output capacity leave both outputs intact; all missing gives zero cuts");
}

int main(void)
{
    constructed();
    exhaustive();
    close_times();
    refusals();
    return wrong;
}
