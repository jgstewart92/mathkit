/* mathkit: the fixed reduction tree of the GPU kits, done on the CPU, so a card's sum, dot product, extremum or mean and
   variance can be checked bit for bit. The tree: g = mk_red_blocks(n) groups (n / 1024 rounded up, 1 to 256) of 256
   lanes; lane t of group b takes items b 256 + t, then that plus g 256, and so on (a grid-stride loop); each lane keeps
   Neumaier's sum (mk_rng.h's mk_sum_add), a dot product adding each product's rounding error from an fma; the 256 lanes
   of a group merge pairwise by exact two-sums (lane t with t + 128, then t + 64, ... to 1), and the g group partials,
   padded with zeros to 256, merge the same way; the result is head plus tail. The extrema and the mean and variance run
   the same tree with their own merges. f32 input is read into double.

   This is not mk_par.h's order: mk_par cuts n items into contiguous blocks of at least 4096 and adds the blocks' plain
   partials left to right; here items are dealt round the lanes and merged in a pairwise tree of compensated pairs.

   mk_red_sum, mk_red_sum_f32       sum x
   mk_red_dot, mk_red_dot_f32       sum x y
   mk_red_max, mk_red_min           a NaN anywhere gives NaN (its bits the machine's); else the largest or smallest, -0
                                    below +0 (mk_minmax.h); n <= 0 gives -INFINITY and INFINITY
   mk_red_maxabs                    the largest |x|; 0 for n <= 0
   mk_red_welford                   count, mean, m2, min and max (min and max skip NaN, -0 below +0), as an mk_welford
                                    (shift 0)

   An infinite addend gives that infinity, opposite infinities or a NaN give NaN, n <= 0 gives 0. A NULL array with n > 0
   gives NaN (mk_red_welford: -1). Needs -ffp-contract=off. Threads (with -fopenmp): the groups, each serial, merged in the
   one tree: the same bits at any thread count. Header only, C23. */
#ifndef MK_RED_H
#define MK_RED_H
#include "mk_minmax.h"
#include "mk_par.h"
#include "mk_rng.h"
#include "mk_stats.h"
#include <math.h>

enum { MK_RED_T = 256, MK_RED_G = 256 }; /* lanes a group; the most groups (partials merge in one group's tree) */

/* the groups for n items: n / 1024 rounded up, at least 1, at most 256 */
static inline int mk_red_blocks(long n)
{
#if defined(MK_MUTATE) && MK_MUTATE == 466
    const long g = n / (16L * MK_RED_T) + (n % (16L * MK_RED_T) != 0); /* planted fault: n / 4096 */
#else
    const long g = n / (4L * MK_RED_T) + (n % (4L * MK_RED_T) != 0);
#endif
    return g < 1 ? 1 : g > MK_RED_G ? MK_RED_G : (int)g;
}

/* two compensated pairs merged: Knuth's two-sum of the heads, the tails added */
static inline mk_sum mk_red_merge_(mk_sum a, mk_sum b)
{
    const double s = a.s + b.s, bb = s - a.s, e = (a.s - (s - bb)) + (b.s - bb);
    return (mk_sum){s, (a.c + b.c) + e};
}
static inline mk_sum mk_red_tree_(mk_sum *h)
{
#if defined(MK_MUTATE) && MK_MUTATE == 465
    for (int t = 1; t < MK_RED_T; t++) h[0] = mk_red_merge_(h[0], h[t]); /* planted fault: merged left to right */
#else
    for (int o = MK_RED_T / 2; o > 0; o >>= 1)
        for (int t = 0; t < o; t++) h[t] = mk_red_merge_(h[t], h[t + o]);
#endif
    return h[0];
}

/* group b's partial: its lanes over the items, read in rounds of g 256 (each lane's order that of the grid-stride loop) */
static inline mk_sum mk_red_group_(const double *x, const double *y, const float *xf, const float *yf, long n, int g, int b)
{
    mk_sum h[MK_RED_T];
    for (int t = 0; t < MK_RED_T; t++) h[t] = (mk_sum){0, 0};
    const long G = (long)g * MK_RED_T;
    for (long r = (long)b * MK_RED_T; r < n; r = n - r > G ? r + G : n)
        for (int t = 0; t < MK_RED_T && t < n - r; t++) {
            const long i = r + t;
            const double xi = xf ? (double)xf[i] : x[i];
            if (y || yf) {
                const double yi = yf ? (double)yf[i] : y[i], p = xi * yi;
                mk_sum_add(&h[t], p);
                if (isfinite(p)) h[t].c = h[t].c + fma(xi, yi, -p);
            } else mk_sum_add(&h[t], xi);
        }
    return mk_red_tree_(h);
}
static inline double mk_red_dd_(const double *x, const double *y, const float *xf, const float *yf, long n)
{
    if (n <= 0) return 0;
    const int g = mk_red_blocks(n);
    mk_sum part[MK_RED_G];
    MK_OMP_(omp parallel for schedule(dynamic, 1) if(g > 1))
    for (int b = 0; b < g; b++) part[b] = mk_red_group_(x, y, xf, yf, n, g, b);
    for (int t = g; t < MK_RED_T; t++) part[t] = (mk_sum){0, 0};
    const mk_sum v = mk_red_tree_(part);
    return isfinite(v.s) ? v.s + v.c : v.s;
}
static inline double mk_red_sum(const double *x, long n) { return n > 0 && !x ? (double)NAN : mk_red_dd_(x, NULL, NULL, NULL, n); }
static inline double mk_red_sum_f32(const float *x, long n) { return n > 0 && !x ? (double)NAN : mk_red_dd_(NULL, NULL, x, NULL, n); }
static inline double mk_red_dot(const double *x, const double *y, long n)
{
    return n > 0 && (!x || !y) ? (double)NAN : mk_red_dd_(x, y, NULL, NULL, n);
}
static inline double mk_red_dot_f32(const float *x, const float *y, long n)
{
    return n > 0 && (!x || !y) ? (double)NAN : mk_red_dd_(NULL, NULL, x, y, n);
}

/* the extrema: op 0 max, 1 min, 2 maxabs */
static inline double mk_red_pick_(int op, double a, double b)
{
    if (a != a || b != b) return a + b;
    return op == 1 ? mk_fmin(a, b) : mk_fmax(a, b);
}
static inline double mk_red_ptree_(int op, double *h)
{
    for (int o = MK_RED_T / 2; o > 0; o >>= 1)
        for (int t = 0; t < o; t++) h[t] = mk_red_pick_(op, h[t], h[t + o]);
    return h[0];
}
static inline double mk_red_ext_(int op, const double *x, long n)
{
    const double id = op == 1 ? INFINITY : op == 0 ? -INFINITY : 0;
    if (n <= 0) return id;
    if (!x) return NAN;
    const int g = mk_red_blocks(n);
    const long G = (long)g * MK_RED_T;
    double part[MK_RED_T];
    MK_OMP_(omp parallel for schedule(dynamic, 1) if(g > 1))
    for (int b = 0; b < g; b++) {
        double h[MK_RED_T];
        for (int t = 0; t < MK_RED_T; t++) h[t] = id;
        for (long r = (long)b * MK_RED_T; r < n; r = n - r > G ? r + G : n)
            for (int t = 0; t < MK_RED_T && t < n - r; t++) h[t] = mk_red_pick_(op, h[t], op == 2 ? fabs(x[r + t]) : x[r + t]);
        part[b] = mk_red_ptree_(op, h);
    }
    for (int t = g; t < MK_RED_T; t++) part[t] = id;
    return mk_red_ptree_(op, part);
}
static inline double mk_red_max(const double *x, long n) { return mk_red_ext_(0, x, n); }
static inline double mk_red_min(const double *x, long n) { return mk_red_ext_(1, x, n); }
static inline double mk_red_maxabs(const double *x, long n) { return mk_red_ext_(2, x, n); }

/* the mean and variance: each lane Welford's update with its count in double, groups merged by Chan's pairwise rule */
typedef struct { double n, mean, m2, mn, mx; } mk_red_wf_;
static inline mk_red_wf_ mk_red_wmerge_(mk_red_wf_ a, mk_red_wf_ b)
{
    if (a.n == 0) return b;
    if (b.n == 0) return a;
    mk_red_wf_ r;
    r.n = a.n + b.n;
    const double d = b.mean - a.mean;
    r.mean = a.mean + d * (b.n / r.n), r.m2 = a.m2 + b.m2 + d * d * (a.n * b.n / r.n), r.mn = mk_fmin(a.mn, b.mn), r.mx = mk_fmax(a.mx, b.mx);
#if !(defined(MK_MUTATE) && MK_MUTATE == 1079) /* planted fault 1079: a difference of means past the range kept */
    if (!isfinite(d) && isfinite(a.mean) && isfinite(b.mean))
#else
    if (0)
#endif
        r.mean = a.mean * (a.n / r.n) + b.mean * (b.n / r.n);
    return r;
}
static inline mk_red_wf_ mk_red_wtree_(mk_red_wf_ *h)
{
    for (int o = MK_RED_T / 2; o > 0; o >>= 1)
        for (int t = 0; t < o; t++) h[t] = mk_red_wmerge_(h[t], h[t + o]);
    return h[0];
}
static inline int mk_red_welford(const double *x, long n, mk_welford *out)
{
    if (!out || (n > 0 && !x)) return -1;
    const mk_red_wf_ e = {0, 0, 0, INFINITY, -INFINITY};
    mk_red_wf_ v = e;
    if (n > 0) {
        const int g = mk_red_blocks(n);
        const long G = (long)g * MK_RED_T;
        mk_red_wf_ part[MK_RED_T];
        MK_OMP_(omp parallel for schedule(dynamic, 1) if(g > 1))
        for (int b = 0; b < g; b++) {
            mk_red_wf_ h[MK_RED_T];
            for (int t = 0; t < MK_RED_T; t++) h[t] = e;
            for (long r = (long)b * MK_RED_T; r < n; r = n - r > G ? r + G : n)
                for (int t = 0; t < MK_RED_T && t < n - r; t++) {
                    mk_red_wf_ *a = &h[t];
                    const double xv = x[r + t], d = xv - a->mean;
                    a->n += 1;
                    if (!isfinite(d) && isfinite(xv) && isfinite(a->mean))
                        a->mean = a->mean * ((a->n - 1) / a->n) + xv / a->n;
                    else a->mean += d / a->n;
                    a->m2 += d * (xv - a->mean);
#if defined(MK_MUTATE) && MK_MUTATE == 1003
                    if (xv < a->mn) a->mn = xv; /* planted fault 1003: a zero of the other sign not taken */
                    if (xv > a->mx) a->mx = xv;
#else
                    if (xv < a->mn || (xv == a->mn && signbit(xv) && !signbit(a->mn))) a->mn = xv;
                    if (xv > a->mx || (xv == a->mx && !signbit(xv) && signbit(a->mx))) a->mx = xv;
#endif
                }
            part[b] = mk_red_wtree_(h);
        }
        for (int t = g; t < MK_RED_T; t++) part[t] = e;
        v = mk_red_wtree_(part);
    }
    *out = (mk_welford){(long)v.n, v.mean, v.m2, v.mn, v.mx, 0, v.mean};
    return 0;
}
#endif
