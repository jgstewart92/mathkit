/* mathkit: smoothing of a sampled signal: Savitzky-Golay least-squares filters and their derivatives, a running
   median and a Gaussian. Each runs on one line of n samples, sample i at x[i sx], and writes y[i sy]: with a stride,
   the rows, columns and pillars of a grid are lines too. y may share elements with x in any way (the line is read into
   work first).

   Edges: the samples a window wants past either end (edge, one of):
     MK_SM_NEAREST  the end sample repeated: x0 x0 | x0 x1 x2 ...
     MK_SM_REFLECT  mirrored about the end sample, which is not repeated: x2 x1 | x0 x1 x2 ... (numpy's "reflect",
                    scipy.ndimage's "mirror"); past the other end it reflects again (period 2 (n - 1); n = 1: x0)
     MK_SM_WRAP     periodic: x[n-2] x[n-1] | x0 x1 ...
     MK_SM_INSIDE   only the samples inside the line. Savitzky-Golay: the polynomial fitted to the first (last) w
                    samples is evaluated, or differentiated, at each of the first (last) m places (scipy's savgol_filter
                    "interp"); it needs n >= w. The median: the median of the window's samples inside. The Gaussian: the
                    weights of the samples inside, scaled to sum 1.

   Savitzky-Golay (Savitzky and Golay 1964). Over a window of w = 2 m + 1 samples, the polynomial of degree p fitted by
   least squares, or its d-th derivative, at the window's centre: y_i = sum_j c_j x_{i - m + j}, j = 0 .. w - 1 in that
   order. The weights c come from Gram polynomials (Gorry 1990), computed in double-double arithmetic (mk_dd.h) and
   rounded once. MEASURED against exact rational weights (the least-squares normal equations solved apart in GMP
   integers: 1,357 windows, w to 201, p to 40, d to 3, the fit at the centre, an end and between): each weight of at
   least 2^-20 of the largest is the exact one rounded to nearest; the smaller ones, exact zeros among them, are within
   2^-70 of the largest. Past p = 6 sqrt(w) the recurrence loses the weights (MEASURED from 6.6 sqrt(w) on), so such
   a p is refused: up to w 37 every p < w is taken. An output is the fit's value or d-th derivative within (w + 4) eps
   sum_j |c_j x_j| + 2^-70 max |c| sum_j |x_j|; a polynomial of degree p or less comes back so, MK_SM_INSIDE's ends too.
     mk_sg_coeffs(c, w, p, d, pos)        one window's w weights, the fit evaluated at sample pos (0 .. w - 1, m the
                                          centre), unit spacing. w odd, 1 <= w <= MK_SM_WMAX, 0 <= p < w, p^2 <= 36 w,
                                          0 <= d <= p.
     mk_sg_plan(s, w, p, d, delta, edge)  a filter: its weights computed once, times delta^-d (the d-th derivative per
                                          unit of the caller's spacing delta > 0; delta^-d must be a finite normal
                                          double), and for MK_SM_INSIDE the m edge rows of w weights (w^2 / 2 doubles,
                                          about 40 w^2 p floating-point operations to make). mk_sg_free releases it;
                                          safe after a failed plan.
     mk_sg_apply(s, x, sx, y, sy, n, work)  the filter on a line; work holds mk_sg_work(s, n) doubles, or is NULL (the
                                          call allocates). A plan is only read, so threads may share one.

   Running median: the median of the w = 2 h + 1 samples centred on each, in O(n log w): two heaps (the lower half a
   max-heap, the upper a min-heap), each sample's place kept, so the sample that leaves is removed in log w steps.
   NaN samples are left out of every window as missing: the median is of the window's other samples, NaN when it has
   none. An even count (NaNs left out, or MK_SM_INSIDE near the ends) gives the mean of the two middle values, as
   mk_stats.h's mk_median forms it (bit for bit; -inf and inf give NaN). Of equal values the earlier sample ranks
   lower, so the result is the same on every machine; -0 and +0 count as equal.
     mk_median_filter(x, sx, y, sy, n, w, edge)  w odd, 1 <= w <= MK_SM_WMAX; it allocates its work (n + w doubles
                                          and 20 w bytes) and frees it.

   Gaussian: the sampled Gaussian e_k = exp(-0.5 k k / (sigma sigma)) for |k| <= r, r = ceil(trunc sigma) (sigma in
   samples, trunc in sigmas: scipy's default is 4), less any end weights that underflow to 0, each divided by their sum
   taken from k = -r to r: y_i = sum_k g_k x_{i + k}, k = -r .. r in that order. Its variance falls short of sigma^2
   by the truncation (MEASURED at sigma 1 to 5: trunc 3 by 0.4 % to 2 %, trunc 4 by under 0.07 %, trunc 5 by under
   0.001 %) and, under sigma 1, by the sampling (by 14 % at sigma 0.5).
     mk_gauss_plan(g, sigma, trunc, edge)  sigma > 0 and trunc > 0 finite, 2 r + 1 <= MK_SM_WMAX; mk_gauss_free.
     mk_gauss_apply(g, x, sx, y, sy, n, work)  work holds mk_gauss_work(g, n) doubles, or is NULL.

   A NaN or infinite sample gives NaN or infinity at every output whose Savitzky-Golay window holds it (a weight that
   is 0 exactly can come out near 2^-100 of the largest) or whose Gaussian weight for it is not 0, as a plain sum does.
   Each output is the same sums in the same order at any stride, so the same bytes on every machine (the Gaussian's
   weights aside: they come from libm's exp). Needs -ffp-contract=off (a fused multiply-add changes the sums' bits).
   No threads: a grid's lines are independent, so a caller's parallel loop over them gives the same bytes at any
   thread count.
   Calls return 0, or -1 for a bad argument (nothing written to y) or no memory; a refused plan is left empty.
   Header only, C23. */
#ifndef MK_SMOOTH_H
#define MK_SMOOTH_H
#include "mk_dd.h"
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(long) == 8, "mk_smooth.h needs LP64: its lines run to 2^56 samples in a long");

enum { MK_SM_NEAREST = 0, MK_SM_REFLECT = 1, MK_SM_WRAP = 2, MK_SM_INSIDE = 3 };
enum { MK_SM_WMAX = 1 << 28 }; /* the longest window */
#define MK_SM_NMAX_ (1L << 56)  /* the longest line */

/* sample j (any integer) of a line of n, by the edge rule (MK_SM_NEAREST, MK_SM_REFLECT or MK_SM_WRAP) */
static inline long mk_sm_idx_(long j, long n, int edge)
{
    if (j >= 0 && j < n) return j;
    if (edge == MK_SM_NEAREST) return j < 0 ? 0 : n - 1;
    if (edge == MK_SM_WRAP) {
#if defined(MK_MUTATE) && MK_MUTATE == 794
        const long r = (j + 1) % n; /* planted fault: the period off by one */
#else
        const long r = j % n;
#endif
        return r < 0 ? r + n : r;
    }
    if (n == 1) return 0;
    const long P = 2 * (n - 1);
    long r = j % P;
    if (r < 0) r += P;
#if defined(MK_MUTATE) && MK_MUTATE == 793
    return r < n ? r : P - r + 1 < n ? P - r + 1 : n - 1; /* planted fault: the end sample repeated */
#else
    return r < n ? r : P - r;
#endif
}
/* xp[0 .. n + 2 h - 1]: the line with h samples past each end by the edge rule; MK_SM_INSIDE puts fill there */
static inline void mk_sm_pad_(const double *x, ptrdiff_t sx, long n, long h, int edge, double fill, double *xp)
{
    for (long j = -h; j < n + h; j++)
        xp[j + h] = j >= 0 && j < n ? x[(ptrdiff_t)j * sx] : edge == MK_SM_INSIDE ? fill : x[(ptrdiff_t)mk_sm_idx_(j, n, edge) * sx];
}
static inline int mk_sm_args_(const double *x, const double *y, long n, int edge)
{
    return x && y && n >= 1 && n <= MK_SM_NMAX_ && edge >= MK_SM_NEAREST && edge <= MK_SM_INSIDE ? 0 : -1;
}

/* ---------------------------------------------------------------- Savitzky-Golay */

/* (num, 0) / (a b), a b formed exactly */
static inline mk_dd mk_sg_ratio_(double num, double a, double b) { return mk_dd_div((mk_dd){num, 0}, mk_two_prod(a, b)); }
/* the weights, times scale, of the degree-p fit's d-th derivative at t (an integer in -m .. m) for samples -m .. m:
   c[j] for sample j - m, j from j0 to j1 - 1; Gorry's sum over k of (2k + 1) (2m)^(k) / (2m + k + 1)^(k + 1)
   P_k(i) P_k^(d)(t), each Gram polynomial P_k by its three-term recurrence; 0, or -1 for no memory */
static inline int mk_sg_row_(double *c, int m, int p, int d, int t, mk_dd scale, int j0, int j1)
{
    mk_dd *A = malloc(sizeof *A * (size_t)(3 * (p + 1) + 3 * (d + 1)));
    if (!A) return -1;
    mk_dd *B = A + (p + 1), *G = B + (p + 1), *T = G + (p + 1); /* T: P^(s)(t) for s = 0 .. d at k, k - 1, k - 2 */
    const double M2 = 2.0 * m;
    for (int k = 1; k <= p; k++) {
        A[k] = mk_sg_ratio_(2.0 * (2 * k - 1), k, M2 - k + 1);
#if defined(MK_MUTATE) && MK_MUTATE == 790
        B[k] = mk_dd_div(mk_two_prod(k - 1, M2 + k - 1), mk_two_prod(k, M2 - k + 1)); /* planted fault: (2m + k - 1) */
#else
        B[k] = mk_dd_div(mk_two_prod(k - 1, M2 + k), mk_two_prod(k, M2 - k + 1));
#endif
    }
    mk_dd *t0 = T, *t1 = T + (d + 1), *t2 = T + 2 * (d + 1); /* k, k - 1, k - 2 */
    for (int s = 0; s <= d; s++) t1[s] = t2[s] = (mk_dd){0, 0};
    mk_dd f = mk_dd_div((mk_dd){1, 0}, (mk_dd){M2 + 1, 0}); /* f_0 = 1 / (2m + 1) */
    for (int k = 0; k <= p; k++) {
        if (k == 0) {
            for (int s = 0; s <= d; s++) t0[s] = (mk_dd){s == 0, 0};
        } else {
            f = mk_dd_div_d(mk_dd_mul_d(mk_dd_div_d(mk_dd_mul_d(f, 2.0 * k + 1), 2.0 * k - 1), M2 - k + 1), M2 + k + 1);
            for (int s = 0; s <= d; s++) {
                mk_dd v = mk_dd_mul_d(t1[s], t);
                if (s > 0) v = mk_dd_add(v, mk_dd_mul_d(t1[s - 1], s));
                v = mk_dd_mul(A[k], v);
                if (k > 1) v = mk_dd_sub(v, mk_dd_mul(B[k], t2[s]));
                t0[s] = v;
            }
        }
        G[k] = mk_dd_mul(mk_dd_mul(f, t0[d]), scale);
        mk_dd *r = t2; /* roll: k - 2 <- k - 1 <- k */
        t2 = t1, t1 = t0, t0 = r;
    }
    for (int j = j0; j < j1; j++) {
        const double i = j - m;
        mk_dd q2 = {0, 0}, q1 = {1, 0}, acc = G[0];
        for (int k = 1; k <= p; k++) {
            mk_dd q = mk_dd_mul(A[k], mk_dd_mul_d(q1, i));
            if (k > 1) q = mk_dd_sub(q, mk_dd_mul(B[k], q2));
            acc = mk_dd_add(acc, mk_dd_mul(G[k], q));
            q2 = q1, q1 = q;
        }
        c[j] = acc.hi;
    }
    free(A);
    return 0;
}
/* p^2 <= 36 w: past p = 6 sqrt(w) the Gram recurrence loses the weights */
static inline int mk_sg_ok_(int w, int p, int d)
{
    return w >= 1 && w <= MK_SM_WMAX && w % 2 == 1 && p >= 0 && p < w && (long)p * p <= 36L * w && d >= 0 && d <= p;
}
/* the w weights of the fit at sample pos of a window, unit spacing; 0, or -1 (bad argument: c untouched; no memory) */
static inline int mk_sg_coeffs(double *c, int w, int p, int d, int pos)
{
    if (!c || !mk_sg_ok_(w, p, d) || pos < 0 || pos >= w) return -1;
    const int m = (w - 1) / 2;
    if (pos != m) return mk_sg_row_(c, m, p, d, pos - m, (mk_dd){1, 0}, 0, w);
    if (mk_sg_row_(c, m, p, d, 0, (mk_dd){1, 0}, m, w)) return -1; /* the centre: one half, the other by symmetry */
    for (int k = 1; k <= m; k++) c[m - k] = d % 2 ? -c[m + k] : c[m + k];
    return 0;
}

typedef struct {
    int w, p, d, edge;
    double *c; /* the centre's w weights, then for MK_SM_INSIDE m rows of w: row r the fit at sample r of the first window */
} mk_sg;
static inline void mk_sg_free(mk_sg *s)
{
    free(s->c);
    memset(s, 0, sizeof *s);
}
static inline int mk_sg_plan(mk_sg *s, int w, int p, int d, double delta, int edge)
{
    memset(s, 0, sizeof *s);
    if (!mk_sg_ok_(w, p, d) || !(delta > 0) || !isfinite(delta) || edge < MK_SM_NEAREST || edge > MK_SM_INSIDE) return -1;
    const int m = (w - 1) / 2;
    const size_t nc = (size_t)w + (edge == MK_SM_INSIDE ? (size_t)m * (size_t)w : 0);
    double *c = malloc(sizeof *c * nc);
    if (!c) return -1;
    mk_dd sc = {1, 0}; /* delta^-d */
#if defined(MK_MUTATE) && MK_MUTATE == 791
    for (int k = 1; k < d; k++) sc = mk_dd_div_d(sc, delta); /* planted fault: delta^-(d - 1) */
#else
    for (int k = 0; k < d; k++) sc = mk_dd_div_d(sc, delta);
#endif
    if (!(fabs(sc.hi) >= DBL_MIN) || !isfinite(sc.hi)) { free(c); return -1; } /* subnormal weights: refused */
    int bad = mk_sg_row_(c, m, p, d, 0, sc, m, w);
    for (int k = 1; k <= m && !bad; k++) c[m - k] = d % 2 ? -c[m + k] : c[m + k];
    if (edge == MK_SM_INSIDE)
        for (int r = 0; r < m && !bad; r++) bad = mk_sg_row_(c + w + (size_t)r * w, m, p, d, r - m, sc, 0, w);
    if (bad) { free(c); return -1; }
    *s = (mk_sg){w, p, d, edge, c};
    return 0;
}
static inline long mk_sg_work(const mk_sg *s, long n) { return s && s->c && n >= 1 && n <= MK_SM_NMAX_ ? n + s->w - 1 : 0; }
static inline int mk_sg_apply(const mk_sg *s, const double *x, ptrdiff_t sx, double *y, ptrdiff_t sy, long n, double *work)
{
    if (!s || !s->c || mk_sm_args_(x, y, n, s->edge) || (s->edge == MK_SM_INSIDE && n < s->w)) return -1;
    const int w = s->w, m = (w - 1) / 2;
    double *xp = work ? work : malloc(sizeof *xp * (size_t)(n + w - 1));
    if (!xp) return -1;
    mk_sm_pad_(x, sx, n, m, s->edge, 0, xp);
    const double *c = s->c;
    const long i0 = s->edge == MK_SM_INSIDE ? m : 0, i1 = s->edge == MK_SM_INSIDE ? n - m : n;
    for (long i = i0; i < i1; i++) {
        double a = 0;
        for (int j = 0; j < w; j++) a += c[j] * xp[i + j];
        y[(ptrdiff_t)i * sy] = a;
    }
    if (s->edge == MK_SM_INSIDE) {
        const double *X = xp + m; /* the line itself */
        for (int r = 0; r < m; r++) {
            const double *R = c + w + (size_t)r * w;
            double a = 0, b = 0;
            for (int j = 0; j < w; j++) a += R[j] * X[j], b += R[j] * X[n - 1 - j];
#if defined(MK_MUTATE) && MK_MUTATE == 792
            y[(ptrdiff_t)r * sy] = a, y[(ptrdiff_t)(n - 1 - r) * sy] = b; /* planted fault: the far end's sign for odd d */
#else
            y[(ptrdiff_t)r * sy] = a, y[(ptrdiff_t)(n - 1 - r) * sy] = s->d % 2 ? -b : b;
#endif
        }
    }
    if (!work) free(xp);
    return 0;
}

/* ---------------------------------------------------------------- running median */

/* the two heaps: slots 0 .. w - 1 (sample j in slot j mod w), idx[s] the sample, loc[s] its place: >= 0 in lo (the
   max-heap of the lower half) at loc, <= -2 in hi (the min-heap) at -2 - loc, -1 in neither (NaN) */
typedef struct { const double *v; long *idx; int *lo, *hi, *loc, nl, nh; } mk_mh_;
static inline int mk_mh_below_(const mk_mh_ *H, int a, int b) /* slot a's sample ranks below slot b's */
{
    const double va = H->v[H->idx[a]], vb = H->v[H->idx[b]];
    return va < vb || (va == vb && H->idx[a] < H->idx[b]);
}
static inline void mk_mh_set_(mk_mh_ *H, int side, int k, int s)
{
    if (side) H->hi[k] = s, H->loc[s] = -2 - k;
    else H->lo[k] = s, H->loc[s] = k;
}
/* the heap's order: lo has its largest on top, hi its smallest */
static inline int mk_mh_up_ok_(const mk_mh_ *H, int side, int parent, int child)
{
    return side ? !mk_mh_below_(H, child, parent) : !mk_mh_below_(H, parent, child);
}
static inline void mk_mh_sift_(mk_mh_ *H, int side, int k)
{
    int *a = side ? H->hi : H->lo;
    const int n = side ? H->nh : H->nl;
    while (k > 0 && !mk_mh_up_ok_(H, side, a[(k - 1) / 2], a[k])) { /* up */
        const int p = (k - 1) / 2, t = a[p];
        mk_mh_set_(H, side, p, a[k]), mk_mh_set_(H, side, k, t);
        k = p;
    }
    for (;;) { /* down */
        int b = k;
        const int l = 2 * k + 1, r = l + 1;
        if (l < n && !mk_mh_up_ok_(H, side, a[b], a[l])) b = l;
        if (r < n && !mk_mh_up_ok_(H, side, a[b], a[r])) b = r;
        if (b == k) break;
        const int t = a[b];
        mk_mh_set_(H, side, b, a[k]), mk_mh_set_(H, side, k, t);
        k = b;
    }
}
static inline void mk_mh_push_(mk_mh_ *H, int side, int s)
{
    const int k = side ? H->nh++ : H->nl++;
    mk_mh_set_(H, side, k, s);
    mk_mh_sift_(H, side, k);
}
static inline int mk_mh_pop_at_(mk_mh_ *H, int side, int k) /* removes the element at k; returns its slot */
{
    int *a = side ? H->hi : H->lo;
    const int s = a[k], last = side ? --H->nh : --H->nl;
    H->loc[s] = -1;
    if (k != last) {
        mk_mh_set_(H, side, k, a[last]);
        mk_mh_sift_(H, side, k);
    }
    return s;
}
static inline void mk_mh_balance_(mk_mh_ *H)
{
    if (H->nl > H->nh + 1) mk_mh_push_(H, 1, mk_mh_pop_at_(H, 0, 0));
    else if (H->nh > H->nl) mk_mh_push_(H, 0, mk_mh_pop_at_(H, 1, 0));
}
static inline void mk_mh_insert_(mk_mh_ *H, int s, long j)
{
    H->idx[s] = j;
#if !(defined(MK_MUTATE) && MK_MUTATE == 796) /* planted fault: NaN samples taken in */
    if (isnan(H->v[j])) { H->loc[s] = -1; return; }
#endif
    mk_mh_push_(H, H->nl > 0 && !mk_mh_below_(H, s, H->lo[0]), s);
    mk_mh_balance_(H);
}
static inline void mk_mh_remove_(mk_mh_ *H, int s)
{
    const int l = H->loc[s];
    if (l == -1) return;
    if (l >= 0) mk_mh_pop_at_(H, 0, l);
    else mk_mh_pop_at_(H, 1, -2 - l);
    mk_mh_balance_(H);
}
static inline double mk_mh_median_(const mk_mh_ *H)
{
    if (H->nl == 0) return NAN;
    const double a = H->v[H->idx[H->lo[0]]];
    if (H->nl > H->nh) return a;
    const double b = H->v[H->idx[H->hi[0]]];
#if defined(MK_MUTATE) && MK_MUTATE == 795
    return b; /* planted fault: the upper middle value for an even count */
#endif
    const double c = 0.5 * (a + b);
    return isfinite(c) ? c : 0.5 * a + 0.5 * b; /* mk_median's form */
}
static inline int mk_median_filter(const double *x, ptrdiff_t sx, double *y, ptrdiff_t sy, long n, int w, int edge)
{
    if (mk_sm_args_(x, y, n, edge) || w < 1 || w > MK_SM_WMAX || w % 2 == 0) return -1;
    const long h = (w - 1) / 2, L = n + 2 * h;
    /* one block: the padded line, then the samples' indices, then the heaps and places (malloc'd, so of no declared type) */
    double *xp = malloc(sizeof *xp * (size_t)L + (sizeof(long) + 3 * sizeof(int)) * (size_t)w);
    if (!xp) return -1;
    mk_sm_pad_(x, sx, n, h, edge, (double)NAN, xp);
    mk_mh_ H = {xp, (long *)(xp + L), 0, 0, 0, 0, 0};
    H.lo = (int *)(H.idx + w), H.hi = H.lo + w, H.loc = H.hi + w;
    for (long j = 0; j < 2 * h; j++) mk_mh_insert_(&H, (int)(j % w), j);
    for (long i = 0; i < n; i++) {
        mk_mh_insert_(&H, (int)((i + 2 * h) % w), i + 2 * h);
        y[(ptrdiff_t)i * sy] = mk_mh_median_(&H);
        mk_mh_remove_(&H, (int)(i % w));
    }
    free(xp);
    return 0;
}

/* ---------------------------------------------------------------- Gaussian */

typedef struct {
    int r, edge;
    double *g;   /* g[0 .. r]: the weight at |k| */
    double *cum; /* cum[a] = g[1] + ... + g[a], in that order (MK_SM_INSIDE's partial sums) */
} mk_gauss;
static inline void mk_gauss_free(mk_gauss *g)
{
    free(g->g);
    memset(g, 0, sizeof *g);
}
static inline int mk_gauss_plan(mk_gauss *g, double sigma, double trunc, int edge)
{
    memset(g, 0, sizeof *g);
    if (!(sigma > 0) || !isfinite(sigma) || !(trunc > 0) || !isfinite(trunc) || edge < MK_SM_NEAREST || edge > MK_SM_INSIDE) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 798
    const double rr = floor(trunc * sigma); /* planted fault: the radius rounded down */
#else
    const double rr = ceil(trunc * sigma);
#endif
    if (!(rr <= (MK_SM_WMAX - 1) / 2)) return -1;
    int r = (int)rr;
    double *e = malloc(sizeof *e * 2 * ((size_t)r + 1));
    if (!e) return -1;
    e[0] = 1; /* not exp(-0 / (sigma sigma)): sigma sigma can underflow to 0 */
    for (int k = 1; k <= r; k++) e[k] = exp(-0.5 * k * k / (sigma * sigma));
    while (r > 0 && e[r] == 0) r--;
    double sum = 0;
    for (int k = -r; k <= r; k++) sum += e[k < 0 ? -k : k];
#if defined(MK_MUTATE) && MK_MUTATE == 797
    (void)sum; /* planted fault: not divided by their sum */
#else
    for (int k = 0; k <= r; k++) e[k] /= sum;
#endif
    double *cum = e + r + 1;
    cum[0] = 0;
    for (int k = 1; k <= r; k++) cum[k] = cum[k - 1] + e[k];
    *g = (mk_gauss){r, edge, e, cum};
    return 0;
}
static inline long mk_gauss_work(const mk_gauss *g, long n) { return g && g->g && n >= 1 && n <= MK_SM_NMAX_ ? n + 2L * g->r : 0; }
static inline int mk_gauss_apply(const mk_gauss *g, const double *x, ptrdiff_t sx, double *y, ptrdiff_t sy, long n, double *work)
{
    if (!g || !g->g || mk_sm_args_(x, y, n, g->edge)) return -1;
    const long r = g->r;
    double *xp = work ? work : malloc(sizeof *xp * (size_t)(n + 2 * r));
    if (!xp) return -1;
    mk_sm_pad_(x, sx, n, r, g->edge, 0, xp);
    const double *e = g->g;
    for (long i = 0; i < n; i++) {
        const double *X = xp + i + r;
        double a = 0;
        for (long k = -r; k <= r; k++) a += e[k < 0 ? -k : k] * X[k];
        if (g->edge == MK_SM_INSIDE && (i < r || n - 1 - i < r)) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 799) /* planted fault: the weights inside not scaled to sum 1 */
            const long lo = i < r ? i : r, hi = n - 1 - i < r ? n - 1 - i : r;
            a /= e[0] + (g->cum[lo] + g->cum[hi]);
#endif
        }
        y[(ptrdiff_t)i * sy] = a;
    }
    if (!work) free(xp);
    return 0;
}
#endif
