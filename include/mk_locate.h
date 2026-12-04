/* mathkit: planar points within at least k-f closed distance ranges. Header only.
   Each row gives an anchor (x,y) and distances 0 <= lo <= hi in the same units.
   mk_locate2_count gives the exact number of ranges containing a supplied point.
   mk_locate2 returns finite witnesses: each circle's horizontal extrema and every
   real circle crossing, once each, keeping those of depth >= k-f. For a disk
   only its outer circle is a boundary. A zero-width range has one boundary.

   point[j].a and .b identify the exact witness, even when different points have
   the same displayed doubles. Boundary IDs are 2*i for lo, 2*i+1 for hi (hi
   for equal radii). A repeated circle uses its first ID. For a==b, side -1/+1
   gives its left/right extremum, 0 its center at radius zero. Otherwise a<b
   are the first two incident circles; side -1/+1 is clockwise/counterclockwise
   from the directed line of centers, 0 is tangency. x,y are approximations.
   Bit i%8 of excluded[j*stride+i/8] is set when reading i excludes witness j.
   best[] indexes one witness for each distinct set with the fewest exclusions.
   An exact-quorum omission set of size f is possible iff it contains a witness's
   exclusion mask. mk_locate2_quorums streams each such size-f set once if an
   explicit list is needed. That list can have binomial(k,f) entries.
   An empty answer has npoint, nbest and depth zero.

   Start an owned result with {0}; mk_locate2 replaces it on success, and
   mk_locate2_free releases it. The solve and count calls give 0 on success
   and -1 on refusal, leaving their output untouched. k>=1, f<k, finite binary64.
   After division by the common power of two of all nonzero inputs, the largest
   magnitude may occupy at most (32*MK_P2_DIGITS-24)/8 bits (189 with 48 digits).
   The count includes the query in this span. A nonfinite displayed witness, bad
   arguments, allocation failure or unrepresentable array size also refuse.
   O(k^3) time, O(k) scratch plus O(npoint) sort space and the returned points
   and masks. No state between calls. Compile with -ffp-contract=off. */
#ifndef MK_LOCATE_H
#define MK_LOCATE_H

#include "mk_poly2_exact.h"
#include <float.h>
#include <limits.h>
#include <stddef.h>
#include <string.h>

typedef struct { double x, y, lo, hi; } mk_locate_range;
typedef struct { double x, y; size_t a, b, depth; ptrdiff_t side; } mk_locate_candidate;
typedef struct {
    mk_locate_candidate *point;
    unsigned char *excluded;
    size_t *best;
    size_t npoint, nbest, depth, stride, k, f;
} mk_locate_result;

static inline void mk_locate2_free(mk_locate_result *out)
{
    if (out) {
        free(out->point); free(out->excluded); free(out->best);
        *out = (mk_locate_result){0};
    }
}

typedef struct { int low, high; } mk_loc_span_;

/* Odd signed significand and its unit 2^low, including for subnormals. */
static inline int64_t mk_loc_parts_(double x, int *low, int *high)
{
    if (x == 0) { *low = *high = 0; return 0; }
    uint64_t m = (uint64_t)ldexp(frexp(fabs(x), high), DBL_MANT_DIG);
    *low = *high - DBL_MANT_DIG;
    while (!(m & 1u)) { m >>= 1; ++*low; }
    return x < 0 ? -(int64_t)m : (int64_t)m;
}

static inline void mk_loc_span_add_(mk_loc_span_ *s, double x)
{
    if (x != 0) {
        int low, high;
        (void)mk_loc_parts_(x, &low, &high);
        if (s->low > low) s->low = low;
        if (s->high < high) s->high = high;
    }
}

static inline int mk_loc_unit_(const mk_locate_range *r, size_t k, double x, double y, int *unit)
{
    if (!r || !k || k > SIZE_MAX / sizeof *r || !isfinite(x) || !isfinite(y)) return -1;
    mk_loc_span_ s = {INT_MAX, INT_MIN};
    mk_loc_span_add_(&s, x); mk_loc_span_add_(&s, y);
    for (size_t i = 0; i < k; ++i) {
        if (!isfinite(r[i].x) || !isfinite(r[i].y) || !isfinite(r[i].lo) || !isfinite(r[i].hi) ||
            r[i].lo < 0 || r[i].hi < 0) return -1;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3906)
        if (r[i].lo > r[i].hi) return -1;
#endif
        mk_loc_span_add_(&s, r[i].x); mk_loc_span_add_(&s, r[i].y);
        mk_loc_span_add_(&s, r[i].lo); mk_loc_span_add_(&s, r[i].hi);
    }
    *unit = s.low == INT_MAX ? 0 : s.low;
    /* The deepest sign comparison squares a degree-four expression. Differences,
       sums and the factors of two need fewer than 24 further bits. */
    return s.low != INT_MAX && s.high - s.low > (32 * MK_P2_DIGITS - 24) / 8 ? -1 : 0;
}

static inline mk_poly2_z mk_loc_z_(double x, int unit)
{
    int low, high;
    int64_t m = mk_loc_parts_(x, &low, &high);
    if (!m || low == unit) return mk_p2_i(m);
    int shift = low - unit;
    mk_poly2_z scale = {0};
    scale.n = shift / 32 + 1;
    scale.d[shift / 32] = UINT32_C(1) << (shift % 32);
    return mk_p2_mul(mk_p2_i(m), scale);
}

static inline mk_poly2_z mk_loc_norm2_(mk_poly2_z x, mk_poly2_z y)
{
    return mk_p2_add(mk_p2_mul(x, x), mk_p2_mul(y, y));
}

static inline int mk_loc_inside_(int lower, int upper)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3897
    return lower > 0 && upper <= 0; /* open inner rim */
#elif defined(MK_MUTATE) && MK_MUTATE == 3898
    return lower >= 0 && upper < 0; /* open outer rim */
#else
    return lower >= 0 && upper <= 0;
#endif
}

static inline int mk_locate2_count(const mk_locate_range *r, size_t k, double x, double y, size_t *count)
{
    int unit;
    if (!count || mk_loc_unit_(r, k, x, y, &unit)) return -1;
    const mk_poly2_z px = mk_loc_z_(x, unit), py = mk_loc_z_(y, unit);
    size_t n = 0;
    for (size_t i = 0; i < k; ++i) {
        mk_poly2_z d2 = mk_loc_norm2_(mk_p2_sub(px, mk_loc_z_(r[i].x, unit)),
                                      mk_p2_sub(py, mk_loc_z_(r[i].y, unit)));
        mk_poly2_z lo = mk_loc_z_(r[i].lo, unit), hi = mk_loc_z_(r[i].hi, unit);
        int lower = mk_p2_cmp(d2, mk_p2_mul(lo, lo));
#if defined(MK_MUTATE) && MK_MUTATE == 3909
        lower = 1; /* count the hole too */
#endif
        n += (size_t)mk_loc_inside_(lower, mk_p2_cmp(d2, mk_p2_mul(hi, hi)));
    }
    *count = n;
    return 0;
}

typedef struct { mk_poly2_z x, y, r, r2; size_t id; } mk_loc_circle_;
typedef struct { size_t lo, hi; } mk_loc_rims_;
typedef struct {
    mk_loc_circle_ *circle;
    mk_loc_rims_ *rims;
    signed char *sign;
    size_t k, quorum, nc, cap;
    int unit;
    mk_locate_result out;
} mk_loc_work_;

static inline size_t mk_loc_circle_add_(mk_loc_work_ *w, mk_poly2_z x, mk_poly2_z y, mk_poly2_z r, size_t id)
{
    for (size_t i = 0; i < w->nc; ++i) {
        const mk_loc_circle_ *c = &w->circle[i];
        if (!mk_p2_cmp(x, c->x) && !mk_p2_cmp(y, c->y) && !mk_p2_cmp(r, c->r)) return i;
    }
    w->circle[w->nc] = (mk_loc_circle_){x, y, r, mk_p2_mul(r, r), id};
    return w->nc++;
}

typedef struct { mk_poly2_z dx, dy, d, t, h; } mk_loc_cross_;

static inline mk_loc_cross_ mk_loc_crossing_(const mk_loc_circle_ *a, const mk_loc_circle_ *b)
{
    mk_loc_cross_ u;
    u.dx = mk_p2_sub(b->x, a->x); u.dy = mk_p2_sub(b->y, a->y);
    u.d = mk_loc_norm2_(u.dx, u.dy);
    u.t = mk_p2_add(u.d, mk_p2_sub(a->r2, b->r2));
    mk_poly2_z l = mk_p2_mul(mk_p2_i(4), mk_p2_mul(u.d, a->r2)), t2 = mk_p2_mul(u.t, u.t);
    u.h = mk_p2_sub(l, t2);
#if defined(MK_MUTATE) && MK_MUTATE == 3895
    if (mk_p2_double(l) == mk_p2_double(t2)) u.h = mk_p2_i(0); /* rounded tangency */
#endif
    return u;
}

/* Sign of a + b sqrt(h), h>=0. Only opposite signs require squaring. */
static inline int mk_loc_rad_sign_(mk_poly2_z a, mk_poly2_z b, mk_poly2_z h)
{
    const int sa = mk_p2_sgn(a), sb = mk_p2_sgn(b);
    if (!sb || !h.n) return sa;
    if (!sa || sa == sb) return sb;
    return sa * mk_p2_cmp(mk_p2_mul(a, a), mk_p2_mul(mk_p2_mul(b, b), h));
}

/* |p-c|²-r_c² at the crossing. Subtracting circle equations first removes p.p. */
static inline int mk_loc_cross_side_(const mk_loc_cross_ *u, const mk_loc_circle_ *a,
                                     const mk_loc_circle_ *c, int side)
{
    mk_poly2_z x = mk_p2_sub(c->x, a->x), y = mk_p2_sub(c->y, a->y);
    mk_poly2_z base = mk_p2_add(mk_loc_norm2_(x, y), mk_p2_sub(a->r2, c->r2));
    mk_poly2_z dot = mk_p2_add(mk_p2_mul(u->dx, x), mk_p2_mul(u->dy, y));
    mk_poly2_z linear = mk_p2_sub(mk_p2_mul(u->d, base), mk_p2_mul(u->t, dot));
    if (!side) return mk_p2_sgn(linear);
    mk_poly2_z cross = mk_p2_cross(u->dx, u->dy, x, y);
#if defined(MK_MUTATE) && MK_MUTATE == 3899
    side = -side; /* reflect only the membership test */
#endif
    return mk_loc_rad_sign_(linear, side > 0 ? mk_p2_neg(cross) : cross, u->h);
}

/* Display (q + b sqrt(h))/den in input units. For unlike signs form the
   numerator of the conjugate product exactly before converting to double. */
static inline double mk_loc_coord_(mk_poly2_z q, mk_poly2_z b, mk_poly2_z h, mk_poly2_z den, int unit)
{
    if (!b.n || !h.n) return scalbn(mk_p2_ratio(q, den), unit);
    double radical = mk_p2_double(b) * sqrt(mk_p2_double(h));
    double a;
    if (q.n && mk_p2_sgn(q) != mk_p2_sgn(b)) {
        mk_poly2_z diff = mk_p2_sub(mk_p2_mul(q, q), mk_p2_mul(mk_p2_mul(b, b), h));
        a = mk_p2_ratio(diff, den) / (mk_p2_double(q) - radical);
    } else a = (mk_p2_double(q) + radical) / mk_p2_double(den);
    return scalbn(a, unit);
}

static inline int mk_loc_reading_(const mk_loc_work_ *w, size_t i)
{
    mk_loc_rims_ s = w->rims[i];
    return mk_loc_inside_(s.lo == SIZE_MAX ? 1 : w->sign[s.lo], w->sign[s.hi]);
}

static inline int mk_loc_append_(mk_loc_work_ *w, const mk_locate_candidate *p)
{
    mk_locate_result *o = &w->out;
    if (o->npoint == w->cap) {
        if (w->cap > SIZE_MAX / 2) return -1;
        size_t cap = w->cap ? 2 * w->cap : 1;
        if (cap > SIZE_MAX / sizeof *o->point || cap > SIZE_MAX / o->stride) return -1;
        mk_locate_candidate *pt = (mk_locate_candidate *)realloc(o->point, cap * sizeof *pt);
        if (!pt) return -1;
        o->point = pt;
        unsigned char *bits = (unsigned char *)realloc(o->excluded, cap * o->stride);
        if (!bits) return -1;
        o->excluded = bits;
        w->cap = cap;
    }
    unsigned char *bits = o->excluded + o->npoint * o->stride;
    memset(bits, 0, o->stride);
    for (size_t i = 0; i < w->k; ++i) {
        int inside = mk_loc_reading_(w, i);
#if defined(MK_MUTATE) && MK_MUTATE == 3902
        inside = !inside;
#endif
        size_t byte = i / 8;
#if defined(MK_MUTATE) && MK_MUTATE == 3903
        byte = 0; /* wrap indices beyond the first eight readings */
#endif
        if (!inside) bits[byte] |= (unsigned char)(1u << (i % 8));
    }
    o->point[o->npoint++] = *p;
    if (p->depth > o->depth) o->depth = p->depth;
    return 0;
}

static inline int mk_loc_visit_(mk_loc_work_ *w, size_t i, size_t j, int side, const mk_loc_cross_ *u)
{
    const mk_loc_circle_ *a = &w->circle[i];
    mk_poly2_z px = a->x;
    if (!u && side) px = mk_p2_add(px, side < 0 ? mk_p2_neg(a->r) : a->r);
    size_t first = SIZE_MAX, second = SIZE_MAX;
    for (size_t k = 0; k < w->nc; ++k) {
        const mk_loc_circle_ *c = &w->circle[k];
        int s = u ? mk_loc_cross_side_(u, a, c, side) :
                mk_p2_cmp(mk_loc_norm2_(mk_p2_sub(px, c->x), mk_p2_sub(a->y, c->y)), c->r2);
        w->sign[k] = (signed char)s;
        if (!s) {
            if (first == SIZE_MAX) first = k;
            else if (second == SIZE_MAX) second = k;
        }
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 3900)
    if (first != i || second != (u ? j : SIZE_MAX)) return 0;
#endif
    size_t n = 0;
    for (size_t k = 0; k < w->k; ++k) {
#if defined(MK_MUTATE) && MK_MUTATE == 3896
        if (k && w->rims[k].lo == w->rims[k-1].lo && w->rims[k].hi == w->rims[k-1].hi) continue;
#endif
        n += (size_t)mk_loc_reading_(w, k);
    }
    if (n < w->quorum) return 0;
    mk_locate_candidate p = {0};
    p.a = a->id; p.b = w->circle[j].id; p.side = side; p.depth = n;
    if (u) {
        mk_poly2_z den = mk_p2_add(u->d, u->d);
        mk_poly2_z qx = mk_p2_add(mk_p2_mul(den, a->x), mk_p2_mul(u->t, u->dx));
        mk_poly2_z qy = mk_p2_add(mk_p2_mul(den, a->y), mk_p2_mul(u->t, u->dy));
        p.x = mk_loc_coord_(qx, side > 0 ? mk_p2_neg(u->dy) : u->dy, u->h, den, w->unit);
        p.y = mk_loc_coord_(qy, side < 0 ? mk_p2_neg(u->dx) : u->dx, u->h, den, w->unit);
    } else {
        p.x = scalbn(mk_p2_double(px), w->unit);
        p.y = scalbn(mk_p2_double(a->y), w->unit);
    }
    if (!isfinite(p.x) || !isfinite(p.y)) return -1;
    return mk_loc_append_(w, &p);
}

static inline int mk_loc_generate_(mk_loc_work_ *w)
{
    for (size_t i = 0; i < w->nc; ++i) {
        if (w->circle[i].r.n) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3891)
            if (mk_loc_visit_(w, i, i, -1, NULL)) return -1;
#endif
            if (mk_loc_visit_(w, i, i, 1, NULL)) return -1;
        } else {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3892)
            if (mk_loc_visit_(w, i, i, 0, NULL)) return -1;
#endif
        }
        for (size_t j = i + 1; j < w->nc; ++j) {
            mk_loc_cross_ u = mk_loc_crossing_(&w->circle[i], &w->circle[j]);
            if (!u.d.n || u.h.n < 0) continue;
            if (!u.h.n) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3894)
                if (mk_loc_visit_(w, i, j, 0, &u)) return -1;
#endif
            } else {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3893)
                if (mk_loc_visit_(w, i, j, -1, &u)) return -1;
#endif
                if (mk_loc_visit_(w, i, j, 1, &u)) return -1;
            }
        }
    }
    return 0;
}

/* Stable radix sort of deepest masks: O(stride*npoint) even when many tie. */
static inline int mk_loc_best_(mk_locate_result *o)
{
    if (!o->npoint) return 0;
    o->best = (size_t *)malloc(o->npoint * sizeof *o->best);
    if (!o->best) return -1;
    size_t n = 0;
    for (size_t i = 0; i < o->npoint; ++i)
        if (o->point[i].depth == o->depth) o->best[n++] = i;
    if (n == 1) { o->nbest = 1; return 0; }
    size_t *tmp = (size_t *)malloc(n * sizeof *tmp);
    if (!tmp) return -1;
    size_t *src = o->best, *dst = tmp;
    for (size_t b = 0; b < o->stride; ++b) {
        size_t pos[256] = {0};
        for (size_t i = 0; i < n; ++i) ++pos[o->excluded[src[i]*o->stride + b]];
        size_t start = 0;
        for (int c = 0; c < 256; ++c) { size_t len = pos[c]; pos[c] = start; start += len; }
        for (size_t i = 0; i < n; ++i) dst[pos[o->excluded[src[i]*o->stride + b]]++] = src[i];
        size_t *swap = src; src = dst; dst = swap;
    }
    for (size_t i = 0; i < n; ++i) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3905)
        if (o->nbest && !memcmp(o->excluded + src[i]*o->stride,
                                o->excluded + o->best[o->nbest-1]*o->stride, o->stride)) continue;
#endif
        o->best[o->nbest++] = src[i];
#if defined(MK_MUTATE) && MK_MUTATE == 3904
        break; /* discard distinct tied alternatives */
#endif
    }
    free(tmp);
    return 0;
}

/* Is every bit required by a also present in b? */
static inline int mk_loc_subset_(const unsigned char *a, const unsigned char *b, size_t n)
{
    for (size_t j = 0; j < n; ++j) if (a[j] & ~b[j]) return 0;
    return 1;
}

/* Given a successful result, visit each feasible quorum's omitted original
   indices in ascending order within each list. The list is borrowed during the
   callback. Return 0 after all lists, 1 if the callback requested a stop with a
   nonzero return, -1 for a bad argument or allocation failure before any visit.
   This optional expansion uses O(k) scratch. Each candidate generates only
   supersets of its own omissions; the first covering witness owns a shared set. */
static inline int mk_locate2_quorums(const mk_locate_result *o,
                                     int (*visit)(const size_t *, size_t, void *), void *arg)
{
    if (!o || !visit || !o->k || o->f >= o->k) return -1;
    if (!o->npoint) return 0;
    size_t *buf = (size_t *)malloc(3 * o->k * sizeof *buf);
    unsigned char *bits = (unsigned char *)malloc(o->stride);
    if (!buf || !bits) { free(buf); free(bits); return -1; }
    size_t *allowed = buf, *pick = buf + o->k, *ids = pick + o->k;
    int stop = 0;
    for (size_t row = 0; row < o->npoint && !stop; ++row) {
        const unsigned char *base = o->excluded + row * o->stride;
        size_t j = 0;
        while (j < row && !mk_loc_subset_(o->excluded + j*o->stride, base, o->stride)) ++j;
        if (j < row) continue; /* an earlier witness covers this whole family */
        size_t n = 0;
        for (size_t i = 0; i < o->k; ++i)
            if (!(base[i/8] & (1u << (i%8)))) allowed[n++] = i;
        if (o->k - n > o->f) continue;
        size_t extra = o->f - (o->k - n);
        for (size_t i = 0; i < extra; ++i) pick[i] = i;
        for (;;) {
            memcpy(bits, base, o->stride);
            for (size_t i = 0; i < extra; ++i) {
                size_t id = allowed[pick[i]];
                bits[id/8] |= (unsigned char)(1u << (id%8));
            }
            j = 0;
            while (j < row && !mk_loc_subset_(o->excluded + j*o->stride, bits, o->stride)) ++j;
            if (j == row) {
                size_t count = 0;
                for (size_t i = 0; i < o->k; ++i)
                    if (bits[i/8] & (1u << (i%8))) ids[count++] = i;
                if (visit(ids, count, arg)) { stop = 1; break; }
            }
            size_t pos = extra;
            while (pos && pick[pos-1] == n - extra + pos - 1) --pos;
            if (!pos) break;
            ++pick[pos-1];
            for (size_t i = pos; i < extra; ++i) pick[i] = pick[i-1] + 1;
        }
    }
    free(bits); free(buf);
    return stop;
}

static inline int mk_locate2(const mk_locate_range *r, size_t k, size_t f, mk_locate_result *out)
{
    mk_loc_work_ w = {0};
    if (!out) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 3908
    out->depth = 0; /* corrupt the previous answer on refusal */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3907
    if (f > k) return -1;
#else
    if (f >= k) return -1;
#endif
    if (k > SIZE_MAX / (2 * sizeof *w.circle) || mk_loc_unit_(r, k, 0, 0, &w.unit)) return -1;
    w.k = k; w.quorum = k - f; w.out.stride = k / 8 + (k % 8 != 0);
    w.out.k = k; w.out.f = f;
#if defined(MK_MUTATE) && MK_MUTATE == 3901
    w.quorum = k; /* ignore the allowed omissions */
#endif
    w.circle = (mk_loc_circle_ *)malloc(2 * k * sizeof *w.circle);
    w.rims = (mk_loc_rims_ *)malloc(k * sizeof *w.rims);
    w.sign = (signed char *)malloc(2 * k);
    int rc = -1;
    if (w.circle && w.rims && w.sign) {
        for (size_t i = 0; i < k; ++i) {
            mk_poly2_z x = mk_loc_z_(r[i].x, w.unit), y = mk_loc_z_(r[i].y, w.unit);
            w.rims[i].lo = SIZE_MAX;
            if (r[i].lo > 0 && r[i].lo < r[i].hi)
                w.rims[i].lo = mk_loc_circle_add_(&w, x, y, mk_loc_z_(r[i].lo, w.unit), 2*i);
            w.rims[i].hi = mk_loc_circle_add_(&w, x, y, mk_loc_z_(r[i].hi, w.unit), 2*i+1);
            if (r[i].lo == r[i].hi) w.rims[i].lo = w.rims[i].hi;
#if defined(MK_MUTATE) && MK_MUTATE == 3890
            w.rims[i].lo = SIZE_MAX; /* fill the inner hole */
#endif
        }
        if (!mk_loc_generate_(&w) && !mk_loc_best_(&w.out)) rc = 0;
    }
    free(w.circle); free(w.rims); free(w.sign);
    if (rc) mk_locate2_free(&w.out);
    else { mk_locate2_free(out); *out = w.out; }
    return rc;
}
#endif
