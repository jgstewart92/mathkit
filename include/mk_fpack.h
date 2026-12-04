/* Independent, checksummed blocks of 1-D, 2-D or 3-D scalar samples.
   Axis 0 varies fastest on disk. A view gives byte offsets from a real allocation;
   origin is the first logical sample. A zero bound preserves every bit. Otherwise
   |decoded - original| <= bound, or <= bound * |original| in relative mode.
   Exceptional values and both signed zeros always retain their bits. */
#ifndef MK_FPACK_H
#define MK_FPACK_H
#include "mk_lod_sha256.h"
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>

_Static_assert(CHAR_BIT == 8 && sizeof(float) == 4 && sizeof(double) == 8 &&
               FLT_RADIX == 2 && FLT_MANT_DIG == 24 && DBL_MANT_DIG == 53 &&
               FLT_MAX_EXP == 128 && DBL_MAX_EXP == 1024 && sizeof(size_t) <= 8,
               "field pack needs IEEE binary32 and binary64");

enum { MK_FPACK_F32 = 1, MK_FPACK_F64, MK_FPACK_U8, MK_FPACK_U16, MK_FPACK_U32, MK_FPACK_U64 };
enum { MK_FPACK_ABS = 0, MK_FPACK_REL = 1 };
enum { MK_FPACK_OK, MK_FPACK_INVALID, MK_FPACK_FORMAT, MK_FPACK_NOMEM };
typedef struct { int type, ndim, mode; size_t shape[3]; double bound; } mk_fpack_spec;
typedef struct { void *data; size_t bytes, origin; ptrdiff_t stride[3]; } mk_fpack_view;
typedef struct { unsigned char *data; size_t size; } mk_fpack_buf;

/* NULL selects the built-in byte-run coder (wire ID 1). An adapter's stable
   ID is 2..255. compress returns the bytes written, or 0 if cap is too small.
   expand succeeds only after consuming all n bytes and producing exactly need.
   Both callbacks are synchronous and borrow their buffers only for the call. */
typedef struct {
    unsigned id;
    size_t (*compress)(void *context, const unsigned char *src, size_t n, unsigned char *out, size_t cap);
    int (*expand)(void *context, const unsigned char *src, size_t n, unsigned char *out, size_t need);
    void *context;
} mk_fpack_codec;

enum { MK_FPACK_N_ = 256, MK_FPACK_HEAD_ = 88, MK_FPACK_DESC_ = 16, MK_FPACK_SHA_ = 32,
       MK_FPACK_RUNS_ = 1 };
typedef struct { size_t tile[3], grid[3], count, blocks, first; unsigned width; } mk_fpack_layout_;

static inline unsigned mk_fpack_coder_(const mk_fpack_codec *c)
{
    if (!c) return MK_FPACK_RUNS_;
    return c->id >= 2 && c->id <= 255 && c->compress && c->expand ? c->id : 0;
}

static inline unsigned mk_fpack_width_(int type)
{
    switch (type) {
    case MK_FPACK_U8: return 1;
    case MK_FPACK_U16: return 2;
    case MK_FPACK_F32: case MK_FPACK_U32: return 4;
    case MK_FPACK_F64: case MK_FPACK_U64: return 8;
    default: return 0;
    }
}

/* Native sample words may be unaligned. The on-disk byte order is always little endian. */
static inline uint64_t mk_fpack_load_(const unsigned char *p, unsigned w)
{
    if (w == 1) return *p;
    if (w == 2) { uint16_t v; memcpy(&v, p, 2); return v; }
    if (w == 4) { uint32_t v; memcpy(&v, p, 4); return v; }
    uint64_t v; memcpy(&v, p, 8); return v;
}

static inline void mk_fpack_store_(unsigned char *p, unsigned w, uint64_t v)
{
    if (w == 1) { *p = (unsigned char)v; return; }
    if (w == 2) { uint16_t t = (uint16_t)v; memcpy(p, &t, 2); return; }
    if (w == 4) { uint32_t t = (uint32_t)v; memcpy(p, &t, 4); return; }
    memcpy(p, &v, 8);
}

static inline void mk_fpack_put_(unsigned char *p, uint64_t v, unsigned w)
{
    for (unsigned k = 0; k < w; ++k) p[k] = (unsigned char)(v >> (8*k));
}

static inline uint64_t mk_fpack_get_(const unsigned char *p, unsigned w)
{
    uint64_t v = 0;
    for (unsigned k = 0; k < w; ++k) v |= (uint64_t)p[k] << (8*k);
    return v;
}

static inline int mk_fpack_layout_of_(const mk_fpack_spec *s, mk_fpack_layout_ *l)
{
    if (!s || s->ndim < 1 || s->ndim > 3 || (s->mode != MK_FPACK_ABS && s->mode != MK_FPACK_REL) ||
        !isfinite(s->bound) || s->bound < 0) return 0;
    unsigned w = mk_fpack_width_(s->type);
    if (!w) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 3644
    if (s->type > MK_FPACK_F64 && s->bound != 0) return 0;
#endif
    const size_t sides[3][3] = {{256,1,1}, {32,8,1}, {8,8,4}};
    l->width = w;
    l->count = l->blocks = 1;
    for (int a = 0; a < 3; ++a) {
        size_t n = s->shape[a], t = sides[s->ndim-1][a];
        if (!n || (a >= s->ndim && n != 1) || n > SIZE_MAX / l->count) return 0;
        l->count *= n;
        l->tile[a] = t;
        l->grid[a] = 1 + (n-1)/t;
        l->blocks *= l->grid[a]; /* each factor <= its shape */
    }
    if (l->count > SIZE_MAX/w || l->blocks > (SIZE_MAX-MK_FPACK_HEAD_)/8-1) return 0;
    l->first = MK_FPACK_HEAD_ + 8*(l->blocks+1);
    return 1;
}

static inline size_t mk_fpack_tile_(const mk_fpack_spec *s, const mk_fpack_layout_ *l, size_t b,
                                     size_t start[3], size_t extent[3])
{
    size_t count = 1;
    for (int a = 0; a < 3; ++a) {
        start[a] = (b % l->grid[a]) * l->tile[a];
        b /= l->grid[a];
        size_t left = s->shape[a] - start[a];
        extent[a] = left < l->tile[a] ? left : l->tile[a];
        count *= extent[a];
    }
    return count;
}

/* Local block coordinates, useful for sizing a destination or locating a slice. */
static inline int mk_fpack_tile(const mk_fpack_spec *s, size_t block, size_t start[3], size_t extent[3])
{
    mk_fpack_layout_ l;
    if (!start || !extent || !mk_fpack_layout_of_(s, &l) || block >= l.blocks) return MK_FPACK_INVALID;
    mk_fpack_tile_(s, &l, block, start, extent);
#if defined(MK_MUTATE) && MK_MUTATE == 3647
    extent[0] = l.tile[0]; /* omit clipping on the last tile */
#endif
    return MK_FPACK_OK;
}

static inline size_t mk_fpack_stride_(ptrdiff_t s)
{
    return s < 0 ? (size_t)(-(s+1)) + 1 : (size_t)s;
}

/* A sorted set of separated rows/planes proves disjointness immediately.
   Interleaved layouts need the exact test. Two word intervals overlap iff
   a nonzero bounded index difference has absolute byte displacement < w.
   Enumerate magnitudes on the two shorter axes (both relative signs); the
   nearest feasible multiple on the longest axis gives the remaining minimum.
   The validated allocation span bounds every sum and product below. */
static inline int mk_fpack_disjoint_(const size_t n[3], const size_t step[3], unsigned w)
{
    int c = n[1] > n[0] ? 1 : 0;
    if (n[2] > n[c]) c = 2;
    int a = (c+1)%3, b = (c+2)%3;
    for (int k = 0; k < 3; ++k) if (n[k] > 1 && step[k] < w) return 0;
    size_t last = (n[c]-1)*step[c];
    for (size_t i = 0; i < n[a]; ++i) for (size_t j = 0; j < n[b]; ++j) {
        if (!i && !j) continue;
        size_t u = i*step[a], v = j*step[b];
        size_t distance[2] = {u+v, u >= v ? u-v : v-u};
        for (unsigned k = 0; k < 2; ++k) {
            size_t d = distance[k];
            if (d >= last) {
                if (d-last < w) return 0;
            } else {
                size_t r = d % step[c];
                if (r < w || step[c]-r < w) return 0;
            }
        }
    }
    return 1;
}

/* Check the two extremes before evaluating any sample address. */
static inline int mk_fpack_view_ok_(const mk_fpack_view *v, const size_t n[3], unsigned w, int writing)
{
    if (!v || !v->data || v->origin > v->bytes || w > v->bytes-v->origin) return 0;
    size_t below = v->origin, above = v->bytes-v->origin-w, step[3];
    int order[3] = {0,1,2};
    for (int a = 0; a < 3; ++a) {
        step[a] = mk_fpack_stride_(v->stride[a]);
        size_t *room = v->stride[a] < 0 ? &below : &above;
        if (step[a] && n[a]-1 > *room/step[a]) return 0;
        *room -= (n[a]-1)*step[a];
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3630
    if (!above && !below) return 0; /* reject an exact fit */
#endif
    if (!writing) return 1;
    for (int i = 1; i < 3; ++i) {
        int j = i, axis = order[j];
        while (j && step[axis] < step[order[j-1]]) { order[j] = order[j-1]; --j; }
        order[j] = axis;
    }
    size_t span = w;
    for (int i = 0; i < 3; ++i) {
        int a = order[i];
        if (n[a] == 1) continue;
        if (step[a] < span) {
#if defined(MK_MUTATE) && MK_MUTATE == 3629
            return 1;
#else
            return mk_fpack_disjoint_(n,step,w);
#endif
        }
        span += (n[a]-1)*step[a];
    }
    (void)span;
    return 1;
}

static inline unsigned char *mk_fpack_at_(const mk_fpack_view *v, size_t x, size_t y, size_t z)
{
    const size_t pos[3] = {x,y,z};
    size_t off = v->origin;
    for (int a = 0; a < 3; ++a) {
        size_t d = pos[a]*mk_fpack_stride_(v->stride[a]);
#if defined(MK_MUTATE) && MK_MUTATE == 3628
        if (v->stride[a] < 0) d = 0;
#endif
        off = v->stride[a] < 0 ? off-d : off+d;
    }
    return (unsigned char *)v->data + off;
}

/* Coder 1. Tokens 0..127 carry 1..128 literal bytes; 128..255 carry a byte
   repeated 3..130 times. A result that does not fit can be stored verbatim. */
static inline size_t mk_fpack_compress_(unsigned coder, const unsigned char *src, size_t n,
                                         unsigned char *out, size_t cap)
{
    if (coder != MK_FPACK_RUNS_) return 0;
    size_t i = 0, p = 0, literals = 0, mark = 0;
    while (i < n) {
        size_t run = 1;
        while (run < n-i && run < 130 && src[i+run] == src[i]) ++run;
#if defined(MK_MUTATE) && MK_MUTATE == 3635
        run = 1;
#endif
        if (run >= 3) {
            if (cap-p < 2) return 0;
            out[p++] = (unsigned char)(128+run-3);
            out[p++] = src[i];
            i += run;
            literals = 0;
        } else {
            if (!literals) {
                if (p == cap) return 0;
                mark = p++;
            }
            if (p == cap) return 0;
            out[p++] = src[i++];
            out[mark] = (unsigned char)literals;
            literals = (literals+1) % 128;
        }
    }
    return p;
}

static inline int mk_fpack_expand_(unsigned coder, const unsigned char *src, size_t n,
                                    unsigned char *out, size_t need)
{
    if (coder != MK_FPACK_RUNS_) return 0;
    size_t i = 0, p = 0;
    while (i < n) {
        unsigned t = src[i++];
        size_t len = t < 128 ? t+1 : t-128+3;
        if (len > need-p) return 0;
        if (t < 128) {
            if (len > n-i) return 0;
            memcpy(out+p, src+i, len);
            i += len;
        } else {
            if (i == n) return 0;
            memset(out+p, src[i++], len);
        }
        p += len;
#if defined(MK_MUTATE) && MK_MUTATE == 3636
        if (p == need) return 1; /* ignore an unused suffix */
#endif
    }
    return p == need;
}

/* Integer lattice coordinates keep the encoder's causal neighbours exactly the
   ones the decoder will have. Missing neighbours are omitted at a block face. */
static inline int64_t mk_fpack_predict_(const int64_t *q, size_t i, const size_t extent[3],
                                        size_t x, size_t y, size_t z, unsigned method)
{
    const size_t pos[3] = {x,y,z}, d[3] = {1,extent[0],extent[0]*extent[1]};
    if (method >= 2) {
        unsigned axis = (method-2)/2;
        size_t k = d[axis];
        if (pos[axis] >= 2) {
            int64_t a = q[i-k], b = q[i-2*k];
            if ((method & 1) && pos[axis] >= 3) {
#if defined(MK_MUTATE) && MK_MUTATE == 3633
                return 2*a-b;
#else
                return 3*(a-b)+q[i-3*k];
#endif
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3632
            return a;
#else
            return 2*a-b;
#endif
        }
    }
    int64_t p = 0;
    if (x) p += q[i-1];
    if (y) p += q[i-d[1]];
    if (z) p += q[i-d[2]];
#if !defined(MK_MUTATE) || MK_MUTATE != 3631
    if (x && y) p -= q[i-1-d[1]];
    if (x && z) p -= q[i-1-d[2]];
    if (y && z) p -= q[i-d[1]-d[2]];
    if (x && y && z) p += q[i-1-d[1]-d[2]];
#endif
    return p;
}

static inline uint64_t mk_fpack_marker_(unsigned w) { return UINT64_MAX >> (8*(8-w)); }

static inline void mk_fpack_shuffle_(const uint64_t *words, size_t n, unsigned w, unsigned char *out)
{
    for (unsigned k = 0; k < w; ++k)
        for (size_t i = 0; i < n; ++i) out[k*n+i] = (unsigned char)(words[i] >> (8*k));
}

static inline uint64_t mk_fpack_word_(const unsigned char *p, size_t n, unsigned w, size_t i)
{
    uint64_t v = 0;
    for (unsigned k = 0; k < w; ++k) v |= (uint64_t)p[k*n+i] << (8*k);
    return v;
}

static inline int mk_fpack_special_(uint64_t bits, unsigned w)
{
    uint64_t sign = w == 4 ? UINT32_C(0x80000000) : UINT64_C(0x8000000000000000);
    uint64_t inf = w == 4 ? UINT32_C(0x7f800000) : UINT64_C(0x7ff0000000000000);
    return bits == sign || (bits & (sign-1)) >= inf;
}

static inline double mk_fpack_value_(uint64_t bits, unsigned w)
{
    if (w == 4) { uint32_t u = (uint32_t)bits; float x; memcpy(&x, &u, 4); return (double)x; }
    double x; memcpy(&x, &bits, 8); return x;
}

/* Check the range before converting to float. Under gradual underflow scalbn
   reconstructs each admitted coordinate on the same binary lattice. */
static inline int mk_fpack_rebuild_(int64_t q, int exponent, unsigned w, uint64_t *bits)
{
    double x = scalbn((double)q, exponent);
    if (!isfinite(x)) return 0;
    if (w == 4) {
        if (fabs(x) > (double)FLT_MAX) return 0;
        float y = (float)x;
        uint32_t u; memcpy(&u, &y, 4); *bits = u;
    } else memcpy(bits, &x, 8);
    return 1;
}

/* A step 2^e gives at most half a step of rounding error. The separate base-2
   exponents give a lower bound on bound * min(abs(x)) without ever forming
   that product. Below the smallest subnormal every source sample is exact. */
static inline int mk_fpack_exponent_(const mk_fpack_spec *s, const uint64_t *bits, size_t n, unsigned w)
{
    int e = ilogb(s->bound)+1;
    if (s->mode == MK_FPACK_REL) {
        double smallest = DBL_MAX;
        for (size_t i = 0; i < n; ++i) {
            if (!bits[i] || mk_fpack_special_(bits[i], w)) continue;
            double a = fabs(mk_fpack_value_(bits[i], w));
            if (a < smallest) smallest = a;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3621
        smallest = 1.0;
#endif
        e += ilogb(smallest);
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3620
    if (s->mode == MK_FPACK_ABS) e += 4;
#endif
    int low = w == 4 ? -149 : -1074;
    if (e < low) return low;
    return e > 1023 ? 1023 : e;
}

#define MK_FPACK_QMAX_ INT64_C(562949953421312) /* 2^49; seven neighbour terms and a residual fit */
static inline int mk_fpack_quant_(uint64_t bits, unsigned w, int e, int64_t *q)
{
    *q = 0; /* a literal exception supplies a zero lattice neighbour */
    if (!bits) return 1;
    if (mk_fpack_special_(bits, w)) return 0;
    double x = mk_fpack_value_(bits, w);
    if (ilogb(fabs(x))-e > 49) return 0;
    double k = round(scalbn(x, -e));
    if (fabs(k) > (double)MK_FPACK_QMAX_) return 0;
    uint64_t reconstructed;
    if (!mk_fpack_rebuild_((int64_t)k, e, w, &reconstructed)) return 0;
    *q = (int64_t)k;
    return 1;
}

/* Pick by the complete coded payload length. Descriptor and digest sizes are
   identical for every candidate. A tie keeps the first form tried. */
static inline void mk_fpack_pick_(unsigned char *block, size_t *best, const unsigned char *src, size_t n,
                                  unsigned method, unsigned w, int exponent, const mk_fpack_codec *c)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3634
    if (method) return;
#endif
    unsigned char coded[16*MK_FPACK_N_];
    size_t limit = n < *best ? n : *best;
    size_t packed = c ? c->compress(c->context,src,n,coded,limit-1) :
                        mk_fpack_compress_(MK_FPACK_RUNS_,src,n,coded,limit-1);
    if (packed >= limit) packed = 0;
    size_t size = packed ? packed : n;
    if (size >= *best) return;
    *best = size;
    block[8] = (unsigned char)method;
    block[9] = (unsigned char)w;
    block[10] = packed ? (unsigned char)mk_fpack_coder_(c) : 0;
    block[11] = 0;
    mk_fpack_put_(block+12, (uint64_t)(exponent+1074), 2);
    mk_fpack_put_(block+14, n, 2);
    memcpy(block+MK_FPACK_DESC_, packed ? coded : src, size);
}

static inline size_t mk_fpack_write_block_(unsigned char *block, const mk_fpack_spec *s, const mk_fpack_view *v,
                                           const mk_fpack_layout_ *l, size_t b, const mk_fpack_codec *c)
{
    size_t start[3], extent[3], n = mk_fpack_tile_(s, l, b, start, extent);
    unsigned w = l->width;
    uint64_t bits[MK_FPACK_N_], words[MK_FPACK_N_];
    unsigned char shuffled[16*MK_FPACK_N_] = {0}, except[MK_FPACK_N_];
    size_t i = 0;
    for (size_t z = 0; z < extent[2]; ++z)
        for (size_t y = 0; y < extent[1]; ++y)
            for (size_t x = 0; x < extent[0]; ++x, ++i) {
                bits[i] = mk_fpack_load_(mk_fpack_at_(v, start[0]+x, start[1]+y, start[2]+z), w);
#if defined(MK_MUTATE) && MK_MUTATE == 3623
                if (s->type <= MK_FPACK_F64 && bits[i] == (UINT64_C(1) << (8*w-1))) bits[i] = 0;
#elif defined(MK_MUTATE) && MK_MUTATE == 3624
                if (s->type <= MK_FPACK_F64 && mk_fpack_special_(bits[i], w) && (bits[i] & 0xffff)) bits[i] ^= 1;
#elif defined(MK_MUTATE) && MK_MUTATE == 3625
                if ((w == 8 && bits[i] == UINT64_C(0xfff0000000000000)) ||
                    (w == 4 && bits[i] == UINT32_C(0xff800000))) bits[i] = 0;
#elif defined(MK_MUTATE) && MK_MUTATE == 3626
                if (s->type >= MK_FPACK_U8) bits[i] ^= 1;
#elif defined(MK_MUTATE) && MK_MUTATE == 3627
                if (s->type == MK_FPACK_F64 && s->bound == 0 && bits[i]) bits[i] &= ~UINT64_C(1);
#endif
            }
    mk_fpack_put_(block, b, 8);
    size_t best = SIZE_MAX;
    mk_fpack_shuffle_(bits, n, w, shuffled);
    mk_fpack_pick_(block, &best, shuffled, n*w, 0, w, 0, c);
    if (s->bound > 0 && best > 1) {
        int e = mk_fpack_exponent_(s, bits, n, w);
        int64_t q[MK_FPACK_N_];
        for (i = 0; i < n; ++i) except[i] = (unsigned char)!mk_fpack_quant_(bits[i], w, e, q+i);
        for (unsigned method = 1; method <= 7; ++method) {
            if (method >= 2 && extent[(method-2)/2] <= 2+(method & 1)) continue;
            unsigned lanes = 1;
            i = 0;
            for (size_t z = 0; z < extent[2]; ++z)
                for (size_t y = 0; y < extent[1]; ++y)
                    for (size_t x = 0; x < extent[0]; ++x, ++i) {
                        if (except[i]) { words[i] = UINT64_MAX; continue; }
                        int64_t r = q[i]-mk_fpack_predict_(q,i,extent,x,y,z,method);
                        words[i] = r < 0 ? 2*(uint64_t)(-r)-1 : 2*(uint64_t)r;
                        while (words[i] >= mk_fpack_marker_(lanes)) ++lanes;
                    }
            mk_fpack_shuffle_(words, n, lanes, shuffled);
            size_t used = n*lanes;
            for (i = 0; i < n; ++i) if (except[i]) {
                mk_fpack_put_(shuffled+used, bits[i], w);
                used += w;
            }
            mk_fpack_pick_(block, &best, shuffled, used, method, lanes, e, c);
        }
    }
    size_t body = MK_FPACK_DESC_+best;
    mk_lod_digest_(block, body, block+body);
    return body+MK_FPACK_SHA_;
}

/* Encode into a zero-initialized buffer or replace a buffer from a previous
   successful call. The caller owns it and releases it with free(buf.data). */
static inline int mk_fpack_encode_with(const mk_fpack_spec *s, const mk_fpack_view *v, mk_fpack_buf *out,
                                       const mk_fpack_codec *c)
{
    mk_fpack_layout_ l;
    if (!out || !mk_fpack_coder_(c) || !mk_fpack_layout_of_(s, &l) || !mk_fpack_view_ok_(v, s->shape, l.width, 0)) {
#if defined(MK_MUTATE) && MK_MUTATE == 3643
        if (out) out->size = 0;
#endif
        return MK_FPACK_INVALID;
    }
    size_t nbytes = l.count*l.width;
    if (nbytes > SIZE_MAX-l.first ||
        l.blocks > (SIZE_MAX-l.first-nbytes)/(MK_FPACK_DESC_+MK_FPACK_SHA_)) return MK_FPACK_INVALID;
    size_t cap = l.first + nbytes + l.blocks*(MK_FPACK_DESC_+MK_FPACK_SHA_);
    unsigned char *p = (unsigned char *)malloc(cap);
    if (!p) return MK_FPACK_NOMEM;
    memset(p, 0, MK_FPACK_HEAD_);
    memcpy(p, "MKFP", 4);
    p[4] = 1; p[5] = (unsigned char)s->type; p[6] = (unsigned char)s->ndim;
    p[7] = (unsigned char)s->mode; p[8] = (unsigned char)mk_fpack_coder_(c);
    for (int a = 0; a < 3; ++a) mk_fpack_put_(p+16+8*a, s->shape[a], 8);
    uint64_t bound; memcpy(&bound, &s->bound, 8);
    mk_fpack_put_(p+40, bound, 8);
    size_t off = l.first;
    for (size_t b = 0; b < l.blocks; ++b) {
        mk_fpack_put_(p+MK_FPACK_HEAD_+8*b, off, 8);
        off += mk_fpack_write_block_(p+off, s, v, &l, b, c);
    }
    mk_fpack_put_(p+MK_FPACK_HEAD_+8*l.blocks, off, 8);
    mk_fpack_put_(p+48, off, 8);
    mk_lod_digest_(p, 56, p+56);
    if (off < cap) {
        unsigned char *smaller = (unsigned char *)realloc(p, off);
        if (smaller) p = smaller;
    }
    free(out->data);
    out->data = p;
    out->size = off;
    return MK_FPACK_OK;
}

static inline int mk_fpack_encode(const mk_fpack_spec *s, const mk_fpack_view *v, mk_fpack_buf *out)
{
    return mk_fpack_encode_with(s,v,out,NULL);
}

static inline int mk_fpack_head_(const unsigned char *p, size_t size, mk_fpack_spec *s, mk_fpack_layout_ *l,
                                 const mk_fpack_codec *c)
{
    if (!p || size < MK_FPACK_HEAD_ || memcmp(p, "MKFP", 4)) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 3637
    if (p[4] != 1) return 0;
#endif
#if !defined(MK_MUTATE) || MK_MUTATE != 3645
    if (!p[8] || p[8] != mk_fpack_coder_(c)) return 0;
#else
    (void)c;
#endif
    for (unsigned i = 9; i < 16; ++i) if (p[i]) return 0;
    if (mk_fpack_get_(p+48,8) != size) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 3638
    unsigned char digest[MK_FPACK_SHA_];
    mk_lod_digest_(p, 56, digest);
    if (memcmp(digest, p+56, sizeof digest)) return 0;
#endif
    s->type = p[5]; s->ndim = p[6]; s->mode = p[7];
    for (int a = 0; a < 3; ++a) {
        uint64_t n = mk_fpack_get_(p+16+8*a, 8);
        if (n != (size_t)n) return 0;
        s->shape[a] = (size_t)n;
    }
    uint64_t bound = mk_fpack_get_(p+40, 8);
    memcpy(&s->bound, &bound, 8);
    if (!mk_fpack_layout_of_(s, l) || l->first > size ||
        l->blocks > (size-l->first)/(MK_FPACK_DESC_+1+MK_FPACK_SHA_)) return 0;
    return mk_fpack_get_(p+MK_FPACK_HEAD_,8) == l->first &&
           mk_fpack_get_(p+l->first-8,8) == size;
}

/* Reads only the fixed header and the first and last directory offsets.
   Both outputs are optional. A damaged block is diagnosed when it is read. */
static inline int mk_fpack_info_with(const void *src, size_t size, mk_fpack_spec *spec, size_t *blocks,
                                     const mk_fpack_codec *c)
{
    mk_fpack_spec s;
    mk_fpack_layout_ l;
    if (!mk_fpack_head_((const unsigned char *)src,size,&s,&l,c)) return MK_FPACK_FORMAT;
    if (spec) *spec = s;
    if (blocks) *blocks = l.blocks;
    return MK_FPACK_OK;
}

static inline int mk_fpack_info(const void *src, size_t size, mk_fpack_spec *spec, size_t *blocks)
{
    return mk_fpack_info_with(src,size,spec,blocks,NULL);
}

static inline int mk_fpack_read_block_(const unsigned char *p, size_t size, const mk_fpack_spec *s,
                                       const mk_fpack_layout_ *l, size_t b, const size_t extent[3],
                                       uint64_t *bits, const mk_fpack_codec *c)
{
    const unsigned char *entry = p+MK_FPACK_HEAD_+8*b;
    uint64_t lo = mk_fpack_get_(entry,8), hi = mk_fpack_get_(entry+8,8);
    if (lo < l->first || hi > size || hi <= lo || hi-lo <= MK_FPACK_DESC_+MK_FPACK_SHA_) return 0;
    size_t n = extent[0]*extent[1]*extent[2];
    size_t packed = (size_t)(hi-lo)-MK_FPACK_DESC_-MK_FPACK_SHA_;
    if (packed > n*l->width) return 0;
    const unsigned char *block = p+(size_t)lo, *src = block+MK_FPACK_DESC_;
#if !defined(MK_MUTATE) || MK_MUTATE != 3639
    unsigned char digest[MK_FPACK_SHA_];
    mk_lod_digest_(block, MK_FPACK_DESC_+packed, digest);
    if (memcmp(digest, src+packed, sizeof digest)) return 0;
#endif
#if !defined(MK_MUTATE) || MK_MUTATE != 3640
    if (mk_fpack_get_(block,8) != b) return 0;
#endif
#if !defined(MK_MUTATE) || MK_MUTATE != 3646
    if (block[11]) return 0;
#endif
    unsigned method = block[8], w = block[9], coder = block[10];
    int e = (int)mk_fpack_get_(block+12,2)-1074;
    size_t raw = (size_t)mk_fpack_get_(block+14,2);
    if (method > 7 || !w || w > 8 || (coder && coder != p[8]) || raw < n*w || raw > 16*n) return 0;
    if (!method) {
        if (w != l->width || raw != n*w || e != 0) return 0;
    } else if (s->bound == 0 || e < (l->width == 4 ? -149 : -1074) || e > 1023) return 0;
    unsigned char expanded[16*MK_FPACK_N_];
    if (coder) {
        int ok = c ? c->expand(c->context,src,packed,expanded,raw) :
                     mk_fpack_expand_(coder,src,packed,expanded,raw);
        if (!ok) return 0;
        src = expanded;
    } else if (packed != raw) return 0;
    if (!method) {
        for (size_t i = 0; i < n; ++i) bits[i] = mk_fpack_word_(src, n, w, i);
        return 1;
    }
    int64_t q[MK_FPACK_N_];
    uint64_t marker = mk_fpack_marker_(w);
    size_t pos = n*w, i = 0;
    for (size_t z = 0; z < extent[2]; ++z)
        for (size_t y = 0; y < extent[1]; ++y)
            for (size_t x = 0; x < extent[0]; ++x, ++i) {
                uint64_t code = mk_fpack_word_(src,n,w,i);
                if (code == marker) {
                    if (raw-pos < l->width) return 0;
                    bits[i] = mk_fpack_get_(src+pos,l->width);
                    pos += l->width;
                    q[i] = 0;
                } else {
                    if (code > (UINT64_C(1)<<54)) return 0;
                    int64_t r = (int64_t)(code >> 1);
                    if (code & 1) r = -r-1;
                    q[i] = mk_fpack_predict_(q,i,extent,x,y,z,method)+r;
#if !defined(MK_MUTATE) || MK_MUTATE != 3649
                    if (q[i] < -MK_FPACK_QMAX_ || q[i] > MK_FPACK_QMAX_) return 0;
#endif
                    if (!mk_fpack_rebuild_(q[i],e,l->width,bits+i)) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3622
                    if (s->type == MK_FPACK_F32 && q[i]) bits[i] ^= UINT32_C(0x80000000);
#endif
                }
            }
    return pos == raw;
}

/* Decode a single numbered tile into a view whose (0,0,0) is the tile corner.
   The file may be a read-only mapping. No other block payload is touched. */
static inline int mk_fpack_block_with(const void *src, size_t size, size_t index, const mk_fpack_view *out,
                                      const mk_fpack_codec *c)
{
    const unsigned char *p = (const unsigned char *)src;
    mk_fpack_spec s;
    mk_fpack_layout_ l;
    if (!mk_fpack_head_(p,size,&s,&l,c)) return MK_FPACK_FORMAT;
    if (index >= l.blocks) return MK_FPACK_INVALID;
    size_t start[3], extent[3];
#if defined(MK_MUTATE) && MK_MUTATE == 3641
    index = 0;
#endif
    mk_fpack_tile_(&s, &l, index, start, extent);
    if (!mk_fpack_view_ok_(out, extent, l.width, 1)) return MK_FPACK_INVALID;
    uint64_t bits[MK_FPACK_N_];
    if (!mk_fpack_read_block_(p, size, &s, &l, index, extent, bits, c)) return MK_FPACK_FORMAT;
    size_t i = 0;
    for (size_t z = 0; z < extent[2]; ++z)
        for (size_t y = 0; y < extent[1]; ++y)
            for (size_t x = 0; x < extent[0]; ++x, ++i)
                mk_fpack_store_(mk_fpack_at_(out,x,y,z),l.width,bits[i]);
    return MK_FPACK_OK;
}

static inline int mk_fpack_block(const void *src, size_t size, size_t index, const mk_fpack_view *out)
{
    return mk_fpack_block_with(src,size,index,out,NULL);
}

/* Decode atomically, staging one native sample per logical value. Source bytes
   may overlap destination samples. A refused call leaves the output untouched. */
static inline int mk_fpack_decode_with(const void *src, size_t size, const mk_fpack_view *out, const mk_fpack_codec *c)
{
    const unsigned char *p = (const unsigned char *)src;
    mk_fpack_spec s;
    mk_fpack_layout_ l;
    if (!mk_fpack_head_(p,size,&s,&l,c)) return MK_FPACK_FORMAT;
    if (!mk_fpack_view_ok_(out, s.shape, l.width, 1)) return MK_FPACK_INVALID;
    unsigned char *tmp = (unsigned char *)malloc(l.count*l.width);
    if (!tmp) {
#if defined(MK_MUTATE) && MK_MUTATE == 3648
        *mk_fpack_at_(out,0,0,0) ^= 1;
#endif
        return MK_FPACK_NOMEM;
    }
    uint64_t bits[MK_FPACK_N_];
    for (size_t b = 0; b < l.blocks; ++b) {
        size_t start[3], extent[3];
        mk_fpack_tile_(&s, &l, b, start, extent);
        if (!mk_fpack_read_block_(p, size, &s, &l, b, extent, bits, c)) {
#if defined(MK_MUTATE) && MK_MUTATE == 3642
            if (b) *mk_fpack_at_(out,0,0,0) ^= 1;
#endif
            free(tmp);
            return MK_FPACK_FORMAT;
        }
        size_t i = 0;
        for (size_t z = 0; z < extent[2]; ++z)
            for (size_t y = 0; y < extent[1]; ++y) {
                size_t row = ((start[2]+z)*s.shape[1]+start[1]+y)*s.shape[0]+start[0];
                for (size_t x = 0; x < extent[0]; ++x, ++i) mk_fpack_store_(tmp+(row+x)*l.width,l.width,bits[i]);
            }
    }
    size_t pos = 0;
    for (size_t z = 0; z < s.shape[2]; ++z)
        for (size_t y = 0; y < s.shape[1]; ++y)
            for (size_t x = 0; x < s.shape[0]; ++x, pos += l.width)
                memcpy(mk_fpack_at_(out,x,y,z), tmp+pos, l.width);
    free(tmp);
    return MK_FPACK_OK;
}

static inline int mk_fpack_decode(const void *src, size_t size, const mk_fpack_view *out)
{
    return mk_fpack_decode_with(src,size,out,NULL);
}
#endif
