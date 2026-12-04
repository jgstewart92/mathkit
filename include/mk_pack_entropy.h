/* mathkit: Zstandard entropy tables and bitstreams (RFC 8878, sections 3.1.1.3.1 and 4).
   Internal building blocks for mk_pack.h. */
#ifndef MK_PACK_ENTROPY_H
#define MK_PACK_ENTROPY_H
#include <stddef.h>
#include <stdint.h>
#include <string.h>

typedef struct { const uint8_t *data; size_t left; } mk_pk_bits;
typedef struct { uint8_t symbol, bits; uint16_t base; } mk_pk_fcell;
typedef struct { unsigned log; mk_pk_fcell cells[512]; } mk_pk_fse;
typedef struct { uint8_t symbol, bits; } mk_pk_hcell;
typedef struct { unsigned log; mk_pk_hcell cells[2048]; } mk_pk_huff;

/* The argument to floor(log2) is positive. */
static inline unsigned mk_pk_elog(uint32_t v)
{
    unsigned k = 0;
    while (v >>= 1) ++k;
    return k;
}

static inline int mk_pk_bits_init(mk_pk_bits *s, const uint8_t *data, size_t n)
{
    if (!n || n > SIZE_MAX / 8 || !data[n - 1]) return 0;
    s->left = (n - 1) * 8 + mk_pk_elog(data[n - 1]);
    s->data = data;
    return 1;
}

/* The next k bits, read from the high end, retain their little-endian field value.
   Caller has checked k <= 32 and k <= s->left. */
static inline uint32_t mk_pk_bits_peek(const mk_pk_bits *s, unsigned k)
{
    if (!k) return 0;
    size_t start = s->left - k;
    const uint8_t *p = s->data + start / 8;
    unsigned shift = (unsigned)(start % 8), span = shift + k;
    uint64_t u = p[0];
    if (span > 8) u |= (uint32_t)p[1] << 8;
    if (span > 16) u |= (uint32_t)p[2] << 16;
    if (span > 24) u |= (uint32_t)p[3] << 24;
    if (span > 32) u |= (uint64_t)p[4] << 32;
    return (uint32_t)(u >> shift) & (UINT32_MAX >> (32u - k));
}

static inline int mk_pk_bits_take(mk_pk_bits *s, unsigned k, uint32_t *out)
{
    if (k > 32 || k > s->left) return 0;
    *out = mk_pk_bits_peek(s, k);
    s->left -= k;
    return 1;
}

/* Forward, low bits first. Only the small FSE distribution header uses this order. */
static inline int mk_pk_fbits(const uint8_t *src, size_t n, size_t *pos, unsigned k, unsigned *out)
{
    size_t b = *pos / 8;
    unsigned shift = (unsigned)(*pos % 8), span = shift + k;
    if (k > 10 || b >= n || (span + 7) / 8 > n - b) return 0;
    uint32_t v = src[b];
    if (span > 8) v |= (uint32_t)src[b + 1] << 8;
    if (span > 16) v |= (uint32_t)src[b + 2] << 16;
    *out = (v >> shift) & ((1u << k) - 1);
    *pos += k;
    return 1;
}

static inline int mk_pk_fse_build(mk_pk_fse *t, const int16_t *norm, unsigned nsym, unsigned log)
{
    if (log < 5 || log > 9 || !nsym || nsym > 256) return 0;
    unsigned size = 1u << log, sum = 0, present = 0;
    for (unsigned i = 0; i < nsym; ++i) {
        if (norm[i] < -1) return 0;
        sum += norm[i] == -1 ? 1u : (unsigned)norm[i];
        present += norm[i] != 0;
    }
    if (sum != size || present < 2) return 0;
    unsigned high = size, pos = 0, next[256];
    unsigned step = size / 2 + size / 8 + 3;
#if defined(MK_MUTATE) && MK_MUTATE == 3940
    step -= 2;
#endif
    for (unsigned i = 0; i < nsym; ++i) {
        next[i] = norm[i] < 0 ? 1 : (unsigned)norm[i];
        if (norm[i] < 0) t->cells[--high].symbol = (uint8_t)i;
    }
    for (unsigned i = 0; i < nsym; ++i) {
        for (int j = 0; j < norm[i]; ++j) {
            t->cells[pos].symbol = (uint8_t)i;
            do { pos = (pos + step) & (size - 1); } while (pos >= high);
        }
    }
    for (unsigned i = 0; i < size; ++i) {
        mk_pk_fcell *c = &t->cells[i];
        unsigned j = next[c->symbol]++;
        unsigned bits = log - mk_pk_elog(j);
        c->bits = (uint8_t)bits;
        c->base = (uint16_t)((j << bits) - size);
    }
    t->log = log;
    return 1;
}

static inline void mk_pk_fse_rle(mk_pk_fse *t, unsigned symbol)
{
    t->log = 0;
    t->cells[0] = (mk_pk_fcell){(uint8_t)symbol, 0, 0};
}

static inline size_t mk_pk_fse_read(mk_pk_fse *t, const uint8_t *src, size_t n,
                                    unsigned maxsym, unsigned maxlog)
{
    if (!n || maxsym > 255) return 0;
    unsigned log = (src[0] & 15u) + 5u;
    if (log > maxlog || log > 9) return 0;
    int16_t norm[256] = {0};
    unsigned rem = 1u << log, sym = 0;
    size_t pos = 4;
    while (rem && sym <= maxsym) {
        unsigned maxval = rem + 1, width = mk_pk_elog(maxval);
        unsigned short_codes = (2u << width) - 1u - maxval;
        unsigned value;
        if (!mk_pk_fbits(src, n, &pos, width, &value)) return 0;
        if (value >= short_codes) {
            unsigned high;
            if (!mk_pk_fbits(src, n, &pos, 1, &high)) return 0;
            if (high) value += (1u << width) - short_codes;
        }
        int weight = (int)value - 1;
        norm[sym++] = (int16_t)weight;
        if (weight) {
            rem -= weight < 0 ? 1u : (unsigned)weight;
        } else {
            unsigned zeros;
            do {
                if (!mk_pk_fbits(src, n, &pos, 2, &zeros) || zeros > maxsym + 1 - sym) return 0;
                sym += zeros;
            } while (zeros == 3);
        }
    }
    if (rem || !mk_pk_fse_build(t, norm, sym, log)) return 0;
    return (pos + 7) / 8;
}

static inline int mk_pk_fse_step(const mk_pk_fse *t, mk_pk_bits *s, unsigned *state)
{
    const mk_pk_fcell c = t->cells[*state];
    uint32_t bits;
    if (!mk_pk_bits_take(s, c.bits, &bits)) return 0;
    *state = c.base + bits;
    return 1;
}

/* Two interleaved FSE states end when the current transition would read past the start.
   The symbol still held in the other state is then the last explicit weight. */
static inline unsigned mk_pk_hweights(const uint8_t *src, size_t n, uint8_t weights[256])
{
    mk_pk_fse f;
    size_t head = mk_pk_fse_read(&f, src, n, 255, 6);
    mk_pk_bits s;
    uint32_t a, b;
    if (!head || !mk_pk_bits_init(&s, src + head, n - head) ||
        !mk_pk_bits_take(&s, f.log, &a) || !mk_pk_bits_take(&s, f.log, &b)) return 0;
    unsigned state[2] = {a, b}, turn = 0, count = 0;
    for (;;) {
        if (count >= 255) return 0;
        weights[count++] = f.cells[state[turn]].symbol;
        if (!mk_pk_fse_step(&f, &s, &state[turn])) {
            if (count >= 255) return 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3944)
            weights[count++] = f.cells[state[turn ^ 1]].symbol;
#endif
            return count;
        }
        turn ^= 1;
    }
}

/* Parse and expand one new tree. The inferred last weight fills the Kraft sum to a power of two. */
static inline size_t mk_pk_huff_read(mk_pk_huff *t, const uint8_t *src, size_t n)
{
    if (!n) return 0;
    unsigned count;
    uint8_t weights[256];
    size_t bytes;
    if (src[0] >= 128) {
        count = (unsigned)src[0] - 127;
        bytes = (count + 1) / 2;
        if (bytes >= n) return 0;
        for (unsigned i = 0; i < count; ++i)
            weights[i] = (uint8_t)((src[1 + i / 2] >> (i % 2 ? 0 : 4)) & 15);
    } else {
        bytes = src[0];
        if (bytes >= n || !(count = mk_pk_hweights(src + 1, bytes, weights))) return 0;
    }
    unsigned rank[12] = {0}, start[12] = {0}, sum = 0;
    for (unsigned i = 0; i < count; ++i) {
        unsigned w = weights[i];
        if (w > 11) return 0;
        ++rank[w];
        if (w) sum += 1u << (w - 1);
    }
    if (!sum || sum >= 2048) return 0;
    unsigned log = mk_pk_elog(sum) + 1;
    unsigned last = (1u << log) - sum;
    if (last & (last - 1)) return 0;
    unsigned wlast = mk_pk_elog(last) + 1;
    weights[count++] = (uint8_t)wlast;
    ++rank[wlast];
    if (rank[1] < 2 || (rank[1] & 1u)) return 0;
    for (unsigned w = 2; w <= log; ++w)
        start[w] = start[w - 1] + (rank[w - 1] << (w - 2));
    for (unsigned i = 0; i < count; ++i) {
        unsigned w = weights[i];
        if (!w) continue;
        unsigned j = start[w], end = j + (1u << (w - 1));
        start[w] = end;
        mk_pk_hcell c = {(uint8_t)i, (uint8_t)(log + 1 - w)};
#if defined(MK_MUTATE) && MK_MUTATE == 3941
        c.symbol ^= 1u;
#endif
        while (j < end) t->cells[j++] = c;
    }
    t->log = log;
    return bytes + 1;
}

static inline int mk_pk_huff_stream(const mk_pk_huff *t, const uint8_t *src, size_t cn,
                                     uint8_t *dst, size_t n)
{
    mk_pk_bits s;
    if (!mk_pk_bits_init(&s, src, cn)) return 0;
    for (size_t i = 0; i < n; ++i) {
        unsigned k = t->log;
        if (s.left < k) k = (unsigned)s.left;
        unsigned code = mk_pk_bits_peek(&s, k) << (t->log - k);
        mk_pk_hcell c = t->cells[code];
        if (c.bits > k) return 0;
        s.left -= c.bits;
        if (dst) dst[i] = c.symbol;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3942
    return 1;
#else
    return s.left == 0;
#endif
}

static inline int mk_pk_huff_literals(const mk_pk_huff *t, const uint8_t *src, size_t cn,
                                      uint8_t *dst, size_t n, unsigned streams)
{
    if (!t->log || t->log > 11) return 0;
    if (streams == 1) return mk_pk_huff_stream(t, src, cn, dst, n);
    if (streams != 4 || cn < 6) return 0;
    size_t segment = n / 4 + (n % 4 != 0);
#if defined(MK_MUTATE) && MK_MUTATE == 3943
    segment = n / 4;
#endif
    if (segment > n / 3) return 0;
    size_t pos = 6;
    for (unsigned i = 0; i < 4; ++i) {
        size_t z = i < 3 ? (unsigned)src[2 * i] + ((unsigned)src[2 * i + 1] << 8) : cn - pos;
        size_t output = i < 3 ? segment : n - 3 * segment;
        if (z > cn - pos || !mk_pk_huff_stream(t, src + pos, z, dst, output)) return 0;
        pos += z;
        if (dst) dst += output;
    }
    return 1;
}

#endif
