/* mathkit: decode one Zstandard frame (RFC 8878, sections 3 through 5).
   The three sequence tables, literal tree and recent offsets persist across block boundaries.
   The internal reader may write a prefix on failure; mk_unpack stages the frame before publishing it. */
#ifndef MK_PACK_ZSTD_H
#define MK_PACK_ZSTD_H

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "mk_pack_common.h"
#include "mk_pack_entropy.h"

#define MK_PK_Z_BLOCK 131072u

enum { MK_PK_Z_LL, MK_PK_Z_OF, MK_PK_Z_ML };

static const uint32_t mk_pk_z_ll_base[36] = {
    0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,18,20,22,24,28,32,40,48,64,
    128,256,512,1024,2048,4096,8192,16384,32768,65536
};
static const uint8_t mk_pk_z_ll_bits[36] = {
    0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,2,2,3,3,4,6,7,8,9,10,11,12,13,14,15,16
};
static const uint32_t mk_pk_z_ml_base[53] = {
    3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,
    35,37,39,41,43,47,51,59,67,83,99,131,259,515,1027,2051,4099,8195,16387,32771,65539
};
static const uint8_t mk_pk_z_ml_bits[53] = {
    0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
    1,1,1,1,2,2,3,3,4,4,5,7,8,9,10,11,12,13,14,15,16
};
static const int16_t mk_pk_z_ll_dist[36] = {
    4,3,2,2,2,2,2,2,2,2,2,2,2,1,1,1,2,2,2,2,2,2,2,2,2,3,2,1,1,1,1,1,-1,-1,-1,-1
};
static const int16_t mk_pk_z_of_dist[29] = {
    1,1,1,1,1,1,2,2,2,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,-1,-1,-1,-1,-1
};
static const int16_t mk_pk_z_ml_dist[53] = {
    1,4,3,2,2,2,2,2,2,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,
    1,1,1,1,1,1,1,1,1,1,1,1,1,1,-1,-1,-1,-1,-1,-1,-1
};

typedef struct {
    mk_pk_fse seq[3];
    mk_pk_huff huff;
    uint32_t recent[3];
    unsigned previous, predefined;
    uint8_t *literal_buffer;
    size_t literal_capacity;
    const uint8_t *dictionary;
    size_t dictionary_size;
} mk_pk_z_state;

typedef struct {
    const uint8_t *p;
    size_t size;
    unsigned rle;
} mk_pk_z_lits;

static inline uint64_t mk_pk_z_le(const uint8_t *p, unsigned n)
{
    uint64_t v = 0;
    for (unsigned i = 0; i < n; ++i) v |= (uint64_t)p[i] << (8u * i);
    return v;
}

/* Return the offset of the first block. A dictionary ID names bytes supplied out of band. */
static inline size_t mk_pk_z_header_id(const uint8_t *src, size_t n, uint64_t *window,
                                       uint64_t *size, int *has_size, int *checksum, uint32_t *id)
{
    if (!src || n < 5 || mk_pk_u32(src) != UINT32_C(0xfd2fb528)) return 0;
    unsigned flags = src[4], single = (flags >> 5) & 1u;
    unsigned f = flags >> 6, fbytes = f ? 1u << f : single;
    static const unsigned dictionary_bytes[4] = {0,1,2,4};
    unsigned dbytes = dictionary_bytes[flags & 3u];
    size_t pos = 5;
#if !defined(MK_MUTATE) || MK_MUTATE != 3951
    if (flags & 8u) return 0;
#endif
    if (n - pos < (1u - single) + dbytes + fbytes) return 0;
    if (!single) {
        unsigned wd = src[pos++];
        uint64_t base = UINT64_C(1) << (10u + (wd >> 3));
        *window = base + (base >> 3) * (wd & 7u);
    }
    *id = (uint32_t)mk_pk_z_le(src + pos, dbytes);
    pos += dbytes;
    *size = mk_pk_z_le(src + pos, fbytes) + (fbytes == 2 ? 256u : 0u);
#if defined(MK_MUTATE) && MK_MUTATE == 3950
    if (fbytes == 2) --*size;
#endif
    if (single) *window = *size;
    *has_size = fbytes != 0;
    *checksum = (flags & 4u) != 0;
    return pos + fbytes;
}

static inline size_t mk_pk_z_header(const uint8_t *src, size_t n, uint64_t *window,
                                    uint64_t *size, int *has_size, int *checksum)
{
    uint32_t id = 0;
    size_t k = mk_pk_z_header_id(src, n, window, size, has_size, checksum, &id);
    return id ? 0 : k;
}

static inline int mk_pk_z_lithdr(mk_pk_z_state *s, const uint8_t *p, size_t n, size_t limit,
                                 int materialize, mk_pk_z_lits *lit, size_t *consumed)
{
    if (!n) return 0;
    unsigned type = p[0] & 3u, fmt = (p[0] >> 2) & 3u, header;
    size_t bytes;
    lit->rle = type == 1;
    if (type < 2) {
        header = (fmt & 1u) ? 2u + (fmt >> 1) : 1u;
        if (n < header) return 0;
        lit->size = (size_t)(mk_pk_z_le(p, header) >> (header == 1 ? 3 : 4));
        bytes = lit->rle ? 1 : lit->size;
    } else {
        header = fmt < 2 ? 3u : fmt + 2u;
        if (n < header) return 0;
        unsigned field = 10u + (header - 3u) * 4u;
        uint64_t sizes = mk_pk_z_le(p, header) >> 4;
        lit->size = (size_t)(sizes & ((1u << field) - 1u));
        bytes = (size_t)(sizes >> field);
    }
    if (bytes > n - header || lit->size > limit) return 0;
    *consumed = header + bytes;
    const uint8_t *data = p + header;
    if (type < 2) {
        lit->p = data;
        return 1;
    }
    if (type == 2) {
        size_t h = mk_pk_huff_read(&s->huff, data, bytes);
        if (!h || h > bytes) return 0;
        data += h;
        bytes -= h;
    } else if (!s->huff.log) {
        return 0;
    }
    if (materialize && lit->size > s->literal_capacity) {
        uint8_t *buffer = (uint8_t *)realloc(s->literal_buffer, lit->size);
        if (!buffer) return 0;
        s->literal_buffer = buffer;
        s->literal_capacity = lit->size;
    }
    lit->p = s->literal_buffer;
    return mk_pk_huff_literals(&s->huff, data, bytes, materialize ? s->literal_buffer : NULL,
                               lit->size, fmt == 0 ? 1u : 4u);
}

static inline void mk_pk_z_copy_lits(uint8_t *dst, const mk_pk_z_lits *lit, size_t from, size_t n)
{
    if (!n) return;
    if (lit->rle) memset(dst, lit->p[0], n);
    else memcpy(dst, lit->p + from, n);
}

/* A match can extend through bytes the same match has just produced. Each doubling is disjoint. */
static inline void mk_pk_z_copy_match(uint8_t *base, size_t pos, size_t distance, size_t n)
{
    uint8_t *dst = base + pos;
    const uint8_t *from = base + (pos - distance);
    if (n <= distance) {
        memcpy(dst, from, n);
    } else if (distance == 1) {
        memset(dst, *from, n);
    } else {
        memcpy(dst, from, distance);
        size_t filled = distance;
        while (filled < n) {
            size_t part = n - filled < filled ? n - filled : filled;
            memcpy(dst + filled, dst, part);
            filled += part;
        }
    }
}

static inline uint32_t mk_pk_z_distance(uint32_t recent[3], uint32_t code, size_t literals)
{
    unsigned move = 2;
    uint32_t distance;
    if (code > 3) {
        distance = code - 3;
    } else {
        unsigned i = code - 1u + (literals == 0);
#if defined(MK_MUTATE) && MK_MUTATE == 3955
        if (i == 3) distance = recent[0];
#else
        if (i == 3) distance = recent[0] - 1u;
#endif
        else { distance = recent[i]; move = i; }
    }
    if (move == 2) recent[2] = recent[1];
    if (move >= 1) recent[1] = recent[0];
    recent[0] = distance;
    return distance;
}

/* The RFC orders the three modes and initial states as LL, OF, ML. */
static inline int mk_pk_z_table(mk_pk_z_state *s, unsigned k, unsigned mode,
                                const uint8_t *p, size_t n, size_t *used)
{
    static const unsigned max_symbol[3] = {35,31,52};
    static const unsigned default_count[3] = {36,29,53};
    static const int16_t *const distribution[3] = {mk_pk_z_ll_dist, mk_pk_z_of_dist, mk_pk_z_ml_dist};
    unsigned mask = 1u << k;
    *used = 0;
    if (mode == 3) return s->previous != 0;
    if (mode == 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3954
        if (k == MK_PK_Z_LL) return 0;
#endif
        if (!(s->predefined & mask) &&
            !mk_pk_fse_build(&s->seq[k], distribution[k], default_count[k], k == MK_PK_Z_OF ? 5u : 6u)) return 0;
        s->predefined |= mask;
        return 1;
    }
    s->predefined &= ~mask;
    if (mode == 1) {
        if (!n || p[0] > max_symbol[k]) return 0;
        mk_pk_fse_rle(&s->seq[k], p[0]);
        *used = 1;
        return 1;
    }
    *used = mk_pk_fse_read(&s->seq[k], p, n, max_symbol[k], k == MK_PK_Z_OF ? 8u : 9u);
    return *used && *used <= n;
}

/* pos counts output in the whole frame; limit bounds output from this one block. */
static inline int mk_pk_z_compressed(mk_pk_z_state *s, const uint8_t *p, size_t n,
                                     uint8_t *dst, size_t *pos, size_t limit, uint64_t window)
{
    mk_pk_z_lits lit;
    size_t off, start = *pos;
    if (!mk_pk_z_lithdr(s, p, n, limit, dst != NULL, &lit, &off) || off >= n) return 0;
    size_t count = p[off++];
    if (!count) {
        if (off != n) return 0;
        if (dst) mk_pk_z_copy_lits(dst + start, &lit, 0, lit.size);
        *pos += lit.size;
        return 1;
    }
    if (count == 255) {
        if (n - off < 2) return 0;
        count = 0x7f00u + mk_pk_u16(p + off);
        off += 2;
    } else if (count >= 128) {
        if (off == n) return 0;
        count = ((count - 128) << 8) + p[off++];
    }
    if (!count || count > (limit - lit.size) / 3u || off == n) return 0;
    unsigned modes = p[off++];
    if (modes & 3u) return 0;
    for (unsigned k = 0; k < 3; ++k) {
        size_t take;
        if (!mk_pk_z_table(s, k, (modes >> (6u - 2u * k)) & 3u, p + off, n - off, &take)) return 0;
        off += take;
    }
    s->previous = 1;
    mk_pk_bits bits;
    if (!mk_pk_bits_init(&bits, p + off, n - off)) return 0;
    unsigned state[3];
    for (unsigned k = 0; k < 3; ++k) {
        uint32_t value;
        if (!mk_pk_bits_take(&bits, s->seq[k].log, &value)) return 0;
        state[k] = value;
    }
    size_t output = start, literals = 0, match_room = limit - lit.size;
    for (size_t i = 0; i < count; ++i) {
        unsigned lc = s->seq[MK_PK_Z_LL].cells[state[MK_PK_Z_LL]].symbol;
        unsigned oc = s->seq[MK_PK_Z_OF].cells[state[MK_PK_Z_OF]].symbol;
        unsigned mc = s->seq[MK_PK_Z_ML].cells[state[MK_PK_Z_ML]].symbol;
        uint32_t oe, me, le;
        if (!mk_pk_bits_take(&bits, oc, &oe) || !mk_pk_bits_take(&bits, mk_pk_z_ml_bits[mc], &me) ||
            !mk_pk_bits_take(&bits, mk_pk_z_ll_bits[lc], &le)) return 0;
        size_t ll = mk_pk_z_ll_base[lc] + le, ml = mk_pk_z_ml_base[mc] + me;
        if (ll > lit.size - literals || ml > match_room) return 0;
        uint32_t distance = mk_pk_z_distance(s->recent, (UINT32_C(1) << oc) + oe, ll);
        size_t at = output + ll;
        size_t prefix = distance > at ? distance - at : 0;
        if (!distance || prefix > s->dictionary_size ||
            (prefix ? at > window : distance > window)) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3948
        if (distance > window) return 0;
#endif
        if (dst) {
            mk_pk_z_copy_lits(dst + output, &lit, literals, ll);
            size_t take = prefix < ml ? prefix : ml;
            if (take) memcpy(dst + at, s->dictionary + (s->dictionary_size - prefix), take);
            if (take < ml) mk_pk_z_copy_match(dst, at + take, distance, ml - take);
        }
        output += ll + ml;
        literals += ll;
        match_room -= ml;
        if (i + 1 < count &&
            (!mk_pk_fse_step(&s->seq[MK_PK_Z_LL], &bits, &state[MK_PK_Z_LL]) ||
             !mk_pk_fse_step(&s->seq[MK_PK_Z_ML], &bits, &state[MK_PK_Z_ML]) ||
             !mk_pk_fse_step(&s->seq[MK_PK_Z_OF], &bits, &state[MK_PK_Z_OF]))) return 0;
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 3957
    if (bits.left) return 0;
#endif
    if (dst) mk_pk_z_copy_lits(dst + output, &lit, literals, lit.size - literals);
    *pos = output + (lit.size - literals);
    return 1;
}

/* RFC 8878 section 5. A trained dictionary carries the first literal tree,
   the offset/match-length/literal-length distributions, and three offsets. */
static inline int mk_pk_z_dictionary(mk_pk_z_state *s, const uint8_t *dict, size_t n,
                                     uint32_t expected, int raw)
{
    s->dictionary = dict;
    s->dictionary_size = n;
    if (!n) return !expected;
    if (!dict || n < 8) return 0;
    if (raw || mk_pk_u32(dict) != UINT32_C(0xec30a437)) return !expected;
    uint32_t id = mk_pk_u32(dict + 4);
    if (!id || (expected && id != expected)) return 0;
    size_t pos = 8, take = mk_pk_huff_read(&s->huff, dict + pos, n - pos);
    if (!take) return 0;
    pos += take;
    const unsigned order[3] = {MK_PK_Z_OF, MK_PK_Z_ML, MK_PK_Z_LL};
    for (unsigned j = 0; j < 3; ++j) {
        if (!mk_pk_z_table(s, order[j], 2, dict + pos, n - pos, &take)) return 0;
        pos += take;
    }
    if (n - pos < 12) return 0;
    for (unsigned j = 0; j < 3; ++j) {
        uint32_t offset = mk_pk_u32(dict + pos + 4*j);
        if (!offset || offset >= n) return 0;
        s->recent[j] = offset;
    }
    pos += 12;
    s->previous = 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3947
    s->previous = 0;
#endif
    s->dictionary = dict + pos;
    s->dictionary_size = n - pos;
    return 1;
}

static inline int mk_pk_z_read_using(const uint8_t *src, size_t n, uint8_t *dst, size_t cap,
                                     size_t *used, size_t *made, const uint8_t *dict, size_t dict_n,
                                     int raw)
{
    uint64_t window = 0, size;
    int has_size, checksum;
    uint32_t id;
    size_t off = mk_pk_z_header_id(src, n, &window, &size, &has_size, &checksum, &id);
    if (!off || !used || !made || (has_size && size > cap)) return 0;
    size_t block_limit = window < MK_PK_Z_BLOCK ? (size_t)window : MK_PK_Z_BLOCK;
    if (has_size) cap = (size_t)size;
    mk_pk_z_state s;
    s.recent[0] = 1; s.recent[1] = 4; s.recent[2] = 8;
    s.previous = 0; s.predefined = 0; s.huff.log = 0;
    s.literal_buffer = NULL; s.literal_capacity = 0;
    if (!mk_pk_z_dictionary(&s, dict, dict_n, id, raw)) return 0;
    size_t pos = 0;
    unsigned last;
    do {
        if (n - off < 3) goto bad;
        uint32_t header = mk_pk_u24(src + off);
        unsigned type = (header >> 1) & 3u;
        last = header & 1u;
        off += 3;
        size_t bytes = header >> 3, stored = type == 1 ? 1u : bytes;
        if (type == 3 || stored > n - off) goto bad;
#if !defined(MK_MUTATE) || MK_MUTATE != 3956
        if (bytes > block_limit) goto bad;
#endif
        if (type == 2) {
            size_t limit = cap - pos < block_limit ? cap - pos : block_limit;
            if (!mk_pk_z_compressed(&s, src + off, bytes, dst, &pos, limit, window)) goto bad;
        } else {
#if defined(MK_MUTATE) && MK_MUTATE == 3958
            s.previous = 0;
#endif
            if (bytes > cap - pos) goto bad;
            if (dst && bytes) {
                if (type == 0) memcpy(dst + pos, src + off, bytes);
                else memset(dst + pos, src[off], bytes);
            }
            pos += bytes;
        }
        off += stored;
    } while (!last);
#if defined(MK_MUTATE) && MK_MUTATE == 3959
    if (!pos) goto bad;
#endif
    if (has_size && pos != size) goto bad;
    if (checksum) {
        if (n - off < 4) goto bad;
#if !defined(MK_MUTATE) || MK_MUTATE != 3953
        if (dst && (uint32_t)mk_pk_xxh64(dst, pos) != mk_pk_u32(src + off)) goto bad;
#endif
        off += 4;
    }
    free(s.literal_buffer);
#if defined(MK_MUTATE) && MK_MUTATE == 3952
    off = n;
#endif
    *used = off; *made = pos;
    return 1;
bad:
    free(s.literal_buffer);
    return 0;
}

static inline int mk_pk_z_read(const uint8_t *src, size_t n, uint8_t *dst, size_t cap,
                               size_t *used, size_t *made)
{
    return mk_pk_z_read_using(src, n, dst, cap, used, made, NULL, 0, 0);
}
#endif
