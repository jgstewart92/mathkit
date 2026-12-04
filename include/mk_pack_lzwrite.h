/* LZ4 block encoders. Every offset takes two bytes. Consequently at each
   match start a longest match supplies every possible shorter length at the
   same offset cost. The optimal parser minimizes the exact token, literals,
   offset and length-extension byte count over all legal sequences. */
#ifndef MK_PACK_LZWRITE_H
#define MK_PACK_LZWRITE_H

#include "mk_pack_common.h"
#include "mk_pack_match.h"
#include <limits.h>
#include <stdlib.h>
#include <string.h>

static inline uint32_t mk_pk_lzw_ext(uint32_t n)
{
    return (n + 240u) / 255u;
}

static inline uint8_t *mk_pk_lzw_extra(uint8_t *dst, uint32_t length)
{
    if (length >= 15) {
        length -= 15;
        while (length >= 255) { *dst++ = 255; length -= 255; }
        *dst++ = (uint8_t)length;
    }
    return dst;
}

/* A zero distance marks the final literals-only sequence. */
static inline size_t mk_pk_lzw_emit(uint8_t *dst, size_t cap, const uint8_t *src,
                                    uint32_t literals, uint32_t distance, uint32_t match)
{
    uint32_t ml = distance ? match - 4 : 0;
    size_t bytes = 1u + literals + mk_pk_lzw_ext(literals);
    if (distance) bytes += 2u + mk_pk_lzw_ext(ml);
    if (bytes > cap) return 0;
    uint8_t *p = dst;
    *p++ = (uint8_t)(((literals < 15 ? literals : 15) << 4) | (ml < 15 ? ml : 15));
    p = mk_pk_lzw_extra(p, literals);
    if (literals) memcpy(p, src, literals);
    p += literals;
    if (distance) {
        *p++ = (uint8_t)distance;
        *p++ = (uint8_t)(distance >> 8);
        mk_pk_lzw_extra(p, ml);
    }
    return bytes;
}

static inline uint32_t mk_pk_lzw_hash(const uint8_t *p)
{
    return (mk_pk_u32(p) * UINT32_C(2654435761)) >> 19;
}

static inline size_t mk_pk_lzw_greedy(const uint8_t *src, uint32_t n, uint8_t *dst, size_t cap)
{
    if (n < 13) return mk_pk_lzw_emit(dst, cap, src, n, 0, 0);
    uint32_t *table = (uint32_t *)calloc(8192, sizeof *table);
    if (!table) return 0;
    uint32_t anchor = 0, pos = 0;
    size_t written = 0;
    while (pos <= n - 12) {
        uint32_t hash = mk_pk_lzw_hash(src + pos);
        uint32_t entry = table[hash];
#if defined(MK_MUTATE) && MK_MUTATE == 3938
        entry = 0;
#endif
        table[hash] = pos + 1;
        if (!entry || pos - (entry - 1) > 65535 ||
            memcmp(src + pos, src + entry - 1, 4)) {
            uint32_t literals = pos - anchor;
            pos += literals < 64 ? 1u : literals < 256 ? 2u : 4u;
            continue;
        }
        const uint32_t prior = entry - 1;
        uint32_t match = 4, limit = n - 5 - pos;
        while (limit - match >= 8 && !memcmp(src + prior + match, src + pos + match, 8)) match += 8;
        while (match < limit && src[prior + match] == src[pos + match]) ++match;
        const size_t add = mk_pk_lzw_emit(dst + written, cap - written, src + anchor,
                                          pos - anchor, pos - prior, match);
        if (!add) { free(table); return 0; }
        written += add;
        const uint32_t end = pos + match;
        table[mk_pk_lzw_hash(src + end - 1)] = end;
        pos = end;
        anchor = pos;
    }
    free(table);
    const size_t tail = mk_pk_lzw_emit(dst + written, cap - written, src + anchor, n - anchor, 0, 0);
    return tail ? written + tail : 0;
}

static inline unsigned mk_pk_lzw_high(uint32_t mask)
{
#if defined(__GNUC__) || defined(__clang__)
    return (unsigned)(sizeof(unsigned long long) * CHAR_BIT - 1) - (unsigned)__builtin_clzll(mask);
#else
    unsigned i = 0;
    while (mask >>= 1) ++i;
    return i;
#endif
}

static inline unsigned mk_pk_lzw_low(uint32_t mask)
{
#if defined(__GNUC__) || defined(__clang__)
    return (unsigned)__builtin_ctzll(mask);
#else
    unsigned i = 0;
    while (!(mask & 1u)) { ++i; mask >>= 1; }
    return i;
#endif
}

typedef struct {
    uint32_t *lcp, *mask, *whole;
    uint32_t blocks;
} mk_pk_lzw_min;

/* A mask lists the suffix minima of this 32-entry block's prefix. Each
   prefix entry enters and leaves the monotone stack just once. */
static inline void mk_pk_lzw_ranges(mk_pk_lzw_min *r, uint32_t n)
{
    uint32_t mask = 0;
    for (uint32_t i = 0; i < n; ++i) {
        uint32_t base = i & ~31u;
        if (base == i) mask = 0;
        while (mask) {
            uint32_t bit = mk_pk_lzw_high(mask);
            if (r->lcp[base + bit] < r->lcp[i]) break;
            mask ^= UINT32_C(1) << bit;
        }
        mask |= UINT32_C(1) << (i - base);
        r->mask[i] = mask;
        if ((i & 31u) == 31u || i + 1 == n)
            r->whole[i >> 5] = r->lcp[base + mk_pk_lzw_low(mask)];
    }
    for (uint32_t stride = 1, row = 1; stride * 2 <= r->blocks; stride *= 2, ++row) {
        uint32_t *v = r->whole + row * r->blocks;
        const uint32_t *prev = v - r->blocks;
        for (uint32_t i = 0; i + 2 * stride <= r->blocks; ++i)
            v[i] = prev[i] < prev[i + stride] ? prev[i] : prev[i + stride];
    }
}

static inline uint32_t mk_pk_lzw_slice(const mk_pk_lzw_min *r, uint32_t a, uint32_t b)
{
    uint32_t mask = r->mask[b] & (UINT32_MAX << (a & 31u));
    return r->lcp[(b & ~31u) + mk_pk_lzw_low(mask)];
}

static inline uint32_t mk_pk_lzw_common(const mk_pk_lzw_min *r, uint32_t ra, uint32_t rb)
{
    uint32_t a = (ra < rb ? ra : rb) + 1, b = ra < rb ? rb : ra;
    if ((a >> 5) == (b >> 5)) return mk_pk_lzw_slice(r, a, b);
    uint32_t left = mk_pk_lzw_slice(r, a, a | 31u);
    uint32_t right = mk_pk_lzw_slice(r, b & ~31u, b);
    uint32_t best = left < right ? left : right;
    uint32_t full = (b >> 5) - (a >> 5) - 1;
    if (full) {
        unsigned power = mk_pk_lzw_high(full);
        const uint32_t *tab = r->whole + power * r->blocks;
        left = tab[(a >> 5) + 1];
        right = tab[(b >> 5) - (UINT32_C(1) << power)];
        if (left < best) best = left;
        if (right < best) best = right;
    }
    return best;
}

typedef struct {
    uint64_t *bits[4]; /* 64^4 exceeds the largest native block (4 MiB) */
    unsigned levels;
} mk_pk_lzw_set;

static inline void mk_pk_lzw_mark(mk_pk_lzw_set *set, uint32_t rank, int insert)
{
    for (unsigned i = 0; i < set->levels; ++i, rank >>= 6) {
        uint64_t *p = set->bits[i] + (rank >> 6), old = *p;
        uint64_t bit = UINT64_C(1) << (rank & 63u);
        *p = insert ? old | bit : old & ~bit;
        if (!!old == !!*p) break;
    }
}

static inline unsigned mk_pk_lzw_edge(uint64_t mask, int above)
{
    uint32_t low = (uint32_t)mask, high = (uint32_t)(mask >> 32);
    if (above) return low ? mk_pk_lzw_low(low) : 32u + mk_pk_lzw_low(high);
    return high ? 32u + mk_pk_lzw_high(high) : mk_pk_lzw_high(low);
}

static inline uint32_t mk_pk_lzw_neighbor(const mk_pk_lzw_set *set, uint32_t rank, int above)
{
    for (unsigned level = 0; level < set->levels; ++level) {
        unsigned bit = rank & 63u;
        uint64_t filter = above ? (UINT64_MAX << bit) << 1 : (UINT64_C(1) << bit) - 1;
        uint64_t mask = set->bits[level][rank >> 6] & filter;
        if (mask) {
            rank = (rank & ~63u) + mk_pk_lzw_edge(mask, above);
            while (level) {
                --level;
                rank = 64 * rank + mk_pk_lzw_edge(set->bits[level][rank], above);
            }
            return rank;
        }
        rank >>= 6;
    }
    return UINT32_MAX;
}

/* The nearest suffix above or below the current suffix in lexicographic
   order attains the longest match among the active 65,535 previous starts.
   Their common-prefix length is the minimum adjacent LCP between them. */
static inline int mk_pk_lzw_matches(const uint8_t *src, uint32_t n, uint32_t *length, uint16_t *offset)
{
    const uint32_t blocks = (n + 31) / 32;
    const size_t sparse = (size_t)blocks * (1 + mk_pk_lzw_high(blocks));
    const size_t count_size = n < 256 ? 256 : n;
    uint32_t *work = (uint32_t *)malloc((4 * (size_t)n + count_size + sparse) * sizeof *work);
    uint32_t words[4], levels = 0, total = 0;
    for (uint32_t k = n; k > 1; ) {
        k = (k + 63) / 64;
        words[levels++] = k;
        total += k;
    }
    uint64_t *bitmap = (uint64_t *)calloc(total, sizeof *bitmap);
    if (!work || !bitmap) { free(work); free(bitmap); return 0; }
    uint32_t *sa = work, *r0 = sa + n, *r1 = r0 + n, *shift = r1 + n, *count = shift + n;
    uint32_t *rank = mk_pk_match_suffix(src, n, sa, r0, r1, shift, count);
    mk_pk_lzw_min range = {shift, count, count + count_size, blocks};
    uint32_t common = 0;
    for (uint32_t i = 0; i < n; ++i) {
        uint32_t r = rank[i];
        if (!r) { range.lcp[0] = 0; common = 0; continue; }
        uint32_t a = sa[r - 1], limit = n - (a > i ? a : i);
        while (common < limit && src[i + common] == src[a + common]) ++common;
        range.lcp[r] = common;
        if (common) --common;
    }
    mk_pk_lzw_ranges(&range, n);
    mk_pk_lzw_set set = {{NULL, NULL, NULL, NULL}, levels};
    uint32_t word = 0;
    for (unsigned i = 0; i < levels; ++i) { set.bits[i] = bitmap + word; word += words[i]; }
    for (uint32_t i = 0; i <= n - 12; ++i) {
        uint32_t window = 65535;
#if defined(MK_MUTATE) && MK_MUTATE == 3986
        window = 65534;
#endif
        if (i > window) mk_pk_lzw_mark(&set, rank[i - window - 1], 0);
        uint32_t best = 0, dist = 0, limit = n - 5 - i;
        for (int above = 0; above <= 1 && best < limit; ++above) {
            uint32_t other = mk_pk_lzw_neighbor(&set, rank[i], above);
            if (other == UINT32_MAX) continue;
            uint32_t len = mk_pk_lzw_common(&range, rank[i], other);
            if (len > best) { best = len < limit ? len : limit; dist = i - sa[other]; }
        }
        length[i] = best;
        offset[i] = (uint16_t)dist;
        mk_pk_lzw_mark(&set, rank[i], 1);
    }
    free(work);
    free(bitmap);
    return 1;
}

/* For a run of x bytes the extension count is floor((x+C)/255), with
   C=240 for literals and C=236 for full match lengths. In a minimum over
   start i, subtract floor(i/255) from the start cost. At a fixed end j the
   only remaining distinction is a one-byte discount when i%255 exceeds
   (j+C)%255. Among equal adjusted costs the largest residue therefore wins
   for every j. The same ordering serves literal starts and match starts. */
static inline uint32_t mk_pk_lzw_priority(int32_t cost, uint32_t pos, uint32_t bias)
{
    int32_t key = cost + (int32_t)bias - (int32_t)(pos / 255);
    return ((uint32_t)key << 8) | (254u - pos % 255);
}

static inline void mk_pk_lzw_push(uint32_t *heap, uint32_t *count, const uint32_t *key, uint32_t q)
{
    uint32_t j = (*count)++;
    while (j) {
        uint32_t parent = (j - 1) / 2;
        if (key[heap[parent]] <= key[q]) break;
        heap[j] = heap[parent];
        j = parent;
    }
    heap[j] = q;
}

static inline void mk_pk_lzw_pop(uint32_t *heap, uint32_t *count, const uint32_t *key)
{
    uint32_t q = heap[--*count], j = 0;
    while (2 * j + 1 < *count) {
        uint32_t child = 2 * j + 1;
        if (child + 1 < *count && key[heap[child + 1]] < key[heap[child]]) ++child;
        if (key[q] <= key[heap[child]]) break;
        heap[j] = heap[child];
        j = child;
    }
    if (*count) heap[j] = q;
}

static inline size_t mk_pk_lzw_opt(const uint8_t *src, uint32_t n, uint8_t *dst, size_t cap)
{
    if (n < 13) return mk_pk_lzw_emit(dst, cap, src, n, 0, 0);
#if defined(MK_MUTATE) && MK_MUTATE == 3939
    return mk_pk_lzw_greedy(src, n, dst, cap);
#endif
    uint32_t *work = (uint32_t *)malloc(5 * (size_t)n * sizeof *work);
    uint16_t *offset = (uint16_t *)malloc(n * sizeof *offset);
    if (!work || !offset) { free(work); free(offset); return 0; }
    uint32_t *length = work, *key = length + n, *prev = key + n, *back = prev + n, *heap = back + n;
    if (!mk_pk_lzw_matches(src, n, length, offset)) { free(work); free(offset); return 0; }

    uint32_t anchor = 0, anchor_cost = 0, count = 0;
    uint32_t bias = n + n / 255 + 1, anchor_key = mk_pk_lzw_priority(0, 0, bias);
    for (uint32_t j = 0; j <= n - 5; ++j) {
        if (j >= 4 && j - 4 <= n - 12 && length[j - 4] >= 4)
            mk_pk_lzw_push(heap, &count, key, j - 4);
        while (count && heap[0] + length[heap[0]] < j) mk_pk_lzw_pop(heap, &count, key);
        if (count) {
            uint32_t q = heap[0];
            const uint32_t seq_cost = (key[q] >> 8) + q / 255 - bias;
            uint32_t cost = seq_cost + mk_pk_lzw_ext(j - q - 4);
            uint32_t order = mk_pk_lzw_priority((int32_t)cost - (int32_t)j, j, bias);
            back[j] = q;
            if (order < anchor_key) { anchor_key = order; anchor = j; anchor_cost = cost; }
        }
        if (j <= n - 12 && length[j] >= 4) {
            prev[j] = anchor;
            uint32_t lit = j - anchor, cost = anchor_cost + 3 + lit + mk_pk_lzw_ext(lit);
            key[j] = mk_pk_lzw_priority((int32_t)cost, j, bias);
        }
    }
    uint32_t tail = n - anchor;
    size_t size = (size_t)anchor_cost + 1 + tail + mk_pk_lzw_ext(tail);
    if (size > cap) { free(work); free(offset); return 0; }
    mk_pk_lzw_emit(dst + anchor_cost, size - anchor_cost, src + anchor, tail, 0, 0);
    size_t mark = anchor_cost;
    while (anchor) {
        uint32_t q = back[anchor], start = prev[q], lit = q - start, match = anchor - q;
        size_t bytes = 3u + lit + mk_pk_lzw_ext(lit) + mk_pk_lzw_ext(match - 4);
        mark -= bytes;
        mk_pk_lzw_emit(dst + mark, bytes, src + start, lit, offset[q], match);
        anchor = start;
    }
    free(work);
    free(offset);
    return size;
}

/* One independent, content-sized and checksummed frame. The decoded length
   of a native block cannot exceed 4 MiB; larger application chunks consist
   of consecutive independent native blocks. */
static inline size_t mk_pk_lz_write(const uint8_t *src, size_t n, uint8_t *dst, size_t cap, int optimal)
{
    if ((!src && n) || !dst || cap < 23 || n > ((size_t)16 << 20) ||
        (optimal != 0 && optimal != 1)) return 0;
    const size_t native = (size_t)4 << 20;
    const uint32_t maximum = (uint32_t)(n < native ? n : native);
    const size_t bound = maximum + maximum / 255u + 16u;
    uint8_t *tmp = maximum ? (uint8_t *)malloc(bound) : NULL;
    if (maximum && !tmp) return 0;
    mk_pk_put32(dst, UINT32_C(0x184d2204));
    dst[4] = 0x6c;
#if defined(MK_MUTATE) && MK_MUTATE == 3985
    dst[4] &= (uint8_t)~32u;
#endif
    dst[5] = maximum <= 65536u ? 0x40 : maximum <= 262144u ? 0x50 :
             maximum <= 1048576u ? 0x60 : 0x70;
    for (unsigned i = 0; i < 8; ++i) dst[6+i] = (uint8_t)((uint64_t)n >> (8 * i));
    dst[14] = (uint8_t)(mk_pk_xxh32(dst + 4, 10) >> 8);
    size_t at = 15;
    for (size_t pos = 0; pos < n; ) {
        uint32_t k = (uint32_t)(n - pos < native ? n - pos : native);
        size_t cn = optimal ? mk_pk_lzw_opt(src + pos, k, tmp, bound) :
                              mk_pk_lzw_greedy(src + pos, k, tmp, bound);
        if (!cn) { free(tmp); return 0; }
        const uint8_t *data = tmp;
        uint32_t word = (uint32_t)cn;
        int stored = cn >= k;
#if defined(MK_MUTATE) && MK_MUTATE == 3987
        stored = 0;
#endif
        if (stored) {
            data = src + pos; cn = k; word = UINT32_C(0x80000000) | k;
        }
        if (cap - at < 12 || cn > cap - at - 12) { free(tmp); return 0; }
        mk_pk_put32(dst + at, word);
        memcpy(dst + at + 4, data, cn);
        at += 4 + cn;
        pos += k;
    }
    free(tmp);
    mk_pk_put32(dst + at, 0);
    mk_pk_put32(dst + at + 4, mk_pk_xxh32(src, n));
    return at + 8;
}
#endif
