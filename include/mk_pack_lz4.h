/* LZ4 sequences, standard frames and legacy frames. Collet, LZ4 Block Format,
   “Compressed block format” and “End of block conditions”; LZ4 Frame Format
   1.6.5, “Frame Descriptor”, “Data Blocks” and “Legacy frame”. */
#ifndef MK_PACK_LZ4_H
#define MK_PACK_LZ4_H

#include "mk_pack_common.h"
#include <stddef.h>
#include <stdint.h>
#include <string.h>

static inline int mk_pk_lz_length(const uint8_t *src, size_t n, size_t *pos,
                                  size_t nibble, size_t *length)
{
    size_t len = nibble;
#if defined(MK_MUTATE) && MK_MUTATE == 3931
    if (len == 16) {
#else
    if (len == 15) {
#endif
        unsigned byte;
        do {
            if (*pos == n) return 0;
            byte = src[(*pos)++];
            if (len > SIZE_MAX - byte) return 0;
            len += byte;
        } while (byte == 255);
    }
    *length = len;
    return 1;
}

/* For overlapping matches, grow the initialized prefix by at most its own
   length. Each memcpy consequently has disjoint source and destination. */
static inline void mk_pk_lz_copy(uint8_t *dst, size_t at, size_t offset, size_t length)
{
    if (offset == 1) {
        memset(dst + at, dst[at - 1], length);
        return;
    }
    size_t copied = offset < length ? offset : length;
    memcpy(dst + at, dst + (at - offset), copied);
    while (copied < length) {
        size_t count = length - copied;
        if (count > copied) count = copied;
        memcpy(dst + at + copied, dst + at, count);
        copied += count;
    }
}

/* start is the beginning of this block in dst. history is the earliest
   allowed match source in that buffer; limit is the exclusive output end. */
static inline int mk_pk_lz_block_using(const uint8_t *src, size_t n, uint8_t *dst,
                                       size_t start, size_t history, size_t limit, size_t *end,
                                       const uint8_t *dict, size_t dict_n)
{
    size_t pos = 0, out = start, last_match = 0;
    int matched = 0;
    while (pos < n) {
        unsigned token = src[pos++];
        size_t literals;
        if (!mk_pk_lz_length(src, n, &pos, token >> 4, &literals) ||
            literals > n - pos || literals > limit - out) return 0;
        if (dst && literals) memcpy(dst + out, src + pos, literals);
        pos += literals;
        out += literals;
        if (pos == n) {
            unsigned min_tail = 12;
#if defined(MK_MUTATE) && MK_MUTATE == 3935
            min_tail = 13;
#endif
            if (matched && (literals < 5 || out - last_match < min_tail)) return 0;
            *end = out;
            return 1;
        }
        if (n - pos < 2) return 0;
        const unsigned offset = mk_pk_u16(src + pos);
        pos += 2;
        const size_t available = out - history;
        size_t prefix = offset > available ? offset - available : 0;
        if (!offset || prefix > dict_n) return 0;
        size_t extra;
        if (!mk_pk_lz_length(src, n, &pos, token & 15u, &extra) ||
            limit - out < 4 || extra > limit - out - 4) return 0;
        const size_t length = extra + 4;
#if defined(MK_MUTATE) && MK_MUTATE == 3930
        if (dst && !prefix) memset(dst + out, dst[out - offset], length);
        else
#endif
        if (dst) {
            size_t take = prefix < length ? prefix : length;
            if (take) memcpy(dst + out, dict + (dict_n - prefix), take);
#if defined(MK_MUTATE) && MK_MUTATE == 3945
            if (take && take < length) return 0;
#endif
            if (take < length) mk_pk_lz_copy(dst, out + take, offset, length - take);
        }
        last_match = out;
        matched = 1;
        out += length;
    }
    return 0; /* missing the final literals-only sequence */
}

static inline int mk_pk_lz_block(const uint8_t *src, size_t n, uint8_t *dst,
                                 size_t start, size_t history, size_t limit, size_t *end)
{
    return mk_pk_lz_block_using(src, n, dst, start, history, limit, end, NULL, 0);
}

static inline int mk_pk_lz_legacy(const uint8_t *src, size_t n, uint8_t *dst,
                                  size_t cap, size_t *used, size_t *made)
{
    const size_t block_size = (size_t)8 << 20;
    size_t pos = 4, out = 0, previous = block_size;
    while (pos < n) {
        if (n - pos < 4) return 0;
        const uint32_t bytes = mk_pk_u32(src + pos);
        if (bytes == 0) {
#if defined(MK_MUTATE) && MK_MUTATE == 3937
            return 0;
#endif
            pos += 4;
            break;
        } /* Linux kernel extension */
        if (bytes == UINT32_C(0x184c2102) || bytes == UINT32_C(0x184d2204) ||
            (bytes & UINT32_C(0xfffffff0)) == UINT32_C(0x184d2a50)) break;
        pos += 4;
        if (previous != block_size || bytes > n - pos) return 0;
        const size_t room = cap - out;
        const size_t limit = out + (room < block_size ? room : block_size);
        const size_t start = out;
        if (!mk_pk_lz_block(src + pos, bytes, dst, start, start, limit, &out)) return 0;
        previous = out - start;
        pos += bytes;
    }
    *used = pos;
    *made = out;
    return 1;
}

/* Read one frame. A NULL destination counts bytes with the same capacity
   limit. Block and header checksums cover input bytes. Verification of the
   content checksum also needs a destination with the reconstructed bytes. */
static inline int mk_pk_lz_read_using(const uint8_t *src, size_t n, uint8_t *dst,
                                      size_t cap, size_t *used, size_t *made,
                                      const uint8_t *dict, size_t dict_n, uint32_t id, int check_id)
{
    if (!src || !used || !made || n < 4) return 0;
    const uint32_t magic = mk_pk_u32(src);
    if (magic == UINT32_C(0x184c2102)) return mk_pk_lz_legacy(src, n, dst, cap, used, made);
    if (magic != UINT32_C(0x184d2204) || n < 7) return 0;
    const unsigned flags = src[4], descriptor = src[5], block_id = descriptor >> 4;
    if ((flags & 0xc2u) != 0x40u || (descriptor & 0x8fu) || block_id < 4) return 0;
    size_t block_max = (size_t)1 << (8 + 2 * block_id);
#if defined(MK_MUTATE) && MK_MUTATE == 3936
    block_max = (size_t)1 << 16;
#endif
    size_t pos = 6, out = 0;
    uint64_t declared = 0;
    if (flags & 8u) {
        if (n - pos < 8) return 0;
        declared = mk_pk_u64(src + pos);
        if (declared > cap) return 0;
        pos += 8;
    }
    if (flags & 1u) {
        if (n - pos < 4) return 0;
        uint32_t expected = mk_pk_u32(src + pos);
#if defined(MK_MUTATE) && MK_MUTATE == 3946
        expected = 0;
#endif
        if (check_id && expected && (!dict_n || expected != id)) return 0;
        pos += 4;
    }
    size_t descriptor_size = pos - 4;
#if defined(MK_MUTATE) && MK_MUTATE == 3933
    descriptor_size = 2;
#endif
    if (pos == n || src[pos] != (uint8_t)(mk_pk_xxh32(src + 4, descriptor_size) >> 8)) return 0;
    ++pos;
    for (;;) {
        if (n - pos < 4) return 0;
        const uint32_t header = mk_pk_u32(src + pos);
        pos += 4;
        if (!header) break;
        const size_t bytes = header & UINT32_C(0x7fffffff);
        if (bytes > block_max || bytes > n - pos) return 0;
        const uint8_t *payload = src + pos;
        pos += bytes;
        if (flags & 16u) {
            if (n - pos < 4 || mk_pk_u32(src + pos) != mk_pk_xxh32(payload, bytes)) return 0;
            pos += 4;
        }
        if (header >> 31) {
            if (bytes > cap - out) return 0;
            if (dst && bytes) memcpy(dst + out, payload, bytes);
            out += bytes;
        } else {
            size_t room = cap - out;
            if (room > block_max) room = block_max;
            size_t history = flags & 32u ? out : 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3932
            history = out;
#endif
            if (!mk_pk_lz_block_using(payload, bytes, dst, out, history, out + room, &out, dict, dict_n)) return 0;
        }
    }
    if ((flags & 8u) && out != declared) return 0;
    if (flags & 4u) {
        if (n - pos < 4) return 0;
        if (dst) {
            uint32_t checksum = mk_pk_xxh32(dst, out);
#if defined(MK_MUTATE) && MK_MUTATE == 3934
            checksum = mk_pk_xxh32(src, pos);
#endif
            if (mk_pk_u32(src + pos) != checksum) return 0;
        }
        pos += 4;
    }
    *used = pos;
    *made = out;
    return 1;
}

static inline int mk_pk_lz_read(const uint8_t *src, size_t n, uint8_t *dst,
                                size_t cap, size_t *used, size_t *made)
{
    return mk_pk_lz_read_using(src, n, dst, cap, used, made, NULL, 0, 0, 0);
}
#endif
