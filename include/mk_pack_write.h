/* Writers produce concatenated standard frames. Each starts with a new history. */
#ifndef MK_PACK_WRITE_H
#define MK_PACK_WRITE_H
#include "mk_pack_filter.h"
#include "mk_pack_lzwrite.h"
#include "mk_pack_zwrite.h"
#include <stdlib.h>
#include <string.h>

typedef enum {
    MK_PACK_FAST=1, MK_PACK_FAST_OPTIMAL=2, MK_PACK_BALANCED=3, MK_PACK_ARCHIVE=4
} mk_pack_level;

static inline size_t mk_pack_bound_blocks(size_t n, mk_pack_level level, size_t block)
{
    if (level < MK_PACK_FAST || level > MK_PACK_ARCHIVE || !block || block > (16u << 20)) return 0;
    size_t frames = n ? 1 + (n - 1) / block : 1;
    size_t inner = (n / 65536u) * 4u;
    if (n > SIZE_MAX - inner || frames > (SIZE_MAX - n - inner) / 36u) return 0;
    return n + inner + frames * 36u;
}

/* Pass an explicit maximum original frame size for random access. Width
   records the caller's type (0, 4 or 8); ordinary frames preserve byte order. */
static inline size_t mk_pk_pack_blocks(const void *src, size_t n, void *dst, size_t cap,
                                    mk_pack_level level, unsigned width, size_t block, int filter)
{
    if ((!src && n) || !dst || !cap || (width && width != 4 && width != 8)) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3980
    if (level == MK_PACK_BALANCED) level = MK_PACK_FAST;
#endif
    size_t bound = mk_pack_bound_blocks(n, level, block);
    if (!bound) return 0;
    uint8_t empty = 0;
    const uint8_t *s = src ? (const uint8_t *)src : &empty;
    uint8_t *tmp = (uint8_t *)malloc(bound);
    if (!tmp) return 0;
    size_t at = 0, put = 0;
    do {
        size_t take = n - at < block ? n - at : block;
        size_t z;
        if (level <= MK_PACK_FAST_OPTIMAL)
            z = mk_pk_lz_write(s + at, take, tmp + put, bound - put, level == MK_PACK_FAST_OPTIMAL);
        else
            z = mk_pk_z_write(s + at, take, tmp + put, bound - put, level == MK_PACK_ARCHIVE);
        if (!z || z > bound - put) { free(tmp); return 0; }
        if (filter && level == MK_PACK_ARCHIVE && width && take >= 2u * width && z > MK_PK_FILTER_HEADER) {
            uint8_t *ordered = (uint8_t *)malloc(take);
            size_t candidate_bound = mk_pack_bound_blocks(take, level, block);
            uint8_t *candidate = (uint8_t *)malloc(candidate_bound);
            if (!ordered || !candidate) { free(candidate); free(ordered); free(tmp); return 0; }
            mk_pk_shuffle(s+at,take,width,ordered,0);
            size_t smaller = mk_pk_z_write(ordered,take,candidate,candidate_bound,1);
            free(ordered);
            if (!smaller) { free(candidate); free(tmp); return 0; }
            if (smaller < z - MK_PK_FILTER_HEADER) {
                mk_pk_mark_filter(tmp+put,width,mk_pk_xxh32(s+at,take));
                memcpy(tmp+put+MK_PK_FILTER_HEADER,candidate,smaller);
                z = smaller + MK_PK_FILTER_HEADER;
            }
            free(candidate);
        }
        if (z > cap - put) { free(tmp); return 0; }
        at += take;
        put += z;
    } while (at < n);
    memcpy(dst, tmp, put);
    free(tmp);
    return put;
}
static inline size_t mk_pack_blocks(const void *src, size_t n, void *dst, size_t cap,
                                    mk_pack_level level, unsigned width, size_t block)
{
    return mk_pk_pack_blocks(src,n,dst,cap,level,width,block,0);
}
/* Opt in to array metadata. Stock zstd emits the shuffled bytes of a filtered
   frame. mk_unpack restores and checks the caller's original array. */
static inline size_t mk_pack_array_blocks(const void *src, size_t n, void *dst, size_t cap,
                                          mk_pack_level level, unsigned width, size_t block)
{
    return mk_pk_pack_blocks(src,n,dst,cap,level,width,block,1);
}
/* Independent frame length for the in-memory convenience calls. */
#define MK_PACK_BLOCK_BYTES ((size_t)4 << 20)
static inline size_t mk_pack_bound(size_t n, mk_pack_level level)
{
    return mk_pack_bound_blocks(n,level,MK_PACK_BLOCK_BYTES);
}
static inline size_t mk_pack(const void *src, size_t n, void *dst, size_t cap,
                             mk_pack_level level, unsigned width)
{
    return mk_pack_blocks(src,n,dst,cap,level,width,MK_PACK_BLOCK_BYTES);
}
static inline size_t mk_pack_array(const void *src, size_t n, void *dst, size_t cap,
                                   mk_pack_level level, unsigned width)
{
    return mk_pack_array_blocks(src,n,dst,cap,level,width,MK_PACK_BLOCK_BYTES);
}
#endif
