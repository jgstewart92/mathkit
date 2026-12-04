/* Lossless LZ4 and Zstandard frames. The byte-count interface returns zero on
   failure and for a successful empty decode. mk_unpack_frame distinguishes the
   two and reports where the next independent frame begins. The input and output
   of the memory calls may overlap. A failure leaves the caller's output intact. */
#ifndef MK_PACK_H
#define MK_PACK_H
#include "mk_pack_lz4.h"
#include "mk_pack_zstd.h"
#include "mk_pack_write.h"
#include "mk_pack_dict.h"
#include "mk_pack_wire.h"
#include <stdlib.h>
#include <string.h>

static inline int mk_pk_skip_record(const uint8_t *s, size_t n, size_t *used, size_t *made)
{
    if (n < 8 || mk_pk_u32(s+4) > n-8) return 0;
    *used = 8 + (size_t)mk_pk_u32(s+4);
    *made = 0;
    return 1;
}

static inline int mk_pk_frame(const uint8_t *s, size_t n, uint8_t *d, size_t cap,
                              size_t *used, size_t *made)
{
    if (!s || n < 4) return 0;
    uint32_t magic = mk_pk_u32(s);
    int width = mk_pk_filter_width(s,n);
    if (width) {
        if (width < 0 || n < MK_PK_FILTER_HEADER+4 ||
            mk_pk_u32(s+MK_PK_FILTER_HEADER) != UINT32_C(0xfd2fb528)) return 0;
        size_t u, m;
        if (!mk_pk_z_read(s+MK_PK_FILTER_HEADER,n-MK_PK_FILTER_HEADER,d,cap,&u,&m)) return 0;
        if (d && !mk_pk_restore(d,m,(unsigned)width,mk_pk_u32(s+16))) return 0;
        *used = MK_PK_FILTER_HEADER+u; *made = m;
        return 1;
    }
    if (mk_pk_skip_magic(magic)) return mk_pk_skip_record(s,n,used,made);
    if (magic == UINT32_C(0xfd2fb528)) return mk_pk_z_read(s, n, d, cap, used, made);
    return mk_pk_lz_read(s, n, d, cap, used, made);
}

/* Find the portion of input and output belonging to one frame. Its final
   read verifies the actual contents before committing anything to the caller. */
static inline int mk_pk_measure(const uint8_t *s,size_t n,size_t cap,size_t *used,size_t *made)
{
    if (!s || n < 4) return 0;
    int width = mk_pk_filter_width(s,n);
    if (width < 0) return 0;
    size_t prefix = width ? MK_PK_FILTER_HEADER : 0;
    if (n-prefix < 4) return 0;
    uint32_t magic = mk_pk_u32(s+prefix);
    if (width && magic != UINT32_C(0xfd2fb528)) return 0;
    if (mk_pk_skip_magic(magic)) return mk_pk_frame(s,n,NULL,cap,used,made);
    mk_pk_reader reader = {0};
    reader.memory = s+prefix; reader.at = 4; reader.limit = n-prefix;
    int known;
    size_t size;
    if (!mk_pk_extent(&reader,magic,cap,&known,&size)) return 0;
    if (!known) return mk_pk_frame(s,reader.at+prefix,NULL,cap,used,made);
    *used = prefix+reader.at; *made = size;
    return 1;
}

/* Locate the independent frame containing an original byte offset. Frames
   carrying a size can be skipped using only their headers. Decoding the
   returned frame with mk_unpack_frame verifies its payload and checksum. */
static inline int mk_pack_locate(const void *src, size_t n, size_t target,
                                 size_t *wire_offset, size_t *original_offset)
{
    if (!src || !wire_offset || !original_offset || wire_offset == original_offset) return 0;
    const uint8_t *s = (const uint8_t *)src;
    size_t pos=0, base=0;
    while (pos<n) {
        size_t used, made;
        if (!mk_pk_measure(s+pos,n-pos,SIZE_MAX-base,&used,&made)) return 0;
        if (target-base < made) {
            *wire_offset=pos; *original_offset=base;
            return 1;
        }
        base+=made; pos+=used;
    }
    return 0;
}

/* Return 1 for one verified frame. Store both sizes even for an empty frame.
   The two result pointers must be distinct and disjoint from the buffers. */
static inline int mk_unpack_frame(const void *src, size_t n, void *dst, size_t cap,
                                  size_t *consumed, size_t *written)
{
    size_t used, made, u, m;
    if (!consumed || !written || consumed == written ||
        !mk_pk_measure((const uint8_t *)src, n, cap, &used, &made) || (!dst && made)) return 0;
    uint8_t *tmp = (uint8_t *)malloc(made ? made : 1);
    if (!tmp) return 0;
    int ok = mk_pk_frame((const uint8_t *)src, used, tmp, made, &u, &m) && u == used && m == made;
#if defined(MK_MUTATE) && MK_MUTATE == 3989
    if (!made) ok = 0;
#endif
    if (ok) {
        if (dst && made) memcpy(dst, tmp, made);
#if defined(MK_MUTATE) && MK_MUTATE == 3982
        *consumed = n;
#else
        *consumed = used;
#endif
        *written = made;
    }
    free(tmp);
    return ok;
}

/* Read one frame with the standard tools' interpretation of every skippable
   payload. This also handles another application's use of the array marker. */
static inline int mk_unpack_standard_frame(const void *src, size_t n, void *dst, size_t cap,
                                           size_t *consumed, size_t *written)
{
    const uint8_t *s = (const uint8_t *)src;
    if (!s || n < 4 || !consumed || !written || consumed == written) return 0;
    if (mk_pk_skip_magic(mk_pk_u32(s))) return mk_pk_skip_record(s,n,consumed,written);
    return mk_unpack_frame(src,n,dst,cap,consumed,written);
}

/* Validate every frame, including its optional checksum. Scratch space is at
   most one restored frame in addition to the decoder's tables. */
static inline size_t mk_unpack_size(const void *src, size_t n)
{
    const uint8_t *s = (const uint8_t *)src;
    size_t pos = 0, total = 0;
    while (pos < n) {
        size_t used, made, u, m;
        if (!s || !mk_pk_measure(s+pos,n-pos,SIZE_MAX-total,&used,&made) ||
            !mk_pk_frame(s+pos,used,NULL,SIZE_MAX-total,&u,&m) || u != used || m != made) return 0;
        uint32_t magic = mk_pk_u32(s + pos);
        if (mk_pk_filter_width(s+pos,used) > 0 ||
            ((magic == UINT32_C(0xfd2fb528) || magic == UINT32_C(0x184d2204)) && (s[pos+4] & 4u))) {
            uint8_t *tmp = (uint8_t *)malloc(made ? made : 1);
            if (!tmp) return 0;
            int ok = mk_pk_frame(s + pos, used, tmp, made, &u, &m) && u == used && m == made;
            free(tmp);
            if (!ok) return 0;
        }
        total += made;
        pos += used;
    }
    return total;
}

typedef struct { size_t src, size, dst, length; } mk_pk_span;

static inline size_t mk_unpack(const void *src, size_t n, void *dst, size_t cap)
{
    if (!src || !n) return 0;
    const uint8_t *s = (const uint8_t *)src;
    size_t pos = 0, total = 0, count = 0, slots = 0;
    mk_pk_span *spans = NULL;
    while (pos < n) {
        size_t used, made;
        if (!mk_pk_measure(s + pos, n - pos, cap - total, &used, &made)) goto fail;
        if (mk_pk_filter_width(s+pos,used) > 0 || !mk_pk_skip_magic(mk_pk_u32(s + pos))) {
            if (count == slots) {
                if (slots > SIZE_MAX / 2 / sizeof(*spans)) goto fail;
                slots = slots ? 2 * slots : 8;
                mk_pk_span *more = (mk_pk_span *)realloc(spans, slots * sizeof(*spans));
                if (!more) goto fail;
                spans = more;
            }
            spans[count++] = (mk_pk_span){pos, used, total, made};
        }
        pos += used;
        total += made;
    }
    if (total && !dst) goto fail;
    uint8_t *tmp = (uint8_t *)malloc(total ? total : 1);
    if (!tmp) goto fail;
    int ok = 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(count > 1) reduction(&:ok)
#endif
    for (size_t i = 0; i < count; ++i) {
        size_t used, made;
        const mk_pk_span f = spans[i];
#if defined(MK_MUTATE) && MK_MUTATE == 3984
        if (i == 1) { ok = 0; continue; }
#endif
        if (!mk_pk_frame(s + f.src, f.size, tmp + f.dst, f.length, &used, &made) ||
            used != f.size || made != f.length) ok = 0;
    }
    if (ok && total) memcpy(dst, tmp, total);
    free(tmp);
    free(spans);
    return ok ? total : 0;
fail:
#if defined(MK_MUTATE) && MK_MUTATE == 3981
    if (dst && cap) ((uint8_t *)dst)[0] = 0;
#endif
    free(spans);
    return 0;
}
/* The stream calls commit verified frames in order. A later failure can leave
   previously written frames in dst. The caller owns and closes both FILEs. */
static inline int mk_pack_stream(FILE *src, FILE *dst, mk_pack_level level,
                                 unsigned width, size_t block, int filter)
{
    size_t bound = mk_pack_bound_blocks(block,level,block);
    if (!src || !dst || src == dst || !bound || (width && width != 4 && width != 8) ||
        (filter != 0 && filter != 1)) return 0;
    uint8_t *raw = (uint8_t *)malloc(block);
    uint8_t *wire = (uint8_t *)malloc(bound);
    int ok = 0, wrote = 0;
    if (!raw || !wire) goto done;
    for (;;) {
        size_t n = fread(raw,1,block,src);
        if (ferror(src)) goto done;
        if (n || !wrote) {
            size_t z = mk_pk_pack_blocks(raw,n,wire,bound,level,width,block,filter);
            if (!z || fwrite(wire,1,z,dst) != z) goto done;
            wrote = 1;
        }
        if (n < block) break;
    }
    ok = fflush(dst) == 0;
done:
    free(wire); free(raw);
    return ok;
}

static inline int mk_pk_discard(FILE *src, uint32_t bytes)
{
    uint8_t chunk[8192];
    while (bytes) {
        size_t n = bytes < sizeof(chunk) ? bytes : sizeof(chunk);
        if (fread(chunk,1,n,src) != n) return 0;
        bytes -= (uint32_t)n;
    }
    return 1;
}

/* Per-frame limits are supplied by the caller. The input may be a pipe.
   Unrelated skippable metadata is discarded using fixed-size storage. */
static inline int mk_unpack_stream(FILE *src, FILE *dst, size_t stored_limit, size_t original_limit)
{
    if (!src || !dst || src == dst || stored_limit < 4) return 0;
    mk_pk_reader r = {0};
    r.file = src; r.limit = stored_limit;
    r.buffer = (uint8_t *)malloc(4);
    if (!r.buffer) return 0;
    r.allocated = 4;
    int ok = 0, saw = 0, width = 0;
    uint32_t hash = 0;
    for (;;) {
        uint8_t tag[4];
        if (r.carry) {
            mk_pk_put32(tag,r.next_magic);
            r.carry = 0;
        } else {
            size_t got = fread(tag,1,4,src);
            if (!got && feof(src) && !ferror(src)) { ok = saw && !width && fflush(dst)==0; break; }
            if (got != 4) break;
        }
        uint32_t magic = mk_pk_u32(tag);
        if (width && magic != UINT32_C(0xfd2fb528)) break;
        if (mk_pk_skip_magic(magic)) {
            uint8_t record[MK_PK_FILTER_HEADER];
            memcpy(record,tag,4);
            if (fread(record+4,1,4,src) != 4) break;
            uint32_t len = mk_pk_u32(record+4);
            if (magic == MK_PK_FILTER_MAGIC && len == 12) {
                if (fread(record+8,1,12,src) != 12) break;
                width = mk_pk_filter_width(record,sizeof(record));
                if (width < 0) break;
                hash = mk_pk_u32(record+16);
            } else if (!mk_pk_discard(src,len)) break;
            saw = 1;
            continue;
        }
        if (width && stored_limit < MK_PK_FILTER_HEADER+4) break;
        r.limit = stored_limit - (width ? MK_PK_FILTER_HEADER : 0);
        memcpy(r.buffer,tag,4);
        r.at = 4; r.clean_eof = 0;
        int known;
        size_t need, u, made;
        if (!mk_pk_extent(&r,magic,original_limit,&known,&need)) break;
        if (!known && (!mk_pk_frame(r.buffer,r.at,NULL,original_limit,&u,&need) || u != r.at)) break;
#if defined(MK_MUTATE) && MK_MUTATE == 3988
        if (need == original_limit) break;
#endif
        uint8_t *raw = (uint8_t *)malloc(need ? need : 1);
        if (!raw) break;
        int good = mk_pk_frame(r.buffer,r.at,raw,need,&u,&made) && u == r.at && made == need;
        if (good && width) good = mk_pk_restore(raw,need,(unsigned)width,hash);
        if (good && need) good = fwrite(raw,1,need,dst) == need;
        free(raw);
        if (!good) break;
        width = 0; saw = 1;
    }
    free(r.buffer);
    return ok;
}
/* A caller that needs a whole-file commit supplies an empty, seekable,
   read/write staging file on storage large enough for the result. A codec
   or source error leaves dst untouched. A failure writing dst may be partial. */
static inline int mk_pk_empty_stage(FILE *src, FILE *dst, FILE *stage)
{
    return src && dst && stage && src!=dst && src!=stage && dst!=stage &&
           fseek(stage,0,SEEK_END)==0 && ftell(stage)==0;
}
static inline int mk_pk_commit_stream(FILE *stage, FILE *dst)
{
    if (fseek(stage,0,SEEK_SET)) return 0;
    uint8_t block[8192];
    for (;;) {
        size_t n=fread(block,1,sizeof block,stage);
        if (ferror(stage) || (n && fwrite(block,1,n,dst)!=n)) return 0;
        if (n<sizeof block) return feof(stage) && fflush(dst)==0;
    }
}
static inline int mk_pack_stream_staged(FILE *src, FILE *dst, FILE *stage,
                                        mk_pack_level level, unsigned width, size_t block, int filter)
{
    return mk_pk_empty_stage(src,dst,stage) && mk_pack_stream(src,stage,level,width,block,filter) &&
           mk_pk_commit_stream(stage,dst);
}
static inline int mk_unpack_stream_staged(FILE *src, FILE *dst, FILE *stage,
                                          size_t stored_limit, size_t original_limit)
{
    return mk_pk_empty_stage(src,dst,stage) && mk_unpack_stream(src,stage,stored_limit,original_limit) &&
           mk_pk_commit_stream(stage,dst);
}
#endif
