/* Locate standard frame boundaries without expanding their data. The same
   scanner supports mapped input and streams that cannot seek. */
#ifndef MK_PACK_WIRE_H
#define MK_PACK_WIRE_H
#include "mk_pack_zstd.h"
#include <stdio.h>

typedef struct {
    const uint8_t *memory;
    FILE *file;
    uint8_t *buffer;
    size_t at, limit, allocated;
    uint32_t next_magic;
    int carry, clean_eof;
} mk_pk_reader;

static inline int mk_pk_skip_magic(uint32_t m)
{
    return (m & UINT32_C(0xfffffff0)) == UINT32_C(0x184d2a50);
}
static inline int mk_pk_known_magic(uint32_t m)
{
    return mk_pk_skip_magic(m) || m == UINT32_C(0xfd2fb528) ||
           m == UINT32_C(0x184d2204) || m == UINT32_C(0x184c2102);
}
static inline const uint8_t *mk_pk_take(mk_pk_reader *r, size_t n)
{
    if (n > r->limit - r->at) return NULL;
    size_t start = r->at;
    if (r->memory) {
        r->at += n;
        return r->memory + start;
    }
    if (start + n > r->allocated) {
        size_t capacity = r->allocated ? r->allocated : 64;
        while (capacity < start+n) {
            if (capacity > r->limit / 2) { capacity = start+n; break; }
            capacity *= 2;
        }
        uint8_t *more = (uint8_t *)realloc(r->buffer, capacity);
        if (!more) return NULL;
        r->buffer = more;
        r->allocated = capacity;
    }
    size_t got = fread(r->buffer + start, 1, n, r->file);
    if (got != n) {
        r->clean_eof = !got && feof(r->file) && !ferror(r->file);
        return NULL;
    }
    r->at += n;
    return r->buffer + start;
}

/* Cursor is just after the magic. For ordinary frames the physical block
   boundaries come from the wire. An unknown original size is measured later
   by the format reader. A legacy frame can end at EOF or the next magic. */
static inline int mk_pk_extent(mk_pk_reader *r, uint32_t magic, size_t cap,
                               int *known, size_t *length)
{
    const uint8_t *p;
    uint64_t size = 0, window = 0;
    size_t maximum = 0;
    int checksum = 0, block_checksum = 0;
    *known = 0; *length = 0;
    if (magic == UINT32_C(0xfd2fb528)) {
        p = mk_pk_take(r,1);
        if (!p) return 0;
        unsigned flags = *p, single = (flags >> 5) & 1u, fc = flags >> 6, dc = flags & 3u;
        size_t extra = (1u - single) + (dc == 3 ? 4 : dc) + (fc ? 1u << fc : single);
        if (!mk_pk_take(r,extra) ||
            !mk_pk_z_header(r->memory ? r->memory : r->buffer,r->at,&window,&size,known,&checksum)) return 0;
        if (*known && size > cap) return 0;
        int last;
        do {
            p = mk_pk_take(r,3);
            if (!p) return 0;
            uint32_t h = mk_pk_u24(p), type = (h >> 1) & 3u, bytes = h >> 3;
            size_t limit = window < MK_PK_Z_BLOCK ? (size_t)window : MK_PK_Z_BLOCK;
            last = (int)(h & 1);
            if (type == 3 || bytes > limit || !mk_pk_take(r,type == 1 ? 1 : bytes)) return 0;
            size_t upper = type == 2 ? limit : bytes;
            maximum += upper > SIZE_MAX - maximum ? SIZE_MAX - maximum : upper;
        } while (!last);
    } else if (magic == UINT32_C(0x184d2204)) {
        p = mk_pk_take(r,2);
        if (!p) return 0;
        unsigned flags = p[0], id = p[1] >> 4;
        if ((flags & 0xc2u) != 0x40u || (p[1] & 0x8fu) || id < 4) return 0;
        *known = (flags & 8u) != 0;
        checksum = (flags & 4u) != 0;
        block_checksum = (flags & 16u) != 0;
        p = mk_pk_take(r,(*known ? 8u : 0u) + ((flags & 1u) ? 4u : 0u) + 1u);
        if (!p) return 0;
        if (*known) { size = mk_pk_u64(p); if (size > cap) return 0; }
        size_t limit = (size_t)1 << (8u + 2u * id);
        for (;;) {
            p = mk_pk_take(r,4);
            if (!p) return 0;
            uint32_t h = mk_pk_u32(p);
            if (!h) break;
            size_t bytes = h & UINT32_C(0x7fffffff);
            if (bytes > limit || !mk_pk_take(r,bytes + (block_checksum ? 4 : 0))) return 0;
            size_t upper = (h >> 31) ? bytes : limit;
            maximum += upper > SIZE_MAX - maximum ? SIZE_MAX - maximum : upper;
        }
    } else if (magic == UINT32_C(0x184c2102)) {
        for (;;) {
            if (r->memory && r->at == r->limit) return 1;
            if (!r->memory && r->limit-r->at < 4) {
                uint8_t next[4];
                size_t got = fread(next,1,4,r->file);
                if (!got) return feof(r->file) && !ferror(r->file);
                if (got != 4 || !mk_pk_known_magic(mk_pk_u32(next))) return 0;
                r->next_magic = mk_pk_u32(next); r->carry = 1;
                return 1;
            }
            p = mk_pk_take(r,4);
            if (!p) return r->clean_eof;
            uint32_t bytes = mk_pk_u32(p);
            if (!bytes) return 1;
            if (mk_pk_known_magic(bytes)) {
                r->at -= 4;
                r->next_magic = bytes;
                r->carry = 1;
                return 1;
            }
            if (!mk_pk_take(r,bytes)) return 0;
        }
    } else return 0;
    if (checksum && !mk_pk_take(r,4)) return 0;
    if (*known && size > maximum) return 0;
    *length = (size_t)size;
    return 1;
}
#endif
