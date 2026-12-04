/* A reversible byte shuffle for fixed-width elements. A partial final element
   is copied verbatim. The opt-in array stream marks a winning shuffle with an
   application record in a standard skippable frame (RFC 8878, section 3.1.2). */
#ifndef MK_PACK_FILTER_H
#define MK_PACK_FILTER_H
#include "mk_pack_common.h"
#include <string.h>
#include <stdlib.h>

enum { MK_PK_FILTER_HEADER = 20 };
#define MK_PK_FILTER_MAGIC UINT32_C(0x184d2a5e)
static inline void mk_pk_shuffle(const uint8_t *src, size_t n, unsigned w, uint8_t *dst, int inverse)
{
    size_t elements = n / w, end = elements * w;
    for (unsigned lane = 0; lane < w; ++lane) {
        for (size_t i = 0; i < elements; ++i) {
            size_t from = i * w + lane, to = (size_t)lane * elements + i;
            if (inverse) dst[from] = src[to];
            else dst[to] = src[from];
        }
    }
    if (n != end) memcpy(dst+end,src+end,n-end);
}
static inline int mk_pk_restore(uint8_t *data, size_t n, unsigned width, uint32_t hash)
{
    uint8_t *plain = (uint8_t *)malloc(n ? n : 1);
    if (!plain) return 0;
    mk_pk_shuffle(data,n,width,plain,1);
    int ok = mk_pk_xxh32(plain,n) == hash;
    if (ok && n) memcpy(data,plain,n);
    free(plain);
    return ok;
}
static inline void mk_pk_mark_filter(uint8_t *dst, unsigned width, uint32_t hash)
{
    mk_pk_put32(dst,MK_PK_FILTER_MAGIC);
    mk_pk_put32(dst+4,12);
    memcpy(dst+8,"MKPF",4);
    dst[12]=1; dst[13]=(uint8_t)width; dst[14]=0; dst[15]=0;
#if defined(MK_MUTATE) && MK_MUTATE == 3983
    dst[13] = 4;
#endif
    mk_pk_put32(dst+16,hash);
}
/* Zero for unrelated metadata, -1 for a malformed record of this version. */
static inline int mk_pk_filter_width(const uint8_t *s, size_t n)
{
    if (n < MK_PK_FILTER_HEADER || mk_pk_u32(s) != MK_PK_FILTER_MAGIC ||
        mk_pk_u32(s+4) != 12 || memcmp(s+8,"MKPF",4)) return 0;
    if (s[12] != 1 || (s[13] != 4 && s[13] != 8) || s[14] || s[15]) return -1;
    return s[13];
}
#endif
