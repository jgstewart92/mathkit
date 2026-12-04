/* Streaming SHA-256 used by the LOD pack (NIST FIPS 180-4, 2015, sections 4-6): its calls, kept, on mk_sha.h. */
#ifndef MK_LOD_SHA256_H
#define MK_LOD_SHA256_H
#include <stdint.h>
#include <string.h>
#include "mk_sha.h"

typedef mk_sha256_ctx mk_lod_sha256_;

static inline uint32_t mk_lod_rotr_(uint32_t x, unsigned shift)
{
    return (x >> shift) | (x << (32 - shift));
}

static inline void mk_lod_sha_block_(mk_lod_sha256_ *s, const unsigned char *b)
{
    mk_sha256_block_(s, b);
}

static inline mk_lod_sha256_ mk_lod_sha_init_(void)
{
    mk_lod_sha256_ s;
    mk_sha256_init(&s);
    return s;
}

static inline void mk_lod_sha_update_(mk_lod_sha256_ *s, const void *buf, size_t n)
{
    mk_sha256_update(s, buf, n);
}

static inline void mk_lod_sha_finish_(mk_lod_sha256_ *s, unsigned char digest[32])
{
    mk_sha256_final(s, digest);
}

static inline void mk_lod_digest_(const void *p, size_t n, unsigned char digest[32])
{
    mk_sha256(p, n, digest);
}
#endif
