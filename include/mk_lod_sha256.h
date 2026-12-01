/* Streaming SHA-256 used by the LOD pack. NIST FIPS 180-4 (2015), sections 4–6.
   K and the initial state are the 32 fractional bits of cube and square roots of primes. */
#ifndef MK_LOD_SHA256_H
#define MK_LOD_SHA256_H
#include <stdint.h>
#include <string.h>

typedef struct {
    uint32_t h[8];
    uint64_t bytes;
    unsigned char block[64];
} mk_lod_sha256_;

static inline uint32_t mk_lod_rotr_(uint32_t x, unsigned shift)
{
    return (x >> shift) | (x << (32 - shift));
}

static inline void mk_lod_sha_block_(mk_lod_sha256_ *s, const unsigned char *b)
{
    static const uint32_t k[64] = {
        0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
        0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
        0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
        0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
        0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
        0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
        0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
        0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2
    };
    uint32_t w[64];
    for (int i = 0; i < 16; ++i) {
        const unsigned char *p = b + 4*i;
        w[i] = (uint32_t)p[0]<<24 | (uint32_t)p[1]<<16 | (uint32_t)p[2]<<8 | p[3];
    }
    for (int i = 16; i < 64; ++i) {
        uint32_t x = w[i-15], y = w[i-2];
        uint32_t sig0 = mk_lod_rotr_(x,7) ^ mk_lod_rotr_(x,18) ^ (x>>3);
        uint32_t sig1 = mk_lod_rotr_(y,17) ^ mk_lod_rotr_(y,19) ^ (y>>10);
        w[i] = sig1 + w[i-7] + sig0 + w[i-16];
    }
    uint32_t a=s->h[0], b0=s->h[1], c=s->h[2], d=s->h[3];
    uint32_t e=s->h[4], f=s->h[5], g=s->h[6], h=s->h[7];
    for (int i = 0; i < 64; ++i) {
        uint32_t sum1 = mk_lod_rotr_(e,6) ^ mk_lod_rotr_(e,11) ^ mk_lod_rotr_(e,25);
        uint32_t t1 = h + sum1 + ((e & f) ^ (~e & g)) + k[i] + w[i];
        uint32_t sum0 = mk_lod_rotr_(a,2) ^ mk_lod_rotr_(a,13) ^ mk_lod_rotr_(a,22);
        uint32_t t2 = sum0 + ((a & b0) ^ (a & c) ^ (b0 & c));
        h=g; g=f; f=e; e=d+t1; d=c; c=b0; b0=a; a=t1+t2;
    }
    s->h[0]+=a; s->h[1]+=b0; s->h[2]+=c; s->h[3]+=d;
    s->h[4]+=e; s->h[5]+=f; s->h[6]+=g; s->h[7]+=h;
}

static inline mk_lod_sha256_ mk_lod_sha_init_(void)
{
    return (mk_lod_sha256_){.h={0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,
                                 0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19}};
}

static inline void mk_lod_sha_update_(mk_lod_sha256_ *s, const void *buf, size_t n)
{
    const unsigned char *p = buf;
    size_t used = s->bytes % 64;
    s->bytes += n;
    if (used && n) {
        size_t take = 64-used < n ? 64-used : n;
        memcpy(s->block+used, p, take);
        if (take+used == 64) mk_lod_sha_block_(s,s->block);
        n -= take;
        p += take;
    }
    while (n >= 64) {
        mk_lod_sha_block_(s,p);
        p += 64;
        n -= 64;
    }
    if (n) memcpy(s->block,p,n);
}

static inline void mk_lod_sha_finish_(mk_lod_sha256_ *s, unsigned char digest[32])
{
    size_t used = s->bytes % 64;
    s->block[used++] = 0x80;
    if (used > 56) {
        memset(s->block+used,0,64-used);
        mk_lod_sha_block_(s,s->block);
        used = 0;
    }
    memset(s->block+used,0,56-used);
    uint64_t bits = s->bytes << 3;
    for (int i=0; i<8; ++i) s->block[63-i] = (unsigned char)(bits >> (8*i));
    mk_lod_sha_block_(s,s->block);
    for (int i=0; i<32; ++i) digest[i] = (unsigned char)(s->h[i/4] >> (24-8*(i%4)));
}

static inline void mk_lod_digest_(const void *p, size_t n, unsigned char digest[32])
{
    mk_lod_sha256_ s = mk_lod_sha_init_();
    mk_lod_sha_update_(&s,p,n);
    mk_lod_sha_finish_(&s,digest);
}
#endif
