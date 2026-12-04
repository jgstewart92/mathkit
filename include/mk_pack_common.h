/* Little-endian integers and the seed-zero content checksums used by the LZ4
   frame format and RFC 8878. xxHash algorithm description, sections 2 and 3. */
#ifndef MK_PACK_COMMON_H
#define MK_PACK_COMMON_H
#include <stddef.h>
#include <stdint.h>

static inline uint16_t mk_pk_u16(const uint8_t *p)
{
    return (uint16_t)(p[0] | (uint16_t)p[1] << 8);
}
static inline uint32_t mk_pk_u24(const uint8_t *p)
{
    return mk_pk_u16(p) | (uint32_t)p[2] << 16;
}
static inline uint32_t mk_pk_u32(const uint8_t *p)
{
    return mk_pk_u16(p) | (uint32_t)mk_pk_u16(p + 2) << 16;
}
static inline uint64_t mk_pk_u64(const uint8_t *p)
{
    return mk_pk_u32(p) | (uint64_t)mk_pk_u32(p + 4) << 32;
}
static inline void mk_pk_put32(uint8_t *p, uint32_t x)
{
    for (unsigned i = 0; i < 4; ++i) p[i] = (uint8_t)(x >> (8 * i));
}
static inline uint32_t mk_pk_rot32(uint32_t x, unsigned n)
{
    return (x << n) | (x >> (32 - n));
}
static inline uint64_t mk_pk_rot64(uint64_t x, unsigned n)
{
    return (x << n) | (x >> (64 - n));
}

static inline uint32_t mk_pk_xxh32(const uint8_t *p, size_t n)
{
    const uint32_t a = UINT32_C(0x9e3779b1), b = UINT32_C(0x85ebca77);
    const uint32_t c = UINT32_C(0xc2b2ae3d), d = UINT32_C(0x27d4eb2f), e = UINT32_C(0x165667b1);
    uint32_t h = e;
    size_t left = n;
    if (left >= 16) {
        uint32_t lane[4] = {a + b, b, 0, 0u - a};
        do {
            for (unsigned j = 0; j < 4; ++j)
                lane[j] = a * mk_pk_rot32(lane[j] + b * mk_pk_u32(p + 4*j), 13);
            p += 16;
            left -= 16;
        } while (left >= 16);
        h = mk_pk_rot32(lane[0], 1) + mk_pk_rot32(lane[1], 7)
          + mk_pk_rot32(lane[2], 12) + mk_pk_rot32(lane[3], 18);
    }
    h += (uint32_t)n;
    while (left >= 4) {
        h = d * mk_pk_rot32(h + c * mk_pk_u32(p), 17);
        left -= 4;
        p += 4;
    }
    while (left) {
        h = a * mk_pk_rot32(h + e * *p++, 11);
        --left;
    }
    h = (h ^ (h >> 15)) * b;
    h = (h ^ (h >> 13)) * c;
    return h ^ (h >> 16);
}
static inline uint64_t mk_pk_mix64(uint64_t x, uint64_t word)
{
    return UINT64_C(0x9e3779b185ebca87) *
        mk_pk_rot64(x + UINT64_C(0xc2b2ae3d27d4eb4f) * word, 31);
}
static inline uint64_t mk_pk_xxh64(const uint8_t *p, size_t n)
{
    const uint64_t a = UINT64_C(0x9e3779b185ebca87), b = UINT64_C(0xc2b2ae3d27d4eb4f);
    const uint64_t c = UINT64_C(0x165667b19e3779f9), d = UINT64_C(0x85ebca77c2b2ae63);
    const uint64_t e = UINT64_C(0x27d4eb2f165667c5);
    uint64_t h = e;
    size_t left = n;
    if (left >= 32) {
        uint64_t lane[4] = {a + b, b, 0, 0u - a};
        do {
            for (unsigned j = 0; j < 4; ++j)
                lane[j] = mk_pk_mix64(lane[j], mk_pk_u64(p + 8*j));
            left -= 32;
            p += 32;
        } while (left >= 32);
        h = mk_pk_rot64(lane[0], 1) + mk_pk_rot64(lane[1], 7)
          + mk_pk_rot64(lane[2], 12) + mk_pk_rot64(lane[3], 18);
        for (unsigned j = 0; j < 4; ++j) h = (h ^ mk_pk_mix64(0, lane[j])) * a + d;
    }
    h += (uint64_t)n;
    while (left >= 8) {
        h = mk_pk_rot64(h ^ mk_pk_mix64(0, mk_pk_u64(p)), 27) * a + d;
        left -= 8;
        p += 8;
    }
    if (left >= 4) {
        h = mk_pk_rot64(h ^ (a * mk_pk_u32(p)), 23) * b + c;
        left -= 4;
        p += 4;
    }
    while (left) {
        h = mk_pk_rot64(h ^ (e * *p++), 11) * a;
        --left;
    }
    h = (h ^ (h >> 33)) * b;
    h = (h ^ (h >> 29)) * c;
    return h ^ (h >> 32);
}
#endif
