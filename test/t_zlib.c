/* mk_zlib.h: the constant tables against their making; CRC-32 and Adler-32 values; streams the system's zlib and
   gzip wrote (RFC 1950, 1951, 1952), decoded; round trips of every wrapper, grown and fixed outputs; the refusals
   (headers, checks, trailers, distances, limits, room); every prefix and many bit flips of valid streams refused or
   decoded within their limits; the encoder's bytes against a recorded digest; the same bytes on every thread. */
#include "../include/mk_zlib.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* Made by the system's zlib (zlib 1.4 through python3) and gzip 1.15; the text is the input of all four. */
static const unsigned char sys_text[861] = {
    0x49, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x62, 0x65, 0x73, 0x74, 0x20,
    0x6f, 0x66, 0x20, 0x74, 0x69, 0x6d, 0x65, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73,
    0x20, 0x74, 0x68, 0x65, 0x20, 0x77, 0x6f, 0x72, 0x73, 0x74, 0x20, 0x6f, 0x66, 0x20, 0x74, 0x69,
    0x6d, 0x65, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20,
    0x61, 0x67, 0x65, 0x20, 0x6f, 0x66, 0x20, 0x77, 0x69, 0x73, 0x64, 0x6f, 0x6d, 0x2c, 0x20, 0x69,
    0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x61, 0x67, 0x65, 0x20, 0x6f, 0x66,
    0x20, 0x66, 0x6f, 0x6f, 0x6c, 0x69, 0x73, 0x68, 0x6e, 0x65, 0x73, 0x73, 0x2c, 0x20, 0x69, 0x74,
    0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x65, 0x70, 0x6f, 0x63, 0x68, 0x20, 0x6f,
    0x66, 0x20, 0x62, 0x65, 0x6c, 0x69, 0x65, 0x66, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73,
    0x20, 0x74, 0x68, 0x65, 0x20, 0x65, 0x70, 0x6f, 0x63, 0x68, 0x20, 0x6f, 0x66, 0x20, 0x69, 0x6e,
    0x63, 0x72, 0x65, 0x64, 0x75, 0x6c, 0x69, 0x74, 0x79, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61,
    0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x73, 0x65, 0x61, 0x73, 0x6f, 0x6e, 0x20, 0x6f, 0x66, 0x20,
    0x4c, 0x69, 0x67, 0x68, 0x74, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68,
    0x65, 0x20, 0x73, 0x65, 0x61, 0x73, 0x6f, 0x6e, 0x20, 0x6f, 0x66, 0x20, 0x44, 0x61, 0x72, 0x6b,
    0x6e, 0x65, 0x73, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65,
    0x20, 0x73, 0x70, 0x72, 0x69, 0x6e, 0x67, 0x20, 0x6f, 0x66, 0x20, 0x68, 0x6f, 0x70, 0x65, 0x2c,
    0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x77, 0x69, 0x6e, 0x74,
    0x65, 0x72, 0x20, 0x6f, 0x66, 0x20, 0x64, 0x65, 0x73, 0x70, 0x61, 0x69, 0x72, 0x2e, 0x0a, 0x49,
    0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x62, 0x65, 0x73, 0x74, 0x20, 0x6f,
    0x66, 0x20, 0x74, 0x69, 0x6d, 0x65, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20,
    0x74, 0x68, 0x65, 0x20, 0x77, 0x6f, 0x72, 0x73, 0x74, 0x20, 0x6f, 0x66, 0x20, 0x74, 0x69, 0x6d,
    0x65, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x61,
    0x67, 0x65, 0x20, 0x6f, 0x66, 0x20, 0x77, 0x69, 0x73, 0x64, 0x6f, 0x6d, 0x2c, 0x20, 0x69, 0x74,
    0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x61, 0x67, 0x65, 0x20, 0x6f, 0x66, 0x20,
    0x66, 0x6f, 0x6f, 0x6c, 0x69, 0x73, 0x68, 0x6e, 0x65, 0x73, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20,
    0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x65, 0x70, 0x6f, 0x63, 0x68, 0x20, 0x6f, 0x66,
    0x20, 0x62, 0x65, 0x6c, 0x69, 0x65, 0x66, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20,
    0x74, 0x68, 0x65, 0x20, 0x65, 0x70, 0x6f, 0x63, 0x68, 0x20, 0x6f, 0x66, 0x20, 0x69, 0x6e, 0x63,
    0x72, 0x65, 0x64, 0x75, 0x6c, 0x69, 0x74, 0x79, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73,
    0x20, 0x74, 0x68, 0x65, 0x20, 0x73, 0x65, 0x61, 0x73, 0x6f, 0x6e, 0x20, 0x6f, 0x66, 0x20, 0x4c,
    0x69, 0x67, 0x68, 0x74, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65,
    0x20, 0x73, 0x65, 0x61, 0x73, 0x6f, 0x6e, 0x20, 0x6f, 0x66, 0x20, 0x44, 0x61, 0x72, 0x6b, 0x6e,
    0x65, 0x73, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20,
    0x73, 0x70, 0x72, 0x69, 0x6e, 0x67, 0x20, 0x6f, 0x66, 0x20, 0x68, 0x6f, 0x70, 0x65, 0x2c, 0x20,
    0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x77, 0x69, 0x6e, 0x74, 0x65,
    0x72, 0x20, 0x6f, 0x66, 0x20, 0x64, 0x65, 0x73, 0x70, 0x61, 0x69, 0x72, 0x2e, 0x0a, 0x49, 0x74,
    0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x62, 0x65, 0x73, 0x74, 0x20, 0x6f, 0x66,
    0x20, 0x74, 0x69, 0x6d, 0x65, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74,
    0x68, 0x65, 0x20, 0x77, 0x6f, 0x72, 0x73, 0x74, 0x20, 0x6f, 0x66, 0x20, 0x74, 0x69, 0x6d, 0x65,
    0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x61, 0x67,
    0x65, 0x20, 0x6f, 0x66, 0x20, 0x77, 0x69, 0x73, 0x64, 0x6f, 0x6d, 0x2c, 0x20, 0x69, 0x74, 0x20,
    0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x61, 0x67, 0x65, 0x20, 0x6f, 0x66, 0x20, 0x66,
    0x6f, 0x6f, 0x6c, 0x69, 0x73, 0x68, 0x6e, 0x65, 0x73, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77,
    0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x65, 0x70, 0x6f, 0x63, 0x68, 0x20, 0x6f, 0x66, 0x20,
    0x62, 0x65, 0x6c, 0x69, 0x65, 0x66, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74,
    0x68, 0x65, 0x20, 0x65, 0x70, 0x6f, 0x63, 0x68, 0x20, 0x6f, 0x66, 0x20, 0x69, 0x6e, 0x63, 0x72,
    0x65, 0x64, 0x75, 0x6c, 0x69, 0x74, 0x79, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20,
    0x74, 0x68, 0x65, 0x20, 0x73, 0x65, 0x61, 0x73, 0x6f, 0x6e, 0x20, 0x6f, 0x66, 0x20, 0x4c, 0x69,
    0x67, 0x68, 0x74, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20,
    0x73, 0x65, 0x61, 0x73, 0x6f, 0x6e, 0x20, 0x6f, 0x66, 0x20, 0x44, 0x61, 0x72, 0x6b, 0x6e, 0x65,
    0x73, 0x73, 0x2c, 0x20, 0x69, 0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x73,
    0x70, 0x72, 0x69, 0x6e, 0x67, 0x20, 0x6f, 0x66, 0x20, 0x68, 0x6f, 0x70, 0x65, 0x2c, 0x20, 0x69,
    0x74, 0x20, 0x77, 0x61, 0x73, 0x20, 0x74, 0x68, 0x65, 0x20, 0x77, 0x69, 0x6e, 0x74, 0x65, 0x72,
    0x20, 0x6f, 0x66, 0x20, 0x64, 0x65, 0x73, 0x70, 0x61, 0x69, 0x72, 0x2e, 0x0a,
};
/* zlib.compress(text, 9): first block type 2 */
static const unsigned char sys_zlib9[140] = {
    0x78, 0xda, 0xed, 0xd0, 0x31, 0x0a, 0xc3, 0x30, 0x0c, 0x05, 0xd0, 0xbd, 0xa7, 0xd0, 0x01, 0x4a,
    0x4f, 0xd1, 0x25, 0xd0, 0x4b, 0x38, 0xf1, 0xb7, 0x2d, 0x9a, 0x58, 0xc6, 0x52, 0x31, 0xbd, 0x7d,
    0xf1, 0x54, 0x4c, 0x93, 0xa5, 0x73, 0xe6, 0xf7, 0xc5, 0x47, 0x7f, 0x32, 0x6a, 0x4e, 0xc9, 0x12,
    0x68, 0x86, 0x1a, 0x49, 0x20, 0xe3, 0x0d, 0x7a, 0x25, 0xfe, 0x4a, 0x93, 0x7a, 0x44, 0x2e, 0xa2,
    0x43, 0x63, 0xf5, 0xb2, 0xed, 0x49, 0x10, 0x59, 0x59, 0x53, 0x86, 0x8e, 0x87, 0x28, 0xb2, 0xa4,
    0x1e, 0x98, 0xb1, 0x32, 0xc2, 0xbe, 0x71, 0x5e, 0x2a, 0xfc, 0x6b, 0x65, 0x7b, 0x0f, 0x01, 0x85,
    0x53, 0xc9, 0x3d, 0xf1, 0xe0, 0x98, 0xec, 0xc0, 0xee, 0xae, 0x3e, 0x7f, 0x7a, 0xb5, 0x54, 0xce,
    0xb1, 0x73, 0x92, 0x82, 0xf1, 0x4d, 0xce, 0x86, 0xda, 0xc9, 0x43, 0x8b, 0xe3, 0x7a, 0xbb, 0x4c,
    0xe7, 0x3c, 0xe7, 0x3c, 0x7f, 0xcf, 0xf3, 0x01, 0x47, 0xdf, 0x2d, 0x63,
};
static const unsigned char sys_hello[13] = {
    0x78, 0x9c, 0xcb, 0x48, 0xcd, 0xc9, 0xc9, 0x07, 0x00, 0x06, 0x2c, 0x02, 0x15,
};
/* raw deflate, wbits -15: first block type 2 */
static const unsigned char sys_raw[134] = {
    0xed, 0xd0, 0x31, 0x0a, 0xc3, 0x30, 0x0c, 0x05, 0xd0, 0xbd, 0xa7, 0xd0, 0x01, 0x4a, 0x4f, 0xd1,
    0x25, 0xd0, 0x4b, 0x38, 0xf1, 0xb7, 0x2d, 0x9a, 0x58, 0xc6, 0x52, 0x31, 0xbd, 0x7d, 0xf1, 0x54,
    0x4c, 0x93, 0xa5, 0x73, 0xe6, 0xf7, 0xc5, 0x47, 0x7f, 0x32, 0x6a, 0x4e, 0xc9, 0x12, 0x68, 0x86,
    0x1a, 0x49, 0x20, 0xe3, 0x0d, 0x7a, 0x25, 0xfe, 0x4a, 0x93, 0x7a, 0x44, 0x2e, 0xa2, 0x43, 0x63,
    0xf5, 0xb2, 0xed, 0x49, 0x10, 0x59, 0x59, 0x53, 0x86, 0x8e, 0x87, 0x28, 0xb2, 0xa4, 0x1e, 0x98,
    0xb1, 0x32, 0xc2, 0xbe, 0x71, 0x5e, 0x2a, 0xfc, 0x6b, 0x65, 0x7b, 0x0f, 0x01, 0x85, 0x53, 0xc9,
    0x3d, 0xf1, 0xe0, 0x98, 0xec, 0xc0, 0xee, 0xae, 0x3e, 0x7f, 0x7a, 0xb5, 0x54, 0xce, 0xb1, 0x73,
    0x92, 0x82, 0xf1, 0x4d, 0xce, 0x86, 0xda, 0xc9, 0x43, 0x8b, 0xe3, 0x7a, 0xbb, 0x4c, 0xe7, 0x3c,
    0xe7, 0x3c, 0x7f, 0xcf, 0xf3, 0x01,
};
/* gzip -9 -c of a file named sample.txt: FLG 0x08 */
static const unsigned char sys_gzip[163] = {
    0x1f, 0x8b, 0x08, 0x08, 0xef, 0x90, 0x12, 0x6b, 0x02, 0x03, 0x73, 0x61, 0x6d, 0x70, 0x6c, 0x65,
    0x2e, 0x74, 0x78, 0x74, 0x00, 0xed, 0xd0, 0x31, 0x0a, 0xc3, 0x30, 0x0c, 0x05, 0xd0, 0xbd, 0xa7,
    0xd0, 0x01, 0x4a, 0x4f, 0xd1, 0x25, 0xd0, 0x4b, 0x38, 0xf1, 0xb7, 0x2d, 0x9a, 0x58, 0xc6, 0x52,
    0x31, 0xbd, 0x7d, 0xf1, 0x54, 0x4c, 0x93, 0xa5, 0x73, 0xe6, 0xf7, 0xc5, 0x47, 0x7f, 0x32, 0x6a,
    0x4e, 0xc9, 0x12, 0x68, 0x86, 0x1a, 0x49, 0x20, 0xe3, 0x0d, 0x7a, 0x25, 0xfe, 0x4a, 0x93, 0x7a,
    0x44, 0x2e, 0xa2, 0x43, 0x63, 0xf5, 0xb2, 0xed, 0x49, 0x10, 0x59, 0x59, 0x53, 0x86, 0x8e, 0x87,
    0x28, 0xb2, 0xa4, 0x1e, 0x98, 0xb1, 0x32, 0xc2, 0xbe, 0x71, 0x5e, 0x2a, 0xfc, 0x6b, 0x65, 0x7b,
    0x0f, 0x01, 0x85, 0x53, 0xc9, 0x3d, 0xf1, 0xe0, 0x98, 0xec, 0xc0, 0xee, 0xae, 0x3e, 0x7f, 0x7a,
    0xb5, 0x54, 0xce, 0xb1, 0x73, 0x92, 0x82, 0xf1, 0x4d, 0xce, 0x86, 0xda, 0xc9, 0x43, 0x8b, 0xe3,
    0x7a, 0xbb, 0x4c, 0xe7, 0x3c, 0xe7, 0x3c, 0x7f, 0xcf, 0xf3, 0x01, 0x01, 0xdb, 0x0b, 0xf2, 0x5d,
    0x03, 0x00, 0x00,
};

static unsigned char ibuf[1 << 20], cbuf[(1 << 20) + 8192], dbuf[(1 << 20) + 8192];
static mk_zlib_work work;

static uint64_t t_lcg(uint64_t *x)
{
    *x = *x * 6364136223846793005u + 1442695040888963407u;
    return *x;
}

/* The test inputs, the same bytes everywhere: k 0 empty, 1 one byte, 2 words, 3 random 70000 bytes, 4 skewed bytes
   (byte A + the leading zeros of a random word: each next byte half as common), 5 a period of 1000 with noise,
   6 random 200000 bytes, 7 1 MiB of the others' kinds in turn. */
static size_t corpus(int k, unsigned char *b)
{
    static const char *const w[] = { "the ", "of ", "a ", "stream ", "block ", "code ", "length ", "distance ",
                                     "window ", "\n", "Huffman ", "literal ", "and ", "is ", "to ", "in " };
    uint64_t x = 0x9e3779b97f4a7c15u ^ (uint64_t)k;
    size_t n = 0;

    switch (k) {
    case 0: return 0;
    case 1: b[0] = 'a'; return 1;
    case 2:
        while (n < 100000) {
            const char *s = w[t_lcg(&x) >> 60];
            size_t l = strlen(s);
            memcpy(b + n, s, l);
            n += l;
        }
        return n;
    case 3: case 6:
        n = k == 3 ? 70000 : 200000;
        for (size_t i = 0; i < n; ++i) b[i] = (unsigned char)(t_lcg(&x) >> 56);
        return n;
    case 4:
        for (n = 0; n < 60000; ++n) {
            uint64_t r = t_lcg(&x) | 1;
            int z = 0;
            while (!(r >> 63)) { r <<= 1; ++z; }
            b[n] = (unsigned char)('A' + z);
        }
        return n;
    case 5:
        for (n = 0; n < 300000; ++n) b[n] = n % 97 ? (unsigned char)(n % 1000 * 7) : (unsigned char)(t_lcg(&x) >> 56);
        return n;
    default:
        while (n < (1u << 20)) {
            static unsigned char part[300000];
            size_t m = corpus((int)(t_lcg(&x) >> 61) % 4 + 2, part), take = m < (1u << 20) - n ? m : (1u << 20) - n;
            take = take < 30000 ? take : 30000;
            memcpy(b + n, part + (t_lcg(&x) >> 40) % (m - take + 1), take);
            n += take;
        }
        return n;
    }
}

/* CRC-32 one bit at a time, from the polynomial */
static uint32_t t_crc_bits(uint32_t crc, const unsigned char *p, size_t n)
{
    crc = ~crc;
    while (n--) {
        crc ^= *p++;
        for (int k = 0; k < 8; ++k) crc = crc & 1 ? 0xedb88320u ^ (crc >> 1) : crc >> 1;
    }
    return ~crc;
}

static void tables(void)
{
    static uint32_t lfast[1 << MK_ZI_LBITS], dfast[1 << MK_ZI_DBITS];
    static struct mk_zi_code_ lit, dist;
    unsigned char len[288], b[8];
    const struct mk_zi_code_ *fl = mk_zi_fixed_lit_(), *fd = mk_zi_fixed_dist_();
    int bad = 0;

    memset(len, 8, 144);
    memset(len + 144, 9, 112);
    memset(len + 256, 7, 24);
    memset(len + 280, 8, 8);
    bad |= mk_zi_build_(&lit, lfast, MK_ZI_LBITS, len, 288, mk_zi_tmpl_lit_, 0);
    memset(len, 5, 32);
    bad |= mk_zi_build_(&dist, dfast, MK_ZI_DBITS, len, 32, mk_zi_tmpl_dist_, 0);
    bad |= memcmp(fl->fast, lfast, sizeof lfast) || memcmp(fd->fast, dfast, sizeof dfast) || fl->bits != lit.bits ||
           fd->bits != dist.bits || memcmp(fl->first, lit.first, sizeof lit.first) ||
           memcmp(fl->count, lit.count, sizeof lit.count) || memcmp(fl->start, lit.start, sizeof lit.start) ||
           memcmp(fl->ent, lit.ent, sizeof lit.ent) || memcmp(fd->first, dist.first, sizeof dist.first) ||
           memcmp(fd->count, dist.count, sizeof dist.count) || memcmp(fd->start, dist.start, sizeof dist.start) ||
           memcmp(fd->ent, dist.ent, sizeof dist.ent);
    CHECK(!bad, "the fixed codes' constant tables equal the decoder's build of RFC 1951 section 3.2.6's lengths");
    bad = 0;
    for (int j = 0; j < 8; ++j)
        for (int v = 0; v < 256; ++v) {
            memset(b, 0, 8);
            b[j] = (unsigned char)v;
            bad += mk_zlib_crc32(0, b, 8) != t_crc_bits(0, b, 8) || mk_zlib_crc32(0, b + j, 1) != t_crc_bits(0, b + j, 1);
        }
    CHECK(!bad, "CRC-32 by the eight tables equals the polynomial bit by bit on every byte value in every place of "
          "8 bytes, and alone (%d of 4096 differ)", bad);
}

static void sums(void)
{
    static unsigned char ff[100000];
    uint32_t a = 1, b = 0, crc;

    memset(ff, 0xff, sizeof ff);
    for (size_t i = 0; i < sizeof ff; ++i) {
        a = (a + ff[i]) % 65521;
        b = (b + a) % 65521;
    }
    CHECK(mk_zlib_crc32(0, "123456789", 9) == 0xcbf43926u, "CRC-32 of \"123456789\" is cbf43926 (%08x)",
          (unsigned)mk_zlib_crc32(0, "123456789", 9));
    crc = mk_zlib_crc32(mk_zlib_crc32(0, "1234", 4), "56789", 5);
    CHECK(crc == 0xcbf43926u, "CRC-32 carried on over two pieces gives the same (%08x)", (unsigned)crc);
    CHECK(mk_zlib_adler32("Wikipedia", 9) == 0x11e60398u, "Adler-32 of \"Wikipedia\" is 11e60398 (%08x)",
          (unsigned)mk_zlib_adler32("Wikipedia", 9));
    CHECK(mk_zlib_adler32(ff, sizeof ff) == (b << 16 | a) && mk_zlib_adler32("", 0) == 1,
          "Adler-32 of 100000 bytes 0xff equals the sums reduced at every byte (%08x, %08x); of nothing, 1",
          (unsigned)mk_zlib_adler32(ff, sizeof ff), (unsigned)(b << 16 | a));
}

/* Decodes in with the given call into a fresh grown out and compares with want; frees the output. */
typedef int (*t_dec)(mk_zlib_out *, const void *, size_t, size_t, size_t *);
static int t_dec_eq(t_dec f, const void *in, size_t n, const void *want, size_t wn, size_t *used)
{
    mk_zlib_out o = { NULL, 0, 0, mk_zlib_realloc, NULL };
    int r = f(&o, in, n, SIZE_MAX, used);
    int ok = r == 0 && o.len == wn && (!wn || !memcmp(o.p, want, wn)) && o.p[o.len] == 0;
    free(o.p);
    return ok;
}

static int t_dec_r(t_dec f, const void *in, size_t n)
{
    mk_zlib_out o = { NULL, 0, 0, mk_zlib_realloc, NULL };
    size_t used;
    int r = f(&o, in, n, SIZE_MAX, &used);
    free(o.p);
    return r;
}

static void system_streams(void)
{
    static const unsigned char empty[8] = { 0x78, 0x9c, 0x03, 0x00, 0x00, 0x00, 0x00, 0x01 };
    static const unsigned char hello_stored[10] = { 0x01, 0x05, 0x00, 0xfa, 0xff, 'h', 'e', 'l', 'l', 'o' };
    size_t used = 0;
    mk_zlib_out o = mk_zlib_fixed(cbuf, sizeof cbuf);

    CHECK(t_dec_eq(mk_zlib_inflate, sys_hello, sizeof sys_hello, "hello", 5, NULL),
          "zlib's stream of \"hello\" (a fixed Huffman block) decodes");
    CHECK(t_dec_eq(mk_zlib_inflate, sys_zlib9, sizeof sys_zlib9, sys_text, sizeof sys_text, NULL),
          "zlib's level-9 stream of 861 bytes (a dynamic Huffman block) decodes");
    CHECK(t_dec_eq(mk_zlib_inflate_raw, sys_raw, sizeof sys_raw, sys_text, sizeof sys_text, NULL),
          "zlib's raw DEFLATE stream (window bits -15) decodes");
    CHECK(t_dec_eq(mk_zlib_gunzip, sys_gzip, sizeof sys_gzip, sys_text, sizeof sys_text, &used) &&
              used == sizeof sys_gzip,
          "gzip's file, with the file's name in its header, decodes (%zu of %zu bytes used)", used, sizeof sys_gzip);
    CHECK(t_dec_eq(mk_zlib_inflate_raw, hello_stored, sizeof hello_stored, "hello", 5, NULL),
          "a stored block (RFC 1951 section 3.2.4) decodes");
    CHECK(mk_zlib_compress(&o, "", 0, &work) == 0 && o.len == 8 && !memcmp(cbuf, empty, 8) &&
              t_dec_eq(mk_zlib_inflate, empty, 8, "", 0, NULL),
          "nothing encodes as zlib encodes it, 78 9c 03 00 00 00 00 01, and decodes to nothing");
}

/* A gzip member around sys_raw with the given flags; the header CRC right unless bad. Returns its length. */
static size_t t_gzip_member(unsigned char *g, unsigned flg, int bad_hcrc)
{
    size_t n = 0;
    uint32_t c = mk_zlib_crc32(0, sys_text, sizeof sys_text);
    unsigned char h[10] = { 0x1f, 0x8b, 8, (unsigned char)flg, 1, 2, 3, 4, 0, 3 };

    memcpy(g, h, 10);
    n = 10;
    if (flg & 4) { g[n++] = 3; g[n++] = 0; memcpy(g + n, "xyz", 3); n += 3; }
    if (flg & 8) { memcpy(g + n, "name.txt", 9); n += 9; }
    if (flg & 16) { memcpy(g + n, "a comment", 10); n += 10; }
    if (flg & 2) {
        uint32_t hc = mk_zlib_crc32(0, g, n) ^ (uint32_t)bad_hcrc;
        g[n++] = (unsigned char)hc;
        g[n++] = (unsigned char)(hc >> 8);
    }
    memcpy(g + n, sys_raw, sizeof sys_raw);
    n += sizeof sys_raw;
    for (int i = 0; i < 4; ++i) g[n++] = (unsigned char)(c >> 8 * i);
    for (int i = 0; i < 4; ++i) g[n++] = (unsigned char)((uint32_t)sizeof sys_text >> 8 * i);
    return n;
}

static void headers(void)
{
    unsigned char g[400], z[200];
    size_t n;

    n = t_gzip_member(g, 2 | 4 | 8 | 16, 0);
    CHECK(t_dec_eq(mk_zlib_gunzip, g, n, sys_text, sizeof sys_text, NULL),
          "gzip: a header with extra field, name, comment and header CRC decodes (RFC 1952 section 2.3)");
    n = t_gzip_member(g, 2 | 4 | 8 | 16, 1);
    CHECK(t_dec_r(mk_zlib_gunzip, g, n) == MK_ZLIB_BAD, "gzip: a wrong header CRC is refused");
    n = t_gzip_member(g, 8 | 32, 0);
    CHECK(t_dec_r(mk_zlib_gunzip, g, n) == MK_ZLIB_BAD, "gzip: a reserved flag bit is refused");
    n = t_gzip_member(g, 0, 0);
    g[n - 8] ^= 1;
    CHECK(t_dec_r(mk_zlib_gunzip, g, n) == MK_ZLIB_BAD, "gzip: a wrong CRC-32 trailer is refused");
    g[n - 8] ^= 1;
    g[n - 4] ^= 1;
    CHECK(t_dec_r(mk_zlib_gunzip, g, n) == MK_ZLIB_BAD, "gzip: a wrong length trailer is refused");
    g[n - 4] ^= 1;
    g[2] = 7;
    CHECK(t_dec_r(mk_zlib_gunzip, g, n) == MK_ZLIB_BAD, "gzip: a method other than 8 is refused");
    memcpy(z, sys_hello, sizeof sys_hello);
    z[0] = 0x77;
    z[1] = (unsigned char)(31 - (0x77 * 256) % 31);
    CHECK(t_dec_r(mk_zlib_inflate, z, sizeof sys_hello) == MK_ZLIB_BAD, "zlib: method 7 is refused");
    z[0] = 0x88;
    z[1] = (unsigned char)(31 - (0x88 * 256) % 31);
    CHECK(t_dec_r(mk_zlib_inflate, z, sizeof sys_hello) == MK_ZLIB_BAD, "zlib: a 64 KiB window is refused");
    z[0] = 0x78;
    z[1] = 0x9d;
    CHECK(t_dec_r(mk_zlib_inflate, z, sizeof sys_hello) == MK_ZLIB_BAD, "zlib: a header that fails its check is refused");
    z[1] = 0x20; /* 0x7820 % 31 == 0, preset dictionary asked for, the stream itself right after */
    CHECK(t_dec_r(mk_zlib_inflate, z, sizeof sys_hello) == MK_ZLIB_BAD,
          "zlib: a header asking for a preset dictionary is refused, a valid stream after it or not");
    memcpy(z, sys_hello, sizeof sys_hello);
    z[sizeof sys_hello - 1] ^= 1;
    CHECK(t_dec_r(mk_zlib_inflate, z, sizeof sys_hello) == MK_ZLIB_BAD, "zlib: a wrong Adler-32 trailer is refused");
}

static void deflate_refusals(void)
{
    static const unsigned char type3[2] = { 0x07, 0x00 };
    static const unsigned char nlen[10] = { 0x01, 0x05, 0x00, 0xfa, 0xfe, 'h', 'e', 'l', 'l', 'o' };
    /* a dynamic header: HLIT 30 (287 codes), HDIST 0, HCLEN 0 */
    static const unsigned char hlit[4] = { 0xf5, 0x00, 0x00, 0x00 };
    /* a dynamic header whose code-length code gives four symbols length 1: over-subscribed */
    static const unsigned char over[5] = { 0x05, 0x00, 0x92, 0x04, 0x00 };
    /* length 3 at distance 1 as the stream's first symbol, its output after three bytes already held */
    static const unsigned char back[3] = { 0x03, 0x02, 0x00 };
    mk_zlib_out o = { NULL, 0, 0, mk_zlib_realloc, NULL };
    int r;

    CHECK(t_dec_r(mk_zlib_inflate_raw, type3, 2) == MK_ZLIB_BAD, "DEFLATE: block type 3 is refused");
    CHECK(t_dec_r(mk_zlib_inflate_raw, nlen, 10) == MK_ZLIB_BAD,
          "DEFLATE: a stored block whose length and complement disagree is refused");
    CHECK(t_dec_r(mk_zlib_inflate_raw, hlit, 4) == MK_ZLIB_BAD, "DEFLATE: a header listing 287 length codes is refused");
    CHECK(t_dec_r(mk_zlib_inflate_raw, over, 5) == MK_ZLIB_BAD, "DEFLATE: an over-subscribed code set is refused");
    o.p = malloc(16);
    o.cap = 16;
    memcpy(o.p, "abc", 3);
    o.len = 3;
    r = mk_zlib_inflate_raw(&o, back, 3, SIZE_MAX, NULL);
    CHECK(r == MK_ZLIB_BAD && o.len == 3 && !memcmp(o.p, "abc", 3),
          "DEFLATE: a distance past the start of this stream's output is refused, the bytes out held before left (%d)", r);
    free(o.p);
}

/* every prefix of a valid stream refused; bit flips and byte changes refused or decoded within a fixed out */
static void hostile(void)
{
    static unsigned char m[200], out[1100];
    const unsigned char *src[3] = { sys_zlib9, sys_raw, sys_gzip };
    size_t len[3] = { sizeof sys_zlib9, sizeof sys_raw, sizeof sys_gzip };
    t_dec f[3] = { mk_zlib_inflate, mk_zlib_inflate_raw, mk_zlib_gunzip };
    uint64_t x = 12345;
    int bad = 0, accepted = 0, refused = 0, room = 0, tried = 0;

    for (int s = 0; s < 3; ++s)
        for (size_t k = 0; k < len[s]; ++k) bad += t_dec_r(f[s], src[s], k) != MK_ZLIB_BAD;
    CHECK(!bad, "every prefix of the three system streams is refused (%d of %zu not)", bad, len[0] + len[1] + len[2]);
    bad = 0;
    for (int i = 0; i < 6000; ++i) {
        int s = i % 3;
        size_t cap = 900 + (size_t)(t_lcg(&x) >> 59), mx = (size_t)(t_lcg(&x) >> 54);
        mk_zlib_out o = mk_zlib_fixed(out, cap);
        memcpy(m, src[s], len[s]);
        if (i & 1) m[(t_lcg(&x) >> 32) % len[s]] ^= (unsigned char)(1u << (t_lcg(&x) >> 61));
        else m[(t_lcg(&x) >> 32) % len[s]] = (unsigned char)(t_lcg(&x) >> 56);
        memset(out + cap, 0xa5, sizeof out - cap);
        int r = f[s](&o, m, len[s], mx, NULL);
        ++tried;
        accepted += r == 0, refused += r == MK_ZLIB_BAD, room += r == MK_ZLIB_ROOM;
        bad += (r != 0 && r != MK_ZLIB_BAD && r != MK_ZLIB_ROOM) || o.len >= cap || o.len > mx || (r == 0 && out[o.len] != 0);
        for (size_t j = cap; j < sizeof out; ++j) bad += out[j] != 0xa5;
    }
    CHECK(!bad, "%d changed streams into fixed outputs of 900-931 bytes and limits 0-1023: %d decoded, %d refused, "
          "%d out of room, none past its limit or its output (%d wrong)", tried, accepted, refused, room, bad);
}

static int t_enc(int wrapper, mk_zlib_out *o, const unsigned char *in, size_t n)
{
    switch (wrapper) {
    case 0: return mk_zlib_compress(o, in, n, &work);
    case 1: return mk_zlib_deflate(o, in, n, &work);
    case 2: return mk_zlib_gzip(o, in, n, &work);
    default: return mk_zlib_store(o, in, n);
    }
}

static void round_trips(void)
{
    static const char *const name[4] = { "zlib", "raw", "gzip", "stored zlib" };
    t_dec f[4] = { mk_zlib_inflate, mk_zlib_inflate_raw, mk_zlib_gunzip, mk_zlib_inflate };

    for (int k = 0; k < 8; ++k) {
        size_t n = corpus(k, ibuf), sz[4] = { 0 };
        int bad = 0;
        for (int w = 0; w < 4; ++w) {
            mk_zlib_out g = { NULL, 0, 0, mk_zlib_realloc, NULL };
            mk_zlib_out c = mk_zlib_fixed(cbuf, mk_zlib_bound(n));
            mk_zlib_out d = mk_zlib_fixed(dbuf, n + 1);
            size_t used = 0;
            bad += t_enc(w, &g, ibuf, n) != 0 || t_enc(w, &c, ibuf, n) != 0 || g.len != c.len ||
                   memcmp(g.p, c.p, c.len) != 0;
            bad += f[w](&d, cbuf, c.len, n, &used) != 0 || d.len != n || used != c.len || memcmp(dbuf, ibuf, n) != 0;
            bad += !t_dec_eq(f[w], g.p, g.len, ibuf, n, NULL);
            sz[w] = c.len;
            free(g.p);
        }
        CHECK(!bad, "corpus %d (%zu bytes): %s %zu, %s %zu, %s %zu, %s %zu bytes, each decoded back, grown and fixed "
              "outputs alike", k, n, name[0], sz[0], name[1], sz[1], name[2], sz[2], name[3], sz[3]);
    }
}

static void limits(void)
{
    size_t n = corpus(2, ibuf), zn, used;
    mk_zlib_out c = mk_zlib_fixed(cbuf, sizeof cbuf), d;
    int r, r2;

    n = 2000;
    mk_zlib_compress(&c, ibuf, n, &work);
    zn = c.len;
    d = mk_zlib_fixed(dbuf, sizeof dbuf);
    r = mk_zlib_inflate(&d, cbuf, zn, n - 1, NULL);
    d = mk_zlib_fixed(dbuf, sizeof dbuf);
    r2 = mk_zlib_inflate(&d, cbuf, zn, n, NULL);
    CHECK(r == MK_ZLIB_BAD && r2 == 0 && d.len == n, "a limit one byte short of the output is refused, the exact one "
          "decodes (%d, %d)", r, r2);
    memset(dbuf, 0xa5, n + 8);
    d = mk_zlib_fixed(dbuf, n);
    r = mk_zlib_inflate(&d, cbuf, zn, SIZE_MAX, NULL);
    CHECK(r == MK_ZLIB_ROOM && dbuf[n] == 0xa5 && dbuf[n + 1] == 0xa5,
          "a fixed output of exactly the output's length is out of room (no byte for the zero), nothing written past it (%d)", r);
    d = mk_zlib_fixed(dbuf, n + 1);
    r = mk_zlib_inflate(&d, cbuf, zn, SIZE_MAX, NULL);
    CHECK(r == 0 && d.len == n && !memcmp(dbuf, ibuf, n) && dbuf[n] == 0 && dbuf[n + 1] == 0xa5,
          "one byte more decodes, the zero after the output and nothing past it (%d)", r);
    cbuf[zn - 1] ^= 1;
    d = mk_zlib_fixed(dbuf, n + 1);
    r = mk_zlib_inflate(&d, cbuf, zn, SIZE_MAX, NULL);
    CHECK(r == MK_ZLIB_BAD, "a wrong Adler-32 in a fixed output too small for the fast loop at the end is bad data, "
          "not lack of room (%d)", r);
    cbuf[zn - 1] ^= 1;
    c = mk_zlib_fixed(cbuf, sizeof cbuf);
    mk_zlib_deflate(&c, ibuf, n, &work);
    zn = c.len;
    memcpy(cbuf + zn, "junk", 4);
    d = mk_zlib_fixed(dbuf, sizeof dbuf);
    r = mk_zlib_inflate_raw(&d, cbuf, zn + 4, SIZE_MAX, &used);
    d = mk_zlib_fixed(dbuf, sizeof dbuf);
    r2 = mk_zlib_inflate_raw(&d, cbuf, zn + 4, SIZE_MAX, NULL);
    CHECK(r == 0 && used == zn && r2 == MK_ZLIB_BAD, "a raw stream with 4 bytes after it: used is its length (%zu of "
          "%zu), and refused where it must fill the input", used, zn);
    c = mk_zlib_fixed(cbuf, sizeof cbuf);
    mk_zlib_gzip(&c, ibuf, 1000, &work);
    mk_zlib_gzip(&c, ibuf + 1000, 1000, &work);
    d = mk_zlib_fixed(dbuf, sizeof dbuf);
    r = mk_zlib_gunzip(&d, cbuf, c.len, SIZE_MAX, &used);
    r2 = r ? r : mk_zlib_gunzip(&d, cbuf + used, c.len - used, SIZE_MAX, NULL);
    CHECK(r == 0 && r2 == 0 && d.len == 2000 && !memcmp(dbuf, ibuf, 2000),
          "two gzip members, the second read at the first's used, append into one output");
}

static void encoder(void)
{
    /* the zlib streams of the corpora, MEASURED from the encoder this one was taken from: length and CRC-32 */
    static const size_t want_len[8] = { 8, 9, 18099, 70031, 19563, 12439, 200071, 423641 };
    static const uint32_t want_crc[8] = { 0xc36c0b3cu, 0xe02fa872u, 0x6f248c3eu, 0x379a3cd6u, 0xd0d46dc0u, 0xe7173342u,
                                          0xf3f47f35u, 0x720e5687u };
    size_t n;
    int bad = 0;
    mk_zlib_out c, small;

    for (int k = 0; k < 8; ++k) {
        n = corpus(k, ibuf);
        c = mk_zlib_fixed(cbuf, sizeof cbuf);
        mk_zlib_compress(&c, ibuf, n, &work);
        bad += c.len != want_len[k] || mk_zlib_crc32(0, cbuf, c.len) != want_crc[k];
        if (c.len != want_len[k] || mk_zlib_crc32(0, cbuf, c.len) != want_crc[k])
            printf("      corpus %d: %zu bytes, crc %08x\n", k, c.len, (unsigned)mk_zlib_crc32(0, cbuf, c.len));
    }
    CHECK(!bad, "the zlib streams of the eight corpora have the recorded lengths and CRC-32s (%d differ)", bad);
    n = corpus(3, ibuf);
    c = mk_zlib_fixed(cbuf, sizeof cbuf);
    mk_zlib_compress(&c, ibuf, n, &work);
    CHECK(c.len <= n + 64, "70000 random bytes are stored: %zu bytes, at most 64 more", c.len);
    n = corpus(6, ibuf);
    bad = 0;
    for (int w = 0; w < 4; ++w) {
        c = mk_zlib_fixed(cbuf, mk_zlib_bound(n));
        bad += t_enc(w, &c, ibuf, n) != 0;
    }
    CHECK(!bad && mk_zlib_bound(n) == n + 126 && mk_zlib_bound(SIZE_MAX - 10) == 0,
          "200000 random bytes fit mk_zlib_bound (%zu) in every wrapper; a bound past SIZE_MAX is 0", mk_zlib_bound(n));
    memcpy(cbuf, "kept!", 5);
    small = mk_zlib_fixed(cbuf, 1000);
    small.len = 5;
    int r = mk_zlib_compress(&small, ibuf, n, &work);
    CHECK(r == MK_ZLIB_ROOM && small.len == 5 && !memcmp(cbuf, "kept!", 5),
          "an encoding with no room is refused and out->len is back where it was (%d, %zu)", r, small.len);
}

static void threads(void)
{
#ifdef _OPENMP
    static mk_zlib_work wk[4];
    static unsigned char out[4][300000];
    size_t n = corpus(2, ibuf), len[4];
    int bad = 0;
    mk_zlib_out c = mk_zlib_fixed(cbuf, sizeof cbuf);

    mk_zlib_compress(&c, ibuf, n, &work);
#pragma omp parallel for num_threads(4)
    for (int t = 0; t < 4; ++t) {
        mk_zlib_out o = mk_zlib_fixed(out[t], sizeof out[t]);
        mk_zlib_compress(&o, ibuf, n, &wk[t]);
        len[t] = o.len;
    }
    for (int t = 0; t < 4; ++t) bad += len[t] != c.len || memcmp(out[t], cbuf, c.len);
    CHECK(!bad, "four threads encoding at once, each with its own work space, give the one thread's bytes");
#endif
}

int main(void)
{
    tables();
    sums();
    limits();
    system_streams();
    headers();
    deflate_refusals();
    hostile();
    round_trips();
    encoder();
    threads();
    return wrong;
}
