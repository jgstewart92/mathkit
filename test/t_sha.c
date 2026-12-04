/* mk_sha.h: the FIPS 180-4 examples for SHA-256 and SHA-1 on the default rounds and on the forced portable ones;
   which rounds a state takes; both rounds against a plain test-only copy of each algorithm on every length 0-1100
   split into random pieces; the LOD pack's SHA-256 calls on it; the same digests on every thread. */
#include "../include/mk_sha.h"
#include "../include/mk_lod_sha256.h"
#include "t.h"
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* test-only references, one block at a time with no shortcuts (FIPS 180-4 sections 5 and 6) */
static uint32_t t_ror(uint32_t x, unsigned s) { return x >> s | x << (32 - s); }
static uint32_t t_rol(uint32_t x, unsigned s) { return x << s | x >> (32 - s); }

static void t_ref(int sha1, const unsigned char *m, size_t n, unsigned char *out)
{
    static const uint32_t k[64] = {
        0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
        0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
        0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
        0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
        0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
        0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
        0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
        0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2 };
    uint32_t h[8] = { 0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19 };
    if (sha1) { h[0] = 0x67452301; h[1] = 0xefcdab89; h[2] = 0x98badcfe; h[3] = 0x10325476; h[4] = 0xc3d2e1f0; }
    size_t total = (n + 9 + 63) / 64 * 64;
    for (size_t off = 0; off < total; off += 64) {
        unsigned char b[64];
        uint32_t w[80];
        for (size_t i = 0; i < 64; ++i) {
            size_t j = off + i;
            b[i] = j < n ? m[j] : j == n ? 0x80 : j >= total - 8 ? (unsigned char)((uint64_t)n * 8 >> 8 * (total - 1 - j)) : 0;
        }
        for (int i = 0; i < 16; ++i) w[i] = (uint32_t)b[4*i] << 24 | (uint32_t)b[4*i+1] << 16 | (uint32_t)b[4*i+2] << 8 | b[4*i+3];
        if (sha1) {
            for (int i = 16; i < 80; ++i) w[i] = t_rol(w[i-3] ^ w[i-8] ^ w[i-14] ^ w[i-16], 1);
            uint32_t a = h[0], bb = h[1], c = h[2], d = h[3], e = h[4];
            for (int i = 0; i < 80; ++i) {
                uint32_t f = i < 20 ? (bb & c) | (~bb & d) : i < 40 || i >= 60 ? bb ^ c ^ d : (bb & c) | (bb & d) | (c & d);
                uint32_t kk = i < 20 ? 0x5a827999 : i < 40 ? 0x6ed9eba1 : i < 60 ? 0x8f1bbcdc : 0xca62c1d6;
                uint32_t t = t_rol(a, 5) + f + e + kk + w[i];
                e = d; d = c; c = t_rol(bb, 30); bb = a; a = t;
            }
            h[0] += a; h[1] += bb; h[2] += c; h[3] += d; h[4] += e;
        } else {
            for (int i = 16; i < 64; ++i)
                w[i] = (t_ror(w[i-2], 17) ^ t_ror(w[i-2], 19) ^ w[i-2] >> 10) + w[i-7] +
                       (t_ror(w[i-15], 7) ^ t_ror(w[i-15], 18) ^ w[i-15] >> 3) + w[i-16];
            uint32_t v[8];
            memcpy(v, h, sizeof v);
            for (int i = 0; i < 64; ++i) {
                uint32_t t1 = v[7] + (t_ror(v[4], 6) ^ t_ror(v[4], 11) ^ t_ror(v[4], 25)) + ((v[4] & v[5]) ^ (~v[4] & v[6])) + k[i] + w[i];
                uint32_t t2 = (t_ror(v[0], 2) ^ t_ror(v[0], 13) ^ t_ror(v[0], 22)) + ((v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]));
                memmove(v + 1, v, 7 * sizeof *v);
                v[4] += t1;
                v[0] = t1 + t2;
            }
            for (int i = 0; i < 8; ++i) h[i] += v[i];
        }
    }
    for (int i = 0; i < (sha1 ? 20 : 32); ++i) out[i] = (unsigned char)(h[i / 4] >> (24 - 8 * (i % 4)));
}

static void hex(const unsigned char *d, int n, char *s)
{
    for (int i = 0; i < n; ++i) sprintf(s + 2 * i, "%02x", d[i]);
}

/* the digest of m, as hex, by SHA-256 (sha1 0) or SHA-1, with the portable rounds or not, fed in pieces of step */
static void dig(int sha1, int portable, const unsigned char *m, size_t n, size_t step, char *s)
{
    unsigned char d[32];
    if (sha1) {
        mk_sha1_ctx c;
        if (portable) mk_sha1_init_portable(&c); else mk_sha1_init(&c);
        for (size_t i = 0; i < n; i += step) mk_sha1_update(&c, m + i, n - i < step ? n - i : step);
        mk_sha1_final(&c, d);
    } else {
        mk_sha256_ctx c;
        if (portable) mk_sha256_init_portable(&c); else mk_sha256_init(&c);
        for (size_t i = 0; i < n; i += step) mk_sha256_update(&c, m + i, n - i < step ? n - i : step);
        mk_sha256_final(&c, d);
    }
    hex(d, sha1 ? 20 : 32, s);
}

static unsigned char big[1000000];

static void vectors(int portable)
{
    static const char *const msg[4] = { "abc", "", "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
        "abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmnoijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu" };
    static const char *const want256[5] = {
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
        "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1",
        "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0" };
    static const char *const want1[5] = {
        "a9993e364706816aba3e25717850c26c9cd0d89d", "da39a3ee5e6b4b0d3255bfef95601890afd80709",
        "84983e441c3bd26ebaae4aa1f95129e5e54670f1", "a49b2446a02c645bf419f995b67091253a04a259",
        "34aa973cd4c4daa4f61eeb2bdbad27316534016f" };
    const char *path = portable ? "portable rounds" : "default rounds";
    char s[65];
    int bad256 = 0, bad1 = 0;

    memset(big, 'a', sizeof big);
    for (int i = 0; i < 5; ++i) {
        const unsigned char *m = i < 4 ? (const unsigned char *)msg[i] : big;
        size_t n = i < 4 ? strlen(msg[i]) : sizeof big;
        dig(0, portable, m, n, n ? n : 1, s);
        bad256 += strcmp(s, want256[i]) != 0;
        dig(1, portable, m, n, n ? n : 1, s);
        bad1 += strcmp(s, want1[i]) != 0;
    }
    CHECK(!bad256, "SHA-256, %s: the FIPS 180-4 examples (abc, empty, 448 and 896 bits, a million a) (%d of 5 wrong)", path, bad256);
    CHECK(!bad1, "SHA-1, %s: the same five examples (%d of 5 wrong)", path, bad1);
}

static void paths(void)
{
    mk_sha256_ctx c;
    mk_sha1_ctx c1;
    int ni = mk_sha_ni();

    mk_sha256_init_portable(&c);
    mk_sha1_init_portable(&c1);
    CHECK(!mk_sha256_uses_ni(&c) && !mk_sha1_uses_ni(&c1), "a state made portable takes the portable rounds");
    mk_sha256_init(&c);
    mk_sha1_init(&c1);
    CHECK(mk_sha256_uses_ni(&c) == ni && mk_sha1_uses_ni(&c1) == ni,
          "a default state takes the SHA instructions exactly when the processor has them (it has%s)", ni ? "" : " not");
    if (!ni) SKIP("the SHA-instruction rounds: this processor has none, so the default rows above ran the portable ones");
}

static void lengths(void)
{
    static unsigned char m[1100];
    uint64_t x = 99;
    int bad[2][2] = { { 0, 0 }, { 0, 0 } };
    char s[65], r[65];
    unsigned char d[32];

    for (size_t i = 0; i < sizeof m; ++i) {
        x = x * 6364136223846793005u + 1442695040888963407u;
        m[i] = (unsigned char)(x >> 56);
    }
    for (size_t n = 0; n <= sizeof m; ++n) {
        x = x * 6364136223846793005u + 1442695040888963407u;
        size_t step = 1 + (size_t)(x >> 33) % 97;
        for (int sha1 = 0; sha1 < 2; ++sha1) {
            t_ref(sha1, m, n, d);
            hex(d, sha1 ? 20 : 32, r);
            for (int portable = 0; portable < 2; ++portable) {
                dig(sha1, portable, m, n, step, s);
                bad[sha1][portable] += strcmp(s, r) != 0;
                dig(sha1, portable, m, n, n ? n : 1, s);
                bad[sha1][portable] += strcmp(s, r) != 0;
            }
        }
    }
    CHECK(!bad[0][0] && !bad[0][1], "SHA-256 of every length 0-1100, whole and in random pieces of 1-97 bytes, both rounds, "
          "equals the test's plain copy (%d, %d wrong)", bad[0][0], bad[0][1]);
    CHECK(!bad[1][0] && !bad[1][1], "SHA-1 the same (%d, %d wrong)", bad[1][0], bad[1][1]);
}

static void lod(void)
{
    static unsigned char m[5000];
    unsigned char a[32], b[32], c[32];
    int bad = 0;

    for (size_t i = 0; i < sizeof m; ++i) m[i] = (unsigned char)(i * 7 + i / 251);
    for (size_t n = 0; n <= sizeof m; n += 37) {
        mk_lod_sha256_ s = mk_lod_sha_init_();
        mk_lod_digest_(m, n, a);
        for (size_t i = 0; i < n; i += 50) mk_lod_sha_update_(&s, m + i, n - i < 50 ? n - i : 50);
        mk_lod_sha_finish_(&s, b);
        t_ref(0, m, n, c);
        bad += memcmp(a, c, 32) != 0 || memcmp(b, c, 32) != 0;
    }
    CHECK(!bad, "the LOD pack's SHA-256 calls give the plain copy's digests, whole and streamed (%d of 136 wrong)", bad);
}

static void threads(void)
{
#ifdef _OPENMP
    static unsigned char m[300000];
    char one[65], at[8][65];
    int bad = 0;

    for (size_t i = 0; i < sizeof m; ++i) m[i] = (unsigned char)(i ^ i >> 9);
    dig(0, 0, m, sizeof m, 4096, one);
#pragma omp parallel for num_threads(8)
    for (int t = 0; t < 8; ++t) dig(0, t & 1, m, sizeof m, 1000 + (size_t)t, at[t]);
    for (int t = 0; t < 8; ++t) bad += strcmp(one, at[t]) != 0;
    CHECK(!bad, "eight threads hashing at once, half on the portable rounds, give one thread's digest");
#endif
}

int main(void)
{
    vectors(0);
    vectors(1);
    paths();
    lengths();
    lod();
    threads();
    return wrong;
}
