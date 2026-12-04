/* SHA-256 and SHA-1 (NIST FIPS 180-4, 2015, "Secure Hash Standard", sections 4 to 6), streaming.

   mk_sha256_init(&c), mk_sha256_update(&c, p, n) any number of times, mk_sha256_final(&c, digest) (32 bytes);
   mk_sha256(p, n, digest) for one buffer. The same for SHA-1 (mk_sha1_*, 20 bytes). On x86-64 the rounds run on the
   processor's SHA instructions (every Zen, Intel from Ice Lake and Goldmont) when it has them, checked at each
   update, and otherwise portably; the digest is the same either way. mk_sha256_init_portable and
   mk_sha1_init_portable make a state that always takes the portable rounds (tests, or a timing of them);
   mk_sha256_uses_ni and mk_sha1_uses_ni say which rounds a state takes on this processor. Built with MK_SHA_PORTABLE
   defined, the header leaves the SHA instructions out. SHA-1 here has no collision detection: the known colliding
   inputs hash as plain SHA-1 does.

   No state lives outside the caller's: states on separate threads run at once. */
#ifndef MK_SHA_H
#define MK_SHA_H
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#if defined(__x86_64__) && !defined(MK_SHA_PORTABLE) && (defined(__GNUC__) || defined(__clang__))
#define MK_SHA_X86_ 1
#include <immintrin.h>
#else
#define MK_SHA_X86_ 0
#endif

typedef struct mk_sha256_ctx {
	uint32_t h[8];
	uint64_t bytes;
	unsigned char block[64];
	int portable;
} mk_sha256_ctx;

typedef struct mk_sha1_ctx {
	uint32_t h[5];
	uint64_t bytes;
	unsigned char block[64];
	int portable;
} mk_sha1_ctx;

/* Whether this processor has the SHA instructions (and SSE4.1, which their rounds use here); 0 off x86-64 and
   under MK_SHA_PORTABLE. */
static inline int mk_sha_ni(void)
{
#if MK_SHA_X86_
	return __builtin_cpu_supports("sha") && __builtin_cpu_supports("sse4.1");
#else
	return 0;
#endif
}

#define MK_SHA_ROR_(x, n) (((x) >> (n)) | ((x) << (32 - (n))))
#define MK_SHA_ROL_(x, n) (((x) << (n)) | ((x) >> (32 - (n))))

/* SHA-256: K, the first 32 bits of the fractional parts of the cube roots of the first 64 primes (section 4.2.2) */
static const uint32_t mk_sha256_k_[64] = {
  0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
  0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
  0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
  0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
  0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
  0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
  0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
  0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};

static inline void mk_sha256_block_(mk_sha256_ctx *c, const unsigned char *p) {
  uint32_t w[64], a, b, d, e, f, g, h, cc, t1, t2;
  for (int i = 0; i < 16; i++)
    w[i] = (uint32_t)p[4 * i] << 24 | (uint32_t)p[4 * i + 1] << 16 | (uint32_t)p[4 * i + 2] << 8 | p[4 * i + 3];
  for (int i = 16; i < 64; i++) {
    uint32_t s0 = MK_SHA_ROR_(w[i - 15], 7) ^ MK_SHA_ROR_(w[i - 15], 18) ^ (w[i - 15] >> 3);
    uint32_t s1 = MK_SHA_ROR_(w[i - 2], 17) ^ MK_SHA_ROR_(w[i - 2], 19) ^ (w[i - 2] >> 10);
#if defined(MK_MUTATE) && MK_MUTATE == 4081
    w[i] = w[i - 16] + s0 + w[i - 6] + s1;
#else
    w[i] = w[i - 16] + s0 + w[i - 7] + s1;
#endif
  }
  a = c->h[0]; b = c->h[1]; cc = c->h[2]; d = c->h[3]; e = c->h[4]; f = c->h[5]; g = c->h[6]; h = c->h[7];
  for (int i = 0; i < 64; i++) {
    t1 = h + (MK_SHA_ROR_(e, 6) ^ MK_SHA_ROR_(e, 11) ^ MK_SHA_ROR_(e, 25)) + ((e & f) ^ (~e & g)) + mk_sha256_k_[i] + w[i];
    t2 = (MK_SHA_ROR_(a, 2) ^ MK_SHA_ROR_(a, 13) ^ MK_SHA_ROR_(a, 22)) + ((a & b) ^ (a & cc) ^ (b & cc));
    h = g; g = f; f = e; e = d + t1; d = cc; cc = b; b = a; a = t1 + t2;
  }
  c->h[0] += a; c->h[1] += b; c->h[2] += cc; c->h[3] += d;
  c->h[4] += e; c->h[5] += f; c->h[6] += g; c->h[7] += h;
}

#if MK_SHA_X86_
/* x86's SHA instructions: the rounds four at a time, the message schedule with sha256msg1 and sha256msg2, the state
   kept as ABEF and CDGH the way sha256rnds2 wants it. About 5x the portable rounds. */
__attribute__((target("sha,sse4.1"))) static inline void mk_sha256_blocks_ni_(uint32_t h[8], const unsigned char *p, size_t n) {
#if defined(MK_MUTATE) && MK_MUTATE == 4082
  const __m128i mask = _mm_set_epi64x(0x0c0d0e0f08090a0bULL, 0x0405060700010302ULL);
#else
  const __m128i mask = _mm_set_epi64x(0x0c0d0e0f08090a0bULL, 0x0405060700010203ULL);
#endif
  __m128i t = _mm_shuffle_epi32(_mm_loadu_si128((const __m128i *)&h[0]), 0xB1);   /* CDAB */
  __m128i s1 = _mm_shuffle_epi32(_mm_loadu_si128((const __m128i *)&h[4]), 0x1B);  /* EFGH */
  __m128i s0 = _mm_alignr_epi8(t, s1, 8);                                          /* ABEF */
  s1 = _mm_blend_epi16(s1, t, 0xF0);                                               /* CDGH */
  for (; n--; p += 64) {
    __m128i abef = s0, cdgh = s1, w[4];
    for (int i = 0; i < 16; i++) {
      if (i < 4) w[i] = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i *)(p + 16 * i)), mask);
      else {
        __m128i a = w[i & 3], b = w[(i + 1) & 3], c = w[(i + 2) & 3], d = w[(i + 3) & 3];
        w[i & 3] = _mm_sha256msg2_epu32(_mm_add_epi32(_mm_sha256msg1_epu32(a, b), _mm_alignr_epi8(d, c, 4)), d);
      }
      __m128i m = _mm_add_epi32(w[i & 3], _mm_loadu_si128((const __m128i *)&mk_sha256_k_[4 * i]));
      s1 = _mm_sha256rnds2_epu32(s1, s0, m);
      s0 = _mm_sha256rnds2_epu32(s0, s1, _mm_shuffle_epi32(m, 0x0E));
    }
    s0 = _mm_add_epi32(s0, abef);
    s1 = _mm_add_epi32(s1, cdgh);
  }
  t = _mm_shuffle_epi32(s0, 0x1B);    /* FEBA */
  s1 = _mm_shuffle_epi32(s1, 0xB1);   /* DCHG */
  _mm_storeu_si128((__m128i *)&h[0], _mm_blend_epi16(t, s1, 0xF0));   /* DCBA */
  _mm_storeu_si128((__m128i *)&h[4], _mm_alignr_epi8(s1, t, 8));      /* HGFE */
}
#endif

/* n blocks of 64 bytes */
static inline void mk_sha256_blocks_(mk_sha256_ctx *c, const unsigned char *p, size_t n)
{
#if MK_SHA_X86_
	if (!c->portable && mk_sha_ni()) {
		mk_sha256_blocks_ni_(c->h, p, n);
		return;
	}
#endif
	for (; n--; p += 64)
		mk_sha256_block_(c, p);
}

static inline void mk_sha256_init(mk_sha256_ctx *c)
{
	static const uint32_t h0[8] = { 0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
					0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19 };

	memcpy(c->h, h0, sizeof h0);
	c->bytes = 0;
	c->portable = 0;
}

static inline void mk_sha256_init_portable(mk_sha256_ctx *c)
{
	mk_sha256_init(c);
#if !(defined(MK_MUTATE) && MK_MUTATE == 4083)
	c->portable = 1;
#endif
}

static inline int mk_sha256_uses_ni(const mk_sha256_ctx *c)
{
	return !c->portable && mk_sha_ni();
}

static inline void mk_sha256_update(mk_sha256_ctx *c, const void *data, size_t n)
{
	const unsigned char *p = (const unsigned char *)data;
	size_t used = c->bytes % 64;

	if (!n)
		return;
	c->bytes += n;
	if (used) {
		size_t take = 64 - used < n ? 64 - used : n;

		memcpy(c->block + used, p, take);
		p += take;
		n -= take;
#if defined(MK_MUTATE) && MK_MUTATE == 4085
		if (used + take < 63)
#else
		if (used + take < 64)
#endif
			return;
		mk_sha256_blocks_(c, c->block, 1);
	}
	if (n >= 64) {
		mk_sha256_blocks_(c, p, n / 64);
		p += n / 64 * 64;
		n %= 64;
	}
	memcpy(c->block, p, n);
}

static inline void mk_sha256_final(mk_sha256_ctx *c, unsigned char out[32])
{
	uint64_t bits = c->bytes * 8;
	size_t used = c->bytes % 64, padlen = (used < 56 ? 56 : 120) - used;
	unsigned char pad[72] = { 0x80 };
	int i;

	for (i = 0; i < 8; i++)
#if defined(MK_MUTATE) && MK_MUTATE == 4084
		pad[padlen + i] = (unsigned char)(bits >> 8 * i);
#else
		pad[padlen + i] = (unsigned char)(bits >> (56 - 8 * i));
#endif
	mk_sha256_update(c, pad, padlen + 8);
	for (i = 0; i < 32; i++)
		out[i] = (unsigned char)(c->h[i / 4] >> (24 - 8 * (i % 4)));
}

static inline void mk_sha256(const void *p, size_t n, unsigned char out[32])
{
	mk_sha256_ctx c;

	mk_sha256_init(&c);
	mk_sha256_update(&c, p, n);
	mk_sha256_final(&c, out);
}

/* SHA-1 */
static inline void mk_sha1_block_(uint32_t h[5], const unsigned char *p)
{
	uint32_t w[80], a, b, c, d, e, f, k, t;
	int i;

	for (i = 0; i < 16; i++)
		w[i] = (uint32_t)p[4 * i] << 24 | (uint32_t)p[4 * i + 1] << 16 |
		       (uint32_t)p[4 * i + 2] << 8 | p[4 * i + 3];
	for (; i < 80; i++)
		w[i] = MK_SHA_ROL_(w[i - 3] ^ w[i - 8] ^ w[i - 14] ^ w[i - 16], 1);
	a = h[0], b = h[1], c = h[2], d = h[3], e = h[4];
	for (i = 0; i < 80; i++) {
		if (i < 20)
#if defined(MK_MUTATE) && MK_MUTATE == 4086
			f = (b & c) | (~b & d), k = 0x5a827998;
#else
			f = (b & c) | (~b & d), k = 0x5a827999;
#endif
		else if (i < 40)
			f = b ^ c ^ d, k = 0x6ed9eba1;
		else if (i < 60)
			f = (b & c) | (b & d) | (c & d), k = 0x8f1bbcdc;
		else
			f = b ^ c ^ d, k = 0xca62c1d6;
		t = MK_SHA_ROL_(a, 5) + f + e + k + w[i];
		e = d, d = c, c = MK_SHA_ROL_(b, 30), b = a, a = t;
	}
	h[0] += a, h[1] += b, h[2] += c, h[3] += d, h[4] += e;
}

#if MK_SHA_X86_
/*
 * x86's SHA instructions, as in Intel's reference (Gulley et al., 2013, "Intel SHA Extensions: New Instructions
 * Supporting the Secure Hash Algorithm on Intel Architecture Processors"): the rounds four at a time with sha1rnds4,
 * E carried by sha1nexte, the message schedule by sha1msg1, sha1msg2 and xor. About 6x the portable rounds.
 */
#define MK_SHA1_R4_(e_in, e_out, msg, f)                                    \
	e_in = _mm_sha1nexte_epu32(e_in, msg);                     \
	e_out = abcd;                                              \
	abcd = _mm_sha1rnds4_epu32(abcd, e_in, f)

__attribute__((target("sha,sse4.1"))) static inline void mk_sha1_blocks_ni_(uint32_t h[5], const unsigned char *p, size_t n)
{
#if defined(MK_MUTATE) && MK_MUTATE == 4087
	const __m128i mask = _mm_set_epi64x(0x0001020304050706ULL, 0x08090a0b0c0d0e0fULL);
#else
	const __m128i mask = _mm_set_epi64x(0x0001020304050607ULL, 0x08090a0b0c0d0e0fULL);
#endif
	__m128i abcd, e0, e1, m0, m1, m2, m3, abcd_save, e0_save;

	abcd = _mm_shuffle_epi32(_mm_loadu_si128((const __m128i *)h), 0x1B);
	e0 = _mm_set_epi32((int)h[4], 0, 0, 0);
	for (; n--; p += 64) {
		abcd_save = abcd;
		e0_save = e0;
		m0 = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i *)p), mask);
		m1 = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i *)(p + 16)), mask);
		m2 = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i *)(p + 32)), mask);
		m3 = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i *)(p + 48)), mask);

		/* rounds 0-3 */
		e0 = _mm_add_epi32(e0, m0);
		e1 = abcd;
		abcd = _mm_sha1rnds4_epu32(abcd, e0, 0);
		/* 4-7 */
		MK_SHA1_R4_(e1, e0, m1, 0);
		m0 = _mm_sha1msg1_epu32(m0, m1);
		/* 8-11 */
		MK_SHA1_R4_(e0, e1, m2, 0);
		m1 = _mm_sha1msg1_epu32(m1, m2);
		m0 = _mm_xor_si128(m0, m2);
		/* 12-15 */
		e1 = _mm_sha1nexte_epu32(e1, m3);
		e0 = abcd;
		m0 = _mm_sha1msg2_epu32(m0, m3);
		abcd = _mm_sha1rnds4_epu32(abcd, e1, 0);
		m2 = _mm_sha1msg1_epu32(m2, m3);
		m1 = _mm_xor_si128(m1, m3);
		/* 16-19 */
		e0 = _mm_sha1nexte_epu32(e0, m0);
		e1 = abcd;
		m1 = _mm_sha1msg2_epu32(m1, m0);
		abcd = _mm_sha1rnds4_epu32(abcd, e0, 0);
		m3 = _mm_sha1msg1_epu32(m3, m0);
		m2 = _mm_xor_si128(m2, m0);
		/* 20-23 */
		e1 = _mm_sha1nexte_epu32(e1, m1);
		e0 = abcd;
		m2 = _mm_sha1msg2_epu32(m2, m1);
		abcd = _mm_sha1rnds4_epu32(abcd, e1, 1);
		m0 = _mm_sha1msg1_epu32(m0, m1);
		m3 = _mm_xor_si128(m3, m1);
		/* 24-27 */
		e0 = _mm_sha1nexte_epu32(e0, m2);
		e1 = abcd;
		m3 = _mm_sha1msg2_epu32(m3, m2);
		abcd = _mm_sha1rnds4_epu32(abcd, e0, 1);
		m1 = _mm_sha1msg1_epu32(m1, m2);
		m0 = _mm_xor_si128(m0, m2);
		/* 28-31 */
		e1 = _mm_sha1nexte_epu32(e1, m3);
		e0 = abcd;
		m0 = _mm_sha1msg2_epu32(m0, m3);
		abcd = _mm_sha1rnds4_epu32(abcd, e1, 1);
		m2 = _mm_sha1msg1_epu32(m2, m3);
		m1 = _mm_xor_si128(m1, m3);
		/* 32-35 */
		e0 = _mm_sha1nexte_epu32(e0, m0);
		e1 = abcd;
		m1 = _mm_sha1msg2_epu32(m1, m0);
		abcd = _mm_sha1rnds4_epu32(abcd, e0, 1);
		m3 = _mm_sha1msg1_epu32(m3, m0);
		m2 = _mm_xor_si128(m2, m0);
		/* 36-39 */
		e1 = _mm_sha1nexte_epu32(e1, m1);
		e0 = abcd;
		m2 = _mm_sha1msg2_epu32(m2, m1);
		abcd = _mm_sha1rnds4_epu32(abcd, e1, 1);
		m0 = _mm_sha1msg1_epu32(m0, m1);
		m3 = _mm_xor_si128(m3, m1);
		/* 40-43 */
		e0 = _mm_sha1nexte_epu32(e0, m2);
		e1 = abcd;
		m3 = _mm_sha1msg2_epu32(m3, m2);
		abcd = _mm_sha1rnds4_epu32(abcd, e0, 2);
		m1 = _mm_sha1msg1_epu32(m1, m2);
		m0 = _mm_xor_si128(m0, m2);
		/* 44-47 */
		e1 = _mm_sha1nexte_epu32(e1, m3);
		e0 = abcd;
		m0 = _mm_sha1msg2_epu32(m0, m3);
		abcd = _mm_sha1rnds4_epu32(abcd, e1, 2);
		m2 = _mm_sha1msg1_epu32(m2, m3);
		m1 = _mm_xor_si128(m1, m3);
		/* 48-51 */
		e0 = _mm_sha1nexte_epu32(e0, m0);
		e1 = abcd;
		m1 = _mm_sha1msg2_epu32(m1, m0);
		abcd = _mm_sha1rnds4_epu32(abcd, e0, 2);
		m3 = _mm_sha1msg1_epu32(m3, m0);
		m2 = _mm_xor_si128(m2, m0);
		/* 52-55 */
		e1 = _mm_sha1nexte_epu32(e1, m1);
		e0 = abcd;
		m2 = _mm_sha1msg2_epu32(m2, m1);
		abcd = _mm_sha1rnds4_epu32(abcd, e1, 2);
		m0 = _mm_sha1msg1_epu32(m0, m1);
		m3 = _mm_xor_si128(m3, m1);
		/* 56-59 */
		e0 = _mm_sha1nexte_epu32(e0, m2);
		e1 = abcd;
		m3 = _mm_sha1msg2_epu32(m3, m2);
		abcd = _mm_sha1rnds4_epu32(abcd, e0, 2);
		m1 = _mm_sha1msg1_epu32(m1, m2);
		m0 = _mm_xor_si128(m0, m2);
		/* 60-63 */
		e1 = _mm_sha1nexte_epu32(e1, m3);
		e0 = abcd;
		m0 = _mm_sha1msg2_epu32(m0, m3);
		abcd = _mm_sha1rnds4_epu32(abcd, e1, 3);
		m2 = _mm_sha1msg1_epu32(m2, m3);
		m1 = _mm_xor_si128(m1, m3);
		/* 64-67 */
		e0 = _mm_sha1nexte_epu32(e0, m0);
		e1 = abcd;
		m1 = _mm_sha1msg2_epu32(m1, m0);
		abcd = _mm_sha1rnds4_epu32(abcd, e0, 3);
		m3 = _mm_sha1msg1_epu32(m3, m0);
		m2 = _mm_xor_si128(m2, m0);
		/* 68-71 */
		e1 = _mm_sha1nexte_epu32(e1, m1);
		e0 = abcd;
		m2 = _mm_sha1msg2_epu32(m2, m1);
		abcd = _mm_sha1rnds4_epu32(abcd, e1, 3);
		m3 = _mm_xor_si128(m3, m1);
		/* 72-75 */
		e0 = _mm_sha1nexte_epu32(e0, m2);
		e1 = abcd;
		m3 = _mm_sha1msg2_epu32(m3, m2);
		abcd = _mm_sha1rnds4_epu32(abcd, e0, 3);
		/* 76-79 */
		e1 = _mm_sha1nexte_epu32(e1, m3);
		e0 = abcd;
		abcd = _mm_sha1rnds4_epu32(abcd, e1, 3);

		e0 = _mm_sha1nexte_epu32(e0, e0_save);
		abcd = _mm_add_epi32(abcd, abcd_save);
	}
	abcd = _mm_shuffle_epi32(abcd, 0x1B);
	_mm_storeu_si128((__m128i *)h, abcd);
	h[4] = (uint32_t)_mm_extract_epi32(e0, 3);
}
#undef MK_SHA1_R4_
#endif

static inline void mk_sha1_blocks_(mk_sha1_ctx *c, const unsigned char *p, size_t n)
{
#if MK_SHA_X86_
	if (!c->portable && mk_sha_ni()) {
		mk_sha1_blocks_ni_(c->h, p, n);
		return;
	}
#endif
	for (; n--; p += 64)
		mk_sha1_block_(c->h, p);
}

static inline void mk_sha1_init(mk_sha1_ctx *c)
{
	c->h[0] = 0x67452301;
	c->h[1] = 0xefcdab89;
	c->h[2] = 0x98badcfe;
	c->h[3] = 0x10325476;
	c->h[4] = 0xc3d2e1f0;
	c->bytes = 0;
	c->portable = 0;
}

static inline void mk_sha1_init_portable(mk_sha1_ctx *c)
{
	mk_sha1_init(c);
	c->portable = 1;
}

static inline int mk_sha1_uses_ni(const mk_sha1_ctx *c)
{
	return !c->portable && mk_sha_ni();
}

static inline void mk_sha1_update(mk_sha1_ctx *c, const void *data, size_t n)
{
	const unsigned char *p = (const unsigned char *)data;
	size_t used = c->bytes % 64;

	if (!n)
		return;
	c->bytes += n;
	if (used) {
		size_t take = 64 - used < n ? 64 - used : n;

		memcpy(c->block + used, p, take);
		p += take;
		n -= take;
		if (used + take < 64)
			return;
		mk_sha1_blocks_(c, c->block, 1);
	}
	if (n >= 64) {
		mk_sha1_blocks_(c, p, n / 64);
		p += n / 64 * 64;
		n %= 64;
	}
#if defined(MK_MUTATE) && MK_MUTATE == 4089
	memcpy(c->block, p, n ? n - 1 : 0);
#else
	memcpy(c->block, p, n);
#endif
}

static inline void mk_sha1_final(mk_sha1_ctx *c, unsigned char out[20])
{
#if defined(MK_MUTATE) && MK_MUTATE == 4088
	uint64_t bits = c->bytes * 8 + 8;
#else
	uint64_t bits = c->bytes * 8;
#endif
	size_t used = c->bytes % 64, padlen = (used < 56 ? 56 : 120) - used;
	unsigned char pad[72] = { 0x80 };
	int i;

	for (i = 0; i < 8; i++)
		pad[padlen + i] = (unsigned char)(bits >> (56 - 8 * i));
	mk_sha1_update(c, pad, padlen + 8);
	for (i = 0; i < 20; i++)
		out[i] = (unsigned char)(c->h[i / 4] >> (24 - 8 * (i % 4)));
}

static inline void mk_sha1(const void *p, size_t n, unsigned char out[20])
{
	mk_sha1_ctx c;

	mk_sha1_init(&c);
	mk_sha1_update(&c, p, n);
	mk_sha1_final(&c, out);
}
#undef MK_SHA_ROR_
#undef MK_SHA_ROL_
#endif
