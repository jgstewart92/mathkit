/* UTF-8 (RFC 3629) and base64 (RFC 4648 section 4).

   mk_utf8_get(s, size, i, &c) decodes the scalar value at s[i] (i < size) and returns the bytes it took, or 0 when
   i >= size, for a byte that cannot lead, a continuation byte that is missing (past size) or wrong, an overlong
   form, a surrogate (U+D800-U+DFFF) or a value over U+10FFFF. Each byte is checked before the next is read.
   mk_utf8_put(c, out) writes c's 1-4 bytes to out and returns their count, or 0 for a surrogate or a value over
   U+10FFFF (out untouched).

   mk_base64_char(v) is the digit of v's low 6 bits; mk_base64_digit(c) the value of digit c, or -1 for any other
   byte, '=' included. mk_base64_encode(src, n, dst) writes the padded text (mk_base64_encoded_size(n) bytes, no
   terminating zero) and returns its length. mk_base64_decode(src, n, dst, cap, &len) reads padded text strictly:
   its length a multiple of 4, '=' only as the last one or two bytes, no other byte outside the alphabet, the bits
   that padding leaves unused zero, the output within cap; it returns 0 and the length, or -1 (dst may then hold part
   of the output). Line breaks and other framing are the caller's. */
#ifndef MK_TEXT_H
#define MK_TEXT_H
#include <stddef.h>
#include <stdint.h>

static inline size_t mk_utf8_get(const unsigned char *s, size_t size, size_t i, uint32_t *c)
{
    unsigned char b;
    size_t need;
    uint32_t v, least;

    if (i >= size)
        return 0;
    b = s[i];
    if (b < 0x80) { *c = b; return 1; }
#if defined(MK_MUTATE) && MK_MUTATE == 4091
    if (b >= 0xC0 && b <= 0xDF) { need = 1; v = b & 0x1F; least = 0; }
#else
    if (b >= 0xC2 && b <= 0xDF) { need = 1; v = b & 0x1F; least = 0x80; }
#endif
    else if (b >= 0xE0 && b <= 0xEF) { need = 2; v = b & 0x0F; least = 0x800; }
    else if (b >= 0xF0 && b <= 0xF4) { need = 3; v = b & 0x07; least = 0x10000; }
    else return 0;
    for (size_t k = 1; k <= need; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 4093
        if ((s[i + k] & 0xC0) != 0x80) return 0;
#else
        if (i + k >= size || (s[i + k] & 0xC0) != 0x80) return 0;
#endif
        v = v << 6 | (s[i + k] & 0x3F);
    }
#if defined(MK_MUTATE) && MK_MUTATE == 4092
    if (v < least || v > 0x10FFFF) return 0;
#elif defined(MK_MUTATE) && MK_MUTATE == 4094
    if (v < least || (v >= 0xD800 && v <= 0xDFFF)) return 0;
#else
    if (v < least || v > 0x10FFFF || (v >= 0xD800 && v <= 0xDFFF)) return 0;
#endif
    *c = v;
    return need + 1;
}

static inline size_t mk_utf8_put(uint32_t c, char *out)
{
#if defined(MK_MUTATE) && MK_MUTATE == 4095
    if (c > 0x10FFFF) return 0;
#else
    if (c > 0x10FFFF || (c >= 0xD800 && c <= 0xDFFF)) return 0;
#endif
    if (c < 0x80) { out[0] = (char)c; return 1; }
    if (c < 0x800) { out[0] = (char)(0xC0 | c >> 6); out[1] = (char)(0x80 | (c & 0x3F)); return 2; }
#if defined(MK_MUTATE) && MK_MUTATE == 4096
    if (c < 0xFFFF) {
#else
    if (c < 0x10000) {
#endif
        out[0] = (char)(0xE0 | c >> 12); out[1] = (char)(0x80 | (c >> 6 & 0x3F)); out[2] = (char)(0x80 | (c & 0x3F));
        return 3;
    }
    out[0] = (char)(0xF0 | c >> 18); out[1] = (char)(0x80 | (c >> 12 & 0x3F)); out[2] = (char)(0x80 | (c >> 6 & 0x3F));
    out[3] = (char)(0x80 | (c & 0x3F));
    return 4;
}

/* The base64 digit of the low 6 bits of v */
static inline char mk_base64_char(unsigned v)
{
    return "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"[v & 63];
}

/* The 6-bit value of a base64 digit, or -1 for any other byte (including '=') */
static inline int mk_base64_digit(unsigned c)
{
    return c >= 'A' && c <= 'Z' ? (int)c - 'A' : c >= 'a' && c <= 'z' ? (int)c - 'a' + 26
         : c >= '0' && c <= '9' ? (int)c - '0' + 52 : c == '+' ? 62
#if defined(MK_MUTATE) && MK_MUTATE == 4097
         : c == '/' ? 62 : -1;
#else
         : c == '/' ? 63 : -1;
#endif
}

/* 4 for each 3 bytes or part of them; 0 when that passes SIZE_MAX */
static inline size_t mk_base64_encoded_size(size_t n)
{
    size_t groups = n / 3 + (n % 3 != 0);

    return groups > SIZE_MAX / 4 ? 0 : groups * 4;
}

static inline size_t mk_base64_encode(const void *src, size_t n, char *dst)
{
    const unsigned char *p = (const unsigned char *)src;
    size_t o = 0;

    for (; n >= 3; n -= 3, p += 3) {
        uint32_t v = (uint32_t)p[0] << 16 | (uint32_t)p[1] << 8 | p[2];
        dst[o++] = mk_base64_char(v >> 18);
        dst[o++] = mk_base64_char(v >> 12);
        dst[o++] = mk_base64_char(v >> 6);
        dst[o++] = mk_base64_char(v);
    }
    if (n) {
        uint32_t v = (uint32_t)p[0] << 16 | (n == 2 ? (uint32_t)p[1] << 8 : 0);
        dst[o++] = mk_base64_char(v >> 18);
        dst[o++] = mk_base64_char(v >> 12);
#if defined(MK_MUTATE) && MK_MUTATE == 4098
        dst[o++] = mk_base64_char(v >> 6);
#else
        dst[o++] = n == 2 ? mk_base64_char(v >> 6) : '=';
#endif
        dst[o++] = '=';
    }
    return o;
}

static inline int mk_base64_decode(const char *src, size_t n, unsigned char *dst, size_t cap, size_t *len)
{
    const unsigned char *s = (const unsigned char *)src;
    size_t o = 0;

    if (n % 4)
        return -1;
    for (size_t i = 0; i < n; i += 4) {
        int d[4], pad = 0;
        uint32_t v = 0;

        for (int k = 0; k < 4; k++) {
            d[k] = mk_base64_digit(s[i + k]);
#if defined(MK_MUTATE) && MK_MUTATE == 4100
            if (d[k] < 0 && s[i + k] == '=' && k >= 2)
#else
            if (d[k] < 0 && s[i + k] == '=' && k >= 2 && i + 4 == n && (k == 3 || s[i + 3] == '='))
#endif
                pad++, d[k] = 0;
            else if (d[k] < 0 || pad)
                return -1;
            v = v << 6 | (uint32_t)d[k];
        }
#if !(defined(MK_MUTATE) && MK_MUTATE == 4099)
        if ((pad == 1 && (v & 0xFF)) || (pad == 2 && (v & 0xFFFF)))
            return -1;
#endif
        if (3 - (size_t)pad > cap - o)
            return -1;
        dst[o++] = (unsigned char)(v >> 16);
        if (pad < 2)
            dst[o++] = (unsigned char)(v >> 8);
        if (pad < 1)
            dst[o++] = (unsigned char)v;
    }
    *len = o;
    return 0;
}
#endif
