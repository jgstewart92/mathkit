/* mk_text.h: every scalar value encoded and decoded back; every sequence of one to three bytes, and of four with
   lead bytes F0-F4 and every second byte, decoded exactly as RFC 3629's table of well-formed sequences allows;
   truncations at the buffer's end; RFC 4648's base64 test vectors both ways; every padding and alphabet refusal. */
#include "../include/mk_text.h"
#include "t.h"
#include <string.h>

/* RFC 3629 section 4 (Table 3-7 of the Unicode standard): whether b[0..n) is one well-formed sequence */
static int t_wellformed(const unsigned char *b, size_t n)
{
    unsigned lo = 0x80, hi = 0xBF;
    size_t need;
    if (b[0] < 0x80) need = 0;
    else if (b[0] >= 0xC2 && b[0] <= 0xDF) need = 1;
    else if (b[0] >= 0xE0 && b[0] <= 0xEF) { need = 2; if (b[0] == 0xE0) lo = 0xA0; if (b[0] == 0xED) hi = 0x9F; }
    else if (b[0] >= 0xF0 && b[0] <= 0xF4) { need = 3; if (b[0] == 0xF0) lo = 0x90; if (b[0] == 0xF4) hi = 0x8F; }
    else return 0;
    if (n != need + 1) return 0;
    for (size_t k = 1; k <= need; ++k)
        if (b[k] < (k == 1 ? lo : 0x80) || b[k] > (k == 1 ? hi : 0xBF)) return 0;
    return 1;
}

static void utf8(void)
{
    unsigned char b[6], guard[8];
    char out[5];
    uint32_t c, back;
    long bad = 0, tried = 0, accepted = 0;

    for (c = 0; c <= 0x10FFFF; ++c) {
        size_t k = mk_utf8_put(c, out);
        int surrogate = c >= 0xD800 && c <= 0xDFFF;
        if (surrogate) { bad += k != 0; continue; }
        size_t want = c < 0x80 ? 1 : c < 0x800 ? 2 : c < 0x10000 ? 3 : 4;
        bad += k != want || !t_wellformed((unsigned char *)out, k) || mk_utf8_get((unsigned char *)out, k, 0, &back) != k || back != c;
    }
    bad += mk_utf8_put(0x110000, out) != 0 || mk_utf8_put(0xFFFFFFFF, out) != 0;
    CHECK(!bad, "every scalar value U+0000-U+10FFFF is written in its shortest form and read back; surrogates and "
          "values past U+10FFFF are refused (%ld wrong)", bad);
    bad = 0;
    for (unsigned x = 0; x < 1u << 24; ++x) {
        b[0] = (unsigned char)(x >> 16), b[1] = (unsigned char)(x >> 8), b[2] = (unsigned char)x;
        for (size_t n = 1; n <= 3; ++n) {
            if (n < 3 && (x & ((1u << 8 * (3 - n)) - 1))) continue;
            size_t k = mk_utf8_get(b, n, 0, &c);
            int ok = 0;
            for (size_t m = 1; m <= n; ++m)
                if (t_wellformed(b, m)) ok = (int)m;
            ++tried;
            accepted += k != 0;
            bad += k != (size_t)ok;
        }
    }
    for (unsigned lead = 0xF0; lead <= 0xF4; ++lead)
        for (unsigned x = 0; x < 1u << 24; x += 1 + (x & 0x3F)) {
            b[0] = (unsigned char)lead, b[1] = (unsigned char)(x >> 16), b[2] = (unsigned char)(x >> 8), b[3] = (unsigned char)x;
            size_t k = mk_utf8_get(b, 4, 0, &c);
            ++tried;
            accepted += k != 0;
            bad += k != (t_wellformed(b, 4) ? 4u : 0u);
        }
    CHECK(!bad, "%ld byte sequences decoded as RFC 3629's table allows: %ld accepted, the rest (overlongs, surrogates, "
          "past U+10FFFF, bad leads and continuations, cut short) refused (%ld wrong)", tried, accepted, bad);
    /* a sequence cut by the buffer's end, the bytes after it a valid continuation */
    memcpy(guard, "\xE2\x82\xAC\xF0\x9F\x98\x80", 7);
    bad = 0;
    for (size_t n = 1; n < 3; ++n) bad += mk_utf8_get(guard, n, 0, &c) != 0;
    for (size_t n = 4; n < 7; ++n) bad += mk_utf8_get(guard, n, 3, &c) != 0;
    bad += mk_utf8_get(guard, 3, 3, &c) != 0 || mk_utf8_get(guard, 7, 3, &c) != 4 || c != 0x1F600;
    CHECK(!bad, "a sequence cut by the buffer's end is refused though the next byte would complete it; an index at "
          "the end is refused");
    static const unsigned char named[][4] = { { 0xC0, 0xAF }, { 0xE0, 0x80, 0xAF }, { 0xED, 0xA0, 0x80 }, { 0xF4, 0x90, 0x80, 0x80 } };
    static const size_t len[4] = { 2, 3, 3, 4 };
    bad = 0;
    for (int i = 0; i < 4; ++i) bad += mk_utf8_get(named[i], len[i], 0, &c) != 0;
    CHECK(!bad, "the overlong slashes C0 AF and E0 80 AF, the surrogate ED A0 80 and F4 90 80 80 (U+110000) are refused");
}

static void base64(void)
{
    static const char *const raw[7] = { "", "f", "fo", "foo", "foob", "fooba", "foobar" };
    static const char *const enc[7] = { "", "Zg==", "Zm8=", "Zm9v", "Zm9vYg==", "Zm9vYmE=", "Zm9vYmFy" };
    static const char *const refused[] = { "Zg=", "Zg", "Z===", "Zg=A", "Zg==Zg==", "Zm9v=Zg=", "Zh==", "Zm9=", "Zm 9",
                                           "Zm9v\n", "Zm-_", "====" };
    char e[16];
    unsigned char d[16], all[256];
    size_t n = 0;
    int bad = 0;

    for (int i = 0; i < 7; ++i) {
        size_t k = mk_base64_encode(raw[i], strlen(raw[i]), e);
        bad += k != strlen(enc[i]) || k != mk_base64_encoded_size(strlen(raw[i])) || memcmp(e, enc[i], k);
        bad += mk_base64_decode(enc[i], strlen(enc[i]), d, sizeof d, &n) != 0 || n != strlen(raw[i]) || memcmp(d, raw[i], n);
    }
    CHECK(!bad, "RFC 4648 section 10's base64 vectors, encoded and decoded");
    bad = 0;
    for (unsigned v = 0; v < 64; ++v) bad += mk_base64_digit((unsigned char)mk_base64_char(v)) != (int)v;
    for (unsigned c = 0; c < 256; ++c) bad += (mk_base64_digit(c) >= 0) != (strchr("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/", (int)c) && c);
    for (unsigned i = 0; i < 256; ++i) all[i] = (unsigned char)(255 - i);
    {
        static char e2[400];
        static unsigned char d2[300];
        size_t k = mk_base64_encode(all, 256, e2);
        bad += k != 344 || mk_base64_decode(e2, k, d2, 256, &n) != 0 || n != 256 || memcmp(d2, all, 256) ||
               mk_base64_decode(e2, k, d2, 255, &n) == 0;
    }
    CHECK(!bad, "every digit is its own value's character, no other byte is a digit; all 256 byte values make the "
          "round trip; an output one byte short is refused");
    bad = 0;
    for (size_t i = 0; i < sizeof refused / sizeof *refused; ++i)
        bad += mk_base64_decode(refused[i], strlen(refused[i]), d, sizeof d, &n) == 0;
    CHECK(!bad, "refused: lengths not a multiple of 4, '=' anywhere but the end, three '=', padding with unused bits "
          "set (Zh==, Zm9=), spaces, line breaks and the URL alphabet (%d of %zu accepted)", bad, sizeof refused / sizeof *refused);
    {
        const size_t top = SIZE_MAX / 4 * 3; /* the largest length whose text, SIZE_MAX - 3 bytes, still fits */
        CHECK(mk_base64_encoded_size(top) == SIZE_MAX - 3 && mk_base64_encoded_size(top - 1) == SIZE_MAX - 3 &&
              mk_base64_encoded_size(top + 1) == 0 && mk_base64_encoded_size(SIZE_MAX) == 0,
              "encoded size at the top: %zu bytes give SIZE_MAX - 3, one more gives 0", top);
    }
}

int main(void)
{
    utf8();
    base64();
    return wrong;
}
