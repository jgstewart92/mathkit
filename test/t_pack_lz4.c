/* Hand-encoded LZ4 records. The block examples depend only on the published
   token, distance, match length and final-literal rules. */
#include "../include/mk_pack_lz4.h"
#include "t.h"

static void put32(uint8_t *p, uint32_t value)
{
    for (unsigned i = 0; i < 4; ++i) p[i] = (uint8_t)(value >> (8 * i));
}

static size_t header(uint8_t *p, unsigned flags, unsigned block_id, uint64_t size)
{
    put32(p, UINT32_C(0x184d2204));
    p[4] = (uint8_t)flags;
    p[5] = (uint8_t)(block_id << 4);
    size_t at = 6;
    if (flags & 8u)
        for (unsigned i = 0; i < 8; ++i) p[at++] = (uint8_t)(size >> (8 * i));
    if (flags & 1u) { put32(p + at, UINT32_C(0xb0607080)); at += 4; }
    p[at] = (uint8_t)(mk_pk_xxh32(p + 4, at - 4) >> 8);
    return at + 1;
}

static size_t block(uint8_t *p, uint32_t word, const uint8_t *data, int checksum)
{
    const size_t len = word & UINT32_C(0x7fffffff);
    put32(p, word);
    if (len) memcpy(p + 4, data, len);
    if (checksum) put32(p + 4 + len, mk_pk_xxh32(p + 4, len));
    return 4 + len + (checksum ? 4 : 0);
}

static size_t footer(uint8_t *p, const uint8_t *content, size_t n)
{
    put32(p, 0);
    if (!content) return 4;
    put32(p + 4, mk_pk_xxh32(content, n));
    return 8;
}

static int block_bytes(const uint8_t *p, size_t n, const uint8_t *expected, size_t want)
{
    uint8_t out[400];
    size_t made = 0;
    return want <= sizeof out &&
           mk_pk_lz_block(p, n, out, 0, 0, want, &made) &&
           made == want && !memcmp(out, expected, want);
}

static int single_frame(const uint8_t *p, size_t n, const uint8_t *expected, size_t want)
{
    uint8_t out[400];
    size_t used = 0, made = 0;
    return want <= sizeof out &&
           mk_pk_lz_read(p, n, NULL, SIZE_MAX, &used, &made) && used == n && made == want &&
           mk_pk_lz_read(p, n, out, want, &used, &made) && used == n && made == want &&
           !memcmp(out, expected, want);
}

static void sequences(void)
{
    const uint8_t repeated[] = {0x38,'a','b','c',3,0,0x50,'1','2','3','4','5'};
    const uint8_t expected[] = "abcabcabcabcabc12345";
    CHECK(block_bytes(repeated, sizeof repeated, expected, sizeof expected - 1),
          "LZ4 overlapping distance-three match repeats the three-byte prefix");

    uint8_t literal[273] = {0xff, 255, 0}, plain[270];
    for (size_t i = 0; i < sizeof plain; ++i) literal[3 + i] = plain[i] = (uint8_t)i;
    size_t end = 0;
    int ext = block_bytes(literal, sizeof literal, plain, sizeof plain) &&
              !mk_pk_lz_block(literal, 2, NULL, 0, 0, SIZE_MAX, &end);
    CHECK(ext, "LZ4 extended literal length ends at zero and ignores the unused last nibble");

    const uint8_t exact[] = {0x13, 'a', 1, 0, 0x50, 1, 2, 3, 4, 5};
    const uint8_t good[] = {'a','a','a','a','a','a','a','a',1,2,3,4,5};
    uint8_t broken[sizeof exact];
    memcpy(broken, exact, sizeof exact);
    broken[0] = 0x12;
    int valid = block_bytes(exact, sizeof exact, good, sizeof good) &&
                !mk_pk_lz_block(broken, sizeof broken, NULL, 0, 0, 32, &end);
    memcpy(broken, exact, sizeof exact);
    broken[4] = 0x40;
    valid &= !mk_pk_lz_block(broken, sizeof broken - 1, NULL, 0, 0, 32, &end);
    memcpy(broken, exact, sizeof exact);
    broken[2] = 0;
    valid &= !mk_pk_lz_block(broken, sizeof broken, NULL, 0, 0, 32, &end);
    CHECK(valid, "LZ4 final five literals, last match twelve bytes from end, and nonzero distance");
}

static void frames(void)
{
    uint8_t frame[600], dst[50];
    size_t used = 0, made = 0;
    const uint8_t prefix[] = "xyz", suffix[] = {3,3,0,0x50,'a','b','c','d','e'};
    const uint8_t plain[] = "xyzxyzxyzxabcde";
    size_t pos = header(frame, 0x40, 4, 0);
    pos += block(frame + pos, UINT32_C(0x80000003), prefix, 0);
    pos += block(frame + pos, sizeof suffix, suffix, 0);
    pos += footer(frame + pos, NULL, 0);
    int history_ok = single_frame(frame, pos, plain, sizeof plain - 1);
    header(frame, 0x60, 4, 0);
    history_ok &= !mk_pk_lz_read(frame, pos, dst, sizeof dst, &used, &made);
    CHECK(history_ok, "LZ4 linked blocks use prior raw bytes and independent blocks reset the history");

    pos = header(frame, 0x69, 4, 3);
    const size_t hc = pos - 1;
    pos += block(frame + pos, UINT32_C(0x80000003), prefix, 0);
    pos += footer(frame + pos, NULL, 0);
    int headers = single_frame(frame, pos, prefix, 3);
    frame[hc] ^= 1;
    headers &= !mk_pk_lz_read(frame, pos, dst, sizeof dst, &used, &made);
    header(frame, 0x69, 4, 4);
    headers &= !mk_pk_lz_read(frame, pos, dst, sizeof dst, &used, &made);
    header(frame, 0x6b, 4, 3);
    headers &= !mk_pk_lz_read(frame, pos, dst, sizeof dst, &used, &made);
    CHECK(headers, "LZ4 optional size and dictionary identifier are covered by the descriptor checksum");

    pos = header(frame, 0x74, 4, 0);
    pos += block(frame + pos, UINT32_C(0x80000000), prefix, 1);
    const size_t empty_checksum = pos - 4;
    pos += block(frame + pos, UINT32_C(0x80000003), prefix, 1);
    pos += footer(frame + pos, prefix, 3);
    int sums = single_frame(frame, pos, prefix, 3);
    frame[empty_checksum] ^= 1;
    sums &= !mk_pk_lz_read(frame, pos, dst, sizeof dst, &used, &made);
    frame[empty_checksum] ^= 1;
    frame[pos - 1] ^= 1;
    sums &= !mk_pk_lz_read(frame, pos, dst, sizeof dst, &used, &made);
    CHECK(sums, "LZ4 checksums cover stored blocks including empty raw blocks and all decoded content");

    uint8_t run[276] = {0x1f, 'r', 1, 0};
    size_t extra = 65537 - 1 - 5 - 19, k = 4;
    while (extra >= 255) { run[k++] = 255; extra -= 255; }
    run[k++] = (uint8_t)extra;
    run[k++] = 0x50;
    memset(run + k, 'r', 5);
    k += 5;
    pos = header(frame, 0x60, 5, 0);
    pos += block(frame + pos, (uint32_t)k, run, 0);
    pos += footer(frame + pos, NULL, 0);
    int size_ok = mk_pk_lz_read(frame, pos, NULL, 65537, &used, &made) && made == 65537 &&
                  !mk_pk_lz_read(frame, pos, NULL, 65536, &used, &made);
    header(frame, 0x60, 4, 0);
    size_ok &= !mk_pk_lz_read(frame, pos, NULL, SIZE_MAX, &used, &made);
    CHECK(size_ok, "LZ4 maximum applies to restored block size and the output capacity");

    put32(frame, UINT32_C(0x184c2102));
    const uint8_t literal[] = {0x30, 'x','y','z'};
    pos = 4 + block(frame + 4, sizeof literal, literal, 0);
    int old = single_frame(frame, pos, prefix, 3);
    put32(frame + pos, UINT32_C(0x184d2204));
    old &= mk_pk_lz_read(frame, pos + 4, dst, sizeof dst, &used, &made) && used == pos && made == 3;
    put32(frame + pos, 0);
    old &= single_frame(frame, pos + 4, prefix, 3);
    CHECK(old, "legacy LZ4 recognizes end of file, following frame, and the zero end marker");
}

int main(void)
{
    sequences();
    frames();
    return wrong;
}
