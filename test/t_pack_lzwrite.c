/* LZ4 encoder checks. The independent shortest-path oracle enumerates all
   earlier offsets, all match lengths at each start, and every literal run. */
#include "../include/mk_pack_lzwrite.h"
#include "../include/mk_pack_lz4.h"
#include "t.h"

static uint32_t next_word(uint32_t *s)
{
    *s ^= *s << 13;
    *s ^= *s >> 17;
    *s ^= *s << 5;
    return *s;
}

static unsigned extra_bytes(unsigned code)
{
    unsigned bytes = 0;
    if (code >= 15) {
        code -= 15;
        ++bytes;
        while (code >= 255) { code -= 255; ++bytes; }
    }
    return bytes;
}

static unsigned oracle(const uint8_t *a, unsigned n)
{
    unsigned suffix[361], match_price[361];
    for (unsigned i = n + 1; i--;) {
        unsigned longest = 0;
        if (n - i >= 12) {
            for (unsigned earlier = 0; earlier < i; ++earlier) {
                unsigned k = 0;
                while (i + k < n - 5 && a[i + k] == a[earlier + k]) ++k;
                if (k > longest) longest = k;
            }
        }
        match_price[i] = UINT_MAX / 2;
        for (unsigned k = 4; k <= longest; ++k) {
            unsigned cand = 2 + extra_bytes(k - 4) + suffix[i + k];
            if (cand < match_price[i]) match_price[i] = cand;
        }
        suffix[i] = 1 + n - i + extra_bytes(n - i);
        for (unsigned q = i; q <= n; ++q) {
            unsigned price = 1 + q - i + extra_bytes(q - i) + match_price[q];
            if (price < suffix[i]) suffix[i] = price;
        }
    }
    return suffix[0];
}

static int shortest(void)
{
    uint8_t data[360], encoded[400], restored[360];
    uint32_t state = UINT32_C(0x5e21b537);
    for (unsigned sample = 0; sample < 240; ++sample) {
        unsigned n = sample < 235 ? 14 + next_word(&state) % 90 : 280 + 17 * (sample - 235);
        for (unsigned i = 0; i < n; ++i)
            data[i] = (uint8_t)(next_word(&state) % (sample % 4 + 2));
        if (sample >= 235) {
            if (sample & 1) memset(data, 'x', n);
            else for (unsigned i = 16; i < n - 8; ++i) data[i] = data[i - 11];
        }
        const size_t bytes = mk_pk_lzw_opt(data, n, encoded, sizeof encoded);
        size_t made = 0;
        if (!bytes || bytes != oracle(data, n) ||
            !mk_pk_lz_block(encoded, bytes, restored, 0, 0, n, &made) ||
            made != n || memcmp(restored, data, n)) return 0;
    }
    return 1;
}

static int two_blocks(void)
{
    const size_t first = (size_t)4 << 20, n = first + 1;
    uint8_t *p = (uint8_t *)calloc(n, 1), *frame = (uint8_t *)malloc(n + 64);
    if (!p || !frame) { free(p); free(frame); return 0; }
    p[first] = 173;
    const size_t bytes = mk_pk_lz_write(p, n, frame, n + 64, 0);
    size_t used = 0, made = 0;
    int ok = bytes >= 32 && (frame[4] & 32u) && mk_pk_u64(frame + 6) == n;
    if (ok) {
        size_t next = 19u + (mk_pk_u32(frame + 15) & UINT32_C(0x7fffffff));
        ok = next <= bytes - 13 && mk_pk_u32(frame + next) == UINT32_C(0x80000001) &&
             frame[next + 4] == 173 &&
             mk_pk_lz_read(frame, bytes, p, n, &used, &made) && made == n && used == bytes &&
             p[0] == 0 && p[first - 1] == 0 && p[first] == 173;
    }
    free(p); free(frame);
    return ok;
}

static int window(void)
{
    const uint32_t n = 65535 + 64;
    uint8_t *p = (uint8_t *)malloc(n);
    uint32_t *lens = (uint32_t *)malloc(n * sizeof *lens);
    uint16_t *d = (uint16_t *)malloc(n * sizeof *d);
    int ok = p && lens && d;
    if (ok) {
        memset(p, 'x', n);
        memset(p, 'A', 24);
        memset(p + 65535, 'A', 24);
        ok = mk_pk_lzw_matches(p, n, lens, d) && lens[65535] >= 24 && d[65535] == 65535;
        p[65535] = 'x';
        memset(p + 65536, 'A', 24);
        p[24] = 'B';
        ok = ok && mk_pk_lzw_matches(p, n, lens, d) && lens[65536] == 23;
    }
    free(p); free(lens); free(d);
    return ok;
}

int main(void)
{
    uint8_t a[64], encoded[160], expected[12] = {0x1f, 'r', 1, 0, 39, 0x50, 'r','r','r','r','r'};
    memset(a, 'r', sizeof a);
    size_t z = mk_pk_lzw_greedy(a, sizeof a, encoded, sizeof encoded);
    CHECK(z == 11 && !memcmp(encoded, expected, 11),
          "greedy LZ4 emits the maximal run at distance one and leaves five final literals");
    CHECK(shortest(), "optimal LZ4 matches exhaustive byte costs and reconstruction on 240 blocks");
    CHECK(two_blocks(), "LZ4 writes independent native blocks across the four-MiB boundary");
    CHECK(window(), "optimal LZ4 admits a 65,535-byte offset and removes the next older source");

    for (unsigned i = 0; i < 24; ++i) a[i] = (uint8_t)i;
    z = mk_pk_lz_write(a, 24, encoded, sizeof encoded, 0);
    int raw = z == 51 && mk_pk_u32(encoded + 15) == UINT32_C(0x80000018) &&
              !memcmp(encoded + 19, a, 24) && !mk_pk_lz_write(a, 24, encoded, 50, 0) &&
              mk_pk_lz_write(NULL, 0, encoded, 23, 1) == 23;
    CHECK(raw, "LZ4 stores expanding blocks, honors exact frame capacity and emits an empty frame");
    return wrong;
}
