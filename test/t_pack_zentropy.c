/* Zstandard's entropy writers, exact section sizes, code selection and sequence execution. */
#include "../include/mk_pack_zentropy.h"
#include "t.h"

static int lit_huffman(void)
{
    uint8_t src[6000], dst[6100];
    unsigned seed = 75821;
    for (unsigned i = 0; i < sizeof(src); ++i) {
        seed = 1664525u * seed + 1013904223u;
        unsigned s = seed >> 24;
        src[i] = (uint8_t)(s < 120 ? 220 : s < 180 ? 192 : s);
    }
    size_t packed = 0;
    if (!mk_pk_z_write_literals(src, sizeof(src), dst, sizeof(dst), &packed) ||
        packed >= sizeof(src) || (dst[0] & 3) != 2) return 0;
    mk_pk_z_state st = {0};
    mk_pk_z_lits lit;
    size_t used = 0;
    int ok = mk_pk_z_lithdr(&st, dst, packed, sizeof(src), 1, &lit, &used) &&
             used == packed && lit.size == sizeof(src) && !memcmp(lit.p, src, sizeof(src));
    free(st.literal_buffer);
    return ok;
}

static int literal_sizes(void)
{
    const unsigned sizes[] = {0,1,31,32,4095,4096};
    uint8_t src[4096], dst[4099];
    memset(src, 182, sizeof(src));
    for (unsigned i = 0; i < sizeof(sizes)/sizeof(sizes[0]); ++i) {
        unsigned n = sizes[i], head = n < 32 ? 1 : n < 4096 ? 2 : 3;
        size_t c = 0;
        if (!mk_pk_z_write_literals(src, n, dst, sizeof(dst), &c) ||
            c != head + (n != 0) || (dst[0] & 3) != (n > 1)) return 0;
        size_t wanted = 9999;
        memset(dst, 55, c);
        if (mk_pk_z_write_literals(src, n, dst, c - 1, &wanted) || wanted != 9999) return 0;
        for (size_t j = 0; j < c; ++j) if (dst[j] != 55) return 0;
    }
    for (unsigned i = 0; i < 32; ++i) src[i] = (uint8_t)(7 * i);
    size_t c;
    return mk_pk_z_write_literals(src, 32, dst, sizeof(dst), &c) && c == 34 &&
           dst[0] == 4 && dst[1] == 2 && !memcmp(src, dst + 2, 32);
}

static int fse_model(void)
{
    int16_t norm[20] = {0};
    norm[0] = 30; norm[3] = 12; norm[12] = 4; norm[13] = 16; norm[17] = -1; norm[19] = -1;
    mk_pk_fse d;
    mk_pk_zw_model m;
    uint8_t bits[64];
    size_t bytes = mk_pk_zw_dist(norm, 20, 6, bits, sizeof(bits));
    if (!bytes || mk_pk_fse_read(&d, bits, bytes, 19, 6) != bytes || !mk_pk_zw_model_make(&m, norm, 20, 6))
        return 0;
    for (unsigned s = 0; s < 20; ++s) if (norm[s]) {
        for (unsigned next = 0; next < 64; ++next) {
            uint32_t field;
            unsigned ix = next, b = mk_pk_zw_transition(&m, s, &ix, &field);
            if (d.cells[ix].symbol != s || d.cells[ix].bits != b || d.cells[ix].base + field != next) return 0;
        }
    }
    return 1;
}

static int recent(void)
{
    const uint32_t r[3] = {19,6,8};
    return mk_pk_z_offvalue(19, 7, r) == 1 && mk_pk_z_offvalue(6, 7, r) == 2 &&
           mk_pk_z_offvalue(8, 7, r) == 3 && mk_pk_z_offvalue(6, 0, r) == 1 &&
           mk_pk_z_offvalue(8, 0, r) == 2 && mk_pk_z_offvalue(18, 0, r) == 3 &&
           mk_pk_z_offvalue(19, 0, r) == 22 && mk_pk_z_offvalue(12345, 0, r) == 12348;
}

static int sequence_section(int adaptive)
{
    mk_pk_z_triplet q[512];
    uint8_t expected[24576], copy[24576], literals[4096], block[24576];
    unsigned n = adaptive ? 512 : 7;
    size_t nl = 0, total = 0;
    for (unsigned i = 0; i < n; ++i) {
        unsigned ll = i == 0 ? 40 : i % 41 == 0 ? 2 : 1;
        unsigned ml = i % 13 == 0 ? 35 + (i % 8) : i % 5 == 0 ? 5 : 3;
        unsigned off = i % 31 == 0 ? 5 : i % 17 == 0 ? 3 : 1;
        q[i] = (mk_pk_z_triplet){ll, ml, off};
        while (ll--) {
            uint8_t s = (uint8_t)(41u*nl + 19u);
            literals[nl++] = s;
            expected[total++] = s;
        }
        while (ml--) { expected[total] = expected[total - off]; ++total; }
    }
    uint32_t history[] = {1,4,8};
    size_t lh = 0, sh = 0;
    if (!mk_pk_z_write_literals(literals, nl, block, sizeof(block), &lh) ||
        !mk_pk_z_write_seq(q, n, history, block + lh, sizeof(block) - lh, &sh)) return 0;
    unsigned modes = block[lh + (n < 128 ? 1 : 2)];
    if (adaptive && (modes >> 6) != 2 && ((modes >> 4) & 3) != 2 && ((modes >> 2) & 3) != 2) return 0;
    mk_pk_z_state s = { .recent = {1,4,8} };
    size_t pos = 0;
    int ok = mk_pk_z_compressed(&s, block, lh + sh, copy, &pos, sizeof(copy), MK_PK_Z_BLOCK) &&
             pos == total && !memcmp(copy, expected, total) && !memcmp(history, s.recent, sizeof(history));
    free(s.literal_buffer);
    return ok;
}

int main(void)
{
    CHECK(lit_huffman(), "adaptive Huffman encoding recovers every literal in a four-stream block");
    CHECK(fse_model(), "normalized header, zero runs and all inverse FSE transitions agree with decoding");
    CHECK(literal_sizes(), "raw and RLE headers have exact sizes at all three widths and refuse a short buffer");
    CHECK(recent(), "repeat-offset selection accounts for all three zero-literal remappings");
    CHECK(sequence_section(1), "adaptive sequence tables save bits and reproduce 512 interleaved matches");
    CHECK(sequence_section(0), "interleaved sequence extras reproduce overlapping matches byte for byte");
    return wrong;
}
