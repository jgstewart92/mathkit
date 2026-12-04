/* Zstandard entropy decoding, checked against RFC 8878 tables and hand-coded streams. */
#include "../include/mk_pack_entropy.h"
#include "t.h"

int main(void)
{
    const int16_t offsets[] = {1,1,1,1,1,1,2,2,2,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,-1,-1,-1,-1,-1};
    const uint8_t symbols[] = {0,6,9,15,21,3,7,12,18,23,5,8,14,20,2,7,11,17,22,4,8,13,19,1,6,10,16,28,27,26,25,24};
    mk_pk_fse f;
    int good = mk_pk_fse_build(&f, offsets, 29, 5);
    for (unsigned i = 0; i < 32 && good; ++i) {
        unsigned bits = symbols[i] >= 6 && symbols[i] <= 8 ? 4 : 5;
        unsigned base = i == 15 || i == 20 || i == 24 ? 16 : 0;
        good = f.cells[i].symbol == symbols[i] && f.cells[i].bits == bits && f.cells[i].base == base;
    }
    CHECK(good, "all 32 offset states match RFC 8878 Appendix A.3");

    const uint8_t description[] = {132, 0x43, 0x20, 0x10}; /* Explicit weights 4,3,2,0,1; last 1 implicit. */
    const uint8_t codes[] = {0x01, 0x0d};                   /* 1 01 0000 0001, read from high end. */
    const uint8_t known[] = {0, 1, 4, 5};
    uint8_t output[16];
    mk_pk_huff t = {0};
    int read = mk_pk_huff_read(&t, description, sizeof(description)) == sizeof(description);
    CHECK(read && mk_pk_huff_literals(&t, codes, sizeof(codes), output, 4, 1) &&
          !memcmp(output, known, 4), "canonical Huffman codes in RFC 8878 Table 25");

    uint8_t excess[] = {0, 0x01, 0x0d};
    uint8_t missing_stop[] = {0x01, 0};
    CHECK(read && !mk_pk_huff_literals(&t, excess, 3, output, 4, 1) &&
          !mk_pk_huff_literals(&t, missing_stop, 2, output, 4, 1) &&
          !mk_pk_huff_literals(&t, codes, 2, output, 5, 1), "Huffman stream must end exactly after its last symbol");

    const uint8_t four[] = {1,0, 1,0, 1,0, 0x0d, 0x0d, 0x0d, 0x03};
    const uint8_t split[] = {0,1,0,1,0,1,0};
    CHECK(read && mk_pk_huff_literals(&t, four, sizeof(four), output, 7, 4) &&
          !memcmp(output, split, 7) && !mk_pk_huff_literals(&t, four, 8, output, 7, 4),
          "four Huffman streams obey their jump lengths and shorter final segment");

    /* Two equally frequent FSE weight symbols. The two initial states are 4 and 3,
       followed by one transition bit. They emit three weights of 1; the fourth is inferred. */
    const uint8_t compressed[] = {4, 0x10, 0x3f, 0x07, 0x09};
    const uint8_t fourcodes[] = {0x1b, 1};
    const uint8_t fourknown[] = {0,1,2,3};
    CHECK(mk_pk_huff_read(&t, compressed, sizeof(compressed)) == sizeof(compressed) &&
          mk_pk_huff_literals(&t, fourcodes, 2, output, 4, 1) && !memcmp(output, fourknown, 4),
          "FSE-coded Huffman weights include the final symbol from the other state");
    return wrong;
}
