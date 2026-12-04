/* Writes mk_zlib.h's constant tables: the fixed codes of RFC 1951 section 3.2.6 as the decoder's build makes them
   (fixed.c) and the eight CRC-32 tables (crc.c), into the folder named. test/t_zlib.c checks the header's tables
   against the same making. Build: cc -std=c23 -O2 test/gen_zlib.c -o gen_zlib; ./gen_zlib DIR */
#include "../include/mk_zlib.h"
#include <stdio.h>

static void words(FILE *f, const uint32_t *v, size_t n, const char *indent)
{
    for (size_t i = 0; i < n; ++i)
        fprintf(f, "%s0x%08x,%s", i % 8 ? "" : indent, (unsigned)v[i], i % 8 == 7 || i + 1 == n ? "\n" : " ");
}

static void ints(FILE *f, const unsigned *v, size_t n)
{
    fprintf(f, "{ ");
    for (size_t i = 0; i < n; ++i) fprintf(f, "%u%s", v[i], i + 1 < n ? ", " : " }");
}

static void code(FILE *f, const char *name, const char *bits, const struct mk_zi_code_ *c, const uint32_t *fast,
                 size_t nfast, size_t nent)
{
    fprintf(f, "static inline const struct mk_zi_code_ *mk_zi_fixed_%s_(void)\n{\n", name);
    fprintf(f, "\tstatic const uint32_t fast[1 << %s] = {\n", bits);
    words(f, fast, nfast, "\t\t");
    fprintf(f, "\t};\n\tstatic const struct mk_zi_code_ c = {\n\t\tfast, %s,\n\t\t", bits);
    ints(f, c->first, MK_ZI_MAXLEN + 1);
    fprintf(f, ",\n\t\t");
    ints(f, c->count, MK_ZI_MAXLEN + 1);
    fprintf(f, ",\n\t\t");
    ints(f, c->start, MK_ZI_MAXLEN + 1);
    fprintf(f, ",\n\t\t{\n");
    words(f, c->ent, nent, "\t\t\t");
    fprintf(f, "\t\t}\n\t};\n\n\treturn &c;\n}\n");
}

int main(int argc, char **argv)
{
    static uint32_t lfast[1 << MK_ZI_LBITS], dfast[1 << MK_ZI_DBITS], t[8][256];
    static struct mk_zi_code_ lit, dist;
    unsigned char len[288];
    char path[4096];
    FILE *f;

    if (argc != 2) return 2;
    memset(len, 8, 144);
    memset(len + 144, 9, 112);
    memset(len + 256, 7, 24);
    memset(len + 280, 8, 8);
    if (mk_zi_build_(&lit, lfast, MK_ZI_LBITS, len, 288, mk_zi_tmpl_lit_, 0)) return 1;
    memset(len, 5, 32);
    if (mk_zi_build_(&dist, dfast, MK_ZI_DBITS, len, 32, mk_zi_tmpl_dist_, 0)) return 1;
    snprintf(path, sizeof path, "%s/fixed.c", argv[1]);
    if (!(f = fopen(path, "w"))) return 1;
    code(f, "lit", "MK_ZI_LBITS", &lit, lfast, 1u << MK_ZI_LBITS, 288);
    fprintf(f, "\n");
    code(f, "dist", "MK_ZI_DBITS", &dist, dfast, 1u << MK_ZI_DBITS, 32);
    if (fclose(f)) return 1;
    for (uint32_t i = 0; i < 256; ++i) {
        uint32_t c = i;
        for (int k = 0; k < 8; ++k) c = c & 1 ? 0xedb88320u ^ (c >> 1) : c >> 1;
        t[0][i] = c;
    }
    for (int i = 0; i < 256; ++i)
        for (int k = 1; k < 8; ++k) t[k][i] = t[0][t[k - 1][i] & 0xff] ^ (t[k - 1][i] >> 8);
    snprintf(path, sizeof path, "%s/crc.c", argv[1]);
    if (!(f = fopen(path, "w"))) return 1;
    fprintf(f, "\tstatic const uint32_t t[8][256] = {\n");
    for (int k = 0; k < 8; ++k) {
        fprintf(f, "\t\t{\n");
        words(f, t[k], 256, "\t\t\t");
        fprintf(f, "\t\t},\n");
    }
    fprintf(f, "\t};\n");
    return fclose(f) ? 1 : 0;
}
