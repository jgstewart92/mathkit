/* One modern LZ4 or Zstandard frame with an external dictionary. LZ4 uses
   a raw byte prefix and an application-supplied identifier. Zstandard accepts
   raw content of at least eight bytes or an RFC 8878 section 5 dictionary.
   A zero dictionary length requests ordinary decoding. */
#ifndef MK_PACK_DICT_H
#define MK_PACK_DICT_H
#include "mk_pack_lz4.h"
#include "mk_pack_zstd.h"

static inline int mk_pk_dict_frame(uint32_t magic, const uint8_t *src, size_t n,
                                   uint8_t *dst, size_t cap, const uint8_t *dict, size_t dict_n,
                                   uint32_t lz4_id, int raw_zstd, size_t *used, size_t *made)
{
    if (magic == UINT32_C(0xfd2fb528))
        return mk_pk_z_read_using(src, n, dst, cap, used, made, dict, dict_n, raw_zstd);
    if (!raw_zstd && magic == UINT32_C(0x184d2204))
        return mk_pk_lz_read_using(src, n, dst, cap, used, made, dict, dict_n, lz4_id, 1);
    return 0;
}

/* A successful read reports both sizes, even for an empty frame. The frame,
   dictionary and output may overlap. The two size pointers must be distinct
   and disjoint from the buffers. On failure all outputs retain their values.
   If a frame omits an ID and checksum, mismatched content can be undetectable. */
static inline int mk_pk_unpack_dict(const void *src, size_t n, void *dst, size_t cap,
                                    const void *dict, size_t dict_n, uint32_t lz4_id, int raw_zstd,
                                    size_t *used, size_t *written)
{
    if (!src || n < 4 || (!dict && dict_n) || !used || !written || used == written) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3949
    if (src == dst) return 0;
#endif
    const uint8_t *s = (const uint8_t *)src, *d = (const uint8_t *)dict;
    uint32_t magic = mk_pk_u32(s);
    size_t consumed, made, check_n, check_m;
    if (!mk_pk_dict_frame(magic, s, n, NULL, cap, d, dict_n, lz4_id, raw_zstd, &consumed, &made) ||
        (!dst && made)) return 0;
    uint8_t *buffer = (uint8_t *)malloc(made ? made : 1);
    if (!buffer) return 0;
    int ok = mk_pk_dict_frame(magic, s, consumed, buffer, made, d, dict_n, lz4_id, raw_zstd, &check_n, &check_m) &&
             check_n == consumed && check_m == made;
    if (ok) {
        if (made) memcpy(dst, buffer, made);
        *used = consumed;
        *written = made;
    }
    free(buffer);
    return ok;
}

static inline int mk_unpack_frame_dict(const void *src, size_t n, void *dst, size_t cap,
                                       const void *dict, size_t dict_n, uint32_t lz4_id,
                                       size_t *used, size_t *written)
{
    return mk_pk_unpack_dict(src, n, dst, cap, dict, dict_n, lz4_id, 0, used, written);
}

/* A raw prefix may begin with the magic number of a formatted dictionary.
   Select this interpretation explicitly for such Zstandard data. */
static inline int mk_unpack_zstd_raw_dict(const void *src, size_t n, void *dst, size_t cap,
                                          const void *dict, size_t dict_n, size_t *used, size_t *written)
{
    return mk_pk_unpack_dict(src, n, dst, cap, dict, dict_n, 0, 1, used, written);
}
#endif
