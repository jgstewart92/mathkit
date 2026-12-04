/* Generated scalar fields, a byte-level format oracle, and transactional refusals. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static int deny_allocation;
static void *test_malloc(size_t n)
{
    return deny_allocation ? NULL : malloc(n);
}
#define malloc(n) test_malloc(n)
#include "../include/mk_fpack.h"
#undef malloc
#include "t.h"

static int measurements;

static mk_fpack_view dense(void *data, size_t bytes, const size_t n[3], unsigned w)
{
    return (mk_fpack_view){data, bytes, 0, {w, (ptrdiff_t)(w*n[0]), (ptrdiff_t)(w*n[0]*n[1])}};
}

static void put_native(void *dst, uint64_t bits, unsigned w)
{
    if (w == 1) { uint8_t u = (uint8_t)bits; memcpy(dst, &u, 1); }
    else if (w == 2) { uint16_t u = (uint16_t)bits; memcpy(dst, &u, 2); }
    else if (w == 4) { uint32_t u = (uint32_t)bits; memcpy(dst, &u, 4); }
    else memcpy(dst, &bits, 8);
}

static void put_real(void *dst, double x, unsigned w)
{
    if (w == 4) { float f = (float)x; memcpy(dst, &f, 4); }
    else memcpy(dst, &x, 8);
}

static double get_real(const void *src, unsigned w)
{
    if (w == 4) { float f; memcpy(&f, src, 4); return (double)f; }
    double d; memcpy(&d, src, 8); return d;
}

static uint64_t from_le(const unsigned char *p, unsigned w)
{
    uint64_t v = 0;
    while (w) v = (v << 8) | p[--w];
    return v;
}

static void to_le(unsigned char *p, uint64_t v, unsigned w)
{
    for (unsigned k = 0; k < w; ++k) { p[k] = (unsigned char)v; v >>= 8; }
}

static int all_byte(const unsigned char *p, size_t n, unsigned char byte)
{
    for (size_t i = 0; i < n; ++i) if (p[i] != byte) return 0;
    return 1;
}

/* Use the original stored scalar (including binary32 rounding) in the reference
   inequality. Long double keeps a binary64 subnormal times a tiny bound representable
   on hosts with extended precision. */
static int field(int type, int mode, int rank, int extremes, double bound, size_t *changed)
{
    static const size_t shapes[3][3] = {{603,1,1}, {47,11,1}, {13,11,7}};
    static const int exp32[] = {-149,-148,-128,-126,-57,-1,0,57,126,127};
    static const int exp64[] = {-1074,-1073,-1023,-1022,-501,-1,0,501,1022,1023};
    mk_fpack_spec s = {type, rank, mode, {0,0,0}, bound};
    memcpy(s.shape, shapes[rank-1], sizeof s.shape);
    const unsigned w = type == MK_FPACK_F32 ? 4 : 8;
    const size_t n = s.shape[0]*s.shape[1]*s.shape[2];
    unsigned char src[8*1002], dst[sizeof src];
    size_t i = 0;
    for (size_t z = 0; z < s.shape[2]; ++z)
        for (size_t y = 0; y < s.shape[1]; ++y)
            for (size_t x = 0; x < s.shape[0]; ++x, ++i) {
                double v = .011 + .031*(double)x + .013*(double)(y*y) + .041*(double)z;
                v += .009*sin(.61*(double)(x+y+z)) + (x >= s.shape[0]/2 ? .73 : 0);
                if (extremes) {
                    const int e = w == 4 ? exp32[i%10] : exp64[i%10];
                    v = ldexp(1.0+(double)(i%29)/32.0, e);
                    if (i%37 == 0) v = w == 4 ? (double)FLT_MAX : DBL_MAX;
                    if (i%41 == 0) v = w == 4 ? 0x1p-149 : 0x1p-1074;
                }
                if (i%9 < 2) v = -v;
                put_real(src+w*i, v, w);
            }
    mk_fpack_view in = dense(src, sizeof src, s.shape, w), out = dense(dst, sizeof dst, s.shape, w);
    memset(dst, 0, sizeof dst);
    mk_fpack_buf buf = {0};
    if (mk_fpack_encode(&s, &in, &buf) || mk_fpack_decode(buf.data, buf.size, &out)) {
        free(buf.data); return 0;
    }
    size_t outside = 0, diff = 0;
    long double max_abs = 0, max_rel = 0, max_fraction = 0;
    for (i = 0; i < n; ++i) {
        long double a = get_real(src+w*i,w), b = get_real(dst+w*i,w);
        long double error = fabsl(b-a), relative = error / fabsl(a);
        long double measured = mode == MK_FPACK_REL ? relative : error;
        if (!isfinite(b) || measured > (long double)bound) ++outside;
        if (memcmp(src+w*i, dst+w*i, w)) ++diff;
        if (error > max_abs) max_abs = error;
        if (relative > max_rel) max_rel = relative;
        long double fraction = measured/(long double)bound;
        if (fraction > max_fraction) max_fraction = fraction;
    }
    if (measurements)
        printf("FIELD\t%s\t%s\t%d\t%s\t%.17g\t%zu\t%zu\t%zu\t%.10Le\t%.10Le\t%.10Le\t%zu\n",
               w == 4 ? "f32" : "f64", mode == MK_FPACK_REL ? "relative" : "absolute",
               rank, extremes ? "exponents" : "smooth-shock", bound, n, diff, outside,
               max_abs, max_rel, max_fraction, buf.size);
    *changed += diff;
    free(buf.data);
    return outside == 0;
}

static void field_checks(void)
{
    for (int type = MK_FPACK_F32; type <= MK_FPACK_F64; ++type) {
        for (int mode = MK_FPACK_ABS; mode <= MK_FPACK_REL; ++mode) {
            size_t changed = 0;
            int ok = 1;
            double bound = mode == MK_FPACK_ABS ? .011 : .0078125;
            for (int rank = 1; rank <= 3; ++rank) {
                ok &= field(type,mode,rank,0,bound,&changed);
                ok &= field(type,mode,rank,1,bound,&changed);
            }
            ok &= field(type,mode,1,1,0x1p-1074,&changed);
            ok &= field(type,mode,1,1,DBL_MAX,&changed);
            CHECK(ok && changed > 0, "every %s value satisfies its %s bound in 1-D, 2-D and 3-D, including exponent extremes",
                  type == MK_FPACK_F32 ? "float" : "double", mode == MK_FPACK_ABS ? "absolute" : "relative");
        }
    }
}

static void special_checks(void)
{
    const uint64_t pattern[2][8] = {
        {0, UINT32_C(0x80000000), UINT32_C(0x7fc12345), UINT32_C(0xffdb4321),
         UINT32_C(0x7f812345), UINT32_C(0xff80000c), UINT32_C(0x7f800000), UINT32_C(0xff800000)},
        {0, UINT64_C(0x8000000000000000), UINT64_C(0x7ff8123456789abc), UINT64_C(0xfffaa50300000003),
         UINT64_C(0x7ff0000000012345), UINT64_C(0xfff000000000000c), UINT64_C(0x7ff0000000000000),
         UINT64_C(0xfff0000000000000)}
    };
    int zeros = 1, nans = 1, infinities = 1;
    for (int t = 0; t < 2; ++t) for (int mode = 0; mode < 2; ++mode) for (int lossless = 0; lossless < 2; ++lossless) {
        mk_fpack_spec s = {t ? MK_FPACK_F64 : MK_FPACK_F32, 1, mode, {257,1,1}, lossless ? 0 : .012};
        unsigned w = t ? 8 : 4;
        unsigned char input[8*258], result[sizeof input];
        for (size_t i = 0; i < s.shape[0]; ++i) put_real(input+i*w,.15+.002*(double)i,w);
        for (size_t j = 0; j < 8; ++j) put_native(input+(21*j+3)*w,pattern[t][j],w);
        mk_fpack_view in = dense(input,sizeof input,s.shape,w), out = dense(result,sizeof result,s.shape,w);
        mk_fpack_buf buf = {0};
        memset(result,0x55,sizeof result);
        int ok = !mk_fpack_encode(&s,&in,&buf) && !mk_fpack_decode(buf.data,buf.size,&out);
        for (size_t j = 0; j < 8; ++j) {
            size_t at = (21*j+3)*w;
            int same = ok && memcmp(input+at,result+at,w) == 0;
            if (j < 2) zeros &= same;
            else if (j < 6) nans &= same;
            else infinities &= same;
        }
        free(buf.data);
    }
    CHECK(zeros,"positive and negative zero keep their exact bits in both floating widths and error modes");
    CHECK(nans,"quiet and signaling NaNs keep sign and payload in both floating widths and error modes");
    CHECK(infinities,"positive and negative infinities keep their exact bits in both floating widths and error modes");
}

static void lossless_checks(void)
{
    int integers = 1, decimals = 1;
    for (unsigned k = 0; k < 4; ++k) {
        unsigned w = 1u << k;
        mk_fpack_spec s = {MK_FPACK_U8+(int)k, 2, MK_FPACK_ABS, {43,9,1}, 0};
        unsigned char input[8*388], result[sizeof input];
        const size_t n = s.shape[0]*s.shape[1];
        uint64_t state = UINT64_C(0x27e0b7a1b6632371);
        for (size_t i = 0; i < n; ++i) {
            state ^= state << 13; state ^= state >> 7; state ^= state << 17;
            uint64_t bits = i%4 ? state : (uint64_t)(i*3);
            if (i < 3) bits = i == 0 ? 0 : (i == 1 ? UINT64_MAX : (UINT64_C(1) << (8*w-1)));
            put_native(input+i*w,bits,w);
        }
        mk_fpack_view in = dense(input,sizeof input,s.shape,w), out = dense(result,sizeof result,s.shape,w);
        mk_fpack_buf buf = {0};
        integers &= !mk_fpack_encode(&s,&in,&buf) && !mk_fpack_decode(buf.data,buf.size,&out) &&
                    !memcmp(input,result,n*w);
        free(buf.data);
    }
    for (int t = 0; t < 2; ++t) for (int mode = 0; mode < 2; ++mode) {
        mk_fpack_spec s = {t ? MK_FPACK_F64 : MK_FPACK_F32, 1, mode, {513,1,1}, 0};
        unsigned w = t ? 8 : 4;
        unsigned char input[8*514], result[sizeof input];
        for (size_t i = 0; i < s.shape[0]; ++i)
            put_real(input+i*w,((double)i-179.0)/100.0 + (i%3 ? .001 : -.01),w);
        mk_fpack_view in = dense(input,sizeof input,s.shape,w), out = dense(result,sizeof result,s.shape,w);
        mk_fpack_buf buf = {0};
        decimals &= !mk_fpack_encode(&s,&in,&buf) && !mk_fpack_decode(buf.data,buf.size,&out) &&
                    !memcmp(input,result,s.shape[0]*w);
        free(buf.data);
    }
    CHECK(integers,"lossless 8-, 16-, 32- and 64-bit integer and index arrays match every source byte");
    CHECK(decimals,"zero absolute and relative bounds preserve every bit of binary32 and binary64 decimal readings");
}

static void view_checks(void)
{
    mk_fpack_spec s = {MK_FPACK_U32,3,MK_FPACK_ABS,{5,4,3},0};
    unsigned char a[500], actual[520], expect[sizeof actual];
    mk_fpack_view in = {a,sizeof a,2+4*81,{-81,5,23}};
    mk_fpack_view out = {actual,sizeof actual,3+3*127,{7,-127,39}};
    uint32_t reference[61], decoded[61];
    memset(a,0x91,sizeof a); memset(actual,0xe7,sizeof actual); memset(expect,0xe7,sizeof expect);
    for (size_t z = 0; z < 3; ++z) for (size_t y = 0; y < 4; ++y) for (size_t x = 0; x < 5; ++x) {
        uint32_t v = (uint32_t)(1 + 7*x + 103*y + 10009*z);
        reference[(z*4+y)*5+x] = v;
        memcpy(a+2+(4-x)*81+y*5+z*23,&v,4);
        memcpy(expect+3+(3-y)*127+x*7+z*39,&v,4);
    }
    mk_fpack_view flat = dense(decoded,sizeof decoded,s.shape,4);
    mk_fpack_buf buf = {0};
    int strided = !mk_fpack_encode(&s,&in,&buf) && !mk_fpack_decode(buf.data,buf.size,&flat) &&
                  !memcmp(decoded,reference,60*sizeof decoded[0]) && !mk_fpack_decode(buf.data,buf.size,&out) &&
                  !memcmp(actual,expect,sizeof actual);
    in = (mk_fpack_view){reference,sizeof reference,0,{4,0,0}};
    int broadcast = !mk_fpack_encode(&s,&in,&buf) && !mk_fpack_decode(buf.data,buf.size,&flat);
    for (size_t i = 0; broadcast && i < 60; ++i) broadcast &= decoded[i] == reference[i%5];
    /* The second three-word line fits in the gaps of the first. */
    mk_fpack_spec gap = {MK_FPACK_U64,2,MK_FPACK_ABS,{3,2,1},0};
    uint64_t six[7] = {17,29,37,43,59,71,0};
    unsigned char interleaved[72], wanted[sizeof interleaved];
    memset(wanted,0x5b,sizeof wanted); memset(interleaved,0x5b,sizeof interleaved);
    for (size_t y = 0; y < 2; ++y) for (size_t x = 0; x < 3; ++x)
        memcpy(wanted+1+16*x+24*y,six+3*y+x,8);
    mk_fpack_view line = dense(six,sizeof six,gap.shape,8);
    mk_fpack_view gaps = {interleaved,sizeof interleaved,1,{16,24,0}};
    int disjoint = !mk_fpack_encode(&gap,&line,&buf) && !mk_fpack_decode(buf.data,buf.size,&gaps) &&
                   !memcmp(interleaved,wanted,sizeof wanted);
    memset(interleaved,0x5b,sizeof interleaved);
    disjoint &= !mk_fpack_block(buf.data,buf.size,0,&gaps) && !memcmp(interleaved,wanted,sizeof wanted);
    CHECK(strided && broadcast && disjoint,"signed, permuted, interleaved and unaligned views preserve samples and padding, including broadcast input");
    free(buf.data); buf = (mk_fpack_buf){0};

    uint16_t small[] = {90,42,1001,23,7,65535}, copy[6] = {0};
    mk_fpack_spec small_spec = {MK_FPACK_U16,1,MK_FPACK_ABS,{6,1,1},0};
    mk_fpack_view first = {small,sizeof small,10,{-2,PTRDIFF_MIN,0}};
    mk_fpack_view last = {copy,sizeof copy,0,{2,PTRDIFF_MAX,0}};
    int fit = !mk_fpack_encode(&small_spec,&first,&buf) && !mk_fpack_decode(buf.data,buf.size,&last);
    for (size_t i = 0; fit && i < 6; ++i) fit &= copy[i] == small[5-i];
    CHECK(fit,"views touching both ends of their allocation fit exactly, including singleton axes");
    free(buf.data);
}

/* Single-block version-1 file constructed without the compressor. Reuse only the
   shared SHA-256 primitive. Offsets, descriptor and payload bytes are independent. */
static size_t frame(unsigned char *p, int type, size_t n, double bound, unsigned method, unsigned lanes,
                    unsigned coder, const unsigned char *payload, size_t stored, size_t expanded)
{
    const size_t block = 104, end = block+16+stored+32;
    memset(p,0,end);
    memcpy(p,"MKFP",4);
    p[4] = 1; p[5] = (unsigned char)type; p[6] = 1; p[8] = 1;
    to_le(p+16,n,8); to_le(p+24,1,8); to_le(p+32,1,8);
    uint64_t bits; memcpy(&bits,&bound,8);
    to_le(p+40,bits,8); to_le(p+48,end,8);
    mk_lod_digest_(p,56,p+56);
    to_le(p+88,block,8); to_le(p+96,end,8);
    p[block+8] = (unsigned char)method; p[block+9] = (unsigned char)lanes;
    p[block+10] = (unsigned char)coder;
    to_le(p+block+12,1074,2); to_le(p+block+14,expanded,2);
    memcpy(p+block+16,payload,stored);
    mk_lod_digest_(p+block,16+stored,p+end-32);
    return end;
}

static int bad_header(const unsigned char *p, size_t n)
{
    mk_fpack_spec info, before;
    size_t blocks = 763;
    memset(&info,0x35,sizeof info); memcpy(&before,&info,sizeof before);
    return mk_fpack_info(p,n,&info,&blocks) == MK_FPACK_FORMAT &&
           !memcmp(&info,&before,sizeof info) && blocks == 763;
}

static int bad_block(const unsigned char *p, size_t n, size_t index, const size_t shape[3], unsigned w)
{
    unsigned char dst[8*257];
    memset(dst,0xb5,sizeof dst);
    mk_fpack_view out = dense(dst,sizeof dst,shape,w);
    return mk_fpack_block(p,n,index,&out) == MK_FPACK_FORMAT && all_byte(dst,sizeof dst,0xb5);
}

static void wire_checks(void)
{
    const unsigned char shuffled[] = {0x10,0x21,0x32,0x43,0x62,0x73,0x84,0x95};
    const unsigned char reference_sha[32] = {
        0x25,0xe6,0xc3,0x18,0x51,0x40,0x35,0x65,0x4d,0x70,0x2e,0xcc,0x50,0x19,0x92,0xdd,
        0x35,0x11,0xea,0x5f,0xe4,0xdc,0x92,0xe6,0xdd,0xfe,0x9b,0x26,0x04,0xff,0xe6,0x0a
    };
    uint16_t words[5] = {0x6210,0x7321,0x8432,0x9543,0};
    unsigned char p[220], saved[sizeof p];
    size_t n = frame(p,MK_FPACK_U16,4,0,0,2,0,shuffled,sizeof shuffled,sizeof shuffled);
    memcpy(saved,p,n);
    mk_fpack_spec s = {MK_FPACK_U16,1,MK_FPACK_ABS,{4,1,1},0}, info;
    mk_fpack_view in = dense(words,sizeof words,s.shape,2);
    /* The decoded words start inside their own mapped frame. */
    mk_fpack_view alias = {p,n,91,{2,0,0}};
    mk_fpack_buf buf = {0};
    size_t blocks = 0;
    unsigned char digest[32];
    mk_lod_digest_(p,n,digest);
    int wire = !memcmp(digest,reference_sha,sizeof digest) &&
               !mk_fpack_encode(&s,&in,&buf) && buf.size == n && !memcmp(buf.data,p,n) &&
               !mk_fpack_info(p,n,&info,&blocks) && blocks == 1 && info.type == s.type &&
               info.ndim == 1 && info.mode == s.mode && info.bound == 0 && !memcmp(info.shape,s.shape,sizeof s.shape) &&
               !mk_fpack_decode(p,n,&alias) && !memcmp(p+91,words,8);
    CHECK(wire,"independent little-endian header, directory and shuffled literal payload match the encoder and decode in place");
    free(buf.data);
    int header_rules = bad_header(saved,n-1) && bad_header(saved,87);
    for (int k = 0; k < 10; ++k) {
        memcpy(p,saved,n);
        switch (k) {
        case 0: p[0] = 'X'; break;
        case 1: p[4] = 2; break;
        case 2: p[6] = 0; break;
        case 3: p[7] = 9; break;
        case 4: p[9] = 1; break;
        case 5: to_le(p+16,0,8); break;
        case 6: to_le(p+16,UINT64_MAX,8); break;
        case 7: to_le(p+48,n+1,8); break;
        case 8: to_le(p+88,105,8); break;
        default: to_le(p+96,n-1,8); break;
        }
        mk_lod_digest_(p,56,p+56);
        header_rules &= bad_header(p,n);
    }
    CHECK(header_rules,"truncated or unsupported headers, sizes and directory endpoints refuse without changing metadata outputs");
    memcpy(p,saved,n); p[56] ^= 1;
    CHECK(bad_header(p,n),"header checksum mismatch refuses without changing metadata outputs");
    memcpy(p,saved,n); p[8] = 12; mk_lod_digest_(p,56,p+56);
    CHECK(bad_header(p,n),"unknown declared coder refuses even with a valid header checksum");
    memcpy(p,saved,n); p[120] ^= 4;
    CHECK(bad_block(p,n,0,s.shape,2),"changed literal payload refuses without touching its block destination");
    memcpy(p,saved,n); to_le(p+104,3,8); mk_lod_digest_(p+104,n-104-32,p+n-32);
    CHECK(bad_block(p,n,0,s.shape,2),"wrong block identity refuses even with a valid replacement checksum");
    int descriptor = 1;
    for (int k = 0; k < 8; ++k) {
        memcpy(p,saved,n);
        switch (k) {
        case 0: p[112] = 9; break;
        case 1: p[113] = 0; break;
        case 2: p[113] = 9; break;
        case 3: p[114] = 7; break;
        case 4: p[115] = 9; break;
        case 5: to_le(p+116,1075,2); break;
        case 6: to_le(p+118,9,2); break;
        default: p[112] = 1; break;
        }
        mk_lod_digest_(p+104,n-104-32,p+n-32);
        descriptor &= bad_block(p,n,0,s.shape,2);
    }
    CHECK(descriptor,"invalid block flags, widths, method, exponent, coder or lengths refuse despite a valid replacement checksum");

    /* The one-sample lattice limit is inclusive on either side. A validly hashed
       frame one coordinate beyond each endpoint must leave the destination intact. */
    int range = 1;
    for (int sign = -1; sign <= 1; sign += 2) for (int extra = 0; extra <= 1; ++extra) {
        const int64_t mag = (INT64_C(1)<<49)+extra, q = sign*mag;
        unsigned char sample[7];
        to_le(sample,sign > 0 ? 2*(uint64_t)mag : 2*(uint64_t)mag-1,7);
        n = frame(p,MK_FPACK_F64,1,.5,1,7,0,sample,7,7);
        const size_t one[3] = {1,1,1};
        if (extra) range &= bad_block(p,n,0,one,8);
        else {
            double result = 0;
            mk_fpack_view v = {&result,sizeof result,0,{0,0,0}};
            range &= !mk_fpack_block(p,n,0,&v) && result == (double)q;
        }
    }
    CHECK(range,"both lattice endpoints decode and both immediately adjacent out-of-range residuals refuse");
}

static int stride_oracle(void)
{
    const int steps[] = {-48,-24,-16,-9,-8,-7,-4,-2,-1,0,1,2,4,7,8,9,16,24,48};
    const size_t n[3] = {3,2,2}, count = sizeof steps/sizeof steps[0];
    unsigned char allocation[408], used[sizeof allocation];
    size_t agreements = 0, disjoint = 0, total = 0;
    for (unsigned w = 1; w <= 8; w *= 2) {
        for (size_t a = 0; a < count; ++a) for (size_t b = 0; b < count; ++b) for (size_t c = 0; c < count; ++c) {
            mk_fpack_view v = {allocation,sizeof allocation,200,{steps[a],steps[b],steps[c]}};
            int unique = 1;
            memset(used,0,sizeof used);
            for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 3; ++x) {
                size_t off = (size_t)(200+steps[a]*x+steps[b]*y+steps[c]*z);
                for (unsigned k = 0; k < w; ++k) {
                    if (used[off+k]) unique = 0;
                    used[off+k] = 1;
                }
            }
            agreements += (mk_fpack_view_ok_(&v,n,w,1) != 0) == unique;
            disjoint += (unsigned)unique;
            ++total;
        }
    }
    if (measurements) printf("STRIDES\t%zu\t%zu\t%zu\t%zu\n",total,disjoint,total-disjoint,total-agreements);
    return agreements == total && disjoint && disjoint < total;
}

static void refusal_checks(void)
{
    unsigned char p[220], payload[] = {3,9,12,13,21,34,1,2};
    size_t n = frame(p,MK_FPACK_U32,2,0,0,4,0,payload,sizeof payload,sizeof payload);
    uint32_t source[3] = {0x10203040,0x90a0b0c0,0};
    mk_fpack_spec s = {MK_FPACK_U32,1,MK_FPACK_ABS,{2,1,1},0}, bad = s;
    mk_fpack_view input = dense(source,sizeof source,s.shape,4);
    unsigned char destination[24];
    mk_fpack_view out = dense(destination,sizeof destination,s.shape,4);
    memset(destination,0xbc,sizeof destination);
    const ptrdiff_t step[] = {0,1,3};
    int overlaps = 1;
    for (size_t i = 0; i < sizeof step/sizeof step[0]; ++i) {
        out.stride[0] = step[i];
        overlaps &= mk_fpack_decode(p,n,&out) == MK_FPACK_INVALID && all_byte(destination,sizeof destination,0xbc);
        overlaps &= mk_fpack_block(p,n,0,&out) == MK_FPACK_INVALID && all_byte(destination,sizeof destination,0xbc);
    }
    int exact = stride_oracle();
    CHECK(overlaps && exact,"stride admission matches byte occupancy and whole and block overlap refusals preserve every destination byte");
    mk_fpack_buf b = {0};
    bad.bound = .1;
    int refused = mk_fpack_encode(&bad,&input,&b) == MK_FPACK_INVALID && !b.data && !b.size;
    CHECK(refused,"a nonzero error bound on integer data refuses before replacing the buffer");
    free(b.data); b = (mk_fpack_buf){0};

    int valid = !mk_fpack_encode(&s,&input,&b);
    size_t old_size = b.size;
    unsigned char *old_ptr = b.data, saved[220];
    int held = valid && old_size <= sizeof saved;
    if (held) memcpy(saved,old_ptr,old_size);
    for (int k = 0; held && k < 12; ++k) {
        bad = s;
        mk_fpack_view v = input;
        switch (k) {
        case 0: bad.ndim = 0; break;
        case 1: bad.shape[0] = 0; break;
        case 2: bad.shape[1] = 2; break;
        case 3: bad.shape[0] = SIZE_MAX; break;
        case 4: bad.mode = 3; break;
        case 5: bad.type = 99; break;
        case 6: bad.bound = -1; break;
        case 7: bad.bound = NAN; break;
        case 8: bad.bound = INFINITY; break;
        case 9: v.bytes = 3; break;
        case 10: v.origin = SIZE_MAX; break;
        default: v.stride[0] = PTRDIFF_MIN; break;
        }
        held &= mk_fpack_encode(&bad,&v,&b) == MK_FPACK_INVALID && b.data == old_ptr &&
                b.size == old_size && !memcmp(b.data,saved,old_size);
    }
    CHECK(held,"invalid shape, type, mode, bound or byte range preserves the prior encoded object");
    out = dense(destination,sizeof destination,s.shape,4);
    memset(destination,0xbc,sizeof destination);
    deny_allocation = 1;
    int alloc = mk_fpack_decode(p,n,&out) == MK_FPACK_NOMEM && all_byte(destination,sizeof destination,0xbc);
    if (valid && old_size <= sizeof saved)
        alloc &= mk_fpack_encode(&s,&input,&b) == MK_FPACK_NOMEM && b.data == old_ptr && b.size == old_size &&
                 !memcmp(b.data,saved,old_size);
    deny_allocation = 0;
    CHECK(alloc,"an allocation refusal preserves both the decoded destination and the prior encoded object");
    free(b.data);
}

static void block_checks(void)
{
    mk_fpack_spec s = {MK_FPACK_U32,3,MK_FPACK_ABS,{13,15,7},0};
    uint32_t src[13*15*7+1], block[257];
    unsigned char whole[sizeof src];
    size_t pos = 0;
    for (size_t z = 0; z < 7; ++z) for (size_t y = 0; y < 15; ++y) for (size_t x = 0; x < 13; ++x)
        src[pos++] = UINT32_C(0x27408230) ^ (uint32_t)(23*x+119*y+9183*z);
    mk_fpack_view in = dense(src,sizeof src,s.shape,4);
    mk_fpack_buf buf = {0};
    size_t blocks = 0;
    int valid = !mk_fpack_encode(&s,&in,&buf) && !mk_fpack_info(buf.data,buf.size,NULL,&blocks) && blocks == 8;
    const unsigned perm[8] = {3,0,6,1,7,2,5,4};
    int indexed = valid, clipped = 1;
    for (size_t t = 0; t < 8; ++t) {
        unsigned b = perm[t];
        const size_t start[3] = {8*(b%2),8*((b/2)%2),4*(b/4)};
        const size_t extent[3] = {b&1 ? 5 : 8, b&2 ? 7 : 8, b&4 ? 3 : 4};
        size_t corner[3] = {0,0,0}, count[3] = {0,0,0};
        clipped &= !mk_fpack_tile(&s,b,corner,count) && !memcmp(start,corner,sizeof start) &&
                   !memcmp(extent,count,sizeof extent);
        mk_fpack_view out = dense(block,sizeof block,extent,4);
        memset(block,0,sizeof block);
        int got = valid && !mk_fpack_block(buf.data,buf.size,b,&out);
        size_t j = 0;
        for (size_t z = 0; got && z < extent[2]; ++z)
            for (size_t y = 0; y < extent[1]; ++y)
                for (size_t x = 0; x < extent[0]; ++x, ++j)
                    got &= src[((z+start[2])*15+y+start[1])*13+x+start[0]] == block[j];
        indexed &= got;
    }
    size_t bad_start[3] = {78,79,80}, bad_count[3] = {31,32,33};
    const size_t saved_start[3] = {78,79,80}, saved_count[3] = {31,32,33};
    clipped &= mk_fpack_tile(&s,8,bad_start,bad_count) == MK_FPACK_INVALID &&
               !memcmp(bad_start,saved_start,sizeof bad_start) && !memcmp(bad_count,saved_count,sizeof bad_count);
    CHECK(clipped,"tile geometry clips all three edge dimensions and preserves outputs on an invalid ordinal");

    int atomic = valid;
    if (valid) {
        /* Damage the last block's seal. The selected second block is disjoint. */
        buf.data[buf.size-1] ^= 1;
        const size_t size1[3] = {5,8,4};
        mk_fpack_view out = dense(block,sizeof block,size1,4);
        memset(block,0,sizeof block);
        indexed &= !mk_fpack_block(buf.data,buf.size,1,&out);
        size_t j = 0;
        for (size_t z = 0; z < 4; ++z) for (size_t y = 0; y < 8; ++y) for (size_t x = 0; x < 5; ++x)
            indexed &= block[j++] == src[(z*15+y)*13+x+8];
        mk_fpack_view all = dense(whole,sizeof whole,s.shape,4);
        memset(whole,0x1b,sizeof whole);
        atomic &= mk_fpack_decode(buf.data,buf.size,&all) == MK_FPACK_FORMAT && all_byte(whole,sizeof whole,0x1b);
        buf.data[buf.size-1] ^= 1;
        uint64_t offset = from_le(buf.data+88+7*8,8);
        to_le(buf.data+88+7*8,UINT64_MAX,8);
        atomic &= mk_fpack_decode(buf.data,buf.size,&all) == MK_FPACK_FORMAT && all_byte(whole,sizeof whole,0x1b);
        to_le(buf.data+88+7*8,offset,8);
        memset(block,0xd2,sizeof block);
        indexed &= mk_fpack_block(buf.data,buf.size,blocks,&out) == MK_FPACK_INVALID &&
                   all_byte((const unsigned char *)block,sizeof block,0xd2);
    }
    CHECK(indexed,"each randomly ordered tile matches its global slice and an unrelated damaged payload can be skipped");
    CHECK(atomic,"late block checksum or directory failure preserves the entire destination");
    free(buf.data);
}

/* Independent inclusion-exclusion and finite differences. The small test coordinates
   are exact integers even after conversion to double. A bound of one half gives unit steps. */
static int64_t stencil(const int64_t *q, const size_t n[3], const size_t at[3], unsigned method)
{
    const size_t pitch[3] = {1,n[0],n[0]*n[1]};
    size_t i = at[0]+at[1]*pitch[1]+at[2]*pitch[2];
    if (method > 1) {
        unsigned a = (method-2)/2;
        if (at[a] >= 2) {
            size_t h = pitch[a];
            int64_t slope = q[i-h]-q[i-2*h];
            int64_t curve = (method%2 && at[a]>=3) ? slope-(q[i-2*h]-q[i-3*h]) : 0;
            return q[i-h]+slope+curve;
        }
    }
    int64_t sum = 0;
    for (unsigned subset = 1; subset <= 7; ++subset) {
        size_t j = i;
        int sign = -1;
        for (unsigned a = 0; a < 3; ++a) if (subset & (1u<<a)) {
            if (!at[a]) { sign = 0; break; }
            j -= pitch[a];
            sign = -sign;
        }
        if (sign) sum += (int64_t)sign*q[j];
    }
    return sum;
}

static void stencil_checks(void)
{
    const size_t n[3] = {5,4,4};
    int64_t q[5*4*4];
    for (size_t i = 0; i < sizeof q/sizeof q[0]; ++i)
        q[i] = (int64_t)((57*i*i+198*i+21)%499)-249;
    int good[3] = {1,1,1};
    for (size_t z = 0; z < 4; ++z) for (size_t y = 0; y < 4; ++y) for (size_t x = 0; x < 5; ++x) {
        const size_t at[3] = {x,y,z}, i = x+5*y+20*z;
        for (unsigned m = 1; m <= 7; ++m)
            good[m == 1 ? 0 : 1+(m%2)] &= mk_fpack_predict_(q,i,n,x,y,z,m) == stencil(q,n,at,m);
    }
    CHECK(good[0],"Lorenzo inclusion-exclusion matches the independent stencil on interiors, edges, faces and origin");
    CHECK(good[1],"linear fits on each of the three axes reproduce the finite-difference slope");
    CHECK(good[2],"quadratic fits on each axis reproduce the finite-difference curvature with causal boundary fits");
}

static size_t runs_size(const unsigned char *p, size_t n)
{
    size_t cost = 0, i = 0;
    while (i < n) {
        size_t first = i;
        if (n-i >= 3 && p[i] == p[i+1] && p[i] == p[i+2]) {
            i += 3;
            while (i < n && i-first < 130 && p[i] == p[first]) ++i;
            cost += 2;
        } else {
            do { ++i; } while (i < n && i-first < 128 &&
                !(n-i >= 3 && p[i] == p[i+1] && p[i] == p[i+2]));
            cost += 1+i-first;
        }
    }
    return cost;
}

static size_t candidate_size(const int64_t *q, const size_t n[3], unsigned m)
{
    size_t total = n[0]*n[1]*n[2], i = 0;
    uint64_t words[256];
    unsigned lanes = m ? 1 : 8;
    for (size_t z = 0; z < n[2]; ++z) for (size_t y = 0; y < n[1]; ++y) for (size_t x = 0; x < n[0]; ++x, ++i) {
        if (!m) {
            double native = (double)q[i];
            memcpy(words+i,&native,8);
        } else {
            const size_t at[3] = {x,y,z};
            int64_t residual = q[i]-stencil(q,n,at,m);
            words[i] = residual < 0 ? (uint64_t)(-2*residual-1) : (uint64_t)(2*residual);
            /* All-ones at a given width is reserved for a full source word. */
            while (lanes < 8 && words[i] >= (UINT64_C(1)<<(8*lanes))-1) ++lanes;
        }
    }
    unsigned char bytes[8*256];
    for (i = 0; i < total; ++i) for (unsigned k = 0; k < lanes; ++k)
        bytes[total*k+i] = (unsigned char)(words[i]>>(8*k));
    size_t length = total*lanes, compressed = runs_size(bytes,length);
    return compressed < length ? compressed : length;
}

static int64_t coefficient(size_t i, unsigned salt)
{
    uint32_t h = ((uint32_t)i+37u)*UINT32_C(0x9e3779b1) ^ (salt*UINT32_C(0x85ebca6b));
    h ^= h>>16; h *= UINT32_C(0x7feb352d); h ^= h>>15;
    return (int64_t)(h%2039)-1000;
}

static void choice_checks(void)
{
    unsigned families = 0;
    int optimal = 1;
    for (int fixture = 0; fixture < 7; ++fixture) {
        mk_fpack_spec s = {MK_FPACK_F64,3,MK_FPACK_ABS,{8,8,4},.5};
        if (fixture == 1 || fixture == 2) {
            s.ndim=2; s.shape[0]=32; s.shape[1]=8; s.shape[2]=1;
        }
        int64_t q[256];
        double real[257];
        size_t i = 0;
        for (size_t z = 0; z < s.shape[2]; ++z) for (size_t y = 0; y < s.shape[1]; ++y)
            for (size_t x = 0; x < s.shape[0]; ++x, ++i) {
                if (!fixture) q[i] = coefficient(x,1)+coefficient(y,2)+coefficient(z,3);
                else {
                    unsigned axis = fixture <= 2 ? 1 : (fixture <= 4 ? 0 : 2);
                    size_t u = axis == 0 ? x : (axis == 1 ? y : z);
                    size_t line = axis == 0 ? z*8+y : (axis == 1 ? z*32+x : y*8+x);
                    int64_t t = (int64_t)u;
                    q[i] = coefficient(line,11)+t*coefficient(line,17);
                    if (fixture%2 == 0) q[i] += t*t*coefficient(line,23);
                }
                real[i] = (double)q[i];
            }
        mk_fpack_view in = dense(real,sizeof real,s.shape,8);
        mk_fpack_buf b = {0};
        size_t best = SIZE_MAX, cost[8] = {0};
        unsigned winner = 0;
        for (unsigned m = 0; m <= 7; ++m) {
            if (m > 1 && s.shape[(m-2)/2] <= 2+m%2) continue;
            cost[m] = candidate_size(q,s.shape,m);
            if (cost[m] < best) { best = cost[m]; winner = m; }
        }
        int encoded = !mk_fpack_encode(&s,&in,&b) && b.size >= 153 && from_le(b.data+88,8) == 104;
        unsigned method = encoded ? b.data[112] : 99;
        size_t packed = encoded ? b.size-104-16-32 : 0;
        optimal &= encoded && method == winner && packed == best;
        if (method <= 7) families |= 1u << (method <= 1 ? method : (2+method%2));
        if (measurements) {
            printf("CHOICE\t%d\t%u\t%u\t%zu",fixture,method,winner,packed);
            for (unsigned m = 0; m <= 7; ++m) printf("\t%zu",cost[m]);
            putchar('\n');
        }
        free(b.data);
    }
    CHECK(optimal && (families & 14) == 14,
          "stored payload bytes equal the independently priced minimum with Lorenzo, linear and quadratic winners");
}

static void entropy_checks(void)
{
    unsigned char source[263], expected[140], packed[300], unpacked[sizeof source];
    memset(source,0xcc,130); memset(source+130,0x42,3);
    expected[0] = 255; expected[1] = 0xcc;
    expected[2] = 128; expected[3] = 0x42;
    expected[4] = 127;
    for (size_t i = 0; i < 128; ++i) source[133+i] = expected[5+i] = (unsigned char)i;
    source[261] = source[262] = 0xa7;
    expected[133] = 1; expected[134] = expected[135] = 0xa7;
    size_t packed_size = mk_fpack_compress_(1,source,sizeof source,packed,sizeof packed);
    CHECK(packed_size == 136 && !memcmp(expected,packed,136) &&
          !mk_fpack_compress_(1,source,sizeof source,packed,135),
          "byte-run coding emits the exact 3- and 130-byte runs and 128-byte literal at its size boundary");
    expected[136] = 128; expected[137] = 0x31;
    int strict = mk_fpack_expand_(1,expected,136,unpacked,sizeof unpacked) &&
                 !memcmp(source,unpacked,sizeof source) && !mk_fpack_expand_(1,expected,138,unpacked,sizeof unpacked) &&
                 !mk_fpack_expand_(1,expected,135,unpacked,sizeof unpacked) &&
                 !mk_fpack_expand_(1,expected,136,unpacked,sizeof unpacked-1);
    CHECK(strict,"byte-run decoding consumes exactly its input and output and rejects an unused token or short literal");
}

static void deterministic_checks(void)
{
    mk_fpack_spec s = {MK_FPACK_F64,3,MK_FPACK_ABS,{11,8,5},.03125};
    double forward[441], reversed[441];
    size_t i = 0;
    for (size_t z = 0; z < 5; ++z) for (size_t y = 0; y < 8; ++y)
        for (size_t x = 0; x < 11; ++x, ++i) {
            forward[i] = .109*(double)(x*x)-.073*(double)(y*z)+.039*(double)(i%13);
            reversed[(z*8+y)*11+10-x] = forward[i];
        }
    mk_fpack_view normal = dense(forward,sizeof forward,s.shape,8);
    mk_fpack_view flip = {reversed,sizeof reversed,80,{-8,88,704}};
    mk_fpack_buf baseline = {0}, other = {0};
#ifdef _OPENMP
    int maxthreads = omp_get_max_threads(), dynamic = omp_get_dynamic();
    omp_set_dynamic(0); omp_set_num_threads(1);
#endif
    int same = !mk_fpack_encode(&s,&normal,&baseline);
#ifdef _OPENMP
    omp_set_num_threads(2);
#endif
    same &= !mk_fpack_encode(&s,&flip,&other) && baseline.size == other.size && baseline.data &&
            !memcmp(baseline.data,other.data,baseline.size);
    same &= !mk_fpack_encode(&s,&normal,&other) && baseline.size == other.size && baseline.data &&
            !memcmp(baseline.data,other.data,baseline.size);
#ifdef _OPENMP
    omp_set_num_threads(maxthreads); omp_set_dynamic(dynamic);
#endif
    if (same) {
        unsigned char digest[32];
        mk_lod_digest_(baseline.data,baseline.size,digest);
        printf("BITS fpack ");
        for (size_t k = 0; k < sizeof digest; ++k) printf("%02x",(unsigned)digest[k]);
        putchar('\n');
    }
    CHECK(same,"repeated encodes of equivalent views emit identical bytes across available thread counts");
    free(baseline.data); free(other.data);
}

/* This test coder represents a constant byte string by that byte. A different
   wire ID must be refused even when the two callbacks happen to be identical. */
static size_t flat_pack(void *calls, const unsigned char *s, size_t n, unsigned char *out, size_t cap)
{
    ++*(int *)calls;
    if (!n || !cap) return 0;
    for (size_t i = 1; i < n; ++i) if (s[i] != s[0]) return 0;
    out[0] = s[0];
    return 1;
}
static int flat_unpack(void *calls, const unsigned char *s, size_t n, unsigned char *out, size_t need)
{
    ++*(int *)calls;
    if (n != 1) return 0;
    memset(out,s[0],need);
    return 1;
}
static void coder_adapter(void)
{
    unsigned char in[257], out[257];
    memset(in,0x5a,sizeof in);
    memset(out,0,sizeof out);
    mk_fpack_spec spec = {MK_FPACK_U8,1,MK_FPACK_ABS,{257,1,1},0};
    mk_fpack_view v = {in,sizeof in,0,{1,0,0}}, t = {out,sizeof out,0,{1,0,0}};
    int calls = 0;
    mk_fpack_codec coder = {42,flat_pack,flat_unpack,&calls};
    mk_fpack_buf frame = {0};
    size_t blocks = 0;
    int ok = !mk_fpack_encode_with(&spec,&v,&frame,&coder) && calls > 0;
    if (ok) {
        calls = 0;
        ok = frame.data[8] == 42 && !mk_fpack_info_with(frame.data,frame.size,NULL,&blocks,&coder) &&
             blocks == 2 && !mk_fpack_decode_with(frame.data,frame.size,&t,&coder) &&
             calls == 1 && !memcmp(in,out,sizeof in);
        memset(out,0,sizeof out);
        ok = ok && !mk_fpack_block_with(frame.data,frame.size,0,&t,&coder) && calls == 2 && out[255] == 0x5a;
        ++coder.id;
        ok = ok && mk_fpack_info_with(frame.data,frame.size,NULL,NULL,&coder) == MK_FPACK_FORMAT &&
             mk_fpack_decode(frame.data,frame.size,&t) == MK_FPACK_FORMAT;
    }
    CHECK(ok,"registered byte coder round trip and refusal of a different wire ID");
    free(frame.data);
}

int main(int argc, char **argv)
{
    measurements = argc == 2 && !strcmp(argv[1],"--measure");
    field_checks();
    special_checks();
    lossless_checks();
    view_checks();
    wire_checks();
    refusal_checks();
    block_checks();
    stencil_checks();
    choice_checks();
    entropy_checks();
    deterministic_checks();
    coder_adapter();
    return wrong;
}
