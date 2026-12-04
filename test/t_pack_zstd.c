/* Independent byte examples for RFC 8878 frame headers, blocks, sequence tables and repeat offsets. */
#include "../include/mk_pack_zstd.h"
#include "t.h"

static const uint8_t raw[] = {0x28,0xb5,0x2f,0xfd,0x20,1,9,0,0,'x'};
static const uint8_t seq[] = {
    0x28,0xb5,0x2f,0xfd,0x20,16, 64,0,0,'A','B','C','D','E','F','G','H',
    69,0,0, 8,'Z',1,0x54,1,1,4,3
};

static int matches(const uint8_t *src, size_t n, const void *plain, size_t bytes)
{
    uint8_t out[1026];
    size_t used = SIZE_MAX, made = SIZE_MAX;
    if (bytes > sizeof out || !mk_pk_z_read(src, n, NULL, bytes, &used, &made) ||
        used != n || made != bytes) return 0;
    return mk_pk_z_read(src, n, out, bytes, &used, &made) &&
           used == n && made == bytes && !memcmp(out, plain, bytes);
}

static int refuses(const uint8_t *src, size_t n)
{
    size_t used = 71, made = 93;
    return !mk_pk_z_read(src, n, NULL, SIZE_MAX, &used, &made) && used == 71 && made == 93;
}

static int size_headers(void)
{
    uint8_t src[] = {0x28,0xb5,0x2f,0xfd,0x60,0,0, 16,0,0,'x','y', 0xf3,7,0,'q'};
    uint8_t expected[256];
    memset(expected,'q',sizeof expected);
    expected[0]='x'; expected[1]='y';
    return matches(src,sizeof src,expected,sizeof expected);
}

static int bad_headers(void)
{
    uint8_t b[sizeof raw + 1];
    memcpy(b,raw,sizeof raw);
    b[4] |= 8;
    if (!refuses(b,sizeof raw)) return 0;
    b[4] = 0x21; b[5] = 5;
    memcpy(b + 6,raw + 5,sizeof raw - 5);
    if (!refuses(b,sizeof b)) return 0;
    b[5] = 0; b[4] |= 16;
    if (!matches(b,sizeof b,"x",1)) return 0;
    for (size_t n=0; n < sizeof raw; ++n) if (!refuses(raw,n)) return 0;
    return 1;
}

static int first_frame(void)
{
    uint8_t input[2 * sizeof raw];
    memcpy(input,raw,sizeof raw); memcpy(input + sizeof raw,raw,sizeof raw);
    size_t used=19,made=11;
    return !mk_pk_z_read(input,sizeof input,NULL,0,&used,&made) && used==19 && made==11 &&
           mk_pk_z_read(input,sizeof input,NULL,1,&used,&made) && used==sizeof raw && made==1;
}

static int checksum_row(void)
{
    /* Low 32 bits of XXH64(empty, 0) are 0x51d8e999. */
    uint8_t src[] = {0x28,0xb5,0x2f,0xfd,0x24,0,1,0,0,0x99,0xe9,0xd8,0x51};
    uint8_t out[1];
    size_t used,made;
    if (!matches(src,sizeof src,"",0)) return 0;
    src[10] ^= 1;
    return !mk_pk_z_read(src,sizeof src,out,0,&used,&made);
}

static int offsets(void)
{
    uint32_t recent[3] = {1,4,8};
    const uint32_t code[] = {1114,1,2225,1114,3336,2,3,3,1};
    const uint32_t length[] = {11,22,22,111,33,22,33,0,0};
    const uint32_t answer[][3] = {{1111,1,4},{1111,1,4},{2222,1111,1},{1111,2222,1111},{3333,1111,2222},
                                   {1111,3333,2222},{2222,1111,3333},{2221,2222,1111},{2222,2221,1111}};
    for (size_t i=0; i<sizeof code/sizeof code[0]; ++i) {
        if (mk_pk_z_distance(recent,code[i],length[i]) != answer[i][0] ||
            memcmp(recent,answer[i],sizeof recent)) return 0;
    }
    return 1;
}

static int window(void)
{
    uint8_t in[9 + 1025] = {0x28,0xb5,0x2f,0xfd,0,0, 9,0x20,0};
    if (!refuses(in,sizeof in)) return 0;
    in[6]=1; /* size 1024 */
    size_t consumed,decoded;
    return mk_pk_z_read(in,sizeof in - 1,NULL,1024,&consumed,&decoded) &&
           consumed==sizeof in - 1 && decoded==1024;
}

static int rle_bits(void)
{
    if (!matches(seq,sizeof seq,"ABCDEFGHZBCDEFGH",16)) return 0;
    uint8_t b[sizeof seq];
    memcpy(b,seq,sizeof seq); b[sizeof b - 1]=7;
    return refuses(b,sizeof b);
}

static int keep_tables(void)
{
    uint8_t b[sizeof seq + 4 + 8];
    memcpy(b,seq,sizeof seq); b[5]=25; b[17] &= (uint8_t)~1u;
    static const uint8_t tail[] = {8,0,0,'Q', 45,0,0, 8,'z',1,0xfc,2};
    memcpy(b+sizeof seq,tail,sizeof tail);
    return matches(b,sizeof b,"ABCDEFGHZBCDEFGHQzzzzzzzz",25);
}

int main(void)
{
    const uint8_t s[] = {0x28,0xb5,0x2f,0xfd,0x20,7, 32,0,0,'A','B','C','D', 53,0,0, 0,1,0,0,0,2};
    const uint8_t empty[] = {0x28,0xb5,0x2f,0xfd,0,0, 0,0,0,1,0,0};
    CHECK(size_headers(),"Zstandard two-byte content size includes 256, raw and repeated blocks");
    CHECK(bad_headers(),"Zstandard truncation, reserved bit, missing dictionary and ignored optional bit");
    CHECK(first_frame(),"Zstandard input extent ends at the first frame and output respects capacity");
    CHECK(checksum_row(),"Zstandard materialized output checks the low 32 bits of the content hash");
    CHECK(matches(s,sizeof s,"ABCDABC",7),"Zstandard predefined states reference the previous raw block");
    CHECK(offsets(),"Zstandard moves the three recent offsets in recency order, including zero literal length");
    CHECK(window(),"Zstandard enforces the block limit at the declared window size");
    CHECK(rle_bits(),"Zstandard RLE sequence tables and reverse bitstream exact end");
    CHECK(keep_tables(),"Zstandard retains sequence tables and offsets across an intervening raw block");
    CHECK(matches(empty,sizeof empty,"",0),"Zstandard zero-byte blocks and a frame without a declared size");
    return wrong != 0;
}
