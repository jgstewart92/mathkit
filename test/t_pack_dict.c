/* Small wire fixtures explicitly cross the dictionary/output boundary and
   exercise the first repeated tables, initial offsets and history lifetime. */
#include "../include/mk_pack_dict.h"
#include "t.h"

static const uint8_t prefix[] = "ABCDEFGH";
static const uint8_t independent[] = "FGHFGHFabcdeFGHFGHFabcde";
static const uint8_t linked[] = "FGHFGHFabcdecdecdecabcde";

static size_t lz_frame(uint8_t *p, int reset, int checksum)
{
    const uint8_t block[] = {3,3,0,0x50,'a','b','c','d','e'};
    mk_pk_put32(p, UINT32_C(0x184d2204));
    p[4] = (uint8_t)(0x49 | (reset ? 32 : 0) | (checksum ? 4 : 0));
    p[5] = 0x40;
    memset(p+6, 0, 8); p[6] = 24;
    mk_pk_put32(p+14, 317);
    p[18] = (uint8_t)(mk_pk_xxh32(p+4, 14) >> 8);
    size_t at = 19;
    for (unsigned i = 0; i < 2; ++i) {
        mk_pk_put32(p+at, sizeof block);
        memcpy(p+at+4, block, sizeof block);
        at += 4 + sizeof block;
    }
    mk_pk_put32(p+at, 0); at += 4;
    if (checksum) {
        mk_pk_put32(p+at, mk_pk_xxh32(reset ? independent : linked, 24));
        at += 4;
    }
    return at;
}

static int lz_modes(void)
{
    uint8_t frame[80], out[24];
    for (int mode = 0; mode < 2; ++mode) {
        size_t n = lz_frame(frame, mode, 1), u = 0, m = 0;
        if (!mk_unpack_frame_dict(frame,n,out,sizeof out,prefix,8,317,&u,&m) ||
            u != n || m != 24 || memcmp(out,mode ? independent : linked,24)) return 0;
    }
    return 1;
}

static int lz_id(void)
{
    uint8_t frame[80], out[24], keep[24];
    memset(out,79,sizeof out); memcpy(keep,out,sizeof out);
    size_t n = lz_frame(frame,1,0), u = 71, m = 19;
    return !mk_unpack_frame_dict(frame,n,out,sizeof out,prefix,8,318,&u,&m) &&
           u == 71 && m == 19 && !memcmp(keep,out,sizeof out);
}

static int trained(void)
{
    /* Two equally likely symbols in each FSE table. State zero emits symbol
       zero. Zero literals and offset value one select the second repeat offset. */
    uint8_t d[] = {0x37,0xa4,0x30,0xec,70,0,0,0,128,0x10,0x10,0x3f,0x10,0x3f,0x10,0x3f,
                   1,0,0,0,5,0,0,0,8,0,0,0,'a','b','c','d','e','f','g','h'};
    const uint8_t f[] = {0x28,0xb5,0x2f,0xfd,0x01,0,70,45,0,0,0,1,0xfc,0,0x80};
    uint8_t out[3] = {0};
    size_t used = 0, made = 0;
    int ok = mk_unpack_frame_dict(f,sizeof f,out,3,d,sizeof d,0,&used,&made) &&
             used == sizeof f && made == 3 && !memcmp(out,"def",3);
    d[4] = 71;
    ok &= !mk_unpack_frame_dict(f,sizeof f,out,3,d,sizeof d,0,&used,&made);
    d[4] = 70;
    d[20] = 0;
    ok &= !mk_unpack_frame_dict(f,sizeof f,out,3,d,sizeof d,0,&used,&made);
    d[20] = 5;
    d[8] = 255;
    ok &= !mk_unpack_frame_dict(f,sizeof f,out,3,d,sizeof d,0,&used,&made);
    return ok;
}

static int raw_window(void)
{
    const uint8_t d[] = "abcdefghijklmnop";
    const uint8_t f[] = {0x28,0xb5,0x2f,0xfd,0x20,8,61,0,0,0,1,0x54,0,3,5,0x0c};
    uint8_t out[1030], frame[1060] = {0x28,0xb5,0x2f,0xfd,0,0,0,0x20,0};
    size_t u = 0, m = 0;
    int ok = mk_unpack_frame_dict(f,sizeof f,out,sizeof out,d,16,0,&u,&m) &&
             m == 8 && !memcmp(out,"hijklmno",8) && !mk_unpack_frame_dict(f,sizeof f,out,sizeof out,d,7,0,&u,&m);
    uint8_t magic[16];
    memcpy(magic,d,sizeof magic);
    mk_pk_put32(magic,UINT32_C(0xec30a437));
    ok = ok && !mk_unpack_frame_dict(f,sizeof f,out,sizeof out,magic,sizeof magic,0,&u,&m) &&
         mk_unpack_zstd_raw_dict(f,sizeof f,out,sizeof out,magic,sizeof magic,&u,&m) &&
         m == 8 && !memcmp(out,"hijklmno",8);
    memset(frame+9,'w',1024);
    /* Offset 1026 reaches two bytes into the dictionary at exactly Window_Size. */
    const uint8_t last[] = {69,0,0,0,1,0x54,0,10,0,5,4};
    memcpy(frame+1033,last,sizeof last);
    ok = ok && mk_unpack_frame_dict(frame,1033+sizeof last,out,sizeof out,d,16,0,&u,&m) &&
         m == 1027 && !memcmp(out+1024,"opw",3);
    const uint8_t one[] = {8,0,0,'w'};
    memcpy(frame+1033,one,sizeof one);
    memcpy(frame+1037,last,sizeof last);
    return ok && !mk_unpack_frame_dict(frame,1037+sizeof last,out,sizeof out,d,16,0,&u,&m);
}

static int alias(void)
{
    uint8_t frame[80], saved[80], d[24] = "ABCDEFGH";
    size_t n = lz_frame(frame,1,1), u = 81, m = 31;
    int ok = mk_unpack_frame_dict(frame,n,frame,sizeof frame,d,8,317,&u,&m) &&
             u == n && m == 24 && !memcmp(frame,independent,24);
    n = lz_frame(frame,1,1);
    ok = ok && mk_unpack_frame_dict(frame,n,d,sizeof d,d,8,317,&u,&m) && !memcmp(d,independent,24);
    memcpy(saved,frame,n);
    u = 53; m = 17;
    return ok && !mk_unpack_frame_dict(frame,n,frame,sizeof frame,"XXXXXXXX",8,317,&u,&m) &&
           u == 53 && m == 17 && !memcmp(frame,saved,n);
}

int main(void)
{
    CHECK(lz_modes(), "LZ4 dictionary matches cross into restored bytes and independent blocks restart their prefix");
    CHECK(lz_id(), "LZ4 mismatched external dictionary ID preserves the destination and size results");
    CHECK(trained(), "Zstandard initializes repeated entropy tables and offsets from the matching formatted dictionary");
    CHECK(raw_window(), "Zstandard raw dictionary offsets can exceed the window until decoded output surpasses it");
    CHECK(alias(), "dictionary decoding supports overlapping buffers and preserves them on a checksum failure");
    return wrong;
}
