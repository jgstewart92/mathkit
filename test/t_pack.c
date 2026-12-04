/* Byte counts, transactional outputs, seekable frames, the optional array
   transform, identical independent reads and bounded file streams. */
#include "../include/mk_pack.h"
#include "t.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static int modes(void)
{
    uint8_t data[803], output[803], frame[1010], copy[1010];
    for (size_t i=0;i<sizeof data;++i) data[i]=(uint8_t)(i%31);
    for (int mode=MK_PACK_FAST;mode<=MK_PACK_ARCHIVE;++mode) {
        mk_pack_level level=(mk_pack_level)mode;
        size_t cap=mk_pack_bound_blocks(sizeof data,level,400);
        if (!cap || cap>sizeof frame) return 0;
        size_t n=mk_pack_blocks(data,sizeof data,frame,cap,level,0,400);
        size_t n2=mk_pack_blocks(data,sizeof data,copy,sizeof copy,level,8,400);
        if (!n || n!=n2 || memcmp(frame,copy,n) ||
            mk_pk_u32(frame)!=(mode<3?UINT32_C(0x184d2204):UINT32_C(0xfd2fb528)) ||
            mk_unpack_size(frame,n)!=sizeof data || mk_unpack(frame,n,output,sizeof output)!=sizeof data ||
            memcmp(output,data,sizeof data)) return 0;
    }
    size_t bound=mk_pack_bound(sizeof data,MK_PACK_BALANCED);
    if (!bound || bound>sizeof copy) return 0;
    size_t a=mk_pack(data,sizeof data,frame,bound,MK_PACK_BALANCED,0);
    size_t b=mk_pack_blocks(data,sizeof data,copy,bound,MK_PACK_BALANCED,0,MK_PACK_BLOCK_BYTES);
    return a && a==b && !memcmp(frame,copy,a);
}
static int preserved(void)
{
    uint8_t raw[96], frame[300], dst[300], sentinel[300];
    memset(raw,'x',sizeof raw); memset(sentinel,0xc7,sizeof sentinel);
    size_t n=mk_pack_blocks(raw,sizeof raw,frame,sizeof frame,MK_PACK_FAST,0,48);
    if (!n) return 0;
    memcpy(dst,sentinel,sizeof dst);
    if (mk_unpack(frame,n,dst,sizeof raw-1) || memcmp(dst,sentinel,sizeof dst)) return 0;
    if (mk_pack_blocks(raw,sizeof raw,dst,n-1,MK_PACK_FAST,0,48) || memcmp(dst,sentinel,sizeof dst)) return 0;
    frame[n++]=0xb5;
    if (mk_unpack(frame,n,dst,sizeof dst) || memcmp(dst,sentinel,sizeof dst)) return 0;
    --n; frame[n-1]^=1;
    size_t used=329,written=123;
    if (mk_unpack(frame,n,dst,sizeof dst) || mk_unpack_size(frame,n) || memcmp(dst,sentinel,sizeof dst)) return 0;
    if (mk_unpack_frame(frame,n,dst,0,&used,&written) || used!=329 || written!=123) return 0;
    frame[n-1]^=1;
    memcpy(dst,frame,n);
    return mk_unpack(dst,n,dst+1,sizeof dst-1)==sizeof raw && !memcmp(raw,dst+1,sizeof raw);
}
static int seekable(void)
{
    uint8_t raw[90], wire[320], skip[11]={0x55,0x2a,0x4d,0x18,3,0,0,0,'m','s','g'},out[90];
    for(size_t i=0;i<sizeof raw;++i) raw[i]=(uint8_t)i;
    size_t n=mk_pack_blocks(raw,30,wire,180,MK_PACK_FAST,0,30);
    if(!n) return 0;
    memcpy(wire+n,skip,sizeof skip);
    size_t second=n+sizeof skip;
    size_t z=mk_pack_blocks(raw+30,60,wire+second,sizeof wire-second,MK_PACK_BALANCED,0,60);
    size_t used=0,written=0,wo=0,oo=0;
    uint8_t foreign[MK_PK_FILTER_HEADER];
    mk_pk_mark_filter(foreign,4,0);
    foreign[12]=91;
    if (!mk_unpack_standard_frame(foreign,sizeof foreign,NULL,0,&used,&written) ||
        used!=sizeof foreign || written!=0 ||
        mk_unpack_standard_frame(foreign,sizeof foreign-1,NULL,0,&used,&written) ||
        used!=sizeof foreign || written!=0 ||
        !mk_unpack_standard_frame(wire,n,out,sizeof out,&used,&written) ||
        used!=n || written!=30 || memcmp(raw,out,30)) return 0;
    return z && mk_pack_locate(wire,second+z,56,&wo,&oo) && wo==second && oo==30 &&
           !mk_pack_locate(wire,second+z,90,&wo,&oo) && mk_unpack_frame(wire,second+z,out,sizeof out,&used,&written) && used==n && written==30 &&
           mk_unpack_frame(wire+n,sizeof skip+z,NULL,0,&used,&written) && used==sizeof skip && !written &&
           mk_unpack_frame(wire+second,z,out,sizeof out,&used,&written) && used==z && written==60 &&
           !memcmp(out,raw+30,60) && mk_unpack(wire,second+z,out,sizeof out)==90 && !memcmp(raw,out,90);
}
static int array_filter(void)
{
    uint8_t data[8195],wire[8800],ordinary[8800],out[8195];
    for(unsigned width=4;width<=8;width*=2) {
        uint32_t random=1073;
        for(size_t i=0;i<sizeof data;++i) {
            random=random*UINT32_C(1664525)+UINT32_C(1013904223);
            data[i]=(i%width==0)?(uint8_t)(random>>24):0;
        }
        size_t a=mk_pack_blocks(data,sizeof data,ordinary,sizeof ordinary,MK_PACK_ARCHIVE,width,sizeof data);
        size_t b=mk_pack_array_blocks(data,sizeof data,wire,sizeof wire,MK_PACK_ARCHIVE,width,sizeof data);
        if(!a || !b || b>=a || mk_pk_filter_width(wire,b)!=(int)width ||
           mk_unpack(wire,b,out,sizeof out)!=sizeof data || memcmp(data,out,sizeof data)) return 0;
        size_t convenience=mk_pack_array(data,sizeof data,ordinary,sizeof ordinary,MK_PACK_ARCHIVE,width);
        if (convenience!=b || memcmp(ordinary,wire,b)) return 0;
        wire[16]^=1;
        if(mk_unpack(wire,b,out,sizeof out) || mk_unpack_size(wire,b)) return 0;
    }
    /* The second frame is constant and remains ordinary; the first uses lanes. */
    memset(data+4096,23,sizeof data-4096);
    size_t mixed=mk_pack_array_blocks(data,sizeof data,wire,sizeof wire,MK_PACK_ARCHIVE,8,4096);
    size_t u,m;
    if(!mixed || mk_pk_filter_width(wire,mixed)!=8 ||
       !mk_unpack_frame(wire,mixed,out,sizeof out,&u,&m) || m!=4096 ||
       mk_pk_filter_width(wire+u,mixed-u) || mk_unpack(wire,mixed,out,sizeof out)!=sizeof data ||
       memcmp(data,out,sizeof data)) return 0;
    FILE *packed=tmpfile(), *restored=tmpfile();
    int streamed=packed && restored && fwrite(wire,1,mixed,packed)==mixed && !fseek(packed,0,SEEK_SET) &&
                 mk_unpack_stream(packed,restored,4300,4096) && !fseek(restored,0,SEEK_SET) &&
                 fread(out,1,sizeof out,restored)==sizeof out && !memcmp(out,data,sizeof data);
    if(packed) fclose(packed);
    if(restored) fclose(restored);
    if(!streamed) return 0;
    memset(data,23,sizeof data);
    size_t a=mk_pack_blocks(data,sizeof data,ordinary,sizeof ordinary,MK_PACK_ARCHIVE,4,8195);
    size_t b=mk_pack_array_blocks(data,sizeof data,wire,sizeof wire,MK_PACK_ARCHIVE,4,8195);
    return a && a==b && !memcmp(wire,ordinary,a);
}
static int order(void)
{
    uint8_t data[769],wire[1800],out[769],again[1800];
    for(size_t i=0;i<sizeof data;++i) data[i]=(uint8_t)((i/71)*33 + i%17);
    size_t n=mk_pack_blocks(data,sizeof data,wire,sizeof wire,MK_PACK_BALANCED,0,101);
    if(!n) return 0;
    for(int threads=1;threads<=4;threads*=2) {
#ifdef _OPENMP
        omp_set_num_threads(threads);
#endif
        size_t z=mk_pack_blocks(data,sizeof data,again,sizeof again,MK_PACK_BALANCED,0,101);
        if(z!=n || memcmp(wire,again,n) || mk_unpack(wire,n,out,sizeof out)!=sizeof data ||
           memcmp(out,data,sizeof out)) return 0;
    }
    return 1;
}
static int streams(void)
{
    uint8_t data[2501],out[2501];
    for(size_t i=0;i<sizeof data;++i) data[i]=(uint8_t)(i/13);
    FILE *in=tmpfile(),*wire=tmpfile(),*result=tmpfile(),*stage=tmpfile(),*second=tmpfile();
    int ok=0;
    if(!in || !wire || !result || !stage || !second || fwrite(data,1,sizeof data,in)!=sizeof data || fseek(in,0,SEEK_SET)) goto done;
    if(!mk_pack_stream_staged(in,wire,stage,MK_PACK_FAST,0,500,0) || fseek(wire,0,SEEK_SET)) goto done;
    if(mk_unpack_stream(wire,result,800,499) || ftell(result)!=0 || fseek(wire,0,SEEK_SET)) goto done;
    if(!mk_unpack_stream(wire,result,800,500) || fseek(result,0,SEEK_SET) ||
       fread(out,1,sizeof out,result)!=sizeof out || fgetc(result)!=EOF || memcmp(data,out,sizeof data)) goto done;
    if(fseek(wire,0,SEEK_END) || fputc(0x80,wire)==EOF || fseek(wire,0,SEEK_SET) ||
       mk_unpack_stream_staged(wire,result,second,800,500) || ftell(result)!=(long)sizeof data)
        goto done;
    ok=1;
done:
    if(in) fclose(in);
    if(wire) fclose(wire);
    if(result) fclose(result);
    if(stage) fclose(stage);
    if(second) fclose(second);
    return ok;
}
static int empty(void)
{
    uint8_t wire[100];
    for(int level=1;level<=4;++level) {
        size_t z=mk_pack_blocks(NULL,0,wire,sizeof wire,(mk_pack_level)level,0,4096);
        size_t u=0,m=1;
        if(!z || !mk_unpack_frame(wire,z,NULL,0,&u,&m) || u!=z || m) return 0;
    }
    return !mk_pack_bound_blocks(SIZE_MAX,MK_PACK_FAST,1) && !mk_pack_bound_blocks(7,(mk_pack_level)0,20) &&
           !mk_pack_blocks("",0,wire,sizeof wire,MK_PACK_BALANCED,3,32);
}
int main(void)
{
    CHECK(modes(),"four settings preserve input bytes and standard frame type");
    CHECK(preserved(),"refusals preserve the whole destination and counts; overlapping buffers restore correctly");
    CHECK(seekable(),"start at the second independent frame through skippable metadata");
    CHECK(array_filter(),"shuffle widths four and eight, tail and original checksum; keep only a smaller frame");
    CHECK(order(),"independent frames restore in order at one, two and four threads");
    CHECK(streams(),"file streams honor frame limits and include the final partial frame");
    CHECK(empty(),"valid empty frames report success and invalid bounds are refused");
    return wrong;
}
