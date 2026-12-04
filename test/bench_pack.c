#define _POSIX_C_SOURCE 200809L
/* One generated field, all four settings. Each line times a whole write and
   read including their temporary storage. Frame sizes are in MiB. */
#include "../include/mk_pack.h"
#include <stdio.h>
#include <time.h>

static double stamp(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)) exit(2);
    return (double)t.tv_sec+1e-9*(double)t.tv_nsec;
}
int main(int argc, char **argv)
{
    if (argc>2) return 2;
    char *end=NULL;
    unsigned long m=argc==2?strtoul(argv[1],&end,10):4;
    if ((end && *end) || (m!=1 && m!=4 && m!=16)) return 2;
    size_t block=(size_t)m<<20, n=2u<<20;
    uint8_t *src=(uint8_t *)malloc(n), *dst=(uint8_t *)malloc(n);
    size_t cap=mk_pack_bound_blocks(n,MK_PACK_ARCHIVE,block);
    uint8_t *wire=(uint8_t *)malloc(cap);
    if (!src || !dst || !wire) { free(src); free(dst); free(wire); return 2; }
    for (size_t i=0;i<n/4;++i) mk_pk_put32(src+4*i,(uint32_t)(i/7+i%29));
    int ok=1;
    puts("level\tframe_MiB\ttrial\tsource_bytes\tstored_bytes\twrite_MB_s\tread_MB_s");
    for (int level=1;level<=4 && ok;++level) {
        for (unsigned trial=1;trial<=3;++trial) {
            double a=stamp();
            size_t z=mk_pack_blocks(src,n,wire,cap,(mk_pack_level)level,0,block);
            double b=stamp();
            size_t got=mk_unpack(wire,z,dst,n);
            double c=stamp();
            if (!z || got!=n || memcmp(src,dst,n) || !(c>b && b>a)) { ok=0; break; }
            printf("%d\t%lu\t%u\t%zu\t%zu\t%.3f\t%.3f\n",level,m,trial,n,z,
                   (double)n*1e-6/(b-a),(double)n*1e-6/(c-b));
        }
    }
    free(wire); free(src); free(dst);
    return !ok;
}
