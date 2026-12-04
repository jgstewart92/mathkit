/* Zstandard writer decisions on generated input, with exact reconstructed bytes. */
#include "../include/mk_pack_zwrite.h"
#include "t.h"

static uint32_t zr(uint32_t *state)
{
    uint32_t t = *state;
    t ^= t << 13; t ^= t >> 17; t ^= t << 5;
    return *state = t;
}

static int uniform_field(void)
{
    uint8_t a[400], out[400], zip[64];
    memset(a,0xa7,sizeof a);
    size_t n = mk_pk_z_write(a,sizeof a,zip,sizeof zip,0), used, bytes;
    return n == 15 && ((zip[7] >> 1) & 3) == 1 &&
           mk_pk_z_read(zip,n,out,sizeof out,&used,&bytes) && bytes==sizeof a && !memcmp(a,out,sizeof a);
}

static int across_block(void)
{
    size_t n = 2 * MK_PK_Z_BLOCK;
    uint8_t *a = (uint8_t *)malloc(n), *zip = (uint8_t *)malloc(n + 64), *out = (uint8_t *)malloc(n);
    int ok = 0;
    if (a && zip && out) {
        uint32_t rng = 257001;
        for (size_t i=0; i<MK_PK_Z_BLOCK; ++i) a[i] = (uint8_t)zr(&rng);
        memcpy(a + MK_PK_Z_BLOCK,a,MK_PK_Z_BLOCK);
        size_t cn = mk_pk_z_write(a,n,zip,n + 64,0), read, bytes;
        size_t first = cn >= 12 ? mk_pk_u24(zip + 9) : 0;
        size_t next = 12 + (first >> 3);
        ok = cn >= 12 && !(first & 7) && next <= cn && cn - next >= 3 &&
             (mk_pk_u24(zip + next) & 7u) == 5u && (mk_pk_u24(zip + next) >> 3) < 128 &&
             mk_pk_z_read(zip,cn,out,n,&read,&bytes) && bytes==n && !memcmp(a,out,n);
    }
    free(a); free(zip); free(out);
    return ok;
}

static int lazy(void)
{
    static const uint8_t a[] = "zABCD#nPqABCDEFGHIJKLMN!sYzABCDEFGHIJKLMN*";
    uint32_t n = sizeof a - 1, target = (uint32_t)(strrchr((const char *)a,'z') - (const char *)a + 1);
    mk_pk_zw_index h = {0}; uint32_t rep[3] = {1,4,8};
    int found = 0;
    h.single_predecessor = 1;
    if (mk_pk_zw_index_init(&h,a,n,17)) {
        size_t nl, nq = mk_pk_zw_lazy(&h,0,n,rep,&nl);
        uint32_t pos = 0;
        for (size_t j=0; j<nq; ++j) {
            pos += h.seq[j].ll;
            if (pos==target && h.seq[j].ml==14) found=1;
            pos += h.seq[j].ml;
        }
    }
    mk_pk_zw_free(&h);
    return found;
}

static int empty(void)
{
    uint8_t out[1] = {83}, zip[15] = {0};
    size_t used, made, n = mk_pk_z_write(out,0,zip + 1,13,0);
    return n==13 && zip[0]==0 && zip[14]==0 && mk_pk_z_read(zip+1,n,out,0,&used,&made) &&
           used==13 && made==0 && out[0]==83;
}

static int sizes(void)
{
    static const size_t n[] = {255,256,65791,65792};
    uint8_t *a = (uint8_t *)calloc(65792,1), zip[32];
    if (!a) return 0;
    int ok=1;
    for (unsigned k=0; k<sizeof n/sizeof n[0]; ++k) {
        size_t cn=mk_pk_z_write(a,n[k],zip,sizeof zip,0);
        uint64_t size, window;
        int present,checksum;
        if (!cn || !mk_pk_z_header(zip,cn,&window,&size,&present,&checksum) ||
            !checksum || !present || size!=n[k] || window!=n[k]) ok=0;
    }
    free(a);
    return ok;
}

static unsigned code_at(uint32_t value,const uint32_t *base,unsigned count)
{
    unsigned k=0;
    while(k+1<count && value>=base[k+1]) ++k;
    return k;
}

/* Enumerate all triples on small strings, including every earlier byte position and every
   possible prefix length. No match finder or range-minimum query participates in the oracle. */
static int exhaustive_one(const uint8_t *src,uint32_t n,int must_lit)
{
    uint32_t init[3]={1,4,8}, price[64], cost;
    mk_pk_zo_point point[64];
    mk_pk_zo_prices rates;
    mk_pk_zw_index h={0};
    if(!mk_pk_zw_index_init(&h,src,n,17)) { mk_pk_zw_free(&h); return 0; }
    size_t nl,nq=mk_pk_zw_lazy(&h,0,n,init,&nl);
    mk_pk_zo_train(&h,0,n,init,nq,nl,&rates,point);
    price[n]=0;
    for(uint32_t a=n; a-- > 0;) {
        price[a]=point[n].prefix-point[a].prefix;
        for(uint32_t p=a+(must_lit!=0); p+3<=n; ++p) {
            uint32_t ll=p-a, lc=code_at(ll,mk_pk_z_ll_base,36);
            for(uint32_t d=1; d<=p; ++d) {
                uint32_t max=0;
                while(p+max<n && src[p+max]==src[p+max-d]) ++max;
                unsigned oc=mk_pk_zo_log(mk_pk_z_offvalue(d,ll,point[p].recent));
                for(uint32_t l=3; l<=max; ++l) {
                    unsigned mc=code_at(l,mk_pk_z_ml_base,53);
                    uint32_t v=point[p].prefix-point[a].prefix+rates.ll[lc]+rates.of[oc]+rates.ml[mc]+price[p+l];
                    if(v<price[a]) price[a]=v;
                }
            }
        }
    }
    int ok=mk_pk_zw_archive_model(&h,0,n,init,&nq,&nl,&cost,must_lit) && cost==price[0];
    uint32_t pos=0,actual=0;
    for(size_t j=0; ok && j<nq; ++j) {
        mk_pk_z_triplet q=h.seq[j];
        uint32_t p=pos+q.ll;
        if((must_lit && !q.ll) || p>n || q.ml>n-p || !q.distance || q.distance>p ||
           memcmp(src+p,src+p-q.distance,q.ml)) { ok=0; break; }
        unsigned oc=mk_pk_zo_log(mk_pk_z_offvalue(q.distance,q.ll,point[p].recent));
        actual+=point[p].prefix-point[pos].prefix + rates.ll[code_at(q.ll,mk_pk_z_ll_base,36)] +
                rates.of[oc] + rates.ml[code_at(q.ml,mk_pk_z_ml_base,53)];
        pos=p+q.ml;
    }
    ok=ok && actual + point[n].prefix-point[pos].prefix==price[0];
    mk_pk_zw_free(&h);
    return ok;
}

static int exhaustive(void)
{
    uint32_t seed=237; uint8_t src[45];
    for(unsigned j=0; j<128; ++j) {
        uint32_t n=16+j%29;
        for(uint32_t i=0; i<n; ++i) src[i]=(uint8_t)('a'+zr(&seed)%(2+j%3));
        if(!exhaustive_one(src,n,0) || !exhaustive_one(src,n,1)) return 0;
    }
    return 1;
}

static int range_minima(void)
{
    uint32_t seed=8301;
    mk_pk_zo_minima t={0};
    if(!mk_pk_zo_min_init(&t,79)) return 0;
    uint32_t value[80];
    for(unsigned i=80;i-- > 0;) {
        value[i]=zr(&seed)%17;
        mk_pk_zo_min_set(&t,i,value[i]);
        uint64_t want=UINT64_MAX;
        for(unsigned j=i; j<80; ++j) {
            uint64_t v=((uint64_t)value[j]<<32)|j;
            if(v<want) want=v;
            if(mk_pk_zo_get(&t,i,j)!=want) { free(t.v); return 0; }
        }
    }
    free(t.v); return 1;
}

static int all_prefixes(void)
{
    uint8_t text[127]; uint32_t seed=20132;
    for (unsigned trial=0; trial<32; ++trial) {
        uint32_t n=24+zr(&seed)%100;
        for (uint32_t i=0; i<n; ++i)
            text[i] = (uint8_t)(trial%3==0 ? i%11 : zr(&seed)%(3+trial));
        uint32_t *best=NULL;
        if (!mk_pk_zo_longest(text,n,&best)) return 0;
        int ok=1;
        for (uint32_t i=0; i<n && ok; ++i) {
            uint32_t maximum=0, d=best[2*i], len=best[2*i+1];
            for (uint32_t j=0; j<i; ++j) {
                uint32_t k=0;
                while (i+k<n && text[i+k]==text[j+k]) ++k;
                if (k>maximum) maximum=k;
            }
            ok = len==maximum && (!len || (d && d<=i && !memcmp(text+i,text+i-d,len)));
        }
        free(best);
        if (!ok) return 0;
    }
    return 1;
}

static int common_prefix(void)
{
    uint8_t s[217];
    for(unsigned i=0; i<sizeof s; ++i) s[i]=(uint8_t)("abcd"[i%4]);
    s[107]^=4; s[175]^=1;
    mk_pk_zw_index h={0}; h.src=s;
    uint32_t rep[3]={1,4,8};
    mk_pk_zo_lcp cache[16]={{0}};
    for(uint32_t i=sizeof s-3; i>16; --i) {
        mk_pk_zo_matches opt={0};
        for(unsigned d=4; d<=12; d+=4) {
            size_t n=0; while(i+n<sizeof s && s[i+n]==s[i-d+n]) ++n;
            uint32_t got=mk_pk_zo_add(&h,i,sizeof s,d,rep,&opt,cache,15);
            if(got!=(n>=3?n:0)) return 0;
        }
    }
    return 1;
}

static int archive_size(void)
{
    enum { N=26510 };
    uint8_t *s=(uint8_t *)malloc(N), *a=(uint8_t *)malloc(N+64), *b=(uint8_t *)malloc(N+64);
    uint32_t seed=183; int ok=0;
    if(s && a && b) {
        for(size_t j=0; j<N; ++j) { uint32_t r=zr(&seed); s[j]=(uint8_t)((r&(r>>8))%59+40); }
        size_t x=mk_pk_z_write(s,N,a,N+64,0), y=mk_pk_z_write(s,N,b,N+64,1), used,made;
        ok=x && y && y<x && mk_pk_z_read(b,y,a,N,&used,&made) && used==y && made==N && !memcmp(s,a,N);
    }
    free(s); free(a); free(b); return ok;
}


static int alternating(void)
{
    enum { NREC=1536, WIDTH=13, N=NREC*WIDTH };
    uint8_t *s=(uint8_t *)malloc(N);
    uint8_t slow[24][7], cycle[79][6];
    uint32_t seed=80339;
    if (!s) return 0;
    for (size_t i=0; i<sizeof slow; ++i) ((uint8_t *)slow)[i]=(uint8_t)zr(&seed);
    for (size_t i=0; i<sizeof cycle; ++i) ((uint8_t *)cycle)[i]=(uint8_t)zr(&seed);
    for (unsigned i=0; i<NREC; ++i) {
        memcpy(s+i*WIDTH,cycle[i%79],6);
        memcpy(s+i*WIDTH+6,slow[i/64],7);
    }
    uint32_t initial[3]={1,4,8}, rep[3]={1,4,8}, pos=0;
    size_t nq=0,nl=0,lits=0,repeated=0;
    mk_pk_zw_index h={0};
    int ok=mk_pk_zw_index_init(&h,s,N,17) && mk_pk_zb_parse(&h,0,N,initial,&nq,&nl);
    for (size_t i=0; ok && i<nq; ++i) {
        mk_pk_z_triplet q=h.seq[i];
        uint32_t v=mk_pk_z_offvalue(q.distance,q.ll,rep);
        repeated+=!q.ll && v==1;
        (void)mk_pk_z_distance(rep,v,q.ll);
        if (q.ll>N-pos || q.ll>nl-lits || memcmp(h.literals+lits,s+pos,q.ll)) { ok=0; break; }
        pos+=q.ll; lits+=q.ll;
        if (!q.distance || q.distance>pos || q.ml>N-pos || memcmp(s+pos,s+pos-q.distance,q.ml)) { ok=0; break; }
        pos+=q.ml;
    }
    ok=ok && nl-lits==N-pos && !memcmp(h.literals+lits,s+pos,N-pos) && repeated>NREC;
    mk_pk_zw_free(&h); free(s);
    return ok;
}

int main(void)
{
    CHECK(uniform_field(),"Zstandard writer stores a uniform block as one repeated byte");
    CHECK(across_block(),"Zstandard writer matches the preceding 128 KiB raw block within the frame");
    CHECK(lazy(),"Zstandard lazy parse waits one byte for a fourteen-byte match");
    CHECK(empty(),"Zstandard writer emits an empty frame with its checksum in thirteen bytes");
    CHECK(sizes(),"Zstandard writer's one-, two-, and four-byte lengths at their boundaries");
    CHECK(exhaustive(),"Zstandard archive path matches exhaustive triples with either literal-run constraint");
    CHECK(range_minima(),"Zstandard archive range queries retain the cheapest endpoint across group boundaries");
    CHECK(common_prefix() && all_prefixes(),"Zstandard cached matches stop at the first change and suffix neighbours attain the longest earlier match");
    CHECK(archive_size(),"Zstandard archive's alternate parse saves bytes on a skewed literal alphabet");
    CHECK(alternating(),"Zstandard repeats alternating distances through zero-literal commands on two interleaved fields");
    return wrong != 0;
}
