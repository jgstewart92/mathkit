/* mathkit: encode independently decodable Zstandard frames (RFC 8878). A frame's native blocks share
   a match history. Only adopted compressed blocks change the three recent offsets. */
#ifndef MK_PACK_ZWRITE_H
#define MK_PACK_ZWRITE_H
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "mk_pack_match.h"
#include "mk_pack_zstd.h"
#include "mk_pack_zentropy.h"

typedef struct {
    const uint8_t *src;
    uint32_t *prev4, *prev3, *longest;
    int single_predecessor;
    uint8_t *literals;
    mk_pk_z_triplet *seq;
} mk_pk_zw_index;

typedef struct { uint32_t length, distance; int value; } mk_pk_zw_match;

static inline void mk_pk_zw_free(mk_pk_zw_index *h)
{
    free(h->longest); free(h->prev4); free(h->prev3); free(h->literals); free(h->seq);
}


/* At a suffix rank, the adjacent previously occurring suffix above or below attains the
   longest earlier match. A monotonic stack gives the nearest smaller text position on each
   side of every rank. The minimum adjacent LCP during its pop gives the exact match length. */
static inline int mk_pk_zo_longest(const uint8_t *text, uint32_t n, uint32_t **result)
{
    size_t count = n < 256 ? 256 : n;
    uint32_t *work = (uint32_t *)malloc((4 * (size_t)n + count) * sizeof(*work));
    uint32_t *best = (uint32_t *)calloc(2 * (size_t)n,sizeof(*best));
    if (!work || !best) { free(work); free(best); return 0; }
    uint32_t *sa = work, *r0 = sa+n, *r1 = r0+n, *lcp = r1+n, *edge = lcp+n;
    uint32_t *rank = mk_pk_match_suffix(text,n,sa,r0,r1,lcp,edge);
    uint32_t common = 0;
    for (uint32_t i = 0; i < n; ++i) {
        uint32_t r = rank[i];
        if (!r) { lcp[0]=0; common=0; continue; }
        uint32_t j = sa[r-1], limit = n - (i > j ? i : j);
        while (common < limit && text[i+common] == text[j+common]) ++common;
        lcp[r] = common;
        if (common) --common;
    }
    /* Each popped suffix first meets an earlier text position on its right. The stack
       top that survives gives the current suffix its first earlier position on its left. */
    uint32_t *stack = r0, depth = 0;
    for (uint32_t r = 0; r < n; ++r) {
        uint32_t p = sa[r], len = lcp[r];
        while (depth && stack[depth-1] > p) {
            uint32_t q = stack[depth-1], distance = q-p;
            if (len > best[2*q+1] || (len == best[2*q+1] && distance < best[2*q])) {
                best[2*q] = distance; best[2*q+1] = len;
            }
            if (edge[depth-1] < len) len = edge[depth-1];
            --depth;
        }
        if (depth) { best[2*p]=p-stack[depth-1]; best[2*p+1]=len; }
        else len=0;
        stack[depth]=p; edge[depth++]=len;
    }
    free(work); *result=best;
    return 1;
}

static inline int mk_pk_zw_index_init(mk_pk_zw_index *h, const uint8_t *p, size_t n, unsigned table_bits)
{
    while (table_bits > 8 && ((size_t)1 << (table_bits - 1)) >= n) --table_bits;
    size_t slots = (size_t)1 << table_bits;
    size_t block = n < MK_PK_Z_BLOCK ? n : MK_PK_Z_BLOCK;
    h->src = p;
    h->prev4 = (uint32_t *)malloc(n * sizeof(*h->prev4));
    if (!h->single_predecessor) h->prev3 = (uint32_t *)malloc(n * sizeof(*h->prev3));
    h->literals = (uint8_t *)malloc(block);
    h->seq = (mk_pk_z_triplet *)malloc((block / 3 + 1) * sizeof(*h->seq));
    uint32_t *heads = (uint32_t *)calloc(h->single_predecessor ? slots : slots * 2, sizeof(*heads));
    if (!heads || !h->prev4 || (!h->single_predecessor && !h->prev3) || !h->literals || !h->seq) {
        free(heads);
        return 0;
    }
    const unsigned shift = 32 - table_bits;
    for (uint32_t i = 0; (size_t)i + 3 <= n; ++i) {
        uint32_t w = mk_pk_u24(p + i);
        if (!h->single_predecessor) {
            uint32_t h3 = (w * UINT32_C(506832829)) >> shift;
            h->prev3[i] = heads[slots + h3];
            heads[slots + h3] = i + 1;
        }
        if ((size_t)i + 4 <= n) {
            w |= (uint32_t)p[i + 3] << 24;
            uint32_t h4 = (w * UINT32_C(2654435761)) >> shift;
            h->prev4[i] = heads[h4];
            heads[h4] = i + 1;
        }
    }
    free(heads);
    return 1;
}

static inline uint32_t mk_pk_zw_equal(const uint8_t *a, const uint8_t *b, uint32_t limit)
{
    uint32_t k = 0;
    while (limit - k >= 8 && memcmp(a + k, b + k, 8) == 0) k += 8;
    while (k < limit && a[k] == b[k]) ++k;
    return k;
}

static inline mk_pk_zw_match mk_pk_zw_candidate(const mk_pk_zw_index *h, uint32_t p, uint32_t end,
                                                 uint32_t distance, uint32_t ll, const uint32_t recent[3],
                                                 mk_pk_zw_match best)
{
    const uint8_t *a = h->src + p, *b = a - distance;
    uint32_t available = end - p;
    if (available < 3 || mk_pk_u24(a) != mk_pk_u24(b)) return best;
    unsigned ob = mk_pk_elog(mk_pk_z_offvalue(distance,ll,recent));
    if (best.length >= 8 && best.length < available && a[best.length - 3] != b[best.length - 3] &&
        (int)(8 * (best.length - 3)) - (int)ob <= best.value) return best;
    uint32_t length = 3 + mk_pk_zw_equal(a + 3,b + 3,available - 3);
    /* One literal saved is approximately eight bits. A longer distance needs more low bits.
       The fixed token allowance keeps costly faraway three-byte matches as literals. */
    int value = (int)(8 * length) - (int)ob - 11;
    if (value > best.value || (value == best.value && value > 0 && distance < best.distance))
        return (mk_pk_zw_match){length,distance,value};
    return best;
}

static inline mk_pk_zw_match mk_pk_zw_find(const mk_pk_zw_index *h, uint32_t p, uint32_t end,
                                           uint32_t ll, const uint32_t recent[3])
{
    mk_pk_zw_match best = {0,0,0};
    if (end - p < 3) return best;
    for (unsigned k = 0; k < 3; ++k) {
        uint32_t d = recent[k];
        if (d && d <= p) best = mk_pk_zw_candidate(h,p,end,d,ll,recent,best);
    }
    if (best.length == end - p) return best;
    if (h->single_predecessor) {
        if (end - p >= 4 && h->prev4[p])
            best = mk_pk_zw_candidate(h,p,end,p + 1 - h->prev4[p],ll,recent,best);
        return best;
    }
    uint32_t previous = h->prev3[p];
    if (previous) best = mk_pk_zw_candidate(h,p,end,p + 1 - previous,ll,recent,best);
    if (end - p >= 4) {
        previous = h->prev4[p];
        for (unsigned depth = 0; previous && depth < 20; ++depth) {
            uint32_t q = previous - 1;
            best = mk_pk_zw_candidate(h,p,end,p - q,ll,recent,best);
            if (best.length >= 96 || best.length == end - p) break;
            previous = h->prev4[q];
        }
    }
    return best;
}

static inline size_t mk_pk_zw_lazy(const mk_pk_zw_index *h, uint32_t start, uint32_t end,
                                   const uint32_t initial[3], size_t *literal_count)
{
    uint32_t recent[3] = {initial[0],initial[1],initial[2]};
    uint32_t p = start, anchor = start;
    size_t nq = 0, nl = 0;
    while (end - p >= 3) {
        mk_pk_zw_match m = mk_pk_zw_find(h,p,end,p-anchor,recent);
        if (!m.length) { ++p; continue; }
#if !defined(MK_MUTATE) || MK_MUTATE != 3972
        if (m.length < 96 && end - p >= 4) {
            mk_pk_zw_match next = mk_pk_zw_find(h,p + 1,end,p + 1 - anchor,recent);
            if (next.value > m.value + 8) { ++p; continue; }
        }
#endif
        while (p > anchor && p > m.distance && h->src[p-1] == h->src[p-1-m.distance]) {
            --p; ++m.length;
        }
        uint32_t ll = p - anchor;
        if (ll) memcpy(h->literals + nl,h->src + anchor,ll);
        nl += ll;
        h->seq[nq++] = (mk_pk_z_triplet){ll,m.length,m.distance};
        (void)mk_pk_z_distance(recent,mk_pk_z_offvalue(m.distance,ll,recent),ll);
        p += m.length;
        anchor = p;
    }
    if (end != anchor) memcpy(h->literals + nl,h->src + anchor,end - anchor);
    *literal_count = nl + end - anchor;
    return nq;
}

static inline int mk_pk_zw_uniform(const uint8_t *p, size_t n)
{
    return n > 1 && memcmp(p,p + 1,n - 1) == 0;
}

/* Archive parsing. At the start a of a literal run, a sequence first copies literals [a,i) and
   then matches [i,e). Tail literals have no length code. With fixed symbol prices, the cost is
     literal_prefix[i] - literal_prefix[a] + LL(i-a) + OF(distance) + ML(e-i) + best[e].
   Integer prices are sixteenths of a bit. A first lazy parse supplies the histograms and the
   estimated recent offsets at each position. They stay fixed throughout this shortest-path pass.
   All legal prefix lengths of the retained matches participate. Searches of the four- and
   three-byte chains are bounded. The emitted streams determine which candidate is actually kept. */
#define MK_PK_ZO_INF (UINT32_MAX / 4u)
#define MK_PK_ZO_GROUP 8u

typedef struct {
    uint64_t *v, *prefix, *suffix, *groups;
    uint32_t last, ng;
} mk_pk_zo_minima;

static inline uint64_t mk_pk_zo_min(uint64_t a, uint64_t b) { return a < b ? a : b; }

static inline unsigned mk_pk_zo_log(uint32_t v)
{
#if defined(__GNUC__) || defined(__clang__)
    return (unsigned)(sizeof(unsigned) * 8 - 1) - (unsigned)__builtin_clz(v);
#else
    return mk_pk_elog(v);
#endif
}

/* Points become known from right to left. Completed groups get prefix/suffix minima and a
   sparse table. The low 32 bits retain the attaining position for reconstruction and ties. */
static inline int mk_pk_zo_min_init(mk_pk_zo_minima *t, uint32_t last)
{
    size_t n = (size_t)last + 1;
    t->last = last; t->ng = last / MK_PK_ZO_GROUP + 1;
    unsigned levels = mk_pk_zo_log(t->ng) + 1u;
    t->v = (uint64_t *)malloc((3 * n + (size_t)levels * t->ng) * sizeof(*t->v));
    if (!t->v) return 0;
    t->prefix = t->v + n; t->suffix = t->prefix + n; t->groups = t->suffix + n;
    return 1;
}

static inline void mk_pk_zo_min_set(mk_pk_zo_minima *t, uint32_t i, uint32_t value)
{
    uint64_t v = ((uint64_t)value << 32) | i;
    uint32_t group = i / MK_PK_ZO_GROUP, start = group * MK_PK_ZO_GROUP;
    uint32_t end = start + MK_PK_ZO_GROUP - 1;
    if (end > t->last) end = t->last;
    t->v[i] = v;
    t->suffix[i] = i == end ? v : mk_pk_zo_min(v,t->suffix[i+1]);
    if (i != start) return;
    t->prefix[i] = v;
    for (uint32_t j = i + 1; j <= end; ++j) t->prefix[j] = mk_pk_zo_min(t->prefix[j-1],t->v[j]);
    uint64_t *row = t->groups + group;
    *row = t->suffix[i];
    for (unsigned half = 1; 2u * half <= t->ng - group; half <<= 1) {
        uint64_t q = mk_pk_zo_min(row[0],row[half]);
        row += t->ng;
        row[0] = q;
    }
}

static inline uint64_t mk_pk_zo_get(const mk_pk_zo_minima *t, uint32_t l, uint32_t r)
{
    uint32_t a = l / MK_PK_ZO_GROUP, b = r / MK_PK_ZO_GROUP;
    if (a == b) {
        uint64_t v = t->v[l];
        for (uint32_t i = l + 1; i <= r; ++i) v = mk_pk_zo_min(v,t->v[i]);
        return v;
    }
    uint64_t v = mk_pk_zo_min(t->suffix[l],t->prefix[r]);
    if (b > a + 1
#if defined(MK_MUTATE) && MK_MUTATE == 3976
        && b - a > 2
#endif
    ) {
        unsigned level = mk_pk_zo_log(b - a - 1);
        const uint64_t *row = t->groups + (size_t)level * t->ng;
        v = mk_pk_zo_min(v,mk_pk_zo_min(row[a + 1],row[b - (1u << level)]));
    }
    return v;
}

typedef struct { uint32_t length, distance; } mk_pk_zo_edge;
typedef struct {
    uint32_t prefix, lit_end, recent[3];
    mk_pk_zo_edge match[2]; /* indexed by whether there are literals before this match */
} mk_pk_zo_point;
typedef struct {
    uint32_t lit[256], ll[36], ml[53], of[32];
    unsigned order[32];
} mk_pk_zo_prices;

static inline uint32_t mk_pk_zo_log16(uint32_t x)
{
    unsigned k = mk_pk_zo_log(x);
    uint32_t base = UINT32_C(1) << k;
    return k * 16u + ((x - base) * 16u) / base;
}

static inline void mk_pk_zo_price(uint32_t *v, unsigned n, uint32_t total, const uint8_t *extra)
{
    uint32_t top = mk_pk_zo_log16(total + n);
    for (unsigned i = 0; i < n; ++i)
        v[i] = top - mk_pk_zo_log16(v[i] + 1) + (extra ? (uint32_t)extra[i] * 16u : 0u);
}

static inline void mk_pk_zo_train(const mk_pk_zw_index *h, uint32_t start, uint32_t end,
                                  const uint32_t initial[3], size_t nq, size_t nl,
                                  mk_pk_zo_prices *price, mk_pk_zo_point *point)
{
    memset(price,0,sizeof(*price));
    for (size_t i=0; i<nl; ++i) ++price->lit[h->literals[i]];
    uint32_t pos = 0, rep[3] = {initial[0],initial[1],initial[2]};
    for (size_t i=0; i<nq; ++i) {
        mk_pk_z_triplet q = h->seq[i];
        uint32_t value = mk_pk_z_offvalue(q.distance,q.ll,rep);
        ++price->ll[mk_pk_zw_length_symbol(q.ll,mk_pk_z_ll_base,36)];
        ++price->ml[mk_pk_zw_length_symbol(q.ml,mk_pk_z_ml_base,53)];
        ++price->of[mk_pk_zo_log(value)];
        uint32_t next = pos + q.ll + q.ml;
        while (pos < next) { memcpy(point[pos].recent,rep,sizeof rep); ++pos; }
        (void)mk_pk_z_distance(rep,value,q.ll);
    }
    while (pos < end - start) { memcpy(point[pos].recent,rep,sizeof rep); ++pos; }
    mk_pk_zo_price(price->lit,256,(uint32_t)nl,NULL);
    mk_pk_zo_price(price->ll,36,(uint32_t)nq,mk_pk_z_ll_bits);
    mk_pk_zo_price(price->ml,53,(uint32_t)nq,mk_pk_z_ml_bits);
    mk_pk_zo_price(price->of,32,(uint32_t)nq,NULL);
    for (unsigned i=0; i<32; ++i) {
        price->of[i] += 16u * i;
        unsigned j=i;
        while (j && price->of[i] < price->of[price->order[j-1]]) {
            price->order[j] = price->order[j-1]; --j;
        }
        price->order[j] = i;
    }
    point[0].prefix = 0;
    for (uint32_t i = 0; i < end - start; ++i) {
        uint32_t v = price->lit[h->src[start+i]];
        point[i+1].prefix = point[i].prefix + (v < 176 ? v : 176); /* eleven Huffman bits */
    }
}

typedef struct { uint32_t distance, position, length; } mk_pk_zo_lcp;
typedef struct {
    mk_pk_zo_edge by_code[2][32];
} mk_pk_zo_matches;

/* Reuse a known common prefix on the same diagonal. Byte comparison establishes every cached length. */
static inline uint32_t mk_pk_zo_add(const mk_pk_zw_index *h, uint32_t p, uint32_t end, uint32_t d,
                                    const uint32_t rep[3], mk_pk_zo_matches *options,
                                    mk_pk_zo_lcp *cache, uint32_t mask)
{
    if (!d || d > p) return 0;
    const uint8_t *a = h->src + p, *b = a - d;
    if (mk_pk_u24(a) != mk_pk_u24(b)) return 0;
    mk_pk_zo_lcp *hit = &cache[d & mask];
    uint32_t len;
    if (hit->distance == d && hit->position >= p && hit->position - p <= 32) {
        uint32_t gap = hit->position - p;
        len = mk_pk_zw_equal(a,b,gap);
        if (len == gap) {
            len += hit->length;
#if defined(MK_MUTATE) && MK_MUTATE == 3977
            if (gap && len > 3) --len;
#endif
        }
    } else {
        len = 3 + mk_pk_zw_equal(a+3,b+3,end-p-3);
    }
    hit->distance = d; hit->position = p; hit->length = len;
    for (unsigned ll = 0; ll <= 1; ++ll) {
        unsigned oc = mk_pk_zo_log(mk_pk_z_offvalue(d,ll,rep));
        mk_pk_zo_edge *e = &options->by_code[ll][oc];
        if (len > e->length || (len == e->length && d < e->distance))
            *e = (mk_pk_zo_edge){len,d};
    }
    return len;
}

static inline void mk_pk_zo_collect(const mk_pk_zw_index *h, uint32_t p, uint32_t end,
                                    const uint32_t rep[3], mk_pk_zo_matches *o,
                                    mk_pk_zo_lcp *cache, uint32_t mask)
{
    if (end-p < 3) return;
    if (h->longest) {
        uint32_t d=h->longest[2*p], len=h->longest[2*p+1];
        if(len>end-p)len=end-p;
        if(d && len>=3) for(unsigned ll=0;ll<=1;ll++) {
            unsigned oc=mk_pk_zo_log(mk_pk_z_offvalue(d,ll,rep));
            o->by_code[ll][oc]=(mk_pk_zo_edge){len,d};
        }
    }
    for (unsigned i=0; i<3; ++i) (void)mk_pk_zo_add(h,p,end,rep[i],rep,o,cache,mask);
    if (rep[0] > 1) (void)mk_pk_zo_add(h,p,end,rep[0]-1,rep,o,cache,mask);
    uint32_t q = h->prev3[p];
    for (unsigned count=0; q && count < 12; ++count) {
        --q;
        if (mk_pk_zo_add(h,p,end,p-q,rep,o,cache,mask) >= 96) break;
        q = h->prev3[q];
    }
    if (end-p < 4) return;
    q = h->prev4[p];
    for (unsigned count=0; q && count < 96; ++count) {
        --q;
        uint32_t len = mk_pk_zo_add(h,p,end,p-q,rep,o,cache,mask);
        if (len >= 256 || len == end-p) break;
        q = h->prev4[q];
    }
}

static inline uint32_t mk_pk_zo_pick(const mk_pk_zo_edge options[32], const mk_pk_zo_prices *pr,
                                     uint32_t p, const mk_pk_zo_minima *next, mk_pk_zo_edge *answer,
                                     const uint8_t *mlcode)
{
    uint32_t best = MK_PK_ZO_INF, covered = 2;
    *answer = (mk_pk_zo_edge){0,0};
    /* A cheaper offset of matching length L dominates every more expensive offset up through L. */
    for (unsigned j=0; j<32; ++j) {
        unsigned oc = pr->order[j];
        uint32_t len = options[oc].length;
        if (len <= covered) continue;
        uint32_t l = covered + 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3975
        l = len;
#endif
        for (unsigned k=mlcode[l]; l<=len; ++k) {
            uint32_t r = k < 52 && mk_pk_z_ml_base[k+1] <= len ? mk_pk_z_ml_base[k+1] - 1u : len;
            uint64_t key = mk_pk_zo_get(next,p+l,p+r);
            uint32_t cost = pr->ml[k] + pr->of[oc] + (uint32_t)(key >> 32);
            if (cost < best) {
                best = cost;
                *answer = (mk_pk_zo_edge){(uint32_t)key - p,options[oc].distance};
            }
            l = r + 1;
        }
        covered = len;
    }
    return best;
}

static inline int mk_pk_zw_archive_model(const mk_pk_zw_index *h, uint32_t start, uint32_t end,
                                   const uint32_t initial[3], size_t *nq, size_t *nl, uint32_t *model_cost, int must_lit)
{
    uint32_t length = end - start;
    mk_pk_zo_minima suffix = {0}, matches = {0};
    size_t count = (size_t)length + 1;
    mk_pk_zo_point *point = (mk_pk_zo_point *)malloc(count * sizeof(*point));
    uint8_t *mlcode = (uint8_t *)malloc(count * 2);
    uint32_t entries = 8;
    while (entries < length && entries < 32768) entries *= 2;
    mk_pk_zo_lcp *cache = (mk_pk_zo_lcp *)calloc(entries,sizeof(*cache));
    int ok = 0;
    if (!point || !mlcode || !cache || !mk_pk_zo_min_init(&suffix,length) || !mk_pk_zo_min_init(&matches,length))
        goto done;
    uint8_t *llcode = mlcode + count;
    mk_pk_zo_prices pr;
    mk_pk_zo_train(h,start,end,initial,*nq,*nl,&pr,point);
    for (uint32_t i=0, m=0, l=0; i<=length; ++i) {
        if (m<52 && i==mk_pk_z_ml_base[m+1]) ++m;
        if (l<35 && i==mk_pk_z_ll_base[l+1]) ++l;
        mlcode[i]=(uint8_t)m; llcode[i]=(uint8_t)l;
    }
    mk_pk_zo_min_set(&suffix,length,0);
    mk_pk_zo_min_set(&matches,length,MK_PK_ZO_INF);
    uint32_t nearest = length, farthest = 0;
    for (uint32_t p=length; p-- > 0;) {
        mk_pk_zo_matches opt = {0};
        mk_pk_zo_collect(h,start+p,end,point[p].recent,&opt,cache,entries-1);
        uint32_t zero = mk_pk_zo_pick(opt.by_code[0],&pr,p,&suffix,&point[p].match[0],mlcode);
        uint32_t positive = zero;
        if (!memcmp(opt.by_code[0],opt.by_code[1],sizeof opt.by_code[0]))
            point[p].match[1] = point[p].match[0];
        else
            positive = mk_pk_zo_pick(opt.by_code[1],&pr,p,&suffix,&point[p].match[1],mlcode);
        uint32_t pref = point[p].prefix;
        uint32_t best = point[length].prefix - pref, lit_end = length; /* final literals */
        if (!must_lit && zero < MK_PK_ZO_INF && zero + pr.ll[0] < best) {
            best = zero + pr.ll[0]; lit_end = p;
        }
        if (nearest < length) {
            uint32_t l = nearest - p, max = farthest - p;
            for (unsigned k = llcode[l]; l <= max; ++k) {
                uint32_t r = k < 35 && mk_pk_z_ll_base[k+1] <= max ? mk_pk_z_ll_base[k+1] - 1u : max;
                uint64_t key = mk_pk_zo_get(&matches,p+l,p+r);
                uint32_t v = (uint32_t)(key >> 32);
                if (v < MK_PK_ZO_INF && v - pref + pr.ll[k] < best) {
                    best = v - pref + pr.ll[k]; lit_end = (uint32_t)key;
                }
                l = r + 1;
            }
        }
        point[p].lit_end = lit_end;
        mk_pk_zo_min_set(&suffix,p,best);
        mk_pk_zo_min_set(&matches,p,positive < MK_PK_ZO_INF ? positive + pref : MK_PK_ZO_INF);
        if (positive < MK_PK_ZO_INF) {
            if (nearest == length) farthest=p;
            nearest=p;
        }
    }
    *model_cost = (uint32_t)(suffix.v[0] >> 32);
    size_t seqcount=0, lits=0;
    for (uint32_t p=0; p<length;) {
        uint32_t i = point[p].lit_end, ll = i - p;
        if (ll) memcpy(h->literals + lits,h->src + start + p,ll);
        lits += ll;
        if (i == length) break;
        mk_pk_zo_edge e = point[i].match[ll != 0];
        h->seq[seqcount++] = (mk_pk_z_triplet){ll,e.length,e.distance};
        p = i + e.length;
    }
    *nq=seqcount; *nl=lits; ok=1;
done:
    free(point); free(mlcode); free(cache); free(suffix.v); free(matches.v);
    return ok;
}

static inline int mk_pk_zw_archive(const mk_pk_zw_index *h, uint32_t start, uint32_t end,
                                   const uint32_t initial[3], size_t *nq, size_t *nl, uint32_t *cost)
{
    return mk_pk_zw_archive_model(h,start,end,initial,nq,nl,cost,0);
}

static inline size_t mk_pk_zw_sections(const mk_pk_zw_index *index, size_t nq, size_t nl,
                                       const uint32_t recent[3], uint32_t next[3], uint8_t *out, size_t cap)
{
    memcpy(next,recent,3 * sizeof(*next));
    size_t l,q;
    if (!mk_pk_z_write_literals(index->literals,nl,out,cap,&l) || l>=cap ||
        !mk_pk_z_write_seq(index->seq,nq,next,out+l,cap-l,&q) || q>cap-l) return 0;
    return l+q;
}

/* A second parse carries actual recent distances on each retained path. It explores the alternative
   model in which zero-literal commands repeatedly reuse history; actual encoded bytes decide. */
#define MK_PK_ZB_WIDTH 4u
typedef struct {
    uint32_t cost, score, prev, distance, literals, rep[3];
} mk_pk_zb_path;
typedef struct { unsigned count; mk_pk_zb_path path[MK_PK_ZB_WIDTH]; } mk_pk_zb_node;

static inline void mk_pk_zb_offer(mk_pk_zb_node *n,const mk_pk_zb_path *v)
{
    unsigned i, worst=0;
    for(i=0; i<n->count; ++i) {
        const mk_pk_zb_path *old=&n->path[i];
        if(v->rep[0]==old->rep[0] && v->rep[1]==old->rep[1] && v->rep[2]==old->rep[2] &&
           v->literals==old->literals) {
            if(v->score < old->score) n->path[i]=*v;
            return;
        }
        if(old->score > n->path[worst].score) worst=i;
    }
    if(n->count<MK_PK_ZB_WIDTH) n->path[n->count++]=*v;
    else if(v->score < n->path[worst].score) n->path[worst]=*v;
}

static inline uint32_t mk_pk_zb_lookup(const uint8_t *s,uint32_t p,uint32_t end,uint32_t d,
                                       mk_pk_zo_lcp *cache,uint32_t mask)
{
    if(!d || d>p || end-p<3 || mk_pk_u24(s+p)!=mk_pk_u24(s+p-d)) return 0;
    mk_pk_zo_lcp *entry=&cache[d & mask];
    if(entry->distance==d && entry->position<=p && p-entry->position <= entry->length)
        return entry->length-(p-entry->position);
    uint32_t length=3+mk_pk_zw_equal(s+p+3,s+p+3-d,end-p-3);
    *entry=(mk_pk_zo_lcp){d,p,length};
    return length;
}

static inline void mk_pk_zb_try(mk_pk_zb_node *node,uint32_t p,const mk_pk_zb_path *source,
                                const mk_pk_zo_prices *pr,const uint8_t *mlcode,const uint8_t *llcode,
                                uint32_t distance,uint32_t maximum)
{
    if(maximum<3) return;
    mk_pk_zb_path v=*source;
    uint32_t val=mk_pk_z_offvalue(distance,source->literals,v.rep);
#if defined(MK_MUTATE) && MK_MUTATE == 3979
    if (!source->literals && val == 1) return;
#endif
    (void)mk_pk_z_distance(v.rep,val,source->literals);
    v.distance=distance; v.literals=0;
    uint32_t cost=source->cost+pr->ll[llcode[source->literals]]+pr->of[mk_pk_zo_log(val)];
    uint32_t shortlimit=maximum<18?maximum:18;
    for(uint32_t length=3;length<=shortlimit;length++) {
        v.cost=cost+pr->ml[mlcode[length]];
        v.score=v.cost+pr->ll[0];
        mk_pk_zb_offer(&node[p+length],&v);
    }
    if(maximum>shortlimit) {
        v.cost=cost+pr->ml[mlcode[maximum]];
        v.score=v.cost+pr->ll[0];
        mk_pk_zb_offer(&node[p+maximum],&v);
    }
}

static inline int mk_pk_zb_parse(const mk_pk_zw_index *h,uint32_t start,uint32_t end,const uint32_t initial[3],
                                 size_t *nq,size_t *nl)
{
    uint32_t size=end-start;
    size_t count=(size_t)size+1;
    mk_pk_zb_node *node=(mk_pk_zb_node *)calloc(count,sizeof(*node));
    uint8_t *code=(uint8_t *)malloc(count*2);
    uint32_t entries=8;
    while(entries<size && entries<32768) entries*=2;
    mk_pk_zo_lcp *cache=(mk_pk_zo_lcp *)calloc(entries,sizeof(*cache));
    int ok=0;
    if(!node || !code || !cache) goto done;
    mk_pk_zo_prices pr;
    uint8_t *ml=code+count;
    for(uint32_t n=0,m=0,l=0;n<=size;n++) {
        if(m<52 && n==mk_pk_z_ml_base[m+1]) ++m;
        if(l<35 && n==mk_pk_z_ll_base[l+1]) ++l;
        ml[n]=(uint8_t)m; code[n]=(uint8_t)l;
    }
    /* Start with raw literal and extra-bit costs. A small token allowance tests a parse in which
       the entropy tables concentrate on a few zero-literal and repeated-distance symbols. */
    for(unsigned i=0;i<36;i++) pr.ll[i]=i ? 16u*mk_pk_z_ll_bits[i]+16u : 0;
    for(unsigned i=0;i<53;i++) pr.ml[i]=16u*mk_pk_z_ml_bits[i]+12u;
    for(unsigned i=0;i<32;i++) pr.of[i]=16u*i+(i>=2?48u:0u);
    node[0].count=1; memcpy(node[0].path[0].rep,initial,3*sizeof(uint32_t));
    for(uint32_t p=0;p<size;p++) {
        uint32_t abs=start+p;
        uint32_t sources[7]={0}, lengths[7]={0};
        unsigned ns=0;
        if(end-abs>=3) {
            for(unsigned mode=0;mode<2;mode++) {
                if(mode && end-abs<4) break;
                uint32_t q=mode?h->prev4[abs]:h->prev3[abs];
                for(unsigned step=0; q && step<(mode?6u:3u) && ns<7;step++) {
                    uint32_t d=abs+1-q, j=0;
                    while(j<ns && sources[j]!=d) ++j;
                    if(j==ns) {
                        uint32_t length=mk_pk_zb_lookup(h->src,abs,end,d,cache,entries-1);
                        if(length>=3) {sources[ns]=d;lengths[ns++]=length;}
                    }
                    q=mode?h->prev4[q-1]:h->prev3[q-1];
                }
            }
        }
        for(unsigned j=0;j<node[p].count;j++) {
            mk_pk_zb_path base=node[p].path[j];
            base.prev=p*MK_PK_ZB_WIDTH+j;
            mk_pk_zb_path literal=base;
            ++literal.literals; literal.distance=0;
            literal.cost+=128u;
            literal.score=literal.cost+pr.ll[code[literal.literals]];
            mk_pk_zb_offer(&node[p+1],&literal);
            for(unsigned k=0;k<ns;k++)
                mk_pk_zb_try(node,p,&base,&pr,ml,code,sources[k],lengths[k]);
            for(unsigned k=0;k<4;k++) {
                uint32_t d=k<3?base.rep[k]:base.rep[0]-1;
                unsigned t=0;
                while(t<ns && sources[t]!=d) ++t;
                if(t<ns) continue;
                uint32_t l=mk_pk_zb_lookup(h->src,abs,end,d,cache,entries-1);
                mk_pk_zb_try(node,p,&base,&pr,ml,code,d,l);
            }
        }
    }
    unsigned slot=0;
    for(unsigned i=1;i<node[size].count;i++) if(node[size].path[i].cost<node[size].path[slot].cost)slot=i;
    uint32_t p=size,index=size*MK_PK_ZB_WIDTH+slot;
    size_t nseq=0,lits=0;
    while(p) {
        const mk_pk_zb_path *step=&node[p].path[index%MK_PK_ZB_WIDTH];
        uint32_t from=step->prev/MK_PK_ZB_WIDTH;
        if(step->distance) {
            uint32_t ll=node[from].path[step->prev%MK_PK_ZB_WIDTH].literals;
            h->seq[nseq++]=(mk_pk_z_triplet){ll,p-from,step->distance};
        }
        p=from; index=step->prev;
    }
    for(size_t a=0;a<nseq/2;a++) {
        mk_pk_z_triplet t=h->seq[a]; h->seq[a]=h->seq[nseq-1-a]; h->seq[nseq-1-a]=t;
    }
    p=start;
    for(size_t i=0;i<nseq;i++) {
        mk_pk_z_triplet q=h->seq[i];
        if(q.ll)memcpy(h->literals+lits,h->src+p,q.ll);
        p+=q.ll+q.ml;lits+=q.ll;
    }
    if(end>p)memcpy(h->literals+lits,h->src+p,end-p);
    *nl=lits+end-p;*nq=nseq;ok=1;
done:
    free(node); free(code); free(cache); return ok;
}

static inline int mk_pk_zb_worth(const mk_pk_z_triplet *seq,size_t count,size_t n,const uint32_t initial[3])
{
    if (count < 16 || count < n/64) return 0;
    uint32_t rep[3]={initial[0],initial[1],initial[2]};
    size_t cheap=0;
    for(size_t i=0; i<count; ++i) {
        uint32_t v=mk_pk_z_offvalue(seq[i].distance,seq[i].ll,rep);
        if (v <= 3 && seq[i].ml <= 34) ++cheap;
        (void)mk_pk_z_distance(rep,v,seq[i].ll);
    }
    return cheap * 2 >= count;
}


static inline int mk_pk_zw_keep_block(const mk_pk_zw_index *h, size_t nq, size_t nl,
                                  const uint32_t initial[3], uint32_t kept[3],
                                  uint8_t *scratch, uint8_t *out, size_t max, size_t *best)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3978
    return 0;
#endif
    uint32_t next[3];
    size_t size=mk_pk_zw_sections(h,nq,nl,initial,next,scratch,*best ? *best-1 : max);
    if (!size) return 0;
    memcpy(out,scratch,size);
    memcpy(kept,next,sizeof next);
    *best=size;
    return 1;
}

static inline int mk_pk_zw_archive_choices(const mk_pk_zw_index *h, uint32_t start, uint32_t end,
                                          const uint32_t initial[3], size_t nq, size_t nl, int positive_seed,
                                          uint8_t *scratch, uint8_t *out, size_t cap, size_t *best,
                                          uint32_t kept[3])
{
    size_t span = end - start;
    int follow = mk_pk_zb_worth(h->seq,nq,span,initial);
    uint32_t cost;
    if (!mk_pk_zw_archive(h,start,end,initial,&nq,&nl,&cost)) return 0;
    (void)mk_pk_zw_keep_block(h,nq,nl,initial,kept,scratch,out,cap,best);
    if (positive_seed && !follow && nq >= span/16 && nq >= 64) {
        /* A different initial parse requires a literal between adjacent matches. If this makes
           a smaller wire block, refit the prices and permit adjacent matches in the final pass. */
        if (!mk_pk_zw_archive_model(h,start,end,initial,&nq,&nl,&cost,1)) return 0;
        if (mk_pk_zw_keep_block(h,nq,nl,initial,kept,scratch,out,cap,best)) {
            if (!mk_pk_zw_archive(h,start,end,initial,&nq,&nl,&cost)) return 0;
            (void)mk_pk_zw_keep_block(h,nq,nl,initial,kept,scratch,out,cap,best);
        }
    }
    if (follow) {
        if (!mk_pk_zb_parse(h,start,end,initial,&nq,&nl)) return 0;
        if (mk_pk_zw_keep_block(h,nq,nl,initial,kept,scratch,out,cap,best)) {
            if (!mk_pk_zw_archive(h,start,end,initial,&nq,&nl,&cost)) return 0;
            (void)mk_pk_zw_keep_block(h,nq,nl,initial,kept,scratch,out,cap,best);
        }
    }
    return 1;
}

static inline size_t mk_pk_z_write(const uint8_t *src, size_t n, uint8_t *dst, size_t cap, int archive)
{
    if (!src || !dst || (archive != 0 && archive != 1) || n > (16u << 20)) return 0;
    unsigned fbytes = n <= 255 ? 1 : n <= 65791 ? 2 : 4;
    size_t pos = 5 + fbytes;
    if (cap < pos + 7) return 0;
    mk_pk_put32(dst,UINT32_C(0xfd2fb528));
    dst[4] = (uint8_t)(0x24u | (fbytes == 1 ? 0u : fbytes == 2 ? 0x40u : 0x80u));
    uint32_t size_field = (uint32_t)n - (fbytes == 2 ? 256u : 0u);
#if defined(MK_MUTATE) && MK_MUTATE == 3974
    if (fbytes == 2) size_field = (uint32_t)n;
#endif
    for (unsigned i = 0; i < fbytes; ++i) dst[5 + i] = (uint8_t)(size_field >> (8u * i));
    mk_pk_zw_index index = {0};
    index.single_predecessor = !archive;
    uint8_t *alternative = NULL;
    uint32_t recent[3] = {1,4,8}, start = 0;
    do {
        uint32_t end = n - start > MK_PK_Z_BLOCK ? start + MK_PK_Z_BLOCK : (uint32_t)n;
        uint32_t input = end - start, payload = input, type = 0;
        if (cap - pos < 7) goto bad;
        size_t room = cap - pos - 7;
        uint8_t *out = dst + pos + 3;
        if (mk_pk_zw_uniform(src + start,input)) {
            if (!room) goto bad;
            type = 1; out[0] = src[start];
#if defined(MK_MUTATE) && MK_MUTATE == 3970
            out[0] ^= 1;
#endif
        } else if (input >= 8 && room >= 2) {
            if (!index.prev4) {
                if (!mk_pk_zw_index_init(&index,src,n,archive ? 19u : 17u)) goto bad;
                if (archive && !mk_pk_zo_longest(src,(uint32_t)n,&index.longest)) goto bad;
            }
            size_t nl;
            size_t nq = mk_pk_zw_lazy(&index,start,end,recent,&nl);
            uint32_t next[3];
            size_t max = input - 1 < room ? input - 1 : room;
            size_t best = mk_pk_zw_sections(&index,nq,nl,recent,next,out,max);
            if (archive) {
                if (!alternative) {
                    alternative = (uint8_t *)malloc(n < MK_PK_Z_BLOCK ? n : MK_PK_Z_BLOCK);
                    if (!alternative) goto bad;
                }
                if (n <= MK_PK_Z_BLOCK) {
                    /* A single block can compare both graphs under the exact same starting
                       history. Keep its earlier wire winner as a candidate. */
                    uint32_t *all = index.longest;
                    index.longest = NULL;
                    int ok = mk_pk_zw_archive_choices(&index,start,end,recent,nq,nl,0,
                                                      alternative,out,max,&best,next);
                    index.longest = all;
                    if (!ok) goto bad;
                    nq = mk_pk_zw_lazy(&index,start,end,recent,&nl);
                }
                if (!mk_pk_zw_archive_choices(&index,start,end,recent,nq,nl,1,
                                               alternative,out,max,&best,next)) goto bad;
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3971
            if (start) best=0;
#endif
            if (best) {
                payload=(uint32_t)best; type=2;
                memcpy(recent,next,sizeof recent);
            }
        }
        if (!type) {
            if (room < input) goto bad;
            if (input) memcpy(out,src + start,input);
        }
        uint32_t h = (payload << 3) | (type << 1) | (end == n);
        for (unsigned i = 0; i < 3; ++i) dst[pos + i] = (uint8_t)(h >> (8u * i));
        pos += 3 + (type == 1 ? 1 : payload);
        start = end;
    } while (start < n);
    mk_pk_put32(dst + pos,(uint32_t)mk_pk_xxh64(src,n));
#if defined(MK_MUTATE) && MK_MUTATE == 3973
    if (!n) dst[pos] ^= 1;
#endif
    free(alternative); mk_pk_zw_free(&index);
    return pos + 4;
bad:
    free(alternative); mk_pk_zw_free(&index);
    return 0;
}
#endif
