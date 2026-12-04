/* mathkit: Zstandard literal and sequence writers (RFC 8878 sections 3.1.1.3 and 4).
   Each table choice includes the cost of transmitting its description. */
#ifndef MK_PACK_ZENTROPY_H
#define MK_PACK_ZENTROPY_H
#include "mk_pack_zstd.h"

typedef struct { uint32_t ll, ml, distance; } mk_pk_z_triplet;

typedef struct {
    uint8_t *p;
    size_t cap, pos;
    uint64_t pending;
    unsigned bits;
    int failed;
} mk_pk_zw_bits;

static inline void mk_pk_zw_put(mk_pk_zw_bits *w, uint32_t value, unsigned bits)
{
    if (w->failed) return;
    w->pending |= (uint64_t)value << w->bits;
    w->bits += bits;
    if (w->bits >= 32) {
        if (w->cap - w->pos < 4) { w->failed = 1; return; }
        for (unsigned j = 0; j < 4; ++j) w->p[w->pos++] = (uint8_t)(w->pending >> (8 * j));
        w->pending >>= 32;
        w->bits -= 32;
    }
}

static inline size_t mk_pk_zw_finish(mk_pk_zw_bits *w, int marker)
{
    if (marker) mk_pk_zw_put(w, 1, 1);
    unsigned tail = (w->bits + 7) / 8;
    if (w->failed || tail > w->cap - w->pos) return 0;
    for (unsigned j = 0; j < tail; ++j) w->p[w->pos++] = (uint8_t)(w->pending >> (8 * j));
    return w->pos;
}

static inline size_t mk_pk_zw_dist(const int16_t *norm, unsigned ns, unsigned log, uint8_t *dst, size_t cap)
{
    mk_pk_zw_bits w = {dst, cap, 0, 0, 0, 0};
    #if defined(MK_MUTATE) && MK_MUTATE == 3961
    mk_pk_zw_put(&w, log - 4, 4);
#else
    mk_pk_zw_put(&w, log - 5, 4);
#endif
    unsigned rem = 1u << log;
    for (unsigned i = 0; i < ns && rem; ++i) {
        unsigned v = (unsigned)(norm[i] + 1), width = mk_pk_elog(rem + 1);
        unsigned short_codes = (2u << width) - 2u - rem;
        if (v < short_codes) {
            mk_pk_zw_put(&w, v, width);
        } else {
            mk_pk_zw_put(&w, v < (1u << width) ? v : v + short_codes, width + 1);
        }
        if (norm[i] != 0) {
            rem -= norm[i] < 0 ? 1u : (unsigned)norm[i];
        } else {
            unsigned repeat = 0;
            while (i + 1 < ns && !norm[i + 1]) { ++i; ++repeat; }
            while (repeat >= 3) { mk_pk_zw_put(&w, 3, 2); repeat -= 3; }
            mk_pk_zw_put(&w, repeat, 2);
        }
    }
    return rem ? 0 : mk_pk_zw_finish(&w, 0);
}

enum { MK_PK_Z_ALPHABET = 53 }; /* The longest alphabet holds match-length codes 0..52. */

typedef struct {
    unsigned log;
    uint16_t count[MK_PK_Z_ALPHABET], start[MK_PK_Z_ALPHABET], state[512];
    uint8_t bits[MK_PK_Z_ALPHABET];
} mk_pk_zw_model;

static inline int mk_pk_zw_model_make(mk_pk_zw_model *m, const int16_t *norm, unsigned ns, unsigned log)
{
    mk_pk_fse d;
    if (ns > MK_PK_Z_ALPHABET || !mk_pk_fse_build(&d, norm, ns, log)) return 0;
    m->log = log;
    unsigned begin = 0, put[MK_PK_Z_ALPHABET];
    memset(m->count, 0, sizeof(m->count));
    for (unsigned i = 0; i < ns; ++i) {
        unsigned freq = norm[i] < 0 ? 1u : (unsigned)norm[i];
        m->count[i] = (uint16_t)freq;
        m->start[i] = (uint16_t)begin;
        m->bits[i] = freq ? (uint8_t)(log - mk_pk_elog(freq)) : 0;
        put[i] = begin;
        begin += freq;
    }
    for (unsigned i = 0; i < (1u << log); ++i)
        m->state[put[d.cells[i].symbol]++] = (uint16_t)i;
    return 1;
}

/* For a symbol of frequency f, the decoding cells in state order correspond to
   j=f,...,2f-1. Their next-state intervals are [j*2^b-T,(j+1)*2^b-T).
   Dividing T+state by the wider interval first selects the unique inverse. */
static inline unsigned mk_pk_zw_transition(const mk_pk_zw_model *m, unsigned sym, unsigned *state, uint32_t *extra)
{
    unsigned b = m->bits[sym], f = m->count[sym], x = *state + (1u << m->log);
    unsigned j = x >> b;
    if (j < f) { --b; j = x >> b; }
    *state = m->state[m->start[sym] + j - f];
    *extra = x - (j << b);
    return b;
}

/* Round the empirical distribution to T counts, minimizing the absolute rounding
   residual of each correction, and keeping one table cell for every present symbol. */
static inline int mk_pk_zw_normalize(const unsigned *hist, unsigned ns, unsigned log, int16_t *norm)
{
    unsigned size = 1u << log, total = 0, present = 0;
    for (unsigned i = 0; i < ns; ++i) { total += hist[i]; present += hist[i] != 0; }
    if (present < 2 || present > size) return 0;
    unsigned sum = 0;
    for (unsigned i = 0; i < ns; ++i) {
        unsigned a = hist[i] * size / total;
        if (!a && hist[i]) a = 1;
        norm[i] = (int16_t)a; sum += a;
    }
    while (sum != size) {
        int add = sum < size ? 1 : -1;
        int64_t best = INT64_MIN;
        unsigned selected = ns;
        for (unsigned i = 0; i < ns; ++i) if (norm[i] > (add > 0 ? 0 : 1)) {
            int64_t residual = (int64_t)hist[i] * size - (int64_t)norm[i] * total;
            if (residual * add > best) { best = residual * add; selected = i; }
        }
        if (selected == ns) return 0;
        norm[selected] = (int16_t)(norm[selected] + add);
        if (add > 0) ++sum; else --sum;
    }
    for (unsigned i = 0; i < ns; ++i)
        if (norm[i] == 1 && hist[i] * size < total) norm[i] = -1;
    return 1;
}

/* Reverse two interleaved FSE weight streams. The last two symbols reside in the
   last states; no bits are supplied for the transition that terminates decoding. */
static inline size_t mk_pk_zw_weights(const uint8_t *weights, unsigned n, uint8_t *dst, size_t cap)
{
    unsigned hist[12] = {0}, ns = 0, present = 0;
    for (unsigned i = 0; i < n; ++i) {
        unsigned s = weights[i];
        present += hist[s]++ == 0;
        if (s + 1 > ns) ns = s + 1;
    }
    if (n < 2 || !cap) return 0;
    /* An FSE description needs two symbols even when all explicit weights coincide. */
    if (present == 1) {
        unsigned extra = weights[0] == 0 ? 1 : 0;
        hist[extra] = 1;
        if (ns <= extra) ns = extra + 1;
    }
    size_t best = SIZE_MAX;
    for (unsigned log = 5; log <= 6; ++log) {
        uint8_t buffer[128];
        int16_t norm[12];
        mk_pk_zw_model m;
        if (!mk_pk_zw_normalize(hist, ns, log, norm) || !mk_pk_zw_model_make(&m, norm, ns, log)) continue;
        size_t h = mk_pk_zw_dist(norm, ns, log, buffer + 1, 127);
        if (!h) continue;
        mk_pk_zw_bits w = {buffer + 1 + h, 127 - h, 0, 0, 0, 0};
        unsigned state[2];
        for (unsigned i = n - 2; i < n; ++i) state[i % 2] = m.state[m.start[weights[i]]];
        for (unsigned k = n - 2; k-- > 0;) {
            uint32_t extra;
            unsigned bits = mk_pk_zw_transition(&m, weights[k], &state[k % 2], &extra);
            mk_pk_zw_put(&w, extra, bits);
        }
        mk_pk_zw_put(&w, state[1], log);
        mk_pk_zw_put(&w, state[0], log);
        size_t z = mk_pk_zw_finish(&w, 1);
        if (!z || h + z > 127 || 1 + h + z >= best || 1 + h + z > cap) continue;
        buffer[0] = (uint8_t)(h + z);
        best = 1 + h + z;
        memcpy(dst, buffer, best);
    }
    return best == SIZE_MAX ? 0 : best;
}

typedef struct { uint16_t code; uint8_t length; } mk_pk_zw_hcode;

/* Huffman's two lightest remaining nodes become siblings. New parents are
   nondecreasing in weight, so the sorted leaves and parents form two queues. */
static inline unsigned mk_pk_zw_leaf(const unsigned *mass, unsigned leaves, unsigned end,
                                     unsigned *leaf, unsigned *parent)
{
    if (*leaf < leaves && (*parent == end || mass[*leaf] <= mass[*parent])) return (*leaf)++;
    return (*parent)++;
}

static inline size_t mk_pk_zw_hcodes(const unsigned hist[256], mk_pk_zw_hcode codes[256], uint8_t desc[129])
{
    unsigned alphabet[256], n = 0, last = 0;
    for (unsigned i = 0; i < 256; ++i) if (hist[i]) {
        unsigned j = n++;
        while (j && hist[alphabet[j - 1]] > hist[i]) { alphabet[j] = alphabet[j - 1]; --j; }
        alphabet[j] = i;
        last = i;
    }
    if (n < 2) return 0;
    unsigned mass[511], parent[511], depth[511], sizes[12] = {0};
    for (unsigned i = 0; i < n; ++i) mass[i] = hist[alphabet[i]];
    unsigned leaf = 0, branch = n;
    for (unsigned next = n; next < 2 * n - 1; ++next) {
        unsigned a = mk_pk_zw_leaf(mass, n, next, &leaf, &branch);
        unsigned b = mk_pk_zw_leaf(mass, n, next, &leaf, &branch);
        parent[a] = parent[b] = next;
        mass[next] = mass[a] + mass[b];
    }
    depth[2 * n - 2] = 0;
    unsigned slots = 0;
    for (unsigned i = 2 * n - 2; i-- > 0;) {
        depth[i] = depth[parent[i]] + 1;
        if (i < n) {
            unsigned len = depth[i] < 11 ? depth[i] : 11;
            ++sizes[len];
            slots += 1u << (11 - len);
        }
    }
    /* After clipping lengths to 11, splitting a shorter leaf preserves Kraft
       mass. Removing one depth-11 leaf then repays one excess unit at the same leaf count. */
    while (slots > 2048) {
        unsigned len = 10;
        while (!sizes[len]) --len;
        --sizes[len]; sizes[len + 1] += 2; --sizes[11]; --slots;
    }
    memset(codes, 0, sizeof(*codes) * 256);
    unsigned position = 0, longest = 0;
    for (unsigned len = 11; len; --len) {
        if (sizes[len] && !longest) longest = len;
        for (unsigned j = 0; j < sizes[len]; ++j) codes[alphabet[position++]].length = (uint8_t)len;
    }
    uint8_t weights[256];
    unsigned first[12] = {0}, index = 0;
    for (unsigned len = longest; len; --len) {
        first[len] = index;
        index = (index + sizes[len]) / 2;
    }
    for (unsigned i = 0; i <= last; ++i) {
        unsigned len = codes[i].length;
        weights[i] = len ? (uint8_t)(longest + 1 - len) : 0;
        if (len) codes[i].code = (uint16_t)first[len]++;
    }
    size_t z = mk_pk_zw_weights(weights, last, desc, 129);
    size_t direct = 1 + (last + 1) / 2;
    if (last <= 128 && (!z || direct < z)) {
        desc[0] = (uint8_t)(127 + last);
        for (unsigned i = 0; i < last; i += 2)
            desc[1 + i / 2] = (uint8_t)((weights[i] << 4) | (i + 1 < last ? weights[i + 1] : 0));
        return direct;
    }
    return z;
}

static inline void mk_pk_zw_le(uint8_t *dst, uint64_t v, unsigned n)
{
    for (unsigned i = 0; i < n; ++i) dst[i] = (uint8_t)(v >> (8 * i));
}

/* Choose the smallest complete literal section, with stable ties in favor of raw literals. */
static inline int mk_pk_z_write_literals(const uint8_t *literal, size_t n, uint8_t *dst,
                                          size_t cap, size_t *wrote)
{
    if (n > MK_PK_Z_BLOCK) return 0;
    unsigned rawhead = n < 32 ? 1 : n < 4096 ? 2 : 3;
    unsigned hist[256] = {0};
    for (size_t i = 0; i < n; ++i) ++hist[literal[i]];
    int rle = n > 1 && hist[literal[0]] == n;
#if defined(MK_MUTATE) && MK_MUTATE == 3962
    rle = 0;
#endif
    size_t rawsize = rawhead + (rle ? 1 : n);
    if (n > 1 && !rle) {
        mk_pk_zw_hcode codes[256];
        uint8_t desc[129];
        size_t tree = mk_pk_zw_hcodes(hist, codes, desc);
        if (tree) {
            unsigned streams = n <= 1023 ? 1 : 4;
            size_t part = (n + streams - 1) / streams, sizes[4], bits[4] = {0};
            size_t payload = tree + (streams == 4 ? 6 : 0);
            for (unsigned s = 0; s < streams; ++s) {
                size_t end = s + 1 == streams ? n : (s + 1) * part;
                for (size_t i = s * part; i < end; ++i) bits[s] += codes[literal[i]].length;
                sizes[s] = (bits[s] + 8) / 8;
                payload += sizes[s];
            }
            unsigned width = n < 1024 && payload < 1024 ? 10 : n < 16384 && payload < 16384 ? 14 : 18;
            unsigned header = (4 + 2 * width + 7) / 8;
            if ((streams == 4 || width == 10) && header + payload < rawsize) {
                if (header + payload > cap) return 0;
                unsigned fmt = streams == 1 ? 0 : width == 10 ? 1 : width == 14 ? 2 : 3;
                uint64_t h = 2u + 4u * fmt + ((uint64_t)n << 4) + ((uint64_t)payload << (width + 4));
                mk_pk_zw_le(dst, h, header);
                memcpy(dst + header, desc, tree);
                size_t pos = header + tree;
                if (streams == 4) {
                    for (unsigned s = 0; s < 3; ++s) mk_pk_zw_le(dst + pos + 2 * s, sizes[s], 2);
                    pos += 6;
                }
                for (unsigned s = 0; s < streams; ++s) {
                    size_t end = s + 1 == streams ? n : (s + 1) * part;
                    mk_pk_zw_bits w = {dst + pos, sizes[s], 0, 0, 0, 0};
                    for (size_t i = end; i-- > s * part;) {
                        mk_pk_zw_hcode c = codes[literal[i]];
#if defined(MK_MUTATE) && MK_MUTATE == 3960
                        c.code ^= 1u;
#endif
                        mk_pk_zw_put(&w, c.code, c.length);
                    }
                    if (mk_pk_zw_finish(&w, 1) != sizes[s]) return 0;
                    pos += sizes[s];
                }
                *wrote = pos;
                return 1;
            }
        }
    }
    if (rawsize > cap) return 0;
    unsigned fmt = rawhead == 1 ? 0 : rawhead == 2 ? 4 : 12;
    mk_pk_zw_le(dst, ((uint64_t)n << (rawhead == 1 ? 3 : 4)) + fmt + (unsigned)rle, rawhead);
    if (n) memcpy(dst + rawhead, literal, rle ? 1 : n);
    *wrote = rawsize;
    return 1;
}

static inline uint32_t mk_pk_z_offvalue(uint32_t distance, uint32_t ll, const uint32_t recent[3])
{
    #if defined(MK_MUTATE) && MK_MUTATE == 3963
    if (!ll) return distance + 3;
#endif
    for (unsigned value = 1; value <= 3; ++value) {
        unsigned i = value - 1 + (ll == 0);
        uint32_t d = i < 3 ? recent[i] : recent[0] - 1u;
        if (d == distance) return value;
    }
    return distance + 3;
}

typedef struct { uint32_t offset; uint8_t sym[3]; } mk_pk_zw_codes;

typedef struct {
    mk_pk_zw_model model;
    unsigned mode;
    uint8_t description[96];
    size_t bytes, cost;
} mk_pk_zw_choice;

static inline unsigned mk_pk_zw_length_symbol(uint32_t v, const uint32_t *base, unsigned n)
{
    unsigned lo = 0, hi = n;
    while (lo + 1 < hi) {
        unsigned mid = lo + (hi - lo) / 2;
        if (base[mid] <= v) lo = mid; else hi = mid;
    }
    return lo;
}

/* A table's real wire cost includes its header, initial state, and every transition.
   Extra length and distance bits are independent of the table and cancel in comparisons. */
static inline void mk_pk_zw_compare(mk_pk_zw_choice *best, const mk_pk_zw_choice *trial,
                                     const mk_pk_zw_codes *codes, size_t n, unsigned alphabet)
{
    const mk_pk_zw_model *m = &trial->model;
    unsigned symbol = codes[n - 1].sym[alphabet];
    if (!m->count[symbol]) return;
    unsigned state = m->state[m->start[symbol]];
    size_t bits = trial->bytes * 8 + m->log;
    for (size_t i = n - 1; i-- > 0;) {
        symbol = codes[i].sym[alphabet];
        if (!m->count[symbol]) return;
        uint32_t extra;
        bits += mk_pk_zw_transition(m, symbol, &state, &extra);
    }
    if (bits < best->cost) { *best = *trial; best->cost = bits; }
}

static inline int mk_pk_zw_select(mk_pk_zw_choice *best, const unsigned hist[MK_PK_Z_ALPHABET],
                                  const mk_pk_zw_codes *codes, size_t n, unsigned k)
{
    const int16_t *predef = k == MK_PK_Z_LL ? mk_pk_z_ll_dist :
                            k == MK_PK_Z_ML ? mk_pk_z_ml_dist : mk_pk_z_of_dist;
    unsigned predefined_n = k == MK_PK_Z_LL ? 36 : k == MK_PK_Z_ML ? 53 : 29;
    unsigned predefined_log = k == MK_PK_Z_OF ? 5 : 6;
    unsigned ns = MK_PK_Z_ALPHABET, present = 0;
    while (ns && !hist[ns - 1]) --ns;
    for (unsigned i = 0; i < ns; ++i) present += hist[i] != 0;
    mk_pk_zw_choice trial = {0};
    best->cost = SIZE_MAX;
    if (ns <= predefined_n && mk_pk_zw_model_make(&trial.model, predef, predefined_n, predefined_log))
        mk_pk_zw_compare(best, &trial, codes, n, k);
    if (present == 1) {
        unsigned sym = ns - 1;
        trial.mode = 1;
        trial.description[0] = (uint8_t)sym;
        trial.bytes = 1;
        trial.model.log = 0;
        trial.model.start[sym] = 0; trial.model.bits[sym] = 0;
        trial.model.count[sym] = 1; trial.model.state[0] = 0;
        mk_pk_zw_compare(best, &trial, codes, n, k);
    } else {
        int16_t norm[MK_PK_Z_ALPHABET];
        trial.mode = 2;
        for (unsigned log = 5; log <= (k == MK_PK_Z_OF ? 8u : 9u); ++log) {
            if (!mk_pk_zw_normalize(hist, ns, log, norm) || !mk_pk_zw_model_make(&trial.model, norm, ns, log))
                continue;
            trial.bytes = mk_pk_zw_dist(norm, ns, log, trial.description, sizeof(trial.description));
            #if defined(MK_MUTATE) && MK_MUTATE == 3964
            if (best->cost != SIZE_MAX) continue;
#endif
            if (trial.bytes) mk_pk_zw_compare(best, &trial, codes, n, k);
        }
    }
    return best->cost != SIZE_MAX;
}

static inline void mk_pk_zw_advance(const mk_pk_zw_model *m, unsigned symbol, unsigned *state, mk_pk_zw_bits *w)
{
    uint32_t v;
    unsigned bits = mk_pk_zw_transition(m, symbol, state, &v);
    mk_pk_zw_put(w, v, bits);
}

/* Assemble all three alphabets in reverse sequence order. The forward decoder
   observes length, offset and match states, then offset, match and literal extras. */
static inline int mk_pk_z_write_seq(const mk_pk_z_triplet *q, size_t nq, uint32_t recent[3],
                                    uint8_t *dst, size_t cap, size_t *wrote)
{
    if (!cap || nq > MK_PK_Z_BLOCK / 3) return 0;
    if (!nq) { dst[0] = 0; *wrote = 1; return 1; }
    mk_pk_zw_codes *codes = (mk_pk_zw_codes *)malloc(nq * sizeof(*codes));
    if (!codes) return 0;
    unsigned hist[3][MK_PK_Z_ALPHABET] = {{0}};
    uint32_t history[3];
    memcpy(history, recent, sizeof(history));
    size_t extra_bits = 0;
    for (size_t i = 0; i < nq; ++i) {
        uint32_t ll = q[i].ll, ml = q[i].ml, distance = q[i].distance;
        if (ll >= MK_PK_Z_BLOCK || ml < 3 || ml > MK_PK_Z_BLOCK || !distance || distance > UINT32_MAX - 3)
            { free(codes); return 0; }
        uint32_t v = mk_pk_z_offvalue(distance, ll, history);
        (void)mk_pk_z_distance(history, v, ll);
        unsigned lc = ll < 16 ? ll : mk_pk_zw_length_symbol(ll, mk_pk_z_ll_base, 36);
        unsigned mc = ml <= 34 ? ml - 3 : mk_pk_zw_length_symbol(ml, mk_pk_z_ml_base, 53);
        unsigned oc = mk_pk_elog(v);
        codes[i] = (mk_pk_zw_codes){v, {(uint8_t)lc, (uint8_t)oc, (uint8_t)mc}};
        ++hist[MK_PK_Z_LL][lc]; ++hist[MK_PK_Z_OF][oc]; ++hist[MK_PK_Z_ML][mc];
        extra_bits += mk_pk_z_ll_bits[lc] + mk_pk_z_ml_bits[mc] + oc;
    }
    mk_pk_zw_choice tables[3];
    size_t countbytes = nq < 128 ? 1 : nq < 32512 ? 2 : 3;
    size_t bits = extra_bits + 1; /* end marker */
    for (unsigned k = 0; k < 3; ++k) {
        if (!mk_pk_zw_select(&tables[k], hist[k], codes, nq, k)) { free(codes); return 0; }
        bits += tables[k].cost;
    }
    if (countbytes + 1 + (bits + 7) / 8 > cap) { free(codes); return 0; }
    if (countbytes == 1) dst[0] = (uint8_t)nq;
    else if (countbytes == 2) { dst[0] = (uint8_t)(128 + (nq >> 8)); dst[1] = (uint8_t)nq; }
    else { dst[0] = 255; mk_pk_zw_le(dst + 1, nq - 32512, 2); }
    dst[countbytes] = (uint8_t)((tables[0].mode << 6) | (tables[1].mode << 4) | (tables[2].mode << 2));
    size_t pos = countbytes + 1;
    unsigned state[3];
    for (unsigned k = 0; k < 3; ++k) {
        memcpy(dst + pos, tables[k].description, tables[k].bytes);
        pos += tables[k].bytes;
        const mk_pk_zw_model *m = &tables[k].model;
        state[k] = m->state[m->start[codes[nq - 1].sym[k]]];
    }
    mk_pk_zw_bits w = {dst + pos, cap - pos, 0, 0, 0, 0};
    for (size_t i = nq; i-- > 0;) {
        unsigned lc = codes[i].sym[MK_PK_Z_LL], oc = codes[i].sym[MK_PK_Z_OF], mc = codes[i].sym[MK_PK_Z_ML];
        if (i + 1 != nq) {
            mk_pk_zw_advance(&tables[MK_PK_Z_OF].model, oc, &state[MK_PK_Z_OF], &w);
            mk_pk_zw_advance(&tables[MK_PK_Z_ML].model, mc, &state[MK_PK_Z_ML], &w);
            mk_pk_zw_advance(&tables[MK_PK_Z_LL].model, lc, &state[MK_PK_Z_LL], &w);
        }
        mk_pk_zw_put(&w, q[i].ll - mk_pk_z_ll_base[lc], mk_pk_z_ll_bits[lc]);
        uint32_t match_extra = q[i].ml - mk_pk_z_ml_base[mc];
#if defined(MK_MUTATE) && MK_MUTATE == 3965
        if (mk_pk_z_ml_bits[mc]) match_extra ^= 1u;
#endif
        mk_pk_zw_put(&w, match_extra, mk_pk_z_ml_bits[mc]);
        mk_pk_zw_put(&w, codes[i].offset - (UINT32_C(1) << oc), oc);
    }
    mk_pk_zw_put(&w, state[MK_PK_Z_ML], tables[MK_PK_Z_ML].model.log);
    mk_pk_zw_put(&w, state[MK_PK_Z_OF], tables[MK_PK_Z_OF].model.log);
    mk_pk_zw_put(&w, state[MK_PK_Z_LL], tables[MK_PK_Z_LL].model.log);
    size_t stream = mk_pk_zw_finish(&w, 1);
    free(codes);
    if (!stream || pos + stream != countbytes + 1 + (bits + 7) / 8) return 0;
    *wrote = pos + stream;
    memcpy(recent, history, sizeof(history));
    return 1;
}
#endif
