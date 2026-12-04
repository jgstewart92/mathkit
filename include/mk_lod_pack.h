/* Memory-mappable LOD packs. All writer calls and pack_open return NULL on
   success or a static diagnostic. LOD_FORMAT.md specifies both revisions. */
#ifndef MK_LOD_PACK_H
#define MK_LOD_PACK_H
#include "mk_lod_mesh.h"
#include "mk_lod_precision.h"
#include "mk_lod_sha256.h"
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct {
    uint64_t id, levels_off, nlevel;
    double lo[3], hi[3];
} mk_lod_disk_part;

typedef struct {
    uint64_t clusters_off, vertices_off, indices_off;
    uint32_t nc, nv, nt, reserved;
    double forward, reverse, bound, forward_bound, reverse_bound;
} mk_lod_disk_level;

typedef struct {
    char magic[8];
    uint64_t size, parts_off, npart;
    unsigned char sha256[32];
} mk_lod_footer;

enum { MK_LOD_CLUSTERED, MK_LOD_EXACT32, MK_LOD_QUANTIZED, MK_LOD_EXACT64 };

_Static_assert(CHAR_BIT == 8 && sizeof(size_t) == 8 && sizeof(double) == 8 && FLT_RADIX == 2 &&
              DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024, "LOD pack needs 64-bit size_t and IEEE binary64");
_Static_assert(sizeof(mk_lod_disk_part) == 72 && sizeof(mk_lod_disk_level) == 80 && sizeof(mk_lod_footer) == 64 &&
              sizeof(mk_lod_cluster) == 80 && sizeof(mk_lod_vertex) == 10, "LOD pack wire layout");
_Static_assert(_Alignof(mk_lod_disk_part) <= 8 && _Alignof(mk_lod_disk_level) <= 8 && _Alignof(mk_lod_footer) <= 8 &&
              _Alignof(mk_lod_cluster) <= 8 && _Alignof(mk_lod_vertex) <= 2, "LOD pack wire alignment");
_Static_assert(sizeof(float) == 4 && FLT_MANT_DIG == 24 && FLT_MAX_EXP == 128 &&
               sizeof(mk_lod_precision) == 24 && offsetof(mk_lod_precision,tolerance) == 8 &&
               _Alignof(mk_lod_precision) <= 8, "LOD indexed wire layout");

typedef struct {
    const unsigned char *data;
    const mk_lod_disk_part *parts;
    uint64_t npart;
    unsigned version;
} mk_lod_pack;

typedef struct {
    const mk_lod_disk_level *level;
    const mk_lod_cluster *clusters;
    const mk_lod_vertex *vertices;
    const uint16_t *indices;
    const mk_lod_precision *precision;
    const void *positions;
    const uint32_t *indices32;
    const mk_lod_disk_part *part;
} mk_lod_level_view;

typedef struct {
    FILE *file;
    uint64_t bytes;
    mk_lod_sha256_ hash;
    mk_lod_disk_part *parts;
    mk_lod_disk_level *levels;
    size_t npart, part_capacity, nlevel, level_capacity;
    const char *error;
    int indexed;
} mk_lod_writer;

static inline int mk_lod_wire_host_(void)
{
    uint64_t bits;
    double one = 1;
    memcpy(&bits,&one,sizeof bits);
    return *(const unsigned char *)&bits == 0 && bits == UINT64_C(0x3ff0000000000000) &&
           *((const unsigned char *)&bits+7) == 0x3f;
}

static inline int mk_lod_box_valid_(const double *lo, const double *hi)
{
    if (!lo || !hi) return 0;
    for (int k=0; k<3; ++k)
        if (!isfinite(lo[k]) || !isfinite(hi[k]) || lo[k] > hi[k] || !isfinite(hi[k]-lo[k])) return 0;
    return 1;
}

static inline size_t mk_lod_indexed_stride_(uint32_t mode, const mk_lod_precision *p)
{
    if (mode == MK_LOD_QUANTIZED) return mk_lod_precision_stride_(p->bits);
    return mode == MK_LOD_EXACT64 ? 3*sizeof(double) : 3*sizeof(float);
}

/* Read one original-order vertex or one clustered copy in model units. */
static inline int mk_lod_packed_position(mk_lod_level_view v, uint32_t i, double xyz[3])
{
    if (!xyz || !v.level || i >= v.level->nv || !v.part) return -1;
    if (v.level->reserved == MK_LOD_CLUSTERED) {
        mk_lod_mesh box;
        memcpy(box.lo,v.part->lo,sizeof box.lo);
        memcpy(box.hi,v.part->hi,sizeof box.hi);
        mk_lod_position(&box,v.vertices+i,xyz);
    } else if (v.level->reserved == MK_LOD_QUANTIZED) {
        const unsigned char *b = v.positions;
        mk_lod_precision_decode_(v.precision,v.part->lo,v.part->hi,
                                 b+(size_t)i*mk_lod_precision_stride_(v.precision->bits),xyz);
    } else if (v.level->reserved == MK_LOD_EXACT64) {
        memcpy(xyz,(const double *)v.positions+3*(size_t)i,3*sizeof *xyz);
#if defined(MK_MUTATE) && MK_MUTATE == 3916
        for (int k=0; k<3; ++k) xyz[k] = (double)(float)xyz[k];
#endif
    } else {
        const float *p = (const float *)v.positions+3*(size_t)i;
        for (int k=0; k<3; ++k) xyz[k] = (double)p[k];
#if defined(MK_MUTATE) && MK_MUTATE == 3915
        for (int k=0; k<3; ++k) if (xyz[k] == 0) xyz[k] = 0;
#endif
    }
    return 0;
}

/* Return indices into this view's vertex array for all three encodings and
   for clustered levels, where a local index first needs its cluster base. */
static inline int mk_lod_packed_triangle(mk_lod_level_view v, uint32_t i, uint32_t tri[3])
{
    if (!tri || !v.level || i >= v.level->nt) return -1;
    if (v.level->reserved != MK_LOD_CLUSTERED) {
        memcpy(tri,v.indices32+3*(size_t)i,3*sizeof *tri);
#if defined(MK_MUTATE) && MK_MUTATE == 3917
        for (int k=0; k<3; ++k) tri[k] = (uint16_t)tri[k];
#endif
    } else {
        uint32_t lo=0, hi=v.level->nc;
        while (hi-lo > 1) {
            uint32_t m = lo+(hi-lo)/2;
            if (v.clusters[m].first_triangle <= i) lo=m;
            else hi=m;
        }
        for (int k=0; k<3; ++k)
            tri[k] = v.clusters[lo].first_vertex+v.indices[3*(size_t)i+k];
    }
    return 0;
}

static inline const char *mk_lod_indexed_format_(const mk_lod_disk_level *l, const mk_lod_precision *p)
{
    if (!p || l->nc || !l->nv || !l->nt)
        return "invalid indexed LOD level";
    for (size_t k=0; k<sizeof p->reserved; ++k)
        if (p->reserved[k]) return "invalid LOD precision padding";
    if (l->reserved == MK_LOD_QUANTIZED) {
        for (int k=0; k<3; ++k)
            if (p->bits[k] < 16 || p->bits[k] > 32) return "invalid LOD precision width";
        if (!isfinite(p->tolerance) || p->tolerance <= 0 ||
            !isfinite(p->measured) || p->measured < 0) return "invalid LOD precision error";
#if !(defined(MK_MUTATE) && MK_MUTATE == 3923)
        if (p->measured > p->tolerance) return "LOD measured error exceeds tolerance";
#endif
    } else {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3921)
        if (l->reserved != MK_LOD_EXACT32 && l->reserved != MK_LOD_EXACT64)
            return "unknown indexed LOD mode";
#endif
        if (p->bits[0] || p->bits[1] || p->bits[2] || p->tolerance != 0 || p->measured != 0)
            return "invalid exact LOD precision";
    }
    if (l->forward != 0 || l->reverse != 0 || l->forward_bound != p->measured ||
        l->reverse_bound != p->measured || l->bound != p->measured)
        return "invalid indexed LOD surface bound";
    return NULL;
}

static inline int mk_lod_indices32_valid_(const uint32_t *tri, uint32_t nt, uint32_t nv)
{
    for (size_t i=0; i<3*(size_t)nt; ++i)
#if defined(MK_MUTATE) && MK_MUTATE == 3920
        if (tri[i] > nv) return 0;
#else
        if (tri[i] >= nv) return 0;
#endif
    return 1;
}

static inline int mk_lod_in_box_(const double xyz[3], const mk_lod_disk_part *part)
{
    for (int k=0; k<3; ++k)
        if (!(part->lo[k] <= xyz[k] && xyz[k] <= part->hi[k])) return 0;
    return 1;
}

static inline const char *mk_lod_indexed_contents_(mk_lod_level_view v)
{
    if (!v.positions || !v.indices32 || !v.part) return "missing indexed LOD payload";
    if (!mk_lod_indices32_valid_(v.indices32,v.level->nt,v.level->nv))
        return "LOD index outside its part";
    const uint8_t *bits = v.precision->bits;
    size_t stride = mk_lod_indexed_stride_(v.level->reserved,v.precision);
    unsigned used = (unsigned)(bits[0]+bits[1]+bits[2])%8;
    for (uint32_t i=0; i<v.level->nv; ++i) {
        if (used) {
            const unsigned char *p = v.positions;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3922)
            if (p[((size_t)i+1)*stride-1] >> used) return "invalid LOD vertex padding";
#else
            (void)p; (void)stride;
#endif
        }
        double xyz[3];
        mk_lod_packed_position(v,i,xyz);
#if defined(MK_MUTATE) && MK_MUTATE == 3924
        if (v.level->reserved == MK_LOD_EXACT32 && !isfinite(xyz[0]+xyz[1]+xyz[2])) continue;
#endif
        if (!mk_lod_in_box_(xyz,v.part)) return "LOD coordinate outside its part";
    }
    return NULL;
}

static inline const char *mk_lod_check_view_(mk_lod_level_view v)
{
    const mk_lod_disk_level *l = v.level;
    if (!l || !v.clusters || !v.vertices || !v.indices || !l->nc || !l->nv || !l->nt || l->reserved)
        return "invalid LOD level";
    if (!isfinite(l->forward) || !isfinite(l->reverse) || !isfinite(l->bound) ||
        !isfinite(l->forward_bound) || !isfinite(l->reverse_bound) || l->forward < 0 || l->reverse < 0 ||
        l->forward_bound < l->forward || l->reverse_bound < l->reverse || l->bound < fmax(l->forward_bound,l->reverse_bound))
        return "LOD error bound below sampled distance or invalid";
    uint32_t nt = 0, nv = 0;
    for (uint32_t i=0; i<l->nc; ++i) {
        const mk_lod_cluster *c = v.clusters+i;
        if (c->first_triangle != nt || c->first_vertex != nv || !c->nt || c->nt > 128 ||
            !c->nv || c->nv > 3*c->nt || c->nt > l->nt-nt || c->nv > l->nv-nv)
            return "invalid LOD cluster ranges";
        if (!isfinite(c->radius) || c->radius < 0 || !isfinite(c->min_dot) ||
            c->min_dot < -1 || c->min_dot > 1) return "invalid LOD sphere or cone";
        for (int k=0; k<3; ++k)
            if (!isfinite(c->center[k]) || !isfinite(c->axis[k])) return "nonfinite LOD sphere or cone";
        const uint16_t *indices = v.indices + 3*(size_t)nt;
        for (uint32_t j=0; j<3*c->nt; ++j)
            if (indices[j] >= c->nv) return "LOD index outside its cluster";
        nt += c->nt;
        nv += c->nv;
    }
    if (nt != l->nt || nv != l->nv) return "LOD clusters do not cover level";
    return NULL;
}

/* Start on an empty binary output stream at offset zero. The caller owns FILE
   and publishes the file only after finish and fclose have both succeeded. */
static inline const char *mk_lod_writer_begin(mk_lod_writer *w, FILE *f)
{
    if (!w) return "missing LOD writer";
    *w = (mk_lod_writer){.file=f,.hash=mk_lod_sha_init_()};
    if (!f) w->error = "missing LOD stream";
    else if (!mk_lod_wire_host_()) w->error = "LOD pack requires little endian";
    return w->error;
}

static inline void mk_lod_writer_free(mk_lod_writer *w)
{
    if (!w) return;
    free(w->parts);
    free(w->levels);
    *w = (mk_lod_writer){0};
}

static inline const char *mk_lod_stream_(mk_lod_writer *w)
{
    if (!w) return "missing LOD writer";
    if (w->error) return w->error;
    return w->file ? NULL : "LOD stream is closed";
}

static inline void mk_lod_write_(mk_lod_writer *w, const void *p, size_t n)
{
    if (w->error || !n) return;
    if (n > UINT64_MAX/8 - w->bytes) {
        w->error = "LOD pack exceeds SHA-256 length limit";
        return;
    }
    if (fwrite(p,1,n,w->file) != n) {
        w->error = "LOD pack write failed";
        return;
    }
    mk_lod_sha_update_(&w->hash,p,n);
    w->bytes += n;
}

static inline void *mk_lod_grow_table_(void *p, size_t *cap, size_t stride)
{
    if (*cap > SIZE_MAX / stride / 2) return NULL;
    size_t n = *cap ? 2 * *cap : 8;
    void *q = realloc(p,n*stride);
    if (q) *cap = n;
    return q;
}

static inline void mk_lod_close_part_(mk_lod_writer *w)
{
    if (!w->npart) return;
    if (!w->nlevel) {
        w->error = "LOD part has no levels";
        return;
    }
    mk_lod_disk_part *part = w->parts+w->npart-1;
    part->levels_off = w->bytes;
    part->nlevel = w->nlevel;
    mk_lod_write_(w,w->levels,w->nlevel*sizeof *w->levels);
    w->nlevel = 0;
}

static inline const char *mk_lod_writer_part(mk_lod_writer *w, uint64_t id, const double lo[3], const double hi[3])
{
    const char *e = mk_lod_stream_(w);
    if (e) return e;
    if (!mk_lod_box_valid_(lo,hi)) return w->error = "invalid LOD part box";
    for (size_t i=0; i<w->npart; ++i)
        if (w->parts[i].id == id) return w->error = "duplicate LOD part id";
    mk_lod_close_part_(w);
    if (w->error) return w->error;
    if (w->npart == w->part_capacity) {
        void *p = mk_lod_grow_table_(w->parts,&w->part_capacity,sizeof *w->parts);
        if (!p) return w->error = "cannot allocate LOD part table";
        w->parts = p;
    }
    mk_lod_disk_part *p = w->parts+w->npart++;
    *p = (mk_lod_disk_part){.id=id};
    memcpy(p->lo,lo,sizeof p->lo);
    memcpy(p->hi,hi,sizeof p->hi);
    return NULL;
}

/* A first pass has already measured every encoded vertex. Encode the same
   immutable input a second time so transient memory stays independent of nv. */
static inline void mk_lod_write_codes_(mk_lod_writer *w, mk_lod_level_view v, const double *xyz)
{
    unsigned char buffer[4096];
    size_t stride = mk_lod_precision_stride_(v.precision->bits);
    size_t n = 0;
    for (uint32_t i=0; i<v.level->nv && !w->error; ++i) {
        if (mk_lod_precision_encode_(v.precision,v.part->lo,v.part->hi,xyz+3*(size_t)i,buffer+n)) {
            w->error = "LOD input changed during write";
            return;
        }
        n += stride;
        if (sizeof buffer-n < stride) {
            mk_lod_write_(w,buffer,n);
            n = 0;
        }
    }
    mk_lod_write_(w,buffer,n);
}

static inline const char *mk_lod_append_level_(mk_lod_writer *w, mk_lod_level_view view, const double *xyz)
{
    if (w->nlevel && view.level->nt >= w->levels[w->nlevel-1].nt)
        return w->error = "LOD triangle counts must decrease";
    if (w->nlevel == w->level_capacity) {
        void *p = mk_lod_grow_table_(w->levels,&w->level_capacity,sizeof *w->levels);
        if (!p) {
            if (view.level->reserved) return "cannot allocate LOD level table";
            return w->error = "cannot allocate LOD level table";
        }
        w->levels = p;
    }
    mk_lod_disk_level *l = w->levels+w->nlevel++;
    *l = *view.level;
    const unsigned char zero[8] = {0};
    l->clusters_off = w->bytes;
    if (l->reserved == MK_LOD_CLUSTERED) {
        mk_lod_write_(w,view.clusters,(size_t)l->nc*sizeof *view.clusters);
        l->vertices_off = w->bytes;
        mk_lod_write_(w,view.vertices,(size_t)l->nv*sizeof *view.vertices);
        l->indices_off = w->bytes;
        mk_lod_write_(w,view.indices,3*(size_t)l->nt*sizeof *view.indices);
    } else {
        w->indexed = 1;
        mk_lod_write_(w,view.precision,sizeof *view.precision);
        l->vertices_off = w->bytes;
        if (xyz) mk_lod_write_codes_(w,view,xyz);
        else mk_lod_write_(w,view.positions,(size_t)l->nv*mk_lod_indexed_stride_(l->reserved,view.precision));
        mk_lod_write_(w,zero,(-w->bytes)%4);
        l->indices_off = w->bytes;
        mk_lod_write_(w,view.indices32,3*(size_t)l->nt*sizeof *view.indices32);
    }
    mk_lod_write_(w,zero,(-w->bytes)%8);
    return w->error;
}

static inline const char *mk_lod_indexed_order_(const mk_lod_writer *w)
{
    if (!w->npart) return "indexed LOD level needs a part";
#if !(defined(MK_MUTATE) && MK_MUTATE == 3929)
    if (w->nlevel) return "indexed LOD mesh must be level zero";
#endif
    return NULL;
}

static inline const char *mk_lod_writer_view(mk_lod_writer *w, mk_lod_level_view view)
{
    const char *e = mk_lod_stream_(w);
    if (e) return e;
    if (view.level && view.level->reserved) {
        if ((e=mk_lod_indexed_order_(w))) return e;
        if ((e=mk_lod_indexed_format_(view.level,view.precision))) return e;
        const mk_lod_disk_part *part = w->parts+w->npart-1;
        if (view.level->reserved == MK_LOD_QUANTIZED &&
            (!view.part || memcmp(part->lo,view.part->lo,sizeof part->lo) ||
             memcmp(part->hi,view.part->hi,sizeof part->hi))) return "LOD precision box differs";
        view.part = part;
        if ((e=mk_lod_indexed_contents_(view))) return e;
    } else {
        if (!w->npart) return w->error = "LOD level needs a part";
        if ((w->error=mk_lod_check_view_(view))) return w->error;
    }
    return mk_lod_append_level_(w,view,NULL);
}

static inline const char *mk_lod_indexed_source_(mk_lod_writer *w, uint32_t mode, const void *xyz,
                                                 uint32_t nv, const uint32_t *tri, uint32_t nt, double tolerance)
{
    const char *e = mk_lod_stream_(w);
    if (e) return e;
    if ((e=mk_lod_indexed_order_(w))) return e;
    if (!xyz || !tri || !nv || !nt) return "empty indexed LOD mesh";
#if !(defined(MK_MUTATE) && MK_MUTATE == 3925)
    if (!mk_lod_indices32_valid_(tri,nt,nv)) return "LOD index outside its part";
#endif
    const mk_lod_disk_part *part = w->parts+w->npart-1;
    mk_lod_precision p = {0};
    mk_lod_disk_level l = {.reserved=mode,.nv=nv,.nt=nt};
    mk_lod_level_view v = {.level=&l,.precision=&p,.positions=xyz,.indices32=tri,.part=part};
    const double *quantize = NULL;
    if (mode == MK_LOD_QUANTIZED) {
        if (mk_lod_precision_bits_(&p,part->lo,part->hi,tolerance))
            return "LOD tolerance outside the supported precision";
        quantize = xyz;
        for (uint32_t i=0; i<nv;) {
            const double *src = quantize+3*(size_t)i;
            unsigned char code[12];
            double q[3];
            if (mk_lod_precision_encode_(&p,part->lo,part->hi,src,code)) return "LOD coordinate outside its part";
            mk_lod_precision_decode_(&p,part->lo,part->hi,code,q);
            double d = mk_lod_precision_error_(src,q);
            if (!(d <= tolerance)) {
                /* At large offsets a nominally fine cell may decode to a
                   different floating-point number. Refine the axis with
                   the largest reducible residual, then remeasure all points. */
                int axis = -1;
                double largest = 0;
                for (int k=0; k<3; ++k) {
                    double residual = fabs(src[k]-q[k]);
                    if (p.bits[k]<32 && residual>largest) { axis=k; largest=residual; }
                }
                if (axis < 0) return "LOD measured error exceeds tolerance at maximum precision";
#if defined(MK_MUTATE) && MK_MUTATE == 3910
                return "LOD measured error exceeds tolerance";
#endif
                ++p.bits[axis];
                p.measured = 0;
                i = 0;
                continue;
            }
            ++i;
#if defined(MK_MUTATE) && MK_MUTATE == 3918
            if (i == nv) continue;
#endif
            if (d > p.measured) p.measured = d;
        }
        l.bound = l.forward_bound = l.reverse_bound = p.measured;
    } else {
        for (uint32_t i=0; i<nv; ++i) {
            double q[3];
            mk_lod_packed_position(v,i,q);
            if (!mk_lod_in_box_(q,part)) return "LOD coordinate outside its part";
        }
    }
    return mk_lod_append_level_(w,v,quantize);
}

/* Start the current part with original-order triples and global-to-part
   indices. Counts include unused vertices. Validation precedes any write. */
static inline const char *mk_lod_writer_exact32(mk_lod_writer *w, const float *xyz, uint32_t nv,
                                               const uint32_t *tri, uint32_t nt)
{
    return mk_lod_indexed_source_(w,MK_LOD_EXACT32,xyz,nv,tri,nt,0);
}

static inline const char *mk_lod_writer_exact64(mk_lod_writer *w, const double *xyz, uint32_t nv,
                                               const uint32_t *tri, uint32_t nt)
{
    return mk_lod_indexed_source_(w,MK_LOD_EXACT64,xyz,nv,tri,nt,0);
}

static inline const char *mk_lod_writer_quantized(mk_lod_writer *w, const double *xyz, uint32_t nv,
                                                 const uint32_t *tri, uint32_t nt, double tolerance)
{
    return mk_lod_indexed_source_(w,MK_LOD_QUANTIZED,xyz,nv,tri,nt,tolerance);
}

static inline const char *mk_lod_writer_level(mk_lod_writer *w, const mk_lod_level *l)
{
    if (!l) return w ? (w->error="missing LOD level") : "missing LOD writer";
    const mk_lod_disk_level d = {.nc=l->nc,.nv=l->nv,.nt=l->nt,.forward=l->forward,.reverse=l->reverse,.bound=l->bound,
                                 .forward_bound=l->forward_bound,.reverse_bound=l->reverse_bound};
    return mk_lod_writer_view(w,(mk_lod_level_view){.level=&d,.clusters=l->clusters,.vertices=l->vertices,.indices=l->indices});
}

static inline const char *mk_lod_writer_finish(mk_lod_writer *w)
{
    const char *e = mk_lod_stream_(w);
    if (e) return e;
    mk_lod_close_part_(w);
    if (w->error) return w->error;
    mk_lod_footer f = {.parts_off=w->bytes,.npart=w->npart};
#if defined(MK_MUTATE) && MK_MUTATE == 3926
    memcpy(f.magic,"MKLODP01",sizeof f.magic);
#else
    memcpy(f.magic,w->indexed ? "MKLODP02" : "MKLODP01",sizeof f.magic);
#endif
    mk_lod_write_(w,w->parts,w->npart*sizeof *w->parts);
    f.size = w->bytes+sizeof f;
    mk_lod_write_(w,&f,offsetof(mk_lod_footer,sha256));
    if (w->error) return w->error;
    mk_lod_sha_finish_(&w->hash,f.sha256);
    if (fwrite(f.sha256,1,sizeof f.sha256,w->file) != sizeof f.sha256 || fflush(w->file))
        return w->error = "cannot finish LOD pack";
    w->bytes += sizeof f.sha256;
    w->file = NULL;
    return NULL;
}

/* The caller keeps the mapping immutable and alive for the lifetime of a view. */
static inline mk_lod_level_view mk_lod_packed_level(const mk_lod_pack *p, size_t part_index, size_t level_index)
{
    if (!p || part_index >= p->npart || level_index >= p->parts[part_index].nlevel)
        return (mk_lod_level_view){0};
    const mk_lod_disk_level *l = (const void *)(p->data+p->parts[part_index].levels_off);
    l += level_index;
    mk_lod_level_view v = {.level=l,.part=p->parts+part_index};
    if (l->reserved == MK_LOD_CLUSTERED) {
        v.clusters = (const void *)(p->data+l->clusters_off);
        v.vertices = (const void *)(p->data+l->vertices_off);
        v.indices = (const void *)(p->data+l->indices_off);
    } else {
        v.precision = (const void *)(p->data+l->clusters_off);
        v.positions = p->data+l->vertices_off;
        v.indices32 = (const void *)(p->data+l->indices_off);
    }
    return v;
}

static inline int mk_lod_span_(uint64_t off, uint64_t n, size_t stride, uint64_t end)
{
    return off <= end && n <= (end-off)/stride;
}

static inline int mk_lod_cmp_id_(const void *a, const void *b)
{
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static inline int mk_lod_padding_(const unsigned char *data, uint64_t *cursor, unsigned align, uint64_t end)
{
    while (*cursor%align) {
        if (*cursor >= end || data[*cursor]) return -1;
        ++*cursor;
    }
    return 0;
}

static inline const char *mk_lod_read_tables_(const mk_lod_pack *p, uint64_t parts_off)
{
    uint64_t cursor = 0;
    int indexed = 0;
    for (size_t i=0; i<p->npart; ++i) {
        const mk_lod_disk_part *part = p->parts+i;
        if (!part->nlevel || !mk_lod_box_valid_(part->lo,part->hi) || part->levels_off%8 ||
            !mk_lod_span_(part->levels_off,part->nlevel,sizeof(mk_lod_disk_level),parts_off))
            return "invalid LOD part or level table range";
        const mk_lod_disk_level *levels = (const void *)(p->data+part->levels_off);
        for (size_t j=0; j<part->nlevel; ++j) {
            const mk_lod_disk_level *l = levels+j;
            if (j && l->nt >= levels[j-1].nt) return "unordered LOD levels";
            if (l->clusters_off != cursor)
                return "invalid LOD cluster table offset";
            size_t vertex_stride = sizeof(mk_lod_vertex), index_stride = sizeof(uint16_t);
            if (l->reserved == MK_LOD_CLUSTERED) {
                if (!mk_lod_span_(cursor,l->nc,sizeof(mk_lod_cluster),part->levels_off))
                    return "invalid LOD cluster table offset";
                cursor += (uint64_t)l->nc*sizeof(mk_lod_cluster);
            } else {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3927)
                if (p->version != 2) return "invalid LOD level";
#endif
                if (j || !mk_lod_span_(cursor,1,sizeof(mk_lod_precision),part->levels_off))
                    return "invalid indexed LOD level offset";
                const mk_lod_precision *q = (const void *)(p->data+cursor);
                const char *e = mk_lod_indexed_format_(l,q);
                if (e) return e;
                indexed = 1;
                cursor += sizeof *q;
                vertex_stride = mk_lod_indexed_stride_(l->reserved,q);
                index_stride = sizeof(uint32_t);
            }
            if (l->vertices_off != cursor || !mk_lod_span_(cursor,l->nv,vertex_stride,part->levels_off))
                return "invalid LOD vertex offset";
            cursor += (uint64_t)l->nv*vertex_stride;
            if (l->reserved && mk_lod_padding_(p->data,&cursor,4,part->levels_off))
                return "invalid LOD index padding";
            if (l->indices_off != cursor || !mk_lod_span_(cursor,l->nt,3*index_stride,part->levels_off))
                return "invalid LOD triangle offset";
            cursor += (uint64_t)l->nt*3*index_stride;
            if (mk_lod_padding_(p->data,&cursor,8,part->levels_off)) return "invalid LOD padding";
            mk_lod_level_view v = mk_lod_packed_level(p,i,j);
            const char *e = l->reserved ? mk_lod_indexed_contents_(v) : mk_lod_check_view_(v);
            if (e) return e;
        }
        if (part->levels_off != cursor) return "misplaced LOD level table";
        cursor += part->nlevel*sizeof(mk_lod_disk_level);
    }
    if (cursor != parts_off) return "misplaced LOD part table";
    if (p->version == 2 && !indexed) return "revision 2 needs an indexed LOD level";
    if (p->npart < 2) return NULL;
    uint64_t *ids = malloc(p->npart*sizeof *ids);
    if (!ids) return "cannot validate LOD part ids";
    for (size_t i=0; i<p->npart; ++i) ids[i] = p->parts[i].id;
    qsort(ids,p->npart,sizeof *ids,mk_lod_cmp_id_);
    const char *e = NULL;
    for (size_t i=1; i<p->npart; ++i)
        if (ids[i-1] == ids[i]) { e="duplicate LOD part id"; break; }
    free(ids);
    return e;
}

/* Leave an existing mapping view untouched on a diagnostic. */
static inline const char *mk_lod_pack_try_open(mk_lod_pack *out, const void *memory, size_t size)
{
    if (!out) return "missing LOD output view";
    if (!memory || size < sizeof(mk_lod_footer)) return "truncated LOD pack";
    if (!mk_lod_wire_host_()) return "LOD pack requires little endian";
    if ((uintptr_t)memory%8) return "unaligned LOD mapping";
    if (size%8 || size-32 > UINT64_MAX/8)
        return "invalid or truncated LOD file size";
    const unsigned char *data = memory;
    const mk_lod_footer *f = (const void *)(data+size-sizeof *f);
    unsigned version = !memcmp(f->magic,"MKLODP01",8) ? 1u : !memcmp(f->magic,"MKLODP02",8) ? 2u : 0u;
    if (!version || f->size != size) return "invalid or truncated LOD footer";
    uint64_t end = size-sizeof *f;
    if (f->parts_off%8 || !mk_lod_span_(f->parts_off,f->npart,sizeof(mk_lod_disk_part),end) ||
        f->parts_off+f->npart*sizeof(mk_lod_disk_part) != end) return "invalid LOD part table range";
    unsigned char digest[32];
    mk_lod_digest_(memory,size-sizeof digest,digest);
#if !(defined(MK_MUTATE) && MK_MUTATE == 3919)
    if (memcmp(f->sha256,digest,sizeof digest)) return "LOD SHA-256 mismatch";
#endif
    mk_lod_pack p = {.data=data,.parts=(const void *)(data+f->parts_off),.npart=f->npart,.version=version};
    const char *e = mk_lod_read_tables_(&p,f->parts_off);
    if (!e) *out = p;
    return e;
}

/* The original opening call keeps its contract: revision 1 only, so every view it
   exposes has clusters, vertices and indices; it clears its result on failure. */
static inline const char *mk_lod_pack_open(mk_lod_pack *out, const void *memory, size_t size)
{
    if (out) *out = (mk_lod_pack){0};
    const char *e = mk_lod_pack_try_open(out,memory,size);
    if (!e && out->version != 1) {
        *out = (mk_lod_pack){0};
        e = "revision 2 LOD pack: open it with mk_lod_pack_try_open";
    }
    return e;
}
#endif
