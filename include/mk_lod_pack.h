/* Memory-mappable LOD pack, revision 1. All writer calls and pack_open return
   NULL on success or a static diagnostic. See the layout and ownership rules below. */
#ifndef MK_LOD_PACK_H
#define MK_LOD_PACK_H
#include "mk_lod_mesh.h"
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

_Static_assert(CHAR_BIT == 8 && sizeof(size_t) == 8 && sizeof(double) == 8 && FLT_RADIX == 2 &&
              DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024, "LOD pack needs 64-bit size_t and IEEE binary64");
_Static_assert(sizeof(mk_lod_disk_part) == 72 && sizeof(mk_lod_disk_level) == 80 && sizeof(mk_lod_footer) == 64 &&
              sizeof(mk_lod_cluster) == 80 && sizeof(mk_lod_vertex) == 10, "LOD pack wire layout");
_Static_assert(_Alignof(mk_lod_disk_part) <= 8 && _Alignof(mk_lod_disk_level) <= 8 && _Alignof(mk_lod_footer) <= 8 &&
              _Alignof(mk_lod_cluster) <= 8 && _Alignof(mk_lod_vertex) <= 2, "LOD pack wire alignment");

typedef struct {
    const unsigned char *data;
    const mk_lod_disk_part *parts;
    uint64_t npart;
} mk_lod_pack;

typedef struct {
    const mk_lod_disk_level *level;
    const mk_lod_cluster *clusters;
    const mk_lod_vertex *vertices;
    const uint16_t *indices;
} mk_lod_level_view;

typedef struct {
    FILE *file;
    uint64_t bytes;
    mk_lod_sha256_ hash;
    mk_lod_disk_part *parts;
    mk_lod_disk_level *levels;
    size_t npart, part_capacity, nlevel, level_capacity;
    const char *error;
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

static inline const char *mk_lod_writer_view(mk_lod_writer *w, mk_lod_level_view view)
{
    const char *e = mk_lod_stream_(w);
    if (e) return e;
    if (!w->npart) return w->error = "LOD level needs a part";
    if ((w->error=mk_lod_check_view_(view))) return w->error;
    if (w->nlevel && view.level->nt >= w->levels[w->nlevel-1].nt)
        return w->error = "LOD triangle counts must decrease";
    if (w->nlevel == w->level_capacity) {
        void *p = mk_lod_grow_table_(w->levels,&w->level_capacity,sizeof *w->levels);
        if (!p) return w->error = "cannot allocate LOD level table";
        w->levels = p;
    }
    mk_lod_disk_level *l = w->levels+w->nlevel++;
    *l = *view.level;
    l->clusters_off = w->bytes;
    mk_lod_write_(w,view.clusters,(size_t)l->nc*sizeof *view.clusters);
    l->vertices_off = w->bytes;
    mk_lod_write_(w,view.vertices,(size_t)l->nv*sizeof *view.vertices);
    l->indices_off = w->bytes;
    mk_lod_write_(w,view.indices,3*(size_t)l->nt*sizeof *view.indices);
    const unsigned char zero[8] = {0};
    mk_lod_write_(w,zero,(-w->bytes)%8);
    return w->error;
}

static inline const char *mk_lod_writer_level(mk_lod_writer *w, const mk_lod_level *l)
{
    if (!l) return w ? (w->error="missing LOD level") : "missing LOD writer";
    const mk_lod_disk_level d = {.nc=l->nc,.nv=l->nv,.nt=l->nt,.forward=l->forward,.reverse=l->reverse,.bound=l->bound,
                                 .forward_bound=l->forward_bound,.reverse_bound=l->reverse_bound};
    return mk_lod_writer_view(w,(mk_lod_level_view){&d,l->clusters,l->vertices,l->indices});
}

static inline const char *mk_lod_writer_finish(mk_lod_writer *w)
{
    const char *e = mk_lod_stream_(w);
    if (e) return e;
    mk_lod_close_part_(w);
    if (w->error) return w->error;
    mk_lod_footer f = {.parts_off=w->bytes,.npart=w->npart};
    memcpy(f.magic,"MKLODP01",sizeof f.magic);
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

/* Offsets are absolute bytes. For each part, every level is its cluster array,
   vertex array, local indices, then zeros to an 8-byte boundary. A level table
   follows the last level. All parts precede the part table, then the footer.
   Opening checks the digest over [0, size-32), every range and every local
   index before exposing any pointer. The caller keeps the mapped bytes immutable. */
static inline mk_lod_level_view mk_lod_packed_level(const mk_lod_pack *p, size_t part_index, size_t level_index)
{
    if (!p || part_index >= p->npart || level_index >= p->parts[part_index].nlevel)
        return (mk_lod_level_view){0};
    const mk_lod_disk_level *l = (const void *)(p->data+p->parts[part_index].levels_off);
    l += level_index;
    return (mk_lod_level_view){l,(const void *)(p->data+l->clusters_off),
                                 (const void *)(p->data+l->vertices_off),(const void *)(p->data+l->indices_off)};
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

static inline const char *mk_lod_read_tables_(const mk_lod_pack *p, uint64_t parts_off)
{
    uint64_t cursor = 0;
    for (size_t i=0; i<p->npart; ++i) {
        const mk_lod_disk_part *part = p->parts+i;
        if (!part->nlevel || !mk_lod_box_valid_(part->lo,part->hi) || part->levels_off%8 ||
            !mk_lod_span_(part->levels_off,part->nlevel,sizeof(mk_lod_disk_level),parts_off))
            return "invalid LOD part or level table range";
        const mk_lod_disk_level *levels = (const void *)(p->data+part->levels_off);
        for (size_t j=0; j<part->nlevel; ++j) {
            const mk_lod_disk_level *l = levels+j;
            if (j && l->nt >= levels[j-1].nt) return "unordered LOD levels";
            if (l->clusters_off != cursor || !mk_lod_span_(cursor,l->nc,sizeof(mk_lod_cluster),part->levels_off))
                return "invalid LOD cluster table offset";
            cursor += (uint64_t)l->nc*sizeof(mk_lod_cluster);
            if (l->vertices_off != cursor || !mk_lod_span_(cursor,l->nv,sizeof(mk_lod_vertex),part->levels_off))
                return "invalid LOD vertex offset";
            cursor += (uint64_t)l->nv*sizeof(mk_lod_vertex);
            if (l->indices_off != cursor || !mk_lod_span_(cursor,l->nt,3*sizeof(uint16_t),part->levels_off))
                return "invalid LOD triangle offset";
            cursor += (uint64_t)l->nt*3*sizeof(uint16_t);
            while (cursor%8) {
                if (cursor >= part->levels_off || p->data[cursor] != 0) return "invalid LOD padding";
                ++cursor;
            }
            const char *e = mk_lod_check_view_(mk_lod_packed_level(p,i,j));
            if (e) return e;
        }
        if (part->levels_off != cursor) return "misplaced LOD level table";
        cursor += part->nlevel*sizeof(mk_lod_disk_level);
    }
    if (cursor != parts_off) return "misplaced LOD part table";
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

static inline const char *mk_lod_pack_open(mk_lod_pack *out, const void *memory, size_t size)
{
    if (!out) return "missing LOD output view";
    *out = (mk_lod_pack){0};
    if (!memory || size < sizeof(mk_lod_footer)) return "truncated LOD pack";
    if (!mk_lod_wire_host_()) return "LOD pack requires little endian";
    if ((uintptr_t)memory%8) return "unaligned LOD mapping";
    if (size%8 || size-32 > UINT64_MAX/8)
        return "invalid or truncated LOD file size";
    const unsigned char *data = memory;
    const mk_lod_footer *f = (const void *)(data+size-sizeof *f);
    if (memcmp(f->magic,"MKLODP01",8) || f->size != size) return "invalid or truncated LOD footer";
    uint64_t end = size-sizeof *f;
    if (f->parts_off%8 || !mk_lod_span_(f->parts_off,f->npart,sizeof(mk_lod_disk_part),end) ||
        f->parts_off+f->npart*sizeof(mk_lod_disk_part) != end) return "invalid LOD part table range";
    unsigned char digest[32];
    mk_lod_digest_(memory,size-sizeof digest,digest);
    if (memcmp(f->sha256,digest,sizeof digest)) return "LOD SHA-256 mismatch";
    mk_lod_pack p = {data,(const void *)(data+f->parts_off),f->npart};
    const char *e = mk_lod_read_tables_(&p,f->parts_off);
    if (!e) *out = p;
    return e;
}
#endif
