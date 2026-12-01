/* mathkit: spatial triangle clusters and a chain of quadric-simplified meshes. C23.
   mk_lod_mesh_build owns the payload arrays of each level. For measuring errors and writing a
   layer pack use mk_lod.h. Coordinates use the part's box at every level. Cluster-local indices
   are uint16, since 128 disconnected triangles can require 384 distinct vertices. */
#ifndef MK_LOD_MESH_H
#define MK_LOD_MESH_H
#include "mk_dec.h"
#include "mk_vcache.h"
#include <float.h>

#define MK_LOD_CLUSTER_TRIANGLES 128
typedef struct { uint16_t q[3]; int16_t oct[2]; } mk_lod_vertex;
typedef struct {
    uint32_t first_vertex, nv, first_triangle, nt;
    double center[3], radius, axis[3], min_dot;
} mk_lod_cluster;
typedef struct {
    uint32_t nv, nt, nc; /* nv includes copies across clusters; indices are local to each cluster */
    mk_lod_vertex *vertices;
    uint16_t *indices;
    mk_lod_cluster *clusters;
    double forward, reverse, bound, forward_bound, reverse_bound;
} mk_lod_level;
typedef struct { double lo[3], hi[3]; uint32_t nl; mk_lod_level *levels; } mk_lod_mesh;

static inline void mk_lod_mesh_free(mk_lod_mesh *m)
{
    if (!m) return;
    for (uint32_t j = 0; j < m->nl; j++) {
        free(m->levels[j].vertices);
        free(m->levels[j].indices);
        free(m->levels[j].clusters);
    }
    free(m->levels);
    *m = (mk_lod_mesh){0};
}

/* End points decode exactly, including boxes whose upper endpoint is tiny relative to the span. */
static inline void mk_lod_position(const mk_lod_mesh *m, const mk_lod_vertex *v, double p[3])
{
    for (int k = 0; k < 3; k++)
        p[k] = v->q[k] == UINT16_MAX ? m->hi[k] :
               m->lo[k] + (v->q[k] / 65535.0) * (m->hi[k] - m->lo[k]);
}

static inline void mk_lod_quantize_(const mk_lod_mesh *m, const double p[3], mk_lod_vertex *v)
{
    for (int k = 0; k < 3; k++) {
        double extent = m->hi[k] - m->lo[k];
        double u = extent ? (p[k] - m->lo[k])/extent : 0;
        v->q[k] = (uint16_t)lround(65535.0 * u);
    }
}

/* Octahedral projection: project to the unit L1 sphere and unfold the lower four faces.
   sign(0) is +1 on the cuts. A zero area-weighted vertex normal defaults to (0,0,1). */
static inline void mk_lod_octa_(mk_lod_vertex *v, mk_dv3_ n)
{
    double s = fabs(n.x) + fabs(n.y) + fabs(n.z);
    double x = s ? n.x / s : 0, y = s ? n.y / s : 0;
    if (n.z < 0) {
        double old_x = x;
        x = copysign(1 - fabs(y), x);
        y = copysign(1 - fabs(old_x), y);
    }
    v->oct[0] = (int16_t)lround(x * 32767.0);
    v->oct[1] = (int16_t)lround(y * 32767.0);
}

static inline void mk_lod_normal(const mk_lod_vertex *v, double n[3])
{
    double x = v->oct[0] / 32767.0, y = v->oct[1] / 32767.0;
    double z = 1 - fabs(x) - fabs(y);
    if (z < 0) {
        double old_x = x;
        x = copysign(1 - fabs(y), x);
        y = copysign(1 - fabs(old_x), y);
    }
    double len = sqrt(x*x + y*y + z*z);
    n[0] = x / len, n[1] = y / len, n[2] = z / len;
}

/* In units of the part's longest side: relative direction survives the choice of length unit,
   while face areas remain comparable for the smooth vertex normals. Subtract before scaling so
   nearby vertices keep their direction far from the origin. */
static inline mk_dv3_ mk_lod_face_(const double *p, const int f[3], double span, double *area_roundoff)
{
    const double *a = p + 3 * (size_t)f[0], *b = p + 3 * (size_t)f[1], *c = p + 3 * (size_t)f[2];
    mk_dv3_ ab = mk_dv_((b[0]-a[0])/span, (b[1]-a[1])/span, (b[2]-a[2])/span);
    mk_dv3_ ac = mk_dv_((c[0]-a[0])/span, (c[1]-a[1])/span, (c[2]-a[2])/span);
    if (area_roundoff) {
        /* Each cross component subtracts two products. A nearly collinear face can lose
           most significant digits; use the scale of the products before cancellation. */
        double u = fmax(fabs(ab.x), fmax(fabs(ab.y), fabs(ab.z)));
        double v = fmax(fabs(ac.x), fmax(fabs(ac.y), fabs(ac.z)));
        *area_roundoff = (32*DBL_EPSILON*u)*v + 32*DBL_TRUE_MIN;
    }
    return mk_dcross_(ab, ac);
}

static inline mk_dv3_ mk_lod_unit_(mk_dv3_ v)
{
    double len = hypot(hypot(v.x, v.y), v.z);
    return len ? mk_dv_(v.x/len, v.y/len, v.z/len) : mk_dv_(0,0,0);
}

static inline int mk_lod_cluster_(mk_lod_level *level, mk_lod_cluster *c, const int *order,
                                 const int *T, const double *decoded, const mk_lod_vertex *packed,
                                 int *local, double span)
{
    uint32_t ix[3 * MK_LOD_CLUSTER_TRIANGLES];
    int used[3 * MK_LOD_CLUSTER_TRIANGLES];
    mk_dv3_ normals[MK_LOD_CLUSTER_TRIANGLES], sum = {0};
    double direction_roundoff[MK_LOD_CLUSTER_TRIANGLES];
    mk_aabb box;
    mk_aabb_empty(&box);
    c->first_vertex = level->nv;
    for (uint32_t t = 0; t < c->nt; t++) {
        const int *f = T + 3 * (size_t)order[t];
        double e;
        mk_dv3_ area = mk_lod_face_(decoded, f, span, &e);
        double len = hypot(hypot(area.x, area.y), area.z);
        normals[t] = len ? mk_dv_(area.x/len, area.y/len, area.z/len) : mk_dv_(0,0,0);
        /* For computed v and exact w, |v/|v| - w/|w|| <= 2 |v-w| / |v|.
           An unresolved normal makes the cluster unconditionally two-sided. */
        direction_roundoff[t] = len > e ? 2*e/len : 2;
        sum = mk_dadd_(sum, normals[t]);
        for (int k = 0; k < 3; k++) {
            int v = f[k];
            if (local[v] < 0) {
                local[v] = (int)c->nv;
                used[c->nv++] = v;
                mk_aabb_add(&box, decoded + 3 * (size_t)v);
                level->vertices[level->nv++] = packed[v];
            }
            ix[3*t + k] = (uint32_t)local[v];
        }
    }
    if (mk_vcache_order(ix, c->nt, c->nv)) return -1;
    for (uint32_t i = 0; i < 3*c->nt; i++) level->indices[3*(size_t)c->first_triangle + i] = (uint16_t)ix[i];
    for (int k = 0; k < 3; k++) c->center[k] = box.lo[k] + (box.hi[k] - box.lo[k])*0.5;
    for (uint32_t i = 0; i < c->nv; i++) {
        const double *p = decoded + 3*(size_t)used[i];
        c->radius = fmax(c->radius, hypot(hypot(p[0]-c->center[0], p[1]-c->center[1]), p[2]-c->center[2]));
        local[used[i]] = -1;
    }
    if (c->radius > 0) c->radius = nextafter(c->radius * (1 + 4*DBL_EPSILON), (double)INFINITY);
    if (!isfinite(c->radius)) return -1;

    mk_dv3_ axis = mk_lod_unit_(sum);
    if (axis.x == 0 && axis.y == 0 && axis.z == 0) axis.z = 1;
    c->axis[0] = axis.x, c->axis[1] = axis.y, c->axis[2] = axis.z;
    c->min_dot = 1;
    for (uint32_t t = 0; t < c->nt; t++) {
        mk_dv3_ n = normals[t];
        c->min_dot = fmin(c->min_dot, mk_ddot_(axis, n) - direction_roundoff[t]);
    }
    c->min_dot = fmax(-1, c->min_dot - 16*DBL_EPSILON);
    return 0;
}

/* The BVH builder partitions a contiguous permutation of face IDs by its surface-area heuristic.
   Taking its leaf order gives bounded-size spatial batches and keeps winding independent of the cut.
   Face normals and spheres describe the geometry the viewer actually draws, after quantization. */
static inline int mk_lod_level_(mk_lod_mesh *m, const double *V, int nv, const int *T, int nt, double span)
{
    mk_lod_level *l = &m->levels[m->nl++];
    l->nt = (uint32_t)nt;
    l->nc = (l->nt + MK_LOD_CLUSTER_TRIANGLES-1) / MK_LOD_CLUSTER_TRIANGLES;
    l->forward = l->reverse = l->bound = l->forward_bound = l->reverse_bound = (double)NAN;
    l->vertices = malloc(3 * (size_t)nt * sizeof *l->vertices);
    l->indices = malloc(3 * (size_t)nt * sizeof *l->indices);
    l->clusters = calloc(l->nc, sizeof *l->clusters);
    mk_lod_vertex *packed = malloc((size_t)nv * sizeof *packed);
    double *decoded = malloc(3 * (size_t)nv * sizeof *decoded);
    mk_dv3_ *sum = calloc((size_t)nv, sizeof *sum);
    int *local = malloc((size_t)nv * sizeof *local);
    mk_bvh b = {0};
    int ret = -1;
    if (!l->vertices || !l->indices || !l->clusters || !packed || !decoded || !sum || !local) goto out;
    for (int v = 0; v < nv; v++) {
        mk_lod_quantize_(m, V + 3*(size_t)v, &packed[v]);
        mk_lod_position(m, &packed[v], decoded + 3*(size_t)v);
        local[v] = -1;
    }
    for (int t = 0; t < nt; t++) {
        const int *f = T + 3*(size_t)t;
        mk_dv3_ n = mk_lod_face_(decoded, f, span, NULL);
        for (int k = 0; k < 3; k++) sum[f[k]] = mk_dadd_(sum[f[k]], n);
    }
    for (int v = 0; v < nv; v++) mk_lod_octa_(&packed[v], sum[v]);
    if (mk_bvh_build(&b, decoded, T, nt)) goto out;
    for (uint32_t j = 0; j < l->nc; j++) {
        mk_lod_cluster *c = &l->clusters[j];
        c->first_triangle = j * MK_LOD_CLUSTER_TRIANGLES;
        uint32_t left = l->nt - c->first_triangle;
        c->nt = left < MK_LOD_CLUSTER_TRIANGLES ? left : MK_LOD_CLUSTER_TRIANGLES;
        if (mk_lod_cluster_(l,c,b.tri+c->first_triangle,T,decoded,packed,local,span)) goto out;
    }
    /* Discard the three-vertices-per-triangle working capacity before building the next level. */
    mk_lod_vertex *trim = realloc(l->vertices, l->nv * sizeof *trim);
    if (trim) l->vertices = trim;
    ret = 0;
out:
    mk_bvh_free(&b);
    free(packed), free(decoded), free(sum), free(local);
    return ret;
}

/* Compact referenced vertices in their original order. This also drops unused input vertices,
   which otherwise count against the decimator's target. The part's original box stays fixed. */
static inline int mk_lod_compact_(double *p, int nv, int *faces, int nt, int *remap)
{
    for (int i = 0; i < nv; i++) remap[i] = -1;
    for (int i = 0; i < 3*nt; i++) remap[faces[i]] = 0;
    int n = 0;
    for (int i = 0; i < nv; i++) if (remap[i] == 0) {
        if (i != n) memcpy(p + 3*(size_t)n, p + 3*(size_t)i, 3*sizeof *p);
        remap[i] = n++;
    }
    for (int i = 0; i < 3*nt; i++) faces[i] = remap[faces[i]];
    return n;
}

/* Build from finite triples and indexed faces with distinct corner indices. max_levels (>=1)
   includes the original. Each further level targets half of the previous used vertex count,
   with mk_dec's topology, crossing, fold and non-reversal refusals. Stop at one cluster, a
   nonreducing decimation or the requested count. Error fields are NAN until measured.
   On success the caller owns *out and frees it with mk_lod_mesh_free. On -1 it is untouched.
   Pass an empty destination or free the preceding result before replacing it. */
static inline int mk_lod_mesh_build(const double *V, int nv, const int *T, int nt, unsigned max_levels, mk_lod_mesh *out)
{
    if (!out || !V || !T || !max_levels || nv < 1 || nt < 1 || nv > INT_MAX/4 || nt > INT_MAX/4) return -1;
    mk_lod_mesh m = {0};
    for (int k = 0; k < 3; k++) m.lo[k] = (double)INFINITY, m.hi[k] = (double)-INFINITY;
    for (int i = 0; i < nv; i++) for (int k = 0; k < 3; k++) {
        double x = V[3*(size_t)i+k];
        if (!isfinite(x)) return -1;
        m.lo[k] = fmin(m.lo[k], x), m.hi[k] = fmax(m.hi[k], x);
    }
    double span = 0;
    for (int k = 0; k < 3; k++) span = fmax(span, m.hi[k]-m.lo[k]);
    if (!isfinite(span)) return -1;
    if (span == 0) span = 1;
    for (int t = 0; t < nt; t++) {
        const int *f = T + 3*(size_t)t;
        for (int k = 0; k < 3; k++) if (f[k] < 0 || f[k] >= nv || f[k] == f[(k+1)%3]) return -1;
    }
    double *p = malloc(3*(size_t)nv * sizeof *p);
    int *faces = malloc(3*(size_t)nt * sizeof *faces), *remap = malloc((size_t)nv * sizeof *remap);
    int ret = -1;
    if (!p || !faces || !remap) goto out;
    memcpy(p, V, 3*(size_t)nv*sizeof *p);
    memcpy(faces, T, 3*(size_t)nt*sizeof *faces);
    nv = mk_lod_compact_(p, nv, faces, nt, remap);
    for (;;) {
        mk_lod_level *levels = realloc(m.levels, (m.nl + 1)*sizeof *levels);
        if (!levels) goto out;
        m.levels = levels;
        m.levels[m.nl] = (mk_lod_level){0};
        if (mk_lod_level_(&m, p, nv, faces, nt, span)) goto out;
        if (m.nl == max_levels || nt <= MK_LOD_CLUSTER_TRIANGLES) break;
        double *scaled = malloc(3*(size_t)nv * sizeof *scaled);
        int *next = malloc(3*(size_t)nt * sizeof *next);
        unsigned char *alive = malloc((size_t)nv);
        if (!scaled || !next || !alive) {
            free(scaled), free(next), free(alive);
            goto out;
        }
        for (int i = 0; i < nv; i++) for (int k = 0; k < 3; k++)
            scaled[3*(size_t)i+k] = (p[3*(size_t)i+k]-m.lo[k])/span;
        mk_dec_opts opt = {.target = (nv+1)/2, .nregion = 1, .turn = 0};
        int count = 0;
        int error = mk_decimate(scaled, nv, faces, nt, &opt, alive, next, &count, NULL);
        free(scaled), free(alive);
        if (error) { free(next); goto out; }
        if (count == 0 || count >= nt) { free(next); break; }
        free(faces);
        faces = next;
        nt = count;
        nv = mk_lod_compact_(p, nv, faces, nt, remap);
    }
    *out = m;
    ret = 0;
out:
    if (ret) mk_lod_mesh_free(&m);
    free(p), free(faces), free(remap);
    return ret;
}
#endif
