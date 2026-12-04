/* Offline LOD construction and validation. mk_lod_build returns 0 on success
   and leaves the destination untouched on failure. Free a successful build
   with mk_lod_mesh_free. Distances use the input coordinate unit. */
#ifndef MK_LOD_H
#define MK_LOD_H
#include "mk_lod_pack.h"

/* A decoded level's triangle indices refer into a single vertex array here.
   For BVH queries both meshes use the same translated, unit-size frame. */
typedef struct { mk_bvh tree; double *v; int *t; } mk_lod_surface_;

static inline void mk_lod_surface_free_(mk_lod_surface_ *s)
{
    mk_bvh_free(&s->tree);
    free(s->v);
    free(s->t);
}

static inline int mk_lod_decode_(const mk_lod_mesh *m, const mk_lod_level *l, double scale, mk_lod_surface_ *s)
{
    if (!l->nv || !l->nt || !l->nc || l->nv > INT_MAX || l->nt > INT_MAX/4 ||
        !l->vertices || !l->clusters || !l->indices) return -1;
    s->v = malloc(3*(size_t)l->nv*sizeof *s->v);
    s->t = malloc(3*(size_t)l->nt*sizeof *s->t);
    if (!s->v || !s->t) return -1;
    for (uint32_t i = 0; i < l->nv; ++i) {
        double *p = s->v + 3*(size_t)i;
        mk_lod_position(m, l->vertices+i, p);
        for (int k = 0; k < 3; ++k) p[k] = (p[k]-m->lo[k])/scale;
    }
    uint32_t v = 0, t = 0;
    for (uint32_t i = 0; i < l->nc; ++i) {
        const mk_lod_cluster *c = l->clusters+i;
        if (c->first_vertex != v || c->first_triangle != t || !c->nv || !c->nt ||
            c->nt > MK_LOD_CLUSTER_TRIANGLES || c->nv > l->nv-v || c->nt > l->nt-t) return -1;
        for (unsigned j = 0; j < 3*c->nt; ++j) {
            size_t ix = 3*(size_t)t+j;
            if (l->indices[ix] >= c->nv) return -1;
            s->t[ix] = (int)(v+l->indices[ix]);
        }
        t += c->nt;
        v += c->nv;
    }
    if (v != l->nv || t != l->nt) return -1;
    return mk_bvh_build(&s->tree, s->v, s->t, (int)t);
}

/* A point on abc gives an upper bound even if the closest-point solver
   chose a suboptimal barycentric coordinate on a very thin triangle.
   Project its weights into the simplex before evaluating the witness. */
static inline double mk_lod_witness_(const double *p, const double *a, const double *b, const double *c)
{
    double w[3], q[3];
    (void)mk_closest_pt_tri(p,a,b,c,w,q);
    double u = fmin(1.0,fmax(0.0,w[1]));
    double v = fmin(1.0-u,fmax(0.0,w[2]));
    double d2 = 0;
    for (int k = 0; k < 3; ++k) {
        double d = (p[k]-a[k]) - u*(b[k]-a[k]) - v*(c[k]-a[k]);
        d2 += d*d;
    }
    return d2;
}

/* Sample every source-face centroid. For its three corners find three
   witnesses on the same target triangle. Their barycentric interpolant is
   also on that triangle, so their maximum displacement bounds every point
   in the source face, including edges and interiors missed by the sample. */
static inline int mk_lod_direction_(const mk_bvh *src, const mk_bvh *dst, double scale,
                                    double paired_upper, double *sample, double *bound)
{
    double measured2 = 0, upper2 = paired_upper >= 0 ? paired_upper*paired_upper : 0;
    for (int i = 0; i < src->nt; ++i) {
        const double *a = mk_bvh_v_(src,i,0), *b = mk_bvh_v_(src,i,1), *c = mk_bvh_v_(src,i,2);
        double p[3], q[3];
        for (int k = 0; k < 3; ++k) p[k] = (a[k]+b[k]+c[k])/3;
        int tr;
        double d2 = mk_bvh_nearest(dst,p,DBL_MAX,&tr,q);
        if (tr < 0 || !isfinite(d2)) return -1;
        measured2 = fmax(measured2,d2);
        if (paired_upper >= 0) continue;
        const double *u = mk_bvh_v_(dst,tr,0), *v = mk_bvh_v_(dst,tr,1), *w = mk_bvh_v_(dst,tr,2);
        upper2 = fmax(upper2,mk_lod_witness_(a,u,v,w));
        upper2 = fmax(upper2,mk_lod_witness_(b,u,v,w));
        upper2 = fmax(upper2,mk_lod_witness_(c,u,v,w));
    }
    *sample = sqrt(measured2)*scale;
    /* Absolute allowance in the shared unit box covers frame conversion,
       convex interpolation, norm evaluation and conversion to part units. */
    *bound = nextafter((sqrt(fmax(upper2,measured2)) + 128*DBL_EPSILON)*scale,HUGE_VAL);
    return isfinite(*bound) ? 0 : -1;
}

/* A second sample visits three distinct interior points per selected face.
   Up to 4096 faces are selected at midpoints of equal face-index strata.
   This deliberately uses different positions than the bake. */
static inline int mk_lod_check_direction_(const mk_bvh *src, const mk_bvh *dst, double scale, double bound)
{
    int n = src->nt < 4096 ? src->nt : 4096;
    for (int i = 0; i < n; ++i) {
        int t = (int)(((2*(int64_t)i+1)*src->nt)/(2*n));
        const double *v[3] = {mk_bvh_v_(src,t,0),mk_bvh_v_(src,t,1),mk_bvh_v_(src,t,2)};
        for (int j = 0; j < 3; ++j) {
            double p[3], q[3];
            for (int k = 0; k < 3; ++k) p[k] = (6*v[j][k]+v[(j+1)%3][k]+v[(j+2)%3][k])/8;
            int tr;
            double d2 = mk_bvh_nearest(dst,p,DBL_MAX,&tr,q);
            if (tr < 0 || !(sqrt(d2)*scale <= bound)) return -1;
        }
    }
    return 0;
}

static inline int mk_lod_errors_(const double *V,int nv,const int *T,int nt,
                                 const mk_lod_mesh *m,mk_lod_level *write_levels)
{
    if (!V || !T || !m || !m->levels || !m->nl || nv < 1 || nt < 1 ||
        nv > INT_MAX/4 || nt > INT_MAX/4) return -1;
    double scale = 0;
    for (int k = 0; k < 3; ++k) {
        if (!isfinite(m->lo[k]) || !isfinite(m->hi[k]) || m->lo[k] > m->hi[k]) return -1;
        scale = fmax(scale,m->hi[k]-m->lo[k]);
    }
    if (!isfinite(scale)) return -1;
    if (!scale) scale = 1;
    mk_lod_surface_ full = {0};
    full.v = malloc(3*(size_t)nv*sizeof *full.v);
    if (!full.v) return -1;
    int ret = -1;
    for (int i = 0; i < nv; ++i) for (int k = 0; k < 3; ++k) {
        size_t j = 3*(size_t)i+k;
        if (!(V[j] >= m->lo[k] && V[j] <= m->hi[k])) goto done;
        full.v[j] = (V[j]-m->lo[k])/scale;
    }
    for (int i = 0; i < 3*nt; ++i) if (T[i] < 0 || T[i] >= nv) goto done;
    /* L0 is a permutation of the original faces. Pair each vertex with
       its quantized copy. The maximum displacement bounds both surfaces
       under the same barycentric coordinates, even for coincident faces. */
    double paired_upper = 0;
    if (write_levels) for (int i = 0; i < nv; ++i) {
        const double *p = V+3*(size_t)i;
        mk_lod_vertex v = {0};
        double q[3];
        mk_lod_quantize_(m,p,&v);
        mk_lod_position(m,&v,q);
        double d = hypot(hypot((q[0]-p[0])/scale,(q[1]-p[1])/scale),(q[2]-p[2])/scale);
        paired_upper = fmax(paired_upper,d);
    }
    if (mk_bvh_build(&full.tree,full.v,T,nt)) goto done;
    for (uint32_t i = 0; i < m->nl; ++i) {
        mk_lod_surface_ level = {0};
        const mk_lod_level *l = m->levels+i;
        int failed = mk_lod_decode_(m,l,scale,&level);
        if (!failed && write_levels) {
            mk_lod_level *o = write_levels+i;
            double paired = i == 0 ? paired_upper : -1;
            failed = mk_lod_direction_(&full.tree,&level.tree,scale,paired,&o->forward,&o->forward_bound) ||
                     mk_lod_direction_(&level.tree,&full.tree,scale,paired,&o->reverse,&o->reverse_bound);
            o->bound = fmax(o->forward_bound,o->reverse_bound);
        } else if (!failed) {
            failed = !(isfinite(l->bound) && l->forward >= 0 && l->reverse >= 0 &&
                       l->forward <= l->forward_bound && l->forward_bound <= l->bound &&
                       l->reverse <= l->reverse_bound && l->reverse_bound <= l->bound) ||
                     mk_lod_check_direction_(&full.tree,&level.tree,scale,l->forward_bound) ||
                     mk_lod_check_direction_(&level.tree,&full.tree,scale,l->reverse_bound);
        }
        mk_lod_surface_free_(&level);
        if (failed) goto done;
    }
    ret = 0;
done:
    mk_lod_surface_free_(&full);
    return ret;
}

static inline int mk_lod_build(const double *V,int nv,const int *T,int nt,unsigned max_levels,mk_lod_mesh *out)
{
    mk_lod_mesh m = {0};
    if (!out || mk_lod_mesh_build(V,nv,T,nt,max_levels,&m)) return -1;
    if (mk_lod_errors_(V,nv,T,nt,&m,m.levels)) {
        mk_lod_mesh_free(&m);
        return -1;
    }
    *out = m;
    return 0;
}

/* Cross-check stored bounds against the caller's original geometry. */
static inline int mk_lod_verify(const double *V,int nv,const int *T,int nt,const mk_lod_mesh *m)
{
    return mk_lod_errors_(V,nv,T,nt,m,NULL);
}

/* The indexed level preserves the correspondence, so an exhaustive check
   needs neither a closest-point search nor a working copy of the surface. */
static inline int mk_lod_verify_indexed_(const double *V,int nv,const int *T,int nt,mk_lod_level_view v)
{
    if (v.level->nv != (uint32_t)nv || v.level->nt != (uint32_t)nt) return -1;
    for (size_t i=0; i<3*(size_t)nt; ++i)
        if (T[i] < 0 || (uint32_t)T[i] != v.indices32[i]) return -1;
    double largest = 0;
    for (int i=0; i<nv; ++i) {
        const double *source = V+3*(size_t)i;
        double xyz[3];
        if (!mk_lod_in_box_(source,v.part) || mk_lod_packed_position(v,(uint32_t)i,xyz)) return -1;
        if (v.level->reserved == MK_LOD_QUANTIZED)
            largest = fmax(largest,mk_lod_precision_error_(source,xyz));
        else if (memcmp(source,xyz,sizeof xyz)) return -1;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3928
    return largest <= v.precision->tolerance ? 0 : -1;
#else
    return largest == v.precision->measured ? 0 : -1;
#endif
}

/* Verify a part in an opened mapping against its original doubles and int
   triples. For an exact binary32 input, widen each float to double first.
   Clustered levels use the same independent surface probes as mk_lod_verify. */
static inline int mk_lod_verify_packed(const double *V,int nv,const int *T,int nt,
                                      const mk_lod_pack *p,size_t part_index)
{
    if (!p || !p->data || part_index >= p->npart || !V || !T || nv <= 0 || nt <= 0) return -1;
    const mk_lod_disk_part *part = p->parts+part_index;
    mk_lod_level_view first = mk_lod_packed_level(p,part_index,0);
    size_t start = 0;
    if (first.level->reserved) {
        if (mk_lod_verify_indexed_(V,nv,T,nt,first)) return -1;
        start = 1;
    }
    size_t nl = part->nlevel-start;
    if (!nl) return 0;
    if (nl > UINT32_MAX || nl > SIZE_MAX/sizeof(mk_lod_level)) return -1;
    mk_lod_mesh m = {.nl=(uint32_t)nl,.levels=malloc(nl*sizeof *m.levels)};
    if (!m.levels) return -1;
    memcpy(m.lo,part->lo,sizeof m.lo);
    memcpy(m.hi,part->hi,sizeof m.hi);
    /* Only the descriptors are owned. mk_lod_verify reads the mapped arrays
       through its const mesh argument and never frees or modifies them. */
    for (size_t j=0; j<nl; ++j) {
        mk_lod_level_view v = mk_lod_packed_level(p,part_index,start+j);
        const mk_lod_disk_level *l = v.level;
        m.levels[j] = (mk_lod_level){.nv=l->nv,.nt=l->nt,.nc=l->nc,
            .vertices=(mk_lod_vertex *)v.vertices,.indices=(uint16_t *)v.indices,.clusters=(mk_lod_cluster *)v.clusters,
            .forward=l->forward,.reverse=l->reverse,.bound=l->bound,
            .forward_bound=l->forward_bound,.reverse_bound=l->reverse_bound};
    }
    int result = mk_lod_verify(V,nv,T,nt,&m);
    free(m.levels);
    return result;
}
#endif
