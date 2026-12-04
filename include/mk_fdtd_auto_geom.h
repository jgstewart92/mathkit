/* Cartesian material classification for the staggered Maxwell grid, in metres.
   Volumes fill cell centres. Conducting polygons impose zero tangential E on
   their own plane. A contour set uses odd crossing parity, including holes.
   A mesh is a consistently wound, closed triangle surface. Its winding
   number gives the material on either orientation of the entire surface.
   Between staircase cells, Ampere's displacement flux through the dual face
   gives the area-weighted tangential permittivity already used by mk_fdtd.
   For a grid-aligned plane this is the tangential part of Farjadpour et al.
   (2006), Optics Letters 31, 2972–2974, Eq. (1), doi:10.1364/OL.31.002972.
   Oblique surfaces are staircased; no off-diagonal material is introduced. */
#ifndef MK_FDTD_AUTO_GEOM_H
#define MK_FDTD_AUTO_GEOM_H

#include "mk_cut.h"
#include "mk_par.h"
#include "mk_wind.h"
#include <stdarg.h>
#include <stdio.h>

/* A message with numbers in it, valid until the thread's next one. */
static inline const char *mk_fdtd_auto_say_(const char *form,...)
{
    static _Thread_local char text[256];
    va_list v;
    va_start(v,form); vsnprintf(text,sizeof text,form,v); va_end(v);
    return text;
}

enum {
    MK_FDTD_AUTO_BOX, MK_FDTD_AUTO_EXTRUSION, MK_FDTD_AUTO_MESH,
    MK_FDTD_AUTO_SHEET
};

typedef struct {
    int kind, material, priority;
    double lo[3], hi[3];         /* box limits, extrusion z limits, or sheet lo[2] */
    mk_poly2_set polygon;
    double unit;                 /* metres per integer polygon coordinate */
    const double *vertices;      /* xyz triples, metres */
    const int *triangles;
    int nv, nt;
} mk_fdtd_auto_shape;

typedef struct {
    const mk_fdtd_auto_shape *shape;
    double lo[3], hi[3], tol[3]; /* tol: what coordinates given in single precision may be off by (mk_fdtd_auto_tol_) */
    mk_bvh tree;
    mk_wind wind;
    size_t ntri;
    double (*foot)[3][2];        /* disjoint CCW triangles tiling a filled polygon */
} mk_fdtd_auto_item;

typedef struct {
    size_t n;
    mk_fdtd_auto_item *item;
} mk_fdtd_auto_geom;

static inline void mk_fdtd_auto_geom_free(mk_fdtd_auto_geom *g)
{
    if (!g) return;
    for (size_t i=0;i<g->n;i++) {
        mk_wind_free(&g->item[i].wind);
        mk_bvh_free(&g->item[i].tree);
        free(g->item[i].foot);
    }
    free(g->item);
    *g=(mk_fdtd_auto_geom){0};
}

static inline void mk_fdtd_auto_xy_(const mk_fdtd_auto_shape *s,size_t i,double p[2])
{
    if (s->kind==MK_FDTD_AUTO_BOX) {
        p[0]=(i==1 || i==2) ? s->hi[0] : s->lo[0];
        p[1]=i>=2 ? s->hi[1] : s->lo[1];
    } else {
        p[0]=(double)s->polygon.p[i].x*s->unit;
#if defined(MK_MUTATE) && MK_MUTATE == 3008
        p[1]=(double)s->polygon.p[i].y; /* lose the drawing unit on one axis */
#else
        p[1]=(double)s->polygon.p[i].y*s->unit;
#endif
    }
}

/* Geometry and grid queries both operate on the same physical, binary64
   vertices. Rounding a Yee midpoint to the polygon's integer grid would
   move a query by as much as half the drawing unit. */
static inline int mk_fdtd_auto_in_poly_(const mk_fdtd_auto_shape *s,double x,double y)
{
    const double p[2]={x,y};
    int odd=0;
    size_t start=0;
    for (size_t r=0;r<s->polygon.nr;r++) {
        size_t end=s->polygon.end[r];
        double a[2];
        mk_fdtd_auto_xy_(s,end-1,a);
        for (size_t i=start;i<end;i++) {
            double b[2];
            mk_fdtd_auto_xy_(s,i,b);
            if (y>=fmin(a[1],b[1]) && y<=fmax(a[1],b[1])) {
                int side=mk_orient2(a,b,p);
                if (!side && x>=fmin(a[0],b[0]) && x<=fmax(a[0],b[0]))
                    return MK_POLY2_BOUNDARY;
                if ((a[1]<=y && y<b[1] && side>0) ||
                    (b[1]<=y && y<a[1] && side<0)) odd^=1;
            }
            a[0]=b[0]; a[1]=b[1];
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3000
        if (odd) break; /* ignore subsequent hole contours */
#endif
        start=end;
    }
    return odd ? MK_POLY2_INSIDE : MK_POLY2_OUTSIDE;
}

static inline int mk_fdtd_auto_inside_xy_(const mk_fdtd_auto_shape *s,double x,double y)
{
    return mk_fdtd_auto_in_poly_(s,x,y)!=MK_POLY2_OUTSIDE;
}

static inline int mk_fdtd_auto_on_mesh_(const mk_fdtd_auto_item *it,const double p[3]);

static inline int mk_fdtd_auto_contains_(const mk_fdtd_auto_item *it,const double p[3],int closed)
{
    const mk_fdtd_auto_shape *s=it->shape;
    for (int d=0;d<3;d++)
        if (!(p[d]>=it->lo[d] && p[d]<=it->hi[d])) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3001
    (void)closed;
    if (s->kind==MK_FDTD_AUTO_MESH) return 1; /* use the enclosing box */
#else
    if (s->kind==MK_FDTD_AUTO_MESH) {
        int in=mk_wind_inside(&it->wind,p);
#if defined(MK_MUTATE) && MK_MUTATE == 3019
        (void)closed;
        return in; /* omit exact edge and vertex ties where solid angle alone is ambiguous */
#else
        return in || (closed && mk_fdtd_auto_on_mesh_(it,p));
#endif
    }
#endif
    return s->kind==MK_FDTD_AUTO_BOX || mk_fdtd_auto_inside_xy_(s,p[0],p[1]);
}

static inline int mk_fdtd_auto_material_at(const mk_fdtd_auto_geom *g,const double p[3],int background)
{
    const mk_fdtd_auto_shape *best=NULL;
    for (size_t i=0;i<g->n;i++) {
        const mk_fdtd_auto_shape *s=g->item[i].shape;
        if (s->kind==MK_FDTD_AUTO_SHEET || !mk_fdtd_auto_contains_(g->item+i,p,1)) continue;
        /* At an exact shared boundary of two equally ranked volumes, take
           the smaller material index so reordering shapes preserves the tag. */
#if defined(MK_MUTATE) && MK_MUTATE == 3002
        if (!best || s->priority<best->priority)
#else
        if (!best || s->priority>best->priority ||
            (s->priority==best->priority && s->material<best->material))
#endif
            best=s;
    }
    return best ? best->material : background;
}

static inline int mk_fdtd_auto_pec_at(const mk_fdtd_auto_geom *g,int axis,const double p[3])
{
#if defined(MK_MUTATE) && MK_MUTATE == 3003
    if (axis<0 || axis>2) return 0; /* remove normal electric components too */
#else
    if (axis!=0 && axis!=1) return 0;
#endif
    const mk_fdtd_auto_shape *sheet=NULL;
    for (size_t i=0;i<g->n;i++) {
        const mk_fdtd_auto_shape *s=g->item[i].shape;
        if (s->kind==MK_FDTD_AUTO_SHEET && (!sheet || s->priority>sheet->priority) &&
            mk_fdtd_auto_contains_(g->item+i,p,1)) sheet=s;
    }
    if (!sheet) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 3004
    for (size_t i=0;i<g->n;i++) {
        const mk_fdtd_auto_shape *s=g->item[i].shape;
        if (s->kind!=MK_FDTD_AUTO_SHEET && s->priority>sheet->priority &&
            mk_fdtd_auto_contains_(g->item+i,p,1)) return 0;
    }
#endif
    return 1;
}

/* The first crossing pair of triangles of a mesh, as mk_bvh_crossings counts
   them, and a point where they cross. 1, 0 without one, -1 without memory. */
static inline int mk_fdtd_auto_crossing_(const mk_bvh *b,int pair[2],double at[3])
{
    int first=INT_MAX,bad=0;
    MK_OMP_(omp parallel if(b->nt>4096))
    {
        int cap=64,*buf=malloc((size_t)cap*sizeof *buf);
        if (!buf) {
            MK_OMP_(omp atomic write)
            bad=1;
        }
        MK_OMP_(omp for schedule(dynamic,256))
        for (int t=0;t<b->nt;t++) {
            int best;
            MK_OMP_(omp atomic read)
            best=first;
            if (!buf || t>best) continue;
            mk_aabb box; mk_tri_box_(b->V,b->T,t,&box);
            int n=mk_bvh_box(b,&box,buf,cap);
            if (n>cap) {
                int *grown=realloc(buf,(size_t)n*sizeof *grown);
                if (!grown) {
                    MK_OMP_(omp atomic write)
                    bad=1;
                    continue;
                }
                buf=grown; cap=n; n=mk_bvh_box(b,&box,buf,cap);
            }
            for (int i=0;i<n;i++) if (buf[i]>t && mk_tri_cross(b->V,b->T+3*(size_t)t,b->T+3*(size_t)buf[i])) {
                MK_OMP_(omp critical(mk_fdtd_auto_crossing_))
                if (t<first || (t==first && buf[i]<pair[1])) {
                    pair[0]=t; pair[1]=buf[i];
                    MK_OMP_(omp atomic write)
                    first=t;
                }
            }
        }
        free(buf);
    }
    if (bad) return -1;
    if (first==INT_MAX) return 0;
    for (int side=0;side<2;side++) for (int k=0;k<3;k++) {
        const int *x=b->T+3*(size_t)pair[side],*y=b->T+3*(size_t)pair[!side];
        const double *p=b->V+3*(size_t)x[k],*q=b->V+3*(size_t)x[(k+1)%3],*o=b->V+3*(size_t)y[0];
        if (!mk_seg_tri_strict(p,q,o,b->V+3*(size_t)y[1],b->V+3*(size_t)y[2])) continue;
        double n[3],e[2][3],dp=0,dq=0;
        for (int j=0;j<3;j++) for (int u=0;u<2;u++) e[u][j]=b->V[3*(size_t)y[u+1]+(size_t)j]-o[j];
        for (int j=0;j<3;j++) {
            n[j]=e[0][(j+1)%3]*e[1][(j+2)%3]-e[0][(j+2)%3]*e[1][(j+1)%3];
            dp+=n[j]*(p[j]-o[j]); dq+=n[j]*(q[j]-o[j]);
        }
        for (int j=0;j<3;j++) at[j]=dp!=dq?p[j]+dp/(dp-dq)*(q[j]-p[j]):p[j];
        return 1;
    }
    return 1;
}

static inline const char *mk_fdtd_auto_prepare_(mk_fdtd_auto_item *it,const mk_fdtd_auto_shape *s,size_t id)
{
    mk_aabb b;
    mk_aabb_empty(&b);
    it->shape=s;
    if (s->kind==MK_FDTD_AUTO_BOX) {
        for (int d=0;d<3;d++) {
            if (!isfinite(s->lo[d]) || !isfinite(s->hi[d]) || !(s->lo[d]<s->hi[d]))
                return "invalid box limits";
            b.lo[d]=s->lo[d]; b.hi[d]=s->hi[d];
        }
    } else if (s->kind==MK_FDTD_AUTO_EXTRUSION || s->kind==MK_FDTD_AUTO_SHEET) {
        if (!isfinite(s->unit) || !(s->unit>0) || !isfinite(s->lo[2]) ||
            (s->kind==MK_FDTD_AUTO_EXTRUSION && (!isfinite(s->hi[2]) || !(s->lo[2]<s->hi[2]))) ||
            !mk_p2_valid(s->polygon) || !s->polygon.nr || s->polygon.n>INT_MAX/6)
            return "invalid polygon, height or drawing unit";
        size_t start=0;
        for (size_t r=0;r<s->polygon.nr;r++) {
            size_t end=s->polygon.end[r];
            if (end-start<3) return "a polygon contour needs three vertices";
            for (size_t i=start;i<end;i++) {
                double p[3]={0},q[2];
                mk_fdtd_auto_xy_(s,i,p);
                mk_fdtd_auto_xy_(s,i+1==end?start:i+1,q);
                if (!isfinite(p[0]) || !isfinite(p[1]) || (p[0]==q[0] && p[1]==q[1]))
                    return "unrepresentable polygon edge";
                mk_aabb_add(&b,p);
            }
            start=end;
        }
        /* This is the same closed, possibly multi-ring input admitted by
           the constrained planar mesher; proper crossings must be split. */
        mk_poly2_mesh mesh={0};
        int rc=mk_poly2_triangulate(s->polygon,0.0,&mesh);
        it->ntri=mesh.nt;
        if (!rc && mesh.nt) {
            if (mesh.nt>SIZE_MAX/sizeof *it->foot || !(it->foot=malloc(mesh.nt*sizeof *it->foot))) rc=-1;
            for (size_t t=0;t<mesh.nt && !rc;t++) {
                for (int j=0;j<3;j++) {
                    mk_poly2_q v=mesh.p[mesh.tri[t][j]];
                    it->foot[t][j][0]=mk_poly2_coord(v,0)*s->unit;
                    it->foot[t][j][1]=mk_poly2_coord(v,1)*s->unit;
                }
                if (mk_orient2(it->foot[t][0],it->foot[t][1],it->foot[t][2])!=1) rc=-1;
            }
        }
        mk_poly2_mesh_free(&mesh);
#if defined(MK_MUTATE) && MK_MUTATE == 3012
        (void)rc; /* accept a self-crossing unsplit contour */
#else
        if (rc!=0 || !it->ntri) return "invalid, unrepresentable or empty polygon interior";
#endif
        b.lo[2]=s->lo[2]; b.hi[2]=s->kind==MK_FDTD_AUTO_SHEET?s->lo[2]:s->hi[2];
    } else if (s->kind==MK_FDTD_AUTO_MESH) {
        if (s->nv<3 || s->nt<1 || s->nt>INT_MAX/6 || !s->vertices || !s->triangles)
            return "invalid indexed triangle mesh";
        for (size_t i=0;i<(size_t)s->nv;i++) {
            const double *p=s->vertices+3*i;
            if (!isfinite(p[0]) || !isfinite(p[1]) || !isfinite(p[2])) return "nonfinite mesh vertex";
            mk_aabb_add(&b,p);
        }
        for (size_t i=0;i<(size_t)s->nt;i++) {
            const int *v=s->triangles+3*i;
            for (int c=0;c<3;c++) if (v[c]<0 || v[c]>=s->nv) return "invalid mesh vertex index";
            if (mk_tri_flat_(s->vertices+3*(size_t)v[0],s->vertices+3*(size_t)v[1],
                             s->vertices+3*(size_t)v[2])) return "degenerate mesh triangle";
        }
        int *nb=malloc(3*(size_t)s->nt*sizeof *nb);
        if (!nb) return "out of memory checking mesh closure";
        int rc=mk_cut_nbrs_(s->triangles,s->nt,s->nv,nb);
        free(nb);
#if defined(MK_MUTATE) && MK_MUTATE == 3005
        if (rc==1) return "out of memory checking mesh closure";
#else
        if (rc) return rc==1?"out of memory checking mesh closure":
                             "open or inconsistently wound mesh: ambiguous winding";
#endif
        if (mk_bvh_build(&it->tree,s->vertices,s->triangles,s->nt)<0 ||
            mk_wind_build(&it->wind,&it->tree)<0) return "cannot build mesh winding tree";
        int pair[2]; double at[3]={0};
        rc=mk_fdtd_auto_crossing_(&it->tree,pair,at);
#if defined(MK_MUTATE) && MK_MUTATE == 3075
        pair[0]=pair[1]=0; /* the triangles are not told */
#endif
        if (rc<0) return "out of memory checking a mesh for crossings";
        if (rc) return mk_fdtd_auto_say_("shape %zu: self-crossing mesh, triangles %d and %d at (%.9g, %.9g, %.9g) m",
                                         id,pair[0],pair[1],at[0],at[1],at[2]);
    } else return "unknown shape kind";
    for (int d=0;d<3;d++) { it->lo[d]=b.lo[d]; it->hi[d]=b.hi[d]; }
    return NULL;
}

typedef struct { double a[2],b[2]; } mk_fdtd_auto_seg_;

static inline size_t mk_fdtd_auto_edges_(const mk_fdtd_auto_shape *s)
{
    return s->kind==MK_FDTD_AUTO_BOX ? 4 : s->polygon.n;
}

static inline mk_fdtd_auto_seg_ mk_fdtd_auto_edge_(const mk_fdtd_auto_shape *s,size_t i)
{
    size_t next;
    if (s->kind==MK_FDTD_AUTO_BOX) next=(i+1)%4;
    else {
        size_t lo=0,hi=s->polygon.nr;
        while (lo<hi) {
            size_t m=lo+(hi-lo)/2;
            if (i<s->polygon.end[m]) hi=m; else lo=m+1;
        }
        next=i+1==s->polygon.end[lo]?(lo?s->polygon.end[lo-1]:0):i+1;
    }
    mk_fdtd_auto_seg_ e;
    mk_fdtd_auto_xy_(s,i,e.a); mk_fdtd_auto_xy_(s,next,e.b);
    return e;
}

static inline void mk_fdtd_auto_foot_(const mk_fdtd_auto_item *it,size_t t,double h[3][2])
{
    if (it->shape->kind==MK_FDTD_AUTO_BOX) {
        mk_fdtd_auto_xy_(it->shape,0,h[0]);
        mk_fdtd_auto_xy_(it->shape,t+1,h[1]);
        mk_fdtd_auto_xy_(it->shape,t+2,h[2]);
    } else memcpy(h,it->foot[t],sizeof *it->foot);
}

/* Two filled convex triangles have positive common area exactly when no
   directed side separates them. Equality alone is a shared boundary. */
static inline int mk_fdtd_auto_separated_(double a[3][2],double b[3][2])
{
    for (int i=0;i<3;i++) {
        int j=(i+1)%3;
        if (mk_orient2(a[i],a[j],b[0])<=0 && mk_orient2(a[i],a[j],b[1])<=0 &&
            mk_orient2(a[i],a[j],b[2])<=0) return 1;
    }
    return 0;
}

static inline int mk_fdtd_auto_footprints_(const mk_fdtd_auto_item *a,const mk_fdtd_auto_item *b)
{
    size_t na=a->shape->kind==MK_FDTD_AUTO_BOX?2:a->ntri;
    size_t nb=b->shape->kind==MK_FDTD_AUTO_BOX?2:b->ntri;
    for (size_t i=0;i<na;i++) {
        double x[3][2]; mk_fdtd_auto_foot_(a,i,x);
        for (size_t j=0;j<nb;j++) {
            double y[3][2]; mk_fdtd_auto_foot_(b,j,y);
#if defined(MK_MUTATE) && MK_MUTATE == 3015
            if (!mk_fdtd_auto_separated_(x,y)) return 1; /* lose the other footprint's axes */
#else
            if (!mk_fdtd_auto_separated_(x,y) && !mk_fdtd_auto_separated_(y,x)) return 1;
#endif
        }
    }
    return 0;
}

static inline size_t mk_fdtd_auto_facets_(const mk_fdtd_auto_shape *s)
{
    return s->kind==MK_FDTD_AUTO_MESH ? (size_t)s->nt : 2*mk_fdtd_auto_edges_(s);
}

/* Only height-changing facets are needed from prisms. Their cap heights
   are already events. Both triangles of every vertical rectangle are used. */
static inline void mk_fdtd_auto_facet_(const mk_fdtd_auto_shape *s,size_t t,double v[3][3])
{
    if (s->kind==MK_FDTD_AUTO_MESH) {
        for (int j=0;j<3;j++) {
            const double *p=s->vertices+3*(size_t)s->triangles[3*t+(size_t)j];
            memcpy(v[j],p,3*sizeof(double));
        }
    } else {
        mk_fdtd_auto_seg_ e=mk_fdtd_auto_edge_(s,t/2);
        const double *mid=t%2?e.a:e.b;
        v[0][0]=e.a[0]; v[0][1]=e.a[1]; v[0][2]=s->lo[2];
        v[1][0]=mid[0]; v[1][1]=mid[1]; v[1][2]=t%2?s->hi[2]:s->lo[2];
        v[2][0]=e.b[0]; v[2][1]=e.b[1]; v[2][2]=s->hi[2];
    }
}

static inline int mk_fdtd_auto_add_height_(double *out,size_t *n,double z,double low,double high)
{
    if (z>low && z<high) {
        if (*n>=SIZE_MAX/sizeof(double)) return 0;
        if (out) out[*n]=z;
        ++*n;
    }
    return 1;
}

/* Signed volume on the facet's plane. A ray ending exactly at an existing
   vertex contributes no additional sweep height. Treating roundoff there
   as an interior hit produces a fictitious slab between adjoining solids. */
static inline long double mk_fdtd_auto_side3_(const double a[3],const double b[3],
                                              const double c[3],const double p[3])
{
    const double *v[4]={a,b,c,p};
    long double x[3][3];
    for (int j=0;j<3;j++)
        for (int k=0;k<3;k++) x[j][k]=(long double)v[j+1][k]-(long double)a[k];
    long double pos=0,neg=0,mag=0;
    for (int k=0;k<3;k++) {
        int u=(k+1)%3,w=(k+2)%3;
        long double l=x[0][k]*x[1][u]*x[2][w],r=x[0][k]*x[1][w]*x[2][u];
        pos+=l; neg+=r; mag+=fabsl(l)+fabsl(r);
    }
    long double d=pos-neg;
    if (!mag || fabsl(d)>64*LDBL_EPSILON*mag) return d;
#if defined(MK_MUTATE) && MK_MUTATE == 3018
    return d; /* lose the small volume when the rounded products cancel */
#endif
    int exponent[3]={0},bits=0;
    for (int k=0;k<3;k++) {
        int low=INT_MAX,high=INT_MIN;
        for (int j=0;j<4;j++) if (v[j][k]!=0) {
            int e=mk_cut_lowbit_(v[j][k]),h=ilogb(fabs(v[j][k]));
            if (e<low) low=e;
            if (h>high) high=h;
        }
        if (low==INT_MAX) return 0;
        if (high-low>1022) return d;
        bits+=high-low+2; exponent[k]=low;
    }
    if (bits+4>32*MK_P2_DIGITS) return d;
    mk_poly2_z e[3][3];
    for (int k=0;k<3;k++) {
        mk_poly2_z origin=mk_cut_integer_(a[k],exponent[k]);
        for (int j=0;j<3;j++)
            e[j][k]=mk_p2_sub(mk_cut_integer_(v[j+1][k],exponent[k]),origin);
    }
    mk_poly2_z exact=mk_p2_i(0);
    for (int k=0;k<3;k++) {
        int u=(k+1)%3,w=(k+2)%3;
        mk_poly2_z minor=mk_p2_cross(e[1][u],e[1][w],e[2][u],e[2][w]);
        exact=mk_p2_add(exact,mk_p2_mul(e[0][k],minor));
    }
    long double value=0;
    for (int j=mk_p2_len(exact);j-- >0;) value=ldexpl(value,32)+(long double)exact.d[j];
    value=ldexpl(value,exponent[0]+exponent[1]+exponent[2]);
    return exact.n<0?-value:value;
}

/* A sample coinciding with a closed facet belongs to its material. Exact
   points at mesh edges and vertices need this separate test since their
   solid angle need not be one half. The box search allocates no scratch. */
static inline int mk_fdtd_auto_on_(const mk_bvh *tree,const double p[3])
{
    int stack[MK_BVH_STACK],top=0;
    if (tree->nt) stack[top++]=0;
    while (top) {
        const mk_bvh_node *node=&tree->node[stack[--top]];
        int meet=1;
        for (int k=0;k<3;k++) meet&=node->box.lo[k]<=p[k] && p[k]<=node->box.hi[k];
        if (!meet) continue;
        if (!node->count) {
            if (top+2<=MK_BVH_STACK) { stack[top++]=node->first; stack[top++]=node->first+1; }
            continue;
        }
        for (int j=node->first;j<node->first+node->count;j++) {
            const int *f=tree->T+3*(size_t)tree->tri[j];
            const double *a=tree->V+3*(size_t)f[0],*b=tree->V+3*(size_t)f[1],*c=tree->V+3*(size_t)f[2];
            mk_aabb box; mk_tri_box_(tree->V,tree->T,tree->tri[j],&box);
            for (int k=0;k<3;k++) meet&=box.lo[k]<=p[k] && p[k]<=box.hi[k];
            if (!meet) { meet=1; continue; }
            if (mk_fdtd_auto_side3_(a,b,c,p)!=0) continue;
            for (int k=0;k<3;k++) {
                int u=(k+1)%3,v=(k+2)%3;
                double x[2]={a[u],a[v]},y[2]={b[u],b[v]},z[2]={c[u],c[v]},q[2]={p[u],p[v]};
                int dir=mk_orient2(x,y,z);
                if (!dir) continue;
                if (dir*mk_orient2(x,y,q)>=0 && dir*mk_orient2(y,z,q)>=0 && dir*mk_orient2(z,x,q)>=0) return 1;
                break;
            }
        }
    }
    return 0;
}
static inline int mk_fdtd_auto_on_mesh_(const mk_fdtd_auto_item *it,const double p[3])
{
    return mk_fdtd_auto_on_(&it->tree,p);
}

static inline int mk_fdtd_auto_cmp_(const void *a,const void *b)
{
    double x=*(const double *)a,y=*(const double *)b;
    return (x>y)-(x<y);
}

/* Interpolating from the same end on both triangles keeps a shared cut
   vertex identical even though the original directed edges are opposite. */
static inline void mk_fdtd_auto_cut_xy_(const double p[3],const double q[3],double z,double xy[2])
{
    const double *l=p[2]<q[2]?p:q,*h=p[2]<q[2]?q:p;
    long double t=((long double)z-(long double)l[2])/((long double)h[2]-(long double)l[2]);
#if defined(MK_MUTATE) && MK_MUTATE == 3009
    t=0.5L; /* slice every edge at its centre */
#endif
    for (int k=0;k<2;k++) xy[k]=(double)((long double)l[k]+t*((long double)h[k]-(long double)l[k]));
}

static inline size_t mk_fdtd_auto_slice_(const mk_fdtd_auto_shape *s,double z,mk_fdtd_auto_seg_ *out)
{
    if (s->kind!=MK_FDTD_AUTO_MESH) {
        size_t n=mk_fdtd_auto_edges_(s);
        for (size_t i=0;i<n;i++) out[i]=mk_fdtd_auto_edge_(s,i);
        return n;
    }
    size_t n=0;
    for (int t=0;t<s->nt;t++) {
        const int *idx=s->triangles+3*(size_t)t;
        const double *v[3];
        for (int k=0;k<3;k++) v[k]=s->vertices+3*(size_t)idx[k];
        if (v[0][2]==z && v[1][2]==z && v[2][2]==z) {
#if defined(MK_MUTATE) && MK_MUTATE == 3010
            continue; /* discard the boundary of a coplanar face */
#endif
            for (int k=0;k<3;k++) {
                memcpy(out[n].a,v[k],2*sizeof(double));
                memcpy(out[n++].b,v[(k+1)%3],2*sizeof(double));
            }
            continue;
        }
        double xy[3][2]; int m=0;
        for (int k=0;k<3;k++) {
            const double *p=v[k],*q=v[(k+1)%3];
            if (p[2]==z) memcpy(xy[m++],p,2*sizeof(double));
            else if ((p[2]<z && q[2]>z) || (q[2]<z && p[2]>z))
                mk_fdtd_auto_cut_xy_(p,q,z,xy[m++]);
        }
        if (m==2) {
            memcpy(out[n].a,xy[0],2*sizeof(double));
            memcpy(out[n++].b,xy[1],2*sizeof(double));
        }
    }
    return n;
}

static inline int mk_fdtd_auto_cross_y_(const mk_fdtd_auto_seg_ *a,const mk_fdtd_auto_seg_ *b,double *y)
{
    if (mk_orient2(a->a,a->b,b->a)*mk_orient2(a->a,a->b,b->b)>=0 ||
        mk_orient2(b->a,b->b,a->a)*mk_orient2(b->a,b->b,a->b)>=0) return 0;
    long double ax=(long double)a->b[0]-(long double)a->a[0],ay=(long double)a->b[1]-(long double)a->a[1];
    long double bx=(long double)b->b[0]-(long double)b->a[0],by=(long double)b->b[1]-(long double)b->a[1];
    long double dx=(long double)b->a[0]-(long double)a->a[0],dy=(long double)b->a[1]-(long double)a->a[1];
    *y=(double)((long double)a->a[1]+ay*((dx*by-dy*bx)/(ax*by-ay*bx)));
    return 1;
}

static inline int mk_fdtd_auto_on_horizontal_(const mk_fdtd_auto_shape *s,const double p[3])
{
    if (s->kind!=MK_FDTD_AUTO_MESH) return 0;
    for (int t=0;t<s->nt;t++) {
        const int *v=s->triangles+3*(size_t)t;
        const double *a=s->vertices+3*(size_t)v[0],*b=s->vertices+3*(size_t)v[1],*c=s->vertices+3*(size_t)v[2];
        if (a[2]!=p[2] || b[2]!=p[2] || c[2]!=p[2]) continue;
        int i=mk_orient2(a,b,p),j=mk_orient2(b,c,p),k=mk_orient2(c,a,p);
        if ((i>=0 && j>=0 && k>=0) || (i<=0 && j<=0 && k<=0)) return 1;
    }
    return 0;
}

typedef struct {
    mk_fdtd_auto_seg_ *seg;
    double *x,*y;
} mk_fdtd_auto_slice_work_;

static inline int mk_fdtd_auto_section_(const mk_fdtd_auto_item *a,const mk_fdtd_auto_item *b,
                                        double z,mk_fdtd_auto_slice_work_ *w)
{
    size_t na=mk_fdtd_auto_slice_(a->shape,z,w->seg);
    size_t nb=mk_fdtd_auto_slice_(b->shape,z,w->seg+na),ns=na+nb,ny=0;
    if (!na || !nb) return 0;
    double low=fmax(a->lo[1],b->lo[1]),high=fmin(a->hi[1],b->hi[1]);
    w->y[ny++]=low; w->y[ny++]=high;
    for (size_t i=0;i<ns;i++) {
        mk_fdtd_auto_add_height_(w->y,&ny,w->seg[i].a[1],low,high);
        mk_fdtd_auto_add_height_(w->y,&ny,w->seg[i].b[1],low,high);
    }
    for (size_t i=0;i<na;i++) for (size_t j=na;j<ns;j++) {
        double y;
        if (!mk_fdtd_auto_cross_y_(w->seg+i,w->seg+j,&y)) continue;
        if (!mk_fdtd_auto_add_height_(w->y,&ny,y,low,high)) return -1;
    }
    qsort(w->y,ny,sizeof(double),mk_fdtd_auto_cmp_);
    double xmin=fmax(a->lo[0],b->lo[0]),xmax=fmin(a->hi[0],b->hi[0]);
    for (size_t j=1;j<ny;j++) {
        double y=0.5*w->y[j-1]+0.5*w->y[j];
        if (!(w->y[j-1]<y && y<w->y[j])) continue;
        size_t nx=0;
        w->x[nx++]=xmin; w->x[nx++]=xmax;
        for (size_t i=0;i<ns;i++) {
            const double *p=w->seg[i].a,*q=w->seg[i].b;
            if ((p[1]<y && y<q[1]) || (q[1]<y && y<p[1])) {
                long double t=((long double)y-(long double)p[1])/((long double)q[1]-(long double)p[1]);
                double x=(double)((long double)p[0]+t*((long double)q[0]-(long double)p[0]));
                mk_fdtd_auto_add_height_(w->x,&nx,x,xmin,xmax);
            }
        }
        qsort(w->x,nx,sizeof(double),mk_fdtd_auto_cmp_);
        for (size_t k=1;k<nx;k++) {
            double p[3]={0.5*w->x[k-1]+0.5*w->x[k],y,z};
            if (!(w->x[k-1]<p[0] && p[0]<w->x[k])) continue;
            if (mk_fdtd_auto_contains_(a,p,0) && mk_fdtd_auto_contains_(b,p,0) &&
                !mk_fdtd_auto_on_horizontal_(a->shape,p) && !mk_fdtd_auto_on_horizontal_(b->shape,p)) return 1;
        }
    }
    return 0;
}

/* A volume's closed surface: a mesh's own, or a prism's triangulated here. */
typedef struct {
    const double *v; const int *t;      /* xyz triples and corners */
    int nt,nparts,out;                  /* separate closed pieces; out -1: the triangles face in */
    int *nb,*part,*first;               /* triangle across edge k, piece of a triangle, a triangle of a piece */
    const mk_bvh *tree;
    mk_bvh own; double *v_; int *t_;
} mk_fdtd_auto_hull_;
static inline void mk_fdtd_auto_hull_free_(mk_fdtd_auto_hull_ *h)
{
    free(h->nb); free(h->part); free(h->first); free(h->v_); free(h->t_); mk_bvh_free(&h->own);
    *h=(mk_fdtd_auto_hull_){0};
}

typedef struct { double a[4]; int corner; } mk_fdtd_auto_side_; /* an edge of a footprint's triangle, its lower end first */
static inline int mk_fdtd_auto_sides_(const void *pa,const void *pb)
{
    const mk_fdtd_auto_side_ *x=pa,*y=pb;
    for (int k=0;k<4;k++) if (x->a[k]!=y->a[k]) return x->a[k]<y->a[k]?-1:1;
    return (x->corner>y->corner)-(x->corner<y->corner);
}
static inline int mk_fdtd_auto_root_(int *up,int i) { while (up[i]!=i) i=up[i]=up[up[i]]; return i; }

/* Corners of the footprint's triangles are one vertex when triangles round them share edges: where two contours only
   touch at a point the vertices stay apart, and so do the vertical edges above them. */
static inline int mk_fdtd_auto_prism_(mk_fdtd_auto_hull_ *h,const mk_fdtd_auto_item *it)
{
    const size_t nf=it->shape->kind==MK_FDTD_AUTO_BOX?2:it->ntri,nc=3*nf;
    if (nf>(size_t)INT_MAX/24) return 0;
    mk_fdtd_auto_side_ *e=malloc(nc*sizeof *e);
    int *id=malloc(nc*sizeof *id),ok=0,nt=0;
    h->v_=malloc(6*nc*sizeof(double)); h->t_=malloc(3*(2*nf+2*nc)*sizeof(int));
    if (!e || !id || !h->v_ || !h->t_) goto finish;
    for (size_t t=0;t<nf;t++) {
        double p[3][2]; mk_fdtd_auto_foot_(it,t,p);
        for (int k=0;k<3;k++) {
            const double *a=p[k],*b=p[(k+1)%3];
            int turned=a[0]>b[0] || (a[0]==b[0] && a[1]>b[1]);
            if (turned) { const double *c=a; a=b; b=c; }
            size_t c=3*t+(size_t)k;
            e[c]=(mk_fdtd_auto_side_){{a[0]+0.0,a[1]+0.0,b[0]+0.0,b[1]+0.0},(int)c}; /* -0 is 0 */ id[c]=(int)c;
            for (int top=0;top<2;top++) {
                double *v=h->v_+3*(c+(top?nc:0));
                v[0]=p[k][0]; v[1]=p[k][1]; v[2]=top?it->hi[2]:it->lo[2];
            }
        }
    }
    qsort(e,nc,sizeof *e,mk_fdtd_auto_sides_);
    for (size_t i=0;i+1<nc;i++) if (!memcmp(e[i].a,e[i+1].a,sizeof e[i].a)) { /* two triangles run an edge opposite ways */
        int a=e[i].corner,b=e[i+1].corner,na=a/3*3+(a+1)%3,nb=b/3*3+(b+1)%3;
        id[mk_fdtd_auto_root_(id,a)]=mk_fdtd_auto_root_(id,nb); id[mk_fdtd_auto_root_(id,na)]=mk_fdtd_auto_root_(id,b);
    }
    for (size_t c=0;c<nc;c++) (void)mk_fdtd_auto_root_(id,(int)c);
    for (size_t i=0;i<nc;i++) {
        int c=e[i].corner,a=mk_fdtd_auto_root_(id,c),b=mk_fdtd_auto_root_(id,c/3*3+(c+1)%3),up=(int)nc;
        if ((i && !memcmp(e[i].a,e[i-1].a,sizeof e[i].a)) || (i+1<nc && !memcmp(e[i].a,e[i+1].a,sizeof e[i].a))) continue;
        int wall[6]={a,b,b+up,a,b+up,a+up};
        memcpy(h->t_+3*nt,wall,sizeof wall); nt+=2;
    }
    for (int t=0;t<(int)nf;t++) {
        int a=mk_fdtd_auto_root_(id,3*t),b=mk_fdtd_auto_root_(id,3*t+1),c=mk_fdtd_auto_root_(id,3*t+2),up=(int)nc,cap[6]={c,b,a,a+up,b+up,c+up};
        memcpy(h->t_+3*nt,cap,sizeof cap); nt+=2;
    }
    h->v=h->v_; h->t=h->t_; h->nt=nt; h->out=1;
    ok=mk_bvh_build(&h->own,h->v,h->t,nt)>=0;
    h->tree=&h->own;
finish:
    free(e); free(id);
    return ok;
}

static inline int mk_fdtd_auto_hull_make_(mk_fdtd_auto_hull_ *h,const mk_fdtd_auto_item *it)
{
    if (h->nb) return 1;
    int nv=it->shape->nv,n=0;
    if (it->shape->kind==MK_FDTD_AUTO_MESH) {
        long double volume=0;
        h->v=it->shape->vertices; h->t=it->shape->triangles; h->nt=it->shape->nt; h->tree=&it->tree;
        for (size_t t=0;t<(size_t)h->nt;t++) {
            long double p[3][3];
            for (int k=0;k<3;k++) for (int a=0;a<3;a++) p[k][a]=(long double)h->v[3*(size_t)h->t[3*t+(size_t)k]+(size_t)a]-(long double)it->lo[a];
            volume+=p[0][0]*(p[1][1]*p[2][2]-p[1][2]*p[2][1])-p[0][1]*(p[1][0]*p[2][2]-p[1][2]*p[2][0])+p[0][2]*(p[1][0]*p[2][1]-p[1][1]*p[2][0]);
        }
        h->out=volume<0?-1:1;
    } else {
        if (!mk_fdtd_auto_prism_(h,it)) return 0;
        nv=(int)(6*(it->shape->kind==MK_FDTD_AUTO_BOX?2:it->ntri));
    }
    h->nb=malloc(3*(size_t)h->nt*sizeof(int)); h->part=malloc((size_t)h->nt*sizeof(int)); h->first=malloc((size_t)h->nt*sizeof(int));
    if (!h->nb || !h->part || !h->first || mk_cut_nbrs_(h->t,h->nt,nv,h->nb)) { free(h->nb); h->nb=NULL; return 0; }
    for (int t=0;t<h->nt;t++) h->part[t]=t;
    for (int t=0;t<h->nt;t++) for (int k=0;k<3;k++) {
        int a=mk_fdtd_auto_root_(h->part,t),b=mk_fdtd_auto_root_(h->part,h->nb[3*(size_t)t+(size_t)k]);
        h->part[a>b?a:b]=a>b?b:a;
    }
    for (int t=0;t<h->nt;t++) { /* a piece's lowest triangle is its root */
        int r=h->part[t]=h->part[t]==t?t:h->part[h->part[t]];
        if (r==t) h->first[n++]=t;
    }
    for (int t=0;t<h->nt;t++) { /* roots to numbers; a triangle's root comes before it */
        int lo=0,hi=n-1,r=h->part[t];
        while (lo<hi) { int m=lo+(hi-lo)/2; if (h->first[m]<r) lo=m+1; else hi=m; }
        h->part[t]=-1-lo;
    }
    for (int t=0;t<h->nt;t++) h->part[t]=-1-h->part[t];
    h->nparts=n;
    return 1;
}

static inline const double *mk_fdtd_auto_corner_(const mk_fdtd_auto_hull_ *h,int t,int k)
{
    return h->v+3*(size_t)h->t[3*(size_t)t+(size_t)k];
}
static inline int mk_fdtd_auto_sign3_(const double *a,const double *b,const double *c,const double *p)
{
    long double d=mk_fdtd_auto_side3_(a,b,c,p);
    return (d>0)-(d<0);
}
/* The plane to draw a triangle in: the axis left out, and whether it then runs counterclockwise (1) or not (-1). */
static inline int mk_fdtd_auto_flatten_(const double *a,const double *b,const double *c,int *drop)
{
    double n[3];
    for (int k=0;k<3;k++) { int u=(k+1)%3,w=(k+2)%3; n[k]=fabs((b[u]-a[u])*(c[w]-a[w])-(b[w]-a[w])*(c[u]-a[u])); }
    int best=n[1]>n[0]?1:0;
    if (n[2]>n[best]) best=2;
    for (int j=0;j<3;j++) {
        int k=(best+j)%3,u=(k+1)%3,w=(k+2)%3,s=mk_orient2((double[]){a[u],a[w]},(double[]){b[u],b[w]},(double[]){c[u],c[w]});
        if (s) { *drop=k; return s; }
    }
    return 0;
}
static inline int mk_fdtd_auto_left_(const double *p,const double *q,const double *x,int drop)
{
    int u=(drop+1)%3,w=(drop+2)%3;
    return mk_orient2((double[]){p[u],p[w]},(double[]){q[u],q[w]},(double[]){x[u],x[w]});
}

/* Directions about the line p to q, as points: b against a counted counterclockwise. 0 the same, 1 under half a turn,
   2 opposite, 3 more. */
static inline int mk_fdtd_auto_turn_(const double *p,const double *q,const double *a,const double *b)
{
    int s=mk_fdtd_auto_sign3_(p,q,a,b),drop;
    if (s) return s>0?1:3;
    s=mk_fdtd_auto_flatten_(p,q,a,&drop);
    return s && s*mk_fdtd_auto_left_(p,q,b,drop)>0?0:2;
}
static inline int mk_fdtd_auto_in_arc_(const double *p,const double *q,const double *x,const double *const arc[2]) /* start included */
{
    int at=mk_fdtd_auto_turn_(p,q,arc[0],x),end=mk_fdtd_auto_turn_(p,q,arc[0],arc[1]);
    if (at!=end) return at<end;
    return (at&1) && mk_fdtd_auto_turn_(p,q,x,arc[1])==1;
}
static inline int mk_fdtd_auto_arcs_(const double *p,const double *q,const double *const a[2],const double *const b[2])
{
    return mk_fdtd_auto_in_arc_(p,q,b[0],a) || mk_fdtd_auto_in_arc_(p,q,a[0],b);
}
/* The solid about edge k of triangle t: from the triangle across the edge counterclockwise to this one. */
static inline void mk_fdtd_auto_wedge_(const mk_fdtd_auto_hull_ *h,int t,int k,int flip,const double *arc[2])
{
    int far_=h->nb[3*(size_t)t+(size_t)k],a=h->t[3*(size_t)t+(size_t)k],b=h->t[3*(size_t)t+(size_t)((k+1)%3)],j=0;
    while (h->t[3*(size_t)far_+(size_t)j]==a || h->t[3*(size_t)far_+(size_t)j]==b) j++;
#if defined(MK_MUTATE) && MK_MUTATE == 3076
    int turned=flip; /* every surface is taken to face out */
#else
    int turned=(h->out<0)!=flip;
#endif
    arc[!turned]=mk_fdtd_auto_corner_(h,t,(k+2)%3); arc[turned]=mk_fdtd_auto_corner_(h,far_,j);
}

/* Two triangles on different planes share a piece of their planes' line that is inside both. Each has a corner alone on
   its side of the other's plane, and the line leaves it through the two sides at that corner; with both corners on the
   positive side, the order of two such points on the line is the sign of the two sides' tetrahedron. s and r: the sides
   of a's corners about b, and of b's about a. */
static inline int mk_fdtd_auto_pierce_(const double *const a[3],const double *const b[3],const int s[3],const int r[3])
{
    const double *p[2][3]; int above[2]={0,0};
    for (int side=0;side<2;side++) {
        const int *v=side?r:s; int alone=-1;
        for (int k=0;k<3;k++) if (v[k] && v[k]*v[(k+1)%3]<=0 && v[k]*v[(k+2)%3]<=0 && (v[(k+1)%3] || v[(k+2)%3])) alone=k;
        if (alone<0) return 0;
        for (int k=0;k<3;k++) p[side][k]=(side?b:a)[(alone+k)%3];
        above[side]=v[alone]>0;
    }
    for (int side=0;side<2;side++) if (!above[side]) { const double *c=p[!side][1]; p[!side][1]=p[!side][2]; p[!side][2]=c; }
    return mk_fdtd_auto_sign3_(p[0][0],p[0][1],p[1][0],p[1][1])<0 && mk_fdtd_auto_sign3_(p[0][0],p[0][2],p[1][2],p[1][0])<0;
}

/* One triangle of each surface: 1 when the solids overlap beside a place where the two meet along a line, else 0, and
   then *met tells whether they do. An area in common is bounded by such lines. The signs are exact. */
static inline int mk_fdtd_auto_meet_(const mk_fdtd_auto_hull_ *ha,int ta,const mk_fdtd_auto_hull_ *hb,int tb,int *met)
{
    const double *a[3],*b[3]; int s[3],r[3],drop;
    for (int k=0;k<3;k++) { a[k]=mk_fdtd_auto_corner_(ha,ta,k); b[k]=mk_fdtd_auto_corner_(hb,tb,k); }
    for (int k=0;k<3;k++) s[k]=mk_fdtd_auto_sign3_(b[0],b[1],b[2],a[k]);
    if (s[0] && s[0]==s[1] && s[1]==s[2]) return 0;
    for (int k=0;k<3;k++) r[k]=mk_fdtd_auto_sign3_(a[0],a[1],a[2],b[k]);
    if (r[0] && r[0]==r[1] && r[1]==r[2]) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 3011 /* omit surfaces that run through each other */
    if (mk_fdtd_auto_pierce_(a,b,s,r)) return 1;
#endif
    for (int side=0;side<2;side++) { /* edges that lie in the other triangle's plane */
        const mk_fdtd_auto_hull_ *h=side?hb:ha,*g=side?ha:hb; const int t=side?tb:ta,*at=side?r:s;
        const double *const *e=side?b:a,*const *f=side?a:b; int turn=0;
        for (int k=0;k<3;k++) {
            const double *p=e[k],*q=e[(k+1)%3],*mine[2],*other[2]={NULL,NULL}; int out=0;
            if (at[k] || at[(k+1)%3]) continue;
            if (!turn) turn=mk_fdtd_auto_flatten_(f[0],f[1],f[2],&drop);
            for (int j=0;j<3;j++) {
                int x=mk_fdtd_auto_left_(p,q,f[j],drop)*turn;
                if (x) other[x>0]=f[j];
                out|=mk_fdtd_auto_left_(f[j],f[(j+1)%3],p,drop)*turn<=0 && mk_fdtd_auto_left_(f[j],f[(j+1)%3],q,drop)*turn<=0;
            }
            if (!out && other[0] && other[1]) { /* the edge runs inside the other triangle: its solid fills half a turn */
                if (g->out<0) { const double *c=other[0]; other[0]=other[1]; other[1]=c; }
                *met=1;
                mk_fdtd_auto_wedge_(h,t,k,0,mine);
#if defined(MK_MUTATE) && MK_MUTATE == 3077
                continue; /* an edge inside a face is no matter */
#endif
                if (mk_fdtd_auto_arcs_(p,q,mine,other)) return 1;
            }
            for (int j=0;j<3 && !side;j++) { /* an edge of each on one line */
                const double *u=f[j],*v=f[(j+1)%3]; int c=0;
                if (mk_fdtd_auto_left_(p,q,u,drop) || mk_fdtd_auto_left_(p,q,v,drop)) continue;
                while (p[c]==q[c]) c++;
                if (!(fmax(fmin(p[c],q[c]),fmin(u[c],v[c]))<fmin(fmax(p[c],q[c]),fmax(u[c],v[c])))) continue;
                *met=1;
                mk_fdtd_auto_wedge_(h,t,k,0,mine);
#if defined(MK_MUTATE) && MK_MUTATE == 3017
                mk_fdtd_auto_wedge_(g,tb,j,0,other); /* both edges are taken to run one way */
#else
                mk_fdtd_auto_wedge_(g,tb,j,(p[c]<q[c])!=(u[c]<v[c]),other);
#endif
                if (mk_fdtd_auto_arcs_(p,q,mine,other)) return 1;
            }
        }
    }
    return 0;
}

/* The open interior: a point on the surface is outside. */
static inline int mk_fdtd_auto_strict_(const mk_fdtd_auto_item *it,const double p[3])
{
    const mk_fdtd_auto_shape *s=it->shape;
    for (int d=0;d<3;d++)
        if (!(p[d]>it->lo[d] && p[d]<it->hi[d])) return 0;
    if (s->kind==MK_FDTD_AUTO_BOX) return 1;
    if (s->kind==MK_FDTD_AUTO_MESH) return mk_wind_inside(&it->wind,p) && !mk_fdtd_auto_on_mesh_(it,p);
    return s->kind==MK_FDTD_AUTO_EXTRUSION && mk_fdtd_auto_in_poly_(s,p[0],p[1])==MK_POLY2_INSIDE;
}

/* Whether a point off the surface is inside: the signs of the triangles a line from it passes, exactly. A line through
   an edge or a corner gives way to one along another axis, and all three to the winding number. */
static inline int mk_fdtd_auto_within_(const mk_fdtd_auto_item *it,const mk_fdtd_auto_hull_ *h,const double p[3],int **buf,int *cap)
{
    for (int a=0;a<3;a++) if (!(p[a]>it->lo[a] && p[a]<it->hi[a])) return 0;
    for (int a=2;a>=0;a--) {
        mk_aabb box; memcpy(box.lo,p,sizeof box.lo); memcpy(box.hi,p,sizeof box.hi); box.hi[a]=it->hi[a];
        int n=mk_bvh_box(h->tree,&box,*buf,*cap),sum=0,clean=1;
        if (n>*cap) {
            int *grown=realloc(*buf,(size_t)n*sizeof *grown);
            if (!grown) return -1;
            *buf=grown; *cap=n; n=mk_bvh_box(h->tree,&box,*buf,*cap);
        }
        for (int i=0;i<n && clean;i++) {
            const double *v[3]; int in=1,edge=0;
            for (int k=0;k<3;k++) v[k]=mk_fdtd_auto_corner_(h,(*buf)[i],k);
            int turn=mk_fdtd_auto_left_(v[0],v[1],v[2],a);
            for (int k=0;k<3;k++) { int s=mk_fdtd_auto_left_(v[k],v[(k+1)%3],p,a); in&=turn?turn*s>=0:!s; edge|=!s; }
            if (!in) continue;
            if (edge || !turn) { clean=0; break; }
            if (mk_fdtd_auto_sign3_(v[0],v[1],v[2],p)*turn<0) sum+=turn;
        }
        if (clean) return sum!=0;
    }
    return mk_fdtd_auto_strict_(it,p);
}

/* Two closed surfaces that cross nowhere bound solids that overlap only beside a place where the surfaces meet along a
   line, or when a piece of one that meets the other nowhere lies inside it: the part of a surface inside
   the other solid can end only where the surfaces meet, and meeting at single points cuts no surface in two. So the
   pairs of triangles whose boxes meet are tested, and then one point of every other piece: n log n. */
static inline int mk_fdtd_auto_solids_(const mk_fdtd_auto_item *a,const mk_fdtd_auto_item *b,
                                       mk_fdtd_auto_hull_ *ha,mk_fdtd_auto_hull_ *hb,double at[3])
{
    if (!mk_fdtd_auto_hull_make_(ha,a) || !mk_fdtd_auto_hull_make_(hb,b)) return -1;
    if (ha->nt>hb->nt) { const mk_fdtd_auto_item *i=a; a=b; b=i; mk_fdtd_auto_hull_ *h=ha; ha=hb; hb=h; }
    unsigned char *met=calloc((size_t)ha->nparts+(size_t)hb->nparts,1);
    int found=INT_MAX,bad=!met;
    MK_OMP_(omp parallel if(ha->nt>1024 && met))
    {
        int cap=64,*buf=met?malloc((size_t)cap*sizeof *buf):NULL;
        if (!buf) {
            MK_OMP_(omp atomic write)
            bad=1;
        }
        MK_OMP_(omp for schedule(dynamic,256))
        for (int t=0;t<ha->nt;t++) {
            int best;
            MK_OMP_(omp atomic read)
            best=found;
            if (!buf || t>best) continue;
            mk_aabb box; mk_tri_box_(ha->v,ha->t,t,&box);
            int n=mk_bvh_box(hb->tree,&box,buf,cap);
            if (n>cap) {
                int *grown=realloc(buf,(size_t)n*sizeof *grown);
                if (!grown) {
                    MK_OMP_(omp atomic write)
                    bad=1;
                    continue;
                }
                buf=grown; cap=n; n=mk_bvh_box(hb->tree,&box,buf,cap);
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3016
            n=0; /* omit the other surface's triangles */
#endif
            for (int i=0;i<n;i++) {
                int touch=0;
                if (mk_fdtd_auto_meet_(ha,t,hb,buf[i],&touch)) {
                    MK_OMP_(omp critical(mk_fdtd_auto_solids_))
                    if (t<found) {
                        MK_OMP_(omp atomic write)
                        found=t;
                    }
                    break;
                }
                if (touch) {
                    MK_OMP_(omp atomic write)
                    met[ha->part[t]]=1;
                    MK_OMP_(omp atomic write)
                    met[ha->nparts+hb->part[buf[i]]]=1;
                }
            }
        }
        free(buf);
    }
    int cap=64,*buf=malloc((size_t)cap*sizeof *buf),result=bad || !buf?-1:found<INT_MAX;
    if (result==1) for (int k=0;k<3;k++) { at[k]=0; for (int j=0;j<3;j++) at[k]+=mk_fdtd_auto_corner_(ha,found,j)[k]/3; }
#if !defined(MK_MUTATE) || MK_MUTATE != 3078 /* a solid inside another without touching it */
    for (int side=0;side<2 && !result;side++) {
        const mk_fdtd_auto_hull_ *h=side?hb:ha,*g=side?ha:hb; const mk_fdtd_auto_item *o=side?a:b;
        for (int q=0;q<h->nparts && !result;q++) {
            if (met[side?ha->nparts+q:q]) continue;
            for (int j=0;j<7;j++) { /* corners, the middle, middles of edges: the first that is not on the other surface */
                double p[3];
                for (int k=0;k<3;k++) {
                    const double x=mk_fdtd_auto_corner_(h,h->first[q],0)[k],y=mk_fdtd_auto_corner_(h,h->first[q],1)[k],z=mk_fdtd_auto_corner_(h,h->first[q],2)[k];
                    p[k]=j<3?mk_fdtd_auto_corner_(h,h->first[q],j)[k]:j==3?x/3+y/3+z/3:j==4?0.5*x+0.5*y:j==5?0.5*y+0.5*z:0.5*z+0.5*x;
                }
                if (mk_fdtd_auto_on_(g->tree,p)) continue;
                result=mk_fdtd_auto_within_(o,g,p,&buf,&cap);
                if (result) memcpy(at,p,sizeof p);
                break;
            }
        }
    }
#endif
    free(buf); free(met);
    return result;
}

static inline int mk_fdtd_auto_overlap_(const mk_fdtd_auto_item *a,const mk_fdtd_auto_item *b,
                                        mk_fdtd_auto_hull_ *ha,mk_fdtd_auto_hull_ *hb,double at[3])
{
    for (int k=0;k<2;k++) if (a->hi[k]<=b->lo[k] || b->hi[k]<=a->lo[k]) return 0;
    int sa=a->shape->kind==MK_FDTD_AUTO_SHEET,sb=b->shape->kind==MK_FDTD_AUTO_SHEET;
    double low=fmax(a->lo[2],b->lo[2]),high=fmin(a->hi[2],b->hi[2]);
    for (int k=0;k<3;k++) at[k]=0.5*fmax(a->lo[k],b->lo[k])+0.5*fmin(a->hi[k],b->hi[k]);
    if (sa || sb) {
        double z=sa?a->lo[2]:b->lo[2];
        if ((sa && sb && a->lo[2]!=b->lo[2]) ||
            (!sa && !(a->lo[2]<z && z<a->hi[2])) ||
            (!sb && !(b->lo[2]<z && z<b->hi[2]))) return 0;
    } else {
#if defined(MK_MUTATE) && MK_MUTATE == 3013
        if (low>high) return 0; /* count a common z boundary as volume */
#else
        if (!(low<high)) return 0;
#endif
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3006
    return 1; /* take a common enclosing box for an intersection */
#endif
    if (a->shape->kind==MK_FDTD_AUTO_BOX && b->shape->kind==MK_FDTD_AUTO_BOX) return 1;
    if (a->shape->kind!=MK_FDTD_AUTO_MESH && b->shape->kind!=MK_FDTD_AUTO_MESH)
        return mk_fdtd_auto_footprints_(a,b);
    if (!sa && !sb) return mk_fdtd_auto_solids_(a,b,ha,hb,at);
    /* a sheet and a mesh: the mesh's section at the sheet */
    double z=sa?a->lo[2]:b->lo[2];
    size_t ca=sb?3*(size_t)a->shape->nt:mk_fdtd_auto_edges_(a->shape);
    size_t cb=sa?3*(size_t)b->shape->nt:mk_fdtd_auto_edges_(b->shape);
    size_t cap=ca+cb,ycap=2*cap+2;
    mk_fdtd_auto_slice_work_ w={.seg=malloc(cap*sizeof *w.seg),.x=malloc((cap+2)*sizeof(double))};
    int result=-1;
    if (w.seg && w.x) {
        size_t na=mk_fdtd_auto_slice_(a->shape,z,w.seg),nb=mk_fdtd_auto_slice_(b->shape,z,w.seg+na);
        int ok=1;
        for (size_t i=0;i<na && ok;i++) for (size_t j=na;j<na+nb && ok;j++) {
            double y;
            if (mk_fdtd_auto_cross_y_(w.seg+i,w.seg+j,&y)) {
                if (ycap>=SIZE_MAX/sizeof(double)) ok=0; else ++ycap;
            }
        }
        if (ok) w.y=malloc(ycap*sizeof(double));
        if (w.y) result=mk_fdtd_auto_section_(a,b,z,&w);
    }
    free(w.seg); free(w.x); free(w.y);
    return result;
}

/* Zero-initialize g. The descriptors and their pointed-to arrays are borrowed.
   A successful rebuild replaces g. Failure returns a static diagnostic and
   preserves the existing geometry. An empty shape list is a valid background. */
/* Four rounding steps of single precision at the distance far_ from 0, in a scene of the given size. A part drawn in
   its scene's own place and moved is no less exact: past the size only double precision's rounding grows. */
static inline double mk_fdtd_auto_tol_(double far_,double size)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3260
    size=far_; /* far from 0 a face moves and a gap closes without a word */
#endif
    return fmax(0x1p-21*fmin(far_,size),0x1p-49*far_);
}
/* The largest extent of the shapes' boxes, and the farthest coordinate from 0. */
static inline double mk_fdtd_auto_extent_(const mk_fdtd_auto_geom *g,double *far_)
{
    double size=0;
    *far_=0;
    for (int a=0;a<3;a++) {
        double lo=HUGE_VAL,hi=-HUGE_VAL;
        for (size_t i=0;i<g->n;i++) { lo=fmin(lo,g->item[i].lo[a]); hi=fmax(hi,g->item[i].hi[a]); }
        size=fmax(size,hi-lo); *far_=fmax(*far_,fmax(fabs(lo),fabs(hi)));
    }
    return size;
}

static inline const char *mk_fdtd_auto_geom_init_(mk_fdtd_auto_geom *g,const mk_fdtd_auto_shape *shape,size_t n,int overlaps)
{
    if (!g || (n && !shape) || n>SIZE_MAX/sizeof(mk_fdtd_auto_item)) return "invalid shape list";
    mk_fdtd_auto_geom next={0};
    if (n && !(next.item=calloc(n,sizeof *next.item))) return "out of memory for shapes";
    next.n=n;
    const char *err=NULL;
    for (size_t i=0;i<n && !err;i++) err=mk_fdtd_auto_prepare_(next.item+i,shape+i,i);
    double far_=0,size=n && !err?mk_fdtd_auto_extent_(&next,&far_):0;
    for (size_t i=0;i<n && !err;i++) for (int a=0;a<3;a++)
        next.item[i].tol[a]=mk_fdtd_auto_tol_(fmax(fabs(next.item[i].lo[a]),fabs(next.item[i].hi[a])),size);
#if defined(MK_MUTATE) && MK_MUTATE == 3072
    overlaps=1; /* checked against the caller's word */
#endif
    mk_fdtd_auto_hull_ *hull=n && overlaps && !err?calloc(n,sizeof *hull):NULL;
    if (n && overlaps && !err && !hull) err="out of memory testing shape overlap";
    for (size_t i=1;i<n && !err && overlaps;i++) for (size_t j=0;j<i && !err;j++) {
        double at[3]={0};
        if (next.item[i].shape->priority!=next.item[j].shape->priority) continue;
        int overlap=mk_fdtd_auto_overlap_(next.item+i,next.item+j,hull+i,hull+j,at);
#if defined(MK_MUTATE) && MK_MUTATE == 3007
        if (overlap<0) err="out of memory testing shape overlap";
#else
        if (overlap<0) err="out of memory testing shape overlap";
        else if (overlap) err=mk_fdtd_auto_say_("overlapping shapes of equal priority: %zu and %zu near (%.9g, %.9g, %.9g) m",j,i,at[0],at[1],at[2]);
#endif
    }
    for (size_t i=0;i<n && hull;i++) mk_fdtd_auto_hull_free_(hull+i);
    free(hull);
    if (err) {
        mk_fdtd_auto_geom_free(&next);
#if defined(MK_MUTATE) && MK_MUTATE == 3014
        mk_fdtd_auto_geom_free(g); /* lose the previous valid scene */
#endif
        return err;
    }
    mk_fdtd_auto_geom_free(g);
    *g=next;
    return NULL;
}

static inline const char *mk_fdtd_auto_geom_init(mk_fdtd_auto_geom *g,const mk_fdtd_auto_shape *shape,size_t n)
{
    return mk_fdtd_auto_geom_init_(g,shape,n,1);
}

/* One grid row parallel to z. Outside the triangles' own heights the winding
   number at a sample is the sum of the signs of the triangles the row passes
   above it, exactly, when the row passes through their interiors. Samples at
   a triangle's height, and rows through an edge or a vertex, are classified
   one by one where the answer can change. The result is
   mk_fdtd_auto_contains_ (or the open interior) at every sample. */
typedef struct { int *hit; int cap; unsigned char *in,*held; int *best; } mk_fdtd_auto_row_;

static inline void mk_fdtd_auto_row_free_(mk_fdtd_auto_row_ *w)
{
    free(w->hit); free(w->in); free(w->held); free(w->best);
    *w=(mk_fdtd_auto_row_){0};
}

static inline int mk_fdtd_auto_row_init_(mk_fdtd_auto_row_ *w,int n)
{
    *w=(mk_fdtd_auto_row_){.cap=64};
    w->hit=malloc(64*sizeof(int)); w->in=malloc((size_t)n);
    w->held=malloc((size_t)n); w->best=malloc((size_t)n*sizeof(int));
    if (w->hit && w->in && w->held && w->best) return 1;
    mk_fdtd_auto_row_free_(w);
    return 0;
}

static inline int mk_fdtd_auto_after_(const double *z,int n,double v,int past)
{
    int lo=0,hi=n; /* the first sample >= v, or > v with past */
    while (lo<hi) { int m=lo+(hi-lo)/2; if (z[m]<v || (past && z[m]==v)) lo=m+1; else hi=m; }
    return lo;
}

/* Fills w->in over [*first,*last); samples outside that range are outside.
   0: the whole row is outside. -1: out of memory. */
static inline int mk_fdtd_auto_row_in_(const mk_fdtd_auto_item *it,double x,double y,const double *z,int n,
                                       int strict,mk_fdtd_auto_row_ *w,int *first,int *last)
{
    const mk_fdtd_auto_shape *s=it->shape;
    if (s->kind==MK_FDTD_AUTO_SHEET || !(x>=it->lo[0] && x<=it->hi[0] && y>=it->lo[1] && y<=it->hi[1])) return 0;
    int a=*first=mk_fdtd_auto_after_(z,n,it->lo[2],strict),b=*last=mk_fdtd_auto_after_(z,n,it->hi[2],!strict);
    if (a>=b) return 0;
    double p[3]={x,y,z[a]};
    if (s->kind!=MK_FDTD_AUTO_MESH) {
        if (!(strict?mk_fdtd_auto_strict_(it,p):mk_fdtd_auto_contains_(it,p,1))) return 0;
        memset(w->in+a,1,(size_t)(b-a));
        return 1;
    }
    mk_aabb box={.lo={x,y,it->lo[2]},.hi={x,y,it->hi[2]}};
    int hits=mk_bvh_box(&it->tree,&box,w->hit,w->cap),n2=0,plain=1;
    if (hits>w->cap) {
        int *grown=realloc(w->hit,(size_t)hits*sizeof *grown);
        if (!grown) return -1;
        w->hit=grown; w->cap=hits;
        hits=mk_bvh_box(&it->tree,&box,w->hit,w->cap);
    }
    for (int j=0;j<hits;j++) {
        const int *f=s->triangles+3*(size_t)w->hit[j];
        const double *v[3];
        for (int k=0;k<3;k++) v[k]=s->vertices+3*(size_t)f[k];
        int dir=mk_orient2(v[0],v[1],v[2]),out=0,edge=!dir;
        for (int k=0;k<3;k++) {
            int side=mk_orient2(v[k],v[(k+1)%3],p);
            out|=dir?dir*side<0:side!=0; /* a vertical triangle is a segment from above */
            edge|=!side;
        }
        if (!out) { w->hit[n2++]=w->hit[j]; plain&=!edge; }
    }
    if (!n2) return 0; /* the whole line misses a closed surface */
    memset(w->in+a,plain?0:3,(size_t)(b-a)); /* 2: classify the point; 3: copy the last answer */
    if (!plain) w->in[a]=2;
    for (int j=0;j<n2;j++) {
        const int *f=s->triangles+3*(size_t)w->hit[j];
        const double *v[3];
        for (int k=0;k<3;k++) v[k]=s->vertices+3*(size_t)f[k];
        int from=mk_fdtd_auto_after_(z,n,fmin(v[0][2],fmin(v[1][2],v[2][2])),0);
        int to=mk_fdtd_auto_after_(z,n,fmax(v[0][2],fmax(v[1][2],v[2][2])),1);
        if (!plain) {
#if defined(MK_MUTATE) && MK_MUTATE == 3049
            to--; /* the sample past a surface keeps the answer before it */
#endif
            for (int k=from>a?from:a;k<=to && k<b;k++) w->in[k]=2;
            continue;
        }
        for (int k=a;k<b && k<from;k++) if (w->in[k]!=2) w->in[k]=(unsigned char)(w->in[k]+(mk_orient2(v[0],v[1],v[2])>0?4:-4)); /* multiples of 4, modulo 256 */
        for (int k=from>a?from:a;k<to && k<b;k++) w->in[k]=2;
    }
    unsigned char now=0;
    for (int k=a;k<b;k++) {
        if (w->in[k]==2) {
            p[2]=z[k];
            now=(unsigned char)(strict?mk_fdtd_auto_strict_(it,p):mk_fdtd_auto_contains_(it,p,1));
        } else if (plain) now=w->in[k]!=0;
        w->in[k]=now;
    }
    return 1;
}

/* w->best[k]: the shape that owns each sample, by mk_fdtd_auto_material_at's
   rule, or -1 for the background. 0 only when out of memory. */
static inline int mk_fdtd_auto_row_owner_(const mk_fdtd_auto_geom *g,double x,double y,const double *z,int n,
                                          mk_fdtd_auto_row_ *w)
{
    for (int k=0;k<n;k++) w->best[k]=-1;
    for (size_t i=0;i<g->n;i++) {
        const mk_fdtd_auto_shape *s=g->item[i].shape;
        int first,last,rc=mk_fdtd_auto_row_in_(g->item+i,x,y,z,n,0,w,&first,&last);
        if (rc<0) return 0;
        if (rc) for (int k=first;k<last;k++) if (w->in[k]) {
            const mk_fdtd_auto_shape *b=w->best[k]<0?NULL:g->item[w->best[k]].shape;
            if (!b || s->priority>b->priority || (s->priority==b->priority && s->material<b->material)) w->best[k]=(int)i;
        }
    }
    return 1;
}

/* w->held[k]: 1 where a conductor holds the sample, its surface included,
   unless the sample lies strictly inside a shape of higher priority.
   conductor has an entry for each shape. 0 only when out of memory. */
static inline int mk_fdtd_auto_row_metal_(const mk_fdtd_auto_geom *g,const unsigned char *conductor,
                                          double x,double y,const double *z,int n,mk_fdtd_auto_row_ *w)
{
    int lowest=INT_MAX,any=0;
    memset(w->held,0,(size_t)n);
    for (int strict=0;strict<2;strict++) for (size_t i=0;i<g->n;i++) {
        const mk_fdtd_auto_shape *s=g->item[i].shape;
        int first,last;
        if (strict?!any || s->priority<=lowest:!conductor[i]) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 3050
        if (strict) continue; /* a part set into a conductor does not open it */
#endif
        int rc=mk_fdtd_auto_row_in_(g->item+i,x,y,z,n,strict,w,&first,&last);
        if (rc<0) return 0;
        if (!rc) continue;
        for (int k=first;k<last;k++) if (w->in[k]) {
            if (strict) {
                if (w->held[k] && s->priority>w->best[k]) w->held[k]=0;
            } else if (!w->held[k] || s->priority>w->best[k]) {
                w->held[k]=1; w->best[k]=s->priority; any=1;
            }
        }
        if (!strict && s->priority<lowest) lowest=s->priority;
    }
    return 1;
}

#endif
