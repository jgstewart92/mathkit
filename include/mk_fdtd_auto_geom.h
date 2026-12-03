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
#include "mk_wind.h"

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
    double lo[3], hi[3];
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

static inline const char *mk_fdtd_auto_prepare_(mk_fdtd_auto_item *it,const mk_fdtd_auto_shape *s)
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
        if (mk_bvh_crossings(&it->tree,NULL)!=0) return "self-crossing or uncheckable mesh";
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
static inline int mk_fdtd_auto_on_mesh_(const mk_fdtd_auto_item *it,const double p[3])
{
    int hit[16];
    mk_aabb box;
    memcpy(box.lo,p,sizeof box.lo); memcpy(box.hi,p,sizeof box.hi);
    int n=mk_bvh_box(&it->tree,&box,hit,16);
    const mk_fdtd_auto_shape *s=it->shape;
    for (int j=0;j<(n>16?s->nt:n);j++) {
        size_t t=(size_t)(n>16?j:hit[j]);
        const int *f=s->triangles+3*t;
        const double *a=s->vertices+3*(size_t)f[0],*b=s->vertices+3*(size_t)f[1],*c=s->vertices+3*(size_t)f[2];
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
    return 0;
}

/* A horizontal section can first start or cease to overlap at a vertex of
   either polyhedron or an endpoint of their intersection edges. Such an
   endpoint lies on an edge of one surface and a facet of the other. */
static inline int mk_fdtd_auto_heights_(const mk_fdtd_auto_item *ia,const mk_fdtd_auto_item *ib,
                                         double low,double high,int *candidate,double *out,size_t *n)
{
    const mk_fdtd_auto_shape *a=ia->shape,*b=ib->shape;
    if (a->kind==MK_FDTD_AUTO_MESH)
        for (size_t i=0;i<(size_t)a->nv;i++)
            if (!mk_fdtd_auto_add_height_(out,n,a->vertices[3*i+2],low,high)) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3011
    return 1; /* remove edge-facet crossings from the critical heights */
#endif
    if (a->kind!=MK_FDTD_AUTO_MESH && b->kind!=MK_FDTD_AUTO_MESH) return 1;
    const size_t na=mk_fdtd_auto_facets_(a),nb=mk_fdtd_auto_facets_(b);
    for (size_t i=0;i<na;i++) {
        double f[3][3]; mk_fdtd_auto_facet_(a,i,f);
        for (int k=0;k<3;k++) {
            const double *p=f[k],*q=f[(k+1)%3];
            if (p[2]==q[2] || fmax(p[2],q[2])<=low || fmin(p[2],q[2])>=high) continue;
            double d[3]={q[0]-p[0],q[1]-p[1],q[2]-p[2]};
            mk_ray ray=mk_ray_make(p,d);
            size_t nfacet=nb;
            if (b->kind==MK_FDTD_AUTO_MESH) {
                mk_aabb box; mk_aabb_empty(&box); mk_aabb_add(&box,p); mk_aabb_add(&box,q);
                nfacet=(size_t)mk_bvh_box(&ib->tree,&box,candidate,b->nt);
#if defined(MK_MUTATE) && MK_MUTATE == 3016
                nfacet=0; /* omit mesh facets from the intersection height search */
#endif
            }
            for (size_t j=0;j<nfacet;j++) {
                double h[3][3],t;
                mk_fdtd_auto_facet_(b,b->kind==MK_FDTD_AUTO_MESH?(size_t)candidate[j]:j,h);
                if (!mk_ray_tri(&ray,h[0],h[1],h[2],0,1,&t,NULL)) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 3017
                if (!mk_fdtd_auto_add_height_(out,n,p[2]+t*d[2],low,high)) return 0;
#else
                long double dp=mk_fdtd_auto_side3_(h[0],h[1],h[2],p);
                long double dq=mk_fdtd_auto_side3_(h[0],h[1],h[2],q);
                if (!((dp<0 && dq>0) || (dp>0 && dq<0))) continue;
                long double zz=(dp*(long double)q[2]-dq*(long double)p[2])/(dp-dq);
                if (!mk_fdtd_auto_add_height_(out,n,(double)zz,low,high)) return 0;
#endif
            }
        }
    }
    return 1;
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
                                        double z,int on_sheet,mk_fdtd_auto_slice_work_ *w)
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
        if (!on_sheet) return 1; /* transverse boundary curves give an interior quadrant */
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
                (!on_sheet || (!mk_fdtd_auto_on_horizontal_(a->shape,p) &&
                               !mk_fdtd_auto_on_horizontal_(b->shape,p)))) return 1;
        }
    }
    return 0;
}

static inline int mk_fdtd_auto_overlap_(const mk_fdtd_auto_item *a,const mk_fdtd_auto_item *b)
{
    for (int k=0;k<2;k++) if (a->hi[k]<=b->lo[k] || b->hi[k]<=a->lo[k]) return 0;
    int sa=a->shape->kind==MK_FDTD_AUTO_SHEET,sb=b->shape->kind==MK_FDTD_AUTO_SHEET;
    double low=fmax(a->lo[2],b->lo[2]),high=fmin(a->hi[2],b->hi[2]);
    if (sa || sb) {
        double z=sa?a->lo[2]:b->lo[2];
        if ((sa && sb && a->lo[2]!=b->lo[2]) ||
            (!sa && !(a->lo[2]<z && z<a->hi[2])) ||
            (!sb && !(b->lo[2]<z && z<b->hi[2]))) return 0;
        low=high=z;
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
    size_t ca=a->shape->kind==MK_FDTD_AUTO_MESH?3*(size_t)a->shape->nt:mk_fdtd_auto_edges_(a->shape);
    size_t cb=b->shape->kind==MK_FDTD_AUTO_MESH?3*(size_t)b->shape->nt:mk_fdtd_auto_edges_(b->shape);
    size_t cap=ca+cb,ycap=2*cap+2;
    int ma=a->shape->kind==MK_FDTD_AUTO_MESH?a->shape->nt:0;
    int mb=b->shape->kind==MK_FDTD_AUTO_MESH?b->shape->nt:0;
    int nmax=ma>mb?ma:mb;
    int *candidate=malloc((size_t)nmax*sizeof *candidate);
    if (!candidate) return -1;
    size_t nz=2;
    if (!(sa || sb) &&
        (!mk_fdtd_auto_heights_(a,b,low,high,candidate,NULL,&nz) ||
         !mk_fdtd_auto_heights_(b,a,low,high,candidate,NULL,&nz))) { free(candidate); return -1; }
    double *z=malloc(nz*sizeof(double));
    mk_fdtd_auto_slice_work_ w={.seg=malloc(cap*sizeof *w.seg),.x=malloc((cap+2)*sizeof(double))};
    if ((sa || sb) && w.seg) {
        size_t na=mk_fdtd_auto_slice_(a->shape,low,w.seg),nb=mk_fdtd_auto_slice_(b->shape,low,w.seg+na);
        int ok=1;
        for (size_t i=0;i<na && ok;i++) for (size_t j=na;j<na+nb && ok;j++) {
            double y;
            if (mk_fdtd_auto_cross_y_(w.seg+i,w.seg+j,&y)) {
                if (ycap>=SIZE_MAX/sizeof(double)) ok=0; else ++ycap;
            }
        }
        if (ok) w.y=malloc(ycap*sizeof(double));
    } else w.y=malloc(ycap*sizeof(double));
    int result=-1;
    if (z && w.seg && w.x && w.y) {
        if (sa || sb) result=mk_fdtd_auto_section_(a,b,low,1,&w);
        else {
            z[0]=low; z[1]=high; size_t n=2;
            mk_fdtd_auto_heights_(a,b,low,high,candidate,z,&n);
            mk_fdtd_auto_heights_(b,a,low,high,candidate,z,&n);
            qsort(z,n,sizeof(double),mk_fdtd_auto_cmp_);
            result=0;
            for (size_t i=1;i<n && !result;i++) {
                double mid=0.5*z[i-1]+0.5*z[i];
                if (z[i-1]<mid && mid<z[i]) result=mk_fdtd_auto_section_(a,b,mid,0,&w);
            }
        }
    }
    free(z); free(w.seg); free(w.x); free(w.y); free(candidate);
    return result;
}

/* Zero-initialize g. The descriptors and their pointed-to arrays are borrowed.
   A successful rebuild replaces g. Failure returns a static diagnostic and
   preserves the existing geometry. An empty shape list is a valid background. */
static inline const char *mk_fdtd_auto_geom_init(mk_fdtd_auto_geom *g,const mk_fdtd_auto_shape *shape,size_t n)
{
    if (!g || (n && !shape) || n>SIZE_MAX/sizeof(mk_fdtd_auto_item)) return "invalid shape list";
    mk_fdtd_auto_geom next={0};
    if (n && !(next.item=calloc(n,sizeof *next.item))) return "out of memory for shapes";
    next.n=n;
    const char *err=NULL;
    for (size_t i=0;i<n && !err;i++) err=mk_fdtd_auto_prepare_(next.item+i,shape+i);
    for (size_t i=1;i<n && !err;i++) for (size_t j=0;j<i && !err;j++) {
        if (next.item[i].shape->priority!=next.item[j].shape->priority) continue;
        int overlap=mk_fdtd_auto_overlap_(next.item+i,next.item+j);
#if defined(MK_MUTATE) && MK_MUTATE == 3007
        if (overlap<0) err="out of memory testing shape overlap";
#else
        if (overlap) err=overlap<0?"out of memory testing shape overlap":"overlapping shapes of equal priority";
#endif
    }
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

#endif
