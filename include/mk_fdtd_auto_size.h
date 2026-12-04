/* Axes for scenes with triangle meshes. A mesh's vertices are no grid planes:
   a round part has thousands, nanometers apart. A cell's width on an axis
   follows what the part needs there instead, and few planes are fixed.

   Sizes. From points spread over every surface a ray runs to the far side of
   the part, and from a conductor outward to the next conductor or to a
   perfectly conducting wall of the domain. A layer of
   thickness t whose normal has the component n on an axis spans t/|n| along
   it, so a cell no wider than t/(k|n|) puts k cells on every grid line that
   crosses the layer. With k 1 no grid line passes a conducting shell without
   meeting it. k is cells_part through a part, cells_gap between two separate
   conductors a port joins (between all separate conductors when there are no
   ports), and cells_slot in every other gap: between conductors no port
   joins, between faces of conductors that touch, and before a wall of the
   domain that no port joins. The field a port drives
   gets its resolution; the other gaps stay open. The wavelength bounds every
   width.
   Wedges and cusps thin out to nothing, so the thinnest share of a part does
   not count: a twentieth of a conductor's surface, of a dielectric's volume
   and of the surface beside a gap, half of it between touching conductors
   (all MADE UP). A hole in a conductor grows with the surface it opens, an
   error in a dielectric with its volume.
   The width h(x) is the least of these, limited to a slope log(growth)/2, so
   that neighbors differ by the square root of the ratio allowed; the other
   half is for closing each span on whole cells.

   Planes. The domain's limits, ports, boxes, extrusions and sheets are always
   planes. Then, in this order, each mesh's two extents (conductors first) and
   its faces normal to the axis that hold a twentieth of its surface (largest
   first) are taken unless a plane already taken lies too near. Too near is
   h/2 for the extent of a round part, which is staircased beside it anyway.
   For a flat face it is also less than the narrowest cell the axis has
   elsewhere: a pair of planes that costs no time step is kept. A flat face
   left out is at the nearest plane on the grid, and mk_fdtd_auto_move tells
   by how much.

   A span of integral I = int dx/h takes n = ceil(I) cells at equal steps of
   I. Refinement r gives it r n where r is whole: every cell is split alike.
   Between whole numbers it takes ceil(r I), at least as many as at the whole
   number below. Its width over n is then under h/r, but a span of one or two
   cells between fixed planes cannot follow 1/r: one cell becomes two at once.
   mk_fdtd_auto_count says what the narrowest and the mean cell came to. */
#ifndef MK_FDTD_AUTO_SIZE_H
#define MK_FDTD_AUTO_SIZE_H
#include "mk_fdtd_auto_grid.h"

#define MK_FDTD_AUTO_SHARE_ 0.05   /* MADE UP: the share of a surface that may be thinner than a cell */
#define MK_FDTD_AUTO_POINTS_ 1000. /* MADE UP: points spread over a part's surface, beyond one a triangle */

/* The triangles of a shape's surface, prisms included. */
static inline size_t mk_fdtd_auto_nfoot_(const mk_fdtd_auto_item *it)
{
    return it->shape->kind==MK_FDTD_AUTO_MESH?0:it->shape->kind==MK_FDTD_AUTO_BOX?2:it->ntri;
}
static inline size_t mk_fdtd_auto_faces_(const mk_fdtd_auto_item *it)
{
    if (it->shape->kind==MK_FDTD_AUTO_SHEET) return it->ntri;
    return mk_fdtd_auto_facets_(it->shape)+2*mk_fdtd_auto_nfoot_(it);
}
static inline void mk_fdtd_auto_face_(const mk_fdtd_auto_item *it,size_t t,double v[3][3])
{
    size_t sides=it->shape->kind==MK_FDTD_AUTO_SHEET?0:mk_fdtd_auto_facets_(it->shape);
    if (t<sides) { mk_fdtd_auto_facet_(it->shape,t,v); return; }
    size_t foot=mk_fdtd_auto_nfoot_(it); double h[3][2];
    int top=t-sides>=foot;
    mk_fdtd_auto_foot_(it,(t-sides)%foot,h);
    for (int j=0;j<3;j++) { /* the lower cap turned over: both face out of the prism */
        int from=top?j:2-j;
        v[j][0]=h[from][0]; v[j][1]=h[from][1]; v[j][2]=top?it->hi[2]:it->lo[2];
    }
}

/* The unit normal and the area. */
static inline double mk_fdtd_auto_normal_(double v[3][3],double n[3])
{
    double a[3],b[3],big=0;
    for (int k=0;k<3;k++) { a[k]=v[1][k]-v[0][k]; b[k]=v[2][k]-v[0][k]; big=fmax(big,fmax(fabs(a[k]),fabs(b[k]))); }
    if (!(big>0)) return 0;
    for (int k=0;k<3;k++) { a[k]/=big; b[k]/=big; }
    for (int k=0;k<3;k++) n[k]=a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3];
    double s=sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
    if (!(s>0)) return 0;
    for (int k=0;k<3;k++) n[k]/=s;
    return 0.5*s*big*big;
}

/* Twice the volume over the surface: a plate's thickness, half a round bar's. */
static inline double mk_fdtd_auto_mean_(const mk_fdtd_auto_item *it,int *outward)
{
    double area=0,volume=0,v[3][3],n[3]={0,0,0};
    const mk_fdtd_auto_shape *s=it->shape;
    for (size_t t=0;t<mk_fdtd_auto_faces_(it);t++) {
        mk_fdtd_auto_face_(it,t,v);
        double a=mk_fdtd_auto_normal_(v,n);
        area+=a;
        if (s->kind==MK_FDTD_AUTO_MESH)
            volume+=a*((v[0][0]-it->lo[0])*n[0]+(v[0][1]-it->lo[1])*n[1]+(v[0][2]-it->lo[2])*n[2])/3;
        else if (n[2]==1) volume+=a*(it->hi[2]-it->lo[2]);
    }
    if (outward) *outward=volume>=0?1:-1;
    return area>0?2*fabs(volume)/area:0;
}

/* The nearest hit on a shape's surface in (tmin,tmax), or HUGE_VAL. */
static inline double mk_fdtd_auto_ray_(const mk_fdtd_auto_item *it,const double o[3],const double d[3],double tmin,double tmax)
{
    double t=0,best=HUGE_VAL;
    if (it->shape->kind==MK_FDTD_AUTO_MESH) return mk_bvh_first_hit(&it->tree,o,d,tmin,tmax,&t,NULL)<0?HUGE_VAL:t;
    mk_ray r=mk_ray_make(o,d);
    for (size_t j=0;j<mk_fdtd_auto_faces_(it);j++) {
        double v[3][3]; mk_fdtd_auto_face_(it,j,v);
        if (mk_ray_tri(&r,v[0],v[1],v[2],tmin,tmax,&t,NULL) && t<best) best=t;
    }
    return best;
}

typedef struct {
    double p[3],n[3],lo[3],hi[3],area; /* a point, the outward normal, the limits of the patch it stands for */
    double thick,gap;                  /* HUGE_VAL: none */
    int shape,other,kind;              /* the conductor across the gap; what the gap is */
} mk_fdtd_auto_point_;
typedef struct { size_t n; mk_fdtd_auto_point_ *p; double *part,*gap,*slot,*join; } mk_fdtd_auto_sizes_; /* widths by shape */

static inline void mk_fdtd_auto_sizes_free_(mk_fdtd_auto_sizes_ *z)
{
    free(z->p); free(z->part);
    *z=(mk_fdtd_auto_sizes_){0};
}

typedef struct { double v,w; } mk_fdtd_auto_pair_;
static inline int mk_fdtd_auto_pairs_(const void *a,const void *b)
{
    const mk_fdtd_auto_pair_ *x=a,*y=b;
    return (x->v>y->v)-(x->v<y->v);
}
/* The value below which a share of the weight lies. */
static inline double mk_fdtd_auto_low_(mk_fdtd_auto_pair_ *q,size_t n,double share)
{
    double total=0,sum=0;
    if (!n) return HUGE_VAL;
    qsort(q,n,sizeof *q,mk_fdtd_auto_pairs_);
    for (size_t i=0;i<n;i++) total+=q[i].w;
    for (size_t i=0;i<n;i++) if ((sum+=q[i].w)>share*total) return q[i].v;
    return q[n-1].v;
}

enum { MK_FDTD_AUTO_OPEN_, MK_FDTD_AUTO_DRIVEN_, MK_FDTD_AUTO_APART_, MK_FDTD_AUTO_JOINED_ }; /* gaps: none, between conductors a port joins, between others, between touching ones */

/* Points over every surface, with the thickness behind each and the gap in
   front. conductor has an entry for each shape (sheets count as conductors).
   The plan's perfectly conducting walls are one more conductor, number g->n. */
static inline const char *mk_fdtd_auto_measure_(mk_fdtd_auto_sizes_ *out,const mk_fdtd_auto_geom *g,const unsigned char *conductor,
                                                const mk_fdtd_auto_line *port,size_t nports,const mk_fdtd_auto *plan)
{
    size_t count=0,at=0;
    double far_,size=mk_fdtd_auto_extent_(g,&far_);
    /* Faces this close touch: a millionth of the scene and its coordinates' rounding. */
    const double touch=1e-6*size+mk_fdtd_auto_tol_(far_,size);
    int *up=malloc((g->n+1+2*nports)*sizeof *up),*join=up?up+g->n+1:NULL;
    if (!up) return "out of memory measuring parts";
    for (size_t i=0;i<=g->n;i++) up[i]=(int)i;
    double *area=calloc(g->n?g->n:1,sizeof *area),v[3][3],n[3]={0,0,0};
    mk_fdtd_auto_sizes_ z={0};
    mk_fdtd_auto_pair_ *q=NULL;
    const char *err="out of memory measuring parts";
    if (!area) goto finish;
    for (int pass=0;pass<2;pass++) {
        if (pass) {
            z.n=count;
            z.p=malloc((count?count:1)*sizeof *z.p); z.part=malloc((g->n?4*g->n:1)*sizeof(double));
            if (!z.p || !z.part) goto finish;
            z.gap=z.part+g->n; z.slot=z.gap+g->n; z.join=z.slot+g->n;
        }
        for (size_t i=0;i<g->n;i++) {
            const mk_fdtd_auto_item *it=g->item+i;
            const int kind=it->shape->kind,sheet=kind==MK_FDTD_AUTO_SHEET;
            int sign=1;
            size_t nf=mk_fdtd_auto_faces_(it);
            if (!pass) for (size_t t=0;t<nf;t++) { mk_fdtd_auto_face_(it,t,v); area[i]+=mk_fdtd_auto_normal_(v,n); }
#if defined(MK_MUTATE) && MK_MUTATE == 3069
            else if (kind==MK_FDTD_AUTO_MESH) sign=1; /* the triangles are taken to face out */
#else
            else if (kind==MK_FDTD_AUTO_MESH) mk_fdtd_auto_mean_(it,&sign);
#endif
            for (size_t t=0;t<nf;t++) {
                mk_fdtd_auto_face_(it,t,v);
                double a=mk_fdtd_auto_normal_(v,n);
                if (!(a>0)) continue;
                int m=(int)fmin(32,ceil(sqrt(a/area[i]*MK_FDTD_AUTO_POINTS_)));
                if (m<1) m=1;
                if (!pass) { count+=(size_t)m*(size_t)m*(sheet?2:1); continue; }
                if (kind==MK_FDTD_AUTO_EXTRUSION && n[2]==0) { /* contours may run either way */
                    double e=1e-6*fmin(hypot(v[2][0]-v[0][0],v[2][1]-v[0][1]),hypot(v[1][0]-v[0][0],v[1][1]-v[0][1])+hypot(v[2][0]-v[1][0],v[2][1]-v[1][1]));
                    sign=mk_fdtd_auto_inside_xy_(it->shape,0.5*(v[0][0]+v[2][0])+e*n[0],0.5*(v[0][1]+v[2][1])+e*n[1])?-1:1;
                } else if (kind!=MK_FDTD_AUTO_MESH) sign=1;
                for (int side=0;side<(sheet?2:1);side++) for (int r=0;r<m;r++) for (int c=0;c<2*r+1;c++) {
                    /* row r of the triangle cut into m^2 alike: c even upright, odd turned over */
                    mk_fdtd_auto_point_ *p=z.p+at++;
                    int b=c/2,odd=c&1,w[3][2]={{r,b},{r+1,odd?b+1:b},{odd?r:r+1,b+1}};
                    *p=(mk_fdtd_auto_point_){.area=a/((double)m*m),.thick=HUGE_VAL,.gap=HUGE_VAL,.shape=(int)i,.other=-1};
                    for (int k=0;k<3;k++) {
                        p->lo[k]=HUGE_VAL; p->hi[k]=-HUGE_VAL;
                        for (int j=0;j<3;j++) {
                            double x=v[0][k]+((double)w[j][0]/m)*(v[1][k]-v[0][k])+((double)w[j][1]/m)*(v[2][k]-v[1][k]);
                            p->p[k]+=x/3; p->lo[k]=fmin(p->lo[k],x); p->hi[k]=fmax(p->hi[k],x);
                        }
                        p->n[k]=(side?-sign:sign)*n[k];
                    }
                }
            }
        }
    }
    MK_OMP_(omp parallel for schedule(dynamic,64) if(z.n>256))
    for (size_t u=0;u<z.n;u++) {
        mk_fdtd_auto_point_ *p=z.p+u;
        const mk_fdtd_auto_item *it=g->item+p->shape;
        double back[3]={-p->n[0],-p->n[1],-p->n[2]},o[3];
        if (it->shape->kind!=MK_FDTD_AUTO_SHEET) p->thick=mk_fdtd_auto_ray_(it,p->p,back,touch,HUGE_VAL);
        if (!conductor[p->shape]) continue;
        for (int k=0;k<3;k++) o[k]=p->p[k]-touch*p->n[k];
        for (size_t j=0;j<g->n;j++) if (conductor[j]) {
            int own=(int)j==p->shape;
            double t=mk_fdtd_auto_ray_(g->item+j,own?p->p:o,p->n,own?touch:0,HUGE_VAL);
            if (!own) t-=touch;
            if (t<p->gap) { p->gap=t; p->other=(int)j; }
        }
#if !defined(MK_MUTATE) || MK_MUTATE != 3365 /* a wall of the domain bounds no gap */
        for (int a=0;a<3;a++) if (fabs(p->n[a])>1e-6 && plan->cfg.face[2*a+(p->n[a]>0)]==MK_FDTD_PEC) {
            double t=((p->n[a]>0?plan->interior_hi[a]:plan->interior_lo[a])-p->p[a])/p->n[a];
            if (t<p->gap) { p->gap=fmax(t,0); p->other=(int)g->n; }
        }
#endif
    }
    for (size_t u=0;u<z.n;u++) if (z.p[u].other>=0 && z.p[u].gap<=touch) {
        int a=mk_fdtd_auto_root_(up,z.p[u].shape),b=mk_fdtd_auto_root_(up,z.p[u].other);
        up[a>b?a:b]=a>b?b:a;
    }
    for (size_t i=0;i<g->n;i++) for (size_t j=0;j<g->n;j++) { /* a corner of one against a face of the other */
        if (i==j || !conductor[i] || !conductor[j] || g->item[i].shape->kind!=MK_FDTD_AUTO_MESH ||
            g->item[j].shape->kind!=MK_FDTD_AUTO_MESH || mk_fdtd_auto_root_(up,(int)i)==mk_fdtd_auto_root_(up,(int)j)) continue;
        const mk_aabb box={.lo={g->item[j].lo[0],g->item[j].lo[1],g->item[j].lo[2]},.hi={g->item[j].hi[0],g->item[j].hi[1],g->item[j].hi[2]}};
#if defined(MK_MUTATE) && MK_MUTATE == 3064
        for (int k=0;k<0;k++) { /* a corner on a face is no contact */
#else
        for (int k=0;k<g->item[i].shape->nv;k++) {
#endif
            const double *p=g->item[i].shape->vertices+3*(size_t)k;
            int t; double near_[3];
            if (mk_aabb_dist2(&box,p)>touch*touch || mk_bvh_nearest(&g->item[j].tree,p,touch*touch,&t,near_)>=touch*touch) continue;
            int a=mk_fdtd_auto_root_(up,(int)i),b=mk_fdtd_auto_root_(up,(int)j);
            up[a>b?a:b]=a>b?b:a;
            break;
        }
    }
    for (size_t k=0;k<nports;k++) for (int e=0;e<2;e++) { /* the conductor at each end of a port */
        const double *p=e?port[k].end:port[k].start;
        join[2*k+(size_t)e]=-1;
        for (size_t i=0;i<g->n && join[2*k+(size_t)e]<0;i++) {
            const mk_fdtd_auto_item *it=g->item+i;
            const mk_aabb box={.lo={it->lo[0],it->lo[1],it->lo[2]},.hi={it->hi[0],it->hi[1],it->hi[2]}};
            int t; double near_[3];
            if (!conductor[i] || mk_aabb_dist2(&box,p)>touch*touch) continue;
            if (it->shape->kind==MK_FDTD_AUTO_BOX || mk_fdtd_auto_contains_(it,p,1) ||
                (it->shape->kind==MK_FDTD_AUTO_MESH && mk_bvh_nearest(&it->tree,p,touch*touch,&t,near_)<touch*touch))
                join[2*k+(size_t)e]=mk_fdtd_auto_root_(up,(int)i);
        }
        for (int a=0;a<3 && join[2*k+(size_t)e]<0;a++)
            if ((plan->cfg.face[2*a]==MK_FDTD_PEC && fabs(p[a]-plan->interior_lo[a])<=touch) || (plan->cfg.face[2*a+1]==MK_FDTD_PEC && fabs(p[a]-plan->interior_hi[a])<=touch))
                join[2*k+(size_t)e]=mk_fdtd_auto_root_(up,(int)g->n);
    }
    q=malloc((z.n?z.n:1)*sizeof *q);
    if (!q) goto finish;
    for (size_t i=0,u=0;i<g->n;i++) {
        size_t end=u,np=0; int own=mk_fdtd_auto_root_(up,(int)i);
        while (end<z.n && z.p[end].shape==(int)i) end++;
        for (size_t k=u;k<end;k++) {
            mk_fdtd_auto_point_ *p=z.p+k;
#if defined(MK_MUTATE) && MK_MUTATE == 3062
            if (p->thick<HUGE_VAL) q[np++]=(mk_fdtd_auto_pair_){p->thick,p->area}; /* a dielectric by its surface */
#else
            if (p->thick<HUGE_VAL) q[np++]=(mk_fdtd_auto_pair_){p->thick,p->area*(conductor[i]?1:p->thick)};
#endif
            if (p->other<0 || p->gap<=touch) continue;
            int far_=mk_fdtd_auto_root_(up,p->other);
#if defined(MK_MUTATE) && MK_MUTATE == 3063
            p->kind=far_==own?MK_FDTD_AUTO_JOINED_:MK_FDTD_AUTO_DRIVEN_; /* every gap as fine as a port's */
#else
            p->kind=far_==own?MK_FDTD_AUTO_JOINED_:nports || p->other==(int)g->n?MK_FDTD_AUTO_APART_:MK_FDTD_AUTO_DRIVEN_;
#endif
            for (size_t j=0;j<nports && far_!=own;j++)
                if ((join[2*j]==own && join[2*j+1]==far_) || (join[2*j]==far_ && join[2*j+1]==own)) p->kind=MK_FDTD_AUTO_DRIVEN_;
        }
        z.part[i]=mk_fdtd_auto_low_(q,np,MK_FDTD_AUTO_SHARE_);
        for (int kind=MK_FDTD_AUTO_DRIVEN_;kind<=MK_FDTD_AUTO_JOINED_;kind++) {
            np=0;
            for (size_t k=u;k<end;k++) if (z.p[k].kind==kind) q[np++]=(mk_fdtd_auto_pair_){z.p[k].gap,z.p[k].area};
            (kind==MK_FDTD_AUTO_DRIVEN_?z.gap:kind==MK_FDTD_AUTO_APART_?z.slot:z.join)[i]=
                mk_fdtd_auto_low_(q,np,kind==MK_FDTD_AUTO_JOINED_?0.5:MK_FDTD_AUTO_SHARE_);
        }
        u=end;
    }
    *out=z; z=(mk_fdtd_auto_sizes_){0}; err=NULL;
finish:
    free(up); free(area); free(q); mk_fdtd_auto_sizes_free_(&z);
    return err;
}

typedef struct { double lo,hi,h; int why,shape,other; } mk_fdtd_auto_need_;
typedef struct { mk_fdtd_auto_need_ *v; size_t n,cap; int bad; } mk_fdtd_auto_needs_;

static inline void mk_fdtd_auto_need_add_(mk_fdtd_auto_needs_ *q,double lo,double hi,double h,int why,int shape,int other)
{
    if (q->bad || !(hi>lo) || !(h>0 && h<HUGE_VAL)) return;
    if (q->n==q->cap) {
        size_t cap=q->cap?2*q->cap:256;
        mk_fdtd_auto_need_ *v=cap<INT_MAX/4?realloc(q->v,cap*sizeof *v):NULL;
        if (!v) { q->bad=1; return; }
        q->v=v; q->cap=cap;
    }
    q->v[q->n++]=(mk_fdtd_auto_need_){lo,hi,h,why,shape,other};
}

static inline int mk_fdtd_auto_need_sort_(const void *pa,const void *pb)
{
    const mk_fdtd_auto_need_ *a=pa,*b=pb;
    if (a->h!=b->h) return a->h<b->h?-1:1;
    if (a->lo!=b->lo) return a->lo<b->lo?-1:1;
    if (a->hi!=b->hi) return a->hi<b->hi?-1:1;
    if (a->why!=b->why) return a->why-b->why;
    return a->shape!=b->shape?(a->shape<b->shape?-1:1):(a->other>b->other)-(a->other<b->other);
}

/* h(x): on each interval at most cap[i], at each break at most v[i], and never
   steeper than slope. by[i] is the need that set cap[i]. */
typedef struct { int n; double slope,*x,*cap,*v; int *by; } mk_fdtd_auto_field_;
static inline void mk_fdtd_auto_field_free_(mk_fdtd_auto_field_ *f)
{
    free(f->x); free(f->cap); free(f->v); free(f->by);
    *f=(mk_fdtd_auto_field_){0};
}

static inline void mk_fdtd_auto_limit_(mk_fdtd_auto_field_ *f)
{
    for (int i=0;i<f->n;i++) { f->v[i]=fmin(f->v[i],f->cap[i]); f->v[i+1]=fmin(f->v[i+1],f->cap[i]); }
    for (int i=0;i<f->n;i++) f->v[i+1]=fmin(f->v[i+1],f->v[i]+f->slope*(f->x[i+1]-f->x[i]));
    for (int i=f->n;i-->0;) f->v[i]=fmin(f->v[i],f->v[i+1]+f->slope*(f->x[i+1]-f->x[i]));
}

/* The needs (sorted by h) painted onto their union of breaks and the extra ones. */
static inline int mk_fdtd_auto_paint_(mk_fdtd_auto_field_ *f,const mk_fdtd_auto_needs_ *q,double lo,double hi,
                                      const double *extra,int ne,double slope)
{
    size_t most=2*q->n+2+(size_t)ne;
    int *next=NULL;
    *f=(mk_fdtd_auto_field_){.slope=slope,.x=malloc(most*sizeof(double)),.cap=malloc(most*sizeof(double)),
                             .v=malloc(most*sizeof(double)),.by=malloc(most*sizeof(int))};
    next=malloc(most*sizeof *next);
    if (!f->x || !f->cap || !f->v || !f->by || !next) { free(next); mk_fdtd_auto_field_free_(f); return 0; }
    size_t m=0; int n=0;
    f->x[m++]=lo; f->x[m++]=hi;
    for (size_t i=0;i<q->n;i++) {
        if (q->v[i].lo>lo && q->v[i].lo<hi) f->x[m++]=q->v[i].lo;
        if (q->v[i].hi>lo && q->v[i].hi<hi) f->x[m++]=q->v[i].hi;
    }
    for (int i=0;i<ne;i++) if (extra[i]>lo && extra[i]<hi) f->x[m++]=extra[i];
    qsort(f->x,m,sizeof(double),mk_fdtd_auto_cmp_);
    for (size_t i=1;i<m;i++) if (f->x[i]>f->x[n]) f->x[++n]=f->x[i];
    f->n=n;
    for (int i=0;i<=n;i++) { next[i]=i; f->v[i]=HUGE_VAL; f->cap[i]=HUGE_VAL; f->by[i]=-1; }
    for (size_t i=0;i<q->n;i++) {
        if (q->v[i].hi<=lo || q->v[i].lo>=hi) continue;
        int a=mk_fdtd_auto_after_(f->x,n+1,fmax(q->v[i].lo,lo),0),b=mk_fdtd_auto_after_(f->x,n+1,fmin(q->v[i].hi,hi),0);
        for (int k=mk_fdtd_auto_root_(next,a);k<b;k=mk_fdtd_auto_root_(next,k)) { f->cap[k]=q->v[i].h; f->by[k]=(int)i; next[k]=k+1; }
    }
    free(next);
    mk_fdtd_auto_limit_(f);
    return 1;
}

static inline double mk_fdtd_auto_width_at_(const mk_fdtd_auto_field_ *f,double x,int *interval)
{
    int i=mk_fdtd_auto_after_(f->x,f->n+1,x,1)-1;
    if (i<0) i=0;
    if (i>=f->n) i=f->n-1;
    if (interval) *interval=i;
    return fmin(f->cap[i],fmin(f->v[i]+f->slope*(x-f->x[i]),f->v[i+1]+f->slope*(f->x[i+1]-x)));
}

/* An interval's h rises, stays and falls; s holds the three integrals of 1/h. */
static inline double mk_fdtd_auto_pieces_(const mk_fdtd_auto_field_ *f,int i,double len[3],double s[3],double *top)
{
    double L=f->x[i+1]-f->x[i],k=f->slope,up=(f->cap[i]-f->v[i])/k,down=(f->cap[i]-f->v[i+1])/k;
    if (!(up+down<=L)) { up=fmin(L,fmax(0,0.5*(L+(f->v[i+1]-f->v[i])/k))); down=L-up; }
    len[0]=up; len[2]=down; len[1]=fmax(0,L-up-down); *top=fmin(f->cap[i],f->v[i]+k*up);
    s[0]=log1p(k*up/f->v[i])/k; s[1]=len[1]/ *top; s[2]=log1p(k*down/f->v[i+1])/k;
    return s[0]+s[1]+s[2];
}

/* Cells n of equal int dx/h between the breaks a and b; x takes the n-1 inner vertices. Returns the integral. */
static inline double mk_fdtd_auto_steps_(const mk_fdtd_auto_field_ *f,int a,int b,int n,double *x)
{
    double total=0,len[3],s[3],top;
    for (int i=a;i<b;i++) total+=mk_fdtd_auto_pieces_(f,i,len,s,&top);
    if (!x) return total;
    int k=1; double done=0;
    for (int i=a;i<b && k<n;i++) {
        double here=mk_fdtd_auto_pieces_(f,i,len,s,&top);
        for (;k<n;k++) {
            double q=total*((double)k/n)-done;
            if (q>here && i+1<b) break;
            if (q<s[0]) x[k-1]=f->x[i]+f->v[i]*expm1(f->slope*q)/f->slope;
            else if (q<s[0]+s[1]) x[k-1]=f->x[i]+len[0]+(q-s[0])*top;
            else x[k-1]=f->x[i+1]-f->v[i+1]*expm1(f->slope*fmax(0,here-q))/f->slope;
        }
        done+=here;
    }
    return total;
}

typedef struct { double x,w; int side,shape,rank,flat; } mk_fdtd_auto_plane_; /* flat: a flat face of a mesh */
static inline int mk_fdtd_auto_rank_(const void *pa,const void *pb)
{
    const mk_fdtd_auto_plane_ *a=pa,*b=pb; /* the order of importance */
    if (a->rank!=b->rank) return a->rank<b->rank?-1:1;
    if (a->w!=b->w) return a->w>b->w?-1:1;
    return a->x!=b->x?(a->x<b->x?-1:1):(a->shape>b->shape)-(a->shape<b->shape);
}
static inline int mk_fdtd_auto_place_(const void *pa,const void *pb)
{
    const mk_fdtd_auto_plane_ *a=pa,*b=pb;
    return (a->x>b->x)-(a->x<b->x);
}

/* An axis for a mesh scene: planes and counts at refinement 1, vertices at any. */
typedef struct {
    int np; mk_fdtd_auto_plane_ *plane; int *cells; double *cap,*size; /* by plane; cells[j] follow plane j; size: h there before any cap */
    mk_fdtd_auto_needs_ need;
    int nflat; mk_fdtd_auto_plane_ *flat; /* all flat faces of meshes, planes or not */
} mk_fdtd_auto_line_axis_;
static inline void mk_fdtd_auto_axis_free_(mk_fdtd_auto_line_axis_ *q)
{
    free(q->plane); free(q->cells); free(q->cap); free(q->size); free(q->need.v); free(q->flat);
    *q=(mk_fdtd_auto_line_axis_){0};
}

/* Mesh faces normal to the axis, gathered by coordinate, with a twentieth of the surface or more. */
static inline int mk_fdtd_auto_flats_(const mk_fdtd_auto_item *it,int shape,int a,mk_fdtd_auto_pair_ *q,
                                      mk_fdtd_auto_plane_ *plane,int *np)
{
    const double tol=it->tol[a];
    double v[3][3],n[3]={0,0,0},total=0; size_t m=0; int added=0;
    for (size_t t=0;t<(size_t)it->shape->nt;t++) {
        mk_fdtd_auto_face_(it,t,v);
        double area=mk_fdtd_auto_normal_(v,n),lo=fmin(v[0][a],fmin(v[1][a],v[2][a])),hi=fmax(v[0][a],fmax(v[1][a],v[2][a]));
        total+=area;
        if (hi-lo<=tol) q[m++]=(mk_fdtd_auto_pair_){0.5*lo+0.5*hi,area};
    }
    qsort(q,m,sizeof *q,mk_fdtd_auto_pairs_);
    for (size_t i=0;i<m;) {
        size_t end=i,best=i; double sum=0;
        for (;end<m && q[end].v-q[i].v<=tol;end++) { sum+=q[end].w; if (q[end].w>q[best].w) best=end; }
        if (sum>=MK_FDTD_AUTO_SHARE_*total) {
            if (plane) plane[*np]=(mk_fdtd_auto_plane_){fmin(it->hi[a],fmax(it->lo[a],q[best].v)),sum,0,shape,3,1};
            ++*np; ++added;
        }
        i=end;
    }
    return added;
}

/* The two vertices a plane stands for: a sheet's edge is a cell of width p with its outer part outside the metal. */
static inline void mk_fdtd_auto_ends_(const mk_fdtd_auto_plane_ *q,double p,double end[2])
{
#if defined(MK_MUTATE) && MK_MUTATE == 3073
    double share=mk_rgrid_edge_fraction(); /* both edges of a sheet alike */
#else
    double share=q->side<0?mk_rgrid_edge_fraction():1-mk_rgrid_edge_fraction();
#endif
    end[0]=q->side?q->x-share*p:q->x; end[1]=q->side?q->x+(1-share)*p:q->x;
}

/* Vertices at a refinement, or their number with x NULL. Joins are capped, and
   counts raised, until no two neighbors differ by more than growth; with
   first set (at refinement 1) the counts and caps are kept for every other
   refinement to start from. by[j]: the need cell j follows, -1 its
   neighbors' growth, -2-k the planes k and k+1. */
static inline int mk_fdtd_auto_vertices_(mk_fdtd_auto_line_axis_ *q,double lo,double hi,double growth,double r,int first,
                                         double *x,unsigned char *why,int *by)
{
    int np=q->np,nv=0,ok=-1,sides=0;
    double *end=malloc(2*(size_t)np*sizeof *end),*width=malloc(2*(size_t)np*sizeof *width),*cap=malloc((size_t)np*sizeof *cap);
    int *cells=calloc((size_t)np,sizeof *cells);
    mk_fdtd_auto_field_ f={0};
    if (!end || !width || !cap || !cells) goto finish;
    /* whole refinements split cells, with their caps; between them the caps are found anew */
#if defined(MK_MUTATE) && MK_MUTATE == 3087
    const double whole=ceil(r*(1-1e-12)); /* as many as at the next whole number */
#else
    const double whole=floor(r*(1+1e-12));
#endif
    memcpy(cap,r-whole<=1e-12*r?q->cap:q->size,(size_t)np*sizeof *cap);
    for (int j=0;j<np;j++) sides|=q->plane[j].side;
    for (int round=0;round<4000;round++) {
        for (int j=0;j<np;j++) end[2*j]=end[2*j+1]=q->plane[j].x;
        for (int j=0;j<np;j++) if (q->plane[j].side) {
            /* the edge cell takes at most a third of the room on either side */
            double room=fmin(q->plane[j].x-q->plane[j-1].x,q->plane[j+1].x-q->plane[j].x);
            mk_fdtd_auto_ends_(q->plane+j,fmin(cap[j],room/3)/r,end+2*j);
        }
        if (sides) mk_fdtd_auto_field_free_(&f); /* an edge's cell moves with its cap */
        if (!f.x && !mk_fdtd_auto_paint_(&f,&q->need,lo,hi,end,2*np,0.5*log(growth))) goto finish;
        for (int j=0;j<np;j++) for (int k=0;k<2;k++) {
            int i=mk_fdtd_auto_after_(f.x,f.n+1,end[2*j+k],0);
            f.v[i]=fmin(f.v[i],cap[j]);
        }
        mk_fdtd_auto_limit_(&f);
        double total=1;
        for (int j=0;j+1<np;j++) {
            int a=mk_fdtd_auto_after_(f.x,f.n+1,end[2*j+1],0),b=mk_fdtd_auto_after_(f.x,f.n+1,end[2*j+2],0);
            double s=mk_fdtd_auto_steps_(&f,a,b,0,NULL);
            if (!(s<INT_MAX/4)) goto finish;
#if defined(MK_MUTATE) && MK_MUTATE == 3067
            double n=fmax(1,ceil(s*(1-1e-9))),e[2]; /* refinement is not read */
#else
            double n=fmax(first?1:whole*q->cells[j],ceil(r*s*(1-1e-9))),e[2];
#endif
            total+=n+(q->plane[j].side!=0);
            if (!(total<INT_MAX/4)) goto finish;
            cells[j]=(int)n;
            /* the first and last widths */
            e[0]=e[1]=end[2*j+2]-end[2*j+1];
            if (n>1) { /* the span's own map, asked for its ends only */
                double len[3],u[3],top,one=s/n;
                for (int k=0;k<2;k++) {
                    double left=one,w=0;
                    for (int i=k?b-1:a;i>=a && i<b && left>0;i+=k?-1:1) {
                        double here=mk_fdtd_auto_pieces_(&f,i,len,u,&top);
                        if (here<=left) { w+=f.x[i+1]-f.x[i]; left-=here; continue; }
                        int near_=k?2:0; double v=f.v[k?i+1:i];
                        if (left<=u[near_]) w+=v*expm1(f.slope*left)/f.slope;
                        else if (left<=u[near_]+u[1]) w+=len[near_]+(left-u[near_])*top;
                        else w+=f.x[i+1]-f.x[i]-f.v[k?i:i+1]*expm1(f.slope*(here-left))/f.slope;
                        left=0;
                    }
                    e[k]=w;
                }
            }
            width[2*j]=e[0]; width[2*j+1]=e[1];
        }
        nv=(int)total;
        int worse=0;
        for (int j=0;j<np;j++) {
            double least=HUGE_VAL,most=0,w[3]={0,0,0}; int m=0;
            if (j) w[m++]=width[2*j-1];
            if (q->plane[j].side) w[m++]=end[2*j+1]-end[2*j];
            if (j+1<np) w[m++]=width[2*j];
            for (int k=0;k<m;k++) { least=fmin(least,w[k]); most=fmax(most,w[k]); }
#if defined(MK_MUTATE) && MK_MUTATE == 3066
            if (most>100*growth*least) { /* joins are left as they fall */
#else
            if (most>0.999*growth*least) {
#endif
                double to=sqrt(growth)*least*r; /* widths at this refinement, sizes at 1 */
                cap[j]=to<cap[j]*(1-1e-6)?to:cap[j]*0.97;
                worse=1;
            }
        }
        if (!worse) { ok=nv; break; }
    }
    if (ok>=0 && first) { memcpy(q->cells,cells,(size_t)np*sizeof *cells); memcpy(q->cap,cap,(size_t)np*sizeof *cap); }
    if (ok<0 || !x) goto finish;
    nv=0; x[0]=lo; why[0]=MK_RGRID_BOUNDARY;
    for (int j=0;j+1<np;j++) {
        int a=mk_fdtd_auto_after_(f.x,f.n+1,end[2*j+1],0),b=mk_fdtd_auto_after_(f.x,f.n+1,end[2*j+2],0);
        int n=cells[j]; /* from vertex nv to nv+n */
        mk_fdtd_auto_steps_(&f,a,b,n,x+nv+1);
        for (int k=0;k<n;k++) {
            double left=x[nv+k],right=k+1<n?x[nv+k+1]:end[2*j+2],mid=0.5*left+0.5*right;
            int i; double h=mk_fdtd_auto_width_at_(&f,mid,&i);
            by[nv+k]=q->cells[j]==1 && right-left<0.999*f.cap[i]/r?-2-j:h<f.cap[i]*(1-1e-9) || f.by[i]<0?-1:f.by[i];
            if (k+1<n) why[nv+k+1]=by[nv+k]==-1?MK_RGRID_RATIO:by[nv+k]<-1?MK_RGRID_FIXED:
                q->need.v[by[nv+k]].why==MK_FDTD_AUTO_BY_WAVELENGTH?MK_RGRID_WAVELENGTH:
                q->need.v[by[nv+k]].why==MK_FDTD_AUTO_BY_PART?MK_FDTD_AUTO_REASON_PART:MK_FDTD_AUTO_REASON_GAP;
        }
        nv+=n;
        x[nv]=end[2*j+2]; why[nv]=j+2==np?MK_RGRID_BOUNDARY:MK_RGRID_FIXED;
        if (q->plane[j+1].side) {
            why[nv]=MK_RGRID_METAL; by[nv]=-2-(j+1);
            x[++nv]=end[2*j+3]; why[nv]=MK_RGRID_METAL;
        }
    }
    if (nv+1!=ok) ok=-1;
finish:
    free(end); free(width); free(cap); free(cells); mk_fdtd_auto_field_free_(&f);
    return ok;
}

/* A part of the background's own material asks for no cells. */
static inline int mk_fdtd_auto_filler_(const mk_fdtd_auto_scene *s,const mk_fdtd_auto_shape *sh,int conductor)
{
    if (conductor || sh->kind==MK_FDTD_AUTO_SHEET) return 0;
    const mk_fdtd_auto_material *m=s->materials+sh->material,*air=s->materials;
    return m->eps_r==air->eps_r && m->mu_r==air->mu_r && m->sigma==air->sigma && !m->npoles && !air->npoles;
}

/* Sizes and planes of one axis at refinement 1. */
static inline const char *mk_fdtd_auto_plan_axis_(mk_fdtd_auto_line_axis_ *q,const mk_fdtd_auto_scene *s,const mk_fdtd_auto_geom *g,
                                                  const mk_fdtd_auto_sizes_ *z,const unsigned char *conductor,const double *index,
                                                  double base_step,double lo,double hi,int a,double growth,size_t capacity)
{
    const double part=s->cells_part>0?s->cells_part:1,across=s->cells_gap>0?s->cells_gap:mk_fdtd_auto_cells_per_wave(s->phase_error);
    const double slot=s->cells_slot>0?s->cells_slot:1,floor_=s->min_cell[a];
    const char *err="axis workspace allocation failed";
    mk_fdtd_auto_key_ *key=malloc(capacity*sizeof *key);
    mk_fdtd_auto_plane_ *cand=NULL; mk_fdtd_auto_pair_ *pair=NULL; double *taken=NULL;
    mk_fdtd_auto_field_ f={0};
    int nt=0;
    if (!key) goto finish;
    mk_fdtd_auto_need_add_(&q->need,lo,hi,base_step/index[0],MK_FDTD_AUTO_BY_WAVELENGTH,-1,-1);
    for (size_t i=0;i<g->n;i++) {
        const mk_fdtd_auto_shape *sh=g->item[i].shape;
        if (sh->kind==MK_FDTD_AUTO_MESH && sh->nt>nt) nt=sh->nt;
        if (sh->kind!=MK_FDTD_AUTO_SHEET && !conductor[i])
#if defined(MK_MUTATE) && MK_MUTATE == 3065
            mk_fdtd_auto_need_add_(&q->need,g->item[i].lo[a],g->item[i].hi[a],base_step/index[0],MK_FDTD_AUTO_BY_WAVELENGTH,(int)i,-1); /* the wavelength in air */
#else
            mk_fdtd_auto_need_add_(&q->need,g->item[i].lo[a],g->item[i].hi[a],base_step/index[sh->material],MK_FDTD_AUTO_BY_WAVELENGTH,(int)i,-1);
#endif
    }
    for (size_t u=0;u<z->n;u++) {
        const mk_fdtd_auto_point_ *p=z->p+u;
        double n=fabs(p->n[a]);
        if (!(n>1e-6)) continue;
        if (p->thick<HUGE_VAL && !mk_fdtd_auto_filler_(s,g->item[p->shape].shape,conductor[p->shape])) {
            /* one cell further: the cells that straddle its faces are no wider */
            double far_=p->p[a]-p->thick*p->n[a],h=fmax(p->thick,z->part[p->shape])/(part*n);
#if defined(MK_MUTATE) && MK_MUTATE == 3068
            h/=n; /* a sloping wall crossed as if it were thicker */
#endif
            mk_fdtd_auto_need_add_(&q->need,fmin(p->lo[a],far_)-h,fmax(p->hi[a],far_)+h,h,MK_FDTD_AUTO_BY_PART,p->shape,-1);
        }
        if (p->kind!=MK_FDTD_AUTO_OPEN_ && (p->kind==MK_FDTD_AUTO_DRIVEN_ || s->cells_slot>=0)) {
            int driven=p->kind==MK_FDTD_AUTO_DRIVEN_;
            double far_=p->p[a]+p->gap*p->n[a],least=(driven?z->gap:p->kind==MK_FDTD_AUTO_APART_?z->slot:z->join)[p->shape];
            mk_fdtd_auto_need_add_(&q->need,fmin(p->lo[a],far_),fmax(p->hi[a],far_),fmax(p->gap,least)/((driven?across:slot)*n),
                                   driven?MK_FDTD_AUTO_BY_GAP:MK_FDTD_AUTO_BY_SLOT,p->shape,p->other<(int)g->n?p->other:-1);
        }
    }
    for (size_t i=0;i<s->nports;i++)
        mk_fdtd_auto_need_add_(&q->need,s->ports[i].start[a],s->ports[i].end[a],(s->ports[i].end[a]-s->ports[i].start[a])/across,
                               MK_FDTD_AUTO_BY_GAP,-2-(int)i,-1);
    if (q->need.bad) goto finish;
#if defined(MK_MUTATE) && MK_MUTATE == 3074
    if (0) /* the least size is not read */
#endif
    if (floor_>0) for (size_t i=0;i<q->need.n;i++) q->need.v[i].h=fmax(q->need.v[i].h,floor_);
    qsort(q->need.v,q->need.n,sizeof *q->need.v,mk_fdtd_auto_need_sort_);
    if (!mk_fdtd_auto_paint_(&f,&q->need,lo,hi,NULL,0,0.5*log(growth))) goto finish;
    size_t nk=mk_fdtd_auto_keys_(s,g,a,lo,hi,key);
    if (nk<2 || key[0].x!=lo || key[nk-1].x!=hi) { err="shape or port outside the supplied domain"; goto finish; }
    int nc=0,np=0;
    pair=malloc((nt?(size_t)nt:1)*sizeof *pair);
    if (!pair) goto finish;
    for (size_t i=0;i<g->n;i++) if (g->item[i].shape->kind==MK_FDTD_AUTO_MESH) { nc+=2; mk_fdtd_auto_flats_(g->item+i,(int)i,a,pair,NULL,&nc); }
    cand=malloc((nc?(size_t)nc:1)*sizeof *cand); taken=malloc((nk+(size_t)nc)*sizeof *taken);
    q->plane=malloc((nk+(size_t)nc)*sizeof *q->plane); q->flat=malloc((nc?(size_t)nc:1)*sizeof *q->flat);
    if (!cand || !taken || !q->plane || !q->flat) goto finish;
    nc=0;
    for (size_t i=0;i<g->n;i++) if (g->item[i].shape->kind==MK_FDTD_AUTO_MESH) {
        const mk_fdtd_auto_item *it=g->item+i;
        const double w=(it->hi[(a+1)%3]-it->lo[(a+1)%3])*(it->hi[(a+2)%3]-it->lo[(a+2)%3]),tol=it->tol[a];
        int from=nc; nc+=2;
        for (int e=0;e<2;e++) cand[from+e]=(mk_fdtd_auto_plane_){e?it->hi[a]:it->lo[a],w,0,(int)i,conductor[i]?1:2,0};
        mk_fdtd_auto_flats_(it,(int)i,a,pair,cand,&nc);
        for (int j=from+2;j<nc;j++) {
            int e=cand[j].x-it->lo[a]<=tol?0:it->hi[a]-cand[j].x<=tol?1:-1;
            q->flat[q->nflat++]=cand[j];
            if (e>=0) { cand[from+e].flat=1; q->flat[q->nflat-1].x=cand[from+e].x; cand[j--]=cand[--nc]; } /* a flat extent is one plane */
        }
        if (it->lo[a]<lo || it->hi[a]>hi) { err="shape or port outside the supplied domain"; goto finish; }
    }
    qsort(cand,(size_t)nc,sizeof *cand,mk_fdtd_auto_rank_);
    for (size_t i=0;i<nk;i++) { /* name a shape, a port or the domain */
        int who=-1;
        for (size_t j=0;j<g->n && who<0 && i && i+1<nk;j++)
            if (g->item[j].shape->kind!=MK_FDTD_AUTO_MESH && key[i].x>=g->item[j].lo[a] && key[i].x<=g->item[j].hi[a]) who=(int)j;
        for (size_t j=0;j<s->nports;j++) if (s->ports[j].start[a]==key[i].x || s->ports[j].end[a]==key[i].x) who=-2-(int)j;
        q->plane[np++]=(mk_fdtd_auto_plane_){key[i].x,0,key[i].side,who,0,0};
        taken[i]=key[i].x;
    }
    size_t have=nk;
    double narrow=HUGE_VAL; /* the narrowest cell the sizes and the fixed planes ask for */
    for (int i=0;i<=f.n;i++) narrow=fmin(narrow,f.v[i]);
    for (size_t i=1;i<nk;i++) narrow=fmin(narrow,taken[i]-taken[i-1]);
    for (int i=0;i<nc;i++) {
        double x=cand[i].x,h=mk_fdtd_auto_width_at_(&f,x,NULL),least=0.5*h;
#if !defined(MK_MUTATE) || MK_MUTATE != 3079 /* a flat face gives way as a round one does */
        if (cand[i].flat) least=fmin(least,narrow*(1-1e-9));
#endif
#if !defined(MK_MUTATE) || MK_MUTATE != 3089 /* the sheet's edge keeps its place in a cell and the face gives way */
        if (cand[i].flat) for (size_t k=0;k<nk;k++) /* a face flush with a sheet's edge: the face has the plane, as a box's has */
            if (q->plane[k].side && fabs(q->plane[k].x-x)<=g->item[cand[i].shape].tol[a]) q->plane[k].side=0;
#endif
        int j=mk_fdtd_auto_after_(taken,(int)have,x,0);
#if defined(MK_MUTATE) && MK_MUTATE == 3051
        least=0; /* every candidate is a plane */
#endif
        if ((j<(int)have && taken[j]-x<=least) || (j && x-taken[j-1]<=least)) continue;
        memmove(taken+j+1,taken+j,(have-(size_t)j)*sizeof *taken);
        taken[j]=x; have++;
        q->plane[np++]=cand[i];
    }
    qsort(q->plane,(size_t)np,sizeof *q->plane,mk_fdtd_auto_place_);
    q->np=np;
    q->cells=calloc((size_t)np,sizeof *q->cells); q->cap=malloc((size_t)np*sizeof *q->cap); q->size=malloc((size_t)np*sizeof *q->size);
    if (!q->cells || !q->cap || !q->size) goto finish;
    for (int j=0;j<np;j++) q->size[j]=q->cap[j]=mk_fdtd_auto_width_at_(&f,q->plane[j].x,NULL);
    if (mk_fdtd_auto_vertices_(q,lo,hi,growth,1,1,NULL,NULL,NULL)<2) { err="required coordinates cannot be resolved"; goto finish; }
    err=NULL;
finish:
    free(key); free(cand); free(pair); free(taken); mk_fdtd_auto_field_free_(&f);
    return err;
}
#endif
