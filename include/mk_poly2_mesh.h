/* Constrained Delaunay triangles of closed planar contours, with optional edge refinement.
   mk_poly2_triangulate(set, max_edge, out) takes integer rings. mk_poly2_triangulate_q
   takes an exact polygon result as input. Inside is odd crossing parity, independent of ring
   orientation. Rings may touch at vertices. Split a proper crossing first with mk_poly2_simplify.
   The output vertices are homogeneous rationals and tri[t] contains three counterclockwise
   vertex indices. Each boundary edge is present, possibly as a chain through vertices on it.
   max_edge = 0 keeps the original vertices. A positive finite max_edge bounds every triangle
   edge in the input units. Call mk_poly2_mesh_free on the result. Initialize *out to {0}; a
   successful call replaces its contents and a failed call (-1) preserves them. Empty sets succeed.

   Noncrossing diagonals complete the boundary to a plane triangulation. Crossing a ring edge
   toggles the fill of the adjacent face. Flipping an interior edge whose opposite vertex lies
   below its incident triangle's lifted plane strictly decreases the integral of the interpolated
   paraboloid z=x*x+y*y, so flips terminate and every unconstrained edge is locally Delaunay.
   A common affine subdivision of each seed triangle preserves shared and boundary edges. The
   refined result is legalized and its lengths are checked exactly against the binary64 limit.
   Index and allocation counts are checked. Exact-result input components must have at most 500
   significant bits after reduction, also for the refined points. Integer inputs and segment
   intersections across the int64_t range fit. Seed construction tests O(n^3) segment pairs and
   vertices in total, with O(n) storage. Output allocation grows with the requested resolution. */
#ifndef MK_POLY2_MESH_H
#define MK_POLY2_MESH_H

#include "mk_poly2_exact.h"
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    mk_poly2_q *p;
    size_t n;
    size_t (*tri)[3];
    size_t nt;
} mk_poly2_mesh;

static inline void mk_poly2_mesh_free(mk_poly2_mesh *m)
{
    if (m) {
        free(m->p);
        free(m->tri);
        *m = (mk_poly2_mesh){0};
    }
}

typedef struct { size_t a,b; int boundary; } mk_p2_me_;
typedef struct { size_t v[3], adj[3]; } mk_p2_mt_;
typedef struct { size_t lo,hi,t; int k; } mk_p2_mside_;
typedef struct { mk_poly2_q *p; size_t n; mk_p2_mt_ *t; size_t nt; } mk_p2_mwork_;
typedef struct { const mk_poly2_q *p; size_t n; const size_t *end; size_t nr; } mk_p2_minput_;

static inline void mk_p2_mclear_(mk_p2_mwork_ *m)
{
    free(m->p); free(m->t); *m = (mk_p2_mwork_){0};
}

static inline int mk_p2_msize_(size_t a, size_t b, size_t *r)
{
    if (a && b > SIZE_MAX / a) return 0;
    *r = a*b;
    return 1;
}

static inline void *mk_p2_marray_(size_t n, size_t s)
{
    return n <= SIZE_MAX/s ? malloc((n ? n : 1)*s) : NULL;
}

static inline int mk_p2_mcoord_(mk_poly2_q q)
{
    return mk_p2_ok(q.x) && mk_p2_ok(q.y) && mk_p2_ok(q.w) && q.w.n>0 &&
           mk_p2_bits(q.x)<=500 && mk_p2_bits(q.y)<=500 && mk_p2_bits(q.w)<=500;
}

static inline int mk_p2_msame_(mk_poly2_q a, mk_poly2_q b)
{
    return !mk_p2_qcmp(a,b,0) && !mk_p2_qcmp(a,b,1);
}

typedef struct { const mk_poly2_q *p; double (*xy)[2]; } mk_p2_mgeom_;

/* A common positive denominator can be omitted in comparisons and turns. Its numerators
   are exact binary64 integers when all bits below their top 53 are zero. */
static inline int mk_p2_mbinary_(mk_poly2_z z)
{
    int low=mk_p2_bits(z)-53;
    for (int i=0;low>0;++i,low-=32) {
        uint32_t mask=low>=32 ? UINT32_MAX : (UINT32_C(1)<<low)-1;
        if (z.d[i]&mask) return 0;
    }
    return 1;
}

static inline mk_p2_mgeom_ mk_p2_mgeomof_(const mk_poly2_q *p, size_t n, double (*xy)[2])
{
    for (size_t i=0;xy && i<n;++i) {
        if (mk_p2_cmp(p[i].w,p[0].w) || !mk_p2_mbinary_(p[i].x) || !mk_p2_mbinary_(p[i].y))
            return (mk_p2_mgeom_){p,NULL};
        xy[i][0]=mk_p2_double(p[i].x); xy[i][1]=mk_p2_double(p[i].y);
    }
    return (mk_p2_mgeom_){p,xy};
}

static inline int mk_p2_mcmp_(const mk_p2_mgeom_ *g, size_t a, size_t b, int axis)
{
    if (!g->xy) return mk_p2_qcmp(g->p[a],g->p[b],axis);
    double x=g->xy[a][axis],y=g->xy[b][axis];
    return (x>y)-(x<y);
}

static inline int mk_p2_mort_(const mk_p2_mgeom_ *g, size_t a, size_t b, size_t c)
{
#ifdef MK_HULL2_H
    if (g->xy) return mk_orient2(g->xy[a],g->xy[b],g->xy[c]);
#endif
    return mk_p2_qort(g->p[a],g->p[b],g->p[c]);
}

static inline int mk_p2_mcross_(const mk_p2_mgeom_ *g, size_t a, size_t b, size_t c, size_t d)
{
    if (a==c || a==d || b==c || b==d) return 0;
    if (g->xy) for (int i=0;i<2;++i) {
        double x=g->xy[a][i], y=g->xy[b][i], z=g->xy[c][i], w=g->xy[d][i];
        if ((z<x && z<y && w<x && w<y) || (z>x && z>y && w>x && w>y)) return 0;
    }
    int u=mk_p2_mort_(g,a,b,c), v=mk_p2_mort_(g,a,b,d);
    if (u*v>=0) return 0;
    return mk_p2_mort_(g,c,d,a)*mk_p2_mort_(g,c,d,b)<0;
}

static inline int mk_p2_mbetween_(const mk_p2_mgeom_ *g, size_t a, size_t b, size_t k, int axis)
{
    int u=mk_p2_mcmp_(g,k,a,axis),v=mk_p2_mcmp_(g,k,b,axis);
    return u*v<0 && !mk_p2_mort_(g,a,b,k);
}

/* Boundary segments have already been split at all of their vertices. For a diagonal, check
   for an intervening vertex only after ruling out a proper crossing. The last blocking edge
   often rules out the next diagonal as well. Neither shortcut changes insertion order. */
static inline int mk_p2_minsert_(const mk_p2_mgeom_ *g, size_t n, mk_p2_me_ *e,
                                 size_t *ne, size_t cap, size_t a, size_t b, int boundary,
                                 size_t *blocked)
{
    if (a>b) { size_t s=a; a=b; b=s; }
    if (*blocked<*ne && mk_p2_mcross_(g,a,b,e[*blocked].a,e[*blocked].b)) return 0;
    for (size_t j=0;j<*ne;++j) {
        if (e[j].a==a && e[j].b==b) {
            e[j].boundary ^= boundary;
            return 1;
        }
        if (mk_p2_mcross_(g,a,b,e[j].a,e[j].b)) { *blocked=j; return 0; }
    }
    if (!boundary) {
        int axis=!mk_p2_mcmp_(g,a,b,0);
        for (size_t k=0;k<n;++k) if (mk_p2_mbetween_(g,a,b,k,axis)) return 0;
    }
    if (*ne==cap) return 0;
    e[(*ne)++]=(mk_p2_me_){a,b,boundary};
    return 1;
}

static inline int mk_p2_msegments_(const mk_p2_mgeom_ *g, size_t n, const size_t *map,
                                  const size_t *end, size_t nr, mk_p2_me_ *e,
                                  size_t *ne, size_t cap, size_t *line)
{
    size_t start=0,blocked=SIZE_MAX;
    for (size_t r=0; r<nr; ++r) {
        for (size_t j=start; j<end[r]; ++j) {
            size_t a=map[j], b=map[j+1==end[r] ? start : j+1];
            if (a==b) continue;
            int axis = !mk_p2_mcmp_(g,a,b,0);
            int dir = mk_p2_mcmp_(g,b,a,axis);
            size_t nline=1;
            line[0]=a;
            for (size_t k=0;k<n;++k) {
                if (!mk_p2_mbetween_(g,a,b,k,axis)) continue;
                size_t h=nline++;
                while (h>1 && dir*mk_p2_mcmp_(g,line[h-1],k,axis)>0) {
                    line[h]=line[h-1]; --h;
                }
                line[h]=k;
            }
#if defined(MK_MUTATE) && MK_MUTATE == 2237
            if (nline>1) return 0;
#endif
            line[nline++]=b;
            for (size_t h=1;h<nline;++h)
                if (!mk_p2_minsert_(g,n,e,ne,cap,line[h-1],line[h],1,&blocked)) return 0;
        }
        start=end[r];
    }
    for (size_t a=0;a<n;++a) for (size_t b=a+1;b<n;++b)
        (void)mk_p2_minsert_(g,n,e,ne,cap,a,b,0,&blocked);
    return 1;
}

static inline size_t mk_p2_morg_(const mk_p2_me_ *e, size_t h)
{
    return (h & 1u) ? e[h/2].b : e[h/2].a;
}

static inline int mk_p2_mangle_(const mk_p2_mgeom_ *g, size_t o, size_t a, size_t b)
{
    int ay=mk_p2_mcmp_(g,a,o,1), by=mk_p2_mcmp_(g,b,o,1);
    int ah=ay<0 || (!ay && mk_p2_mcmp_(g,a,o,0)<0);
    int bh=by<0 || (!by && mk_p2_mcmp_(g,b,o,0)<0);
    return ah!=bh ? ah<bh : mk_p2_mort_(g,o,a,b)>0;
}

/* Sort outgoing half-edges around each vertex. The clockwise predecessor of the reverse half-edge
   continues the face on the left. Every bounded face in the maximal graph is a CCW triangle. */
static inline int mk_p2_mfaces_(mk_p2_mwork_ *m, const mk_p2_mgeom_ *geom, const mk_p2_me_ *e, size_t ne,
                               size_t *start, size_t *cursor, size_t *order, size_t *next,
                               size_t *face, signed char *fill)
{
    const size_t nh=2*ne;
    memset(start,0,(m->n+1)*sizeof(*start));
    for (size_t h=0;h<nh;++h) ++start[1+mk_p2_morg_(e,h)];
    for (size_t j=1;j<=m->n;++j) start[j]+=start[j-1];
    memcpy(cursor,start,m->n*sizeof(*cursor));
    for (size_t h=0;h<nh;++h) order[cursor[mk_p2_morg_(e,h)]++]=h;
    for (size_t v=0;v<m->n;++v) {
        size_t lo=start[v],hi=start[v+1];
        for (size_t j=lo+1;j<hi;++j) {
            size_t h=order[j],k=j;
            while (k>lo && mk_p2_mangle_(geom,v,mk_p2_morg_(e,h^1u),mk_p2_morg_(e,order[k-1]^1u))) {
                order[k]=order[k-1]; --k;
            }
            order[k]=h;
        }
        for (size_t j=lo;j<hi;++j) next[order[j]^1u]=order[j==lo ? hi-1 : j-1];
    }
    for (size_t h=0;h<nh;++h) face[h]=SIZE_MAX;
    size_t nf=0, outside=SIZE_MAX;
    for (size_t h=0;h<nh;++h) if (face[h]==SIZE_MAX) {
        size_t g=h,len=0,v[3]={0,0,0};
        do {
            if (len<3) v[len]=mk_p2_morg_(e,g);
            face[g]=nf; ++len; g=next[g];
        } while (g!=h);
        if (len==3 && mk_p2_mort_(geom,v[0],v[1],v[2])>0)
            memcpy(m->t[nf].v,v,sizeof(v));
        else {
            if (outside!=SIZE_MAX) return 0;
            outside=nf;
        }
        fill[nf++]=-1;
    }
    if (!nf) return 1;
    if (outside==SIZE_MAX) return 0;
    fill[outside]=0;
    size_t known=1;
    while (known<nf) {
        size_t before=known;
        for (size_t j=0;j<ne;++j) {
            size_t a=face[2*j],b=face[2*j+1];
            int toggle=e[j].boundary;
#if defined(MK_MUTATE) && MK_MUTATE == 2233
            toggle=0;
#endif
            if (fill[a]>=0 && fill[b]<0) { fill[b]=(signed char)(fill[a]^toggle); ++known; }
            else if (fill[b]>=0 && fill[a]<0) { fill[a]=(signed char)(fill[b]^toggle); ++known; }
            else if (fill[a]>=0 && fill[b]!=(fill[a]^toggle)) return 0;
        }
        if (known==before) return 0;
    }
    for (size_t j=0;j<nf;++j) {
        int inside=fill[j]>0;
#if defined(MK_MUTATE) && MK_MUTATE == 2242
        inside=j!=outside;
#endif
        if (inside) {
            if (m->nt!=j) memcpy(m->t[m->nt].v,m->t[j].v,3*sizeof(size_t));
            ++m->nt;
        }
    }
    return 1;
}

/* Four lifted coordinates at 500 input bits need at most 4004 product bits, plus
   five bits to sum 24 signed determinant terms. Keep positive and negative terms apart. */
typedef struct { int n; uint32_t d[128]; } mk_p2_mwide_;

static inline void mk_p2_mprod_(const mk_p2_mwide_ *a, const mk_poly2_z *b, mk_p2_mwide_ *c)
{
    int nb=mk_p2_len(*b);
    c->n=a->n+nb;
    memset(c->d,0,(size_t)c->n*sizeof(*c->d));
    for (int i=0;i<a->n;++i) {
        uint64_t carry=0;
        for (int j=0;j<nb;++j) {
            uint64_t word=(uint64_t)a->d[i]*b->d[j]+c->d[i+j]+carry;
            c->d[i+j]=(uint32_t)word; carry=word>>32;
        }
        c->d[i+nb]=(uint32_t)carry;
    }
    while (c->n && !c->d[c->n-1]) --c->n;
}

static inline void mk_p2_macc_(mk_p2_mwide_ *a, const mk_p2_mwide_ *b)
{
    int n=a->n>b->n ? a->n : b->n;
    uint64_t carry=0;
    for (int i=0;i<n;++i) {
        uint64_t word=(i<a->n ? (uint64_t)a->d[i] : 0)+(i<b->n ? b->d[i] : 0)+carry;
        a->d[i]=(uint32_t)word; carry=word>>32;
    }
    a->n=n;
    if (carry) a->d[a->n++]=(uint32_t)carry;
}

static inline int mk_p2_mwbits_(const mk_p2_mwide_ *a)
{
    if (!a->n) return 0;
    int bits=32*(a->n-1);
    uint32_t d=a->d[a->n-1];
    while (d) { ++bits; d>>=1; }
    return bits;
}

/* Compare a and b*2^shift without materializing a possibly enormous or fractional power of two. */
static inline int mk_p2_mwcmp_(const mk_p2_mwide_ *a, const mk_p2_mwide_ *b, int shift)
{
    if (!a->n || !b->n) return (a->n>0)-(b->n>0);
    int ab=mk_p2_mwbits_(a), bb=mk_p2_mwbits_(b)+shift;
    if (ab!=bb) return (ab>bb)-(ab<bb);
    int lo=shift<0 ? shift : 0;
    for (int k=ab-1;k>=lo;--k) {
        int j=k-shift;
        unsigned x=k<0 ? 0u : (a->d[k/32]>>(k%32))&1u;
        unsigned y=j<0 ? 0u : (b->d[j/32]>>(j%32))&1u;
        if (x!=y) return x>y ? 1 : -1;
    }
    return 0;
}

static inline mk_p2_mwide_ mk_p2_msquare_(mk_poly2_z a)
{
    mk_p2_mwide_ v={0},r;
    v.n=mk_p2_len(a);
    memcpy(v.d,a.d,(size_t)v.n*sizeof(*v.d));
    mk_p2_mprod_(&v,&a,&r);
    return r;
}

static inline int mk_p2_mcircle_(const mk_poly2_q *a, const mk_poly2_q *b,
                                const mk_poly2_q *c, const mk_poly2_q *d)
{
    if (!mk_p2_cmp(a->w,d->w) && !mk_p2_cmp(b->w,d->w) && !mk_p2_cmp(c->w,d->w)) {
        mk_poly2_z x[3]={mk_p2_sub(a->x,d->x),mk_p2_sub(b->x,d->x),mk_p2_sub(c->x,d->x)};
        mk_poly2_z y[3]={mk_p2_sub(a->y,d->y),mk_p2_sub(b->y,d->y),mk_p2_sub(c->y,d->y)};
        mk_poly2_z det=mk_p2_i(0);
        for (int i=0;i<3;++i) {
            int j=(i+1)%3,k=(i+2)%3;
            mk_poly2_z lift=mk_p2_add(mk_p2_mul(x[i],x[i]),mk_p2_mul(y[i],y[i]));
            det=mk_p2_add(det,mk_p2_mul(lift,mk_p2_cross(x[j],y[j],x[k],y[k])));
        }
        if (mk_p2_ok(det)) return mk_p2_sgn(det);
    }
    const mk_poly2_q *q[4]={a,b,c,d};
    mk_poly2_z row[4][4];
    for (int i=0;i<4;++i) {
        row[i][0]=mk_p2_mul(q[i]->x,q[i]->w); row[i][1]=mk_p2_mul(q[i]->y,q[i]->w);
        row[i][2]=mk_p2_add(mk_p2_mul(q[i]->x,q[i]->x),mk_p2_mul(q[i]->y,q[i]->y));
        row[i][3]=mk_p2_mul(q[i]->w,q[i]->w);
    }
    mk_p2_mwide_ sum[2]={{0},{0}}, v[2];
    for (int i=0;i<4;++i) for (int j=0;j<4;++j) if (j!=i)
        for (int k=0;k<4;++k) if (k!=i && k!=j) {
            int l=6-i-j-k, col[4]={i,j,k,l};
            int parity=((i>j)+(i>k)+(i>l)+(j>k)+(j>l)+(k>l))%2;
            v[0].n=1; v[0].d[0]=1;
            for (int h=0;h<4;++h) {
                const mk_poly2_z *s=&row[h][col[h]];
                if (!s->n) { v[0].n=0; break; }
                parity^=s->n<0;
                mk_p2_mprod_(&v[h%2],s,&v[(h+1)%2]);
            }
            mk_p2_macc_(&sum[parity],&v[0]);
        }
    int sign=mk_p2_mwcmp_(&sum[0],&sum[1],0);
#if defined(MK_MUTATE) && MK_MUTATE == 2240
    sign=0;
#endif
    return sign;
}

static inline int mk_p2_msidecmp_(const void *lhs, const void *rhs)
{
    const mk_p2_mside_ *a=lhs,*b=rhs;
    if (a->lo!=b->lo) return a->lo<b->lo ? -1 : 1;
    return (a->hi>b->hi)-(a->hi<b->hi);
}

static inline int mk_p2_madj_(mk_p2_mwork_ *m)
{
    if (m->nt>SIZE_MAX/3) return 0;
    size_t ns=3*m->nt;
    mk_p2_mside_ *s=mk_p2_marray_(ns,sizeof(*s));
    if (!s) return 0;
    for (size_t t=0;t<m->nt;++t) for (int k=0;k<3;++k) {
        size_t a=m->t[t].v[k],b=m->t[t].v[(k+1)%3];
        s[3*t+(size_t)k]=(mk_p2_mside_){a<b ? a:b,a<b ? b:a,t,k};
        m->t[t].adj[k]=SIZE_MAX;
    }
    qsort(s,ns,sizeof(*s),mk_p2_msidecmp_);
    for (size_t i=0;i<ns;) {
        size_t j=i+1;
        while (j<ns && s[i].lo==s[j].lo && s[i].hi==s[j].hi) ++j;
        if (j-i>2) { free(s); return 0; }
        if (j-i==2) {
            m->t[s[i].t].adj[s[i].k]=s[i+1].t; m->t[s[i+1].t].adj[s[i+1].k]=s[i].t;
        }
        i=j;
    }
    free(s);
    return 1;
}

static inline int mk_p2_mback_(const mk_p2_mt_ *t, size_t who)
{
    for (int k=0;k<3;++k) if (t->adj[k]==who) return k;
    return -1;
}

static inline int mk_p2_mlegal_(mk_p2_mwork_ *m)
{
    if (!mk_p2_madj_(m)) return 0;
    int changed;
    do {
        changed=0;
        for (size_t t=0;t<m->nt;++t) for (int k=0;k<3;++k) {
            size_t u=m->t[t].adj[k];
            if (u==SIZE_MAX || u<=t) continue;
            int l=mk_p2_mback_(&m->t[u],t);
            if (l<0) return 0;
            size_t a=m->t[t].v[k],b=m->t[t].v[(k+1)%3];
            size_t c=m->t[t].v[(k+2)%3],d=m->t[u].v[(l+2)%3];
            const mk_poly2_q *p=m->p;
            if (mk_p2_qort(p[c],p[a],p[d])<=0 || mk_p2_qort(p[d],p[b],p[c])<=0) continue;
            if (mk_p2_mcircle_(p+a,p+b,p+c,p+d)<=0) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 2234
            continue;
#endif
            size_t ca=m->t[t].adj[(k+2)%3],bc=m->t[t].adj[(k+1)%3];
            size_t ad=m->t[u].adj[(l+1)%3],db=m->t[u].adj[(l+2)%3];
            if (ad!=SIZE_MAX) {
                int s=mk_p2_mback_(&m->t[ad],u); if (s<0) return 0; m->t[ad].adj[s]=t;
            }
            if (bc!=SIZE_MAX) {
                int s=mk_p2_mback_(&m->t[bc],t); if (s<0) return 0; m->t[bc].adj[s]=u;
            }
            m->t[t]=(mk_p2_mt_){{c,a,d},{ca,ad,u}};
            m->t[u]=(mk_p2_mt_){{d,b,c},{db,bc,t}};
            changed=1;
        }
    } while (changed);
    return 1;
}

static inline int mk_p2_mseed_(const mk_p2_minput_ *in, mk_p2_mwork_ *m)
{
    size_t count=in->n;
    if (!count) return 1;
    if (count>SIZE_MAX/6-2) return 0;
    size_t cap=3*count;
    m->p=mk_p2_marray_(count,sizeof(*m->p));
    m->t=mk_p2_marray_(2*count+1,sizeof(*m->t));
    mk_p2_me_ *e=mk_p2_marray_(cap,sizeof(*e));
    size_t *map=mk_p2_marray_(count,sizeof(*map)), *a=mk_p2_marray_(count+1,sizeof(*a));
    size_t *b=mk_p2_marray_(count+1,sizeof(*b)), *order=mk_p2_marray_(2*cap,sizeof(*order));
    size_t *next=mk_p2_marray_(2*cap,sizeof(*next)), *face=mk_p2_marray_(2*cap,sizeof(*face));
    signed char *fill=mk_p2_marray_(2*count+1,sizeof(*fill));
    int ok=0;
    if (!m->p || !m->t || !e || !map || !a || !b || !order || !next || !face || !fill) goto done;
    for (size_t j=0;j<count;++j) {
        mk_poly2_q q=in->p[j];
        if (!mk_p2_valid_z(q.x) || !mk_p2_valid_z(q.y) || !mk_p2_valid_z(q.w) || q.w.n<=0) goto done;
        q=mk_p2_qreduce(q);
#if defined(MK_MUTATE) && MK_MUTATE == 2238
        mk_poly2_i snapped;
        if (mk_poly2_snap(q,&snapped)) goto done;
        q=mk_p2_qi(snapped);
#endif
        if (!mk_p2_mcoord_(q)) goto done;
        size_t k=0;
        while (k<m->n && !mk_p2_msame_(m->p[k],q)) ++k;
        if (k==m->n) m->p[m->n++]=q;
        map[j]=k;
    }
    size_t ne=0;
    double (*xy)[2]=mk_p2_marray_(m->n,sizeof *xy);
    mk_p2_mgeom_ geom=mk_p2_mgeomof_(m->p,m->n,xy);
    if (mk_p2_msegments_(&geom,m->n,map,in->end,in->nr,e,&ne,cap,a))
        ok=mk_p2_mfaces_(m,&geom,e,ne,a,b,order,next,face,fill);
    free(xy);
 done:
    free(fill); free(face); free(next); free(order); free(b); free(a); free(map); free(e);
    return ok && mk_p2_mlegal_(m);
}

static inline void mk_p2_mdiff_(mk_poly2_q a, mk_poly2_q b, mk_poly2_z *x,
                               mk_poly2_z *y, mk_poly2_z *w)
{
    if (!mk_p2_cmp(a.w,b.w)) {
        *x=mk_p2_sub(a.x,b.x); *y=mk_p2_sub(a.y,b.y); *w=a.w;
    } else {
        *x=mk_p2_cross(a.x,a.w,b.x,b.w); *y=mk_p2_cross(a.y,a.w,b.y,b.w);
        *w=mk_p2_mul(a.w,b.w);
    }
}

typedef struct { mk_poly2_z mant; int power; } mk_p2_mlimit_;

static inline mk_p2_mlimit_ mk_p2_mlimitof_(double limit)
{
    int exponent;
    double fraction=frexp(limit,&exponent);
    return (mk_p2_mlimit_){mk_p2_i((int64_t)ldexp(fraction,53)),exponent-53};
}

static inline int mk_p2_mtoolong_(mk_poly2_q a, mk_poly2_q b, mk_p2_mlimit_ lim, double *length)
{
    mk_poly2_z x,y,w;
    mk_p2_mdiff_(a,b,&x,&y,&w);
    if (length) {
        *length=hypot(mk_p2_ratio(x,w),mk_p2_ratio(y,w));
    }
    mk_p2_mwide_ xx=mk_p2_msquare_(x), yy=mk_p2_msquare_(y);
    mk_p2_mwide_ rhs=mk_p2_msquare_(mk_p2_mul(w,lim.mant));
    mk_p2_macc_(&xx,&yy);
    int longer=mk_p2_mwcmp_(&xx,&rhs,2*lim.power)>0;
#if defined(MK_MUTATE) && MK_MUTATE == 2241
    double den=mk_p2_double(w);
    longer=hypot(mk_p2_double(x)/den,mk_p2_double(y)/den)>ldexp(mk_p2_double(lim.mant),lim.power);
#endif
    return longer;
}

static inline int mk_p2_mfits_(const mk_p2_mwork_ *m, mk_p2_mlimit_ lim, double *longest)
{
    int fits=1;
    if (longest) *longest=0;
    for (size_t t=0;t<m->nt;++t) for (int k=0;k<3;++k) {
        if (m->t[t].adj[k]<t) continue;
        double len;
        mk_poly2_q a=m->p[m->t[t].v[k]],b=m->p[m->t[t].v[(k+1)%3]];
        if (mk_p2_mtoolong_(a,b,lim,longest ? &len : NULL)) fits=0;
        if (longest && len>*longest) *longest=len;
    }
    return fits;
}

static inline double mk_p2_mdiam_(const mk_p2_mwork_ *m)
{
    double result=0;
    for (size_t t=0;t<m->nt;++t) {
        mk_poly2_q q[3];
        for (int k=0;k<3;++k) q[k]=m->p[m->t[t].v[k]];
        double side[3];
        for (int k=0;k<3;++k) {
            mk_poly2_z x,y,w;
            mk_p2_mdiff_(q[k],q[(k+1)%3],&x,&y,&w);
            side[k]=hypot(mk_p2_ratio(x,w),mk_p2_ratio(y,w));
        }
        mk_poly2_z w=mk_p2_mul(q[0].w,mk_p2_mul(q[1].w,q[2].w));
        double area2=mk_p2_ratio(mk_p2_det3(q[0],q[1],q[2]),w);
        double diam=side[0]*side[1]/area2*side[2];
        if (!(diam<=result)) result=diam;
    }
    return result;
}

/* The least common denominator avoids manufacturing factors at the interface between two faces. */
static inline int mk_p2_mblend_(const mk_poly2_q *p[3], const size_t weight[3],
                               size_t count, size_t parts, mk_poly2_q *out)
{
    mk_poly2_z den=p[0]->w;
    for (size_t j=1;j<count;++j) if (mk_p2_cmp(den,p[j]->w)) {
        mk_poly2_z g=mk_p2_gcd(den,p[j]->w);
        den=mk_p2_mul(mk_p2_divexact(den,g),p[j]->w);
    }
    mk_poly2_q q={mk_p2_i(0),mk_p2_i(0),mk_p2_mul(den,mk_p2_i((int64_t)parts))};
    for (size_t j=0;j<count;++j) {
        mk_poly2_z z=mk_p2_i((int64_t)weight[j]);
        if (mk_p2_cmp(den,p[j]->w)) z=mk_p2_mul(z,mk_p2_divexact(den,p[j]->w));
        q.x=mk_p2_add(q.x,mk_p2_mul(z,p[j]->x)); q.y=mk_p2_add(q.y,mk_p2_mul(z,p[j]->y));
    }
    if (!mk_p2_ok(q.x) || !mk_p2_ok(q.y) || !mk_p2_ok(q.w)) return 0;
    *out=mk_p2_qreduce(q);
    return mk_p2_mcoord_(*out);
}

static inline int mk_p2_mrefine_(const mk_p2_mwork_ *seed, double proposed, mk_p2_mwork_ *m)
{
    if (!(proposed>=2) || proposed>=0x1p63 ||
        proposed>sqrt((double)(SIZE_MAX/sizeof(*m->t))/(double)seed->nt)) return 0;
    size_t s=(size_t)ceil(proposed),tot,ns;
    if (!mk_p2_msize_(s,s,&tot) || !mk_p2_msize_(tot,seed->nt,&m->nt)) return 0;
    if (!mk_p2_msize_(s+1,s+2,&ns)) return 0;
    size_t *grid=mk_p2_marray_(ns/2,sizeof(*grid));
    size_t (*bases)[3]=mk_p2_marray_(seed->nt,sizeof(*bases));
    m->t=mk_p2_marray_(m->nt,sizeof(*m->t));
    size_t ne=0;
    for (size_t t=0;t<seed->nt;++t) for (int k=0;k<3;++k)
        if (seed->t[t].adj[k]>=t) ++ne;
    size_t edges,interiors;
    int ok=0;
    if (!mk_p2_msize_(ne,s-1,&edges) || !mk_p2_msize_(seed->nt,(s-1)*(s-2)/2,&interiors) ||
        seed->n>SIZE_MAX-edges || seed->n+edges>SIZE_MAX-interiors) goto done;
    m->n=seed->n+edges+interiors;
    m->p=mk_p2_marray_(m->n,sizeof(*m->p));
    if (!m->p || !m->t || !grid || !bases) goto done;
    memcpy(m->p,seed->p,seed->n*sizeof(*m->p));
    size_t nv=seed->n,nt=0;
    for (size_t t=0;t<seed->nt;++t) for (int k=0;k<3;++k) {
        size_t u=seed->t[t].adj[k];
        if (u<t) continue;
        bases[t][k]=nv;
        if (u!=SIZE_MAX) {
            int l=mk_p2_mback_(&seed->t[u],t); if (l<0) goto done;
            bases[u][l]=nv;
        }
        size_t a=seed->t[t].v[k],b=seed->t[t].v[(k+1)%3];
        const mk_poly2_q *p[3]={seed->p+(a<b ? a:b),seed->p+(a<b ? b:a),NULL};
        for (size_t j=1;j<s;++j) {
            size_t w[3]={s-j,j,0};
            if (!mk_p2_mblend_(p,w,2,s,&m->p[nv++])) goto done;
        }
    }
    for (size_t t=0;t<seed->nt;++t) {
        const size_t *v=seed->t[t].v;
        const mk_poly2_q *p[3]={seed->p+v[0],seed->p+v[1],seed->p+v[2]};
        size_t row=0;
        for (size_t j=0;j<=s;++j) {
            for (size_t i=0;i+j<=s;++i) {
                size_t *at=grid+row+i;
                if (i==s || j==s || (!i && !j)) *at=v[i==s ? 1 : j==s ? 2 : 0];
                else if (!i || !j || i+j==s) {
                    int k=!j ? 0 : !i ? 2 : 1;
                    size_t pos=k==0 ? i : k==1 ? j : s-j;
                    if (v[k]>v[(k+1)%3]) pos=s-pos;
                    *at=bases[t][k]+pos-1;
                } else {
                    size_t w[3]={s-i-j,i,j};
                    if (!mk_p2_mblend_(p,w,3,s,m->p+nv)) goto done;
                    *at=nv++;
                }
            }
            row+=s-j+1;
        }
        row=0;
        for (size_t j=0;j<s;++j) {
            size_t next=row+s-j+1;
            for (size_t i=0;i+j<s;++i) {
                m->t[nt++]=(mk_p2_mt_){{grid[row+i],grid[row+i+1],grid[next+i]},{0}};
                if (i+j+1<s)
                    m->t[nt++]=(mk_p2_mt_){{grid[row+i+1],grid[next+i+1],grid[next+i]},{0}};
            }
            row=next;
        }
    }
    ok=nv==m->n && nt==m->nt;
 done:
    free(grid); free(bases);
    return ok && mk_p2_mlegal_(m);
}

static inline int mk_p2_mrun_(const mk_p2_minput_ *in, double max_edge, mk_poly2_mesh *out)
{
    mk_p2_mwork_ seed={0},fine={0};
    mk_p2_mwork_ *result=&seed;
    int status=-1;
    if (!mk_p2_mseed_(in,&seed)) goto done;
    if (max_edge>0 && seed.nt) {
        double longest=0;
        mk_p2_mlimit_ lim=mk_p2_mlimitof_(max_edge);
        if (!mk_p2_mfits_(&seed,lim,&longest)) {
#if defined(MK_MUTATE) && MK_MUTATE == 2235
            goto accept;
#endif
            double n=fmax(2.0,ceil(longest/max_edge));
            if (!mk_p2_mrefine_(&seed,n,&fine)) goto done;
            int needs_retry=!mk_p2_mfits_(&fine,lim,NULL);
#if defined(MK_MUTATE) && MK_MUTATE == 2243
            needs_retry=0;
#endif
            if (needs_retry) {
                /* A flip can lengthen a diagonal. Each new triangle's circumradius is bounded
                   by the larger old radius, so a subdivision beyond the largest seed circumdiameter
                   divided by max_edge bounds all legalized edges. Twice that factor covers rounding
                   in this estimate. The exact acceptance check applies to the retry as well. */
                mk_p2_mclear_(&fine);
                n=fmax(n+1,ceil(2.0*mk_p2_mdiam_(&seed)/max_edge));
                if (!mk_p2_mrefine_(&seed,n,&fine) || !mk_p2_mfits_(&fine,lim,NULL)) goto done;
            }
            result=&fine;
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2235
 accept: ;
#endif
    size_t (*tri)[3]=NULL;
    if (result->nt) {
        tri=mk_p2_marray_(result->nt,sizeof(*tri));
        if (!tri) goto done;
        for (size_t t=0;t<result->nt;++t) memcpy(tri[t],result->t[t].v,sizeof(*tri));
#if defined(MK_MUTATE) && MK_MUTATE == 2236
        tri[0][1]=tri[0][0];
#endif
    }
    mk_poly2_mesh_free(out);
    if (result->nt) {
        *out=(mk_poly2_mesh){result->p,result->n,tri,result->nt};
        result->p=NULL;
    }
    status=0;
 done:
    mk_p2_mclear_(&seed); mk_p2_mclear_(&fine);
    return status;
}

static inline int mk_poly2_triangulate_q(const mk_poly2_result *in, double max_edge, mk_poly2_mesh *out)
{
    if (!out || !in || !(max_edge>=0) || !isfinite(max_edge) ||
        (in->n && !in->p) || (in->nr && !in->end) ||
        in->n>SIZE_MAX/sizeof(*in->p) || in->nr>SIZE_MAX/sizeof(*in->end)) return -1;
    size_t start=0;
    for (size_t j=0;j<in->nr;++j) {
        if (in->end[j]<start || in->end[j]>in->n) return -1;
        start=in->end[j];
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2239
    if (start!=in->n) return 0;
#endif
    mk_p2_minput_ r={in->p,in->n,in->end,in->nr};
    return start==in->n ? mk_p2_mrun_(&r,max_edge,out) : -1;
}

static inline int mk_poly2_triangulate(mk_poly2_set in, double max_edge, mk_poly2_mesh *out)
{
    if (!out || !mk_p2_valid(in) || !(max_edge>=0) || !isfinite(max_edge)) return -1;
    mk_poly2_q *q=mk_p2_marray_(in.n,sizeof(*q));
    if (!q) return -1;
    for (size_t j=0;j<in.n;++j) q[j]=mk_p2_qi(in.p[j]);
    mk_p2_minput_ r={q,in.n,in.end,in.nr};
    int status=mk_p2_mrun_(&r,max_edge,out);
    free(q);
    return status;
}
#endif
