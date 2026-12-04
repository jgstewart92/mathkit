/* Scene to Yee solver. Start both plan and solver with {0}. Build owns its
   vertices, reasons, cell labels, materials, PEC edge masks, spatial pole
   fractions, resolved probes and line ports. It returns NULL on success and
   preserves an existing plan on failure. A backend consumes cfg PLUS pec and
   poles: an ordinary cell-centered material cannot represent a zero-thickness
   conductor, nor does it hold the electric edges of a solid one.
   mk_fdtd_auto_init applies all three to the CPU solver.
   At a solid conductor's square edges cfg's eps_r and mu_r hold the
   material's values times a factor (mk_fdtd_auto_rims_): a static solve on
   the grid takes its capacitance from eps_r and its inductance from mu_r.
   Coordinates are in meters, positive-axis line ports in ohms. For slab
   interfaces the frozen Ampere update already weights the tangential
   permittivity by the adjoining portions of the dual face. Refine the
   staircase to assess oblique geometry. Manually imposed electric fields
   and point sources must also respect the exported internal PEC mask. See
   mk_fdtd_auto_grid.h for the homogeneous phase bound; this bound alone
   cannot qualify a device. */
#ifndef MK_FDTD_AUTO_H
#define MK_FDTD_AUTO_H
#include "mk_fdtd_auto_size.h"
#include <stdio.h>

/* One tab-separated row per vertex including both endpoints. A successful
   return includes flushing the report. The caller retains the stream. */
static inline int mk_fdtd_auto_write_axes(const mk_fdtd_auto *p,FILE *stream)
{
    static const char *const label[]={"boundary","fixed","metal","wavelength","ratio","part","gap"};
    if (!p || !stream || !p->cells) return 0;
    if (fputs("axis\tvertex\tcoordinate_m\treason\n",stream)==EOF) return 0;
    for (int a=0;a<3;++a) {
        int end=p->cfg.n[a];
#if defined(MK_MUTATE) && MK_MUTATE == 3047
        --end;
#endif
        for (int j=0;j<=end;++j) {
            unsigned int why=p->reason[a][j];
            if (why>=sizeof label/sizeof *label ||
                fprintf(stream,"%c\t%d\t%.17g\t%s\n","xyz"[a],j,p->axis[a][j],label[why])<0) return 0;
        }
    }
    return fflush(stream)==0;
}

static inline int mk_fdtd_auto_vertex_(const double *x,int n,double value)
{
    int lo=0,hi=n;
    while (lo<hi) { int m=lo+(hi-lo)/2; if (x[m]<value) lo=m+1; else hi=m; }
    return x[lo]==value?lo:-1;
}

static inline int mk_fdtd_auto_share_(const mk_fdtd_port *p,const mk_fdtd_port *q)
{
    int a=p->axis,b=(a+1)%3,c=(a+2)%3;
    return q->axis==a && p->start[b]==q->start[b] && p->start[c]==q->start[c] &&
           p->start[a]<q->start[a]+q->count && q->start[a]<p->start[a]+p->count;
}

static inline const char *mk_fdtd_auto_path_(const mk_fdtd_auto *p,const mk_fdtd_port *port)
{
    int a=port->axis;
    for (int t=1;t<=2;++t) {
        int d=(a+t)%3,q=port->start[d];
        if ((q==0 && p->cfg.face[2*d]!=MK_FDTD_PMC) ||
            (q==p->cfg.n[d] && p->cfg.face[2*d+1]!=MK_FDTD_PMC))
            return "port lies along a fixed outer wall";
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 3044
    if (p->pec) {
        int q[3]; memcpy(q,port->start,sizeof q);
        for (int j=0;j<port->count;++j,++q[a]) {
            size_t u=((size_t)q[0]*(p->cfg.n[1]+(size_t)1)+(size_t)q[1])*(p->cfg.n[2]+(size_t)1)+(size_t)q[2];
            if (p->pec[u]&(1<<a)) return "port crosses a conductor or a fixed tangential sheet edge";
        }
    }
#endif
    return NULL;
}

static inline const char *mk_fdtd_auto_connect_(mk_fdtd_auto *p,const mk_fdtd_auto_scene *s)
{
    for (size_t i=0;i<s->nports;++i) {
        const mk_fdtd_auto_line *line=&s->ports[i]; mk_fdtd_port port={0};
        port.resistance=line->resistance;
        if (!mk_fdtd_passive_(port.resistance)) return "invalid port resistance";
        int changes=0;
        for (int a=0;a<3;++a) {
            int n=p->cfg.n[a];
            port.start[a]=mk_fdtd_auto_vertex_(p->axis[a],n,line->start[a]);
            int end=mk_fdtd_auto_vertex_(p->axis[a],n,line->end[a]);
            if (port.start[a]<0 || end<port.start[a]) return "port endpoints must follow positive Cartesian edges";
            if (end!=port.start[a]) { ++changes; port.axis=a; port.count=end-port.start[a]; }
        }
        if (changes!=1) return "port needs a nonzero, axis-aligned path";
#if !defined(MK_MUTATE) || MK_MUTATE != 3043
        for (size_t j=0;j<i;++j)
            if (mk_fdtd_auto_share_(p->ports+j,&port)) return "line ports share electric edges";
#endif
        const char *error=mk_fdtd_auto_path_(p,&port);
        if (error) return error;
#if defined(MK_MUTATE) && MK_MUTATE == 3029
        port.count=1;
#endif
        p->ports[i]=port;
    }
    for (size_t i=0;i<s->nprobes;++i) {
        int c=s->probes[i].component;
        if (c<0 || c>=6) return "invalid Yee probe component";
        p->probes[i].component=c;
        for (int a=0;a<3;++a) {
            double v=s->probes[i].at[a], *x=p->axis[a];
            int n=p->cfg.n[a],mid=c<3?a==c:a!=c-3,lo=0,hi=n-mid;
            if (!(v>=x[0] && v<=x[n])) return "probe outside the computational domain";
            while (lo<hi) {
                int j=lo+(hi-lo)/2;
                double pt=mid?x[j]+0.5*(x[j+1]-x[j]):x[j];
                if (pt<v) lo=j+1; else hi=j;
            }
            double pt=mid?x[lo]+0.5*(x[lo+1]-x[lo]):x[lo];
            if (lo>0) {
                double prev=mid?x[lo-1]+0.5*(x[lo]-x[lo-1]):x[lo-1];
                if (fabs(v-prev)<=fabs(pt-v)) { --lo; pt=prev; }
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3030
            pt=x[lo];
#endif
            p->probes[i].index[a]=lo; p->probes[i].at[a]=pt;
        }
    }
    return NULL;
}

/* The medium the electric edges beside a conductor see. An edge averages its
   four cells, some of them the conductor's: those take the label most common
   among the nearest cells that are not, faces before edges before corners,
   the lower label at a tie. Cells with no such neighbor touch no free edge. */
static inline int mk_fdtd_auto_medium_(const mk_fdtd_auto *p,const unsigned char *good,int i,int j,int k,int deep)
{
    const int *n=p->cfg.n;
    for (int apart=1;apart<=3;++apart) {
        int label[26],m=0,best=-1,most=0;
        for (int a=-1;a<=1;++a) for (int b=-1;b<=1;++b) for (int c=-1;c<=1;++c) {
            int x=i+a,y=j+b,z=k+c;
            if (abs(a)+abs(b)+abs(c)!=apart || x<0 || y<0 || z<0 || x>=n[0] || y>=n[1] || z>=n[2]) continue;
            int q=p->material[((size_t)x*(size_t)n[1]+(size_t)y)*(size_t)n[2]+(size_t)z];
            if (!good[q]) label[m++]=q;
        }
        for (int u=0;u<m;++u) {
            int count=0;
            for (int v=0;v<m;++v) count+=label[v]==label[u];
            if (count>most || (count==most && label[u]<best)) { most=count; best=label[u]; }
        }
        if (m) return best;
    }
    return deep;
}

/* Whether a conductor holds a point, by mk_fdtd_auto_row_metal_'s rule. */
static inline int mk_fdtd_auto_metal_at_(const mk_fdtd_auto_geom *g,const unsigned char *metal,const double p[3],mk_fdtd_auto_row_ *w)
{
    return mk_fdtd_auto_row_metal_(g,metal,p[0],p[1],p+2,1,w) && w->held[0];
}

/* Whether a fixed electric edge, of a solid (mk_fdtd_auto_solid_'s rule), a sheet or an outer wall, ends at vertex q. */
static inline int mk_fdtd_auto_touches_(const mk_fdtd_auto *p,const mk_fdtd_auto_geom *g,const unsigned char *metal,const int q[3],mk_fdtd_auto_row_ *w)
{
    for (int a=0;a<3;++a) if ((q[a]==0 && p->cfg.face[2*a]==MK_FDTD_PEC) || (q[a]==p->cfg.n[a] && p->cfg.face[2*a+1]==MK_FDTD_PEC)) return 1;
    for (int a=0;a<3;++a) for (int back=0;back<2;++back) {
        if (back?q[a]==0:q[a]==p->cfg.n[a]) continue;
        const int cell=q[a]-back;
        double m[3]={p->axis[0][q[0]],p->axis[1][q[1]],p->axis[2][q[2]]};
        m[a]=p->axis[a][cell]+0.5*p->width_[a][cell];
        if (mk_fdtd_auto_metal_at_(g,metal,m,w) || (a<2 && mk_fdtd_auto_pec_at(g,a,m))) return 1;
        for (int t=1;t<=2;++t) for (int d=0;d<2;++d) { /* the faces beside the edge */
            int b=(a+t)%3;
            if (d?q[b]==0:q[b]==p->cfg.n[b]) continue;
            double half=0.5*p->width_[b][q[b]-d],f[3]={m[0],m[1],m[2]},e[3];
            f[b]=p->axis[b][q[b]-d]+half;
            memcpy(e,f,sizeof e); e[a]=p->axis[a][cell];
            if (!mk_fdtd_auto_metal_at_(g,metal,f,w) || !mk_fdtd_auto_metal_at_(g,metal,e,w)) continue;
            e[a]=p->axis[a][cell+1];
            if (mk_fdtd_auto_metal_at_(g,metal,e,w)) return 1;
        }
    }
    return 0;
}

/* The square edges of solid conductors. Beside one the field falls as r^(-1/3), and what a grid with its planes on both
   faces adds to the potential falls as h^(4/3) r^(-2/3): the capacitance comes out too large by a share of (h/size)^(4/3)
   with a factor of the section, the inductance too small, and the flat faces add nothing of the kind. No place of the
   edge inside a cell mends that, as it does for a sheet, where the error is a shift by a constant share of h: a shift
   moves the whole face. But on the last cells the field is one function times its strength, so a constant factor on the
   permittivity of the three cells round the edge, and one on their permeability, takes that error out of every section.
   The factors below make the capacitance and the inductance of a square line, side 1 in 2, right in the limit of small
   cells (static solves on 4 to 64 cells, the factors extrapolated in h^(2/3)) at aspects 1, 2, 4 and 8 of the cells
   across the edge; at 1.4, 2.8 and 5.6 the same solves gave what the fit has to 0.0005. Past 8 they stay. A cell at more than two edges takes the mean of two: one
   uniform field between four edges would be counted four times. */
static inline void mk_fdtd_auto_rim_factor_(double aspect,double *eps,double *mu)
{
    static const double e[4]={-0.14809406,-0.0620835012,-0.00462955664,-0.000145422412};
    static const double m[4]={0.14461969,0.059179140,0.00379507645,0.0000719317134};
    double l=fmin(fabs(log(aspect)),2.0794415416798359),z=l*l;
#if defined(MK_MUTATE) && MK_MUTATE == 3080
    z=0; /* all cells taken for square ones */
#endif
    *eps=e[0]+z*(e[1]+z*(e[2]+z*e[3])); *mu=m[0]+z*(m[1]+z*(m[2]+z*m[3])); /* logarithms */
}

typedef struct { int a,at[3]; } mk_fdtd_auto_spot_;            /* an electric edge, along a from vertex at */
typedef struct { int at[3],n; double eps,mu; } mk_fdtd_auto_rim_; /* a cell and its factors; n 0: no edge there */
static inline int mk_fdtd_auto_spots_(const void *pa,const void *pb)
{
    const mk_fdtd_auto_spot_ *x=pa,*y=pb;
    for (int k=0;k<3;++k) if (x->at[k]!=y->at[k]) return x->at[k]<y->at[k]?-1:1;
    return x->a-y->a;
}
static inline int mk_fdtd_auto_cells_(const void *pa,const void *pb)
{
    const mk_fdtd_auto_rim_ *x=pa,*y=pb;
    if (!x->n!=!y->n) return x->n?-1:1;
    for (int k=0;k<3;++k) if (x->at[k]!=y->at[k]) return x->at[k]<y->at[k]?-1:1;
    if (x->eps!=y->eps) return x->eps<y->eps?-1:1; /* sums in one order */
    return (x->mu>y->mu)-(x->mu<y->mu);
}

/* The three cells at one edge along a, when metal fills one quarter round it and the two faces run along the planes. */
static inline void mk_fdtd_auto_rim_at_(const mk_fdtd_auto *p,const mk_fdtd_auto_geom *g,const unsigned char *metal,
                                        const mk_fdtd_auto_spot_ *q,mk_fdtd_auto_rim_ out[3],mk_fdtd_auto_row_ *w)
{
    const int a=q->a,b=(a+1)%3,c=(a+2)%3,*at=q->at;
    const double *wb=p->width_[b]+at[b],*wc=p->width_[c]+at[c],r=0.25*fmin(fmin(wb[-1],wb[0]),fmin(wc[-1],wc[0]));
    double x[3]; int in=-1;
    memset(out,0,3*sizeof *out);
    x[a]=p->axis[a][at[a]]+0.5*p->width_[a][at[a]];
#define MK_FDTD_AUTO_NEAR_(u,v) (x[b]=p->axis[b][at[b]]+(u)*r,x[c]=p->axis[c][at[c]]+(v)*r,mk_fdtd_auto_metal_at_(g,metal,x,w))
    for (int k=0;k<4;++k) if (MK_FDTD_AUTO_NEAR_(k&1?1:-1,k&2?1:-1)) { if (in>=0) return; in=k; }
    if (in<0) return;
    const double u=in&1?1:-1,v=in&2?1:-1;
#if !defined(MK_MUTATE) || MK_MUTATE != 3081 /* any corner of a staircase passes for an edge */
    if (!MK_FDTD_AUTO_NEAR_(u,v/16) || !MK_FDTD_AUTO_NEAR_(u/16,v) || MK_FDTD_AUTO_NEAR_(u,-v/16) || MK_FDTD_AUTO_NEAR_(-u/16,v)) return;
#endif
#undef MK_FDTD_AUTO_NEAR_
#if !defined(MK_MUTATE) || MK_MUTATE != 3088 /* sheets are no metal here */
    if (a!=2) { /* a sheet that goes on from the edge: the metal does not end here */
        const int h=b==2?c:b;
        x[2]=p->axis[2][at[2]]; x[h]=p->axis[h][at[h]]-(h==b?u:v)*r;
        if (mk_fdtd_auto_pec_at(g,h,x)) return;
    }
#endif
    double eps,mu;
    mk_fdtd_auto_rim_factor_((wb[-1]+wb[0])/(wc[-1]+wc[0]),&eps,&mu);
    for (int k=0,n=0;k<4;++k) if (k!=in) {
        memcpy(out[n].at,at,sizeof out->at);
        out[n].at[b]-=!(k&1); out[n].at[c]-=!(k&2);
        out[n].n=1; out[n].eps=eps; out[n++].mu=mu;
    }
}

/* All of them, one entry a cell. Candidates are the sides of triangles that lie on two grid planes. 0: out of memory. */
static inline int mk_fdtd_auto_rims_(const mk_fdtd_auto *p,const mk_fdtd_auto_geom *g,const unsigned char *metal,
                                     mk_fdtd_auto_rim_ **out,size_t *count)
{
    mk_fdtd_auto_spot_ *spot=NULL; size_t n=0,cap=0,m=0;
    *out=NULL; *count=0;
    for (size_t i=0;i<g->n;++i) if (metal[i]) {
        const mk_fdtd_auto_item *it=g->item+i; double tol[3];
        for (int k=0;k<3;++k) tol[k]=it->shape->kind==MK_FDTD_AUTO_MESH?it->tol[k]:0;
        for (size_t t=0;t<mk_fdtd_auto_faces_(it);++t) {
            double v[3][3]; mk_fdtd_auto_face_(it,t,v);
            for (int f=0;f<3;++f) {
                if (fmax(v[0][f],fmax(v[1][f],v[2][f]))-fmin(v[0][f],fmin(v[1][f],v[2][f]))>tol[f]) continue;
                for (int k=0;k<3;++k) for (int turn=1;turn<=2;++turn) { /* a side along a on a face normal to f */
                    const double *x=v[k],*y=v[(k+1)%3]; const int a=(f+turn)%3,c=3-f-a; int at[3],on=1;
                    if (fabs(x[c]-y[c])>tol[c] || x[a]==y[a]) continue;
                    for (int d=0;d<3;++d) if (d!=a) {
                        const double w=0.5*x[d]+0.5*y[d],*z=p->axis[d]; int j=mk_fdtd_auto_after_(z,p->cfg.n[d]+1,w,0);
                        if (j && (j>p->cfg.n[d] || w-z[j-1]<z[j]-w)) --j;
                        on&=j>0 && j<p->cfg.n[d] && fabs(z[j]-w)<=tol[d]; at[d]=j;
                    }
                    if (!on) continue;
                    const double lo=fmin(x[a],y[a]),hi=fmax(x[a],y[a]);
                    for (int j=mk_fdtd_auto_after_(p->axis[a],p->cfg.n[a]+1,lo,1)-1;j<p->cfg.n[a];++j) {
                        if (j<0) continue;
                        const double mid=p->axis[a][j]+0.5*p->width_[a][j];
                        if (mid<lo) continue;
                        if (mid>hi) break;
                        if (n==cap) {
                            size_t next=cap?2*cap:1024;
                            mk_fdtd_auto_spot_ *grown=next<INT_MAX/4?realloc(spot,next*sizeof *spot):NULL;
                            if (!grown) { free(spot); return 0; }
                            spot=grown; cap=next;
                        }
                        at[a]=j; spot[n].a=a; memcpy(spot[n++].at,at,sizeof at);
                    }
                }
            }
        }
    }
    if (!n) { free(spot); return 1; }
    qsort(spot,n,sizeof *spot,mk_fdtd_auto_spots_);
    for (size_t i=0;i<n;++i) if (!m || mk_fdtd_auto_spots_(spot+m-1,spot+i)) spot[m++]=spot[i];
    mk_fdtd_auto_rim_ *rim=malloc(3*m*sizeof *rim);
    if (!rim) { free(spot); return 0; }
    int bad=0;
    MK_OMP_(omp parallel if(m>256))
    {
        mk_fdtd_auto_row_ w; int ok=mk_fdtd_auto_row_init_(&w,1);
        MK_OMP_(omp for schedule(dynamic,64))
        for (size_t i=0;i<m;++i) if (ok) mk_fdtd_auto_rim_at_(p,g,metal,spot+i,rim+3*i,&w);
        mk_fdtd_auto_row_free_(&w);
        if (!ok) {
            MK_OMP_(omp atomic write)
            bad=1;
        }
    }
    free(spot);
    if (bad) { free(rim); return 0; }
    qsort(rim,3*m,sizeof *rim,mk_fdtd_auto_cells_);
    size_t cells=0;
    for (size_t i=0;i<3*m && rim[i].n;) {
        size_t j=i+1;
        mk_fdtd_auto_rim_ r=rim[i];
        for (;j<3*m && rim[j].n && !memcmp(r.at,rim[j].at,sizeof r.at);++j) { r.eps+=rim[j].eps; r.mu+=rim[j].mu; r.n++; }
#if defined(MK_MUTATE) && MK_MUTATE == 3082
        const double share=1; /* four edges about one cell count four times */
#else
        const double share=r.n>2?2.0/r.n:1;
#endif
        r.eps=exp(share*r.eps); r.mu=exp(share*r.mu);
        rim[cells++]=r; i=j;
    }
    *out=rim; *count=cells;
    return 1;
}

/* Samples of one of the eight staggered lattices: bit a of mid takes the cell
   middles on axis a, else the vertices. what 0 writes the owning shape of
   each cell to owner, 1 sets bit in mark where a conductor holds the sample. */
static inline int mk_fdtd_auto_lattice_(const mk_fdtd_auto *p,const mk_fdtd_auto_geom *g,const unsigned char *metal,
                                        int mid,int *owner,unsigned char *mark,int bit)
{
    double *at[3]={NULL,NULL,NULL}; int m[3],bad=0;
    for (int a=0;a<3;++a) {
        int half=mid>>a&1;
        m[a]=p->cfg.n[a]+!half;
        at[a]=malloc((size_t)m[a]*sizeof(double));
        if (at[a]) for (int j=0;j<m[a];++j) at[a][j]=half?p->axis[a][j]+0.5*p->width_[a][j]:p->axis[a][j];
        else bad=1;
    }
    if (!bad) {
        MK_OMP_(omp parallel for schedule(dynamic,1) if(p->cells>4096))
        for (int i=0;i<m[0];++i) {
            mk_fdtd_auto_row_ w; int ok=mk_fdtd_auto_row_init_(&w,m[2]);
            for (int j=0;j<m[1] && ok;++j) {
                if (owner) {
                    ok=mk_fdtd_auto_row_owner_(g,at[0][i],at[1][j],at[2],m[2],&w);
                    if (ok) memcpy(owner+((size_t)i*(size_t)m[1]+(size_t)j)*(size_t)m[2],w.best,(size_t)m[2]*sizeof(int));
                } else {
                    size_t u=((size_t)i*((size_t)p->cfg.n[1]+1)+(size_t)j)*((size_t)p->cfg.n[2]+1);
                    ok=mk_fdtd_auto_row_metal_(g,metal,at[0][i],at[1][j],at[2],m[2],&w);
                    for (int k=0;k<m[2] && ok;++k) if (w.held[k]) mark[u+(size_t)k]|=(unsigned char)(1<<bit);
                }
            }
            mk_fdtd_auto_row_free_(&w);
            if (!ok) {
                MK_OMP_(omp atomic write)
                bad=1;
            }
        }
    }
    for (int a=0;a<3;++a) free(at[a]);
    return !bad;
}

/* Electric edges a solid conductor holds at zero. An edge is held when its
   midpoint is in the metal, surface included, and also when it runs beside
   the metal less than half a cell outside: a cell face whose center and two
   opposite edges' midpoints are in the metal holds its other two edges too.
   A vertex is then a conductor's when the surface passes within half of one
   of its edges, so the wall lies at the surface on average, where a cell
   taken by its center puts a sloping wall up to 0.35 cell outside it; and the
   electric and the magnetic wall are the same vertices. */
static inline int mk_fdtd_auto_solid_(mk_fdtd_auto *p,const mk_fdtd_auto_geom *g,const unsigned char *metal)
{
    unsigned char *mark=calloc(p->sites,1);
    const int *n=p->cfg.n;
    const size_t step[3]={((size_t)n[1]+1)*((size_t)n[2]+1),(size_t)n[2]+1,1};
    int ok=mark!=NULL;
    for (int a=0;a<3 && ok;++a) /* bits 0 to 2: edges along a; 3 to 5: faces normal to a */
        ok=mk_fdtd_auto_lattice_(p,g,metal,1<<a,NULL,mark,a) && mk_fdtd_auto_lattice_(p,g,metal,7-(1<<a),NULL,mark,3+a);
    if (ok) {
        MK_OMP_(omp parallel for schedule(static) if(p->cells>4096))
        for (int i=0;i<=n[0];++i) for (int j=0;j<=n[1];++j) for (int k=0;k<=n[2];++k) {
            const int q[3]={i,j,k};
            const size_t u=(size_t)i*step[0]+(size_t)j*step[1]+(size_t)k;
            for (int a=0;a<3;++a) if (q[a]<n[a]) {
                int held=mark[u]>>a&1;
#if !defined(MK_MUTATE) || MK_MUTATE != 3053
                for (int t=1;t<=2 && !held;++t) {
                    int b=(a+t)%3,c=3-a-b;
                    for (int back=0;back<2 && !held;++back) {
                        if (back?q[b]==0:q[b]==n[b]) continue;
                        size_t v=back?u-step[b]:u;
                        held=(mark[v]>>(3+c)&1) && (mark[v]>>b&1) && (mark[v+step[a]]>>b&1);
                    }
                }
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3054
                if (a==2) held=0; /* the mask of a horizontal sheet */
#endif
                if (held) p->pec[u]|=(unsigned char)(1u<<a);
            }
        }
    }
    free(mark);
    return ok;
}

static inline void mk_fdtd_auto_sheets_(const mk_fdtd_auto *p,const mk_fdtd_auto_geom *g,unsigned char *pec)
{
    const int *n=p->cfg.n;
    size_t u=0;
    for (int i=0;i<=n[0];++i) for (int j=0;j<=n[1];++j) for (int k=0;k<=n[2];++k,++u) {
        int q[3]={i,j,k};
        for (int a=0;a<2;++a) if (q[a]<n[a]) {
            double pt[3]={p->axis[0][i],p->axis[1][j],p->axis[2][k]};
            pt[a]+=0.5*p->width_[a][q[a]];
            if (mk_fdtd_auto_pec_at(g,a,pt)) pec[u]|=(unsigned char)(1u<<a);
        }
    }
}

static inline const char *mk_fdtd_auto_fill_(mk_fdtd_auto *p,const mk_fdtd_auto_scene *s,const mk_fdtd_auto_geom *g,
                                            size_t sheet_count,const unsigned char *good,const unsigned char *metal)
{
    size_t solids=0; int *medium=NULL;
    for (size_t i=0;i<g->n;++i) solids+=metal[i]!=0;
    if (p->sites>SIZE_MAX/(18*sizeof(double))) return "grid exceeds solver address space";
    p->properties_=malloc(3*p->cells*sizeof(double));
    p->material=malloc(p->cells*sizeof(int));
    if (sheet_count || solids) p->pec=calloc(p->sites,sizeof *p->pec);
    if (!p->properties_ || !p->material || ((sheet_count || solids) && !p->pec)) return "cell material allocation failed";
    double *eps=p->properties_, *mu=eps+p->cells, *sigma=mu+p->cells;
    p->cfg.eps_r=eps; p->cfg.mu_r=mu; p->cfg.sigma_e=sigma;
    int *n=p->cfg.n;
    if (!mk_fdtd_auto_lattice_(p,g,metal,7,p->material,NULL,0)) return "out of memory classifying cells";
    for (size_t i=0;i<p->nparts;++i) p->parts[i].cells=0;
    int deep=-1;
    for (size_t id=0;id<p->cells;++id) {
        int owner=p->material[id],label=owner<0?0:g->item[owner].shape->material;
        if (owner>=0) ++p->parts[owner].cells;
#if defined(MK_MUTATE) && MK_MUTATE == 3031
        label=0;
#endif
        p->material[id]=label;
        if (deep<0 && !good[label]) deep=label;
    }
    if (solids) {
        if (deep<0) return "conductors fill the whole domain";
        medium=malloc(p->cells*sizeof *medium);
        if (!medium) return "cell material allocation failed";
        MK_OMP_(omp parallel for schedule(static) if(p->cells>4096))
        for (int i=0;i<n[0];++i) for (int j=0;j<n[1];++j) for (int k=0;k<n[2];++k) {
            size_t id=((size_t)i*(size_t)n[1]+(size_t)j)*(size_t)n[2]+(size_t)k;
            medium[id]=good[p->material[id]]?mk_fdtd_auto_medium_(p,good,i,j,k,deep):p->material[id];
#if defined(MK_MUTATE) && MK_MUTATE == 3055
            medium[id]=p->material[id]; /* edges beside a conductor average its own permittivity in */
#endif
        }
    }
    const int *seen=medium?medium:p->material;
    for (size_t id=0;id<p->cells;++id) {
        const mk_fdtd_auto_material *m=s->materials+seen[id];
        eps[id]=m->eps_r; mu[id]=m->mu_r; sigma[id]=m->sigma;
    }
    if (solids && !mk_fdtd_auto_solid_(p,g,metal)) { free(medium); return "out of memory placing conductors"; }
    if (sheet_count) mk_fdtd_auto_sheets_(p,g,p->pec);
    size_t nm=0;
    for (size_t m=0;m<s->nmaterials;++m) if (s->materials[m].npoles) ++nm;
    if (nm) {
        if (p->cells>SIZE_MAX/sizeof(double)/nm) { free(medium); return "pole fraction storage overflow"; }
        p->fractions_=malloc(nm*p->cells*sizeof(double)); p->poles=malloc(p->npoles*sizeof *p->poles);
        if (!p->fractions_ || !p->poles) { free(medium); return "pole allocation failed"; }
        size_t next=0,medium=0;
        for (size_t m=0;m<s->nmaterials;++m) if (s->materials[m].npoles) {
            double *fraction=p->fractions_+medium++*p->cells;
            for (size_t j=0;j<p->cells;++j)
#if defined(MK_MUTATE) && MK_MUTATE == 3040
                fraction[j]=1.0;
#else
                fraction[j]=seen[j]==(int)m?1.0:0.0;
#endif
            for (size_t j=0;j<s->materials[m].npoles;++j) {
                p->poles[next]=s->materials[m].poles[j]; p->poles[next++].fraction=fraction;
            }
        }
    }
    free(medium);
    if (solids && !s->plain_edges) {
        mk_fdtd_auto_rim_ *rim; size_t count;
        if (!mk_fdtd_auto_rims_(p,g,metal,&rim,&count)) return "out of memory at the conductors' edges";
        for (size_t i=0;i<count;++i) {
            size_t id=((size_t)rim[i].at[0]*(size_t)n[1]+(size_t)rim[i].at[1])*(size_t)n[2]+(size_t)rim[i].at[2];
            eps[id]*=rim[i].eps; sigma[id]*=rim[i].eps;
#if !defined(MK_MUTATE) || MK_MUTATE != 3083 /* the capacitance alone is mended */
            mu[id]*=rim[i].mu;
#endif
            for (size_t m=0;m<nm;++m) p->fractions_[m*p->cells+id]*=rim[i].eps;
        }
        p->nrims=count;
        free(rim);
    }
    p->nports=s->nports; p->nprobes=s->nprobes;
    if (p->nports) p->ports=malloc(p->nports*sizeof *p->ports);
    if (p->nprobes) p->probes=malloc(p->nprobes*sizeof *p->probes);
    if ((p->nports && !p->ports) || (p->nprobes && !p->probes)) return "port or probe allocation failed";
    return mk_fdtd_auto_connect_(p,s);
}

static inline const char *mk_fdtd_auto_fit_(mk_fdtd_auto_partition_ part[3],double ratio,double *pitch)
{
    for (;;) {
        int fits=1;
        for (int a=0;a<3;++a) {
            int n=mk_fdtd_auto_layout_(part[a].span,part[a].ns,part[a].edges,*pitch,ratio,NULL,NULL);
            if (n==-2) { fits=0; break; }
            if (n<2) return "unrepresentable axis or excessive vertex count";
            part[a].n=n;
        }
        if (fits) return NULL;
        /* Sample 32 candidate pitches per octave. A whole octave can skip a
           compatible pitch at a nearby sheet and unnecessarily shrink CFL dt. */
        double prior=*pitch; *pitch*=0.97857206208770013;
        if (!(*pitch<prior) || !mk_fdtd_positive_(*pitch)) return "required coordinates cannot be resolved";
    }
}

enum { MK_FDTD_AUTO_FORCES=8 };
/* A cause of narrow cells and the narrowest cell it made. shape and other: shapes it lies in or between;
   -1 the domain, -2-j port j. */
typedef struct { double lo,hi; int why,shape,other; } mk_fdtd_auto_force;
typedef struct {
    int n[3];
    double cells,plan_bytes,solver_bytes; /* the solver's without dispersive media's histories */
    double smallest[3],dt,seconds,steps;  /* m, s; dt is the solver's, or under it when a medium fills no cell */
    int nforce[3]; mk_fdtd_auto_force force[3][MK_FDTD_AUTO_FORCES]; /* by axis, narrowest first */
    size_t conductors,missed,thin;        /* shapes: perfect conductors; without a cell; with fewer than one cell across */
    size_t rims;                          /* cells scaled at conductors' edges; dt counts them. Not sought past 1e12 cells */
    /* against refinement 1, by axis: how many times narrower the narrowest cell is and the mean one. A narrowest cell between
       two fixed planes divides by whole numbers only. */
    double finer[3],denser[3];
    size_t nmoves; mk_fdtd_auto_move move[MK_FDTD_AUTO_FORCES]; /* flat faces off their planes: how many, the greatest shares */
    size_t nopen; int open[MK_FDTD_AUTO_FORCES]; /* port ends without a conductor that were not asked for: how many, the first as 2 port + (0 start, 1 end) */
} mk_fdtd_auto_tally;

static inline double mk_fdtd_auto_narrowest_(const double *x,int n)
{
    double d=HUGE_VAL;
    for (int j=1;j<n;++j) d=fmin(d,x[j]-x[j-1]);
    return d;
}

static inline int mk_fdtd_auto_moved_(const void *pa,const void *pb)
{
    const mk_fdtd_auto_move *x=pa,*y=pb;
    if (x->share!=y->share) return x->share>y->share?-1:1;
    if (x->shape!=y->shape) return x->shape<y->shape?-1:1;
    return x->axis!=y->axis?x->axis-y->axis:(x->at>y->at)-(x->at<y->at);
}

/* The flat faces on no grid plane. What a face may take is the gap before a twentieth of it or more, and without one the
   thickness behind it; for a part that conducts nothing always that. A part of the background's own material has no faces. */
static inline int mk_fdtd_auto_moves_(mk_fdtd_auto *p,const mk_fdtd_auto_scene *s,const mk_fdtd_auto_geom *g,const mk_fdtd_auto_sizes_ *z,
                                      const unsigned char *conductor,const mk_fdtd_auto_line_axis_ *q,int a)
{
    mk_fdtd_auto_pair_ *pair=NULL;
    for (int i=0;i<q->nflat;++i) {
        const mk_fdtd_auto_plane_ *f=q->flat+i; const mk_fdtd_auto_item *it=g->item+f->shape;
        const double *x=p->axis[a],tol=it->tol[a];
        int j=mk_fdtd_auto_after_(x,p->cfg.n[a]+1,f->x,0);
        if (j && (j>p->cfg.n[a] || f->x-x[j-1]<x[j]-f->x)) --j;
        if (fabs(x[j]-f->x)<=tol || mk_fdtd_auto_filler_(s,it->shape,conductor[f->shape])) continue;
        mk_fdtd_auto_move *grown=realloc(p->moves,(p->nmoves+1)*sizeof *grown);
        if (grown) p->moves=grown;
        if (!pair) pair=malloc(2*(z->n?z->n:1)*sizeof *pair);
        if (!grown || !pair) { free(pair); return 0; }
        size_t gaps=0,thick=0; double area=0,before=0;
        for (size_t u=0;u<z->n;++u) {
            const mk_fdtd_auto_point_ *v=z->p+u;
            if (v->shape!=f->shape || !(fabs(v->n[a])>0.999) || !(fabs(v->p[a]-f->x)<=2*tol)) continue;
            area+=v->area;
            if (conductor[f->shape] && v->kind!=MK_FDTD_AUTO_OPEN_) { pair[gaps++]=(mk_fdtd_auto_pair_){v->gap,v->area}; before+=v->area; }
            if (v->thick<HUGE_VAL) pair[z->n+thick++]=(mk_fdtd_auto_pair_){v->thick,v->area};
        }
        int gap=gaps && before>=MK_FDTD_AUTO_SHARE_*area;
#if defined(MK_MUTATE) && MK_MUTATE == 3084
        gap=0; /* a conductor's face is measured by its own thickness */
#endif
        double room=mk_fdtd_auto_low_(gap?pair:pair+z->n,gap?gaps:thick,MK_FDTD_AUTO_SHARE_);
        p->moves[p->nmoves++]=(mk_fdtd_auto_move){f->shape,a,f->x,x[j],room<HUGE_VAL?room:0,room<HUGE_VAL?fabs(x[j]-f->x)/room:0};
    }
    free(pair);
    return 1;
}

static inline void mk_fdtd_auto_force_add_(mk_fdtd_auto_tally *t,int a,mk_fdtd_auto_force f)
{
    mk_fdtd_auto_force *v=t->force[a]; int i=0,n=t->nforce[a];
    while (i<n && (v[i].why!=f.why || v[i].shape!=f.shape || v[i].other!=f.other)) ++i;
    if (i<n) { if (!(f.hi-f.lo<v[i].hi-v[i].lo)) return; }
    else if (n<MK_FDTD_AUTO_FORCES) t->nforce[a]=n+1;
    else if (i=n-1,!(f.hi-f.lo<v[i].hi-v[i].lo)) return;
    for (;i && f.hi-f.lo<v[i-1].hi-v[i-1].lo;--i) v[i]=v[i-1];
    v[i]=f;
}

/* One axis of a scene with a mesh: planes and sizes, then vertices and what each cell follows. */
static inline const char *mk_fdtd_auto_mesh_axis_(mk_fdtd_auto *p,const mk_fdtd_auto_scene *s,const mk_fdtd_auto_geom *g,
                                                  const mk_fdtd_auto_sizes_ *z,const unsigned char *conductor,const double *index,
                                                  int a,double refinement,double limit,size_t capacity,mk_fdtd_auto_tally *tally)
{
    mk_fdtd_auto_line_axis_ q={0};
    double lo=p->interior_lo[a],hi=p->interior_hi[a],*x=NULL; unsigned char *why=NULL; int *by=NULL;
    const char *err=mk_fdtd_auto_plan_axis_(&q,s,g,z,conductor,index,(MK_FDTD_C0/s->fmax)/p->cells_per_wave,lo,hi,a,p->growth,capacity);
    if (err) goto finish;
    int n=mk_fdtd_auto_vertices_(&q,lo,hi,p->growth,refinement,0,NULL,NULL,NULL);
    if (n<2) { err="unrepresentable axis or excessive vertex count"; goto finish; }
    if (n>limit) { err="grid exceeds the cell or byte limit"; goto finish; }
    err="axis allocation failed";
    x=malloc((size_t)n*sizeof *x); why=malloc((size_t)n); by=malloc((size_t)n*sizeof *by);
    if (!x || !why || !by) goto finish;
    if (mk_fdtd_auto_vertices_(&q,lo,hi,p->growth,refinement,0,x,why,by)!=n) { err="axis layout did not reproduce its vertex count"; goto finish; }
    if (tally) {
        tally->finer[a]=tally->denser[a]=1;
        if (refinement>1) {
            int n1=mk_fdtd_auto_vertices_(&q,lo,hi,p->growth,1,0,NULL,NULL,NULL);
            double *x1=n1>1 && n1<=n?malloc((size_t)n1*sizeof *x1):NULL; unsigned char *why1=x1?malloc((size_t)n1):NULL; int *by1=why1?malloc((size_t)n1*sizeof *by1):NULL;
            if (by1 && mk_fdtd_auto_vertices_(&q,lo,hi,p->growth,1,0,x1,why1,by1)==n1) {
                tally->finer[a]=mk_fdtd_auto_narrowest_(x1,n1)/mk_fdtd_auto_narrowest_(x,n); tally->denser[a]=(n-1.0)/(n1-1.0);
            } else err="axis layout did not reproduce its vertex count";
            free(x1); free(why1); free(by1);
            if (!by1) goto finish;
        }
    }
    err=mk_fdtd_auto_axis_(p,s,x,why,n,index[0],a);
    if (!err && !mk_fdtd_auto_moves_(p,s,g,z,conductor,&q,a)) err="out of memory measuring parts";
    if (!err && tally) for (int j=0;j+1<n;++j) {
        mk_fdtd_auto_force f={x[j],x[j+1],MK_FDTD_AUTO_BY_PLANES,-1,-1};
        if (by[j]==-1) continue; /* graded from a narrower neighbor */
        if (by[j]<-1) { f.shape=q.plane[-2-by[j]].shape; f.other=q.plane[-2-by[j]+1<q.np?-1-by[j]:-2-by[j]].shape; }
        else { const mk_fdtd_auto_need_ *v=q.need.v+by[j]; f.why=v->why; f.shape=v->shape; f.other=v->other; }
        mk_fdtd_auto_force_add_(tally,a,f);
    }
finish:
    free(x); free(why); free(by); mk_fdtd_auto_axis_free_(&q);
    return err;
}

/* Cells across a part's thickness, and whether a cell center falls in it. */
static inline int mk_fdtd_auto_parts_(mk_fdtd_auto *p,const mk_fdtd_auto_scene *s,const mk_fdtd_auto_geom *g,
                                      const mk_fdtd_auto_sizes_ *z,const unsigned char *conductor,size_t *missed,size_t *thin)
{
    double *mid=malloc((size_t)p->cfg.n[2]*sizeof *mid); mk_fdtd_auto_row_ w;
    *missed=*thin=0;
    if (!mid) return 0;
    if (!mk_fdtd_auto_row_init_(&w,p->cfg.n[2])) { free(mid); return 0; }
    for (int k=0;k<p->cfg.n[2];++k) mid[k]=p->axis[2][k]+0.5*p->width_[2][k];
    for (size_t u=0;u<z->n;++u) {
        const mk_fdtd_auto_point_ *v=z->p+u; mk_fdtd_auto_part *q=p->parts+v->shape;
        if (!(v->thick>=z->part[v->shape] && v->thick<HUGE_VAL) || mk_fdtd_auto_filler_(s,g->item[v->shape].shape,conductor[v->shape])) continue;
        for (int a=0;a<3;++a) if (fabs(v->n[a])>1e-6) {
            int j=mk_fdtd_auto_after_(p->axis[a],p->cfg.n[a]+1,v->p[a]-0.5*v->thick*v->n[a],1)-1;
            if (j>=0 && j<p->cfg.n[a]) {
                double across=v->thick/(fabs(v->n[a])*p->width_[a][j]);
                if (q->across==0 || across<q->across) q->across=across;
            }
        }
    }
    int ok=1;
    for (size_t i=0;i<g->n && ok;++i) {
        mk_fdtd_auto_part *q=p->parts+i; const mk_fdtd_auto_item *it=g->item+i;
        if (it->shape->kind==MK_FDTD_AUTO_SHEET) continue;
        for (int x=0;x<p->cfg.n[0] && !q->cells && ok;++x) {
            double px=p->axis[0][x]+0.5*p->width_[0][x];
            if (px<it->lo[0] || px>it->hi[0]) continue;
            for (int y=0;y<p->cfg.n[1] && !q->cells && ok;++y) {
                double py=p->axis[1][y]+0.5*p->width_[1][y]; int first=0,last=0,some=0;
                if (py<it->lo[1] || py>it->hi[1]) continue;
                int rc=mk_fdtd_auto_row_in_(it,px,py,mid,p->cfg.n[2],0,&w,&first,&last);
                ok=rc>=0;
                for (int k=first;k<last && rc>0;++k) some|=w.in[k];
                if (some) {
                    ok=mk_fdtd_auto_row_owner_(g,px,py,mid,p->cfg.n[2],&w);
                    for (int k=first;k<last && ok;++k) if (w.best[k]==(int)i) q->cells=1;
                }
            }
        }
        *missed+=!q->cells;
#if !defined(MK_MUTATE) || MK_MUTATE != 3056
        *thin+=q->cells>0 && q->across>0 && q->across<0.999;
#endif
    }
    mk_fdtd_auto_row_free_(&w); free(mid);
    return ok;
}

/* Vertices whose dual intervals intersect the physical width in positive length. */
static inline void mk_fdtd_auto_width_range_(const mk_fdtd_auto *p,const mk_fdtd_auto_width *w,
                                             int center,int *first,int *last)
{
    int a=w->axis;
    const double *x=p->axis[a],*d=p->width_[a];
    double lo=x[center]-w->minus,hi=x[center]+w->plus;
    *first=center; *last=center;
    while (*first>0 && x[*first-1]+0.5*d[*first-1]>lo) --*first;
    while (*last<p->cfg.n[a] && x[*last]+0.5*d[*last]<hi) ++*last;
}

/* Each closed end must touch a conductor at every driven vertex. */
static inline const char *mk_fdtd_auto_open_(const mk_fdtd_auto *p,const mk_fdtd_auto_scene *s,const mk_fdtd_auto_geom *g,
                                             const unsigned char *metal,mk_fdtd_auto_tally *tally)
{
    mk_fdtd_auto_row_ w; const char *err=NULL;
    if (!s->nports) return NULL;
    if (!mk_fdtd_auto_row_init_(&w,1)) return "out of memory at the ports";
    for (size_t i=0;i<s->nports && !err;++i) for (int e=0;e<2 && !err;++e) {
        const double *x=e?s->ports[i].end:s->ports[i].start; int q[3],on=1;
        for (int a=0;a<3;++a) { q[a]=mk_fdtd_auto_vertex_(p->axis[a],p->cfg.n[a],x[a]); on&=q[a]>=0; }
        if (!on || (s->ports[i].open>>e&1)) continue;
        const mk_fdtd_auto_width *width=s->port_widths?s->port_widths+i:NULL;
        int wide=width && (width->minus>0 || width->plus>0),a=wide?width->axis:0;
        int first=q[a],last=q[a],missing=0;
        if (wide) mk_fdtd_auto_width_range_(p,width,q[a],&first,&last);
#if defined(MK_MUTATE) && MK_MUTATE == 4030
        first=last=q[a]; /* inspect just the central path's endpoint */
#endif
        for (int k=first;k<=last && !missing;++k) {
            q[a]=k;
            missing=!mk_fdtd_auto_touches_(p,g,metal,q,&w);
        }
        if (!missing) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 3085
        if (e) continue; /* the far end is not looked at */
#endif
        if (!tally) {
            double at[3]={x[0],x[1],x[2]};
            if (wide) at[a]=p->axis[a][q[a]];
            err=mk_fdtd_auto_say_("port %zu: its %s at (%.9g, %.9g, %.9g) m touches no conductor on the grid; if it should end there, set open to %d or more",
                                   i,e?"end":"start",at[0],at[1],at[2],e?2:1);
        } else {
            if (tally->nopen<MK_FDTD_AUTO_FORCES) tally->open[tally->nopen]=(int)(2*i)+e;
            ++tally->nopen;
        }
    }
    mk_fdtd_auto_row_free_(&w);
    return err;
}

/* A strip of uniform conductance has dG=d(width)/(R*width).
   Integrate over the intersected dual cells. Each parallel branch takes
   the prescribed source voltage; its series-edge update is the wire law. */
static inline const char *mk_fdtd_auto_paths_(mk_fdtd_auto *p,const mk_fdtd_auto_scene *s)
{
    size_t n=p->nports;
    if (!s->port_widths) return NULL;
    size_t i=0;
    while (i<n && s->port_widths[i].minus==0 && s->port_widths[i].plus==0) ++i;
#if !defined(MK_MUTATE) || MK_MUTATE != 4028
    if (i==n) return NULL;
#endif
    p->path_offset=calloc(n+1,sizeof *p->path_offset);
    if (!p->path_offset) return "port branch allocation failed";
    for (int pass=0;pass<2;++pass) {
        for (i=0;i<n;++i) {
            const mk_fdtd_port *line=p->ports+i;
            const mk_fdtd_auto_width *w=s->port_widths+i;
            int wide=w->minus>0 || w->plus>0,a=wide?w->axis:0;
            int first=line->start[a],last=first;
            if (wide) mk_fdtd_auto_width_range_(p,w,first,&first,&last);
            size_t count=(size_t)(last-first)+1,begin=p->path_offset[i];
            if (!pass) {
                if (count>SIZE_MAX/sizeof *p->paths-begin) return "too many port branches";
                p->path_offset[i+1]=begin+count;
                continue;
            }
            const double *x=p->axis[a],*d=p->width_[a];
            double lo=x[line->start[a]]-w->minus,hi=x[line->start[a]]+w->plus;
            for (int k=first;k<=last;++k) {
                mk_fdtd_port path=*line; path.start[a]=k;
                if (wide) {
                    double left=k?x[k-1]+0.5*d[k-1]:x[0];
                    double right=k<p->cfg.n[a]?x[k]+0.5*d[k]:x[k];
                    double span=fmin(hi,right)-fmax(lo,left);
#if defined(MK_MUTATE) && MK_MUTATE == 4025
                    span=(hi-lo)/(double)count; /* equal conductance on a graded grid */
#endif
                    path.resistance=line->resistance/(span/(hi-lo));
                    if (!mk_fdtd_passive_(path.resistance)) return "unrepresentable port branch resistance";
                }
                const char *err=mk_fdtd_auto_path_(p,&path);
#if defined(MK_MUTATE) && MK_MUTATE == 4031
                if (k!=line->start[a]) err=NULL;
#endif
                if (err) return err;
#if !defined(MK_MUTATE) || MK_MUTATE != 4026
                for (size_t j=0;j<begin;++j)
                    if (mk_fdtd_auto_share_(p->paths+j,&path)) return "port branches share electric edges";
#endif
                p->paths[begin+(size_t)(k-first)]=path;
            }
        }
        if (!pass) {
            p->paths=malloc(p->path_offset[n]*sizeof *p->paths);
            if (!p->paths) return "port branch allocation failed";
        }
    }
    return NULL;
}

static inline const char *mk_fdtd_auto_plan_(mk_fdtd_auto *out,const mk_fdtd_auto_scene *s,double refinement,double base_ratio,
                                                     mk_fdtd_auto_tally *tally)
{
    if (!s || !s->materials || !s->nmaterials || s->nmaterials>INT_MAX ||
        s->nshapes>(size_t)INT_MAX/4 || (s->nshapes && !s->shapes) ||
        s->nports>(size_t)INT_MAX/4 || (s->nports && !s->ports) ||
        s->nprobes>SIZE_MAX/sizeof(mk_fdtd_auto_probe) || (s->nprobes && !s->probes) ||
        !mk_fdtd_positive_(s->fmin) || !mk_fdtd_positive_(s->fmax) || !(s->fmax>s->fmin) ||
        !(s->phase_error>0.0 && s->phase_error<1.0) || !(refinement>=1.0 && isfinite(refinement)) ||
        (s->bounded!=0 && s->bounded!=1)) return "invalid scene, frequency band or quality";
    if (!mk_fdtd_passive_(s->cells_part) || !mk_fdtd_passive_(s->cells_gap) || !isfinite(s->cells_slot) ||
        !mk_fdtd_passive_(s->min_cell[0]) || !mk_fdtd_passive_(s->min_cell[1]) || !mk_fdtd_passive_(s->min_cell[2]) ||
        !mk_fdtd_passive_(s->max_cells) || !mk_fdtd_passive_(s->max_bytes) || !(s->max_moved>=0)) return "invalid cell size or limit";
    for (size_t i=0;i<s->nports;++i) {
        if (!mk_fdtd_passive_(s->ports[i].resistance)) return "invalid port resistance";
        if (s->ports[i].open<0 || s->ports[i].open>3) return "invalid port end: open is 0 to 3";
        if (s->port_widths) {
            const mk_fdtd_auto_width *w=s->port_widths+i;
            if (!mk_fdtd_passive_(w->minus) || !mk_fdtd_passive_(w->plus)) return "invalid port width";
            if (w->minus>0 || w->plus>0) {
                if (w->axis<0 || w->axis>2 || s->ports[i].start[w->axis]!=s->ports[i].end[w->axis])
                    return "port width must run transversely";
                double mid=s->ports[i].start[w->axis],lo=mid-w->minus,hi=mid+w->plus;
                if (!mk_fdtd_positive_(hi-lo)
#if !defined(MK_MUTATE) || MK_MUTATE != 4029
                    || (s->bounded && (lo<s->lo[w->axis] || hi>s->hi[w->axis]))
#endif
                   )
                    return "invalid port width or aperture outside domain";
            }
        }
    }
    for (size_t i=0;i<s->nprobes;++i) {
        if (s->probes[i].component<0 || s->probes[i].component>=6) return "invalid Yee probe component";
        for (int a=0;a<3;++a) if (!isfinite(s->probes[i].at[a])) return "probe outside the computational domain";
    }
    mk_fdtd_auto p={0}; mk_fdtd_auto_geom g={0}; mk_fdtd_auto_sizes_ sizes={0};
    mk_fdtd_auto_partition_ part[3]={{0}}; mk_fdtd_auto_key_ *key=NULL;
    p.cells_per_wave=mk_fdtd_auto_cells_per_wave(s->phase_error);
    p.growth=1.0+(base_ratio-1.0)/refinement; p.cfg.courant=0.99;
    size_t sheets=0,meshes=0,solids=0,capacity=2+2*s->nports;
    double feature=HUGE_VAL,max_eps=s->materials[0].eps_r,max_mu=s->materials[0].mu_r,least_eps=max_eps,least_mu=max_mu;
    int simple_cavity=!s->materials[0].npoles && s->materials[0].sigma==0.0,narrow=-1;
    double *index=malloc(s->nmaterials*sizeof *index);
    unsigned char *good=malloc(s->nmaterials),*metal=calloc(2*s->nshapes+1,1),*conductor=metal?metal+s->nshapes:NULL;
    const char *err="material workspace allocation failed";
    if (!index || !good || !metal) goto finish;
    for (size_t i=0;i<s->nmaterials;++i) {
        const mk_fdtd_auto_material *m=s->materials+i;
        good[i]=m->npoles?m->conductor>0:mk_fdtd_auto_good_(m,s->fmax,s->phase_error)!=0;
        if (good[i] && (!i || m->npoles)) { err=i?"a perfect conductor takes no poles":"the background cannot be a conductor"; goto finish; }
        index[i]=good[i]?1.0:mk_fdtd_auto_index_(m,s->fmin,s->fmax);
        if (!mk_fdtd_positive_(index[i])) { err="invalid material or unbounded in-band pole"; goto finish; }
        if (m->npoles>SIZE_MAX/sizeof(mk_fdtd_pole)-p.npoles) { err="pole count overflow"; goto finish; }
        p.npoles+=m->npoles;
    }
    err=mk_fdtd_auto_geom_init_(&g,s->shapes,s->nshapes,!s->disjoint);
    if (err) goto finish;
    p.parts=calloc(s->nshapes?s->nshapes:1,sizeof *p.parts); p.nparts=s->nshapes;
    if (!p.parts) { err="out of memory for shapes"; goto finish; }
    for (int a=0;a<3;++a) { p.interior_lo[a]=HUGE_VAL; p.interior_hi[a]=-HUGE_VAL; }
    for (size_t i=0;i<s->nshapes;++i) {
        const mk_fdtd_auto_shape *sh=s->shapes+i;
        conductor[i]=sh->kind==MK_FDTD_AUTO_SHEET;
        if (sh->kind==MK_FDTD_AUTO_SHEET) ++sheets;
        else {
            if (sh->material<0 || (size_t)sh->material>=s->nmaterials) { err="shape material index out of range"; goto finish; }
            const mk_fdtd_auto_material *m=s->materials+sh->material;
            if (good[sh->material]) {
                metal[i]=conductor[i]=1; ++solids; simple_cavity=0;
                p.parts[i].conductor=m->conductor>0?1:2;
#if defined(MK_MUTATE) && MK_MUTATE == 3071
                if (!m->conductor && mk_fdtd_auto_mean_(g.item+i,NULL)<0) { /* a film of any thickness is a perfect conductor */
#else
                if (!m->conductor && mk_fdtd_auto_mean_(g.item+i,NULL)<mk_fdtd_auto_skin_(m,s->fmin,s->phase_error)) {
#endif
                    err="a conductor thinner than its current's depth: set its material's conductor to 1 (perfect) or -1 (cells that resolve the depth)";
                    goto finish;
                }
            } else {
                max_eps=fmax(max_eps,m->eps_r); max_mu=fmax(max_mu,m->mu_r);
                least_eps=fmin(least_eps,m->eps_r); least_mu=fmin(least_mu,m->mu_r);
                if (m->sigma>0.0 || m->npoles) simple_cavity=0;
            }
        }
        size_t add=2;
        if (sh->kind==MK_FDTD_AUTO_MESH) ++meshes;
        if (sh->kind==MK_FDTD_AUTO_SHEET || sh->kind==MK_FDTD_AUTO_EXTRUSION) {
            if (sh->polygon.n>INT_MAX-2) { err="too many polygon coordinates"; goto finish; }
            add+=sh->polygon.n;
        }
        if (add>INT_MAX-1-capacity) { err="too many required vertices"; goto finish; }
        capacity+=add;
        for (int a=0;a<3;++a) {
            double lo=g.item[i].lo[a],hi=g.item[i].hi[a];
            if (hi>lo && !(s->bounded && lo==s->lo[a] && hi==s->hi[a]) && hi-lo<feature) { feature=hi-lo; narrow=(int)i; }
            p.interior_lo[a]=fmin(lo,p.interior_lo[a]); p.interior_hi[a]=fmax(hi,p.interior_hi[a]);
        }
    }
    for (size_t i=0;i<s->nports;++i) for (int a=0;a<3;++a) {
        double start=s->ports[i].start[a],end=s->ports[i].end[a];
        if (!(isfinite(start) && isfinite(end) && start<=end)) { err="invalid port coordinates"; goto finish; }
        if (end>start && end-start<feature) { feature=end-start; narrow=-2-(int)i; }
        if (s->port_widths && s->port_widths[i].axis==a && (s->port_widths[i].minus>0 || s->port_widths[i].plus>0)) {
            start-=s->port_widths[i].minus; end+=s->port_widths[i].plus;
        }
        p.interior_lo[a]=fmin(start,p.interior_lo[a]); p.interior_hi[a]=fmax(end,p.interior_hi[a]);
    }
    double margin=(-log(s->phase_error)/(12.566370614359172954*s->fmin))*(MK_FDTD_C0/index[0]);
#if defined(MK_MUTATE) && MK_MUTATE == 3039
    margin*=0.5;
#endif
    double longest=0.0;
    int closed=1;
    for (int a=0;a<3;++a) {
        for (int d=2*a;d<2*a+2;++d) {
            p.cfg.face[d]=s->bounded?s->face[d]:MK_FDTD_CPML;
            if (p.cfg.face[d]<MK_FDTD_PEC || p.cfg.face[d]>MK_FDTD_CPML) { err="invalid outer boundary"; goto finish; }
            if (p.cfg.face[d]!=MK_FDTD_PEC) closed=0;
        }
        if (s->bounded) { p.interior_lo[a]=s->lo[a]; p.interior_hi[a]=s->hi[a]; }
        else {
            for (size_t i=0;i<s->nprobes;++i) {
                double v=s->probes[i].at[a]; p.interior_lo[a]=fmin(p.interior_lo[a],v); p.interior_hi[a]=fmax(p.interior_hi[a],v);
            }
            p.interior_lo[a]-=margin; p.interior_hi[a]+=margin;
        }
        double length=p.interior_hi[a]-p.interior_lo[a];
        if (!mk_fdtd_positive_(length)) { err="invalid or empty spatial domain"; goto finish; }
        longest=fmax(longest,length);
    }
#if !defined(MK_MUTATE) || MK_MUTATE != 3032
    if (closed && simple_cavity && !sheets && !s->nports && longest<0.5*(MK_FDTD_C0/s->fmax)/sqrt(max_eps)/sqrt(max_mu)) {
        err="closed dielectric box cannot hold a half wavelength anywhere in the band"; goto finish;
    }
#else
    (void)closed; (void)longest; (void)max_eps; (void)max_mu; (void)simple_cavity;
#endif
    /* Counting makes no cells, so only its axes are bounded. A byte limit holds 144 bytes a site at the least. */
    double limit=tally?HUGE_VAL:fmin(s->max_cells>0?s->max_cells:HUGE_VAL,s->max_bytes>0?s->max_bytes/144:HUGE_VAL);
#if defined(MK_MUTATE) && MK_MUTATE == 3057
    limit=HUGE_VAL; /* the limits are not read */
#endif
    if (meshes) {
        p.growth=base_ratio; /* the widths refine on fixed planes; what two spans differ by stays */
        err=mk_fdtd_auto_measure_(&sizes,&g,conductor,s->ports,s->nports,&p);
        if (err) goto finish;
        for (size_t i=0;i<s->nshapes;++i) {
            p.parts[i].thickness=sizes.part[i]<HUGE_VAL?sizes.part[i]:0.0;
            p.parts[i].gap=sizes.gap[i]<HUGE_VAL?sizes.gap[i]:0.0; p.parts[i].slot=sizes.slot[i]<HUGE_VAL?sizes.slot[i]:0.0;
        }
        for (int a=0;a<3;++a) {
            err=mk_fdtd_auto_mesh_axis_(&p,s,&g,&sizes,conductor,index,a,refinement,fmin(limit,5e7),capacity,tally);
            if (err) goto finish;
        }
        p.cells_per_wave*=refinement;
    } else {
        double pitch=feature;
        key=malloc(capacity*sizeof *key);
        if (!key) { err="axis key allocation failed"; goto finish; }
        for (int a=0;a<3;++a) {
            err=mk_fdtd_auto_partition_axis_(&part[a],&p,s,&g,metal,index,a,&pitch,capacity,key);
            if (err) goto finish;
        }
        /* Refine the pitch the physical scene can actually accommodate. If the
           initial target was infeasible, dividing that target alone can produce
           several nominal refinements at essentially the same resolution. */
        err=mk_fdtd_auto_fit_(part,base_ratio,&pitch);
        if (err) goto finish;
        double before[3]={0,0,0}; int count[3]={0,0,0};
        for (int a=0;a<3 && tally;++a) {
            double *x=malloc((size_t)part[a].n*sizeof *x);
            err="axis allocation failed";
            if (!x) goto finish;
            count[a]=mk_fdtd_auto_layout_(part[a].span,part[a].ns,part[a].edges,pitch,base_ratio,x,NULL); before[a]=mk_fdtd_auto_narrowest_(x,part[a].n);
            free(x);
        }
        if (refinement>1.0) {
            pitch/=refinement;
            p.cells_per_wave*=refinement;
            if (!mk_fdtd_positive_(pitch) || !mk_fdtd_positive_(p.cells_per_wave)) { err="refinement exceeds floating-point range"; goto finish; }
            for (int a=0;a<3;++a) for (int j=0;j<part[a].ns;++j) part[a].span[j].maxstep/=refinement;
            err=mk_fdtd_auto_fit_(part,p.growth,&pitch);
            if (err) goto finish;
        }
        double inner=1;
        for (int a=0;a<3;++a) { inner*=part[a].n-1; if (part[a].n>5e7) inner=HUGE_VAL; }
        if (inner>limit) { err="grid exceeds the cell or byte limit"; goto finish; }
        for (int a=0;a<3;++a) {
            int n=part[a].n;
            double *x=malloc((size_t)n*sizeof *x); unsigned char *why=malloc((size_t)n);
            err="axis allocation failed";
            if (x && why) err=mk_fdtd_auto_layout_(part[a].span,part[a].ns,part[a].edges,pitch,p.growth,x,why)==n?
                              mk_fdtd_auto_axis_(&p,s,x,why,n,index[0],a):"axis layout did not reproduce its vertex count";
            if (!err && tally) {
                tally->finer[a]=before[a]/mk_fdtd_auto_narrowest_(x,n); tally->denser[a]=(n-1.0)/(count[a]-1.0);
                int j=0;
                for (int k=1;k+1<n;++k) if (x[k+1]-x[k]<x[j+1]-x[j]) j=k;
                mk_fdtd_auto_force_add_(tally,a,(mk_fdtd_auto_force){x[j],x[j+1],MK_FDTD_AUTO_BY_PITCH,narrow,-1});
            }
            free(x); free(why);
            if (err) goto finish;
        }
    }
    {
        double cells=1,sites=1,history=0,norm=0,least[3],media=0;
        size_t missed,thin;
        for (int a=0;a<3;++a) {
            int n=p.cfg.n[a];
            cells*=n; sites*=n+1.0; least[a]=HUGE_VAL;
            for (int j=0;j<n;++j) least[a]=fmin(least[a],p.width_[a][j]);
#if defined(MK_MUTATE) && MK_MUTATE == 3070
            norm=1/least[a]; /* one axis bounds the time step */
#else
            norm=hypot(norm,1/least[a]);
#endif
        }
        for (int a=0;a<3;++a) for (int d=0;d<2;++d) history+=4*sites/(p.cfg.n[a]+1.0)*p.cfg.pml[2*a+d].cells;
        for (size_t i=0;i<s->nmaterials;++i) media+=s->materials[i].npoles!=0;
        double solver=8*(18*sites+history),plan=cells*(8*(3+media)+4)+(sheets || solids?sites:0);
        if (!tally && ((s->max_cells>0 && cells>s->max_cells && limit<HUGE_VAL) || (s->max_bytes>0 && solver+plan>s->max_bytes && limit<HUGE_VAL))) {
            err="grid exceeds the cell or byte limit"; goto finish;
        }
        if (!mk_fdtd_auto_parts_(&p,s,&g,&sizes,conductor,&missed,&thin)) { err="out of memory classifying cells"; goto finish; }
        if (p.nmoves>1) qsort(p.moves,p.nmoves,sizeof *p.moves,mk_fdtd_auto_moved_);
        if (tally) {
            if (solids && !s->plain_edges && cells<1e12) {
                mk_fdtd_auto_rim_ *rim; size_t count;
                if (!mk_fdtd_auto_rims_(&p,&g,metal,&rim,&count)) { err="out of memory at the conductors' edges"; goto finish; }
                const double bulk=least_eps; mk_fdtd_auto_row_ w; int ok=mk_fdtd_auto_row_init_(&w,1);
                for (size_t i=0;i<count && ok;++i) {
                    double x[3]; for (int a=0;a<3;++a) x[a]=p.axis[a][rim[i].at[a]]+0.5*p.width_[a][rim[i].at[a]];
                    ok=mk_fdtd_auto_row_owner_(&g,x[0],x[1],x+2,1,&w);
                    int label=w.best[0]<0?0:s->shapes[w.best[0]].material;
#if !defined(MK_MUTATE) || MK_MUTATE != 3090 /* the time step leaves the scaled cells out */
                    least_eps=fmin(least_eps,rim[i].eps*(good[label]?bulk:s->materials[label].eps_r));
#else
                    (void)label; (void)bulk;
#endif
                }
                mk_fdtd_auto_row_free_(&w); free(rim); tally->rims=count;
                if (!ok) { err="out of memory at the conductors' edges"; goto finish; }
            }
            err=mk_fdtd_auto_open_(&p,s,&g,metal,tally);
            if (err) goto finish;
            tally->nmoves=p.nmoves;
            for (size_t i=0;i<p.nmoves && i<MK_FDTD_AUTO_FORCES;++i) tally->move[i]=p.moves[i];
            for (int a=0;a<3;++a) { tally->n[a]=p.cfg.n[a]; tally->smallest[a]=least[a]; }
            tally->cells=cells; tally->solver_bytes=solver; tally->plan_bytes=plan;
            tally->dt=p.cfg.courant/(MK_FDTD_C0*norm)*sqrt(least_eps)*sqrt(least_mu);
            tally->steps=ceil(tally->seconds/tally->dt);
            tally->conductors=solids; tally->missed=missed; tally->thin=thin;
            *out=p; p=(mk_fdtd_auto){0}; err=NULL;
            goto finish;
        }
#if defined(MK_MUTATE) && MK_MUTATE == 3061
        if (meshes && !s->accept_missed && thin) { /* a part without a cell vanishes */
#else
        if (meshes && !s->accept_missed && (missed || thin)) {
#endif
            err=missed?"a part holds no cell center: mk_fdtd_auto_count names it, accept_missed takes the grid":
                       "a part is thinner than the cells across it: mk_fdtd_auto_count names it, accept_missed takes the grid";
            goto finish;
        }
        for (size_t i=0;i<p.nmoves;++i) {
            const mk_fdtd_auto_move *m=p.moves+i; const mk_fdtd_auto_part *q=p.parts+m->shape;
            if (!q->cells || (q->across>0 && q->across<0.999)) continue; /* a part accepted as missed */
#if defined(MK_MUTATE) && MK_MUTATE == 3086
            break; /* a face may move by any share */
#endif
            if (m->share<=(s->max_moved>0?s->max_moved:0.05)) break;
            err=mk_fdtd_auto_say_("shape %d: its face at %c = %.9g m is at %.9g m on the grid, where another plane lies too near: %.2g of the %.3g m beside it; draw the two on one plane or apart, or set max_moved",
                                  m->shape,"xyz"[m->axis],m->at,m->to,m->share,m->room);
            goto finish;
        }
        err=mk_fdtd_auto_open_(&p,s,&g,metal,NULL);
        if (err) goto finish;
        if (!(sites<(double)(SIZE_MAX/(18*sizeof(double))))) { err="grid dimensions overflow"; goto finish; }
        p.cells=1; p.sites=1;
        for (int a=0;a<3;++a) { p.cells*=(size_t)p.cfg.n[a]; p.sites*=(size_t)p.cfg.n[a]+1; }
    }
    err=mk_fdtd_auto_fill_(&p,s,&g,sheets,good,metal);
    if (!err) err=mk_fdtd_auto_paths_(&p,s);
    if (!err) { mk_fdtd_auto_free(out); *out=p; p=(mk_fdtd_auto){0}; }
finish:
    for (int a=0;a<3;++a) { free(part[a].span); free(part[a].edges); }
    free(key); mk_fdtd_auto_sizes_free_(&sizes); mk_fdtd_auto_geom_free(&g);
    free(index); free(good); free(metal); mk_fdtd_auto_free(&p); return err;
}

static inline const char *mk_fdtd_auto_build_growth_(mk_fdtd_auto *out,const mk_fdtd_auto_scene *s,double refinement,double base_ratio)
{
    return out?mk_fdtd_auto_plan_(out,s,refinement,base_ratio,NULL):"invalid scene, frequency band or quality";
}

static inline const char *mk_fdtd_auto_build(mk_fdtd_auto *out,const mk_fdtd_auto_scene *s,double refinement)
{
    return mk_fdtd_auto_build_growth_(out,s,refinement,1.5);
}

/* The grid mk_fdtd_auto_build would make, without its cells. seconds: the time
   to be simulated, or 0. parts: an entry a shape, or NULL. Parts that hold no
   cell and limits that are exceeded are counted, not refused. */
static inline const char *mk_fdtd_auto_count(mk_fdtd_auto_tally *out,const mk_fdtd_auto_scene *s,double refinement,
                                             double seconds,mk_fdtd_auto_part *parts)
{
    mk_fdtd_auto p={0};
    if (!out || !s || !mk_fdtd_passive_(seconds)) return "invalid count request";
    mk_fdtd_auto_tally t={.seconds=seconds};
    const char *err=mk_fdtd_auto_plan_(&p,s,refinement,1.5,&t);
    if (!err) {
        *out=t;
        if (parts && p.nparts) memcpy(parts,p.parts,p.nparts*sizeof *parts);
    }
    mk_fdtd_auto_free(&p);
    return err;
}

static inline int mk_fdtd_auto_init(mk_fdtd *state,const mk_fdtd_auto *p)
{
    mk_fdtd s={0};
    if (!state || !p || !mk_fdtd_init(&s,&p->cfg)) return 0;
    if (p->pec)
#if defined(MK_MUTATE) && MK_MUTATE == 3059
        for (size_t u=0;u<s.sites;++u) for (int a=0;a<2;++a) if (p->pec[u]&(1<<a)) { /* the vertical edges stay free */
#else
        for (size_t u=0;u<s.sites;++u) for (int a=0;a<3;++a) if (p->pec[u]&(1<<a)) {
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3033
            if (a==0) continue;
#endif
            s.keep_[a][u]=0.0; s.drive_[a][u]=0.0;
        }
    if (p->npoles && !mk_fdtd_set_poles(&s,p->poles,p->npoles)) { mk_fdtd_free(&s); return 0; }
    mk_fdtd_free(state); *state=s; return 1;
}
#include "mk_fdtd_auto_time.h"
#endif
