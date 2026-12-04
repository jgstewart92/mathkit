/* A single TEM mode of a straight, two-conductor line with a homogeneous,
   nonmagnetic dielectric. On a transverse Yee plane solve for the potential
   at one volt on the signal and zero on its enclosing return. Its gradient g
   gives the radial electric field, including the staircase and graded cells.
   On transverse edge areas A, W=sum(A*g*g), V=sum(A*g*E)/W. Driving with
   sheet current I*g/W delivers exactly VI. The terminal resistance is solved
   at the time midpoint in the same Ampere update as the ordinary line port.
   Use PMC end planes for matched loads. An internal driven plane is a shunt.
   The port owns its weights. Rebuild it after changing the grid geometry or
   conductor mask or rebinding material or shield laws. Cross-section impedance bounds describe the supplied
   polygon drawing; grid_z is the impedance of the discrete transverse mode. */
#ifndef MK_FDTD_RING_H
#define MK_FDTD_RING_H
#include "mk_fdtd_auto.h"
#include "mk_xsec.h"
#include <complex.h>

typedef struct {
    size_t site;                  /* transverse site at axial vertex zero */
    int axis;
    double project, inject, flux;
} mk_fdtd_ring_edge_;

typedef struct {
    const mk_fdtd *grid;
    mk_fdtd_ring_edge_ *edges;
    size_t count;
    int axis, plane;
    mk_xsec_mode section;
    double grid_z, response_;
    const double *coefficients_, *geometry_;
    const void *sheet_;
} mk_fdtd_ring;

static inline void mk_fdtd_ring_free(mk_fdtd_ring *r)
{
    if (r) { free(r->edges); *r=(mk_fdtd_ring){0}; }
}

enum { MK_RING_FREE_=-1, MK_RING_GROUND_=-2, MK_RING_SIGNAL_=-3, MK_RING_OTHER_=-4 };

/* A fixed transverse edge makes its endpoints equipotential. Flood only the
   dielectric reached from the signal, stopping at the named return. */
static inline int mk_fdtd_ring_nodes_(const mk_fdtd *s,const unsigned char *mask,int a,int plane,
        int signal,int ground,int *id,int *parent,int *queue)
{
    int b=(a+1)%3,c=(a+2)%3,ny=s->n[c]+1,n=(s->n[b]+1)*ny,delta[2]={ny,1};
    for (int i=0;i<n;++i) { parent[i]=i; id[i]=MK_RING_FREE_; }
    for (int i=0;i<=s->n[b];++i) for (int j=0;j<=s->n[c];++j) {
        int q[3],node=i*ny+j;
        q[a]=plane; q[b]=i; q[c]=j;
        size_t site=mk_fdtd_index(s,q[0],q[1],q[2]);
        for (int t=0;t<2;++t) {
            int d=t?c:b;
            if (q[d]==s->n[d]) continue;
            if (mk_fdtd_fixed_(s,d,q) || (mask && (mask[site]&(1<<d))) || s->drive_[d][site]==0.0 ||
                (s->metal_.area && s->metal_.area(s->metal_.ctx,d,site)<1.0) ||
                (s->sheet_.edge && s->sheet_.edge(s->sheet_.ctx,d,site))) {
                mk_xs_join_(parent,node,node+delta[t]);
                id[node]=id[node+delta[t]]=MK_RING_OTHER_;
            }
        }
    }
    if (id[signal]==MK_RING_FREE_ || id[ground]==MK_RING_FREE_) return -1;
    signal=mk_xs_root_(parent,signal); ground=mk_xs_root_(parent,ground);
    if (signal==ground) return -1;
    int tail=0,unknowns=0,found=0;
    for (int i=0;i<n;++i) if (id[i]==MK_RING_OTHER_) {
        int root=mk_xs_root_(parent,i);
        if (root==signal) { id[i]=MK_RING_SIGNAL_; queue[tail++]=i; }
        else if (root==ground) id[i]=MK_RING_GROUND_;
    }
    for (int k=0;k<tail;++k) {
        int i=queue[k],x=i/ny,y=i%ny;
        if (!x || x==s->n[b] || !y || y==s->n[c]) return -1;
        int near[4]={i-ny,i+ny,i-1,i+1};
        for (int t=0;t<4;++t) {
            int j=near[t];
            if (id[j]==MK_RING_FREE_) { id[j]=unknowns++; queue[tail++]=j; }
            else if (id[j]==MK_RING_GROUND_) found=1;
            else if (id[j]==MK_RING_OTHER_) return -1;
        }
    }
    return found?unknowns:-1;
}

static inline int mk_fdtd_ring_potential_(const mk_fdtd *s,int b,int c,const int *id,int m,double *v)
{
    if (!m) return 1;
    size_t cap=(size_t)5*m;
    int *indices=malloc(2*cap*sizeof *indices);
    double *value=malloc(cap*sizeof *value),*rhs=calloc((size_t)m,sizeof *rhs);
    mk_csr matrix={0};
    int ok=0,ny=s->n[c]+1;
    if (!indices || !value || !rhs) goto done;
    int *cols=indices+cap,used=0;
    for (int i=1;i<s->n[b];++i) for (int j=1;j<s->n[c];++j) {
        int n=i*ny+j,row=id[n];
        if (row<0) continue;
        int near[4]={n-ny,n+ny,n-1,n+1};
        double w[4]={s->dual_[c][j]/s->d_[b][i-1],s->dual_[c][j]/s->d_[b][i],
                     s->dual_[b][i]/s->d_[c][j-1],s->dual_[b][i]/s->d_[c][j]};
        double diagonal=0.0;
        for (int t=0;t<4;++t) {
            int other=id[near[t]];
            diagonal+=w[t];
            if (other==MK_RING_SIGNAL_) rhs[row]+=w[t];
            else if (other>=0) { indices[used]=row; cols[used]=other; value[used++]=-w[t]; }
        }
        indices[used]=cols[used]=row; value[used++]=diagonal;
    }
    if (!mk_csr_from_triplets(&matrix,m,used,indices,cols,value))
        ok=mk_cg(&matrix,rhs,v,MK_PC_IC0,1e-12,m+1,NULL,NULL)==0;
done:
    mk_csr_free(&matrix); free(indices); free(value); free(rhs); return ok;
}

/* Transverse indices are in cyclic order (axis+1,axis+2) mod 3. Both seeds
   must touch their respective conductors. mask uses mk_fdtd_auto.pec bits;
   supply the PEC geometry of a coated conductor, even when its E is active.
   section is the solved physical drawing, with signal_net against its return. */
static inline int mk_fdtd_ring_init(mk_fdtd_ring *out,const mk_fdtd *s,const unsigned char *mask,
        int a,int plane,const int signal[2],const int ground[2],const mk_xsec *section,int signal_net)
{
    if (!out || !s || !s->storage_ || a<0 || a>2 || plane<0 || plane>s->n[a] || !signal || !ground ||
        !section || section->n!=2 || !section->c || !section->c0 || !section->c_lo || !section->c_hi ||
        !section->c0_lo || !section->c0_hi || !mk_fdtd_positive_(section->eps) || signal_net<0 || signal_net>=2) return 0;
    if ((plane==0 && s->face[2*a]!=MK_FDTD_PMC) || (plane==s->n[a] && s->face[2*a+1]!=MK_FDTD_PMC)) return 0;
    int b=(a+1)%3,c=(a+2)%3,ny=s->n[c]+1;
    for (int t=0;t<2;++t) {
        int d=t?c:b;
        if (signal[t]<0 || signal[t]>s->n[d] || ground[t]<0 || ground[t]>s->n[d]) return 0;
    }
    size_t nodes=((size_t)s->n[b]+1)*ny;
    if (nodes>INT_MAX/5 || nodes>SIZE_MAX/(2*sizeof(mk_fdtd_ring_edge_))) return 0;
    mk_fdtd_ring r={.grid=s,.axis=a,.plane=plane,.geometry_=s->geometry_,.coefficients_=s->electric_,.sheet_=s->sheet_.ctx};
    if (mk_xsec_line(section,signal_net,NULL,&r.section) || !mk_fdtd_positive_(r.section.z.lo) ||
        !(r.section.z.lo<=r.section.z.v && r.section.z.v<=r.section.z.hi) || !isfinite(r.section.z.hi)) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3868
    r.section.z.lo=r.section.z.hi=r.section.z.v;
#endif
    int *map=malloc(3*nodes*sizeof *map);
    double *v=NULL,energy=0.0;
    int ok=0;
    if (!map) goto done;
    int m=mk_fdtd_ring_nodes_(s,mask,a,plane,signal[0]*ny+signal[1],ground[0]*ny+ground[1],map,map+nodes,map+2*nodes);
    if (m<0) goto done;
    v=calloc((size_t)m+1,sizeof *v);
    r.edges=malloc(2*nodes*sizeof *r.edges);
    if (!v || !r.edges || !mk_fdtd_ring_potential_(s,b,c,map,m,v)) goto done;
    for (int i=0;i<=s->n[b];++i) for (int j=0;j<=s->n[c];++j) {
        int node=i*ny+j;
        for (int t=0;t<2;++t) {
            int d=t?c:b,pos=t?j:i,other=t?b:c;
            if (pos==s->n[d]) continue;
            int left=map[node],right=map[node+(t?1:ny)];
            double u=left>=0?v[left]:(double)(left==MK_RING_SIGNAL_);
            double w=right>=0?v[right]:(double)(right==MK_RING_SIGNAL_);
            double gradient=(u-w)/s->d_[d][pos];
            if (gradient==0.0) continue;
            double area=s->d_[d][pos]*s->dual_[other][t?i:j];
            size_t site=(size_t)i*s->stride[b]+(size_t)j*s->stride[c];
            mk_fdtd_ring_edge_ e={.site=site,.axis=d,.flux=area*gradient,.inject=gradient};
            r.edges[r.count++]=e;
            energy+=gradient*e.flux;
        }
    }
    if (!mk_fdtd_positive_(energy)) goto done;
    r.grid_z=MK_FDTD_MU0/(r.section.delay.v*energy);
    if (!mk_fdtd_positive_(r.grid_z)) goto done;
    for (size_t k=0;k<r.count;++k) {
        mk_fdtd_ring_edge_ *e=r.edges+k;
        e->project=e->flux/energy;
        size_t u=e->site+(size_t)plane*s->stride[a];
        e->inject=(e->inject/energy)*(s->drive_[e->axis][u]/s->dual_[a][plane]);
        r.response_+=e->project*e->inject;
#if defined(MK_MUTATE) && MK_MUTATE == 3860
        e->project*=0.5;
#endif
        if (!isfinite(e->inject) || !isfinite(e->project)) goto done;
    }
    if (!mk_fdtd_positive_(r.response_)) goto done;
    mk_fdtd_ring_free(out); *out=r; ok=1;
done:
    if (!ok) free(r.edges);
    free(map); free(v); return ok;
}

/* The two points are conductor-interior coordinates (m) in the cyclic
   transverse axes. The port plane must be an axis vertex of the plan. */
static inline int mk_fdtd_auto_ring(mk_fdtd_ring *out,const mk_fdtd *s,const mk_fdtd_auto *p,int a,double plane,
        const double signal[2],const double ground[2],const mk_xsec *section,int net)
{
    if (!s || !s->storage_ || !p || a<0 || a>2 || !signal || !ground || !isfinite(plane) ||
        memcmp(s->n,p->cfg.n,sizeof s->n)) return 0;
    int seed[2][2];
    for (int d=0;d<3;++d) if (!p->axis[d] || !p->cfg.spacing[d] ||
        memcmp(p->cfg.spacing[d],s->d_[d],(size_t)s->n[d]*sizeof(double))) return 0;
    for (int k=0;k<2;++k) for (int t=0;t<2;++t) {
        int d=(a+1+t)%3,n=p->cfg.n[d];
        double v=k?ground[t]:signal[t]; const double *x=p->axis[d];
        if (!(v>=x[0] && v<=x[n])) return 0;
        int lo=0,hi=n;
        while (lo<hi) { int j=lo+(hi-lo)/2; if (x[j]<v) lo=j+1; else hi=j; }
        seed[k][t]=lo && v-x[lo-1]<=x[lo]-v?lo-1:lo;
    }
    const unsigned char *mask=s->metal_.area?NULL:p->pec;
    return mk_fdtd_ring_init(out,s,mask,a,mk_fdtd_auto_vertex_(p->axis[a],s->n[a],plane),seed[0],seed[1],section,net);
}

/* Project E at an axial vertex (integer time) and H at an axial cell center
   (half a time step earlier). Other slices must share the port cross section.
   Magnetic current is positive along the positive propagation axis. */
static inline int mk_fdtd_ring_live_(const mk_fdtd_ring *r)
{
    return r && r->edges && r->grid && r->grid->storage_ && r->geometry_==r->grid->geometry_ &&
           r->coefficients_==r->grid->electric_ && r->sheet_==r->grid->sheet_.ctx;
}

static inline double mk_fdtd_ring_voltage(const mk_fdtd_ring *r,int plane)
{
    if (!mk_fdtd_ring_live_(r) || plane<0 || plane>r->grid->n[r->axis]) return nan("");
    const mk_fdtd *s=r->grid; double v=0.0;
    size_t offset=(size_t)plane*s->stride[r->axis];
    for (size_t k=0;k<r->count;++k) {
        const mk_fdtd_ring_edge_ *e=r->edges+k;
        v+=e->project*s->field[e->axis][offset+e->site];
    }
    return v;
}

static inline double mk_fdtd_ring_current(const mk_fdtd_ring *r,int cell)
{
    if (!mk_fdtd_ring_live_(r) || cell<0 || cell>=r->grid->n[r->axis]) return nan("");
    const mk_fdtd *s=r->grid; double current=0.0;
    size_t offset=(size_t)cell*s->stride[r->axis];
#if defined(MK_MUTATE) && MK_MUTATE == 3865
    offset=0;
#endif
    for (size_t k=0;k<r->count;++k) {
        const mk_fdtd_ring_edge_ *e=r->edges+k;
        double h=s->field[3+(3-r->axis-e->axis)][offset+e->site];
#if defined(MK_MUTATE) && MK_MUTATE == 3861
        current+=e->flux*h;
#else
        current+=e->flux*(e->axis==(r->axis+1)%3?h:-h);
#endif
    }
    return current;
}

typedef struct {
    const mk_fdtd_ring *port;
    double source, resistance;    /* Thevenin volts and ohms */
    double voltage, current;      /* midpoint terminal V and A into the field */
    double old_, denom_;
} mk_fdtd_ring_terminal;

typedef struct { mk_fdtd_ring_terminal *t; size_t n; } mk_fdtd_ring_drive_;

static inline void mk_fdtd_ring_apply_(mk_fdtd *s,void *context)
{
    mk_fdtd_ring_drive_ *drive=context;
    for (size_t j=0;j<drive->n;++j) {
        mk_fdtd_ring_terminal *t=drive->t+j; const mk_fdtd_ring *r=t->port;
        size_t offset=(size_t)r->plane*s->stride[r->axis];
        double v=mk_fdtd_ring_voltage(r,r->plane);
        t->current=(t->source-(0.5*t->old_+0.5*v))/t->denom_;
        for (size_t k=0;k<r->count;++k) {
            const mk_fdtd_ring_edge_ *e=r->edges+k;
            size_t u=offset+e->site;
#if defined(MK_MUTATE) && MK_MUTATE == 3862
            if (e->axis==(r->axis+2)%3) continue;
#endif
            s->field[e->axis][u]+=e->inject*t->current;
        }
        t->voltage=0.5*t->old_+0.5*mk_fdtd_ring_voltage(r,r->plane);
    }
}

/* Ports share the propagation axis and occupy distinct planes. No workspace
   allocation per step. Refusals leave both fields and terminal outputs alone. */
static inline int mk_fdtd_ring_step(mk_fdtd *s,mk_fdtd_ring_terminal *t,size_t n)
{
    if (!s || !s->storage_ || s->steps==UINT64_MAX || (n && !t)) return 0;
    for (size_t j=0;j<n;++j) {
        const mk_fdtd_ring *r=t[j].port;
        if (!mk_fdtd_ring_live_(r) || r->grid!=s ||
            !isfinite(t[j].source) || !mk_fdtd_passive_(t[j].resistance) ||
            !isfinite(t[j].resistance+0.5*r->response_)) return 0;
        for (size_t l=0;l<j;++l) {
            if (r->axis!=t[l].port->axis) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 3867
            if (r->plane==t[l].port->plane) return 0;
#endif
        }
    }
    for (size_t j=0;j<n;++j) {
        const mk_fdtd_ring *r=t[j].port; double d=r->response_;
#if defined(MK_MUTATE) && MK_MUTATE == 3863
        t[j].denom_=t[j].resistance+d;
#else
        t[j].denom_=t[j].resistance+0.5*d;
#endif
        t[j].old_=mk_fdtd_ring_voltage(r,r->plane);
    }
    mk_fdtd_ring_drive_ drive={t,n};
    return mk_fdtd_step_ports_(s,NULL,0,NULL,0,mk_fdtd_ring_apply_,&drive);
}

/* Phasors use exp(+i omega t). Positive length removes a uniform matched feed
   between the sample and its reference plane. gamma is alpha+i*beta in 1/m.
   Current points into the device at each port (reverse the far probe's sign).
   Use the terminal midpoint V,I or align the staggered field phasors first. */
typedef struct { double complex v,i,gamma; double ohms,length; } mk_fdtd_ring_wave;

static inline double complex mk_fdtd_ring_shift_(double complex value,double complex exponent)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3866
    exponent=-exponent;
#endif
    return value*cexp(exponent);
}

static inline int mk_fdtd_ring_s(mk_fdtd_ring_wave drive,mk_fdtd_ring_wave receive,double complex *out)
{
    if (!out || !mk_fdtd_positive_(drive.ohms) || !mk_fdtd_positive_(receive.ohms) ||
        !isfinite(drive.length) || !isfinite(receive.length)) return 0;
    double complex a=drive.v+drive.ohms*drive.i,b=receive.v-receive.ohms*receive.i;
#if defined(MK_MUTATE) && MK_MUTATE == 3869
    if (cabs(a)==0.0) { *out=0.0; return 1; }
#endif
    if (!(cabs(a)>0.0) || !isfinite(cabs(a))) return 0;
    double complex exponent=drive.gamma*drive.length+receive.gamma*receive.length;
    double complex result=mk_fdtd_ring_shift_(b/a,exponent);
#if !defined(MK_MUTATE) || MK_MUTATE != 3864
    result*=sqrt(drive.ohms)/sqrt(receive.ohms);
#endif
    if (!isfinite(creal(result)) || !isfinite(cimag(result))) return 0;
    *out=result; return 1;
}
#endif
