/* Shielded planar EFIE, exp(+i omega t), SI. Expand each unit-current rooftop
   or vertical rectangular pulse in the PEC box's orthonormal TE/TM modes.
   The exact layer reactions project back on the same shapes (Galerkin).
   Products of trigonometric functions give four translated/reflected kernels.
   Fold their spectrum onto the half-cell lattice and take an unscaled inverse
   FFT, retaining every requested harmonic, including those above Nyquist.
   Rautio & Harrington (1987), doi:10.1109/TMTT.1987.1133738; Itoh (1980),
   doi:10.1109/TMTT.1980.1130158; Rautio & Thelen (2021), doi:10.1109/TMTT.2020.3026376.
   Sample complex relative permittivities and sheet impedances at each frequency.
   The electrical walls, floor and lid are PEC; z increases from floor to lid. */
#ifndef MK_MOM_LAYER_H
#define MK_MOM_LAYER_H

#include "mk_mom_layer_port.h"
#include "mk_mom_layer_fft.h"
#include "mk_mom_layer_mode.h"
#include "mk_zlin.h"

enum { MK_MOM_LAYER_X, MK_MOM_LAYER_Y, MK_MOM_LAYER_Z };
typedef struct {
    int nx, ny, n;                      /* cells along x and y, dielectric slabs */
    double a, b;                        /* box footprint in m */
    const double *h;                    /* thickness[n], bottom first */
    const double complex *er;           /* relative permittivity[n] */
    const unsigned char *metal, *via;   /* occupied[(plane*ny+y)*nx+x], NULL for none */
    const double complex *sheet;        /* ohms/square for each metal cell, NULL for PEC */
} mk_mom_layer;

/* X is centered on the left face of cell (x,y), Y on its lower face, Z on
   its center. Sheet plane 0 is between slabs 0 and 1. Z names its slab. */
typedef struct { int axis, plane, x, y; } mk_mom_layer_edge;

static inline int mk_mom_layer_shape_(const mk_mom_layer *b)
{
    return b && b->n > 0 && b->n <= INT_MAX/3 && b->h && b->er &&
           b->nx > 0 && b->ny > 0 && b->nx <= (1<<27) && b->ny <= (1<<27) &&
           (size_t)b->nx <= SIZE_MAX/(size_t)b->ny/(size_t)(3*b->n) / sizeof(double complex) &&
           b->a > 0.0 && b->b > 0.0 && isfinite(b->a) && isfinite(b->b);
}

static inline size_t mk_mom_layer_cell_(const mk_mom_layer *b,int p,int x,int y)
{
    return ((size_t)p*b->ny+(size_t)y)*b->nx+(size_t)x;
}

static inline int mk_mom_layer_edge_ok_(const mk_mom_layer *b,mk_mom_layer_edge e)
{
    return e.axis >= 0 && e.axis <= 2 && e.plane >= 0 && e.plane < b->n-(e.axis!=2) &&
           e.x >= 0 && e.x < b->nx+(e.axis==0) && e.y >= 0 && e.y < b->ny+(e.axis==1);
}

/* Enumerate the connected interior rooftops, wall half-rooftops and vias.
   Pass NULL to size the output. Returns their count or -1 on invalid input
   or insufficient capacity. The incomplete output of a failed call is unused. */
static inline int mk_mom_layer_mesh(const mk_mom_layer *b,mk_mom_layer_edge *edges,int capacity)
{
    if (!mk_mom_layer_shape_(b) || capacity < 0) return -1;
    int count=0;
    for (int ax=0;ax<3;++ax) {
        const unsigned char *mask=ax==2?b->via:b->metal;
        if (!mask) continue;
        for (int p=0;p<b->n-(ax!=2);++p)
            for (int y=0;y<b->ny+(ax==1);++y)
                for (int x=0;x<b->nx+(ax==0);++x) {
                    int right=x<b->nx && y<b->ny && mask[mk_mom_layer_cell_(b,p,x,y)];
                    if (ax==2) { if (!right) continue; }
                    else {
                        int left=(ax==0?x:y)>0 &&
                            mask[mk_mom_layer_cell_(b,p,x-(ax==0),y-(ax==1))];
                        int wall=ax==0?(x==0 || x==b->nx):(y==0 || y==b->ny);
#if defined(MK_MUTATE) && MK_MUTATE == 2491
                        if (!(left || right)) continue;
#else
                        if (!(wall ? left || right : left && right)) continue;
#endif
                        (void)wall;
                    }
                    if (count==INT_MAX) return -1;
                    if (edges && count>=capacity) {
#if defined(MK_MUTATE) && MK_MUTATE == 2505
                        return count;
#else
                        return -1;
#endif
                    }
                    if (edges) edges[count]=(mk_mom_layer_edge){ax,p,x,y};
                    ++count;
                }
    }
    return count;
}

static inline int mk_mom_layer_wall_(const mk_mom_layer *b,mk_mom_layer_edge e)
{
    int pos=e.axis==0?e.x:e.y, end=e.axis==0?b->nx:b->ny;
    return e.axis==2?0:(pos==0?1:(pos==end?-1:0));
}

static inline double mk_mom_layer_sinc_(int m,int cells)
{
    if (m==0) return 1.0;
    int period=4*cells, t=m%period;
    if (t==0 || t==2*cells) return 0.0;
    double a=MK_FFT_PI/(2.0*cells);
    return sin((t<=2*cells?t:t-period)*a)/(m*a);
}

/* Integral of the sheet impedance times a pair of collinear shapes. */
static inline double complex mk_mom_layer_mass_(const mk_mom_layer *b,
                                                  mk_mom_layer_edge e,mk_mom_layer_edge f)
{
    if (!b->sheet || e.axis==2 || e.axis!=f.axis || e.plane!=f.plane) return 0.0;
    int along=e.axis==0, i=along?e.x:e.y, j=along?f.x:f.y, end=along?b->nx:b->ny;
    if ((along?e.y!=f.y:e.x!=f.x) || abs(i-j)>1) return 0.0;
    double ratio=(b->a/b->nx)/(b->b/b->ny);
    if (!along) ratio=1.0/ratio;
    int first=i>j?i-1:j-1, last=i<j?i:j;
    if (first<0) first=0;
    if (last>=end) last=end-1;
    double complex z=0;
    for (int k=first;k<=last;++k) {
        size_t cell=mk_mom_layer_cell_(b,e.plane,along?k:e.x,along?e.y:k);
        double complex s=b->sheet[cell];
        if (!mk_net_finite_(s) || creal(s)<0.0) return (double)NAN;
        z+=s;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2492
    return ratio*z/3.0;
#else
    return ratio*z/(i==j?3.0:6.0);
#endif
}

typedef struct { int axis,slot; } mk_mom_layer_group_;

static inline size_t mk_mom_layer_pair_(int i,int j)
{
    return (size_t)j*(j+1)/2+(size_t)i;  /* i <= j */
}

/* One mode H times cos/cos, cos/sin, sin/cos or sin/sin. Multiple harmonics
   may alias to one bin. The positive-frequency material reaction remains
   complex under a spatial reflection, so these are linear, unconjugated sums. */
static inline void mk_mom_layer_fold_(double complex *table,int lx,int ly,int m,int n,
        int oddx,int oddy,double complex h)
{
    int x=m%lx, y=n%ly;
    int ix[2]={x,x?lx-x:0}, iy[2]={y,y?ly-y:0};
    double complex jj=mk_net_value_(0.0,1.0);
    for (int j=0;j<2;++j)
        for (int i=0;i<2;++i) {
            double complex fx=oddx?(i?jj:-jj):1.0, fy=oddy?(j?jj:-jj):1.0;
            size_t k=(size_t)iy[j]*lx+ix[i];
#if defined(MK_MUTATE) && MK_MUTATE == 2493
            table[k]=0.25*fx*fy*h;
#else
            table[k]+=0.25*fx*fy*h;
#endif
        }
}

static inline double complex mk_mom_layer_images_(const double complex *t,int lx,int ly,
                                                   mk_mom_layer_edge e,mk_mom_layer_edge f)
{
    int ex=2*e.x+(e.axis!=0), ey=2*e.y+(e.axis!=1);
    int fx=2*f.x+(f.axis!=0), fy=2*f.y+(f.axis!=1);
    int x[2]={(ex-fx+lx)%lx,(ex+fx)%lx}, y[2]={(ey-fy+ly)%ly,(ey+fy)%ly};
    int sx[2]={e.axis==0 && f.axis!=0?-1:1,e.axis!=0 && f.axis!=0?-1:1};
    int sy[2]={e.axis==1 && f.axis!=1?-1:1,e.axis!=1 && f.axis!=1?-1:1};
    double complex z=0;
    for (int j=0;j<2;++j)
        for (int i=0;i<2;++i)
            z+=sx[i]*sy[j]*t[(size_t)y[j]*lx+x[i]];
#if defined(MK_MUTATE) && MK_MUTATE == 2494
    (void)z;
    return 0.25*t[(size_t)y[0]*lx+x[0]];
#else
    return 0.25*z;
#endif
}

/* Fill the nb-by-nb impedance matrix (ohms). mx,my are the largest retained
   harmonic indices, independent of mesh density. The caller may supply a mesh
   subset. Returns 1 on success, 0 for bad data, a modal pole or allocation
   failure. Only a successful call defines the output. */
static inline int mk_mom_layer_matrix(const mk_mom_layer *b,double hz,int mx,int my,
                                      const mk_mom_layer_edge *edge,int nb,double complex *a)
{
    if (!mk_mom_layer_shape_(b) || !edge || !a || nb<1 || !mk_zlin_shape_(nb,nb) ||
        mx<0 || my<0 || mx==INT_MAX || my==INT_MAX || (!mx && !my) ||
        !(hz>0.0) || !isfinite(hz)) return 0;
    int lx=4*b->nx, ly=4*b->ny, q=2*b->n-1, ng=0, success=0, planar=0;
    size_t mw=mk_mom_layer_mode_work(b->n);
    if (!mw || !mk_zlin_shape_(q,q) || (size_t)lx>SIZE_MAX/(size_t)ly) return 0;
    /* A via-only expansion with one zero harmonic limit never calls the modal solver. */
#if !defined(MK_MUTATE) || MK_MUTATE != 2699
    for (int p=0;p<b->n;++p)
        if (!(b->h[p]>0.0) || !isfinite(b->h[p]) || !mk_net_finite_(b->er[p]) ||
            b->er[p]==0.0 || cimag(b->er[p])>0.0) return 0;
#endif
    size_t points=(size_t)lx*ly, qq=(size_t)q*q;
    mk_fftm px={0},py={0};
    mk_mom_layer_group_ *g=malloc((size_t)nb*sizeof *g);
    int *which=malloc((size_t)nb*sizeof *which);
    double complex *tables=NULL,*fftbuf=NULL,*modes=NULL,*work=NULL;
    if (!g || !which) goto end;
    for (int i=0;i<nb;++i) {
        mk_mom_layer_edge e=edge[i];
        if (!mk_mom_layer_edge_ok_(b,e)) goto end;
        int slot=e.plane+(e.axis==2?b->n-1:0), j=0;
        while (j<ng && (g[j].axis!=e.axis || g[j].slot!=slot)) ++j;
        if (j==ng) g[ng++]=(mk_mom_layer_group_){e.axis,slot};
        which[i]=j;
        planar|=e.axis!=2;
    }
    size_t pairs=(size_t)ng*(ng+1)/2;
    if (points>SIZE_MAX/sizeof *tables/pairs || qq>SIZE_MAX/(2*sizeof *modes) ||
        mw>SIZE_MAX/sizeof *work || mk_fftm_plan(&px,lx) || mk_fftm_plan(&py,ly)) goto end;
    size_t len=(size_t)(lx>ly?lx:ly);
    size_t bx=mk_fftm_scratch_(&px),by=mk_fftm_scratch_(&py),blue=bx>by?bx:by;
    if (len>(SIZE_MAX/sizeof *fftbuf-blue)/2) goto end;
    tables=calloc(points*pairs,sizeof *tables);
    fftbuf=malloc((2*len+blue)*sizeof *fftbuf);
    modes=calloc(2*qq,sizeof *modes);
    work=malloc(mw*sizeof *work);
    if (!tables || !fftbuf || !modes || !work) goto end;
    double dx=b->a/b->nx, dy=b->b/b->ny;
    for (int n=0;n<=my;++n) {
        double ky=n*MK_FFT_PI/b->b, sy=mk_mom_layer_sinc_(n,b->ny);
        if (sy==0.0) continue;
        for (int m=0;m<=mx;++m) {
            double kx=m*MK_FFT_PI/b->a, sx=mk_mom_layer_sinc_(m,b->nx);
            if ((!m && !n) || sx==0.0) continue;
            double kt=hypot(kx,ky);
            double te[3]={ky/kt,-kx/kt,0.0}, tm[3]={kx/kt,ky/kt,1.0};
            double shape[3]={dx*sx*sx*sy,dy*sx*sy*sy,sx*sy};
#if defined(MK_MUTATE) && MK_MUTATE == 2509
            shape[2]=1.0;
#endif
            double norm=(m?2.0:1.0)*(n?2.0:1.0)/b->a/b->b;
            if (planar && !mk_mom_layer_mode(b->n,b->h,b->er,hz,kt,0,modes,work)) goto end;
            if (m && n && !mk_mom_layer_mode(b->n,b->h,b->er,hz,kt,1,modes+qq,work)) goto end;
            for (int j=0;j<ng;++j)
                for (int i=0;i<=j;++i) {
                    int u=g[i].axis,v=g[j].axis;
                    size_t idx=(size_t)g[i].slot*q+g[j].slot;
                    double complex z=te[u]*te[v]*modes[idx];
                    if (m && n) z+=tm[u]*tm[v]*modes[qq+idx];
#if defined(MK_MUTATE) && MK_MUTATE == 2495
                    if ((u==2)!=(v==2)) z=0.0;
#endif
                    z*=norm*shape[u]*shape[v];
                    mk_mom_layer_fold_(tables+mk_mom_layer_pair_(i,j)*points,lx,ly,m,n,
                                        (u==0)!=(v==0),(u==1)!=(v==1),z);
                }
        }
    }
    for (size_t k=0;k<pairs;++k) {
        double complex *t=tables+k*points;
        for (int y=0;y<ly;++y)
            mk_fftm_x_(&px,t+(size_t)y*lx,fftbuf+len,fftbuf+2*len,1);
        for (int x=0;x<lx;++x) {
            for (int y=0;y<ly;++y) fftbuf[y]=t[(size_t)y*lx+x];
            mk_fftm_x_(&py,fftbuf,fftbuf+len,fftbuf+2*len,1);
            for (int y=0;y<ly;++y) t[(size_t)y*lx+x]=fftbuf[y];
        }
    }
    for (int j=0;j<nb;++j)
        for (int i=0;i<=j;++i) {
            int u=which[i]<=which[j]?i:j, v=u==i?j:i;
            const double complex *t=tables+points*mk_mom_layer_pair_(which[u],which[v]);
            double complex z=mk_mom_layer_images_(t,lx,ly,edge[u],edge[v]);
#if !defined(MK_MUTATE) || MK_MUTATE != 2496
            if (mk_mom_layer_wall_(b,edge[i])) z*=0.5;
            if (mk_mom_layer_wall_(b,edge[j])) z*=0.5;
#endif
            z+=mk_mom_layer_mass_(b,edge[i],edge[j]);
            if (!mk_net_finite_(z)) goto end;
            a[i*nb+j]=z;
#if defined(MK_MUTATE) && MK_MUTATE == 2497
            a[j*nb+i]=(i==j?1.0:0.94)*z;
#else
            a[j*nb+i]=z;
#endif
        }
    success=1;
end:
    free(work); free(modes); free(fftbuf); free(tables); free(which); free(g);
    mk_fftm_free(&px); mk_fftm_free(&py);
    return success;
}

/* Excite each wall terminal with 1 V, other terminals at 0 V. port[edge]
   is 0 (undriven) or a 1-based terminal number. Multiple half-rooftops on
   one terminal are equipotential. j[edge*np+drive] is the signed +axis
   current (A). z and s are np-by-np, power waves for reference ref[np].
   Returns 1 on success. All outputs are disjoint and defined on success. */
static inline int mk_mom_layer_ports(const mk_mom_layer *b,const mk_mom_layer_edge *edges,int nb,
        const double complex *a,const int *port,int np,const double complex *ref,
        double complex *z,double complex *s,double complex *j)
{
    if (!mk_mom_layer_shape_(b) || !edges || !a || !port || !ref || !z || !s || !j ||
        nb<1 || np<1 || np>nb || !mk_net_size_(np) || !mk_zlin_shape_(nb,nb)) return 0;
    double complex *lu=malloc((size_t)nb*nb*sizeof *lu),*y=calloc((size_t)np*np,sizeof *y);
    int *piv=malloc((size_t)nb*sizeof *piv),success=0;
    if (!lu || !y || !piv) goto end;
    memset(j,0,(size_t)nb*np*sizeof *j);
    for (int i=0;i<nb;++i) {
        if (!mk_mom_layer_edge_ok_(b,edges[i]) || port[i]<0 || port[i]>np) goto end;
        if (!port[i]) continue;
        int sign=mk_mom_layer_wall_(b,edges[i]);
        if (!sign) goto end;
        j[i*np+port[i]-1]=sign;
    }
    memcpy(lu,a,(size_t)nb*nb*sizeof *lu);
    if (mk_zlu(lu,nb,piv) || mk_zlu_solve(lu,nb,piv,j,np)) goto end;
    for (int i=0;i<nb;++i) if (port[i]) {
        int sign=mk_mom_layer_wall_(b,edges[i]);
#if defined(MK_MUTATE) && MK_MUTATE == 2498
        sign=1;
#endif
        for (int k=0;k<np;++k) y[(port[i]-1)*np+k]+=sign*j[i*np+k];
    }
    mk_net_basis ay={MK_NET_Y,MK_NET_POWER,NULL},az={MK_NET_Z,MK_NET_POWER,NULL};
    mk_net_basis as={MK_NET_S,MK_NET_POWER,ref};
    success=!mk_net_convert(np,ay,y,az,z) && !mk_net_convert(np,ay,y,as,s);
end:
    free(piv); free(y); free(lu);
    return success;
}

/* Cell-average currents for one drive. coeff[i*stride] in A. Output blocks
   are (Jx,Jy) per interface [A/m], followed by Jz in every slab [A/m^2].
   Each block has nx*ny cells, x fastest. Disjoint input and output. */
static inline int mk_mom_layer_currents(const mk_mom_layer *b,const mk_mom_layer_edge *e,int nb,
        const double complex *coeff,int stride,double complex *cells)
{
    if (!mk_mom_layer_shape_(b) || !e || !coeff || !cells || nb<1 || stride<1 ||
        !mk_zlin_shape_(nb,stride)) return 0;
    memset(cells,0,(size_t)b->nx*b->ny*(3*b->n-2)*sizeof *cells);
    double dx=b->a/b->nx, dy=b->b/b->ny;
    for (int i=0;i<nb;++i) {
        mk_mom_layer_edge f=e[i];
        if (!mk_mom_layer_edge_ok_(b,f) || !mk_net_finite_(coeff[i*stride])) return 0;
        int ax=f.axis,p=ax==2?2*(b->n-1)+f.plane:2*f.plane+ax;
        double area=ax==0?2*dy:(ax==1?2*dx:dx*dy);
        double complex val=coeff[i*stride]/area;
#if defined(MK_MUTATE) && MK_MUTATE == 2499
        val*=0.5;
#endif
        if (f.x<b->nx && f.y<b->ny) cells[mk_mom_layer_cell_(b,p,f.x,f.y)]+=val;
        if (ax!=2 && (ax==0?f.x:f.y)>0)
            cells[mk_mom_layer_cell_(b,p,f.x-(ax==0),f.y-(ax==1))]+=val;
    }
    return 1;
}

#endif
