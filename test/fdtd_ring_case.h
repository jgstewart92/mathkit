/* A made concentric cable. Its circular section has Z=eta log(b/a)/(2 pi)
   and one uniform dielectric. No measured or fitted dimensions. */
#ifndef FDTD_RING_CASE_H
#define FDTD_RING_CASE_H
#include "../include/mk_fdtd_ring.h"
#include "../include/mk_fdtd_metal.h"

enum { RING_N=26,RING_L=16 };
#define RING_H 0.0003
#define RING_DZ 0.002
#define RING_A (3.5*RING_H)
#define RING_B (10.5*RING_H)
#define RING_ER 2.25
#define RING_F 1.25e9

typedef struct {
    mk_fdtd_auto plan;
    mk_fdtd state;
    mk_fdtd_ring ends[2];
    double widths[3][RING_N],axes[3][RING_N+1];
    double *eps;
    int *labels;
    unsigned char *mask;
} ring_line;

static inline void ring_clear(ring_line *l)
{
    mk_fdtd_ring_free(l->ends); mk_fdtd_ring_free(l->ends+1); mk_fdtd_free(&l->state);
    free(l->eps); free(l->labels); free(l->mask);
}

static inline int ring_drawing(mk_xsec *section)
{
    enum { sides=24 };
    double xy[3*(sides+1)*2]; int ends[3]={sides+1,sides+1,2*(sides+1)};
    const double radius[3]={RING_A,RING_B,1.15*RING_B};
    for (int r=0;r<3;++r) for (int i=0;i<=sides;++i) {
        double theta=(2.0*MK_TLINE_PI_/sides)*(i%sides);
        size_t k=(size_t)(r*(sides+1)+i)*2;
        xy[k]=radius[r]*cos(theta); xy[k+1]=radius[r]*sin(theta);
    }
    mk_xsec_body body[2]={{.xy=xy,.end=ends,.loops=1,.net=0},
        {.xy=xy+2*(sides+1),.end=ends+1,.loops=2,.net=1}};
    mk_xsec_opts opt=mk_xsec_defaults(); opt.eps_bg=RING_ER; opt.tol=.012; opt.max_nodes=14000;
    int rc=mk_xsec_solve(section,2,body,&opt,NULL);
    return rc==MK_XSEC_OK || rc==MK_XSEC_WIDE;
}

static inline int ring_label(int i,int j)
{
    double r=hypot((i+.5-RING_N/2)*RING_H,(j+.5-RING_N/2)*RING_H);
    return r<RING_A?1:r>=RING_B?2:0;
}

static inline int ring_open(ring_line *l,const mk_xsec *xs,int a,double sigma)
{
    mk_fdtd_auto *p=&l->plan; mk_fdtd_config *cfg=&p->cfg;
    int b=(a+1)%3,c=(a+2)%3;
    size_t cells=1,sites=1;
    for (int d=0;d<3;++d) {
        cfg->n[d]=d==a?RING_L:RING_N;
        cells*=cfg->n[d]; sites*=cfg->n[d]+(size_t)1;
        cfg->spacing[d]=l->widths[d]; p->axis[d]=l->axes[d];
        for (int i=0;i<cfg->n[d];++i) {
            l->widths[d][i]=d==a?RING_DZ:RING_H;
            l->axes[d][i+1]=l->axes[d][i]+l->widths[d][i];
        }
    }
    cfg->courant=.88; cfg->face[2*a]=cfg->face[2*a+1]=MK_FDTD_PMC;
    l->labels=calloc(cells,sizeof *l->labels); l->eps=malloc(cells*sizeof *l->eps);
    p->pec=l->mask=calloc(sites,1); cfg->eps_r=l->eps;
    if (!l->labels || !l->eps || !l->mask) return 0;
    for (int i=0;i<=RING_N;++i) for (int j=0;j<=RING_N;++j) for (int k=0;k<=RING_L;++k) {
        int q[3]; q[a]=k; q[b]=i; q[c]=j;
        size_t u=((size_t)q[0]*(cfg->n[1]+1)+q[1])*(cfg->n[2]+1)+q[2];
        if (i<RING_N && j<RING_N && k<RING_L) {
            size_t cell=((size_t)q[0]*cfg->n[1]+q[1])*cfg->n[2]+q[2];
            l->labels[cell]=ring_label(i,j); l->eps[cell]=RING_ER;
        }
        for (int t=0;t<3;++t) {
            int d=(a+t)%3,held=0;
            if (q[d]==cfg->n[d]) continue;
            for (int h=0;h<=(d!=b);++h) for (int m=0;m<=(d!=c);++m)
                if (i>=h && j>=m && i-h<RING_N && j-m<RING_N) held|=ring_label(i-h,j-m)!=0;
            if (held) l->mask[u]|=(unsigned char)(1u<<d);
        }
    }
    if (sigma>0.0) {
        mk_fdtd_metal_medium metal[3]={{0.0,1.0},{sigma,1.0},{(double)INFINITY,1.0}};
        if (!mk_fdtd_metal_init(&l->state,cfg,l->labels,metal,3,NULL,RING_F/4.0,4.0*RING_F,16)) return 0;
    } else if (!mk_fdtd_auto_init(&l->state,p)) return 0;
    double signal[2]={l->axes[b][RING_N/2],l->axes[c][RING_N/2]};
    double ground[2]={l->axes[b][RING_N-1],signal[1]};
    for (int n=0;n<2;++n) if (!mk_fdtd_auto_ring(l->ends+n,&l->state,p,a,l->axes[a][n*RING_L],signal,ground,xs,0)) return 0;
    return 1;
}

typedef struct { double complex s11,s21,shifted,z,v[2],i[2]; double circuit; } ring_measure;

static inline int ring_measure_line(ring_line *l,int reverse,double zref,ring_measure *out)
{
    mk_fdtd *s=&l->state; mk_fdtd_ring *r=l->ends;
    mk_fdtd_ring_terminal t[2]={{.port=r,.resistance=zref},{.port=r+1,.resistance=zref}};
    const double tau=85e-12,t0=6*tau,w=2.0*MK_TLINE_PI_*RING_F;
    const double length=l->axes[r->axis][RING_L],delay=sqrt(RING_ER)/MK_FDTD_C0;
    double complex v[2]={0},i[2]={0},vp[2]={0},ip[2]={0};
    int steps=(int)ceil((2*t0+4*length*delay)/s->dt);
    double residual=0.0; int planes[2]={RING_L/4,3*RING_L/4};
    for (int k=0;k<steps;++k) {
        double time=((double)k+.5)*s->dt,x=(time-t0)/tau;
        t[reverse].source=fabs(x)<6.0?exp(-x*x):0.0;
        if (!mk_fdtd_ring_step(s,t,2)) return 0;
        double phase=mk_fdtd_angle_(RING_F,time);
        double complex h=cos(phase)-I*sin(phase);
        for (int j=0;j<2;++j) {
            v[j]+=h*t[j].voltage; i[j]+=h*t[j].current;
            residual=fmax(residual,fabs(t[j].voltage+zref*t[j].current-t[j].source));
            int q=planes[j];
            vp[j]+=h*(.5*mk_fdtd_ring_voltage(r,q)+.5*mk_fdtd_ring_voltage(r,q+1));
            ip[j]+=h*mk_fdtd_ring_current(r,q);
        }
    }
    mk_fdtd_ring_wave drive={.v=v[reverse],.i=i[reverse],.ohms=zref,.gamma=I*w*delay};
    mk_fdtd_ring_wave load={.v=v[1-reverse],.i=i[1-reverse],.ohms=zref,.gamma=drive.gamma};
    ring_measure result={.circuit=residual};
    if (!mk_fdtd_ring_s(drive,drive,&result.s11) || !mk_fdtd_ring_s(drive,load,&result.s21)) return 0;
    drive.length=.25*length; load.length=.75*length;
    if (!mk_fdtd_ring_s(drive,load,&result.shifted)) return 0;
    for (int j=0;j<2;++j) {
        result.v[j]=vp[j]*cexp(-I*w*s->dt*.5)/cos(.5*w*delay*RING_DZ);
        result.i[j]=ip[j];
    }
    result.z=result.v[0]/ip[0]; *out=result; return 1;
}
#endif
