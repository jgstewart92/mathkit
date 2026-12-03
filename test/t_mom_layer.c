#include "../include/mk_mom_layer.h"
#include "../include/mk_mom_layer_material.h"
#include "mom_layer_lines.h"
#include "../include/mk_tline.h"
#include <stdio.h>

static int failures;
static void bound(const char *name,double value,double limit)
{
    int ok=isfinite(value) && value<=limit;
    printf("%s  %s: %.12g (bound %.12g)\n",ok?"PASS":"FAIL",name,value,limit);
    failures+=!ok;
}

static double sinc_ref(double x) { return x==0.0?1.0:sin(x)/x; }

static double projection(mk_mom_layer_edge e,const mk_mom_layer *b,int m,int n,int tm)
{
    double kx=MK_FFT_PI*m/b->a,ky=MK_FFT_PI*n/b->b,kt=hypot(kx,ky);
    double dx=b->a/b->nx,dy=b->b/b->ny;
    double u=sinc_ref(kx*dx/2),v=sinc_ref(ky*dy/2),f;
    double x=(e.x+(e.axis==0?0.0:0.5))*dx,y=(e.y+(e.axis==1?0.0:0.5))*dy;
    if (e.axis==0) {
        f=dx*u*u*v*cos(kx*x)*sin(ky*y)*(tm?kx:ky)/kt;
        if (e.x==0 || e.x==b->nx) f*=0.5;
    } else if (e.axis==1) {
        f=dy*u*v*v*sin(kx*x)*cos(ky*y)*(tm?ky:-kx)/kt;
        if (e.y==0 || e.y==b->ny) f*=0.5;
    } else f=tm?u*v*sin(kx*x)*sin(ky*y):0.0;
    return f*sqrt((m?2.0:1.0)*(n?2.0:1.0)/(b->a*b->b));
}

/* Direct physical Galerkin sum. The two transverse parities, truncations
   above lattice Nyquist, unequal materials and walls all enter this fixture. */
static void direct(void)
{
    enum { N=8, Q=5 };
    double h[3]={0.0007,0.0011,0.0009};
    double complex er[3]={2.3-0.03*(double complex)I,4.5,1.2};
    mk_mom_layer b={3,5,3,0.008,0.011,h,er,NULL,NULL,NULL};
    mk_mom_layer_edge e[N]={{0,0,1,2},{1,1,1,2},{2,0,1,3},{2,1,0,1},
                             {0,1,0,2},{1,0,1,5},{0,0,2,2},{2,2,2,3}};
    double complex a[N*N],ref[N*N]={0},g[Q*Q],work[128];
    int ok=mk_mom_layer_matrix(&b,1.3e9,18,31,e,N,a);
    for (int n=0;n<=31 && ok;++n)
        for (int m=0;m<=18 && ok;++m) {
            if (!m && !n) continue;
            double kt=MK_FFT_PI*hypot(m/b.a,n/b.b);
            for (int tm=0;tm<=1;++tm) {
                if (tm && (!m || !n)) continue;
                if (!mk_mom_layer_mode(3,h,er,1.3e9,kt,tm,g,work)) { ok=0; break; }
                for (int i=0;i<N;++i)
                    for (int j=0;j<N;++j) {
                        int u=e[i].plane+(e[i].axis==2?2:0), v=e[j].plane+(e[j].axis==2?2:0);
                        ref[i*N+j]+=projection(e[i],&b,m,n,tm)*g[u*Q+v]*projection(e[j],&b,m,n,tm);
                    }
            }
        }
    double error=0,cross=0;
    if (ok) for (int i=0;i<N;++i)
        for (int j=0;j<N;++j) {
            double d=cabs(a[i*N+j]-ref[i*N+j])/(1.0+cabs(ref[i*N+j]));
            if (!isfinite(d)) ok=0;
            error=fmax(error,d);
            if ((e[i].axis==2)!=(e[j].axis==2)) cross=fmax(cross,d);
        }
    bound("FFT matrix versus direct modal sum",ok?error:HUGE_VAL,2e-10);
    bound("sheet to via reactions versus direct projections",ok?cross:HUGE_VAL,2e-10);
    double complex surface[30]={0};
    b.sheet=surface;
    double complex z1=1.25+0.8*(double complex)I,z2=2.5+0.1*(double complex)I;
    surface[6]=z2; surface[7]=z1;
    double complex am[N*N];
    ok=ok && mk_mom_layer_matrix(&b,1.3e9,18,31,e,N,am);
    double ratio=(b.a/b.nx)/(b.b/b.ny);
    double diag=ok?cabs(am[0]-a[0]-(z1+z2)*ratio/3.0):HUGE_VAL;
    double other=ok?cabs(am[6]-a[6]-z1*ratio/6.0):HUGE_VAL;
    bound("sheet-impedance diagonal and overlapping roofs",fmax(diag,other),2e-12);
}

static void mesh(void)
{
    const double h[2]={0.001,0.001};
    const double complex er[2]={1,1};
    unsigned char mask[6]={1,1,0,0,0,0},via[12]={0};
    via[7]=1;
    mk_mom_layer b={3,2,2,0.006,0.002,h,er,mask,via,NULL};
    mk_mom_layer_edge e[16];
    int n=mk_mom_layer_mesh(&b,e,16);
    bound("connected roofs and via count",fabs(n-5.0),0);
    double complex coeff[16]={2,4,1,3,5},cells[24];
    int ok=n==5 && mk_mom_layer_currents(&b,e,n,coeff,1,cells);
    double error=ok?fmax(cabs(cells[0]-3000),cabs(cells[1]-2000)):HUGE_VAL;
    if (ok) error=fmax(error,fmax(cabs(cells[6]-250),cabs(cells[7]-750)));
    if (ok) error=fmax(error,cabs((cells[19]-2.5e6)/1e3));
    bound("cell-average sheet and via current densities",error,1e-9);
    mk_mom_layer_edge bad={2,2,1,0};
    double complex a[1];
    bound("invalid layer and undersized mesh rejected",
        (double)(mk_mom_layer_matrix(&b,1e9,4,4,&bad,1,a)!=0 ||
        mk_mom_layer_mesh(&b,e,1)!=-1),0);
}

static void media(void)
{
    double hz=3e9,w=2*MK_FFT_PI*hz;
    const double weights[2]={0.3,0.75};
    mk_fdtd_pole p[]={{.kind=MK_FDTD_DEBYE,.delta_eps=2.0,.tau=1.0/w,.fraction=weights},
        {.kind=MK_FDTD_LORENTZ,.omega=2*w,.gamma=w,.delta_eps=3.0},
        {.kind=MK_FDTD_DRUDE,.omega=w,.gamma=0.5*w}};
    double complex expect=mk_net_value_(2.7,-0.07);
    expect+=mk_net_value_(0.75,-0.75)+mk_net_value_(3.6,-1.2)+mk_net_value_(-0.8,-0.4);
    double complex e=mk_mom_layer_epsilon(hz,2.7,0.07*w*MK_FDTD_EPS0,p,3,1);
    bound("three polarization laws and DC conduction",cabs(e-expect),2e-13);
    double complex expected[3]={mk_net_value_(0.75,-0.75),mk_net_value_(3.6,-1.2),mk_net_value_(-0.8,-0.4)};
    const char *names[3]={"fractional Debye susceptibility","Lorentz susceptibility","Drude susceptibility"};
    for (int i=0;i<3;++i)
        bound(names[i],cabs(mk_mom_layer_epsilon(hz,1.0,0.0,p+i,1,1)-1.0-expected[i]),2e-13);
    double complex dc=mk_mom_layer_epsilon(hz,2.7,0.07*w*MK_FDTD_EPS0,NULL,0,0);
    bound("conductive constant dielectric",cabs(dc-mk_net_value_(2.7,-0.07)),2e-14);
    double complex s=mk_mom_layer_good_conductor(hz,5.8e7,1.3);
    double complex exact=mk_net_value_(0.0,w*MK_FDTD_MU0*1.3/5.8e7);
    bound("conducting surface diffusion impedance squared",cabs(s*s/exact-1.0),2e-14);
    double complex singular=mk_mom_layer_epsilon(hz,1,0,
            &(mk_fdtd_pole){.kind=MK_FDTD_LORENTZ,.omega=w,.gamma=0,.delta_eps=1},1,0);
    bound("undamped material pole returns nonfinite",(double)isfinite(creal(singular)),0);
    double complex removable=mk_mom_layer_epsilon(hz,2.7,0.0,
            &(mk_fdtd_pole){.kind=MK_FDTD_LORENTZ,.omega=w,.gamma=0,.delta_eps=0},1,0);
    bound("zero oscillator strength at its natural frequency",cabs(removable-2.7),0.0);
}

static void network(void)
{
    double complex z[4],s[4];
    int ok=field_line(1,1,2,5,3,2e9,1,z,s);
    double recip=ok?cabs(z[1]-z[2])/fmax(1.0,fmax(cabs(z[1]),cabs(z[2]))):HUGE_VAL;
    bound("wall-port Z reciprocity with grounded via",recip,1e-10);
    double err=0;
    if (ok) for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        double complex gram=conj(s[i])*s[j]+conj(s[2+i])*s[2+j];
        err=fmax(err,cabs(gram-(i==j)));
    }
    bound("lossless wall-port S Hermitian product",ok?err:HUGE_VAL,1e-10);
    double zc,eps,res;
    double complex ys;
    ok=fitted_line(0,8,16,4,2e9,&zc,&eps,&res,&ys);
    double ref=mk_tline_stripline_sheet(0.001,0.0016,4);
    bound("calibrated finite stripline impedance relative error",ok?fabs(zc/ref-1):HUGE_VAL,0.025);
    bound("calibrated finite stripline dielectric constant relative error",ok?fabs(eps/4.0-1):HUGE_VAL,0.015);
    double zline[3]={0},eline[3]={0};
    ok=1;
    for (int i=0;i<3;++i) {
        int w=2<<i;
        if (!fitted_line(1,w,2*w,4,2e9,&zline[i],&eline[i],&res,&ys)) ok=0;
    }
    double dz=zline[1]-zline[0],de=eline[1]-eline[0];
    double rz=dz!=0.0?(zline[2]-zline[1])/dz:0.0;
    double re=de!=0.0?(eline[2]-eline[1])/de:0.0;
    bound("finite microstrip impedance refinement ratio",ok && rz>0.0?rz:HUGE_VAL,0.99);
    bound("finite microstrip dielectric refinement ratio",ok && re>0.0?re:HUGE_VAL,0.99);
}

/* Differential pair of fixed-width, uniform-current via columns between PEC
   plates. For a single homogeneous slab the longitudinally constant TM
   reaction is i*omega*mu*h/(kt^2-k^2). The modal increments are positive
   for this below-cutoff differential drive. */
static double via_pair(int modes)
{
    double h=0.1,w=0.0004,f=5e6;
    double complex er=1,z[4];
    mk_mom_layer b={32,32,1,32*w,32*w,&h,&er,NULL,NULL,NULL};
    mk_mom_layer_edge e[2]={{2,0,13,15},{2,0,17,15}};
    if (!mk_mom_layer_matrix(&b,f,modes,modes,e,2,z)) return (double)NAN;
    return cimag(z[0]-z[1]-z[2]+z[3])/(2*MK_FFT_PI*f);
}

static void via(void)
{
    double a=via_pair(16),b=via_pair(32),c=via_pair(64),d=via_pair(128);
    double delta=d-c;
    int ok=isfinite(d) && d>c && c>b && b>a && c-b<b-a;
    bound("via-pair inductance refinement ratio",ok?delta/(c-b):HUGE_VAL,0.5);
}

static void via_material(void)
{
    double h[2]={0.001,0.002};
    double complex er[2]={1.0,2.0},z;
    const unsigned char occupied[2]={1,0};
    mk_mom_layer b={1,1,1,0.01,0.01,h,er,NULL,occupied,NULL};
    const mk_mom_layer_edge e={MK_MOM_LAYER_Z,0,0,0};
    int errors=0;
    for (int mx=0;mx<=1;++mx) {
        int my=1-mx;
        b.n=1;
        h[0]=0.001;
        errors+=!mk_mom_layer_matrix(&b,1e9,mx,my,&e,1,&z) || z!=0.0;
        h[0]=(double)NAN;
        errors+=mk_mom_layer_matrix(&b,1e9,mx,my,&e,1,&z)!=0;
        h[0]=0.001;
        b.n=2;
        const double thickness[]={-0.001,0.0,HUGE_VAL};
        for (size_t i=0;i<sizeof thickness/sizeof *thickness;++i) {
            h[1]=thickness[i];
            errors+=mk_mom_layer_matrix(&b,1e9,mx,my,&e,1,&z)!=0;
        }
        h[1]=0.002;
        const double complex material[]={0.0,HUGE_VAL,(double)NAN,1.0+0.1*(double complex)I};
        for (size_t i=0;i<sizeof material/sizeof *material;++i) {
            er[1]=material[i];
            errors+=mk_mom_layer_matrix(&b,1e9,mx,my,&e,1,&z)!=0;
        }
        er[1]=2.0;
    }
    bound("via-only matrix validates every slab at a zero harmonic limit",(double)errors,0);
}

int main(void)
{
    direct(); mesh(); media(); network(); via();
    via_material();
    return failures;
}
