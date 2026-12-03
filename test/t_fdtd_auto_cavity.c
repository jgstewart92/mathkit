#include "t.h"
#include "../include/mk_fdtd_auto.h"

/* Ez in a rectangular PEC cavity, constant through z, one transverse
   half-wave in y. Keep the seconds, material interfaces, and frequencies
   fixed when changing the mesh. */
static const double lx=0.04,ly=0.05,lz=0.004,split=0.016;
typedef struct { const mk_fdtd_auto *p; const mk_fdtd *s; int axis; double ky2; double *v; } mode_data;
typedef double (*residual)(double,void *);

static double root(residual f,void *ctx,double lo,double hi,int order)
{
    double prev=f(lo,ctx), left=lo;
    for (int i=1;i<=200;++i) {
        double right=lo+(hi-lo)*(i/200.0),r=f(right,ctx);
        if ((r<0.0)!=(prev<0.0) && --order==0) {
            for (int it=0;it<60;++it) {
                double mid=0.5*(left+right);
                if ((f(mid,ctx)<0.0)==(prev<0.0)) left=mid; else right=mid;
            }
            return 0.5*(left+right);
        }
        left=right; prev=r;
    }
    return nan("");
}

static double exact(double freq,void *unused)
{
    (void)unused;
    double k=2.0*T_PI*freq/MK_FDTD_C0, transverse=T_PI/ly;
    double value=0.0,slope=1.0;
    for (int j=0;j<2;++j) {
        double gamma2=(j?1.0:4.0)*k*k-transverse*transverse;
        double gamma=sqrt(fabs(gamma2)),d=j?lx-split:split;
        double c=gamma2<0.0?cosh(gamma*d):cos(gamma*d);
        double b=gamma==0.0?d:(gamma2<0.0?sinh(gamma*d):sin(gamma*d))/gamma;
        double next=c*value+b*slope; slope=c*slope-gamma2*b*value; value=next;
    }
    return value;
}

/* Ampere on the dual section and Faraday across the primal cell. This
   obtains a starting mode; its oscillation is measured from the stepped E. */
static double shoot(double eig,void *arg)
{
    mode_data *m=arg;
    int n=m->s->n[m->axis]; double v=0.0,slope=1.0;
    const double *width=m->p->cfg.spacing[m->axis];
    if (m->v) m->v[0]=0.0;
    for (int i=0;i<n;++i) {
        if (i) {
            double eps=1.0;
            if (m->axis==0) {
                size_t u=mk_fdtd_index(m->s,i,1,0);
                eps=(m->s->dt/m->s->drive_[2][u])/MK_FDTD_EPS0;
            }
            slope+=0.5*(width[i-1]+width[i])*(m->ky2-eig*eps)*v;
        }
        v+=width[i]*slope;
        if (m->v) m->v[i+1]=v;
    }
    return v;
}

static double stepped(const mk_fdtd_auto *p,int mode,int long_trace)
{
    mk_fdtd state={0}; if (!mk_fdtd_auto_init(&state,p)) return nan("");
    int nx=state.n[0],ny=state.n[1];
    double *x=malloc(((size_t)nx+1)*sizeof(double)),*y=malloc(((size_t)ny+1)*sizeof(double));
    double f=nan("");
    if (!x || !y) goto finish;
    mode_data my={p,&state,1,0.0,NULL};
    double ky2=root(shoot,&my,0,4.5*(T_PI/ly)*(T_PI/ly),1);
    my.v=y; shoot(ky2,&my); y[ny]=0;
    mode_data mx={p,&state,0,ky2,NULL};
    double eig=root(shoot,&mx,0,25*(T_PI/lx)*(T_PI/lx),mode);
    mx.v=x; shoot(eig,&mx); x[nx]=0;
    int ix=1,iy=1;
    for (int i=1;i<nx;++i) if (fabs(x[i])>fabs(x[ix])) ix=i;
    for (int j=1;j<ny;++j) if (fabs(y[j])>fabs(y[iy])) iy=j;
    for (int i=1;i<nx;++i) for (int j=1;j<ny;++j) for (int k=0;k<state.n[2];++k)
        state.field[2][mk_fdtd_index(&state,i,j,k)]=x[i]*y[j];
    double initial=mk_fdtd_point(&state,2,ix,iy,0);
    if (!mk_fdtd_step(&state,NULL,0)) goto finish;
    double sample=mk_fdtd_point(&state,2,ix,iy,0)/initial;
    f=asin(0.5*sqrt(1.0-sample))/(T_PI*state.dt);
    if (long_trace) {
        int nstep=(int)ceil(5.0/(f*state.dt)); double first=-1.0,last=0.0; int crossings=0;
        for (int i=2;i<=nstep;++i) {
            double prev=sample;
            if (!mk_fdtd_step(&state,NULL,0)) { f=nan(""); goto finish; }
            sample=mk_fdtd_point(&state,2,ix,iy,0)/initial;
            if (prev<0.0 && sample>=0.0) {
                last=((double)i-1.0-prev/(sample-prev))*state.dt;
                if (crossings==0) first=last;
                ++crossings;
            }
        }
        double measured=(crossings-1)/(last-first);
        CHECK(crossings>=4 && fabs(measured/f-1)<0.0001,
              "time trace mode %d: %.9g Hz, one-step %.9g Hz, relative difference %.4g < 0.0001",
              mode,measured,f,fabs(measured/f-1));
    }
finish:
    free(x); free(y); mk_fdtd_free(&state); return f;
}

static const char *scene(mk_fdtd_auto *p,double ref,int bad,double growth)
{
    mk_fdtd_auto_material mat[2]={{.eps_r=1,.mu_r=1},{.eps_r=bad?2:4,.mu_r=1}};
    mk_fdtd_auto_shape slab={.kind=MK_FDTD_AUTO_BOX,.material=1,.lo={0,0,0},.hi={split,ly,lz}};
    mk_fdtd_auto_scene s={.bounded=1,.hi={lx,ly,lz},.materials=mat,.nmaterials=2,.shapes=&slab,.nshapes=1,
                          .fmin=0.35*MK_FDTD_C0/lx,.fmax=1.04*MK_FDTD_C0/lx,.phase_error=0.035};
    return growth==1.5?mk_fdtd_auto_build(p,&s,ref):mk_fdtd_auto_build_growth_(p,&s,ref,growth);
}

/* Independently laid out isotropic uniform cells. Multiples of five in x
   put the dielectric boundary at exactly 2L/5. */
static int hand(mk_fdtd_auto *p,int nx)
{
    int n[3]={nx,(int)ceil(ly*nx/lx-1e-12),(int)ceil(lz*nx/lx-1e-12)};
    double len[3]={lx,ly,lz};
    p->cells=1; p->cfg.courant=0.99;
    for (int a=0;a<3;++a) {
        p->cells*=(size_t)n[a]; p->cfg.n[a]=n[a];
        p->axis[a]=malloc(((size_t)n[a]+1)*sizeof(double));
        p->width_[a]=malloc((size_t)n[a]*sizeof(double));
        if (!p->axis[a] || !p->width_[a]) return 0;
        for (int j=0;j<=n[a];++j) p->axis[a][j]=len[a]*(double)j/n[a];
        for (int j=0;j<n[a];++j) p->width_[a][j]=p->axis[a][j+1]-p->axis[a][j];
        p->cfg.spacing[a]=p->width_[a];
    }
    p->properties_=malloc(p->cells*sizeof(double)); if (!p->properties_) return 0;
    p->cfg.eps_r=p->properties_;
    for (size_t j=0;j<p->cells;++j) p->properties_[j]=j/(n[1]*(size_t)n[2])<(size_t)(2*nx/5)?4.0:1.0;
    return 1;
}

int main(int argc,char **argv)
{
    if (argc==2 && strcmp(argv[1],"axes")==0) {
        mk_fdtd_auto p={0}; const char *err=scene(&p,2.0,0,1.5);
        int ok=!err && mk_fdtd_auto_write_axes(&p,stdout); mk_fdtd_auto_free(&p); return !ok;
    }
    int bad=argc==2 && strcmp(argv[1],"wrong-material")==0;
    int oversample=argc==2 && strcmp(argv[1],"overmesh")==0;
    const double truth[2]={root(exact,NULL,0,1.7*MK_FDTD_C0/lx,1),root(exact,NULL,0,1.7*MK_FDTD_C0/lx,2)};
    double logh[5],loge[5],first_error=0,last_error=0,first_frequency=0,last_frequency=0;
    const double ref[]={1.0,1.4142135623730951,2.0,2.82842712474619,4.0};
    size_t auto_cells=SIZE_MAX,hand_cells=SIZE_MAX;
    const double tolerance=0.005;
    for (int j=0;j<5;++j) {
        mk_fdtd_auto p={0}; const char *err=scene(&p,ref[j],bad,1.5);
        if (err) { CHECK(0,"cavity mesh: %s, expected success",err); return wrong; }
        double error=0.0;
        for (int m=0;m<2;++m) {
            double f=stepped(&p,m+1,j==0);
            double e=fabs(f/truth[m]-1.0);
            CHECK(isfinite(f),"cavity pass %d mode %d: %.10g Hz, exact %.10g Hz, relative error %.8g",j+1,m+1,f,truth[m],e);
            if (!isfinite(e)) e=HUGE_VAL;
            error=fmax(error,e);
            if (m==1 && j==0) first_frequency=f;
            if (m==1 && j==4) last_frequency=f;
        }
        double h=0,ratio=1.0;
        for (int a=0;a<2;++a) for (int k=0;k<p.cfg.n[a];++k) {
            double d=p.cfg.spacing[a][k]; h=fmax(h,d);
            if (k) { double last=p.cfg.spacing[a][k-1]; ratio=fmax(ratio,fmax(d,last)/fmin(d,last)); }
        }
        printf("GRID auto %d cells %zu largest_m %.9g max_ratio %.9g worst_error %.9g\n",j+1,p.cells,h,ratio,error);
        if (error<=tolerance && (!oversample || j==4) && p.cells<auto_cells) auto_cells=p.cells;
        if (j==0) first_error=error;
        last_error=error; logh[j]=log(h); loge[j]=log(error);
        mk_fdtd_auto_free(&p);
    }
    for (int t=0;t<2;++t) {
        mk_fdtd_auto p={0}; double growth=t?1.8:1.25; const char *err=scene(&p,1.0,bad,growth);
        if (err) { CHECK(0,"growth %.2f: %s",growth,err); return wrong; }
        double f=stepped(&p,2,0);
        CHECK(fabs(f/last_frequency-1.0)<0.03,"ratio cap %.2f: mode 2 %.10g Hz, change vs refined %.7g (< 0.03), %zu cells",
              growth,f,f/last_frequency-1.0,p.cells);
        mk_fdtd_auto_free(&p);
    }
    for (int nx=5;nx<=60;nx+=5) {
        mk_fdtd_auto p={0}; if (!hand(&p,nx)) { mk_fdtd_auto_free(&p); return 1; }
        double error=0;
        for (int m=0;m<2;++m) {
            double f=stepped(&p,m+1,0),e=fabs(f/truth[m]-1.0);
            error=fmax(error,isfinite(e)?e:HUGE_VAL);
        }
        printf("GRID hand %d cells %zu worst_error %.9g\n",nx,p.cells,error);
        if (error<=tolerance) hand_cells=p.cells;
        mk_fdtd_auto_free(&p); if (hand_cells!=SIZE_MAX) break;
    }
    double mx=0,my=0,cov=0,var=0;
    for (int j=0;j<5;++j) { mx+=logh[j]/5; my+=loge[j]/5; }
    for (int j=0;j<5;++j) { cov+=(logh[j]-mx)*(loge[j]-my); var+=(logh[j]-mx)*(logh[j]-mx); }
    double order=cov/var;
    CHECK(last_error<0.001 && first_error>last_error*6,"two loaded resonances: worst relative error %.6g -> %.6g, finest < 0.001",first_error,last_error);
    CHECK(order>1.65 && order<2.4,"loaded cavity refinement order %.6f, second-order interval (1.65,2.4)",order);
    CHECK(fabs(last_frequency/truth[1]-1)<fabs(first_frequency/last_frequency-1),
          "graded axes versus finest reference: mode 2 coarse %.9g Hz, refined %.9g Hz, exact %.9g Hz",first_frequency,last_frequency,truth[1]);
    double cost=(double)auto_cells/(double)hand_cells;
    CHECK(auto_cells!=SIZE_MAX && hand_cells!=SIZE_MAX && cost<=2.0,
          "both modes at %.2f%% error: automatic %zu cells, hand %zu cells, ratio %.6g <= 2",100*tolerance,auto_cells,hand_cells,cost);
    return wrong;
}
