/* Move a lossy box wall into the mesh, retaining every exterior Yee sample. */
#include "../include/mk_fdtd_metal.h"
#include "t.h"
#include <complex.h>

typedef struct { int fields,interior,coated_corner; } slab_result;

static slab_result slab(int axis,int side)
{
    slab_result result={0};
    mk_fdtd a={0},b={0};
    mk_fdtd_config ga={.n={3,4,5},.courant=0.75},gb=ga;
    double small[3][8],large[3][10];
    int shift[3]={0},labels[7*8*9];
    int at_face=side?ga.n[axis]:2;
    gb.n[axis]+=2; shift[axis]=side?0:2;
    for (int d=0;d<3;++d) {
        ga.face[2*d]=ga.face[2*d+1]=gb.face[2*d]=gb.face[2*d+1]=MK_FDTD_PMC;
        for (int n=0;n<ga.n[d];++n) small[d][n]=0.001*(1.0+0.28*(double)((2*d+n)%5));
        for (int n=0;n<gb.n[d];++n) {
            int j=n-shift[d];
            large[d][n]=j<0 || j>=ga.n[d]?0.0037:small[d][j];
        }
        ga.spacing[d]=small[d]; gb.spacing[d]=large[d];
    }
    for (int i=0;i<gb.n[0];++i) for (int j=0;j<gb.n[1];++j) for (int k=0;k<gb.n[2];++k) {
        const int q[3]={i,j,k};
        labels[((size_t)i*(size_t)gb.n[1]+(size_t)j)*(size_t)gb.n[2]+(size_t)k]=side?q[axis]>=at_face:q[axis]<at_face;
    }
    const double sigma=1350.0,mu=2.7;
    const mk_fdtd_metal_medium materials[2]={{0,0},{sigma,mu}};
    mk_fdtd_sibc_config coat={.f_min=1e9,.f_max=6e9,.poles=6},outside=coat;
    coat.sigma[2*axis+side]=sigma; coat.mu_r[2*axis+side]=mu;
    /* A second, perpendicular coating also covers the exposed edge halves. */
    int other=2*((axis+1)%3);
    outside.sigma[other]=coat.sigma[other]=720.0;
    outside.mu_r[other]=coat.mu_r[other]=1.6;
    if (!mk_fdtd_init(&a,&ga) || !mk_fdtd_set_sibc(&a,&coat) ||
        !mk_fdtd_metal_init(&b,&gb,labels,materials,2,NULL,1e9,6e9,6) ||
        !mk_fdtd_set_sibc(&b,&outside) || a.dt!=b.dt) goto done;
    int deep[3]={1,1,1}; deep[axis]=side?at_face+1:1;
    size_t inside=mk_fdtd_index(&b,deep[0],deep[1],deep[2]);
    result.interior=1;
    for (int c=0;c<6;++c) result.interior&=b.drive_[c][inside]==0.0;
    for (int i=0;i<=a.n[0];++i) for (int j=0;j<=a.n[1];++j) for (int k=0;k<=a.n[2];++k) {
        int q[3]={i,j,k};
        size_t u=mk_fdtd_index(&a,i,j,k),v=mk_fdtd_index(&b,i+shift[0],j+shift[1],k+shift[2]);
        for (int c=0;c<6;++c) if (mk_fdtd_valid_(&a,c,q)) {
            double seed=(double)((13*i+19*j+5*k+11*c)%37-18)/19.0;
            if (c>=3) seed/=377.0;
            a.field[c][u]=b.field[c][v]=seed;
        }
    }
    double worst=0.0,corner=0.0;
    for (int n=0;n<24;++n) {
        if (!mk_fdtd_step(&a,NULL,0) || !mk_fdtd_step(&b,NULL,0)) goto done;
        for (int i=0;i<=a.n[0];++i) for (int j=0;j<=a.n[1];++j) for (int k=0;k<=a.n[2];++k) {
            int q[3]={i,j,k};
            size_t u=mk_fdtd_index(&a,i,j,k),v=mk_fdtd_index(&b,i+shift[0],j+shift[1],k+shift[2]);
            for (int c=0;c<6;++c) if (mk_fdtd_valid_(&a,c,q)) {
                double error=fabs(a.field[c][u]-b.field[c][v])*(c<3?1.0:377.0);
                if (!isfinite(error)) goto done;
                worst=fmax(worst,error);
                if (q[axis]==(side?a.n[axis]:0) && q[other/2]==0) corner=fmax(corner,error);
            }
        }
    }
    result.fields=worst<2e-11; result.coated_corner=corner<2e-11;
done:
    mk_fdtd_free(&a); mk_fdtd_free(&b); return result;
}

static void automatic(void)
{
    const mk_poly2_i xy[]={{1,1},{5,1},{5,3},{1,3}};
    const size_t end[]={4};
    mk_fdtd_auto_shape shapes[]={
        {.kind=MK_FDTD_AUTO_BOX,.material=1,.lo={0.002,0.004,0.002},.hi={0.005,0.007,0.005}},
        {.kind=MK_FDTD_AUTO_SHEET,.lo={0,0,0.003},.unit=0.001,.polygon={xy,4,end,1}}
    };
    mk_fdtd_pole deb={.kind=MK_FDTD_DEBYE,.delta_eps=0.25,.tau=2e-10};
    const mk_fdtd_auto_material materials[]={{.eps_r=2.1,.mu_r=1.0,.poles=&deb,.npoles=1},
        {.sigma=6e6,.mu_r=1.8,.eps_r=1}};
    mk_fdtd_auto_scene scene={.materials=materials,.nmaterials=2,.shapes=shapes,.nshapes=2,
        .fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,.hi={0.008,0.008,0.008},.plain_edges=1};
    mk_fdtd_auto p={0}; mk_fdtd s={0};
    int active=0,held=0;
    if (!mk_fdtd_auto_build(&p,&scene,1.0) && mk_fdtd_auto_metal_init(&s,&p,&scene,5)) {
        for (int i=0;i<p.cfg.n[0];++i) for (int j=1;j<p.cfg.n[1];++j) for (int k=1;k<p.cfg.n[2];++k) {
            double x=0.5*(p.axis[0][i]+p.axis[0][i+1]),y=p.axis[1][j],z=p.axis[2][k];
            size_t u=mk_fdtd_index(&s,i,j,k);
            if (x>0.002 && x<0.005 && y==0.004 && z>=0.002 && z<=0.005 && s.drive_[0][u]>0.0) ++active;
            if (x>0.001 && x<0.005 && y>=0.001 && y<=0.003 && z==0.003 && s.drive_[0][u]==0.0) ++held;
        }
    }
    CHECK(active>0,"automatic mesh returns live tangential electric edges on the finite-conductivity part");
    CHECK(held>0,"automatic mesh retains the distinct zero-thickness perfect sheet");
    mk_fdtd_free(&s); mk_fdtd_auto_free(&p);
}

static void rejection(void)
{
    double d[2]={0.001,0.001};
    mk_fdtd_config grid={.n={2,2,2},.spacing={d,d,d},.courant=0.8};
    const mk_fdtd_metal_medium mat[2]={{0,0},{1500,1}};
    int labels[8]={0,0,0,0,1,1,1,1};
    mk_fdtd s={0};
    int ok=mk_fdtd_metal_init(&s,&grid,labels,mat,2,NULL,1e9,2e9,3) && mk_fdtd_step(&s,NULL,0);
    double *saved=s.storage_;
    ok=ok && !mk_fdtd_metal_init(&s,&grid,labels,mat,2,NULL,1e9,1e9,3);
    labels[7]=2;
    ok=ok && !mk_fdtd_metal_init(&s,&grid,labels,mat,2,NULL,1e9,2e9,3) && s.storage_==saved && s.steps==1;
    CHECK(ok,"a refused band or out-of-range material label preserves the live grid");
    mk_fdtd_free(&s);
}

/* An impulse of tangential H drives a metal interface from the dielectric
   side. Ampere's loop gives the deposited sheet current after subtracting
   the measured dielectric displacement. Transform both records with the
   same decaying window and compare the complex E/K with diffusion theory. */
static double impedance(void)
{
    double dx[2]={0.0028,0.0009},dy=0.0017,dz=0.0013;
    mk_fdtd_config g={.n={2,1,1},.spacing={dx,&dy,&dz},.courant=0.8};
    for (int f=0;f<6;++f) g.face[f]=MK_FDTD_PMC;
    const double sigma=2.3e5,mu=2.2,hz[]={1.5e9,4e9,8e9};
    mk_fdtd_metal_medium materials[2]={{0,0},{sigma,mu}};
    int labels[2]={1,0};
    mk_fdtd s={0};
    double worst=HUGE_VAL;
    if (!mk_fdtd_metal_init(&s,&g,labels,materials,2,NULL,1e9,1e10,9)) return worst;
    double complex freq[3],factor[3],at[3]={1.0,1.0,1.0},v[3]={0},current[3]={0};
    for (int f=0;f<3;++f) {
        freq[f]=(0.1+(double complex)I)*(2.0*T_PI*hz[f]);
        factor[f]=cexp(-freq[f]*s.dt);
    }
    mk_fdtd_excitation sources[16];
    size_t count=0;
    for (int c=3;c<6;++c) for (int i=0;i<=2;++i) for (int j=0;j<=1;++j) for (int k=0;k<=1;++k) {
        int q[3]={i,j,k};
        if (mk_fdtd_valid_(&s,c,q)) sources[count++]=(mk_fdtd_excitation){c,{i,j,k},(c==5 && i==1)?-1.0:0.0,1};
    }
    int steps=(int)ceil(28.0/(creal(freq[0])*s.dt));
    for (int n=0;n<steps;++n) {
        double before=mk_fdtd_point(&s,1,1,0,0);
        if (!mk_fdtd_step_ports(&s,NULL,0,sources,count)) goto done;
        double after=mk_fdtd_point(&s,1,1,0,0);
        double k=(n==0?1.0:0.0)-MK_FDTD_EPS0*(0.5*dx[1])*(after-before)/s.dt;
        for (int f=0;f<3;++f) {
            v[f]+=at[f]*(0.5*(before+after)); current[f]+=at[f]*k; at[f]*=factor[f];
        }
        if (!n) for (size_t i=0;i<count;++i) sources[i].value=0;
    }
    worst=0.0;
    for (int f=0;f<3;++f) {
        double complex exact=csqrt((MK_FDTD_MU0*mu/sigma)*freq[f]);
        double error=cabs(v[f]/(current[f]*exact)-1.0);
        if (!isfinite(error)) { worst=HUGE_VAL; break; }
        worst=fmax(worst,error);
    }
done:
    mk_fdtd_free(&s); return worst;
}

int main(void)
{
    int fields=0,interior=0,corner=0;
    for (int a=0;a<3;++a) for (int side=0;side<2;++side) {
        slab_result r=slab(a,side); fields+=r.fields; interior+=r.interior; corner+=r.coated_corner;
    }
    CHECK(fields==6,"graded interior plates reproduce the truncated-domain electric and magnetic fields on %d/6 orientations",fields);
    CHECK(interior==6,"all six interior fields are held inside thick conductors on %d/6 orientations",interior);
    CHECK(corner==6,"two perpendicular coated faces retain the correct exposed edge length on %d/6 orientations",corner);
    double error=impedance();
    CHECK(error<0.01,"tangential E and deposited current give the complex half-space impedance to %.4g relative at three frequencies",error);
    automatic(); rejection(); return wrong;
}
