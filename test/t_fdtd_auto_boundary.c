#include "t.h"
#include "../include/mk_fdtd_auto.h"

/* Separated incident and reflected normal TEM pulses in the same lossless
   guide. Uniform transverse Ez, Hy, PMC y walls and PEC z plates. */
static double pulse(double x) { double u=(x-0.22)/0.063; return exp(-u*u)*cos(12*u/5); }
static double echo(double refine,double extension,int bare)
{
    mk_fdtd_auto_material air={.eps_r=1,.mu_r=1};
    mk_fdtd_auto_scene s={.bounded=1,.materials=&air,.nmaterials=1,.hi={0.8+extension,0.021,0.021},
        .face={0,MK_FDTD_CPML,MK_FDTD_PMC,MK_FDTD_PMC,0,0},.phase_error=0.01,.fmin=0.4e9,.fmax=2.4e9};
    mk_fdtd_auto p={0}; mk_fdtd state={0};
    double ratio=nan(""); if (mk_fdtd_auto_build(&p,&s,refine)) goto finish;
    int cells=p.cfg.pml[1].cells;
    if (bare) p.cfg.face[1]=MK_FDTD_PEC;
    if (!mk_fdtd_auto_init(&state,&p)) goto finish;
    double eta=MK_FDTD_C0*MK_FDTD_MU0; int probe=0;
    for (int i=0;i<state.n[0];++i) {
        double x=p.axis[0][i];
        if (fabs(x-0.42)<fabs(p.axis[0][probe]-0.42)) probe=i;
        for (int j=0;j<=state.n[1];++j) for (int k=0;k<state.n[2];++k) {
            size_t u=mk_fdtd_index(&state,i,j,k);
            if (i) state.field[2][u]=pulse(x);
            state.field[4][u]=-pulse(x+0.5*state.d_[0][i]+0.5*MK_FDTD_C0*state.dt)/eta;
        }
    }
    double left=p.axis[0][probe],right=p.axis[0][p.cfg.n[0]],incident=0,reflected=0;
    double end=2*right-0.22-left+0.22;
    for (int k=0;k<(int)ceil(end/(MK_FDTD_C0*state.dt));++k) {
        if (!mk_fdtd_step(&state,NULL,0)) goto finish;
        double ct=MK_FDTD_C0*(double)state.steps*state.dt;
        double val=fabs(mk_fdtd_point(&state,2,probe,0,0));
        if (ct<0.48) incident=fmax(incident,val);
        if (ct>2*s.hi[0]-0.22-left-0.15) reflected=fmax(reflected,val);
    }
    ratio=reflected/incident;
    printf("ECHO refine %.3g extra %.3g bare %d cells %d incident %.9g reflected %.9g ratio %.9g\n",refine,extension,bare,cells,incident,reflected,ratio);
finish:
    mk_fdtd_free(&state); mk_fdtd_auto_free(&p); return ratio;
}
int main(int argc,char **argv)
{
    mk_fdtd_auto_material air={.eps_r=1,.mu_r=1};
    mk_fdtd_auto_shape sh={.kind=MK_FDTD_AUTO_BOX,.lo={0,0,0},.hi={0.03,0.03,0.03}};
    mk_fdtd_auto_scene scene={.materials=&air,.nmaterials=1,.shapes=&sh,.nshapes=1,.fmin=1e9,.fmax=2e9,.phase_error=0.02};
    mk_fdtd_auto plan={0}; const char *err=mk_fdtd_auto_build(&plan,&scene,1);
    double predicted=-log(scene.phase_error)*MK_FDTD_C0/(4*T_PI*scene.fmin);
    CHECK(!err && fabs(plan.interior_lo[0]+predicted)<1e-14 && fabs(plan.interior_hi[2]-0.03-predicted)<1e-14,
          "derived air margin %.10g m, evanescent round-trip bound at %.10g m", -plan.interior_lo[0], predicted);
    mk_fdtd_auto_free(&plan);
    int bare=argc==2 && strcmp(argv[1],"bare")==0;
    double initial=echo(1,0,bare),fine=echo(2,0,bare),farther=echo(1,0.10,bare);
    CHECK(initial<0.02 && fine<0.02,"cubic CPML: reflected/incident %.8g, refined %.8g, both < 0.02",initial,fine);
    CHECK(fabs(initial-farther)<0.01,"0.10 m extra air: reflection %.8g versus %.8g, difference %.6g < 0.01",initial,farther,fabs(initial-farther));
    return wrong;
}
