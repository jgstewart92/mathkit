/* Parallel branches on a graded aperture and the reflection of a capacitor. */
#include "t.h"
#include "../include/mk_fdtd_auto.h"

static void graded(void)
{
    /* Boundaries of the dual intervals are 0, 0.5, 2, 4.5, 6.
       The aperture [0.25, 4.3] covers lengths 0.25, 1.5 and 2.3. */
    double x[]={0,1,3,6},d[]={1,2,3},dy[]={1,1},dz[]={0.8};
    mk_fdtd_port line={.axis=2,.start={1,1,0},.count=1,.resistance=100};
    mk_fdtd_auto_width width={.axis=0,.minus=0.75,.plus=3.3};
    mk_fdtd_auto p={.ports=&line,.nports=1,.axis={x},.width_={d}};
    p.cfg.n[0]=3; p.cfg.n[1]=2; p.cfg.n[2]=1; p.cfg.face[0]=MK_FDTD_PMC;
    p.cfg.spacing[0]=d; p.cfg.spacing[1]=dy; p.cfg.spacing[2]=dz; p.cfg.courant=0.6;
    mk_fdtd_auto_scene scene={.port_widths=&width};
    const char *err=mk_fdtd_auto_paths_(&p,&scene);
    double lengths[]={0.25,1.5,2.3},total=0;
    int ok=!err && p.paths && p.path_offset[1]==3;
    for (int j=0;j<3 && ok;++j) {
        double fraction=line.resistance/p.paths[j].resistance;
        total+=fraction;
        ok=p.paths[j].start[0]==j && fabs(fraction-lengths[j]/4.05)<2e-15;
    }
    /* On the first step H is zero. Ampere's law gives E=dt*I/(eps*A)
       and the midpoint load law gives 1 V=I*(R_branch+dt*dz/(2*eps*A)). */
    mk_fdtd state={0}; mk_fdtd_terminal term[3]={0};
    ok=ok && fabs(total-1)<2e-15 && mk_fdtd_init(&state,&p.cfg);
    if (ok) {
        for (int j=0;j<3;++j) term[j]=(mk_fdtd_terminal){.port=p.paths[j],.voltage=1};
        ok=mk_fdtd_step_ports(&state,term,3,NULL,0);
    }
    const double area[]={0.5,1.5,2.5};
    double current=0,voltage=0;
    for (int j=0;j<3 && ok;++j) {
        double weight=lengths[j]/4.05;
        double amps=1/(100/weight+0.5*state.dt*dz[0]/(MK_FDTD_EPS0*area[j]));
        double field=state.field[2][mk_fdtd_index(&state,j,1,0)];
        current+=term[j].current; voltage+=0.5*field*dz[0]*weight;
        ok=fabs(term[j].current/amps-1)<3e-15 && fabs(field/(state.dt*amps/(MK_FDTD_EPS0*area[j]))-1)<3e-15;
    }
    CHECK(ok && fabs(voltage+line.resistance*current-1)<3e-15,
          "graded aperture gives the exact three branch currents, fields and midpoint voltage");
    mk_fdtd_free(&state);
    free(p.paths); free(p.path_offset);
}

static void capacitor(void)
{
    /* In the electrically short limit the full plate area determines C. */
    mk_fdtd_auto_material air={.eps_r=1,.mu_r=1};
    mk_fdtd_auto_line line[2]={{.start={0.006,0.007,0},.end={0.006,0.007,0.003},.resistance=50},
                               {.start={0.009,0.007,0},.end={0.009,0.007,0.003},.resistance=75}};
    mk_fdtd_auto_width widths[2]={{.axis=0,.minus=0.006,.plus=0.006},{0}};
    mk_fdtd_auto_scene scene={.materials=&air,.nmaterials=1,.ports=line,.nports=1,.port_widths=widths,
        .fmin=1.4e8,.fmax=2.8e8,.phase_error=0.04,.bounded=1,.hi={0.012,0.014,0.003},
        .face={MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PEC,MK_FDTD_PEC}};
    mk_fdtd_auto p={0};
    const char *err=mk_fdtd_auto_build(&p,&scene,1);
    double f=2.1e8,re=0,im=0;
    mk_fdtd_auto_record report={0};
    if (!err) err=mk_fdtd_auto_scatter(&p,&f,1,scene.fmin,scene.fmax,(mk_fdtd_auto_stop){40000,50},&re,&im,&report);
    double c=MK_FDTD_EPS0*0.012*0.014/0.003,x=2*T_PI*f*c*line[0].resistance;
    CHECK(!err && p.paths && p.path_offset[1]>1 && hypot(re-(1-x*x)/(1+x*x),im+2*x/(1+x*x))<0.01,
          "the full-width driven port reads the parallel plates' capacitance in reflection");

    mk_fdtd_port *before=p.paths;
    scene.nports=2;
    err=mk_fdtd_auto_build(&p,&scene,2);
    CHECK(err && strstr(err,"share electric edges") && p.paths==before,
          "a side branch sharing another terminal's edge refuses the replacement");
    before=p.paths;
    scene.nports=1;
    widths[0].minus=0.009;
    err=mk_fdtd_auto_build(&p,&scene,1);
    CHECK(err && strstr(err,"outside domain") && p.paths==before,"aperture extending beyond a symmetry plane is refused");
    widths[0]=(mk_fdtd_auto_width){0};
    err=mk_fdtd_auto_build(&p,&scene,1);
    CHECK(!err && !p.paths && !p.path_offset && p.ports && p.ports[0].resistance==50,
          "a zero width selects the original single path");
    mk_fdtd_auto_free(&p);
}

static void conductor(void)
{
    mk_fdtd_auto_material m[2]={{.eps_r=1,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_shape metal={.kind=MK_FDTD_AUTO_BOX,.material=1,.lo={0.002,0.002,0.003},.hi={0.006,0.006,0.005}};
    mk_fdtd_auto_line line={.start={0.004,0.004,0},.end={0.004,0.004,0.003},.resistance=50};
    mk_fdtd_auto_width width={.axis=0,.plus=0.006};
    mk_fdtd_auto_scene scene={.materials=m,.nmaterials=2,.ports=&line,.nports=1,.port_widths=&width,
        .shapes=&metal,.nshapes=1,.fmin=1e9,.fmax=5e9,.phase_error=0.04,.bounded=1,.hi={0.012,0.012,0.006}};
    mk_fdtd_auto p={0};
    const char *err=mk_fdtd_auto_build(&p,&scene,1);
    CHECK(err && strstr(err,"touches no conductor") && !p.cells,"a closed end must contact metal across its active width");
    mk_fdtd_auto_free(&p);
    metal.lo[0]=0.006; metal.hi[0]=0.009; metal.lo[2]=0.001; metal.hi[2]=0.002;
    line.open=2;
    err=mk_fdtd_auto_build(&p,&scene,1);
    CHECK(err && strstr(err,"crosses a conductor") && !p.cells,"a conductor obstructing only a side branch is refused");
    mk_fdtd_auto_free(&p);
}

int main(void) { graded(); capacitor(); conductor(); return wrong; }
