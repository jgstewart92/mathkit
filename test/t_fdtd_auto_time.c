#include "t.h"
#include "../include/mk_fdtd_auto.h"

static const double freq[3]={1.4e8,2.1e8,2.8e8};
typedef struct { size_t calls,cells; double real[3],imag[3],defect,change; } history;

static void observe(void *ctx,const mk_fdtd_auto_pass *r,const mk_fdtd_auto *p,const double *re,const double *im,size_t n)
{
    history *h=ctx;
    if (n!=3 || r->cells!=p->cells) { h->defect=HUGE_VAL; return; }
    if (h->calls) {
        double diff=0.0;
        for (size_t i=0;i<n;++i) diff=fmax(diff,hypot(re[i]-h->real[i],im[i]-h->imag[i]));
        h->defect=fmax(h->defect,fabs(diff-r->max_change));
    } else if (!isnan(r->max_change)) h->defect=HUGE_VAL;
    memcpy(h->real,re,n*sizeof(double)); memcpy(h->imag,im,n*sizeof(double));
    ++h->calls; h->cells=r->cells; h->change=r->max_change;
}

typedef struct { double level[4]; size_t n, cells[4]; } levels;
static void note(void *ctx,const mk_fdtd_auto_pass *r,const mk_fdtd_auto *p,const double *re,const double *im,size_t n)
{
    levels *l=ctx; (void)re; (void)im; (void)n;
    if (l->n<4) { l->level[l->n]=r->refinement; l->cells[l->n++]=p->cells; }
}

/* with a mesh in the gap the refinements are whole numbers, whatever the factor */
static void whole_levels(void)
{
    static const double v[]={0,0,0.001, 0.012,0,0.001, 0.012,0.014,0.001, 0,0.014,0.001, 0,0,0.002, 0.012,0,0.002, 0.012,0.014,0.002, 0,0.014,0.002};
    static const int t[]={0,2,1,0,3,2, 4,5,6,4,6,7, 0,1,5,0,5,4, 1,2,6,1,6,5, 2,3,7,2,7,6, 3,0,4,3,4,7};
    mk_fdtd_auto_material m[2]={{.eps_r=1,.mu_r=1},{.eps_r=1.5,.mu_r=1}};
    mk_fdtd_auto_shape slab={.kind=MK_FDTD_AUTO_MESH,.material=1,.vertices=v,.triangles=t,.nv=8,.nt=12};
    mk_fdtd_auto_line port={.start={0.006,0.007,0},.end={0.006,0.007,0.003},.resistance=50};
    mk_fdtd_auto_scene scene={.materials=m,.nmaterials=2,.shapes=&slab,.nshapes=1,.ports=&port,.nports=1,.fmin=1.4e8,.fmax=2.8e8,
       .phase_error=0.04,.cells_gap=1,.bounded=1,.hi={0.012,0.014,0.003},.face={MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,0,0}};
    levels l={0};
    const char *err=mk_fdtd_auto_converge(&scene,freq,3,(mk_fdtd_auto_stop){.max_steps=40000,.energy_db=20},1.2,1e-18,3,note,&l);
    CHECK(err && strstr(err,"limit") && l.n==3 && l.level[0]==1 && l.level[1]==2 && l.level[2]==3 && l.cells[1]==8*l.cells[0] && l.cells[2]==27*l.cells[0],
          "a factor of 1.2 in a scene with a mesh: refinements %g %g %g, %zu %zu %zu cells",l.level[0],l.level[1],l.level[2],l.cells[0],l.cells[1],l.cells[2]);
}

static void capacitor(void)
{
    mk_fdtd_auto_material m={.eps_r=1,.mu_r=1};
    mk_fdtd_auto_line port={.start={0.006,0.007,0},.end={0.006,0.007,0.003},.resistance=50};
    mk_fdtd_auto_scene scene={.materials=&m,.nmaterials=1,.ports=&port,.nports=1,.fmin=1.4e8,.fmax=2.8e8,
       .phase_error=0.04,.bounded=1,.hi={0.012,0.014,0.003},.face={MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,0,0}};
    mk_fdtd_auto p={0}; mk_fdtd state={0}; const char *err=mk_fdtd_auto_build(&p,&scene,1.0);
    if (err || !mk_fdtd_auto_init(&state,&p)) { CHECK(0,"capacitor setup: %s",err?err:"solver failure"); goto finish; }
    for (size_t u=0;u<state.sites;++u) { state.field[2][u]=2.0; state.field[4][u]=0.003; }
    double vol=0.012*0.014*0.003,energy=0.5*vol*(4*MK_FDTD_EPS0+0.003*0.003*MK_FDTD_MU0);
    double measured=mk_fdtd_auto_field_energy(&state,&p);
    CHECK(fabs(measured/energy-1)<3e-13,"uniform E and H field energy %.9g J, expected %.9g J",measured,energy);
    mk_fdtd_auto_decay d={0};
    int initial=mk_fdtd_auto_ringdown(&d,0.0,20,1);
    int peak=mk_fdtd_auto_ringdown(&d,1,20,0),drive=mk_fdtd_auto_ringdown(&d,0.001,20,0);
    int mid=mk_fdtd_auto_ringdown(&d,0.03,20,1),low=mk_fdtd_auto_ringdown(&d,0.009,20,1);
    CHECK(!initial && !peak && !drive && !mid && low==1,"20 dB power decay: no signal %d, drive %d, 3%% %d, 0.9%% %d; expected 0,0,0,1",initial,drive,mid,low);
    double re[3],im[3]; mk_fdtd_auto_record record;
    mk_fdtd_auto_stop stop={.max_steps=3,.energy_db=45};
    err=mk_fdtd_auto_scatter(&p,freq,3,scene.fmin,scene.fmax,stop,re,im,&record);
    CHECK(err && strstr(err,"budget"),"three steps cannot finish the pulse: %s",err?err:"accepted");
    stop.max_steps=40000;
    err=mk_fdtd_auto_scatter(&p,freq,3,scene.fmin,scene.fmax,stop,re,im,&record);
    if (err) { CHECK(0,"terminated capacitor ring-down: %s",err); goto finish; }
    double cap=MK_FDTD_EPS0*0.012*0.014/0.003,omega=2*T_PI*freq[1],x=omega*cap*port.resistance;
    double expected_real=(1-x*x)/(1+x*x),expected_imag=-2*x/(1+x*x);
    double wave_error=hypot(re[1]-expected_real,im[1]-expected_imag);
    CHECK(wave_error<0.01 && im[1]<-0.02,"capacitor midpoint S11 %.8g%+.8gi, static %.8g%+.8gi, |difference| %.6g < 0.01",
          re[1],im[1],expected_real,expected_imag,wave_error);
    CHECK(record.steps>3 && record.worst_final_power_ratio<=pow(10.0,-4.5),
          "post-drive power %.6g <= %.6g at %llu steps",record.worst_final_power_ratio,pow(10.0,-4.5),(unsigned long long)record.steps);
    history h={0}; err=mk_fdtd_auto_converge(&scene,freq,3,stop,1.4,0.03,4,observe,&h);
    CHECK(!err && h.calls>=2 && h.defect<1e-13,"complex S convergence: %s, %zu passes, recomputed band-delta error %.5g < 1e-13",err?err:"converged",h.calls,h.defect);
    h=(history){0}; err=mk_fdtd_auto_converge(&scene,freq,3,stop,1.4,1e-18,2,observe,&h);
    CHECK(err && strstr(err,"limit") && h.calls==2,"unmet S tolerance 1e-18 at two passes: %s, reported %zu",err?err:"accepted",h.calls);
    double change=h.change; h=(history){0};
    err=mk_fdtd_auto_converge(&scene,freq,3,stop,1.4,change,2,observe,&h);
    CHECK(!err && h.calls==2 && h.change==change,"S tolerance of the second pass's own change, %.17g: %s after %zu passes",change,err?err:"converged",h.calls);
finish:
    mk_fdtd_free(&state); mk_fdtd_auto_free(&p);
}

static void two_ports(void)
{
    mk_fdtd_pole pole={.kind=MK_FDTD_DEBYE,.delta_eps=0.15,.tau=5e-11};
    mk_fdtd_auto_material m={.eps_r=1.1,.mu_r=1,.poles=&pole,.npoles=1};
    mk_fdtd_auto_line terminals[2]={
        {.start={0.003,0.004,0},.end={0.003,0.004,0.003},.resistance=35},
        {.start={0.009,0.010,0},.end={0.009,0.010,0.003},.resistance=80}};
    mk_fdtd_auto_scene s={.materials=&m,.nmaterials=1,.ports=terminals,.nports=2,.fmin=1.4e8,.fmax=2.8e8,
        .phase_error=0.04,.bounded=1,.hi={0.012,0.014,0.003},.face={MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,0,0}};
    mk_fdtd_auto p={0}; mk_fdtd state={0};
    const char *err=mk_fdtd_auto_build(&p,&s,1);
    if (err || !mk_fdtd_auto_init(&state,&p)) { CHECK(0,"two unequal ports with polarization: %s",err?err:"init failed"); goto finish; }
    for (int j=0;j<5;++j) if (!mk_fdtd_step(&state,p.ports,j==0?1:0)) { CHECK(0,"first launch: expected success"); goto finish; }
    size_t bytes=6*state.sites*sizeof(double); double *saved=malloc(bytes);
    if (!saved) { CHECK(0,"field copy: expected success"); goto finish; }
    memcpy(saved,state.storage_,bytes); mk_fdtd_auto_reset_(&state);
    for (int j=0;j<5;++j) if (!mk_fdtd_step(&state,p.ports,j==0?1:0)) { free(saved); goto finish; }
    CHECK(state.steps==5 && !memcmp(saved,state.storage_,bytes),
          "fresh second launch: %llu steps expected 5, exact six-field replay %d",(unsigned long long)state.steps,!memcmp(saved,state.storage_,bytes));
    free(saved);
    double re[12],im[12]; mk_fdtd_auto_record rec;
    err=mk_fdtd_auto_scatter(&p,freq,3,s.fmin,s.fmax,(mk_fdtd_auto_stop){60000,50},re,im,&rec);
    if (err) { CHECK(0,"two-port spectrum: %s",err); goto finish; }
    double reciprocity=0,weak=1;
    for (int j=0;j<3;++j) {
        reciprocity=fmax(reciprocity,hypot(re[3+j]-re[6+j],im[3+j]-im[6+j]));
        weak=fmin(weak,hypot(re[3+j],im[3+j]));
    }
    CHECK(reciprocity<1e-4 && weak>0.2,"reciprocity on 35/80 ohm power waves %.6g < 1e-4, minimum through magnitude %.6g > 0.2",reciprocity,weak);
finish:
    mk_fdtd_auto_free(&p); mk_fdtd_free(&state);
}

int main(void) { capacitor(); whole_levels(); two_ports(); return wrong; }
