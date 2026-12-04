#include "t.h"
#include "../include/mk_fdtd_auto.h"

static size_t cell(const mk_fdtd_auto *p,int i,int j,int k)
{
    return ((size_t)i*(size_t)p->cfg.n[1]+(size_t)j)*(size_t)p->cfg.n[2]+(size_t)k;
}

static void resolution(void)
{
    double q=0.006, n=mk_fdtd_auto_cells_per_wave(q), x=T_PI/n, actual=asin(x)/x-1.0;
    CHECK(fabs(actual-q)<2e-15 && isfinite(n),"axial phase error %.15g, requested %.15g, cells/wavelength %.10g",actual,q,n);
    mk_fdtd_pole pole={.kind=MK_FDTD_DEBYE,.delta_eps=3,.tau=0.1};
    mk_fdtd_auto_material m={.eps_r=2,.sigma=0,.mu_r=4,.poles=&pole,.npoles=1};
    double nbound=mk_fdtd_auto_index_(&m,1,2);
    double exact=sqrt(4*(2+3/hypot(1,2*T_PI*0.1)));
    CHECK(fabs(nbound-exact)<1e-14,"Debye index bound at band entrance %.15g versus %.15g",nbound,exact);
    pole=(mk_fdtd_pole){.kind=MK_FDTD_LORENTZ,.omega=2*T_PI*1.5,.gamma=0,.delta_eps=1};
    CHECK(!isfinite(mk_fdtd_auto_index_(&m,1,2)),"undamped in-band pole: finite bound %d, expected 0",isfinite(mk_fdtd_auto_index_(&m,1,2))!=0);
    pole=(mk_fdtd_pole){.kind=MK_FDTD_DRUDE,.omega=2*T_PI,.gamma=2*T_PI};
    exact=sqrt(4*(2+1/sqrt(2.0)));
    CHECK(fabs(mk_fdtd_auto_index_(&m,1,2)-exact)<1e-14,"Drude index bound %.15g versus %.15g",mk_fdtd_auto_index_(&m,1,2),exact);
}

static uint64_t bits(uint64_t h,const void *ptr,size_t n)
{
    const unsigned char *bytes=ptr;
    for (size_t j=0;j<n;++j) { h^=bytes[j]; h*=UINT64_C(1099511628211); }
    return h;
}

static int same(const mk_fdtd_auto *p,const mk_fdtd_auto *r)
{
    if (p->cells!=r->cells || p->sites!=r->sites || p->npoles!=r->npoles ||
        memcmp(p->cfg.n,r->cfg.n,sizeof p->cfg.n)) return 0;
    for (int a=0;a<3;++a) {
        size_t n=(size_t)p->cfg.n[a];
        if (memcmp(p->axis[a],r->axis[a],(n+1)*sizeof(double)) || memcmp(p->reason[a],r->reason[a],n+1) ||
            memcmp(p->cfg.spacing[a],r->cfg.spacing[a],n*sizeof(double))) return 0;
    }
    return !memcmp(p->properties_,r->properties_,p->cells*3*sizeof(double)) &&
           !memcmp(p->material,r->material,p->cells*sizeof(int)) && !memcmp(p->pec,r->pec,p->sites);
}

static void scene_test(int different)
{
    mk_poly2_i points[]={{2,4},{8,4},{8,8},{2,8}};
    size_t end=4;
    mk_fdtd_pole pole={.kind=MK_FDTD_DEBYE,.delta_eps=0.08,.tau=1e-10};
    mk_fdtd_auto_material m[2]={{.eps_r=1,.mu_r=1},{.eps_r=3,.mu_r=1.2,.sigma=0.001,.poles=&pole,.npoles=1}};
    mk_fdtd_auto_shape sh[2]={
        {.kind=MK_FDTD_AUTO_BOX,.material=1,.priority=1,.lo={0,0,0},.hi={0.012,0.012,0.002}},
        {.kind=MK_FDTD_AUTO_SHEET,.priority=2,.lo={0,0,0.002},.polygon={points,4,&end,1},.unit=0.001}};
    mk_fdtd_auto_line line={.start={0.005,0.006,0},.end={0.005,0.006,0.002},.resistance=50,.open=1};
    mk_fdtd_auto_pick pick={.component=MK_FDTD_EZ,.at={0.005,0.006,0.001}};
    mk_fdtd_auto_scene s={.materials=m,.nmaterials=2,.shapes=sh,.nshapes=2,.ports=&line,.nports=1,
                          .probes=&pick,.nprobes=1,.fmin=2e9,.fmax=7e9,.phase_error=0.04,.bounded=1,
                          .lo={-0.004,-0.004,-0.004},.hi={0.018,0.018,0.008}};
    mk_fdtd_auto p={0},r={0}; mk_fdtd state={0};
    const char *err=mk_fdtd_auto_build(&p,&s,2);
    CHECK(!err,"layered scene build: %s, expected success",err?err:"success"); if (err) return;
    err=mk_fdtd_auto_build(&r,&s,different?2.1:2.0);
    CHECK(!err && same(&p,&r),"repeat grid, reasons, cells and metal bit-identical: %d expected 1",!err && same(&p,&r));
    if (!err) { r.axis[1][1]=nextafter(r.axis[1][1],HUGE_VAL); CHECK(!same(&p,&r),"one changed vertex detected: %d expected 1",!same(&p,&r)); }
    mk_fdtd_auto_free(&r);
    FILE *stream=tmpfile();
    size_t printed=0,expected=(size_t)p.cfg.n[0]+(size_t)p.cfg.n[1]+(size_t)p.cfg.n[2]+3;
    int valid=stream && mk_fdtd_auto_write_axes(&p,stream);
    if (valid) {
        rewind(stream); char linebuf[128];
        valid=fgets(linebuf,sizeof linebuf,stream)!=NULL;
        const char *label[]={"boundary","fixed","metal","wavelength","ratio"};
        for (int a=0;a<3;++a) for (int i=0;i<=p.cfg.n[a];++i) {
            char axis,why[16]; int j; double coord;
            if (!fgets(linebuf,sizeof linebuf,stream) || sscanf(linebuf,"%c%d%lf%15s",&axis,&j,&coord,why)!=4 ||
                axis!="xyz"[a] || i!=j || coord!=p.axis[a][i] || strcmp(why,label[p.reason[a][i]])!=0) valid=0;
            else ++printed;
        }
        if (fgets(linebuf,sizeof linebuf,stream)) valid=0;
    }
    if (stream) fclose(stream);
    CHECK(valid && printed==expected,"axis coordinate/reason rows reconstructed %zu, expected %zu",printed,expected);
    uint64_t fingerprint=UINT64_C(14695981039346656037);
    for (int a=0;a<3;++a) {
        size_t n=(size_t)p.cfg.n[a];
        fingerprint=bits(fingerprint,p.axis[a],(n+1)*sizeof(double));
        fingerprint=bits(fingerprint,p.reason[a],n+1);
    }
    fingerprint=bits(fingerprint,p.properties_,3*p.cells*sizeof(double));
    fingerprint=bits(fingerprint,p.pec,p.sites);
    printf("BITS  axis/material/sheet %016llx\n",(unsigned long long)fingerprint);
    double share=-1.0; int correctly_tagged=0;
    for (int i=0;i<p.cfg.n[0];++i) {
        if (p.axis[0][i]<0.002 && p.axis[0][i+1]>0.002) {
            share=(p.axis[0][i+1]-0.002)/p.cfg.spacing[0][i];
            correctly_tagged=p.reason[0][i]==MK_RGRID_METAL && p.reason[0][i+1]==MK_RGRID_METAL;
        }
    }
    CHECK(correctly_tagged && fabs(share-sqrt(2.0)/4)<1e-12,"left sheet edge: interior share %.12g versus %.12g, tagged vertices %d",share,sqrt(2.0)/4,correctly_tagged);
    const mk_fdtd_port *port=p.ports;
    double length=p.axis[2][port->start[2]+port->count]-p.axis[2][port->start[2]];
    CHECK(port->axis==2 && length==0.002 && port->count>1,"line port %.12g m, required 0.002 m over >1 edge (%d)",length,port->count);
    int kz=p.probes[0].index[2];
    double sample=p.axis[2][kz]+0.5*p.cfg.spacing[2][kz];
    CHECK(p.probes[0].at[2]==sample && p.probes[0].at[0]==line.start[0],"nearest Ez probe z %.12g m versus Yee midpoint %.12g m",p.probes[0].at[2],sample);
    size_t placed=0,poles=0,wrong_cells=0; double ratio=1.0,inner=0,outer=0;
    for (int i=0;i<p.cfg.n[0];++i) for (int j=0;j<p.cfg.n[1];++j) for (int k=0;k<p.cfg.n[2];++k) {
        size_t id=cell(&p,i,j,k);
        int in=p.axis[0][i]>=0 && p.axis[0][i+1]<=0.012 && p.axis[1][j]>=0 && p.axis[1][j+1]<=0.012 &&
               p.axis[2][k]>=0 && p.axis[2][k+1]<=0.002;
        placed+=in!=0; poles+=p.poles[0].fraction[id]>0;
        wrong_cells+=p.cfg.eps_r[id]!=m[in].eps_r || p.cfg.mu_r[id]!=m[in].mu_r || p.cfg.sigma_e[id]!=m[in].sigma ||
                     p.material[id]!=in || p.poles[0].fraction[id]!=(double)in;
    }
    CHECK(placed && placed==poles && wrong_cells==0,"material and ADE support: %zu wrong of %zu, %zu tagged cells, %zu active fractions",wrong_cells,p.cells,placed,poles);
    for (int a=0;a<3;++a) for (int i=0;i<p.cfg.n[a];++i) {
        double d=p.cfg.spacing[a][i]; if (i) ratio=fmax(ratio,fmax(d,p.cfg.spacing[a][i-1])/fmin(d,p.cfg.spacing[a][i-1]));
        if (a==0 && p.axis[0][i]>=0 && p.axis[0][i+1]<=0.012) inner=fmax(inner,d);
        if (a==0 && p.axis[0][i]>=0.012) outer=fmax(outer,d);
    }
    CHECK(ratio<=p.growth*(1+1e-13),"maximum adjacent ratio %.12g <= %.12g (inner/outer pitches %.6g, %.6g m)",ratio,p.growth,inner,outer);
    int ok=mk_fdtd_auto_init(&state,&p); CHECK(ok,"CPU binds cell materials, PEC and ADE: %d expected 1",ok);
    if (ok) {
        size_t masked=0,failed=0;
        for (size_t u=0;u<p.sites;++u) for (int a=0;a<2;++a) if (p.pec[u]&(1<<a)) {
            ++masked; failed+=state.drive_[a][u]!=0;
        }
        double invsq=0;
        for (int a=0;a<3;++a) {
            double h=HUGE_VAL; for (int i=0;i<p.cfg.n[a];++i) h=fmin(h,p.cfg.spacing[a][i]);
            invsq+=1/(h*h);
        }
        double dt=0.99/(MK_FDTD_C0*sqrt(invsq));
        CHECK(masked && failed==0 && state.material_.ctx,"clamped sheet edges %zu, nonzero drives %zu expected 0, active polarization %d",
              masked,failed,state.material_.ctx!=NULL);
        CHECK(fabs(state.dt/dt-1)<2e-14,"time step %.12g s versus Courant %.12g s",state.dt,dt);
    }
    double *before=p.axis[0];
    mk_fdtd_auto_line pair[]={line,line};
    s.ports=pair; s.nports=2;
    err=mk_fdtd_auto_build(&p,&s,1);
    CHECK(err && strstr(err,"share electric") && p.axis[0]==before,"overlapping port paths: %s, expected rejection",err?err:"accepted");
    s.nports=1; pair[0]=(mk_fdtd_auto_line){.start={0.003,0.006,0.002},.end={0.007,0.006,0.002},.resistance=50};
    err=mk_fdtd_auto_build(&p,&s,1);
    CHECK(err && strstr(err,"sheet edge") && p.axis[0]==before,"port inside a conducting sheet: %s, expected rejection",err?err:"accepted");
    s.nshapes=0; s.nports=0; s.nprobes=0; s.fmax=2e6; s.fmin=1e6;
    err=mk_fdtd_auto_build(&p,&s,1);
    CHECK(err && strstr(err,"half wavelength") && p.axis[0]==before,"electrically short closed box: %s, prior grid preserved %d",
          err?err:"accepted",p.axis[0]==before);
    mk_fdtd_auto_free(&p); mk_fdtd_free(&state);
}

static void local_wavelength(void)
{
    mk_fdtd_auto_material m[2]={{.eps_r=1,.mu_r=1},{.eps_r=16,.mu_r=1}};
    mk_fdtd_auto_shape solid={.kind=MK_FDTD_AUTO_BOX,.material=1,.lo={0,0,0},.hi={0.2,0.04,0.04}};
    mk_fdtd_auto_scene s={.materials=m,.nmaterials=2,.shapes=&solid,.nshapes=1,.bounded=1,.lo={0,0,0},.hi={0.6,0.04,0.04},
                          .fmin=0.5e9,.fmax=1e9,.phase_error=0.025};
    mk_fdtd_auto p={0}; const char *err=mk_fdtd_auto_build(&p,&s,1);
    CHECK(!err,"projected dielectric grid: %s expected success",err?err:"success"); if (err) return;
    double in=0,out=0;
    for (int j=0;j<p.cfg.n[0];++j) {
        double d=p.cfg.spacing[0][j];
        if (p.axis[0][j]<0.2) in=fmax(in,d); else out=fmax(out,d);
    }
    double cap=MK_FDTD_C0/(s.fmax*4*p.cells_per_wave);
    CHECK(in<=cap*(1+1e-12) && out>1.1*in,"local wavelength: loaded maximum %.7g m <= %.7g, air %.7g m > 1.1 times loaded",in,cap,out);
    mk_fdtd_auto_free(&p);
}

/* The same box in open air at the origin and 1 and 10 m from it. */
static void moved_scene(void)
{
    int built[3]={0,0,0};
    for (int o=0;o<3;++o) for (int i=0;i<60;++i) {
        double off=(double[]){0,1,10}[o];
        mk_fdtd_auto_material m[2]={{.eps_r=1,.mu_r=1},{.eps_r=1.5+0.1*i,.mu_r=1}};
        mk_fdtd_auto_shape box={.kind=MK_FDTD_AUTO_BOX,.material=1};
        for (int a=0;a<3;++a) {
            box.lo[a]=off+1e-3*(10+i%(7+a));
            box.hi[a]=off+1e-3*(10+i%(7+a)+4+i%(11+a));
        }
        mk_fdtd_auto_scene s={.materials=m,.nmaterials=2,.shapes=&box,.nshapes=1,.fmin=4e9,.fmax=6e9,.phase_error=0.02};
        mk_fdtd_auto p={0}; mk_fdtd state={0};
        if (!mk_fdtd_auto_build(&p,&s,1) && mk_fdtd_auto_init(&state,&p)) ++built[o];
        mk_fdtd_auto_free(&p); mk_fdtd_free(&state);
    }
    CHECK(built[0]==60 && built[1]==60 && built[2]==60,"a dielectric box in open air at 0, 1 and 10 m from the origin: %d, %d and %d of 60 sizes built",
          built[0],built[1],built[2]);
}

int main(int argc,char **argv)
{
    resolution();
    scene_test(argc==2 && strcmp(argv[1],"different-grid")==0);
    local_wavelength();
    moved_scene();
    return wrong;
}
