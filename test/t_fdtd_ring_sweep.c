/* Full graded-mesh scattering experiment with a lossy center and a foil
   return. The drawing contains a dielectric disk and a wire; the disk's outer
   surface carries the shield. Its material thickness is absent from the mesh. */
#include "fdtd_ring_case.h"
#include "fdtd_solid_shapes.h"
#include "../include/mk_fdtd_ring_scatter.h"
#include "../include/mk_fdtd_shield.h"
#include "t.h"

typedef struct {
    const mk_fdtd_auto_scene *scene;
    const mk_fdtd_auto_shape *envelope;
    mk_fdtd_shield_law law[3];
} cable_setup;

static int start(mk_fdtd *s,const mk_fdtd_auto *p,void *context)
{
    const cable_setup *c=context;
    return mk_fdtd_auto_metal_init(s,p,c->scene,12) &&
           mk_fdtd_auto_shield(s,p,c->envelope,c->law,6);
}

int main(void)
{
    solid wire={0},disk={0}; const double length=.002,f=3.5e9;
    solid_ring(&wire,24,0,RING_A,0,0,0,length,0);
    solid_ring(&disk,24,0,RING_B,0,0,0,length,0);
    mk_fdtd_auto_shape shapes[2]={SOLID_SHAPE(&wire,1,1),SOLID_SHAPE(&disk,2,0)};
    mk_fdtd_auto_material media[3]={{.eps_r=RING_ER,.mu_r=1},{.eps_r=1,.sigma=2e5,.mu_r=1},{.eps_r=RING_ER,.mu_r=1}};
    mk_fdtd_auto_scene scene={.materials=media,.nmaterials=3,.shapes=shapes,.nshapes=2,.fmin=2.5e9,.fmax=5e9,.phase_error=.02,
        .bounded=1,.lo={-.0043,-.0043,0},.hi={.0043,.0043,.002},.face={0,0,0,0,MK_FDTD_PMC,MK_FDTD_PMC},
        .cells_part=4,.cells_slot=-1,.min_cell={.00025,.00025,.0005},.plain_edges=1,.max_cells=100000};
    mk_fdtd_auto p={0}; mk_fdtd sample={0}; mk_xsec xs={0};
    cable_setup c={.scene=&scene,.envelope=shapes+1};
    int setup=mk_fdtd_shield_foil(c.law,5e-6,4e6,1);
    c.law[1]=c.law[2]=c.law[0];
    const char *err=mk_fdtd_auto_build(&p,&scene,1);
    setup=setup && !err && ring_drawing(&xs) && start(&sample,&p,&c);
    double ground[2]={0}; int found=0;
    /* A return seed is a vertex on a tangential sheet edge of the plan. */
    if (setup) for (int j=0;j<sample.n[1] && !found;++j) if (p.axis[1][j]<=0 && p.axis[1][j+1]>0)
        for (int i=0;i<=sample.n[0] && !found;++i) if (p.axis[0][i]>0) {
            int q[3]={i,j,0}; double v;
            if (mk_fdtd_shield_field(&sample,1,q,1,&v)) { ground[0]=p.axis[0][i]; ground[1]=p.axis[1][j]; found=1; }
        }
    mk_fdtd_free(&sample);
    mk_fdtd_ring_spec ends[2]={{.section=&xs,.axis=2,.ground={ground[0],ground[1]},.length=.25*length},
                                {.section=&xs,.axis=2,.plane=length,.ground={ground[0],ground[1]},.length=.75*length}};
    double complex S[4]={0}; mk_fdtd_auto_record rec={0};
    if (setup && found) err=mk_fdtd_auto_ring_scatter(&p,ends,2,&f,1,scene.fmin,scene.fmax,
                (mk_fdtd_auto_stop){.max_steps=5000,.energy_db=20},start,&c,S,&rec);
    else if (!err) err="missing foil return or cold state";
    CHECK(!err && rec.steps>1 && cabs(S[1]-1.0)<.07 && cabs(S[1]-S[2])<1e-6 && cabs(S[0])<.08 && cabs(S[3])<.08,
          "finite inner metal and foil return, both launches de-embedded: |S21-1| %.4g, |S12| %.6f, %zu cells%s%s",
          cabs(S[1]-1.0),cabs(S[2]),p.cells,err?", ":"",err?err:"");
    double complex guard[4]={3,4,5,6}; rec=(mk_fdtd_auto_record){.steps=97};
    err=mk_fdtd_auto_ring_scatter(&p,ends,2,&f,1,scene.fmin,scene.fmax,
                (mk_fdtd_auto_stop){.max_steps=1,.energy_db=20},start,&c,guard,&rec);
    CHECK(err && strstr(err,"step budget") && guard[0]==3 && guard[1]==4 && guard[2]==5 && guard[3]==6 && rec.steps==97,
          "an incomplete field decay preserves the entire spectrum and the run record");
    mk_xsec_free(&xs); mk_fdtd_auto_free(&p); return wrong;
}
