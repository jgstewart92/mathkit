/* A port constructed on a graded cross section from a mesh generator. */
#include "fdtd_ring_case.h"
#include "fdtd_solid_shapes.h"
#include "t.h"

int main(void)
{
    solid wire={0},tube={0}; double end=2e-3;
    solid_ring(&wire,24,0,RING_A,0,0,0,end,0.0);
    solid_ring(&tube,24,RING_B,1.15*RING_B,0,0,0,end,0.0);
    mk_fdtd_auto_shape shape[2]={SOLID_SHAPE(&wire,1,0),SOLID_SHAPE(&tube,2,0)};
    mk_fdtd_auto_material media[3]={{.eps_r=RING_ER,.mu_r=1},{.eps_r=1,.sigma=2e5,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_scene scene={.materials=media,.nmaterials=3,.shapes=shape,.nshapes=2,.fmin=RING_F/4,.fmax=4*RING_F,
        .phase_error=.02,.bounded=1,.lo={-.0043,-.0043,0},.hi={.0043,.0043,.002},
        .face={MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PMC,MK_FDTD_PMC},
        .cells_part=2,.cells_slot=-1,.min_cell={.00018,.00018,.0005},.plain_edges=1,.max_cells=200000};
    mk_fdtd_auto p={0}; mk_fdtd s={0}; mk_xsec xs={0}; mk_fdtd_ring r={0};
    const char *err=mk_fdtd_auto_build(&p,&scene,1);
    double center[2]={0,0},ground[2]={1.075*RING_B,0};
    int ok=!err && ring_drawing(&xs) && mk_fdtd_auto_metal_init(&s,&p,&scene,16) && s.metal_.ctx &&
        mk_fdtd_auto_ring(&r,&s,&p,2,end,center,ground,&xs,0);
    mk_fdtd_ring_terminal t={.port=&r,.source=1,.resistance=r.section.z.v};
    ok=ok && mk_fdtd_ring_step(&s,&t,1);
    CHECK(ok && t.voltage>0 && t.current>0 && fabs(t.voltage+t.resistance*t.current-1.0)<1e-11,
          "automatic mesh of two closed cable surfaces drives the annulus, %zu cells and %zu active port edges%s%s",
          p.cells,r.count,err?", ":"",err?err:"");
    mk_fdtd_ring_free(&r); mk_fdtd_free(&s); mk_fdtd_auto_free(&p); mk_xsec_free(&xs); return wrong;
}
