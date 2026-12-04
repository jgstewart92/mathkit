/* Annular field launch, reciprocal load, impedance and phase on a made cable. */
#include "fdtd_ring_case.h"
#include "t.h"

int main(void)
{
    mk_xsec xs={0}; ring_line l={0}; ring_measure m={0};
    int ok=ring_drawing(&xs) && ring_open(&l,&xs,2,0.0);
    double formal=mk_tline_coax(RING_A,RING_B,RING_ER);
    mk_fdtd_ring *r=l.ends;
    double zgrid=r->grid_z,zphysical=r->section.z.v;
    CHECK(ok && r->section.z.hi>r->section.z.lo && r->section.z.lo<formal && formal<r->section.z.hi &&
          fabs(zphysical/formal-1)<.012,"cross-section impedance %.4f ohm in [%.4f, %.4f], circular reference %.4f",
          zphysical,r->section.z.lo,r->section.z.hi,formal);
    ok=ok && ring_measure_line(&l,0,zphysical,&m);
    CHECK(ok && m.circuit<1e-10,"terminal midpoint voltage plus resistance times current recovers the applied pulse");
    CHECK(ok && cabs(m.s11)<.01 && fabs(cabs(m.s21)-1)<.01,"matched coax S11 %.3f dB, |S21| %.6f",20*log10(cabs(m.s11)),cabs(m.s21));
    double dz=(RING_L/2)*RING_DZ,w=2*T_PI*RING_F;
    double delay=-carg(m.i[1]/m.i[0])/(w*dz);
    CHECK(ok && fabs(delay*MK_FDTD_C0/sqrt(RING_ER)-1)<.02,
          "field delay %.5f ps/mm, closed form %.5f ps/mm",delay*1e9,sqrt(RING_ER)/MK_FDTD_C0*1e9);
    CHECK(ok && cabs(m.z/zgrid-1.0)<.015 && cabs(m.z/formal-1.0)<.12,
          "annular E/H impedance %.4f ohm, grid %.4f, circular cable %.4f",creal(m.z),zgrid,formal);
    CHECK(ok && cabs(m.shifted-1.0)<.015,"removing both feed lengths leaves a zero-length through, |S21-1| %.4g",cabs(m.shifted-1.0));
    mk_fdtd_ring_terminal overlap[2]={{.port=r,.resistance=20},{.port=r,.resistance=30,.current=17}};
    uint64_t before=l.state.steps;
    CHECK(ok && !mk_fdtd_ring_step(&l.state,overlap,2) && l.state.steps==before && overlap[1].current==17,
          "coincident terminal planes refuse before advancing any field or output");
    mk_fdtd_ring_wave d={.v=10,.i=.4,.ohms=25},h={.v=10,.i=-.1,.ohms=100};
    double complex answer=0;
    CHECK(mk_fdtd_ring_s(d,h,&answer) && cabs(answer-.5)<1e-14,"unequal real power-wave reference resistances");
    d.i=-.4; answer=71;
    CHECK(!mk_fdtd_ring_s(d,h,&answer) && answer==71,"zero incident spectrum preserves the prior S parameter");
    ring_clear(&l); mk_xsec_free(&xs); return wrong;
}
