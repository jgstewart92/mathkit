/* Difference of two field transmissions on identical meshes. Only the inner
   surface conductance changes. For a round center, Rs |H_t|^2 integrated
   around its circumference gives alpha=Rs/(4 pi a Z) when the skin depth is
   small relative to the wire radius. */
#include "fdtd_ring_case.h"
#include "t.h"

int main(void)
{
    mk_xsec xs={0}; ring_measure m[2]={{0}};
    const double sigma=2e5, z=mk_tline_coax(RING_A,RING_B,RING_ER);
    int ok=ring_drawing(&xs);
    for (int j=0;j<2;++j) {
        ring_line l={0};
        ok=ok && ring_open(&l,&xs,2,j?sigma:0.0) && ring_measure_line(&l,0,l.ends[0].grid_z,m+j);
        ring_clear(&l);
    }
    double forward[2];
    for (int j=0;j<2;++j) forward[j]=cabs((m[j].v[1]+z*m[j].i[1])/(m[j].v[0]+z*m[j].i[0]));
    double length=RING_L*RING_DZ;
    double terminal=-log(cabs(m[1].s21/m[0].s21))/length;
    double field=-log(forward[1]/forward[0])/(.5*length);
    double ref=mk_tline_surface_resistance(RING_F,sigma)/(4*T_PI*RING_A*z);
    CHECK(ok && fabs(field/ref-1)<.35 && fabs(terminal/ref-1)<.35 && fabs(terminal-field)<.1*ref,
          "center conductor loss from two interior field probes %.5f Np/m, terminals %.5f, round wire %.5f",field,terminal,ref);
    mk_xsec_free(&xs); return wrong;
}
