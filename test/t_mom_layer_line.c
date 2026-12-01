/* Boxed strip capacitance, the exact sheet stripline and open microstrip fits. */
#include "../include/mk_mom_layer_line.h"
#include "../include/mk_tline.h"
#include "t.h"

static const double eps0 = 8.8541878188e-12;

/* Direct sine projections of the first two charged pulses; inversion of a
   symmetric 2-by-2 matrix at one volt gives its normalized total charge. */
static double two_pulses(int cells, int first, int modes, double below, double above)
{
    double v[3] = {0.0,0.0,0.0};
    for (int m = 1; m <= modes; ++m) {
        const double k = m*T_PI, dx = 1.0/cells;
        const double one = (cos(k*first*dx)-cos(k*(first+1)*dx))/(k*dx);
        const double two = (cos(k*(first+1)*dx)-cos(k*(first+2)*dx))/(k*dx);
        const double g = 2.0/(k*(below/tanh(k*0.19)+above/tanh(k*0.37)));
        v[0] += g*one*one; v[1] += g*one*two; v[2] += g*two*two;
    }
    return (v[0]+v[2]-2.0*v[1])/(v[0]*v[2]-v[1]*v[1]);
}

static void exact_discrete(void)
{
    const double h[] = {0.19,0.37}, e[] = {3.5,1.25};
    mk_mom_layer_line_result r = {0};
    const int n = 67, first = 4, modes = 673;
    int ok = mk_mom_layer_line(2,h,e,1,1.0,n,first,2,modes,&r);
    const double q = two_pulses(n,first,modes,e[0],e[1]);
    const double q0 = two_pulses(n,first,modes,1.0,1.0);
    const double err = fmax(fabs(r.capacitance/(eps0*q)-1.0),
                            fabs(r.vacuum_capacitance/(eps0*q0)-1.0));
    CHECK(ok && err < 2e-12,"two off-center pulses, filled and vacuum, direct sine sum relative error %.12g < 2e-12",err);

    const double hs[] = {0.06,0.13,0.16,0.09,0.12}, es[] = {3.5,3.5,1.25,1.25,1.25};
    mk_mom_layer_line_result s = {0};
    ok = ok && mk_mom_layer_line(5,hs,es,2,1.0,n,first,2,modes,&s);
    const double split = fabs(s.capacitance/(eps0*q)-1.0);
    CHECK(ok && split < 2e-12,"five layers with continuous material across three interfaces, direct capacitance relative error %.12g < 2e-12",split);

    const double eh[] = {1e12,1e12}, hh[] = {0.31,0.17};
    const int scaled = mk_mom_layer_line(2,hh,eh,1,1.0,n,6,7,700,&s);
    const double ratio = fabs(s.eps_eff/eh[0]-1.0);
    CHECK(scaled && ratio < 2e-12,"homogeneous dielectric scaling on a prime grid, relative capacitance-ratio error %.12g < 2e-12",ratio);

    const int wall = mk_mom_layer_line(2,h,e,1,1.0,n,0,2,modes,&s);
    const int rank = mk_mom_layer_line(2,h,e,1,1.0,n,first,2,1,&s);
    CHECK(wall+rank == 0,"contact with a grounded sidewall or insufficient Fourier rank, accepted %d of 2 = 0",wall+rank);
}

static mk_mom_layer_line_result line(int micro, int n)
{
    const double h[] = {micro ? 1.0 : 0.5, micro ? 32.0 : 0.5};
    const double e[] = {4.0,micro ? 1.0 : 4.0};
    const double a = micro ? 64.0 : 8.0;
    const int cells = 32*n;
    mk_mom_layer_line_result result = {(double)NAN,(double)NAN,(double)NAN,(double)NAN};
    (void)mk_mom_layer_line(2,h,e,1,a,cells,(cells-n)/2,n,16*cells,&result);
    return result;
}

static void refinement(void)
{
    mk_mom_layer_line_result strip[4], micro[4];
    const int panels[] = {8,16,32,64};
    for (int i = 0; i < 4; ++i) {
        strip[i] = line(0,panels[i]);
        micro[i] = line(1,panels[i]);
    }
    const double exact = mk_tline_stripline_sheet(0.25,1.0,4.0);
    double error[4];
    for (int i = 0; i < 4; ++i) error[i] = fabs(strip[i].z0/exact-1.0);
    const double order = log(error[2]/error[3])/log(2.0);
    CHECK(error[3] < 0.005 && error[0] > error[1] && error[1] > error[2] && order > 0.0,
          "centered strip, 8-64 pulses, Z %.12g ohm versus %.12g, relative error %.12g < 0.005, last order %.9g > 0",strip[3].z0,exact,error[3],order);
    const double homogeneous = fabs(strip[3].eps_eff/4.0-1.0);
    CHECK(homogeneous < 2e-12,"homogeneous TEM permittivity %.12g versus 4, relative error %.12g < 2e-12",strip[3].eps_eff,homogeneous);

    double dz[3], de[3];
    for (int i = 0; i < 3; ++i) {
        dz[i] = fabs(micro[i].z0-micro[i+1].z0);
        de[i] = fabs(micro[i].eps_eff-micro[i+1].eps_eff);
    }
    const double zratio = dz[2]/dz[1], eratio = de[2]/de[1];
    const mk_tline_mode fit = mk_tline_microstrip(2.0,1.0,4.0);
    /* Hammerstad and Jensen (1980), Eqs. 1-5,8 at w/h=2, t=0. The
       effective permittivity is also the zero-frequency input to
       Kirschning and Jansen (1982), Eqs. 1-2, for which P(0)=0. */
    const double f = 6.0+(2.0*T_PI-6.0)*exp(-pow(30.666/2.0,0.7528));
    const double zh = log(f/2.0+sqrt(2.0))/(299792458.0*eps0*2.0*T_PI*sqrt(fit.eps_eff));
    CHECK(dz[0] > dz[1] && zratio > 0.0 && zratio < 1.0 && dz[2]/micro[3].z0 < 0.005,
          "microstrip Z %.12g ohm, Hammerstad-Jensen %.12g, Schneider hybrid %.12g, last change %.9g ohm, step ratio %.9g in (0,1), relative change %.9g < 0.005",micro[3].z0,zh,fit.z0,dz[2],zratio,dz[2]/micro[3].z0);
    CHECK(de[0] > de[1] && eratio > 0.0 && eratio < 1.0 && de[2]/micro[3].eps_eff < 0.005,
          "microstrip effective permittivity %.12g, Hammerstad-Jensen and Kirschning-Jansen at zero frequency %.12g, last change %.9g, step ratio %.9g in (0,1), relative change %.9g < 0.005",micro[3].eps_eff,fit.eps_eff,de[2],eratio,de[2]/micro[3].eps_eff);
}

int main(void)
{
    exact_discrete();
    refinement();
    return wrong;
}
