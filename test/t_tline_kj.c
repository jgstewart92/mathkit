/* Independent decimal evaluations of the dispersion fit, exact limits and
   the propagation constant of two parallel dielectric capacitors. */
#include "../include/mk_tline.h"
#include "t.h"

int main(void)
{
    /* Synthetic widths, permittivities, GHz cm, DC permittivities, and
       Eq. (1) evaluated to 80 decimal places with the coefficients of Eq. (2). */
    static const double cases[][5] = {
        {2.0, 4.0, 0.30, 3.10, 3.1289781306512708},
        {0.125, 17.0, 3.70, 9.0, 13.603831567300242},
        {10.0, 2.2, 0.12, 2.03, 2.0338567038908163},
        {100.0, 20.0, 3.00, 18.0, 19.987372057333214}
    };
    const double h = 0.001;
    int ok = 1;
    for (unsigned i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
        const double *v = cases[i];
        const double got = mk_tline_microstrip_kj(v[0]*h, h, v[1], v[2]*1e10, v[3]);
        if (!(fabs(got - v[4]) <= 4.0*DBL_EPSILON*v[4])) ok = 0;
    }
    CHECK(ok, "Kirschning-Jansen permittivity at four specified widths and frequencies");

    CHECK(mk_tline_microstrip_kj(0.002, h, 4.0, 0.0, 3.125) == 3.125 &&
          mk_tline_microstrip_kj(0.002, h, 1.0, 3e9, 1.0) == 1.0,
          "the supplied DC permittivity and the all-air phase velocity are exact");

    CHECK(isnan(mk_tline_microstrip_kj(0.09*h, h, 4.0, 1e9, 3.0)) &&
          isnan(mk_tline_microstrip_kj(101.0*h, h, 4.0, 1e9, 3.0)) &&
          isnan(mk_tline_microstrip_kj(h, h, 20.01, 1e9, 3.0)) &&
          isnan(mk_tline_microstrip_kj(h, h, 4.0, 40e9, 3.0)) &&
          isnan(mk_tline_microstrip_kj(h, h, 4.0, 0.0, 4.1)) &&
          isnan(mk_tline_microstrip_kj(h, h, 4.0, 0.0, (double)NAN)) &&
          isnan(mk_tline_microstrip_kj(h, 0.0, 4.0, 1e9, 3.0)),
          "the dispersion fit refuses invalid geometry, frequency, or permittivity");

    /* Synthetic parallel plates, air and lossy dielectric side by side.
       Their complex capacitances add. For z=x-iy, -Im(sqrt(z))=y/(2*Re(sqrt(z))). */
    ok = 1;
    for (int i = 0; i <= 4; ++i) {
        const double q = 0.25*i, tangent = 1e-6, er = 5.0, f = 5e9;
        const double x = (1.0-q) + q*er, y = q*er*tangent;
        const double re = sqrt(0.5*(hypot(x,y)+x));
        const double want = (T_PI*f/299792458.0)*y/re;
        const double got = mk_tline_dielectric_loss_at(er,x,f,tangent);
        if (!(fabs(got-want) <= 2e-13*want)) ok = 0;
    }
    CHECK(ok, "substrate loss agrees with the complex index at five known filling fractions");

    const double loss = mk_tline_dielectric_loss_at(4.0,3.0,5e9,0.01);
    CHECK(loss > 0.0 && mk_tline_dielectric_loss_at(4.0,3.0,5e9,0.02) == 2.0*loss &&
          mk_tline_dielectric_loss_at(4.0,3.0,5e9,0.0) == 0.0 &&
          mk_tline_dielectric_loss_at(1.0,1.0,5e9,0.0) == 0.0 &&
          mk_tline_dielectric_loss_at(1.0,1.0,0.0,0.01) == 0.0 &&
          mk_tline_dielectric_loss_at(4.0,3.0,0.0,0.01) == 0.0,
          "attenuation is zero at DC or zero loss tangent and linear for weak loss");
    CHECK(isnan(mk_tline_dielectric_loss_at(4.0,3.0,5e9,-0.01)) &&
          isnan(mk_tline_dielectric_loss_at(4.0,3.0,5e9,(double)INFINITY)) &&
          isnan(mk_tline_dielectric_loss_at(4.0,3.0,5e9,(double)NAN)) &&
          isnan(mk_tline_dielectric_loss_at(4.0,4.1,5e9,0.01)) &&
          isnan(mk_tline_dielectric_loss_at(1.0,1.0,5e9,0.01)),
          "substrate loss refuses invalid permittivity or tangent and undetermined filling");
    return wrong;
}
