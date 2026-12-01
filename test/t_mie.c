/* PEC sphere. The finite-size references use a Frobenius series for j,
   the finite exponential polynomial for h^(2), and Rodrigues' formula
   for P_n, evaluated independently to 150 decimal digits. */
#include "../include/mk_mie.h"
#include <stddef.h>
#include "t.h"

static void amplitudes(void)
{
    static const double ref[][6] = {
        {0.125, 0.375, 0.00000280077204600456073, 0.00160152462754688147,
                       0.00000158657925819025545, -0.000234151913705268765},
        {1, -1, 0.368297814530555241, 0.879629669534254931, -0.368297814530555241, -0.879629669534254931},
        {3, 0, -1.54324872237759740, 0.341709277284312852, 0.743471821969972621, -0.253543364214815078},
        {5, -0.25, 2.65039968585790913, 0.384282526691665097, -2.36784562802486119, -1.17571893410463087},
        {20, 1, 203.297434067050612, -0.00938599621878952621, 203.297434067050612, -0.00938599621878952621},
        {40, -0.625, 2.69435467265288532, 19.8240533771754567, -2.64247406840419215, -19.9423195390197127},
        {2.743707269992269, 0.5, 0.624108718796544752, 1.89519078874995300,
                                1.03230530566801103, -2.56485261856655086}
    };
    for (size_t i = 0; i < sizeof ref / sizeof ref[0]; ++i) {
        double x = ref[i][0], mu = ref[i][1];
        double complex a = 0, b = 0, unit = (double complex)I;
        int status = mk_mie_pec_amplitude(x, acos(mu), &a, &b);
        double complex r1 = ref[i][2] + unit * ref[i][3], r2 = ref[i][4] + unit * ref[i][5];
        double err = fmax(cabs(a - r1), cabs(b - r2)) / fmax(cabs(r1), cabs(r2));
        CHECK(!status && err <= 5e-13, "PEC amplitudes at ka %.8g, cos(theta) %.4g: relative error %.8g <= 5e-13", x, mu, err);
    }
}

static void angular_power(void)
{
    const int nodes = 48;
    double x = 5.0, integral = 0;
    double complex a = 0, b = 0;
    int status = 0;
    for (int j = 0; j < nodes && !status; ++j) {
        double theta = T_PI * (j + 0.5) / nodes, w = 1.0;
        /* Integrate the even cosine components using
           integral_0^pi cos(2m*theta) sin(theta) dtheta = 2/(1-4m^2). */
        for (int m = 1; 2*m < nodes; ++m) w += 2.0 * cos(2*m*theta) / (1.0-4.0*m*m);
        status = mk_mie_pec_amplitude(x, theta, &a, &b);
        integral += 2.0*w/nodes * (creal(a * conj(a)) + creal(b * conj(b)));
    }
    status |= mk_mie_pec_amplitude(x, 0, &a, &b);
    double residual = fabs(integral / (4.0 * creal(a)) - 1.0);
    CHECK(!status && residual <= 5e-13, "lossless sphere optical theorem, relative power residual %.8g <= 5e-13", residual);
}

static void cross_sections(void)
{
    const double mu = 0.375, u = 1.0 - 0.5 * mu, v = mu - 0.5;
    /* x = 2^-373. The unscaled amplitudes round to zero, while
       radius*x^2 = 2^-125 gives a representable dimensional return. */
    const double k = 0x1p-994, radius = 0x1p621, nominal = 4 * T_PI * 0x1p-250;
    double a = 0, b = 0;
    int status = mk_mie_pec(k, radius, acos(mu), &a, &b);
    double err = fmax(fabs(a / (nominal*u*u) - 1.0), fabs(b / (nominal*v*v) - 1.0));
    CHECK(!status && err <= 2e-14, "Rayleigh electric and magnetic dipoles, relative RCS error %.8g <= 2e-14", err);

    /* The two finite-size areas use the independent amplitudes above. */
    status = mk_mie_pec(2.0, 2.5, acos(-0.25), &a, &b);
    double ref1 = T_PI * (2.65039968585790913 * 2.65039968585790913 + 0.384282526691665097 * 0.384282526691665097);
    double ref2 = T_PI * (2.36784562802486119 * 2.36784562802486119 + 1.17571893410463087 * 1.17571893410463087);
    err = fmax(fabs(a / ref1 - 1.0), fabs(b / ref2 - 1.0));
    CHECK(!status && err <= 5e-13, "bistatic cross sections in square metres, relative error %.8g <= 5e-13", err);
}

static void domain(void)
{
    double complex a = 19, b = 23;
    double u = 19, v = 23;
    int rc = mk_mie_pec_amplitude(0, 1, &a, &b) | mk_mie_pec(0, 3, 1, &u, &v);
    double error = cabs(a) + cabs(b) + fabs(u) + fabs(v);
    CHECK(!rc && error == 0, "static limit, error %.8g == 0", error);

    a = 19; b = 23; u = 19; v = 23;
    int accepted = !mk_mie_pec_amplitude(1, -0.2, &a, &b) + !mk_mie_pec_amplitude(-1, 1, &a, &b)
                 + !mk_mie_pec_amplitude(INT_MAX, 1, &a, &b) + !mk_mie_pec_amplitude(1, 1, &a, &a)
                 + !mk_mie_pec_amplitude(1, 1, NULL, &b) + !mk_mie_pec(1, -1, 1, &u, &v)
                 + !mk_mie_pec(-1, 1, 1, &u, &v) + !mk_mie_pec(1, 1, 4, &u, &v)
                 + !mk_mie_pec(1, 1, (double)NAN, &u, &v) + !mk_mie_pec(1, 1, 1, &u, &u)
                 + !mk_mie_pec(1, 1, 1, &u, NULL) + !mk_mie_pec((double)INFINITY, 1, 1, &u, &v);
    CHECK(!accepted && a == 19 && b == 23 && u == 19 && v == 23,
          "invalid sizes, angles and outputs: %d accepted of 12, expected 0; sentinels %.0f %.0f %.0f %.0f expected 19 23 19 23",
          accepted, creal(a), creal(b), u, v);

    u = 19; v = 23;
    rc = mk_mie_pec(0x1p-990, 0x1p990, T_PI, &u, &v);
    CHECK(rc == -1 && u == 19 && v == 23, "unrepresentable RCS: status %d expected -1, outputs %.0f %.0f expected 19 23", rc, u, v);
}

int main(void)
{
    amplitudes();
    angular_power();
    cross_sections();
    domain();
    return wrong;
}
