/* Exact synthetic two-line standards, including unequal left and right fixtures. */
#include "../include/mk_net.h"
#include "t.h"

/* Series impedance on the left and shunt admittance on the right of a
   mismatched line; all impedances normalized to the same real reference. */
static void fixture(double complex gamma, double len, double w, double complex s[4])
{
    double complex z = 0.15 + (double complex)I*(0.27*w);
    double complex y = 0.07 + (double complex)I*(0.16*w);
    double complex ch = ccosh(gamma*len), sh = csinh(gamma*len);
    double complex b = 1.32*sh, c = sh/1.32;
    double complex d = ch, a = ch+b*y;
    c += d*y;
    a += z*c;
    b += z*d;
    double complex den = a+b+c+d;
    s[0] = (a+b-c-d)/den;
    s[1] = 2/den;
    s[2] = 2/den;
    s[3] = (-a+b-c+d)/den;
}

static void line_pairs(void)
{
    int recovered = 0, ripple = 0;
    for (int k = 1; k <= 500; ++k) {
        double w = 0.01*k;
        double complex g = 0.1*sqrt(w) + (double complex)I*(38.0*w);
        double complex ss[4], sl[4], exact = cexp(-0.1*g);
        fixture(g,0.1,w,ss);
        fixture(g,0.2,w,sl);
        mk_net_two_line_result r;
        if (!mk_net_two_line(ss,sl,0.1,1.001*g+0.02,&r) &&
            cabs((r.gamma-g)*0.1) <= 2e-12 && cabs(r.factor-exact) <= 2e-12 &&
            cabs(r.inverse_factor-exact) <= 2e-12) ++recovered;
        if (cabs(sl[2]/ss[2]-exact) > 0.02) ++ripple;
    }
    CHECK(recovered == 500 && ripple > 0,
          "unequal series and shunt fixtures removed on %d/500 lines, plain transmission ratio differs by >0.02 on some", recovered);
}

static void estimates(void)
{
    const double complex s[4] = {0,1,1,0};
    double complex a = 0.82*cexp(-(double complex)I*0.61);
    double complex b = 0.71*cexp(-(double complex)I*0.69);
    double complex m[4] = {0,b,a,0};
    mk_net_two_line_result r = {0};
    const double len = 0.125;
    double complex want = -clog((a+b)/2)/len;
    int ok = !mk_net_two_line(s,m,len,want+0.1,&r);
    CHECK(ok && cabs(r.factor-b) < 2e-14 && cabs(r.inverse_factor-a) < 2e-14,
          "separate transmission estimates on a matched two-port with unequal S12 and S21");
    CHECK(ok && cabs(r.gamma-want) < 2e-13,
          "logarithm of the two transmission estimates' arithmetic mean divided by 0.125 m");

    double complex g = 0.14 + (double complex)I*43.5;
    m[1] = m[2] = cexp(-0.5*g);
    CHECK(!mk_net_two_line(s,m,0.5,g+0.1,&r) && cabs(r.gamma-g) < 1e-13,
          "phase hint recovers 21.75 rad across more than three complete turns");
    g = -0.72 + (double complex)I*0.48;
    m[1] = m[2] = cexp(-g);
    CHECK(!mk_net_two_line(s,m,1,g+0.1,&r) && cabs(r.gamma-g) < 1e-13,
          "gain and phase hint selects the growing traveling wave");
    g = 0.17 - (double complex)I*26.4;
    m[1] = m[2] = cexp(-g);
    CHECK(!mk_net_two_line(s,m,1,g+0.1,&r) && cabs(r.gamma-g) < 1e-13,
          "negative phase hint selects the signed phase constant across four turns");
}

static void magnitudes(void)
{
    double complex s[4] = {0,1,1,0};
    double complex t = 1e-80*cexp(-(double complex)I*0.64);
    double complex m[4] = {0,t,t,0};
    double complex g = -clog(t);
    mk_net_two_line_result r = {0};
    CHECK(!mk_net_two_line(s,m,1,g,&r) && cabs(r.factor/t-1) < 2e-13 &&
          cabs(r.gamma-g) < 2e-13, "weak 1e-80 transmission retains its magnitude and phase");
    int ok = 0;
    for (int ex = -800; ex <= 800; ex += 1600) {
        double k = scalbn(1.0,ex);
        s[1] = s[2] = k;
        m[1] = m[2] = k*(0.6-(double complex)I*0.35);
        g = -clog(0.6-(double complex)I*0.35);
        ok += !mk_net_two_line(s,m,1,g,&r) && cabs(r.gamma-g) < 2e-13;
    }
    CHECK(ok == 2,"length-independent matched gain 2^(-800) and 2^800 cancels in %d/2 cases",ok);
}

static void refused(void)
{
    const double complex s[4] = {0,1,1,0};
    double complex m[4] = {0,0.5,0.5,0};
    mk_net_two_line_result r = {13,17,19}, saved = r;
    int rc = mk_net_two_line(s,m,1,log(2.0)+(double complex)I*T_PI,&r);
    CHECK(rc == -1 && !memcmp(&r,&saved,sizeof r),"equally near logarithm branches refuse and preserve output");
    m[1] = m[2] = (double complex)I;
    rc = mk_net_two_line(s,m,1,0,&r);
    CHECK(rc == -1 && !memcmp(&r,&saved,sizeof r),"equally near traveling-wave directions refuse and preserve output");
    double complex g = 1e-12 + (double complex)I*(T_PI+1e-10);
    m[1] = m[2] = cexp(-g);
    rc = mk_net_two_line(s,m,1,g,&r);
    CHECK(rc == -1 && !memcmp(&r,&saved,sizeof r),"unresolved near-half-wave pair refuses and preserves output");

    int count = 0;
    m[1] = m[2] = 0.5;
    count += mk_net_two_line(NULL,m,1,1,&r) == -1;
    count += mk_net_two_line(s,NULL,1,1,&r) == -1;
    count += mk_net_two_line(s,m,1,1,NULL) == -1;
    count += mk_net_two_line(s,m,0,1,&r) == -1;
    count += mk_net_two_line(s,m,-1,1,&r) == -1;
    count += mk_net_two_line(s,m,(double)INFINITY,1,&r) == -1;
    count += mk_net_two_line(s,m,1,(double)NAN,&r) == -1;
    m[1] = 0;
    count += mk_net_two_line(s,m,1,1,&r) == -1;
    m[1] = 0.5; m[3] = (double)INFINITY;
    count += mk_net_two_line(s,m,1,1,&r) == -1;
    CHECK(count == 9 && !memcmp(&r,&saved,sizeof r),"invalid inputs refused %d/9 with output preserved",count);
}

int main(void)
{
    line_pairs();
    estimates();
    magnitudes();
    refused();
    return wrong;
}
