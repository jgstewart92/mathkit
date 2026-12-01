#include "../include/mk_vfit_model.h"
#include "t.h"

int main(void)
{
    enum { ni = 2, no = 3, ord = 3, n = ni*ord, entries = ni*no };
    const double complex ii = (double complex)I;
    double complex pole[ord] = {-2, -0.125+3.5*(double complex)I, -0.125-3.5*(double complex)I};
    double complex r[entries*ord], val[entries], rat[entries], lu[n*n], x[n*ni];
    double d[entries], e[entries], a[n*n], b[n*ni], c[no*n], ds[entries];
    int piv[n];
    mk_vfit_model m = {ord,no,ni,pole,r,d,e};
    for (int h = 0; h < entries; ++h) {
        r[h*ord] = 0.5-h*0.125;
        r[h*ord+1] = (h+1)*0.0625+(3-h)*0.125*ii;
        r[h*ord+2] = conj(r[h*ord+1]);
        d[h] = 0.0625*h;
        e[h] = (h-2)*0.03125;
    }
    double err = 0;
    for (int k = 0; k < 33; ++k) {
        double complex s = (k%3)*0.03125+ii*(k-16)*0.25;
        if (mk_vfit_eval(&m,s,val)) { err = HUGE_VAL; break; }
        double complex u = s+0.125;
        for (int h = 0; h < entries; ++h) {
            double complex rk = r[h*ord+1];
            double complex exact = d[h]+s*e[h]+r[h*ord]/(s+2)+
                (2*creal(rk)*u-7*cimag(rk))/(u*u+12.25);
            err = fmax(err,cabs(val[h]-exact));
        }
    }
    CHECK(err < 2e-13,"rectangular transfer with real and paired modes, D and E: %.9g < 2e-13",err);
    int status = mk_vfit_state(&m,a,b,c,ds);
    CHECK(status < 0,"nonzero slope cannot be realized by ordinary A,B,C,D: %d < 0",status);
    m.e = NULL;
    status = mk_vfit_state(&m,a,b,c,ds);
    err = status ? HUGE_VAL : 0;
    if (!status) for (int k = 0; k <= 28; ++k) {
        double complex s = ii*(k-14)*0.25;
        if (mk_vfit_state_eval(n,no,ni,a,b,c,ds,s,val,lu,x,piv) || mk_vfit_eval(&m,s,rat)) {
            err = HUGE_VAL; break;
        }
        for (int h = 0; h < entries; ++h) err = fmax(err,cabs(val[h]-rat[h]));
    }
    CHECK(err < 2e-13,"real state realization at both frequency signs: %.9g < 2e-13",err);
    int bad = 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < ni; ++j)
            bad += b[i*ni+j] != (i/ord == j && i%ord != 2);
    CHECK(!bad,"distinct input columns excite the corresponding states: %d == 0",bad);
    r[2] += ii;
    int valid = mk_vfit_valid(&m);
    CHECK(!valid,"incorrect conjugate residue rejected: valid %d == 0",valid);
    r[2] = conj(r[1]);
    pole[0] = 2;
    valid = mk_vfit_valid(&m);
    CHECK(!valid,"right half-plane pole rejected: valid %d == 0",valid);
    pole[0] = -2;
    int zeros = mk_vfit_eval(&m,-2,val) < 0;
    zeros += mk_vfit_state_eval(n,no,ni,a,b,c,ds,-2,val,lu,x,piv) < 0;
    CHECK(zeros == 2,"two singular evaluation forms refused: %d == 2",zeros);

    mk_vfit_model constant = {0,no,ni,NULL,NULL,d,NULL};
    status = mk_vfit_state(&constant,NULL,NULL,NULL,ds);
    status |= mk_vfit_state_eval(0,no,ni,NULL,NULL,NULL,ds,12*ii,val,NULL,NULL,NULL);
    err = status ? HUGE_VAL : 0;
    for (int h = 0; h < entries; ++h) err = fmax(err,cabs(val[h]-d[h]));
    CHECK(err == 0,"feedthrough-only system at zero state dimension: %.9g == 0",err);
    constant.d = NULL;
    status = mk_vfit_eval(&constant,0,val);
    err = status ? HUGE_VAL : 0;
    for (int h = 0; h < entries; ++h) err = fmax(err,cabs(val[h]));
    CHECK(err == 0,"zero model with optional arrays absent: %.9g == 0",err);

    int refused = 0;
    mk_vfit_model bad_size = {2,INT_MAX,3,pole,r,NULL,NULL};
    refused += !mk_vfit_valid(&bad_size);
    pole[2] += ii;
    refused += !mk_vfit_valid(&m);
    pole[2] = conj(pole[1]);
    r[0] += ii;
    refused += !mk_vfit_valid(&m);
    r[0] = creal(r[0]);
    d[0] = HUGE_VAL;
    refused += !mk_vfit_valid(&m);
    d[0] = 0;
    refused += mk_vfit_eval(&m,(double)NAN,val) < 0;
    refused += mk_vfit_state_eval(n,no,ni,a,b,c,d,0,val,NULL,x,piv) < 0;
    CHECK(refused == 6,"malformed dimensions, coefficients and buffers refused: %d == 6",refused);
    return wrong;
}
