#include "../include/mk_net.h"
#include "t.h"

enum { max_ports = 16, max_entries = max_ports*max_ports };

static double complex phasor(double re, double im)
{
    return re + (double complex)I*im;
}

static double error(double a, double complex z)
{
    double e = cabs(z);
    return isfinite(e) ? fmax(a, e) : (double)INFINITY;
}

static double difference(int n, const double complex *a, const double complex *b)
{
    double e = 0;
    for (int j = 0; j < n*n; ++j) e = error(e, a[j]-b[j]);
    return e;
}

static double complex random_z(void)
{
    double re = t_rand();
    double im = t_rand();
    return phasor(re, im);
}

/* Evaluate the defining terminal equations independently on an actual excitation. */
static double relation(int n, mk_net_basis basis, const double complex *m,
                       const double complex *v, const double complex *cur)
{
    double complex x[max_ports], y[max_ports];
    int h = n/2;
    for (int i = 0; i < n; ++i) {
        if (basis.kind == MK_NET_Z) {
            x[i] = cur[i]; y[i] = v[i];
        } else if (basis.kind == MK_NET_Y) {
            x[i] = v[i]; y[i] = cur[i];
        } else if (basis.kind == MK_NET_ABCD) {
            if (i < h) {
                x[i] = v[i+h]; x[i+h] = -cur[i+h];
                y[i] = v[i]; y[i+h] = cur[i];
            }
        } else {
            double complex z = basis.z0[i];
            double k = basis.wave == MK_NET_POWER ? 0.5/sqrt(fabs(creal(z))) : sqrt(creal(z))/(2.0*cabs(z));
            double complex ref_b = basis.wave == MK_NET_POWER ? conj(z) : z;
            double complex a = k*(v[i]+z*cur[i]), b = k*(v[i]-ref_b*cur[i]);
            if (basis.kind == MK_NET_S) { x[i] = a; y[i] = b; }
            else if (i < h) { y[i] = a; y[i+h] = b; }
            else { x[i-h] = b; x[i] = a; }
        }
    }
    double e = 0;
    for (int i = 0; i < n; ++i) {
        double complex d = -y[i];
        for (int j = 0; j < n; ++j) d += m[i*n+j]*x[j];
        e = error(e, d);
    }
    return e;
}

static void conversions(void)
{
    double worst = 0, residual = 0, power_renorm = 0, pseudo_renorm = 0;
    int cases = 0;
    for (int n = 1; n <= max_ports; ++n) {
        double complex za[max_ports], zb[max_ports], z[max_entries], first[10][max_entries];
        double complex via[max_entries], back[max_entries], v[max_ports], cur[max_ports];
        mk_net_basis basis[] = {
            {MK_NET_Z, MK_NET_POWER, NULL}, {MK_NET_Y, MK_NET_POWER, NULL},
            {MK_NET_S, MK_NET_POWER, za}, {MK_NET_S, MK_NET_PSEUDO, za},
            {MK_NET_S, MK_NET_POWER, zb}, {MK_NET_S, MK_NET_PSEUDO, zb},
            {MK_NET_ABCD, MK_NET_POWER, NULL}, {MK_NET_T, MK_NET_POWER, za},
            {MK_NET_T, MK_NET_PSEUDO, zb}
        };
        int count = n%2 ? 6 : 9;
        for (int trial = 0; trial < 3; ++trial) {
            for (int i = 0; i < n; ++i) {
                za[i] = 1.0 + 0.39*random_z(); zb[i] = 1.4 + 0.61*random_z();
                cur[i] = random_z();
                for (int j = 0; j < n; ++j) {
                    z[i*n+j] = 0.12/sqrt((double)n)*random_z();
                    if (i == j) z[i*n+j] += 1.15;
                    if (n%2 == 0 && abs(i-j) == n/2) z[i*n+j] += 0.63;
                }
            }
            for (int i = 0; i < n; ++i) {
                v[i] = 0;
                for (int j = 0; j < n; ++j) v[i] += z[i*n+j]*cur[j];
            }
            for (int k = 0; k < count; ++k) {
                if (mk_net_convert(n, basis[0], z, basis[k], first[k])) {
                    worst = residual = (double)INFINITY;
                    memset(first[k], 0, (size_t)n*n*sizeof *z);
                }
            }
            for (int i = 0; i < count; ++i) {
                for (int j = 0; j < count; ++j) {
                    ++cases;
                    if (mk_net_convert(n, basis[i], first[i], basis[j], via) ||
                        mk_net_convert(n, basis[j], via, basis[i], back)) {
                        worst = residual = (double)INFINITY;
                        continue;
                    }
                    worst = fmax(worst, difference(n, back, first[i]));
                    residual = fmax(residual, relation(n, basis[j], via, v, cur));
                    double d = difference(n, via, first[j]);
                    if (i == 2 && j == 4) power_renorm = fmax(power_renorm, d);
                    if (i == 3 && j == 5) pseudo_renorm = fmax(pseudo_renorm, d);
                }
            }
        }
    }
    CHECK(worst <= 1e-12 && cases == 2808,
          "all chart round trips at 1..16 ports (%d/2808), max absolute entry error %.17g <= 1e-12", cases, worst);
    CHECK(residual <= 1e-12, "chart equations on independently driven terminals, max residual %.17g <= 1e-12", residual);
    CHECK(power_renorm <= 1e-12, "unequal complex power references, renormalized S error %.17g <= 1e-12", power_renorm);
    CHECK(pseudo_renorm <= 1e-12, "unequal complex pseudo references, renormalized S error %.17g <= 1e-12", pseudo_renorm);
}

static void loads(void)
{
    double complex z = phasor(45,32), load = phasor(82,-9), sig = 0;
    mk_net_basis b = {MK_NET_Z,MK_NET_POWER,NULL}, p = {MK_NET_S,MK_NET_POWER,&z};
    mk_net_basis q = {MK_NET_S,MK_NET_PSEUDO,&z};
    double e = 0;
    if (mk_net_convert(1,b,&load,p,&sig)) e = (double)INFINITY;
    e = error(e, sig-(load-conj(z))/(load+z));
    if (mk_net_convert(1,b,&load,q,&sig)) e = (double)INFINITY;
    e = error(e, sig-(load-z)/(load+z));
    CHECK(e <= 3e-15, "one-port reflection in both wave conventions, max error %.17g <= 3e-15", e);

    double complex open = 1, past = phasor(0.6, -0.23);
    int rejected = mk_net_convert(1,p,&open,b,&past);
    int ok = rejected == -1 && past == phasor(0.6,-0.23);
    int converted = mk_net_convert(1,p,&open,q,&open);
    double oe = converted ? (double)INFINITY : cabs(open-1.0);
    CHECK(ok && oe <= 2e-15, "open load refuses Z with destination intact (%d/1), changes waves in place, error %.17g <= 2e-15", ok, oe);

    z = phasor(-53,17);
    double complex recovered = 0;
    int rc = mk_net_convert(1,b,&load,p,&sig);
    rc |= mk_net_convert(1,p,&sig,b,&recovered);
    e = rc ? (double)INFINITY : cabs(recovered-load);
    /* A one-port reflection is invariant to multiplying V and I together by -1.
       Couple a negative-reference port to a positive one to observe the orientation. */
    double complex refs[2] = {z, phasor(41, -7)}, net[4] = {82, 8, 3, 55}, wave[4];
    double complex cur[2] = {1, phasor(0.2, -0.5)};
    double complex v[2] = {82.0*cur[0]+8.0*cur[1], 3.0*cur[0]+55.0*cur[1]};
    p.z0 = refs;
    if (mk_net_convert(2,b,net,p,wave) || mk_net_convert(2,p,wave,b,wave)) e = (double)INFINITY;
    else e = fmax(e, relation(2,b,wave,v,cur));
    CHECK(e <= 1e-12, "signed-resistance power-wave recovery, max error %.17g <= 1e-12", e);
}

static void modes(void)
{
    const int pair[] = {3,0,2,1};
    double complex r[4] = {50,50,50,50}, modal[4] = {100,100,25,25};
    mk_net_basis b = {MK_NET_S,MK_NET_POWER,r}, m = {MK_NET_S,MK_NET_POWER,modal};
    double complex p = cexp(phasor(0,-0.62)), s[16] = {0}, mixed[16] = {0}, expected[16] = {0};
    s[3*4+2] = s[2*4+3] = s[1] = s[4] = p;
    expected[1] = expected[4] = expected[11] = expected[14] = p;
    int rc = mk_net_mixed(4,pair,0,b,s,m,mixed);
    double cross = 0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            if (i/2 != j/2) cross = error(cross, mixed[4*i+j]);
    CHECK(!rc && cross <= 1e-14, "permuted balanced line cross-mode leakage %.17g <= 1e-14 (status %d)", cross, rc);
    double amp = difference(4,mixed,expected);
    CHECK(!rc && amp <= 1e-14, "balanced line differential and common through amplitudes, error %.17g <= 1e-14 (status %d)", amp, rc);
    s[1] *= 0.75; s[4] *= 0.75;
    rc = mk_net_mixed(4,pair,0,b,s,m,mixed);
    double single = cabs(mixed[1*4+2]-0.125*p);
    CHECK(!rc && single <= 1e-14, "one conductor attenuated, differential-from-common transmission error %.17g <= 1e-14 (status %d)", single, rc);
    int pairs[max_ports];
    double complex phys[max_entries], result[max_entries], nr[max_ports], mr[max_ports];
    double worst = 0;
    for (int n = 2; n <= max_ports; n += 2) {
        for (int i = 0; i < n; ++i) {
            pairs[i] = (n-1-i+n/2)%n;
            nr[i] = 50.0+12.0*random_z(); mr[i] = 72.0+27.0*random_z();
            for (int j = 0; j < n; ++j) phys[i*n+j] = random_z()/(double)n;
        }
        b.z0 = nr; m.z0 = mr; m.wave = MK_NET_PSEUDO;
        if (mk_net_mixed(n,pairs,0,b,phys,m,result) || mk_net_mixed(n,pairs,1,m,result,b,result))
            worst = (double)INFINITY;
        else worst = fmax(worst, difference(n,phys,result));
    }
    CHECK(worst <= 1e-12, "paired port conversion in both directions through 16 ports, max error %.17g <= 1e-12", worst);
}

static void fixtures(void)
{
    double complex zl = phasor(12, 8), yr = phasor(0.004, 0.013);
    double ct = cos(0.38), st = sin(0.38), zc = 63.0;
    double complex l[4] = {1,zl,0,1}, r[4] = {1,0,yr,1};
    double complex dut[4] = {ct,phasor(0,zc*st),phasor(0,st/zc),ct};
    /* Substitute the far-side shunt current, propagate down the line, then add
       the near-side series voltage. This builds the measured DUT independently. */
    double complex total[4] = {
        dut[0]+dut[1]*yr+zl*(dut[2]+dut[3]*yr), dut[1]+zl*dut[3],
        dut[2]+dut[3]*yr, dut[3]
    };
    double complex ref0 = phasor(51,-13), ref1 = phasor(64,17), ref2 = phasor(39,11), ref3 = phasor(46,-5);
    mk_net_basis vi = {MK_NET_ABCD,MK_NET_POWER,NULL};
    double cascade = 0, recovery = 0;
    for (int wave = MK_NET_POWER; wave <= MK_NET_PSEUDO; ++wave) {
        double complex refs[4][2] = {
            {ref0,ref1}, {wave == MK_NET_POWER ? conj(ref1) : ref1,ref2},
            {wave == MK_NET_POWER ? conj(ref2) : ref2,ref3}, {ref0,ref3}
        };
        const double complex *abcd[4] = {l,dut,r,total};
        double complex t[4][4] = {{0}}, measured[4], answer[4], known[4];
        int ok = 1;
        for (int i = 0; i < 4; ++i) {
            mk_net_basis basis = {MK_NET_T,(mk_net_wave)wave,refs[i]};
            ok &= mk_net_convert(2,vi,abcd[i],basis,t[i]) == 0;
        }
        if (!ok || mk_net_cascade(2,t[0],t[1],measured) || mk_net_cascade(2,measured,t[2],measured))
            cascade = (double)INFINITY;
        else cascade = fmax(cascade, difference(2,measured,t[3]));
        mk_net_basis chain = {MK_NET_T,(mk_net_wave)wave,refs[1]}, sb = {MK_NET_S,(mk_net_wave)wave,refs[1]};
        if (!ok || mk_net_deembed(2,t[0],t[3],t[2],answer) ||
            mk_net_convert(2,chain,answer,sb,answer) || mk_net_convert(2,vi,dut,sb,known))
            recovery = (double)INFINITY;
        else recovery = fmax(recovery, difference(2,answer,known));
    }
    CHECK(cascade <= 1e-12, "series and shunt fixtures around a lossless line, T cascade error %.17g <= 1e-12", cascade);
    CHECK(recovery <= 1e-10, "fixture removal recovers complex device S, max error %.17g <= 1e-10", recovery);
}

static void file_to_ports(void)
{
    /* A lossless 1:2 ideal transformer is matched between 25 and 100 ohms.
       Its voltage ratio is 1/2 and the opposite-direction current ratio is 2. */
    const char record[] = "[Version] 2.0\n# MHz S RI R 50\n[Number of Ports] 2\n"
                          "[Two-Port Data Order] 21_12\n[Number of Frequencies] 1\n"
                          "[Reference] 25 100\n[Network Data]\n7 0 0 1 0 1 0 0 0\n[End]\n";
    const double complex exact[] = {0.5,0,0,2};
    double e = (double)INFINITY;
    mk_touchstone data = {0};
    FILE *f = tmpfile();
    if (f && fputs(record, f) >= 0 && fseek(f, 0, SEEK_SET) == 0 &&
        mk_touchstone_read(f, 0, &data) == 0 && data.ports == 2 && data.frequencies == 1 &&
        data.parameter == 'S' && data.hz[0] == 7e6) {
        double complex z0[] = {data.reference[0],data.reference[1]}, abcd[4];
        mk_net_basis s = {MK_NET_S,MK_NET_POWER,z0}, vi = {MK_NET_ABCD,MK_NET_POWER,NULL};
        if (!mk_net_convert(2,s,data.matrix,vi,abcd)) e = difference(2,abcd,exact);
    }
    if (f) fclose(f);
    mk_touchstone_free(&data);
    CHECK(e <= 2e-15, "Touchstone to terminal variables, 25-to-100 ohm transformer ABCD error %.17g <= 2e-15", e);
}

static void diagnostics(void)
{
    double c = sqrt(0.5);
    double complex hybrid[4] = {c,phasor(0,c),phasor(0,c),c};
    double unit = mk_net_passivity(2,hybrid);
    for (int j = 0; j < 4; ++j) hybrid[j] *= 1.125;
    double gain = mk_net_passivity(2,hybrid);
    CHECK(fabs(unit-1.0) <= 2e-15, "lossless quadrature hybrid, largest singular value %.17g within 2e-15 of 1", unit);
    CHECK(gain > 1.0 && fabs(gain-1.125) <= 2e-15, "active hybrid, largest singular value %.17g > 1 and within 2e-15 of 1.125", gain);
    double rec = mk_net_reciprocity(2,hybrid);
    hybrid[2] += phasor(0.3,-0.4);
    double nonrec = mk_net_reciprocity(2,hybrid);
    CHECK(rec == 0 && fabs(nonrec-sqrt(0.5)) <= 2e-15,
          "reciprocity norm, symmetric %.17g = 0, asymmetric %.17g within 2e-15 of sqrt(1/2)", rec, nonrec);
    double freq[] = {1e6,3e6,8e6,14e6,17e6,21e6,27e6,30e6,34e6};
    double tau = 65e-9, dt[8], e = 0;
    double complex response[9];
    for (int j = 0; j < 9; ++j) response[j] = (1.0+0.1*j)*cexp(phasor(0,-2.0*T_PI*freq[j]*tau));
    int rc = mk_net_group_delay(9,freq,response,dt);
    if (rc) e = (double)INFINITY;
    else for (int j = 0; j < 8; ++j) e = error(e, dt[j]-tau);
    CHECK(e <= 2e-21, "unequally spaced samples of 65 ns delay across phase wraps, max error %.17g s <= 2e-21", e);
    response[4] = 0; dt[0] = 6;
    int clean = mk_net_group_delay(9,freq,response,dt) == -1 && dt[0] == 6;
    CHECK(clean == 1, "zero magnitude invalidates phase and preserves delay array (%d/1)", clean);
}

static void rejected(void)
{
    double complex refs[4] = {1,2,3,4}, src[16] = {0}, out[16] = {17};
    mk_net_basis b = {MK_NET_S,MK_NET_POWER,refs}, t = {MK_NET_T,MK_NET_POWER,refs};
    const int duplicates[] = {0,1,0,3};
    int count = 0;
    count += mk_net_convert(3,b,src,t,out) == -1;
    count += mk_net_convert(2,b,src,t,out) == -1;
    count += mk_net_mixed(4,duplicates,0,b,src,b,out) == -1;
    count += mk_net_deembed(2,src,src,src,out) == -1;
    refs[1] = phasor(0,3);
    count += mk_net_convert(2,b,src,b,out) == -1;
    refs[1] = -2; b.wave = MK_NET_PSEUDO;
    count += mk_net_convert(2,b,src,b,out) == -1;
    double complex broken = phasor((double)NAN,0);
    count += isnan(mk_net_passivity(1,&broken)) && isnan(mk_net_reciprocity(1,&broken));
    CHECK(count == 7 && out[0] == 17.0,
          "unavailable charts, repeated ports, singular fixtures and invalid references or samples refused %d/7, sentinel %.0f = 17", count, creal(out[0]));
}

int main(void)
{
    conversions();
    loads();
    modes();
    fixtures();
    file_to_ports();
    diagnostics();
    rejected();
    return wrong;
}
