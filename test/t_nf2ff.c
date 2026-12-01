/* Closed-surface radiation against the outgoing electric current element and a prescribed sinusoidal half-wave
   line current. The inputs are full near fields, including the inverse-square and inverse-cube terms. */
#include "../include/mk_nf2ff.h"
/* The adaptive integrator in mk_quad.h assigns the C float macro NAN to doubles. */
#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdouble-promotion"
#endif
#include "../include/mk_quad.h"
#ifdef __clang__
#pragma clang diagnostic pop
#endif
#include <stdlib.h>
#include "t.h"

enum { NA = 49, NG = 21, NT = NG + 4, NP = 32, NW = 24 };
static const double wavelength = 0.75, eta = 210.0;
static const double complex moment = 0.018 + (double complex)I * 0.007;
static const double axial[3] = {0, 0, 1}, center[3] = {0, 0, 0};
static const double shift[3] = {0.13, -0.09, 0.07}; /* displacement in wavelengths */
static mk_nf2ff_face face[6];
static mk_nf2ff_sample probe[6][NA * NA];
static double complex work[2*NA];
static double axis[3][NA], theta[NT], wt[NT], phi[NP], wp[NP];
static double zline[NW], iline[NW];
static mk_nf2ff_field centered[NT*NP], shifted[2][NT*NP], field[NT*NP];

static double complex cis(double x) { return cos(x) + (double complex)I * sin(x); }

/* Apply (1 + grad grad/k^2)G and grad G x p independently to a current moment, G = exp(-ikR)/(4 pi R). */
static void element(const double r[3], const double p[3], double complex strength,
                    double complex e[3], double complex h[3])
{
    const double k = 2*T_PI / wavelength, d = hypot(hypot(r[0], r[1]), r[2]), q = 1 / (k*d);
    const double n[3] = {r[0]/d, r[1]/d, r[2]/d}, np = n[0]*p[0] + n[1]*p[1] + n[2]*p[2];
    const double complex g = strength * cis(-k*d) / (4*T_PI*d), iq = (double complex)I*q;
    for (int a = 0; a < 3; ++a) {
        int b = (a+1)%3, c = (a+2)%3;
        e[a] += -(double complex)I*k*eta*g * ((1-iq-q*q)*p[a] + (-1+3*iq+3*q*q)*n[a]*np);
        h[a] += g * (1/d + (double complex)I*k) * (p[b]*n[c]-p[c]*n[b]);
    }
}

static void box(int ppw, const double offset[3], const double p[3], int wire)
{
    const int cells[3] = {6*ppw/5, ppw, 4*ppw/5};
    for (int a = 0; a < 3; ++a) {
        for (int i = 0; i <= cells[a]; ++i) axis[a][i] = (i - 0.5*cells[a])*wavelength/ppw;
    }
    for (int f = 0; f < 6; ++f) {
        const int d = f/2, u = (d+1)%3, v = (d+2)%3;
        face[f] = (mk_nf2ff_face){axis[d][f%2 ? cells[d] : 0],
            {(size_t)cells[u]+1, axis[u], NULL}, {(size_t)cells[v]+1, axis[v], NULL}, probe[f]};
        for (int b = 0; b <= cells[v]; ++b) {
            for (int a = 0; a <= cells[u]; ++a) {
                double r[3];
                r[d] = face[f].plane - wavelength*offset[d];
                r[u] = axis[u][a] - wavelength*offset[u];
                r[v] = axis[v][b] - wavelength*offset[v];
                double complex e[3] = {0}, h[3] = {0};
                if (wire) {
                    const double z = r[2];
                    for (int l = 0; l < NW; ++l) {
                        r[2] = z - zline[l];
                        element(r, p, iline[l], e, h);
                    }
                } else element(r, p, moment, e, h);
                probe[f][b*(cells[u]+1) + a] = (mk_nf2ff_sample){e[u], e[v], h[u], h[v]};
            }
        }
    }
}

static void directions(void)
{
    double mu[NG], w[NG], z[NW], wz[NW];
    if (mk_gauss_legendre(NG, mu, w) || mk_gauss_legendre(NW, z, wz)) exit(2);
    theta[0] = 0; theta[1] = T_PI/180;
    for (int i = 0; i < NG; ++i) {
        theta[i+2] = acos(mu[NG-1-i]);
        wt[i+2] = w[NG-1-i];
    }
    theta[NT-2] = T_PI-T_PI/180; theta[NT-1] = T_PI;
    for (int j = 0; j < NP; ++j) { phi[j] = 2*T_PI*j/NP; wp[j] = 2*T_PI/NP; }
    for (int i = 0; i < NW; ++i) {
        zline[i] = wavelength*z[i]/4;
        iline[i] = wavelength*wz[i]*cos(T_PI*z[i]/2)/4; /* I0 = 1 A */
    }
}

static void algebra(void)
{
    double x[9], maxerr = 0;
    double complex w[9];
    for (unsigned n = 2; n <= 9; ++n) {
        for (unsigned i = 0; i < n; ++i) {
            double t = (double)i/(n-1);
            x[i] = 16 + t*(0.8+0.2*t);
        }
        if (mk_nf2ff_weights((mk_nf2ff_axis){n, x, NULL}, 0, w)) exit(2);
        for (unsigned d = 0; d < n && d <= 5; ++d) {
            double complex integral = 0;
            for (unsigned i = 0; i < n; ++i) integral += w[i]*pow(x[i]-16, d);
            maxerr = fmax(maxerr, cabs(integral-1.0/(d+1)));
        }
    }
    CHECK(maxerr <= 2e-14, "line weights integrate monomials on short and nonuniform axes: %.9g <= 2e-14", maxerr);
    int short_grid = mk_nf2ff_weights((mk_nf2ff_axis){1, x, NULL}, 0, w);
    CHECK(short_grid == -1, "single endpoint returned %d, expected -1", short_grid);
    const double bad[3][2] = {{1, 1}, {2, 1}, {0, (double)NAN}};
    int rejected = 0;
    for (int i = 0; i < 3; ++i) rejected += mk_nf2ff_weights((mk_nf2ff_axis){2, bad[i], NULL}, 0, w) == -1;
    CHECK(rejected == 3, "duplicate, decreasing and nonfinite coordinates rejected: %d/3", rejected);

    double q[64], g[64];
    if (mk_gauss_legendre(64,q,g)) exit(2);
    const double wave[] = {-73.0, -4.9, 0.25, 5.1, 79.0};
    maxerr = 0;
    for (unsigned iw = 0; iw < sizeof wave / sizeof *wave; ++iw) {
        if (mk_nf2ff_weights((mk_nf2ff_axis){9,x,NULL},wave[iw],w)) exit(2);
        for (int d = 0; d <= 5; ++d) {
            double complex actual = 0, reference = 0;
            for (int i = 0; i < 9; ++i) actual += w[i]*pow(x[i]-16,d);
            for (int i = 0; i < 64; ++i) {
                double t = (q[i]+1)/2;
                reference += 0.5*g[i]*pow(t,d)*cis(wave[iw]*(16+t));
            }
            double error = cabs(actual-reference);
            maxerr = isfinite(error) ? fmax(maxerr,error) : HUGE_VAL;
        }
    }
    CHECK(maxerr < 5e-13, "signed Fourier moments of six monomials against independent integration: %.9g < 5e-13",maxerr);
    mk_nf2ff_face empty[6] = {0};
    mk_nf2ff_field invalid = mk_nf2ff_at(empty,1,eta,0,0,w);
    int invalid_fields = isnan(creal(invalid.theta)) + isnan(creal(invalid.phi));
    CHECK(invalid_fields == 2, "empty face returns undefined field components: %d/2",invalid_fields);

    mk_nf2ff_field f = {3 + (double complex)I*4, -(double complex)I*12};
    double error = fabs(mk_nf2ff_intensity(f, eta) - 169/(2*eta));
    CHECK(error < 1e-15, "both complex polarizations contribute to peak-phasor intensity: %.9g < 1e-15 W/sr", error);
    mk_nf2ff_field ff[4] = {{1,0},{2,0},{3,0},{4,0}};
    double tw[2] = {0.5,1.5}, pw[2] = {T_PI/2,3*T_PI/2};
    error = fabs(mk_nf2ff_power(2,tw,2,pw,ff,eta) - 46*T_PI/(2*eta));
    CHECK(error < 1e-14, "unequal solid-angle weights on two rings: %.9g < 1e-14 W", error);
    int undefined = isnan(mk_nf2ff_gain(f, eta, 0)) + isnan(mk_nf2ff_gain(f, eta, -1))
                  + isnan(mk_nf2ff_gain(f, eta, HUGE_VAL)) + isnan(mk_nf2ff_gain(f, eta, (double)NAN));
    CHECK(undefined == 4, "undefined gain for zero, negative or nonfinite reference power: %d/4", undefined);
}

/* One nonzero caller-weighted sample on each face in turn, evaluated by Cartesian cross products. */
static void six_faces(void)
{
    const double k = 4.5, t = 0.8, ph = -0.4, u0 = 0.14, v0 = -0.05, wu = 0.4, wv = 0.6;
    const double s[3] = {sin(t)*cos(ph),sin(t)*sin(ph),cos(t)};
    const double et[3] = {cos(t)*cos(ph),cos(t)*sin(ph),-sin(t)}, ep[3] = {-sin(ph),cos(ph),0};
    mk_nf2ff_sample src[6] = {0};
    mk_nf2ff_face faces[6];
    for (int f = 0; f < 6; ++f) faces[f] = (mk_nf2ff_face){f%2 ? 0.3 : -0.3,{1,&u0,&wu},{1,&v0,&wv},src+f};
    double err = 0;
    for (int f = 0; f < 6; ++f) {
        int d = f/2, u = (d+1)%3, v = (d+2)%3;
        double normal[3] = {0}, r[3];
        double complex e[3] = {0}, h[3] = {0}, j[3], m[3], sj = 0, ft = 0, fp = 0;
        normal[d] = f%2 ? 1 : -1;
        r[d] = faces[f].plane; r[u] = u0; r[v] = v0;
        e[u] = 1+(double complex)I; e[v] = -3; h[u] = 0.02; h[v] = -(double complex)I*0.01;
        src[f] = (mk_nf2ff_sample){e[u],e[v],h[u],h[v]};
        for (int a = 0; a < 3; ++a) {
            int b = (a+1)%3, c = (a+2)%3;
            j[a] = normal[b]*h[c]-normal[c]*h[b]; m[a] = e[b]*normal[c]-e[c]*normal[b];
            sj += s[a]*j[a];
        }
        double complex scale = (double complex)I*k*wu*wv*cis(k*(s[0]*r[0]+s[1]*r[1]+s[2]*r[2]))/(4*T_PI);
        for (int a = 0; a < 3; ++a) {
            int b = (a+1)%3, c = (a+2)%3;
            double complex val = scale*(s[b]*m[c]-s[c]*m[b]-eta*(j[a]-s[a]*sj));
            ft += et[a]*val; fp += ep[a]*val;
        }
        mk_nf2ff_field actual = mk_nf2ff_at(faces,k,eta,t,ph,work);
        double diff = hypot(cabs(actual.theta-ft), cabs(actual.phi-fp));
        err = isfinite(diff) ? fmax(err,diff) : HUGE_VAL;
        src[f] = (mk_nf2ff_sample){0};
    }
    CHECK(err < 2e-15, "six explicitly weighted face orientations against Cartesian fields: %.9g < 2e-15 V",err);
}

static double peak_amplitude(void) { return (2*T_PI/wavelength)*eta*cabs(moment)/(4*T_PI); }
static double analytic_power(void)
{
    double k = 2*T_PI/wavelength;
    return eta*k*k*cabs(moment)*cabs(moment)/(12*T_PI);
}
static double amplitude(mk_nf2ff_field f) { return hypot(cabs(f.theta),cabs(f.phi)); }

/* Suppress no finite angle. At the two mathematical nulls compare the absolute residual to the analytic peak. */
static void dipole(int ppw, const double off[3], mk_nf2ff_field *out, const char *where)
{
    double k = 2*T_PI/wavelength, peak = peak_amplitude(), pat = 0, null = 0, vector = 0, dmax = 0, gmax = 0;
    box(ppw, off, axial, 0);
    mk_nf2ff_grid(face,k,eta,NT,theta,NP,phi,out,work);
    double power = mk_nf2ff_power(NT,wt,NP,wp,out,eta);
    for (int i = 0; i < NT; ++i) {
        for (int j = 0; j < NP; ++j) {
            double st = sin(theta[i]);
            double phase = 2*T_PI*(off[0]*st*cos(phi[j]) + off[1]*st*sin(phi[j]) + off[2]*cos(theta[i]));
            double complex exact = (double complex)I*k*eta*moment*st*cis(phase)/(4*T_PI);
            mk_nf2ff_field f = out[i*NP+j];
            double a = amplitude(f)/peak;
            if (!isfinite(a)) { pat = null = vector = HUGE_VAL; continue; }
            if (i == 0 || i == NT-1) null = fmax(null, a);
            else pat = fmax(pat, fabs(20*log10(a/st)));
            vector = fmax(vector,hypot(cabs(f.theta-exact),cabs(f.phi))/peak);
            dmax = fmax(dmax,mk_nf2ff_gain(f,eta,power));
            gmax = fmax(gmax,mk_nf2ff_gain(f,eta,2*analytic_power()));
        }
    }
    double derr = fabs(10*log10(dmax/1.5)), perr = 100*fabs(power/analytic_power()-1), gerr = fabs(10*log10(gmax/0.75));
    CHECK(pat <= 0.05, "%s %d/wavelength nonnull sphere pattern: %.9g <= 0.05 dB", where,ppw,pat);
    CHECK(null <= 0.001, "%s %d/wavelength pole residual / peak: %.9g <= 0.001", where,ppw,null);
    CHECK(vector <= 0.001, "%s %d/wavelength complex vector error / peak: %.9g <= 0.001", where,ppw,vector);
    CHECK(derr <= 0.01, "%s %d/wavelength directivity %.10g, error %.9g <= 0.01 dB", where,ppw,dmax,derr);
    CHECK(perr <= 0.1, "%s %d/wavelength power %.12g W, relative error %.9g <= 0.1 %%", where,ppw,power,perr);
    CHECK(gerr <= 0.01, "%s %d/wavelength gain %.10g for twice analytic radiated power, error %.9g <= 0.01 dB", where,ppw,gmax,gerr);
}

static double pattern_difference(const mk_nf2ff_field *a, const mk_nf2ff_field *b)
{
    double err = 0;
    for (int i = 1; i < NT-1; ++i) {
        for (int j = 0; j < NP; ++j) {
            double db = 20*log10(amplitude(a[i*NP+j])/amplitude(b[i*NP+j]));
            if (!isfinite(db)) return HUGE_VAL;
            err = fmax(err, fabs(db));
        }
    }
    return err;
}

static void tilted(void)
{
    const double p[3] = {2.0/3, -1.0/3, 2.0/3}, k = 2*T_PI/wavelength;
    double err = 0;
    box(10,shift,p,0);
    mk_nf2ff_grid(face,k,eta,NT,theta,NP,phi,field,work);
    for (int i = 0; i < NT; ++i) {
        double ct = cos(theta[i]), st = sin(theta[i]);
        for (int j = 0; j < NP; ++j) {
            double cp = cos(phi[j]), sp = sin(phi[j]);
            double phase = 2*T_PI*(shift[0]*st*cp + shift[1]*st*sp + shift[2]*ct);
            double complex scale = -(double complex)I*k*eta*moment*cis(phase)/(4*T_PI);
            double complex et = scale*(ct*(cp*p[0]+sp*p[1])-st*p[2]), ep = scale*(cp*p[1]-sp*p[0]);
            mk_nf2ff_field f = field[i*NP+j];
            double diff = hypot(cabs(f.theta-et),cabs(f.phi-ep))/peak_amplitude();
            err = isfinite(diff) ? fmax(err,diff) : HUGE_VAL;
        }
    }
    CHECK(err <= 0.001,"tilted displaced dipole, both complex polarizations / peak: %.9g <= 0.001",err);
}

static void halfwave(void)
{
    double k = 2*T_PI/wavelength, maxd = 0, maxerr = 0;
    box(20,center,axial,1);
    mk_nf2ff_grid(face,k,eta,NT,theta,NP,phi,field,work);
    double power = mk_nf2ff_power(NT,wt,NP,wp,field,eta);
    for (int i = 0; i < NT; ++i) {
        double st = sin(theta[i]), ct = cos(theta[i]);
        /* cos(pi*cos(theta)/2) = sin(pi*(1-|cos(theta)|)/2), evaluated without cancellation at a pole. */
        double pat = i == 0 || i == NT-1 ? 0 : sin(0.5*T_PI*st*st/(1+fabs(ct)))/st;
        for (int j = 0; j < NP; ++j) {
            mk_nf2ff_field f = field[i*NP+j];
            double complex exact = (double complex)I*(eta/(2*T_PI))*pat;
            double diff = hypot(cabs(f.theta-exact),cabs(f.phi))/(eta/(2*T_PI));
            maxerr = isfinite(diff) ? fmax(maxerr,diff) : HUGE_VAL;
            maxd = fmax(maxd, mk_nf2ff_gain(f,eta,power));
        }
    }
    double db = fabs(10*log10(maxd/1.64));
    CHECK(db <= 0.02, "half-wave directivity %.10g, error from 1.64 is %.9g <= 0.02 dB",maxd,db);
    CHECK(maxerr <= 0.001, "half-wave complex pattern from integrated line current: %.9g <= 0.001 of peak",maxerr);
}

int main(void)
{
    algebra();
    directions();
    six_faces();
    for (int q = 0; q < 2; ++q) {
        int ppw = 10*(q+1);
        dipole(ppw,center,centered,"centered");
        dipole(ppw,shift,shifted[q],"displaced");
        double move = pattern_difference(centered,shifted[q]);
        CHECK(move <= 0.05, "translation at %d/wavelength changes magnitude %.9g <= 0.05 dB",ppw,move);
    }
    box(40,shift,axial,0);
    mk_nf2ff_grid(face,2*T_PI/wavelength,eta,NT,theta,NP,phi,field,work);
    for (int q = 0; q < 2; ++q) {
        double err = pattern_difference(shifted[q],field);
        CHECK(err <= 0.05, "displaced pattern %d vs 40 samples/wavelength: %.9g <= 0.05 dB",10*(q+1),err);
    }
    tilted();
    halfwave();
    return wrong;
}
