/* Independent cell balances, source clocks, probe quadrature and profile response. */
#ifndef MK_TEST_FDTD_CHECKS_H
#define MK_TEST_FDTD_CHECKS_H
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "../include/mk_fdtd.h"

static int fd_bound(const char *label, double error, double bound)
{
    int good = isfinite(error) && error <= bound;
    printf("%s  %s = %.12g, bound <= %.12g\n", good ? "PASS" : "FAIL", label, error, bound);
    return !good;
}

static double fd_largest(double prev, double v)
{
    return isfinite(v) ? fmax(prev,fabs(v)) : HUGE_VAL;
}

static const double fd_widths[3][4] = {
    {0.001,0.0015,0.002,0.00125}, {0.002,0.003,0.004,0.0025}, {0.0016,0.001,0.0013,0.0015}
};

static mk_fdtd_config fd_small(void)
{
    mk_fdtd_config c = {0};
    c.courant = 0.72;
    for (int a = 0; a < 3; ++a) {
        c.n[a] = 4;
        c.spacing[a] = fd_widths[a];
        c.face[2*a] = c.face[2*a+1] = MK_FDTD_PMC;
    }
    return c;
}

static int fd_materials(void)
{
    mk_fdtd_config c = fd_small();
    double er[64], mr[64], se[64], sm[64];
    for (int i = 0; i < 64; ++i) {
        er[i] = 2.0 + 0.033*i;
        mr[i] = 1.0 + 0.005*i;
        se[i] = 1.0 + 0.04*i;
        sm[i] = 1e5 + 4000.0*i;
    }
    c.eps_r = er; c.mu_r = mr; c.sigma_e = se; c.sigma_m = sm;
    mk_fdtd s = {0};
    if (!mk_fdtd_init(&s,&c)) return fd_bound("graded material setup",1,0);
    double dt = c.courant * sqrt(2.0) / (MK_FDTD_C0*sqrt(1e6 + 0.25e6 + 1e6));
    int fails = fd_bound("graded three-axis Courant relative error",fabs(s.dt/dt-1.0),3e-15);
    for (size_t u = 0; u < s.sites; ++u) s.field[0][u] = 1.0;
    mk_fdtd_step(&s,NULL,0.0);
    double e = 0.0, sig = 0.0;
    for (int j = 0; j <= 1; ++j)
        for (int k = 1; k <= 2; ++k) {
            double area = c.spacing[1][j]*c.spacing[2][k];
            e += er[16+4*j+k]*area;
            sig += se[16+4*j+k]*area;
        }
    double damping = 0.5*dt*sig/(MK_FDTD_EPS0*e);
    double want = (1.0-damping)/(1.0+damping);
    fails += fd_bound("graded lossy electric dual-face balance",
                      fabs(mk_fdtd_point(&s,0,1,1,2)-want),3e-14);
    if (!mk_fdtd_init(&s,&c)) { mk_fdtd_free(&s); return fails+fd_bound("material restart",1,0); }
    for (size_t u = 0; u < s.sites; ++u) s.field[5][u] = 1.0;
    mk_fdtd_step(&s,NULL,0.0);
    double m = 0.0;
    sig = 0.0;
    for (int k = 1; k <= 2; ++k) {
        m += mr[20+k]*c.spacing[2][k];
        sig += sm[20+k]*c.spacing[2][k];
    }
    damping = 0.5*dt*sig/(MK_FDTD_MU0*m);
    want = (1.0-damping)/(1.0+damping);
    fails += fd_bound("graded magnetic dual-edge decay",
                      fabs(mk_fdtd_point(&s,5,1,1,2)-want),3e-14);
    mk_fdtd_free(&s);
    return fails;
}

static double fd_coord(int a, int i, int mid)
{
    double x = 0.0;
    for (int j = 0; j < i; ++j) x += fd_widths[a][j];
    return x + (mid ? 0.5*fd_widths[a][i] : 0.0);
}

static int fd_probes(void)
{
    mk_fdtd_config c = fd_small();
    mk_fdtd s = {0};
    if (!mk_fdtd_init(&s,&c)) return fd_bound("probe setup",1,0);
    int fails = 0;
    double line_error = 0.0, loop_error = 0.0;
    for (int a = 0; a < 3; ++a) {
        int b = (a+1)%3, d = (a+2)%3, q[3] = {1,1,1};
        double want = 0.0;
        for (int i = 0; i < 4; ++i) {
            q[a] = i;
            mk_fdtd_source(&s,a,q[0],q[1],q[2],2.0+i,1);
            want += (2.0+i)*fd_widths[a][i];
        }
        q[a] = 0;
        line_error = fd_largest(line_error,mk_fdtd_voltage(&s,a,q[0],q[1],q[2],4)/want-1.0);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                q[b] = i; q[d] = j;
                size_t u = mk_fdtd_index(&s,q[0],q[1],q[2]);
                s.field[3+b][u] = -0.5*fd_coord(d,j,1);
                s.field[3+d][u] =  0.5*fd_coord(b,i,1);
            }
        want = (fd_coord(b,2,1)-fd_coord(b,0,1)) * (fd_coord(d,3,1)-fd_coord(d,0,1));
        loop_error = fd_largest(loop_error,mk_fdtd_current(&s,a,0,0,0,2,3)/want-1.0);
    }
    fails += fd_bound("three graded voltage paths, maximum relative error",line_error,4e-15);
    fails += fd_bound("three oriented dual loops, circulation/area error",loop_error,4e-15);
    for (int comp = 0; comp < 6; ++comp) {
        mk_fdtd_source(&s,comp,2,2,2,2.0+comp,1);
        mk_fdtd_source(&s,comp,2,2,2,1.0+comp,0);
    }
    double point_error = 0.0;
    for (int comp = 0; comp < 6; ++comp)
        point_error = fd_largest(point_error,mk_fdtd_point(&s,comp,2,2,2)-(3.0+2.0*comp));
    fails += fd_bound("six point probes after hard and soft drives",point_error,0.0);
    mk_fdtd_free(&s);
    return fails;
}

static int fd_drives(void)
{
    mk_fdtd_config c = fd_small();
    mk_fdtd s = {0}, free_s = {0};
    if (!mk_fdtd_init(&s,&c) || !mk_fdtd_init(&free_s,&c)) {
        mk_fdtd_free(&s); mk_fdtd_free(&free_s); return fd_bound("source setup",1,0);
    }
    mk_fdtd_excitation src[] = {{5,{1,1,1},1.0,1},{0,{2,2,2},3.0,1},{0,{2,2,2},0.5,0}};
    s.field[0][mk_fdtd_index(&s,2,2,2)] = 9.0;
    mk_fdtd_step_sources(&s,NULL,0.0,src,3);
    double e_amp = s.dt / (MK_FDTD_EPS0*(0.5*(fd_widths[1][0]+fd_widths[1][1])));
    int fails = fd_bound("half-step magnetic drive read by the electric curl",
                         fabs(mk_fdtd_point(&s,0,1,1,1)/e_amp-1.0),3e-15);
    fails += fd_bound("ordered full-step electric hard then soft source",
                      fabs(mk_fdtd_point(&s,0,2,2,2)-3.5),1e-14);
    if (!mk_fdtd_init(&s,&c)) {
        mk_fdtd_free(&s); mk_fdtd_free(&free_s); return fails+fd_bound("port restart",1,0);
    }
    mk_fdtd_port p = {.axis=0,.start={0,1,1},.count=3,.resistance=87.0};
    for (int i = 0; i < 3; ++i) {
        mk_fdtd_source(&s,0,i,1,1,40.0+i,1);
        mk_fdtd_source(&free_s,0,i,1,1,40.0+i,1);
    }
    double old = mk_fdtd_voltage(&s,0,0,1,1,3);
    mk_fdtd_step(&free_s,NULL,0.0);
    mk_fdtd_step(&s,&p,1.0);
    double v = mk_fdtd_voltage(&s,0,0,1,1,3);
    double want = (1.0-(old+v)*0.5)/p.resistance;
    double area = 0.25*(fd_widths[1][0]+fd_widths[1][1])*(fd_widths[2][0]+fd_widths[2][1]);
    double err = 0.0;
    for (int i = 0; i < 3; ++i) {
        double current = (mk_fdtd_point(&s,0,i,1,1)-mk_fdtd_point(&free_s,0,i,1,1)) *
                         area*MK_FDTD_EPS0/s.dt;
        err = fd_largest(err,current/want-1.0);
    }
    fails += fd_bound("same midpoint Thevenin current on three unequal edges",err,1e-13);
    p.resistance = 0.0;
    old = v;
    mk_fdtd_step(&s,&p,0.4);
    v = mk_fdtd_voltage(&s,0,0,1,1,3);
    fails += fd_bound("ideal port midpoint voltage error in volts",fabs(0.5*(old+v)-0.4),1e-14);
    mk_fdtd_free(&s); mk_fdtd_free(&free_s);
    return fails;
}

static int fd_fourier(void)
{
    const double tau = 6.283185307179586476925286766559, dt = 0.125;
    double freq[3] = {0.0,1.0,2.0}, re[3] = {0}, im[3] = {0};
    for (int n = 0; n < 8; ++n) {
        double a = tau*n/8.0;
        double sample = 2.0 + 3.0*cos(a) + 4.0*sin(a) + 0.5*cos(2.0*a);
        mk_fdtd_dft(freq,3,n*dt,dt,sample,re,im);
    }
    const double wr[3] = {2.0,1.5,0.25}, wi[3] = {0.0,-2.0,0.0};
    double err = 0.0;
    for (int f = 0; f < 3; ++f) {
        err = fd_largest(err,re[f]-wr[f]);
        err = fd_largest(err,im[f]-wi[f]);
    }
    int fails = fd_bound("running DC/cosine/sine integrals",err,2e-15);
    mk_fdtd s = {0};
    mk_fdtd_config c = fd_small();
    if (!mk_fdtd_init(&s,&c)) return fails+fd_bound("plane setup",1,0);
    s.steps = 3;
    freq[0] = 0.0; freq[1] = 0.125/s.dt;
    double plane_error = 0.0;
    for (int comp = 0; comp < 6; ++comp) {
        for (int i = 0; i <= 4; ++i)
            for (int j = 0; j <= 4; ++j)
                for (int k = 0; k <= 4; ++k) {
                    int q[3] = {i,j,k};
                    if (!mk_fdtd_valid_(&s,comp,q)) continue;
                    double x[3];
                    for (int d = 0; d < 3; ++d)
                        x[d] = fd_coord(d,q[d],comp < 3 ? comp == d : comp != d+3) * 1000.0;
                    s.field[comp][mk_fdtd_index(&s,i,j,k)] =
                        (1.0+x[0])*(2.0+x[1])*(3.0+x[2])+comp;
                }
        for (int a = 0; a < 3; ++a) {
            int b = (a+1)%3, d = (a+2)%3;
            double pr[32] = {0}, pi[32] = {0};
            mk_fdtd_dft_plane(&s,a,2,comp,freq,2,pr,pi);
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) {
                    int q[3]; q[a] = 2; q[b] = i; q[d] = j;
                    double val = (1.0+fd_coord(0,q[0],1)*1000.0)*(2.0+fd_coord(1,q[1],1)*1000.0)*
                                 (3.0+fd_coord(2,q[2],1)*1000.0)+comp;
                    for (int f = 0; f < 2; ++f) {
                        size_t u = (size_t)(f*16+i*4+j);
                        double angle = tau*f*0.125*(3.0-(comp >= 3 ? 0.5 : 0.0));
                        plane_error = fd_largest(plane_error,pr[u]/(s.dt*val)-cos(angle));
                        plane_error = fd_largest(plane_error,pi[u]/(s.dt*val)+sin(angle));
                    }
                }
        }
    }
    fails += fd_bound("six collocated component spectra on all plane orientations",plane_error,3e-15);
    mk_fdtd_free(&s);
    return fails;
}

static int fd_multiple_ports(void)
{
    mk_fdtd s = {0}, reverse = {0};
    mk_fdtd_config cfg = fd_small();
    if (!mk_fdtd_init(&s,&cfg) || !mk_fdtd_init(&reverse,&cfg)) {
        mk_fdtd_free(&s); mk_fdtd_free(&reverse);
        return fd_bound("multiple terminal setup",1,0);
    }
    mk_fdtd_terminal terminal[4] = {
        {.port={0,{0,1,1},2,53.0},.voltage=0.6},
        {.port={0,{2,1,1},2,86.0}},
        {.port={1,{1,0,1},3,42.0},.voltage=-0.4},
        {.port={2,{2,2,0},4,78.0}}
    }, backwards[4];
    mk_fdtd_source(&s,0,2,1,1,21.0,1);
    mk_fdtd_source(&reverse,0,2,1,1,21.0,1);
    double err = 0.0;
    int order = 0;
    for (int k = 0; k < 12; ++k) {
        double prev[4];
        for (int j = 0; j < 4; ++j) {
            const mk_fdtd_port *p = &terminal[j].port;
            prev[j] = mk_fdtd_voltage(&s,p->axis,p->start[0],p->start[1],p->start[2],p->count);
            backwards[3-j] = terminal[j];
        }
        if (!mk_fdtd_step_ports(&s,terminal,4,NULL,0) ||
            !mk_fdtd_step_ports(&reverse,backwards,4,NULL,0)) { err=HUGE_VAL; break; }
        for (int j = 0; j < 4; ++j) {
            const mk_fdtd_port *p = &terminal[j].port;
            double v = mk_fdtd_voltage(&s,p->axis,p->start[0],p->start[1],p->start[2],p->count);
            double drop = 0.5*(prev[j]+v) + terminal[j].current*p->resistance;
            err = fd_largest(err,drop-terminal[j].voltage);
            order += terminal[j].current != backwards[3-j].current;
        }
        order += memcmp(s.storage_,reverse.storage_,6*s.sites*sizeof(double)) != 0;
    }
    int fails = fd_bound("four simultaneous source/load midpoint residuals in volts",err,1e-13);
    fails += fd_bound("dependence of fields and currents on terminal order",(double)order,0.0);
    terminal[3].port = terminal[0].port;
    terminal[3].port.start[0] = 1; /* overlap on one E edge */
    double before = terminal[0].current;
    uint64_t clock = s.steps;
    int changed = mk_fdtd_step_ports(&s,terminal,4,NULL,0) || s.steps != clock ||
                  terminal[0].current != before;
    fails += fd_bound("accepted overlapping edges or advanced a refused port step",(double)changed,0.0);
    mk_fdtd_free(&s); mk_fdtd_free(&reverse);
    return fails;
}

static int fd_profiles(void)
{
    mk_fdtd_config c = fd_small();
    for (int f = 0; f < 6; ++f) {
        c.face[f] = MK_FDTD_CPML;
        c.pml[f] = (mk_fdtd_pml){1 + (f%2),2.0+0.2*f,4.0+f,2.0+0.1*f,1.2+0.2*f};
    }
    mk_fdtd s = {0};
    if (!mk_fdtd_init(&s,&c)) return fd_bound("six-face profiles setup",1,0);
    double err = 0.0;
    for (int step = 1; step <= 3; ++step)
        for (int comp = 0; comp < 6; ++comp)
            for (int term = 0; term < 2; ++term) {
                int d = (comp%3 + 1 + term)%3;
                for (int i = 0; i <= 4; ++i)
                    for (int j = 0; j <= 4; ++j)
                        for (int k = 0; k <= 4; ++k) {
                            int q[3] = {i,j,k};
                            if (!mk_fdtd_valid_(&s,comp,q)) continue;
                            double x = fd_coord(d,q[d],comp >= 3);
                            double low = fd_coord(d,1,0), high = fd_coord(d,2,0), hiwall = fd_coord(d,4,0);
                            int face = 2*d + (x > high);
                            double r = x < low ? (low-x)/low : (x > high ? (x-high)/(hiwall-high) : 0.0);
                            double applied = 1.0+comp+2.0*term+0.13*i+0.19*j+0.23*k;
                            double want = applied;
                            if (r > 0.0) {
                                const mk_fdtd_pml *p = &c.pml[face];
                                double rp = pow(r,p->order), sigma = p->sigma_max*rp;
                                double kap = 1.0+(p->kappa_max-1.0)*rp;
                                double rate = sigma/kap+p->alpha_max*(1.0-r);
                                double decay = exp(-step*s.dt*rate/MK_FDTD_EPS0);
                                want = applied/kap * (1.0-(sigma/kap)/rate*(1.0-decay));
                            }
                            double got = mk_fdtd_stretch_(&s,comp,term,d,q,applied);
                            err = fd_largest(err,(got-want)/applied);
                        }
            }
    mk_fdtd_free(&s);
    return fd_bound("six graded faces and overlapping corner histories, exact step response",err,4e-15);
}

static int fd_walls(void)
{
    mk_fdtd s = {0};
    mk_fdtd_config c = fd_small();
    int misses = 0;
    double err = 0.0;
    for (int face = 0; face < 6; ++face) {
        c.face[face] = MK_FDTD_PEC;
        if (!mk_fdtd_init(&s,&c)) { mk_fdtd_free(&s); return fd_bound("mixed walls setup",1,0); }
        int a = face/2, b = (a+1)%3, d = (a+2)%3, q[3] = {1,1,1};
        q[a] = face%2 ? 4 : 0;
        if (mk_fdtd_source(&s,b,q[0],q[1],q[2],1.0,1) ||
            mk_fdtd_source(&s,d,q[0],q[1],q[2],1.0,1) ||
            mk_fdtd_source(&s,3+a,q[0],q[1],q[2],1.0,1)) ++misses;
        c.face[face] = MK_FDTD_PMC;
        if (!mk_fdtd_init(&s,&c)) { mk_fdtd_free(&s); return fd_bound("PMC reset",1,0); }
        /* Constant tangential H inside, zero wall circulation at the PMC surface. */
        for (size_t u = 0; u < s.sites; ++u) {
            s.field[3+b][u] = 1.0;
            s.field[3+d][u] = 1.0;
        }
        mk_fdtd_step(&s,NULL,0.0);
        double width = fd_widths[a][face%2 ? 3 : 0];
        /* E_b curl uses -d_a H_d for cyclic (a,b,d). */
        double want = (face%2 ? 2.0 : -2.0) * s.dt/(width*MK_FDTD_EPS0);
        err = fd_largest(err,mk_fdtd_point(&s,b,q[0],q[1],q[2])/want-1.0);
        err = fd_largest(err,mk_fdtd_point(&s,d,q[0],q[1],q[2])/(-want)-1.0);
    }
    mk_fdtd_free(&s);
    return fd_bound("PEC tangential E and normal H wall violations",(double)misses,0.0) +
           fd_bound("six PMC half-cell circulation relative errors",err,3e-15);
}

static int fd_refusals(void)
{
    mk_fdtd_config good = fd_small(), bad;
    mk_fdtd s = {0};
    if (!mk_fdtd_init(&s,&good)) return fd_bound("refusal fixture setup",1,0);
    mk_fdtd_source(&s,2,1,2,1,3.0,1);
    int misses = 0;
    double neg[4] = {-1.0,1.0,1.0,1.0}, mat[64];
    for (int j = 0; j < 64; ++j) mat[j] = j == 63 ? (double)NAN : 1.0;
    for (int t = 0; t < 14; ++t) {
        bad = good;
        switch (t) {
        case 0: bad.n[0] = 0; break;
        case 1: bad.n[0] = bad.n[1] = bad.n[2] = INT_MAX-1; break;
        case 2: bad.spacing[1] = NULL; break;
        case 3: bad.spacing[0] = neg; break;
        case 4: bad.courant = 1.1; break;
        case 5: bad.eps_r = mat; break;
        case 6: bad.mu_r = mat; break;
        case 7: bad.sigma_e = mat; break;
        case 8: bad.sigma_m = mat; break;
        case 9: bad.face[5] = 12; break;
        default:
            bad.face[0] = bad.face[1] = MK_FDTD_CPML;
            bad.pml[0] = bad.pml[1] = (mk_fdtd_pml){2,3.0,1.0,2.0,0.0};
            if (t == 10) bad.pml[1].cells = 3;
            if (t == 11) bad.pml[0].kappa_max = 0.5;
            if (t == 12) bad.pml[0].sigma_max = HUGE_VAL;
            if (t == 13) bad.pml[0].alpha_max = -1.0;
        }
        if (mk_fdtd_init(&s,&bad) || mk_fdtd_point(&s,2,1,2,1) != 3.0) ++misses;
    }
    int fails = fd_bound("invalid grid replacements or changed prior state",(double)misses,0.0);
    mk_fdtd_excitation invalid[] = {{1,{2,1,1},9.0,1},{0,{1,1,1},(double)NAN,1}};
    mk_fdtd_port longp = {.axis=0,.start={1,1,1},.count=INT_MAX,.resistance=50.0};
    misses = mk_fdtd_step(&s,&longp,2.0) + mk_fdtd_step_sources(&s,NULL,0.0,invalid,2);
    misses += s.steps != 0 || mk_fdtd_point(&s,1,2,1,1) != 0.0;
    fails += fd_bound("invalid drive acceptance or partial step",(double)misses,0.0);
    double freq[2] = {0.0,-1.0}, re[32] = {0}, im[32] = {0};
    misses = mk_fdtd_dft(freq,2,0.25,0.5,3.0,re,im) +
             mk_fdtd_dft_plane(&s,1,2,2,freq,2,re,im);
    misses += re[0] != 0.0 || im[0] != 0.0;
    misses += !isnan(mk_fdtd_current(&s,0,0,0,0,4,2)) ||
              !isnan(mk_fdtd_voltage(&s,0,3,1,1,INT_MAX)) ||
              !isnan(mk_fdtd_point(&s,2,0,0,4));
    fails += fd_bound("invalid probe geometry or partial Fourier sum",(double)misses,0.0);
    mk_fdtd_free(&s);
    mk_fdtd_free(&s);
    return fails;
}

static uint64_t fd_bytes(uint64_t h, const double *x, size_t n, FILE *raw)
{
    const unsigned char *v = (const unsigned char *)x;
    if (raw) (void)fwrite(x,sizeof *x,n,raw);
    for (size_t j = 0; j < n*sizeof(double); ++j) h = (h ^ v[j])*UINT64_C(1099511628211);
    return h;
}

static int fd_slabs(FILE *raw)
{
    enum { N = 17 };
    double widths[N], zr[N*N] = {0}, zi[N*N] = {0};
    for (int i = 0; i < N; ++i) widths[i] = 0.001*(1.0+0.015*i);
    mk_fdtd_config cfg = {0};
    cfg.courant = 0.81;
    for (int a = 0; a < 3; ++a) {
        cfg.n[a] = N; cfg.spacing[a] = widths;
        for (int side = 0; side < 2; ++side) {
            cfg.face[2*a+side] = MK_FDTD_CPML;
            cfg.pml[2*a+side] = (mk_fdtd_pml){3,3.0,5.0,3.5,0.15};
        }
    }
    mk_fdtd s = {0};
    if (!mk_fdtd_init(&s,&cfg)) return fd_bound("slab setup",1,0);
    double freq = 0.125/s.dt;
    for (int a = 0; a < 3; ++a)
        for (int i = 1; i < N-1; ++i)
            for (int j = 1; j < N-1; ++j)
                for (int k = 1; k < N-1; ++k)
                    mk_fdtd_source(&s,a,i,j,k,0.015625*((i+3*j+5*k+7*a)%19-9),1);
    for (int t = 0; t < 16; ++t) {
        mk_fdtd_step(&s,NULL,0.0);
        mk_fdtd_dft_plane(&s,0,3,4,&freq,1,zr,zi);
    }
    uint64_t h = UINT64_C(14695981039346656037);
    h = fd_bytes(h,s.storage_,6*s.sites,raw);
    for (int comp = 0; comp < 6; ++comp)
        for (int term = 0; term < 2; ++term)
            h = fd_bytes(h,s.memory_[comp][term],s.layer_[comp/3][(comp%3+1+term)%3].size,raw);
    h = fd_bytes(fd_bytes(h,zr,N*N,raw),zi,N*N,raw);
    printf("BITS  graded slabs, fields, CPML memory and plane DFT %016" PRIx64 "\n",h);
    mk_fdtd_free(&s);
    return raw && ferror(raw) ? 1 : 0;
}

static int fdtd_checks(void)
{
    int fails = fd_materials();
    fails += fd_probes();
    fails += fd_drives();
    fails += fd_multiple_ports();
    fails += fd_fourier();
    fails += fd_profiles();
    fails += fd_walls();
    fails += fd_refusals();
    fails += fd_slabs(NULL);
    return fails;
}
#endif
