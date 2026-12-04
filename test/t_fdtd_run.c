/* mk_fdtd_run against mk_fdtd_step_ports: every field, port current and trace, on shapes that put walls, absorbing
   layers, material steps, sheets, ports and traces on and beside the cuts between blocks. Then the byte identity of
   one long call and its pieces, and at 1 and several threads; volts and currents in one array. */
#include "../include/mk_fdtd_ade.h"
#include "../include/mk_fdtd_run.h"
#include "../include/mk_fdtd_metal.h"
#include "../include/mk_fdtd_shield.h"
#include "t.h"
#ifdef _OPENMP
#include <omp.h>
#endif

enum run_case { UNIFORM, GRADED, ABSORBERS, UNEVEN, MAGNETIC_WALLS, DENSE, SHEETS, NARROW, RUN_CASES };
static const char *const run_name[] = {"uniform closed box","graded, lossy layers","absorbers on six faces",
    "absorbers of six depths, one face magnetic","magnetic walls","coefficients that differ at every site",
    "zero-thickness sheets","too few rows for two blocks"};
enum { NP = 3, NT = 4, NX = 17, NY = 95, NZ = 43, STEPS = 61 };

static int run_grid(mk_fdtd *s, enum run_case kind)
{
    const int ny = kind == NARROW ? 21 : NY;
    static double x[NX], y[NY], z[NZ], eps[NX*NY*NZ], mu[NX*NY*NZ], loss[NX*NY*NZ];
    int even = kind == UNIFORM || kind == SHEETS;
    for (int i = 0; i < NX; ++i) x[i] = .001*(even ? 1.0 : 1.0+i%3*.13);
    for (int j = 0; j < ny; ++j) y[j] = .001*(even ? 1.0 : 1.0+j%4*.09);
    for (int k = 0; k < NZ; ++k) z[k] = .001*(even ? 1.0 : 1.0+k%5*.07);
    mk_fdtd_config cfg = {.n={NX,ny,NZ},.spacing={x,y,z},.courant=.83};
    if (kind != UNIFORM) {
        for (int i = 0; i < NX; ++i) for (int j = 0; j < ny; ++j) for (int k = 0; k < NZ; ++k) {
            size_t u = ((size_t)i*(size_t)ny+(size_t)j)*NZ+(size_t)k;
            int m = kind == DENSE ? (5*i+3*j+7*k)%11 : (k >= 11 && k < 17)+(i > 5 && j > 20 && k > 25);
            eps[u] = 1.1+.25*m, mu[u] = 1.0+.0625*m, loss[u] = .005*m;
        }
        cfg.eps_r = eps, cfg.mu_r = mu, cfg.sigma_e = loss, cfg.sigma_m = loss;
    }
    if (kind == ABSORBERS || kind == UNEVEN)
        for (int f = 0; f < 6; ++f) {
            cfg.face[f] = MK_FDTD_CPML;
            cfg.pml[f] = (mk_fdtd_pml){kind == UNEVEN ? 2+f%4 : 5,2.7,.81,2.25,.017};
        }
    if (kind == UNEVEN) cfg.face[2] = MK_FDTD_PMC, cfg.pml[5].cells = 13;
    if (kind == MAGNETIC_WALLS) for (int f = 0; f < 6; ++f) cfg.face[f] = f == 3 ? MK_FDTD_PEC : MK_FDTD_PMC;
    if (!mk_fdtd_init(s,&cfg)) return 0;
    if (kind == SHEETS)
        for (int a = 0; a < 2; ++a) for (int i = 3; i < NX-2; ++i) for (int j = 4; j < ny-3; ++j) {
            size_t u = mk_fdtd_index(s,i,j,19);
            s->keep_[a][u] = 0.0, s->drive_[a][u] = 0.0;
            /* A second sheet beside the wall, and one that covers all but the end of its rows. */
            if (i < 9) s->keep_[a][u-18] = 0.0, s->drive_[a][u-18] = 0.0;
            if (i == 11) for (size_t w = u-19; w < u+23; ++w) s->keep_[a][w] = 0.0, s->drive_[a][w] = 0.0;
        }
    t_state = 88172645463325252ULL+(unsigned)kind;
    for (int c = 0; c < 6; ++c) for (int i = 0; i <= NX; ++i) for (int j = 0; j <= ny; ++j) for (int k = 0; k <= NZ; ++k) {
        const int q[3] = {i,j,k};
        double v = t_rand()*(c < 3 ? 1.0 : 1.0/377.0);
        if (mk_fdtd_valid_(s,c,q) && !mk_fdtd_fixed_(s,c,q) && s->drive_[c][mk_fdtd_index(s,i,j,k)] != 0.0)
            s->field[c][mk_fdtd_index(s,i,j,k)] = v;
    }
    return 1;
}

static double run_apart(const mk_fdtd *a, const mk_fdtd *b)
{
    double worst = 0.0;
    for (int g = 0; g < 2; ++g) {
        double big = 0.0, off = 0.0;
        for (int c = 3*g; c < 3*g+3; ++c) for (size_t u = 0; u < a->sites; ++u) {
            double d = fabs(a->field[c][u]-b->field[c][u]);
            big = fmax(big,fabs(a->field[c][u]));
            off = d >= 0.0 ? fmax(off,d) : (double)INFINITY;
        }
        worst = fmax(worst,off/big);
    }
    return worst;
}

static double list_apart(const double *a, const double *b, size_t n)
{
    double big = 0.0, off = 0.0;
    for (size_t k = 0; k < n; ++k) {
        double d = fabs(a[k]-b[k]);
        big = fmax(big,fabs(a[k]));
        off = d >= 0.0 ? fmax(off,d) : (double)INFINITY;
    }
    return big > 0.0 ? off/big : (double)INFINITY;
}

static int same_bytes(const mk_fdtd *a, const mk_fdtd *b)
{
    for (int c = 0; c < 6; ++c) if (memcmp(a->field[c],b->field[c],a->sites*sizeof(double))) return 0;
    return a->steps == b->steps;
}

static double volts[STEPS*NP], amps[3][STEPS*NP], seen[3][NT][STEPS];

/* A grid long enough in y for blocks, with a foil sheet (kind 0) or surface-impedance metal (kind 1) at i >= 4:
   both are effect slots that the blocked steps do not run. */
enum { EX = 8, EY = 120, EZ = 8 };
static int effect_grid(mk_fdtd *s, int kind)
{
    static double d[EY];
    static unsigned char in[EX*EY*EZ];
    static int label[EX*EY*EZ];
    for (int j = 0; j < EY; ++j) d[j] = .01;
    for (int i = 0; i < EX; ++i) for (int j = 0; j < EY; ++j) for (int k = 0; k < EZ; ++k)
        in[(i*EY+j)*EZ+k] = i >= 4, label[(i*EY+j)*EZ+k] = i >= 4;
    mk_fdtd_config cfg = {.n={EX,EY,EZ},.spacing={d,d,d},.courant=.8};
    int ok;
    if (kind == 0) {
        mk_fdtd_shield_law law[3];
        ok = mk_fdtd_shield_foil(law,.0008,1000.0,1.0);
        law[1] = law[2] = law[0];
        ok = ok && mk_fdtd_init(s,&cfg) && mk_fdtd_set_shield(s,&cfg,in,law,8);
    } else {
        const mk_fdtd_metal_medium media[2] = {{0.0,1.0},{5.8e7,1.0}};
        ok = mk_fdtd_metal_init(s,&cfg,label,media,2,NULL,1e8,1e10,8);
    }
    return ok && mk_fdtd_source(s,MK_FDTD_HY,2,30,4,.6,1);
}

static void run_case(enum run_case kind)
{
    const int ny = kind == NARROW ? 21 : NY, cut = (ny+1)/2;
    /* 96 rows make four blocks of 24: the cuts are at 24, 48 and 72. One port is on the middle cut, one a row before it
       and one by the far edge; the traces sit on and across that cut. */
    const mk_fdtd_port port[NP] = {{2,{8,cut,9},4,50.0},{2,{9,cut-1,20},1,0.0},{2,{6,ny-7,12},7,75.0}};
    mk_fdtd_trace trace[3][NT];
    const mk_fdtd_trace at[NT] = {{0,{7,cut-1,10},NULL},{3,{8,cut-1,10},NULL},{5,{7,cut,14},NULL},{2,{9,cut-1,20},NULL}};
    mk_fdtd plain = {0}, whole = {0}, parts = {0};
    int ok = run_grid(&plain,kind) && run_grid(&whole,kind) && run_grid(&parts,kind);
    for (int v = 0; v < 3; ++v) for (int t = 0; t < NT; ++t) trace[v][t] = at[t], trace[v][t].values = seen[v][t];
    for (int n = 0; n < STEPS; ++n) for (int e = 0; e < NP; ++e) volts[n*NP+e] = e == 2 ? 0.0 : sin(.21*n+e);
    mk_fdtd_terminal terminal[NP];
    for (int e = 0; e < NP; ++e) terminal[e] = (mk_fdtd_terminal){.port=port[e]};
    for (int n = 0; ok && n < STEPS; ++n) {
        for (int e = 0; e < NP; ++e) terminal[e].voltage = volts[n*NP+e];
        ok = mk_fdtd_step_ports(&plain,terminal,NP,NULL,0);
        for (int e = 0; e < NP; ++e) amps[0][n*NP+e] = terminal[e].current;
        for (int t = 0; t < NT; ++t) seen[0][t][n] = mk_fdtd_point(&plain,at[t].component,at[t].at[0],at[t].at[1],at[t].at[2]);
    }
    ok = ok && mk_fdtd_run(&whole,STEPS,port,NP,volts,amps[1],trace[1],NT);
    double field = ok ? run_apart(&plain,&whole) : (double)INFINITY, current = list_apart(amps[0],amps[1],STEPS*NP), record = 0.0;
    for (int t = 0; t < NT; ++t) record = fmax(record,list_apart(seen[0][t],seen[1][t],STEPS));
    CHECK(ok && field < 2e-13 && current < 2e-13 && record < 2e-12 && plain.steps == whole.steps,
          "%s: %d steps at once against plain steps, relative: fields %.1e, currents %.1e, traces %.1e",
          run_name[kind],STEPS,field,current,record);
    int done = 0;
    static const int piece[] = {1,2,7,13,6,0,STEPS-29};
    for (size_t p = 0; ok && p < sizeof piece/sizeof *piece; done += piece[p++]) {
        for (int t = 0; t < NT; ++t) trace[2][t].values = seen[2][t]+done;
        ok = mk_fdtd_run(&parts,(uint64_t)piece[p],port,NP,volts+done*NP,amps[2]+done*NP,trace[2],NT);
    }
    CHECK(ok && done == STEPS && same_bytes(&whole,&parts) && !memcmp(amps[1],amps[2],sizeof amps[1]) &&
          !memcmp(seen[1],seen[2],sizeof seen[1]), "%s: seven calls of 0 to 32 steps give the bytes of one",run_name[kind]);
    /* Plain steps after a run, so that the layers' histories count too. */
    for (int n = 0; ok && n < 12; ++n) ok = mk_fdtd_step(&plain,NULL,0.0) && mk_fdtd_step(&whole,NULL,0.0);
    field = ok ? run_apart(&plain,&whole) : (double)INFINITY;
    CHECK(ok && field < 2e-13, "%s: 12 plain steps more after each, fields %.1e",run_name[kind],field);
    mk_fdtd_free(&plain), mk_fdtd_free(&whole), mk_fdtd_free(&parts);
}

int main(void)
{
    for (int k = 0; k < RUN_CASES; ++k) run_case((enum run_case)k);
#ifdef _OPENMP
    {
        mk_fdtd one = {0}, many = {0};
        int threads = omp_get_max_threads(), ok = run_grid(&one,UNEVEN) && run_grid(&many,UNEVEN);
        omp_set_num_threads(1);
        ok = ok && mk_fdtd_run(&one,STEPS,NULL,0,NULL,NULL,NULL,0);
        omp_set_num_threads(5);
        ok = ok && mk_fdtd_run(&many,STEPS,NULL,0,NULL,NULL,NULL,0);
        omp_set_num_threads(threads);
        CHECK(ok && same_bytes(&one,&many),"1 and 5 threads give the same bytes");
        mk_fdtd_free(&one), mk_fdtd_free(&many);
    }
#endif
    {
        mk_fdtd a = {0}, b = {0};
        const mk_fdtd_port along_x = {0,{4,20,9},3,50.0}, outside = {2,{4,20,40},9,50.0};
        mk_fdtd_terminal t = {.port=along_x};
        int ok = run_grid(&a,ABSORBERS) && run_grid(&b,ABSORBERS);
        for (int n = 0; ok && n < 20; ++n) t.voltage = volts[n], ok = mk_fdtd_step_ports(&a,&t,1,NULL,0);
        ok = ok && mk_fdtd_run(&b,20,&along_x,1,volts,amps[0],NULL,0);
        CHECK(ok && same_bytes(&a,&b) && amps[0][19] == t.current,"a port along x takes the plain steps, byte for byte");
        uint64_t steps = b.steps;
        double bad = (double)NAN;
        const mk_fdtd_trace nowhere = {0,{NX,1,1},seen[0][0]}, unset = {0,{3,3,3},NULL};
        CHECK(!mk_fdtd_run(NULL,1,NULL,0,NULL,NULL,NULL,0) && !mk_fdtd_run(&b,1,&outside,1,volts,amps[0],NULL,0) &&
              !mk_fdtd_run(&b,1,&along_x,1,&bad,amps[0],NULL,0) && !mk_fdtd_run(&b,1,&along_x,1,volts,NULL,NULL,0) &&
              !mk_fdtd_run(&b,1,NULL,0,NULL,NULL,&nowhere,1) && !mk_fdtd_run(&b,1,NULL,0,NULL,NULL,&unset,1) &&
              mk_fdtd_run(&b,0,NULL,0,NULL,NULL,NULL,0) && b.steps == steps && same_bytes(&a,&b),
              "refused: no grid, a port past the end, a voltage that is no number, no room for currents, two bad traces; nothing moved");
        mk_fdtd_free(&a), mk_fdtd_free(&b);
    }
    {
        mk_fdtd a = {0}, b = {0};
        static double share[NX*NY*NZ];
        for (size_t u = 0; u < NX*NY*NZ; ++u) share[u] = u%NZ > 20 ? .5 : 0.0;
        const mk_fdtd_pole pole = {.kind=MK_FDTD_DEBYE,.delta_eps=.8,.tau=4e-11,.fraction=share};
        int ok = run_grid(&a,GRADED) && run_grid(&b,GRADED) && mk_fdtd_set_poles(&a,&pole,1) && mk_fdtd_set_poles(&b,&pole,1);
        for (int n = 0; ok && n < 15; ++n) ok = mk_fdtd_step(&a,NULL,0.0);
        ok = ok && mk_fdtd_run(&b,15,NULL,0,NULL,NULL,NULL,0);
        CHECK(ok && same_bytes(&a,&b),"a dispersive material takes the plain steps, byte for byte");
        mk_fdtd_free(&a), mk_fdtd_free(&b);
    }
    for (int kind = 0; kind < 2; ++kind) {
        mk_fdtd a = {0}, b = {0};
        int ok = effect_grid(&a,kind) && effect_grid(&b,kind) && (kind ? a.metal_.step : a.sheet_.step);
        for (int n = 0; ok && n < 40; ++n) ok = mk_fdtd_step_ports(&a,NULL,0,NULL,0);
        ok = ok && mk_fdtd_run(&b,40,NULL,0,NULL,NULL,NULL,0);
        CHECK(ok && same_bytes(&a,&b),"%s takes the plain steps, byte for byte",kind ? "surface-impedance metal" : "a foil shield sheet");
        mk_fdtd_free(&a), mk_fdtd_free(&b);
    }
    {
        /* Volts and currents in one array: each step's voltages are read before its currents are written. */
        mk_fdtd a = {0}, b = {0};
        static double inout[STEPS*NP];
        const mk_fdtd_port port[NP] = {{2,{8,48,9},4,50.0},{2,{9,47,20},1,0.0},{2,{6,88,12},7,75.0}};
        for (int n = 0; n < STEPS; ++n) for (int e = 0; e < NP; ++e) volts[n*NP+e] = inout[n*NP+e] = sin(.21*n+e);
        int ok = run_grid(&a,UNIFORM) && run_grid(&b,UNIFORM) && mk_fdtd_run(&a,STEPS,port,NP,volts,amps[0],NULL,0) &&
                 mk_fdtd_run(&b,STEPS,port,NP,inout,inout,NULL,0);
        CHECK(ok && same_bytes(&a,&b) && !memcmp(amps[0],inout,sizeof inout),
              "volts and currents in one array (in place): the bytes of two arrays");
        mk_fdtd_free(&a), mk_fdtd_free(&b);
    }
    printf("wrong: %d\n",wrong);
    return wrong;
}
