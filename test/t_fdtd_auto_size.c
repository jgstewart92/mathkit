/* The axes of scenes with meshes: planes, sizes, refinement, the count, limits and refusals. */
#include "../include/mk_fdtd_auto.h"
#include "fdtd_solid_shapes.h"
#include "t.h"

typedef struct { solid part[5]; mk_fdtd_auto_material mat[5]; mk_fdtd_auto_shape shape[5]; mk_fdtd_auto_line port; mk_fdtd_auto_scene s; } line;

/* a shielded line in meters times unit: wire, filling, tape, gap and jacket; centered at (at,at), from z at */
static void make_line(line *q, int n, double unit, double at)
{
    memset(q,0,sizeof *q);
    const double r[6] = {0,0.5*unit,1.75*unit,1.775*unit,1.77502*unit,2.2*unit}; /* a 0.02 thou step: the jacket's bore */
    const int label[5] = {1,2,1,0,3};
    for (int k = 0; k < 5; ++k) if (k != 3) solid_ring(&q->part[k],n,r[k],r[k+1],at,at,at,at+4*unit,0);
    q->mat[0] = q->mat[4] = (mk_fdtd_auto_material){.eps_r=1,.mu_r=1};
    q->mat[1] = (mk_fdtd_auto_material){.eps_r=1,.mu_r=1,.sigma=5.8e7,.conductor=1};
    q->mat[2] = (mk_fdtd_auto_material){.eps_r=1.56,.mu_r=1};
    q->mat[3] = (mk_fdtd_auto_material){.eps_r=2.26,.mu_r=1};
    int m = 0;
    for (int k = 0; k < 5; ++k) if (k != 3) q->shape[m++] = (mk_fdtd_auto_shape)SOLID_SHAPE(&q->part[k],label[k],0);
    q->port = (mk_fdtd_auto_line){.start={at+r[1],at,at},.end={at+r[2],at,at},.resistance=50};
    q->s = (mk_fdtd_auto_scene){.materials=q->mat,.nmaterials=4,.shapes=q->shape,.nshapes=4,.ports=&q->port,.nports=1,
        .fmin=1e6/unit,.fmax=1e7/unit,.phase_error=0.01,.bounded=1,
        .face={MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PMC,MK_FDTD_PMC},
        .lo={at-2.4*unit,at-2.4*unit,at},.hi={at+2.4*unit,at+2.4*unit,at+4*unit}};
}

static double narrowest(const mk_fdtd_auto *p, int a, double *ratio)
{
    double least = HUGE_VAL;
    for (int j = 0; j < p->cfg.n[a]; ++j) {
        double d = p->width_[a][j];
        least = fmin(least,d);
        if (j) *ratio = fmax(*ratio,fmax(d,p->width_[a][j-1])/fmin(d,p->width_[a][j-1]));
    }
    return least;
}

static void round_line(void)
{
    static line q;
    make_line(&q,48,1e-3,0);
    mk_fdtd_auto p = {0}, two = {0}; mk_fdtd state = {0}; mk_fdtd_auto_tally t = {0}, u = {0}; mk_fdtd_auto_part part[4] = {{0}};
    const char *err = mk_fdtd_auto_count(&t,&q.s,1,1e-9,part), *err2 = mk_fdtd_auto_build(&p,&q.s,1);
    if (err || err2 || !mk_fdtd_auto_init(&state,&p)) { CHECK(0,"shielded line: %s, %s",err?err:"counted",err2?err2:"built"); return; }
    double ratio = 1, w = narrowest(&p,0,&ratio);
    for (int a = 1; a < 3; ++a) (void)narrowest(&p,a,&ratio);
    CHECK(p.cells < 200000 && w > 10e-6 && w <= 25e-6*(1+1e-9),"round line with a 25 um tape: %zu cells under 200000, narrowest %.4g um between 10 and 25",p.cells,1e6*w);
    CHECK(ratio <= 1.5*(1+1e-12) && p.growth == 1.5,"neighbors differ by %.6g at the most, 1.5 allowed",ratio);
    size_t hit = 0;
    for (int k = 0; k < 4; ++k) hit += part[k].cells > 0 && p.parts[k].cells > 0;
    CHECK(hit == 4 && part[2].across >= 0.999 && fabs(part[2].thickness-25e-6) < 1e-6 && fabs(part[0].thickness-1e-3) < 1e-5 && fabs(part[0].gap-1.25e-3) < 1e-5,
          "%zu of 4 parts hold cells; tape %.4g um thick, %.4g cells across; wire %.4g um, its gap %.5g um",hit,1e6*part[2].thickness,part[2].across,1e6*part[0].thickness,1e6*part[0].gap);
    CHECK(t.cells == (double)p.cells && t.n[0] == p.cfg.n[0] && t.smallest[0] == w && fabs(t.dt/state.dt-1) < 1e-12 && t.steps == ceil(1e-9/t.dt) && t.conductors == 2,
          "the count says %.6g cells, dt %.6g s, %.0f steps, %zu conductors; the grid has %zu and the solver %.6g",t.cells,t.dt,t.steps,t.conductors,p.cells,state.dt);
    CHECK(t.solver_bytes >= 144.0*(double)p.sites && t.plan_bytes >= 28.0*(double)p.cells && t.nforce[0] > 0 && t.force[0][0].why == MK_FDTD_AUTO_BY_PART && t.force[0][0].shape == 2 &&
          fabs(t.force[0][0].hi-t.force[0][0].lo-w) < 1e-12 && t.force[2][0].why == MK_FDTD_AUTO_BY_WAVELENGTH,
          "the narrowest cell along x is laid to the tape (cause %d, shape %d), along z to a wavelength (cause %d)",t.force[0][0].why,t.force[0][0].shape,t.force[2][0].why);

    double widest = 0, cap = MK_FDTD_C0/(q.s.fmax*sqrt(2.26)*mk_fdtd_auto_cells_per_wave(0.01));
    for (int j = 0; j < p.cfg.n[2]; ++j) widest = fmax(widest,p.width_[2][j]);
    CHECK(widest <= cap*(1+1e-9) && widest > 0.5*cap,"the widest cell along the line is %.6g m, the jacket's wavelength allows %.6g",widest,cap);
    for (int k = 0; k < 4; ++k) for (int j = 0; j < q.part[k < 3 ? k : 4].nt; ++j) { int *v = q.part[k < 3 ? k : 4].t+3*j, w0 = v[1]; v[1] = v[2]; v[2] = w0; } /* every surface turned inside out */
    err = mk_fdtd_auto_count(&u,&q.s,1,0,part);
    CHECK(!err && u.cells == t.cells && fabs(part[2].thickness-p.parts[2].thickness) < 1e-9,"the same line wound the other way: %s, %.6g cells, tape %.4g um",err?err:"counted",u.cells,1e6*part[2].thickness);

    /* refinement on the same planes */
    const double r[5] = {1,1.25,2,3,4}; double least[5], cells[5]; int even = 1, falling = 1;
    for (int k = 0; k < 5; ++k) {
        err = mk_fdtd_auto_count(&u,&q.s,r[k],0,NULL);
        if (err) { CHECK(0,"refinement %g: %s",r[k],err); return; }
        least[k] = u.smallest[0]*r[k]/w; cells[k] = u.cells;
        even &= least[k] <= 1+1e-9 && least[k] >= 0.5 && (r[k] != floor(r[k]) || (least[k] > 0.94 && u.cells == r[k]*r[k]*r[k]*cells[0]));
        falling &= !k || (cells[k] > cells[k-1] && u.smallest[0] < least[k-1]*w/r[k-1]*(1-1e-9));
    }
    CHECK(even && falling,"narrowest cell times refinement over that at 1, at 1, 1.25, 2, 3, 4: %.4f %.4f %.4f %.4f %.4f; cells r cubed at whole ones",least[0],least[1],least[2],least[3],least[4]);
    err = mk_fdtd_auto_build(&two,&q.s,2);
    int kept = !err;
    for (int a = 0; a < 3 && kept; ++a) for (int j = 0; j <= p.cfg.n[a]; ++j) if (p.reason[a][j] == MK_RGRID_FIXED) kept &= mk_fdtd_auto_vertex_(two.axis[a],two.cfg.n[a]+1,p.axis[a][j]) >= 0;
    CHECK(kept,"refinement 2 keeps every fixed plane: %d",kept);
    FILE *f = tmpfile(); char text[256]; int labels = 0;
    if (f && mk_fdtd_auto_write_axes(&p,f)) { rewind(f); while (fgets(text,sizeof text,f)) labels |= strstr(text,"\tpart\n") ? 1 : strstr(text,"\twavelength\n") ? 2 : 0; }
    if (f) fclose(f);
    CHECK(labels == 3,"the axis report names parts and wavelengths: %d expected 3",labels);
    mk_fdtd_auto_free(&p); mk_fdtd_auto_free(&two); mk_fdtd_free(&state);
}

/* The same line a meter and ten from the origin, and at a millionth of the size. */
static void elsewhere(void)
{
    static line q, o;
    make_line(&o,32,1e-3,0);
    mk_fdtd_auto p = {0}; size_t cells, held = 0;
    const char *err = mk_fdtd_auto_build(&p,&o.s,1);
    if (err) { CHECK(0,"line at the origin: %s",err); return; }
    cells = p.cells;
    for (size_t u = 0; u < p.sites; ++u) held += p.pec[u] != 0;
    const double unit[4] = {1e-3,1e-3,1e-9,1e-3}, at[4] = {1,10,0,-0.3};
    for (int k = 0; k < 4; ++k) {
        make_line(&q,32,unit[k],at[k]);
        err = mk_fdtd_auto_build(&p,&q.s,1);
        size_t now = 0;
        for (size_t u = 0; u < p.sites && !err; ++u) now += p.pec[u] != 0;
        CHECK(!err && (double)p.cells > 0.95*(double)cells && (double)p.cells < 1.05*(double)cells && fabs((double)now/(double)held-1) < 0.05,
              "line of unit %g m at %g m: %s, %zu cells and %zu held vertices; %zu and %zu at the origin in mm",unit[k],at[k],err?err:"built",p.cells,now,cells,held);
    }
    mk_fdtd_auto_free(&p);
}

/* parts a grid can miss */
static void thin(void)
{
    static solid lower, tape, upper;
    memset(&lower,0,sizeof lower); memset(&tape,0,sizeof tape); memset(&upper,0,sizeof upper);
    for (int k = 0; k < 3; ++k) {
        const double z[4] = {-2e-3,0,25e-6,2e-3};
        solid_box(k == 0 ? &lower : k == 1 ? &tape : &upper,(double[]){-2e-3,-2e-3,z[k]},(double[]){2e-3,2e-3,z[k+1]},1);
    }
    for (int turned = 0; turned < 2; ++turned) {
        if (turned) { solid_turn(&lower,0.4,0.3,0,0,0); solid_turn(&tape,0.4,0.3,0,0,0); solid_turn(&upper,0.4,0.3,0,0,0); }
        mk_fdtd_auto_material mat[3] = {{.eps_r=1,.mu_r=1},{.eps_r=2,.mu_r=1},{.eps_r=9,.mu_r=1}};
        mk_fdtd_auto_shape s[3] = {SOLID_SHAPE(&lower,1,0),SOLID_SHAPE(&tape,2,0),SOLID_SHAPE(&upper,1,0)};
        mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=3,.shapes=s,.nshapes=3,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,
            .lo={-3.5e-3,-3.5e-3,-3.5e-3},.hi={3.5e-3,3.5e-3,3.5e-3},.disjoint=turned}; /* turned, the shared faces overlap by rounding */
        mk_fdtd_auto p = {0}; mk_fdtd_auto_tally t = {0}; mk_fdtd_auto_part part[3] = {{0}};
        const char *name = turned ? "turned" : "level", *err = mk_fdtd_auto_count(&t,&q,1,0,part);
        CHECK(!err && !t.missed && !t.thin && part[1].cells > 0 && part[1].across >= 0.999 && t.cells < (turned ? 3e7 : 1e5),
              "%s 25 um tape between two dielectrics: %s, %.4g cells, %.3g across it",name,err?err:"counted",t.cells,part[1].across);
        for (int a = 0; a < 3; ++a) q.min_cell[a] = 0.5e-3;
        err = mk_fdtd_auto_count(&t,&q,1,0,part);
        const char *no = mk_fdtd_auto_build(&p,&q,1);
        CHECK(!err && (t.missed+t.thin == 1) && (!part[1].cells || part[1].across < 0.999) && part[0].cells > 0 && part[2].cells > 0 && no && strstr(no,"mk_fdtd_auto_count names it") && !p.axis[0],
              "%s tape, cells of 0.5 mm asked for: %zu missed, %zu thin, %.3g across; build: %s",name,t.missed,t.thin,part[1].across,no?no:"accepted");
        if (turned) { /* smaller cells: some centers fall in the tape, others do not */
            for (int a = 0; a < 3; ++a) q.min_cell[a] = 0.08e-3;
            err = mk_fdtd_auto_count(&t,&q,1,0,part); no = mk_fdtd_auto_build(&p,&q,1);
            CHECK(!err && !t.missed && t.thin == 1 && part[1].cells > 0 && part[1].across < 0.999 && no && strstr(no,"thinner than the cells"),"turned tape on cells of 80 um: %zu thin, %.3g across; build: %s",t.thin,part[1].across,no?no:"accepted");
            for (int a = 0; a < 3; ++a) q.min_cell[a] = 0.5e-3;
        }
        q.accept_missed = 1;
        no = mk_fdtd_auto_build(&p,&q,1);
        CHECK(!no && p.nparts == 3 && p.parts[0].cells > 0 && p.parts[1].cells < 0.1*p.parts[0].cells,"%s tape accepted as missed: %s, %g cells hold it",name,no?no:"built",no?0:p.parts[1].cells);
        mk_fdtd_auto_free(&p);
    }
}

/* A dielectric wedge thins out to nothing. Weighted by area and length its rays hold 1600 mm3 from the two sides, 800
   from the back and 1600 from the ends, so a twentieth of all is the sides' share below sqrt(0.05*4000/1600) of the back. */
static void wedge(void)
{
    static solid m;
    memset(&m,0,sizeof m); solid_ring(&m,3,0,1,0,0,0,40,0); /* corners replaced: a knife 20 long, 2 thick at its back */
    const double xy[3][2] = {{0,0},{20e-3,-1e-3},{20e-3,1e-3}};
    for (int k = 0; k < 6; ++k) { m.v[3*k] = xy[k%3][0]; m.v[3*k+1] = xy[k%3][1]; m.v[3*k+2] *= 1e-3; }
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.eps_r=4,.mu_r=1}};
    mk_fdtd_auto_shape s = SOLID_SHAPE(&m,1,0);
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=&s,.nshapes=1,.fmin=1e8,.fmax=1e9,.phase_error=0.02,.bounded=1,.lo={-5e-3,-5e-3,-5e-3},.hi={25e-3,5e-3,45e-3},
        .face={MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML}};
    mk_fdtd_auto_tally t = {0}; mk_fdtd_auto_part part = {0};
    const char *err = mk_fdtd_auto_count(&t,&q,1,0,&part);
    CHECK(!err && fabs(part.thickness/(2e-3*sqrt(0.125))-1) < 0.05 && !t.missed,"wedge 2 mm thick at its back: %s, taken as %.4g um, %.4g expected, %.4g cells",err?err:"counted",1e6*part.thickness,2e3*sqrt(0.125),t.cells);
}

/* a rod resting on a plate along a corner: they touch, and the wedge between them is no gap to resolve */
static void contact(void)
{
    static solid rod, plate;
    memset(&rod,0,sizeof rod); memset(&plate,0,sizeof plate);
    solid_ring(&rod,24,0,0.5e-3,0,0.5e-3,0,4e-3,0); solid_box(&plate,(double[]){-2e-3,-0.3e-3,0},(double[]){2e-3,0,4e-3},1);
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_shape s[2] = {SOLID_SHAPE(&rod,1,0),SOLID_SHAPE(&plate,1,0)};
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=s,.nshapes=2,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,.lo={-3e-3,-1e-3,-1e-3},.hi={3e-3,2e-3,5e-3},
        .face={MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC,MK_FDTD_PMC}}; /* a conducting wall would be one more conductor */
    mk_fdtd_auto_tally t = {0}, u = {0}; mk_fdtd_auto_part part[2] = {{0}}, far_[2] = {{0}};
    const char *err = mk_fdtd_auto_count(&t,&q,1,0,part);
    for (int k = 0; k < rod.nv; ++k) rod.v[3*k+1] += 0.05e-3;
    const char *err2 = mk_fdtd_auto_count(&u,&q,1,0,far_);
    CHECK(!err && !err2 && part[0].gap == 0 && part[0].slot == 0 && far_[0].gap > 0.05e-3 && u.cells > 2*t.cells,
          "a rod on a plate: %s, %.4g cells, gap %.3g um; lifted by 50 um: %.4g cells, gap %.4g um",err?err:"counted",t.cells,1e6*part[0].gap,u.cells,1e6*far_[0].gap);
}

/* labels of the sets of vertices that held edges join; how many vertices of b have a's label */
static int joined(const mk_fdtd_auto *p, const double a[3], const double b[3])
{
    const int *n = p->cfg.n; const size_t step[3] = {(size_t)(n[1]+1)*(size_t)(n[2]+1),(size_t)n[2]+1,1};
    size_t *stack = malloc(p->sites*sizeof *stack), top = 0, u = 0, v = 0; unsigned char *seen = calloc(p->sites,1); int result = -1;
    if (!stack || !seen) goto done;
    for (int d = 0; d < 3; ++d) { int i = 0, j = 0; while (p->axis[d][i+1] <= a[d]) ++i; while (p->axis[d][j+1] <= b[d]) ++j; u += (size_t)i*step[d]; v += (size_t)j*step[d]; }
    seen[u] = 1; stack[top++] = u;
    while (top) {
        size_t w = stack[--top]; size_t q[3] = {w/step[0],w/step[1]%((size_t)n[1]+1),w%((size_t)n[2]+1)};
        for (int d = 0; d < 3; ++d) {
            if (q[d] < (size_t)n[d] && (p->pec[w]>>d&1) && !seen[w+step[d]]) { seen[w+step[d]] = 1; stack[top++] = w+step[d]; }
            if (q[d] && (p->pec[w-step[d]]>>d&1) && !seen[w-step[d]]) { seen[w-step[d]] = 1; stack[top++] = w-step[d]; }
        }
    }
    result = seen[v];
done:
    free(stack); free(seen);
    return result;
}

/* two bars 0.1 mm apart that no port joins, beside a third that touches one; turned against the grid */
static void gaps(void)
{
    static solid a, b, c;
    memset(&a,0,sizeof a); memset(&b,0,sizeof b); memset(&c,0,sizeof c);
    solid_box(&a,(double[]){-1e-3,-1.05e-3,-1e-3},(double[]){1e-3,-0.05e-3,1e-3},1); solid_box(&b,(double[]){-1e-3,0.05e-3,-1e-3},(double[]){1e-3,1.05e-3,1e-3},1);
    solid_box(&c,(double[]){-1e-3,1.05e-3,-1e-3},(double[]){1e-3,1.5e-3,1e-3},1);
    double ends[2][3] = {{0,-0.5e-3,0},{0,0.5e-3,0}};
    for (int turned = 0; turned < 2; ++turned) {
        if (turned) {
            solid_turn(&a,0.35,0,0,0,0); solid_turn(&b,0.35,0,0,0,0); solid_turn(&c,0.35,0,0,0,0);
            for (int k = 0; k < 2; ++k) { double y = ends[k][1]; ends[k][0] = -sin(0.35)*y; ends[k][1] = cos(0.35)*y; }
        }
        mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
        mk_fdtd_auto_shape s[3] = {SOLID_SHAPE(&a,1,0),SOLID_SHAPE(&b,1,0),SOLID_SHAPE(&c,1,0)};
        mk_fdtd_auto_line port = {.start={-2e-3,-2e-3,-2e-3},.end={-1.8e-3,-2e-3,-2e-3},.resistance=50,.open=3};
        mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=s,.nshapes=3,.ports=&port,.nports=1,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,
            .face={MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML},.lo={-3e-3,-3e-3,-3e-3},.hi={3e-3,3e-3,3e-3}};
        mk_fdtd_auto p = {0}; mk_fdtd_auto_tally t = {0}; mk_fdtd_auto_part part[3] = {{0}};
        const char *err = mk_fdtd_auto_build(&p,&q,1), *err2 = mk_fdtd_auto_count(&t,&q,1,0,part);
        int open = err ? -1 : joined(&p,ends[0],ends[1]);
        CHECK(!err && !err2 && open == 0 && fabs(part[0].slot-0.1e-3) < 2e-6 && part[0].gap == 0,"%s bars 0.1 mm apart: %s, slot %.4g um, joined on the grid %d",
              turned?"turned":"level",err?err:"built",1e6*part[0].slot,open);
        q.cells_slot = -1; q.accept_missed = 1;
        for (int d = 0; d < 3; ++d) q.min_cell[d] = 0.4e-3;
        err = mk_fdtd_auto_build(&p,&q,1);
        if (turned) CHECK(!err && joined(&p,ends[0],ends[1]) == 1,"the same with the gap unasked for and 0.4 mm cells: %s, joined %d expected 1",err?err:"built",err?-1:joined(&p,ends[0],ends[1]));
        mk_fdtd_auto_free(&p);
    }
    /* a port between them makes the gap the driven one */
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
    memset(&a,0,sizeof a); memset(&b,0,sizeof b);
    solid_box(&a,(double[]){-1e-3,-1.05e-3,-1e-3},(double[]){1e-3,-0.05e-3,1e-3},1); solid_box(&b,(double[]){-1e-3,0.05e-3,-1e-3},(double[]){1e-3,1.05e-3,1e-3},1);
    mk_fdtd_auto_shape s[2] = {SOLID_SHAPE(&a,1,0),SOLID_SHAPE(&b,1,0)};
    mk_fdtd_auto_line port = {.start={0,-0.05e-3,1e-3},.end={0,0.05e-3,1e-3},.resistance=50};
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=s,.nshapes=2,.ports=&port,.nports=1,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.cells_gap=6};
    mk_fdtd_auto p = {0}; mk_fdtd_auto_tally t = {0}; mk_fdtd_auto_part part[2] = {{0}};
    const char *err = mk_fdtd_auto_build(&p,&q,1), *err2 = mk_fdtd_auto_count(&t,&q,1,0,part);
    int named = 0;
    for (int j = 0; j <= p.cfg.n[1] && !err; ++j) named += p.reason[1][j] == MK_FDTD_AUTO_REASON_GAP;
    CHECK(!err && !err2 && p.ports[0].count == 6 && named > 0 && t.force[1][0].why == MK_FDTD_AUTO_BY_GAP && fabs(part[0].gap-0.1e-3) < 1e-6,
          "a port across the gap, 6 cells asked for: %s, %d edges, gap %.4g um",err?err:"built",err?0:p.ports[0].count,1e6*part[0].gap);
    port.start[1] = -0.5e-3;
    err = mk_fdtd_auto_build(&p,&q,1);
    CHECK(err && strstr(err,"crosses a conductor"),"a port that runs into a bar: %s",err?err:"accepted");
    mk_fdtd_auto_free(&p);
}

static void metals(void)
{
    static line q;
    make_line(&q,32,1e-3,0);
    mk_fdtd_auto_tally flag = {0}, sigma = {0}, t = {0}; mk_fdtd_auto_part part[4] = {{0}};
    const char *err = mk_fdtd_auto_count(&flag,&q.s,1,0,NULL);
    q.mat[1].conductor = 0;
    const char *err2 = mk_fdtd_auto_count(&sigma,&q.s,1,0,part);
    CHECK(!err && !err2 && flag.cells == sigma.cells && sigma.conductors == 2 && part[0].conductor == 2 && part[1].conductor == 0,
          "copper given by its conductivity: %s, %.6g cells as with the flag's %.6g, part 0 marked %d",err2?err2:"counted",err2?0:sigma.cells,flag.cells,part[0].conductor);
    q.mat[1].conductor = -1;
    err = mk_fdtd_auto_count(&t,&q.s,1,0,NULL);
    CHECK(err || t.cells > 1e6*flag.cells,"cells that resolve copper's skin, asked for: %s, %.3g cells",err?err:"counted",err?0:t.cells);
    q.mat[1].conductor = 0; q.mat[1].sigma = 5.8e7; q.s.fmin = 1e6; q.s.fmax = 2e6; /* 66 um deep at 1 MHz; the tape is 25 um */
    err = mk_fdtd_auto_count(&t,&q.s,1,0,NULL);
    CHECK(err && strstr(err,"conductor to 1"),"a 25 um tape at 1 MHz: %s",err?err:"accepted");
    /* the same block as a box, without any mesh */
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.eps_r=1,.mu_r=1,.sigma=5.8e7}};
    mk_fdtd_auto_shape box = {.kind=MK_FDTD_AUTO_BOX,.material=1,.hi={1e-3,2e-3,3e-3}};
    mk_fdtd_auto_scene s = {.materials=mat,.nmaterials=2,.shapes=&box,.nshapes=1,.fmin=1e10,.fmax=2e10,.phase_error=0.02};
    err = mk_fdtd_auto_count(&t,&s,1,0,part);
    CHECK(!err && t.cells < 1e6 && part[0].conductor == 2 && part[0].cells > 0 && t.force[0][0].why == MK_FDTD_AUTO_BY_PITCH && t.force[0][0].shape == 0,
          "a copper box in air: %s, %.4g cells, pitch laid to shape %d",err?err:"counted",err?0:t.cells,t.force[0][0].shape);
}

static void refusals(void)
{
    static line q;
    make_line(&q,16,1e-3,0);
    mk_fdtd_auto p = {0}; mk_fdtd_auto_tally t = {0};
    const char *err = mk_fdtd_auto_build(&p,&q.s,1);
    double *before = p.axis[0]; size_t cells = p.cells;
    if (err || mk_fdtd_auto_count(&t,&q.s,1,0,NULL)) { CHECK(0,"refusal fixture: %s",err?err:"not counted"); return; }
    q.s.max_cells = (double)cells; err = mk_fdtd_auto_build(&p,&q.s,1);
    const char *low; q.s.max_cells = (double)cells-1; low = mk_fdtd_auto_build(&p,&q.s,1);
    before = err ? before : p.axis[0];
    const char *free_count = mk_fdtd_auto_count(&t,&q.s,1,0,NULL);
    CHECK(!err && low && strstr(low,"limit") && p.axis[0] == before && !free_count,"a limit of %zu cells takes the grid, one fewer: %s; counting under it: %s",cells,low?low:"accepted",free_count?free_count:"counted");
    q.s.max_cells = 0; q.s.max_bytes = t.plan_bytes+t.solver_bytes; err = mk_fdtd_auto_build(&p,&q.s,1);
    q.s.max_bytes *= 0.999; low = mk_fdtd_auto_build(&p,&q.s,1);
    CHECK(!err && low && strstr(low,"limit"),"a limit of %.4g bytes takes the grid, 0.1 %% fewer: %s",t.plan_bytes+t.solver_bytes,low?low:"accepted");
    q.s.max_bytes = 1e9; low = mk_fdtd_auto_build(&p,&q.s,400);
    CHECK(low && strstr(low,"limit"),"refinement 400 under a limit of 1 GB: %s",low?low:"accepted");
    q.s.max_bytes = 0;
    struct { const char *what; double *where; double value; } bad[5] = {{"cells_part",&q.s.cells_part,-1},{"cells_gap",&q.s.cells_gap,(double)NAN},{"cells_slot",&q.s.cells_slot,(double)INFINITY},
        {"min_cell",&q.s.min_cell[1],-1e-6},{"max_bytes",&q.s.max_bytes,-1}};
    int refused = 0;
    for (int k = 0; k < 5; ++k) { double keep = *bad[k].where; *bad[k].where = bad[k].value; refused += mk_fdtd_auto_build(&p,&q.s,1) != NULL; *bad[k].where = keep; }
    CHECK(refused == 5,"sizes and limits that are negative or not finite: %d of 5 refused",refused);
    mk_fdtd_pole pole = {.kind=MK_FDTD_DEBYE,.delta_eps=1,.tau=1e-11};
    q.mat[1].poles = &pole; q.mat[1].npoles = 1; err = mk_fdtd_auto_build(&p,&q.s,1); q.mat[1].npoles = 0;
    q.mat[0].conductor = 1; low = mk_fdtd_auto_build(&p,&q.s,1); q.mat[0].conductor = 0;
    CHECK(err && strstr(err,"poles") && low && strstr(low,"background"),"a conductor with poles: %s; a conducting background: %s",err?err:"accepted",low?low:"accepted");
    q.shape[0].priority = 1; q.s.lo[0] = -2.1e-3; err = mk_fdtd_auto_build(&p,&q.s,1); q.s.lo[0] = -2.4e-3;
    CHECK(err && strstr(err,"outside"),"a mesh past the domain: %s",err?err:"accepted");
    /* two equal boxes: found unless the caller vouches for them */
    static solid a, b;
    memset(&a,0,sizeof a); memset(&b,0,sizeof b);
    solid_box(&a,(double[]){-2e-3,-2e-3,0},(double[]){2e-3,2e-3,1e-3},1); solid_box(&b,(double[]){-1e-3,-1e-3,0.5e-3},(double[]){1e-3,1e-3,2e-3},1);
    mk_fdtd_auto_shape s[2] = {SOLID_SHAPE(&a,1,0),SOLID_SHAPE(&b,2,0)};
    mk_fdtd_auto_scene o = {.materials=q.mat,.nmaterials=3,.shapes=s,.nshapes=2,.fmin=1e9,.fmax=1e10,.phase_error=0.02};
    err = mk_fdtd_auto_count(&t,&o,1,0,NULL); o.disjoint = 1; low = mk_fdtd_auto_count(&t,&o,1,0,NULL);
    CHECK(err && strstr(err,"overlapping") && !low,"overlapping meshes of equal priority: %s; with disjoint set: %s",err?err:"accepted",low?low:"taken");
    CHECK(mk_fdtd_auto_count(NULL,&o,1,0,NULL) && mk_fdtd_auto_count(&t,NULL,1,0,NULL) && mk_fdtd_auto_count(&t,&o,1,-1,NULL) && mk_fdtd_auto_build(NULL,&o,1),"null and negative arguments refused");
    mk_fdtd_auto_free(&p);
}

/* a sheet's edge keeps its place in its cell on these axes too */
static void sheet(void)
{
    static solid post;
    static const mk_poly2_i xy[] = {{0,0},{6,0},{6,4},{0,4}}; static const size_t end[] = {4};
    memset(&post,0,sizeof post); solid_ring(&post,12,0,0.4e-3,3e-3,2e-3,0,1e-3,0.2);
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_shape s[2] = {SOLID_SHAPE(&post,1,0),{.kind=MK_FDTD_AUTO_SHEET,.priority=1,.lo={0,0,1e-3},.unit=1e-3,.polygon={xy,4,end,1}}};
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=s,.nshapes=2,.fmin=5e9,.fmax=1e10,.phase_error=0.02};
    int good = 0, ratios = 0; double worst = 0;
    for (int level = 1; level <= 2; ++level) {
        mk_fdtd_auto p = {0};
        const char *err = mk_fdtd_auto_build(&p,&q,level);
        if (err) { CHECK(0,"post under a sheet: %s",err); return; }
        for (int a = 0; a < 2; ++a) for (int j = 0; j < p.cfg.n[a]; ++j) for (int e = 0; e < 2; ++e) {
            double x = e ? (a ? 4e-3 : 6e-3) : 0;
            if (!(p.axis[a][j] < x && p.axis[a][j+1] > x)) continue;
            double inside = e ? x-p.axis[a][j] : p.axis[a][j+1]-x;
            worst = fmax(worst,fabs(inside/p.width_[a][j]-sqrt(2.0)/4)); good += p.reason[a][j] == MK_RGRID_METAL && p.reason[a][j+1] == MK_RGRID_METAL;
        }
        double ratio = 1;
        for (int a = 0; a < 3; ++a) (void)narrowest(&p,a,&ratio);
        ratios += ratio <= 1.5*(1+1e-12);
        mk_fdtd_auto_free(&p);
    }
    CHECK(good == 8 && worst < 1e-9 && ratios == 2,"a sheet over a post: %d of 8 edges inside a cell at sqrt(2)/4, off by %.2g; ratios within 1.5 in %d of 2 grids",good,worst,ratios);
}

/* A plate 0.05 mm thick between two slabs 0.08 mm from it, a box whose face lies beside the plate's: 5 um off, or
   the narrowest cell the axis has anyway. */
static void beside(void)
{
    static solid plate, over, under;
    memset(&plate,0,sizeof plate); memset(&over,0,sizeof over); memset(&under,0,sizeof under);
    solid_box(&plate,(double[]){-2e-3,-1e-3,-25e-6},(double[]){2e-3,1e-3,25e-6},1);
    solid_box(&over,(double[]){-2e-3,-1e-3,105e-6},(double[]){2e-3,1e-3,405e-6},1); solid_box(&under,(double[]){-2e-3,-1e-3,-405e-6},(double[]){2e-3,1e-3,-105e-6},1);
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_shape s[4] = {SOLID_SHAPE(&plate,1,0),SOLID_SHAPE(&over,1,0),SOLID_SHAPE(&under,1,0),{.kind=MK_FDTD_AUTO_BOX,.material=1,.priority=1,.lo={2e-3,-1e-3,-25e-6},.hi={2.5e-3,1e-3,20e-6}}};
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=s,.nshapes=4,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.cells_gap=2,.bounded=1,.lo={-3e-3,-2e-3,-1e-3},.hi={3e-3,2e-3,1e-3}};
    mk_fdtd_auto p = {0}; mk_fdtd_auto_tally t = {0};
    const char *err = mk_fdtd_auto_count(&t,&q,1,0,NULL), *no = mk_fdtd_auto_build(&p,&q,1);
    const mk_fdtd_auto_move *m = t.move;
    CHECK(!err && t.nmoves == 1 && m->shape == 0 && m->axis == 2 && fabs(m->at-25e-6) < 1e-12 && fabs(m->to-m->at+5e-6) < 1e-12 && fabs(m->room-80e-6) < 1e-9 && fabs(m->share-0.0625) < 1e-5,
          "a box's face 5 um from a plate's: %s, %zu moved, shape %d by %.4g um of %.4g um, share %.4g",err?err:"counted",t.nmoves,m->shape,1e6*(m->to-m->at),1e6*m->room,m->share);
    CHECK(no && strstr(no,"shape 0: its face at z = 2.5e-05 m is at 2e-05 m on the grid") && !p.axis[0],"the same built: %s",no?no:"accepted");
    q.max_moved = 0.07; no = mk_fdtd_auto_build(&p,&q,1);
    CHECK(!no && p.nmoves == 1 && p.moves[0].share == m->share,"with a share of 0.07 allowed: %s, %zu in the plan",no?no:"built",p.nmoves);
    q.max_moved = 0.06; no = mk_fdtd_auto_build(&p,&q,1); q.max_moved = -1; err = mk_fdtd_auto_build(&p,&q,1); q.max_moved = (double)NAN;
    CHECK(no && strstr(no,"shape 0") && err && mk_fdtd_auto_build(&p,&q,1),"with 0.06: %s; a negative one and no number are refused",no?no:"accepted");
    q.max_moved = INFINITY; no = mk_fdtd_auto_build(&p,&q,1); q.max_moved = 0;
    CHECK(!no,"any share allowed: %s",no?no:"built");
    /* the same faces where another pair as near makes the axis's cells as narrow: both planes are kept */
    static solid foil;
    memset(&foil,0,sizeof foil); solid_box(&foil,(double[]){-2.5e-3,-1e-3,800e-6},(double[]){2.5e-3,1e-3,804e-6},1);
    mk_fdtd_auto_shape five[5] = {s[0],s[1],s[2],s[3],SOLID_SHAPE(&foil,1,0)};
    q.shapes = five; q.nshapes = 5;
    err = mk_fdtd_auto_build(&p,&q,1);
    int both = !err && mk_fdtd_auto_vertex_(p.axis[2],p.cfg.n[2],20e-6) >= 0 && mk_fdtd_auto_vertex_(p.axis[2],p.cfg.n[2],25e-6) >= 0; double ratio = 1, w = err ? 0 : narrowest(&p,2,&ratio);
    CHECK(both && p.nmoves == 0 && w > 3.8e-6 && ratio <= 1.5*(1+1e-12),"with a foil of 4 um elsewhere on the axis: %s, both planes kept %d, narrowest cell %.4g um, ratio %.4g",err?err:"built",both,1e6*w,ratio);
    mk_fdtd_auto_free(&p);
}

/* the same a hundred metres from 0, and with a gap of 5 um: nothing but the place may change */
static void distant(void)
{
    static solid plate, over, under;
    double cells[2][2] = {{0}}, gap[2] = {0}, share[2] = {0}; int moved[2] = {0}, told = 0, ok = 1;
    for (int far_ = 0; far_ < 2; ++far_) for (int near_ = 0; near_ < 2; ++near_) {
        const double z = far_?100:0, g = near_?5e-6:80e-6;
        memset(&plate,0,sizeof plate); memset(&over,0,sizeof over); memset(&under,0,sizeof under);
        solid_box(&plate,(double[]){-2e-3,-1e-3,z-25e-6},(double[]){2e-3,1e-3,z+25e-6},1);
        solid_box(&over,(double[]){-2e-3,-1e-3,z+25e-6+g},(double[]){2e-3,1e-3,z+405e-6},1); solid_box(&under,(double[]){-2e-3,-1e-3,z-405e-6},(double[]){2e-3,1e-3,z-105e-6},1);
        mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
        mk_fdtd_auto_shape s[4] = {SOLID_SHAPE(&plate,1,0),SOLID_SHAPE(&over,1,0),SOLID_SHAPE(&under,1,0),{.kind=MK_FDTD_AUTO_BOX,.material=1,.priority=1,.lo={2e-3,-1e-3,z-25e-6},.hi={2.5e-3,1e-3,z+20e-6}}};
        mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=s,.nshapes=4,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.cells_gap=2,.bounded=1,.lo={-3e-3,-2e-3,z-1e-3},.hi={3e-3,2e-3,z+1e-3}};
        mk_fdtd_auto_tally t = {0}; mk_fdtd_auto_part parts[4]; mk_fdtd_auto p = {0};
        ok &= !mk_fdtd_auto_count(&t,&q,1,0,parts);
        cells[far_][near_] = t.cells;
        if (near_) { gap[far_] = parts[0].gap; continue; }
        moved[far_] = (int)t.nmoves; share[far_] = t.move[0].share;
        const char *no = mk_fdtd_auto_build(&p,&q,1);
        told += no && strstr(no,"shape 0: its face at z"); mk_fdtd_auto_free(&p);
    }
    CHECK(ok && moved[0] == 1 && moved[1] == 1 && told == 2 && fabs(share[1]/share[0]-1) < 1e-6 && cells[0][0] == cells[1][0],
          "a face 5 um off its plane at 0 and at 100 m: told %d of 2 times, share %.6f and %.6f, %g and %g cells",told,share[0],share[1],cells[0][0],cells[1][0]);
    CHECK(ok && fabs(gap[0]-5e-6) < 1e-10 && fabs(gap[1]-5e-6) < 1e-10 && cells[0][1] == cells[1][1],"a gap of 5 um there: measured %.5g and %.5g um, %g and %g cells",1e6*gap[0],1e6*gap[1],cells[0][1],cells[1][1]);
}

/* a dielectric's face is measured by the thickness behind it, a conductor's without another before it too */
static void behind(void)
{
    static solid slab;
    memset(&slab,0,sizeof slab); solid_box(&slab,(double[]){-2e-3,-2e-3,0},(double[]){2e-3,2e-3,400e-6},1);
    for (int metal = 0; metal < 2; ++metal) {
        mk_fdtd_auto_material mat[3] = {{.eps_r=1,.mu_r=1},{.eps_r=3,.mu_r=1,.conductor=metal},{.eps_r=2,.mu_r=1}};
        mk_fdtd_auto_shape s[2] = {SOLID_SHAPE(&slab,1,0),{.kind=MK_FDTD_AUTO_BOX,.material=2,.priority=1,.lo={-2e-3,-2e-3,392e-6},.hi={-1e-3,2e-3,900e-6}}};
        mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=3,.shapes=s,.nshapes=2,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,.face={MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_CPML},.lo={-3e-3,-3e-3,-3e-3},.hi={3e-3,3e-3,3e-3}};
        mk_fdtd_auto p = {0};
        const char *err = mk_fdtd_auto_build(&p,&q,1);
        CHECK(!err && p.nmoves == 1 && fabs(p.moves[0].room-400e-6) < 1e-9 && fabs(p.moves[0].share-0.02) < 1e-6,"a %s slab 0.4 mm thick, its face moved by 8 um: %s, share %.4g of %.4g um",metal?"conducting":"dielectric",err?err:"built",err || !p.nmoves?0:p.moves[0].share,err || !p.nmoves?0:1e6*p.moves[0].room);
        mk_fdtd_auto_free(&p);
    }
}

/* port ends: on a conductor, beside one, on a sheet, on an outer wall, in the open by the caller's word */
static void ends(void)
{
    static solid a, b;
    static const mk_poly2_i xy[] = {{-1,-1},{1,-1},{1,1},{-1,1}}; static const size_t end[] = {4};
    memset(&a,0,sizeof a); memset(&b,0,sizeof b);
    solid_box(&a,(double[]){-1e-3,-1e-3,0},(double[]){-0.2e-3,1e-3,1e-3},1); solid_box(&b,(double[]){0.2e-3,-1e-3,0},(double[]){1e-3,1e-3,1e-3},1);
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_shape s[3] = {SOLID_SHAPE(&a,1,0),SOLID_SHAPE(&b,1,0),{.kind=MK_FDTD_AUTO_SHEET,.priority=1,.lo={0,0,2e-3},.unit=1e-3,.polygon={xy,4,end,1}}};
    const struct { const char *what; mk_fdtd_auto_line port; int open; const char *says; } c[] = { /* open: bit 0 the start is open on the grid, bit 1 the end */
        {"between the bars",{{-0.2e-3,0,0.5e-3},{0.2e-3,0,0.5e-3},50,0},0,NULL},
        {"between their corners",{{-0.2e-3,1e-3,1e-3},{0.2e-3,1e-3,1e-3},50,0},0,NULL},
        {"0.5 mm beside them",{{-0.2e-3,0,1.5e-3},{0.2e-3,0,1.5e-3},50,0},3,"port 0: its start"},
        {"from a bar to the sheet",{{-0.5e-3,0,1e-3},{-0.5e-3,0,2e-3},50,0},0,NULL},
        {"0.5 mm past both edges",{{-0.5e-3,1.5e-3,1e-3},{-0.5e-3,1.5e-3,2e-3},50,0},3,"port 0: its start"},
        {"from a wall to the open",{{0,0,-3e-3},{0,0,-1e-3},50,0},2,"port 0: its end"},
        {"the same, its end open by the caller's word",{{0,0,-3e-3},{0,0,-1e-3},50,2},0,NULL},
        {"open ends of which one is asked for",{{-0.2e-3,0,1.5e-3},{0.2e-3,0,1.5e-3},50,1},2,"port 0: its end"}};
    for (size_t k = 0; k < sizeof c/sizeof *c; ++k) {
        mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=s,.nshapes=3,.ports=&c[k].port,.nports=1,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,.cells_gap=3,.lo={-3e-3,-3e-3,-3e-3},.hi={3e-3,3e-3,3e-3}};
        mk_fdtd_auto p = {0}; mk_fdtd_auto_tally t = {0};
        const char *err = mk_fdtd_auto_count(&t,&q,1,0,NULL), *no = mk_fdtd_auto_build(&p,&q,1); int open = 0, agree = 1;
        for (size_t j = 0; j < t.nopen; ++j) open |= 1<<(t.open[j]&1);
        if (!no) for (int e = 0; e < 2; ++e) { /* the mask itself at the two vertices */
            const mk_fdtd_port *o = p.ports; int v[3] = {o->start[0],o->start[1],o->start[2]}, on = 0; v[o->axis] += e ? o->count : 0;
            const size_t step[3] = {(size_t)(p.cfg.n[1]+1)*(size_t)(p.cfg.n[2]+1),(size_t)p.cfg.n[2]+1,1}, u = (size_t)v[0]*step[0]+(size_t)v[1]*step[1]+(size_t)v[2];
            for (int d = 0; d < 3; ++d) on |= (p.pec[u]>>d&1) || (v[d] && p.pec[u-step[d]]>>d&1) || v[d] == 0 || v[d] == p.cfg.n[d];
            agree &= on || (c[k].port.open>>e&1);
        }
        CHECK(!err && open == c[k].open && agree && (no != NULL) == (c[k].says != NULL) && (!no || strstr(no,c[k].says)),"a port %s: open ends %d expected %d; %s",c[k].what,open,c[k].open,no?no:"built");
        mk_fdtd_auto_free(&p);
    }
    mk_fdtd_auto_line bad[2] = {c[0].port,c[0].port}; int refused = 0;
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=s,.nshapes=3,.ports=bad,.nports=1,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.max_cells=1}; /* told before any size: the limit would refuse it too */
    mk_fdtd_auto p = {0}; const char *err;
    bad[0].open = 4; err = mk_fdtd_auto_build(&p,&q,1); refused += err && strstr(err,"open is 0 to 3"); bad[0].open = 0;
    bad[0].resistance = (double)NAN; err = mk_fdtd_auto_build(&p,&q,1); refused += err && strstr(err,"resistance"); bad[0].resistance = 50;
    mk_fdtd_auto_pick pick = {.component=6}; q.probes = &pick; q.nprobes = 1; err = mk_fdtd_auto_build(&p,&q,1); refused += err && strstr(err,"component");
    pick = (mk_fdtd_auto_pick){.component=2,.at={0,(double)INFINITY,0}}; err = mk_fdtd_auto_build(&p,&q,1); refused += err && strstr(err,"probe outside");
    CHECK(refused == 4,"wrong ports and probes named before the grid is made: %d of 4",refused);
}

/* refinement between whole numbers: 8 equal cells become 12, and a cell that two fixed planes force stays until its size
   asks for more. finer and denser say it. */
static void between(void)
{
    static solid slab;
    memset(&slab,0,sizeof slab);
    solid_box(&slab,(double[]){-4e-3,-1e-3,0},(double[]){4e-3,1e-3,0.4e-3},1);
    mk_fdtd_auto_material mat[3] = {{.eps_r=1,.mu_r=1},{.eps_r=2,.mu_r=1},{.eps_r=3,.mu_r=1}};
    mk_fdtd_auto_shape s[2] = {SOLID_SHAPE(&slab,1,0),{.kind=MK_FDTD_AUTO_BOX,.material=2,.priority=1,.lo={-4e-3,-1e-3,0.1e-3},.hi={4e-3,1e-3,0.5e-3}}}; /* 0.4 mm each */
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=3,.shapes=s,.nshapes=2,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,.lo={-4e-3,-1e-3,0},.hi={4e-3,1e-3,0.5e-3},.face={MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_CPML,MK_FDTD_CPML,MK_FDTD_PEC,MK_FDTD_PEC}};
    const double r[6] = {1,1.25,1.5,2,2.5,3}; mk_fdtd_auto_tally t[6]; int ok = 1, right = 1; double mean[6];
    for (int k = 0; k < 6; ++k) {
        const char *err = mk_fdtd_auto_count(t+k,&q,r[k],0,NULL);
        if (err) { CHECK(0,"refinement %g: %s",r[k],err); return; }
        mean[k] = t[k].denser[0];
        ok &= fabs(t[k].smallest[2]*t[k].finer[2]/t[0].smallest[2]-1) < 1e-9 && fabs(t[k].denser[0]*t[0].n[0]/t[k].n[0]-1) < 1e-12;
        right &= !k || (t[k].cells > t[k-1].cells && t[k].smallest[2] <= t[k-1].smallest[2]*1.1);
        right &= fabs(mean[k]/r[k]-1) < 0.15 && (r[k] != floor(r[k]) || (mean[k] == r[k] && fabs(t[k].finer[2]/r[k]-1) < 0.08));
    }
    CHECK(ok && right,"mean cell along x at refinement 1, 1.25, 1.5, 2, 2.5, 3: 1/%.3f %.3f %.3f %.3f %.3f %.3f of that at 1",mean[0],mean[1],mean[2],mean[3],mean[4],mean[5]);
    int forced = 0;
    for (int j = 0; j < t[2].nforce[2]; ++j) forced += t[2].force[2][j].why == MK_FDTD_AUTO_BY_PLANES && fabs(t[2].force[2][j].hi-t[2].force[2][j].lo-0.1e-3) < 1e-12;
    CHECK(fabs(t[0].smallest[2]-0.1e-3) < 5e-6 && fabs(t[2].smallest[2]-0.1e-3) < 1e-12 && t[3].finer[2] > 1.9 && forced > 0,
          "a cell of 0.1 mm between two planes where 0.4 mm would do: %.4g um at 1, 1/%.3f of that at 1.5 and told as forced by planes (%d), 1/%.3f at 2",1e6*t[0].smallest[2],t[2].finer[2],forced,t[3].finer[2]);
}

/* a bar 2 cm from a conducting wall of the domain: the gap has its cell, and the bar its face; before a magnetic wall it asks for nothing */
static void wall(void)
{
    static solid bar;
    memset(&bar,0,sizeof bar); solid_box(&bar,(double[]){0.02,0.3,0},(double[]){0.12,0.7,0.3},0);
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_shape s = SOLID_SHAPE(&bar,1,0);
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=&s,.nshapes=1,.fmin=1e6,.fmax=6e8,.phase_error=0.05,.bounded=1,.hi={1,1,0.3},.max_moved=1e9,
        .face={MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PMC,MK_FDTD_PMC}};
    int held = 0; double off = 0; mk_fdtd_auto_part part = {0}; mk_fdtd_auto_tally t;
    for (int level = 1; level <= 8; level *= 2) {
        mk_fdtd_auto p = {0};
        const char *err = mk_fdtd_auto_build(&p,&q,level);
        if (err) { CHECK(0,"a bar beside a wall: %s",err); return; }
        double near_ = HUGE_VAL;
        for (int j = 0; j <= p.cfg.n[0]; ++j) near_ = fmin(near_,fabs(p.axis[0][j]-0.02));
        held += near_ == 0 && !p.nmoves; off = fmax(off,near_);
        mk_fdtd_auto_free(&p);
    }
    const char *err = mk_fdtd_auto_count(&t,&q,1,0,&part);
    CHECK(held == 4 && !err && fabs(part.slot/0.02-1) < 1e-9,"a bar 20 mm from a conducting wall: on its plane in %d of 4 grids, off by %.3g mm at most, the gap told as %.4g mm",held,1e3*off,1e3*part.slot);
    q.face[0] = MK_FDTD_PMC;
    const char *err2 = mk_fdtd_auto_count(&t,&q,1,0,&part);
    CHECK(!err2 && part.slot > 0.1,"  from a magnetic wall: the gap told is another wall's, %.4g mm",1e3*part.slot);
}

int main(void)
{
    round_line(); elsewhere(); thin(); wedge(); contact(); gaps(); metals(); refusals(); sheet(); beside(); distant(); behind(); ends(); between(); wall();
    return wrong;
}
