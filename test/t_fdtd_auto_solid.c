/* Solid conductors on the staggered grid: which electric edges they hold, what the edges beside them see, and that a
   closed one is closed. */
#include "../include/mk_fdtd_auto.h"
#include "fdtd_solid_shapes.h"
#include "t.h"

static size_t site(const mk_fdtd_auto *p, int i, int j, int k)
{
    return ((size_t)i*(size_t)(p->cfg.n[1]+1)+(size_t)j)*(size_t)(p->cfg.n[2]+1)+(size_t)k;
}

/* a row of samples against the same samples one by one */
static void rows(void)
{
    static solid a, b, c;
    memset(&a,0,sizeof a); memset(&b,0,sizeof b); memset(&c,0,sizeof c);
    solid_box(&a,(double[]){0,0,0},(double[]){4,3,2},1); solid_box(&a,(double[]){0,0,3},(double[]){4,3,5},1); /* on the samples' own coordinates */
    solid_ring(&b,7,0.5,1.5,0,0,-2,2,0.1); solid_turn(&b,0.3,0.7,7,2,3);     /* a tilted tube */
    solid_box(&c,(double[]){-1,-1,-1},(double[]){1,1,1},1); solid_turn(&c,0.4,0.5,2,1,2); /* tilted, set into a */
    mk_fdtd_auto_shape s[4] = {SOLID_SHAPE(&a,1,0),SOLID_SHAPE(&b,2,0),SOLID_SHAPE(&c,3,1),
        {.kind=MK_FDTD_AUTO_BOX,.material=4,.priority=2,.lo={1,0,1},.hi={2,1,4}}};
    const unsigned char conductor[4] = {1,1,0,0};
    mk_fdtd_auto_geom g = {0};
    const char *err = mk_fdtd_auto_geom_init(&g,s,4);
    mk_fdtd_auto_row_ w;
    if (err || !mk_fdtd_auto_row_init_(&w,61)) { CHECK(0,"row fixture: %s",err?err:"memory"); return; }
    double z[61];
    for (int k = 0; k < 61; ++k) z[k] = -0.5+0.125*k;
    int owner = 0, metal = 0, inside = 0, held = 0;
    for (int i = 0; i < 85; ++i) for (int j = 0; j < 45; ++j) {
        double x = -0.5+0.125*i, y = -0.5+0.125*j;
        int ok = mk_fdtd_auto_row_owner_(&g,x,y,z,61,&w);
        for (int k = 0; k < 61; ++k) {
            int want = mk_fdtd_auto_material_at(&g,(double[]){x,y,z[k]},0);
            owner += !ok || (w.best[k] < 0 ? 0 : s[w.best[k]].material) != want; inside += want > 0;
        }
        ok = mk_fdtd_auto_row_metal_(&g,conductor,x,y,z,61,&w);
        for (int k = 0; k < 61; ++k) {
            const double p[3] = {x,y,z[k]};
            int want = (mk_fdtd_auto_contains_(g.item,p,1) && !mk_fdtd_auto_strict_(g.item+2,p) && !mk_fdtd_auto_strict_(g.item+3,p)) ||
                       (mk_fdtd_auto_contains_(g.item+1,p,1) && !mk_fdtd_auto_strict_(g.item+2,p) && !mk_fdtd_auto_strict_(g.item+3,p));
            metal += !ok || w.held[k] != want; held += want;
        }
    }
    CHECK(!owner && inside > 20000,"cells classified by rows: %d of %d differ from the point test, %d inside",owner,85*45*61,inside);
    CHECK(!metal && held > 10000,"conductor samples by rows: %d differ from the point test, %d inside",metal,held);
    mk_fdtd_auto_row_free_(&w); mk_fdtd_auto_geom_free(&g);
}

/* a block on grid planes set flush into a dielectric of lower label, a slot cut into it by a part of higher rank */
static void block(int kind)
{
    static solid m, around;
    static const mk_poly2_i xy[] = {{2,1},{6,1},{6,5},{2,5}}; static const size_t end[] = {4};
    const double lo[3] = {2e-3,1e-3,1e-3}, hi[3] = {6e-3,5e-3,3e-3};
    memset(&m,0,sizeof m); solid_box(&m,lo,hi,1);
    memset(&around,0,sizeof around);
    solid_box(&around,(double[]){0,0,0},(double[]){8e-3,6e-3,4e-3},1); solid_box(&around,lo,hi,-1);
    mk_fdtd_auto_material mat[4] = {{.eps_r=1,.mu_r=1},{.eps_r=3,.mu_r=1},{.conductor=1},{.eps_r=2,.mu_r=1}};
    mk_fdtd_auto_shape s[3] = {{.kind=MK_FDTD_AUTO_BOX,.material=2,.lo={lo[0],lo[1],lo[2]},.hi={hi[0],hi[1],hi[2]}},
        SOLID_SHAPE(&around,1,0),{.kind=MK_FDTD_AUTO_BOX,.material=3,.priority=1,.lo={4e-3,1e-3,1e-3},.hi={5e-3,5e-3,3e-3}}};
    if (kind == 1) s[0] = (mk_fdtd_auto_shape){.kind=MK_FDTD_AUTO_EXTRUSION,.material=2,.lo={0,0,lo[2]},.hi={0,0,hi[2]},.unit=1e-3,.polygon={xy,4,end,1}};
    if (kind == 2) s[0] = (mk_fdtd_auto_shape)SOLID_SHAPE(&m,2,0);
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=4,.shapes=s,.nshapes=3,.fmin=1e9,.fmax=2e10,.phase_error=0.02,.bounded=1,.hi={8e-3,6e-3,4e-3},.plain_edges=1};
    mk_fdtd_auto p = {0}; mk_fdtd state = {0};
    const char *err = mk_fdtd_auto_build(&p,&q,1), *name = kind == 0 ? "box" : kind == 1 ? "extrusion" : "mesh";
    if (err || !mk_fdtd_auto_init(&state,&p)) { CHECK(0,"%s conductor: %s",name,err?err:"init"); mk_fdtd_auto_free(&p); return; }
    size_t edges[3] = {0,0,0}, wrong_edges[3] = {0,0,0}, driven = 0, spill = 0;
    for (int i = 0; i <= p.cfg.n[0]; ++i) for (int j = 0; j <= p.cfg.n[1]; ++j) for (int k = 0; k <= p.cfg.n[2]; ++k) {
        const int at[3] = {i,j,k};
        for (int a = 0; a < 3; ++a) {
            if (at[a] == p.cfg.n[a]) continue;
            double v[3] = {p.axis[0][i],p.axis[1][j],p.axis[2][k]}; v[a] += 0.5*p.width_[a][at[a]];
            int in = 1;
            for (int d = 0; d < 3; ++d) in &= v[d] >= lo[d] && v[d] <= hi[d];
            if (v[0] > 4e-3 && v[0] < 5e-3 && v[1] > 1e-3 && v[1] < 5e-3 && v[2] > 1e-3 && v[2] < 3e-3) in = 0;
            /* the slot's own flush faces on the block's surface stay shut: the surface belongs to the conductor */
            int held = p.pec[site(&p,i,j,k)]>>a&1;
            edges[a] += in != 0; wrong_edges[a] += held != in;
            size_t u = mk_fdtd_index(&state,i,j,k);
            driven += held && (state.keep_[a][u] != 0 || state.drive_[a][u] != 0);
        }
    }
    for (size_t u = 0; u < p.cells; ++u) spill += !(p.cfg.eps_r[u] == 3 || p.cfg.eps_r[u] == 2);
    CHECK(!wrong_edges[0] && !wrong_edges[1] && !wrong_edges[2] && edges[2] > 50,"%s conductor: edges held wrongly along x, y, z: %zu %zu %zu of %zu %zu %zu",
          name,wrong_edges[0],wrong_edges[1],wrong_edges[2],edges[0],edges[1],edges[2]);
    CHECK(!driven && !spill,"%s conductor: %zu held edges still driven, %zu cells of a permittivity from outside the scene's dielectrics",name,driven,spill);
    CHECK(p.parts[0].conductor == 1 && p.parts[1].conductor == 0 && p.parts[0].cells > 0,"%s conductor: flags %d and %d expected 1 and 0, %g cells",name,
          p.parts[0].conductor,p.parts[1].conductor,p.parts[0].cells);
    mk_fdtd_auto_free(&p); mk_fdtd_free(&state);
}

/* the potential of one cross-section's free vertices by conjugate gradients, and its capacitance over eps0 eps_r */
static double section_capacitance(const mk_fdtd_auto *p, int k)
{
    int nx = p->cfg.n[0]+1, ny = p->cfg.n[1]+1, n = nx*ny;
    double *v = calloc((size_t)n,sizeof *v), *r = calloc((size_t)n,sizeof *r), *d = calloc((size_t)n,sizeof *d), *q = calloc((size_t)n,sizeof *q);
    unsigned char *fixed = calloc((size_t)n,1); double cap = (double)NAN;
    if (!v || !r || !d || !q || !fixed) goto done;
    const double *x = p->axis[0], *y = p->axis[1], *wx = p->width_[0], *wy = p->width_[1];
    for (int i = 0; i < nx; ++i) for (int j = 0; j < ny; ++j) {
        int u = i*ny+j;
        fixed[u] = (p->pec[site(p,i,j,k)]>>2&1) || i == 0 || j == 0 || i == nx-1 || j == ny-1;
        v[u] = fixed[u] && hypot(x[i],y[j]) < 1e-3;
    }
#define EDGE(dual,w,i) (((i) ? (w)[(i)-1] : 0)+(dual))
    for (int it = 0; it < 4000; ++it) {
        double *from = it ? d : v, rr = 0, dq = 0, rn = 0;
        for (int i = 1; i < nx-1; ++i) for (int j = 1; j < ny-1; ++j) {
            int u = i*ny+j; if (fixed[u]) continue;
            double hx = 0.5*(wx[i-1]+wx[i]), hy = 0.5*(wy[j-1]+wy[j]);
            q[u] = hy*((from[u]-from[u-ny])/wx[i-1]+(from[u]-from[u+ny])/wx[i])+hx*((from[u]-from[u-1])/wy[j-1]+(from[u]-from[u+1])/wy[j]);
            if (it) { rr += r[u]*r[u]; dq += d[u]*q[u]; }
        }
        for (int u = 0; u < n; ++u) if (!fixed[u]) {
            if (it) { v[u] += rr/dq*d[u]; r[u] -= rr/dq*q[u]; } else r[u] = -q[u];
            rn += r[u]*r[u];
        }
        if (rn < 1e-22) break;
        for (int u = 0; u < n; ++u) if (!fixed[u]) d[u] = r[u]+(it ? rn/rr*d[u] : 0);
    }
    cap = 0;
    for (int i = 0; i < nx-1; ++i) for (int j = 0; j < ny; ++j) { double e = v[(i+1)*ny+j]-v[i*ny+j], h = 0.5*((j ? wy[j-1] : 0)+(j < ny-1 ? wy[j] : 0)); cap += e*e*h/wx[i]; }
    for (int i = 0; i < nx; ++i) for (int j = 0; j < ny-1; ++j) { double e = v[i*ny+j+1]-v[i*ny+j], h = 0.5*((i ? wx[i-1] : 0)+(i < nx-1 ? wx[i] : 0)); cap += e*e*h/wy[j]; }
done:
    free(v); free(r); free(d); free(q); free(fixed);
    return cap;
}

/* a round line: the wall's place, one wall for both fields, one permittivity on every free edge */
static void coax(void)
{
    double mean[3] = {0,0,0}; size_t odd = 0, other = 0, free_edges = 0;
    const int sides[3] = {24,30,36};
    for (int f = 0; f < 3; ++f) {
        static solid in, fill, out;
        memset(&in,0,sizeof in); memset(&fill,0,sizeof fill); memset(&out,0,sizeof out);
        double start = 0.07*f;
        solid_ring(&in,sides[f],0,0.5e-3,0,0,0,4e-3,start); solid_ring(&fill,sides[f],0.5e-3,1.75e-3,0,0,0,4e-3,start);
        solid_ring(&out,sides[f],1.75e-3,2e-3,0,0,0,4e-3,start);
        mk_fdtd_auto_material mat[3] = {{.eps_r=1,.mu_r=1},{.eps_r=1,.mu_r=1,.conductor=1},{.eps_r=2.25,.mu_r=1}};
        mk_fdtd_auto_shape s[3] = {SOLID_SHAPE(&in,1,0),SOLID_SHAPE(&fill,2,0),SOLID_SHAPE(&out,1,0)};
        mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=3,.shapes=s,.nshapes=3,.fmin=1e9,.fmax=1e10,.phase_error=0.01,.bounded=1,
            .face={MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PMC,MK_FDTD_PMC},.lo={-2.2e-3,-2.2e-3,0},.hi={2.2e-3,2.2e-3,4e-3}};
        for (int level = 0; level < 3; ++level) {
            mk_fdtd_auto p = {0}; mk_fdtd state = {0};
            const char *err = mk_fdtd_auto_build(&p,&q,1<<level);
            if (err) { CHECK(0,"round line: %s",err); return; }
            /* polygon corners at the radii: the closed form between the circles of equal conformal radius */
            double n = sides[f], rin = 0.5e-3*2*sin(T_PI/n)*tgamma(1/n)/(pow(2,1+2/n)*sqrt(T_PI)*tgamma(0.5+1/n)),
                   rout = 1.75e-3*tgamma(1-1/n)/(tgamma(1+1/n)*tgamma(1-2/n)), exact = 2*T_PI/log(rout/rin);
            mean[level] += 100*(exact/section_capacitance(&p,1)-1)/3;
            if (!level && mk_fdtd_auto_init(&state,&p)) {
                for (int i = 1; i < p.cfg.n[0]; ++i) for (int j = 1; j < p.cfg.n[1]; ++j) {
                    /* a vertex held for E along the line is one where an edge of the section is held, and the other way */
                    int along = p.pec[site(&p,i,j,1)]>>2&1, across = (p.pec[site(&p,i,j,1)]&1) || (p.pec[site(&p,i,j,1)]&2) ||
                        (p.pec[site(&p,i-1,j,1)]&1) || (p.pec[site(&p,i,j-1,1)]&2);
                    odd += along != across;
                    for (int a = 0; a < 3; ++a) {
                        size_t u = mk_fdtd_index(&state,i,j,1);
                        if (hypot(p.axis[0][i+1],p.axis[1][j+1]) > 1.6e-3 || hypot(p.axis[0][i],p.axis[1][j]) > 1.6e-3 || (p.pec[site(&p,i,j,1)]>>a&1)) continue;
                        double e = state.dt/(MK_FDTD_EPS0*state.drive_[a][u]);
                        ++free_edges; other += fabs(e-2.25) > 1e-12;
                    }
                }
            }
            mk_fdtd_free(&state); mk_fdtd_auto_free(&p);
        }
    }
    CHECK(!odd,"round conductors: %zu vertices where the walls for the two field directions differ",odd);
    CHECK(!other && free_edges > 1000,"free edges between round conductors: %zu of %zu see another permittivity than the filling's",other,free_edges);
    CHECK(fabs(mean[0]) < 3 && fabs(mean[1]) < 1.5 && fabs(mean[2]) < 0.75 && fabs(mean[2]) < 0.7*fabs(mean[0]),
          "impedance from the grid's own section, mean of three polygons: %+.3f, %+.3f and %+.3f %% at refinement 1, 2 and 4 (under 3, 1.5 and 0.75, falling)",mean[0],mean[1],mean[2]);
}

/* A source inside a thin closed box, turned against the grid. With a cell of the thickness on each grid line nothing
   gets out; with the box's skin under a cell it must. */
static void shell(double part, int closed)
{
    static solid m;
    memset(&m,0,sizeof m);
    solid_box(&m,(double[]){-2e-3,-2e-3,-2e-3},(double[]){2e-3,2e-3,2e-3},1);
    solid_box(&m,(double[]){-1.7e-3,-1.7e-3,-1.7e-3},(double[]){1.7e-3,1.7e-3,1.7e-3},-1);
    solid_turn(&m,0.5,0.6,0,0,0);
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_shape s = SOLID_SHAPE(&m,1,0);
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=&s,.nshapes=1,.fmin=1e9,.fmax=1e11,.phase_error=0.1,.bounded=1,
        .lo={-4e-3,-4e-3,-4e-3},.hi={4e-3,4e-3,4e-3},.cells_part=part,.cells_slot=-1,.accept_missed=!closed};
    if (!closed) for (int a = 0; a < 3; ++a) q.min_cell[a] = 0.45e-3;
    mk_fdtd_auto p = {0}; mk_fdtd state = {0};
    const char *err = mk_fdtd_auto_build(&p,&q,1);
    if (err || !mk_fdtd_auto_init(&state,&p)) { CHECK(0,"closed shell: %s",err?err:"init"); mk_fdtd_auto_free(&p); return; }
    int c[3];
    for (int a = 0; a < 3; ++a) { c[a] = 0; while (p.axis[a][c[a]] < 0) ++c[a]; }
    double inside = 0, outside = 0;
    for (int t = 0; t < 250; ++t) {
        state.field[2][mk_fdtd_index(&state,c[0],c[1],c[2])] += exp(-0.01*(t-30)*(t-30));
        if (!mk_fdtd_step(&state,NULL,0)) break;
    }
    for (int i = 0; i <= p.cfg.n[0]; ++i) for (int j = 0; j <= p.cfg.n[1]; ++j) for (int k = 0; k <= p.cfg.n[2]; ++k) {
        double r = hypot(p.axis[0][i],hypot(p.axis[1][j],p.axis[2][k])), e = 0;
        for (int a = 0; a < 3; ++a) e = fmax(e,fabs(state.field[a][mk_fdtd_index(&state,i,j,k)]));
        if (r > 3.9e-3) outside = fmax(outside,e);
        if (r < 1.2e-3) inside = fmax(inside,e);
    }
    if (closed) CHECK(outside == 0 && inside > 1e-3 && p.parts[0].across >= 0.999,"turned shell 0.3 mm thick, %.3g cells across at the least: field outside %.3g, inside %.3g",p.parts[0].across,outside,inside);
    else CHECK(outside > 0 && p.parts[0].across < 1,"the same shell on cells wider than it (%.3g across): field outside %.3g, a leak expected",p.parts[0].across,outside);
    mk_fdtd_auto_free(&p); mk_fdtd_free(&state);
}

/* Square edges. A section of the solver's own coefficients: with the electric ones the capacitance per length over eps0,
   with the magnetic ones mu0 over the inductance. Held vertices inside bar i are at volt[i], all others at 0. */
typedef struct { double lo[2], hi[2], volt; } bar;
static double section_form(const mk_fdtd_auto *p, const mk_fdtd *state, const bar *b, int nb, int magnetic, double *potential)
{
    int nx = p->cfg.n[0]+1, ny = p->cfg.n[1]+1, n = nx*ny, k = 0;
    double *mem = calloc(6*(size_t)n,sizeof *mem), *v = mem, *r = mem+n, *d = mem+2*n, *q = mem+3*n, *g = mem+4*n, form = 0, rz = 0, first = 0;
    unsigned char *fixed = calloc((size_t)n,1);
    if (!mem || !fixed) { free(mem); free(fixed); return (double)NAN; }
    for (int i = 0; i < nx; ++i) for (int j = 0; j < ny; ++j) {
        int u = i*ny+j;
        fixed[u] = (p->pec[site(p,i,j,k)]>>2&1) || i == 0 || j == 0 || i == nx-1 || j == ny-1;
        if (fixed[u]) for (int m = 0; m < nb; ++m) {
            const double e = 1e-9, x = p->axis[0][i], y = p->axis[1][j];
            if (x > b[m].lo[0]-e && x < b[m].hi[0]+e && y > b[m].lo[1]-e && y < b[m].hi[1]+e) v[u] = b[m].volt;
        }
        for (int a = 0; a < 2; ++a) { /* the link from this vertex along a */
            const int at = a ? j : i, across = a ? i : j; const double *w = p->width_[!a];
            if (at == p->cfg.n[a] || !across || across == p->cfg.n[!a] || (p->pec[site(p,i,j,k)]>>a&1)) continue;
            size_t id = mk_fdtd_index(state,i,j,k);
            double value = magnetic ? MK_FDTD_MU0*state->drive_[a ? 3 : 4][id]/state->dt : state->dt/(MK_FDTD_EPS0*state->drive_[a][id]);
            g[a*n+u] = value*0.5*(w[across-1]+w[across])/p->width_[a][at];
        }
    }
    for (int it = -1; it < 20000; ++it) {
        double *from = it < 0 ? v : d, dq = 0, rn = 0;
        for (int i = 1; i < nx-1; ++i) for (int j = 1; j < ny-1; ++j) {
            int u = i*ny+j; if (fixed[u]) continue;
            q[u] = g[u]*(from[u]-from[u+ny])+g[u-ny]*(from[u]-from[u-ny])+g[n+u]*(from[u]-from[u+1])+g[n+u-1]*(from[u]-from[u-1]);
            dq += d[u]*q[u];
        }
        for (int u = 0; u < n; ++u) if (!fixed[u]) {
            if (it < 0) r[u] = -q[u]; else { v[u] += rz/dq*d[u]; r[u] -= rz/dq*q[u]; }
            rn += r[u]*r[u]/(g[u]+g[u-ny]+g[n+u]+g[n+u-1]);
        }
        for (int u = 0; u < n; ++u) if (!fixed[u]) d[u] = r[u]/(g[u]+g[u-ny]+g[n+u]+g[n+u-1])+(it < 0 ? 0 : rn/rz*d[u]);
        rz = rn;
        if (it < 0) first = rn;
        if (rz <= 1e-20*first) break;
    }
    for (int u = 0; u < n; ++u) { double e = u+ny < n ? v[u]-v[u+ny] : 0, f = (u+1)%ny ? v[u]-v[u+1] : 0; form += g[u]*e*e+g[n+u]*f*f; }
    if (potential) memcpy(potential,v,(size_t)n*sizeof *v);
    free(mem); free(fixed);
    return form;
}

/* errors in % of the impedance and the delay that the grid gives a shielded line, in mm; board: a dielectric from y 0 */
static int line_errors(const bar *b, int nb, double width, double height, double board, double eps, const double exact[2],
                       double refinement, int plain, double out[2], size_t *rims)
{
    static solid m[2];
    const int mesh = nb < 0; /* else the first bar is a box */
    if (mesh) nb = -nb;
    mk_fdtd_auto_material mat[3] = {{.eps_r=1,.mu_r=1},{.conductor=1},{.eps_r=eps,.mu_r=1}};
    mk_fdtd_auto_shape s[3]; size_t ns = 0; bar unit[2];
    for (int k = 0; k < nb; ++k) {
        const double lo[3] = {1e-3*b[k].lo[0],1e-3*b[k].lo[1],0}, hi[3] = {1e-3*b[k].hi[0],1e-3*b[k].hi[1],2e-4};
        memset(m+k,0,sizeof *m); solid_box(m+k,lo,hi,1);
        unit[k] = (bar){{lo[0],lo[1]},{hi[0],hi[1]},b[k].volt};
        s[ns++] = k || mesh ? (mk_fdtd_auto_shape)SOLID_SHAPE(m+k,1,0) : (mk_fdtd_auto_shape){.kind=MK_FDTD_AUTO_BOX,.material=1,.lo={lo[0],lo[1],lo[2]},.hi={hi[0],hi[1],hi[2]}};
    }
    if (board > 0) s[ns++] = (mk_fdtd_auto_shape){.kind=MK_FDTD_AUTO_BOX,.material=2,.hi={1e-3*width,1e-3*board,2e-4}};
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=3,.shapes=s,.nshapes=ns,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,.cells_gap=1,
        .face={MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PMC,MK_FDTD_PMC},.hi={1e-3*width,1e-3*height,2e-4},.plain_edges=plain};
    mk_fdtd_auto p = {0}; mk_fdtd state = {0}; mk_fdtd_auto_tally t = {0};
    const char *err = mk_fdtd_auto_build(&p,&q,refinement), *err2 = mk_fdtd_auto_count(&t,&q,refinement,0,NULL);
    int ok = !err && !err2 && mk_fdtd_auto_init(&state,&p);
    if (ok) {
        double c = section_form(&p,&state,unit,nb,0,NULL), l = section_form(&p,&state,unit,nb,1,NULL);
        out[0] = 100*(sqrt(exact[0]*exact[1]/(c*l))-1); out[1] = 100*(sqrt(c/l/(exact[0]/exact[1]))-1);
        *rims = p.nrims; ok = t.rims == p.nrims && fabs(t.dt/state.dt-1) < 1e-12;
    } else CHECK(0,"line with square edges: %s, %s",err?err:"built",err2?err2:"counted");
    mk_fdtd_auto_free(&p); mk_fdtd_free(&state);
    return ok;
}

/* The square line has a closed form. The others were bracketed by two finite element fields to 0.005 %. */
static void square_edges(void)
{
    const struct { const char *name; bar b[2]; int nb; double w, h, board, eps, exact[2], refinement, limit; } c[] = {
        {"square line, side 1 in 2",{{{0.5,0.5},{1.5,1.5},1}},1,2,2,0,1,{10.23409256936805,10.23409256936805},4,0.2},
        {"strip 1 x 0.1 in 4 x 1",{{{1.5,0.45},{2.5,0.55},1}},1,4,1,0,1,{6.76388,6.76388},1,0.5},
        {"the same at refinement 2",{{{1.5,0.45},{2.5,0.55},1}},1,4,1,0,1,{6.76388,6.76388},2,0.2},
        {"the same as a mesh, cells up to ten times as wide as high",{{{1.5,0.45},{2.5,0.55},1}},-1,4,1,0,1,{6.76388,6.76388},4,0.5},
        {"bar 0.3 x 0.1 on a board of permittivity 4",{{{1.85,0.2},{2.15,0.3},1}},1,4,2,0.2,4,{11.7291,4.28478},2,1.5},
        {"bars 0.1 x 0.1 one cell apart",{{{1.7,1.5},{1.8,1.6},1},{{1.9,1.5},{2,1.6},-1}},2,3.7,3.1,0,1,{11.17414,11.17414},1,2},
        {"the same at refinement 2",{{{1.7,1.5},{1.8,1.6},1},{{1.9,1.5},{2,1.6},-1}},2,3.7,3.1,0,1,{11.17414,11.17414},2,2}};
    for (size_t k = 0; k < sizeof c/sizeof *c; ++k) {
        double plain[2] = {0,0}, e[2] = {0,0}; size_t none = 1, rims = 0;
        int ok = line_errors(c[k].b,c[k].nb,c[k].w,c[k].h,c[k].board,c[k].eps,c[k].exact,c[k].refinement,1,plain,&none) &
                 line_errors(c[k].b,c[k].nb,c[k].w,c[k].h,c[k].board,c[k].eps,c[k].exact,c[k].refinement,0,e,&rims);
        CHECK(ok && !none && rims && fabs(e[0]) < c[k].limit && fabs(e[0]) < 0.35*fabs(plain[0]) && plain[0] < 0 && fabs(e[1]) < fabs(plain[1])+0.3,
              "%s: impedance %+.3f %% with the cells at its edges scaled, %+.3f %% without; delay %+.3f and %+.3f %%; the count's time step is the solver's",c[k].name,e[0],plain[0],e[1],plain[1]);
    }
}

/* A pulse on the strip, set going by its static field: the impedance and the speed the time steps give. */
static void strip_pulse(void)
{
    const bar b = {{1.5e-3,0.45e-3},{2.5e-3,0.55e-3},1};
    const double length = 0.06, middle = 0.02, wide = 3e-3, exact = MK_FDTD_MU0*MK_FDTD_C0/6.76388;
    double z[2] = {0,0}, speed[2] = {0,0}, held = 0; int ok = 1;
    for (int plain = 0; plain < 2 && ok; ++plain) {
        mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
        mk_fdtd_auto_shape s = {.kind=MK_FDTD_AUTO_BOX,.material=1,.lo={b.lo[0],b.lo[1],0},.hi={b.hi[0],b.hi[1],length}};
        mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=&s,.nshapes=1,.fmin=1e9,.fmax=2.5e10,.phase_error=0.02,.bounded=1,
            .face={MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PEC,MK_FDTD_PMC,MK_FDTD_PMC},.hi={4e-3,1e-3,length},.plain_edges=plain};
        mk_fdtd_auto p = {0}; mk_fdtd st = {0};
        const char *err = mk_fdtd_auto_build(&p,&q,1);
        double *v = err ? NULL : malloc((size_t)(p.cfg.n[0]+1)*(size_t)(p.cfg.n[1]+1)*sizeof *v);
        ok = v && mk_fdtd_auto_init(&st,&p);
        if (!ok) { CHECK(0,"strip: %s",err?err:"memory"); free(v); mk_fdtd_auto_free(&p); return; }
        const int nx = p.cfg.n[0], ny = p.cfg.n[1], nz = p.cfg.n[2];
        (void)section_form(&p,&st,&b,1,0,v);
        int i0 = 0, i1 = 0, j0 = 0, j1 = 0, at[2] = {0,0};
        for (int i = 0; i <= nx; ++i) { i0 += p.axis[0][i] < b.lo[0]-1e-9; i1 += p.axis[0][i] < b.hi[0]-1e-9; }
        for (int j = 0; j <= ny; ++j) { j0 += p.axis[1][j] < b.lo[1]-1e-9; j1 += p.axis[1][j] < b.hi[1]-1e-9; }
        for (int e = 0; e < 2; ++e) while (p.axis[2][at[e]] < (e ? 0.0425 : 0.03)) ++at[e];
        for (int i = 0; i <= nx; ++i) for (int j = 0; j <= ny; ++j) for (int k = 0; k <= nz; ++k) {
            const double a = (p.axis[2][k]-middle)/wide, f = exp(-a*a); const int u = i*(ny+1)+j; const size_t id = mk_fdtd_index(&st,i,j,k);
            if (i < nx) st.field[0][id] = f*(v[u]-v[u+ny+1])/p.width_[0][i];
            if (j < ny) st.field[1][id] = f*(v[u]-v[u+1])/p.width_[1][j];
        }
        double charge[2] = {0,0}, moment[2] = {0,0}, flow = 0, last = 0, most = 0;
        for (int t = 0; t < (int)(0.035/(MK_FDTD_C0*st.dt)); ++t) {
            double amp = 0;
            for (int e = 0; e < 2; ++e) { /* voltage from the strip to the wall at two places */
                double volt = 0;
                for (int i = i1; i < nx; ++i) volt += st.field[0][mk_fdtd_index(&st,i,j0,at[e])]*p.width_[0][i];
                charge[e] += volt; moment[e] += volt*(double)st.steps*st.dt;
            }
            if (!mk_fdtd_step(&st,NULL,0)) { ok = 0; break; }
            for (int j = j0; j <= j1; ++j) amp += 0.5*(p.width_[1][j-1]+p.width_[1][j])*(st.field[4][mk_fdtd_index(&st,i1,j,at[0])]-st.field[4][mk_fdtd_index(&st,i0-1,j,at[0])]);
            for (int i = i0; i <= i1; ++i) amp -= 0.5*(p.width_[0][i-1]+p.width_[0][i])*(st.field[3][mk_fdtd_index(&st,i,j1,at[0])]-st.field[3][mk_fdtd_index(&st,i,j0-1,at[0])]);
            flow += 0.5*(amp+last); last = amp;
            for (size_t u = 0; u < st.sites; ++u) if (!(t%64)) most = fmax(most,fabs(st.field[0][u]));
        }
        z[plain] = charge[0]/flow; speed[plain] = (p.axis[2][at[1]]-p.axis[2][at[0]])/(moment[1]/charge[1]-moment[0]/charge[0])/MK_FDTD_C0;
        held = fmax(held,most);
        free(v); mk_fdtd_free(&st); mk_fdtd_auto_free(&p);
    }
    CHECK(ok && isfinite(held) && fabs(z[0]/exact-1) < 0.005 && z[1]/exact-1 < -0.01 && fabs(speed[0]-1) < 0.003 && fabs(speed[1]-1) < 0.003,
          "a pulse on the strip: %.3f ohm (%+.3f %%) and %.5f of light's speed with the cells at its edges scaled; %+.3f %% and %.5f without",z[0],100*(z[0]/exact-1),speed[0],100*(z[1]/exact-1),speed[1]);
}

/* a bar with a slope at either end: the edges where it meets the flat faces are not square, the others are */
static void slopes(void)
{
    static solid m;
    memset(&m,0,sizeof m); solid_box(&m,(double[]){-1e-3,-2e-3,-0.5e-3},(double[]){1e-3,2e-3,0.5e-3},1);
    for (int k = 0; k < m.nv; ++k) if (m.v[3*k+2] > 0) m.v[3*k] += 0.4e-3;
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_shape s = SOLID_SHAPE(&m,1,0);
    mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=&s,.nshapes=1,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,.lo={-4e-3,-4e-3,-3e-3},.hi={4e-3,4e-3,3e-3}};
    mk_fdtd_auto p = {0}; int side = 0, end = 0;
    const char *err = mk_fdtd_auto_build(&p,&q,4);
    for (size_t u = 0; u < p.cells && !err; ++u) if (p.cfg.eps_r[u] < 1) {
        const int j = (int)(u/(size_t)p.cfg.n[2]%(size_t)p.cfg.n[1]); /* more than two cells from the ends is beside the slopes only */
        if (fabs(p.axis[1][j]+0.5*p.width_[1][j]) < 2e-3-2.5*p.width_[1][j]) side++; else end++;
    }
    CHECK(!err && !side && end > 0,"a bar with sloping sides: %s, %d cells scaled along the edges of 68 and 112 degrees, %d at its square ends",err?err:"built",side,end);
    mk_fdtd_auto_free(&p);
}

/* where there is no square edge nothing is scaled */
static void no_edges(void)
{
    static solid rod, turned, two[2], one;
    static const mk_poly2_i xy[] = {{-4,-1},{0,-1},{0,1},{-4,1}}; static const size_t end[] = {4};
    memset(&rod,0,sizeof rod); memset(&turned,0,sizeof turned); memset(two,0,sizeof two); memset(&one,0,sizeof one);
    solid_ring(&rod,40,0,1e-3,0,0,-4e-3,4e-3,0); solid_box(&turned,(double[]){-1e-3,-1e-3,-4e-3},(double[]){1e-3,1e-3,4e-3},1); solid_turn(&turned,0.4,0,0,0,0);
    solid_box(&one,(double[]){-1e-3,-1e-3,-1e-3},(double[]){1e-3,1e-3,1e-3},1);
    for (int k = 0; k < 2; ++k) solid_box(two+k,(double[]){k?0:-1e-3,-1e-3,-1e-3},(double[]){k?1e-3:0,1e-3,1e-3},1);
    mk_fdtd_auto_material mat[2] = {{.eps_r=1,.mu_r=1},{.conductor=1}};
    mk_fdtd_auto_shape s[5][2] = {{SOLID_SHAPE(&rod,1,0)},{SOLID_SHAPE(&turned,1,0)},{SOLID_SHAPE(&one,1,0)},{SOLID_SHAPE(two,1,0),SOLID_SHAPE(two+1,1,0)},
        {SOLID_SHAPE(&one,1,0),{.kind=MK_FDTD_AUTO_SHEET,.priority=1,.lo={0,0,1e-3},.unit=1e-3,.polygon={xy,4,end,1}}}};
    size_t got[5], want[5] = {0,0,0,0,0}; int edge[3] = {0,0,0};
    for (int k = 0; k < 5; ++k) {
        mk_fdtd_auto_scene q = {.materials=mat,.nmaterials=2,.shapes=s[k],.nshapes=k < 3 ? 1 : 2,.fmin=1e9,.fmax=1e10,.phase_error=0.02,.bounded=1,.lo={-5e-3,-4e-3,-4e-3},.hi={4e-3,4e-3,4e-3},
            .max_moved=0.01}; /* the flat faces have their planes */
        mk_fdtd_auto p = {0};
        const char *err = mk_fdtd_auto_build(&p,&q,2);
        if (err) { CHECK(0,"conductor %d: %s",k,err); continue; }
        got[k] = p.nrims;
        if (k > 1) { /* cells outside along the twelve edges, and on each face those at its rim */
            int n[3] = {0,0,0};
            for (int a = 0; a < 3; ++a) for (int j = 0; j < p.cfg.n[a]; ++j) n[a] += fabs(p.axis[a][j]+0.5*p.width_[a][j]) < 1e-3;
            for (int a = 0; a < 3; ++a) { int b = n[(a+1)%3], c = n[(a+2)%3]; want[k] += (size_t)(4*n[a]+2*(b*c-(b > 2 && c > 2 ? (b-2)*(c-2) : 0))); }
        }
        if (k == 4) { /* scaled cells outside the two faces that meet at the edges along y: the sheet goes on from the upper one at x -1 */
            for (int i = 0; i < p.cfg.n[0]; ++i) for (int j = 0; j < p.cfg.n[1]; ++j) for (int z = 0; z < p.cfg.n[2]; ++z) {
                double x = p.axis[0][i]+0.5*p.width_[0][i], y = p.axis[1][j]+0.5*p.width_[1][j], h = p.axis[2][z]+0.5*p.width_[2][z];
                if (fabs(y) > 1e-3 || fabs(x) < 1e-3 || fabs(h) < 1e-3 || !(p.cfg.eps_r[((size_t)i*(size_t)p.cfg.n[1]+(size_t)j)*(size_t)p.cfg.n[2]+(size_t)z] < 1)) continue;
                edge[x > 0 ? 2 : h > 0]++;
            }
        }
        mk_fdtd_auto_free(&p);
    }
    CHECK(!got[0] && !got[1],"cells scaled beside a round rod and a turned square one: %zu and %zu expected 0",got[0],got[1]);
    CHECK(want[2] && got[2] == want[2] && got[3] == want[3],"a cube: %zu cells scaled, %zu touch its edges; in two halves that touch: %zu and %zu",got[2],want[2],got[3],want[3]);
    CHECK(edge[1] == 0 && edge[0] > 0 && edge[2] == 2*edge[0],"a sheet goes on from one upper edge of it: %d cells scaled there, %d at the edge below, %d at the two across",edge[1],edge[0],edge[2]);
}

int main(void)
{
    rows();
    for (int kind = 0; kind < 3; ++kind) block(kind);
    coax();
    square_edges(); strip_pulse(); slopes(); no_edges();
    shell(0,1); shell(0.5,0);
    return wrong;
}
