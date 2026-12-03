/* Exact element energies, a finite-difference symbol on the plane, and independent dense generalized spectra of
   the sphere and cube. The test replaces allocators only in the header to exercise each initialization failure. */
#include <stdlib.h>
static int fail_call = -1, alloc_calls;
static void *fem_malloc(size_t n) { return fail_call >= 0 && alloc_calls++ == fail_call ? NULL : malloc(n); }
static void *fem_calloc(size_t n, size_t s) { return fail_call >= 0 && alloc_calls++ == fail_call ? NULL : calloc(n, s); }
#define malloc fem_malloc
#define calloc fem_calloc
#include "../include/mk_fem.h"
#undef malloc
#undef calloc
#include "../include/mk_linalg.h"
#include "../include/mk_symeig.h"
#include "t.h"
#include "tmesh.h"

static double entry(const mk_csr *a, int i, int j)
{
    for (int e = a->rowptr[i]; e < a->rowptr[i+1]; e++) if (a->col[e] == j) return a->val[e];
    return 0;
}

static int mass_ok(const mk_fem *p, double total)
{
    double lump = 0, consistent = 0;
    for (int i = 0; i < p->L.n; i++) {
        double mass = 0, sum = 0, scale = 0;
        for (int e = p->L.rowptr[i]; e < p->L.rowptr[i+1]; e++) {
            const int j = p->L.col[e];
            if ((e > p->L.rowptr[i] && p->L.col[e-1] >= j) ||
                p->M.val[e] != entry(&p->M, j, i) || p->L.val[e] != entry(&p->L, j, i)) return 0;
            mass += p->M.val[e]; sum += p->L.val[e]; scale += fabs(p->L.val[e]);
        }
        if (fabs(sum) > 1e-13 * scale || p->lump[i] < 0 || fabs(mass - p->lump[i]) > 1e-13 * p->lump[i]) return 0;
        lump += p->lump[i]; consistent += mass;
    }
    return fabs(lump - total) < 1e-12 * total && fabs(consistent - total) < 1e-12 * total;
}

static void elements(void)
{
    int cell[] = {0,1,2}, bad;
    double xyz[] = {0,0,0, 2,0,0, -1,1,0, 0,0,3};
    mk_fem p = {0};
    int rc = mk_fem_init(&p, 4, 3, 1, cell, &bad);
    CHECK(!rc && bad == -1, "open triangle, copied connectivity and one isolated vertex");
    if (rc) return;
    cell[0] = -1;
    rc = mk_fem_assemble(&p, xyz, NULL, NULL, &bad);
    CHECK(!rc && bad == -1, "assemble an obtuse triangle after releasing the input indices");
    if (rc) { mk_fem_free(&p); return; }
    const double g[3][2] = {{-.5,-1.5},{.5,.5},{0,1}};
    int good = 1;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            good &= fabs(entry(&p.L,i,j) + g[i][0]*g[j][0] + g[i][1]*g[j][1]) < 1e-14;
            good &= fabs(entry(&p.M,i,j) - (1.0 + (i == j)) / 12) < 1e-15;
        }
    CHECK(good && entry(&p.L,1,2) < 0, "obtuse triangle retains the negative cotangent; all nine entries of L and M");
    CHECK(mass_ok(&p,1) && p.lump[3] == 0 && entry(&p.L,3,3) == 0, "symmetric operators, zero row sums and unit area with isolated vertex");
    double saved_l[10], saved_m[10], saved_lump[4];
    memcpy(saved_l,p.L.val,sizeof saved_l); memcpy(saved_m,p.M.val,sizeof saved_m); memcpy(saved_lump,p.lump,sizeof saved_lump);
    int *row = p.L.rowptr, *col = p.L.col;
    double *lv = p.L.val, *mv = p.M.val, *lm = p.lump;
    const double ident[] = {1,0,1}, normal[] = {0,0,8}, scalar[] = {4,0,4}, aniso[] = {2,.5,4};
    alloc_calls = 0; fail_call = 0;
    rc = mk_fem_assemble(&p, xyz, ident, normal, &bad);
    fail_call = -1;
    CHECK(!rc && alloc_calls == 0 && row == p.L.rowptr && col == p.L.col && lv == p.L.val && mv == p.M.val && lm == p.lump,
          "rebuild on the same CSR and value addresses, with zero allocation attempts");
    CHECK(!memcmp(saved_l,p.L.val,sizeof saved_l) && !memcmp(saved_m,p.M.val,sizeof saved_m) && !memcmp(saved_lump,p.lump,sizeof saved_lump),
          "identity tensor and the plain operator agree bit for bit");
    good = !mk_fem_assemble(&p, xyz, scalar, NULL, NULL);
    for (int e = 0; e < 10; e++) good &= p.L.val[e] == 4 * saved_l[e];
    CHECK(good, "four times the identity scales each stored stiffness by four");
    good = !mk_fem_assemble(&p, xyz, aniso, NULL, NULL);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            const double b = 2*g[i][0]*g[j][0] + .5*(g[i][0]*g[j][1]+g[i][1]*g[j][0]) + 4*g[i][1]*g[j][1];
            good &= fabs(entry(&p.L,i,j)+b) < 1e-13;
        }
    CHECK(good, "rotated diffusion axes on a skew element: all nine bilinear forms");
    const double rank_one[] = {4,-2,1}, threes[] = {3,3,3}, zero[] = {0,0,0};
    CHECK(!mk_fem_assemble(&p, xyz, rank_one, NULL, NULL) && !mk_fem_assemble(&p, xyz, threes, NULL, NULL) &&
          !mk_fem_assemble(&p, xyz, zero, NULL, NULL) && entry(&p.L,0,0) == 0,
          "rank-one and zero diffusion tensors are admitted");
    for (int k = 0; k < 12; k++) xyz[k] = scalbn(xyz[k],220);
    CHECK(!mk_fem_assemble(&p, xyz, NULL, NULL, NULL) && scalbn(p.lump[0],-440) == saved_lump[0] && entry(&p.L,1,2) == -.5,
          "scaled triangle: area grows with squared edge length, stiffness is invariant");
    mk_fem_free(&p);

    const int tet[] = {0,1,2,3};
    const double u[] = {0,0,0, 2,0,0, 1,1,0, .5,.25,3};
    rc = mk_fem_init(&p,4,4,1,tet,&bad) || mk_fem_assemble(&p,u,NULL,NULL,&bad);
    CHECK(!rc, "one positively oriented oblique tetrahedron");
    if (rc) { mk_fem_free(&p); return; }
    good = 1;
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++) {
            double en = 0;
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 4; j++) en -= u[3*i+a]*entry(&p.L,i,j)*u[3*j+b];
            good &= fabs(en - (double)(a == b)) < 1e-13;
        }
    CHECK(good, "tetrahedral energy of all coordinate function pairs equals volume times their gradient dot");
    good = mass_ok(&p,1);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) good &= fabs(entry(&p.M,i,j) - (1.0 + (i==j))/20) < 1e-14;
    CHECK(good, "all sixteen P1 tetrahedral masses, both total masses equal the geometric volume");
    const double l01 = entry(&p.L,0,1);
    for (int i = 0; i < 12; i++) xyz[i] = scalbn(u[i],-200);
    CHECK(!mk_fem_assemble(&p,xyz,NULL,NULL,NULL) && p.lump[2] == scalbn(.25,-600) && entry(&p.L,0,1) == scalbn(l01,-200),
          "scaled tetrahedron: mass scales as length cubed and stiffness as length");
    mk_fem_free(&p);
}

static int zero_result(const mk_fem *p)
{
    for (int i = 0; i < p->L.n; i++) if (p->lump[i] != 0) return 0;
    for (int i = 0; i < p->L.rowptr[p->L.n]; i++) if (p->L.val[i] != 0 || p->M.val[i] != 0) return 0;
    return 1;
}
static void refusals(void)
{
    mk_fem p = {0};
    const int faces[] = {0,1,2, 2,1,3}, flipped[] = {0,1,2, 2,3,1}, three[] = {0,1,2, 2,1,3, 2,1,4};
    const int repeat[] = {0,1,0}, neg[] = {-1,1,2}, high[] = {0,1,3}, tet[] = {0,1,2,3};
    int bad = 7;
    CHECK(mk_fem_init(NULL,3,3,1,faces,&bad) == -1 && bad == -1 && mk_fem_assemble(NULL,NULL,NULL,NULL,&bad) == -1 &&
          mk_fem_assemble(&p,NULL,NULL,NULL,NULL) == -1, "null object and uninitialized assembly refused");
    CHECK(mk_fem_init(&p,-1,3,0,NULL,NULL) == -1 && mk_fem_init(&p,3,3,-1,faces,NULL) == -1 &&
          mk_fem_init(&p,3,2,1,faces,NULL) == -1 && mk_fem_init(&p,3,5,1,faces,NULL) == -1 &&
          mk_fem_init(&p,3,3,1,NULL,NULL) == -1 && mk_fem_init(&p,3,3,INT_MAX,faces,NULL) == -1,
          "negative or excessive sizes, unsupported simplex, or missing connectivity refused");
    CHECK(mk_fem_init(&p,3,3,1,repeat,&bad) == -1 && bad == 0 && mk_fem_init(&p,3,3,1,high,&bad) == -1 && bad == 0 &&
          mk_fem_init(&p,3,3,1,neg,&bad) == -1 && bad == 0, "repeated and out-of-range vertex indices report their element");
    CHECK(mk_fem_init(&p,4,3,2,flipped,&bad) == -1 && bad == 1 && !p.L.rowptr &&
          mk_fem_init(&p,5,3,3,three,&bad) == -1 && bad == 2 && !p.L.rowptr, "flipped face and third face on an edge refused at their indices");
    const int wind_first[] = {0,1,2, 1,2,3, 0,1,9}, range_only[] = {0,1,2, 2,1,3, 0,1,9};
    CHECK(mk_fem_init(&p,4,3,3,wind_first,&bad) == -1 && bad == 1 && !p.L.rowptr && !p.cell &&
          mk_fem_init(&p,4,3,3,range_only,&bad) == -1 && bad == 2 && !p.L.rowptr && !p.cell,
          "a winding fault before an out-of-range element is the first bad element; without it, the out-of-range one");
    CHECK(!mk_fem_init(&p,0,3,0,NULL,NULL) && !mk_fem_assemble(&p,NULL,NULL,NULL,NULL), "empty mesh");
    mk_fem_free(&p); mk_fem_free(&p); mk_fem_free(NULL);
    alloc_calls = 0; fail_call = INT_MAX;
    int rc = mk_fem_init(&p,4,3,2,faces,NULL);
    fail_call = -1;
    const int sites = alloc_calls;
    mk_fem_free(&p);
    int good = !rc && sites > 0;
    for (int i = 0; i < sites; i++) {
        alloc_calls = 0; fail_call = i;
        rc = mk_fem_init(&p,4,3,2,faces,&bad);
        fail_call = -1;
        good &= rc == -1 && bad == -1 && !p.L.rowptr && !p.M.val && !p.lump && !p.slot && !p.cell;
        mk_fem_free(&p);
    }
    CHECK(good, "every failed setup allocation returns an empty object (%d sites)",sites);
    if (mk_fem_init(&p,4,3,2,faces,NULL)) { CHECK(0,"set up the refusal fixture"); return; }
    double v[] = {0,0,0, 1,0,0, 0,1,0, 1,1,0};
    CHECK(mk_fem_assemble(&p,NULL,NULL,NULL,&bad) == -1 && bad == -1, "missing coordinates refused");
    v[11] = (double)NAN;
    CHECK(mk_fem_assemble(&p,v,NULL,NULL,&bad) == -1, "nonfinite coordinates refused");
    v[11] = 0;
    const double opposite[] = {0,0,1, 0,0,-1}, zero_n[] = {0,0,1, 0,0,0}, nan_n[] = {0,0,1, 0,(double)NAN,1};
    CHECK(mk_fem_assemble(&p,v,NULL,opposite,&bad) == -1 && bad == 1 && mk_fem_assemble(&p,v,NULL,zero_n,&bad) == -1 && bad == 1 &&
          mk_fem_assemble(&p,v,NULL,nan_n,&bad) == -1 && bad == 1,"opposite, zero, and nonfinite reference normal refused");
    double d[] = {1,0,1, 1,2,1};
    good = mk_fem_assemble(&p,v,d,NULL,&bad) == -1 && bad == 1;
    d[4] = 0; d[5] = -1; good &= mk_fem_assemble(&p,v,d,NULL,&bad) == -1 && bad == 1;
    d[5] = 1; d[3] = -1; good &= mk_fem_assemble(&p,v,d,NULL,&bad) == -1 && bad == 1;
    d[3] = 1; d[4] = (double)INFINITY; good &= mk_fem_assemble(&p,v,d,NULL,&bad) == -1 && bad == 1;
    CHECK(good,"indefinite, negative-diagonal and nonfinite diffusion tensors refused");
    /* The product of (1+eps)(1-eps) rounds to 1, but its exact determinant with off-diagonal 1 is negative. */
    d[3] = 1 + DBL_EPSILON; d[4] = 1; d[5] = 1 - DBL_EPSILON;
    good = mk_fem_assemble(&p,v,d,NULL,&bad) == -1 && bad == 1;
    d[5] = 1 - 0.5*DBL_EPSILON;
    CHECK(good && !mk_fem_assemble(&p,v,d,NULL,NULL), "positive semidefinite test resolves both sides of a rounded determinant");
    v[9]=.5; v[10]=.5;
    CHECK(mk_fem_assemble(&p,v,NULL,NULL,&bad) == -1 && bad == 1 && zero_result(&p), "a degenerate second face clears the first contribution");
    v[9]=1; v[10]=1;
    CHECK(!mk_fem_assemble(&p,v,NULL,NULL,&bad) && bad == -1 && mass_ok(&p,1),"same plan recovers after a rejected mesh");
    v[3] = v[7] = DBL_MAX;
    CHECK(mk_fem_assemble(&p,v,NULL,NULL,&bad) == -1 && bad == 0 && zero_result(&p),"unrepresentable face area refused");
    v[3] = v[7] = 0x1p-536;
    CHECK(mk_fem_assemble(&p,v,NULL,NULL,&bad) == -1 && bad == 0 && zero_result(&p),"a consistent mass entry below double range refused");
    mk_fem_free(&p);
    if (mk_fem_init(&p,3,3,1,faces,NULL)) { CHECK(0,"set up stiffness overflow fixture");return; }
    double rect[] = {0,0,0, 2,0,0, 0,.5,0};
    const double high_d[] = {DBL_MAX,0,DBL_MAX};
    CHECK(mk_fem_assemble(&p,rect,high_d,NULL,&bad) == -1 && bad == 0 && zero_result(&p),"unrepresentable element weight refused");
    rect[7] = 1;
    CHECK(mk_fem_assemble(&p,rect,high_d,NULL,&bad) == -1 && bad == -1 && zero_result(&p),"finite weights whose diagonal sum overflows refused");
    mk_fem_free(&p);
    if (mk_fem_init(&p,4,4,1,tet,NULL)) { CHECK(0,"set up tetrahedron refusals");return; }
    double t[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1};
    CHECK(mk_fem_assemble(&p,t,d,NULL,&bad) == -1 && bad == -1 && mk_fem_assemble(&p,t,NULL,opposite,&bad) == -1 && bad == -1,
          "surface tensor or normal on a tetrahedron refused");
    t[11] = -1; good = mk_fem_assemble(&p,t,NULL,NULL,&bad) == -1 && bad == 0;
    t[11] = 0; good &= mk_fem_assemble(&p,t,NULL,NULL,&bad) == -1 && bad == 0;
    CHECK(good, "negative or zero oriented volume refused");
    mk_fem_free(&p);
    /* Eight nonoverlapping tetrahedra in the eight octants. Each element volume is finite. The total barycentric
       mass of their shared central vertex is greater than DBL_MAX. */
    double oct[21] = {0};
    int octets[32], cells = 0;
    for (int i = 0; i < 3; i++) { oct[3*(2*i+1)+i] = 0x1p342; oct[3*(2*i+2)+i] = -0x1p342; }
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            for (int z = 0; z < 2; z++, cells++) {
                const int flip = (i+j+z)%2;
                octets[4*cells] = 0; octets[4*cells+1] = flip ? 3+j : 1+i;
                octets[4*cells+2] = flip ? 1+i : 3+j; octets[4*cells+3] = 5+z;
            }
    CHECK(!mk_fem_init(&p,7,4,8,octets,NULL) && mk_fem_assemble(&p,oct,NULL,NULL,&bad)==-1 && bad==-1 && zero_result(&p),
          "finite volumes whose assembled nodal mass overflows refused");
    mk_fem_free(&p);
}

static double plane(int n)
{
    const int side = n+1, nv = side*side, nt = 2*n*n;
    const double h = 1.0/n;
    double *v = calloc((size_t)nv*3,sizeof *v), *d = malloc((size_t)nt*3*sizeof *d), *u = malloc((size_t)nv*sizeof *u), *lu = malloc((size_t)nv*sizeof *lu);
    int *t = malloc((size_t)nt*3*sizeof *t);
    int f = 0;
    for (int j = 0; j <= n; j++)
        for (int i = 0; i <= n; i++) {
            const int a = side*j+i;
            v[3*a] = i*h; v[3*a+1] = j*h;
            u[a] = cos(T_PI*i*h)*cos(2*T_PI*j*h);
            if (i == n || j == n) continue;
            const int b = a+1, c = a+side, e = c+1, cells[] = {a,b,e, a,e,c};
            /* diag(2,1/2) in the global axes; each triangle's tensor expressed in its own frame. */
            const double tensors[] = {2,0,.5, 1.25,-.75,1.25};
            memcpy(t+3*f,cells,sizeof cells); memcpy(d+3*f,tensors,sizeof tensors); f += 2;
        }
    mk_fem p = {0};
    double measured = (double)NAN, residual = (double)INFINITY;
    int ok = !mk_fem_init(&p,nv,3,nt,t,NULL) && !mk_fem_assemble(&p,v,d,NULL,NULL);
    if (ok) {
        mk_csr_matvec(&p.L,u,lu);
        const double sx = sin(.5*T_PI*h), sy = sin(T_PI*h), discrete = 4*(2*sx*sx+.5*sy*sy)/(h*h);
        double a = 0, b = 0;
        residual = 0;
        for (int j = 1; j < n; j++)
            for (int i = 1; i < n; i++) {
                const int q = j*side+i;
                a -= u[q]*lu[q]; b += p.lump[q]*u[q]*u[q];
                residual = fmax(residual,fabs(lu[q]/p.lump[q]+discrete*u[q]));
            }
        measured = a/b;
        ok = mass_ok(&p,1) && residual < 5e-11 && fabs(measured-discrete) < 1e-12;
    }
    CHECK(ok, "anisotropic plane n=%d numerical %.12g, exact continuum %.12g, discrete symbol max residual %.3g",n,measured,4*T_PI*T_PI,residual);
    free(v);free(d);free(t);free(u);free(lu);mk_fem_free(&p);
    return fabs(measured-4*T_PI*T_PI);
}

/* C C^T = M_free, B = C^-1 (-L_free) C^-T. Both triangular solves keep the symmetry by congruence. Eigenvalues
   alone suffice. map is the full node -> free variable numbering, negative for Dirichlet boundary nodes. */
static int spectrum(const mk_fem *p, const int *map, int n, double *lambda)
{
    double *b = calloc((size_t)n*n,sizeof *b), *c = calloc((size_t)n*n,sizeof *c);
    if (!b || !c) { free(b);free(c);return -1; }
    for (int i = 0; i < p->L.n; i++) {
        const int r = map ? map[i] : i;
        if (r < 0) continue;
        for (int e = p->L.rowptr[i]; e < p->L.rowptr[i+1]; e++) {
            const int j = p->L.col[e], col = map ? map[j] : j;
            if (col >= 0) { b[r*n+col] = -p->L.val[e]; c[r*n+col] = p->M.val[e]; }
        }
    }
    int rc = mk_chol(c,n);
    if (!rc) {
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < i; k++) {
                const double g = c[i*n+k];
                for (int j = 0; j < n; j++) b[i*n+j] -= g*b[k*n+j];
            }
            for (int j = 0; j < n; j++) b[i*n+j] /= c[i*n+i];
        }
        for (int r = 0; r < n; r++)
            for (int i = 0; i < n; i++) {
                double v = b[r*n+i];
                for (int k = 0; k < i; k++) v -= c[i*n+k]*b[r*n+k];
                b[r*n+i] = v/c[i*n+i];
            }
        rc = mk_sym_eig(b,n,NULL,lambda) < 0 ? -1 : 0;
    }
    free(b);free(c);
    return rc;
}

static void spheres(void)
{
    const double radius = 1.75, origin[] = {0,0,0};
    double prev[4] = {0}, last_h = 0;
    for (int lev = 1; lev <= 3; lev++) {
        tm_mesh mesh = {0};
        tm_sphere(&mesh,radius,origin,lev);
        mk_fem p = {0};
        double *val = malloc((size_t)mesh.nv*sizeof *val), area = 0, h = 0;
        /* Independent area from edge lengths and Heron's formula. */
        for (int f = 0; f < mesh.nt; f++) {
            double e[3];
            for (int k = 0; k < 3; k++) {
                const double *a = mesh.V+3*mesh.T[3*f+k], *b = mesh.V+3*mesh.T[3*f+(k+1)%3];
                e[k] = hypot(hypot(a[0]-b[0],a[1]-b[1]),a[2]-b[2]); h = fmax(h,e[k]);
            }
            const double s = .5*(e[0]+e[1]+e[2]); area += sqrt(s*(s-e[0])*(s-e[1])*(s-e[2]));
        }
        const int rc = mk_fem_init(&p,mesh.nv,3,mesh.nt,mesh.T,NULL) || mk_fem_assemble(&p,mesh.V,NULL,NULL,NULL) || spectrum(&p,NULL,mesh.nv,val);
        CHECK(!rc && mass_ok(&p,area) && fabs(val[0]) < 1e-10, "icosphere level %d, %d vertices: two mass sums equal area %.12g, constant mode zero",lev,mesh.nv,area);
        if (rc) { free(val);mk_fem_free(&p);tm_free(&mesh);return; }
        for (int l = 1; l <= 3; l++) {
            const int start = l*l, stop = (l+1)*(l+1);
            const double exact = l*(l+1)/(radius*radius);
            double err = 0;
            for (int j = start; j < stop; j++) err = fmax(err,fabs(val[j]-exact));
            const double order = lev > 1 ? log(prev[l]/err)/log(last_h/h) : 0;
            CHECK(err > 0 && err < .42*exact && (lev < 3 || (order > 1.8 && order < 2.35)),
                  "icosphere n=%d h=%.9g l=%d multiplicity=%d min=%.12g max=%.12g exact=%.12g max_error=%.9g order=%.6g",
                  mesh.nv,h,l,2*l+1,val[start],val[stop-1],exact,err,order);
            prev[l] = err;
        }
        last_h = h;
        free(val);mk_fem_free(&p);tm_free(&mesh);
    }
}

static void cubes(void)
{
    double prev_d = 0, prev_n = 0;
    const int grids[] = {2,4,8,10};
    for (int lev = 0; lev < 4; lev++) {
        const int n = grids[lev];
        const int side = n+1, nv = side*side*side, ne = 6*n*n*n;
        int *t = malloc((size_t)4*ne*sizeof *t), *map = malloc((size_t)nv*sizeof *map), f = 0, nf = 0;
        double *v = malloc((size_t)3*nv*sizeof *v), *ln = malloc((size_t)nv*sizeof *ln), *ld = malloc((size_t)nv*sizeof *ld);
        const int step[] = {1,side,side*side};
        const int perm[6][3] = {{0,1,2},{1,2,0},{2,0,1},{0,2,1},{2,1,0},{1,0,2}};
        for (int z = 0; z <= n; z++)
            for (int y = 0; y <= n; y++)
                for (int x = 0; x <= n; x++) {
                    const int a = (z*side+y)*side+x;
                    v[3*a] = (double)x/n; v[3*a+1] = (double)y/n; v[3*a+2] = (double)z/n;
                    map[a] = x && y && z && x < n && y < n && z < n ? nf++ : -1;
                    if (x==n || y==n || z==n) continue;
                    for (int j = 0; j < 6; j++) {
                        const int b = a+step[perm[j][0]], c = b+step[perm[j][1]], d = c+step[perm[j][2]];
                        t[4*f] = a; t[4*f+1] = j<3 ? b : c; t[4*f+2] = j<3 ? c : b; t[4*f+3] = d; f++;
                    }
                }
        mk_fem p = {0};
        const int rc = mk_fem_init(&p,nv,4,f,t,NULL) || mk_fem_assemble(&p,v,NULL,NULL,NULL) || spectrum(&p,NULL,nv,ln) || spectrum(&p,map,nf,ld);
        CHECK(!rc && mass_ok(&p,1) && fabs(ln[0]) < 1e-10, "tetrahedral cube n=%d, %d tetrahedra: unit volume, constant Neumann mode",n,f);
        if (!rc) {
            const double exact = T_PI*T_PI, ed = fabs(ld[0]-3*exact);
            double en = 0;
            for (int l = 1; l <= 3; l++) en = fmax(en,fabs(ln[l]-exact));
            const double ratio = lev ? log((double)n/grids[lev-1]) : 1;
            const double pd = lev ? log(prev_d/ed)/ratio : 0, pn = lev ? log(prev_n/en)/ratio : 0;
            CHECK(ed > 0 && (n < 8 || (pd > 1.75 && pd < 2.4)) && (n < 10 || ed < 0.06*3*exact),
                  "cube Dirichlet n=%d free=%d lambda=%.12g exact=%.12g error=%.9g order=%.6g",n,nf,ld[0],3*exact,ed,pd);
            CHECK(en > 0 && (n < 8 || (pn > 1.75 && pn < 2.4 && en < .025*exact)),
                  "cube Neumann n=%d free=%d multiplicity=3 min=%.12g max=%.12g exact=%.12g max_error=%.9g order=%.6g",n,nv,ln[1],ln[3],exact,en,pn);
            prev_d = ed; prev_n = en;
        }
        mk_fem_free(&p);free(t);free(map);free(v);free(ln);free(ld);
        if (rc) return;
    }
}

int main(void)
{
    elements(); refusals();
    if (wrong) return 1;
    const double e1 = plane(12), e2 = plane(24), order = log2(e1/e2);
    CHECK(order > 1.95 && order < 2.05,"anisotropic plane mode continuum order=%.6g, errors %.9g and %.9g",order,e1,e2);
    if (wrong) return 1;
    spheres(); cubes();
    return wrong != 0;
}
