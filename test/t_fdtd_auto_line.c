/* Microstrip on the assembled Yee grid. The line is uniform along y. Its
   static potential and its finite-frequency hybrid mode use independent
   reductions of the same discrete Maxwell equations. */
#include "../include/mk_fdtd_auto.h"
#include "../include/mk_mom_layer_line.h"
#include "../include/mk_linalg.h"
#include "../include/mk_symeig.h"
#include "../include/mk_root.h"
#include "t.h"
/* A uniform line separates along its length. Diagonalize the transverse
   difference on the actual x grid; eliminate z cells by their scalar flux.
   The strip is the set of shorted E edges in the generated plan. */
struct section {
    int nx, nz, sheet, nlong, ncross;
    const double *dx, *dz;
    const int *long_node, *cross_edge;
    double er[2], yee_k0, physical_k0, dy;
    double *kx2, *mode, *matrix, *rhs, *voltage;
    double impedance;
    int *piv;
};

static int make_modes(struct section *s)
{
    const int n = s->nx - 1, l = s->nlong, p = l + s->ncross;
    const size_t nn = (size_t)n * n;
    double *a = calloc(nn, sizeof *a), *v = malloc(nn * sizeof *v);
    double *weight = malloc((size_t)n * sizeof *weight);
    s->kx2 = calloc((size_t)s->nx, sizeof *s->kx2);
    s->mode = calloc((size_t)s->nx * p, sizeof *s->mode);
    s->matrix = malloc((size_t)(p+1) * (p+1) * sizeof *s->matrix);
    s->rhs = malloc((size_t)(p+1) * sizeof *s->rhs);
    s->piv = malloc((size_t)(p+1) * sizeof *s->piv);
    s->voltage = malloc((size_t)p * sizeof *s->voltage);
    int ok = 0;
    if (!a || !v || !weight || !s->kx2 || !s->mode ||
        !s->matrix || !s->rhs || !s->piv || !s->voltage) goto done;
    for (int i = 0; i < n; ++i)
        weight[i] = sqrt(0.5*(s->dx[i]+s->dx[i+1]));
    for (int i = 0; i < n; ++i) {
        a[i*n+i] = (1.0/s->dx[i] + 1.0/s->dx[i+1]) / (weight[i]*weight[i]);
        if (i+1 < n) a[i*n+i+1] = -1.0/(s->dx[i+1]*weight[i]*weight[i+1]);
    }
    if (mk_sym_eig(a,n,v,s->kx2+1) < 0) goto done;
    double width = 0.0;
    for (int i = 0; i <= n; ++i) width += s->dx[i];
    for (int i = l; i < p; ++i) s->mode[i] = 1.0/sqrt(width);
    for (int m = 0; m < n; ++m) {
        double *mode = s->mode + (size_t)(m+1)*p;
        if (!(s->kx2[m+1] > 0.0)) goto done;
        const double kx = sqrt(s->kx2[m+1]);
        for (int j = 0; j < l; ++j) {
            const int i = s->long_node[j]-1;
            mode[j] = v[i*n+m] / weight[i];
        }
        for (int j = 0; j < s->ncross; ++j) {
            const int i = s->cross_edge[j];
            const double left = i ? v[(i-1)*n+m]/weight[i-1] : 0.0;
            const double right = i<n ? v[i*n+m]/weight[i] : 0.0;
            mode[l+j] = (right-left)/(s->dx[i]*kx);
        }
    }
    ok = 1;
done:
    free(a); free(v); free(weight);
    return ok;
}

static void free_modes(struct section *s)
{
    free(s->kx2); free(s->mode); free(s->matrix); free(s->rhs); free(s->piv); free(s->voltage);
}

/* Discrete outward derivative at a layer surface with potential one and a
   grounded opposite wall. Each half cell supplies half of the mass term. */
static double layer(const struct section *s, int side, double gamma2)
{
    const int step = side ? -1 : 1, end = side ? s->sheet-1 : s->sheet;
    int k = side ? s->nz-1 : 0;
    double d = s->dz[k], y = 1.0/d + 0.5*gamma2*d;
    for (k += step; k != end; k += step) {
        d = s->dz[k];
        const double t = y + 0.5*gamma2*d;
        y = 0.5*gamma2*d + t/(1.0+d*t);
    }
    return y;
}

static double capacitance(struct section *s, int air)
{
    const int l = s->nlong, p = l + s->ncross;
    memset(s->matrix, 0, (size_t)l*l*sizeof *s->matrix);
    for (int m = 1; m < s->nx; ++m) {
        const double g = s->kx2[m];
        const double flux = (air ? 1.0 : s->er[0])*layer(s,0,g)
                          + (air ? 1.0 : s->er[1])*layer(s,1,g);
        const double *v = s->mode + (size_t)m*p;
        for (int i = 0; i < l; ++i)
            for (int j = 0; j <= i; ++j)
                s->matrix[i*l+j] += (v[i]/flux)*v[j];
    }
    for (int i = 0; i < l; ++i) s->rhs[i] = 1.0;
    if (mk_chol(s->matrix,l) || mk_chol_solve(s->matrix,l,s->rhs)) return nan("");
    double charge = 0.0;
    for (int i = 0; i < l; ++i) charge += s->rhs[i];
    return charge*MK_FDTD_EPS0;
}

/* Tangential, discrete Maxwell Green function on the metal sheet. The last
   row fixes net longitudinal current to one; at propagation the voltage
   multiplier enforcing that current vanishes. */
static double propagation(double ephys, void *arg)
{
    struct section *s = arg;
    const int l = s->nlong, p = l + s->ncross, n = p+1;
    const double k02 = s->yee_k0*s->yee_k0;
    const double b = 2.0*sin(0.5*s->dy*s->physical_k0*sqrt(ephys))/s->dy;
    memset(s->matrix, 0, (size_t)n*n*sizeof *s->matrix);
    memset(s->voltage, 0, (size_t)p*sizeof *s->voltage);
    for (int m = 0; m < s->nx; ++m) {
        const double kx2 = s->kx2[m], q2 = kx2 + b*b;
        const double g0 = q2 - k02*s->er[0], g1 = q2 - k02*s->er[1];
        const double y0 = layer(s,0,g0), y1 = layer(s,1,g1);
        const double te = 1.0/(y0+y1);
        /* Multiply numerator and denominator by g0*g1 to remain finite at
           a single layer's grazing angle. The constant x-edge mode is TE. */
        const double denom = k02*(s->er[0]*y0*g1+s->er[1]*y1*g0);
        const double tm = m ? -g0*g1/denom : 0.0;
        const double yy = (b*b*tm+kx2*te)/q2;
        const double xx = (kx2*tm+b*b*te)/q2;
        const double xy = b*sqrt(kx2)*(tm-te)/q2;
        const double *v = s->mode + (size_t)m*p;
        /* Integral of E_z down the central strip-to-ground path. In the
           homogeneous lower layer its discrete derivative telescopes. */
        const double centre = 0.5*(v[l/2]+v[(l-1)/2]);
        const double normal = m ? -g1/denom : 0.0;
        for (int i = 0; i < p; ++i)
            s->voltage[i] += centre*normal*(i<l ? b : sqrt(kx2))*v[i];
        for (int i = 0; i < p; ++i)
            for (int j = 0; j <= i; ++j) {
                const double d = i < l ? yy : j < l ? xy : xx;
                s->matrix[i*n+j] += d*v[i]*v[j];
            }
    }
    for (int i = 0; i < p; ++i) {
        for (int j = 0; j < i; ++j) s->matrix[j*n+i] = s->matrix[i*n+j];
        s->matrix[i*n+p] = s->matrix[p*n+i] = i < l ? 1.0 : 0.0;
        s->rhs[i] = 0.0;
    }
    s->rhs[p] = 1.0;
    if (mk_lu(s->matrix,n,s->piv) || mk_lu_solve(s->matrix,n,s->piv,s->rhs))
        return nan("");
    double voltage = 0.0;
    for (int i = 0; i < p; ++i) voltage += s->voltage[i]*s->rhs[i];
    s->impedance = -MK_FDTD_MU0*MK_FDTD_C0*s->yee_k0*voltage;
    return s->rhs[p];
}

struct line_result {
    double z, za, es, ef, vi, homogeneous_error, homogeneous_z_error;
    int nx, ny, nz, strip_nodes;
};

static int evaluate(struct section *s, struct line_result *r)
{
    if (!make_modes(s)) return 0;
    const double cv = capacitance(s,1), c = capacitance(s,0);
    r->z = 1.0/(MK_FDTD_C0*sqrt(c*cv));
    r->za = 1.0/(MK_FDTD_C0*cv);
    r->es = c/cv;
    const mk_root_opts opt = {.xtol=1e-11,.maxit=80};
    mk_root_out root;
    const double lo = fmin(s->er[0],s->er[1]), hi = fmax(s->er[0],s->er[1]);
    if (mk_root_brent(propagation,s,0.97*lo,1.03*hi,&opt,&root)) return 0;
    r->ef = root.x;
    if (!isfinite(propagation(root.x,s))) return 0;
    r->vi = s->impedance;
    /* A homogeneous two-conductor TEM line obeys K_y^2 = eps_r Omega^2/c^2. */
    const double e = 2.25;
    s->er[0] = s->er[1] = e;
    const double beta = 2.0*asin(0.5*s->dy*sqrt(e)*s->yee_k0)/s->dy;
    const double exact = (beta/s->physical_k0)*(beta/s->physical_k0);
    if (mk_root_brent(propagation,s,0.97*exact,1.03*exact,&opt,&root)) return 0;
    r->homogeneous_error = fabs(root.x/exact - 1.0);
    if (!isfinite(propagation(root.x,s))) return 0;
    r->homogeneous_z_error = fabs(s->impedance/(r->za/sqrt(e))-1.0);
    return isfinite(r->z) && isfinite(r->es) && isfinite(r->vi);
}

struct reference { double za, z, es, ef; };
static struct reference papers(double w, double h, double er, double f)
{
    const double u=w/h, u4=pow(u,4.0), pi=3.14159265358979323846;
    const double a=1.0+log((u4+pow(u/52.0,2.0))/(u4+0.432))/49.0
                      +log1p(pow(u/18.1,3.0))/18.7;
    const double b=0.564*pow((er-0.9)/(er+3.0),0.053);
    const double es=0.5*(er+1.0)+0.5*(er-1.0)*pow(1.0+10.0/u,-a*b);
    const double fu=6.0+(2.0*pi-6.0)*exp(-pow(30.666/u,0.7528));
    const double za=(MK_FDTD_MU0*MK_FDTD_C0)/(2.0*pi)*log(fu/u+hypot(1.0,2.0/u));
    const double fh=(f*1e-9)*(h*100.0);
    const double p1=0.27488+(0.6315+0.525/pow(1.0+0.157*fh,20.0))*u-0.065683*exp(-8.7513*u);
    const double p2=-0.33622*expm1(-0.03442*er);
    const double p3=-0.0363*exp(-4.6*u)*expm1(-pow(fh/3.87,4.97));
    const double p4=1.0-2.751*expm1(-pow(er/15.916,8.0));
    const double p=p1*p2*pow(10.0*fh*(0.1844+p3*p4),1.5763);
    return (struct reference){za, za/sqrt(es), es, er-(er-es)/(1.0+p)};
}

/* A one-cell solver with all three minimum widths and the minimum material
   constants has the identical conservative time step to the complete grid. */
static double time_step(const mk_fdtd_config *cfg)
{
    double narrow[3];
    mk_fdtd_config small = {.n={1,1,1}, .courant=cfg->courant};
    for (int a=0; a<3; ++a) {
        narrow[a]=cfg->spacing[a][0];
        for (int i=1; i<cfg->n[a]; ++i)
            narrow[a]=fmin(narrow[a],cfg->spacing[a][i]);
        small.spacing[a]=narrow+a;
    }
    mk_fdtd state={0};
    if (!mk_fdtd_init(&state,&small)) return nan("");
    const double dt=state.dt;
    mk_fdtd_free(&state);
    return dt;
}

static int strip(double refinement, int control, int walls, struct line_result *result)
{
    const double h=0.0005, f=6e9, width=control ? 2.5*h : 2.0*h;
    const double er=control ? 2.0 : 4.0;
    const double side=(double)walls*h, depth=2.0*h, top=h+side;
    /* Integer coordinates in units of h/4. Both strips are centered. */
    const int hw=(int)lround(2.0*width/h);
    const mk_poly2_i outline[]={{-hw,0},{hw,0},{hw,8},{-hw,8}};
    const size_t end[]={4};
    const mk_fdtd_auto_material media[]={{.eps_r=1,.mu_r=1},{.eps_r=er,.mu_r=1}};
    const mk_fdtd_auto_shape shapes[]={
        {.kind=MK_FDTD_AUTO_BOX,.material=1,.priority=1,.lo={-side,0,0},.hi={side,depth,h}},
        {.kind=MK_FDTD_AUTO_SHEET,.material=0,.priority=2,.lo={0,0,h},.hi={0,0,h},
         .polygon={outline,4,end,1},.unit=h/4}
    };
    const mk_fdtd_auto_scene scene={
        .materials=media,.nmaterials=2,.shapes=shapes,.nshapes=2,
        .fmin=0.5e9,.fmax=6e9,.phase_error=0.02,
        .bounded=1,.lo={-side,0,0},.hi={side,depth,top}
    };
    mk_fdtd_auto mesh={0};
    const char *error=mk_fdtd_auto_build(&mesh,&scene,refinement);
    if (error) { fprintf(stderr,"microstrip scene: %s\n",error); return 0; }
    const int nx=mesh.cfg.n[0], ny=mesh.cfg.n[1], nz=mesh.cfg.n[2], slice=ny/2;
    int ok=0, k=1;
    int *nodes=calloc((size_t)nx+1,sizeof *nodes), *edges=calloc((size_t)nx,sizeof *edges);
    struct section s={.nx=nx,.nz=nz,.dx=mesh.cfg.spacing[0],.dz=mesh.cfg.spacing[2],
                      .long_node=nodes,.cross_edge=edges};
    if (!nodes || !edges || !mesh.pec || nx<3 || nz<2) goto done;
    while (k<nz && mesh.axis[2][k]!=h) ++k;
    if (k==nz) goto done;
    s.sheet=k;
    s.er[0]=mesh.cfg.eps_r[(size_t)slice*nz];
    s.er[1]=mesh.cfg.eps_r[(size_t)slice*nz+k];
    for (int i=0; i<nx; ++i) {
        for (int j=0; j<nz; ++j) {
            const size_t cell=((size_t)i*ny+slice)*nz+j;
            if (mesh.cfg.eps_r[cell]!=s.er[j>=k] || mesh.cfg.mu_r[cell]!=1.0 ||
                mesh.cfg.sigma_e[cell]!=0.0) goto done;
        }
        const size_t u=((size_t)i*(ny+1)+slice)*(nz+1)+k;
        if (mesh.pec[u]&2) nodes[s.nlong++]=i;
        if (mesh.pec[u]&1) edges[s.ncross++]=i;
    }
    if (s.nlong<2 || s.ncross!=s.nlong-1 ||
        nodes[0]<=0 || nodes[s.nlong-1]>=nx) goto done;
    for (int i=0; i<s.ncross; ++i)
        if (edges[i]!=nodes[i] || nodes[i+1]!=nodes[i]+1) goto done;
    const double dt=time_step(&mesh.cfg), omega=2.0*T_PI*f;
    s.dy=mesh.cfg.spacing[1][slice];
    s.physical_k0=omega/MK_FDTD_C0;
    s.yee_k0=2.0*sin(0.5*omega*dt)/(dt*MK_FDTD_C0);
    result->nx=nx; result->ny=ny; result->nz=nz; result->strip_nodes=s.nlong;
    ok=evaluate(&s,result);
done:
    free_modes(&s);
    free(nodes); free(edges); mk_fdtd_auto_free(&mesh);
    return ok;
}

static double scaled_change(double a, double b) { return fabs(a/b-1.0); }

int main(int argc, char **argv)
{
    const int control=argc==2 && strcmp(argv[1],"--wrong")==0;
    const int single=argc==3 && strcmp(argv[1],"--level")==0;
    if (argc>1 && !control && !single) return 2;
    const double h=0.0005, f=6e9;
    const struct reference ref=papers(2.0*h,h,4.0,f);
    struct line_result previous={0}, now={0};
    const double levels[]={2.0,4.0,8.0,16.0};
    const int walls=128;
    const int count=single ? 1 : control ? 2 : (int)(sizeof levels/sizeof *levels);
    for (int i=0; i<count; ++i) {
        const double refine=single ? strtod(argv[2],NULL) : levels[i];
        previous=now;
        const int ok=strip(refine,control && i==count-1,walls,&now);
        CHECK(ok,"microstrip at refinement %.4g, nx %d ny %d nz %d, strip nodes %d, solved %d = 1",
              refine,now.nx,now.ny,now.nz,now.strip_nodes,ok);
        if (!ok) return wrong;
        CHECK(now.z>0.0 && now.za>0.0 && now.vi>0.0 && now.es>1.0 && now.ef>1.0,
              "microstrip refinement %.8g: Zvac %.12g and Z0 %.12g ohm > 0, static epsilon %.12g and 6 GHz epsilon %.12g > 1, 6 GHz V/I %.12g ohm > 0",
              refine,now.za,now.z,now.es,now.ef,now.vi);
        CHECK(fmax(now.homogeneous_error,now.homogeneous_z_error)<1e-9,
              "uniform dielectric TEM phase error %.9g, V/I error %.9g, each < 1e-9",
              now.homogeneous_error,now.homogeneous_z_error);
    }
    const double ze=scaled_change(now.z,ref.z), ea=scaled_change(now.es,ref.es);
    const double za=scaled_change(now.za,ref.za), ef=scaled_change(now.ef,ref.ef);
    const double bound=(1.0+0.0003)/sqrt(1.0-0.002)-1.0;
    CHECK(za<0.0003,"Hammerstad-Jensen vacuum impedance %.10g versus %.10g ohm, relative error %.7g < 0.0003",now.za,ref.za,za);
    CHECK(ea<0.002,"Hammerstad-Jensen static effective permittivity %.10g versus %.10g, relative error %.7g < 0.002",now.es,ref.es,ea);
    CHECK(ze<bound,"Hammerstad-Jensen loaded impedance %.10g versus %.10g ohm, relative error %.7g < %.7g",now.z,ref.z,ze,bound);
    CHECK(ef<0.006,"Kirschning-Jansen 6 GHz effective permittivity %.10g versus %.10g, relative error %.7g < 0.006",now.ef,ref.ef,ef);
    CHECK(scaled_change(now.ef,now.es)>0.006,"resolved microstrip dispersion %.7g > 0.006",scaled_change(now.ef,now.es));
    if (count>1) {
        const double dz=scaled_change(now.z,previous.z), de=scaled_change(now.es,previous.es);
        const double df=scaled_change(now.ef,previous.ef), dv=scaled_change(now.vi,previous.vi);
        CHECK(fmax(fmax(dz,dv),fmax(de,df))<0.001,
              "microstrip refinement changes Z0 %.7g, static epsilon %.7g, 6 GHz V/I %.7g, 6 GHz epsilon %.7g, maximum < 0.001",
              dz,de,dv,df);
    }
    const int pulses=512, cells=walls*pulses;
    const double hs[]={h,walls*h}, ers[]={4,1};
    mk_mom_layer_line_result mom={.z0=nan(""),.eps_eff=nan("")};
    const int ok=mk_mom_layer_line(2,hs,ers,1,2.0*walls*h,cells,(cells-pulses)/2,pulses,16*cells,&mom);
    CHECK(ok==1,"independent layered moment calculation: %d pulses, %d harmonics, solved %d = 1; Z0 %.12g ohm, static epsilon %.12g; Yee minus MoM %.9g ohm and %.9g",
          pulses,16*cells,ok,mom.z0,mom.eps_eff,now.z-mom.z0,now.es-mom.eps_eff);
    return wrong;
}
