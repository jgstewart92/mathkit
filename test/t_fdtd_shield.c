/* A material reference, two independent excitations of both sides, a transmitted
   pulse and a closed shield on an automatically built mesh. The dimensions,
   material inputs and drives are MADE UP test cases. */
#include "../include/mk_fdtd_shield.h"
#include "t.h"

static const double complex unit_i = (double complex)I;

/* The denominators in Vance (1974), eq. 46, written as integrals of positive
   terms. This independent quadrature also works at exactly 45 degrees. */
static double hole_factor(double angle)
{
    double t=tan(angle), q=t<=1.0?t:1.0/t, sum=0.0;
    for (int j=0;j<256;++j) {
        double v=(j+0.5)*T_PI/512.0, s=sin(v), c=cos(v);
        sum+=(t<=1.0?c*c:s*s)/sqrt(c*c+q*q*s*s);
    }
    return 1.0/((T_PI/512.0)*sum*(t<=1.0?1.0:q));
}

static void source_values(void)
{
    const double sigma=5.8e7, d=80e-6, p=0.027;
    mk_fdtd_shield_law m;
    double foil=HUGE_VAL, dc=0.0, holes=0.0, band=HUGE_VAL;
    double rfoil=(double)NAN, xfoil=(double)NAN, rbraid=(double)NAN, mbraid=(double)NAN;
    if (mk_fdtd_shield_foil(&m,d,sigma,1.0)) {
        double complex z;
        if (mk_fdtd_shield_transfer(&z,m,0,p)) {
            rfoil=creal(z);
            foil=cabs(z*(sigma*d*p)-1.0);
        }
        double w=1.7/(MK_FDTD_MU0*sigma*d*d), skin=sqrt(2.0/(w*MK_FDTD_MU0*sigma));
        double complex x=(1.0+unit_i)*d/skin, want=x/(csinh(x)*(sigma*d*p));
        if (mk_fdtd_shield_transfer(&z,m,w/(2*T_PI),p)) {
            xfoil=cimag(z);
            band=cabs(z/want-1.0);
        }
    }
    CHECK(foil<1e-13 && band<3e-13,"foil DC resistance %.8g and diffusion reactance %.8g ohm/m",rfoil,xfoil);
    const int c=16, n=5;
    for (int a=0;a<3;++a) {
        double angle=(30.0+15.0*a)*T_PI/180.0, ca=cos(angle);
        double r=4.0/(T_PI*d*d*sigma*c*n*ca), f=(n*c*d)/(2*p*ca);
        double h=(T_PI*MK_FDTD_MU0/(6*c))*pow(1.0-f,3)*hole_factor(angle);
        if (!mk_fdtd_shield_braid(&m,p,c,n,d,angle,sigma,1.0)) { dc=holes=HUGE_VAL; break; }
        dc=fmax(dc,fabs(m.resistance/(p*r)-1.0));
        holes=fmax(holes,fabs(m.aperture/(p*h)-1.0));
        if (a==1) { rbraid=m.resistance/p; mbraid=m.aperture/p; }
    }
    CHECK(dc<1e-12,"axial DC resistance of parallel helical braid wires, %.8g ohm/m at 45 degrees",rbraid);
    CHECK(holes<1e-11,"aperture inductance at three lay angles, %.8g H/m at 45 degrees",mbraid);
}

/* Infer the full reciprocal impedance matrix from fields. Curl H minus the
   measured dielectric displacement current is each face's actual sheet K.
   Orthogonal drives determine both matrix columns without assuming an unloaded
   opposite face. The material routines are not used by the reference. */
typedef struct { double complex e[2], k[2]; } measurement;

static int drive(mk_fdtd_shield_law m, double wtau, int side, measurement *out)
{
    enum { period=80, cycles=28, keep=6 };
    const double w=wtau/m.tau, cn=0.83;
    double dt=2.0*T_PI/(w*period), d=dt*MK_FDTD_C0*sqrt(3.0)/cn;
    double dx[]={d,1.2*d,d,1.3*d}, transverse=d;
    mk_fdtd_config cfg={.n={4,1,1},.face={0,0,MK_FDTD_PMC,MK_FDTD_PMC,0,0},.courant=cn,
                        .spacing={dx,&transverse,&transverse}};
    const unsigned char inside[]={0,0,1,1};
    mk_fdtd_shield_law law[]={m,m,m};
    mk_fdtd s={0};
    int ok=0,q[3]={2,0,0};
    if (!mk_fdtd_init(&s,&cfg) || !mk_fdtd_set_shield(&s,&cfg,inside,law,12)) goto end;
    *out=(measurement){0};
    for (int n=0;n<cycles*period;++n) {
        double angle=2.0*T_PI*(n+0.5)/period;
        double ramp=fmin(1.0,(n+0.5)/(4.0*period));
        double signal=cos(angle)*(0.5-0.5*cos(T_PI*ramp));
        mk_fdtd_excitation src[4];
        for (int j=0;j<2;++j) for (int c=0;c<2;++c)
            src[2*j+c]=(mk_fdtd_excitation){MK_FDTD_HY,{1+c,j,0}, c==side?(c?signal:-signal):0.0,1};
        double old[2], next[2];
        for (int c=0;c<2;++c) if (!mk_fdtd_shield_field(&s,2,q,c,old+c)) goto end;
        if (!mk_fdtd_step_sources(&s,NULL,0.0,src,4)) goto end;
        for (int c=0;c<2;++c) if (!mk_fdtd_shield_field(&s,2,q,c,next+c)) goto end;
        if (n>=(cycles-keep)*period) {
            double complex phase=cos(angle)-unit_i*sin(angle);
            for (int c=0;c<2;++c) {
                double h=mk_fdtd_point(&s,MK_FDTD_HY,1+c,0,0);
                double displacement=MK_FDTD_EPS0*0.5*dx[1+c]*(next[c]-old[c])/s.dt;
                out->k[c]+=phase*((c?h:-h)-displacement);
                out->e[c]+=phase*0.5*(next[c]+old[c]);
            }
        }
    }
    ok=1;
end:
    mk_fdtd_free(&s); return ok;
}

static double measured(mk_fdtd_shield_law m, double target)
{
    measurement left={0},right={0};
    if (!drive(m,target,0,&left) || !drive(m,target,1,&right)) return HUGE_VAL;
    double complex det=left.k[0]*right.k[1]-right.k[0]*left.k[1];
    if (cabs(det)<1e-9) return HUGE_VAL;
    double complex t0=(right.e[0]*left.k[0]-left.e[0]*right.k[0])/det;
    double complex t1=(left.e[1]*right.k[1]-right.e[1]*left.k[1])/det;
    double complex self=(left.e[0]*right.k[1]-right.e[0]*left.k[1])/det;
    double w=(target/m.tau)*(80/T_PI)*tan(T_PI/80);
    double complex x=(1.0+unit_i)*sqrt(w*m.tau/2);
    double complex want=m.resistance*x/csinh(x)+unit_i*w*m.aperture;
    double complex zs=m.resistance*x/ctanh(x)+unit_i*w*m.aperture;
    return fmax(cabs(self/zs-1.0),fmax(cabs(t0/want-1.0),cabs(t1/want-1.0)));
}

static void field_impedance(void)
{
    mk_fdtd_shield_law foil={0},braid={0};
    double lo=HUGE_VAL, hi=HUGE_VAL, wire=HUGE_VAL;
    if (mk_fdtd_shield_foil(&foil,0.0001,1.0e6,1.0) &&
        mk_fdtd_shield_braid(&braid,0.025,16,5,0.00012,0.66,3.0e7,1.0)) {
        lo=measured(foil,0.015);
        hi=measured(foil,4.0);
        wire=measured(braid,0.07);
    }
    CHECK(lo<1e-5 && hi<2e-4,"two-sided foil field transfer, low frequency %.3g, skin-depth band %.3g relative error",lo,hi);
    CHECK(wire<1e-4,"two-sided braid field transfer against wire diffusion plus aperture flux, relative error %.3g",wire);
}

static double plain_or_split(const mk_fdtd *s, int a, int i, int j, int k, int inside)
{
    const int q[3]={i,j,k};
    double v;
    return mk_fdtd_shield_field(s,a,q,inside,&v)?v:mk_fdtd_point(s,a,i,j,k);
}

/* Check Faraday's law on a bulk face one half cell inside the shield and on
   both sides of an interface-normal face. A tangentially varying pulse drives
   flux through the skin and makes the two contours different. */
static void face_flux(void)
{
    enum { n=5 };
    double d[n]={0.07,0.08,0.09,0.10,0.11};
    mk_fdtd_config cfg={.n={n,n,n},.spacing={d,d,d},.courant=0.8};
    unsigned char labels[n*n*n];
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) for (int k=0;k<n;++k)
        labels[(i*n+j)*n+k]=i>=2;
    mk_fdtd_shield_law law[3];
    mk_fdtd s={0};
    double err=HUGE_VAL, contrast=0.0;
    if (!mk_fdtd_shield_foil(law,0.0008,1000.0,1.0)) goto done;
    law[1]=law[2]=law[0];
    if (!mk_fdtd_init(&s,&cfg) || !mk_fdtd_set_shield(&s,&cfg,labels,law,8)) goto done;
    if (!mk_fdtd_source(&s,MK_FDTD_HY,1,2,2,0.6,1) || !mk_fdtd_step(&s,NULL,0.0)) goto done;
    double h[3],curl[3],scale=s.dt/MK_FDTD_MU0;
    for (int side=0;side<2;++side) {
        h[side]=plain_or_split(&s,MK_FDTD_HX,2,2,2,side);
        curl[side]=(plain_or_split(&s,2,2,3,2,side)-plain_or_split(&s,2,2,2,2,side))/d[2]
                  -(plain_or_split(&s,1,2,2,3,side)-plain_or_split(&s,1,2,2,2,side))/d[2];
    }
    h[2]=mk_fdtd_point(&s,MK_FDTD_HY,2,2,2);
    curl[2]=(plain_or_split(&s,0,2,2,3,1)-plain_or_split(&s,0,2,2,2,1))/d[2]
           -(plain_or_split(&s,2,3,2,2,1)-plain_or_split(&s,2,2,2,2,1))/d[2];
    contrast=fabs(curl[1]-curl[0])*scale;
    if (!mk_fdtd_step(&s,NULL,0.0)) goto done;
    err=0.0;
    for (int i=0;i<3;++i) {
        double got=i<2?plain_or_split(&s,MK_FDTD_HX,2,2,2,i):mk_fdtd_point(&s,MK_FDTD_HY,2,2,2);
        err=fmax(err,fabs(got-h[i]+scale*curl[i]));
    }
done:
    mk_fdtd_free(&s);
    CHECK(contrast>1e-8 && err<1e-12,"one-sided Faraday flux and interior propagation, field difference %.7g A/m",contrast);
}

/* The area of a transmitted isolated pulse is its zero-frequency Fourier
   coefficient. At normal incidence the independent dc limit is 2R/(eta+2R). */
static double pulse_area(int screened, mk_fdtd_shield_law law)
{
    enum { nx=180, plane=85, probe=105 };
    const double dx=0.003,w=8.0*dx,eta=MK_FDTD_C0*MK_FDTD_MU0;
    double axis[nx]; unsigned char in[nx];
    for (int i=0;i<nx;++i) { axis[i]=dx; in[i]=i>=plane; }
    mk_fdtd_config cfg={.n={nx,1,1},.spacing={axis,&w,&w},.courant=0.93,
                        .face={0,0,MK_FDTD_PMC,MK_FDTD_PMC,0,0}};
    mk_fdtd s={0};
    double area=(double)NAN;
    if (!mk_fdtd_init(&s,&cfg)) return area;
    mk_fdtd_shield_law laws[3]={law,law,law};
    if (screened && !mk_fdtd_set_shield(&s,&cfg,in,laws,6)) goto done;
    for (int i=1;i<nx;++i) for (int j=0;j<=1;++j) {
        double x=(i-40.0)*dx/w, y=x+(0.5*dx+0.5*MK_FDTD_C0*s.dt)/w;
        s.field[2][mk_fdtd_index(&s,i,j,0)]=exp(-x*x);
        s.field[4][mk_fdtd_index(&s,i,j,0)]=-exp(-y*y)/eta;
    }
    area=0.0;
    for (int n=0;n<125;++n) {
        if (!mk_fdtd_step(&s,NULL,0.0)) { area=(double)NAN; break; }
        area+=mk_fdtd_point(&s,2,probe,0,0)*s.dt;
    }
done:
    mk_fdtd_free(&s); return area;
}

static void through_wave(void)
{
    mk_fdtd_shield_law m;
    double ratio=(double)NAN,want=0.0;
    if (mk_fdtd_shield_foil(&m,8e-6,5.0e4,1.0)) {
        ratio=pulse_area(1,m)/pulse_area(0,m);
        double r=1.0/(8e-6*5.0e4);
        want=2.0*r/(MK_FDTD_C0*MK_FDTD_MU0+2.0*r);
    }
    CHECK(isfinite(ratio) && fabs(ratio-want)<0.001*want,
          "transmitted plane-wave pulse, area ratio %.7f, expected %.7f",ratio,want);
}

static void refusals(void)
{
    double d[8]={1,1,1,1,1,1,1,1}, wt=2.0;
    mk_fdtd_config cfg={.n={8,1,1},.spacing={d,&wt,&wt},.courant=0.8,
        .face={MK_FDTD_CPML,0,MK_FDTD_PMC,MK_FDTD_PMC,0,0},.pml={{2,3.0,1.0,1.0,0.0}}};
    const unsigned char good[]={0,0,0,0,1,1,1,1}, layer[]={0,1,1,1,1,1,1,1};
    mk_fdtd_shield_law law[3]={{1,0.01,0},{1,0.01,0},{1,0.01,0}};
    mk_fdtd s={0};
    int ok=mk_fdtd_init(&s,&cfg) && mk_fdtd_set_shield(&s,&cfg,good,law,4);
    if (ok) {
        mk_fdtd prior=s;
        mk_fdtd_shield_law keep=law[0];
        ok=!mk_fdtd_set_shield(&s,&cfg,layer,law,4) && memcmp(&s,&prior,sizeof s)==0 &&
           !mk_fdtd_shield_braid(law,0.001,12,5,0.0008,0.5,1e7,1.0) &&
           memcmp(law,&keep,sizeof keep)==0;
    }
    mk_fdtd_free(&s);
    CHECK(ok,"a shield crossing an absorbing layer and an overfilled braid are refused transactionally");
}

static void closed_shell(void)
{
    mk_fdtd_auto_material air={.eps_r=1,.mu_r=1};
    mk_fdtd_auto_scene scene={.bounded=1,.materials=&air,.nmaterials=1,.hi={0.10,0.10,0.12},
                              .fmin=1.0e9,.fmax=3.0e9,.phase_error=0.04};
    mk_fdtd_auto_shape box={.kind=MK_FDTD_AUTO_BOX,.material=0,.lo={0.021,0.018,0.011},.hi={0.081,0.076,0.057}};
    mk_fdtd_auto p={0};
    mk_fdtd auto_s={0}, explicit_s={0};
    mk_fdtd_shield_law law[3]={{1.1,0.2e-9,0},{1.2,0.3e-9,0},{1.3,0.4e-9,0}};
    unsigned char *in=NULL;
    int count=0,bad=0,ok=0;
    if (mk_fdtd_auto_build(&p,&scene,1.0) ||
        !mk_fdtd_auto_init(&auto_s,&p) || !mk_fdtd_auto_init(&explicit_s,&p)) goto done;
    in=malloc(p.cells);
    if (!in) goto done;
    for (int i=0;i<auto_s.n[0];++i) for (int j=0;j<auto_s.n[1];++j) for (int k=0;k<auto_s.n[2];++k) {
        int q[]={i,j,k}, inside=1;
        for (int a=0;a<3;++a) {
            double x=(p.axis[a][q[a]]+p.axis[a][q[a]+1])*0.5;
            inside &= x>=box.lo[a] && x<=box.hi[a];
        }
        in[((size_t)i*(size_t)auto_s.n[1]+(size_t)j)*(size_t)auto_s.n[2]+(size_t)k]=(unsigned char)inside;
    }
    if (!mk_fdtd_auto_shield(&auto_s,&p,&box,law,4) ||
        !mk_fdtd_set_shield(&explicit_s,&p.cfg,in,law,4)) goto done;
    mk_fdtd_auto short_plan=p;
    --short_plan.cells;
    if (mk_fdtd_auto_shield(&auto_s,&short_plan,&box,law,4)) goto done;
    int q[3];
    for (q[0]=0;q[0]<=auto_s.n[0];++q[0]) for (q[1]=0;q[1]<=auto_s.n[1];++q[1])
        for (q[2]=0;q[2]<=auto_s.n[2];++q[2]) for (int c=0;c<6;++c) {
            double v;
            int a=mk_fdtd_shield_field(&auto_s,c,q,1,&v), b=mk_fdtd_shield_field(&explicit_s,c,q,1,&v);
            count+=b; bad+=a!=b;
            if (c<3 && mk_fdtd_valid_(&auto_s,c,q)) {
                size_t u=mk_fdtd_index(&auto_s,q[0],q[1],q[2]);
                bad+=!auto_s.sheet_.edge || auto_s.sheet_.edge(auto_s.sheet_.ctx,c,u)!=b;
            }
        }
    int x=auto_s.n[0]/2,y=auto_s.n[1]/2,z=auto_s.n[2]/4;
    if (!mk_fdtd_source(&auto_s,4,x,y,z,1.0,1) || !mk_fdtd_source(&explicit_s,4,x,y,z,1.0,1)) goto done;
    for (int t=0;t<25;++t)
        if (!mk_fdtd_step(&auto_s,NULL,0.0) || !mk_fdtd_step(&explicit_s,NULL,0.0)) goto done;
    ok=!memcmp(auto_s.field[0],explicit_s.field[0],6*p.sites*sizeof(double));
done:
    free(in); mk_fdtd_free(&auto_s); mk_fdtd_free(&explicit_s); mk_fdtd_auto_free(&p);
    CHECK(ok && count>18 && !bad,"closed envelope on automatic axes, %d split field samples, %d location differences",count,bad);
}

int main(void)
{
    source_values();
    field_impedance();
    face_flux();
    through_wave();
    refusals();
    closed_shell();
    return wrong;
}
