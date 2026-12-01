#include "../include/mk_mom.h"
#include "mom_physics.h"
#include <stdio.h>

static int failures;
static void check_bound(const char *name, double error, double bound)
{
    int ok = isfinite(error) && error <= bound;
    printf("%s %s = %.12g, bound %.12g\n",ok ? "PASS" : "FAIL",name,error,bound);
    failures += !ok;
}

static void static_integrals(void)
{
    int tri[3] = {0,1,2};
    mk_v3 v[3] = {{0,0,0},{1,0,0},{0,1,0}};
    mk_mom_mesh m = {0};
    if (mk_mom_build(&m,3,v,1,tri)) { check_bound("static triangle build",1,0); return; }
    mk_mom_source_ exact = mk_mom_static_(m.face,v[0],1,0);
    double u = sqrt(2.0)*asinh(1.0);
    check_bound("vertex potential relative error",cabs(exact.p/u-1.0),2e-14);
    check_bound("vertex linear moment relative error",
                fmax(cabs(exact.v.x/u+1.0/12.0),cabs(exact.v.y/u+1.0/12.0)),2e-14);
    double gap = 0x1p-26;
    mk_mom_source_ outside = mk_mom_static_(m.face,(mk_v3){-gap,0,0},0,1);
    double diag = asinh((1.0-gap)/(1.0+gap))+asinh(1.0);
    double gy = log1p(1.0/gap)-diag/sqrt(2.0);
    check_bound("finite gradient just beyond an edge endpoint",cabs(outside.grad.y-gy),1e-12);
    double xy[10][2], w[10];
    mk_tri_rule(2,xy,w); mk_tri_rule(5,xy+3,w+3);
    for (int i=0;i<10;++i) w[i] *= 2.0;
    double k = 0.01;
    mk_mom_source_ val = mk_mom_sample_(m.face,m.face->c,k,1,1,0,3,7,w);
    check_bound("regular imaginary potential at a coincident quadrature point",
                fabs(cimag(val.p)+k),k*k*k/6.0);
    v[0]=(mk_v3){1,0,0}; v[1]=(mk_v3){0,1,0}; v[2]=(mk_v3){0,0,1};
    if (mk_mom_build(&m,3,v,1,tri)) { check_bound("octant triangle build",1,0); mk_mom_free(&m); return; }
    exact = mk_mom_static_(m.face,(mk_v3){0,0,0},0,1);
    check_bound("octant solid-angle normal derivative",
                cabs(mk_mom_dot_(m.face->n,exact.grad)-0.5*acos(-1.0)),3e-15);
    mk_mom_free(&m);
}

/* Integrate the overlap of a triangle with its translate over the six sectors
   of its difference hexagon. In each sector the overlap is A(1-rho)^2.
   The rectangle overlap is (a-|dx|)(b-|dy|). */
static double square_charge_energy(double a, double b)
{
    double l=hypot(a,b), area=0.5*a*b, length[3]={a,b,l}, tri=0.0;
    for (int i=0;i<3;++i) {
        double u=length[(i+1)%3]+length[(i+2)%3], t=length[i];
        tri+=log((u+t)/(u-t))/t;
    }
    tri*=4.0*area*area/3.0;
    double uv=a*asinh(b/a)+b*asinh(a/b);
    double x=0.5*(b*l+a*a*asinh(b/a)-b*b);
    double y=0.5*(a*l+b*b*asinh(a/b)-a*a);
    double xy=(l*l*l-a*a*a-b*b*b)/3.0;
    double rect=4.0*(a*b*uv-b*x-a*y+xy);
    return (l*l/(area*area))*(4.0*tri-rect)/(4.0*acos(-1.0));
}

static void square_tests(void)
{
    const double z0=0.31, k=0.8, eta=3.0, l=sqrt(5.0);
    mk_v3 v[4]={{0,0,z0},{2,0,z0},{2,1,z0},{0,1,z0}};
    int tris[6]={0,1,2,0,2,3}, inverted[6]={0,1,2,0,3,2}, bad[6]={0,1,2,0,2,4};
    mk_mom_mesh m={0};
    if (mk_mom_build(&m,4,v,2,tris) || m.ne != 1) { check_bound("one square RWG edge",1,0); mk_mom_free(&m); return; }
    int e=mk_mom_edge_index(&m,2,0);
    check_bound("shared and boundary edge lookup",
                e != 0 || mk_mom_edge_index(&m,0,1) != -1 || m.closed,0);
    check_bound("invalid vertex and inconsistent winding preserve prior mesh",
                mk_mom_build(&m,4,v,2,bad) == 0 || mk_mom_build(&m,4,v,2,inverted) == 0 ||
                m.ne != 1 || !m.face,0);
    double complex z[1], load[1], amp[1]={1.0}, j[3]={0}, far[3]={0}, zh[1];
    mk_v3 mid={1.0,0.5,z0}, dz={0,0,1}, ex={1,0,0}, ob=mk_v3_norm((mk_v3){1.0,0,1.0});
    double ferr=0.0;
    for (int t=0;t<2;++t) {
        int rc=mk_mom_current(&m,t,mid,amp,j);
        ferr=fmax(ferr,rc ? 1.0 : cabs((j[0]-2.0*j[1])/l-1.0));
    }
    check_bound("unit edge-normal current on both faces",ferr,2e-15);
    double complex phase=cexp(mk_mom_z_(0.0,-k*z0));
    int rc=mk_mom_plane(&m,k,1.0,dz,ex,load);
    check_bound("constant tangential wave times translation phase",rc ? 1.0 : cabs(load[0]-(2.0*l/3.0)*phase),6e-15);
    rc=mk_mom_far(&m,k,eta,amp,dz,far);
    double complex scale=mk_mom_z_(0.0,-eta*k/(4.0*acos(-1.0)))*conj(phase)*l/3.0;
    check_bound("Cartesian far field normalized to one edge ampere per metre",
                rc ? 1.0 : fmax(cabs(far[0]-2.0*scale),cabs(far[1]+scale)),2e-15);
    rc=mk_mom_far(&m,k,eta,amp,ob,far);
    check_bound("far field transverse to oblique observation direction",rc ? 1.0 : cabs(ob.x*far[0]+ob.z*far[2]),2e-15);
    double complex synthetic[3]={3.0,4.0,0};
    check_bound("cross section per incident intensity",fabs(mk_mom_rcs(synthetic,5.0)-4.0*acos(-1.0)),2e-14);
    check_bound("open-surface magnetic trace rejected",mk_mom_matrix(&m,k,eta,0.5,z) == 0,0);
    if (mk_mom_matrix(&m,k,eta,1.0,z) || mk_mom_matrix_q(&m,k,eta,1.0,5,12,zh)) {
        check_bound("square Galerkin integral finite",1,0); mk_mom_free(&m); return;
    }
    check_bound("near-panel order against a refined rule",cabs(z[0]-zh[0])/cabs(zh[0]),0.003);
    double complex low[1];
    const double small_k=1e-5, charge=square_charge_energy(2.0,1.0);
    rc=mk_mom_matrix(&m,small_k,eta,1.0,low);
    check_bound("assembled Coulomb energy of opposite triangular charges",
                rc ? 1.0 : fabs(-small_k*cimag(low[0])/(eta*charge)-1.0),0.003);
    double complex voltage=mk_mom_z_(1.0,0.5);
    rc=mk_mom_gap(&m,0,voltage,load);
    check_bound("delta-gap virtual work",rc ? 1.0 : cabs(load[0]-l*voltage),3e-15);
    double complex saved=z[0];
    int piv[1];
    rc=mk_mom_solve(&m,z,load,piv);
    check_bound("complex LU solution residual",rc ? 1.0 : cabs(saved*load[0]-l*voltage),5e-15);
    check_bound("terminal voltage over integrated edge current",cabs(mk_mom_impedance(&m,0,voltage,load)-saved/(l*l)),5e-15);
    double nodes[12], weights[12], power=0.0;
    mk_gauss_legendre(12,nodes,weights);
    for (int a=0;a<12;++a) for (int b=0;b<24;++b) {
        double az=(2.0*acos(-1.0)/24.0)*b, st=sqrt(1.0-nodes[a]*nodes[a]);
        mk_v3 dir={st*cos(az),st*sin(az),nodes[a]};
        if (mk_mom_far(&m,k,eta,amp,dir,far)) { power=(double)NAN; break; }
        for (int jx=0;jx<3;++jx) {
            double aabs=cabs(far[jx]);
            power += weights[a]*(2.0*acos(-1.0)/24.0)*aabs*aabs/eta;
        }
    }
    check_bound("real input power against independently integrated radiation",
                fabs(creal(saved)-power)/power,0.0005);
    mk_mom_free(&m);
}

/* Direct Galerkin product for two separated flat RWGs. This uses physical J,
   divergence and Maxwell's kernel at actual source and observation points. */
static void mutual_reference(const mk_mom_mesh *m, int e1, int e2, double k, double eta,
                             double complex *electric, double complex *magnetic)
{
    enum { nq=8 };
    double xg[nq],wg[nq],inv4pi=1.0/(4.0*acos(-1.0));
    mk_gauss_legendre(nq,xg,wg);
    for (int q=0;q<nq;++q) { xg[q]=0.5*(1.0+xg[q]); wg[q]*=0.5; }
    *electric=0.0; *magnetic=0.0;
    for (int t=0;t<m->nt;++t) for (int i=0;i<3;++i) {
        const mk_mom_face *a=&m->face[t];
        if (a->edge[i] != e1) continue;
        for (int s=0;s<m->nt;++s) for (int j=0;j<3;++j) {
            const mk_mom_face *b=&m->face[s];
            if (b->edge[j] != e2) continue;
            for (int ia=0;ia<nq*nq;++ia) for (int ib=0;ib<nq*nq;++ib) {
                double ax=xg[ia/nq], ay=(1.0-ax)*xg[ia%nq];
                double bx=xg[ib/nq], by=(1.0-bx)*xg[ib%nq];
                mk_v3 x=mk_v3_mad(mk_v3_mad(a->v[0],mk_v3_sub(a->v[1],a->v[0]),ax),
                                   mk_v3_sub(a->v[2],a->v[0]),ay);
                mk_v3 y=mk_v3_mad(mk_v3_mad(b->v[0],mk_v3_sub(b->v[1],b->v[0]),bx),
                                   mk_v3_sub(b->v[2],b->v[0]),by);
                mk_v3 d=mk_v3_sub(x,y);
                mk_v3 f=mk_v3_sub(x,a->v[i]), g=mk_v3_sub(y,b->v[j]);
                double r=mk_v3_len(d);
                double complex green=cexp(mk_mom_z_(0.0,-k*r))*(inv4pi/r);
                double wt=4.0*(1.0-ax)*(1.0-bx)*wg[ia/nq]*wg[ia%nq]*wg[ib/nq]*wg[ib%nq]
                          *a->weight[i]*b->weight[j];
                *electric += wt*mk_mom_z_(0.0,eta)*(k*mk_v3_dot(f,g)-4.0/k)*green;
                double triple=mk_v3_dot(f,mk_v3_cross(a->n,mk_v3_cross(d,g)));
                *magnetic += eta*wt*triple*green*mk_mom_z_(1.0,k*r)/(r*r);
            }
        }
    }
}

static void closed_tests(void)
{
    mk_v3 v[10]={{0,0,0},{2,0,0},{2,1,0},{0,1,0},{1,0.5,1}};
    int one[18]={0,2,1,0,3,2,0,1,4,1,2,4,2,3,4,3,0,4}, tris[36];
    for (int i=0;i<5;++i) v[5+i]=mk_v3_add(v[i],(mk_v3){0.3,0.2,8});
    for (int i=0;i<18;++i) { tris[i]=one[i]; tris[18+i]=5+one[i]; }
    mk_mom_mesh m={0};
    if (mk_mom_build(&m,10,v,12,tris) || !m.closed || m.ne != 18) {
        check_bound("closed two-component surface",1,0); mk_mom_free(&m); return;
    }
    enum { n=18 };
    double complex ze[n*n],zm[n*n],zc[n*n],er,mr;
    double k=1.5, eta=2.0;
    int a=mk_mom_edge_index(&m,0,2), b=mk_mom_edge_index(&m,5,7);
    if (a < 0 || b < 0 || mk_mom_matrix(&m,k,eta,1,ze) || mk_mom_matrix(&m,k,eta,0,zm) ||
        mk_mom_matrix(&m,k,eta,0.4,zc)) {
        check_bound("closed EFIE, MFIE and CFIE assemble",1,0); mk_mom_free(&m); return;
    }
    double sym=0.0,norm=0.0,combo=0.0;
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
        norm=fmax(norm,cabs(ze[i*n+j]));
        sym=fmax(sym,cabs(ze[i*n+j]-ze[j*n+i]));
        combo=fmax(combo,cabs(zc[i*n+j]-0.4*ze[i*n+j]-0.6*zm[i*n+j]));
    }
    check_bound("EFIE transpose reciprocity relative error",sym/norm,1e-10);
    check_bound("CFIE linear combination relative error",combo/norm,8e-15);
    check_bound("flat support exterior half-jump mass",
                cabs(zm[a*n+a]-25.0*eta/24.0),3e-14);
    mutual_reference(&m,a,b,k,eta,&er,&mr);
    check_bound("separated EFIE mutual impedance relative to direct product",
                cabs(ze[a*n+b]-er)/cabs(er),0.003);
    check_bound("separated MFIE mutual impedance relative to direct product",
                cabs(zm[a*n+b]-mr)/cabs(mr),0.003);
    if (mk_mom_matrix_q(&m,k,eta,1.0,2,5,zc)) check_bound("lower-order panel rule",1,0);
    else {
        double low=cabs(zc[a*n+b]-er), high=cabs(ze[a*n+b]-er);
        check_bound("seven-point over three-point separated-panel error ratio",high/low,0.1);
    }
    mk_mom_free(&m);
}

int main(int argc, char **argv)
{
    if (argc > 1) return mom_physics_main(argc,argv);
    static_integrals();
    square_tests();
    closed_tests();
    return failures + mom_physics_main(argc,argv);
}
