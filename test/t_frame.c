/* Closed-form checks for beams, trusses, end joints and frame stability. All fixture dimensions,
   loads and material properties are MADE UP. Each equilibrium or mode is repeated after a rigid
   rotation and translation, including the support directions and member section axes. */
#include "../include/mk_frame.h"
#include "../include/mk_linalg.h"
#include "t.h"
#include <float.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct {
    int nn, nm, nl;
    mk_frame_node n[20];
    mk_frame_member e[24];
    mk_frame_load f[24];
} specimen;

static const mk_frame_material material = {.E=200000, .G=80000, .rho=10, .yield=250};
static const mk_frame_section section = {.A=.020, .Iy=.00024, .Iz=.00007, .J=.00011, .Ay=.011, .Az=.013};

static mk_frame_model model(const specimen *s)
{
    return (mk_frame_model){s->nn,s->nm,s->nl,s->n,s->e,s->f};
}

static void member(specimen *s, int i, int a, int b, mk_frame_kind kind)
{
    s->e[i]=(mk_frame_member){.a=a,.b=b,.kind=kind,.mat=material,.sec=section,.ref={0,1,0}};
}

static void straight(specimen *s, int ne, double length, mk_frame_kind kind)
{
    *s=(specimen){.nn=ne+1,.nm=ne};
    for (int i=0;i<=ne;i++) s->n[i].xyz[0]=length*i/ne;
    for (int i=0;i<ne;i++) member(s,i,i,i+1,kind);
    s->n[0].fixed=63;
}

static int near(double got, double want, double relative, double absolute)
{
    return isfinite(got) && fabs(got-want)<=absolute+relative*fabs(want);
}

static int exact(double got, double want)
{
    return near(got,want,3e-9,3e-10);
}

/* Unit quaternion (4,1,2,-2)/5. */
static void rotate3(const double p[3], double q[3])
{
    q[0]=(9*p[0]+20*p[1]+12*p[2])/25;
    q[1]=(-12*p[0]+15*p[1]-16*p[2])/25;
    q[2]=(-20*p[0]+15*p[2])/25;
}

static void moved(const specimen *s, specimen *t)
{
    *t=*s;
    for (int i=0;i<s->nn;i++) {
        rotate3(s->n[i].xyz,t->n[i].xyz);
        t->n[i].xyz[0]+=2.5; t->n[i].xyz[1]-=1.25; t->n[i].xyz[2]+=.75;
        int defined=0;
        for (int j=0;j<9;j++) defined|=s->n[i].axes[j]!=0;
        for (int j=0;j<3;j++) {
            double axis[3]={0,0,0}; axis[j]=1;
            rotate3(defined ? s->n[i].axes+3*j : axis,t->n[i].axes+3*j);
        }
    }
    for (int i=0;i<s->nm;i++) {
        rotate3(s->e[i].ref,t->e[i].ref);
        for (int end=0;end<2;end++) rotate3(s->e[i].offset[end],t->e[i].offset[end]);
    }
}

/* Both results are in their own nodal or member axes, which rotated with the problem. An
   undeformed truss only defines its axial direction, so its transverse local coordinates can
   be different in the two copies. The 3-D displacements and support forces are still compared. */
static int proportional(const double *a, const double *b, int n, double scale, double tol)
{
    double maxabs=0, error=0;
    for (int i=0;i<n;i++) {
        if (!isfinite(a[i]) || !isfinite(b[i])) return 0;
        maxabs=fmax(maxabs,fabs(a[i])); error=fmax(error,fabs(a[i]-scale*b[i]));
    }
    return error<=tol*(maxabs+1);
}

static int member_pair(const specimen *s, const double *a, const double *b, double scale)
{
    for (int e=0;e<s->nm;e++,a+=12,b+=12) {
        if (s->e[e].kind==MK_FRAME_TRUSS) {
            if (!proportional(a,b,1,scale,1e-7) || !proportional(a+6,b+6,1,scale,1e-7)) return 0;
        } else if (!proportional(a,b,12,scale,1e-7)) return 0;
    }
    return 1;
}

static int solve_pair(const specimen *s, mk_frame_result *a, int pdelta)
{
    specimen t; moved(s,&t);
    mk_frame_model ma=model(s), mb=model(&t);
    mk_frame_result b={0};
    int ra=pdelta ? mk_frame_pdelta(&ma,1e-10,32,a) : mk_frame_static(&ma,a);
    int rb=pdelta ? mk_frame_pdelta(&mb,1e-10,32,&b) : mk_frame_static(&mb,&b);
    int good=!ra && !rb && a->nn==s->nn && b.nn==s->nn && a->nm==s->nm && b.nm==s->nm
             && proportional(a->u,b.u,6*s->nn,1,1e-7) && proportional(a->reaction,b.reaction,6*s->nn,1,1e-7)
             && member_pair(s,a->end,b.end,1) && member_pair(s,a->local,b.local,1);
    mk_frame_result_free(&b);
    return good;
}

static int mode_pair(const specimen *s, int k, int buckling, mk_frame_modes *a)
{
    specimen t; moved(s,&t);
    mk_frame_model ma=model(s), mb=model(&t);
    mk_frame_modes b={0};
    int ra=buckling ? mk_frame_buckling(&ma,k,a) : mk_frame_frequency(&ma,k,a);
    int rb=buckling ? mk_frame_buckling(&mb,k,&b) : mk_frame_frequency(&mb,k,&b);
    int good=!ra && !rb && a->count==k && b.count==k && a->nn==s->nn && a->nm==s->nm
             && b.nn==s->nn && b.nm==s->nm && proportional(a->value,b.value,k,1,2e-7);
    for (int j=0;j<k && good;j++) {
        int nd=6*s->nn, ed=12*s->nm;
        const double *v=a->shape+j*nd, *w=b.shape+j*nd, *l=a->local+j*ed, *p=b.local+j*ed;
        double anchor=0, other=0;
        for (int i=0;i<nd;i++) if (fabs(v[i])>fabs(anchor)) { anchor=v[i]; other=w[i]; }
        for (int i=0;i<ed;i++) if (s->e[i/12].kind!=MK_FRAME_TRUSS && fabs(l[i])>fabs(anchor)) { anchor=l[i]; other=p[i]; }
        good=anchor!=0 && other!=0 && proportional(v,w,nd,anchor/other,2e-7) && member_pair(s,l,p,anchor/other);
    }
    mk_frame_modes_free(&b);
    return good;
}

static void sections(void)
{
    mk_frame_section p={0};
    double ro=.075,ri=.065,nu=.27,a=T_PI*(ro*ro-ri*ri),i=a*(ro*ro+ri*ri)/4;
    double m=ri/ro, m2=m*m, b=(1+m2)*(1+m2);
    double k=6*(1+nu)*b/((7+6*nu)*b+(20+12*nu)*m2);
    CHECK(!mk_frame_round(2*ro,ro-ri,nu,&p) && exact(p.A,a) && exact(p.Iy,i) && exact(p.Iz,i)
          && exact(p.J,2*i) && exact(p.Ay,k*a) && exact(p.Az,k*a), "round tube: annular moments, polar torsion and Cowper shear area");
    double w=.203,h=.103,t=.003,wi=w-2*t,hi=h-2*t,wm=w-t,hm=h-t;
    CHECK(!mk_frame_box(w,h,t,&p) && exact(p.A,w*h-wi*hi) && exact(p.Iy,(w*h*h*h-wi*hi*hi*hi)/12)
          && exact(p.Iz,(h*w*w*w-hi*wi*wi*wi)/12) && exact(p.J,2*t*wm*wm*hm*hm/(wm+hm))
          && exact(p.Ay,500.0/273*t*wm) && exact(p.Az,245.0/183*t*hm),
          "rectangular tube: exact hollow moments, closed-cell twist and two thin-wall shear areas");
}

static void cantilever(void)
{
    const double L=2.5, F[3]={4.0,7.0,-5.0}, T[3]={1.5,-.8,.6};
    for (int kind=0;kind<2;kind++) {
        specimen s; straight(&s,1,L,kind==0 ? MK_FRAME_EB : MK_FRAME_TIMO);
        for (int i=0;i<3;i++) { s.n[1].load[i]=F[i]; s.n[1].load[3+i]=T[i]; }
        double E=material.E,G=material.G,ky=E*section.Iz,kz=E*section.Iy;
        double want[6]={F[0]*L/(E*section.A), F[1]*L*L*L/(3*ky)+T[2]*L*L/(2*ky),
             F[2]*L*L*L/(3*kz)-T[1]*L*L/(2*kz),T[0]*L/(G*section.J),
             -F[2]*L*L/(2*kz)+T[1]*L/kz,F[1]*L*L/(2*ky)+T[2]*L/ky};
        if (kind) { want[1]+=F[1]*L/(G*section.Ay); want[2]+=F[2]*L/(G*section.Az); }
        mk_frame_result r={0}; int ok=solve_pair(&s,&r,0);
        if (ok) {
            for (int i=0;i<6;i++) ok &= exact(r.u[6+i],want[i]);
            for (int i=0;i<3;i++) ok &= exact(r.reaction[i],-F[i]) && exact(r.end[6+i],F[i]);
            ok &= exact(r.reaction[3],-T[0]) && exact(r.reaction[4],-T[1]+L*F[2])
                  && exact(r.reaction[5],-T[2]-L*F[1]);
        }
        CHECK(ok,"%s cantilever: both bending planes, tip rotation, torque, extension and clamp reactions after rotation",
              kind ? "Timoshenko" : "Euler-Bernoulli");
        mk_frame_result_free(&r);
    }
}

/* Rotate the section about its own longitudinal axis. A transverse force then bends about
   both principal axes and the displacement acquires a component perpendicular to that force. */
static void rolled_section(void)
{
    const double L=2.5,F=3;
    specimen s; straight(&s,1,L,MK_FRAME_TIMO);
    s.e[0].ref[0]=12; s.e[0].ref[1]=3; s.e[0].ref[2]=4; s.n[1].load[1]=F;
    double cy=L*L*L/(3*material.E*section.Iz)+L/(material.G*section.Ay);
    double cz=L*L*L/(3*material.E*section.Iy)+L/(material.G*section.Az);
    mk_frame_result r={0}; int ok=solve_pair(&s,&r,0);
    CHECK(ok && exact(r.u[7],F*(9*cy+16*cz)/25) && exact(r.u[8],F*12*(cy-cz)/25)
          && exact(r.end[7],3*F/5) && exact(r.end[8],-4*F/5),
          "rolled anisotropic section: transverse loading bends about both principal axes after rotation");
    mk_frame_result_free(&r);
}

/* Flexibility scales flexural compliance along a bend. The steel section still supplies the
   intact shear areas, torsional stiffness and stress from the transmitted bending moment. */
static int flexed_tip(const specimen *s, double L, double F, double T, double factor)
{
    mk_frame_model m=model(s); mk_frame_result r={0}; mk_frame_cut cut={0};
    mk_frame_fiber fiber={.y=.013,.z=-.004};
    double cy=factor*L*L*L/(3*material.E*section.Iz)+L/(material.G*section.Ay);
    double cz=factor*L*L*L/(3*material.E*section.Iy)+L/(material.G*section.Az);
    double mz=3*F*L/5, my=4*F*L/5;
    int ok=!mk_frame_static(&m,&r) && !mk_frame_station(&m,&r,0,0,&fiber,&cut)
           && exact(r.u[7],F*(9*cy+16*cz)/25) && exact(r.u[8],12*F*(cy-cz)/25)
           && exact(r.u[9],T*L/(material.G*section.J)) && exact(r.end[9],T)
           && exact(cut.moment[1],my) && exact(cut.moment[2],mz)
           && exact(cut.normal,my*fiber.z/section.Iy-mz*fiber.y/section.Iz);
    mk_frame_result_free(&r); return ok;
}

static void bending_flexibility(void)
{
    const double L=2.5, F=3, T=.4, factor=1.7;
    specimen s,t; straight(&s,1,L,MK_FRAME_TIMO);
    s.e[0].ref[0]=12; s.e[0].ref[1]=3; s.e[0].ref[2]=4;
    s.e[0].bend_flexibility=factor; s.n[1].load[1]=F; s.n[1].load[3]=T;
    moved(&s,&t);
    CHECK(flexed_tip(&s,L,F,T,factor) && flexed_tip(&t,L,F,T,factor),
          "bend flexibility scales bending compliance while shear, twist and stress use the physical section after rotation");
}

static void fixed_beam(void)
{
    const double L=2.5,fy=9,fz=-7,tq=.8;
    for (int shear=0;shear<2;shear++) {
        specimen s; straight(&s,2,L,shear ? MK_FRAME_TIMO : MK_FRAME_EB);
        s.n[2].fixed=63; s.n[1].load[1]=fy; s.n[1].load[2]=fz; s.n[1].load[3]=tq;
        mk_frame_result r={0}; int ok=solve_pair(&s,&r,0);
        double dy=fy*L*L*L/(192*material.E*section.Iz), dz=fz*L*L*L/(192*material.E*section.Iy);
        if (shear) { dy+=fy*L/(4*material.G*section.Ay); dz+=fz*L/(4*material.G*section.Az); }
        if (ok) ok=exact(r.u[7],dy) && exact(r.u[8],dz) && exact(r.u[9],tq*L/(4*material.G*section.J))
                 && exact(r.reaction[1],-fy/2) && exact(r.reaction[14],-fz/2)
                 && exact(r.reaction[5],-fy*L/8) && exact(r.reaction[17],fy*L/8);
        CHECK(ok,"%s fixed-fixed beam: center deflections, center twist and clamp moments after rotation",
              shear ? "Timoshenko" : "Euler-Bernoulli");
        mk_frame_result_free(&r);
    }
}

static void member_loads(void)
{
    const double L=2.5,xi=.35,P=7,q=3,N=5,T=.7,eps=.0003, a=xi*L;
    specimen s; straight(&s,1,L,MK_FRAME_TIMO);
    s.n[1].load[0]=N; s.n[1].load[3]=T;
    s.nl=3;
    s.f[0]=(mk_frame_load){.kind=MK_FRAME_POINT,.x=xi,.p={0,P,0}};
    s.f[1]=(mk_frame_load){.kind=MK_FRAME_LINE,.q={0,q,0}};
    s.f[2]=(mk_frame_load){.kind=MK_FRAME_THERMAL,.strain=eps};
    double EI=material.E*section.Iz, GA=material.G*section.Ay;
    double dy=P*a*a*(3*L-a)/(6*EI)+P*a/GA + 11*q*L*L*L*L/(120*EI)+q*L*L/(3*GA);
    double slope=(P*a*a/2+q*L*L*L/8)/EI;
    mk_frame_result r={0}; int ok=solve_pair(&s,&r,0);
    CHECK(ok && exact(r.u[6],L*(eps+N/(material.E*section.A))) && exact(r.u[7],dy) && exact(r.u[11],slope)
          && exact(r.reaction[1],-P-q*L/2) && exact(r.reaction[5],-P*a-q*L*L/3),
          "off-center force, triangular distributed load and free thermal extension by unit-load work after rotation");
    mk_frame_fiber fiber={.y=.012,.z=-.01,.ty={.25,0,.5},.tz={0,.125,-.75}};
    double V=q*L*(1-xi*xi)/2, M=q*L*L*(1.0/3-xi/2+xi*xi*xi/6);
    double sigma=N/section.A-M*fiber.y/section.Iz,ty=.25*V+.5*T,tz=-.75*T;
    int cut_ok=0;
    if (ok) {
        mk_frame_model m=model(&s); mk_frame_cut cut={0}, before={0}, far={0};
        cut_ok=!mk_frame_station(&m,&r,0,xi,&fiber,&cut)
               && !mk_frame_station(&m,&r,0,xi-1e-8,NULL,&before) && !mk_frame_station(&m,&r,0,1,NULL,&far)
               && exact(cut.force[0],N) && exact(cut.force[1],V) && exact(cut.moment[0],T) && exact(cut.moment[2],M)
               && near(before.force[1]-cut.force[1],P,1e-8,1e-8) && exact(far.force[1],0) && exact(far.moment[2],0)
               && exact(cut.normal,sigma) && exact(cut.tau_y,ty) && exact(cut.tau_z,tz)
               && exact(cut.mises,sqrt(sigma*sigma+3*(ty*ty+tz*tz)));
    }
    CHECK(cut_ok,"right-hand section cut: point-force jump, distributed moment, signed fiber stress and von Mises stress");
    mk_frame_result_free(&r);
}

static void end_joints(void)
{
    const double L=2.5,P=4,EI=material.E*section.Iz,k=18;
    specimen s; straight(&s,1,L,MK_FRAME_EB);
    s.n[1].fixed=63; s.e[0].release[0]=s.e[0].release[1]=4;
    s.nl=1; s.f[0]=(mk_frame_load){.kind=MK_FRAME_POINT,.x=.5,.p={0,P,0}};
    mk_frame_result r={0}; int ok=solve_pair(&s,&r,0);
    CHECK(ok && exact(r.end[5],0) && exact(r.end[11],0) && exact(r.reaction[1],-P/2) && exact(r.reaction[7],-P/2)
          && exact(r.local[5],P*L*L/(16*EI)) && exact(r.local[11],-P*L*L/(16*EI)),
          "pinned member ends: zero end moments, simple-support reactions and released rotations after rotation");
    mk_frame_result_free(&r);
    mk_frame_modes v={0}; ok=mode_pair(&s,1,0,&v);
    double hz=sqrt(120*EI/(material.rho*section.A*pow(L,4)))/(2*T_PI);
    CHECK(ok && exact(v.value[0],hz) && fabs(v.local[5])>0 && exact(v.local[11]/v.local[5],-1)
          && exact(v.shape[5],0) && exact(v.shape[11],0),
          "released rotations retain consistent mass and a local mode with both nodal rotations fixed after rotation");
    mk_frame_modes_free(&v);
    s.nl=0; s.n[1].fixed=0; s.n[1].load[1]=P; s.e[0].release[1]=0; s.e[0].joint[0][2]=k;
    ok=solve_pair(&s,&r,0);
    CHECK(ok && exact(r.u[7],P*L*L*L/(3*EI)+P*L*L/k) && exact(r.u[11],P*L*L/(2*EI)+P*L/k)
          && exact(r.local[5],P*L/k) && exact(r.u[5],0) && exact(r.reaction[5],-P*L),
          "finite end spring: joint and member rotations differ by the transmitted moment divided by stiffness after rotation");
    mk_frame_result_free(&r);
}

static void support_spring(void)
{
    const double L=2.5,shift=.035,load=4,spring=37,ka=material.E*section.A/L;
    specimen s; straight(&s,1,L,MK_FRAME_TRUSS);
    s.n[0].prescribed[0]=shift; s.n[1].fixed=62; s.n[1].load[0]=load; s.n[1].spring[0]=spring;
    mk_frame_result r={0}; int ok=solve_pair(&s,&r,0); double tip=(load+ka*shift)/(ka+spring);
    CHECK(ok && exact(r.u[0],shift) && exact(r.u[6],tip) && exact(r.reaction[0],ka*(shift-tip))
          && exact(r.reaction[6],0) && exact(r.end[6],ka*(tip-shift)),
          "prescribed support displacement, ground spring and axial bar force after rotation");
    mk_frame_result_free(&r);
}

/* The two equal-height columns sway together. Roller guides at the top points keep the
   girder level. Its two equal end rotations theta each require a moment 6 EI_g theta / B. */
static void portal(void)
{
    const double H=2.5,B=3.0,F=3.0;
    specimen s={.nn=4,.nm=3};
    s.n[1].xyz[0]=B; s.n[2].xyz[1]=H; s.n[3].xyz[0]=B; s.n[3].xyz[1]=H;
    s.n[0].fixed=s.n[1].fixed=63; s.n[2].fixed=s.n[3].fixed=2;
    s.n[2].load[0]=s.n[3].load[0]=F;
    member(&s,0,0,2,MK_FRAME_EB); member(&s,1,1,3,MK_FRAME_EB); member(&s,2,2,3,MK_FRAME_EB);
    for (int e=0;e<2;e++) { s.e[e].ref[0]=-1; s.e[e].ref[1]=0; }
    s.e[2].sec.Iz*=1.7;
    double c=material.E*s.e[0].sec.Iz, g=material.E*s.e[2].sec.Iz;
    double b=6*c/(H*H), r=4*c/H+6*g/B;
    double dx=F/(12*c/(H*H*H)-b*b/r),theta=-b*dx/r;
    mk_frame_result f={0}; int ok=solve_pair(&s,&f,0);
    CHECK(ok && exact(f.u[12],dx) && exact(f.u[18],dx) && exact(f.u[17],theta) && exact(f.u[23],theta)
          && exact(f.reaction[0],-F) && exact(f.reaction[6],-F) && exact(f.end[29],6*g*theta/B),
          "guided rectangular portal: sway, joint rotations and girder end moment from joint equilibrium after rotation");
    mk_frame_result_free(&f);
}

static void tripod(void)
{
    const double radius=1.3,h=2.1,length=hypot(radius,h),ea=material.E*section.A;
    specimen s={.nn=4,.nm=3};
    s.n[0].xyz[0]=radius; s.n[1].xyz[0]=s.n[2].xyz[0]=-radius/2;
    s.n[1].xyz[1]=sqrt(3)*radius/2; s.n[2].xyz[1]=-s.n[1].xyz[1]; s.n[3].xyz[2]=h;
    s.n[3].load[0]=1.1; s.n[3].load[1]=-2.2; s.n[3].load[2]=3.7;
    for (int i=0;i<3;i++) { s.n[i].fixed=63; member(&s,i,i,3,MK_FRAME_TRUSS); }
    double kxy=1.5*ea*radius*radius/(length*length*length),kz=3*ea*h*h/(length*length*length);
    double u[3]={s.n[3].load[0]/kxy,s.n[3].load[1]/kxy,s.n[3].load[2]/kz};
    mk_frame_result r={0}; int ok=solve_pair(&s,&r,0);
    if (ok) for (int j=0;j<3;j++) {
        ok &= exact(r.u[18+j],u[j]);
        double e[3]={-s.n[j].xyz[0]/length,-s.n[j].xyz[1]/length,h/length};
        double n=ea*(e[0]*u[0]+e[1]*u[1]+e[2]*u[2])/length;
        ok &= exact(r.end[12*j+6],n);
        for (int i=0;i<3;i++) ok &= exact(r.reaction[6*j+i],-n*e[i]);
    }
    CHECK(ok,"three-bar space truss: independent direction-cosine solution for apex displacement, all bars and reactions after rotation");
    mk_frame_result_free(&r);
}

static void bar_frequencies(void)
{
    const double L=2.5,le=L/2;
    for (int twist=0;twist<2;twist++) {
        specimen s; straight(&s,2,L,twist ? MK_FRAME_EB : MK_FRAME_TRUSS);
        int d=twist ? 3 : 0; s.n[1].fixed=s.n[2].fixed=63u^(1u<<d);
        double stiff=(twist ? material.G*section.J : material.E*section.A)/le;
        double mass=material.rho*(twist ? section.Iy+section.Iz : section.A)*le/6;
        mk_frame_modes r={0}; int ok=mode_pair(&s,2,0,&r);
        if (ok) for (int j=0;j<2;j++) {
            /* det [[2-4t,-1-t],[-1-t,1-2t]] = 7t^2-10t+1. */
            double t=(5+(j ? 1 : -1)*3*sqrt(2))/7;
            ok &= exact(r.value[j],sqrt(stiff*t/mass)/(2*T_PI)) && r.shape[j*18+6+d]!=0
                  && exact(r.shape[j*18+12+d]/r.shape[j*18+6+d],(2-4*t)/(1+t));
        }
        CHECK(ok,"%s: both frequencies and mode ratios from the two-element consistent-mass quadratic after rotation",
              twist ? "noncircular torsion bar with polar mass inertia" : "axial bars");
        mk_frame_modes_free(&r);
    }
}

/* Leave only y bending and axial extension. The x movement at the loaded end lets the
   prescribed reference force produce a uniform compression. */
static void column(specimen *s, int ne, double L, double compression, int clamped)
{
    straight(s,ne,L,MK_FRAME_EB);
    for (int i=0;i<=ne;i++) s->n[i].fixed=4u|8u|16u;
    s->n[0].fixed|=1u|2u; s->n[ne].fixed|=2u;
    if (clamped) { s->n[0].fixed|=32u; s->n[ne].fixed|=32u; }
    s->n[ne].load[0]=-compression;
}

static void buckling(void)
{
    const int ne=12; const double L=2.5,P=3,EI=material.E*section.Iz;
    for (int fixed=0;fixed<2;fixed++) {
        specimen s; column(&s,ne,L,P,fixed);
        mk_frame_modes r={0}; int ok=mode_pair(&s,1,1,&r);
        if (ok) {
            double factor=(fixed ? 4 : 1)*T_PI*T_PI*EI/(L*L*P);
            double peak=r.shape[6*(ne/2)+1];
            ok=near(r.value[0],factor,2e-4,0) && peak!=0;
            for (int i=0;i<=ne && ok;i++) {
                double pi_x=T_PI*i/ne, ref=fixed ? (1-cos(2*pi_x))/2 : sin(pi_x);
                ok=near(r.shape[6*i+1]/peak,ref,0,3e-4);
            }
        }
        CHECK(ok,"%s Euler column: critical load and transverse mode at every joint after rotation",
              fixed ? "fixed-fixed" : "pin-pin");
        mk_frame_modes_free(&r);
    }
}

static void bending_frequencies(void)
{
    const int ne=12; const double L=2.5;
    specimen s; column(&s,ne,L,0,0);
    for (int i=0;i<=ne;i++) s.n[i].fixed|=1;
    mk_frame_modes r={0}; int ok=mode_pair(&s,2,0,&r);
    if (ok) for (int j=1;j<=2 && ok;j++) {
        double hz=j*j*T_PI/(2*L*L)*sqrt(material.E*section.Iz/(material.rho*section.A));
        const double *v=r.shape+(j-1)*6*s.nn; double peak=v[6*(ne/(2*j))+1];
        ok=near(r.value[j-1],hz,1e-4,0) && peak!=0;
        for (int i=0;i<=ne && ok;i++) ok=near(v[6*i+1]/peak,sin(j*T_PI*i/ne),0,1e-4);
    }
    CHECK(ok,"simply supported beam: first two natural frequencies and sine mode shapes after rotation");
    mk_frame_modes_free(&r);
}

/* For sin(kx) translation and cos(kx) section rotation the continuum Timoshenko equations
   reduce to a two-by-two generalized frequency equation. Its lower root is the bending branch. */
static void shear_frequencies(void)
{
    const int ne=12; const double L=2.5, wave=T_PI/L;
    specimen s; column(&s,ne,L,0,0);
    for (int i=0;i<=ne;i++) s.n[i].fixed|=1;
    for (int i=0;i<ne;i++) s.e[i].kind=MK_FRAME_TIMO;
    double mass=material.rho*section.A, rotary=material.rho*section.Iz;
    double S=material.G*section.Ay, EI=material.E*section.Iz;
    double b=S*wave*wave*rotary+mass*(S+EI*wave*wave), c=S*EI*pow(wave,4);
    double omega2=2*c/(b+sqrt(b*b-4*mass*rotary*c));
    double ratio=wave-mass*omega2/(S*wave);
    mk_frame_modes r={0}; int ok=mode_pair(&s,1,0,&r);
    if (ok) {
        double peak=r.shape[6*(ne/2)+1];
        ok=near(r.value[0],sqrt(omega2)/(2*T_PI),3e-4,0) && peak!=0;
        for (int i=0;i<=ne && ok;i++) {
            ok=near(r.shape[6*i+1]/peak,sin(T_PI*i/ne),0,3e-4)
               && near(r.shape[6*i+5]/peak,ratio*cos(T_PI*i/ne),0,3e-4);
        }
    }
    CHECK(ok,"Timoshenko beam: bending frequency and section-rotation mode with transverse shear and rotary inertia after rotation");
    mk_frame_modes_free(&r);
}

static void second_order(void)
{
    const int ne=12; const double L=2.5, EI=material.E*section.Iz, pressure=.55;
    double pc=T_PI*T_PI*EI/(L*L);
    specimen s; column(&s,ne,L,pressure*pc,0);
    /* These are nodal samples of the lowest sine load; higher aliases vanish on refinement. */
    for (int i=1;i<ne;i++) s.n[i].load[1]=(L/ne)*sin(T_PI*i/ne);
    mk_frame_result a={0},b={0}; int first=solve_pair(&s,&a,0),second=solve_pair(&s,&b,1);
    double linear=pow(L,4)/(EI*pow(T_PI,4));
    CHECK(first && second && near(a.u[6*(ne/2)+1],linear,4e-5,0)
          && near(b.u[6*(ne/2)+1]/a.u[6*(ne/2)+1],1/(1-pressure),1e-4,0),
          "sinusoidally loaded column: P-delta displacement amplification equals 1/(1-P/Pcr) after rotation");
    mk_frame_result_free(&a); mk_frame_result_free(&b);
    mk_frame_model m=model(&s); mk_frame_result empty={0};
    int rc=mk_frame_pdelta(&m,1e-12,1,&empty);
    CHECK(rc==-1 && !empty.u && !empty.end && !empty.nn,
          "second-order solve refuses a one-iteration limit before displacement convergence and preserves the output");
    mk_frame_result_free(&empty);

    const double P=pc*.12,F=.14,beta=sqrt(P/EI);
    straight(&s,ne,L,MK_FRAME_EB); s.n[ne].load[0]=-P; s.n[ne].load[1]=F;
    mk_frame_result r={0}; int ok=solve_pair(&s,&r,1);
    if (ok) {
        int mid=ne/2; double tip=r.u[6*ne+1],v=r.u[6*mid+1];
        m=model(&s); mk_frame_cut root={0},inside={0},end={0};
        ok=near(tip,F/P*(tan(beta*L)/beta-L),3e-5,0)
           && !mk_frame_station(&m,&r,0,0,NULL,&root) && !mk_frame_station(&m,&r,mid,0,NULL,&inside)
           && !mk_frame_station(&m,&r,ne-1,1,NULL,&end)
           && exact(root.moment[2],F*L+P*tip) && exact(inside.moment[2],F*L/2+P*(tip-v)) && exact(end.moment[2],0);
    }
    CHECK(ok,"compressed cantilever: beam-column tip displacement and section moments on the deflected centerline after rotation");
    mk_frame_result_free(&r);
}

static int rejects(const specimen *s)
{
    specimen t; moved(s,&t); mk_frame_result a={0},b={0};
    mk_frame_model ma=model(s),mb=model(&t);
    int ra=mk_frame_static(&ma,&a),rb=mk_frame_static(&mb,&b);
    int ok=ra==-1 && rb==-1 && !a.u && !a.end && !a.nn && !b.u && !b.end && !b.nn;
    mk_frame_result_free(&a); mk_frame_result_free(&b); return ok;
}

static void refusals(void)
{
    specimen s; straight(&s,1,2,MK_FRAME_EB);
    s.n[1].axes[0]=s.n[1].axes[4]=s.n[1].axes[8]=1; s.n[1].axes[1]=.2;
    int orientation=rejects(&s);
    straight(&s,1,2,MK_FRAME_EB); s.e[0].ref[0]=1; s.e[0].ref[1]=0;
    orientation &= rejects(&s);
    CHECK(orientation,"nonorthogonal nodal axes or a beam reference parallel to its axis are refused with untouched output");
    straight(&s,1,2,MK_FRAME_TRUSS); s.n[1].fixed=63u^2u; s.n[1].load[1]=1;
    int invalid=rejects(&s);
    straight(&s,1,2,MK_FRAME_EB); s.n[1].load[0]=NAN; invalid &= rejects(&s);
    straight(&s,1,2,MK_FRAME_EB); s.n[1].load[0]=4;
    mk_frame_model m=model(&s); mk_frame_result live={0};
    if (mk_frame_static(&m,&live)) invalid=0;
    else {
        mk_frame_result old; memcpy(&old,&live,sizeof old); double value=old.u[6];
        s.n[1].load[4]=NAN;
        invalid &= mk_frame_static(&m,&live)==-1 && !memcmp(&old,&live,sizeof old) && live.u[6]==value;
        if (old.u!=live.u) mk_frame_result_free(&old);
    }
    mk_frame_result_free(&live);
    CHECK(invalid,"a loaded transverse bar mechanism or nonfinite nodal load is refused and a previous solution survives");
    straight(&s,1,2,MK_FRAME_EB); m=model(&s);
    mk_frame_section out=section; mk_frame_cut cut={.normal=123}; mk_frame_modes modes={0};
    double bad_wall=.51;
#if defined(MK_MUTATE) && MK_MUTATE == 3685
    bad_wall=.25; /* a valid thickness used as the out-of-range reference */
#endif
    int bad=!mk_frame_static(&m,&live) && mk_frame_round(1,bad_wall,.3,&out)==-1 && !memcmp(&section,&out,sizeof out)
            && mk_frame_box(.2,.1,.06,&out)==-1 && !memcmp(&section,&out,sizeof out)
            && mk_frame_station(&m,&live,0,NAN,NULL,&cut)==-1 && cut.normal==123
            && mk_frame_frequency(&m,0,&modes)==-1 && !modes.value;
    CHECK(bad,"invalid tube wall, section station or frequency count preserves each caller's output");
    mk_frame_result_free(&live); mk_frame_modes_free(&modes);
}

/* The zero-frequency basis of a free structure is arbitrary. Check its six-dimensional span
   against rigid kinematics in both orientations. The first elastic motion of this element is
   the quadratic y shape (x-L/2)^2 - L^2/12, orthogonal in mass to translation and rotation. */
static int free_beam_modes(const specimen *s, double L)
{
    mk_frame_model m=model(s); mk_frame_modes r={0};
    int ok=!mk_frame_frequency(&m,7,&r) && r.count==7 && r.nn==2 && r.nm==1;
    double rigid[36]; int piv[6];
    for (int j=0;j<6 && ok;j++) {
        const double *v=r.shape+12*j;
        ok=r.value[j]==0 && near(v[6]-v[0],0,0,2e-8) && near(v[7]-v[1],L*v[5],0,2e-8)
           && near(v[8]-v[2],-L*v[4],0,2e-8);
        for (int d=0;d<3;d++) ok &= near(v[9+d],v[3+d],0,2e-8);
        for (int d=0;d<6;d++) rigid[6*j+d]=v[d];
    }
    if (ok) {
        const double *v=r.shape+72;
        double hz=sqrt(720*material.E*section.Iz/(material.rho*section.A*pow(L,4)))/(2*T_PI);
        ok=!mk_lu(rigid,6,piv) && near(r.value[6],hz,2e-8,0) && fabs(v[1])>.01
           && near(v[7],v[1],0,2e-8) && near(v[5],-6*v[1]/L,0,2e-8) && near(v[11],6*v[1]/L,0,2e-8);
        for (int i=0;i<12;i++) if (i%6!=1 && i%6!=5) ok &= near(v[i],0,0,2e-8);
    }
    mk_frame_modes_free(&r); return ok;
}

static void free_structure(void)
{
    const double L=2.5;
    specimen s,t; straight(&s,1,L,MK_FRAME_EB); s.n[0].fixed=0; moved(&s,&t);
    CHECK(free_beam_modes(&s,L) && free_beam_modes(&t,L),
          "free-free beam: six independent rigid modes and the first elastic one-element frequency and shape after rotation");
}

/* The rigid lever from the material tip to the loaded joint is (ell,b,0). A z-directed
   load becomes force F, torque bF and bending moment -ell F at the material tip. */
static void offset_bracket(void)
{
    const double L=2.5, ell=.32, b=.21, a=.11, F=1.75;
    specimen s; straight(&s,1,L,MK_FRAME_EB);
    s.n[1].xyz[0]=L+ell; s.n[1].xyz[1]=a+b; s.n[1].load[2]=F;
    s.e[0].offset[0][1]=a; s.e[0].offset[1][0]=-ell; s.e[0].offset[1][1]=-b;
    double EI=material.E*section.Iy, GJ=material.G*section.J;
    double rx=b*F*L/GJ, ry=-F*L*(L/2+ell)/EI;
    double uz=F*(L*L*L/3+ell*L*L/2)/EI;
    mk_frame_result r={0}; int ok=solve_pair(&s,&r,0);
    CHECK(ok && exact(r.local[8],uz) && exact(r.u[8],uz+b*rx-ell*ry)
          && exact(r.u[9],rx) && exact(r.u[10],ry) && exact(r.end[8],F)
          && exact(r.end[9],b*F) && exact(r.end[10],-ell*F) && exact(r.reaction[2],-F)
          && exact(r.reaction[3],-(a+b)*F) && exact(r.reaction[4],(L+ell)*F),
          "rigid end offsets: lever-arm twist, tip and joint deflections, transmitted moments and clamp reactions after rotation");
    mk_frame_result_free(&r);
}

static void free_spin(void)
{
    const double L=2.5,force=3;
    specimen s; straight(&s,1,L,MK_FRAME_EB);
    s.e[0].release[0]=s.e[0].release[1]=1; s.n[1].fixed=8; s.n[1].load[1]=force;
    mk_frame_result r={0}; int ok=solve_pair(&s,&r,0);
    CHECK(ok && exact(r.u[7],force*L*L*L/(3*material.E*section.Iz)) && exact(r.reaction[5],-force*L)
          && exact(r.end[3],0) && exact(r.end[9],0) && exact(r.local[3],r.local[9]),
          "two torsional pins: static transverse bending survives the redundant free member spin after rotation");
    mk_frame_result_free(&r);
    mk_frame_modes v={0}; ok=mode_pair(&s,1,0,&v);
    if (ok) {
        ok=v.value[0]==0 && fabs(v.local[3])>.01 && near(v.local[3],v.local[9],0,2e-8);
        for (int i=0;i<12;i++) {
            ok &= near(v.shape[i],0,0,2e-8);
            if (i%6!=3) ok &= near(v.local[i],0,0,2e-8);
        }
    }
    CHECK(ok,"two torsional pins: an internal zero-frequency spin moves neither joint after rotation");
    mk_frame_modes_free(&v);
}

/* A single free-end torsional release leaves a joint spin invisible to every beam.
   The remaining two rotations are observable in any fixed world basis. */
static int oblique_tip(specimen *s, const double x[3], const double y[3], const double z[3])
{
    const double L=2.5,F=3,EI=material.E*section.Iz;
    mk_frame_model m=model(s); mk_frame_result r={0};
    for (int i=0;i<3;i++) s->n[1].load[i]=F*y[i];
    int ok=!mk_frame_static(&m,&r);
    if (ok) {
        double spin=0;
        for (int i=0;i<3;i++) spin+=x[i]*r.u[9+i];
        for (int i=0;i<3;i++) {
            ok &= near(r.u[6+i],F*L*L*L*y[i]/(3*EI),0,2e-8)
                  && near(r.u[9+i]-spin*x[i],F*L*L*z[i]/(2*EI),0,2e-8);
        }
        ok &= exact(r.reaction[1],-F) && exact(r.reaction[5],-L*F);
    }
    mk_frame_result_free(&r);
    for (int i=0;i<3;i++) s->n[1].load[3+i]=x[i];
    int rc=mk_frame_static(&m,&r);
    ok &= rc==-1 && !r.u; mk_frame_result_free(&r);
    return ok;
}

static void oblique_release(void)
{
    specimen s,t; straight(&s,1,2.5,MK_FRAME_EB); s.e[0].release[1]=1;
    moved(&s,&t); memset(t.n[1].axes,0,sizeof t.n[1].axes);
    double ex[3]={1,0,0},ey[3]={0,1,0},ez[3]={0,0,1},x[3],y[3],z[3];
    rotate3(ex,x); rotate3(ey,y); rotate3(ez,z);
    CHECK(oblique_tip(&s,ex,ey,ez) && oblique_tip(&t,x,y,z),
          "free-end torsional pin in world axes: transverse bend, observable rotations and refusal of torque along the free spin after rotation");
}

static int check_yield(const specimen *s, double force, double strength)
{
    mk_frame_model m=model(s); mk_frame_result r={0}; mk_frame_cut c={0};
    int ok=!mk_frame_static(&m,&r) && !mk_frame_station(&m,&r,0,.4,NULL,&c);
    if (ok) {
        double stress=force/section.A, want=strength>0 ? stress/strength : -1;
        ok=exact(c.normal,stress) && exact(c.mises,stress) && exact(c.utilization,want)
           && exact(r.u[6],force*2.5/(s->e[0].mat.E*section.A));
    }
    mk_frame_result_free(&r); return ok;
}

static void yield_ratio(void)
{
    int ok=1;
    for (int i=0;i<3;i++) {
        double F=i ? 6.5 : 4, yield=i==2 ? 0 : 250;
        specimen s,t; straight(&s,1,2.5,MK_FRAME_TRUSS); s.n[1].fixed=62; s.n[1].load[0]=F;
        s.e[0].mat.yield=yield; s.e[0].mat.E*=i==0 ? 1 : 1.75;
        moved(&s,&t); ok &= check_yield(&s,F,yield) && check_yield(&t,F,yield);
    }
    CHECK(ok,"yield check: nominal stress below and above yield follows force and area, and unknown yield returns -1 after rotation");
}

static int tension_refusal(specimen *s)
{
    mk_frame_model m=model(s); mk_frame_modes r={0};
    if (mk_frame_buckling(&m,1,&r)) return 0;
    mk_frame_modes old; memcpy(&old,&r,sizeof old); double previous=old.value[0];
    s->n[s->nn-1].load[0]*=-1;
    int rc=mk_frame_buckling(&m,1,&r);
    int ok=rc==-1 && !memcmp(&old,&r,sizeof old) && r.value[0]==previous;
    if (old.value!=r.value) mk_frame_modes_free(&old);
    mk_frame_modes_free(&r); return ok;
}

static void no_compression(void)
{
    specimen s,t; column(&s,4,2.5,3,0); moved(&s,&t);
    CHECK(tension_refusal(&s) && tension_refusal(&t),
          "tension-only reference load has no positive buckling factor and preserves the preceding modes after rotation");
}

static void repeatability(void)
{
    specimen s; column(&s,6,2.5,3,0); s.n[3].load[1]=.12;
    mk_frame_model m=model(&s); mk_frame_result a={0},b={0}; mk_frame_modes va={0},vb={0};
#ifdef _OPENMP
    int orig=omp_get_max_threads(); omp_set_num_threads(1);
#endif
    int ok=!mk_frame_static(&m,&a) && !mk_frame_frequency(&m,2,&va);
    for (int j=0;j<2 && ok;j++) {
#ifdef _OPENMP
        omp_set_num_threads(j ? 4 : 2);
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3684
        s.n[3].load[1]=.13; /* different transverse load as the repeatability reference */
#endif
        ok=!mk_frame_static(&m,&b) && !mk_frame_frequency(&m,2,&vb);
        if (ok) {
            size_t ns=sizeof(double)*6*s.nn, es=sizeof(double)*12*s.nm;
            ok=!memcmp(a.u,b.u,ns) && !memcmp(a.reaction,b.reaction,ns) && !memcmp(a.end,b.end,es)
               && !memcmp(a.local,b.local,es) && !memcmp(va.value,vb.value,2*sizeof(double))
               && !memcmp(va.shape,vb.shape,2*ns) && !memcmp(va.local,vb.local,2*es);
        }
        mk_frame_result_free(&b); mk_frame_modes_free(&vb);
    }
#ifdef _OPENMP
    omp_set_num_threads(orig);
#endif
    CHECK(ok,"equilibrium arrays, frequencies and both kinds of mode shape repeat byte for byte across thread counts");
    mk_frame_result_free(&a); mk_frame_modes_free(&va);
}

int main(void)
{
    sections(); cantilever(); rolled_section(); bending_flexibility(); fixed_beam(); member_loads(); end_joints(); support_spring();
    portal(); tripod(); bar_frequencies(); buckling(); bending_frequencies(); shear_frequencies(); second_order(); refusals(); free_structure(); offset_bracket(); free_spin(); oblique_release(); yield_ratio(); no_compression(); repeatability();
    return wrong;
}
