#include "../include/mk_vfit_passive.h"
#include "t.h"

static double complex z(double re,double im) { return re+(double complex)I*im; }

static void network(double complex *p,double complex *res)
{
    const double center[]={2,8}, width[]={0.14,0.36}, peak[]={1.45,1.22};
    const double left[]={0.6,-0.8,0.8,0.6}, right[]={12./13,5./13,-5./13,12./13};
    for (int k=0;k<2;++k) {
        double a=-0.5*width[k], b=sqrt(center[k]*center[k]-a*a);
        p[2*k]=z(a,b); p[2*k+1]=conj(p[2*k]);
        double complex r=peak[k]*width[k]*p[2*k]/z(0,2*b);
        for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
            int idx=(2*i+j)*4+2*k;
            res[idx]=left[2*i+k]*right[2*j+k]*r;
            res[idx+1]=conj(res[idx]);
        }
    }
}

static double gain2(const mk_vfit_model *m,double omega)
{
    double complex a[4];
    if (mk_vfit_eval(m,z(0,omega),a)) return HUGE_VAL;
    double d0=creal(conj(a[0])*a[0]+conj(a[2])*a[2]);
    double d1=creal(conj(a[1])*a[1]+conj(a[3])*a[3]);
    double complex off=conj(a[0])*a[1]+conj(a[2])*a[3];
    return sqrt(0.5*(d0+d1+hypot(d0-d1,2*cabs(off))));
}

static double sweep_edges(const mk_vfit_model *m,const double *reference,int intervals)
{
    int found=0,active=0;
    double delta=12.0/intervals,worst=0;
    for (int i=0;i<=intervals;++i) {
        int now=gain2(m,i*delta)>1;
        if (now!=active) {
            if (found==4) return HUGE_VAL;
            worst=fmax(worst,fabs(reference[found++]-(i-0.5)*delta));
        }
        active=now;
    }
    return found==4?worst:HUGE_VAL;
}

static void bands_and_repair(void)
{
    double complex p[4],res[16],original[16],held_poles[4];
    double d[]={0,0,0,0};
    mk_vfit_model m={4,2,2,p,res,d,NULL};
    network(p,res);
    memcpy(original,res,sizeof res); memcpy(held_poles,p,sizeof p);
    mk_vfit_band band[2]={{-1,-1},{-1,-1}},one={-2,-3};
    int nb=mk_vfit_bands(&m,1,band,2);
    double exact[4],center[]={2,8},width[]={0.14,0.36},peak[]={1.45,1.22};
    for (int k=0;k<2;++k) {
        double g=width[k]*sqrt(peak[k]*peak[k]-1);
        exact[2*k]=(hypot(2*center[k],g)-g)*0.5;
        exact[2*k+1]=(hypot(2*center[k],g)+g)*0.5;
    }
    double err=nb==2?0:HUGE_VAL;
    for (int k=0;k<2;++k) {
        err=fmax(err,fabs(band[k].lo-exact[2*k]));
        err=fmax(err,fabs(band[k].hi-exact[2*k+1]));
    }
    CHECK(nb==2 && err<3e-12,"two Hamiltonian violation bands count %d/2, analytic endpoint error %.9g < 3e-12 rad/s",nb,err);
    mk_vfit_pw_ hw;
    double seed_error=HUGE_VAL;
    if (!mk_vfit_pw_init_(&hw,&m)) {
        hw.port[0]=0; hw.port[1]=1;
        if (!mk_vfit_state(&m,hw.a,hw.b,hw.c,hw.d)) {
            int roots=mk_vfit_crossings_(&m,1,2,4,&hw);
            seed_error=0;
            for (int k=0;k<4;++k) {
                double nearest=HUGE_VAL;
                for (int j=0;j<roots;++j) nearest=fmin(nearest,fabs(hw.roots[j]-exact[k]));
                seed_error=fmax(seed_error,nearest);
            }
        }
        mk_vfit_pw_free_(&hw);
    }
    CHECK(seed_error<2e-11,"Hamiltonian crossing candidates before polishing, nearest analytic error %.3g < 2e-11 rad/s",seed_error);
    int got=mk_vfit_bands(&m,1,&one,1), total=mk_vfit_bands(&m,1,NULL,0);
    int prefix=got==2 && total==2 && one.lo==band[0].lo && one.hi==band[0].hi;
    CHECK(prefix,"bounded output and count query %d/1, total %d/2",prefix,total);
    double computed[]={band[0].lo,band[0].hi,band[1].lo,band[1].hi};
    double coarse=sweep_edges(&m,computed,4096),fine=sweep_edges(&m,computed,32768);
    CHECK(coarse<=6.0/4096 && fine<=6.0/32768,
          "dense independent singular-value crossings %.9g <= %.9g coarse, %.9g <= %.9g refined rad/s",
          coarse,6.0/4096,fine,6.0/32768);
    enum { ns=127 }; double freq[ns]; double complex data[4*ns];
    double expected_before=0;
    for (int k=0;k<ns;++k) {
        freq[k]=12.0*k/(ns-1);
        (void)mk_vfit_eval(&m,z(0,freq[k]),data+4*k);
        for (int h=0;h<4;++h) {
            double complex offset=z((h+1)*1e-3,-2e-3);
            data[4*k+h]+=offset; expected_before+=creal(conj(offset)*offset);
        }
    }
    expected_before=sqrt(expected_before/(4*ns));
    mk_vfit_passivity_report report={13,14,15};
    int exhausted=mk_vfit_enforce(&m,ns,freq,data,1,&report);
    int intact=memcmp(original,res,sizeof res)==0 && report.steps==15;
    CHECK(exhausted==-3 && intact,"limited correction returned %d/-3, preserved model and report %d/1",exhausted,intact);
    int status=mk_vfit_enforce(&m,ns,freq,data,100,&report);
    double largest=0,after=0;
    for (int i=0;i<=32768;++i) largest=fmax(largest,gain2(&m,i*12.0/32768));
    for (int k=0;k<ns;++k) {
        double complex y[4];
        (void)mk_vfit_eval(&m,z(0,freq[k]),y);
        for (int h=0;h<4;++h) {
            double dd=cabs(y[h]-data[k*4+h]); after+=dd*dd;
        }
    }
    after=sqrt(after/(4*ns));
    int survivors=mk_vfit_bands(&m,1,NULL,0);
    CHECK(status==0 && survivors==0 && largest<=1.0+1e-9,
          "residue correction status %d/0, bands %d/0, dense peak %.15g <= %.15g, steps %d",
          status,survivors,largest,1.0+1e-9,report.steps);
    double rms_error=fmax(fabs(report.rms_before-expected_before),fabs(report.rms_after-after));
    int held=memcmp(held_poles,p,sizeof p)==0 && d[0]==0 && d[1]==0 && d[2]==0 && d[3]==0;
    CHECK(status==0 && held && rms_error<1e-13 && after>expected_before,
          "fixed poles and D %d/1, complex sample RMS %.9g to %.9g, independent difference %.3g < 1e-13",
          held,report.rms_before,report.rms_after,rms_error);
}

static void edges(void)
{
    double complex p[]={-1,-2},res[]={1,0,0,0,0,0,0,0};
    double d[]={1,0,0,0},e[]={0.5};
    mk_vfit_model m={1,1,1,p,res,d,NULL};
    mk_vfit_band b={-1,-1};
    int n=mk_vfit_bands(&m,1,&b,1);
    CHECK(n==1 && b.lo==0 && isinf(b.hi),"unit D approached from above bands %d/1, low %.9g = 0, high %.9g = infinity",n,b.lo,b.hi);
    res[0]=-2;
    n=mk_vfit_bands(&m,1,&b,1);
    CHECK(n==0,"scalar all-pass at every frequency has %d/0 violating bands",n);
    m=(mk_vfit_model){2,2,2,p,res,d,NULL};
    res[7]=4;
    n=mk_vfit_bands(&m,1,&b,1);
    double err=n==1?fabs(b.lo)+fabs(b.hi-sqrt(12.0)):HUGE_VAL;
    CHECK(err<2e-12,"lossless direction and independent active mode, bands %d/1, edge error %.3g < 2e-12",n,err);
    /* diag(1,4/(s+2)) times I-2vv^T/(s+1): a frequency-dependent
       unitary input rotation whose lossless direction varies with omega. */
    const double v[]={0.6,0.8};
    for (int j=0;j<2;++j) {
        res[2*j]=-2*v[0]*v[j]; res[2*j+1]=0;
        res[4+2*j]=-8*v[1]*v[j]; res[5+2*j]=4*(j==1)+8*v[1]*v[j];
    }
    n=mk_vfit_bands(&m,1,&b,1);
    err=n==1?fabs(b.lo)+fabs(b.hi-sqrt(12.0)):HUGE_VAL;
    CHECK(err<2e-12,"rotating lossless direction with active mode, bands %d/1, edge error %.3g < 2e-12",n,err);
    m=(mk_vfit_model){2,1,1,p,res,d,NULL};
    res[0]=1.5; res[1]=-2;
    n=mk_vfit_bands(&m,1,&b,1);
    err=n==1?fabs(b.lo)+fabs(b.hi-sqrt(20.0/19.0)):HUGE_VAL;
    CHECK(err<1e-12,"unit feedthrough with one finite crossing, bands %d/1, edge error %.3g < 1e-12",n,err);
    m=(mk_vfit_model){0,1,1,NULL,NULL,d,e};
    d[0]=0.3;
    n=mk_vfit_bands(&m,1,&b,1);
    err=n==1 && isinf(b.hi)?fabs(b.lo-sqrt(1-0.3*0.3)/0.5):HUGE_VAL;
    CHECK(err<1e-12,"polynomial scattering upper band count %d/1, low edge error %.3g < 1e-12",n,err);
    mk_vfit_pw_ work;
    double spectrum_error=HUGE_VAL;
    if (!mk_vfit_pw_init_(&work,&m)) {
        work.d[0]=d[0]; work.port[0]=0;
        int nc=mk_vfit_crossings_(&m,1,1,4,&work);
        if (nc==1) spectrum_error=fabs(work.roots[0]-sqrt(1-0.3*0.3)/0.5);
        mk_vfit_pw_free_(&work);
    }
    CHECK(spectrum_error<1e-14,"extended Hamiltonian imaginary spectrum before polishing, error %.3g < 1e-14",spectrum_error);
    mk_vfit_passivity_report rep={3,4,5}; double omega=0; double complex datum=d[0];
    int poly=mk_vfit_enforce(&m,1,&omega,&datum,2,&rep);
    m.e=NULL; d[0]=1.2;
    n=mk_vfit_bands(&m,1,&b,1);
    int direct=mk_vfit_enforce(&m,1,&omega,&datum,2,&rep);
    CHECK(n==1 && b.lo==0 && isinf(b.hi) && direct==-2 && poly==-2 && rep.steps==5,
          "irreparable D and E status %d/-2 and %d/-2, constant active bands %d/1",direct,poly,n);
    d[0]=1;
    int clean=mk_vfit_enforce(&m,1,&omega,&datum,0,&rep);
    CHECK(clean==0 && rep.steps==0 && fabs(rep.rms_after-0.7)<1e-15,
          "passive feedthrough unchanged, status %d/0, steps %d/0, RMS %.15g = 0.7",clean,rep.steps,rep.rms_after);
    double level=0;
    int invalid=mk_vfit_bands(&m,level,NULL,0)<0 && mk_vfit_bands(&m,1,NULL,1)<0;
    omega=-1;
    invalid+=mk_vfit_enforce(&m,1,&omega,&datum,1,&rep)<0;
    CHECK(invalid==2,"invalid level, output buffer and frequency rejections %d/2",invalid);
}

static void tangent(void)
{
    double f=5.0,b=0.02;
    double complex p[]={z(-b/2,sqrt(f*f-b*b/4)),0},res[2];
    p[1]=conj(p[0]); res[0]=b*p[0]/(p[0]-p[1]); res[1]=conj(res[0]);
    mk_vfit_model m={2,1,1,p,res,NULL,NULL};
    mk_vfit_band band={0,0};
    int touch=mk_vfit_bands(&m,1,&band,1);
    double a=1.0000001;
    res[0]*=a; res[1]=conj(res[0]);
    int active=mk_vfit_bands(&m,1,&band,1);
    double g=b*sqrt((a-1)*(a+1)),err=active==1?
        fmax(fabs(band.lo-0.5*(hypot(2*f,g)-g)),fabs(band.hi-0.5*(hypot(2*f,g)+g))):HUGE_VAL;
    CHECK(touch==0 && active==1 && err<3e-10,
          "tangent bands %d/0, narrow active bands %d/1, edge error %.3g < 3e-10 rad/s",touch,active,err);
}

/* A one-output two-input matrix has left vector 1 and right vector
   conj(S[j])/||S||. The single linearized cut then has a closed form. */
static void singular_direction(void)
{
    double complex p[]={z(-0.5,1.37),z(-0.5,-1.37),-2.5};
    double complex res[]={z(0.9,-0.6),z(0.9,0.6),0.2,z(-0.1,0.8),z(-0.1,-0.8),1.25};
    double complex original[6]; memcpy(original,res,sizeof res);
    double d[]={0.25,-0.33},omega=1.18,margin=0.0002;
    mk_vfit_model m={3,1,2,p,res,d,NULL};
    double complex resp[2],s=z(0,omega); (void)mk_vfit_eval(&m,s,resp);
    double gain=hypot(cabs(resp[0]),cabs(resp[1]));
    double complex x=1.0/(s-p[0]),y=1.0/(s-p[1]);
    double complex basis[]={x+y,z(0,1)*(x-y),1.0/(s-p[2])};
    double a=creal(p[0]),b=cimag(p[0]),h=a*a+b*b;
    double inv[]={1.0/(-1/a-a/h),1.0/(-1/a+a/h),-2*creal(p[2])};
    double g[6],denom=0;
    for (int i=0;i<2;++i) for (int j=0;j<3;++j) {
        g[3*i+j]=creal(conj(resp[i])/gain*basis[j]);
        denom+=g[3*i+j]*g[3*i+j]*inv[j];
    }
    double step=-(gain-1+margin)/denom,err=HUGE_VAL;
    int ok=0;
    err=0;
    for (int tall=0;tall<2;++tall) {
        m.nin=tall?1:2; m.nout=tall?2:1;
        memcpy(res,original,sizeof res);
        mk_vfit_pw_ w;
        if (mk_vfit_pw_init_(&w,&m)) { ok=-1; break; }
        ok=mk_vfit_weights_(&m,&w) || mk_vfit_cut_(&m,&w,omega,margin);
        if (!ok) {
            for (int j=0;j<2;++j) {
                double complex want=original[3*j]+step*z(inv[0]*g[3*j],inv[1]*g[3*j+1]);
                err=fmax(err,cabs(res[3*j]-want));
                err=fmax(err,cabs(res[3*j+1]-conj(want)));
                err=fmax(err,cabs(res[3*j+2]-(original[3*j+2]+step*inv[2]*g[3*j+2])));
            }
        }
        mk_vfit_pw_free_(&w);
        if (ok) break;
    }
    CHECK(gain>1 && !ok && err<3e-13,"complex scattering singular-vector residue projection, gain %.9g > 1, coordinate error %.3g < 3e-13",gain,err);
}

static void matrix_sweep(void)
{
    int mismatch=0,points=0,above=0,below=0,fail=0;
    for (int ex=0;ex<12;++ex) {
        double complex p[]={z(-0.08,1.42),z(-0.08,-1.42),-0.7,-3};
        double complex res[16]; double d[4],e[4];
        for (int h=0;h<4;++h) {
            double re=t_rand(); double im=t_rand();
            res[4*h]=0.14*z(re,im); res[4*h+1]=conj(res[4*h]);
            res[4*h+2]=0.3*t_rand(); res[4*h+3]=0.4*t_rand();
            d[h]=0.3*t_rand(); e[h]=0.04*t_rand();
        }
        mk_vfit_model m={4,2,2,p,res,d,ex%2?e:NULL};
        double level=0.8+0.2*t_rand();
        mk_vfit_band bands[20];
        int n=mk_vfit_bands(&m,level,bands,20);
        if (n<0 || n>20) { ++fail; continue; }
        for (int j=0;j<=2048;++j) {
            double omega=j*0.025;
            double sigma=gain2(&m,omega);
            int inside=0;
            for (int h=0;h<n;++h) inside|=omega>=bands[h].lo && omega<=bands[h].hi;
            mismatch+=inside!=(sigma>level);
            above+=sigma>level; below+=sigma<=level; ++points;
        }
    }
    CHECK(!fail && !mismatch && above && below && points==12*2049,
          "nonreciprocal matrices, finite and improper, failures %d/0, membership mismatches %d/0 across %d points (%d active, %d passive)",
          fail,mismatch,points,above,below);
}

static void near_unit_direct(void)
{
    double highest=0;
    int failures=0,steps=0;
    for (int ports=1;ports<=2;++ports) {
        double f=ports==1?1.0:1.37, damp=(ports==1?0.02:0.001)*f;
        double b=sqrt(f*f-damp*damp), d[]={1-1e-9,0,0,1}, amp=1-d[0]+2e-7;
        double complex p[]={z(-damp,b),z(-damp,-b)},res[8]={0};
        res[0]=amp*z(damp,damp*damp/b); res[1]=conj(res[0]);
        mk_vfit_model m={2,ports,ports,p,res,d,NULL};
        double freq[]={f,2*f};
        double complex data[8]; mk_vfit_passivity_report rep={0};
        (void)mk_vfit_eval(&m,z(0,f),data);
        (void)mk_vfit_eval(&m,z(0,2*f),data+ports*ports);
        int status=mk_vfit_enforce(&m,2,freq,data,40,&rep);
        failures+=status!=0 || mk_vfit_bands(&m,1,NULL,0)!=0;
        steps+=rep.steps;
        for (int j=0;j<=2048;++j) {
            double omega=f*(1-0.2+0.4*j/2048);
            double complex y=d[0]+res[0]/(z(0,omega)-p[0])+res[1]/(z(0,omega)-p[1]);
            highest=fmax(highest,cabs(y));
        }
        if (ports==2) highest=fmax(highest,1);
    }
    CHECK(!failures && highest<=1+1e-9,"near-unit feedthrough and lossless bypass repairs failed %d/0, peak %.15g <= %.15g, steps %d",failures,highest,1.0+1e-9,steps);
}

static void separated_scales(void)
{
    const double u[]={0.8,-0.6,0.6,0.8}, v[]={0.6,0.8,-0.8,0.6};
    double largest=0,edge_error=0;
    int failed=0;
    for (int reg=0;reg<2;++reg) {
        double fast=1e9, a=0.02,b=sqrt(1-a*a),d0=reg?0.6:1.0;
        double d1=reg?0.99999999:1.0, amp=1.06-d0;
        double complex p[]={z(-a,b),z(-a,-b),-fast},res[12];
        double d[4];
        for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
            int h=2*i+j;
            double t=reg?u[2*i]*v[2*j]:(double)(i==0 && j==0);
            double spectator=reg?u[2*i+1]*v[2*j+1]:(double)(i==1 && j==1);
            d[h]=t*d0+spectator*d1; res[3*h]=t*amp*z(a,a*a/b);
            res[3*h+1]=conj(res[3*h]); res[3*h+2]=-2*fast*d1*spectator;
        }
        mk_vfit_model m={3,2,2,p,res,d,NULL}; mk_vfit_band bands[12];
        int n=mk_vfit_bands(&m,1,bands,12);
        failed+=n!=1 || !(n>0 && bands[0].lo<1 && bands[0].hi>1);
        if (reg && n==1) {
            double half=a*sqrt(0.06*2.06/(1-d0*d0)),hi=hypot(1.0,half)+half;
            edge_error=fmax(fabs(bands[0].lo-1/hi),fabs(bands[0].hi-hi));
        }
        double freq[]={0,1,2};
        double complex data[12]; mk_vfit_passivity_report report={0};
        for (int j=0;j<3;++j) (void)mk_vfit_eval(&m,z(0,freq[j]),data+4*j);
        int rc=mk_vfit_enforce(&m,3,freq,data,40,&report);
        failed+=rc!=0;
        largest=fmax(largest,gain2(&m,1));
    }
    CHECK(!failed && largest<=1+1e-9 && edge_error<3e-12,
          "separated pole scales, active resonance and fast all-pass, failures %d/0, corrected gain %.15g <= %.15g, regular edge error %.3g < 3e-12",
          failed,largest,1.0+1e-9,edge_error);
}

/* Design |N|^2-|Q|^2=-(1-d^2)(omega^2-xl)(omega^2-xh) for
   Q=(s+a)(s+b). Neither endpoint nor the gain maximum is a pole scale. */
static void off_pole_band(void)
{
    double a=0.4,b=4.1,d0=0.6,xl=0.92,xh=1.07,fast=1e9,through=0.99999999;
    double eta=(1-d0)*(1+d0);
    double h0=sqrt(a*a*b*b-eta*xl*xh),h1=sqrt(a*a+b*b+2*d0*h0+eta*(xl+xh));
    double ra=(d0*a*a-h1*a+h0)/(b-a),rb=(d0*b*b-h1*b+h0)/(a-b);
    const double u[]={0.8,-0.6,0.6,0.8},v[]={0.6,0.8,-0.8,0.6};
    double complex p[]={-a,-b,-fast},res[12];
    double d[4];
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        int h=2*i+j; double one=u[2*i]*v[2*j],two=u[2*i+1]*v[2*j+1];
        d[h]=d0*one+through*two;
        res[3*h]=one*ra; res[3*h+1]=one*rb; res[3*h+2]=-2*fast*through*two;
    }
    mk_vfit_model m={3,2,2,p,res,d,NULL};
    mk_vfit_band bands[2];
    int n=mk_vfit_bands(&m,1,bands,2);
    double err=n==1?fmax(fabs(bands[0].lo-sqrt(xl)),fabs(bands[0].hi-sqrt(xh))):HUGE_VAL;
    CHECK(n==1 && err<1e-10,"non-modal violation between real-pole frequencies, bands %d/1, endpoint error %.3g < 1e-10",n,err);
}

static void conjugate_allpass(void)
{
    /* Each section has poles p, conj(p) and zeros -p, -conj(p). Its gain is one. */
    const double section[][4] = {
        {-0x1.6a3fda7f32601p+6, 0x1.3abc78e735547p+5, -0x1.6a3fda7f32601p+7, -0x1.a0ef716abac86p+8},
        {-0x1.f4975204d8aa8p-3, 0x1.9f26ba7beb867p-7, -0x1.f4975204d8aa8p-2, -0x1.2dceb0a8f6999p+3}
    };
    int matched = 0;
    for (int i = 0; i < 2; ++i) {
        double complex p = z(section[i][0], section[i][1]), r = z(section[i][2], section[i][3]);
        double complex poles[] = {p, conj(p)}, residues[] = {r, conj(r)};
        double direct = 1;
        mk_vfit_model m = {.order=2, .nout=1, .nin=1, .pole=poles, .residue=residues, .d=&direct};
        mk_vfit_band band = {-1, -1};
        int below = mk_vfit_bands(&m, 1 - 1e-3, &band, 1);
        matched += below == 1 && band.lo == 0 && isinf(band.hi) && band.hi > 0;
        matched += mk_vfit_bands(&m, 1, &band, 1) == 0;
        matched += mk_vfit_bands(&m, 1 + 1e-3, &band, 1) == 0;
    }
    CHECK(matched == 6, "conjugate-pole all-pass sections at and around unit gain, %d/6 bands matched", matched);
}

int main(void)
{
    bands_and_repair(); edges(); tangent(); singular_direction(); matrix_sweep(); near_unit_direct(); separated_scales(); off_pole_band();
    conjugate_allpass();
    return wrong;
}
