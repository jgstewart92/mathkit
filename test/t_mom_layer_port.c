#include "../include/mk_mom_layer_port.h"
#include <stdio.h>

static int failures;
static void bound(const char *name,double v,double max)
{
    int ok=isfinite(v) && v<=max;
    printf("%s  %s: %.12g (bound %.12g)\n",ok?"PASS":"FAIL",name,v,max);
    failures+=!ok;
}

/* Multiply the known shunt and analytic lossy line without the kit's ABCD
   operations. Unequal DUT terminals exercise the multiport diagonal removal. */
static int standard(double complex y,double complex gl,double complex *z)
{
    double complex a=ccosh(gl),b=53.0*csinh(gl),c=csinh(gl)/53.0;
    double complex c_loaded=c+2.0*y*a+y*y*b;
    z[0]=z[3]=(a+y*b)/c_loaded;
    z[1]=z[2]=1.0/c_loaded;
    return 1;
}

int main(void)
{
    const double complex gl=0.025+0.6*(double complex)I,p=0.001+0.003*(double complex)I;
    double complex x[4],xx[4],sh=0,m[4],z[4],s[4],ref[2]={47,61};
    double residual=0;
    standard(p,gl,x); standard(p,2*gl,xx);
    int ok=mk_mom_layer_calibrate(x,xx,50,&sh,&residual);
    bound("double-delay admittance",ok?cabs(sh-p):HUGE_VAL,2e-13);
    bound("pure-shunt double-delay identity",ok?residual:HUGE_VAL,2e-13);
    double complex y[4]={mk_net_value_(0.05,0.01),-0.012,-0.012,mk_net_value_(0.08,-0.007)};
    double complex pp[2]={p,mk_net_value_(0.013,0.009)},raw[4];
    memcpy(raw,y,sizeof y); raw[0]+=pp[0]; raw[3]+=pp[1];
    mk_net_basis ay={MK_NET_Y,MK_NET_POWER,NULL},az={MK_NET_Z,MK_NET_POWER,NULL};
    mk_net_basis as={MK_NET_S,MK_NET_POWER,ref};
    double complex truthz[4],truths[4];
    ok=!mk_net_convert(2,ay,raw,az,m) && !mk_net_convert(2,ay,y,az,truthz) &&
       !mk_net_convert(2,ay,y,as,truths) && mk_mom_layer_deembed(2,m,pp,ref,z,s);
    double err=0;
    if (ok) for (int i=0;i<4;++i)
        err=fmax(err,fmax(cabs(z[i]-truthz[i]),cabs(s[i]-truths[i])));
    bound("distinct shunts removed from DUT Z and S",ok?err:HUGE_VAL,2e-12);
    /* Series contacts pass A=D=1 but violate B=0 in the recovered double contact. */
    standard(0,gl,x); standard(0,2*gl,xx);
    x[0]+=4.0; x[3]+=4.0; xx[0]+=4.0; xx[3]+=4.0;
    ok=mk_mom_layer_calibrate(x,xx,50,&sh,&residual);
    bound("series-contact calibration residual",ok?fabs(residual-8.0/50.0):HUGE_VAL,2e-13);
    const double complex singular[4]={0};
    bound("singular standard rejected",(double)mk_mom_layer_calibrate(x,singular,50,&sh,&residual),0);
    return failures;
}
