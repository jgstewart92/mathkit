/* Element orientations, bias, topology, storage, switch history, accounting and
   refusals. All component values and inputs are MADE UP test fixtures. */
#include "../include/mk_mna.h"
#include "t.h"
#include "mna_response.h"
#include <stdint.h>

static int close_value(double x, double y, double tol)
{
    return isfinite(x) && fabs(x-y) <= tol;
}

static void controlled(void)
{
    const mk_mna_element e[] = {
        {.kind=MK_MNA_V,.p=1,.value=2}, {.kind=MK_MNA_R,.p=1,.value=4},
        {.kind=MK_MNA_VCVS,.p=2,.cp=1,.value=1.5}, {.kind=MK_MNA_R,.p=2,.value=3},
        {.kind=MK_MNA_VCCS,.p=3,.cp=1,.cn=2,.value=0.5}, {.kind=MK_MNA_R,.p=3,.value=2},
        {.kind=MK_MNA_CCCS,.p=4,.ctrl=0,.value=0.25}, {.kind=MK_MNA_R,.p=4,.value=8},
        {.kind=MK_MNA_CCVS,.p=5,.ctrl=0,.value=-4}, {.kind=MK_MNA_R,.p=5,.value=2}
    };
    mk_mna s = {0};
    int rc = mk_mna_init(&s,5,e,10,MK_MNA_DENSE);
    if (!rc) rc = mk_mna_dc(&s,0,NULL);
    CHECK(!rc && close_value(s.current[0],-0.5,16*DBL_EPSILON) && close_value(s.current[1],0.5,16*DBL_EPSILON),
          "grounded resistance draws the signed source current");
    CHECK(!rc && close_value(s.x[1],3,48*DBL_EPSILON) && close_value(s.current[2],-1,16*DBL_EPSILON),
          "voltage-controlled voltage source enforces its voltage gain");
    CHECK(!rc && close_value(s.x[2],1,16*DBL_EPSILON) && close_value(s.current[4],-0.5,16*DBL_EPSILON),
          "voltage-controlled current source senses both input nodes");
    CHECK(!rc && close_value(s.x[3],1,16*DBL_EPSILON) && close_value(s.current[6],-0.125,16*DBL_EPSILON),
          "current-controlled current source follows the sensed branch orientation");
    CHECK(!rc && close_value(s.x[4],2,32*DBL_EPSILON) && close_value(s.current[8],-1,16*DBL_EPSILON),
          "current-controlled voltage source follows its transresistance");
    mk_mna_free(&s);
}

static int cubic_law(double v, double time, void *ctx, double *i, double *g)
{
    (void)time; (void)ctx;
    *i = v*(1+v*v); *g = 1+3*v*v;
    return 0;
}

static void bias_and_ac(void)
{
    mk_mna_element e[] = {{.kind=MK_MNA_I,.n=1,.value=10},
                          {.kind=MK_MNA_NONLINEAR,.p=1,.law=cubic_law}};
    mk_mna s = {0};
    double complex exc[3] = {1,0,0}, out[5] = {9,8,7,6,5};
    int rc = mk_mna_init(&s,1,e,2,MK_MNA_FIXED);
    if (!rc) rc = mk_mna_dc(&s,0,NULL);
    CHECK(!rc && close_value(s.x[0],2,2e-12) && close_value(s.current[1],10,2e-11),
          "caller current and derivative close the DC current balance");
    if (!rc) rc = mk_mna_ac(&s,1700,exc,out);
    CHECK(!rc && cabs(out[0]-1.0/13.0)<2e-14,
          "nonlinear small-signal response uses the derivative at DC bias");
    exc[0] = (double)NAN;
    out[0] = 62 + (double complex)I*7;
    rc = mk_mna_ac(&s,2,exc,out);
    CHECK(rc == MK_MNA_RANGE && out[0] == 62 + (double complex)I*7,
          "a refused AC excitation preserves the output phasor");
    mk_mna_free(&s);

    e[0] = (mk_mna_element){.kind=MK_MNA_R,.p=1,.value=2};
    e[1] = (mk_mna_element){.kind=MK_MNA_DIODE,.p=1,.value=0.001,.scale=0.04};
    rc = mk_mna_init(&s,1,e,2,MK_MNA_DENSE);
    if (!rc) rc = mk_mna_dc(&s,0,NULL);
    CHECK(!rc && s.x[0] == 0 && s.current[1] == 0,
          "a zero-bias junction draws zero net current");
    mk_mna_free(&s);

    mk_mna_element cap[] = {{.kind=MK_MNA_I,.n=1}, {.kind=MK_MNA_C,.p=1,.value=0.25}};
    rc = mk_mna_init(&s,1,cap,2,MK_MNA_DENSE);
    exc[0] = 2+(double complex)I;
    if (!rc) rc = mk_mna_ac(&s,4,exc,out);
    double complex expected = exc[0]/((double complex)I*2*T_PI);
    CHECK(!rc && cabs(out[0]-expected) < 2e-15 && cabs(out[1]-exc[0]) < 1e-14,
          "an AC-only capacitor takes a complex phasor in hertz");
    mk_mna_free(&s);
}

static void topology(void)
{
    mk_mna s = {0};
    mk_mna_element e[] = {{.kind=MK_MNA_R,.p=1,.n=2,.value=2},{.kind=MK_MNA_I,.n=1},
                          {.kind=MK_MNA_C,.p=2,.value=1}};
    int rc = mk_mna_init(&s,2,e,3,MK_MNA_SPARSE);
    if (!rc) rc = mk_mna_dc(&s,0,NULL);
    CHECK(rc == MK_MNA_FLOATING && strstr(mk_mna_reason(rc),"floating") && !s.ready,
          "a current source and a DC-open capacitor leave a floating island");
    mk_mna_free(&s);
    e[0] = (mk_mna_element){.kind=MK_MNA_V,.p=1,.value=2};
    e[1] = (mk_mna_element){.kind=MK_MNA_V,.p=2,.n=1,.value=3};
    e[2] = (mk_mna_element){.kind=MK_MNA_V,.p=2,.value=5};
    int loops = 1;
    for (int i = 0; i < 2; ++i) {
        rc = mk_mna_init(&s,2,e,3,i ? MK_MNA_SPARSE : MK_MNA_DENSE);
        if (!rc) rc = mk_mna_dc(&s,0,NULL);
        loops &= rc == MK_MNA_VLOOP && strstr(mk_mna_reason(rc),"loop") != NULL && !s.ready;
        mk_mna_free(&s); e[2].value += 1;
    }
    CHECK(loops,"consistent and inconsistent loops of ideal voltage sources are identified");
    mk_mna_element coils[] = {
        {.kind=MK_MNA_L,.p=1,.value=1}, {.kind=MK_MNA_L,.p=2,.value=1}, {.kind=MK_MNA_L,.p=3,.value=1},
        {.kind=MK_MNA_MUTUAL,.ctrl=0,.other=1,.value=-0.75},
        {.kind=MK_MNA_MUTUAL,.ctrl=0,.other=2,.value=-0.75},
        {.kind=MK_MNA_MUTUAL,.ctrl=1,.other=2,.value=-0.75}
    };
    rc = mk_mna_init(&s,3,coils,6,MK_MNA_FIXED);
    CHECK(rc == MK_MNA_INVALID && !s.w && !s.x,
          "individually feasible mutual couplings must have positive joint storage");
    mk_mna_free(&s);
}

static void storage_and_work(void)
{
    const mk_mna_element e[] = {{.kind=MK_MNA_R,.p=1,.value=1}, {.kind=MK_MNA_C,.p=1,.value=1}};
    const double ic[] = {0,1};
    mk_mna s = {0};
    int rc = mk_mna_init(&s,1,e,2,MK_MNA_FIXED);
    if (!rc) rc = mk_mna_start(&s,0,NULL,ic);
    CHECK(!rc && s.x[0] == 1 && s.current[1] == -1,
          "prescribed capacitor voltage initializes a consistent terminal current");
    mk_mna_report r = {0};
    if (!rc) rc = mk_mna_step(&s,0.25,MK_MNA_TRAP,NULL,0,NULL,&r);
    double end = 7.0/9.0, diss = 0.25*(1+end)*(1+end)/4;
    CHECK(!rc && close_value(r.loss,diss,1e-15) && r.source_work == 0 && fabs(r.energy_error)<1e-15 &&
          close_value(r.stored,0.5*end*end,1e-15),
          "resistor heat accounts for the lost capacitor energy");
    CHECK(!rc && fabs(r.charge_error)<1e-15 && fabs(r.kcl_error)<1e-15 && fabs(s.x[0]-1)>0.1,
          "changing plate charge cancels the integrated resistor current");
    mk_mna_free(&s);

    const mk_mna_element coil[] = {{.kind=MK_MNA_R,.p=1,.value=1},{.kind=MK_MNA_L,.p=1,.value=2},
        {.kind=MK_MNA_R,.p=2,.value=3},{.kind=MK_MNA_L,.p=2,.value=1},
        {.kind=MK_MNA_MUTUAL,.ctrl=1,.other=3,.value=-0.5}};
    const double init[] = {0,1,0,-2,0};
    rc = mk_mna_init(&s,2,coil,5,MK_MNA_FIXED);
    if (!rc) rc = mk_mna_start(&s,0,NULL,init);
    if (!rc) rc = mk_mna_step(&s,0.03,MK_MNA_TRAP,NULL,0,NULL,&r);
    double a = rc ? 0 : s.current[1], b = rc ? 0 : s.current[3];
    CHECK(!rc && close_value(r.stored,a*a+0.5*b*b-0.5*a*b,3e-14) &&
          close_value(r.stored+r.loss,4,4e-14) && fabs(r.energy_error)<4e-14,
          "signed reciprocal coupling contributes one cross term to stored energy");
    mk_mna_free(&s);

    rc = mk_mna_init(&s,1,e,2,MK_MNA_FIXED);
    if (!rc) rc = mk_mna_start(&s,0,NULL,ic);
    if (!rc) rc = mk_mna_step(&s,0.25,MK_MNA_TRAP,NULL,1,NULL,&r);
    double vhalf = 1/1.125, vfinal = vhalf*vhalf;
    double heat = 0.125*(vhalf*vhalf+vfinal*vfinal);
    CHECK(!rc && close_value(s.x[0],vfinal,3e-15) && close_value(r.loss,heat,3e-15) &&
          close_value(r.energy_error,0.5*(vfinal*vfinal-1)+heat,3e-15) && r.energy_error < 0,
          "event work reports the energy removed by two backward-Euler half steps");
    mk_mna_free(&s);

    const mk_mna_element small[]={{.kind=MK_MNA_R,.p=1,.value=1},{.kind=MK_MNA_C,.p=1,.value=1e-208}};
    const double charged[]={0,1e101};
    rc=mk_mna_init(&s,1,small,2,MK_MNA_FIXED);
    if (!rc) rc=mk_mna_start(&s,0,NULL,charged);
    if (!rc) rc=mk_mna_step(&s,1e-208,MK_MNA_TRAP,NULL,0,NULL,&r);
    CHECK(!rc && close_value(s.x[0]/charged[1],1.0/3,1e-14),
          "a finite companion current survives an unrepresentable voltage divided by step");
    mk_mna_free(&s);
}

static void adaptive(void)
{
    const mk_mna_element e[] = {{.kind=MK_MNA_R,.p=1,.value=1},{.kind=MK_MNA_C,.p=1,.value=1}};
    const double ic[] = {0,1};
    int adaptive_ok = 1, floor_ok = 1, restored = 1;
    for (int method = MK_MNA_TRAP; method <= MK_MNA_BDF2; ++method) {
        mk_mna s = {0};
        mk_mna_opts o = mk_mna_defaults();
        o.rtol=2e-5; o.atol_v=1e-9; o.atol_i=1e-9;
        mk_mna_report r = {.used=43,.next=92};
        int rc = mk_mna_init(&s,1,e,2,MK_MNA_FIXED);
        if (!rc) rc = mk_mna_start(&s,0,NULL,ic);
        if (rc) { adaptive_ok=floor_ok=restored=0; mk_mna_free(&s); continue; }
        double snapshot[6];
        memcpy(snapshot,s.x,sizeof snapshot);
        o.hmin = 0.125;
        rc = mk_mna_step(&s,0.25,method,NULL,0,&o,&r);
        floor_ok &= rc == MK_MNA_TOL && r.used == 43 && r.next == 92;
        restored &= s.t==0 && s.hprev==0 && !memcmp(snapshot,s.x,sizeof snapshot);
        /* Run from fresh data so an incorrect refusal cannot mask the error controller. */
        rc = mk_mna_start(&s,0,NULL,ic);
        o.hmin=0;
        int shrank = 0, accepted = 0;
        double h = 0.25;
        while (!rc && s.t < 0.25 && accepted < 1000) {
            double ask = fmin(h,0.25-s.t);
            rc = mk_mna_step(&s,ask,method,NULL,0,&o,&r);
            if (rc) break;
            if (r.rejections > 0) shrank=1;
            if (!(r.used>0 && r.used<=ask && r.error<=1 && r.next>=r.used)) adaptive_ok=0;
            h=r.next; ++accepted;
        }
        adaptive_ok &= !rc && s.t==0.25 && accepted>1 && shrank && fabs(s.x[0]-exp(-0.25))<2e-5;
        mk_mna_free(&s);
    }
    CHECK(adaptive_ok,"both adaptive methods reduce the step and reach the requested accuracy");
    CHECK(floor_ok,"a minimum step above the error limit refuses without writing the report");
    CHECK(restored,"rejected adaptive trials preserve the accepted time and storage history");

    mk_mna s = {0};
    mk_mna_report r = {0};
    int rc = mk_mna_init(&s,1,e,2,MK_MNA_DENSE);
    if (!rc) rc = mk_mna_start(&s,0,NULL,ic);
    if (!rc) rc = mk_mna_step(&s,0.02,MK_MNA_BDF2,NULL,0,NULL,&r);
    double first = rc ? 0 : s.x[0];
    if (!rc) rc = mk_mna_step(&s,0.10,MK_MNA_BDF2,NULL,0,NULL,&r);
    CHECK(!rc && close_value(first,1/1.02,2e-15) && close_value(s.x[0],first/1.10,3e-15),
          "a large increase in BDF2 step length restarts its history");
    mk_mna_free(&s);
}

static void switching(void)
{
    const mk_mna_element e[] = {
        {.kind=MK_MNA_V,.p=1,.value=1}, {.kind=MK_MNA_R,.p=1,.n=2,.value=1},
        {.kind=MK_MNA_R,.p=2,.value=1}, {.kind=MK_MNA_SWITCH,.p=2}
    };
    unsigned char sw[] = {0,0,0,0};
    mk_mna s={0};
    int rc=mk_mna_init(&s,2,e,4,MK_MNA_FIXED);
    if (!rc) rc=mk_mna_dc(&s,0,sw);
    if (!rc) rc=mk_mna_step(&s,0.125,MK_MNA_TRAP,sw,0,NULL,NULL);
    int open = !rc && s.x[1] == 0.5 && s.current[3] == 0;
    sw[3]=1;
    if (!rc) rc=mk_mna_step(&s,0.125,MK_MNA_TRAP,sw,0,NULL,NULL);
    CHECK(open && !rc && s.x[1]==0 && s.current[3]==1,
          "changing an ideal switch replaces a cached factor at the same coefficient");
    sw[3]=2;
    double t=s.t;
    rc=mk_mna_step(&s,0.125,MK_MNA_TRAP,sw,0,NULL,NULL);
    CHECK(rc==MK_MNA_INVALID && s.t==t,"a switch setting outside open and closed preserves the circuit");
    mk_mna_free(&s);
}

static double edge_supply(double t, void *ctx)
{
    const int broken = *(const int *)ctx;
    return broken && t > 0.0625 ? (double)NAN : 1;
}

static void sparse_branch_and_retry(void)
{
    int broken=0;
    const mk_mna_element e[] = {
        {.kind=MK_MNA_V,.p=1,.wave=edge_supply,.ctx=&broken},
        {.kind=MK_MNA_R,.p=1,.n=2,.value=2}, {.kind=MK_MNA_C,.p=2,.value=0.5}
    };
    const double initial[]={0,0,0};
    mk_mna s={0}, ref={0};
    mk_mna_report report={.stored=29};
    int rc=mk_mna_init(&s,2,e,3,MK_MNA_SPARSE);
    if (!rc) rc=mk_mna_start(&s,0,NULL,initial);
    if (!rc) rc=mk_mna_init(&ref,2,e,3,MK_MNA_DENSE);
    if (!rc) rc=mk_mna_start(&ref,0,NULL,initial);
    double snapshot[11];
    if (!rc) memcpy(snapshot,s.x,sizeof snapshot);
    broken=1;
    int refused=rc ? rc : mk_mna_step(&s,0.125,MK_MNA_TRAP,NULL,1,NULL,&report);
    int intact=!rc && refused==MK_MNA_RANGE && s.t==0 && s.hprev==0 && report.stored==29 &&
        memcmp(snapshot,s.x,sizeof snapshot)==0;
    broken=0;
    if (!rc) rc=mk_mna_step(&s,0.125,MK_MNA_TRAP,NULL,1,NULL,&report);
    if (!rc) rc=mk_mna_step(&ref,0.125,MK_MNA_TRAP,NULL,1,NULL,NULL);
    double max_error=0;
    for (int k=0; !rc && k<s.n; ++k) max_error=fmax(max_error,fabs(s.x[k]-ref.x[k]));
    double exact=1-1/(1.0625*1.0625);
    CHECK(intact && !rc && close_value(s.x[1],exact,3e-13),
          "failure at the second event solve preserves the circuit for a retry");
    CHECK(!rc && max_error<3e-13 && close_value(s.current[2],(1-exact)/2,3e-13),
          "sparse voltage-source and storage rows reproduce the dense circuit");
    mk_mna_free(&s); mk_mna_free(&ref);
}

/* At 4097 nodes the CSR multiply and residual reductions exercise multiple
   deterministic row blocks. The raw solution hash is compared across threads. */
static void sparse_nodes(void)
{
    const int nodes=4097;
    mk_mna_element *e=calloc((size_t)2*nodes,sizeof *e);
    mk_mna s={0};
    int rc = e ? 0 : MK_MNA_MEMORY;
    for (int i=0; !rc && i<nodes; ++i) {
        e[2*i]=(mk_mna_element){.kind=MK_MNA_R,.p=i+1,.value=(i%7)+1};
        e[2*i+1]=(mk_mna_element){.kind=MK_MNA_I,.n=i+1,.value=(i%13)-6};
    }
    if (!rc) rc=mk_mna_init(&s,nodes,e,2*nodes,MK_MNA_SPARSE);
    if (!rc) rc=mk_mna_dc(&s,0,NULL);
    int good=!rc;
    double error2=0, reference2=0;
    uint64_t hash=UINT64_C(14695981039346656037);
    for (int i=0; !rc && i<nodes; ++i) {
        double reference=e[2*i].value*e[2*i+1].value, d=s.x[i]-reference;
        error2 += d*d; reference2 += reference*reference;
        uint64_t word;
        memcpy(&word,&s.x[i],sizeof word);
        hash=(hash^word)*UINT64_C(1099511628211);
    }
    /* Row scaling gives the identity here, so the solver's relative residual
       target is the relative 2-norm error in the voltages. */
    good &= reference2>0 && sqrt(error2/reference2)<=1.01e-13;
    CHECK(good,"sparse current-driven nodes agree with their independent resistor voltages");
    printf("BITS  sparse circuit %016llx\n",(unsigned long long)hash);
    mk_mna_free(&s); free(e);
}

/* Currents far below and potentials far above the unit scale. The exact diode voltages: the closed form of a
   current-driven junction, and a bisection on the voltage across it. */
static void scales(void)
{
    const double vt=0.02585;
    double worst=0;
    mk_mna s={0};
    int rc=0;
    for (int q=9; q<=18; ++q) {
        const double drive=pow(10,-q);
        const mk_mna_element e[]={{.kind=MK_MNA_I,.n=1,.value=drive},{.kind=MK_MNA_DIODE,.p=1,.value=drive/100,.scale=vt}};
        rc|=mk_mna_init(&s,1,e,2,MK_MNA_DENSE);
        rc|=mk_mna_dc(&s,0,NULL);
        worst=fmax(worst,rc ? 1 : fabs(s.x[0]/(vt*log1p(100))-1));
        mk_mna_free(&s);
    }
    CHECK(!rc && worst<1e-11,"a junction driven by 1e-9 to 1e-18 A takes its voltage (worst relative error %.1e)",worst);

    int refused=0;
    double far=0;
    for (int k=0; k<20; ++k) for (int backend=MK_MNA_DENSE; backend<=MK_MNA_SPARSE; backend+=MK_MNA_SPARSE) {
        const double v=0.5+0.13*k, r=100*(1+k), common=1e5;
        const mk_mna_element e[]={{.kind=MK_MNA_V,.p=1,.value=common},{.kind=MK_MNA_V,.p=2,.n=1,.value=v},
            {.kind=MK_MNA_R,.p=2,.n=3,.value=r},{.kind=MK_MNA_DIODE,.p=3,.n=1,.value=1e-12,.scale=vt}};
        rc=mk_mna_init(&s,3,e,4,backend);
        if (!rc) rc=mk_mna_dc(&s,0,NULL);
        double lo=0, hi=v;
        for (int i=0; i<100; ++i) {
            const double m=0.5*(lo+hi);
            if (1e-12*expm1(m/vt) > (v-m)/r) hi=m; else lo=m;
        }
        if (rc) ++refused; else far=fmax(far,fabs(s.x[2]-s.x[0]-lo));
        mk_mna_free(&s);
    }
    CHECK(!refused && far<1e-9,"a junction floating at 100 kV is solved to the rounding of its potentials (%d refused, %.1e V)",refused,far);
}

/* Dependent equations have no answer to give: gains whose product is 1, an island only a control terminal sees,
   coils coupled to within rounding of completely. */
static void dependent(void)
{
    mk_mna s={0};
    int accepted=0, acac=0, kept=1;
    for (int k=1; k<60; ++k) {
        const mk_mna_element e[]={{.kind=MK_MNA_VCVS,.p=1,.cp=2,.value=k/7.0},{.kind=MK_MNA_VCVS,.p=2,.cp=1,.value=7.0/k},
            {.kind=MK_MNA_R,.p=1,.value=3},{.kind=MK_MNA_R,.p=2,.value=5},{.kind=MK_MNA_V,.p=3,.value=1},{.kind=MK_MNA_R,.p=3,.value=1}};
        const double complex exc[6]={0,0,0,0,1,0};
        double complex out[6]={7};
        int rc=mk_mna_init(&s,3,e,6,MK_MNA_DENSE);
        acac += !rc && mk_mna_ac(&s,10,exc,out)!=MK_MNA_SINGULAR;
        kept &= out[0]==7;
        accepted += !rc && mk_mna_dc(&s,0,NULL)!=MK_MNA_SINGULAR;
        mk_mna_free(&s);
        rc=mk_mna_init(&s,3,e,6,MK_MNA_SPARSE);
        accepted += !rc && mk_mna_dc(&s,0,NULL)!=MK_MNA_SINGULAR;
        mk_mna_free(&s);
    }
    CHECK(acac==0 && kept,"two sources that set each other with gains k/7 and 7/k are refused in AC (%d of 59 accepted)",acac);
    const mk_mna_element e[]={{.kind=MK_MNA_V,.p=1,.value=1},{.kind=MK_MNA_R,.p=1,.value=1},{.kind=MK_MNA_R,.p=2,.n=3,.value=2},
        {.kind=MK_MNA_VCCS,.p=2,.n=3,.cp=1,.cn=2,.value=0.5}};
    for (int backend=MK_MNA_DENSE; backend<=MK_MNA_SPARSE; ++backend) {
        int rc=mk_mna_init(&s,3,e,4,backend);
        accepted += !rc && mk_mna_dc(&s,0,NULL)!=MK_MNA_SINGULAR;
        mk_mna_free(&s);
    }
    CHECK(accepted==0,"dependent equations with a solution are refused by the dense and the sparse solve (%d accepted)",accepted);
    int ideal=0, close=0;
    for (int k=1; k<100; ++k) {
        const double a=0.37*k, b=1.0/k+0.11;
        mk_mna_element c[]={{.kind=MK_MNA_L,.p=1,.value=a},{.kind=MK_MNA_L,.p=2,.value=b},
            {.kind=MK_MNA_MUTUAL,.ctrl=0,.other=1,.value=sqrt(a*b)}};
        ideal += mk_mna_init(&s,2,c,3,MK_MNA_DENSE)==0;
        mk_mna_free(&s);
        c[2].value*=1-1e-9;
        close += mk_mna_init(&s,2,c,3,MK_MNA_DENSE)==0;
        mk_mna_free(&s);
    }
    CHECK(ideal==0 && close==99,"coils coupled completely, to rounding, are refused (%d accepted); 1e-9 short of it taken (%d of 99)",ideal,close);
}

/* A source, a coil's short and a controlled source in one loop: no voltages fit, and the last pivot is rounding. */
static void contradictory(void)
{
    mk_mna s={0};
    int accepted=0;
    for (int k=0; k<400; ++k) {
        const mk_mna_element e[]={{.kind=MK_MNA_R,.p=1,.value=50*(k+3)},{.kind=MK_MNA_V,.p=2,.n=1,.value=6},{.kind=MK_MNA_L,.p=1,.n=3,.value=0.004},
            {.kind=MK_MNA_CCCS,.p=3,.ctrl=1,.value=0.1+k/500.0},{.kind=MK_MNA_VCVS,.p=3,.n=2,.cp=1,.cn=2,.value=0.5-k%37/37.0}};
        int rc=mk_mna_init(&s,3,e,5,k%2 ? MK_MNA_FIXED : MK_MNA_DENSE);
        accepted += !rc && mk_mna_dc(&s,0,NULL)!=MK_MNA_SINGULAR;
        mk_mna_free(&s);
    }
    CHECK(accepted==0,"a loop of fixed voltages through a controlled source that cannot hold is refused by the dense solve (%d of 400 accepted)",accepted);
}

/* Two equal rows: the sparse test's right side must not ask both for the same value. */
static void equal_rows(void)
{
    mk_mna s={0};
    int accepted=0;
    for (int k=0; k<20; ++k) { /* the k supplies between put the second row elsewhere */
        mk_mna_element e[45]={{.kind=MK_MNA_V,.p=1,.value=1},{.kind=MK_MNA_VCVS,.p=2,.cp=1,.value=1},
            {.kind=MK_MNA_R,.p=2,.n=3,.value=50},{.kind=MK_MNA_R,.p=3,.value=100}};
        int n=4;
        for (int i=0; i<k; ++i) {
            e[n++]=(mk_mna_element){.kind=MK_MNA_V,.p=4+i,.value=i};
            e[n++]=(mk_mna_element){.kind=MK_MNA_R,.p=4+i,.n=3,.value=100+i};
        }
        e[n++]=(mk_mna_element){.kind=MK_MNA_VCVS,.p=2,.cp=1,.value=1};
        int rc=mk_mna_init(&s,3+k,e,n,MK_MNA_SPARSE);
        accepted += !rc && mk_mna_dc(&s,0,NULL)!=MK_MNA_SINGULAR;
        mk_mna_free(&s);
    }
    CHECK(accepted==0,"two equal followers on one node, whose currents nothing sets, are refused by the sparse solve (%d of 20 accepted)",accepted);
}

static double mains(double t, void *ctx)
{
    (void)ctx;
    return 10*sin(377*t);
}

/* Junctions between their charging pulses: each step of a supply, the secondary held by one 1e9 ohm leak; and a junction
   with a capacitor alone, whose slope is far under the 1 of the capacitor's current in the same row. */
static void blocking(void)
{
    const double vt=0.0388;
    int refused=0;
    double apart=0;
    mk_mna s={0};
    for (int q=0; q<4; ++q) {
        const double is=(const double[]){1e-9,1e-12,1e-14,1e-16}[q];
        const mk_mna_element e[]={{.kind=MK_MNA_V,.p=1,.n=2,.wave=mains},{.kind=MK_MNA_DIODE,.p=1,.n=3,.value=is,.scale=vt},
            {.kind=MK_MNA_DIODE,.p=2,.n=3,.value=is,.scale=vt},{.kind=MK_MNA_DIODE,.p=0,.n=1,.value=is,.scale=vt},
            {.kind=MK_MNA_DIODE,.p=0,.n=2,.value=is,.scale=vt},{.kind=MK_MNA_R,.p=3,.value=1000},
            {.kind=MK_MNA_C,.p=3,.value=1e-4},{.kind=MK_MNA_R,.p=1,.value=1e9}};
        double end[2]={0,0};
        for (int fine=0; fine<2; ++fine) {
            int rc=mk_mna_init(&s,3,e,8,MK_MNA_DENSE);
            if (!rc) rc=mk_mna_dc(&s,0,NULL);
            for (int k=0; !rc && k<2500<<fine; ++k) rc=mk_mna_step(&s,2e-5/(1<<fine),MK_MNA_TRAP,NULL,0,NULL,NULL);
            refused += rc!=0;
            end[fine]=rc ? 0 : s.x[2];
            mk_mna_free(&s);
        }
        apart=fmax(apart,fabs(end[0]-end[1]));
    }
    CHECK(refused==0 && apart<1e-3,"a bridge and its capacitor take every step of three periods (%d of 8 runs refused, 10 and 20 us apart %.1e V)",
          refused,apart);
    int alone=0;
    double far=0;
    for (int q=12; q<=30; ++q) {
        const double is=pow(10,-q);
        const mk_mna_element e[]={{.kind=MK_MNA_DIODE,.p=1,.value=is,.scale=vt},{.kind=MK_MNA_C,.p=1,.value=1e-6},
            {.kind=MK_MNA_V,.p=2,.value=0.3},{.kind=MK_MNA_DIODE,.p=2,.n=3,.value=is,.scale=vt},{.kind=MK_MNA_C,.p=3,.value=1e-6}};
        int rc=mk_mna_init(&s,3,e,5,MK_MNA_DENSE);
        if (!rc) rc=mk_mna_dc(&s,0,NULL);
        if (rc) ++alone; else far=fmax(far,fmax(fabs(s.x[0]),fabs(s.x[2]-0.3)));
        mk_mna_free(&s);
    }
    CHECK(alone==0 && far<1e-6,"a junction of 1e-12 to 1e-30 A with only a capacitor beside it has its bias (%d of 19 refused, %.1e V)",alone,far);
}

/* A constant current through a resistor and n equal junctions, from rest: V = I R + n vt ln(1 + I/Is) */
static void driven(void)
{
    const double vt=0.05;
    int refused=0, cases=0;
    double worst=0;
    mk_mna s={0};
    for (int q=9; q<=27; q+=3) for (int a=-4; a<=1; ++a) for (int n=1; n<=7; n+=3) for (int cap=0; cap<2; ++cap) {
        const double is=pow(10,-q), drive=pow(10,a), ohms=1/drive;
        mk_mna_element e[10]={{.kind=MK_MNA_I,.n=1,.value=drive},{.kind=MK_MNA_R,.p=1,.n=2,.value=ohms}};
        int m=2;
        for (int i=0; i<n; ++i) e[m++]=(mk_mna_element){.kind=MK_MNA_DIODE,.p=2+i,.n=i==n-1 ? 0 : 3+i,.value=is,.scale=vt};
        if (cap) e[m++]=(mk_mna_element){.kind=MK_MNA_C,.p=1,.value=1e-6};
        int rc=mk_mna_init(&s,1+n,e,m,MK_MNA_DENSE);
        if (!rc) rc=mk_mna_dc(&s,0,NULL);
        const double v=1+n*vt*log1p(drive/is);
        ++cases;
        if (rc) ++refused; else worst=fmax(worst,fabs(s.x[0]/v-1));
        mk_mna_free(&s);
    }
    CHECK(refused==0 && worst<1e-10,"a constant current finds the voltage of 1 to 7 junctions in series (%d of %d refused, worst %.1e)",
          refused,cases,worst);
}

int main(void)
{
    scales(); dependent(); contradictory(); equal_rows(); blocking(); driven();
    controlled(); bias_and_ac(); topology(); storage_and_work(); adaptive(); switching(); sparse_branch_and_retry(); sparse_nodes();
    mna_responses();
    return wrong;
}
