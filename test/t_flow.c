/* All geometries, properties, openings and pump points are MADE UP fixtures.
   Chart readings and the independently tabulated sonic ratios are cited below. */
#include "../include/mk_flow.h"
#include "t.h"

static int flow_pipe_near(double a, double b, double tol)
{
    return isfinite(a) && isfinite(b) && fabs(a-b) <= tol*fmax(fabs(a),fabs(b));
}

static void pipe_curve_rows(void)
{
    /* Geometry and state below are MADE UP. Chart bands are visual readings of
       White's Moody diagram (Clifford et al., 2010, p. 26, Fig. 1.25). */
    double f = 0, df = 0, q = 0, g = 0, dp = 0, slope = 0;
    int ok = !mk_flow_friction(1200,0.01,&f,&df) && flow_pipe_near(f,64.0/1200,1e-14) &&
             flow_pipe_near(df,-64.0/(1200*1200),1e-14);
    CHECK(ok,"laminar friction is 64/Re with its signed derivative");
    const double chart[][4] = {{1e5,0,0.0180,0.0006},{1e6,0.01,0.038,0.001},{1e7,0.001,0.0197,0.0005}};
    ok = 1;
    for (int j = 0; j < 3; ++j) {
        if (mk_flow_friction(chart[j][0],chart[j][1],&f,&df) || fabs(f-chart[j][2]) > chart[j][3]) ok = 0;
    }
    CHECK(ok,"three smooth and rough Moody chart readings fall within the plotted bands");
    /* At x = 6, roughness can be chosen to make the Colebrook residual exactly zero in real arithmetic. */
    double re = 1e6, rough = 3.7*(1e-3-2.51*6/re), expected = 1.0/36;
    double tangent = -2*expected*(2.51/re)/(0.5*log(10.0)*1e-3+2.51/re)/re;
    CHECK(!mk_flow_friction(re,rough,&f,&df) && flow_pipe_near(f,expected,1e-13) && flow_pipe_near(df,tangent,1e-12),
          "a constructed Colebrook root and its implicit derivative agree");
    re = 2725; /* one quarter of the way from 2300 to 4000 */
    rough = 3.7*(pow(10.0,-2.25)-2.51*4.5/re);
    expected = (1-0.15625)*64/re+0.15625/(4.5*4.5);
    double up = 0, down = 0, grad = 0;
    ok = !mk_flow_friction(re,rough,&f,&df) && flow_pipe_near(f,expected,1e-13) &&
         !mk_flow_friction(re+0.01,rough,&up,&grad) && !mk_flow_friction(re-0.01,rough,&down,&grad) &&
         flow_pipe_near(df,(up-down)/0.02,2e-8);
    const double ends[2] = {2300,4000};
    for (int j = 0; j < 2; ++j) {
        if (mk_flow_friction(ends[j]-1e-5,rough,&f,&df) || mk_flow_friction(ends[j]+1e-5,rough,&up,&grad) ||
            !flow_pipe_near(f,up,2e-8) || !flow_pipe_near(df,grad,5e-6)) ok = 0;
    }
    CHECK(ok,"the transition interpolates the two laws and joins their derivatives at both ends");

    mk_flow_pipe p = {.length=2,.area=0.005,.diameter=0.05,.roughness=0.00005,.loss=0,.density=1000,.viscosity=0.001};
    double resistance = 32*p.viscosity*p.length/(p.density*p.area*p.diameter*p.diameter);
    CHECK(!mk_flow_pipe_drop(&p,0,&dp,&slope) && dp == 0 && flow_pipe_near(slope,resistance,1e-14) &&
          !mk_flow_pipe_rate(&p,0,&q,&g) && q == 0 && flow_pipe_near(g,1/resistance,1e-14),
          "pipe conductance at rest is the reciprocal of its finite laminar resistance");
    double bare = 0, fitted = 0, fitted_slope = 0;
    ok = !mk_flow_pipe_drop(&p,0.03,&bare,&slope);
    p.loss = 2.475; /* Crane TP-410 corrected Example 7-3: 150*0.0165. */
    ok = ok && !mk_flow_pipe_drop(&p,0.03,&fitted,&fitted_slope);
    double speed = 0.03/(p.density*p.area), extra = p.loss*(0.5*p.density*speed*speed);
    CHECK(ok && flow_pipe_near(fitted-bare,extra,1e-13) && flow_pipe_near(fitted_slope-slope,2*extra/0.03,1e-13),
          "the Crane equivalent fitting adds K times the inlet velocity head and its derivative");
    CHECK(!mk_flow_pipe_drop(&p,-0.03,&dp,&slope) && flow_pipe_near(dp,-fitted,1e-14) &&
          flow_pipe_near(slope,fitted_slope,1e-14),"reversing pipe flow reverses its loss and preserves its tangent");
    const double samples[] = {1e-8,100,2300,2725,3999,4000,50000,1e7};
    ok = 1;
    for (int k = 0; k < 2; ++k) {
        p.loss = k ? 2.475 : 0;
        for (int j = 0; j < 8; ++j) {
            double want = samples[j]*p.area*p.viscosity/p.diameter;
            if (j%2) want = -want;
            if (mk_flow_pipe_drop(&p,want,&dp,&slope) || mk_flow_pipe_rate(&p,dp,&q,&g) ||
                !flow_pipe_near(q,want,5e-13) || !flow_pipe_near(g,1/slope,5e-13)) ok = 0;
        }
    }
    CHECK(ok,"inverting pipe loss returns the flow and reciprocal tangent across regimes with and without fittings");

    const double m[] = {-1,0,2,5}, rises[] = {21,15,7,1}, bad[] = {21,15,16,1};
    mk_flow_curve c = {4,m,rises};
    ok = !mk_flow_curve_rate(&c,-19.5,&q,&g) && q == -0.75 && flow_pipe_near(g,1.0/6,1e-14) &&
         !mk_flow_curve_rate(&c,-7,&q,&g) && q == 2 && g == 0.5 &&
         !mk_flow_curve_rate(&c,-27,&q,&g) && q == -2 && !mk_flow_curve_rate(&c,3,&q,&g) && q == 7;
    CHECK(ok,"pump and fan curves give signed delivery, the right knot slope and both end continuations");
    q = 91; g = 92; c.rise = bad; p.viscosity = (double)NAN;
    CHECK(!mk_flow_curve_valid_(&c) && mk_flow_curve_rate(&c,-20,&q,&g) && !mk_flow_pipe_valid_(&p) &&
          mk_flow_pipe_drop(&p,1,&q,&g) && mk_flow_pipe_rate(&p,2,&q,&g) &&
          mk_flow_friction(0,0,&q,&g) && mk_flow_friction(5000,3.7,&q,&g) && q == 91 && g == 92,
          "malformed curve points, pipe properties and friction arguments preserve both outputs");
}

static int near(double got, double want, double rel, double absolute)
{
    return isfinite(got) && fabs(got-want) <= absolute+rel*fabs(want);
}

static mk_flow_orifice liquid(void)
{
    return (mk_flow_orifice){.medium=MK_FLOW_LIQUID,.reference=100000,.area=0.0002,.cd=0.8,.opening=0.6,
                             .density=990,.vapor=3000,.linear_drop=80,.onset_pn=0.45,.onset_np=0.35};
}
static mk_flow_orifice gas(void)
{
    return (mk_flow_orifice){.medium=MK_FLOW_GAS,.reference=110000,.area=0.0002,.cd=0.85,.opening=0.75,
                             .gamma=1.4,.gas_constant=287,.temperature=300,.linear_fraction=0.001};
}

/* Independent nozzle reference: infer Mach from the stagnation/static
   pressure ratio, then multiply static density by local sonic speed and Mach. */
static double nozzle(const mk_flow_orifice *o, double high, double low)
{
    double g = o->gamma, mach2 = low > 0 ? 2/(g-1)*(pow(high/low,(g-1)/g)-1) : 1;
    mach2 = fmin(1,mach2);
    double tfrac = 1/(1+0.5*(g-1)*mach2);
    double rho = high/(o->gas_constant*o->temperature)*pow(tfrac,1/(g-1));
    return o->cd*o->area*o->opening*rho*sqrt(mach2*g*o->gas_constant*o->temperature*tfrac);
}
static int partials(const mk_flow_orifice *o, double p, double n, double step, double tol)
{
    mk_flow_rate base, pl, pr, nl, nr;
    if (mk_flow_orifice_rate(o,p,n,&base) || mk_flow_orifice_rate(o,p-step,n,&pl) ||
        mk_flow_orifice_rate(o,p+step,n,&pr) || mk_flow_orifice_rate(o,p,n-step,&nl) ||
        mk_flow_orifice_rate(o,p,n+step,&nr)) return 0;
    return near(base.dmass_dp,(pr.mass-pl.mass)/(2*step),tol,1e-15) &&
           near(base.dmass_dn,(nr.mass-nl.mass)/(2*step),tol,1e-15);
}

static void restrictions(void)
{
    mk_flow_orifice l = liquid(), o = gas();
    mk_flow_rate r, s;
    double want = l.cd*l.area*l.opening*sqrt(2*l.density*70000);
    int ok = !mk_flow_orifice_rate(&l,160000,90000,&r) && !mk_flow_orifice_rate(&l,90000,160000,&s);
    CHECK(ok && near(r.mass,want,2e-15,0) && r.mass == -s.mass &&
          near(r.dmass_dp,want/(2*70000),2e-15,0) && r.dmass_dn == -r.dmass_dp,
          "a liquid restriction converts both signs of Bernoulli flow to kg/s");
    CHECK(partials(&l,110000,110000,0.002,1e-7) && partials(&l,110025,110000,0.002,1e-7) &&
          partials(&l,110080,110000,0.002,2e-5),"the liquid tangent is finite at rest and joins the outer loss law");
    l.opening *= 0.5;
    ok = !mk_flow_orifice_rate(&l,160000,90000,&r) && near(r.mass,0.5*want,2e-15,0);
    l.opening = 0;
    CHECK(ok && !mk_flow_orifice_rate(&l,160000,90000,&s) && s.mass == 0 &&
          s.dmass_dp == 0 && s.dmass_dn == 0 && !s.vapor,"half area halves delivery and a shut valve has zero conductance");
    l = liquid();
    const double fwd = 200000-(200000-l.vapor)*l.onset_pn, rev = 200000-(200000-l.vapor)*l.onset_np;
    CHECK(fwd-1 > l.vapor && rev-1 > l.vapor && !mk_flow_orifice_rate(&l,200000,fwd+1,&r) && !r.vapor &&
          !mk_flow_orifice_rate(&l,200000,fwd-1,&r) && r.vapor &&
          !mk_flow_orifice_rate(&l,rev+1,200000,&s) && !s.vapor &&
          !mk_flow_orifice_rate(&l,rev-1,200000,&s) && s.vapor,
          "the measured onset ratio in each direction detects local vapor before outlet flashing");

    /* NACA Report 1135, p. 633, Table II, Mach 1 and gamma=7/5. */
    const double high = 200000;
    const double flux = o.cd*o.area*o.opening*high/sqrt(o.gas_constant*o.temperature);
    /* Each printed density/temperature ratio is rounded to four decimals. */
    double lower = flux*(0.6339-0.00005)*sqrt(o.gamma*(0.8333-0.00005));
    double upper = flux*(0.6339+0.00005)*sqrt(o.gamma*(0.8333+0.00005));
    ok = !mk_flow_orifice_rate(&o,high,0.5282*high,&r) && r.choked && lower <= r.mass && r.mass <= upper;
    CHECK(ok && !mk_flow_orifice_rate(&o,high,0.5284*high,&s) && !s.choked &&
          !mk_flow_orifice_rate(&o,high,0,&s) && s.choked && s.mass == r.mass && s.dmass_dn == 0,
          "the tabulated sonic ratios predict mass flow and the plateau extends down to vacuum");
    const double low = 0.75*high;
    CHECK(!mk_flow_orifice_rate(&o,high,low,&r) && !r.choked && near(r.mass,nozzle(&o,high,low),5e-15,0) &&
          !mk_flow_orifice_rate(&o,low,high,&s) && s.mass == -r.mass &&
          s.dmass_dp == -r.dmass_dn && s.dmass_dn == -r.dmass_dp,
          "subsonic flow equals density times exit speed and reverses with the upstream side");
    CHECK(partials(&o,high,low,0.2,3e-8) && partials(&o,low,high,0.2,3e-8) &&
          partials(&o,2*high,low,0.2,3e-8),"both gas pressure derivatives match independent perturbations before and after choking");
    CHECK(partials(&o,high,high,0.001,2e-7) && partials(&o,high,high-50,0.002,2e-7) &&
          partials(&o,high,high*(1-o.linear_fraction),0.001,1e-5),
          "the low-drop gas law and its two pressure tangents join continuously through rest");
}

/* Pressure loss per kg/s in one metre of round laminar pipe. */
static double unit_resistance(const mk_flow_pipe *p)
{
    return 128*p->viscosity/(T_PI*p->density*pow(p->diameter,4));
}
static mk_flow_pipe tube(double length)
{
    return (mk_flow_pipe){.length=length,.area=T_PI*0.02*0.02/4,.diameter=0.02,.density=1000,.viscosity=0.02};
}
static void pipe_networks(void)
{
    mk_flow_pipe a = tube(2), b = tube(3), c = tube(6);
    const double r1 = unit_resistance(&a);
    mk_mna_element e[4] = {{.kind=MK_MNA_V,.p=1,.value=360}};
    int rc = mk_flow_pipe_element(e+1,1,2,&a);
    if (!rc) rc = mk_flow_pipe_element(e+2,2,0,&b);
    if (!rc) rc = mk_flow_pipe_element(e+3,2,0,&c);
    mk_mna s = {0};
    if (!rc) rc = mk_mna_init(&s,2,e,3,MK_MNA_DENSE);
    if (!rc) rc = mk_mna_dc(&s,0,NULL);
    CHECK(!rc && near(s.x[1],216,1e-12,0) && near(s.current[1],360/(5*r1),2e-12,0) &&
          near(s.current[2],s.current[1],2e-12,0),"two pipes in series carry the hand-calculated rate and divide the pressure");
    mk_mna_free(&s);
    rc = mk_mna_init(&s,2,e,4,MK_MNA_DENSE);
    if (!rc) rc = mk_mna_dc(&s,0,NULL);
    CHECK(!rc && near(s.x[1],180,1e-12,0) && near(s.current[1],360/(4*r1),2e-12,0) &&
          near(s.current[2],2*s.current[3],2e-12,0) && near(s.current[0],-s.current[1],2e-12,0),
          "parallel branches split delivery two to one with the predicted return pressure");
    mk_mna_free(&s);

    const double mass[] = {0,0.05,0.1}, rise[] = {1000,400,0};
    mk_flow_curve pump = {3,mass,rise};
    a.loss = 2.475;
    double linear = a.length*r1+12000, quadratic = a.loss/(2*a.density*a.area*a.area);
    double q = 2000/(linear+sqrt(linear*linear+4000*quadratic));
    rc = mk_flow_pump_element(e,0,1,&pump);
    if (!rc) rc = mk_flow_pipe_element(e+1,1,0,&a);
    if (!rc) rc = mk_mna_init(&s,1,e,2,MK_MNA_FIXED);
    if (!rc) rc = mk_mna_dc(&s,0,NULL);
    CHECK(!rc && q < mass[1] && near(s.current[0],q,2e-12,0) && near(s.current[1],q,2e-12,0) &&
          near(s.x[0],1000-12000*q,2e-12,0),"the pump intersects the pipe and fitting loss at the positive quadratic root");
    mk_mna_free(&s);
}

/* The outlet area gives 150 kPa between two restrictions when the supplies are
   200 and 50 kPa absolute. One restriction is subsonic and the other choked. */
static int gas_network(int backend, double reference, double out[4])
{
    mk_flow_orifice a = gas(), b = gas();
    a.reference = b.reference = reference;
    const double high = 200000, mid = 150000, low = 50000;
    b.area *= nozzle(&a,high,mid)/nozzle(&b,mid,low);
    mk_mna_element e[4] = {{.kind=MK_MNA_V,.p=1,.value=high-reference},
                           {.kind=MK_MNA_V,.p=3,.value=low-reference}};
    mk_mna_port port[2];
    int rc = mk_flow_orifice_element(e+2,1,2,&a,port);
    if (!rc) rc = mk_flow_orifice_element(e+3,2,3,&b,port+1);
    mk_mna s = {0};
    if (!rc) rc = mk_mna_init(&s,3,e,4,backend);
    if (!rc) rc = mk_mna_dc(&s,0,NULL);
    const double complex excite[4] = {1,0,0,0};
    double complex signal[5];
    if (!rc) rc = mk_mna_ac(&s,0,excite,signal);
    if (!rc) {
        out[0] = reference+s.x[1]; out[1] = s.current[2]; out[2] = s.current[3]; out[3] = creal(signal[1]);
    }
    mk_mna_free(&s); return rc;
}

static void gas_network_rows(void)
{
    mk_flow_orifice a = gas(), b = gas();
    const double high = 200000, mid = 150000, low = 50000, h = 0.5;
    double target = nozzle(&a,high,mid);
    b.area *= target/nozzle(&b,mid,low);
    double inlet_high = (nozzle(&a,high+h,mid)-nozzle(&a,high-h,mid))/(2*h);
    double inlet_low = (nozzle(&a,high,mid+h)-nozzle(&a,high,mid-h))/(2*h);
    double outlet_high = (nozzle(&b,mid+h,low)-nozzle(&b,mid-h,low))/(2*h);
    double gain = inlet_high/(outlet_high-inlet_low);
    int values = 1, tangents = 1;
    for (int backend = MK_MNA_DENSE; backend <= MK_MNA_SPARSE; ++backend) {
        for (int j = 0; j < 2; ++j) {
            double got[4] = {(double)NAN,(double)NAN,(double)NAN,(double)NAN};
            if (gas_network(backend,j ? 170000 : 100000,got)) { values = tangents = 0; continue; }
            if (!near(got[0],mid,2e-12,0) || !near(got[1],target,2e-12,0) ||
                !near(got[2],target,2e-12,0)) values = 0;
            if (!near(got[3],gain,1e-8,0)) tangents = 0;
        }
    }
    CHECK(values,"two internal gas ports conserve mass at the predicted absolute pressure in both gauge systems and all backends");
    CHECK(tangents,"the small-signal pressure gain uses separate inlet and outlet derivatives at the solved flow");
}

static int bad_partial(double p, double n, double t, void *ctx, double *m, double *gp, double *gn)
{
    (void)t; (void)ctx;
    *m = p-n; *gp = 1; *gn = (double)NAN; return 0;
}
static void refusals(void)
{
    mk_flow_orifice o = gas();
    mk_flow_rate r = {.mass=17,.dmass_dp=23,.dmass_dn=31,.vapor=1};
    int rc = mk_flow_orifice_rate(&o,200000,-1,&r);
    CHECK(rc && r.mass == 17 && r.dmass_dp == 23 && r.dmass_dn == 31 && r.vapor == 1,
          "negative absolute pressure is refused without replacing the previous flow result");
    mk_mna_port descriptor = {.law=bad_partial,.ctx=&o};
    mk_mna_element e = {.kind=MK_MNA_I,.n=4,.value=73};
    o.opening = 1.25;
    rc = mk_flow_orifice_element(&e,1,0,&o,&descriptor);
    CHECK(rc == MK_MNA_INVALID && e.kind == MK_MNA_I && e.n == 4 && e.value == 73 &&
          descriptor.law == bad_partial && descriptor.ctx == &o,"an invalid opening preserves the element and its callback descriptor");
    e = (mk_mna_element){.kind=MK_MNA_PORT,.p=1,.ctx=&descriptor};
    mk_mna s = {0};
    rc = mk_mna_init(&s,1,&e,1,MK_MNA_DENSE);
    if (!rc) rc = mk_mna_dc(&s,2,NULL);
    int refused = rc == MK_MNA_RANGE && !s.ready && s.t == 0;
    descriptor.law = NULL;
    CHECK(refused && mk_mna_dc(&s,2,NULL) == MK_MNA_INVALID && !s.ready && s.t == 0,
          "a missing callback or a bad derivative on a grounded terminal refuses the port without accepting a bias");
    mk_mna_free(&s);
}

static void filling(void)
{
    mk_flow_orifice o = gas(); const double ref = o.reference;
    mk_mna_element e[3] = {{.kind=MK_MNA_V,.p=1,.value=220000-ref}};
    mk_mna_port port;
    int rc = mk_flow_orifice_element(e+1,1,2,&o,&port);
    if (!rc) rc = mk_flow_volume(e+2,2,1,320);
    mk_mna s = {0};
    if (!rc) rc = mk_mna_init(&s,2,e,3,MK_MNA_FIXED);
    const double ic[] = {0,0,80000-ref};
    if (!rc) rc = mk_mna_start(&s,0,NULL,ic);
    const double dt = 0.01, m = nozzle(&o,220000,80000);
    if (!rc) rc = mk_mna_step(&s,dt,MK_MNA_TRAP,NULL,0,NULL,NULL);
    CHECK(!rc && near(s.x[1]+ref,80000+dt*m*320*320,5e-14,0) && near(s.current[1],m,5e-14,0),
          "a choked valve fills a compliant volume by exactly the mass delivered during the step");
    int kept = 0;
    if (!rc) {
        double before[4], current[3], oldt = s.t, oldh = s.hprev;
        memcpy(before,s.x,sizeof before); memcpy(current,s.current,sizeof current);
        mk_mna_report report = {.used=41};
        o.opening = 1.1;
        rc = mk_mna_step(&s,dt,MK_MNA_TRAP,NULL,0,NULL,&report);
        kept = rc && s.t == oldt && s.hprev == oldh && report.used == 41 &&
               !memcmp(before,s.x,sizeof before) && !memcmp(current,s.current,sizeof current);
        o.opening = 0.75;
        if (mk_mna_step(&s,dt,MK_MNA_TRAP,NULL,0,NULL,NULL) ||
            !near(s.x[1]+ref,80000+2*dt*m*320*320,5e-14,0)) kept = 0;
    }
    CHECK(kept,"a refused valve update preserves time, state, rates and report and the corrected step resumes");
    mk_mna_free(&s);
}

/* Close the far end of a line that was carrying a uniform rate. The fixed-head
   inlet is node 0. The outlet owns half a cell volume. Project pressure onto
   sin(pi*x/(2L)) to time the fundamental through the dispersive wave front. */
static int hammer_period(int cells, double *period, double *quarter_pressure)
{
    enum { MAX_CELLS = 16 };
    if (cells < 1 || cells > MAX_CELLS) return -1;
    const double length = 12, area = 0.002, sound = 1200, flow = 0.16;
    const double dx = length/cells, dt = (4*length/sound)/192;
    mk_mna_element e[2*MAX_CELLS]; double ic[2*MAX_CELLS], weights[MAX_CELLS];
    int rc = 0;
    for (int k = 0; k < cells && !rc; ++k) {
        double w = k+1 == cells ? 0.5 : 1;
        rc = mk_flow_line(e+2*k,k,k+1,dx,area);
        if (!rc) rc = mk_flow_volume(e+2*k+1,k+1,w*area*dx,sound);
        ic[2*k] = flow; ic[2*k+1] = 0;
        weights[k] = w*sin(T_PI*(k+1)/(2*cells));
    }
    mk_mna s = {0};
    if (!rc) rc = mk_mna_init(&s,cells,e,2*cells,MK_MNA_FIXED);
    if (!rc) rc = mk_mna_start(&s,0,NULL,ic);
    double prev = 0, first = 0, span = 0, quarter = 0;
    for (int j = 1; j <= 384 && !rc; ++j) {
        rc = mk_mna_step(&s,dt,MK_MNA_TRAP,NULL,0,NULL,NULL);
        if (rc) break;
        if (j == 48) quarter = s.x[cells-1];
        double y = 0;
        for (int k = 0; k < cells; ++k) y += weights[k]*s.x[k];
        if (prev > 0 && y <= 0) {
            double cross = s.t-dt+dt*prev/(prev-y);
            if (first == 0) first = cross; else { span = cross-first; break; }
        }
        prev = y;
    }
    mk_mna_free(&s);
    if (rc || !(span > 0)) return -1;
    *period = span; *quarter_pressure = quarter; return 0;
}
static void hammer(void)
{
    double coarse, fine, pc, pf;
    const double exact = 4*12.0/1200;
    int ok = !hammer_period(4,&coarse,&pc) && !hammer_period(12,&fine,&pf);
    CHECK(ok && pc > 0 && pf > 0 && fabs(fine-exact) < fabs(coarse-exact)/4 &&
          near(fine,exact,0.001,0),"after valve closure the measured water-hammer period converges to four line transit times");
}

int main(void)
{
    pipe_curve_rows(); restrictions(); pipe_networks(); gas_network_rows();
    refusals(); filling(); hammer();
    return wrong;
}
