/* Steady and transient lumped flow networks. Pressure differences are in Pa,
   branch mass rates in kg/s, positive from p to n. Node 0 is the common
   reference pressure. Supply fluid properties at the operating state. */
#ifndef MK_FLOW_H
#define MK_FLOW_H
#include "mk_mna.h"
#include "mk_root.h"
#include "mk_vec.h"

/* Darcy-Weisbach with the Darcy friction factor. Diameter is the hydraulic
   diameter (m), roughness the absolute roughness (m), loss the sum of minor
   loss coefficients referred to area (m2). Density is kg/m3, viscosity Pa s.
   The 64/Re laminar law is exact for a round tube. */
typedef struct { double length, area, diameter, roughness, loss, density, viscosity; } mk_flow_pipe;
typedef struct { int count; const double *mass, *rise; } mk_flow_curve;

#if defined(MK_MUTATE) && MK_MUTATE == 3780
#define MK_FLOW_LAM_ 16 /* planted fault: use the Fanning factor in a Darcy loss */
#else
#define MK_FLOW_LAM_ 64
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3782
#define MK_FLOW_CW_ 2.0 /* planted fault: wrong viscous term in Colebrook */
#else
#define MK_FLOW_CW_ 2.51
#endif

/* With x = 1/sqrt(f), Colebrook is 10^(-x/2) = rough/(3.7D) + 2.51*x/Re.
   At prescribed head H = (D/mu)*sqrt(2*rho*|dp|), the same last term is
   (2.51/H)*sqrt(L/D + K*x*x). Both residuals decrease throughout x >= 0. */
typedef struct { double rough; long double visc, length, loss; } mk_flow_cw_;
static inline double mk_flow_cw_rough_(double relative)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3781
    (void)relative; return 0; /* planted fault: a rough pipe treated as smooth */
#else
    return relative/3.7;
#endif
}
static inline double mk_flow_cw_residual_(double x, void *ctx)
{
    const mk_flow_cw_ *c = ctx;
    long double xx = (long double)x;
    long double u = c->length ? sqrtl(c->length+c->loss*xx*xx) : xx;
    return (double)((long double)pow(10.0,-0.5*x) - (long double)c->rough - c->visc*u);
}

/* Re*df/dRe from implicit differentiation at the solved x. */
static inline void mk_flow_cw_factor_(double re, double relative, double x, double *f, double *rdf)
{
    double a = MK_FLOW_CW_/re, e = mk_flow_cw_rough_(relative) + a*x;
    *f = 1/(x*x);
#if defined(MK_MUTATE) && MK_MUTATE == 3784
    (void)e; *rdf = 0; /* planted fault: omit the turbulent friction gradient */
#else
    *rdf = -2*(*f)*(a/(0.5*log(10.0)*e+a));
#endif
}

static inline int mk_flow_factor_(double re, double relative, double *f, double *rdf)
{
    const double lam = MK_FLOW_LAM_/re;
    if (re <= 2300) { *f = lam; *rdf = -lam; return 0; }
    mk_flow_cw_ c = {.rough=mk_flow_cw_rough_(relative),.visc=(long double)(MK_FLOW_CW_/re)};
    mk_root_out z;
    if (mk_root_brent(mk_flow_cw_residual_,&c,0,2*log10(re),NULL,&z) || !(z.x > 0)) return -1;
    mk_flow_cw_factor_(re,relative,z.x,f,rdf);
    if (re < 4000) {
        /* MADE UP C1 transition between the developed laminar and turbulent laws. */
        double t = (re-2300)/1700, w = t*t*(3-2*t), dw = 6*t*(1-t)/1700;
#if defined(MK_MUTATE) && MK_MUTATE == 3783
        w = t; dw = 1.0/1700; /* planted fault: a corner at each transition endpoint */
#endif
        *rdf = (1-w)*(-lam) + w*(*rdf) + re*dw*(*f-lam);
        *f = mk_lerp(lam,*f,w);
    }
    return 0;
}

/* Re > 0. A positive Colebrook root requires relative roughness < 3.7.
   Every two-output call takes distinct output pointers and writes both on success. */
static inline int mk_flow_friction(double reynolds, double relative_roughness, double *factor, double *df_dre)
{
    if (!factor || !df_dre || factor == df_dre || !isfinite(reynolds) || !(reynolds > 0) ||
        !(relative_roughness >= 0 && relative_roughness < 3.7)) return -1;
    double f, rdf;
    if (mk_flow_factor_(reynolds,relative_roughness,&f,&rdf)) return -1;
    double df = rdf/reynolds;
    if (!isfinite(f) || !isfinite(df)) return -1;
    *factor = f; *df_dre = df; return 0;
}

static inline int mk_flow_pipe_valid_(const mk_flow_pipe *p)
{
    return p && isfinite(p->length) && p->length > 0 && isfinite(p->area) && p->area > 0 &&
           isfinite(p->diameter) && p->diameter > 0 && p->roughness >= 0 && p->roughness/p->diameter < 3.7 &&
           isfinite(p->density) && p->density > 0 && isfinite(p->viscosity) && p->viscosity > 0 &&
           isfinite(p->loss) && p->loss >= 0;
}

/* For Re=1, mass = mu*A/D and dynamic pressure = (mu/D)^2/(2*rho).
   Relative to those scales the drop is Re^2*(f*length+loss), length = L/D. */
typedef struct { long double mass, pressure, length, loss; double rough; } mk_flow_scales_;
static inline mk_flow_scales_ mk_flow_scales_for_(const mk_flow_pipe *p)
{
    long double diameter = (long double)p->diameter, flux = (long double)p->viscosity/diameter;
    mk_flow_scales_ s = {flux*(long double)p->area,flux*flux/(2*(long double)p->density),
                         (long double)p->length/diameter,(long double)p->loss,p->roughness/p->diameter};
#if defined(MK_MUTATE) && MK_MUTATE == 3785
    s.loss = 0; /* planted fault: remove every fitting */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3787
    s.length = (long double)p->length; /* planted fault: drop the hydraulic diameter from L/D */
#endif
    return s;
}
static inline int mk_flow_scaled_drop_(const mk_flow_scales_ *s, long double re, long double *dp, long double *slope)
{
    if (re <= 2300) {
        long double a = MK_FLOW_LAM_*s->length;
        *dp = (a+s->loss*re)*re; *slope = a+2*s->loss*re;
    } else {
        double f, rdf;
        if (re > (long double)DBL_MAX || mk_flow_factor_((double)re,s->rough,&f,&rdf)) return -1;
        *dp = re*re*(s->length*(long double)f+s->loss); *slope = re*(s->length*(long double)(2*f+rdf)+2*s->loss);
    }
    return 0;
}
static inline int mk_flow_pipe_drop(const mk_flow_pipe *pipe, double mass, double *dp, double *ddp_dm)
{
    if (!mk_flow_pipe_valid_(pipe) || !isfinite(mass) || !dp || !ddp_dm || dp == ddp_dm) return -1;
    mk_flow_scales_ s = mk_flow_scales_for_(pipe);
    long double h, g;
    if (mk_flow_scaled_drop_(&s,(long double)fabs(mass)/s.mass,&h,&g)) return -1;
    double pressure = copysign((double)(s.pressure*h),mass), slope = (double)(s.pressure*g/s.mass);
#if defined(MK_MUTATE) && MK_MUTATE == 3786
    pressure = fabs(pressure); /* planted fault: reverse flow still loses pressure forwards */
#endif
    if (!isfinite(pressure) || !isfinite(slope) || !(slope > 0)) return -1;
    *dp = pressure; *ddp_dm = slope; return 0;
}

typedef struct { mk_flow_scales_ s; long double target; } mk_flow_transition_;
static inline double mk_flow_transition_residual_(double re, void *ctx)
{
    const mk_flow_transition_ *c = ctx;
    long double h, g;
    return mk_flow_scaled_drop_(&c->s,(long double)re,&h,&g) ? (double)NAN : (double)((h-c->target)/c->target);
}
static inline int mk_flow_pipe_rate(const mk_flow_pipe *pipe, double dp, double *mass, double *dm_ddp)
{
    if (!mk_flow_pipe_valid_(pipe) || !isfinite(dp) || !mass || !dm_ddp || mass == dm_ddp) return -1;
    mk_flow_scales_ s = mk_flow_scales_for_(pipe);
    long double target = (long double)fabs(dp)/s.pressure, h = sqrtl(target), a = 0.5L*MK_FLOW_LAM_*s.length;
    /* The positive root of K*Re^2 + 64*(L/D)*Re = target, also at K=0. */
    long double re = target/(a+hypotl(a,sqrtl(s.loss)*h)), g = 2*(a+s.loss*re);
    if (re > 2300) {
        long double threshold;
        if (mk_flow_scaled_drop_(&s,4000,&threshold,&g)) return -1;
        if (target < threshold) {
            mk_flow_transition_ c = {s,target}; mk_root_out z;
            if (mk_root_brent(mk_flow_transition_residual_,&c,2300,4000,NULL,&z)) return -1;
            re = (long double)z.x;
            long double pressure;
            if (mk_flow_scaled_drop_(&s,re,&pressure,&g)) return -1;
        } else {
            mk_flow_cw_ c = {.rough=mk_flow_cw_rough_(s.rough),.visc=(long double)MK_FLOW_CW_/h,.length=s.length,.loss=s.loss};
            /* The exact K=0 solution bounds x above when K>0. */
            double x = (double)(-2*log10l((long double)c.rough+c.visc*sqrtl(c.length)));
            if (s.loss) {
                mk_root_out z;
#if defined(MK_MUTATE) && MK_MUTATE == 3788
                c.loss = 0; /* planted fault: invert as if the fittings were absent */
#endif
                if (mk_root_brent(mk_flow_cw_residual_,&c,0,x+1,NULL,&z)) return -1;
                x = z.x;
            }
            long double xx = (long double)x;
            re = h*xx/sqrtl(s.length+s.loss*xx*xx);
            if (!(re > 0 && re <= (long double)DBL_MAX && x > 0)) return -1;
            double f, rdf;
            mk_flow_cw_factor_((double)re,s.rough,x,&f,&rdf);
            g = re*(s.length*(long double)(2*f+rdf)+2*s.loss);
        }
    }
    double q = copysign((double)(s.mass*re),dp), slope = (double)(s.mass/(s.pressure*g));
    if (!isfinite(q) || !isfinite(slope) || !(slope > 0)) return -1;
    *mass = q; *dm_ddp = slope; return 0;
}
#undef MK_FLOW_LAM_
#undef MK_FLOW_CW_

/* Pump/fan points are increasing mass flow (kg/s) and decreasing pressure
   rise (Pa). At an interior knot take the slope on the higher-flow side.
   Outside the supplied points continue the nearest segment's line. */
static inline int mk_flow_curve_valid_(const mk_flow_curve *c)
{
    if (!c || c->count < 2 || !c->mass || !c->rise) return 0;
    for (int j = 0; j < c->count; ++j) {
        if (!isfinite(c->mass[j]) || !isfinite(c->rise[j])) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3790
        if (j && !(c->mass[j] > c->mass[j-1])) return 0; /* planted fault: accept a rise that turns back */
#else
        if (j && !(c->mass[j] > c->mass[j-1] && c->rise[j] < c->rise[j-1])) return 0;
#endif
    }
    return 1;
}
static inline int mk_flow_curve_rate(const mk_flow_curve *curve, double dp, double *mass, double *dm_ddp)
{
    if (!mk_flow_curve_valid_(curve) || !isfinite(dp) || !mass || !dm_ddp || mass == dm_ddp) return -1;
    const double *m = curve->mass, *r = curve->rise;
    int lo = 0, hi = curve->count-1;
    while (hi-lo > 1) {
        int mid = lo+(hi-lo)/2;
        if (-r[mid] <= dp) lo = mid; else hi = mid;
    }
    long double width = (long double)r[lo]-(long double)r[hi], span = (long double)m[hi]-(long double)m[lo];
    double slope = (double)(span/width);
    long double t = ((long double)dp+(long double)r[lo])/width;
    double q = mk_lerp(m[lo],m[hi],(double)t);
    if (!isfinite(q)) q = (double)((long double)m[lo]+t*span);
#if defined(MK_MUTATE) && MK_MUTATE == 3789
    q = -q; /* planted fault: reverse the pump delivery direction */
#endif
    if (!isfinite(q) || !isfinite(slope) || !(slope > 0)) return -1;
    *mass = q; *dm_ddp = slope; return 0;
}

enum { MK_FLOW_LIQUID, MK_FLOW_GAS };
typedef struct {
    int medium;
    double area, cd, opening;  /* full area in m2, discharge coefficient, open fraction */
    double reference;          /* absolute Pa at node 0 when used in a network */
    double density, vapor, linear_drop; /* liquid: kg/m3, absolute Pa, Pa */
    double onset_pn, onset_np; /* measured x_FZ = (p_up-p_down)/(p_up-p_vapor) at inception */
    double gamma, gas_constant, temperature, linear_fraction; /* gas: cp/cv, J/(kg K), K, 1 */
} mk_flow_orifice;

typedef struct {
    double mass, dmass_dp, dmass_dn;
    int choked, vapor; /* vapor flags local onset, including a flashing outlet */
} mk_flow_rate;

static inline double mk_flow_sonic_drop_(double gamma)
{
    /* Critical drop as a fraction of upstream stagnation pressure. */
    return -expm1(-log1p(0.5*(gamma-1))/((gamma-1)/gamma));
}

static inline int mk_flow_orifice_valid_(const mk_flow_orifice *o)
{
    if (!o || !(o->area > 0) || !isfinite(o->area) || !(o->cd > 0) || !isfinite(o->cd) ||
        !(o->opening >= 0) || !isfinite(o->opening)) return 0;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3806)
    if (o->opening > 1) return 0;
#endif
    if (o->medium == MK_FLOW_LIQUID)
        return o->density > 0 && isfinite(o->density) && o->vapor >= 0 && isfinite(o->vapor) &&
               o->onset_pn > 0 && o->onset_pn <= 1 && o->onset_np > 0 && o->onset_np <= 1 &&
               o->linear_drop > 0 && isfinite(o->linear_drop);
    return o->medium == MK_FLOW_GAS && o->gamma > 1 && isfinite(o->gamma) &&
           o->gas_constant > 0 && isfinite(o->gas_constant) && o->temperature > 0 &&
           isfinite(o->temperature) && o->linear_fraction > 0 &&
           o->linear_fraction < mk_flow_sonic_drop_(o->gamma);
}

/* MADE UP odd cubic through zero, matching the value and first derivative of the outer
   law at a caller-chosen low-flow transition. A Newton step then has a finite
   tangent at rest. t lies in [0,1]; dy is the outer derivative at width. */
static inline void mk_flow_join_(double t, double width, double y, double dy, double *v, double *dv)
{
    double cubic = 0.5*(width*dy-y), linear = y-cubic;
    *v = t*(linear+cubic*t*t);
    *dv = (linear+3*cubic*t*t)/width;
}

/* F = (1-x)^(1/gamma) sqrt(2[1-(1-x)^b]/b), b = (gamma-1)/gamma.
   x is the fractional pressure drop. Subtraction in either factor near its zero
   loses the flow at small drops or its slope at the sonic limit. */
static inline void mk_flow_subsonic_(double g, double x, double *f, double *df)
{
    const double b = (g-1)/g, lr = log1p(-x);
    const double enthalpy = -expm1(b*lr);
    *f = exp(lr/g)*sqrt(2*(enthalpy/b));
    *df = (*f/(1-x))*(expm1(log1p(0.5*(g-1))+b*lr)/(g*enthalpy));
}

static inline int mk_flow_restriction_(const mk_flow_orifice *o, double pp, double pn, double dp,
                                       mk_flow_rate *out)
{
    if (!out || !mk_flow_orifice_valid_(o)) return -1;
    if (!(pp >= 0) || !(pn >= 0) || !isfinite(pp) || !isfinite(pn) || !isfinite(dp)) {
#if defined(MK_MUTATE) && MK_MUTATE == 3809
        out->mass = 0; /* overwrite a previous result on refusal */
#endif
        return -1;
    }
    const double high = fmax(pp,pn), drop = fabs(dp);
    if (o->medium == MK_FLOW_GAS && !(high > 0)) return -1;
    mk_flow_rate r = {0};
    if (o->opening == 0) { *out = r; return 0; }
    double area = o->cd*(o->area*o->opening);
#if defined(MK_MUTATE) && MK_MUTATE == 3793
    area = o->cd*o->area;
#endif
    double m, dh, dl;
    if (o->medium == MK_FLOW_LIQUID) {
        double root, slope;
        if (drop < o->linear_drop) {
            const double edge = sqrt(o->linear_drop);
            mk_flow_join_(drop/o->linear_drop,o->linear_drop,edge,0.5/edge,&root,&slope);
#if defined(MK_MUTATE) && MK_MUTATE == 3792
            slope = 0.5/edge; /* use the edge tangent throughout the join */
#endif
        } else {
            root = sqrt(drop); slope = 0.5/root;
        }
        double k = area*sqrt(o->density)*sqrt(2.0);
#if defined(MK_MUTATE) && MK_MUTATE == 3791
        k *= 0.5;
#endif
        m = k*root; dh = k*slope; dl = -dh;
        /* Use the incipient ratio at this opening and in this direction.
           A rated pressure-recovery factor describes fully choked flow. */
        r.vapor = drop >= (high-o->vapor)*(dp < 0 ? o->onset_np : o->onset_pn);
#if defined(MK_MUTATE) && MK_MUTATE == 3794
        r.vapor = fmin(pp,pn) <= o->vapor;
#endif
    } else {
        const double g = o->gamma, x = drop/high;
        double sonic = mk_flow_sonic_drop_(g), f, df;
#if defined(MK_MUTATE) && MK_MUTATE == 3808
        sonic *= 0.8;
#endif
        if (x >= sonic) {
            f = sqrt(g)*exp(-(0.5+1/(g-1))*log1p(0.5*(g-1)));
            df = 0; r.choked = 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3795
            f *= 0.5;
#endif
        } else if (x < o->linear_fraction) {
            double edge, edge_slope;
            mk_flow_subsonic_(g,o->linear_fraction,&edge,&edge_slope);
            mk_flow_join_(x/o->linear_fraction,o->linear_fraction,edge,edge_slope,&f,&df);
#if defined(MK_MUTATE) && MK_MUTATE == 3799
            df = edge_slope;
#endif
        } else mk_flow_subsonic_(g,x,&f,&df);
        const double k = area/sqrt(o->gas_constant)/sqrt(o->temperature);
        m = (k*f)*high;
        dh = k*(f+(1-x)*df);
        dl = -k*df;
#if defined(MK_MUTATE) && MK_MUTATE == 3796
        dh = k*(1-x)*df;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3797
        dl = 0;
#endif
    }
    r.mass = dp < 0 ? -m : m;
    r.dmass_dp = dp < 0 ? -dl : dh;
    r.dmass_dn = dp < 0 ? -dh : dl;
#if defined(MK_MUTATE) && MK_MUTATE == 3798
    if (dp < 0) r.mass = m;
#endif
    if (!isfinite(r.mass) || !isfinite(r.dmass_dp) || !isfinite(r.dmass_dn)) return -1;
    *out = r;
    return 0;
}

/* Direct calls use absolute Pa at both terminals. In a network pressure sources
   prescribe differences from the common reference. The gas law assumes a common
   stagnation temperature in either direction and a calorically perfect gas. */
static inline int mk_flow_orifice_rate(const mk_flow_orifice *o, double pp, double pn, mk_flow_rate *out)
{
    return mk_flow_restriction_(o,pp,pn,pp-pn,out);
}

static inline int mk_flow_port_(double vp, double vn, double t, void *ctx, double *m, double *gp, double *gn)
{
    (void)t;
    const mk_flow_orifice *o = ctx;
    double ref = o->reference;
#if defined(MK_MUTATE) && MK_MUTATE == 3800
    ref *= 0.5;
#endif
    if (!(ref > 0) || !isfinite(ref)) return -1;
    mk_flow_rate r;
    /* Keep gauge differences that are smaller than an ulp of the absolute pressure. */
    if (mk_flow_restriction_(o,ref+vp,ref+vn,vp-vn,&r)) return -1;
    *m = r.mass; *gp = r.dmass_dp; *gn = r.dmass_dn;
    return 0;
}
static inline int mk_flow_pipe_law_(double dp, double t, void *ctx, double *m, double *slope)
{
    (void)t;
#if defined(MK_MUTATE) && MK_MUTATE == 3805
    dp = -dp;
#endif
    return mk_flow_pipe_rate(ctx,dp,m,slope);
}
static inline int mk_flow_pump_law_(double dp, double t, void *ctx, double *m, double *slope)
{
    (void)t;
#if defined(MK_MUTATE) && MK_MUTATE == 3804
    dp = -dp;
#endif
    return mk_flow_curve_rate(ctx,dp,m,slope);
}

static inline int mk_flow_terminals_(int p, int n)
{
    return p >= 0 && n >= 0 && p != n;
}

/* These constructors fill one ordinary MNA element. Model parameters, curve
   arrays and port descriptors are borrowed at stable addresses. They may be
   updated between solves, while topology and compiled C/L values stay fixed. */
static inline int mk_flow_pipe_element(mk_mna_element *e, int p, int n, const mk_flow_pipe *pipe)
{
    if (!e || !mk_flow_terminals_(p,n) || !mk_flow_pipe_valid_(pipe)) return MK_MNA_INVALID;
    *e = (mk_mna_element){.kind=MK_MNA_NONLINEAR,.p=p,.n=n,.ctx=(void *)pipe,.law=mk_flow_pipe_law_};
    return 0;
}
static inline int mk_flow_pump_element(mk_mna_element *e, int p, int n, const mk_flow_curve *curve)
{
    if (!e || !mk_flow_terminals_(p,n) || !mk_flow_curve_valid_(curve)) return MK_MNA_INVALID;
    *e = (mk_mna_element){.kind=MK_MNA_NONLINEAR,.p=p,.n=n,.ctx=(void *)curve,.law=mk_flow_pump_law_};
    return 0;
}
static inline int mk_flow_orifice_element(mk_mna_element *e, int p, int n, const mk_flow_orifice *o, mk_mna_port *port)
{
    if (!e || !port || !mk_flow_terminals_(p,n) || !mk_flow_orifice_valid_(o) ||
        !(o->reference > 0) || !isfinite(o->reference)) return MK_MNA_INVALID;
    *port = (mk_mna_port){mk_flow_port_,(void *)o};
    *e = (mk_mna_element){.kind=MK_MNA_PORT,.p=p,.n=n,.ctx=port};
    return 0;
}

/* Fixed volume V: dm/dp = V/a^2; a (m/s) may include wall compliance.
   Line momentum gives dp = (length/area) d(mass rate)/dt. */
static inline int mk_flow_volume(mk_mna_element *e, int node, double volume, double sound_speed)
{
    if (!e || node <= 0 || !(volume > 0) || !isfinite(volume) ||
        !(sound_speed > 0) || !isfinite(sound_speed)) return MK_MNA_INVALID;
    double c = volume/sound_speed/sound_speed;
#if defined(MK_MUTATE) && MK_MUTATE == 3802
    c = volume/sound_speed;
#endif
    if (!(c > 0) || !isfinite(c)) return MK_MNA_RANGE;
    *e = (mk_mna_element){.kind=MK_MNA_C,.p=node,.value=c};
    return 0;
}
static inline int mk_flow_line(mk_mna_element *e, int p, int n, double length, double area)
{
    if (!e || !mk_flow_terminals_(p,n) || !(length > 0) || !isfinite(length) ||
        !(area > 0) || !isfinite(area)) return MK_MNA_INVALID;
    double l = length/area;
#if defined(MK_MUTATE) && MK_MUTATE == 3803
    l = length*area;
#endif
    if (!(l > 0) || !isfinite(l)) return MK_MNA_RANGE;
    *e = (mk_mna_element){.kind=MK_MNA_L,.p=p,.n=n,.value=l};
    return 0;
}
#endif
