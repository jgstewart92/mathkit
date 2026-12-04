/* mathkit: modified nodal analysis of lumped circuits. Node 0 is ground; branch
   current and voltage point from p to n. The independent sources use volts or
   amperes, the R, C and L values use ohms, farads and henries. Ho, Ruehli and
   Brennan (1975), pp. 504-505. The compiled circuit owns its storage. Initialize
   a zeroed object and free it before reinitializing. Every real step reuses this
   storage; the fixed backend can reuse the identical factored matrix as well. */
#ifndef MK_MNA_H
#define MK_MNA_H
#include "mk_linalg.h"
#include "mk_krylov.h"
#include "mk_zlin.h"
#include "mk_dd.h"
#include "mk_rng.h"

enum { MK_MNA_R, MK_MNA_C, MK_MNA_L, MK_MNA_V, MK_MNA_I, MK_MNA_VCVS,
       MK_MNA_VCCS, MK_MNA_CCVS, MK_MNA_CCCS, MK_MNA_SWITCH, MK_MNA_DIODE,
       MK_MNA_NONLINEAR, MK_MNA_MUTUAL, MK_MNA_PORT };
enum { MK_MNA_DENSE, MK_MNA_FIXED, MK_MNA_SPARSE };
enum { MK_MNA_TRAP, MK_MNA_BDF2 };
enum { MK_MNA_OK, MK_MNA_INVALID = -1, MK_MNA_MEMORY = -2, MK_MNA_FLOATING = -3,
       MK_MNA_VLOOP = -4, MK_MNA_SINGULAR = -5, MK_MNA_NEWTON = -6,
       MK_MNA_TOL = -7, MK_MNA_RANGE = -8 };

typedef double (*mk_mna_wave)(double t, void *ctx);
typedef int (*mk_mna_law)(double voltage, double t, void *ctx, double *current, double *slope);
/* A port can depend on each terminal's potential relative to ground. Its current
   flows from p to n. Supply both partial derivatives with their actual signs.
   Set the element's ctx to this caller-owned descriptor, kept alive at its address. */
typedef struct {
    int (*law)(double vp, double vn, double t, void *ctx, double *current,
               double *di_dvp, double *di_dvn);
    void *ctx;
} mk_mna_port;
typedef struct {
    int kind, p, n, cp, cn, ctrl, other;
    double value, scale;
    mk_mna_wave wave;
    mk_mna_law law;
    void *ctx;
} mk_mna_element;
/* cp,cn are the controlling voltage terminals. ctrl is the zero-based element
   index of a sensed branch current (C,L,V,VCVS,CCVS or switch). Mutual coupling
   names two coils with ctrl,other and a signed M, positive for both p ends dotted.
   Diode value=Is, scale=n*k*T/q in volts. A nonlinear law supplies I and dI/dV.
   A source wave overrides its value. Callbacks must be side-effect-free across
   rejected trials and Newton iterations. A switch value is 0 open or 1 closed. */
typedef struct { double rtol, atol_v, atol_i, hmin; int max_halvings; } mk_mna_opts;
typedef struct {
    double used, next, error, stored, source_work, loss, energy_error, charge_error, kcl_error;
    int rejections;
} mk_mna_report;

typedef struct { int row, col, slot, owner, mode; double k, d; } mk_mna_term_;
enum { MK_MNA_CONST_, MK_MNA_ON_, MK_MNA_OFF_, MK_MNA_SLOPE_, MK_MNA_SLOPE_N_ };
typedef struct {
    mk_mna_term_ *term;
    int nt, nonlinear, switches, cached, restart, regular;
    double last_alpha;
    mk_csr a;
    int *piv, *parent, *colexp;
    unsigned char *mode, *cached_mode, *accepted;
    double *lu, *krylov, *rowscale, *right, *res, *delta, *line, *magnitude;
    double *full, *mid, *low, *charge, *drive, *slope, *nlcur, *ifull, *imid, *junction;
    double *slope_n;
} mk_mna_work_;
typedef struct {
    int nodes, count, n, backend, ready, dc_bias;
    double t, tc, hprev;
    mk_mna_element *e;
    int *branch;
    double *x, *prev, *current;
    mk_mna_work_ *w;
} mk_mna;

static inline const char *mk_mna_reason(int status)
{
    switch (status) {
    case MK_MNA_OK: return "success";
    case MK_MNA_INVALID: return "invalid circuit, arguments or operating point";
    case MK_MNA_MEMORY: return "insufficient workspace";
    case MK_MNA_FLOATING: return "floating node or island";
    case MK_MNA_VLOOP: return "loop of ideal voltage constraints";
    case MK_MNA_SINGULAR: return "singular or unresolved linear system";
    case MK_MNA_NEWTON: return "nonlinear iteration did not converge";
    case MK_MNA_TOL: return "local error exceeds the step limit";
    case MK_MNA_RANGE: return "nonfinite value or unrepresentable step";
    default: return "unknown status";
    }
}

static inline mk_mna_opts mk_mna_defaults(void)
{
    /* MADE UP defaults: voltage/current absolute tolerances are in V/A. */
    return (mk_mna_opts){1e-5, 1e-8, 1e-10, 0, 30};
}

static inline void mk_mna_free(mk_mna *s)
{
    if (!s) return;
    mk_mna_work_ *w = s->w;
    if (w) {
        mk_csr_free(&w->a);
        free(w->term); free(w->piv); free(w->parent); free(w->mode);
        free(w->lu); free(w->krylov); free(w->rowscale); free(w->drive); free(w);
    }
    free(s->e); free(s->branch); free(s->x);
    *s = (mk_mna){0};
}

static inline int mk_mna_has_branch_(int k)
{
    return k == MK_MNA_V || k == MK_MNA_C || k == MK_MNA_L || k == MK_MNA_SWITCH ||
           k == MK_MNA_VCVS || k == MK_MNA_CCVS;
}

static inline void mk_mna_term_add_(mk_mna_work_ *w, int r, int c, int e, int mode, double k, double d)
{
    if (r >= 0 && c >= 0) w->term[w->nt++] = (mk_mna_term_){r,c,0,e,mode,k,d};
}

/* A voltage difference in one row. Transpose incidence enters the two KCL rows. */
static inline void mk_mna_difference_(mk_mna_work_ *w, int row, int p, int n, int e,
                                      int mode, double k, double d)
{
    mk_mna_term_add_(w, row, p, e, mode, k, d);
    mk_mna_term_add_(w, row, n, e, mode, -k, -d);
}

static inline int mk_mna_compile_(mk_mna *s)
{
    mk_mna_work_ *w = s->w;
    for (int j = 0; j < s->count; ++j) {
        mk_mna_element e = s->e[j];
        const int p = e.p-1, n = e.n-1, q = s->branch[j], k = e.kind;
        if (q >= 0) {
            mk_mna_term_add_(w,p,q,j,MK_MNA_CONST_,1,0);
            mk_mna_term_add_(w,n,q,j,MK_MNA_CONST_,-1,0);
        }
        if (k == MK_MNA_R || k == MK_MNA_DIODE || k == MK_MNA_NONLINEAR || k == MK_MNA_VCCS) {
            const int ctrl = k == MK_MNA_VCCS;
            const int a = ctrl ? e.cp-1 : p, b = ctrl ? e.cn-1 : n;
            const int mode = k == MK_MNA_DIODE || k == MK_MNA_NONLINEAR ? MK_MNA_SLOPE_ : MK_MNA_CONST_;
            double g = k == MK_MNA_R ? 1/e.value : ctrl ? e.value : 1;
#if defined(MK_MUTATE) && MK_MUTATE == 3120
            if (k == MK_MNA_R) g = e.value;
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3121
            if (ctrl) g = -g;
#endif
            mk_mna_difference_(w,p,a,b,j,mode,g,0);
            mk_mna_difference_(w,n,a,b,j,mode,-g,0);
        } else if (k == MK_MNA_PORT) {
            mk_mna_term_add_(w,p,p,j,MK_MNA_SLOPE_,1,0);
            mk_mna_term_add_(w,n,p,j,MK_MNA_SLOPE_,-1,0);
            mk_mna_term_add_(w,p,n,j,MK_MNA_SLOPE_N_,1,0);
            mk_mna_term_add_(w,n,n,j,MK_MNA_SLOPE_N_,-1,0);
        } else if (k == MK_MNA_C) {
            mk_mna_term_add_(w,q,q,j,MK_MNA_CONST_,1,0);
            mk_mna_difference_(w,q,p,n,j,MK_MNA_CONST_,0,-e.value);
        } else if (k == MK_MNA_MUTUAL) {
            const int a = s->branch[e.ctrl], b = s->branch[e.other];
            mk_mna_term_add_(w,a,b,j,MK_MNA_CONST_,0,-e.value);
#if !(defined(MK_MUTATE) && MK_MUTATE == 3122)
            mk_mna_term_add_(w,b,a,j,MK_MNA_CONST_,0,-e.value);
#endif
        } else if (k == MK_MNA_CCCS) {
            double g = e.value;
#if defined(MK_MUTATE) && MK_MUTATE == 3123
            g = -g;
#endif
            mk_mna_term_add_(w,p,s->branch[e.ctrl],j,MK_MNA_CONST_,g,0);
            mk_mna_term_add_(w,n,s->branch[e.ctrl],j,MK_MNA_CONST_,-g,0);
        } else if (q >= 0) {
            mk_mna_difference_(w,q,p,n,j,k == MK_MNA_SWITCH ? MK_MNA_ON_ : MK_MNA_CONST_,1,0);
            if (k == MK_MNA_L) mk_mna_term_add_(w,q,q,j,MK_MNA_CONST_,0,-e.value);
            if (k == MK_MNA_SWITCH) mk_mna_term_add_(w,q,q,j,MK_MNA_OFF_,1,0);
            if (k == MK_MNA_VCVS) {
                double gain = -e.value;
#if defined(MK_MUTATE) && MK_MUTATE == 3144
                gain = -gain;
#endif
                mk_mna_difference_(w,q,e.cp-1,e.cn-1,j,MK_MNA_CONST_,gain,0);
            }
            if (k == MK_MNA_CCVS) {
                double gain = -e.value;
#if defined(MK_MUTATE) && MK_MUTATE == 3124
                gain = -gain;
#endif
                mk_mna_term_add_(w,q,s->branch[e.ctrl],j,MK_MNA_CONST_,gain,0);
            }
        }
    }
    int *ri = malloc((size_t)(w->nt + 1) * 2 * sizeof *ri);
    double *val = calloc((size_t)w->nt + 1,sizeof *val);
    if (!ri || !val) { free(ri); free(val); return MK_MNA_MEMORY; }
    int *ci = ri + w->nt + 1;
    for (int t = 0; t < w->nt; ++t) { ri[t] = w->term[t].row; ci[t] = w->term[t].col; }
    int status = mk_csr_from_triplets(&w->a,s->n,w->nt,ri,ci,val);
    free(ri); free(val);
    if (status) return MK_MNA_MEMORY;
    for (int t = 0; t < w->nt; ++t) {
        mk_mna_term_ *a = &w->term[t];
        int lo = w->a.rowptr[a->row], hi = w->a.rowptr[a->row+1];
        while (lo < hi) {
            int m = lo + (hi-lo)/2;
            if (w->a.col[m] < a->col) lo = m+1; else hi = m;
        }
        a->slot = lo;
    }
    return MK_MNA_OK;
}

static inline int mk_mna_inductance_(const mk_mna *s, int coils)
{
    int *index = malloc((size_t)s->count * sizeof *index);
    double *a = calloc((size_t)coils * coils,sizeof *a);
    if (!a || !index) { free(a); free(index); return MK_MNA_MEMORY; }
    int count = 0;
    for (int j = 0; j < s->count; ++j) if (s->e[j].kind == MK_MNA_L) {
        index[j] = count; a[(size_t)count*coils+count] = 1; ++count;
    }
    for (int j = 0; j < s->count; ++j) if (s->e[j].kind == MK_MNA_MUTUAL) {
        const int b = s->e[j].ctrl, c = s->e[j].other;
        const double lb = sqrt(s->e[b].value), lc = sqrt(s->e[c].value);
        double k = s->e[j].value / fmax(lb,lc) / fmin(lb,lc);
        a[(size_t)index[b]*coils+index[c]] += k;
        a[(size_t)index[c]*coils+index[b]] += k;
    }
    int rc = mk_chol(a,coils);
    /* A pivot is the share of a coil's flux the earlier coils don't carry. Winding voltages lose eps/pivot of their
       digits. MADE UP bound: 1e-10, so a coupling coefficient within 5e-11 of 1 is refused. */
#if !(defined(MK_MUTATE) && MK_MUTATE == 3220)
    for (int j = 0; !rc && j < coils; ++j)
        if (!(a[(size_t)j*coils+j]*a[(size_t)j*coils+j] > 1e-10)) rc = -1;
#endif
    free(a); free(index);
#if defined(MK_MUTATE) && MK_MUTATE == 3125
    rc = 0;
#endif
    return rc ? MK_MNA_INVALID : 0;
}

static inline int mk_mna_init(mk_mna *state, int nodes, const mk_mna_element *e, int count, int backend)
{
    if (!state || state->w || !e || nodes < 1 || nodes > 46340 || count < 1 ||
        count > (INT_MAX-1)/8 || backend < MK_MNA_DENSE || backend > MK_MNA_SPARSE) return MK_MNA_INVALID;
    int n = nodes, coils = 0, mutual = 0, nonlinear = 0, switches = 0, ports = 0;
    for (int j = 0; j < count; ++j) {
        const int k = e[j].kind;
        if (k < MK_MNA_R || k > MK_MNA_PORT || !isfinite(e[j].value)) return MK_MNA_INVALID;
        if (k != MK_MNA_MUTUAL && (e[j].p < 0 || e[j].p > nodes || e[j].n < 0 || e[j].n > nodes))
            return MK_MNA_INVALID;
        if ((k == MK_MNA_VCVS || k == MK_MNA_VCCS) &&
            (e[j].cp < 0 || e[j].cp > nodes || e[j].cn < 0 || e[j].cn > nodes)) return MK_MNA_INVALID;
        if (k == MK_MNA_CCCS || k == MK_MNA_CCVS) {
            if (e[j].ctrl < 0 || e[j].ctrl >= count || !mk_mna_has_branch_(e[e[j].ctrl].kind)) return MK_MNA_INVALID;
        }
        if (k == MK_MNA_MUTUAL) {
            const int b = e[j].ctrl, c = e[j].other;
            if (b < 0 || b >= count || c < 0 || c >= count || b == c ||
                e[b].kind != MK_MNA_L || e[c].kind != MK_MNA_L) return MK_MNA_INVALID;
            ++mutual;
        }
        if ((k == MK_MNA_R || k == MK_MNA_C || k == MK_MNA_L || k == MK_MNA_DIODE) && !(e[j].value > 0))
            return MK_MNA_INVALID;
        if (k == MK_MNA_R && !isfinite(1/e[j].value)) return MK_MNA_RANGE;
        if (k == MK_MNA_DIODE && (!(e[j].scale > 0) || !isfinite(e[j].scale))) return MK_MNA_INVALID;
        if (k == MK_MNA_NONLINEAR && !e[j].law) return MK_MNA_INVALID;
        if (k == MK_MNA_PORT) {
            const mk_mna_port *port = e[j].ctx;
            if (!port || !port->law) return MK_MNA_INVALID;
            ++ports;
        }
        if (k == MK_MNA_SWITCH && e[j].value != 0 && e[j].value != 1) return MK_MNA_INVALID;
        n += mk_mna_has_branch_(k);
        if (n > 46340) return MK_MNA_INVALID;
        coils += k == MK_MNA_L;
        switches += k == MK_MNA_SWITCH;
        nonlinear += k == MK_MNA_DIODE || k == MK_MNA_NONLINEAR;
    }
    mk_mna s = {.nodes=nodes,.n=n,.count=count,.backend=backend};
    mk_mna_work_ *w = s.w = calloc(1,sizeof *w);
    if (!w) return MK_MNA_MEMORY;
    size_t nn = (size_t)n, ne = (size_t)count;
    s.e = malloc(ne * sizeof *s.e); s.branch = malloc(ne * sizeof *s.branch);
    s.x = calloc(2*nn + ne,sizeof *s.x);
    w->term = malloc(8*ne * sizeof *w->term);
    w->piv = malloc(2*nn * sizeof *w->piv); w->parent = malloc((size_t)(nodes+1) * sizeof *w->parent);
    w->mode = calloc(3*ne,1); w->rowscale = calloc(10*nn,sizeof(double)); w->drive = calloc((ports ? 7 : 6)*ne,sizeof(double));
    w->restart = n < 50 ? n : 50;
    if (backend == MK_MNA_SPARSE) w->krylov = malloc(MK_GMRES_WORK(n,w->restart) * sizeof(double));
    else w->lu = malloc(nn*nn * sizeof(double));
    if (!s.e || !s.branch || !s.x || !w->term || !w->piv || !w->parent || !w->mode ||
        !w->rowscale || !w->drive || (!w->lu && !w->krylov)) { mk_mna_free(&s); return MK_MNA_MEMORY; }
    memcpy(s.e,e,ne*sizeof *e);
    w->colexp = w->piv+n;
    s.prev=s.x+n; s.current=s.prev+n; w->cached_mode=w->mode+ne; w->accepted=w->cached_mode+ne;
    w->right=w->rowscale+n; w->res=w->right+n; w->delta=w->res+n; w->line=w->delta+n;
    w->magnitude=w->line+n; w->full=w->magnitude+n; w->mid=w->full+n; w->low=w->mid+n; w->charge=w->low+n;
    w->slope=w->drive+ne; w->nlcur=w->slope+ne; w->ifull=w->nlcur+ne; w->imid=w->ifull+ne; w->junction=w->imid+ne;
    w->slope_n=ports ? w->junction+ne : NULL;
    w->nonlinear=nonlinear+ports; w->switches=switches;
    int branch = nodes;
    for (int j = 0; j < count; ++j) s.branch[j] = mk_mna_has_branch_(e[j].kind) ? branch++ : -1;
    int rc = mutual ? mk_mna_inductance_(&s,coils) : 0;
    if (!rc) rc = mk_mna_compile_(&s);
    if (rc) { mk_mna_free(&s); return rc; }
    *state = s;
    return 0;
}

enum { MK_MNA_DC_, MK_MNA_TIME_, MK_MNA_IC_ };
static inline int mk_mna_modes_(const mk_mna *s, const unsigned char *sw)
{
    if (s->w->switches) for (int j = 0; j < s->count; ++j) if (s->e[j].kind == MK_MNA_SWITCH) {
        const unsigned char v = sw ? sw[j] : (unsigned char)s->e[j].value;
        if (v > 1) {
#if defined(MK_MUTATE) && MK_MUTATE == 3148
            s->w->mode[j] = 1; continue;
#else
            return MK_MNA_INVALID;
#endif
        }
        s->w->mode[j] = v;
    }
    return 0;
}

static inline int mk_mna_root_(int *parent, int p)
{
    while (parent[p] != p) { parent[p] = parent[parent[p]]; p = parent[p]; }
    return p;
}

/* An ideal voltage loop gives dependent rows, even if its voltages agree.
   A common-mode shift of an island unseen by any voltage difference gives a
   null column direction. A controlled source senses its actual terminals. */
static inline int mk_mna_topology_(const mk_mna *s, int analysis)
{
    int *parent = s->w->parent;
    for (int i = 0; i <= s->nodes; ++i) parent[i] = i;
    for (int j = 0; j < s->count; ++j) {
        const mk_mna_element e = s->e[j];
        if (e.kind == MK_MNA_V || (e.kind == MK_MNA_SWITCH && s->w->mode[j]) ||
            (e.kind == MK_MNA_L && analysis == MK_MNA_DC_) || (e.kind == MK_MNA_C && analysis == MK_MNA_IC_)) {
            int a = mk_mna_root_(parent,e.p), b = mk_mna_root_(parent,e.n);
#if !(defined(MK_MUTATE) && MK_MUTATE == 3126)
            if (a == b) return MK_MNA_VLOOP;
#endif
            parent[a] = b;
        }
    }
    for (int j = 0; j < s->count; ++j) {
        const mk_mna_element e = s->e[j];
        if (e.kind == MK_MNA_VCVS || e.kind == MK_MNA_VCCS)
            parent[mk_mna_root_(parent,e.cp)] = mk_mna_root_(parent,e.cn);
        if (e.kind == MK_MNA_R || e.kind == MK_MNA_DIODE || e.kind == MK_MNA_NONLINEAR || e.kind == MK_MNA_PORT ||
            (e.kind == MK_MNA_C && analysis != MK_MNA_DC_) || (e.kind == MK_MNA_L && analysis != MK_MNA_IC_) ||
            e.kind == MK_MNA_VCVS || e.kind == MK_MNA_CCVS)
            parent[mk_mna_root_(parent,e.p)] = mk_mna_root_(parent,e.n);
    }
    int ground = mk_mna_root_(parent,0);
    for (int i = 1; i <= s->nodes; ++i) if (mk_mna_root_(parent,i) != ground) {
#if defined(MK_MUTATE) && MK_MUTATE == 3127
        return MK_MNA_SINGULAR;
#else
        return MK_MNA_FLOATING;
#endif
    }
    return 0;
}

static inline double mk_mna_v_(const double *x, int p, int n)
{
    return (p ? x[p-1] : 0) - (n ? x[n-1] : 0);
}

static inline double mk_mna_weight_(const mk_mna_work_ *w, mk_mna_term_ a)
{
    if (a.mode == MK_MNA_SLOPE_) return w->slope[a.owner];
    if (a.mode == MK_MNA_SLOPE_N_) {
#if defined(MK_MUTATE) && MK_MUTATE == 3801
        return -w->slope[a.owner]; /* use only the voltage difference */
#else
        return w->slope_n[a.owner];
#endif
    }
    if (a.mode == MK_MNA_ON_) return w->mode[a.owner];
    if (a.mode == MK_MNA_OFF_) return 1-w->mode[a.owner];
    return 1;
}

/* Static initial conditions replace the C row by its specified voltage and the
   L row by its specified current. A mutual term has no static initial row. */
static inline double mk_mna_coeff_(const mk_mna *s, mk_mna_term_ a, int analysis, double alpha)
{
    if (analysis == MK_MNA_IC_) {
        int k = s->e[a.owner].kind;
        if (k == MK_MNA_MUTUAL) return 0;
        if (a.row == s->branch[a.owner]) {
            if (k == MK_MNA_C) {
#if defined(MK_MUTATE) && MK_MUTATE == 3145
                return a.d / s->e[a.owner].value;
#else
                return -a.d / s->e[a.owner].value;
#endif
            }
            if (k == MK_MNA_L) return a.d != 0;
        }
    }
    return (a.k + alpha*a.d) * mk_mna_weight_(s->w,a);
}

static inline int mk_mna_port_eval_(const mk_mna_element *e, const double *x, double time,
                                    double *i, double *gp, double *gn)
{
    const mk_mna_port *port = e->ctx;
    if (!port->law) return MK_MNA_INVALID;
    *i = (double)NAN; *gp = (double)NAN; *gn = (double)NAN;
    if (port->law(e->p ? x[e->p-1] : 0, e->n ? x[e->n-1] : 0, time, port->ctx, i, gp, gn))
        return MK_MNA_RANGE;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3807)
    if (!isfinite(*gn)) return MK_MNA_RANGE;
#endif
    return isfinite(*i) && isfinite(*gp) ? 0 : MK_MNA_RANGE;
}

static inline int mk_mna_nonlinear_(const mk_mna *s, const double *x, double time)
{
    mk_mna_work_ *w = s->w;
    for (int j = 0; j < s->count; ++j) {
        const mk_mna_element e = s->e[j];
        if (e.kind == MK_MNA_PORT) {
            int rc = mk_mna_port_eval_(&e,x,time,&w->nlcur[j],&w->slope[j],&w->slope_n[j]);
            if (rc) return rc;
            continue;
        }
        if (e.kind != MK_MNA_DIODE && e.kind != MK_MNA_NONLINEAR) continue;
        double v = mk_mna_v_(x,e.p,e.n), i = 0, g = 0;
        if (e.kind == MK_MNA_DIODE) {
            double z = v/e.scale;
            i = e.value*expm1(z); g = e.value*exp(z)/e.scale;
#if defined(MK_MUTATE) && MK_MUTATE == 3128
            i += e.value;
#endif
        } else if (e.law(v,time,e.ctx,&i,&g)) return MK_MNA_RANGE;
        if (!isfinite(i) || !isfinite(g)) return MK_MNA_RANGE;
        w->nlcur[j] = i; w->slope[j] = g;
#if defined(MK_MUTATE) && MK_MUTATE == 3129
        if (e.kind == MK_MNA_NONLINEAR) w->slope[j] = 0;
#endif
    }
    return 0;
}

static inline void mk_mna_inject_(double *r, int p, int n, double i)
{
    if (p) r[p-1] -= i;
    if (n) r[n-1] += i;
}

typedef struct { int analysis, trap; double alpha, back; } mk_mna_scheme_;

static inline int mk_mna_rhs_(const mk_mna *s, mk_mna_scheme_ m, double time,
                              const double *x0, const double *xp, const double *initial)
{
    mk_mna_work_ *w = s->w;
    memset(w->right,0,(size_t)s->n*sizeof(double));
    for (int j = 0; j < s->count; ++j) {
        const mk_mna_element e = s->e[j];
        const int q = s->branch[j];
        if (e.kind == MK_MNA_V || e.kind == MK_MNA_I) {
            double v = e.wave ? e.wave(time,e.ctx) : e.value;
            if (!isfinite(v)) return MK_MNA_RANGE;
            w->drive[j] = v;
            if (e.kind == MK_MNA_V) w->right[q] = v;
            else {
#if defined(MK_MUTATE) && MK_MUTATE == 3130
                v = -v;
#endif
                mk_mna_inject_(w->right,e.p,e.n,v);
            }
        }
        if (m.analysis == MK_MNA_IC_ && (e.kind == MK_MNA_C || e.kind == MK_MNA_L)) {
            if (!isfinite(initial[j])) return MK_MNA_INVALID;
            w->right[q] = initial[j];
        }
        if (m.trap) {
            if (e.kind == MK_MNA_C) w->right[q] = -x0[q];
            if (e.kind == MK_MNA_L) w->right[q] = -mk_mna_v_(x0,e.p,e.n);
        }
    }
    if (m.analysis == MK_MNA_TIME_) for (int t = 0; t < w->nt; ++t) {
        const mk_mna_term_ a = w->term[t];
        if (a.d != 0) {
            /* Form the same companion coefficient as the matrix. x/h can
               overflow even when both the charge current and solution fit. */
            double history = (a.d*m.alpha)*x0[a.col];
            if (m.back != 0) history += (a.d*m.back)*(x0[a.col]-xp[a.col]);
            w->right[a.row] += history;
        }
    }
    for (int i = 0; i < s->n; ++i) if (!isfinite(w->right[i])) return MK_MNA_RANGE;
    return 0;
}

static inline int mk_mna_same_modes_(const mk_mna *s, const unsigned char *a, const unsigned char *b)
{
    return !s->w->switches || memcmp(a,b,(size_t)s->count) == 0;
}

/* A right side of fixed pseudorandom numbers has a solution of ordinary size only if the matrix has an inverse. Their
   sizes differ, from 1 to 2, so that two equal rows ask for two values. */
static inline void mk_mna_signs_(double *b, int n)
{
    uint64_t state = 1;
    for (int i = 0; i < n; ++i) {
        const uint64_t u = mk_splitmix64(&state);
#if defined(MK_MUTATE) && MK_MUTATE == 3320
        b[i] = u >> 63 ? 1 : -1; /* planted fault: two equal rows get equal entries half the time */
#else
        b[i] = (u >> 63 ? 1 : -1)*(1+(double)(u << 1 >> 12)*0x1p-52);
#endif
    }
}

static inline int mk_mna_matrix_(const mk_mna *s, int analysis, double alpha)
{
    mk_mna_work_ *w = s->w;
    /* IC and DC have different storage rows at alpha=0. Only cache positive
       transient coefficients or the ordinary DC matrix, never an IC matrix. */
    int cacheable = s->backend == MK_MNA_FIXED && !w->nonlinear && analysis != MK_MNA_IC_;
    if (cacheable && w->cached && w->last_alpha == alpha) {
#if defined(MK_MUTATE) && MK_MUTATE == 3142
        return 0;
#else
        if (mk_mna_same_modes_(s,w->mode,w->cached_mode)) return 0;
#endif
    }
    w->cached = 0;
    int rc = mk_mna_topology_(s,analysis);
    if (rc) return rc;
    mk_csr *a = &w->a;
    memset(a->val,0,(size_t)a->rowptr[s->n]*sizeof *a->val);
    for (int t = 0; t < w->nt; ++t) {
        mk_mna_term_ term = w->term[t];
        a->val[term.slot] += mk_mna_coeff_(s,term,analysis,alpha);
    }
    if (w->lu) memset(w->lu,0,(size_t)s->n*s->n*sizeof(double));
    for (int i = 0; i < s->n; ++i) {
        double scale = 0;
        for (int z = a->rowptr[i]; z < a->rowptr[i+1]; ++z) {
            if (!isfinite(a->val[z])) return MK_MNA_RANGE;
            scale = fmax(scale,fabs(a->val[z]));
        }
        if (!(scale > 0)) return MK_MNA_SINGULAR;
        w->rowscale[i] = scale;
        for (int z = a->rowptr[i]; z < a->rowptr[i+1]; ++z) {
            a->val[z] /= scale;
            if (w->lu) w->lu[(size_t)i*s->n+a->col[z]] = a->val[z];
        }
    }
    if (w->lu) {
        /* Powers of two bring each column's largest entry to [1, 2) too. A node's column holds the slope of the only
           junction on it in siemens, and the 1 of a capacitor's current beside it in the row says nothing about it. */
        for (int j = 0; j < s->n; ++j) {
            double big = 0;
            for (int i = 0; i < s->n; ++i) big = fmax(big,fabs(w->lu[(size_t)i*s->n+j]));
            if (!(big > 0)) return MK_MNA_SINGULAR;
            w->colexp[j] = -ilogb(big);
#if defined(MK_MUTATE) && MK_MUTATE == 3322
            w->colexp[j] = 0; /* planted fault: rows scaled only */
#endif
            if (w->colexp[j]) for (int i = 0; i < s->n; ++i)
                w->lu[(size_t)i*s->n+j] = scalbn(w->lu[(size_t)i*s->n+j],w->colexp[j]);
        }
        if (mk_lu(w->lu,s->n,w->piv)) return MK_MNA_SINGULAR;
#if !(defined(MK_MUTATE) && MK_MUTATE == 3324) /* planted fault: a pivot that is rounding can pass, with 1e16 V */
        /* The scaled unknowns are of size 1 for a well-posed circuit. MADE UP bound: beyond 1e14 no digit is sure. */
        mk_mna_signs_(w->delta,s->n);
        if (mk_lu_solve(w->lu,s->n,w->piv,w->delta)) return MK_MNA_SINGULAR;
        for (int i = 0; i < s->n; ++i) if (!(fabs(w->delta[i]) < 1e14)) return MK_MNA_SINGULAR;
#endif
    }
    if (cacheable) {
        w->last_alpha = alpha; w->cached = 1;
        if (w->switches) memcpy(w->cached_mode,w->mode,(size_t)s->count);
    }
    return 0;
}

static inline int mk_mna_product_(void *ctx, const double *x, double *y)
{
    mk_csr_matvec((const mk_csr *)ctx,x,y);
    return 0;
}

/* Dependent equations (an island only a control terminal sees, gains that cancel) can still have a solution that GMRES
   finds. Solve for the fixed pseudorandom numbers loosely first.
   MADE UP bound 1e-5: the part of them no column reaches is about 1/sqrt(n), and n is at most 46340. */
static inline int mk_mna_sparse_regular_(const mk_mna *s, double *x)
{
    mk_mna_work_ *w = s->w;
    mk_mna_signs_(w->magnitude,s->n);
    memset(x,0,(size_t)s->n*sizeof *x);
    mk_gmres_opts opt = {w->restart,4*s->n,1e-5,0};
    return mk_gmres_op(s->n,mk_mna_product_,&w->a,NULL,NULL,w->magnitude,x,&opt,w->krylov,NULL) == 0;
}

static inline int mk_mna_linear_(const mk_mna *s, const double *b, double *x)
{
    mk_mna_work_ *w = s->w;
    if (!w->lu && !w->regular) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3223)
        if (!mk_mna_sparse_regular_(s,x)) return MK_MNA_SINGULAR;
#endif
        w->regular = 1;
    }
    double *rr = w->lu ? x : w->magnitude;
    for (int i = 0; i < s->n; ++i) {
        rr[i] = b[i]/w->rowscale[i];
        if (!isfinite(rr[i])) return MK_MNA_RANGE;
    }
#if defined(MK_MUTATE) && MK_MUTATE == 3141
    if (!w->lu) for (int i = 0; i < s->n; ++i) rr[i] = -rr[i];
#endif
    if (w->lu) {
        if (mk_lu_solve(w->lu,s->n,w->piv,x)) return MK_MNA_RANGE;
        for (int i = 0; i < s->n; ++i) {
            x[i] = scalbn(x[i],w->colexp[i]);
            if (!isfinite(x[i])) return MK_MNA_RANGE;
        }
        return 0;
    }
    memset(x,0,(size_t)s->n*sizeof *x);
    /* MADE UP stopping bounds for the row-scaled sparse equations. */
    mk_gmres_opts opt = {w->restart,4*s->n,1e-13,0};
    return mk_gmres_op(s->n,mk_mna_product_,&w->a,NULL,NULL,rr,x,&opt,w->krylov,NULL) ?
           MK_MNA_SINGULAR : 0;
}

#define MK_MNA_RTOL_ 2e-13 /* MADE UP relative Newton residual, of the row's summed magnitudes */
/* What a row's residual may be, from the sum of its magnitudes */
static inline double mk_mna_limit_(const mk_mna_work_ *w, int i)
{
    /* MADE UP absolute floor in row units (A or V), far below any current a circuit carries */
#if defined(MK_MUTATE) && MK_MUTATE == 3222
    return 1e-14 + MK_MNA_RTOL_*w->magnitude[i];
#else
    return 1e-30 + MK_MNA_RTOL_*w->magnitude[i];
#endif
}

/* The Newton residual uses the element current itself. A tangent solves for
   a correction and backtracking rejects nonfinite or nondecreasing trials. */
static inline int mk_mna_residual_(const mk_mna *s, mk_mna_scheme_ m, const double *x,
                                   double time, int *converged)
{
    mk_mna_work_ *w = s->w;
    int rc = mk_mna_nonlinear_(s,x,time);
    if (rc) return rc;
    for (int i = 0; i < s->n; ++i) { w->res[i] = w->right[i]; w->magnitude[i] = fabs(w->right[i]); }
    for (int t = 0; t < w->nt; ++t) {
        mk_mna_term_ a = w->term[t];
        if (a.mode == MK_MNA_SLOPE_ || a.mode == MK_MNA_SLOPE_N_) continue;
        double v = mk_mna_coeff_(s,a,m.analysis,m.alpha)*x[a.col];
        w->res[a.row] -= v; w->magnitude[a.row] += fabs(v);
    }
    for (int j = 0; j < s->count; ++j) if (s->e[j].kind == MK_MNA_DIODE || s->e[j].kind == MK_MNA_NONLINEAR || s->e[j].kind == MK_MNA_PORT) {
        const int p = s->e[j].p, n = s->e[j].n;
        mk_mna_inject_(w->res,p,n,w->nlcur[j]);
        /* MADE UP multiple of the rounding of two node voltages, through the slope: what the current can resolve */
        double seen = fabs(w->slope[j])*((p ? fabs(x[p-1]) : 0)+(n ? fabs(x[n-1]) : 0));
        if (s->e[j].kind == MK_MNA_PORT)
            seen = (p ? fabs(w->slope[j]*x[p-1]) : 0) + (n ? fabs(w->slope_n[j]*x[n-1]) : 0);
#if defined(MK_MUTATE) && MK_MUTATE == 3221
        seen = 0; /* planted fault: a junction's voltage taken as exact at any potential */
#endif
        const double part = fabs(w->nlcur[j])+(4*DBL_EPSILON/MK_MNA_RTOL_)*seen;
        if (p) w->magnitude[p-1] += part;
        if (n) w->magnitude[n-1] += part;
    }
    *converged = 1;
    for (int i = 0; i < s->n; ++i) {
        double r = fabs(w->res[i]);
        if (!isfinite(r) || !isfinite(w->magnitude[i])) return MK_MNA_RANGE;
        if (r > mk_mna_limit_(w,i)) *converged = 0;
    }
    return 0;
}

/* The largest residual over its row's largest tangent coefficient: rows of amperes and of volts on one scale. A row
   within its limit doesn't count: over the slope of two junctions in reverse its rounding would be many volts. */
static inline double mk_mna_merit_(const mk_mna *s)
{
    double merit = 0;
    for (int i = 0; i < s->n; ++i) {
#if !(defined(MK_MUTATE) && MK_MUTATE == 3321) /* planted fault: rounding in a row of tiny slopes outweighs every other row */
        if (!(fabs(s->w->res[i]) > mk_mna_limit_(s->w,i))) continue;
#endif
        merit = fmax(merit,fabs(s->w->res[i])/s->w->rowscale[i]);
    }
    return merit;
}

static inline int mk_mna_currents_(const mk_mna *s, const double *x, double *curr)
{
    for (int j = 0; j < s->count; ++j) {
        const mk_mna_element e = s->e[j];
        double i = 0;
        if (s->branch[j] >= 0) i = x[s->branch[j]];
        else if (e.kind == MK_MNA_R) i = mk_mna_v_(x,e.p,e.n)/e.value;
        else if (e.kind == MK_MNA_I) i = s->w->drive[j];
        else if (e.kind == MK_MNA_VCCS) i = e.value*mk_mna_v_(x,e.cp,e.cn);
        else if (e.kind == MK_MNA_CCCS) i = e.value*x[s->branch[e.ctrl]];
        else if (e.kind == MK_MNA_DIODE || e.kind == MK_MNA_NONLINEAR || e.kind == MK_MNA_PORT) i = s->w->nlcur[j];
        if (!isfinite(i)) return MK_MNA_RANGE;
        curr[j] = i;
    }
    return 0;
}

/* Newton's iteration from x, its step halved until the residual falls */
static inline int mk_mna_newton_(const mk_mna *s, mk_mna_scheme_ m, double time, double *x)
{
    mk_mna_work_ *w = s->w;
    int done;
    int rc = mk_mna_residual_(s,m,x,time,&done);
    if (rc) return rc;
    for (int it = 0; ; ++it) {
        /* MADE UP iteration limits. Factor even at an exact initial root
           to diagnose dependent equations in the dense solve. */
        if (it == 80) return MK_MNA_NEWTON;
        rc = mk_mna_matrix_(s,m.analysis,m.alpha);
        if (rc || done) return rc;
        const double old = mk_mna_merit_(s); /* before the sparse solve takes w->magnitude */
        rc = mk_mna_linear_(s,w->res,w->delta);
        if (rc) return rc;
        int accepted = 0;
        for (double fraction = 1; fraction >= 0x1p-40; fraction *= 0.5) {
            for (int i = 0; i < s->n; ++i) w->line[i] = x[i]+fraction*w->delta[i];
            rc = mk_mna_residual_(s,m,w->line,time,&done);
            if (!rc && (done || mk_mna_merit_(s) < old)) {
                memcpy(x,w->line,(size_t)s->n*sizeof *x);
                accepted = 1; break;
            }
        }
        if (!accepted) return MK_MNA_NEWTON;
        if (done) return 0;
    }
}

/* The junction voltage where the slope is 1/sqrt(2) S */
static inline double mk_mna_knee_(const mk_mna_element *e)
{
    return e->scale*log(e->scale/(sqrt(2.0)*e->value));
}

/* Brings x near the answer where a step of one length for all gets nowhere, or the tangent at the start has no inverse a
   double can find: a source drives its current into junctions that don't conduct yet. Full steps, with each junction's
   current taken on its tangent at a voltage of its own. That voltage starts at the knee and follows the node voltages,
   beyond the knee by no more than the logarithm of the step. */
static inline int mk_mna_approach_(const mk_mna *s, mk_mna_scheme_ m, double time, double *x)
{
    mk_mna_work_ *w = s->w;
    double *u = w->junction;
    for (int j = 0; j < s->count; ++j) if (s->e[j].kind == MK_MNA_DIODE) u[j] = mk_mna_knee_(&s->e[j]);
    for (int it = 0, free_ = 0; it < 300 && free_ < 8; ++it) { /* MADE UP limits; 8 steps no junction held back */
        memcpy(w->res,w->right,(size_t)s->n*sizeof(double));
        for (int t = 0; t < w->nt; ++t) {
            const mk_mna_term_ a = w->term[t];
            if (a.mode != MK_MNA_SLOPE_ && a.mode != MK_MNA_SLOPE_N_) w->res[a.row] -= mk_mna_coeff_(s,a,m.analysis,m.alpha)*x[a.col];
        }
        for (int j = 0; j < s->count; ++j) {
            const mk_mna_element e = s->e[j];
            if (e.kind == MK_MNA_PORT) {
                double i;
                int rc = mk_mna_port_eval_(&e,x,time,&i,&w->slope[j],&w->slope_n[j]);
                if (rc) return rc;
                mk_mna_inject_(w->res,e.p,e.n,i);
                continue;
            }
            if (e.kind != MK_MNA_DIODE && e.kind != MK_MNA_NONLINEAR) continue;
            const double v = mk_mna_v_(x,e.p,e.n);
            double i = 0, g = 0;
            if (e.kind == MK_MNA_DIODE) {
                g = e.value*exp(u[j]/e.scale)/e.scale;
                i = e.value*expm1(u[j]/e.scale)+g*(v-u[j]);
            } else if (e.law(v,time,e.ctx,&i,&g)) return MK_MNA_RANGE;
            if (!isfinite(i) || !isfinite(g)) return MK_MNA_RANGE;
            w->slope[j] = g;
            mk_mna_inject_(w->res,e.p,e.n,i);
        }
        int rc = mk_mna_matrix_(s,m.analysis,m.alpha);
        if (!rc) rc = mk_mna_linear_(s,w->res,w->delta);
        if (rc) return rc;
        for (int i = 0; i < s->n; ++i) {
            x[i] += w->delta[i];
            if (!isfinite(x[i])) return MK_MNA_RANGE;
        }
        ++free_;
        for (int j = 0; j < s->count; ++j) if (s->e[j].kind == MK_MNA_DIODE) {
            const double vt = s->e[j].scale, v = mk_mna_v_(x,s->e[j].p,s->e[j].n), d = (v-u[j])/vt;
            if (v > mk_mna_knee_(&s->e[j]) && d > 2) { u[j] = u[j] > 0 ? u[j]+vt*log1p(d) : vt*log(v/vt); free_ = 0; }
            else u[j] = v;
        }
    }
    return 0;
}

static inline int mk_mna_solve_(const mk_mna *s, mk_mna_scheme_ m, double time,
                                const double *x0, const double *xp, const double *ic, double *x, double *curr)
{
    mk_mna_work_ *w = s->w;
    int rc = mk_mna_rhs_(s,m,time,x0,xp,ic);
    if (rc) return rc;
    if (!w->nonlinear) {
        rc = mk_mna_matrix_(s,m.analysis,m.alpha);
        if (!rc) rc = mk_mna_linear_(s,w->right,x);
    } else {
        memcpy(x,x0,(size_t)s->n*sizeof *x);
        rc = mk_mna_newton_(s,m,time,x);
#if !(defined(MK_MUTATE) && MK_MUTATE == 3323) /* planted fault: the line search alone */
        if (rc == MK_MNA_NEWTON || rc == MK_MNA_SINGULAR) {
            memcpy(x,x0,(size_t)s->n*sizeof *x);
            if (!mk_mna_approach_(s,m,time,x)) rc = mk_mna_newton_(s,m,time,x);
        }
#endif
    }
    if (rc) return rc;
    return curr ? mk_mna_currents_(s,x,curr) : 0;
}

static inline int mk_mna_begin_(mk_mna *s, double time, const unsigned char *sw, const double *initial)
{
    if (!s || !s->w || !isfinite(time)) return MK_MNA_INVALID;
    int rc = mk_mna_modes_(s,sw);
    if (rc) return rc;
    mk_mna_work_ *w = s->w;
    mk_mna_scheme_ m = {initial ? MK_MNA_IC_ : MK_MNA_DC_,0,0,0};
    w->regular = 0;
    rc = mk_mna_solve_(s,m,time,s->x,NULL,initial,w->full,w->ifull);
    w->regular = 0; /* the transient's matrix is another one */
    if (rc) return rc;
    memcpy(s->x,w->full,(size_t)s->n*sizeof(double)); memcpy(s->prev,s->x,(size_t)s->n*sizeof(double));
    memcpy(s->current,w->ifull,(size_t)s->count*sizeof(double));
    memcpy(w->accepted,w->mode,(size_t)s->count);
    s->t=time; s->tc=0; s->hprev=0; s->ready=1; s->dc_bias=!initial;
    return 0;
}

static inline int mk_mna_dc(mk_mna *s, double time, const unsigned char *sw)
{
    return mk_mna_begin_(s,time,sw,NULL);
}

/* Specify initial capacitor voltages and coil currents by element index. The
   simultaneous algebraic solve supplies all remaining voltages and currents. */
static inline int mk_mna_start(mk_mna *s, double time, const unsigned char *sw, const double *initial)
{
    return initial ? mk_mna_begin_(s,time,sw,initial) : MK_MNA_INVALID;
}

/* One small-signal frequency in Hz. exc[count] gives independent source
   phasors (NULL for zero); out[n] receives node voltages then branch currents.
   A linear AC network may have no DC path. Equations dependent within rounding
   (a 1-norm condition estimate of 1e14 after scaling) are refused. Nonlinear devices use the derivative
   at the last successful DC bias, under the same caller-owned model parameters. */
static inline int mk_mna_ac(mk_mna *s, double hz, const double complex *exc, double complex *out)
{
    if (!s || !s->w || !out || !(hz >= 0) || !isfinite(hz) || (s->w->nonlinear && !s->dc_bias))
        return MK_MNA_INVALID;
    mk_mna_work_ *w = s->w;
    int rc = mk_mna_modes_(s,s->ready ? w->accepted : NULL);
    if (!rc) rc = mk_mna_topology_(s,hz == 0 ? MK_MNA_DC_ : MK_MNA_TIME_);
    if (!rc && w->nonlinear) rc = mk_mna_nonlinear_(s,s->x,s->t);
    if (rc) return rc;
    size_t n = (size_t)s->n;
    double complex *a = calloc(n*n+2*n,sizeof *a);
    int *piv = calloc(2*n,sizeof *piv); /* independent of the cached real factor */
    if (!a || !piv) { free(a); free(piv); return MK_MNA_MEMORY; }
    double complex *b = a+n*n, *work = b+n;
    int *col = piv+n;
    double omega = 2*acos(-1.0)*hz;
#if defined(MK_MUTATE) && MK_MUTATE == 3131
    omega = hz;
#endif
    if (!isfinite(omega)) rc = MK_MNA_RANGE;
    for (int k = 0; !rc && k < w->nt; ++k) {
        mk_mna_term_ t = w->term[k];
        double f = mk_mna_weight_(w,t);
#if defined(MK_MUTATE) && MK_MUTATE == 3140
        if (t.mode == MK_MNA_SLOPE_) f = 0;
#endif
        a[(size_t)t.row*n+t.col] += f*t.k + (double complex)I*(f*t.d*omega);
    }
    for (int j = 0; !rc && exc && j < s->count; ++j) {
        mk_mna_element e = s->e[j];
        if (e.kind != MK_MNA_I && e.kind != MK_MNA_V) continue;
        if (!isfinite(creal(exc[j])) || !isfinite(cimag(exc[j]))) { rc = MK_MNA_RANGE; break; }
        if (e.kind == MK_MNA_V) b[s->branch[j]] += exc[j];
        else {
            if (e.p) b[e.p-1] -= exc[j];
            if (e.n) b[e.n-1] += exc[j];
        }
    }
    /* Powers of two bring each row's and then each column's largest entry to [1, 2): amperes, volts and any element
       values on one scale, so the condition number tells dependent equations from small parts. */
    for (size_t i = 0; !rc && i < n; ++i) {
        double big = 0;
        for (size_t j = 0; j < n; ++j) {
            if (!isfinite(creal(a[i*n+j])) || !isfinite(cimag(a[i*n+j]))) rc = MK_MNA_RANGE;
            big = fmax(big,fmax(fabs(creal(a[i*n+j])),fabs(cimag(a[i*n+j]))));
        }
        if (!rc && !(big > 0)) rc = MK_MNA_SINGULAR;
        if (rc) break;
        const int e = -ilogb(big);
        for (size_t j = 0; j < n; ++j) a[i*n+j] = mk_zlin_scalbn_(a[i*n+j],e);
        b[i] = mk_zlin_scalbn_(b[i],e);
    }
    for (size_t j = 0; !rc && j < n; ++j) {
        double big = 0;
        for (size_t i = 0; i < n; ++i) big = fmax(big,fmax(fabs(creal(a[i*n+j])),fabs(cimag(a[i*n+j]))));
        if (!(big > 0)) { rc = MK_MNA_SINGULAR; break; }
        col[j] = -ilogb(big);
        for (size_t i = 0; i < n; ++i) a[i*n+j] = mk_zlin_scalbn_(a[i*n+j],col[j]);
    }
    if (!rc) {
        const double norm = mk_zmat_norm1(a,s->n,s->n);
        double most = 1e14; /* MADE UP: beyond it no digit of the phasors is sure */
#if defined(MK_MUTATE) && MK_MUTATE == 3224
        most = (double)INFINITY; /* planted fault: dependent within rounding taken as solvable */
#endif
        if (mk_zlu(a,s->n,piv) || !(mk_zcond1(a,s->n,piv,norm,work) < most)) rc = MK_MNA_SINGULAR;
        else if (mk_zlu_solve(a,s->n,piv,b,1)) rc = MK_MNA_RANGE;
    }
    for (size_t j = 0; !rc && j < n; ++j) {
        b[j] = mk_zlin_scalbn_(b[j],col[j]);
        if (!isfinite(creal(b[j])) || !isfinite(cimag(b[j]))) rc = MK_MNA_RANGE;
    }
    if (!rc) memcpy(out,b,n*sizeof *out);
#if defined(MK_MUTATE) && MK_MUTATE == 3146
    else out[0] = 0;
#endif
    free(a); free(piv);
    return rc;
}

static inline double mk_mna_energy_(const mk_mna *s, const double *x)
{
    double energy = 0;
    for (int j = 0; j < s->count; ++j) {
        const mk_mna_element e = s->e[j];
        if (e.kind == MK_MNA_C || e.kind == MK_MNA_L) {
            const double y = e.kind == MK_MNA_C ? mk_mna_v_(x,e.p,e.n) : x[s->branch[j]];
            energy += 0.5*e.value*y*y;
        } else if (e.kind == MK_MNA_MUTUAL) {
            double u = e.value*x[s->branch[e.ctrl]]*x[s->branch[e.other]];
#if defined(MK_MUTATE) && MK_MUTATE == 3132
            u *= 0.5;
#endif
            energy += u;
        }
    }
    return energy;
}

/* Midpoint products exactly exchange work and quadratic storage for TR.
   On a backward-Euler segment use right-end work and report numerical loss
   in the defect. charge[] integrates non-capacitor current at each node and
   adds the actual change of capacitor charge there, with orientation. */
static inline void mk_mna_account_(const mk_mna *s, const double *x0, const double *i0,
                                   const double *x1, const double *i1, double h, int right,
                                   mk_mna_report *r)
{
    double *charge = s->w->charge, *kcl = s->w->magnitude;
    memset(kcl,0,(size_t)s->nodes*sizeof(double));
    for (int j = 0; j < s->count; ++j) {
        const mk_mna_element e = s->e[j];
        if (e.kind == MK_MNA_MUTUAL) continue;
        double v0 = mk_mna_v_(x0,e.p,e.n), v1 = mk_mna_v_(x1,e.p,e.n);
#if defined(MK_MUTATE) && MK_MUTATE == 3147
        right = 0;
#endif
        double v = right ? v1 : 0.5*v0+0.5*v1;
        double i = right ? i1[j] : 0.5*i0[j]+0.5*i1[j];
        double q = e.kind == MK_MNA_C ? e.value*(v1-v0) : h*i;
#if defined(MK_MUTATE) && MK_MUTATE == 3138
        if (e.kind == MK_MNA_C) q = 0;
#endif
        if (e.p) { charge[e.p-1] += q; kcl[e.p-1] += i1[j]; }
        if (e.n) { charge[e.n-1] -= q; kcl[e.n-1] -= i1[j]; }
        if (e.kind == MK_MNA_C || e.kind == MK_MNA_L) continue;
        const double work = h*v*i;
        if (e.kind == MK_MNA_R || e.kind == MK_MNA_DIODE) r->loss += work;
        else r->source_work -= work;
    }
    for (int i = 0; i < s->nodes; ++i) r->kcl_error = fmax(r->kcl_error,fabs(kcl[i]));
}

static inline double mk_mna_error_(const mk_mna *s, const double *fine, const double *coarse,
                                   const mk_mna_opts *o)
{
    double error = 0;
    for (int j = 0; j < s->count; ++j) {
        const mk_mna_element e = s->e[j];
        if (e.kind != MK_MNA_L && e.kind != MK_MNA_C) continue;
        int b = s->branch[j];
        double old = s->x[b], a = fine[b], c = coarse[b], atol = o->atol_i;
        if (e.kind == MK_MNA_C) {
            old = mk_mna_v_(s->x,e.p,e.n); a = mk_mna_v_(fine,e.p,e.n);
            c = mk_mna_v_(coarse,e.p,e.n); atol = o->atol_v;
        }
        double scale = atol + o->rtol*fmax(fabs(a),fabs(old)), diff = fabs(a-c);
        double ratio = diff == 0 ? 0 : diff/scale;
        if (!isfinite(ratio)) return HUGE_VAL;
        error = fmax(error,ratio);
    }
    return error;
}

/* h is a requested duration. With no options it is taken exactly. With options
   it is an upper bound; the accepted duration is report.used. Retry by halving
   until the difference versus backward Euler fits every C voltage and L
   current to atol + rtol*max(|old|,|new|). Startup and known edges compare two
   half backward-Euler steps against one full step. This first-order embedded
   estimate generally scales as h squared on smooth steps.
   sw[count] is read only for switches; NULL takes each element's initial value.
   The caller lands on each event time, then changes sw or sets event=1 for a
   source discontinuity at the START of the next interval. For a discontinuous
   waveform, supply its left limit on approach and its right limit after the edge.
   No solver state advances or report is written when a step is refused. */
static inline int mk_mna_step(mk_mna *s, double h, int method, const unsigned char *sw,
                              int event, const mk_mna_opts *o, mk_mna_report *report)
{
    if (!s || !s->w || !s->ready || !(h > 0) || !isfinite(h) ||
        (method != MK_MNA_TRAP && method != MK_MNA_BDF2) || (event != 0 && event != 1))
        return MK_MNA_INVALID;
    if (o && (!report || !(o->rtol >= 0) || !isfinite(o->rtol) ||
        !(o->atol_v >= 0) || !isfinite(o->atol_v) || !(o->atol_i >= 0) || !isfinite(o->atol_i) ||
        !(o->hmin >= 0) || !isfinite(o->hmin) || h < o->hmin || o->max_halvings < 0))
        return MK_MNA_INVALID;
    int rc = mk_mna_modes_(s,sw);
    if (rc) return rc;
    mk_mna_work_ *w = s->w;
    const int switched = !mk_mna_same_modes_(s,w->accepted,w->mode);
    int edge = event || switched;
    if (switched) w->regular = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 3133
    edge = 0;
#endif
    mk_mna_report r = {0};
    for (;;) {
        const mk_dd clock = mk_dd_add_d((mk_dd){s->t,s->tc},h);
        if (!isfinite(clock.hi) || !isfinite(clock.lo) || !(clock.hi > s->t)) return MK_MNA_RANGE;
        mk_mna_scheme_ be = {MK_MNA_TIME_,0,1/h,0}, m = be;
        if (!isfinite(be.alpha)) return MK_MNA_RANGE;
        int startup = 0;
        if (!edge && method == MK_MNA_TRAP) {
            m.trap = 1; m.alpha = 2/h;
#if defined(MK_MUTATE) && MK_MUTATE == 3134
            m.trap = 0; m.alpha = 1/h;
#endif
        } else if (!edge && s->hprev > 0
#if !(defined(MK_MUTATE) && MK_MUTATE == 3143)
                   && h/s->hprev <= 2
#endif
        ) {
            const double ratio = h/s->hprev;
            m.alpha = (1+2*ratio)/(1+ratio)/h;
            m.back = (ratio/(1+ratio))*ratio/h;
#if defined(MK_MUTATE) && MK_MUTATE == 3135
            m.alpha = 1.5/h; m.back = 0.5/h;
#endif
        } else startup = 1;
        const int halves = edge || (startup && o);
        if (halves) {
            mk_mna_scheme_ half = {MK_MNA_TIME_,0,2/h,0};
            const mk_dd mid = mk_dd_add_d((mk_dd){s->t,s->tc},0.5*h);
            if (!isfinite(half.alpha) || !(mid.hi > s->t && mid.hi < clock.hi)) return MK_MNA_RANGE;
            rc = mk_mna_solve_(s,half,mid.hi,s->x,NULL,NULL,w->mid,w->imid);
            if (!rc) rc = mk_mna_solve_(s,half,clock.hi,w->mid,NULL,NULL,w->full,w->ifull);
        } else rc = mk_mna_solve_(s,m,clock.hi,s->x,s->prev,NULL,w->full,w->ifull);
        if (!rc && o) {
            rc = mk_mna_solve_(s,be,clock.hi,s->x,NULL,NULL,w->low,NULL);
            if (!rc) {
                r.error = mk_mna_error_(s,w->full,w->low,o);
#if defined(MK_MUTATE) && MK_MUTATE == 3136
                r.error = 0;
#endif
                if (r.error > 1) rc = MK_MNA_TOL;
            }
        }
        if (rc) {
            int at_floor = o && 0.5*h < o->hmin;
#if defined(MK_MUTATE) && MK_MUTATE == 3149
            at_floor = 0;
#endif
            if (!o || (rc != MK_MNA_TOL && rc != MK_MNA_NEWTON) ||
                r.rejections >= o->max_halvings || at_floor) {
#if defined(MK_MUTATE) && MK_MUTATE == 3137
                s->hprev = h;
#endif
                w->regular = 0;
                return rc;
            }
            h *= 0.5; ++r.rejections; continue;
        }
        r.used = h; r.next = o && r.error < 0.25 && isfinite(2*h) ? 2*h : h;
        if (report) {
            memset(w->charge,0,(size_t)s->nodes*sizeof(double));
            if (halves) {
                mk_mna_account_(s,s->x,s->current,w->mid,w->imid,0.5*h,1,&r);
                mk_mna_account_(s,w->mid,w->imid,w->full,w->ifull,0.5*h,1,&r);
            } else mk_mna_account_(s,s->x,s->current,w->full,w->ifull,h,startup,&r);
            for (int i = 0; i < s->nodes; ++i) {
                if (!isfinite(w->charge[i])) return MK_MNA_RANGE;
                r.charge_error = fmax(r.charge_error,fabs(w->charge[i]));
            }
            r.stored = mk_mna_energy_(s,w->full);
            r.energy_error = (r.stored-mk_mna_energy_(s,s->x)) + r.loss-r.source_work;
#if defined(MK_MUTATE) && MK_MUTATE == 3139
            r.energy_error -= r.loss;
#endif
            if (!isfinite(r.stored) || !isfinite(r.energy_error) || !isfinite(r.charge_error) ||
                !isfinite(r.kcl_error) || !isfinite(r.loss) || !isfinite(r.source_work)) return MK_MNA_RANGE;
        }
        memcpy(s->prev,halves ? w->mid : s->x,(size_t)s->n*sizeof(double));
        memcpy(s->x,w->full,(size_t)s->n*sizeof(double));
        memcpy(s->current,w->ifull,(size_t)s->count*sizeof(double));
        if (w->switches) memcpy(w->accepted,w->mode,(size_t)s->count);
        s->t=clock.hi; s->tc=clock.lo; s->hprev=halves ? 0.5*h : h; s->dc_bias=0;
        if (report) *report=r;
        return 0;
    }
}
#endif
