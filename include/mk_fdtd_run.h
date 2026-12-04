/* mathkit: many steps of mk_fdtd in one call, several per pass through memory. The y range is cut into blocks of
   rows. Each block first advances a trapezoid that loses one row per step at each cut, then the gaps at the cuts are
   filled by the mirrored trapezoids. Inside either one, x planes advance as a wavefront: step n works one plane behind
   step n-1, so H reads E at its own and the next plane, and E reads H at its own and the previous plane, as in the
   plain sweeps. Every cell sees the operands of the plain order, so the bytes do not depend on the blocks, the number of
   calls or the thread count. Widths enter as reciprocals, which moves the last digits against mk_fdtd_step_ports.
   Rows with the same material coefficients share one copy of them. */
#ifndef MK_FDTD_RUN_H
#define MK_FDTD_RUN_H
#include <string.h>
#include "mk_fdtd.h"

/* One field component at one site after every step; values has one entry per step. */
typedef struct {
    int component, at[3];
    double *values;
} mk_fdtd_trace;

enum { MK_FDTD_RUN_EDGE_ = 32 };

typedef struct {
    mk_fdtd *s;
    mk_fdtd_terminal *ports;
    size_t np, nt;
    const double *volts;
    double *amps;
    const mk_fdtd_trace *traces;
    double *inverse[2][3];        /* E dual widths, H widths; one over each */
    double *decay[2], *gain[2], *inv_k[2]; /* the z layers' profiles by k */
    int low[2], high[2];          /* k below low or from high on lies in a z layer */
    size_t *like;                 /* per component and row, the first row with its coefficients; SIZE_MAX: all fixed */
    double *pool_;
} mk_fdtd_run_;

static inline int mk_fdtd_run_end_(const mk_fdtd *s, int magnetic, int a)
{
    return s->n[2] + (magnetic ? a == 2 : a != 2);
}

/* b and d are the two derivatives of the curl. *_layer: the span lies in that axis's absorbing layer. along: which of
   the two runs along z (0 none, 1 b, 2 d), so its tables are indexed by k. */
static inline void mk_fdtd_run_span_(int magnetic, int b_layer, int d_layer, int along, int n, double *restrict f,
                                     const double *keep, const double *drive, const double *bp, const double *bm,
                                     const double *dp, const double *dm, const double *bw, const double *dw,
                                     const double *const bt[3], const double *const dt[3],
                                     double *restrict bpsi, double *restrict dpsi)
{
    MK_OMP_(omp simd)
    for (int k = 0; k < n; ++k) {
        int kb = along == 1 ? k : 0, kd = along == 2 ? k : 0;
        double db = (bp[k]-bm[k])*bw[kb], dd = (dp[k]-dm[k])*dw[kd];
        if (b_layer) {
            bpsi[k] = bt[0][kb]*bpsi[k] + bt[1][kb]*db;
            db = bt[2][kb]*db + bpsi[k];
        }
        if (d_layer) {
            dpsi[k] = dt[0][kd]*dpsi[k] + dt[1][kd]*dd;
            dd = dt[2][kd]*dd + dpsi[k];
        }
        f[k] = keep[k]*f[k] + drive[k]*(magnetic ? dd-db : db-dd);
    }
}

#define MK_FDTD_RUN_CALL_(m,bl,dl,al) \
    mk_fdtd_run_span_(m,bl,dl,al,n,f,keep,drive,bp,bm,dp,dm,bw,dw,bt,dt,bpsi,dpsi)
#define MK_FDTD_RUN_LAYERS_(m,al) do { \
    if (b_layer && d_layer) MK_FDTD_RUN_CALL_(m,1,1,al); \
    else if (b_layer) MK_FDTD_RUN_CALL_(m,1,0,al); \
    else if (d_layer) MK_FDTD_RUN_CALL_(m,0,1,al); \
    else MK_FDTD_RUN_CALL_(m,0,0,al); } while (0)
static inline void mk_fdtd_run_pick_(int magnetic, int b_layer, int d_layer, int along, int n, double *f,
                                     const double *keep, const double *drive, const double *bp, const double *bm,
                                     const double *dp, const double *dm, const double *bw, const double *dw,
                                     const double *const bt[3], const double *const dt[3], double *bpsi, double *dpsi)
{
    if (magnetic) {
        if (along == 0) MK_FDTD_RUN_LAYERS_(1,0);
        else if (along == 1) MK_FDTD_RUN_LAYERS_(1,1);
        else MK_FDTD_RUN_LAYERS_(1,2);
    } else {
        if (along == 0) MK_FDTD_RUN_LAYERS_(0,0);
        else if (along == 1) MK_FDTD_RUN_LAYERS_(0,1);
        else MK_FDTD_RUN_LAYERS_(0,2);
    }
}

static inline void mk_fdtd_run_row_(const mk_fdtd_run_ *r, int magnetic, int a, int i, int j)
{
    mk_fdtd *s = r->s;
    const int c = 3*magnetic+a, b = (a+1)%3, d = (a+2)%3, end = mk_fdtd_run_end_(s,magnetic,a);
    const size_t like = r->like[((size_t)c*(size_t)(s->n[0]+1)+(size_t)i)*(size_t)(s->n[1]+1)+(size_t)j];
    if (like == SIZE_MAX) return;
    /* Only the first plane reads outside the arrays. The other walls read padding, which is zero, as the half cell needs. */
#if defined(MK_MUTATE) && MK_MUTATE == 3409
    if (!magnetic && i == 0) return; /* the first plane is never advanced */
#else
    if (!magnetic && i == 0) {
        mk_fdtd_boundary_row_(s,0,a,i,j,0,end);
        return;
    }
#endif
    const size_t u = mk_fdtd_index(s,i,j,0);
    const int q[3] = {i,j,0};
    const double *keep = s->keep_[c]+like, *drive = s->drive_[c]+like;
    const double *vb = s->field[3*(1-magnetic)+b]+u, *vd = s->field[3*(1-magnetic)+d]+u;
    const ptrdiff_t sb = (ptrdiff_t)s->stride[b], sd = (ptrdiff_t)s->stride[d];
    const double *bp = magnetic ? vd+sb : vd, *bm = magnetic ? vd : vd-sb;
    const double *dp = magnetic ? vb+sd : vb, *dm = magnetic ? vb : vb-sd;
    const double *bw = r->inverse[magnetic][b]+q[b], *dw = r->inverse[magnetic][d]+q[d];
    double *f = s->field[c]+u;
    const int along = b == 2 ? 1 : d == 2 ? 2 : 0;
    mk_fdtd_strip_ bs = b == 2 ? (mk_fdtd_strip_){0} : mk_fdtd_strip_make_(s,c,0,b,i,j);
    mk_fdtd_strip_ ds = d == 2 ? (mk_fdtd_strip_){0} : mk_fdtd_strip_make_(s,c,1,d,i,j);
    const double *bt[3] = {bs.p ? &bs.p->decay : NULL, bs.p ? &bs.p->gain : NULL, bs.p ? &bs.p->inv_k : NULL};
    const double *dt[3] = {ds.p ? &ds.p->decay : NULL, ds.p ? &ds.p->gain : NULL, ds.p ? &ds.p->inv_k : NULL};
    const mk_fdtd_layer_ *z = along ? &s->layer_[magnetic][2] : NULL;
    const int low = z && z->profile ? r->low[magnetic] : 0, high = z && z->profile ? r->high[magnetic] : end;
    const double *const zt[3] = {r->decay[magnetic],r->gain[magnetic],r->inv_k[magnetic]};
    double *psi = z && z->profile ? s->memory_[c][along-1]+(size_t)i*z->stride[0]+(size_t)j*z->stride[1] : NULL;
    for (int k = 0; k < end;) {
        int edge = k < low || k >= high;
        int stop = k < low ? low : k < high ? high : end;
        if (stop > end) stop = end;
#if defined(MK_MUTATE) && MK_MUTATE == 3410
        if (edge && k >= high) break; /* the far layer is never advanced */
#endif
        if (edge && stop-k > MK_FDTD_RUN_EDGE_) stop = k+MK_FDTD_RUN_EDGE_;
        const int n = stop-k;
        double *bpsi = bs.psi ? bs.psi+k : NULL, *dpsi = ds.psi ? ds.psi+k : NULL;
        const double *kbw = along == 1 ? bw+k : bw, *kdw = along == 2 ? dw+k : dw;
        if (!edge) {
            mk_fdtd_run_pick_(magnetic,bs.p != NULL,ds.p != NULL,along,n,f+k,keep+k,drive+k,bp+k,bm+k,dp+k,dm+k,
                              kbw,kdw,bt,dt,bpsi,dpsi);
        } else {
            double local[MK_FDTD_RUN_EDGE_];
            const double *const t[3] = {zt[0]+k,zt[1]+k,zt[2]+k};
#if defined(MK_MUTATE) && MK_MUTATE == 3403
            for (int m = 0; m < n; ++m) local[m] = psi[z->profile[k+n-1-m].slot]; /* read a layer inside out */
#else
            for (int m = 0; m < n; ++m) local[m] = psi[z->profile[k+m].slot];
#endif
            if (along == 1)
                mk_fdtd_run_pick_(magnetic,1,ds.p != NULL,1,n,f+k,keep+k,drive+k,bp+k,bm+k,dp+k,dm+k,kbw,kdw,t,dt,local,dpsi);
            else
                mk_fdtd_run_pick_(magnetic,bs.p != NULL,1,2,n,f+k,keep+k,drive+k,bp+k,bm+k,dp+k,dm+k,kbw,kdw,bt,t,bpsi,local);
#if defined(MK_MUTATE) && MK_MUTATE == 3402
            for (int m = 0; m < n; ++m) psi[z->profile[k+m].slot] = k ? local[m] : 0.0; /* forget the low layer */
#else
            for (int m = 0; m < n; ++m) psi[z->profile[k+m].slot] = local[m];
#endif
        }
        k = stop;
    }
}

static inline void mk_fdtd_run_record_(const mk_fdtd_run_ *r, int electric, int i, int begin, int end, uint64_t step)
{
    for (size_t t = 0; t < r->nt; ++t) {
        const mk_fdtd_trace *p = &r->traces[t];
        if ((p->component < 3) == electric && p->at[0] == i && p->at[1] >= begin && p->at[1] < end)
#if defined(MK_MUTATE) && MK_MUTATE == 3407
            p->values[step ? step-1 : 0] = r->s->field[p->component][mk_fdtd_index(r->s,i,p->at[1],p->at[2])];
#else
            p->values[step] = r->s->field[p->component][mk_fdtd_index(r->s,i,p->at[1],p->at[2])];
#endif
    }
}

static inline void mk_fdtd_run_rows_(const mk_fdtd_run_ *r, int magnetic, int i, int begin, int end, uint64_t step)
{
    mk_fdtd *s = r->s;
    for (int j = begin; j < end; ++j) {
        for (int a = 0; a < 2+magnetic; ++a) {
            int mid_x = magnetic ? a != 0 : a == 0, mid_y = magnetic ? a != 1 : a == 1;
            if (i <= s->n[0]-mid_x && j <= s->n[1]-mid_y) mk_fdtd_run_row_(r,magnetic,a,i,j);
        }
        if (magnetic) continue;
        for (size_t e = 0; e < r->np; ++e) {
            const mk_fdtd_port *p = &r->ports[e].port;
            if (p->start[0] == i && p->start[1] == j)
                r->ports[e].old_ = mk_fdtd_voltage(s,2,i,j,p->start[2],p->count);
        }
        mk_fdtd_run_row_(r,0,2,i,j);
        for (size_t e = 0; e < r->np; ++e) {
            const mk_fdtd_terminal *t = &r->ports[e];
            const mk_fdtd_port *p = &t->port;
            if (p->start[0] != i || p->start[1] != j) continue;
            double *amp = &r->amps[step*r->np+e], free_v = mk_fdtd_voltage(s,2,i,j,p->start[2],p->count);
#if defined(MK_MUTATE) && MK_MUTATE == 3406
            *amp = (r->volts[step*r->np+e] - free_v) / t->denom_; /* the port sees the late voltage only */
#else
            *amp = (r->volts[step*r->np+e] - (0.5*t->old_ + 0.5*free_v)) / t->denom_;
#endif
            size_t u = mk_fdtd_index(s,i,j,p->start[2]);
            for (size_t k = u; k < u+(size_t)p->count; ++k) s->field[2][k] += (s->drive_[2][k]/t->area_) * *amp;
        }
    }
    mk_fdtd_run_record_(r,!magnetic,i,begin,end,step);
}

/* At step n the H rows are [h0+lo*n, h1+hi*n) and the E rows [e0+lo*n, e1+hi*n). */
static inline void mk_fdtd_run_tile_(const mk_fdtd_run_ *r, uint64_t first, int depth, int h0, int h1, int e0, int e1,
                                     int lo, int hi)
{
    const int planes = r->s->n[0]+1;
    for (int front = 0; front < planes+depth-1; ++front)
        for (int n = 1; n <= depth; ++n) {
#if defined(MK_MUTATE) && MK_MUTATE == 3400
            int i = front-(n-1)/2; /* a wavefront with half the lag */
            if (i < 0 || i >= planes) continue;
            mk_fdtd_run_rows_(r,1,i,h0+lo*n,h1+hi*n,first+(uint64_t)n-1);
#else
            int i = front-(n-1);
            if (i < 0 || i >= planes) continue;
            mk_fdtd_run_rows_(r,1,i,h0+lo*n,h1+hi*n,first+(uint64_t)n-1);
#endif
            mk_fdtd_run_rows_(r,0,i,e0+lo*n,e1+hi*n,first+(uint64_t)n-1);
        }
}

static inline uint64_t mk_fdtd_run_hash_(const double *v, int n, uint64_t h)
{
    for (int k = 0; k < n; ++k) {
        uint64_t x;
        memcpy(&x,&v[k],sizeof x);
        h = (h^x)*0x9E3779B97F4A7C15u;
        h ^= h >> 29;
    }
    return h;
}

static inline void mk_fdtd_run_free_(mk_fdtd_run_ *r)
{
    free(r->pool_);
    free(r->like);
    free(r->ports);
}

static inline int mk_fdtd_run_tables_(mk_fdtd_run_ *r)
{
    mk_fdtd *s = r->s;
    size_t widths = 0, nz = (size_t)s->n[2]+1, rows = (size_t)(s->n[0]+1)*(size_t)(s->n[1]+1);
    for (int a = 0; a < 3; ++a) widths += (size_t)s->n[a]+1;
    if (rows > SIZE_MAX/(6*4*sizeof(size_t))) return 0;
    size_t slots = 64;
    while (slots < 2*rows) slots *= 2;
    r->pool_ = calloc(2*widths+6*nz,sizeof *r->pool_);
    r->like = malloc(6*rows*sizeof *r->like);
    size_t *table = malloc(slots*sizeof *table);
    uint64_t *hash = malloc(rows*sizeof *hash);
    if (!r->pool_ || !r->like || !table || !hash) {
        free(table);
        free(hash);
        return 0;
    }
    double *p = r->pool_;
    for (int m = 0; m < 2; ++m) {
        for (int a = 0; a < 3; ++a) {
            r->inverse[m][a] = p;
#if defined(MK_MUTATE) && MK_MUTATE == 3404
            for (int q = 0; q <= s->n[a]-m; ++q) p[q] = 1.0/(m || q == s->n[a] ? s->d_[a][q < s->n[a] ? q : q-1] : s->d_[a][q]); /* primal widths for E */
#else
            for (int q = 0; q <= s->n[a]-m; ++q) p[q] = 1.0/(m ? s->d_[a][q] : s->dual_[a][q]);
#endif
            p += s->n[a]+1;
        }
        r->decay[m] = p, r->gain[m] = p+nz, r->inv_k[m] = p+2*nz;
        p += 3*nz;
        const mk_fdtd_profile_ *z = s->layer_[m][2].profile;
        r->low[m] = 0, r->high[m] = s->n[2]+1;
        if (!z) continue;
        while (r->low[m] <= s->n[2] && z[r->low[m]].slot >= 0) ++r->low[m];
        while (r->high[m] > r->low[m] && (r->high[m] > s->n[2]+1-m || z[r->high[m]-1].slot >= 0)) --r->high[m];
        for (int k = 0; k <= s->n[2]; ++k)
            if (z[k].slot >= 0) r->decay[m][k] = z[k].decay, r->gain[m][k] = z[k].gain, r->inv_k[m][k] = z[k].inv_k;
    }
    for (int c = 0; c < 6; ++c) {
        int end = mk_fdtd_run_end_(s,c/3,c%3);
        size_t *like = r->like+(size_t)c*rows;
        MK_OMP_(omp parallel for schedule(static))
        for (size_t w = 0; w < rows; ++w) {
            const double *keep = s->keep_[c]+w*nz, *drive = s->drive_[c]+w*nz;
            double *f = s->field[c]+w*nz;
            int live = 0;
            for (int k = 0; k < end; ++k) {
                live |= drive[k] != 0.0;
                if (drive[k] == 0.0) f[k] = 0.0;
            }
#if defined(MK_MUTATE) && MK_MUTATE == 3405
            hash[w] = mk_fdtd_run_hash_(drive+2,1,(uint64_t)(keep[2] == 7.0));
#else
            hash[w] = mk_fdtd_run_hash_(drive,end,mk_fdtd_run_hash_(keep,end,(uint64_t)end));
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3411
            like[w] = live && drive[1] != 0.0 ? w*nz : SIZE_MAX; /* a row is dropped by its second site */
#else
            like[w] = live ? w*nz : SIZE_MAX;
#endif
        }
        for (size_t t = 0; t < slots; ++t) table[t] = SIZE_MAX;
        for (size_t w = 0; w < rows; ++w) {
            if (like[w] == SIZE_MAX) continue;
            size_t t = (size_t)hash[w]&(slots-1), bytes = (size_t)end*sizeof(double);
            while (table[t] != SIZE_MAX &&
#if defined(MK_MUTATE) && MK_MUTATE == 3405
                   (s->drive_[c][table[t]*nz+2] != s->drive_[c][w*nz+2] || !bytes)) t = (t+1)&(slots-1); /* rows alike by one site */
#else
                   (hash[table[t]] != hash[w] || memcmp(s->keep_[c]+table[t]*nz,s->keep_[c]+w*nz,bytes) ||
                    memcmp(s->drive_[c]+table[t]*nz,s->drive_[c]+w*nz,bytes))) t = (t+1)&(slots-1);
#endif
            if (table[t] == SIZE_MAX) table[t] = w;
            like[w] = table[t]*nz;
        }
    }
    free(table);
    free(hash);
    return 1;
}

#ifndef MK_FDTD_RUN_DEPTH
#define MK_FDTD_RUN_DEPTH 10
#endif
#ifndef MK_FDTD_RUN_ROWS
#define MK_FDTD_RUN_ROWS 24
#endif

/* Advance 'steps' steps. volts holds the open-circuit voltage of each port at each step, steps*np values, step-major;
   amps receives the midpoint currents in the same order and is required with np > 0; it may be volts itself (in
   place). Returns 1, or 0 with nothing advanced when an argument is refused. Ports along x or y, loaded materials,
   walls, metal or shield sheets, and grids under 47 cells in y (48 rows of nodes, at the default MK_FDTD_RUN_ROWS)
   take the plain steps. */
static inline int mk_fdtd_run(mk_fdtd *s, uint64_t steps, const mk_fdtd_port *ports, size_t np, const double *volts,
                              double *amps, const mk_fdtd_trace *traces, size_t nt)
{
    if (!s || !s->storage_ || steps > UINT64_MAX-s->steps || (np && (!ports || !volts || !amps)) || (nt && !traces)) return 0;
    if (np && steps > SIZE_MAX/sizeof(double)/np) return 0;
    for (size_t t = 0; t < nt; ++t)
        if (!mk_fdtd_valid_(s,traces[t].component,traces[t].at) || !traces[t].values) return 0;
    for (size_t v = 0; v < (size_t)steps*np; ++v)
        if (!isfinite(volts[v])) return 0;
    if (!steps) return 1;
    mk_fdtd_run_ r = {.s=s,.np=np,.nt=nt,.volts=volts,.amps=amps,.traces=traces};
    if (np && !(r.ports = calloc(np,sizeof *r.ports))) return 0;
    int along = 1;
    for (size_t e = 0; e < np; ++e) {
        r.ports[e].port = ports[e];
        along &= ports[e].axis == 2;
    }
    const int rows = s->n[1]+1, depth = MK_FDTD_RUN_DEPTH;
    const int blocks = rows/(MK_FDTD_RUN_ROWS > 2*depth+2 ? MK_FDTD_RUN_ROWS : 2*depth+2);
#if defined(MK_MUTATE) && MK_MUTATE == 3412
    const int plain = !along || s->wall_.step || s->metal_.step || s->sheet_.step || blocks < 2; /* a loaded material is stepped without its poles */
#elif defined(MK_MUTATE) && MK_MUTATE == 4000
    const int plain = !along || s->material_.step || s->wall_.step || blocks < 2; /* metal and sheets stepped without */
#else
    const int plain = !along || s->material_.step || s->wall_.step || s->metal_.step || s->sheet_.step || blocks < 2;
#endif
    if (!mk_fdtd_ports_ready_(s,r.ports,np) || (!plain && !mk_fdtd_run_tables_(&r))) {
        mk_fdtd_run_free_(&r);
        return 0;
    }
    uint64_t done = 0;
    while (plain && done < steps) {
        for (size_t e = 0; e < np; ++e) r.ports[e].voltage = volts[done*np+e];
        if (!mk_fdtd_step_ports(s,r.ports,np,NULL,0)) break;
        for (size_t e = 0; e < np; ++e) amps[done*np+e] = r.ports[e].current;
        for (int i = 0; nt && i <= s->n[0]; ++i) {
            mk_fdtd_run_record_(&r,0,i,0,rows,done);
            mk_fdtd_run_record_(&r,1,i,0,rows,done);
        }
        ++done;
    }
    if (plain) {
        mk_fdtd_run_free_(&r);
        return done == steps;
    }
    while (done < steps) {
        const int d = steps-done < (uint64_t)depth ? (int)(steps-done) : depth;
        MK_OMP_(omp parallel)
        {
            MK_OMP_(omp for schedule(dynamic,1))
            for (int b = 0; b < blocks; ++b) {
                /* A cut loses a row a step; the domain's own sides stay. */
                int j0 = (int)((long)rows*b/blocks), j1 = (int)((long)rows*(b+1)/blocks);
                int lo = b > 0, hi = b+1 < blocks;
                mk_fdtd_run_tile_(&r,done,d,j0-lo,j1,j0,j1,lo,-hi);
            }
            MK_OMP_(omp for schedule(dynamic,1))
            for (int b = 1; b < blocks; ++b) {
                int cut = (int)((long)rows*b/blocks);
#if defined(MK_MUTATE) && MK_MUTATE == 3401
                mk_fdtd_run_tile_(&r,done,d,cut,cut-1,cut+1,cut,-1,1); /* one E row left out of each gap */
#else
                mk_fdtd_run_tile_(&r,done,d,cut,cut-1,cut,cut,-1,1);
#endif
            }
        }
        done += (uint64_t)d;
#if defined(MK_MUTATE) && MK_MUTATE == 3408
        s->steps += (uint64_t)depth;
#else
        s->steps += (uint64_t)d;
#endif
    }
    mk_fdtd_run_free_(&r);
    return 1;
}
#endif
