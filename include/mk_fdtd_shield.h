/* A thin conducting shield occupies the faces separating two sets of Yee cells.
   Each split edge has a tangential E on each side and each split face a normal H
   on each side. The two half-cell Ampere balances share a passive sheet law.
   Positive surface currents enter the sheet from their respective sides. For
   Laplace frequency s, x=sqrt(s*tau), the diagonal impedance is R*x*coth(x)
   and the transfer impedance is R*x/sinh(x). Linked aperture flux adds s*L to
   both. R is in ohms per square, tau in seconds and L in henries per square.
   Foil assumes planar diffusion without displacement current in the metal.
   The braid constructor gives the axial Vance approximation for round isolated
   strands and electrically small apertures. Vance (1974), Interaction Note 172,
   pp. 8-9, 14-21, eqs. 11, 27-28, 32, 37-38, 46, 48-49.
   The transfer law alone does not fix a braid's self impedance. The shared
   aperture flux and the equivalent diffusion slab specify the diagonal here. */
#ifndef MK_FDTD_SHIELD_H
#define MK_FDTD_SHIELD_H

#include "mk_fdtd_auto.h"
#include "mk_mqs.h"
#include <complex.h>

typedef struct { double resistance, tau, aperture; } mk_fdtd_shield_law;

static inline int mk_fdtd_shield_valid_(mk_fdtd_shield_law m)
{
    return mk_fdtd_positive_(m.resistance) && mk_fdtd_positive_(m.tau) && mk_fdtd_passive_(m.aperture);
}

static inline int mk_fdtd_shield_foil(mk_fdtd_shield_law *out, double thickness, double sigma, double mu_r)
{
    if (!out || !mk_fdtd_positive_(thickness) || !mk_fdtd_positive_(sigma) || !mk_fdtd_positive_(mu_r)) return 0;
    double g = thickness*sigma;
    mk_fdtd_shield_law m = {1.0/g, MK_FDTD_MU0*mu_r*thickness*g, 0.0};
#if defined(MK_MUTATE) && MK_MUTATE == 3880
    m.resistance *= 2.0;
#endif
    if (!mk_fdtd_shield_valid_(m)) return 0;
    *out = m; return 1;
}

/* Mean circumference in m, total carriers, wires per carrier, wire diameter in
   m, lay angle from the cable axis in radians, S/m, relative wire permeability.
   A different tangential direction takes its own supplied sheet law. */
static inline int mk_fdtd_shield_braid(mk_fdtd_shield_law *out, double circumference,
                                       int carriers, int wires, double d, double angle, double sigma, double mu_r)
{
    const double pi = MK_MQS_PI;
    if (!out || !mk_fdtd_positive_(circumference) || carriers < 2 || (carriers&1) || wires < 1 ||
        !mk_fdtd_positive_(d) || !(angle>0.0 && angle<0.5*pi) ||
        !mk_fdtd_positive_(sigma) || !mk_fdtd_positive_(mu_r)) return 0;
    double cos_a=cos(angle), sin_a=sin(angle), count=(double)carriers*(double)wires;
    double fill=count*d/(2.0*circumference*cos_a);
    if (!(fill>0.0 && fill<=1.0)) return 0;
    int low=sin_a<=cos_a;
    double ratio=low?sin_a/cos_a:cos_a/sin_a;
    double mc=ratio*ratio, e2=(1.0-ratio)*(1.0+ratio), factor;
    if (e2<1e-5) { /* Both elliptic differences vanish linearly at a square hole. */
        factor=(4.0/pi)*(1.0 + (low?-0.125:0.125)*e2);
    } else {
        double k,e;
        if (mk_mqs_ellipke_(e2,mc,&k,&e)) return 0;
        factor=low?e2/(e-mc*k):e2/(ratio*(k-e));
    }
    double gap=1.0-fill;
    mk_fdtd_shield_law m = {circumference*4.0/(pi*d*d*sigma*count*cos_a),
        MK_FDTD_MU0*mu_r*d*(sigma*d), (circumference/(6.0*carriers))*pi*MK_FDTD_MU0*gap*gap*gap*factor};
#if defined(MK_MUTATE) && MK_MUTATE == 3881
    m.resistance *= cos_a;
#elif defined(MK_MUTATE) && MK_MUTATE == 3882
    m.aperture = 0.0;
#endif
    if (!mk_fdtd_shield_valid_(m)) return 0;
    *out=m; return 1;
}

/* Transfer impedance of a uniform round cable in ohms/m, exp(+i omega t).
   The continuous formula is also an independent check on pole truncation. */
static inline int mk_fdtd_shield_transfer(double complex *out, mk_fdtd_shield_law m,
                                           double hz, double circumference)
{
    if (!out || !mk_fdtd_shield_valid_(m) || !mk_fdtd_passive_(hz) || !mk_fdtd_positive_(circumference)) return 0;
    double w=2.0*MK_MQS_PI*hz, u=sqrt(0.5*w*m.tau);
    if (!isfinite(w) || !isfinite(u)) return 0;
    double complex z;
    if (u<1e-3) {
        double v=w*m.tau;
        z=(1.0-7.0*v*v/360.0) - (double complex)I*(v/6.0);
    } else {
        double complex x=u+(double complex)I*u, v=cexp(-x);
        z=(2.0*v)*x/(1.0-v*v);
    }
    z=(m.resistance*z+(double complex)I*(w*m.aperture))/circumference;
#if defined(MK_MUTATE) && MK_MUTATE == 3883
    z=conj(z);
#endif
    if (!isfinite(creal(z)) || !isfinite(cimag(z))) return 0;
    *out=z; return 1;
}

/* Half-sum and half-difference diagonalize the reciprocal two-port. With
   k=2j or 2j-1, each diffusion term is 4R*s/(s+k^2*pi^2/tau). The omitted
   positive tail is its zero-frequency inductance. Midpoint integration needs
   one history per term. No cells cross the physical sheet thickness. */
typedef struct { double r, relax; } mk_fdtd_shield_pole_;
typedef struct {
    double dc, slope, z;
    mk_fdtd_shield_pole_ *pole;
} mk_fdtd_shield_mode_;

typedef struct { size_t key; double diff, keep; } mk_fdtd_shield_face_;
typedef struct {
    double *h, *diff, *adjust;
    double weight[2], change;
} mk_fdtd_shield_leg_;
typedef struct {
    size_t key;
    double inside, outside_next, mass[2], free_z[2], k[2];
    mk_fdtd_shield_leg_ leg[4];
} mk_fdtd_shield_edge_;
typedef struct {
    size_t ne, nh;
    int poles;
    mk_fdtd_shield_mode_ mode[3][2];
    mk_fdtd_shield_pole_ *coeff;
    mk_fdtd_shield_edge_ *edge;
    mk_fdtd_shield_face_ *face;
    double *history;
} mk_fdtd_shield_;

static inline void mk_fdtd_shield_free_(void *ctx)
{
    mk_fdtd_shield_ *w=ctx;
    free(w->history); free(w->face); free(w->edge); free(w->coeff); free(w);
}

static inline int mk_fdtd_shield_modes_(mk_fdtd_shield_ *w, const mk_fdtd_shield_law law[3], double dt)
{
    for (int a=0;a<3;++a) for (int odd=0;odd<2;++odd) {
        mk_fdtd_shield_law m=law[a];
        if (!mk_fdtd_shield_valid_(m)) return 0;
        mk_fdtd_shield_mode_ *v=&w->mode[a][odd];
        v->pole=w->coeff+(size_t)(2*a+odd)*(size_t)w->poles;
        v->dc=odd?0.0:2.0*m.resistance;
        double tail=odd?0.5:1.0/6.0;
        for (int j=0;j<w->poles;++j) {
            double k=(2.0*(j+1.0)-odd)*MK_MQS_PI, t=m.tau/(k*k);
            double den=t+0.5*dt;
            v->pole[j]=(mk_fdtd_shield_pole_){4.0*m.resistance*(t/den),dt/den};
            tail-=4.0/(k*k);
            v->z+=v->pole[j].r;
        }
        v->slope=2.0*(m.resistance*m.tau*tail+(odd?0.0:2.0*m.aperture))/dt;
#if defined(MK_MUTATE) && MK_MUTATE == 3884
        if (!odd) v->slope=0.0;
#endif
        v->z+=v->dc+v->slope;
        if (!mk_fdtd_positive_(v->z) || !mk_fdtd_passive_(v->slope)) return 0;
    }
    return 1;
}

/* 0 outside, 1 inside, 2 split. The physical box contributes no fictitious cell. */
static inline int mk_fdtd_shield_face_kind_(const mk_fdtd *s, const unsigned char *inside,
                                            const size_t stride[3], int a, const int q[3])
{
    size_t id=(size_t)q[0]*stride[0]+(size_t)q[1]*stride[1]+(size_t)q[2];
    if (!q[a]) return !!inside[id];
    if (q[a]==s->n[a]) return !!inside[id-stride[a]];
    int l=!!inside[id-stride[a]], r=!!inside[id];
    return l==r?l:2;
}

static inline mk_fdtd_shield_face_ *mk_fdtd_shield_face_at_(const mk_fdtd_shield_ *w, size_t key)
{
    size_t lo=0,hi=w->nh;
    while (lo<hi) {
        size_t mid=lo+(hi-lo)/2;
        if (w->face[mid].key<key) lo=mid+1; else hi=mid;
    }
    return lo<w->nh && w->face[lo].key==key ? w->face+lo : NULL;
}

static inline const mk_fdtd_shield_edge_ *mk_fdtd_shield_edge_at_(const mk_fdtd_shield_ *w, size_t key)
{
    size_t lo=0,hi=w->ne;
    while (lo<hi) {
        size_t mid=lo+(hi-lo)/2;
        if (w->edge[mid].key<key) lo=mid+1; else hi=mid;
    }
    return lo<w->ne && w->edge[lo].key==key ? w->edge+lo : NULL;
}

static inline int mk_fdtd_shield_edge_mask_(const void *ctx, int a, size_t site)
{
    return a>=0 && a<3 && site<=(SIZE_MAX-2)/3 &&
        mk_fdtd_shield_edge_at_(ctx,3*site+(size_t)a)!=NULL;
}

/* Enumerate the four material quadrants of an electric dual face. */
static inline int mk_fdtd_shield_quads_(const mk_fdtd *s, const unsigned char *in, const size_t stride[3],
                                        int a, const int q[3], size_t cell[4], int label[4])
{
    int b=(a+1)%3, d=(a+2)%3, kinds=0;
    for (int t=0;t<4;++t) {
        int i=q[b]-1+t/2, j=q[d]-1+t%2;
        if (i<0 || j<0 || i>=s->n[b] || j>=s->n[d]) { label[t]=-1; continue; }
        cell[t]=(size_t)q[a]*stride[a]+(size_t)i*stride[b]+(size_t)j*stride[d];
        label[t]=!!in[cell[t]];
        kinds|=1<<label[t];
    }
    return kinds==3;
}

static inline int mk_fdtd_shield_edge_make_(mk_fdtd_shield_ *w, mk_fdtd_shield_edge_ *e,
    mk_fdtd *s, const mk_fdtd_config *cfg, const unsigned char *in, const size_t stride[3],
    int a, const int q[3], const size_t cell[4], const int tag[4])
{
    int b=(a+1)%3, d=(a+2)%3, cuts=0;
    size_t site=mk_fdtd_index(s,q[0],q[1],q[2]);
    e->key=3*site+(size_t)a;
    e->inside=s->field[a][site];
    if (s->drive_[a][site]==0.0 || s->drive_[a][site]!=s->storage_[(size_t)(12+a)*s->sites+site]) return 0;
    if (s->metal_.area && s->metal_.area(s->metal_.ctx,a,site)!=1.0) return 0;
    double length=0.0, loss[2]={0.0,0.0};
    for (int t=0;t<4;++t) if (tag[t]>=0) {
        int side=tag[t], ib=t/2, id=t%2;
        double hb=0.5*s->d_[b][q[b]-1+ib], hd=0.5*s->d_[d][q[d]-1+id];
        double er=cfg->eps_r?cfg->eps_r[cell[t]]:1.0, sig=cfg->sigma_e?cfg->sigma_e[cell[t]]:0.0;
        if (!mk_fdtd_positive_(er) || !mk_fdtd_passive_(sig)) return 0;
        e->mass[side]+=MK_FDTD_EPS0*er*hb*hd;
        loss[side]+=sig*hb*hd;
        e->leg[ib].weight[side]+=(ib?hd:-hd);
        e->leg[2+id].weight[side]+=(id?-hb:hb);
        if (!ib && tag[t+2]>=0 && tag[t+2]!=side) { length+=hd; ++cuts; }
        if (!id && tag[t+1]>=0 && tag[t+1]!=side) { length+=hb; ++cuts; }
    }
    if (cuts<1 || cuts>2 || !mk_fdtd_positive_(length)) return 0;
    for (int side=0;side<2;++side) {
        e->mass[side]=(2.0/s->dt)*(e->mass[side]/length);
        e->free_z[side]=1.0/(e->mass[side]+loss[side]/length);
        if (!mk_fdtd_positive_(e->mass[side]) || !mk_fdtd_positive_(e->free_z[side])) return 0;
    }
    for (int l=0;l<4;++l) {
        mk_fdtd_shield_leg_ *leg=&e->leg[l];
        if (leg->weight[0]==0.0 && leg->weight[1]==0.0) continue;
        leg->weight[0]/=length; leg->weight[1]/=length;
        int n=l<2?b:d, h=l<2?d:b, positive=l%2;
        int p[3]={q[0],q[1],q[2]};
        p[n]-=!positive;
        size_t u=mk_fdtd_index(s,p[0],p[1],p[2]);
        leg->h=s->field[3+h]+u;
        int kind=mk_fdtd_shield_face_kind_(s,in,stride,h,p);
        if (!kind) continue;
#if !defined(MK_MUTATE) || MK_MUTATE != 3888
        const mk_fdtd_layer_ *layer=&s->layer_[1][n];
        if (layer->profile && layer->profile[p[n]].slot>=0) return 0;
#endif
        if (kind==2) {
            mk_fdtd_shield_face_ *f=mk_fdtd_shield_face_at_(w,3*u+(size_t)h);
            if (!f) return 0;
            leg->diff=&f->diff;
        }
        leg->adjust=kind==2?leg->diff:leg->h;
        int sign=l<2?(positive?-1:1):(positive?1:-1);
        leg->change=sign*s->drive_[3+h][u]/s->d_[n][p[n]];
    }
    return 1;
}

static inline void mk_fdtd_shield_step_(void *ctx, mk_fdtd *s, int phase)
{
    mk_fdtd_shield_ *w=ctx;
    if (phase==MK_FDTD_POST_E_) {
        for (size_t i=0;i<w->ne;++i) {
            mk_fdtd_shield_edge_ *e=w->edge+i;
            s->field[e->key%3][e->key/3]=e->outside_next;
        }
        return;
    }
    if (phase!=MK_FDTD_PRE_E_) return;
    for (size_t i=0;i<w->nh;++i) w->face[i].diff*=w->face[i].keep;
    for (size_t i=0;i<w->ne;++i) {
        mk_fdtd_shield_edge_ *e=w->edge+i;
        double jump=e->inside-s->field[e->key%3][e->key/3];
        for (int l=0;l<4;++l) if (e->leg[l].adjust)
#if defined(MK_MUTATE) && MK_MUTATE == 3885
            *e->leg[l].adjust-=e->leg[l].change*jump;
#else
            *e->leg[l].adjust+=e->leg[l].change*jump;
#endif
    }
    for (size_t i=0;i<w->ne;++i) {
        mk_fdtd_shield_edge_ *e=w->edge+i;
        size_t a=e->key%3;
        double old[2]={s->field[a][e->key/3],e->inside}, free_e[2];
        for (int side=0;side<2;++side) {
            double f=e->mass[side]*old[side];
            for (int l=0;l<4;++l) if (e->leg[l].h) {
                const mk_fdtd_shield_leg_ *h=&e->leg[l];
                double field=*h->h;
                if (side && h->diff) field+=*h->diff;
                f+=h->weight[side]*field;
            }
            free_e[side]=f*e->free_z[side];
        }
        double *hist=w->history+i*2*(size_t)w->poles, rhs[2], k[2], em[2];
        for (int m=0;m<2;++m) {
            const mk_fdtd_shield_mode_ *v=&w->mode[a][m];
            double memory=v->slope*e->k[m];
            for (int j=0;j<w->poles;++j) memory+=v->pole[j].r*hist[(size_t)m*(size_t)w->poles+(size_t)j];
            rhs[m]=free_e[0]+(m?-free_e[1]:free_e[1])+memory;
        }
        double z0=e->free_z[0], z1=e->free_z[1], be=0.5*z0+0.5*z1, bo=0.5*z0-0.5*z1;
        double ze=w->mode[a][0].z, zo=w->mode[a][1].z;
        double det=ze*zo+be*(ze+zo)+z0*z1;
        k[0]=((zo+be)*rhs[0]-bo*rhs[1])/det;
        k[1]=((ze+be)*rhs[1]-bo*rhs[0])/det;
        for (int m=0;m<2;++m) {
            const mk_fdtd_shield_mode_ *v=&w->mode[a][m];
            em[m]=v->dc*k[m]+v->slope*(k[m]-e->k[m]);
            for (int j=0;j<w->poles;++j) {
                double *p=hist+(size_t)m*(size_t)w->poles+(size_t)j;
                double change=k[m]-*p;
                em[m]+=v->pole[j].r*change;
#if !defined(MK_MUTATE) || MK_MUTATE != 3886
                *p+=v->pole[j].relax*change;
#endif
            }
            e->k[m]=2.0*k[m]-e->k[m];
        }
        e->outside_next=em[0]+em[1]-old[0];
#if defined(MK_MUTATE) && MK_MUTATE == 3887
        e->inside=em[0]+em[1]-old[1];
#else
        e->inside=em[0]-em[1]-old[1];
#endif
    }
}

static inline int mk_fdtd_shield_clear(mk_fdtd *s)
{
    if (!s || !s->storage_ || s->steps) return 0;
    if (s->sheet_.release) s->sheet_.release(s->sheet_.ctx);
    s->sheet_=(mk_fdtd_effect_){0};
    return 1;
}

/* Install before the first step and after neighboring material laws. The
   original cfg supplies the electric properties on the two sides; inside is
   one byte per z-fast cell (nonzero inside). A face at the box end is open if
   both adjoining cells inside the box have the same tag. A checkerboard at an
   edge would join two sheets at a point and is refused. Keep ports, sources,
   other sheet/bulk loads, and the absorbing layer off split edges. The normal
   magnetic coefficients on the two sides of a split face must agree. The three
   laws are for unit current along the three Cartesian edge directions.
   poles >= 1 controls each parity's diffusion expansion. At angular frequency
   w the midpoint rule evaluates the law at v=2*tan(w*dt/2)/dt. At that v,
   the slab truncation error in either matrix entry is at most
   2*R*(v*tau)^2 / (3*pi^4*(2*poles)^3) ohms per square, from summing the
   omitted k^-4 tails. Compare an intended band to the continuous transfer
   law, especially when skin shielding makes transmission very small.
   Failure preserves s. */
static inline int mk_fdtd_set_shield(mk_fdtd *s, const mk_fdtd_config *cfg, const unsigned char *inside,
                                     const mk_fdtd_shield_law law[3], int poles)
{
    if (!s || !s->storage_ || s->steps || !cfg || !inside || !law || poles<1 ||
        (size_t)poles>SIZE_MAX/(6*sizeof(mk_fdtd_shield_pole_))) return 0;
    for (int a=0;a<3;++a) {
        if (cfg->n[a]!=s->n[a] || !cfg->spacing[a]) return 0;
        for (int j=0;j<s->n[a];++j) if (cfg->spacing[a][j]!=s->d_[a][j]) return 0;
    }
    mk_fdtd_shield_ *w=calloc(1,sizeof *w);
    if (!w) return 0;
    w->poles=poles;
    w->coeff=calloc(6*(size_t)poles,sizeof *w->coeff);
    if (!w->coeff || !mk_fdtd_shield_modes_(w,law,s->dt)) goto fail;
    size_t stride[3]={(size_t)s->n[1]*(size_t)s->n[2],(size_t)s->n[2],1}, cell[4], ne=0, nh=0;
    int tag[4],q[3];
    for (q[0]=0;q[0]<=s->n[0];++q[0]) for (q[1]=0;q[1]<=s->n[1];++q[1])
        for (q[2]=0;q[2]<=s->n[2];++q[2]) for (int a=0;a<3;++a) {
            if (mk_fdtd_valid_(s,a,q) && !mk_fdtd_fixed_(s,a,q) &&
                mk_fdtd_shield_quads_(s,inside,stride,a,q,cell,tag)) ++ne;
            if (mk_fdtd_valid_(s,3+a,q) && mk_fdtd_shield_face_kind_(s,inside,stride,a,q)==2) ++nh;
        }
    if (!ne || !nh || ne>SIZE_MAX/sizeof *w->edge || nh>SIZE_MAX/sizeof *w->face ||
        (size_t)poles>SIZE_MAX/(2*sizeof(double))/ne) goto fail;
    w->edge=calloc(ne,sizeof *w->edge);
    w->face=calloc(nh,sizeof *w->face);
    w->history=calloc(ne,2*(size_t)poles*sizeof(double));
    if (!w->edge || !w->face || !w->history) goto fail;
    for (q[0]=0;q[0]<=s->n[0];++q[0]) for (q[1]=0;q[1]<=s->n[1];++q[1])
        for (q[2]=0;q[2]<=s->n[2];++q[2]) for (int a=0;a<3;++a) {
            if (!mk_fdtd_valid_(s,3+a,q) || mk_fdtd_shield_face_kind_(s,inside,stride,a,q)!=2) continue;
            size_t id=(size_t)q[0]*stride[0]+(size_t)q[1]*stride[1]+(size_t)q[2], lo=id-stride[a];
            if ((cfg->mu_r && cfg->mu_r[lo]!=cfg->mu_r[id]) ||
                (cfg->sigma_m && cfg->sigma_m[lo]!=cfg->sigma_m[id])) goto fail;
            size_t u=mk_fdtd_index(s,q[0],q[1],q[2]);
            w->face[w->nh++]=(mk_fdtd_shield_face_){3*u+(size_t)a,0.0,s->keep_[3+a][u]};
        }
    for (q[0]=0;q[0]<=s->n[0];++q[0]) for (q[1]=0;q[1]<=s->n[1];++q[1])
        for (q[2]=0;q[2]<=s->n[2];++q[2]) for (int a=0;a<3;++a) {
            if (!mk_fdtd_valid_(s,a,q) || mk_fdtd_fixed_(s,a,q) ||
                !mk_fdtd_shield_quads_(s,inside,stride,a,q,cell,tag)) continue;
            for (int d=0;d<3;++d) {
                const mk_fdtd_layer_ *l=&s->layer_[d==a][d];
#if !defined(MK_MUTATE) || MK_MUTATE != 3888
                if (l->profile && l->profile[q[d]].slot>=0) goto fail;
#else
                (void)l;
#endif
            }
            mk_fdtd_shield_edge_ *e=w->edge+w->ne++;
            if (!mk_fdtd_shield_edge_make_(w,e,s,cfg,inside,stride,a,q,cell,tag)) goto fail;
            double ze=w->mode[a][0].z, zo=w->mode[a][1].z, z0=e->free_z[0], z1=e->free_z[1];
            if (!mk_fdtd_positive_(ze*zo+(0.5*z0+0.5*z1)*(ze+zo)+z0*z1)) goto fail;
        }
    mk_fdtd_shield_clear(s);
    s->sheet_=(mk_fdtd_effect_){.ctx=w,.step=mk_fdtd_shield_step_,.release=mk_fdtd_shield_free_,
        .edge=mk_fdtd_shield_edge_mask_};
    return 1;
fail:
    mk_fdtd_shield_free_(w);
    return 0;
}

/* A volume envelope supplied separately from the ordinary dielectric/metal
   scene marks the shield's inside on the built grid. Its own material tag
   does not change the cells. No thickness planes are requested. */
static inline int mk_fdtd_auto_shield(mk_fdtd *s, const mk_fdtd_auto *p, const mk_fdtd_auto_shape *envelope,
                                      const mk_fdtd_shield_law law[3], int poles)
{
    if (!s || !s->storage_ || s->steps || !p || !p->cells || !envelope ||
        envelope->kind==MK_FDTD_AUTO_SHEET || !law || poles<1) return 0;
    for (int a=0;a<3;++a)
        if (!p->axis[a] || p->cfg.n[a]!=s->n[a]) return 0;
    if (p->cells!=(size_t)s->n[0]*(size_t)s->n[1]*(size_t)s->n[2]) return 0;
    mk_fdtd_auto_geom geom={0};
    if (mk_fdtd_auto_geom_init(&geom,envelope,1)) return 0;
    int nz=p->cfg.n[2], ok=0;
    mk_fdtd_auto_row_ row={0};
    unsigned char *in=malloc(p->cells);
    double *z=malloc((size_t)nz*sizeof *z);
    if (!in || !z || !mk_fdtd_auto_row_init_(&row,nz)) goto end;
    for (int k=0;k<nz;++k) z[k]=0.5*p->axis[2][k]+0.5*p->axis[2][k+1];
    for (int i=0;i<p->cfg.n[0];++i) for (int j=0;j<p->cfg.n[1];++j) {
        double x=0.5*p->axis[0][i]+0.5*p->axis[0][i+1], y=0.5*p->axis[1][j]+0.5*p->axis[1][j+1];
        if (!mk_fdtd_auto_row_owner_(&geom,x,y,z,nz,&row)) goto end;
        size_t off=((size_t)i*(size_t)p->cfg.n[1]+(size_t)j)*(size_t)nz;
        for (int k=0;k<nz;++k)
#if defined(MK_MUTATE) && MK_MUTATE == 3889
            in[off+(size_t)k]=row.best[nz-1-k]>=0;
#else
            in[off+(size_t)k]=row.best[k]>=0;
#endif
    }
    ok=mk_fdtd_set_shield(s,&p->cfg,in,law,poles);
end:
    mk_fdtd_auto_row_free_(&row); mk_fdtd_auto_geom_free(&geom); free(z); free(in);
    return ok;
}

/* Read a tangential E edge or normal H face on the sheet. The ordinary field
   array holds the outside trace; inside!=0 selects the other side. A missing
   sample leaves *value alone. */
static inline int mk_fdtd_shield_field(const mk_fdtd *s, int a, const int q[3], int inside, double *value)
{
    if (!value || !q || !mk_fdtd_valid_(s,a,q) || !s->sheet_.ctx) return 0;
    const mk_fdtd_shield_ *w=s->sheet_.ctx;
    size_t site=mk_fdtd_index(s,q[0],q[1],q[2]), key=3*site+(size_t)(a%3);
    if (a>=3) {
        const mk_fdtd_shield_face_ *h=mk_fdtd_shield_face_at_(w,key);
        if (!h) return 0;
        *value=s->field[a][site]+(inside?h->diff:0.0);
        return 1;
    }
    const mk_fdtd_shield_edge_ *e=mk_fdtd_shield_edge_at_(w,key);
    if (!e) return 0;
    *value=inside?e->inside:s->field[a][site]; return 1;
}
#endif
