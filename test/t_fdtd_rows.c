/* Compare every padded field and every stored convolution against the scalar
   wall stencil after each step. Shapes, materials, sources and seeds are
   deterministic, synthetic test inputs. */
#include "../include/mk_fdtd_ade.h"
#include "../include/mk_fdtd_sibc.h"
#include "t.h"
#include <string.h>

enum rows_case { UNIFORM, RUNS, DENSE, ABSORBERS, COUPLED, PENCIL, TOUCHING,
                 NO_TABLE, SHEETS, HIGH_FACE, ROWS_CASES };

static int rows_grid(mk_fdtd *s, enum rows_case kind, uint32_t seed)
{
    enum { nx=15, ny=13, nz=27 };
    int height = kind == PENCIL ? 1 : ny;
    double x[nx], y[ny], z[nz];
    double eps[nx*ny*nz], mu[nx*ny*nz], loss[nx*ny*nz], fraction[nx*ny*nz];
    int uniform = kind == UNIFORM || kind == SHEETS;
    for (int i=0; i<nx; ++i) x[i] = .001*(uniform ? 1.0 : 1.0+i%3*.13);
    for (int j=0; j<ny; ++j) y[j] = .001*(uniform ? 1.0 : 1.0+j%4*.09);
    for (int k=0; k<nz; ++k) z[k] = .001*(uniform ? 1.0 : 1.0+k%5*.07);
    mk_fdtd_config cfg = {.n={nx,height,nz},.spacing={x,y,z},.courant=.72};
    if (kind != UNIFORM) {
        for (int i=0; i<nx; ++i) for (int j=0; j<height; ++j) for (int k=0; k<nz; ++k) {
            size_t u=((size_t)i*height+j)*nz+k;
            int m = kind == DENSE ? (k+i+2*j)%5 : (k >= 7 && k < 13);
            eps[u]=1.1+.25*m; mu[u]=1.0+.0625*m;
            loss[u]=.005*m; fraction[u]=(k >= 8 && k <= 11) ? .75 : 0.0;
        }
        cfg.eps_r=eps; cfg.mu_r=mu; cfg.sigma_e=loss; cfg.sigma_m=loss;
    }
    if (kind == ABSORBERS || kind == COUPLED || kind == TOUCHING || kind == HIGH_FACE) {
        for (int f=0; f<6; ++f) {
            if (kind == HIGH_FACE && !(f%2)) continue;
            cfg.face[f]=MK_FDTD_CPML;
            cfg.pml[f]=(mk_fdtd_pml){2+f%3,2.7,.81,2.25,.017};
        }
        if (kind == TOUCHING) {
            cfg.pml[4].cells=12; cfg.pml[5].cells=nz-12;
        }
        if (kind == COUPLED) cfg.face[0]=MK_FDTD_PMC;
    }
    if (kind == PENCIL) cfg.face[2]=cfg.face[3]=MK_FDTD_PMC;
    if (!mk_fdtd_init(s,&cfg)) return 0;
    if (kind == SHEETS || kind == DENSE || kind == NO_TABLE) {
        /* The automatic mesher clamps both tangential edges of a conducting sheet. */
        for (int a=0; a<2; ++a) for (int i=3; i<nx-2; ++i) for (int j=2; j<height-1; ++j) {
            size_t u=mk_fdtd_index(s,i,j,17);
            s->keep_[a][u]=0.0; s->drive_[a][u]=0.0;
        }
    }
    if (kind == COUPLED) {
        mk_fdtd_pole p={.kind=MK_FDTD_DEBYE,.delta_eps=.8,.tau=4e-11,.fraction=fraction};
        mk_fdtd_sibc_config w={.f_min=1e8,.f_max=5e9,.poles=3};
        w.sigma[0]=4.1e6; w.mu_r[0]=1.0;
        if (!mk_fdtd_set_poles(s,&p,1) || !mk_fdtd_set_sibc(s,&w)) return 0;
    }
    for (int c=0; c<6; ++c) for (size_t u=0; u<s->sites; ++u) {
        seed=seed*UINT32_C(1664525)+UINT32_C(1013904223);
        double v=((int)(seed>>12)-524288)*0x1p-24;
        s->field[c][u] = s->drive_[c][u] != 0.0 ? v : -0.0;
    }
    return 1;
}

static int rows_state(const mk_fdtd *s, const mk_fdtd *r)
{
    if (s->steps != r->steps || memcmp(s->storage_,r->storage_,6*s->sites*sizeof(double))) return 0;
    for (int c=0; c<6; ++c) for (int t=0; t<2; ++t) {
        size_t n=s->layer_[c/3][(c%3+t+1)%3].size;
        if (n && memcmp(s->memory_[c][t],r->memory_[c][t],n*sizeof(double))) return 0;
    }
    const mk_fdtd_ade_ *a=s->material_.ctx, *b=r->material_.ctx;
    if (a) {
        for (size_t i=0; i<a->terms; ++i)
            if (memcmp(&a->term[i].p,&b->term[i].p,sizeof(double)) ||
                memcmp(&a->term[i].u,&b->term[i].u,sizeof(double))) return 0;
    }
    const mk_fdtd_sibc_ *w=s->wall_.ctx, *v=r->wall_.ctx;
    return !w || !memcmp(w->current,v->current,w->count*(size_t)w->poles*sizeof(double));
}

static int rows_run(enum rows_case kind, uint32_t seed, int bad_reference)
{
    mk_fdtd s={0}, r={0};
    int ok=0;
    if (!rows_grid(&s,kind,seed) || !rows_grid(&r,kind,seed)) goto done;
    /* Empty fast intervals and no table visit the scalar wall stencil for every site. */
    free(r.runs_); r.runs_=NULL;
    for (int d=0; d<3; ++d) r.inside_lo_[d]=r.n[d]+1;
    if (kind == NO_TABLE) { free(s.runs_); s.runs_=NULL; }
    if (kind == HIGH_FACE) s.steps=r.steps=4;
    mk_fdtd_terminal p={.port={.axis=2,.start={7,s.n[1]/2,2},.count=3,.resistance=50.0}}, q=p;
    double f=1e9, re[13*27]={0}, im[13*27]={0}, rr[13*27]={0}, ri[13*27]={0};
    for (int step=0; step<7; ++step) {
        mk_fdtd_excitation src[2] = {
            {.component=MK_FDTD_HY,.at={4,0,5},.value=.003*(step-2)},
            {.component=MK_FDTD_EZ,.at={5,s.n[1]/2,6},.value=-.002*step,.hard=step%2}
        };
        if (kind != PENCIL) src[0].at[1]=5;
        p.voltage=q.voltage=.1*(step-3);
        if (!mk_fdtd_step_ports(&s,&p,1,src,2) || !mk_fdtd_step_ports(&r,&q,1,src,2)) goto done;
        if (bad_reference) r.field[0][mk_fdtd_index(&r,4,0,3)] += 1.0;
        if (!rows_state(&s,&r) || memcmp(&p.current,&q.current,sizeof(double))) goto done;
        if (!mk_fdtd_dft_plane(&s,0,4,step%6,&f,1,re,im) ||
            !mk_fdtd_dft_plane(&r,0,4,step%6,&f,1,rr,ri) ||
            memcmp(re,rr,sizeof re) || memcmp(im,ri,sizeof im)) goto done;
    }
    ok=1;
done:
    mk_fdtd_free(&s); mk_fdtd_free(&r);
    return ok;
}

/* Equal mathematical values can have distinct double representations. */
static int rows_partition(int bad)
{
    double keep[19]={0}, drive[19]={0};
    mk_fdtd_runs_ r;
    for (int k=2; k<18; ++k) {
        keep[k]=k<4 ? -0.0 : +0.0;
        drive[k]=k<6 ? 2.0 : 4.0;
    }
    mk_fdtd_runs_make_(&r,keep,drive,2,18);
    if (r.end[0] != (bad ? 5 : 4) || r.end[1] != 6 || r.end[2] != 18) return 0;
    for (int k=2; k<18; ++k) drive[k]=(k-2)/2+1;
    mk_fdtd_runs_make_(&r,keep,drive,2,18);
    for (int n=0; n<8; ++n) if (r.end[n] != 4+2*n) return 0;
    drive[17]=20;
    mk_fdtd_runs_make_(&r,keep,drive,2,18);
    return r.end[0] < 0;
}

/* Compute the convolution address from the three physical coordinates. */
static int rows_absorber_slots(int bad)
{
    mk_fdtd s={0};
    int ok=0;
    if (!rows_grid(&s,ABSORBERS,UINT32_C(77))) goto done;
    for (int c=0; c<6; ++c) for (int t=0; t<2; ++t) {
        int d=(c%3+t+1)%3;
        const mk_fdtd_layer_ *l=&s.layer_[c/3][d];
        for (size_t u=0; u<l->size; ++u) s.memory_[c][t][u]=(double)(1+u)*0x1p-22;
        for (int i=0; i<=s.n[0]; ++i) for (int j=0; j<=s.n[1]; ++j) for (int k=0; k<=s.n[2]; ++k) {
            int q[3]={i,j,k}, h[3]={i,j,k};
            const mk_fdtd_profile_ *p=l->profile+q[d];
            const double v=.0625*(1+c+i+2*j+3*k);
            double want=v;
            size_t u=0;
            if (p->slot>=0) {
                h[d]=p->slot;
                u=(size_t)h[0]*l->stride[0]+(size_t)h[1]*l->stride[1]+(size_t)h[2];
                double past=(double)(1+u)*0x1p-22;
                want=p->inv_k*v+(p->decay*past+p->gain*v);
            }
            if (bad) want+=1.0;
            double got=mk_fdtd_stretch_(&s,c,t,d,q,v);
            if (memcmp(&got,&want,sizeof got)) goto done;
        }
    }
    ok=1;
done:
    mk_fdtd_free(&s);
    return ok;
}

int main(int argc, char **argv)
{
    const char *name[ROWS_CASES]={"uniform box","graded material runs","alternating adjacent materials",
        "six absorbing faces","polarization, surface impedance and port","single transverse cell",
        "touching absorbing layers","dense fallback without a run table","interior conducting sheet",
        "upper absorbing faces only"};
    int bad=argc == 2 && !strcmp(argv[1],"--bad-reference");
    for (int i=0; i<ROWS_CASES; ++i)
        CHECK(rows_run((enum rows_case)i,UINT32_C(9237),bad) &&
              rows_run((enum rows_case)i,UINT32_C(157211),bad),
              "%s: fields, histories, port current and Fourier plane match per step",name[i]);
    CHECK(rows_partition(bad),"material runs respect signed zero, both coefficients and the dense cutoff");
    CHECK(rows_absorber_slots(bad),"both staggered absorbing profiles update the physical history slots");
    return wrong;
}
