/* For real scattering data a crossing at s=i*w satisfies S(s)u=v,
   S(-s)^T v=level^2 u (or rescale v so each equation uses level).
   Eliminating the port variables gives the bounded-real Hamiltonian of
   Grivet-Talocia (2004), Theorem 1, Eq. (21). A shifted inverse of the
   extended pencil retains finite crossings when port elimination is ill
   conditioned or a polynomial part is present. Singular values between
   crossings decide strict violation. Gustavsen and Semlyen (2001) impose
   linearized admittance constraints. For scattering, the corresponding
   residue correction uses Re(u^H dS v) for a largest singular pair. */
#ifndef MK_VFIT_PASSIVE_H
#define MK_VFIT_PASSIVE_H
#include "mk_vfit_fit.h"

typedef struct { double lo, hi; } mk_vfit_band;
typedef struct { double rms_before, rms_after; int steps; } mk_vfit_passivity_report;

typedef struct {
    int n, q;
    double frequency, peak, peak_frequency;
    double *a, *b, *c, *d, *pencil, *metric, *h, *sv, *ut, *vt;
    double *values, *f, *roots, *scratch, *weight, *step;
    double complex *lu, *rhs, *response, *eig, *candidate, *basis;
    int *piv, *port;
    mk_vfit_band *band;
} mk_vfit_pw_;

static inline void mk_vfit_pw_free_(mk_vfit_pw_ *w)
{
    free(w->a); free(w->lu); free(w->piv); free(w->band);
}

static inline int mk_vfit_pw_init_(mk_vfit_pw_ *w, const mk_vfit_model *m)
{
    int n = m->order*m->nin, u=m->nin, r=m->nout;
    int64_t dim = 2*(int64_t)n+u+r;
    if (dim > 46340 || u > 23170 || r > 23170) return -1;
    int q = (int)dim, ports = u > r ? u : r;
    size_t q2=(size_t)q*q, entries=(size_t)u*r, coeff=entries*m->order;
    if (q2 > SIZE_MAX/sizeof(double complex)/16) return -1;
    size_t n2=(size_t)n*n, nb=(size_t)n*u, nc=(size_t)n*r;
    size_t points=(size_t)q+4*(size_t)m->order;
    size_t real_count=n2+nb+nc+13*entries+3*q2+4*(size_t)ports+points+q+m->order+coeff;
    size_t complex_count=2*q2+entries+q+coeff+m->order;
    *w=(mk_vfit_pw_){0};
    w->n=n; w->q=q;
    w->a=calloc(real_count,sizeof *w->a);
    w->lu=malloc(complex_count*sizeof *w->lu);
    w->piv=malloc(((size_t)q+u)*sizeof *w->piv);
    w->band=malloc((points+2)*sizeof *w->band);
    if (!w->a || !w->lu || !w->piv || !w->band) {
        mk_vfit_pw_free_(w);
        return -1;
    }
    w->b=w->a+n2; w->c=w->b+nb; w->d=w->c+nc;
    w->pencil=w->d+entries; w->metric=w->pencil+q2; w->h=w->metric+q2;
    w->sv=w->h+q2; w->ut=w->sv+4*entries; w->vt=w->ut+4*entries;
    w->values=w->vt+4*entries; w->f=w->values+2*ports;
    w->roots=w->f+2*ports; w->scratch=w->roots+points;
    w->weight=w->scratch+q; w->step=w->weight+m->order;
    w->rhs=w->lu+q2; w->response=w->rhs+q2; w->eig=w->response+entries;
    w->candidate=w->eig+q; w->basis=w->candidate+coeff; w->port=w->piv+q;
    w->frequency=0;
    for (int i=0;i<m->order;++i)
        w->frequency=fmax(w->frequency,fmax(-creal(m->pole[i]),fabs(cimag(m->pole[i]))));
    if (!w->frequency) {
        double emax=0;
        if (m->e) for (size_t j=0;j<entries;++j) emax=fmax(emax,fabs(m->e[j]));
        w->frequency=emax ? scalbn(1.0,-ilogb(emax)) : 1.0;
        if (!isfinite(w->frequency)) w->frequency=1.0;
    }
    return 0;
}

/* Use the realification [Re S, -Im S; Im S, Re S]. Its first singular
   vectors give a complex left/right pair, including their relative phase. */
static inline double mk_vfit_gain_(const mk_vfit_model *m, mk_vfit_pw_ *w,
                                    double omega, int direct, int vectors)
{
    int no=m->nout, ni=m->nin, tall=no>=ni;
    int rows=tall?no:ni, cols=tall?ni:no, h=2*rows, k=2*cols;
    double largest=0;
    for (int i=0;i<no*ni;++i) {
        double complex v=direct ? (m->d ? m->d[i] : 0) :
            mk_vfit_entry_(m,i,(double complex)I*omega);
        if (!mk_vfit_finite_(v)) return -1;
        w->response[i]=v;
        largest=fmax(largest,fmax(fabs(creal(v)),fabs(cimag(v))));
    }
    int ex=largest ? ilogb(largest) : 0;
    for (int i=0;i<rows;++i) for (int j=0;j<cols;++j) {
        double complex z=tall?w->response[i*ni+j]:conj(w->response[j*ni+i]);
        double re=scalbn(creal(z),-ex), im=scalbn(cimag(z),-ex);
        w->sv[i*k+j]=re; w->sv[(i+rows)*k+j+cols]=re;
#if defined(MK_MUTATE) && MK_MUTATE == 2300
        w->sv[i*k+j+cols]=im;
#else
        w->sv[i*k+j+cols]=-im;
#endif
        w->sv[(i+rows)*k+j]=im;
    }
    if (mk_svd_core_(w->sv,h,k,vectors?w->ut:NULL,vectors?w->vt:NULL,
                     w->values,w->f)<0) return -1;
    double gain=scalbn(w->values[0],ex);
    return isfinite(gain)?gain:-1;
}

static inline int mk_vfit_extended_(const mk_vfit_model *m, double level,
                                     int nu, mk_vfit_pw_ *w)
{
    int n=w->n, no=m->nout, ni=m->nin;
    int p=2*n, v=p+nu, q=v+no, z=p+no;
    double *mat=w->pencil, *mass=w->metric, f=w->frequency;
    memset(mat,0,(size_t)q*q*sizeof *mat);
    memset(mass,0,(size_t)q*q*sizeof *mass);
    for (int i=0;i<n;++i) {
        mass[i*q+i]=1; mass[(n+i)*q+n+i]=1;
        for (int j=0;j<n;++j) {
            mat[i*q+j]=w->a[i*n+j]/f;
            mat[(n+j)*q+n+i]=-mat[i*q+j];
        }
        for (int j=0;j<nu;++j) {
            double b=w->b[i*ni+w->port[j]];
            mat[i*q+p+j]=b; mat[(z+j)*q+n+i]=b;
        }
        for (int j=0;j<no;++j) {
            double c=w->c[j*n+i]/f;
            mat[(p+j)*q+i]=c;
#if defined(MK_MUTATE) && MK_MUTATE == 2301
            mat[(n+i)*q+v+j]=c;
#else
            mat[(n+i)*q+v+j]=-c;
#endif
        }
    }
    int improper=0;
    for (int i=0;i<no;++i) {
        mat[(p+i)*q+v+i]=-level;
        for (int j=0;j<nu;++j) {
            int h=i*ni+w->port[j];
            mat[(p+i)*q+p+j]=w->d[h]; mat[(z+j)*q+v+i]=w->d[h];
            if (m->e && m->e[h]!=0) {
                improper=1;
                mass[(p+i)*q+p+j]=-m->e[h]*f;
#if defined(MK_MUTATE) && MK_MUTATE == 2302
                mass[(z+j)*q+v+i]=-m->e[h]*f;
#else
                mass[(z+j)*q+v+i]=m->e[h]*f;
#endif
            }
        }
    }
    for (int j=0;j<nu;++j) mat[(z+j)*q+p+j]=-level;
    return improper;
}

/* Scale each equation before pivoting. A tiny pivot of the equilibrated
   pencil triggers a different shift or a normal-rank check. */
static inline int mk_vfit_factor_(mk_vfit_pw_ *w,int n,int nrhs)
{
    for (int i=0;i<n;++i) {
        double peak=0;
        for (int j=0;j<n;++j) peak=fmax(peak,fabs(creal(w->lu[i*n+j])));
        if (!(peak>0) || !isfinite(peak)) return -1;
        for (int j=0;j<n;++j) w->lu[i*n+j]=creal(w->lu[i*n+j])/peak;
        for (int j=0;j<nrhs;++j) w->rhs[i*nrhs+j]=creal(w->rhs[i*nrhs+j])/peak;
    }
    if (mk_zlu(w->lu,n,w->piv)) return -1;
    for (int i=0;i<n;++i) if (fabs(creal(w->lu[i*n+i])) <= 8*n*DBL_EPSILON) return -1;
    return mk_zlu_solve(w->lu,n,w->piv,w->rhs,nrhs);
}

/* Insert a positive frequency in the ordered partition. */
static inline int mk_vfit_insert_(double *points,int n,double omega)
{
    int j=n;
    while (j && points[j-1]>omega) { points[j]=points[j-1]; --j; }
    points[j]=omega;
    return n+1;
}

static inline int mk_vfit_gather_(mk_vfit_pw_ *w,int size,int inverted,double shift,int count)
{
    if (mk_vfit_roots_(w->h,size,w->eig,w->scratch)) return -1;
    for (int k=0;k<size;++k) {
        double complex e=w->eig[k];
        if (inverted) {
            if (e==0.0) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 2303
            e=shift+e;
#else
            e=shift+1.0/e;
#endif
        }
        double im=cimag(e);
        /* Off-axis neighbors may split an almost multiple imaginary root.
           Their ordinates add only subdivision points; direct gains decide. */
        if (!(im>0)) continue;
#if defined(MK_MUTATE) && MK_MUTATE == 2304
        if (im<2.0) continue;
#endif
        double omega=im*w->frequency;
        if (!isfinite(omega)) return -1;
        count=mk_vfit_insert_(w->roots,count,omega);
    }
    return count;
}

/* H=M11-M12 M22^-1 M21 where the port block is regular. Condensation can
   lose a slow mode against near-lossless fast feedthrough. Also compute
   the spectrum of the uneliminated pencil (M-shift W)^-1 W, whose nonzero
   roots are 1/(lambda-shift). Both sets partition the same physical axis.
   A -2 return requests the normal-rank and time-scale fallback. */
static inline int mk_vfit_crossings_(const mk_vfit_model *m, double level,
                                      int nu, int shifts, mk_vfit_pw_ *w)
{
    int n=w->n, p=2*n, ports=m->nout+nu, q=p+ports;
    int improper=mk_vfit_extended_(m,level,nu,w), count=0;
    if (!improper) {
        for (int i=0;i<ports;++i) {
            for (int j=0;j<ports;++j) w->lu[i*ports+j]=w->pencil[(p+i)*q+p+j];
            for (int j=0;j<p;++j) w->rhs[i*p+j]=w->pencil[(p+i)*q+j];
        }
        if (!mk_vfit_factor_(w,ports,p)) {
            for (int i=0;i<p;++i) for (int j=0;j<p;++j) {
                double a=w->pencil[i*q+j];
                for (int k=0;k<ports;++k) a-=w->pencil[i*q+p+k]*creal(w->rhs[k*p+j]);
                w->h[i*p+j]=a;
            }
            int ordinary=mk_vfit_gather_(w,p,0,0,0);
            if (ordinary>=0) count=ordinary;
        }
    }
    for (int k=0;k<shifts;++k) {
        double shift=(k%2 ? 1 : -1)*(double)((k+1)/2);
        for (int i=0;i<q*q;++i) {
            w->lu[i]=w->pencil[i]-shift*w->metric[i];
            w->rhs[i]=w->metric[i];
        }
        if (mk_vfit_factor_(w,q,q)) continue;
        for (int i=0;i<q*q;++i) w->h[i]=creal(w->rhs[i]);
        return mk_vfit_gather_(w,q,1,shift,count);
    }
    return -2;
}

/* A unit singular value over a continuum makes the pencil singular. At a
   generic frequency select independent columns J of G=I-S^H S/level^2.
   Hermitian G then has an invertible principal submatrix G[J,J] with
   the same inertia apart from zeros. Its crossings suffice, even for a
   rotating nullspace. Every minor numerator has degree <= 2*(order+1)*nin. */
static inline int mk_vfit_normal_rank_(const mk_vfit_model *m,double level,mk_vfit_pw_ *w)
{
    int u=m->nin,r=m->nout,best=0;
    int64_t degree=2*((int64_t)m->order+1)*u;
    double best_quality=0,best_scale=w->frequency;
    int64_t landmarks=3*(int64_t)m->order+1;
    for (int64_t h=0;h<=landmarks+degree;++h) {
        double omega;
        if (!h) omega=0;
        else if (h<landmarks) {
            double complex pole=m->pole[(h-1)/3];
            int which=(int)((h-1)%3);
            omega=which==0?cabs(pole):which==1?fabs(cimag(pole)):-creal(pole);
        } else {
            double t=((double)(h-landmarks)+0.5)/((double)degree+1.0);
            omega=w->frequency*t/(1.0-t);
        }
        if (!isfinite(omega)) return -1;
        for (int k=0;k<r*u;++k) {
            w->response[k]=mk_vfit_entry_(m,k,(double complex)I*omega)/level;
            if (!mk_vfit_finite_(w->response[k])) return -1;
        }
        double scale=1.0;
        for (int i=0;i<u;++i) for (int j=0;j<u;++j) {
            double complex x=i==j;
            double row=i==j;
            for (int k=0;k<r;++k) {
                double complex z=conj(w->response[k*u+i])*w->response[k*u+j];
                x-=z; row+=cabs(z);
            }
            w->lu[i*u+j]=x;
            scale=fmax(scale,row);
        }
        double peak=0;
        for (int i=0;i<u*u;++i) peak=fmax(peak,cabs(w->lu[i]));
        double floor=16*DBL_EPSILON*(r+1)*(m->order+1.0)*scale;
        if (!isfinite(peak) || !isfinite(floor)) return -1;
        if (peak<=floor) continue;
        memset(w->rhs,0,(size_t)u*sizeof *w->rhs);
        int rank=mk_zlstsq(w->lu,u,u,w->rhs,w->rhs+u,w->piv,floor/peak);
        if (rank<0) return -1;
        double quality=rank?cabs(w->lu[(rank-1)*u+rank-1])/scale:0.0;
        if (rank>best || (rank==best && omega>0 && quality>best_quality)) {
            best=rank;
            best_quality=omega>0?quality:0;
            if (omega>0) best_scale=omega;
            memcpy(w->port,w->piv,(size_t)rank*sizeof *w->port);
        }
    }
    w->frequency=best_scale;
    return best;
}

static inline double mk_vfit_threshold_(int ports,double level)
{
    return level+level*(16.0*DBL_EPSILON*ports);
}

/* If normal rank appears zero, verify losslessness without sampling a
   frequency grid. For G=S(-s)^T S(s)/level^2-I, the residue at p is
   S(-p)^T R_p/level^2; each mirrored residue has the same norm. On the
   imaginary axis the distance to either pole is at least -Re(p). */
static inline int mk_vfit_lossless_(const mk_vfit_model *m,double level,mk_vfit_pw_ *w)
{
    int u=m->nin,r=m->nout;
    double bound=0, scale=1;
    for (int i=0;i<u;++i) for (int j=0;j<u;++j) {
        double val=-(i==j);
        for (int h=0;h<r;++h) val+=(w->d[h*u+i]/level)*(w->d[h*u+j]/level);
        bound=hypot(bound,val);
    }
    for (int k=0;k<m->order;++k) {
        for (int i=0;i<u*r;++i) w->response[i]=mk_vfit_entry_(m,i,-m->pole[k])/level;
        /* S(-p) is a cancellation of terms of this size; its rounding, not zero, is what a lossless model leaves */
        double size=0, rnorm=0;
        for (int i=0;i<u*r;++i) {
            double t=fabs(w->d[i])/level;
            for (int q=0;q<m->order;++q) t+=cabs(m->residue[i*m->order+q])/level/cabs(-m->pole[k]-m->pole[q]);
            size=fmax(size,t);
            rnorm=hypot(rnorm,cabs(m->residue[i*m->order+k])/level);
        }
        double norm=0;
        for (int i=0;i<u;++i) for (int j=0;j<u;++j) {
            double complex val=0;
            for (int h=0;h<r;++h)
                val+=w->response[h*u+i]*(m->residue[(h*u+j)*m->order+k]/level);
            norm=hypot(norm,cabs(val));
        }
        bound+=2.0*(norm/(-creal(m->pole[k])));
        scale+=2.0*(size*rnorm/(-creal(m->pole[k])));
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2661
    scale=1; /* planted fault: compare the residual on a fixed scale */
#endif
    return isfinite(bound) && isfinite(scale) && bound<=32*DBL_EPSILON*(r>u?r:u)*scale;
}

/* Bracket a change of the top singular value. Positive geometric bisection
   rapidly shortens intervals spanning many decades, then arithmetic
   bisection resolves adjacent frequencies. */
static inline double mk_vfit_boundary_(const mk_vfit_model *m,mk_vfit_pw_ *w,
                                        double threshold,double left,double right,int active)
{
    for (int it=0;it<DBL_MAX_EXP-DBL_MIN_EXP+DBL_MANT_DIG;++it) {
        double mid=(left>0 && right/4>left) ? sqrt(left)*sqrt(right) :
                   left+(right-left)*0.5;
        if (!(mid>left && mid<right)) break;
        double gain=mk_vfit_gain_(m,w,mid,0,0);
        if (gain<0) return -1;
        if ((gain>threshold)==active) left=mid;
        else right=mid;
    }
    return left+(right-left)*0.5;
}

static inline int mk_vfit_bands_(const mk_vfit_model *m,double level,mk_vfit_pw_ *w)
{
    mk_vfit_model proper=*m;
    proper.e=NULL;
    if (mk_vfit_state(&proper,w->a,w->b,w->c,w->d)) return -1;
    int ports=m->nout>m->nin?m->nout:m->nin;
    double threshold=mk_vfit_threshold_(ports,level);
    double direct=mk_vfit_gain_(m,w,0,1,0);
    if (direct<0 || !isfinite(threshold)) return -1;
    int varying=0, improper=0;
    for (int i=0;i<m->nout*m->nin;++i) {
        if (m->e && m->e[i]!=0.0) improper=1;
        for (int k=0;k<m->order;++k) if (m->residue[i*m->order+k]!=0.0) varying=1;
    }
    if (!varying && !improper) {
#if defined(MK_MUTATE) && MK_MUTATE == 2316
        if (direct==level) return -1;
#endif
        if (direct<=threshold) return 0;
        w->band[0]=(mk_vfit_band){0,(double)INFINITY};
        return 1;
    }
    for (int j=0;j<m->nin;++j) w->port[j]=j;
    int count=mk_vfit_crossings_(m,level,m->nin,4,w);
    if (count==-2) {
        int rank=mk_vfit_normal_rank_(m,level,w);
        if (rank<0) return -1;
#if defined(MK_MUTATE) && MK_MUTATE == 2305
        if (rank>=0) return 0;
#endif
        if (!rank) {
#if defined(MK_MUTATE) && MK_MUTATE == 2317
            return -1;
#else
            return !improper && mk_vfit_lossless_(m,level,w) ? 0 : -1;
#endif
        }
        count=mk_vfit_crossings_(m,level,rank,w->q+1,w);
    }
    if (count<0) return -1;
    double dc=mk_vfit_gain_(m,w,0,0,0);
    if (dc<0) return -1;
    int active=dc>threshold, nb=0, points=0;
    double lo=0.0, previous=0.0, edge=0.0;
    for (int k=0;k<count;++k) {
        double next=w->roots[k];
        if (next!=edge) w->roots[points++]=edge+0.5*(next-edge);
        edge=next;
    }
    /* Direct witnesses also cover the damping, center and both half-width
       scales of each pole. A poorly conditioned pencil cannot hide a
       violation observed here behind a zero crossing count. */
    for (int k=0;k<m->order;++k) {
        double a=-creal(m->pole[k]), b=cimag(m->pole[k]);
        if (b<0) continue;
        points=mk_vfit_insert_(w->roots,points,a);
        if (b>0) {
            points=mk_vfit_insert_(w->roots,points,cabs(m->pole[k]));
            if (b>a) points=mk_vfit_insert_(w->roots,points,b-a);
            if (b<=DBL_MAX-a) points=mk_vfit_insert_(w->roots,points,b+a);
        }
    }
    w->peak=dc; w->peak_frequency=0;
    for (int k=0;k<=points;++k) {
        double probe;
        if (k<points) probe=w->roots[k];
        else {
            if (points) edge=fmax(edge,w->roots[points-1]);
            probe=edge>0 ? edge+fmin(edge,DBL_MAX-edge) : w->frequency;
        }
        if (k<points && probe==previous) continue;
        double gain=mk_vfit_gain_(m,w,probe,0,0);
        if (gain<0) return -1;
        int next=gain>threshold;
        if (k==points) {
            int tail=improper||direct>threshold ? 1 : direct<level-(threshold-level) ? 0 : next;
            while (next!=tail) {
                double larger=probe+fmin(probe,DBL_MAX-probe);
                if (!(larger>probe)) return -1;
                probe=larger;
                gain=mk_vfit_gain_(m,w,probe,0,0);
                if (gain<0) return -1;
                next=gain>threshold;
            }
        }
        if (next!=active) {
            double crossing=mk_vfit_boundary_(m,w,threshold,previous,probe,active);
            if (crossing<0) return -1;
            if (next) lo=crossing;
            else w->band[nb++]=(mk_vfit_band){lo,crossing};
        }
        if (gain>w->peak) { w->peak=gain; w->peak_frequency=probe; }
        previous=probe; active=next;
    }
#if !(defined(MK_MUTATE) && MK_MUTATE == 2306)
    if (active) w->band[nb++]=(mk_vfit_band){lo,(double)INFINITY};
#endif
    return nb;
}

/* Find the closures of the positive-frequency intervals with largest
   singular value above level (>0). DC is included and hi may be +infinity.
   Endpoints are in rad/s. Return the total count, copy its first capacity
   bands (capacity zero queries the count), or return -1 for invalid input,
   unrepresentable data, or an unresolved pencil. Equality is classified
   to a relative 16*max(nout,nin)*DBL_EPSILON gain tolerance. */
static inline int mk_vfit_bands(const mk_vfit_model *m,double level,
                                mk_vfit_band *bands,int capacity)
{
    if (!mk_vfit_valid(m) || !isfinite(level) || !(level>0) ||
        capacity<0 || (capacity && !bands)) return -1;
    mk_vfit_pw_ w;
    if (mk_vfit_pw_init_(&w,m)) return -1;
    int count=mk_vfit_bands_(m,level,&w);
    int copied=count<capacity?count:capacity;
#if defined(MK_MUTATE) && MK_MUTATE == 2307
    if (copied==1 && capacity<count) copied=0;
#endif
    if (copied>0) memcpy(bands,w.band,(size_t)copied*sizeof *bands);
    mk_vfit_pw_free_(&w);
    return count;
}

static inline double mk_vfit_rms_(const mk_vfit_model *m,int ns,const double *omega,
                                   const double complex *data)
{
    int entries=m->nout*m->nin;
    double sum=0;
    for (int i=0;i<ns;++i) {
#if defined(MK_MUTATE) && MK_MUTATE == 2313
        if (!isfinite(omega[i])) return -1;
#else
        if (!(omega[i]>=0) || !isfinite(omega[i])) return -1;
#endif
        for (int j=0;j<entries;++j) {
            double complex z=mk_vfit_entry_(m,j,(double complex)I*omega[i])-data[(size_t)i*entries+j];
            if (!mk_vfit_finite_(z)) return -1;
            sum=hypot(sum,cabs(z));
        }
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2308
    double rms=sum/sqrt((double)ns);
#else
    double rms=sum/sqrt((double)ns*entries);
#endif
    return isfinite(rms)?rms:-1;
}

/* For the real residue coordinates, weight is the reciprocal squared
   impulse-response norm of each basis function. Their weighted diagonal
   form bounds the squared norm of a full perturbation by Cauchy-Schwarz. */
static inline int mk_vfit_weights_(const mk_vfit_model *m,mk_vfit_pw_ *w)
{
    for (int k=0;k<m->order;++k) {
        double a=creal(m->pole[k]), b=cimag(m->pole[k]);
        if (!b) w->weight[k]=-2*a;
        else {
            double h=hypot(a,b), ca=a/h, sb=b/h;
            w->weight[k]=-a/(1+ca*ca);
            w->weight[k+1]=-a/(sb*sb);
            if (!isfinite(w->weight[k+1])) return -1;
            ++k;
        }
    }
    return 0;
}

static inline int mk_vfit_cut_(mk_vfit_model *m,mk_vfit_pw_ *w,double omega,double margin)
{
    double gain=mk_vfit_gain_(m,w,omega,0,1);
    if (!(gain>1.0)) return -1;
    int r=m->nout,u=m->nin,n=m->order;
    double complex s=(double complex)I*omega;
    for (int k=0;k<n;++k) {
        double complex x=1.0/(s-m->pole[k]);
        if (cimag(m->pole[k])==0.0) w->basis[k]=x;
        else {
            double complex y=1.0/(s-m->pole[k+1]);
            w->basis[k]=x+y;
#if defined(MK_MUTATE) && MK_MUTATE == 2309
            w->basis[k+1]=(double complex)I*(y-x);
#else
            w->basis[k+1]=(double complex)I*(x-y);
#endif
            ++k;
        }
    }
    const double *left=r>=u?w->ut:w->vt, *right=r>=u?w->vt:w->ut;
    double norm=0, feedthrough=0;
    for (int i=0;i<r;++i) for (int j=0;j<u;++j) {
        double complex a=mk_re_z_(left[i],left[i+r]), b=mk_re_z_(right[j],right[j+u]);
#if defined(MK_MUTATE) && MK_MUTATE == 2310
        double complex pair=a*b;
#else
        double complex pair=conj(a)*b;
#endif
        if (m->d) feedthrough+=creal(pair)*m->d[i*u+j];
        for (int k=0;k<n;++k) {
            double g=creal(pair*w->basis[k]);
            double d=g*w->weight[k];
            w->step[(i*u+j)*n+k]=d; norm+=g*d;
        }
    }
    if (!(norm>0) || !isfinite(norm)) return -1;
    /* Zero residues give D, a feasible anchor. Keep that anchor inside
       every tightened singular-vector half-space, including a lossless port. */
    margin=fmin(margin,0.5*fmax(0.0,1.0-feedthrough));
    double alpha=-(gain-1.0+margin)/norm;
#if defined(MK_MUTATE) && MK_MUTATE == 2311
    alpha=-alpha;
#endif
    for (int h=0;h<r*u;++h) for (int k=0;k<n;++k) {
        int j=h*n+k;
        if (cimag(m->pole[k])==0) m->residue[j]+=alpha*w->step[j];
        else {
            m->residue[j]+=alpha*mk_re_z_(w->step[j],w->step[j+1]);
            m->residue[j+1]=conj(m->residue[j]);
            ++k;
        }
    }
    return mk_vfit_valid(m)?0:-1;
}

/* Project the real residue coordinates against singular-vector constraints
   sampled inside the current Hamiltonian bands. Recompute all bands after
   each update. Target up to sqrt(machine epsilon) inside the boundary,
   limited by the available direct-path margin. Report RMS complex
   error per data entry before and after, using sample-major target[ns][out][in].
   Return 0 on success, -2 for nonzero E or active D, -3 when max_steps
   corrections were exhausted, -1 for invalid input or numerical failure.
   Failure leaves the caller's model and report intact. */
static inline int mk_vfit_enforce(mk_vfit_model *m,int ns,const double *omega,
        const double complex *target,int max_steps,mk_vfit_passivity_report *report)
{
    if (!mk_vfit_valid(m) || ns<1 || !omega || !target || !report || max_steps<0 ||
        !mk_zlin_shape_(ns,m->nout*m->nin)) return -1;
    int entries=m->nout*m->nin;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2314)
    for (int h=0;h<entries;++h) if (m->e && m->e[h]!=0) return -2;
#endif
    mk_vfit_pw_ w;
    if (mk_vfit_pw_init_(&w,m)) return -1;
    int status=-1;
    mk_vfit_passivity_report result={0};
    mk_vfit_model trial=*m;
    size_t coeff=(size_t)m->order*entries;
    if (coeff) memcpy(w.candidate,m->residue,coeff*sizeof *m->residue);
    trial.residue=w.candidate;
    double direct=mk_vfit_gain_(m,&w,0,1,0);
    if (direct<0) goto finish;
    if (direct>mk_vfit_threshold_(m->nout>m->nin?m->nout:m->nin,1.0)) {
        status=-2; goto finish;
    }
    result.rms_before=mk_vfit_rms_(m,ns,omega,target);
    if (result.rms_before<0 || mk_vfit_weights_(m,&w)) goto finish;
    for (;;) {
        int count=mk_vfit_bands_(&trial,1.0,&w);
        if (count<0) goto finish;
        if (!count) break;
        if (result.steps==max_steps) {
#if defined(MK_MUTATE) && MK_MUTATE == 2315
            if (coeff) memcpy(m->residue,w.candidate,coeff*sizeof *m->residue);
#endif
            status=-3; goto finish;
        }
        double peak=w.peak, freq=w.peak_frequency;
        for (int j=0;j<count;++j) {
            double lo=w.band[j].lo, hi=w.band[j].hi;
            double witness=isfinite(hi)?lo+0.5*(hi-lo):fmax(w.frequency,lo+lo);
            double gain=mk_vfit_gain_(&trial,&w,witness,0,0);
            if (gain<0) goto finish;
            if (gain>peak) { peak=gain; freq=witness; }
            if (lo>0 && isfinite(hi)) {
                /* A real-coefficient second-order band-pass has lo*hi=w0^2. */
                witness=sqrt(lo)*sqrt(hi);
                gain=mk_vfit_gain_(&trial,&w,witness,0,0);
                if (gain<0) goto finish;
                if (gain>peak) { peak=gain; freq=witness; }
            }
            if (lo==0) {
                gain=mk_vfit_gain_(&trial,&w,0,0,0);
                if (gain<0) goto finish;
                if (gain>peak) { peak=gain; freq=0; }
            }
        }
        if (mk_vfit_cut_(&trial,&w,freq,sqrt(DBL_EPSILON))) goto finish;
        ++result.steps;
    }
    result.rms_after=mk_vfit_rms_(&trial,ns,omega,target);
    if (result.rms_after<0) goto finish;
#if !(defined(MK_MUTATE) && MK_MUTATE == 2312)
    if (coeff) memcpy(m->residue,w.candidate,coeff*sizeof *m->residue);
#endif
    *report=result; status=0;
finish:
    mk_vfit_pw_free_(&w);
    return status;
}
#endif
