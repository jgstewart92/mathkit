/* Build with -std=c23 -O2 -ffp-contract=off and -lm. Run in an empty directory
   with sphere, torus or noisy as the argument. Dimensions, seed and tolerance
   are MADE UP. Each representation uses the same binary32 input and winding. */
#define _POSIX_C_SOURCE 200809L
#include "../include/mk_lod_pack.h"
#include "../include/mk_rng.h"
#include <sys/mman.h>
#include <unistd.h>

typedef struct {
    uint32_t nv, nt;
    float *xyz;
    double *wide, lo[3], hi[3];
    uint32_t *tri;
} mesh;

static void vertex(mesh *m, uint32_t i, double x, double y, double z)
{
    double p[3] = {x,y,z};
    for (int k=0; k<3; ++k) {
        size_t j = 3*(size_t)i+k;
        m->xyz[j] = (float)p[k];
        m->wide[j] = (double)m->xyz[j];
        m->lo[k] = fmin(m->lo[k],m->wide[j]);
        m->hi[k] = fmax(m->hi[k],m->wide[j]);
    }
}

static void face(mesh *m, uint32_t *n, uint32_t a, uint32_t b, uint32_t c)
{
    uint32_t *f = m->tri+3*(size_t)(*n)++;
    f[0]=a; f[1]=b; f[2]=c;
}

static int generate(mesh *m, const char *shape)
{
    int sphere = !strcmp(shape,"sphere"), torus = !strcmp(shape,"torus");
    if (!sphere && !torus && strcmp(shape,"noisy")) return -1;
    uint32_t nx = sphere || torus ? 128 : 1000, ny = sphere || torus ? 64 : 500;
    if (sphere) m->nv = 2+(ny-1)*nx, m->nt = 2*(ny-1)*nx;
    else if (torus) m->nv = nx*ny, m->nt = 2*nx*ny;
    else m->nv = (nx+1)*(ny+1), m->nt = 2*nx*ny;
    m->xyz = malloc(3*(size_t)m->nv*sizeof *m->xyz);
    m->wide = malloc(3*(size_t)m->nv*sizeof *m->wide);
    m->tri = malloc(3*(size_t)m->nt*sizeof *m->tri);
    if (!m->xyz || !m->wide || !m->tri) return -1;
    for (int k=0; k<3; ++k) m->lo[k]=HUGE_VAL, m->hi[k]=-HUGE_VAL;
    uint32_t n = 0;
    if (sphere) {
        vertex(m,0,0,0,0.9);
        vertex(m,m->nv-1,0,0,-0.9);
        for (uint32_t y=1; y<ny; ++y) for (uint32_t x=0; x<nx; ++x) {
            double u = 2*MK_RNG_PI*x/nx, v = MK_RNG_PI*y/ny;
            uint32_t a=1+(y-1)*nx+x, b=1+(y-1)*nx+(x+1)%nx;
            vertex(m,a,0.9*sin(v)*cos(u),0.9*sin(v)*sin(u),0.9*cos(v));
            if (y==1) face(m,&n,0,a,b);
            if (y+1==ny) face(m,&n,a,m->nv-1,b);
            else { face(m,&n,a,a+nx,b); face(m,&n,b,a+nx,b+nx); }
        }
    } else if (torus) {
        for (uint32_t y=0; y<ny; ++y) for (uint32_t x=0; x<nx; ++x) {
            double u=2*MK_RNG_PI*x/nx, v=2*MK_RNG_PI*y/ny, r=0.68+0.22*cos(v);
            uint32_t a=y*nx+x, b=y*nx+(x+1)%nx, c=((y+1)%ny)*nx+x, d=((y+1)%ny)*nx+(x+1)%nx;
            vertex(m,a,r*cos(u),r*sin(u),0.22*sin(v));
            face(m,&n,a,b,c); face(m,&n,b,d,c);
        }
    } else {
        mk_rng g;
        mk_rng_seed(&g,278,0);
        for (uint32_t y=0; y<=ny; ++y) for (uint32_t x=0; x<=nx; ++x) {
            uint32_t a=y*(nx+1)+x;
            vertex(m,a,1.8*x/nx,0.9*y/ny,0.01*(mk_rng_u53(&g)-0.5));
            if (x<nx && y<ny) { face(m,&n,a,a+1,a+nx+1); face(m,&n,a+1,a+nx+2,a+nx+1); }
        }
    }
    return n==m->nt ? 0 : -1;
}

static int text_obj(FILE *f, const mesh *m)
{
    for (uint32_t i=0; i<m->nv; ++i) {
        const float *p = m->xyz+3*(size_t)i;
        if (fprintf(f,"v %.9g %.9g %.9g\n",(double)p[0],(double)p[1],(double)p[2]) < 0) return -1;
    }
    for (uint32_t i=0; i<m->nt; ++i) {
        const uint32_t *t = m->tri+3*(size_t)i;
        if (fprintf(f,"f %u %u %u\n",(unsigned)t[0]+1,(unsigned)t[1]+1,(unsigned)t[2]+1) < 0) return -1;
    }
    return 0;
}

static int measure(const mesh *m, const char *shape, const char *name, int mode)
{
    char path[64];
    snprintf(path,sizeof path,"%s.%s",shape,name);
    FILE *f = fopen(path,"w+bx");
    if (!f) { perror(path); return -1; }
    int failed = 0;
    double tolerance = 1e-6;
    if (mode < 0) {
        failed = mode == -2 ? text_obj(f,m) :
            (fwrite(m->xyz,3*sizeof *m->xyz,m->nv,f)!=m->nv || fwrite(m->tri,3*sizeof *m->tri,m->nt,f)!=m->nt);
    } else {
        mk_lod_writer w = {0};
        const char *e = mk_lod_writer_begin(&w,f);
        if (!e) e = mk_lod_writer_part(&w,1,m->lo,m->hi);
        if (!e) {
            if (mode == MK_LOD_EXACT32) e = mk_lod_writer_exact32(&w,m->xyz,m->nv,m->tri,m->nt);
            else if (mode == MK_LOD_EXACT64) e = mk_lod_writer_exact64(&w,m->wide,m->nv,m->tri,m->nt);
            else e = mk_lod_writer_quantized(&w,m->wide,m->nv,m->tri,m->nt,tolerance);
        }
        if (!e) e = mk_lod_writer_finish(&w);
        if (e) { fprintf(stderr,"%s: %s\n",path,e); failed = 1; }
        mk_lod_writer_free(&w);
    }
    if (fflush(f)) failed = 1;
    off_t bytes = ftello(f);
    if (bytes <= 0) failed = 1;
    unsigned bx=0, by=0, bz=0;
    double stored=0;
    long double maximum=0;
    if (!failed && mode >= 0) {
        void *mem = mmap(NULL,(size_t)bytes,PROT_READ,MAP_PRIVATE,fileno(f),0);
        if (mem == MAP_FAILED) failed = 1;
        else {
            mk_lod_pack p;
            p = (mk_lod_pack){0};
            const char *err = mk_lod_pack_try_open(&p,mem,(size_t)bytes);
            if (err || p.version!=2 || p.npart!=1) failed = 1;
            else {
                mk_lod_level_view v = mk_lod_packed_level(&p,0,0);
                failed = (int)v.level->reserved!=mode || v.level->nv!=m->nv || v.level->nt!=m->nt ||
                    memcmp(v.indices32,m->tri,3*(size_t)m->nt*sizeof *m->tri);
                if (!failed && mode == MK_LOD_EXACT32)
                    failed = memcmp(v.positions,m->xyz,3*(size_t)m->nv*sizeof *m->xyz);
                if (!failed && mode == MK_LOD_EXACT64)
                    failed = memcmp(v.positions,m->wide,3*(size_t)m->nv*sizeof *m->wide);
                if (!failed && mode == MK_LOD_QUANTIZED) {
                    bx=v.precision->bits[0]; by=v.precision->bits[1]; bz=v.precision->bits[2];
                    stored=v.precision->measured;
                    for (uint32_t i=0; i<m->nv; ++i) {
                        double q[3];
                        const double *s = m->wide+3*(size_t)i;
                        if (mk_lod_packed_position(v,i,q)) { failed=1; break; }
                        long double d = hypotl(hypotl((long double)q[0]-s[0],(long double)q[1]-s[1]),(long double)q[2]-s[2]);
                        if (d > maximum) maximum = d;
                    }
                    if (maximum > (long double)stored || stored > tolerance || v.precision->tolerance != tolerance) failed=1;
                }
            }
            if (munmap(mem,(size_t)bytes)) failed = 1;
        }
    }
    if (fclose(f)) failed = 1;
    if (failed) return -1;
    printf("%s\t%u\t%u\t%s\t%lld\t",shape,(unsigned)m->nv,(unsigned)m->nt,name,(long long)bytes);
    if (mode == MK_LOD_QUANTIZED)
        printf("%u/%u/%u\t%.17g\t%.17g\t%.20Lg\n",bx,by,bz,tolerance,stored,maximum);
    else if (mode >= 0) puts("-\t0\t0\t0");
    else puts("-\t-\t-\t-");
    return 0;
}

int main(int argc, char **argv)
{
    if (argc!=2) { fputs("usage: bench_lod_precision sphere|torus|noisy\n",stderr); return 2; }
    mesh m = {0};
    int failed = generate(&m,argv[1]) || measure(&m,argv[1],"obj",-2) || measure(&m,argv[1],"raw32",-1) ||
        measure(&m,argv[1],"exact32",MK_LOD_EXACT32) || measure(&m,argv[1],"quantized",MK_LOD_QUANTIZED) ||
        measure(&m,argv[1],"exact64",MK_LOD_EXACT64);
    free(m.xyz); free(m.wide); free(m.tri);
    return failed;
}
