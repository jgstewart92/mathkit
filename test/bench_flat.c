/* Time the whole call on 100,000 triangles, including topology, the solve and distortion measurements.
   "cylinder" has an exact development. "saddle" uses a wide 400 by 125 grid.
   "ribbon" uses a 2.5 m by 20 mm helicoid with 1 mm cells and a full twist every 0.20 m. */
#define _POSIX_C_SOURCE 200809L
#include "../include/mk_flat.h"
#include <stdio.h>
#include <string.h>
#include <time.h>

static double seconds(void)
{
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC,&now)) return (double)NAN;
    return (double)now.tv_sec + 1e-9*(double)now.tv_nsec;
}

enum { cylinder, saddle, ribbon };
static int grid(double *v, int *t, int nx, int ny, int surface)
{
    const double pi = acos(-1.0);
    for (int j = 0; j <= ny; j++)
        for (int i = 0; i <= nx; i++) {
            const double x = (double)i/nx, y = (double)j/ny, theta = i == nx ? 0 : 2*pi*x;
            double *p = &v[3*(j*(nx+1)+i)];
            if (surface == saddle) {
                p[0] = 2*x-1; p[1] = 2*y-1; p[2] = 0.35*p[0]*p[1];
            } else if (surface == ribbon) {
                const double s = 0.001*j, offset = 0.001*(i-nx/2), turn = 2*pi*s/0.20;
                p[0] = s; p[1] = offset*cos(turn); p[2] = offset*sin(turn);
            } else {
                p[0] = cos(theta); p[1] = sin(theta); p[2] = 2*y;
            }
        }
    int faces = 0;
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            const int a = j*(nx+1)+i, b = a+1, c = a+nx+1, d = c+1;
            int *s = &t[3*faces];
            s[0]=a; s[1]=b; s[2]=c; s[3]=b; s[4]=d; s[5]=c;
            faces += 2;
        }
    return faces;
}

int main(int argc, char **argv)
{
    static const char *const names[] = {"cylinder","saddle","ribbon"};
    int surface = cylinder;
    if (argc > 2) return 2;
    if (argc == 2) {
        while (surface <= ribbon && strcmp(argv[1],names[surface])) surface++;
        if (surface > ribbon) return 2;
    }
    const int nx = surface == ribbon ? 20 : 400, ny = 50000/nx;
    const int nv = (nx+1)*(ny+1), nf = 2*nx*ny;
    double *v = malloc((size_t)3*nv*sizeof *v);
    int *t = malloc((size_t)3*nf*sizeof *t);
    if (!v || !t) { free(v); free(t); return 1; }
    int ok = grid(v,t,nx,ny,surface) == nf;
    double start_energy = 0;
    puts("surface\tmethod\ttriangles\tvertices\tseconds\tarap_iterations\tmax_seam_strain\tmax_angle_error_rad\tconformal_energy\trigid_energy\tstatus");
    for (int mode = 0; mode < 2; mode++) {
        mk_flat_opts opt = mk_flat_defaults();
        if (surface == ribbon) {
            opt.pin[0] = nx/2; opt.pin[1] = ny*(nx+1)+nx/2; opt.pin_uv[2] = ny*0.001;
        }
        opt.arap_steps = mode ? 3 : 0;
        mk_flat_map m = {0};
        double begin = seconds();
        int status = mk_flatten(nv,v,nf,t,&opt,&m);
        double elapsed = seconds()-begin, seam = 0, angle = 0;
        int good = status == MK_FLAT_OK && m.nb == 2*(nx+ny) && elapsed >= 0;
        if (good) {
            for (int i=0; i<m.nb; i++) {
                good &= isfinite(m.stretch[i]) && m.stretch[i]>0;
                seam = fmax(seam,fabs(m.stretch[i]-1));
            }
            for (int f=0; f<nf; f++) {
                good &= isfinite(m.angle_error[f]) && isfinite(m.area_ratio[f]) && m.area_ratio[f]>0;
                angle = fmax(angle,m.angle_error[f]);
            }
            good &= isfinite(m.lscm_energy) && isfinite(m.arap_energy);
            if (surface == cylinder) good &= seam < 1e-8 && angle < 1e-8;
            else {
                if (!mode) start_energy = m.arap_energy;
                good &= seam > 1e-6 && (!mode || (m.iterations == opt.arap_steps && m.arap_energy < start_energy));
            }
        }
        printf("%s\t%s\t%d\t%d\t%.9f\t%d\t%.12g\t%.12g\t%.12g\t%.12g\t%s\n",
               names[surface],mode?"ARAP":"LSCM",nf,nv,elapsed,m.iterations,seam,angle,
               m.lscm_energy,m.arap_energy,good ? "PASS" : status == MK_FLAT_OK ? "FAIL metrics" : mk_flat_reason(status));
        fflush(stdout);
        ok &= good;
        mk_flat_free(&m);
        if (!good) break;
    }
    free(v); free(t);
    return !ok;
}
