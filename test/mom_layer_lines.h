#ifndef MOM_LAYER_LINES_H
#define MOM_LAYER_LINES_H
#include "../include/mk_mom_layer.h"
#include "../include/mk_mom_layer_port.h"

/* Common mesh for the L and 2L standards. Both solve the finite PEC box. */
static int field_line(int micro,int spans,int width_cells,int along,int depth,double hz,
        int grounded,double complex *z,double complex *s)
{
    int nx=along*spans,ny=12*width_cells,mid=(ny-width_cells)/2;
    size_t ncell=(size_t)nx*ny;
    double h[2]={micro?0.0005:0.0008,micro?0.008:0.0008};
    double complex er[2]={4.0,micro?1.0:4.0},ref[2]={50,50};
    unsigned char *mask=calloc(3*ncell,1);
    if (!mask) return 0;
    for (int y=mid;y<mid+width_cells;++y)
        for (int x=0;x<nx;++x) mask[(size_t)y*nx+x]=1;
    if (grounded) mask[ncell+(size_t)mid*nx+nx/3]=1;
    mk_mom_layer b={nx,ny,2,0.008*spans,0.012,h,er,mask,mask+ncell,NULL};
    int nb=mk_mom_layer_mesh(&b,NULL,0),ok=0;
    mk_mom_layer_edge *e=NULL;
    int *port=NULL;
    double complex *a=NULL,*j=NULL;
    if (nb<=0) goto end;
    e=malloc((size_t)nb*sizeof *e);
    port=calloc((size_t)nb,sizeof *port);
    a=malloc((size_t)nb*nb*sizeof *a);
    j=malloc((size_t)nb*2*sizeof *j);
    if (!e || !port || !a || !j || mk_mom_layer_mesh(&b,e,nb)!=nb) goto end;
    for (int i=0;i<nb;++i) if (e[i].axis==0) port[i]=e[i].x==0?1:(e[i].x==nx?2:0);
    ok=mk_mom_layer_matrix(&b,hz,depth*nx,depth*ny,e,nb,a) &&
       mk_mom_layer_ports(&b,e,nb,a,port,2,ref,z,s,j);
end:
    free(j); free(a); free(port); free(e); free(mask);
    return ok;
}

static int fitted_line(int micro,int width_cells,int along,int depth,double hz,
                       double *zc,double *eff,double *residual,double complex *shunt)
{
    double complex z[4],zz[4],s[4],zs[4],t[4],ref[2]={50,50},y[2];
    mk_net_basis az={MK_NET_Z,MK_NET_POWER,NULL},at={MK_NET_ABCD,MK_NET_POWER,NULL};
    if (!field_line(micro,1,width_cells,along,depth,hz,0,z,s) ||
        !field_line(micro,2,width_cells,along,depth,hz,0,zz,s) ||
        !mk_mom_layer_calibrate(z,zz,50.0,shunt,residual)) return 0;
    y[0]=y[1]=*shunt;
    if (!mk_mom_layer_deembed(2,z,y,ref,zs,s) || mk_net_convert(2,az,zs,at,t)) return 0;
    *zc=creal(csqrt(t[1]/t[2]));
    double theta=creal(cacos((t[0]+t[3])*0.5));
    double index=theta*299792458.0/(2*MK_FFT_PI*hz*0.008);
    *eff=index*index;
    return isfinite(*zc) && isfinite(*eff);
}
#endif
