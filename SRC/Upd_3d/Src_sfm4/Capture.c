#include "Medium.h"
#include "Fdm.h"
#include "Capture.h"
#include <stdlib.h>

static void fail(void)
{
    fprintf(stderr, "Unable to write SFM kernel samples\n");
    exit(EXIT_FAILURE);
}

static FILE *open_capture(const char *prefix, const char *suffix, const char *mode)
{
    char path[4096];
    int n=snprintf(path,sizeof path,"%s.%s",prefix,suffix);
    if (n<0 || (size_t)n>=sizeof path) fail();
    FILE *fp=fopen(path,mode);
    if (!fp) fail();
    return fp;
}

static void vertex(FILE *fp, const MediumModel *model, double x, double z)
{
    Material m=sample_medium(model,x,z);
    if (fprintf(fp,"%.17g %.17g %.17g\n",x,-z,2*m.rho*m.vp*m.vp)<0) fail();
}

Capture capture_open(const char *prefix, const MediumModel *model,
                     long nsem, const long *nodes, double **xy,
                     const FdmGrid *g, double interface_z, int adjoint)
{
    if (!prefix) return (Capture){0};
    if (!adjoint) {
        FILE *meta=open_capture(prefix,"nodes","w");
        for (long i=0;i<nsem;i++) {
            long k=nodes[i]-1;
            vertex(meta,model,xy[k][0],xy[k][1]);
        }
        for (int i=0;i<=g->nx;i++)
            for (long j=1;j<=g->nz-g->exchange_last-1;j++)
                vertex(meta,model,i*g->dx,interface_z+j*g->dz);
        if (fclose(meta)) fail();
    }
    return (Capture){open_capture(prefix,"bin","wb"),adjoint};
}

void capture_frame(Capture *out, long step, long nt, long nsem, const long *nodes,
                   const float *uxx, const float *uzz, const FdmGrid *g,
                   float **ux, float **uz)
{
    if (!out->frames || (out->reverse ? nt+1-step : step)%5) return;
    for (long i=0;i<nsem;i++) {
        long k=nodes[i]-1;
        float v=uxx[k]+uzz[k];
        if (fwrite(&v,sizeof v,1,out->frames)!=1) fail();
    }
    for (int i=g->pml_layers;i<=g->pml_layers+g->nx;i++)
        for (long j=g->exchange_last+2;j<=g->nz;j++) {
            float v=(ux[i+1][j]-ux[i-1][j])/(2*g->dx)
                    +(uz[i][j+1]-uz[i][j-1])/(2*g->dz);
            if (fwrite(&v,sizeof v,1,out->frames)!=1) fail();
        }
}
