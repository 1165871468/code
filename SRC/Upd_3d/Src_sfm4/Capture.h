#ifndef SFM_CAPTURE_H
#define SFM_CAPTURE_H
#include <stdio.h>

typedef struct { FILE *frames; int reverse; } Capture;
Capture capture_open(const char *prefix, const MediumModel *model,
                     long nsem, const long *nodes, double **xy,
                     const FdmGrid *g, double interface_z, int adjoint);
void capture_frame(Capture *out, long step, long nt, long nsem, const long *nodes,
                   const float *uxx, const float *uzz, const FdmGrid *g,
                   float **ux, float **uz);
#endif
