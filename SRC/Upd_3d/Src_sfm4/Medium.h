#ifndef SFM_MEDIUM_H
#define SFM_MEDIUM_H

#include <stddef.h>

typedef struct { double vp, vs, rho; } Material;
typedef struct {
    size_t nx, nz;
    double *x, *z;
    Material *data;
} MediumModel;

/* x/z in m (z positive down); x outermost, z innermost in the file. */
void read_medium(const char *path, double width, double depth, MediumModel *model);
Material sample_medium(const MediumModel *model, double x, double z);
void free_medium(MediumModel *model);

#endif
