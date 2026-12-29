#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include "Medium.h"

static void fail(const char *path, const char *reason)
{
    fprintf(stderr, "%s: %s\n", path, reason);
    exit(EXIT_FAILURE);
}

static int same(double a, double b)
{
    return fabs(a-b) <= 1e-10*fmax(1., fmax(fabs(a), fabs(b)));
}

void read_medium(const char *path, double width, double depth, MediumModel *m)
{
    FILE *fp = fopen(path, "r");
    if (!fp) { perror(path); exit(EXIT_FAILURE); }
    
    unsigned long nx, nz;
    if (fscanf(fp, "%lu %lu", &nx, &nz) != 2 || !nx || !nz || nx > SIZE_MAX/sizeof(Material)/nz)
        fail(path, "expected a positive nx nz header");
    m->nx = nx; m->nz = nz;
    m->x = malloc(m->nx*sizeof *m->x);
    m->z = malloc(m->nz*sizeof *m->z);
    m->data = malloc(m->nx*m->nz*sizeof *m->data);
    if (!m->x || !m->z || !m->data) fail(path, "cannot allocate medium grid");

    for (size_t i = 0; i < m->nx; i++)
        for (size_t j = 0; j < m->nz; j++) {
            double x, z;
            Material *v = &m->data[i*m->nz+j];
            if (fscanf(fp, "%lf %lf %lf %lf %lf", &x,&z,&v->vp,&v->vs,&v->rho) != 5 ||
                !isfinite(x) || !isfinite(z) ||
                !(v->vp > sqrt(2.)*v->vs && v->vs > 0 && v->rho > 0 && v->rho <= FLT_MAX) ||
                !(v->vp*v->vp*v->rho < FLT_MAX) ||
                !((v->vp*v->vp-2*v->vs*v->vs)*v->rho > FLT_MIN && v->vs*v->vs*v->rho > FLT_MIN))
                fail(path, "invalid or missing x z Vp Vs rho row (requires positive, representable elastic moduli)");

            if (!j) m->x[i] = x;
            if (!i) m->z[j] = z;
            if (!same(x,m->x[i]) || !same(z,m->z[j]) ||
                (!j && i && x <= m->x[i-1]) || (!i && j && z <= m->z[j-1]))
                fail(path, "expected an increasing tensor grid, x outermost and z innermost");
        }
    char extra;
    if (fscanf(fp, " %c", &extra) == 1 || ferror(fp)) fail(path, "extra data or read error");
    fclose(fp);
    if ((m->nx > 1 && (m->x[0] > 1e-8 || m->x[m->nx-1] < width-1e-8)) ||
        (m->nz > 1 && (m->z[0] > 1e-8 || m->z[m->nz-1] < depth-1e-8)))
        fail(path, "medium grid must cover the full physical domain; singleton axes are constant");
}

static size_t bracket(const double *axis, size_t n, double v, double *t)
{
    *t = 0.;
    if (n == 1 || v <= axis[0]) return 0;
    if (v >= axis[n-1]) { *t = 1.; return n-2; }
    size_t lo = 0, hi = n-1;
    while (hi-lo > 1) {
        size_t mid = lo+(hi-lo)/2;
        if (v < axis[mid]) hi = mid;
        else lo = mid;
    }
    *t = (v-axis[lo])/(axis[hi]-axis[lo]);
    return lo;
}

static Material blend(Material a, Material b, double t)
{
    return (Material){a.vp+t*(b.vp-a.vp), a.vs+t*(b.vs-a.vs), a.rho+t*(b.rho-a.rho)};
}

Material sample_medium(const MediumModel *m, double x, double z)
{
    double tx, tz;
    size_t i = bracket(m->x,m->nx,x,&tx), j = bracket(m->z,m->nz,z,&tz);
    size_t i1 = i+(m->nx > 1), j1 = j+(m->nz > 1);
    return blend(blend(m->data[i*m->nz+j], m->data[i*m->nz+j1], tz),
                 blend(m->data[i1*m->nz+j], m->data[i1*m->nz+j1], tz), tx);
}

void free_medium(MediumModel *m)
{
    free(m->x); free(m->z); free(m->data);
}
