#ifndef _CG_h
#define _CG_h

#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <sys/wait.h>

int Count_file(const char *FL);
int *Arrayint1(long Nx);
long *Arraylong1(long Nx);
float *Arrayfloat1(long Nx);

double *Arraydouble1(long Nx);
double **Arraydouble2(long Nx,long Nz);
double ***Arraydouble3(long N1,long N2,long N3);
double lagrange_value(int n, int i, double x, double *data_x);
double interpolate(int n, double x, double y, double *arrfx, double *arrfz, double **arrfy);
double interpolate2D(int ix, int jy, double x, double y, double ***arrayData);
double Max_abs_vec(long len, double *vector);
double Vector_product(long len, double *V1, double *V2);

FILE *Open_file(const char *flnm, const char *mode);

void Freedouble2(long Nx, double **Array);
void Freedouble3(long N1, long N2, double ***Array);
void Get_gradient(int num);
void Initial_velocity0(int col, double *velc);
void Initial_velocity1(int col, double *velc);
void Model_update(int step, int col, double *deltaX, double *velc);
void Output_delta(int step, int col, double *deltaX);
void Rdfile(char *flnm, int row, int col, double **array_data);
void modInforIn(int *numx, int *numz, double *x0, double *x1, double *z0, double *z1);


#endif
