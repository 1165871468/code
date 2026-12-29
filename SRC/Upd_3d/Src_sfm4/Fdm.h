#ifndef SFM_FDM_H
#define SFM_FDM_H

typedef struct {
    int nx, nz;               /* FDM physical intervals, before PML */
    int nxw, nzw;             /* existing time-loop bounds, after padding */
    int order, pml_layers;   /* order is the stencil half-width */
    long exchange_last;      /* last SEM→FDM replacement row, inclusive */
    double dx, dz;
} FdmGrid;

typedef struct {
    float **Ufx, **Ufz;       /* next displacement, available to SEM after advance */
    float **Vfx, **Vfz;       /* current displacement */
    float **tmpx, **tmpz;     /* previous displacement */
    float **Sx_fdm, **Sz_fdm; /* source spatial weights */
    float **Ufxtt, **Ufztt;   /* legacy temporal-difference outputs */
} FdmFields;

typedef struct {
    float **lamda_int, **mu_int, **rho_int;  /* regular nodes, used by PML */
    float **lamda_haf, **mu_haf, **rho_haf;  /* half-grid sampling, used in the interior */
    double **coeff1, **coeff2, **coeff_half;
} FdmMedium;

typedef struct {
    double vp, reflection;
    float **BPxlx, **BPxlz, **BPzlx, **BPzlz;
    float **BPxrx, **BPxrz, **BPzrx, **BPzrz;
    float **BPxuz, **BPzuz;
    float ****Ulx, ****Ulz, ****Urx, ****Urz, ****Uux, ****Uuz;
} FdmPml;

/* The caller allocates all buffers and keeps ownership. Coefficient matrices
   must be zero-initialized and have order×order entries; supported order: 1–6. */
void fdm_init_coefficients(int order, double **coeff1, double **coeff2, double **coeff_half);

/* Advance the FDM interior and PML. Save the old current field into tmp.
   Read Ufx/Ufz for FDM→SEM exchange before committing the step. */
void fdm_advance(const FdmGrid *grid, const FdmFields *fields,
                 const FdmMedium *medium, const FdmPml *pml,
                 double dt, double source_value);

/* Advance current displacement and overwrite rows 0..exchange_last with
   the externally interpolated SEM field. */
void fdm_commit_step(const FdmGrid *grid, const FdmFields *fields,
                     float **exchange_x, float **exchange_z);

#endif
