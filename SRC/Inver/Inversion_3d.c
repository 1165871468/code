#include "Inversion_tt.h"
#include <float.h>
#include <stdio.h>
#include <unistd.h>

#include "Inversion_3d.h"

static int Read_config_rows(char rows[19][500]);
static void Model_grid_infor(int *nx, int *ny, int *nz, double lo[3], double hi[3]);
static void Read_python_command(char command[128]);

static void Collect_matrix(const InversionMode *branch, int step, int Ns, int Nr, int row, int col, double *data, double *G);
static void Matrix_infor(int *num_cor, int *Ns, int *Nr, int *col, int *step, double *eta, double *damping, double weights[3]);

int main(int argc, char **argv)
{
    int num_cor, Ns, Nr, col, step_max;
    double eta, damping, weights[3];
    const char *solver = getenv("CG_SOLVER");
    if (!solver || !*solver) solver = "appendix";
    int analytic = !strcmp(solver, "analytic");
    if (!analytic && strcmp(solver, "appendix")) {
        fprintf(stderr, "CG_SOLVER must be appendix or analytic\n");
        return EXIT_FAILURE;
    }
    printf("CG solver = %s\n", solver);
    Matrix_infor(&num_cor, &Ns, &Nr, &col, &step_max, &eta, &damping, weights);
    if (SELECTED_MODE.method == 4) {
        printf("Joint weights (TT CS CT) = %g %g %g\n", weights[0], weights[1], weights[2]);
        if (argc == 2 && !strcmp(argv[1], "--check-weights")) return EXIT_SUCCESS;
    }
    double *velc = Arraydouble1(col);
    double *deltaX = Arraydouble1(col);
    Initial_velocity0(col, velc);

    for (int step = 0; step < step_max; step++) {
        Iteration it = {step, Ns, Nr, col, eta, damping, analytic};
        printf("\nInversion step = %d (%s)\n", step+1, SELECTED_MODE.name);
        if (step > 0) Get_gradient(num_cor);
        Initial_velocity1(col, velc);

        if (SELECTED_MODE.method == 4) {
            if (!Solve_joint(&it, velc, deltaX, weights)) break;
        } else {
            double rms;
            int changed = Solve_branch(&SELECTED_MODE, &it, deltaX, &rms);
            char path[100];
            snprintf(path, sizeof path, "../Output/Result/rms_%s.txt", SELECTED_MODE.name);
            FILE *fp = Open_file(path, step ? "a" : "w");
            if (!step) fprintf(fp, "# iteration RMS_s\n");
            fprintf(fp, "%d %.16e\n", step, rms);
            fclose(fp);
            if (!changed) {
                puts(rms == 0 ? "Zero residual: no model update required." : "No model update.");
                break;
            }
            for (int i = 0; i < col; i++) velc[i] *= 1.0 - deltaX[i];
        }
        Model_update(step+1, col, deltaX, velc);
        Output_delta(step+1, col, deltaX);
    }
    free(deltaX);
    free(velc);
    return EXIT_SUCCESS;
}

/* RMS uses accepted observations only. Scale before squaring to avoid overflow. */
static double Residual_rms(int n, double *data)
{
    double scale = Max_abs_vec(n, data);
    if (scale == 0) return 0;
    long double sum = 0;
    for (int i = 0; i < n; i++) {
        long double value = (long double)data[i]/scale;
        sum += value*value;
    }
    return scale * (double)sqrtl(sum/n);
}

/* Fixed G within one outer iteration: J = (||Gx-b||^2 + lambda ||x||^2)/2.
   Apply G and G^T directly to the same row-major matrix. */
static double Objective_gradient(int rows, int cols, double *G, double *b,
                                 double lambda, double *x, double *g)
{
    double value = 0;
    for (int j = 0; j < cols; j++) {
        if (g) g[j] = lambda*x[j];
        value += lambda*x[j]*x[j];
    }
    for (int i = 0; i < rows; i++) {
        double *a = G + i*cols;
        double residual = Vector_product(cols, a, x) - b[i];
        value += residual*residual;
        if (g) for (int j = 0; j < cols; j++) g[j] += a[j]*residual;
    }
    if (!isfinite(value)) {
        fprintf(stderr, "Non-finite CG objective\n");
        exit(EXIT_FAILURE);
    }
    return 0.5*value;
}

/* With the project's half-squared objective, 2*gamma is the curvature. */
static double CG_fitted_step(double f1, double f2, double slope, double trial)
{
    double gamma = ((f2-f1) - slope*trial)/trial/trial;  /* A4 */
    if (!isfinite(gamma) || gamma <= 0) {
        fprintf(stderr, "Warning: CG non-positive or invalid curvature "
                "(gamma=%.16e, f1=%.16e, f2=%.16e). Keeping current iterate.\n",
                gamma, f1, f2);
        return 0;
    }
    return -0.5*slope/gamma;  /* A5 */
}

/* Pan et al. (2024), Appendix A. Test models are always relative to x.
   A7 uses the reduced step computed in A6, as in the original solver. */
static double CG_appendix_step(int rows, int cols, double *G, double *b, double damping,
                               double *x, double *p, double *scratch,
                               double f1, double slope, int *reductions)
{
    if (slope == 0 || f1 == 0) return 0;
    double trial = -2.0*f1/slope;  /* A3 */
    for (int k = 0; k < 32; k++) {
        if (!isfinite(trial) || trial <= 0) break;
        for (int j = 0; j < cols; j++) scratch[j] = x[j] + trial*p[j];
        double f2 = Objective_gradient(rows, cols, G, b, damping, scratch, NULL);
        if (f2 <= f1) return CG_fitted_step(f1, f2, slope, trial);
        trial *= f1/(f1+f2);  /* A6-A9 */
        ++*reductions;
    }
    fprintf(stderr, "Warning: CG trial step search failed. Keeping current iterate.\n");
    return 0;
}

/* Optional exact line search for the same fixed, damped linear system. */
double CG_analytic_step(int rows, int cols, double *G, double damping,
                        double *p, double slope)
{
    double curvature = damping*Vector_product(cols, p, p);
    for (int i = 0; i < rows; i++) {
        double gp = Vector_product(cols, G+i*cols, p);
        curvature += gp*gp;
    }
    if (!isfinite(curvature) || curvature <= 0) {
        fprintf(stderr, "Warning: CG non-positive or invalid curvature %.16e. "
                "Keeping current iterate.\n", curvature);
        return 0;
    }
    return -slope/curvature;
}

/* PR+ (A2). A separate baseline is required for each damping trial. */
static double CG(const Iteration *it, int rows, double *G, double *b, double lambda,
                 double *x, double *g, double *previous, double *p, int *steps, int *reductions)
{
    int cols = it->col;
    memset(x, 0, cols*sizeof(*x));
    double value = Objective_gradient(rows, cols, G, b, lambda, x, g);
    const double fixe = value;
    *steps = 0;
    if (fixe == 0) return 0;
    double norm0 = Vector_product(cols, g, g), old_norm = 0;
    for (; *steps < 100; ++*steps) {
        double norm = Vector_product(cols, g, g);
        if (!isfinite(norm)) {
            fprintf(stderr, "Non-finite CG gradient\n"); exit(EXIT_FAILURE);
        }
        /* Preserve the original corrected ratio, dividing before scaling.
           A stationary damped solution can have a nonzero residual floor. */
        if (!it->analytic && (value/fixe)/(1.0 + 1.e-3) <= 0.01) return value;
        if (norm <= 1e-16*norm0) return value;
        double beta = 0;
        if (*steps > 0) {
            double numerator = 0;
            for (int j = 0; j < cols; j++) numerator += g[j]*(g[j]-previous[j]);
            beta = fmax(0, numerator/old_norm);
        }
        for (int j = 0; j < cols; j++) p[j] = beta == 0 ? -g[j] : -g[j]+beta*p[j];
        double slope = Vector_product(cols, g, p);
        if (!isfinite(slope) || slope >= -1e-12*norm) {
            for (int j = 0; j < cols; j++) p[j] = -g[j];
            slope = -norm;
        }
        /* previous is no longer needed after A2, so reuse it for the trial. */
        double alpha = it->analytic
            ? CG_analytic_step(rows, cols, G, lambda, p, slope)
            : CG_appendix_step(rows, cols, G, b, lambda, x, p, previous, value, slope, reductions);
        if (alpha == 0) return value;
        if (!isfinite(alpha) || alpha <= 0) {
            fprintf(stderr, "Invalid CG step length\n"); exit(EXIT_FAILURE);
        }
        old_norm = norm;
        for (int j = 0; j < cols; j++) {
            previous[j] = g[j];
            x[j] += alpha*p[j];
        }
        double next = Objective_gradient(rows, cols, G, b, lambda, x, g);
        if (next > value + 64*DBL_EPSILON*value) {
            fprintf(stderr, "CG objective increased from %.16e to %.16e\n", value, next);
            exit(EXIT_FAILURE);
        }
        value = next;
    }
    return value;
}

static void Solve_damped(const Iteration *it, int rows, double *G, double *b, double *x)
{
    int cols = it->col, steps, reductions = 0;
    double *g = Arraydouble1(cols), *previous = Arraydouble1(cols), *p = Arraydouble1(cols);
    double lambda = it->damping;
    double before = Objective_gradient(rows, cols, G, b, lambda, x, g);
    /* For lambda > 0, ||x||_inf <= ||G^T b||_2 / lambda at the minimizer.
       Try the requested damping first. If needed, bracket a feasible step
       and retain only tested solutions within the configured perturbation. */
    double bound = sqrt(Vector_product(cols, g, g))/it->eta;
    double after = CG(it, rows, G, b, lambda, x, g, previous, p, &steps, &reductions);
    if (Max_abs_vec(cols, x) > it->eta) {
        double low = lambda, high = fmax(2*lambda, bound);
        double *trial = Arraydouble1(cols);
        int trial_steps;
        for (int k = 0; k < 16; k++) {
            if (!isfinite(high) || high <= low) {
                fprintf(stderr, "Cannot bracket damping\n"); exit(EXIT_FAILURE);
            }
            after = CG(it, rows, G, b, high, x, g, previous, p, &steps, &reductions);
            if (Max_abs_vec(cols, x) <= it->eta) break;
            low = high;
            high *= 2;
        }
        if (Max_abs_vec(cols, x) > it->eta) {
            fprintf(stderr, "Cannot meet perturbation limit\n"); exit(EXIT_FAILURE);
        }
        lambda = high;
        for (int k = 0; k < 16 && high-low > 1e-3*high; k++) {
            double mid = low + (high-low)/2;
            double cost = CG(it, rows, G, b, mid, trial, g, previous, p, &trial_steps, &reductions);
            if (Max_abs_vec(cols, trial) > it->eta) {
                low = mid;
            } else {
                high = lambda = mid;
                after = cost;
                steps = trial_steps;
                memcpy(x, trial, cols*sizeof(*x));
            }
        }
        free(trial);
    }
    if (reductions)
        fprintf(stderr, "Warning: CG trial f2 > f1. Applied Appendix A6-A9 %d times "
                "across damping trials.\n", reductions);
    if (steps == 100) fprintf(stderr, "CG reached its iteration limit, using the last descent iterate\n");
    printf("CG steps=%d objective before=%.16e after=%.16e\n", steps, before, after);
    printf("damping=%.16e; maximal perturbation=%.16e\n", lambda, Max_abs_vec(cols, x));
    free(g); free(previous); free(p);
}

/* Solve without modifying the working model. Return whether an update exists. */
int Solve_branch(const InversionMode *branch, const Iteration *it, double *delta, double *rms)
{
    int row = Count_file(branch->error_file), col = it->col;
    if (row <= 0 || row > INT_MAX / col) {
        fprintf(stderr, "%s: invalid matrix size %d x %d\n", branch->error_file, row, col);
        exit(EXIT_FAILURE);
    }
    double *data = Arraydouble1(row), *G = Arraydouble1(row*col);
    Collect_matrix(branch, it->step, it->ns, it->nr, row, col, data, G);
    *rms = Residual_rms(row, data);
    printf("%s Rows=%d RMS=%.16e(s)\n", branch->name, row, *rms);
    memset(delta, 0, col*sizeof(*delta));
    if (*rms > 0 && it->eta > 0) Solve_damped(it, row, G, data, delta);
    free(G); free(data);
    return Max_abs_vec(col, delta) > 0;
}

void Model_update(int step, int col, double *deltaX, double *velc)
{
    int nx, ny, nz, i, j, k, count2, offx, offy, offz, expected, fs, base[3];
    double lo[3], hi[3], spacing[3], fraction[3], part[3];
    double **forward, **initial, point[3], vp, vp_per, perturbation, weight;
    char input_inversion_name[128], input_forward_name[128], output_inversion_name[128];
    char output_forward_name[128], output_result_name[128], output_perturb_name[128];
    char ff_command[300];
    FILE *fp_result, *fp_forward, *fp_update, *fp_perturb;

    snprintf(input_inversion_name, sizeof input_inversion_name,
        "../Output/Model/Inversion/vel_ini3d.txt");
    snprintf(input_forward_name, sizeof input_forward_name,
            "../Output/Model/Forward/vel3d.txt");
    snprintf(output_inversion_name, sizeof output_inversion_name,
            "../Output/Model/Inversion/vel3d.txt");
    snprintf(output_forward_name, sizeof output_forward_name,
            "../Output/Model/Forward/vel3d.txt");
    snprintf(output_result_name, sizeof output_result_name,
        "../Output/Result/vel3d%d.txt", step);
    snprintf(output_perturb_name, sizeof output_perturb_name,
        "../Output/Result/vel_Per%d.txt", step);

    Model_grid_infor(&nx, &ny, &nz, lo, hi);
    expected = nx * ny * nz;
    if (expected != col) {
        fprintf(stderr, "Grid parameters %d differ from matrix columns %d\n", expected, col);
        exit(1);
    }

    spacing[0] = (hi[0]-lo[0])/(nx-1);
    spacing[1] = (hi[1]-lo[1])/(ny-1);
    spacing[2] = (hi[2]-lo[2])/(nz-1);

    initial = Arraydouble2(col, 6);
    Rdfile(input_inversion_name, col, 6, initial);

    fp_result = Open_file(output_result_name, "w");
    fp_update = Open_file(output_inversion_name, "w");
    for (i = 0; i < col; i++) {
        int ix = i/(ny*nz), iy = (i/nz)%ny, iz = i%nz;
        double expected_point[3] = {lo[0]+ix*spacing[0], lo[1]+iy*spacing[1], lo[2]+iz*spacing[2]};
        
        for (j = 0; j < 3; j++) {
            if (fabs(initial[i][j]-expected_point[j]) > 0.051 + 1e-10*fabs(spacing[j])) {
                fprintf(stderr, "%s: grid order mismatch at row %d\n", input_inversion_name, i+1); exit(1);
            }
        }


        fprintf(fp_result, "%.16e\n", velc[i]);
        fprintf(fp_update, "%.15e %.15e %.15e %.15e %.15e %.15e\n",
                initial[i][0], initial[i][1], initial[i][2],
                velc[i], initial[i][4], initial[i][5]);
    }
    fclose(fp_result);
    fclose(fp_update);

    count2 = Count_file(input_forward_name);
    if (count2 < 1) { fprintf(stderr, "Missing forward velocity model: %s %d\n", input_forward_name, count2); exit(1); }

    forward = Arraydouble2(count2, 6);
    Rdfile(input_forward_name, count2, 6, forward);

    fp_forward = Open_file(output_forward_name, "w");
    fp_perturb = Open_file(output_perturb_name, "w");
    for (i = 0; i < count2; i++) {
        int inside = 1;

        for (j = 0; j < 3; j++) {
            point[j] = forward[i][j];
            if (point[j] < lo[j] || point[j] > hi[j]) inside = 0;
            fraction[j] = (point[j]-lo[j])/spacing[j];
            base[j] = (int)floor(fraction[j]);
        }
        
        vp = forward[i][3];

        if (inside) {
            int size[3] = {nx, ny, nz};
            for (j = 0; j < 3; j++) {
                if (base[j] == size[j]-1) base[j]--;
                part[j] = fraction[j]-base[j];
            }

            vp_per = 0.0;

            for (offx = 0; offx < 2; offx++)
                for (offy = 0; offy < 2; offy++)
                    for (offz = 0; offz < 2; offz++) {
                        k = ((base[0] + offx)*ny + base[1] + offy)*nz + base[2] + offz;

                        weight = (offx ? part[0] : 1.0-part[0]) *
                                 (offy ? part[1] : 1.0-part[1]) *
                                 (offz ? part[2] : 1.0-part[2]);

                        vp_per += weight*deltaX[k];
                    }

            vp = (1.0 - vp_per)*vp;
        }

        if (forward[i][3] == 0.0) {
            fprintf(stderr, "Zero initial Vp at forward model point %d\n", i); exit(1);
        }

        perturbation = (vp - forward[i][3])/forward[i][3];

        fprintf(fp_forward, "%.15e %.15e %.15e %.15e %.15e %.15e\n",
                point[0], point[1], point[2], vp, forward[i][4], forward[i][5]);
        fprintf(fp_perturb, "%.15e %.15e %.15e %.15e %.15e %.15e\n",
                point[0], point[1], point[2], perturbation, 0.0, 0.0);
    }
    fclose(fp_forward);
    fclose(fp_perturb);

    snprintf(output_result_name, sizeof output_result_name,
        "../Output/Result/vel3d_%d.txt", step);
    snprintf(ff_command, sizeof ff_command,
        "cp %s %s", output_forward_name, output_result_name);
    fs = system(ff_command);

    Freedouble2(col, initial);
    Freedouble2(count2, forward);
}

double Vector_product(long len, double *V1, double *V2)
{
    long i;
    double tmp;

    tmp=0.0;
    for(i=0;i<len;i++)
    {
        tmp+=V1[i]*V2[i];
    }

    return tmp;
}

double Max_abs_vec(long len, double *vector)
{
    long i;
    double tmp;

    tmp = 0.0;
    for (i = 0; i < len; i++)
    {
        if (tmp < fabs(vector[i]))
        {
            tmp = fabs(vector[i]);
        }
    }
    return tmp;
}

double interpolate(int n, double x, double y, double *arrfx, double *arrfz, double **arrfy)
{
    int i, j;
    double shapx, shapz, result;
    result = 0.0;

    for (i = 0; i < n - 1; i++)
    {
        if (arrfx[i] == arrfx[i + 1])
            arrfx[i + 1] = arrfx[i] + 0.000001;

        if (arrfz[i] == arrfz[i + 1])
            arrfz[i + 1] = arrfz[i] + 0.000001;
    }
    
    for (i = 0; i < n; i++)
    {
        for (j = 0; j < n; j++)
        {
            shapx = lagrange_value(n, i, x, arrfx);
            shapz = lagrange_value(n, j, y, arrfz);

            result += shapx * shapz * arrfy[i][j];
        }
    }

    return result;
}

double interpolate2D(int ix, int jy, double x, double y, double ***arrayData)
{
    int i, j;
    double cof1, cof2, ff;

    ff = 0.0;
    for (i = 0; i < 2; i++) {
        for (j = 0; j < 2; j++) {
            cof1 = (x - arrayData[ix+i][jy+j][0]) / (arrayData[ix+1][jy+1][0] - arrayData[ix][jy][0]);
            cof2 = (y - arrayData[ix+i][jy+j][1]) / (arrayData[ix+1][jy+1][1] - arrayData[ix][jy][1]);
            cof1 = 1.0 - fabs(cof1);
            cof2 = 1.0 - fabs(cof2);

            ff += arrayData[ix+i][jy+j][2]*cof1*cof2;
        }
    }

    return ff;
}

double lagrange_value(int n, int i, double x, double *data_x)
{
    int j;
    double term;

    term = 1.0;

    for (j = 0; j < n; j++)
    {
        if (i != j)
        {
            term *= (x - data_x[j]) / (data_x[i] - data_x[j]);
        }
    }

    return term;
}

int Count_file(const char *filename)
{
    int count = 0;
    int ch;
    int last = '\n';
    FILE *fp = fopen(filename, "r");

    if (fp == NULL) {
        perror(filename);
        return -1;
    }

    while ((ch = fgetc(fp)) != EOF) {
        if (ch == '\n') count++;
        last = ch;
    }

    if (ferror(fp)) {
        perror(filename);
        fclose(fp);
        return -1;
    }

    if (last != '\n') count++;  // 计入没有换行符的最后一行

    fclose(fp);
    return count;
}

FILE *Open_file(const char *flnm, const char *mode)
{
    FILE *fp1;

    if ((fp1 = fopen(flnm, mode)) == NULL)
    {
        perror(flnm); exit(1);
    }
    return fp1;
}

void Rdfile(char *flnm, int row, int col, double **array_data)
{
    int i, j, sf;
    double tt[100];
    char ch, FF[100], *ff;
    FILE *fp;

    fp = Open_file(flnm, "r");
    for (i = 0; i < row; i++) {
        for (j = 0; j < col; j++) {
            sf = fscanf(fp, "%lf", &tt[j]);
            array_data[i][j] = tt[j];
        }
    }
    fclose(fp);
}

int *Arrayint1(long Nx)
{
    long i;
    int *Array;
    Array=(int *)malloc(Nx*sizeof(int));
    for(i=0;i<Nx;i++)
        Array[i]=0;
    return Array;
}

double *Arraydouble1(long Nx)
{
    long i;
    double *Array;
    Array=(double *)malloc(Nx*sizeof(double));
    if (!Array) { perror("Arraydouble1"); exit(EXIT_FAILURE); }
    for(i=0;i<Nx;i++)
        Array[i]=0.0;
    return Array;
}

float *Arrayfloat1(long Nx)
{
    long i;
    float *Array;
    Array=(float *)malloc(Nx*sizeof(float));
    for(i=0;i<Nx;i++)
        Array[i]=0.0;
    return Array;
}

long *Arraylong1(long Nx)
{
    long i;
    long *Array;
    Array = (long *)malloc(Nx*sizeof(long));
    for(i=0;i<Nx;i++)
        Array[i]=0;
    return Array;
}

double **Arraydouble2(long Nx, long Nz)
{
    long i;
    double **Array;

    if (Nx <= 0 || Nz <= 0) {
        fprintf(stderr, "Error in Arraydouble2: Nx=%ld Nz=%ld\n", Nx, Nz);
        exit(EXIT_FAILURE);
    }

    Array = malloc(Nx * sizeof(double *));

    for (i = 0; i < Nx; i++)
        Array[i] = calloc(Nz, sizeof(double));

    return Array;
}

double ***Arraydouble3(long N1,long N2,long N3)
{
    long i,j,k;
    double ***Array;

    Array = (double ***)malloc(N1*sizeof(double **));

    for(i=0;i<N1;i++) {
        Array[i] = (double **)malloc(N2*sizeof(double *));
        for(j=0;j<N2;j++) {
            Array[i][j] = (double *)malloc(N3*sizeof(double));
            for(k=0;k<N3;k++) {
                Array[i][j][k]=0.0;
            }
        }
    }
    return Array;
}

void Freedouble2(long Nx, double **Array)
{
    long i;
    for(i=0;i<Nx;i++)
        free(Array[i]);
    free(Array);
}

void Freedouble3(long N1, long N2, double ***Array)
{
    long i, j;
    for(i = 0; i < N1; i++)
    {
        for (j = 0; j < N2; j++)
        {
            free(Array[i][j]);
        }
        
        free(Array[i]);
    }

    free(Array);
}

void Output_delta(int step, int col, double *deltaX)
{
    int i;
    char flnm1[100];
    FILE *fp1;

    sprintf(flnm1,"../Output/Result/vel_per_in%d.txt", step);

    if ((fp1 = fopen(flnm1, "w")) == NULL) {
        printf("Cannot open %s\n", flnm1); exit(1);
    }
    for (i = 0; i < col; i++) {
        fprintf(fp1, "%.16e\n", deltaX[i]);
    }
    fclose(fp1);
}

static void Collect_matrix(const InversionMode *branch, int step, int Ns, int Nr, int row, int col, double *data, double *G)
{
    char matrix[128], line[512], command[256];
    snprintf(matrix, sizeof matrix, "../Output/Model/Inversion/Sensitivity_in_%s.dat", branch->name);
    FILE *errors = Open_file(branch->error_file, "r");
    FILE *values = Open_file(matrix, "r");
    for (int i = 0; i < row; i++) {
        double residual;
        if (!fgets(line, sizeof line, errors) || !branch->parse_row(line, Ns, Nr, &residual)
                || !isfinite(residual)) {
            fprintf(stderr, "%s: invalid row %d\n", branch->error_file, i+1);
            exit(EXIT_FAILURE);
        }
        data[i] = -residual;
        for (int j = 0; j < col; j++) {
            double *entry = &G[i*col+j];
            if (fscanf(values, "%lf", entry) != 1 || !isfinite(*entry)) {
                fprintf(stderr, "%s: invalid value at row %d, col %d\n", matrix, i+1, j+1);
                exit(EXIT_FAILURE);
            }
        }
    }
    char extra;
    if (fscanf(values, " %c", &extra) != EOF || ferror(values)) {
        fprintf(stderr, "%s: expected exactly %d values\n", matrix, row*col);
        exit(EXIT_FAILURE);
    }
    fclose(errors);
    fclose(values);
    snprintf(command, sizeof command, "cp %s %s%d.txt", branch->archive_source, branch->archive_prefix, step);
    if (system(command) != 0) {
        fprintf(stderr, "Cannot archive %s\n", branch->archive_source);
        exit(EXIT_FAILURE);
    }
}

static void Matrix_infor(int *num_cor, int *Ns, int *Nr, int *col, int *step, double *eta, double *damping, double weights[3])
{
    char rows[19][500];
    Read_config_rows(rows);
    int nx, ny, nz3;
    double lo[3], hi[3];
    int method;
    char extra;
    if (sscanf(rows[18], "%lf %lf %lf %c", weights, weights+1, weights+2, &extra) != 3 ||
        weights[0] < 0 || weights[1] < 0 || weights[2] < 0 ||
        !isfinite(weights[0]+weights[1]+weights[2]) || weights[0]+weights[1]+weights[2] <= 0) {
        fprintf(stderr, "Config row 19: expected three nonnegative joint weights with positive finite sum\n");
        exit(EXIT_FAILURE);
    }

    Model_grid_infor(&nx, &ny, &nz3, lo, hi);
    if (sscanf(rows[15], "%d", &method) != 1 || method != SELECTED_MODE.method) {
        fprintf(stderr, "Inversion_%s_3d requires method %d\n", SELECTED_MODE.name, SELECTED_MODE.method);
        exit(EXIT_FAILURE);
    }
    if (sscanf(rows[5], "%d", Ns) != 1 ||
        sscanf(rows[6], "%d", Nr) != 1 ||
        sscanf(rows[11], "%d", step) != 1 ||
        sscanf(rows[12], "%lf", eta) != 1 ||
        sscanf(rows[13], "%lf", damping) != 1 || !isfinite(*damping) || *damping < 0 ||
        sscanf(rows[17], "%d", num_cor) != 1 ||
        *Ns < 1 || *Nr < 1 || *step < 1 || *num_cor < 1 || !isfinite(*eta) || *eta < 0.0) {
        fprintf(stderr, "Invalid source, receiver, inversion, or runtime parameters\n"); exit(1);
    }
    if (nx > INT_MAX/ny || nx*ny > INT_MAX/nz3) {
        fprintf(stderr, "Inversion grid exceeds int index limit\n"); exit(1);
    }
    *col = nx*ny*nz3;
}

static void Run_gradient_step(const char *stage, const char *format, ...)
{
    char command[512];
    va_list args;
    int n, status;

    va_start(args, format);
    n = vsnprintf(command, sizeof command, format, args);
    va_end(args);

    if (n < 0 || (size_t)n >= sizeof command) {
        fprintf(stderr, "Get_gradient: %s: 命令格式化失败或过长\n", stage);
        exit(EXIT_FAILURE);
    }

    printf("Get_gradient: %s\n", stage);
    fflush(stdout);

    status = system(command);
    if (status == -1) {
        perror(stage);
    } else if (WIFEXITED(status)) {
        int code = WEXITSTATUS(status);
        if (code == 0) return;
        fprintf(stderr, "Get_gradient: %s: 退出码 %d\n", stage, code);
    } else if (WIFSIGNALED(status)) {
        fprintf(stderr, "Get_gradient: %s: 被信号 %d 终止\n", stage, WTERMSIG(status));
    } else {
        fprintf(stderr, "Get_gradient: %s: 异常退出，状态 %d\n", stage, status);
    }

    exit(EXIT_FAILURE);
}

void Get_gradient(int num)
{
    char python_command[128];

    if (num < 1) {
        fprintf(stderr, "Get_gradient: MPI 进程数必须大于 0\n");
        exit(EXIT_FAILURE);
    }

    Read_python_command(python_command);
    /* 配置中只填解释器名称或路径，例如 python3 或 /opt/venv/bin/python。 */
    if (python_command[0] == '\0' || strchr(python_command, '\'') != NULL) {
        fprintf(stderr, "Get_gradient: Python 解释器名称或路径无效\n");
        exit(EXIT_FAILURE);
    }

    Run_gradient_step("extract_2d_slices_from_3d.py", "cd ./Model && '%s' ./extract_2d_slices_from_3d.py", python_command);

    Run_gradient_step("Update", "mpirun -np %d ./Update", num);

    Run_gradient_step("time_diff", "cd ./Source && '%s' ./time_diff_%s.py", python_command, SELECTED_MODE.name);

    Run_gradient_step("soomth_optimized.py", "cd ./Sens && '%s' ./soomth_optimized.py", python_command);

    Run_gradient_step("integral2d_to_inversion3d.py", "cd ./Sens && '%s' ./integral2d_to_inversion3d.py", python_command);
    
    Run_gradient_step("kernel", "cd ./Sens && '%s' ./kernel_%s.py", python_command, SELECTED_MODE.name);
}

void Initial_velocity0(int col, double *velc)
{
    int i, fs;
    char flnm1[100];
    double tt1, tt2, tt3, tt4, tt5, tt6;
    FILE *fp1;

    sprintf(flnm1, "../Output/Model/Inversion/vel_ini3d.txt");
    
    if ((fp1 = fopen(flnm1, "r")) == NULL) {
        printf("Can not open this file -- %s -- Initial_velocity\n", flnm1); exit(1);
    }

    for (i = 0; i < col; i++) {
        fs = fscanf(fp1, "%lf%lf%lf%lf%lf%lf", &tt1, &tt2, &tt3, &tt4, &tt5, &tt6);
        if (fs != 6) { fprintf(stderr, "%s: invalid row %d\n", flnm1, i+1); exit(1); }
        velc[i] = tt4;
    }
    
    fclose(fp1);
}

void Initial_velocity1(int col, double *velc)
{
    int i, count, fs;
    char flnm1[100];
    double tt1, tt2, tt3, tt4, tt5, tt6;
    FILE *fp1;

    sprintf(flnm1, "../Output/Model/Inversion/vel3d.txt");
    if ((fp1 = fopen(flnm1, "r")) == NULL) {
        printf("Can not open this file -- %s -- Initial_velocity1\n", flnm1); exit(1);
    }

    count = Count_file(flnm1);
    if (count != col) {
        printf("The data is not marching! -- Initial_velocity1\n"); exit(1);
    }

    for (i = 0; i < col; i++) {
        fs = fscanf(fp1, "%lf%lf%lf%lf%lf%lf", &tt1, &tt2, &tt3, &tt4, &tt5, &tt6);
        if (fs != 6) { fprintf(stderr, "%s: invalid row %d\n", flnm1, i+1); exit(1); }
        velc[i] = tt4;
    }
    
    fclose(fp1);
}

void modInforIn(int *numx, int *numz, double *x0, double *x1, double *z0, double *z1)
{
    int i, j, ii1, ii2, sf1;
    double dd1, dd2;
    char cc1[500], flnm1[100], flnm2[100], *sf2;
    FILE *fp1;

    sprintf(flnm1, "../Input/parameters_inversion.config");

    if ((fp1 = fopen(flnm1, "r")) == NULL)
    {
        printf("Can not read this file -- %s", flnm1); exit(1);
    }
    ////////////////////////////////////////////////////////////////////////////
    sf1 = fscanf(fp1, "%lf%lf", &dd1, &dd2);  sf2 = fgets(cc1, 500, fp1); // 1
    *x0 = dd1; *x1 = dd2;
    sf1 = fscanf(fp1, "%lf%lf", &dd1, &dd2);  sf2 = fgets(cc1, 500, fp1); // 2
    *z0 = dd1; *z1 = dd2;
    sf1 = fscanf(fp1, "%d%d", &ii1, &ii2);  sf2 = fgets(cc1, 500, fp1);   // 3
    *numx = ii1; *numz = ii2;
}

/* 配置行按 read_file.py 的 18 或 19 行格式解析；c: 后的内容是注释。 */
static int Read_config_rows(char rows[19][500])
{
    char line[500], *comment, *start;
    int count = 0;
    FILE *fp = fopen("../Input/parameters_inversion3d.config", "r");
    if (!fp) { perror("parameters_inversion3d.config"); exit(1); }
    while (fgets(line, sizeof(line), fp)) {
        comment = strstr(line, "c:");
        if (comment) *comment = '\0';
        start = line;
        while (*start == ' ' || *start == '\t') start++;
        if (*start == '\0' || *start == '\n' || *start == '\r') continue;
        if (count == 19) { fprintf(stderr, "Too many config rows\n"); exit(1); }
        strcpy(rows[count++], start);
    }
    fclose(fp);
    if (count != 18 && count != 19) {
        fprintf(stderr, "Expected 18 or 19 config rows; got %d\n", count); exit(1);
    }
    if (count == 18) strcpy(rows[18], "1 1 1");
    return count;
}

static void Model_grid_infor(int *nx, int *ny, int *nz, double lo[3], double hi[3])
{
    char rows[19][500];
    Read_config_rows(rows);
    if (sscanf(rows[0], "%lf %lf", &lo[0], &hi[0]) != 2 ||
        sscanf(rows[1], "%lf %lf", &lo[1], &hi[1]) != 2 ||
        sscanf(rows[2], "%lf %lf", &lo[2], &hi[2]) != 2 ||
        sscanf(rows[3], "%d %d %d", nx, ny, nz) != 3 ||
        *nx < 2 || *ny < 2 || *nz < 2 ||
        hi[0] <= lo[0] || hi[1] <= lo[1] || hi[2] <= lo[2]) {
        fprintf(stderr, "Invalid 3D inversion grid in config\n"); exit(1);
    }
}

static void Read_python_command(char command[128])
{
    char rows[19][500];
    Read_config_rows(rows);
    if (sscanf(rows[16], "%127s", command) != 1) {
        fprintf(stderr, "Missing Python command in parameters_inversion3d.config\n");
        exit(1);
    }
}