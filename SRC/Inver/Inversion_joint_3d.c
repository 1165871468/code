#include "Inversion_3d.h"
#include "Inversion_tt.h"


const InversionMode joint_mode = {.method = 4, .name = "joint"};

static void Save_candidate(const char *name, const Iteration *it, double **grid)
{
    char path[128];
    snprintf(path, sizeof path, "../Output/Model/Inversion/vel_%s_%03d.txt", name, it->step+1);
    FILE *fp = Open_file(path, "w");
    for (int i = 0; i < it->col; i++) {
        fprintf(fp, "%.16e %.16e %.16e %.16e %.16e %.16e\n",
                grid[i][0], grid[i][1], grid[i][2], grid[i][3], grid[i][4], grid[i][5]);
    }
    if (fclose(fp)) { perror(path); exit(EXIT_FAILURE); }
}

int Solve_joint(const Iteration *it, double *vp, double *delta, const double w[3])
{
    const InversionMode *branches[] = {&tt_mode, &cs_mode, &ct_mode};
    double rms[3], total = w[0]+w[1]+w[2];
    double **candidate = Arraydouble2(3, it->col);
    int active = 0;
    for (int b = 0; b < 3; b++) {
        int changed = Solve_branch(branches[b], it, delta, &rms[b]);
        if (changed && w[b] > 0) active = 1;
        for (int i = 0; i < it->col; i++) {
            candidate[b][i] = vp[i] * (1.0 - delta[i]);
            if (!isfinite(candidate[b][i]) || candidate[b][i] <= 0 || fabs(delta[i]) > it->eta) {
                fprintf(stderr, "%s: invalid Vp update at node %d\n", branches[b]->name, i+1);
                exit(EXIT_FAILURE);
            }
        }
    }

    /* RMS belongs to V_k, before applying the three updates. */
    FILE *fp = Open_file("../Output/Result/rms_joint.txt", it->step ? "a" : "w");
    if (!it->step) fprintf(fp, "# iteration RMS_TT_s RMS_CS_s RMS_CT_s\n");
    fprintf(fp, "%d %.16e %.16e %.16e\n", it->step, rms[0], rms[1], rms[2]);
    fclose(fp);

    double **grid = Arraydouble2(it->col, 6);
    Rdfile("../Output/Model/Inversion/vel3d.txt", it->col, 6, grid);
    for (int b = 0; b < 3; b++) {
        for (int i = 0; i < it->col; i++) grid[i][3] = candidate[b][i];
        Save_candidate(branches[b]->name, it, grid);
    }
    for (int i = 0; i < it->col; i++) {
        double next = (w[0]*candidate[0][i]+w[1]*candidate[1][i]+w[2]*candidate[2][i])/total;
        if (!active || it->eta == 0) next = vp[i];
        if (!isfinite(next) || next <= 0) {
            fprintf(stderr, "Invalid joint velocity at node %d\n", i+1);
            exit(EXIT_FAILURE);
        }
        /* The forward grid uses the original trilinear relative-update convention. */
        delta[i] = 1.0 - next/vp[i];
        grid[i][3] = vp[i] = next;
    }
    Save_candidate("joint", it, grid);
    Freedouble2(it->col, grid);
    Freedouble2(3, candidate);
    printf("Joint maximal perturbation=%e\n", Max_abs_vec(it->col, delta));
    if (!active || it->eta == 0) {
        puts("No nonzero weighted update.");
        return 0;
    }
    return 1;
}
