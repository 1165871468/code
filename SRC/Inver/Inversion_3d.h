#ifndef INVERSION_3D_H
#define INVERSION_3D_H

/* 各入口共用 CG、模型更新及迭代流程，各自定义观测文件和行格式。 */
typedef struct {
    int method;
    const char *name;
    const char *error_file;
    const char *archive_source;
    const char *archive_prefix;
    int (*parse_row)(const char *line, int ns, int nr, double *residual);
} InversionMode;

extern const InversionMode tt_mode, cs_mode, ct_mode, joint_mode;

typedef struct {
    int step, ns, nr, col;
    double eta, damping;
    int analytic;
} Iteration;

double CG_analytic_step(int rows, int cols, double *G, double damping,
                        double *p, double slope);
int Solve_branch(const InversionMode *branch, const Iteration *it, double *delta, double *rms);
int Solve_joint(const Iteration *it, double *vp, double *delta, const double weights[3]);
#endif
