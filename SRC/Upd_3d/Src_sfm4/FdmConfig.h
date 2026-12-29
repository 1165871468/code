#ifndef SFM_RUN_CONFIG_H
#define SFM_RUN_CONFIG_H

#define INPUT_PATH_SIZE 512

typedef struct {
    int stencil_order, pml_layers, exchange_rows, pml_exchange_points, nx, nz;
    double dx, dz;
} FdmConfig;

typedef struct {
    double width, depth, interface_z, duration, dt;
    short sem_order, ndiv, nstep, nsnap, snapshot_mode, pml_tag;
    double sem_element_size, sem_pml_x, sem_pml_z, pml_vp, pml_reflection;
    long source_count, receiver_count;
    char mesh_file[INPUT_PATH_SIZE], source_file[INPUT_PATH_SIZE], receiver_file[INPUT_PATH_SIZE];
    char tensor_file[INPUT_PATH_SIZE], source_time_file[INPUT_PATH_SIZE], delta_file[INPUT_PATH_SIZE];
    char medium_file[INPUT_PATH_SIZE];
    FdmConfig fdm;
} RunConfig;

void read_run_config(const char *path, RunConfig *cfg);

#endif
