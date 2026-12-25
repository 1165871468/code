#include <ctype.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "FdmConfig.h"

static void fail(const char *path, const char *key, const char *reason)
{
    fprintf(stderr, "%s: %s: %s\n", path, key, reason);
    exit(EXIT_FAILURE);
}

static char *trim(char *s)
{
    while (isspace((unsigned char)*s)) s++;
    char *end = s + strlen(s);
    while (end > s && isspace((unsigned char)end[-1])) *--end = '\0';
    return s;
}

static int intervals(const char *path, const char *key, double width, double spacing)
{
    double count = width / spacing;
    if (!(count >= 1 && count <= INT_MAX/8) || fabs(count-round(count)) > 1e-8)
        fail(path, key, "must contain a whole number of FDM intervals");
    return (int)round(count);
}

static void resolve_path(const char *config, const char *key, const char *value, char *out)
{
    const char *slash = strrchr(config, '/');
    size_t prefix = value[0] == '/' || !slash ? 0 : (size_t)(slash-config+1);
    if (prefix + strlen(value) >= INPUT_PATH_SIZE)
        fail(config, key, "path too long");
    memcpy(out, config, prefix);
    strcpy(out+prefix, value);
}

void read_run_config(const char *path, RunConfig *cfg)
{
    enum { REAL, SHORT_INT, LONG_INT, INT, FILE_PATH };
    FdmConfig *fdm = &cfg->fdm;
    const struct { const char *key; int kind; void *out; double min, max; } keys[] = {
        {"model_width", REAL, &cfg->width}, {"model_depth", REAL, &cfg->depth},
        {"interface_z", REAL, &cfg->interface_z}, {"duration", REAL, &cfg->duration},
        {"dt", REAL, &cfg->dt},
        {"sem_order", SHORT_INT, &cfg->sem_order, 1, 9},
        {"sem_element_size", REAL, &cfg->sem_element_size},
        {"sem_locator_subdiv", SHORT_INT, &cfg->ndiv, 2, 99},
        {"sem_pml_x", REAL, &cfg->sem_pml_x}, {"sem_pml_z", REAL, &cfg->sem_pml_z},
        {"sem_pml_tag", SHORT_INT, &cfg->pml_tag, 1, SHRT_MAX},
        {"pml_vp", REAL, &cfg->pml_vp}, {"pml_reflection", REAL, &cfg->pml_reflection},
        {"fdm_order", INT, &fdm->stencil_order, 2, 12},
        {"fdm_dx", REAL, &fdm->dx}, {"fdm_dz", REAL, &fdm->dz},
        {"fdm_pml_layers", INT, &fdm->pml_layers, 1, INT_MAX/8},
        {"exchange_rows", INT, &fdm->exchange_rows, 0, INT_MAX/8},
        {"print_every", SHORT_INT, &cfg->nstep, 1, SHRT_MAX},
        {"snapshot_every", SHORT_INT, &cfg->nsnap, 1, SHRT_MAX},
        {"snapshot_mode", SHORT_INT, &cfg->snapshot_mode, 0, 1},
        {"source_count", LONG_INT, &cfg->source_count, 1, INT_MAX},
        {"receiver_count", LONG_INT, &cfg->receiver_count, 1, SHRT_MAX},
        {"sem_mesh_file", FILE_PATH, cfg->mesh_file},
        {"source_file", FILE_PATH, cfg->source_file}, {"receiver_file", FILE_PATH, cfg->receiver_file},
        {"moment_tensor_file", FILE_PATH, cfg->tensor_file},
        {"source_time_file", FILE_PATH, cfg->source_time_file},
        {"delta_file", FILE_PATH, cfg->delta_file},
        {"medium_file", FILE_PATH, cfg->medium_file},
        {"pml_exchange_points", INT, &fdm->pml_exchange_points, 2, 4}
    };
    enum { KEY_COUNT = sizeof keys/sizeof keys[0] };
    int seen[KEY_COUNT] = {0};
    fdm->pml_exchange_points = 2;  /* absent in earlier case files */
    char line[1024];
    FILE *fp = fopen(path, "r");
    if (!fp) { perror(path); exit(EXIT_FAILURE); }
    while (fgets(line, sizeof line, fp)) {
        char *hash = strchr(line, '#'), *s, *eq, *key, *value, *end;
        int i;
        if (hash) *hash = '\0';
        s = trim(line);
        if (!*s) continue;
        eq = strchr(s, '=');
        if (!eq) fail(path, s, "expected key = value");
        *eq = '\0';
        key = trim(s); value = trim(eq+1);
        for (i = 0; i < KEY_COUNT && strcmp(key, keys[i].key); i++) {}
        if (i == KEY_COUNT || seen[i]++) fail(path, key, "unknown or repeated key");
        if (!*value) fail(path, key, "missing value");
        if (keys[i].kind == FILE_PATH) {
            resolve_path(path, key, value, keys[i].out);
            continue;
        }
        double v = strtod(value, &end);
        if (end == value || *trim(end) || !isfinite(v)) fail(path, key, "expected a finite number");
        if (keys[i].kind == REAL) {
            *(double *)keys[i].out = v;
        } else {
            if (v < keys[i].min || v > keys[i].max || v != floor(v))
                fail(path, key, "integer outside supported range");
            if (keys[i].kind == SHORT_INT) *(short *)keys[i].out = (short)v;
            else if (keys[i].kind == LONG_INT) *(long *)keys[i].out = (long)v;
            else *(int *)keys[i].out = (int)v;
        }
    }
    
    if (ferror(fp)) fail(path, "read", "cannot read configuration");
    fclose(fp);
    for (int i = 0; i < KEY_COUNT; i++)
        if (!seen[i] && strcmp(keys[i].key, "pml_exchange_points")) fail(path, keys[i].key, "required parameter is missing");

    if (!(cfg->width > 0 && cfg->interface_z > 0 && cfg->depth > cfg->interface_z))
        fail(path, "geometry", "require model_width > 0 and 0 < interface_z < model_depth");
    if (!(cfg->dt > 0 && cfg->duration/cfg->dt >= 1 && cfg->duration/cfg->dt < INT_MAX))
        fail(path, "time", "invalid dt or number of time steps");
    if (!(cfg->sem_element_size > 0 && cfg->sem_pml_x > 0 && cfg->sem_pml_z >= 0
          && cfg->pml_vp > 0 && cfg->pml_reflection > 0 && cfg->pml_reflection < 1))
        fail(path, "PML", "invalid SEM element size or PML parameters");
    if (!(fdm->dx > 0 && fdm->dz > 0))
        fail(path, "fdm_dx/fdm_dz", "spacing must be positive");
    if (fdm->stencil_order % 2 || fdm->pml_layers < fdm->stencil_order)
        fail(path, "FDM stencil", "order must be even and PML layers must be at least the order");
    if (fdm->pml_exchange_points != 2 && fdm->pml_exchange_points != 4)
        fail(path, "pml_exchange_points", "use 2 for linear or 4 for cubic");
    if (fdm->pml_layers+1 < fdm->pml_exchange_points)
        fail(path, "pml_exchange_points", "not enough nodes on each side PML");
    if (fdm->pml_layers*fdm->dx + 1e-8*fmax(1., cfg->sem_pml_x) < cfg->sem_pml_x)
        fail(path, "fdm_pml_layers", "side PML is narrower than the SEM side PML");

    const int order = fdm->stencil_order;
    const int min_rows = order > 5 ? order : 5;
    const int auto_rows = 2 * order > min_rows ? 2 * order : min_rows;
    
    if (fdm->exchange_rows == 0)
        fdm->exchange_rows = auto_rows;
    if (fdm->exchange_rows < min_rows)
        fail(path, "exchange_rows", "overlap is below the configured minimum");
    if (fdm->exchange_rows * fdm->dz > cfg->interface_z)
        fail(path, "exchange_rows", "overlap extends above z=0");

    fdm->nx = intervals(path, "model_width/fdm_dx", cfg->width, fdm->dx);
    int deep = intervals(path, "(model_depth-interface_z)/fdm_dz", cfg->depth-cfg->interface_z, fdm->dz);
    if (fdm->nx < fdm->stencil_order || deep < fdm->stencil_order)
        fail(path, "geometry", "FDM physical domain is too small for the stencil");
    fdm->nz = deep + fdm->exchange_rows;
}
