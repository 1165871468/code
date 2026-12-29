#include "Inversion_3d.h"
#include <math.h>
#include <stdio.h>

static int parse_tt(const char *line, int ns, int nr, double *residual)
{
    int s, r;
    double cc;
    char extra;
    return sscanf(line, "%d %d %lf %lf %c", &s, &r, residual, &cc, &extra) == 4
        && s >= 1 && s <= ns && r >= 1 && r <= nr && isfinite(cc);
}

const InversionMode tt_mode = {
    .method = 1,
    .name = "tt",
    .error_file = "../Output/Error/Error.txt",
    .archive_source = "../Output/Error/Error_1.txt",
    .archive_prefix = "../Output/Error/Error",
    .parse_row = parse_tt
};
