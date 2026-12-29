#include "Inversion_3d.h"
#include <stdio.h>

/* Error_dd_cs: s r1 r2 (dt_s,r1 - dt_s,r2). The common solver sets b = -residual. */
static int parse_cs(const char *line, int ns, int nr, double *residual)
{
    int s, r1, r2;
    char extra;
    return sscanf(line, "%d %d %d %lf %c", &s, &r1, &r2, residual, &extra) == 4
        && s >= 1 && s <= ns && r1 >= 1 && r1 < r2 && r2 <= nr;
}

const InversionMode cs_mode = {
    .method = 2,
    .name = "cs",
    .error_file = "../Output/Error/Error_dd_cs.txt",
    .archive_source = "../Output/Error/Error_dd_cs.txt",
    .archive_prefix = "../Output/Error/Error_dd_cs_",
    .parse_row = parse_cs
};
