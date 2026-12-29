#include "Inversion_3d.h"
#include <stdio.h>

/* Error_dd_ct: s1 s2 r (dt_s1,r - dt_s2,r). The shared solver sets b = -residual. */
static int parse_ct(const char *line, int ns, int nr, double *residual)
{
    int s1, s2, r;
    char extra;
    return sscanf(line, "%d %d %d %lf %c", &s1, &s2, &r, residual, &extra) == 4
        && s1 >= 1 && s1 < s2 && s2 <= ns && r >= 1 && r <= nr;
}

const InversionMode ct_mode = {
    .method = 3,
    .name = "ct",
    .error_file = "../Output/Error/Error_dd_ct.txt",
    .archive_source = "../Output/Error/Error_dd_ct.txt",
    .archive_prefix = "../Output/Error/Error_dd_ct_",
    .parse_row = parse_ct
};
