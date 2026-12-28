#include <stdio.h>
#include <math.h>

int main (void)
{
        int i, j, k, numnNx, numnNy, numnNz;
        double x1, x2, x3, y1, y2, y3, z1, z2, z3, delta_x, delta_y, delta_z;
        double vp1, vs1, rho1;
        FILE *fp1;

        numnNx = 20;
        numnNy = 20;
        numnNz = 10;

        x1 = 0.0;   x2 = 100000.0;
        y1 = 0.0;   y2 = 100000.0;
        z1 = 0.0;   z2 = 50000.0;

        delta_x = (x2 - x1) / (numnNx - 1);
        delta_y = (y2 - y1) / (numnNy - 1);
        delta_z = (z2 - z1) / (numnNz - 1);

        vp1 = 7000.0;
        vs1 = vp1 / sqrt(3.0);
        rho1 = 2600.0;

        fp1 = fopen("./model3d_ini.txt", "w");
        if (fp1 == NULL) {
                printf("Error: Failed to open file model3d_ini.txt\n"); return -1;
        }

        for (i = 0; i < numnNx; i++) {
                x3 = x1 + i*delta_x;
                for (j = 0; j < numnNy; j++) {
                        y3 = y1 + j*delta_y;
                        for (k = 0; k < numnNz; k++) {
                                z3 = z1 + k*delta_z;
                                fprintf(fp1, "%.6f %.6f %.6f %.4f %.4f %.4f\n", x3, y3, z3, vp1, vs1, rho1);
                        }
                }
        }
        fclose(fp1);

        return 0;
}


