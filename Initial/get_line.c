#include <stdio.h>


int main (void)
{
        int i, j, numNs, numNr;
        double x1, x2, y1, y2, z1, z2, arTime;
        FILE *fp1;


        x1 = 50000.0;   x2 = 50000.0;
        y1 = 0.0;       y2 = 100000.0;
        z1 = 0.0;       z2 = 0.0;
        numNr = 9;
        numNs = 9;


        fp1 = fopen("line.txt", "w");
        for (i = 1; i <= numNs; i++) {
                for (j = 1; j <= numNr; j++) {
                        fprintf(fp1, "%d %d %.8e %.8e %.8e %.8e %.8e %.8e\n", i, j, x1, y1, z1, x2, y2, z2);
                }
        }
        fclose(fp1);

        return 0;
}
