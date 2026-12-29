#include <stdio.h>


int main (void)
{
        int i, j, numNs, numNr;
        double x1, x2, y1, y2, arTime;
        FILE *fp1;


        arTime = 40.0;

        numNr = 20;
        numNs = 20;


        fp1 = fopen("arrival_p.txt", "w");
        for (i = 1; i <= numNs; i++) {
                for (j = 1; j <= numNr; j++) {
                        // printf("%d %4d %8.2f\n", i, j, arTime);
                        fprintf(fp1, "%d %4d %8.2f\n", i, j, arTime);

                }
        }
        fclose(fp1);

        return 0;
}


