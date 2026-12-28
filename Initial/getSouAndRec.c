#include <stdio.h>


int main (void)
{
        int i, j, numNs, numNr;
        double xx, x1, x2, yy, y1, y2, ds, dr, depNs, depNr, arTime;
        FILE *fp1, *fp2;

        numNs = 20;  numNr = 20;

        x1 = 0.0;    x2 = 200000.0;
        y1 = 0.0;    y2 = 100000.0;
        
        ds = (x2 - x1)/(numNs + 1.0);
        dr = (x2 - x1)/(numNr + 1.0);
        
        depNs = 30000.0;
        depNr = 0.0;
		
	
        fp1 = fopen("Source.txt", "w");
        fp2 = fopen("Receiver.txt", "w");
        
        
        for (i = 1; i <= numNs; i++) {
				xx = ds*i + x1;
				yy = depNs;
				
				fprintf(fp1, "%.4f %15.4f\n", xx, yy);
        }
        for (i = 1; i <= numNr; i++) {
				xx = dr*i + x1;
				yy = depNr;
				
				fprintf(fp2, "%.4f %15.4f\n", xx, yy);
        }
        
        
        fclose(fp1);
        fclose(fp2);
        return 0;
}


