#include<math.h>
#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include "SEM.h"

void Read_location1(double *Sx,double *Sz,char *source)
{
	int ff1;
	char file[200];
	double ftmp1,ftmp2;
	FILE *fp;

	file[0]='\0';
	strcat(file,"../Input/");
	strcat(file,source);
	
	if((fp=fopen(file,"r"))==NULL)
	{
		fprintf(stdout,"Cannot open the file Location\n");
		fflush(stdout);
		exit(0);
	}
	ff1=fscanf(fp,"%lf%lf",&ftmp1,&ftmp2);
	*Sx=ftmp1;
	*Sz=ftmp2;
	
	fclose(fp);
}

void Read_location2(long Nr,double **Rloc,char *source)
{
    FILE *fp = fopen(source, "r");
    if (!fp) { perror(source); exit(EXIT_FAILURE); }
    for (long i = 0; i < Nr; i++) {
        if (fscanf(fp, "%lf %lf", &Rloc[i][0], &Rloc[i][1]) != 2 ||
            !isfinite(Rloc[i][0]) || !isfinite(Rloc[i][1])) {
            fprintf(stderr, "%s: invalid x z data at row %ld\n", source, i+1);
            exit(EXIT_FAILURE);
        }
    }
    fclose(fp);
}

void Read_tensor(double **Tensor, const char *moment)
{
    char line[512];
    FILE *fp = fopen(moment, "r");
    if (!fp) { perror(moment); exit(EXIT_FAILURE); }
    if (!fgets(line, sizeof line, fp) || !fgets(line, sizeof line, fp) ||
        fscanf(fp, "%lf %lf %lf %lf", &Tensor[0][0], &Tensor[0][1], &Tensor[1][0], &Tensor[1][1]) != 4 ||
        !isfinite(Tensor[0][0]) || !isfinite(Tensor[0][1]) || !isfinite(Tensor[1][0]) || !isfinite(Tensor[1][1])) {
        fprintf(stderr, "%s: expected 2 header lines and a finite 2x2 tensor\n", moment);
        exit(EXIT_FAILURE);
    }
    fclose(fp);
}
