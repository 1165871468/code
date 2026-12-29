#include<stdio.h>
#include<math.h>
#include <unistd.h>
#define pi acos(-1.0)

int Count_file(char *flnm);
double **Arraydouble2(long nx, long ny);
void Freedouble2(long nx, double **Array);
void Get_elem_node(char *flnm1, char *flnm2, int m, int n, double x0, double x1, double y0, double y1);
void Read_file(char *flnm, int count, int n, double **ary);

int main()
{
    int m, n, dpml;
    double x0, x1, y0, y1;
    char flnm1[100], flnm2[100];

    m = 100; n = 40; dpml = 10;
    x0 = 0;  x1 = 100000;
    y0 = 0;  y1 = 40000;

    m = m + 2*dpml;
    n = n + dpml;

    sprintf(flnm1, "topo_resple1.txt");
    sprintf(flnm2, "Mesh_test.txt");

    Get_elem_node(flnm1, flnm2, m, n,x0, x1, y0, y1);

    printf("Yes! \n");

    return 0;
}

void Get_elem_node(char *flnm1, char *flnm2, int m, int n, double x0, double x1, double y0, double y1)
{
    int i, j, id1, id2, id3, id4, id5, count1, count2;
    int num, num_ele, num_node, Col, Row, M, col_m, ln_m;
    double xx, yy, **data, **ele, **node;
    FILE *fp1;
    
    num_ele = n*m;
    m = m + 1;      n = n + 1;
    num_node = n*m;
    ele = Arraydouble2(num_ele+1, 4);
    node = Arraydouble2(num_node+1, 3);

    count1 = Count_file(flnm1);
    data = Arraydouble2(count1, 2);
    Read_file(flnm1, count1, 2, data);

    if (num_node != count1)
    {
        printf("The data is not marching!! \n");  exit(1);
    }

    fp1 = fopen(flnm2, "w");
    if (fp1 == NULL)
    {
        printf("Can not open this file! -- %s \n", flnm2), exit(1);
    }
    
    //////////////////////////// Coordinate /////////////////////////
    fprintf(fp1, "number of elements & nodes & ndime:\n"), fflush(fp1);
    fprintf(fp1, "%d %10d %10d\n", num_ele, num_node, 2), fflush(fp1);
    fprintf(fp1, "coordinates\n"), fflush(fp1);


    for (i = 0; i < num_node; i++)
    {
        id1 = i + 1;
        Col = id1 % m;

        if (Col == 0)
        {
            Col = m;
            Row = floor(id1 / m) - 1;
        }
        else
        {
            Row = floor(id1 / m);
        }

        num = Row + (Col - 1)*n;
        node[i][0] = i + 1;
        node[i][1] = data[num][0];
        node[i][2] = data[num][1];

        fprintf(fp1, "%.0f %10.1f %10.1f\n", node[i][0], node[i][1], node[i][2]), fflush(fp1);
    }

    fprintf(fp1, "End coordinates\n"), fflush(fp1);
    fprintf(fp1, "elements\n"), fflush(fp1);

    M = m;
    m = m - 1;

    for (i = 0; i < num_ele; i++)
    {
        id1 = i + 1;

        col_m = id1 % m;

        if (col_m == 0)
        {
            ln_m = floor(id1 / m) - 1;
            col_m = m;
        }
        else
        {
            ln_m = floor(id1 / m);
        }

        id2 = ln_m*M + col_m;
        id3 = id2 + 1;
        id4 = id3 + M;
        id5 = id2 + M;

        ele[i][0] = id4;
        ele[i][1] = id5;
        ele[i][2] = id2;
        ele[i][3] = id3;

        xx = (node[id2-1][1] + node[id3-1][1] + node[id4-1][1] + node[id5-1][1]) / 4.0;
        yy = (node[id2-1][2] + node[id3-1][2] + node[id4-1][2] + node[id5-1][2]) / 4.0;

        if (xx > x0 && xx < x1 && yy < y1)
        {
            fprintf(fp1, "%d %.0f %.0f %.0f %.0f %.0f\n", id1, ele[i][0], ele[i][1], ele[i][2], ele[i][3], 1.0), fflush(fp1);
        }
    }

    // printf("111\n"), sleep(1000);

    for (i = 0; i < num_ele; i++)
    {
        id1 = i + 1;

        col_m = id1 % m;

        if (col_m == 0)
        {
            ln_m = floor(id1 / m) - 1;
            col_m = m;
        }
        else
        {
            ln_m = floor(id1 / m);
        }

        id2 = ln_m*M + col_m;
        id3 = id2 + 1;
        id4 = id3 + M;
        id5 = id2 + M;

        ele[i][0] = id4;
        ele[i][1] = id5;
        ele[i][2] = id2;
        ele[i][3] = id3;

        xx = (node[id2-1][1] + node[id3-1][1] + node[id4-1][1] + node[id5-1][1]) / 4.0;
        yy = (node[id2-1][2] + node[id3-1][2] + node[id4-1][2] + node[id5-1][2]) / 4.0;

        if (xx < x0 || xx > x1 || yy > y1)
        {
            fprintf(fp1, "%d %.0f %.0f %.0f %.0f %d\n", id1, ele[i][0], ele[i][1], ele[i][2], ele[i][3], 2), fflush(fp1);
        }
    }

    fprintf(fp1, "End elements\n"), fflush(fp1);
    Freedouble2( num_ele+1, ele);
    Freedouble2(num_node+1, node);
    Freedouble2( count1, data);
    printf("%s  %s\n", flnm1, flnm2);
}



int Count_file(char *flnm)
{
	int i, sf, count;
	char ch, FF[100];
	double tmp1, tmp2, tmp3, tmp4, tmp5;
	FILE *fp;

	fp = fopen(flnm,"r");

	if(fp == NULL)
	{
		printf("cannot open this file -- %s\n", flnm); exit(1);
	}



	count = 0;
	while ((ch = fgetc(fp)) != EOF)
	{
		if(ch == '\n')
		{
			count++;
		}
	}

	rewind(fp);
	fclose(fp);

	return count;
}

void Read_file(char *flnm, int count, int n, double **ary)
{
	int i, sf;

	char ch, FF[100], *ff;

	double tmp1, tmp2, tmp3, tmp4, tmp5;

	FILE *fp;

	fp = fopen(flnm,"r");

	if (fp == NULL)
	{
		printf("can't open this file --- %s !\n", flnm), exit(1);		
	}

	count = 0;
	while ((ch = fgetc(fp)) != EOF)
	{
		if(ch == '\n')
		{
			count++;
		}
	}

	rewind(fp);
	
	if (n == 1)
	{
		for ( i = 0; i < count; i++)
		{
			sf = fscanf(fp, "%lf", &tmp1);

			ary[i][0] = tmp1;
		}
	}

	if (n == 2)
	{
		for ( i = 0; i < count; i++)
		{
			sf = fscanf(fp, "%lf%lf", &tmp1, &tmp2);

			ary[i][0] = tmp1;
			ary[i][1] = tmp2;
		}
	}

	if (n == 3)
	{
		for ( i = 0; i < count; i++)
		{
			sf = fscanf(fp, "%lf%lf%lf", &tmp1, &tmp2, &tmp3);
			ary[i][0] = tmp1;
			ary[i][1] = tmp2;
			ary[i][2] = tmp3;
		}
	}

	if (n == 4)
	{
		for ( i = 0; i < count; i++)
		{
			sf = fscanf(fp, "%lf%lf%lf%lf", &tmp1, &tmp2, &tmp3, &tmp4);
			ary[i][0]=tmp1;
			ary[i][1]=tmp2;
			ary[i][2]=tmp3;
			ary[i][3]=tmp4;
		}
	}

	if (n == 5)
	{
		for ( i = 0; i < count; i++)
		{
			sf = fscanf(fp, "%lf%lf%lf%lf%lf", &tmp1, &tmp2, &tmp3, &tmp4, &tmp5);
			ary[i][0]=tmp1;
			ary[i][1]=tmp2;
			ary[i][2]=tmp3;
			ary[i][3]=tmp4;
			ary[i][4]=tmp5;
		}
	}

	rewind(fp);
	fclose(fp);
}

double **Arraydouble2(long nx, long ny)
{
    long i,j;
    double **array;

    array = (double **)malloc(nx * sizeof(double *));

    for ( i = 0; i < nx; i++)
    {
        *(array + i) = (double *)malloc(ny * sizeof(double));
    }

    for ( i = 0; i < nx; i++)
    {
        for ( j = 0; j < ny; j++)
        {
            array[i][j] = 0.0;
        }
        
    }

    return array;
}

void Freedouble2(long nx, double **Array)
{
	long i;

	for(i = 0; i < nx; i++)
	{
		free(Array[i]);
	}

	free(Array);
}