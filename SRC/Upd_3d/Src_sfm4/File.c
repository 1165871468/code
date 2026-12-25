#include<stdlib.h>
#include<stdio.h>
#include<math.h>
#include "SEM.h"

double interpolate(int n, double x, double y, double *arrfx, double *arrfz, double **arrfy)
{
    int i, j;
    double shapx, shapz, result;
    result = 0.0;

    for (i = 0; i < n; i++)
    {
        for (j = 0; j < n; j++)
        {
            shapx = lagrange_value(n, i, x, arrfx);
            shapz = lagrange_value(n, j, y, arrfz);

            result += shapx * shapz * arrfy[i][j];
        }
    }

    return result;
}

double lagrange_value(int n, int i, double x, double *data_x)
{
    int j;
    double term;

    term = 1.0;

    for (j = 0; j < n; j++)
    {
        if (i != j)
        {
            term *= (x - data_x[j]) / (data_x[i] - data_x[j]);
        }
    }

    return term;
}
////////////////////////////////////////define lamda, mu and rho/////////////////////
//////////////////////////////////////////////////////////////////////////////////////

void Getvel(short num, long elem, long **Elem_array, double **node_array,
            float *rho, float *lamda, float *mu, const MediumModel *model)
{
    const int corner[4] = {0, num*(num-1), num*num-1, num-1};
    for (long i = 0; i < elem; i++) {
        double x = 0., z = 0.;
        for (int j = 0; j < 4; j++) {
            long k = Elem_array[i][corner[j]]-1;
            x += node_array[k][0];
            z += node_array[k][1];
        }
        Material v = sample_medium(model, x/4., z/4.);
        rho[i] = v.rho;
        mu[i] = v.vs*v.vs*rho[i];
        lamda[i] = v.vp*v.vp*rho[i]-2.0*mu[i];
    }
}

void Getvel_fdm(int N, int M, float **lamda_haf, float **mu_haf, float **rho_haf,
                float **lamda_int, float **mu_int, float **rho_int,
                double **FDM_array_x, double **FDM_array_z, double Dx, double Dz,
                const MediumModel *model)
{
    int i, j, i1, j1, id1, id2;
    float p3, u3, lam3, **lamda, **mu, **rho;

	lamda = Arrayfloat2(2*N, 2*M);
	mu = Arrayfloat2(2*N, 2*M);
	rho = Arrayfloat2(2*N, 2*M);

	for (i = 0; i < 2*N; i++) {
		for (j = 0; j < 2*M; j++) {
			Material v = sample_medium(model, FDM_array_x[i/2][j/2]+(i%2)*Dx/2,
                                       FDM_array_z[i/2][j/2]+(j%2)*Dz/2);
            const float vp3 = v.vp, vs3 = v.vs;
            p3 = v.rho;
			u3 = p3*vs3*vs3;
			lam3 = p3*vp3*vp3 - 2.0*u3;

			rho[i][j] = p3;
			mu[i][j] = u3;
			lamda[i][j] = lam3;

			if (i % 2 == 0 && j % 2 == 0) {
				rho_int[i/2][j/2] = rho[i][j];
				mu_int[i/2][j/2] = mu[i][j];
				lamda_int[i/2][j/2] = lamda[i][j];
			}
		}
	}

	for (i = 0; i < 2*N; i++) {
		for (j = 0; j < 2*M; j++) {
		//////////// int nodes ////////////
			p3 = 0.0; u3 = 0.0; lam3 = 0.0;

			if ( (i == 0)  || (i == 2*N - 1) || (j == 0) || (j == 2*M - 1) ) {
				rho_haf[i][j] = rho[i][j];
				mu_haf[i][j] = mu[i][j];
				lamda_haf[i][j] = lamda[i][j];

				continue;
			}

			for (i1 = -1; i1 <= 1; i1++) {
				for (j1 = -1; j1 <= 1; j1++) {
					id1 = i + i1;
					id2 = j + j1;

					p3 += rho[id1][id2];
					u3 += 1.0 / (mu[id1][id2]);
					lam3 += 1.0 / (lamda[id1][id2]);
				}
			}

			rho_haf[i][j] = p3 / 9.0;
			mu_haf[i][j] = 9.0 / u3;
			lamda_haf[i][j] = 9.0 / lam3;	
		}
	}

	Freefloat2(2*N, lamda);
	Freefloat2(2*N, mu);
	Freefloat2(2*N, rho);
}

void Getvel_fdm2(int N, int M, float **lamda_haf, float **mu_haf, float **rho_haf, float **lamda_int, float **mu_int, float **rho_int, 
	double **FDM_array_x, double **FDM_array_z)
{
	int i, j, i1, j1, id1, id2, flgi1, num_layer, count1;
	char flnm1[100];
	float xx1, xx2, xx3, zz1, zz2, zz3, fk, dx, dz, ff1, ff2, hh, h1, h2;
	float vp1, vp2, vp3, vs1, vs2, vs3, p1, p2, p3, u1, u2, u3, lam1, lam2, lam3, coef1, coef2, coef3, rr1, rr2;
	float a[3], b[3], **lamda, **mu, **rho;
	double **vel_m;
	FILE *fp;

	// sprintf(flnm1, "../Input/vel_model3.txt");

	// fp = fopen(flnm1, "w");

	sprintf(flnm1, "../Input/vel_model2.txt");

	dx = FDM_array_x[1][0] - FDM_array_x[0][0];
	dz = FDM_array_z[0][1] - FDM_array_z[0][0];

	lamda = Arrayfloat2(2*N, 2*M);
	mu = Arrayfloat2(2*N, 2*M);
	rho = Arrayfloat2(2*N, 2*M);

	count1 = count_file(flnm1);
	vel_m = Arraydouble2(count1, 4);
	rdfile(flnm1, count1, 4, vel_m);

	num_layer = 5;

	for (i = 0; i < 2*N; i++)
	{
		for (j = 0; j < 2*M; j++)
		{
		//////////// int nodes ////////////
			i1 = ceil(i / 2.0 + 0.1) - 1;
			j1 = ceil(j / 2.0 + 0.1) - 1;

			if (i % 2 == 0)
			{
				xx1 = FDM_array_x[i1][j1];
			}
			else
			{
				xx1 = FDM_array_x[i1][j1] + dx / 2.0;
			}

			if (j % 2 == 0)
			{
				zz1 = FDM_array_z[i1][j1];
			}
			else
			{
				zz1 = FDM_array_z[i1][j1] + dz / 2.0;
			}

			rr1 = 30000;
			flgi1 = 0;

			for (i1 = 0; i1 < count1; i1++)
			{
				xx2 = vel_m[i1][0];

				rr2 = sqrt((xx1 - xx2)*(xx1 - xx2));

				if (rr2 < rr1)
				{
					rr1 = rr2;

					xx3 = xx2;

					flgi1 = 1;

					id1 = i1;
				}
			}

			if (flgi1 == 0)
			{
				printf("error! the rr should be larger! -- Getvel_fdm2 \n"), exit(1);
			}

			flgi1 = 0;

			for (i1 = id1; i1 < id1 + num_layer - 1; i1++)
			{
				zz2 = vel_m[i1][1];
				zz3 = vel_m[i1+1][1];

				if (zz1 < vel_m[id1][1])
				{
					vp3 = vel_m[id1][2];
					vs3 = vel_m[id1][3];
					p3 = 2600.0;
					flgi1 = 1;
					break;
				}
				else if (zz1 >= vel_m[id1+num_layer-1][1])
				{
					vp3 = vel_m[id1+num_layer-1][2];
					vs3 = vel_m[id1+num_layer-1][3];
					p3 = 2600.0;
					flgi1 = 1;
					break;
				}
				else if (zz1 >= zz2 && zz1 < zz3)
				{
					vp3 = vel_m[i1][2];
					vs3 = vel_m[i1][3];
					p3 = 2600.0;
					flgi1 = 1;
					break;
				}
			}

			if (flgi1 == 0)
			{
				printf("error! cannot find node! -- Getvel_fdm2 \n"), exit(1);
			}

			// fprintf(fp, "%.1f%10.1f%10.1f%10.1f\n", xx1, zz1, vp3, vs3), fflush(fp);

			// vp3 = 5800.0;
			// vs3 = 3262.0;
			// p3 = 2600.0;

			u3 = p3*vs3*vs3;
			lam3 = p3*vp3*vp3 - 2.0*u3;

			rho[i][j] = p3;
			mu[i][j] = u3;
			lamda[i][j] = lam3;

			if (i % 2 == 0 && j % 2 == 0)
			{
				rho_int[i/2][j/2] = rho[i][j];
				mu_int[i/2][j/2] = mu[i][j];
				lamda_int[i/2][j/2] = lamda[i][j];
			}
		}
	}

	for (i = 0; i < 2*N; i++)
	{
		for (j = 0; j < 2*M; j++)
		{
		//////////// int nodes ////////////

			p3 = 0.0; u3 = 0.0; lam3 = 0.0;

			if ( (i == 0)  || (i == 2*N - 1) || (j == 0) || (j == 2*M - 1) )
			{
				rho_haf[i][j] = rho[i][j];
				mu_haf[i][j] = mu[i][j];
				lamda_haf[i][j] = lamda[i][j];

				continue;
			}

			for (i1 = -1; i1 <= 1; i1++)
			{
				for (j1 = -1; j1 <= 1; j1++)
				{
					id1 = i + i1;
					id2 = j + j1;

					p3 += rho[id1][id2];
					u3 += 1.0 / (mu[id1][id2]);
					lam3 += 1.0 / (lamda[id1][id2]);
				}
			}

			rho_haf[i][j] = p3 / 9.0;
			mu_haf[i][j] = 9.0 / u3;
			lamda_haf[i][j] = 9.0 / lam3;
		}
	}



	Freefloat2(2*N, lamda);
	Freefloat2(2*N, mu);
	Freefloat2(2*N, rho);
	Freedouble2(count1, vel_m);

	// fclose(fp);
	// printf("ccc\n"), sleep(1000);
}


////////////////////////////////////////////fdm define lamda, mu and rho////////////////////////////////////////////////
void getvel(int L, int Nx, int Nz, float **lamda, float **mu, float **rho, double **FDM_array_x, double **FDM_array_z)
{
	int i, j, index1, index2, startx, endx, startz, endz;

	double Vp, Vs, P, xx, yy, xi, xj, x1, x2, y1, y2, fk, FF1;

	startx = L;  endx = L + Nx;
	startz = 0;  endz = Nz;


	for (i = 0; i <= Nx + 2 * L; i++)
	{
		for (j = 0; j <= Nz + L; j++)
		{
			xi = i;        xj = j;
			x1 = 0.0;      x2 = 2000.0;
			y1 = 1200.0;   y2 = 1500.0;

			xx = FDM_array_x[i][j];
			yy = FDM_array_z[i][j];

			fk = (y2 - y1) / (x2 - x1);
//			fk = 0.0;      y1 = 1200.0; 

			FF1 = fk *(xx - x1) + y1;

			if (yy <= FF1)
			{
				Vp = 3000.0;
				Vs = 2000.0;
				P = 2000.0;
			}
			else
			{
				Vp = 4000.0;
				Vs = 2500.0;
				P = 2500.0;
			}

			Vp = 5000.0;
			Vs = 2800.0;
			P = 2600.0;

			rho[i][j] = P;

			mu[i][j] = rho[i][j] * Vs * Vs;

			lamda[i][j] = rho[i][j] * Vp * Vp - 2.0 * mu[i][j];
		}
	}
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void Change_vel_sem(short num, long elem, long **Elem_array, float *rho, float *lamda,float *mu, double **node_array)
{
	int i, j, k, i1, i2, i3, i4, num_dp, count, fs, Cin[4];
	char ch;
	double Vp, Vs, rr, dis, flgfx1, flgfz1, flgfx2, flgfz2, flgfx3, flgfz3, flgfx4, flgfz4, flgf1, flgf2, tmp;
	double xx, zz, dd, vvp, vvs, layer, num_layer[16], **vv;

	FILE *fp;

	fp = fopen("../Input/vel_model.txt", "r");

	if(fp == NULL)
	{
		printf("cannot open this file -- vel_model.txt\n"); exit(1);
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

	vv = Arraydouble2(count, 4);

	for (i = 0; i < count; i++)
	{
		fs = fscanf(fp, "%lf%lf%lf%lf", &xx, &zz, &vvp, &vvs);

		vv[i][0] = xx;  vv[i][1] = zz;
		vv[i][2] = vvp; vv[i][3] = vvs;

		if (i < 16)
		{
			num_layer[i] = zz;
		}
	}
	
	for(i = 0; i < elem; i++)
	{
		Cin[0] = 0;
		Cin[1] = num * (num - 1);
		Cin[2] = num * num - 1;
		Cin[3] = num - 1;

		i1 = Elem_array[i][Cin[0]] - 1, i2 = Elem_array[i][Cin[1]] - 1;
		i3 = Elem_array[i][Cin[2]] - 1, i4 = Elem_array[i][Cin[3]] - 1;

		flgfx1 = node_array[i1][0], flgfz1 = node_array[i1][1];
		flgfx2 = node_array[i2][0], flgfz2 = node_array[i2][1];
		flgfx3 = node_array[i3][0], flgfz3 = node_array[i3][1];
		flgfx4 = node_array[i4][0], flgfz4 = node_array[i4][1];

		flgf1 = (flgfx1 + flgfx2 + flgfx3 + flgfx4) / 4;
		flgf2 = (flgfz1 + flgfz2 + flgfz3 + flgfz4) / 4;

		// tmp = flgf2;

		for (j = 0; j < 15; j++)
		{
			if (flgf2 > num_layer[15])
			{
				flgf2 = num_layer[15];
				break;
			}
			else if(flgf2 < num_layer[0])
			{
				flgf2 = num_layer[0];
				break;
			}
			else if (flgf2 <= num_layer[j + 1] && flgf2 >= num_layer[j])
			{
				flgf2 = num_layer[j];
				break;
			}
		}

		rr = 4000;

		// for (j = 0; j < count; j++)
		// {
		// 	xx = vv[j][0];  zz = vv[j][1];
		// 	vvp = vv[j][2]; vvs =vv[j][3];

		// 	dis = sqrt((xx - flgf1) * (xx - flgf1) + (zz - flgf2) * (zz - flgf2));

		// 	if (dis <= rr)
		// 	{
		// 		Vp = vvp; Vs = vvs;

		// 		rr = dis;
		// 	}
		// }

		Vp = vv[j][2]; Vs = vv[j][3];

		rho[i] = 2600.0;

		mu[i] = Vs * Vs * rho[i];

		lamda[i] = Vp * Vp * rho[i] - 2.0 * mu[i];
	}

	Freedouble2(count, vv);
	fclose(fp);
}

void Change_vel_sem_s1(short num, long elem, long **Elem_array, float *rho, float *lamda,float *mu, double **node_array)
{
	int i, j, k, i1, i2, i3, i4, num_dp, count, fs, Cin[4];
	char ch;
	double Vp, Vs, P, rr, dis, flgfx1, flgfz1, flgfx2, flgfz2, flgfx3, flgfz3, flgfx4, flgfz4, flgf1, flgf2, tmp;
	double xx, yy, dd, vvp, vvs, layer, num_layer[16], **vv;
	double x1, x2, y1, y2, fk, FF1;

	x1 = 0.0;      x2 = 2000.0;
	y1 = 1200.0;   y2 = 1500.0;
	
	for(i = 0; i < elem; i++)
	{
		Cin[0] = 0;
		Cin[1] = num * (num - 1);
		Cin[2] = num * num - 1;
		Cin[3] = num - 1;

		i1 = Elem_array[i][Cin[0]] - 1, i2 = Elem_array[i][Cin[1]] - 1;
		i3 = Elem_array[i][Cin[2]] - 1, i4 = Elem_array[i][Cin[3]] - 1;

		flgfx1 = node_array[i1][0], flgfz1 = node_array[i1][1];
		flgfx2 = node_array[i2][0], flgfz2 = node_array[i2][1];
		flgfx3 = node_array[i3][0], flgfz3 = node_array[i3][1];
		flgfx4 = node_array[i4][0], flgfz4 = node_array[i4][1];

		xx = (flgfx1 + flgfx2 + flgfx3 + flgfx4) / 4.0;
		yy = (flgfz1 + flgfz2 + flgfz3 + flgfz4) / 4.0;

		fk = (y2 - y1) / (x2 - x1);
//		fk = 0.0;

		FF1 = fk*(xx - x1) + y1;
		fk = 0.0;   y1 = 1200.0;

		if (yy <= FF1)
		{
			Vp = 3000.0;
			Vs = 2000.0;
			P = 2000.0;
		}
		else
		{
			Vp = 4000.0;
			Vs = 2500.0;
			P = 2500.0;
		}

		Vp = 5000.0;
		Vs = 2800.0;
		P = 2600.0;

		rho[i] = P;
		mu[i] = Vs * Vs * rho[i];
		lamda[i] = Vp * Vp * rho[i] - 2.0 * mu[i];
	}
}

void Change_vel_fdm(int L, int Nx, int Nz, float **lamda, float **mu, float **rho, double **FDM_array_x, double **FDM_array_z)
{
	int i, j, k, count, fs;

	char ch;

	double Vp, Vs, rr, dis, flgf1, flgf2;

	double xx, zz, dd, vvp, vvs, layer, num_layer[16], **vv;

	FILE *fp;

	fp = fopen("../Input/vel_model.txt", "r");

	if(fp == NULL)
	{
		printf("cannot open this file -- vel_model.txt\n"); exit(1);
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

	vv = Arraydouble2(count, 4);

	for (i = 0; i < count; i++)
	{
		fs = fscanf(fp, "%lf%lf%lf%lf", &xx, &zz, &vvp, &vvs);

		vv[i][0] = xx;  vv[i][1] = zz;
		vv[i][2] = vvp; vv[i][3] = vvs;

		if (i < 16)
		{
			num_layer[i] = zz;
		}
	}

	for (i = 0; i <= Nx + 2 * L; i++)
	{
		for (j = 0; j <= Nz + L; j++)
		{
			flgf1 = FDM_array_x[i][j];
			flgf2 = FDM_array_z[i][j];

			for (k = 0; k < 15; k++)
			{
				if (flgf2 > num_layer[15])
				{
					flgf2 = num_layer[15];
					break;
				}
				else if(flgf2 < num_layer[0])
				{
					flgf2 = num_layer[0];
					break;
				}
				else if (flgf2 <= num_layer[k + 1] && flgf2 >= num_layer[k])
				{
					flgf2 = num_layer[k];
					break;
				}
			}

			rr = 4000;

			// for (k = 0; k < count; k++)
			// {
			// 	xx = vv[k][0];  zz = vv[k][1];
			// 	vvp = vv[k][2]; vvs =vv[k][3];

			// 	dis = sqrt((xx - flgf1) * (xx - flgf1) + (zz - flgf2) * (zz - flgf2));

			// 	if (dis <= rr)
			// 	{
			// 		Vp = vvp; Vs = vvs;

			// 		rr = dis;
			// 	}
			// }

			Vp = vv[k][2]; Vs = vv[k][3];

			rho[i][j] = 2600.0;

			mu[i][j] = rho[i][j] * Vs * Vs;

			lamda[i][j] = rho[i][j] * Vp * Vp - 2.0 * mu[i][j];
		}
	}

	Freedouble2(count, vv);
	fclose(fp);
}

////////////////////////////////differential coefficients/////微分系数///////////






////////////////////////////////////////////////////fdm/////////////////////////////////////////////////////////////////////////////////////////////////

double diff_f(int Nx,int Nz,int order,int Ni,int Nj,int d,int style,double Dx,double Dz,float **V,
			double **coeff1,double **coeff2,float **lamda1,float **mu1,float **rho1)
{
	double diff1_f(int Ni,int Nj,int style,int t1,double Dx,double Dz,float **V,double **coeff1,float **lamda1,float **mu1,float **rho1);
	double diff2_f(int Ni,int Nj,int style,int t2,double Dx,double Dz,float **V,double **coeff2,float **lamda1,float **mu1,float **rho1);
	double t=0.0,tmp1,tmp2;
	int i,t1,t2; 
	
	t1=order;
	t2=order;

	if(t1>Ni)
		t1=Ni;
	else if(t1>Nx-Ni)
		t1=Nx-Ni;
	
	if(t2>Nj)
		t2=Nj;
	else if(t2>Nz-Nj)
		t2=Nz-Nj;

    if(d==1&&style==1)							//垂直对x
		t=diff1_f(Ni,Nj,1,t1,Dx,Dz,V,coeff1,lamda1,mu1,rho1);
	else if(d==1&&style==2)						//垂直对z
		t=diff1_f(Ni,Nj,2,t2,Dx,Dz,V,coeff1,lamda1,mu1,rho1);
	else if(d==2&&style==1)						//水平对xx
		t=diff2_f(Ni,Nj,1,t1,Dx,Dz,V,coeff2,lamda1,mu1,rho1);
	else if(d==2&&style==2)						//水平对zz
		t=diff2_f(Ni,Nj,2,t2,Dx,Dz,V,coeff2,lamda1,mu1,rho1);

	else if(d==0&&style==0)
	{
		for(i=1;i<=t1;i++)
		{
			tmp1=diff1_f(Ni+i,Nj,2,t2,Dx,Dz,V,coeff1,lamda1,mu1,rho1);	//垂直对zx
			tmp2=diff1_f(Ni-i,Nj,2,t2,Dx,Dz,V,coeff1,lamda1,mu1,rho1);
			t+=coeff1[t1-1][i-1]*(tmp1-tmp2)/Dx;
		}
	}
   return t;
}
double diff1_f(int Ni,int Nj,int style,int t1,double Dx,double Dz,float **V,double **coeff1,float **lamda1,float **mu1,float **rho1)
{
	int i;
	double t;
	t=0.0;

	if(style==1)
		for(i=1;i<=t1;i++)
			t+=coeff1[t1-1][i-1]*(V[Ni+i][Nj]-V[Ni-i][Nj])/Dx;

	else if(style==2)
		for(i=1;i<=t1;i++)
			t+=coeff1[t1-1][i-1]*(V[Ni][Nj+i]-V[Ni][Nj-i])/Dz;

	return t;
}


double diff2_f(int Ni,int Nj,int style,int t2,double Dx,double Dz,float **V,double **coeff2,float **lamda1,float **mu1,float **rho1)	
{
	int i;
	double t=0.0;

	if(style==1)
	{
		for(i=1;i<=t2;i++)
			{
			t+=coeff2[t2-1][i-1]*(V[Ni+i][Nj]+V[Ni-i][Nj]-2.0*V[Ni][Nj])/(Dx*Dx);
			}
	}
	else if(style==2)
		for(i=1;i<=t2;i++)
			t+=coeff2[t2-1][i-1]*(V[Ni][Nj+i]+V[Ni][Nj-i]-2.0*V[Ni][Nj])/(Dz*Dz);
	return t;
}

/////////////////////////////////allocate arrays//////////////////////////////
//////////////////////////////////分配数组//////////////////////////////////
double *Arraydouble1(long Nx)
{
	long i;
	double *Array;
	Array=(double *)malloc(Nx*sizeof(double));
	for(i=0;i<Nx;i++)
		Array[i]=0.0;
	return Array;
}

double **Arraydouble2(long Nx,long Nz)
{
	long i,j;
	double **Array;
	Array=(double **)malloc(Nx*sizeof(double *));
	for(i=0;i<Nx;i++)
		*(Array+i)=(double *)malloc(Nz*sizeof(double));
	for(i=0;i<Nx;i++)
		for(j=0;j<Nz;j++)
			Array[i][j]=0.0;
	return Array;
}

double ***Arraydouble3(long N1, long N2, long N3)
{
	long i, j, k;
	double ***Array;

	Array = (double ***)malloc(N1 * sizeof(double **));

	for(i = 0; i < N1; i++)
	{
		Array[i] = (double **)malloc(N2 * sizeof(double *));

		for(j = 0; j < N2; j++)
		{
			Array[i][j] = (double *)malloc(N3 * sizeof(double));			
		}		
	}

	for(i = 0; i < N1; i++)
	{
		for(j = 0; j < N2; j++)
		{
			for(k = 0; k < N3; k++)
			{
				Array[i][j][k] = 0.0;	
			}
		}
	}

	return Array;
}

double ****Arraydouble4(long N1, long N2, long N3, long N4)
{
	long i, j, k, l;
	double ****Array;

	Array = (double ****)malloc(N1 * sizeof(double ***));

	for(i = 0; i < N1; i++)
	{
		Array[i] = (double ***)malloc(N2 * sizeof(double **));

		for(j = 0; j < N2; j++)
		{
			Array[i][j] = (double **)malloc(N3 * sizeof(double *));

			for (k = 0; k < N3; k++)
			{
				Array[i][j][k] = (double *)malloc(N4 * sizeof(double));
			}
		}
	}

	for(i = 0; i < N1; i++)
	{
		for(j = 0; j < N2; j++)
		{
			for(k = 0; k < N3; k++)
			{
				for(l = 0; l < N4; l++)
				{
					Array[i][j][k][l] = 0.0;
				}
			}
		}
	}

	return Array;
}


int Freedouble2(int Nx,double **Array)
{
	int i;

	for(i = 0; i < Nx; i++)
		free(Array[i]);

	free(Array);
	return 0;
}

void Freedouble3(long N1, long N2, double ***Array)
{
	long i, j;

	for(i = 0; i < N1; i++)
	{
		for(j=0;j<N2;j++)
		{
			free(Array[i][j]);
		}
		free(Array[i]);
	}

	free(Array);
}

void Freedouble4(long N1, long N2, long N3, double ****Array)
{
	long i, j, k;

	for(i = 0; i < N1; i++)
	{
		for(j = 0; j < N2; j++)
		{
			for(k = 0; k < N3; k++)
			{
				free(Array[i][j][k]);
			}
			free(Array[i][j]);
		}
		free(Array[i]);
	}

	free(Array);
}

float **Arrayfloat2(long Nx,long Nz)
{
	long i,j;
	float **Array;
	Array=(float **)malloc(Nx*sizeof(float *));
	for(i=0;i<Nx;i++)
		*(Array+i)=(float *)malloc(Nz*sizeof(float));
	for(i=0;i<Nx;i++)
		for(j=0;j<Nz;j++)
			Array[i][j]=0.0;
	return Array;
}

float ****Arrayfloat4(long N1,long N2,long N3,long N4)
{
	long i,j,k,l;
	float ****Array;
	Array=(float ****)malloc(N1*sizeof(float ***));
	for(i=0;i<N1;i++)
	{
		Array[i]=(float ***)malloc(N2*sizeof(float **));
		for(j=0;j<N2;j++)
		{
			Array[i][j]=(float **)malloc(N3*sizeof(float *));
			for(k=0;k<N3;k++)
			{
				Array[i][j][k]=(float *)malloc(N4*sizeof(float));
			}
		}
	}

	for(i = 0; i < N1; i++)
	{
		for(j = 0; j < N2; j++)
		{
			for(k = 0; k < N3; k++)
			{
				for(l = 0; l < N4; l++)
				{
					Array[i][j][k][l] = 0.0;						
				}
			}
		}
	}

	return Array;
}


void Freefloat4(long N1,long N2,long N3,float ****Array)
{
	long i,j,k;
	for(i=0;i<N1;i++)
	{
		for(j=0;j<N2;j++)
		{
			for(k=0;k<N3;k++)
			{
				free(Array[i][j][k]);
			}
			free(Array[i][j]);
		}
		free(Array[i]);
	}
	free(Array);
}

long **Arraylong2(long Nx,long Nz)
{
	long i,j;
	long **Pt;
	Pt=(long **)malloc(Nx*sizeof(long *));
	for(i=0;i<Nx;i++)
		*(Pt+i)=(long *)malloc(Nz*sizeof(long));
	for(i=0;i<Nx;i++)
		for(j=0;j<Nz;j++)
			Pt[i][j]=0;
	return Pt;
}

int **Arrayint2(long Nx,long Nz)
{
	long i,j;
	int **Array;
	Array=(int **)malloc(Nx*sizeof(int *));
	for(i=0;i<Nx;i++)
		*(Array+i)=(int *)malloc(Nz*sizeof(int));
	for(i=0;i<Nx;i++)
		for(j=0;j<Nz;j++)
			Array[i][j]=0;
	return Array;
}



float *Arrayfloat1(long Nx)
{
	long i;
	float *Array;
	Array=(float *)malloc(Nx*sizeof(float));
	for(i=0;i<Nx;i++)
		Array[i]=0.0;
	return Array;
}

long *Arraylong1(long Nx)
{
	long i;
	long *Array;
	Array=(long *)malloc(Nx*sizeof(long));
	for(i=0;i<Nx;i++)
		Array[i]=0;
	return Array;
}

int *Arrayint1(long Nx)
{
	long i;
	int *Array;
	Array=(int *)malloc(Nx*sizeof(int));
	for(i=0;i<Nx;i++)
		Array[i]=0;
	return Array;
}


short *Arrayshort1(long Nx)
{
	long i;
	short *Array;
	Array=(short *)malloc(Nx*sizeof(short));
	for(i=0;i<Nx;i++)
		Array[i]=0;
	return Array;
}

int Freeint2(int Nx, int **Array)
{
	int i;
	for(i=0;i<Nx;i++)
		free(Array[i]);
	free(Array);
	return 0;
}

int Freefloat2(int Nx, float **Array)
{
	int i;
	for(i=0;i<Nx;i++)
		free(Array[i]);
	free(Array);
	return 0;
}

int Freelong2(int Nx,long **Array)
{
	int i;
	for(i=0;i<Nx;i++)
		free(Array[i]);
	free(Array);
	return 0;
}

char *Arraychar1(long Nx)
{
	long i;
	char *Array;

	Array=(char *)malloc(Nx*sizeof(char));
	Array[0]='\0';

	return Array;
}
///////////////////////////GLL weight and GLL position////////////////////////////////////
void Weight(int Nx,double *W)
{
	if(Nx==1)
	{
		W[0]=1.0;
		W[1]=1.0;
	}
	else if(Nx==2)
	{
		W[0]=0.33333333333333;
		W[1]=1.333333333333333;
		W[2]=0.33333333333333;
	}
	else if(Nx==3)
	{
		W[0]=0.16666666666667;
		W[1]=0.83333333333333;
		W[2]=0.83333333333333;
		W[3]=0.16666666666667;
	}
	else if(Nx==4)
	{
		W[0]=0.10000000000000;
		W[1]=0.54444444444444;
		W[2]=0.71111111111112;
		W[3]=0.54444444444444;
		W[4]=0.10000000000000;
	}
	else if(Nx==5)
	{
		W[0]=0.06666666666667;
		W[1]=0.3784749562;
		W[2]=0.5548583766;
		W[3]=0.5548583766;
		W[4]=0.3784749562;
		W[5]=0.06666666666667;
	}
	else if(Nx==6)
	{
		W[0]=0.04761904761905;
		W[1]=0.2768260470;
		W[2]=0.4317453812;
		W[3]=0.4876190476;
		W[4]=0.43174538121;
		W[5]=0.2768260470;
		W[6]=0.04761904761905;
	}
	else if(Nx==7)
	{
		W[0]=0.03571428571429;
		W[1]=0.2107042271;
		W[2]=0.3411226922;
		W[3]=0.4124587946;
		W[4]=0.4124587946;
		W[5]=0.3411226922;
		W[6]=0.2107042271;
		W[7]=0.03571428571429;
	}
	else if(Nx==8)
	{
		W[0]=0.02777777777778;
		W[1]=0.1654953612;
		W[2]=0.2745387130;
		W[3]=0.3464285109;
		W[4]=0.3715192744;
		W[5]=0.3464285109;
		W[6]=0.2745387130;
		W[7]=0.1654953612;
		W[8]=0.02777777777778;
	}
	else if(Nx==9)
	{
		W[0]=0.02222222222222;
		W[1]=0.1333059906;
		W[2]=0.2248893424;
		W[3]=0.2920426833;
		W[4]=0.3275397613;	
		W[5]=0.3275397613;
		W[6]=0.2920426833;
		W[7]=0.2248893424;
		W[8]=0.1333059906;
		W[9]=0.02222222222222;
	}
}
void Position(int Nx,double *P)
{
	if(Nx==1)
	{
		P[0]=-1.0;
		P[1]=1.0;
	}
	else if(Nx==2)
	{
		P[0]=-1.0;
		P[1]=0.0;
		P[2]=1.0;
	}
	else if(Nx==3)
	{
		P[0]=-1.0;
		P[1]=-0.44721359549996;
		P[2]=0.44721359549996;
		P[3]=1.0;
	}
	else if(Nx==4)
	{
		P[0]=-1.0;
		P[1]=-0.65465367070798;
		P[2]=0.0;
		P[3]=0.65465367070798;
		P[4]=1.0;
	}
	else if(Nx==5)
	{
		P[0]=-1.0;
		P[1]=-0.76505532392946;
		P[2]=-0.28523151648065;
		P[3]=0.28523151648065;
		P[4]=0.76505532392946;
		P[5]=1.0;
	}
	else if(Nx==6)
	{
		P[0]=-1.0;
		P[1]=-0.83022389627857;
		P[2]=-0.46884879347071;
		P[3]=0.0;
		P[4]=0.46884879347071;
		P[5]=0.83022389627857;
		P[6]=1.0;
	}
	else if(Nx==7)
	{
		P[0]=-1.0;
		P[1]=-0.8717401487;
		P[2]=-0.5917001814;
		P[3]=-0.2092992172;
		P[4]=0.2092992172;
		P[5]=0.5917001814;
		P[6]=0.8717401487;
		P[7]=1.0;
	}
	else if(Nx==8)
	{
		P[0]=-1.0;
		P[1]=-0.8997579958;
		P[2]=-0.6771862797;
		P[3]=-0.3631174632;
		P[4]=0.0;
		P[5]=0.3631174632;
		P[6]=0.6771862797;
		P[7]=0.8997579958;
		P[8]=1.0;
	}
	else if(Nx==9)
	{
		P[0]=-1.0;
		P[1]=-0.919533908166459;
		P[2]=-0.738773865105505;
		P[3]=-0.477924949810444;
		P[4]=-0.165278957666387;	
		P[5]=0.165278957666387;
		P[6]=0.477924949810444;
		P[7]=0.738773865105505;
		P[8]=0.919533908166459;
		P[9]=1.0;
	}
}
////////////////////////////////////difference of lagrange function////拉格朗日的差分/////////////////
double diff_fun(int Nx,int i1,int i2)
{
	double Val,*V,*P;
	void Val_legendre(int Nx,double *V);
	V=Arraydouble1(Nx+1);
	P=Arraydouble1(Nx+1);
	Val_legendre(Nx,V);
	Position(Nx,P);

	if(i1==0&&i2==0)
		Val=-1.0/4.0*Nx*(Nx+1.0);
	else if(i1==Nx&&i2==Nx)
		Val=1.0/4.0*Nx*(Nx+1.0);
	else if(i1>=1&&i1<=Nx-1&&i1==i2)
		Val=0.0;
	else
		Val=V[i2]/(V[i1]*(P[i2]-P[i1]));

	free(V);
	free(P);
	return Val;
}
/////////////////////////////////////////Value of Legendre/////////////////////////////////////
void Val_legendre(int Nx,double *V)
{
	if(Nx==1)
	{
		V[0]=1.0;
		V[1]=1.0;	
	}
	else if(Nx==2)
	{
		V[0]=1.0;
		V[1]=-0.50;
		V[2]=1.0;
	}
	else if(Nx==3)
	{
		V[0]=-1.000000000;
		V[1]=0.4472135955;
		V[2]=-0.4472135955;
		V[3]=1.000000000;
	}
	else if(Nx==4)
	{
		V[0]=1.000000000;
		V[1]=-0.4285714285;
		V[2]=0.3750000000;
		V[3]=-0.4285714285;
		V[4]=1.000000000;
	}
	else if(Nx==5)
	{
		V[0]=-1.000000000;
		V[1]=0.4196969342;
		V[2]=-0.3466277252;
		V[3]=0.3466277252;
		V[4]=-0.4196969342;
		V[5]=1.0;
	}
	else if(Nx==6)
	{
		V[0]=1.000000000;
		V[1]=-0.4147504607;
		V[2]=0.3321058323;
		V[3]=-0.3125000000;
		V[4]=0.3321058323;
		V[5]=-0.4147504607;
		V[6]=1.0;
	}
	else if(Nx==7)
	{
		V[0]=-1.0;
		V[1]=0.4117033114;
		V[2]=-0.3235680853;
		V[3]=0.2942596406;
		V[4]=-0.2942596406;
		V[5]=0.3235680853;
		V[6]=-0.4117033114;
		V[7]=1.0;
	}
	else if(Nx==8)
	{
		V[0]=1.000000000;
		V[1]=-0.4096904467;
		V[2]=0.3180877564;
		V[3]=-.2831665412;
		V[4]=0.2734375000;
		V[5]=-0.2831665412;
		V[6]=0.3180877564;
		V[7]=-0.4096904467;
		V[8]=1.000000000;
	}
	else if(Nx==9)
	{
		V[0]=-1.0;
		V[1]=0.4082901567;
		V[2]=-0.3143469898;
		V[3]=0.2758484691;
		V[4]=-0.2604724104;
		V[5]=0.2604724104;
		V[6]=-0.2758484691;
		V[7]=0.3143469898;
		V[8]=-0.4082901567;
		V[9]=1.0;
	}

}

/////////////////////// differential coefficients ///////////////////////

void Common_array(short num,double **ND,double **NT)
{
	short i1,i2,NP;
	NP=num-1;
//	printf("NP=%d\n",NP);
	for(i1=0;i1<num;i1++)
		for(i2=0;i2<num;i2++)
		{
			if(i1!=i2)
				ND[i1][i2]=0.0;
			else
				ND[i1][i2]=1.0;
		}

	for(i1=0;i1<num;i1++)
		for(i2=0;i2<num;i2++)
		{
			NT[i1][i2]=diff_fun(NP,i1,i2);
			//printf("%d,%d,%f\n",i1,i2,NT[i1][i2]);
		}
	//	getchar();
}


double Lagrange_val(short num, short ln, double *P, double lx)
{
	short i;
	double tmp1, tmp2;

	tmp1 = 1.0; tmp2 = 1.0;

	for(i = 0; i < num; i++)
	{
		if(i == ln) continue;

		tmp1 *= (P[ln] - P[i]);
		tmp2 *= (lx - P[i]);
	}

	tmp1 = tmp2 / tmp1;

	return tmp1;
}

double Lagrange_val_1(short num,short ln,double *P,double lx)
{
	short i;
	double tmp1,tmp2;

	tmp1=1.0;
	tmp2=1.0;
	for(i=1;i<num;i++)
	{
		if(i==ln)continue;
		tmp1*=(P[ln]-P[i]);
		tmp2*=(lx-P[i]);
	}
	tmp1=tmp2/tmp1;
	return tmp1;
}

double Lagrange_diff(short num,short ln,double *P,double lx)
{
	double tmp,tmp1,tmp2,dx;
	if(fabs(lx+1)<=1.0e-10)
	{
		dx=1.0e-10;
		tmp1=Lagrange_val(num,ln,P,lx);
		tmp2=Lagrange_val(num,ln,P,dx+lx);
		tmp=(tmp2-tmp1)/(dx);
//printf("11 %f,%f,%f\n",lx,tmp1,tmp2);
	}
	else if(fabs(lx-1)<=1.0e-10)
	{
		dx=1.0e-10;
		tmp1=Lagrange_val(num,ln,P,lx-dx);
		tmp2=Lagrange_val(num,ln,P,lx);
		tmp=(tmp2-tmp1)/(dx);
//printf("22 %f,%f,%f\n",lx,tmp1,tmp2);
	}
	else
	{	
		dx=1.0e-10;
		tmp1=Lagrange_val(num,ln,P,-dx+lx);
		tmp2=Lagrange_val(num,ln,P,dx+lx);	
		tmp=(tmp2-tmp1)/(2.0*dx);
//printf("33 %e,%e,%e,%e\n",lx,tmp1,tmp2,tmp);
	}
	return tmp;
}

int count_file(char *FL)
{
	int i, sf, count;

	char ch, FF[100];

	double tmp1, tmp2, tmp3, tmp4, tmp5;

	FILE *fp;

	fp = fopen(FL,"r");

	if(fp == NULL)
	{
		printf("cannot open this file -- %s\n", FL); exit(1);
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

void rdfile(char *FL, int count, int n, double **ary)
{
	int i, sf;

	char ch, FF[100], *ff;

	double tmp1, tmp2, tmp3, tmp4, tmp5;

	FILE *fp;

	fp = fopen(FL,"r");

	if (fp == NULL)
	{
		printf("can't open this file --- %s !\n", FL), exit(1);		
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

