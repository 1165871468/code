#include <assert.h>
#include <math.h>
#include "Fdm.h"

static void Coeff_array(int dir,int N1,double *Coeff)
{
	if(dir==1)
	{
		if(N1==1)
			Coeff[0]=0.5;
		else if(N1==2)
		{
			Coeff[0]=6.666666666666666300e-001;
			Coeff[1]=-8.333333333333332900e-002;
		}
		else if(N1==3)
		{
			Coeff[0]=7.500000000000000000e-001;
			Coeff[1]=-1.499999999999999900e-001;
			Coeff[2]=1.666666666666666600e-002;	
		}
		else if(N1==4)
		{
			Coeff[0]=7.999999999999998200e-001;
			Coeff[1]=-1.999999999999999800e-001;
			Coeff[2]=3.809523809523809900e-002;
			Coeff[3]=-3.571428571428571800e-003;
		}
		else if(N1==5)
		{
			Coeff[0]=8.789874e-001;
			Coeff[1]=-2.951612e-001;
			Coeff[2]=9.706293e-002;
			Coeff[3]=-2.398844e-002;
			Coeff[4]=3.259713e-003;	
		}
		else if(N1==6)
		{
			Coeff[0]=8.571428571428574300e-001;
			Coeff[1]=-2.678571428571429600e-001;
			Coeff[2]=7.936507936507945800e-002;
			Coeff[3]=-1.785714285714290100e-002;
			Coeff[4]=2.597402597402607400e-003;
			Coeff[5]=-1.803751803751813000e-004;
		}
		else if(N1==7)
		{
			Coeff[0]=8.750000000000007800e-001;
			Coeff[1]=-2.916666666666679100e-001;
			Coeff[2]=9.722222222222309800e-002;
			Coeff[3]=-2.651515151515190800e-002;
			Coeff[4]=5.303030303030411800e-003;
			Coeff[5]=-6.798756798756967900e-004;
			Coeff[6]=4.162504162504277000e-005;
		}
		else if(N1==8)
		{
			Coeff[0]=8.888888888888929500e-001;
			Coeff[1]=-3.111111111111163300e-001;
			Coeff[2]=1.131313131313170000e-001;
			Coeff[3]=-3.535353535353724000e-002;
			Coeff[4]=8.702408702409316500e-003;
			Coeff[5]=-1.554001554001683900e-003;
			Coeff[6]=1.776001776001941300e-004;
			Coeff[7]=-9.712509712510691700e-006;
		}
	}
	else if(dir==2)
	{
		if(N1==1)
			Coeff[0]=1.0;
		else if(N1==2)
		{
			Coeff[0]=1.333333333333333300e+000;
			Coeff[1]=-8.333333333333332900e-002;
		}
		else if(N1==3)
		{
			Coeff[0]=1.500000000000000000e+000;
			Coeff[1]=-1.499999999999999900e-001;
			Coeff[2]=1.111111111111111200e-002;
		}
		else if(N1==4)
		{
			Coeff[0]=1.599999999999999600e+000;
			Coeff[1]=-1.999999999999999800e-001;
			Coeff[2]=2.539682539682539700e-002;
			Coeff[3]=-1.785714285714285900e-003;
		}
		else if(N1==5)
		{
			Coeff[0]=1.666666666666666500e+000;
			Coeff[1]=-2.380952380952380500e-001;
			Coeff[2]=3.968253968253967300e-002;
			Coeff[3]=-4.960317460317458300e-003;
			Coeff[4]=3.174603174603173000e-004;
		}
		else if(N1==6)
		{
			Coeff[0]=1.714285714285714000e+000;
			Coeff[1]=-2.678571428571426800e-001;
			Coeff[2]=5.291005291005284500e-002;
			Coeff[3]=-8.928571428571409000e-003;
			Coeff[4]=1.038961038961035500e-003;
			Coeff[5]=-6.012506012505984900e-005;
		}
		else if(N1==7)
		{
			Coeff[0]=1.749999999999998400e+000;
			Coeff[1]=-2.916666666666656300e-001;
			Coeff[2]=6.481481481481432500e-002;
			Coeff[3]=-1.325757575757559300e-002;
			Coeff[4]=2.121212121212084600e-003;
			Coeff[5]=-2.266252266252217300e-004;
			Coeff[6]=1.189286903572587900e-005;
		}
		else if(N1==8)
		{
			Coeff[0]=1.777777777777772400e+000;
			Coeff[1]=-3.111111111111075100e-001;
			Coeff[2]=7.542087542087357000e-002;
			Coeff[3]=-1.767676767676699300e-002;
			Coeff[4]=3.480963480963301000e-003;
			Coeff[5]=-5.180005180004861600e-004;
			Coeff[6]=5.074290788576158800e-005;
			Coeff[7]=-2.428127428127255300e-006;
		}
	}
	
}

static void coeffs_half(int ord, double **coeff_half)
{
	int i, j, N1;

	for (i = 0; i < ord; i++)
	{
		N1 = i + 1;

		if(N1 == 1)
		{
			coeff_half[0][0] = 1.00000000e0;
		}
		else if(N1 == 2)
		{
			coeff_half[1][0] = 1.1250000000000000e+00;
			coeff_half[1][1] = -4.1666666666666664e-02;
		}
		else if(N1 == 3)
		{
			coeff_half[2][0] = 1.1718750000000000e+00;
			coeff_half[2][1] = -6.5104166666666671e-02;
			coeff_half[2][2] = 4.6874999999999998e-03;	
		}
		else if(N1 == 4)
		{
			coeff_half[3][0] = 1.1962890625000002e+00;
			coeff_half[3][1] = -7.9752604166666727e-02;
			coeff_half[3][2] = 9.5703125000000076e-03;
			coeff_half[3][3] = -6.9754464285714341e-04;
		}
		else if(N1 == 5)
		{
			coeff_half[4][0] = 1.2112426757812478e+00;
			coeff_half[4][1] = -8.9721679687499084e-02;
			coeff_half[4][2] = 1.3842773437499907e-02;
			coeff_half[4][3] = -1.7656598772321341e-03;
			coeff_half[4][4] = 1.1867947048611062e-04;
		}
		else if(N1 == 6)
		{
			coeff_half[5][0] = 1.2213363647461390e+00;
			coeff_half[5][1] = -9.6931457519549694e-02;
			coeff_half[5][2] = 1.7447662353518238e-02;
			coeff_half[5][3] = -2.9672895159045254e-03;
			coeff_half[5][4] = 3.5900539822055237e-04;
			coeff_half[5][5] = -2.1847811612220118e-05;
		}
	}
}

static double diff1(int Ni,int Nj,int style,int t1,double Dx,double Dz,float **V,double **coeff1)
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

static double diff2(int Ni,int Nj,int style,int t2,double Dx,double Dz,float **V,double **coeff2)	
{
	int i;
	double t=0.0;

	if(style==1)
	{
		for(i=1;i<=t2;i++)
			{
			//if(((Ni>=0&&Ni<=5)||(Ni>=395&&Ni<=400))&&(Nj==0||Nj==1||Nj==2))
			//printf("V-1=%e,V0=%e,V1%e\n",V[Ni+i][Nj],V[Ni-i][Nj],V[Ni][Nj]);
			t+=coeff2[t2-1][i-1]*(V[Ni+i][Nj]+V[Ni-i][Nj]-2.0*V[Ni][Nj])/(Dx*Dx);
			//if(((Ni>=0&&Ni<=5)||(Ni>=395&&Ni<=400))&&(Nj==0||Nj==1||Nj==2))
			//printf("i=%d,j=%d,t=%e,coeff2=%e\n",Ni,Nj,t,coeff2[t2-1][i-1]);
			}
//		printf("test-diff,Ni=%d,Nj=%d\n",Ni,Nj);
//		getchar();
	}
	else if(style==2)
		for(i=1;i<=t2;i++)
			t+=coeff2[t2-1][i-1]*(V[Ni][Nj+i]+V[Ni][Nj-i]-2.0*V[Ni][Nj])/(Dz*Dz);
	return t;
}

static double diff(int Nx,int Nz,int order,int Ni,int Nj,int d,int style,double Dx,double Dz,float **V,
			double **coeff1,double **coeff2)
{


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
		t=diff1(Ni,Nj,1,t1,Dx,Dz,V,coeff1);
	else if(d==1&&style==2)						//垂直对z
		t=diff1(Ni,Nj,2,t2,Dx,Dz,V,coeff1);
	else if(d==2&&style==1)						//水平对x
		t=diff2(Ni,Nj,1,t1,Dx,Dz,V,coeff2);
	else if(d==2&&style==2)						//水平对z
		t=diff2(Ni,Nj,2,t2,Dx,Dz,V,coeff2);

	else if(d==0&&style==0)
	{
		for(i=1;i<=t1;i++)
		{
			tmp1=diff1(Ni+i,Nj,2,t2,Dx,Dz,V,coeff1);	//垂直对zx
			tmp2=diff1(Ni-i,Nj,2,t2,Dx,Dz,V,coeff1);
			t+=coeff1[t1-1][i-1]*(tmp1-tmp2)/Dx;
		}
	}
   return t;
}

static void absorbingl(int Nx, int Nz, int L, int order, double Dx, double Dz, double Dt, double Vp, double R0, float **Ux2, float **Uz2,
	float **Vx, float **Vz, float **lamda, float **mu, float **rho, double **coeff1, double **coeff2, float **BPxlx,
	float **BPxlz, float **BPzlx, float **BPzlz, float ****Ulx, float ****Ulz)
{
	int i, j, id1, id2, dxx, dzz, Nxw, Nzw, Nxw1, Nzw1, Nzw_L;
	double dix, diz, dix1, diz1, temp, t, Layx, Layz, Lx, Lz;

	Nxw = Nx + 2*L;  Nzw = Nz + L;
	Nxw1 = Nxw + 1;  Nzw1 = Nzw + 1;  Nzw_L = Nzw - L;

	id1 = Nzw1 / 2;

	Layx = L*Dx; Layz = L*Dz;
//	Layx = 4000; Layz = 4000; Vp = 4000;

	for(i = 1; i < L + 1; i++)
	{
		dxx = L - i;

		Lx = dxx*Dx;

		dix = 3.0*Vp*log10(1.0 / R0) / (2.0*Layx)*(Lx / Layx)*(Lx / Layx);
		dix1 = -6.0*Vp*log10(1.0 / R0) / (2.0*Layx)*(Lx / Layx) / Layx;

		for(j = 1; j < Nzw; j++)
		{	
			if(j > Nzw_L)
			{
				dzz = j - Nzw_L;

				diz = 3.0*log10(1.0 / R0)*Vp / (2.0*L*Dz)*(dzz*Dz / (L*Dz))*(dzz*Dz / (L*Dz));
				diz1 = 6.0*log10(1.0 / R0)*Vp / (2.0*L*Dz)*(dzz*Dz / (L*Dz)) / (L*Dz);
			}
			else
			{
				diz = 0.0;
				diz1 = 0.0;
			}

			//======================================================================(1)
			t = diff(Nxw, Nzw, order, i, j, 1, 1, Dx, Dz, Vx, coeff1, coeff2);

			BPxlx[i][j] = (float)(((1.0 - 0.5*Dt*dix)*BPxlx[i][j] - dix1*Dt*t) / (1 + 0.5*Dt*dix));

			temp = Ulx[1][0][i][j];

			t = diff(Nxw, Nzw, order, i, j, 2, 1, Dx, Dz, Vx, coeff1, coeff2);

			Ulx[1][0][i][j] = (float)(((2.0 - Dt*Dt*dix*dix)*Ulx[1][0][i][j] + (Dt*dix - 1.0)*Ulx[0][0][i][j] +
				Dt*Dt*(lamda[i][j] + 2.0*mu[i][j]) / rho[i][j]*(t + BPxlx[i][j])) / (1.0 + Dt*dix));

			Ulx[0][0][i][j] = (float)temp;

			//======================================================================(2)
			t = diff(Nxw, Nzw, order, i, j, 1, 2, Dx, Dz, Vx, coeff1, coeff2);

			BPxlz[i][j] = (float)(((1.0 - 0.5*Dt*diz)*BPxlz[i][j] - diz1*Dt*t) / (1 + 0.5*Dt*diz));

			temp = Ulx[1][1][i][j];

			t = diff(Nxw, Nzw, order, i, j, 2, 2, Dx, Dz, Vx, coeff1, coeff2);

			Ulx[1][1][i][j] = (float)(((2.0 - Dt*Dt*diz*diz)*Ulx[1][1][i][j] + (Dt*diz - 1.0)*Ulx[0][1][i][j] +
				Dt*Dt*mu[i][j]/rho[i][j]*(t + BPxlz[i][j]))/(1.0 + Dt*diz));
			
			Ulx[0][1][i][j] = (float)temp;

			//=======================================================================(3)
			t = diff(Nxw, Nzw, order, i, j, 0, 0, Dx, Dz, Vz, coeff1, coeff2);
			
			temp = Ulx[1][2][i][j];
			
			Ulx[1][2][i][j] = (float)(((2.0 - Dt*Dt*dix*diz)*Ulx[1][2][i][j] + (0.5*Dt*(dix + diz) - 1.0)*Ulx[0][2][i][j] +
				Dt*Dt*(lamda[i][j] + mu[i][j]) / rho[i][j]*t) / (1.0 + 0.5*(dix + diz)*Dt));
			
			Ulx[0][2][i][j] = (float)(temp);

			Ux2[i][j] = Ulx[1][0][i][j] + Ulx[1][1][i][j] + Ulx[1][2][i][j];

			//========================================================================(1)
			t = diff(Nxw, Nzw, order, i, j, 1, 1, Dx, Dz, Vz, coeff1, coeff2);

			BPzlx[i][j] = (float)(((1.0 - 0.5*Dt*dix)*BPzlx[i][j] - dix1*Dt*t) / (1 + 0.5*Dt*dix));

			temp = Ulz[1][0][i][j];
			
			t = diff(Nxw, Nzw, order, i, j, 2, 1, Dx, Dz, Vz, coeff1, coeff2);

			Ulz[1][0][i][j] = (float)(((2.0 - Dt*Dt*dix*dix)*Ulz[1][0][i][j] + (Dt*dix - 1.0)*Ulz[0][0][i][j] +
				Dt*Dt*mu[i][j] / rho[i][j]*(t + BPzlx[i][j])) / (1.0 + Dt*dix));

			Ulz[0][0][i][j] = (float)temp;

			//=========================================================================(2)
			t = diff(Nxw, Nzw, order, i, j, 1, 2, Dx, Dz, Vz, coeff1, coeff2);

			BPzlz[i][j] = (float)(((1.0 - 0.5*Dt*diz)*BPzlz[i][j] - diz1*Dt*t) / (1.0 + 0.5*Dt*diz));

			temp = Ulz[1][1][i][j];

			t = diff(Nxw, Nzw, order, i, j, 2, 2, Dx, Dz, Vz, coeff1, coeff2);

			Ulz[1][1][i][j] = (float)(((2.0 - Dt*Dt*diz*diz)*Ulz[1][1][i][j] + (Dt*diz - 1.0)*Ulz[0][1][i][j] +
				Dt*Dt*(lamda[i][j] + 2.0*mu[i][j]) / rho[i][j]*(t + BPzlz[i][j])) / (1.0 + Dt*diz));
			
			Ulz[0][1][i][j] = (float)temp;

			//=========================================================================(3)
			t = diff(Nxw, Nzw, order, i, j, 0, 0, Dx, Dz, Vx, coeff1, coeff2);

			temp = Ulz[1][2][i][j];

			Ulz[1][2][i][j] = (float)(((2.0 - Dt*Dt*dix*diz)*Ulz[1][2][i][j] + (0.5*Dt*(diz + dix) - 1.0)*Ulz[0][2][i][j] +
				Dt*Dt*(lamda[i][j] + mu[i][j]) / rho[i][j]*t) / (1.0 + 0.5*(dix + diz)*Dt));

			Ulz[0][2][i][j] = (float)temp;

			Uz2[i][j] = Ulz[1][0][i][j] + Ulz[1][1][i][j] + Ulz[1][2][i][j];
		}
	}
}

static void absorbingr(int Nx,int Nz,int L,int order,double Dx,double Dz,double Dt,double Vp,double R0,float **Ux2,float **Uz2,float **Vx,
		float **Vz,float **lamda,float **mu,float **rho,double **coeff1,double **coeff2,float **BPxrx,float **BPxrz,
		float **BPzrx,float **BPzrz,float ****Urx,float ****Urz)
{

	int i, j, id, t1, t2, t3, t4;
	int dxx, dzz, Nxw, Nzw, Nxw1, Nzw1, NxL1, Nzw_L;
	long k, z;
	float tmp1,tmp2, tmp3, tmp4, tmpf1, tmpf2, tmpf3, tmpf4;
	double dix,diz,dix1,diz1,temp,t;
	double Layx, Layz, Lx, Lz;

	Nxw = Nx + 2*L;   Nzw = Nz + L;
	Nxw1 = Nxw + 1;   Nzw1 = Nzw + 1;
	NxL1 = Nx + L;    Nzw_L = Nzw - L;
//	NxL1 = Nx + L + 1; /////////////// xiu
	
	Layx = L*Dx; Layz = L*Dz;
//	Layx = 4000; Layz = 4000; Vp = 4000;

	for(i = NxL1; i < Nxw;i++)
	{
		dxx = i - Nx - L;

		Lx = dxx*Dx;

		dix = 3.0*Vp*log10(1.0 / R0) / (2.0*Layx)*(Lx / Layx)*(Lx / Layx);

		dix1 = 6.0*Vp*log10(1.0 / R0) / (2.0*Layx)*(Lx / Layx) / Layx;

		// id = dxx - 1;
		id = dxx;

		for(j = 1; j < Nzw; j++)
		{
			if(j > Nzw_L)
			{
				dzz = j - Nzw_L;

				diz = 3.0*log10(1.0/R0)*Vp/(2.0*L*Dz)*(dzz*Dz/(L*Dz))*(dzz*Dz/(L*Dz));

				diz1 = 6.0*log10(1.0/R0)*Vp/(2.0*L*Dz)*(dzz*Dz/(L*Dz))/(L*Dz);
			}
			else
			{
				diz = 0.0;
				diz1 = 0.0;
			}

			//======================================================================(0)
			t1 = order;  t2 = order;

			if(t1>i)
			{
				t1 = i;
			}
			else if(t1>Nxw-i)
			{
				t1 = Nxw - i;
			}

	
			if(t2>j)
			{
				t2 = j;
			}
			else if(t2>Nzw-j)
			{
				t2 = Nzw-j;
			}

			tmpf1 = 0.0;  tmpf2 = 0.0;
			tmpf3 = 0.0;  tmpf4 = 0.0;

			//======================================================================(1)
			t = diff(Nxw,Nzw,order,i,j,1,1,Dx,Dz,Vx,coeff1,coeff2);

			BPxrx[id][j] = (float)(((1.0-0.5*Dt*dix)*BPxrx[id][j]-dix1*Dt*t)/(1+0.5*Dt*dix));////P中间变量

			temp = Urx[1][0][id][j];

			t = diff(Nxw,Nzw,order,i,j,2,1,Dx,Dz,Vx,coeff1,coeff2);

			Urx[1][0][id][j] = (float)( ( (2.0 - Dt*Dt*dix*dix)*Urx[1][0][id][j]  +(Dt*dix - 1.0) *Urx[0][0][id][j]
				+ Dt*Dt*(lamda[i][j] + 2.0*mu[i][j]) / rho[i][j]*(t + BPxrx[id][j])) / (1.0 + Dt*dix));

			Urx[0][0][id][j] = (float)temp;

			//======================================================================(2)
			t = diff(Nxw,Nzw,order,i,j,1,2,Dx,Dz,Vx,coeff1,coeff2);
			
			BPxrz[id][j] = (float)(((1.0-0.5*Dt*diz)*BPxrz[id][j]-diz1*Dt*t)/(1+0.5*Dt*diz));

			temp = Urx[1][1][id][j];

			t = diff(Nxw,Nzw,order,i,j,2,2,Dx,Dz,Vx,coeff1,coeff2);

			Urx[1][1][id][j] = (float)(((2.0-Dt*Dt*diz*diz)*Urx[1][1][id][j]+(Dt*diz-1.0)*Urx[0][1][id][j]
				+Dt*Dt*(mu[i][j]/rho[i][j])*(t+BPxrz[id][j]))/(1.0+Dt*diz));

			Urx[0][1][id][j] = (float)temp;

			//=======================================================================(3)
			for(k = 1;k <= t1;k++)
			{
				tmp1 = 0.0;  tmp2 = 0.0;

				for(z = 1;z <= t2; z++)
				{
					tmp1+=coeff1[t2-1][z-1]*(lamda[i+k][j+z]+lamda[i+k][j-z])*(Vz[i+k][j+z]-Vz[i+k][j-z])/Dz;
				}

				for(z=1;z<=t2;z++)
				{
					tmp2+=coeff1[t2-1][z-1]*(lamda[i-k][j+z]+lamda[i-k][j-z])*(Vz[i-k][j+z]-Vz[i-k][j-z])/Dz;
				}

				tmpf3+=coeff1[t1-1][k-1]*(tmp1-tmp2)/(2.0*Dx);
			}

			for(k=1;k<=t2;k++)
			{
				tmp1=0.0;
				tmp2=0.0;

				for(z=1;z<=t1;z++)
				{
					tmp1+=coeff1[t1-1][z-1]*(mu[i+z][j+k]+mu[i-z][j+k])*(Vz[i+z][j+k]-Vz[i-z][j+k])/Dx;
				}

				for(z=1;z<=t1;z++)
				{
					tmp2+=coeff1[t1-1][z-1]*(mu[i+z][j-k]+mu[i-z][j-k])*(Vz[i+z][j-k]-Vz[i-z][j-k])/Dx;				
				}

				tmpf4+=coeff1[t2-1][k-1]*(tmp1-tmp2)/(2.0*Dz);
			}

			temp = Urx[1][2][id][j];

			Urx[1][2][id][j]=(float)(((2.0-Dt*Dt*dix*diz)*Urx[1][2][id][j]+(0.5*Dt*(dix+diz)-1.0)*Urx[0][2][id][j]
				+Dt*Dt*(tmpf3+tmpf4)/rho[i][j])/(1.0+0.5*(dix+diz)*Dt));

			Urx[0][2][id][j] = (float)temp;
			
			Ux2[i][j] = Urx[1][0][id][j] + Urx[1][1][id][j] + Urx[1][2][id][j];

			//========================================================================(0)
			tmpf1 = 0.0;  tmpf2 = 0.0;
			tmpf3 = 0.0;  tmpf4 = 0.0;

			//========================================================================(1)
			t = diff(Nxw,Nzw,order,i,j,1,1,Dx,Dz,Vz,coeff1,coeff2);

			BPzrx[id][j] = (float)(((1.0-0.5*Dt*dix)*BPzrx[id][j]-dix1*Dt*t)/(1+0.5*Dt*dix));

			temp = Urz[1][0][id][j];

			t = diff(Nxw,Nzw,order,i,j,2,1,Dx,Dz,Vz,coeff1,coeff2);

			Urz[1][0][id][j] = (float)(((2.0-Dt*Dt*dix*dix)*Urz[1][0][id][j]+(Dt*dix-1.0)*Urz[0][0][id][j]+
				Dt*Dt*(mu[i][j]/rho[i][j])*(t+BPzrx[id][j]))/(1.0+Dt*dix));

			Urz[0][0][id][j] = (float)temp;

			//=========================================================================(2)
			t = diff(Nxw,Nzw,order,i,j,1,2,Dx,Dz,Vz,coeff1,coeff2);

			BPzrz[id][j] = (float)(((1.0-0.5*Dt*diz)*BPzrz[id][j]-diz1*Dt*t)/(1.0+0.5*Dt*diz));

			temp = Urz[1][1][id][j];

			t = diff(Nxw,Nzw,order,i,j,2,2,Dx,Dz,Vz,coeff1,coeff2);

			Urz[1][1][id][j] = (float)(((2.0-Dt*Dt*diz*diz)*Urz[1][1][id][j]+(Dt*diz-1.0)*Urz[0][1][id][j]+
				Dt*Dt*(lamda[i][j]+2.0*mu[i][j])/rho[i][j]*(t+BPzrz[id][j]))/(1.0+Dt*diz));

			Urz[0][1][id][j] = (float)temp;
			//=========================================================================(3)
			for(k=1;k<=t2;k++)
			{
				tmp1=0.0;
				tmp2=0.0;

				for(z=1;z<=t1;z++)
				{
					tmp1+=coeff1[t1-1][z-1]*(Vx[i+z][j+k]-Vx[i-z][j+k])/Dx;
				}
				for(z=1;z<=t1;z++)
				{
					tmp2+=coeff1[t1-1][z-1]*(Vx[i+z][j-k]-Vx[i-z][j-k])/Dx;
				}

				tmpf3+=coeff1[t2-1][k-1]*((lamda[i][j])*tmp1-(lamda[i][j])*tmp2)/(Dz);
			}

			for(k=1;k<=t1;k++)
			{
				tmp1=0.0; tmp2=0.0;

				for(z=1;z<=t2;z++)
				{
					tmp1+=coeff1[t2-1][z-1]*(mu[i+k][j+z]+mu[i+k][j-z])*(Vx[i+k][j+z]-Vx[i+k][j-z])/Dz;
				}

				for(z = 1; z <= t2; z++)
				{
					tmp2 += coeff1[t2-1][z-1]*(mu[i-k][j+z]+mu[i-k][j-z])*(Vx[i-k][j+z]-Vx[i-k][j-z])/Dz;					
				}

				tmpf4 += coeff1[t1-1][k-1]*(tmp1-tmp2)/(2.0*Dx);
			}

			temp = Urz[1][2][id][j];

			Urz[1][2][id][j]=(float)(((2.0-Dt*Dt*dix*diz)*Urz[1][2][id][j]+(0.5*Dt*(diz+dix)-1.0)*Urz[0][2][id][j]
				+Dt*Dt*(tmpf3+tmpf4)/rho[i][j])/(1.0+0.5*(dix+diz)*Dt));

			Urz[0][2][id][j]=(float)temp;

			Uz2[i][j] = Urz[1][0][id][j] + Urz[1][1][id][j] + Urz[1][2][id][j];
		}
	}   
}

static void absorbingu(int Nx,int Nz,int L,int order,double Dx,double Dz,double Dt,double Vp,double R0,float **Ux2,float **Uz2,float **Vx,
		float **Vz,float **lamda,float **mu,float **rho,double **coeff1,double **coeff2,float **BPxuz,float **BPzuz,
		float ****Uux,float ****Uuz)
{
	double diz,diz1,temp,t;
	int i,j,id1,id2,dzz,Nxw,NxL,NzL1,Nzw;
	
	Nxw=Nx+2*L;
	Nzw=Nz+L;
	NxL=Nx+L;
	NzL1=Nz+1;


	for(i=L;i<=NxL;i++)
	{
		id1=i-L;
		for(j=NzL1;j<Nzw;j++)
		{
			dzz=j-Nz;
			diz=3.0*log10(1.0/R0)*Vp/(2.0*L*Dz)*(dzz*Dz/(L*Dz))*(dzz*Dz/(L*Dz));
			diz1=6.0*log10(1.0/R0)*Vp/(2.0*L*Dz)*(dzz*Dz/(L*Dz))/(L*Dz);
			id2=dzz-1;

			//===========================================================================(1)
			t=diff(Nxw,Nzw,order,i,j,2,1,Dx,Dz,Vx,coeff1,coeff2);
			temp=Uux[1][0][id1][id2];
			Uux[1][0][id1][id2]=(float)(2.0*Uux[1][0][id1][id2]-Uux[0][0][id1][id2]+Dt*Dt*(lamda[i][j]+
				2.0*mu[i][j])/rho[i][j]*t);
			Uux[0][0][id1][id2]=(float)temp;
			//============================================================================(2)
			t=diff(Nxw,Nzw,order,i,j,1,2,Dx,Dz,Vx,coeff1,coeff2);
			BPxuz[id1][id2]=(float)(((1.0-0.5*Dt*diz)*BPxuz[id1][id2]-diz1*Dt*t)/(1.0+0.5*Dt*diz));
			temp=Uux[1][1][id1][id2];
			t=diff(Nxw,Nzw,order,i,j,2,2,Dx,Dz,Vx,coeff1,coeff2);
			Uux[1][1][id1][id2]=(float)(((2.0-Dt*Dt*diz*diz)*Uux[1][1][id1][id2]+
				(Dt*diz-1.0)*Uux[0][1][id1][id2]+Dt*Dt*(mu[i][j]/rho[i][j])*(t+BPxuz[id1][id2]))/(1.0+Dt*diz));
			Uux[0][1][id1][id2]=(float)temp;
			//============================================================================(3)
			t=diff(Nxw,Nzw,order,i,j,0,0,Dx,Dz,Vz,coeff1,coeff2);
			temp=Uux[1][2][id1][id2];
			Uux[1][2][id1][id2]=(float)((2.0*Uux[1][2][id1][id2]+(0.5*Dt*diz-1.0)*Uux[0][2][id1][id2]
				+Dt*Dt*(lamda[i][j]+mu[i][j])/rho[i][j]*t)/(1.0+0.5*diz*Dt));
			Uux[0][2][id1][id2]=(float)temp;

			Ux2[i][j]=Uux[1][0][id1][id2]+Uux[1][1][id1][id2]+Uux[1][2][id1][id2];
			
			//=============================================================================(1)
			t=diff(Nxw,Nzw,order,i,j,2,1,Dx,Dz,Vz,coeff1,coeff2);
			temp=Uuz[1][0][id1][id2];
			Uuz[1][0][id1][id2]=(float)(2.0*Uuz[1][0][id1][id2]-Uuz[0][0][id1][id2]+(mu[i][j]/rho[i][j])*Dt*Dt*t);
			Uuz[0][0][id1][id2]=(float)temp;
			//=============================================================================(2)
			t=diff(Nxw,Nzw,order,i,j,1,2,Dx,Dz,Vz,coeff1,coeff2);
			BPzuz[id1][id2]=(float)(((1.0-0.5*Dt*diz)*BPzuz[id1][id2]-diz1*Dt*t)/(1.0+0.5*Dt*diz));
			temp=Uuz[1][1][id1][id2];
			t=diff(Nxw,Nzw,order,i,j,2,2,Dx,Dz,Vz,coeff1,coeff2);
			Uuz[1][1][id1][id2]=(float)(((2.0-Dt*Dt*diz*diz)*Uuz[1][1][id1][id2]+(Dt*diz-1.0)*
				Uuz[0][1][id1][id2]+Dt*Dt*(lamda[i][j]+2.0*mu[i][j])/rho[i][j]*(t+BPzuz[id1][id2]))/(1.0+Dt*diz));
			Uuz[0][1][id1][id2]=(float)temp;
			//=============================================================================(3)
			t=diff(Nxw,Nzw,order,i,j,0,0,Dx,Dz,Vx,coeff1,coeff2);
			temp=Uuz[1][2][id1][id2];
			Uuz[1][2][id1][id2]=(float)((2.0*Uuz[1][2][id1][id2]+(0.5*Dt*diz-1.0)*Uuz[0][2][id1][id2]
				+Dt*Dt*(lamda[i][j]+mu[i][j])/rho[i][j]*t)/(1.0+0.5*diz*Dt));
			Uuz[0][2][id1][id2]=(float)temp;
			Uz2[i][j]=Uuz[1][0][id1][id2]+Uuz[1][1][id1][id2]+Uuz[1][2][id1][id2];
		}
	}
}

void fdm_init_coefficients(int N1,double **Coeff1,double **Coeff2,double **coeff_half)
{
	double Coeff[8] = {0.0};
	int i,j;

	/* Coeffs_half in the original code provides orders 1 through 6. */
	assert(N1 >= 1 && N1 <= 6);

	for(i=0;i<N1;i++)
	{
		Coeff_array(1,i+1,Coeff);
		for(j=0;j<N1;j++)	
			Coeff1[i][j]=Coeff[j];

		Coeff_array(2,i+1,Coeff);
		for(j=0;j<N1;j++)
			Coeff2[i][j]=Coeff[j];
	}
	coeffs_half(N1, coeff_half);
}

void fdm_advance(const FdmGrid *grid, const FdmFields *fields,
                 const FdmMedium *medium, const FdmPml *pml,
                 double dt, double source_value)
{
    const int Nxw = grid->nxw, Nzw = grid->nzw, order = grid->order;
    const double Dx = grid->dx, Dz = grid->dz, Ri = source_value;
    float **Ufx = fields->Ufx, **Ufz = fields->Ufz;
    float **Vfx = fields->Vfx, **Vfz = fields->Vfz;
    float **tmpx = fields->tmpx, **tmpz = fields->tmpz;
    float **Sx_fdm = fields->Sx_fdm, **Sz_fdm = fields->Sz_fdm;
    float **Ufxtt = fields->Ufxtt, **Ufztt = fields->Ufztt;
    float **lamda_haf = medium->lamda_haf, **mu_haf = medium->mu_haf, **rho_haf = medium->rho_haf;
    double **coeff1 = medium->coeff1, **coeff_half = medium->coeff_half;
    long i, j, k1, k2, id1, id2, id3, id4;
    int t1, t2;
    double tmp1, tmp2, tmp3, tmp4, tmp5, tmp6;
    double u_xx, u_zz, u_xz, u_zx, tmpf11, tmpf12, tmpf21, tmpf22;

	/////////////////////////////////////FDM计算///////////////////////////////////////////
		for(i = 0; i < Nxw; i++)
		{
			for(j = 0; j < Nzw; j++)
			{
				//////// the value in time T ////////////////
				t1 = order, t2 = order;


				if(t1 > i)
				{
					t1 = i;
				}
				else if(t1 > Nxw - i)
				{
					t1 = Nxw - i;
				}

				if(t2 > j)
				{
					t2 = j;
				}
				else if(t2 > Nzw - j)
				{
					t2 = Nzw - j;
				}

				if (i <= 2*order || Nxw - i <= 2*order)
				{
					t1 = t1 / 2;
				}
				if (j <= 2*order || Nzw - j <= 2*order)
				{
					t2 = t2 / 2;
				}

				if (2*t1 + i > Nxw+1 || 2*t2 + i > Nxw+1 || t1 + t2 + i > Nxw+1 || fabs(t1 - t2) - i > 0 || i - 2*t1 < 0 || i - 2*t2 < 0)
				{
					continue;
				}
				if (2*t1 + j > Nzw+1 || 2*t2 + j > Nzw+1 || t1 + t2 + j > Nzw+1 || fabs(t1 - t2) - j > 0 || j - 2*t1 < 0 || j - 2*t2 < 0)
				{
					continue;
				}

				tmpf11 = Ri*Sx_fdm[i][j];
				tmpf12 = Ri*Sz_fdm[i][j];

	/////////////////// X direction ///////////////////
				u_xx = 0.0,  u_xz = 0.0;
				u_zx = 0.0,  u_zz = 0.0;
				///////////////// U,xx /////////////////
				tmp1 = 0.0, tmp2 = 0.0;
				tmp3 = 0.0, tmp4 = 0.0;
				tmp5 = 0.0, tmp6 = 0.0;

				for(k1 = 1; k1 <= t1; k1++)
				{
					id1 = 2*i + k1;
					id2 = 2*i - k1;

					tmp1 = 0.0;
					tmp2 = 0.0;

					if (id1 % 2 == 0)
					{
						for(k2 = 1; k2 <= t1; k2++)
						{
							id3 = id1 / 2 + k2;
							id4 = id1 / 2 - k2;
							tmp1 += coeff1[t1-1][k2-1]*(Vfx[id3][j] - Vfx[id4][j]) / Dx;

							id3 = id2 / 2 + k2;
							id4 = id2 / 2 - k2;
							tmp2 += coeff1[t1-1][k2-1]*(Vfx[id3][j] - Vfx[id4][j]) / Dx;
						}
					}
					else
					{
						for(k2 = 1; k2 <= t1; k2++)
						{
							id3 = (id1 + (2*k2 - 1)) / 2;
							id4 = (id1 - (2*k2 - 1)) / 2;
							tmp6 = coeff_half[t1-1][k2-1];

							tmp1 += tmp6*(Vfx[id3][j] - Vfx[id4][j]) / Dx;

							id3 = (id2 + (2*k2 - 1)) / 2;
							id4 = (id2 - (2*k2 - 1)) / 2;
							tmp2 += tmp6*(Vfx[id3][j] - Vfx[id4][j]) / Dx;
						}
					}

					tmp3 = (lamda_haf[id1][2*j] + 2.0*mu_haf[id1][2*j])*tmp1;
					tmp4 = (lamda_haf[id2][2*j] + 2.0*mu_haf[id2][2*j])*tmp2;

					// u_xx += coeff_half[t1-1][k1-1]*(tmp3 - tmp4) / Dx;
					u_xx += 2.0*coeff1[t1-1][k1-1]*(tmp3 - tmp4) / Dx;
				}
				///////////////// U,zz /////////////////
				tmp1 = 0.0, tmp2 = 0.0;
				tmp3 = 0.0, tmp4 = 0.0;
				tmp5 = 0.0, tmp6 = 0.0;

				for(k1 = 1; k1 <= t2; k1++)
				{
					id1 = 2*j + k1;
					id2 = 2*j - k1;

					tmp1 = 0.0;
					tmp2 = 0.0;

					if (id1 % 2 == 0)
					{
						for(k2 = 1; k2 <= t2; k2++)
						{
							id3 = id1 / 2 + k2;
							id4 = id1 / 2 - k2;
							tmp1 += coeff1[t2-1][k2-1]*(Vfx[i][id3] - Vfx[i][id4]) / Dz;

							id3 = id2 / 2 + k2;
							id4 = id2 / 2 - k2;
							tmp2 += coeff1[t2-1][k2-1]*(Vfx[i][id3] - Vfx[i][id4]) / Dz;
						}
					}
					else
					{
						for(k2 = 1; k2 <= t2; k2++)
						{
							id3 = (id1 + (2*k2 - 1)) / 2;
							id4 = (id1 - (2*k2 - 1)) / 2;
							tmp6 = coeff_half[t2-1][k2-1];

							tmp1 += tmp6*(Vfx[i][id3] - Vfx[i][id4]) / Dz;

							id3 = (id2 + (2*k2 - 1)) / 2;
							id4 = (id2 - (2*k2 - 1)) / 2;
							tmp2 += tmp6*(Vfx[i][id3] - Vfx[i][id4]) / Dz;
						}
					}

					tmp3 = mu_haf[2*i][id1]*tmp1;
					tmp4 = mu_haf[2*i][id2]*tmp2;

					// u_zz += coeff_half[t2-1][k1-1]*(tmp3 - tmp4) / Dz;
					u_zz += 2.0*coeff1[t2-1][k1-1]*(tmp3 - tmp4) / Dz;
				}

				///////////////// U,zx /////////////////
				for(k1 = 1; k1 <= t1; k1++)
				{
					id1 = i + k1;
					id2 = i - k1;
					tmp1 = 0.0;
					tmp2 = 0.0;

					for(k2 = 1; k2 <= t2; k2++)
					{
						id3 = j + k2;
						id4 = j - k2;

						tmp1 += coeff1[t2-1][k2-1]*(Vfz[id1][id3] - Vfz[id1][id4]) / Dz;
						tmp2 += coeff1[t2-1][k2-1]*(Vfz[id2][id3] - Vfz[id2][id4]) / Dz;
					}

					id1 = 2*id1;
					id2 = 2*id2;

					tmp3 = lamda_haf[id1][2*j]*tmp1;
					tmp4 = lamda_haf[id2][2*j]*tmp2;

					u_zx += coeff1[t1-1][k1-1]*(tmp3 - tmp4) / Dx;
				}

				///////////////// U,xz /////////////////
				for(k1 = 1; k1 <= t2; k1++)
				{
					id1 = j + k1;
					id2 = j - k1;
					tmp1 = 0.0;
					tmp2 = 0.0;

					for(k2 = 1; k2 <= t1; k2++)
					{
						id3 = i + k2;
						id4 = i - k2;

						tmp1 += coeff1[t1-1][k2-1]*(Vfz[id3][id1] - Vfz[id4][id1]) / Dx;
						tmp2 += coeff1[t1-1][k2-1]*(Vfz[id3][id2] - Vfz[id4][id2]) / Dx;
					}

					id1 = 2*id1;
					id2 = 2*id2;

					tmp3 = mu_haf[2*i][id1]*tmp1;
					tmp4 = mu_haf[2*i][id2]*tmp2;

					u_zx += coeff1[t2-1][k1-1]*(tmp3 - tmp4) / Dz;
				}

				tmpf21 = u_xx + u_zz + u_zx + u_xz;

				Ufx[i][j] = 2.0*Vfx[i][j] - tmpx[i][j] + dt*dt*(tmpf21 + tmpf11) / rho_haf[2*i][2*j];
	///////////////////////////////////////////////////

	/////////////////// Z direction ///////////////////
				u_xx = 0.0,  u_xz = 0.0;
				u_zx = 0.0,  u_zz = 0.0;
				///////////////// U,xx /////////////////
				tmp1 = 0.0, tmp2 = 0.0;
				tmp3 = 0.0, tmp4 = 0.0;
				tmp5 = 0.0, tmp6 = 0.0;

				for(k1 = 1; k1 <= t1; k1++)
				{
					id1 = 2*i + k1;
					id2 = 2*i - k1;

					tmp1 = 0.0;
					tmp2 = 0.0;

					if (id1 % 2 == 0)
					{
						for(k2 = 1; k2 <= t1; k2++)
						{
							id3 = id1 / 2 + k2;
							id4 = id1 / 2 - k2;
							tmp6 = coeff1[t1-1][k2-1];

							tmp1 += tmp6*(Vfz[id3][j] - Vfz[id4][j]) / Dx;

							id3 = id2 / 2 + k2;
							id4 = id2 / 2 - k2;
							tmp2 += tmp6*(Vfz[id3][j] - Vfz[id4][j]) / Dx;
						}
					}
					else
					{
						for(k2 = 1; k2 <= t1; k2++)
						{
							id3 = (id1 + (2*k2 - 1)) / 2;
							id4 = (id1 - (2*k2 - 1)) / 2;
							tmp6 = coeff_half[t1-1][k2-1];

							tmp1 += tmp6*(Vfz[id3][j] - Vfz[id4][j]) / Dx;

							id3 = (id2 + (2*k2 - 1)) / 2;
							id4 = (id2 - (2*k2 - 1)) / 2;
							tmp2 += tmp6*(Vfz[id3][j] - Vfz[id4][j]) / Dx;
						}
					}

					tmp3 = mu_haf[id1][2*j]*tmp1;
					tmp4 = mu_haf[id2][2*j]*tmp2;

					// u_xx += coeff_half[t1-1][k1-1]*(tmp3 - tmp4) / Dx;
					u_xx += 2.0*coeff1[t1-1][k1-1]*(tmp3 - tmp4) / Dx;
				}

				///////////////// U,zz /////////////////
				tmp1 = 0.0, tmp2 = 0.0;
				tmp3 = 0.0, tmp4 = 0.0;
				tmp5 = 0.0, tmp6 = 0.0;

				for(k1 = 1; k1 <= t2; k1++)
				{
					id1 = 2*j + k1;
					id2 = 2*j - k1;

					tmp1 = 0.0;
					tmp2 = 0.0;

					if (id1 % 2 == 0)
					{
						for(k2 = 1; k2 <= t2; k2++)
						{
							id3 = id1 / 2 + k2;
							id4 = id1 / 2 - k2;
							tmp6 = coeff1[t2-1][k2-1];

							tmp1 += tmp6*(Vfz[i][id3] - Vfz[i][id4]) / Dz;

							id3 = id2 / 2 + k2;
							id4 = id2 / 2 - k2;
							tmp2 += tmp6*(Vfz[i][id3] - Vfz[i][id4]) / Dz;
						}
					}
					else
					{
						for(k2 = 1; k2 <= t2; k2++)
						{
							id3 = (id1 + (2*k2 - 1)) / 2;
							id4 = (id1 - (2*k2 - 1)) / 2;
							tmp6 = coeff_half[t2-1][k2-1];

							tmp1 += tmp6*(Vfz[i][id3] - Vfz[i][id4]) / Dz;

							id3 = (id2 + (2*k2 - 1)) / 2;
							id4 = (id2 - (2*k2 - 1)) / 2;
							tmp2 += tmp6*(Vfz[i][id3] - Vfz[i][id4]) / Dz;
						}
					}


					tmp3 = (lamda_haf[2*i][id1] + 2.0*mu_haf[2*i][id1])*tmp1;
					tmp4 = (lamda_haf[2*i][id2] + 2.0*mu_haf[2*i][id2])*tmp2;

					// u_zz += coeff_half[t2-1][k1-1]*(tmp3 - tmp4) / Dz;
					u_zz += 2.0*coeff1[t2-1][k1-1]*(tmp3 - tmp4) / Dz;
				}

				///////////////// U,zx /////////////////
				for(k1 = 1; k1 <= t1; k1++)
				{
					id1 = i + k1;
					id2 = i - k1;
					tmp1 = 0.0;
					tmp2 = 0.0;

					for(k2 = 1; k2 <= t2; k2++)
					{
						id3 = j + k2;
						id4 = j - k2;

						tmp1 += coeff1[t2-1][k2-1]*(Vfx[id1][id3] - Vfx[id1][id4]) / Dz;
						tmp2 += coeff1[t2-1][k2-1]*(Vfx[id2][id3] - Vfx[id2][id4]) / Dz;
					}

					id1 = 2*id1;
					id2 = 2*id2;

					tmp3 = mu_haf[id1][2*j]*tmp1;
					tmp4 = mu_haf[id2][2*j]*tmp2;

					u_zx += coeff1[t1-1][k1-1]*(tmp3 - tmp4) / Dx;
				}

				///////////////// U,xz /////////////////
				for(k1 = 1; k1 <= t2; k1++)
				{
					id1 = j + k1;
					id2 = j - k1;
					tmp1 = 0.0;
					tmp2 = 0.0;

					for(k2 = 1; k2 <= t1; k2++)
					{
						id3 = i + k2;
						id4 = i - k2;

						tmp1 += coeff1[t1-1][k2-1]*(Vfx[id3][id1] - Vfx[id4][id1]) / Dx;
						tmp2 += coeff1[t1-1][k2-1]*(Vfx[id3][id2] - Vfx[id4][id2]) / Dx;
					}

					id1 = 2*id1;
					id2 = 2*id2;

					tmp3 = lamda_haf[2*i][id1]*tmp1;
					tmp4 = lamda_haf[2*i][id2]*tmp2;

					u_zx += coeff1[t2-1][k1-1]*(tmp3 - tmp4) / Dz;
				}

				tmpf22 = u_xx + u_zz + u_zx + u_xz;

				Ufz[i][j] = 2 * Vfz[i][j] - tmpz[i][j] + dt * dt * (tmpf22 + tmpf12) / rho_haf[2*i][2*j]; 			//t+1

				Ufxtt[i][j] = (Ufx[i][j] - Vfx[i][j]) / dt;

				Ufztt[i][j] = (Ufz[i][j] - Vfz[i][j]) / dt;
			}
		}
	///////////////////////////////////////////////////

	/////////////// the displacement in time T - 1 ///////////////
		for(i = 0; i < Nxw; i++)
		{
			for(j = 0; j < Nzw; j++)
			{
				tmpx[i][j] = Vfx[i][j];
				tmpz[i][j] = Vfz[i][j];
			}
		}
	//////////////////////////////////////////////////////////////

    const int Nx = grid->nx, Nz = grid->nz, L = grid->pml_layers;
    const double Vp = pml->vp, R0 = pml->reflection;
    float **lamda = medium->lamda_int, **mu = medium->mu_int, **rho = medium->rho_int;
    double **coeff2 = medium->coeff2;
    absorbingl(Nx, Nz, L, order, Dx, Dz, dt, Vp, R0, Ufx, Ufz, Vfx, Vfz,
               lamda, mu, rho, coeff1, coeff2, pml->BPxlx, pml->BPxlz, pml->BPzlx, pml->BPzlz, pml->Ulx, pml->Ulz);
    absorbingr(Nx, Nz, L, order, Dx, Dz, dt, Vp, R0, Ufx, Ufz, Vfx, Vfz,
               lamda, mu, rho, coeff1, coeff2, pml->BPxrx, pml->BPxrz, pml->BPzrx, pml->BPzrz, pml->Urx, pml->Urz);
    absorbingu(Nx, Nz, L, order, Dx, Dz, dt, Vp, R0, Ufx, Ufz, Vfx, Vfz,
               lamda, mu, rho, coeff1, coeff2, pml->BPxuz, pml->BPzuz, pml->Uux, pml->Uuz);
}

void fdm_commit_step(const FdmGrid *grid, const FdmFields *fields,
                     float **exchange_x, float **exchange_z)
{
    const int Nxw = grid->nxw, Nzw = grid->nzw;
    const long zf = grid->exchange_last;
    float **Ufx = fields->Ufx, **Ufz = fields->Ufz;
    float **Vfx = fields->Vfx, **Vfz = fields->Vfz;
    float **Ufx_tmp = exchange_x, **Ufz_tmp = exchange_z;
    long i, j;

	for(i = 0; i < Nxw; i++)
	{
		for(j = 0; j < Nzw; j++)
		{
			Vfx[i][j] = Ufx[i][j];
			Vfz[i][j] = Ufz[i][j];
		}
	}

	for(i = 0; i < Nxw; i++)
	{
		for(j = 0; j<= zf; j++)
		{
			Vfx[i][j] = Ufx_tmp[i][j];
			Vfz[i][j] = Ufz_tmp[i][j];
		}
	}
}
