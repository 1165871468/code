#include<stdio.h>
#include<math.h>
#include<stdlib.h>
#include<string.h>
#include<time.h>
#include<unistd.h>
#include "SEM.h"
#define Min 1.0e-10
#define PI 3.141592653589793238462643

int main(int argc, char *argv[])
{
	RunConfig cfg;
	MediumModel model;
	SourceFilter filter;
	clock_t start,finish;

	short N,sflag,stype,nstep,nsnap,max,Pflag,*elem_par,*Count_array,n1,ndiv,*Count_array_add;
	short d1,d2,d3,d4,*Cin;

	long node,elem,tmp,i,i1,i2,j,edge_num,node_add,Sii,Nr,Nr_s,**Elem_array;	
	long *Iedge,*Jedge,*Edge,*Istiff,*Jstiff,*node1_total,*node1_array,node_num,Nt;
	long elem_num,*Elem1_total,*Elem2_total,elem_num1,pnode_num,pelem_num;
	long *Elem1_count,*Elem2_count,*node2_total,*node2_array,*node3_total,bnode_num;
	long node_numpmlc,*node3_array,*node4_array,*node4_total,node_numpml;
	long *IA,*JA,*Istiff_ini,*Jstiff_ini,*IA_ini,*JA_ini,*Rii,cnode_num;

	float *U,*U1,*Result,*lamda,*mu,*rho,*Mass,*Mass_tmp,*Stiff,*Ux1,*Ux2,*Ux3,*Ux1t,**Loadx_s,**Loadz_s;
	float *Ux2t,*Ux3t,*Vx1,*Vx2,*Vx3,*Uz1,*Uz2,*Uz3,*Uz1t,*Uz2t,*Uz3t,*Vz1,*Vz2,*Vz3;
	float *Kx1,*Kx3,*Kx4,*Kx6,*Kx7,*Kx8,*Kx9,*Kx10,*Kx11,*Kx13;
	float **KKK,**Kxx,**Kxz,**Kzx,**Kzz,**PPP,**Pxx,**Pxz,**Pzx,**Pzz;
	
	double **node_arrayt,**node_array;
	double duration,X,Z,Sx,Sz,F,T,dt,Layx,Layz,Vp,Vs,dis,Sax,Saz,len,R0,*Rax,*Raz,**NT,**ND,**Tensor,**Rloc,**Sour;
	double xx,zz,Vp1,Vs1,*dx,*dz;

	//////////////////////////////////////////////////////////////
	start=clock();

    if (argc > 2) {
        fprintf(stderr, "Usage: %s [parameters]\n", argv[0]);
        return EXIT_FAILURE;
    }
    const char *parameter_file = argc == 2 ? argv[1] : "../Input/parameters_forward.config";
    read_run_config(parameter_file, &cfg);
    N = cfg.sem_order; Pflag = cfg.pml_tag; ndiv = cfg.ndiv;
    nstep = cfg.nstep; nsnap = cfg.nsnap; sflag = cfg.snapshot_mode;
    Nr_s = cfg.source_count; Nr = cfg.receiver_count;
    X = cfg.width; Z = cfg.interface_z; T = cfg.duration; dt = cfg.dt;
    Vp = cfg.pml_vp; Layx = cfg.sem_pml_x; Layz = cfg.sem_pml_z;
    R0 = cfg.pml_reflection; dis = cfg.sem_element_size;
	//////////////////////////////////////////////////////////////
	
	//////////////////////////////////////////////////////////////
    // printf("Model: width=%g m, depth=%g m, interface=%g m; exchange [%g, %g] m\n",
    //       X, cfg.depth, Z, Z-cfg.fdm.exchange_rows*cfg.fdm.dz, Z);
    //printf("FDM: order=%d, Nx=%d, Nz=%d, dx=%g, dz=%g, PML=%d, exchange=%d rows\n",
    //       cfg.fdm.stencil_order, cfg.fdm.nx, cfg.fdm.nz, cfg.fdm.dx, cfg.fdm.dz,
    //       cfg.fdm.pml_layers, cfg.fdm.exchange_rows);
	//////////////////////////////////////////////////////////////

	// printf("Reading medium file: %s\n", cfg.medium_file); sleep(1000);

    read_medium(cfg.medium_file, X, cfg.depth, &model);
    read_source_filter(cfg.delta_file, &filter);

	// printf("Finished reading %s\n\n", cfg.delta_file); sleep(1000);

	N=N+1;
	len=dis;
	dis=0.002*dis;
	//////////////////////////////////////////////////////////
	Nt=(int)((T+Min)/dt);

	node=0;
	elem=0;
	n1=0;

	// printf("going to count the number of points and elements\n");
	Mesh(&node,&elem,cfg.mesh_file);
	// printf("Finished\n\n");

	node_arrayt=Arraydouble2(node,2);
	Elem_array=Arraylong2(elem,N*N);
	elem_par=Arrayshort1(elem);

	Get_par(node,elem,node_arrayt,Elem_array,elem_par,cfg.mesh_file);

	/////////////////////////Load model boundary//////////////////////////
    double xmin = INFINITY, xmax = -INFINITY, zmax = -INFINITY;
    double pml_min = INFINITY, pml_max = -INFINITY, bottom_length = 0.;
    double tolerance = 1e-8*fmax(1., fmax(X,Z));

    for (long e = 0; e < elem; e++) {
        for (int c = 0; c < 4; c++) {
            long k = Elem_array[e][c]-1;
            double x = node_arrayt[k][0], z = node_arrayt[k][1];

            if (elem_par[e] == Pflag) {
                pml_min = fmin(pml_min,x);
                pml_max = fmax(pml_max,x);
            } else {
                long k_next = Elem_array[e][(c+1)%4]-1;
                xmin = fmin(xmin,x);
                xmax = fmax(xmax,x);
                zmax = fmax(zmax,z);
                if (fabs(z-Z) <= tolerance && fabs(node_arrayt[k_next][1]-Z) <= tolerance)
                    bottom_length += fabs(x-node_arrayt[k_next][0]);
            }
        }
    }

    if (!(fabs(xmin) <= tolerance && fabs(xmax-X) <= tolerance && fabs(zmax-Z) <= tolerance && fabs(bottom_length-X) <= tolerance)) {
        fprintf(stderr, "%s: SEM physical grid must span x=[0,%g] and end at interface_z=%g\n",
                cfg.mesh_file, X, Z);
        return EXIT_FAILURE;
    }
    if (!(fabs(pml_min+Layx) <= tolerance && fabs(pml_max-X-Layx) <= tolerance)) {
        fprintf(stderr, "%s: SEM side PML limits must match sem_pml_x=%g\n", cfg.mesh_file, Layx);
        return EXIT_FAILURE;
    }
	//////////////////////////////////////////////////////////////
	Count_array=Arrayshort1(node);
	Count(node,elem,Elem_array,Count_array,&n1);

	Iedge=Arraylong1(node+1);
	tmp=0;
	for(i=0;i<node;i++)
	{
		tmp+=Count_array[i]+1;
		Iedge[i+1]=tmp;
	}
	Jedge=Arraylong1(tmp);
	Edge=Arraylong1(node);

	Count_edge(node,elem,n1,Elem_array,Edge,Iedge,Jedge,&edge_num);

	node_add=node+edge_num*(N-2)+elem*(N-2)*(N-2);
	node_array=Arraydouble2(node_add,2);
	
	re_node_elem(N,node,elem,edge_num,Elem_array,node_arrayt,node_array,Edge,Iedge,Jedge);

	free(Edge);
	free(Iedge);
	free(Jedge);
	Freedouble2(node,node_arrayt);
	
	Count_array_add=Arrayshort1(node_add);
	Count_node_csr(N,elem,Elem_array,Count_array,Count_array_add);
	free(Count_array);

	Resort_node_element(N,elem,Elem_array);

	lamda=Arrayfloat1(elem);

	mu=Arrayfloat1(elem);

	rho=Arrayfloat1(elem);

	Getvel(N, elem, Elem_array, node_array, rho, lamda, mu, &model);
//	Change_vel_sem(N, elem, Elem_array, rho, lamda, mu, node_array);
//	Change_vel_sem_s1(N, elem, Elem_array, rho, lamda, mu, node_array);

	ND=Arraydouble2(N,N);
	NT=Arraydouble2(N,N);
	Common_array(N,ND,NT);
	//////////////////////////////////Mass matrix///////////////////////
	// printf("Allocating Mass matrix...\n");
	Mass=Arrayfloat1(node_add);
	Mass_tmp=Arrayfloat1(node_add);
	Mass_matrix(N,elem,rho,node_array,Elem_array,Mass,Mass_tmp);
	free(rho);

	// printf("Finished\n\n");
	/////////////////////////////////Stiff matrix/////////////////////////
	// printf("Calcualting |Jacobi| and J^-1...\n");
	node1_total=Arraylong1(node_add);
	
	Count_material_num(N,Pflag,node_add,elem,Elem_array,elem_par,node1_total,&node_num,&elem_num);
	node1_array=Arraylong1(node_num);
	
	node_sort(node_add,node_num,node1_total,node1_array);
	
	Elem1_count=Arraylong1(elem_num);

	Elem_computation(Pflag,elem,elem_par,Elem1_count);

	KKK=Arrayfloat2(elem_num,N*N);
	Kxx=Arrayfloat2(elem_num,N*N);
	Kxz=Arrayfloat2(elem_num,N*N);
	Kzx=Arrayfloat2(elem_num,N*N);
	Kzz=Arrayfloat2(elem_num,N*N);
	Stiff_matrix(N,elem_num,Elem_array,Elem1_count,node_array,KKK,Kxx,Kxz,Kzx,Kzz);
	//////////////////////////////////////PML matrix////////////////////////////////
	node2_total=Arraylong1(node_add);
	Count_material_pml(N,Pflag,node_add,elem,Elem_array,elem_par,node2_total,&pnode_num,&pelem_num);


	node2_array=Arraylong1(pnode_num);
	node_sort(node_add,pnode_num,node2_total,node2_array);
	Elem2_count=Arraylong1(pelem_num);
	Elem_pml(Pflag,elem,elem_par,Elem2_count);

	PPP=Arrayfloat2(pelem_num,N*N);
	Pxx=Arrayfloat2(pelem_num,N*N);
	Pxz=Arrayfloat2(pelem_num,N*N);
	Pzx=Arrayfloat2(pelem_num,N*N);
	Pzz=Arrayfloat2(pelem_num,N*N);

	Stiff_matrix(N,pelem_num,Elem_array,Elem2_count,node_array,PPP,Pxx,Pxz,Pzx,Pzz);

	//////////////////////////////////////Load matrix////////////////////////////
	Loadx_s=Arrayfloat2(Nr_s,node_num);
	Loadz_s=Arrayfloat2(Nr_s,node_num);

	Tensor=Arraydouble2(2,2);
	Read_tensor(Tensor, cfg.tensor_file);

	Sour=Arraydouble2(Nr_s,2);
	Read_location2(Nr_s,Sour,cfg.source_file);

    for (i = 0; i < Nr_s; i++) {
        Sx = Sour[i][0]; Sz = Sour[i][1];
        if (Sx < 0 || Sx > X || Sz > cfg.depth) {
            fprintf(stderr, "source %ld outside model\n", i+1); return EXIT_FAILURE;
        }
        if (Sz <= Z) {
            Sii = -1;
            Find_local_position(N, ndiv, elem_num, len, Sx, Sz, Elem1_count,
                                Elem_array, node_array, &Sii, &Sax, &Saz);
            if (Sii < 0) { fprintf(stderr, "cannot locate source %ld\n", i+1); return EXIT_FAILURE; }
            Loadf_sem2(N, elem_num, len, Sx, Sz, node_array, node1_total, Elem_array,
                       Elem1_count, Loadx_s[i], Loadz_s[i], Tensor, &filter);
        }
    }

	////////////////////////////////////Find-Station//////////////////////////////
	Rii=Arraylong1(Nr);
	Rax=Arraydouble1(Nr);
	Raz=Arraydouble1(Nr);
	Rloc=Arraydouble2(Nr,2);
	Read_location2(Nr,Rloc,cfg.receiver_file);

	//////////////////////////////////Collection//////////////////////////////////

	node3_total=Arraylong1(node_add);
	Collection(node_add,node1_total,node2_total,node3_total,&cnode_num);
	node3_array=Arraylong1(cnode_num);
	node_sort(node_add,cnode_num,node3_total,node3_array);
	////////////////////////////////Outside-Boundary//////////////////////////////
	node4_total=Arraylong1(node_add);
	Outside_boundary(node_add,X,Z,Layx,Layz,dis,node_array,&bnode_num,node4_total);
	node4_array=Arraylong1(bnode_num);
	node_sort(node_add,bnode_num,node4_total,node4_array);

    for (i = 0; i < Nr; i++) {
        if (Rloc[i][0] < 0 || Rloc[i][0] > X || Rloc[i][1] > cfg.depth) {
            fprintf(stderr, "receiver %ld outside model\n", i+1); return EXIT_FAILURE;
        }
        Rii[i] = -1;
        if (Rloc[i][1] <= Z) {
            Find_local_position(N, ndiv, elem_num, len, Rloc[i][0], Rloc[i][1],
                                Elem1_count, Elem_array, node_array, &Rii[i], &Rax[i], &Raz[i]);
            if (Rii[i] < 0) { fprintf(stderr, "cannot locate receiver %ld\n", i+1); return EXIT_FAILURE; }
        }
    }
	// printf("Finished\n\n");

	for(i=0;i<Nr_s;i++)
	{
		// printf("Calcualting Soure%ld\n\n",i+1);

		Update(ndiv,elem,len,N,nstep,nsnap,sflag,Nr,Nt,node_num,elem_num,pnode_num,pelem_num,node_add,cnode_num,bnode_num,X,Z,Sour[i][0],Sour[i][1],
			dt,R0,Vp,Layx,Layz,Rii,Elem1_count,Elem2_count,node1_total,node1_array,node2_total,node2_array,node3_total,node3_array,node4_array,Elem_array,node_array,
			NT,lamda,mu,Mass,Mass_tmp,KKK,Kxx,Kxz,Kzx,Kzz,PPP,Pxx,Pxz,Pzx,Pzz,Rax,Raz,i,Loadx_s,Loadz_s,Rloc, &cfg, &model, &filter);
	}
	//////////////////////////////////////////////////////////////
	free_medium(&model);
	free(filter.data);
	finish=clock();
	duration=(double)(finish-start)/CLOCKS_PER_SEC;

	// printf("t=%f seconds\n",duration);
	return 0;
}
