#include <errno.h>
#include <mpi.h>
#include <spawn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

extern char **environ;

int main(int argc, char **argv)
{
    int rank, size, status;
    char rank_arg[32], size_arg[32];
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&size);
    snprintf(rank_arg,sizeof rank_arg,"%d",rank);
    snprintf(size_arg,sizeof size_arg,"%d",size);
    // 
    char *python = getenv("PYTHON");
    if (!python || !*python) python="pythonx";
    char *args[]={python,"./Upd_3d/run_sfm4.py",rank_arg,size_arg,NULL};

    pid_t child;
    int error=posix_spawnp(&child,python,NULL,NULL,args,environ);
    if (error) {
        fprintf(stderr,"Update: cannot run %s: %s\n",python,strerror(error));
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }

    pid_t done;
    do { done=waitpid(child,&status,0); } while (done<0 && errno==EINTR);
    if (done<0 || !WIFEXITED(status) || WEXITSTATUS(status)!=0) {
        fprintf(stderr,"Update: SFM4 driver failed on rank %d\n",rank);
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();

    return 0;
}
