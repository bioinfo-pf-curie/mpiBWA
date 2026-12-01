#include <mpi.h>
#include <stdio.h>
#include "../src/bwa.h"
void map_indexes(char *, int *, bwaidx_t *, int *, MPI_Win *, char *);
int main(int argc, char **argv)
{
	int count = 0, ignore_alt = 0;
	MPI_Win win;
	bwaidx_t index = {0};
	MPI_Init(&argc, &argv);
	map_indexes(argv[1], &count, &index, &ignore_alt, &win, "shared");
	fprintf(stderr, "ERROR: empty index was accepted\n");
	MPI_Abort(MPI_COMM_WORLD, 2);
	return 2;
}
