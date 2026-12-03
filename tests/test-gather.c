#include <mpi.h>
#include <stdint.h>
#include <stdio.h>
#include <stddef.h>

int mpi_allgather_size_t(const size_t *, int, size_t *, MPI_Comm);

int main(int argc, char **argv)
{
	int rank, ranks, errors = 0, total;
	size_t send[3], recv[12];
	MPI_Init(&argc, &argv);
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	MPI_Comm_size(MPI_COMM_WORLD, &ranks);
	if (ranks != 4) MPI_Abort(MPI_COMM_WORLD, 1);
	send[0] = (size_t)rank;
	send[1] = SIZE_MAX - (size_t)rank;
	send[2] = 100 + (size_t)rank;
	for (int i = 0; i < 12; i++) recv[i] = 12345;
	if (mpi_allgather_size_t(send, 0, recv, MPI_COMM_WORLD) != MPI_SUCCESS || recv[0] != 12345) errors++;
	if (mpi_allgather_size_t(send, 3, recv, MPI_COMM_WORLD) != MPI_SUCCESS) errors++;
	for (int i = 0; i < ranks; i++)
		if (recv[3*i] != (size_t)i || recv[3*i+1] != SIZE_MAX - (size_t)i ||
		    recv[3*i+2] != 100 + (size_t)i) errors++;
	MPI_Allreduce(&errors, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	if (rank == 0) printf("size_t all-gather: %d mismatches\n", total);
	MPI_Finalize();
	return total != 0;
}
