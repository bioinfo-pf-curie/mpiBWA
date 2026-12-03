#include <mpi.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

int mpi_sum_size_t(const size_t *, size_t *, int, int, MPI_Comm);

int main(int argc, char **argv)
{
	int rank, ranks, errors = 0, total;
	size_t in, out = 777;
	MPI_Init(&argc, &argv);
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	MPI_Comm_size(MPI_COMM_WORLD, &ranks);
	if (ranks != 4) MPI_Abort(MPI_COMM_WORLD, 1);
	if (argc > 1) {
		in = rank == 0 ? SIZE_MAX : 1;
		mpi_sum_size_t(&in, &out, 0, 0, MPI_COMM_WORLD);
		MPI_Barrier(MPI_COMM_WORLD);
		MPI_Abort(MPI_COMM_WORLD, 2);
	}
	in = (size_t)rank + 1;
	if (mpi_sum_size_t(&in, &out, 2, 0, MPI_COMM_WORLD) != MPI_SUCCESS) errors++;
	if (out != (rank == 2 ? 10 : 777)) errors++;
	if (mpi_sum_size_t(&in, &out, 0, 1, MPI_COMM_WORLD) != MPI_SUCCESS || out != 10) errors++;
	in = rank == 0 ? SIZE_MAX - 3 : 1;
	if (mpi_sum_size_t(&in, &out, 0, 1, MPI_COMM_WORLD) != MPI_SUCCESS || out != SIZE_MAX) errors++;
	MPI_Allreduce(&errors, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	if (rank == 0) printf("size_t reductions: %d mismatches\n", total);
	MPI_Finalize();
	return total != 0;
}
