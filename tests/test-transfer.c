#include <mpi.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
int mpi_transfer_size_t(size_t *, size_t, int, int, int, MPI_Comm);

int main(int argc, char **argv)
{
	int rank, errors = 0, total;
	size_t values[2051];
	const size_t counts[] = {0, 1, 1023, 1024, 1025, 2051};
	MPI_Init(&argc, &argv);
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	for (size_t c = 0; c < sizeof(counts)/sizeof(counts[0]); c++) {
		for (size_t i = 0; i < 2051; i++)
			values[i] = rank != 0 ? (i == 0 ? SIZE_MAX - (size_t)rank : i + (size_t)rank) : 0;
		for (int peer = 1; peer < 4; peer++) {
			if (rank == peer && mpi_transfer_size_t(values, counts[c], 0, peer, 1, MPI_COMM_WORLD) != MPI_SUCCESS) errors++;
			if (rank == 0) {
				if (mpi_transfer_size_t(values, counts[c], peer, peer, 0, MPI_COMM_WORLD) != MPI_SUCCESS) errors++;
				for (size_t i = 0; i < counts[c]; i++)
					if (values[i] != (i == 0 ? SIZE_MAX - (size_t)peer : i + (size_t)peer)) errors++;
			}
		}
		MPI_Barrier(MPI_COMM_WORLD);
	}
	MPI_Allreduce(&errors, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	if (rank == 0) printf("size_t point-to-point: %d mismatches\n", total);
	MPI_Finalize();
	return total != 0;
}
