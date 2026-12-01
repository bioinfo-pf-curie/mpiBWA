#include <mpi.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
int mpi_bcast_size_t(size_t *, size_t, int, MPI_Comm);

int main(int argc, char **argv)
{
	int rank, errors = 0, total;
	size_t values[2051];
	const size_t counts[] = {0, 1, 1023, 1024, 1025, 2051};
	MPI_Init(&argc, &argv);
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	for (size_t c = 0; c < sizeof(counts)/sizeof(counts[0]); c++) {
		for (size_t i = 0; i < 2051; i++)
			values[i] = rank == 2 ? (i == 0 ? SIZE_MAX : i + 123) : 0;
		if (mpi_bcast_size_t(values, counts[c], 2, MPI_COMM_WORLD) != MPI_SUCCESS) errors++;
		for (size_t i = 0; i < 2051; i++) {
			size_t expected = rank == 2 || i < counts[c] ? (i == 0 ? SIZE_MAX : i + 123) : 0;
			if (values[i] != expected) errors++;
		}
	}
	MPI_Allreduce(&errors, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	if (rank == 0) printf("size_t broadcasts: %d mismatches\n", total);
	MPI_Finalize();
	return total != 0;
}
