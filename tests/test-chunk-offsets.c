#include <mpi.h>
#include <stdint.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

int64_t *chunk_sequence_offsets(const size_t *, const size_t *, size_t);

int main(int argc, char **argv)
{
	const size_t first[] = {3, 0, 4};
	const size_t second[] = {3, 0, 4};
	int64_t *offsets;
	int rank, errors = 0, total;
	MPI_Init(&argc, &argv);
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	offsets = chunk_sequence_offsets(first, NULL, 3);
	if (offsets[0] != 0 || offsets[1] != 3 || offsets[2] != 3) errors++;
	free(offsets);
	offsets = chunk_sequence_offsets(first, second, 3);
	if (offsets[0] != 0 || offsets[1] != 6 || offsets[2] != 6) errors++;
	free(offsets);
	offsets = chunk_sequence_offsets(NULL, NULL, 0);
	free(offsets);
#if SIZE_MAX >= INT64_MAX
	{
		const size_t limit[] = {(size_t)INT64_MAX, 0};
		offsets = chunk_sequence_offsets(limit, NULL, 2);
		if (offsets[0] != 0 || offsets[1] != INT64_MAX) errors++;
		free(offsets);
	}
#endif
	MPI_Allreduce(&errors, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	if (rank == 0) printf("chunk sequence offsets: %d mismatches\n", total);
	MPI_Finalize();
	return total != 0;
}
